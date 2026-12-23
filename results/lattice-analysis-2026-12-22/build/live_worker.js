/* The simulation behind the viewer's playback. build_viewer.py puts this file in the page
   as text; the page runs it in a Web Worker, liveWorkerMain(self, glue, false), or on the
   main thread through a MessageChannel, liveWorkerMain(channel.port2, glue, true). `glue`
   is the text of the WebAssembly engine's loader, which defines createLgcaWasm().

   The engine starts from one checkpoint: a lattice, its generator state and its settings.
   From there the run is fixed, so every earlier step can be reached again by running from
   the checkpoint. The page asks with a command {cmd, ...} and gets events {ev, ...}:

     loadCheckpoint gen L t0 occ rng track settings   answered by ready, or by error
     play gen speed        frames until another command; speed 1 | 4 | 15 | 60 | "max"
     setSpeed speed        changes the speed of the running play
     pause gen             stops playing or cancels a seek; answered by a settled frame
     step gen delta        one step forward or back; answered by a settled frame
     seek gen t            to step t (at least t0); answered by a settled frame
     setTrack site [t]     follow the pile at `site`, or nothing if null. `t` is the step
                           of the frame the site was picked on, if the engine may be past it
     setList name t sites  the piles named in one of the page's lists, made at step t. They
                           are followed too, so that one can be picked long after step t
     recycle buffer        a frame's buffer, given back
     dispose               free everything

   Every event carries the gen of the command it answers. A play frame (settled: false) is
   sent only when one of the three frame buffers is free; a settled frame is always sent,
   and also carries the generator state. A command that arrives during a seek waits for it
   if it depends on the result (play, step), and replaces it otherwise.

   Lattice layout: occ[(j*L + i)*6 + k], int32. Generator state: 33 uint32 words, the
   32 state words and then the index. */
function liveWorkerMain(port, glue, isMainThread) {
  "use strict";

  const CODES = {
    model: {fermion: 0, boson: 1},
    kernel: {sum: 0, avg: 1, power: 2},
    field: {site: 0, neigh: 1, both: 2},
    align: {nematic: 0, polar: 1},
  };
  const DI = [1, 1, 0, -1, -1, 0], DJ = [0, -1, -1, 0, 1, 1];   // where channel k streams to
  const RNG_WORDS = 33;
  const SLICE_MS = isMainThread ? 8 : 12;     // the longest stretch of work between messages
  const HELD_BYTES = 64 * 1024 * 1024;        // recent states kept for stepping back
  const FRAME_BUFFERS = 3;
  const PROGRESS_AFTER_MS = 150, PROGRESS_EVERY_MS = 100;
  const MAX_LAG_MS = 100;                     // how much lost time a numeric speed makes up

  let M = null, rngPtr = 0;      // the WebAssembly module, and room in it for a generator state
  let loading = 0, loads = 0;    // the module load under way (0 if none), and how many so far
  let queue = [];                // commands that arrived while the module loads
  let failure = null;            // why there is no checkpoint: {code, message}

  let cp = null;                 // the checkpoint: settings and state, never changed
  let curT = 0;                  // the engine's step
  let held = [];                 // recent states; the state of step t sits at t % cp.K
  let track = null;              // the pile followed: {site, k, lost}
  let lists = {};                // the page's lists, by name: {t, piles: Map of site at t -> pile}
  let freeBuffers = [];

  let serving = 0;               // the gen of the command being answered
  let timer = 0;
  let playing = false, speed = 15, due = 0, unposted = false;
  let job = null;                // a seek under way: {target, from, saved, started, reported}
  let deferred = [];             // play and step commands waiting for it

  const clock = () => performance.now();

  function emit(msg, transfer) {
    if (transfer && transfer.length) port.postMessage(msg, transfer);
    else port.postMessage(msg);
  }

  /* ---------- the module ---------- */

  function startModule() {
    const id = loading = ++loads;
    const finish = (module, error) => {
      if (id !== loading) return;                      // disposed of in the meantime
      loading = 0;
      const waiting = queue;
      queue = [];
      if (error) {
        failure = {code: "engine", message: messageOf(error)};
        for (const msg of waiting) refuseCommand(msg);
        return;
      }
      M = module;
      rngPtr = M._malloc(RNG_WORDS * 4);
      /* A later checkpoint replaces everything asked of an earlier one. */
      const last = waiting.map(msg => msg.cmd).lastIndexOf("loadCheckpoint");
      for (const msg of waiting.slice(Math.max(0, last))) receive(msg);
    };
    new Promise(resolve => {
      if (typeof WebAssembly !== "object") throw new Error("this browser has no WebAssembly");
      resolve(new Function(glue + "\nreturn createLgcaWasm;")()());
    }).then(module => finish(module, null), error => finish(null, error));
  }

  /* Views on the module's memory are made at each use: the memory can grow, which
     replaces its buffer. */
  function occView() { return new Int32Array(M.HEAP32.buffer, M._lgca_occ_ptr(), cp.cells); }

  function readRng(into) {
    M._lgca_get_rng(rngPtr);
    into.set(new Uint32Array(M.HEAPU32.buffer, rngPtr, RNG_WORDS));
    return into;
  }

  function writeState(occ, rng, t) {
    new Int32Array(M.HEAP32.buffer, cp.occPtr, cp.cells).set(occ);
    M._lgca_set_occ(cp.occPtr);
    new Uint32Array(M.HEAPU32.buffer, rngPtr, RNG_WORDS).set(rng);
    M._lgca_set_rng(rngPtr);
    if (!M._lgca_set_nuparts(cp.N) || !M._lgca_set_t(t)) throw new Error("the engine refused a saved state");
    curT = t;
    lists = {};                                        // they are followed forward only
  }

  /* ---------- the checkpoint ---------- */

  function refuse(message) { throw Object.assign(new Error(message), {refused: true}); }

  function codeOf(what, settings) {
    const value = settings[what];
    if (!Object.prototype.hasOwnProperty.call(CODES[what], value)) refuse("unknown " + what + " " + value);
    return CODES[what][value];
  }

  function validRng(rng) {
    if (rng.length !== RNG_WORDS) return false;
    for (let q = 0; q < RNG_WORDS; q++)
      if (!Number.isInteger(rng[q]) || rng[q] < 0 || rng[q] > 0xffffffff) return false;
    return rng[RNG_WORDS - 1] < 32;
  }

  function loadCheckpoint(msg) {
    dropCheckpoint();
    try { restore(msg); }
    catch (error) {
      if (!error.refused) throw error;
      dropCheckpoint();
      failure = {code: "unsupported", message: error.message};
      emit({ev: "error", gen: msg.gen, ...failure});
      return;
    }
    emit({ev: "ready", gen: msg.gen, kind: cp.kind, t0: cp.t0, bufferSteps: cp.K});
  }

  function restore({L, t0, occ, rng, track: tracked, settings}) {
    if (!Number.isInteger(L) || L < 4) refuse("the lattice must be at least 4 sites wide");
    const cells = 6 * L * L;
    if (Object.prototype.toString.call(occ) !== "[object Int32Array]" || occ.length !== cells)
      refuse("the lattice must be " + cells + " 32-bit counts");
    if (!Number.isSafeInteger(t0) || t0 < 0) refuse("the step must be a whole number from 0");
    if (!settings) refuse("no settings");
    const model = codeOf("model", settings), kernel = codeOf("kernel", settings);
    const field = codeOf("field", settings), align = codeOf("align", settings);
    /* alpha is the exponent of the power kernel; the others do not read it */
    const alpha = settings.kernel === "power" ? settings.alpha : 0;
    if (!(typeof alpha === "number" && alpha >= 0 && alpha <= 2)) refuse("alpha must be a number from 0 to 2");
    if (!Number.isFinite(settings.beta)) refuse("beta must be a number");
    if (!Number.isInteger(settings.range) || settings.range < -1 || settings.range > 9)
      refuse("the interaction range must be a whole number from 0 to 9, or -1");
    let N = 0;
    const most = settings.model === "fermion" ? 1 : 0x7fffffff;
    for (let c = 0; c < cells; c++) {
      if (occ[c] < 0) refuse("a channel has a negative count");
      if (occ[c] > most) refuse("a fermion channel holds more than one particle");
      N += occ[c];
    }
    if (N > 0x7fffffff) refuse("too many particles for 32-bit counts");
    if (rng != null && !validRng(rng)) refuse("the generator state is not valid");

    /* Creating an engine seeds the generator and fills the lattice at random; the fill is
       replaced below, so its density does not matter. Without a saved generator state,
       the one left by that fill becomes the checkpoint's: the same every time. */
    const seed = rng != null ? 0 : ((settings.seed ?? 0) ^ t0 ^ 0x9E3779B9) >>> 0;
    if (!M._lgca_create(L, L, model, model === 0 ? 0.1 : 0.4, seed, kernel, alpha, field, align))
      refuse(M.UTF8ToString(M._lgca_error()));
    if (!M._lgca_set_interaction_range(settings.range)) refuse("the interaction range was refused");
    const occPtr = M._malloc(cells * 4);
    if (!occPtr) refuse("not enough memory for this lattice");
    cp = {
      L, cells, t0, N, occPtr, beta: settings.beta,
      kind: rng != null ? "exact" : "random",
      occ: occ.slice(),
      rng: rng != null ? Uint32Array.from(rng) : readRng(new Uint32Array(RNG_WORDS)),
      K: Math.min(256, Math.max(8, Math.floor(HELD_BYTES / (cells * 4)))),
    };
    writeState(cp.occ, cp.rng, t0);
    freeBuffers = Array.from({length: FRAME_BUFFERS}, () => new ArrayBuffer(cells * 4));
    track = tracked && isSite(tracked.site) ? seedTrack(cp.occ, tracked.site) : null;
    failure = null;
  }

  function dropCheckpoint() {
    job = null;                                        // nothing to return to
    halt();
    if (cp) M._free(cp.occPtr);
    if (M) M._lgca_destroy();
    cp = track = null;
    lists = {};
    held = [];
    freeBuffers = [];
  }

  /* ---------- stepping and recent states ---------- */

  function advance(keep) {
    M._lgca_step(1, cp.beta);
    curT++;
    const piles = Object.values(lists).flatMap(list => [...list.piles.values()]);
    if (!keep && !track && !piles.length) return;
    const occ = occView();
    if (keep) {
      const slot = curT % cp.K;
      const state = held[slot] || (held[slot] = {t: -1, occ: new Int32Array(cp.cells), rng: new Uint32Array(RNG_WORDS)});
      state.t = curT;
      state.occ.set(occ);
      readRng(state.rng);
    }
    if (track) followForward(track, occ);
    for (const pile of piles) followForward(pile, occ);
  }

  /* The state of step t, if it is still at hand. The run from a checkpoint is fixed, so a
     state kept earlier stays right whatever happened since. */
  function stateAt(t) {
    if (t === cp.t0) return cp;
    const state = held[t % cp.K];
    return state && state.t === t ? state : null;
  }

  /* ---------- following a pile ---------- */

  function isSite(site) { return Number.isInteger(site) && site >= 0 && site < cp.L * cp.L; }

  function neighbour(site, j, sign) {
    const L = cp.L, i = site % L, row = (site - i) / L;
    return ((row + sign * DJ[j] + L) % L) * L + (i + sign * DI[j] + L) % L;
  }

  function largestChannel(occ, site) {
    let k = 0;
    for (let j = 1; j < 6; j++) if (occ[6 * site + j] > occ[6 * site + k]) k = j;
    return k;
  }

  function seedTrack(occ, site) { return {site, k: largestChannel(occ, site), lost: false}; }

  /* One step on: the particles that were at the site are now spread over its neighbours,
     channel j at neighbour j. Go with the largest group. */
  function followForward(tr, occ) {
    let best = -1, most = 0, turn = 0;
    for (let j = 0; j < 6; j++) {
      const w = occ[6 * neighbour(tr.site, j, 1) + j];
      const d = Math.min((j - tr.k + 6) % 6, (tr.k - j + 6) % 6);
      if (w > most || (w === most && w > 0 && d < turn)) { best = j; most = w; turn = d; }
    }
    tr.lost = best < 0;
    if (tr.lost) return;
    tr.site = neighbour(tr.site, best, 1);
    tr.k = best;
    climb(tr, occ);
  }

  /* One step back, on the earlier lattice. */
  function followBack(tr, occ) {
    if (tr.lost) return;
    tr.site = neighbour(tr.site, tr.k, -1);
    tr.k = largestChannel(occ, tr.site);
    tr.lost = occ[6 * tr.site + tr.k] === 0;
    if (!tr.lost) climb(tr, occ);
  }

  /* Move to a neighbour that clearly holds more particles going the same way. */
  function climb(tr, occ) {
    const w = occ[6 * tr.site + tr.k];
    let best = -1, most = -1;
    for (let j = 0; j < 6; j++) {
      const q = neighbour(tr.site, j, 1), v = occ[6 * q + tr.k];
      if (v > most || (v === most && q < best)) { best = q; most = v; }
    }
    if (most > w + 2 * Math.sqrt(w)) tr.site = best;
  }

  /* The pile at `site` on the frame of step t, followed to the engine's step: from the
     states at hand, or else from a list made at that step. */
  function pileFrom(site, t) {
    let from = curT;
    while (from > t && stateAt(from - 1)) from--;
    if (from > t) {
      const list = Object.values(lists).find(l => l.t === t && l.piles.has(site));
      return list ? {...list.piles.get(site)} : null;
    }
    const occAt = u => u === curT ? occView() : stateAt(u).occ;
    const pile = seedTrack(occAt(t), site);
    for (let u = t + 1; u <= curT; u++) followForward(pile, occAt(u));
    return pile;
  }

  const isPast = t => Number.isInteger(t) && t >= cp.t0 && t <= curT;

  function setList(name, t, sites) {
    if (!cp || !isPast(t)) return;
    const piles = sites.filter(isSite).map(site => [site, pileFrom(site, t)]);
    lists[name] = {t, piles: new Map(piles.filter(([, pile]) => pile))};
  }

  function setTrack(site, t) {
    if (!cp) return;
    if (!isSite(site)) site = null;
    if (job && job.saved) {                            // the page still shows the saved state
      job.saved.track = site === null ? null : seedTrack(job.saved.occ, site);
      return;
    }
    track = null;
    if (site === null) return;
    track = (isPast(t) && pileFrom(site, t)) || seedTrack(occView(), site);
  }

  /* ---------- frames ---------- */

  function postFrame(settled) {
    let buffer = freeBuffers.pop();
    if (!buffer) {
      if (!settled) return;
      buffer = new ArrayBuffer(cp.cells * 4);
    }
    const occ = new Int32Array(buffer);
    occ.set(occView());
    const msg = {ev: "frame", gen: serving, t: curT, occ, kind: cp.kind, settled,
                 track: track && {site: track.site, lost: track.lost}};
    if (settled) msg.rng = readRng(new Uint32Array(RNG_WORDS));
    unposted = false;
    emit(msg, [buffer]);
  }

  function recycle(buffer) {
    if (!cp || !buffer || buffer.byteLength !== cp.cells * 4 || freeBuffers.length >= FRAME_BUFFERS) return;
    freeBuffers.push(buffer);
    if (playing && unposted) postFrame(false);
  }

  /* ---------- playing ---------- */

  function later(work, delay) {
    timer = setTimeout(() => {
      try { work(); } catch (error) { crash(error); }
    }, delay);
  }

  const gap = () => speed === "max" ? 0 : 1000 / speed;

  function play(msg) {
    halt();
    if (validSpeed(msg.speed)) speed = msg.speed;
    playing = true;
    unposted = false;
    due = clock();
    later(tick, 0);
  }

  function tick() {
    let now = clock();
    const end = now + SLICE_MS;
    if (now - due > MAX_LAG_MS) due = now;             // slower than asked: drop the backlog
    while (speed === "max" ? now < end : due <= now && now < end) {
      advance(true);
      unposted = true;
      now = clock();
      due = speed === "max" ? now : due + gap();
    }
    if (unposted) postFrame(false);
    later(tick, speed === "max" ? 0 : Math.max(0, due - clock()));
  }

  function validSpeed(value) { return value === "max" || (Number.isFinite(value) && value > 0); }

  function setSpeed(value) {
    if (!validSpeed(value)) return;
    for (const msg of deferred) if (msg.cmd === "play") msg.speed = value;
    if (!playing) return;
    due -= gap();                                      // when the last step was due
    speed = value;
    due += gap();
    clearTimeout(timer);
    later(tick, Math.max(0, due - clock()));
  }

  /* ---------- going to a step ---------- */

  function seek(target) {
    target = Number.isFinite(target) ? Math.max(cp.t0, Math.floor(target)) : curT;
    const now = clock();
    if (target > curT) {
      job = {target, from: curT, saved: null, started: now, reported: now};
      run();
      return;
    }
    if (target < curT) {
      const near = stateAt(target);
      const saved = {t: curT, occ: near ? null : occView().slice(), rng: readRng(new Uint32Array(RNG_WORDS)), track};
      track = null;
      const start = near || cp;
      writeState(start.occ, start.rng, start === cp ? cp.t0 : target);
      if (!near) {
        job = {target, from: cp.t0, saved, started: now, reported: now};
        run();
        return;
      }
      trackBack(saved);
    }
    postFrame(true);
  }

  /* After going back from the state `saved`: a single step back keeps the pile. */
  function trackBack(saved) {
    if (saved.t - curT !== 1 || !saved.track) return;
    track = saved.track;
    followBack(track, occView());
  }

  function run() {
    const end = clock() + SLICE_MS;
    let now;
    do {
      /* Going back, only the last K states are worth keeping. */
      advance(!job.saved || curT >= job.target - cp.K);
      now = clock();
    } while (curT < job.target && now < end);
    if (curT < job.target) {
      if (now - job.started > PROGRESS_AFTER_MS && now - job.reported >= PROGRESS_EVERY_MS) {
        job.reported = now;
        emit({ev: "progress", gen: serving, done: curT - job.from, total: job.target - job.from});
      }
      later(run, 0);
      return;
    }
    const {saved} = job;
    job = null;
    if (saved) trackBack(saved);
    postFrame(true);
    while (deferred.length && !job) serve(deferred.shift());
  }

  /* Stop playing, or give up a seek: forward it ends at the step reached, backward it
     returns to the state before it. */
  function halt() {
    clearTimeout(timer);
    playing = false;
    if (!job) return;
    const {saved} = job;
    job = null;
    if (saved) {
      writeState(saved.occ, saved.rng, saved.t);
      track = saved.track;
    }
  }

  /* ---------- commands ---------- */

  function refuseCommand(msg) {
    if (msg.gen === undefined) return;
    emit({ev: "error", gen: msg.gen, ...(failure || {code: "engine", message: "no checkpoint is loaded"})});
  }

  function serve(msg) {
    serving = msg.gen;
    switch (msg.cmd) {
      case "loadCheckpoint": return loadCheckpoint(msg);
      case "play": return play(msg);
      case "pause": halt(); return postFrame(true);
      case "step": halt(); return seek(curT + (msg.delta < 0 ? -1 : 1));
      case "seek": halt(); return seek(msg.t);
    }
  }

  function receive(msg) {
    try {
      switch (msg.cmd) {
        case "dispose": return dispose();
        case "recycle": return recycle(msg.buffer);
      }
      if (msg.cmd === "loadCheckpoint" && !M && !loading) startModule();
      if (loading) { queue.push(msg); return; }
      switch (msg.cmd) {
        case "setSpeed": return setSpeed(msg.speed);
        case "setTrack": return setTrack(msg.site, msg.t);
        case "setList": return setList(msg.name, msg.t, msg.sites);
      }
      if (!cp && msg.cmd !== "loadCheckpoint") return refuseCommand(msg);
      if (job && (msg.cmd === "play" || msg.cmd === "step")) { deferred.push(msg); return; }
      deferred = [];
      serve(msg);
    } catch (error) { crash(error); }
  }

  function messageOf(error) { return String(error && error.message || error); }

  /* The module cannot be trusted after a failure; the next loadCheckpoint starts another. */
  function crash(error) {
    const unanswered = deferred, gen = serving;
    clearTimeout(timer);
    job = null;
    forget();
    failure = {code: "crashed", message: messageOf(error)};
    emit({ev: "error", gen, ...failure});
    unanswered.forEach(refuseCommand);
  }

  function dispose() {
    clearTimeout(timer);
    job = null;
    if (M) M._lgca_destroy();
    forget();
    failure = null;
  }

  function forget() {
    M = cp = track = null;
    loading = 0;
    playing = false;
    queue = [];
    deferred = [];
    lists = {};
    held = [];
    freeBuffers = [];
  }

  port.onmessage = event => receive(event.data);
  emit({ev: "hello"});
  startModule();
}
