#!/usr/bin/env node
// Checks that playback in lattice-occupancy-viewer.html continues a saved run exactly: the
// same lattice, count for count, and the same random-generator state, at every step
// compared. It drives the page's own playback code (liveWorkerSrc) and engine (wasmEngine)
// through real message channels, and compares them with
//   - the engine called directly, step by step, without the playback code;
//   - later checkpoints of the same runs, where the saved runs are on this computer.
// No browser and nothing to install:  node verify-viewer-continuation.mjs
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {existsSync, readFileSync} from 'node:fs';
import {createRequire} from 'node:module';
import {endianness} from 'node:os';
import {dirname, join} from 'node:path';
import {fileURLToPath} from 'node:url';
import {gunzipSync} from 'node:zlib';

const here = dirname(fileURLToPath(import.meta.url)), root = dirname(here);
const PAGE = join(here, 'lattice-occupancy-viewer.html'), LAB = join(here, 'lgca-lab.html');
const WORKER = join(root, 'results/lattice-analysis-2026-12-22/build/live_worker.js');
const RUNS = join(root, 'runs/islands-night-2026-10-13/out');
const OTHER_SEED = 999999;      // of no run here: a continuation must not depend on the seed
const RNG_WORDS = 33;
const REPLY_TIMEOUT_MS = 60000;

const pass = text => console.log('PASS ' + text);
const pause = ms => new Promise(resolve => setTimeout(resolve, ms));

/* ---------- the page ---------- */

function scriptBlock(html, id, file) {
  const found = html.match(new RegExp(`<script id="${id}"[^>]*>([\\s\\S]*?)</script>`));
  assert(found, `${file} has no ${id} block`);
  return found[1];
}

assert.equal(endianness(), 'LE', 'the saved lattices are little-endian');
const page = readFileSync(PAGE, 'utf8');
const curated = JSON.parse(scriptBlock(page, 'curated-data', PAGE)).states;
const glue = scriptBlock(page, 'wasmEngine', PAGE);
const workerSource = scriptBlock(page, 'liveWorkerSrc', PAGE);
const liveWorkerMain = new Function(workerSource + '\nreturn liveWorkerMain;')();

// The engine's loader expects these under Node.
globalThis.require = createRequire(import.meta.url);
globalThis.__dirname = here;

const sha256 = data => createHash('sha256').update(data).digest('hex');
const bytesOf = occ => Buffer.from(occ.buffer, occ.byteOffset, occ.byteLength);
const hashOf = occ => sha256(bytesOf(occ));

function latticeFrom(gz, L, sha, what) {
  const raw = gunzipSync(gz);
  assert.equal(raw.length, 24 * L * L, `${what}: size of the lattice`);
  assert.equal(sha256(raw), sha, `${what}: SHA-256 of the lattice`);
  return new Int32Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
}

function assertRng(rng, what) {
  assert.equal(rng.length, RNG_WORDS, `${what}: number of generator words`);
  for (const word of rng) assert(Number.isInteger(word) && word >= 0 && word < 2 ** 32, `${what}: generator word ${word}`);
  assert(rng[RNG_WORDS - 1] < 32, `${what}: generator index`);
}

/* A state here is {t, occ, rng}. */
function assertSame(actual, expected, what) {
  assert.equal(actual.t, expected.t, `${what}: step`);
  assert.equal(hashOf(actual.occ), hashOf(expected.occ), `${what}: SHA-256 of the lattice at t = ${expected.t}`);
  assert.deepEqual(Array.from(actual.rng), Array.from(expected.rng), `${what}: generator state at t = ${expected.t}`);
}

/* ---------- the engine called directly ---------- */

const CODES = {
  model: {fermion: 0, boson: 1}, kernel: {sum: 0, avg: 1, power: 2},
  field: {site: 0, neigh: 1, both: 2}, align: {nematic: 0, polar: 1},
};

class Direct {
  constructor(module) { this.m = module; this.scratch = module._malloc(RNG_WORDS * 4); }
  static async load() { return new Direct(await new Function(glue + '\nreturn createLgcaWasm;')()()); }

  create(L, settings, seed, dens = 0.4) {
    const code = what => CODES[what][settings[what]];
    this.cells = 6 * L * L;
    this.beta = settings.beta;
    assert(this.m._lgca_create(L, L, code('model'), dens, seed, code('kernel'), settings.alpha, code('field'), code('align')),
      this.m.UTF8ToString(this.m._lgca_error()));
    assert(this.m._lgca_set_interaction_range(settings.range), 'interaction range');
    return this;
  }
  restore({L, t, occ, rng, settings}) {
    this.create(L, settings, OTHER_SEED);
    const ptr = this.m._malloc(this.cells * 4);
    this.m.HEAP32.set(occ, ptr >> 2);
    this.m._lgca_set_occ(ptr);
    this.m._free(ptr);
    this.m.HEAPU32.set(rng, this.scratch >> 2);
    this.m._lgca_set_rng(this.scratch);
    assert(this.m._lgca_set_nuparts(occ.reduce((a, b) => a + b, 0)) && this.m._lgca_set_t(t), 'restored state');
    return this;
  }
  state() {
    const at = this.m._lgca_occ_ptr() >> 2;
    this.m._lgca_get_rng(this.scratch);
    return {t: this.m._lgca_t(), occ: this.m.HEAP32.slice(at, at + this.cells),
      rng: this.m.HEAPU32.slice(this.scratch >> 2, (this.scratch >> 2) + RNG_WORDS)};
  }
  runTo(t) {
    while (this.m._lgca_t() < t) this.m._lgca_step(1, this.beta);
    return this.state();
  }
}

/* ---------- the playback code, driven as the page drives it ---------- */

/* The same engine, counting the steps it runs: this tells a state taken from the recent
   ones kept in memory from a state computed again. */
globalThis.stepsRun = 0;
const countingGlue = glue + `
{ const load = createLgcaWasm;
  createLgcaWasm = async () => {
    const m = await load(), step = m._lgca_step;
    m._lgca_step = (n, beta) => { globalThis.stepsRun += n; return step(n, beta); };
    return m;
  }; }`;

class Player {
  constructor(onMainThread = false) {
    const {port1, port2} = new MessageChannel();
    this.port = port1;
    this.gen = 0;
    this.events = [];           // everything received, in order
    this.waiting = [];
    port1.onmessage = ({data}) => {
      this.events.push(data);
      this.waiting = this.waiting.filter(w => !w(data));
    };
    liveWorkerMain(port2, countingGlue, onMainThread);
  }
  close() { this.port.postMessage({cmd: 'dispose'}); this.port.close(); }

  /* Sends a command under a new gen and returns that gen. */
  send(cmd, more = {}, transfer = []) {
    this.port.postMessage({cmd, gen: ++this.gen, ...more}, transfer);
    return this.gen;
  }
  until(wanted, what) {
    return new Promise((resolve, reject) => {
      const timer = setTimeout(() => reject(new Error(`no reply: ${what}`)), REPLY_TIMEOUT_MS);
      const check = event => {
        const failed = event.ev === 'error';
        if (!failed && !wanted(event)) return false;
        clearTimeout(timer);
        if (failed) reject(new Error(`${what}: ${event.code}, ${event.message}`)); else resolve(event);
        return true;
      };
      if (!this.events.some(check)) this.waiting.push(check);
    });
  }
  settled(gen, what) { return this.until(e => e.ev === 'frame' && e.settled && e.gen === gen, what); }

  load({L, t, occ, rng, settings}, {track = null, seed = OTHER_SEED} = {}) {
    this.events = [];
    const copy = occ.slice();
    const gen = this.send('loadCheckpoint', {L, t0: t, occ: copy, rng: rng && Uint32Array.from(rng),
      track, settings: {...settings, seed}}, [copy.buffer]);
    return this.until(e => e.ev === 'ready' && e.gen === gen, `load t = ${t}`);
  }
  seek(t) { return this.settled(this.send('seek', {t}), `seek ${t}`); }
  step(delta) { return this.settled(this.send('step', {delta}), `step ${delta}`); }
  pause() { return this.settled(this.send('pause'), 'pause'); }
  setTrack(site) { this.port.postMessage({cmd: 'setTrack', site}); }
}

/* Runs `work` and checks how many steps the engine ran meanwhile. */
async function costing(steps, what, work) {
  const before = stepsRun, result = await work();
  assert.equal(stepsRun - before, steps, `${what}: steps the engine ran`);
  return result;
}

/* ---------- islands ---------- */

const NEIGHBOURS = [[1, 0], [1, -1], [0, -1], [-1, 0], [-1, 1], [0, 1]];
const particlesAt = (occ, site) => occ.subarray(6 * site, 6 * site + 6).reduce((a, b) => a + b, 0);

/* The connected groups of occupied sites on the torus, by mass. */
function islandsOf(occ, L) {
  const island = new Int32Array(L * L).fill(-1), islands = [];
  for (let first = 0; first < L * L; first++) {
    if (island[first] >= 0 || !particlesAt(occ, first)) continue;
    const sites = [first];
    let mass = 0, nmax = 0, peak = first;
    island[first] = islands.length;
    for (let q = 0; q < sites.length; q++) {
      const site = sites[q], i = site % L, j = (site - i) / L, n = particlesAt(occ, site);
      mass += n;
      if (n > nmax) { nmax = n; peak = site; }
      for (const [di, dj] of NEIGHBOURS) {
        const next = ((j + dj + L) % L) * L + (i + di + L) % L;
        if (island[next] < 0 && particlesAt(occ, next)) { island[next] = islands.length; sites.push(next); }
      }
    }
    islands.push({mass, nmax, peak: [peak % L, Math.floor(peak / L)], sites: new Set(sites)});
  }
  return islands.sort((a, b) => b.mass - a.mass);
}

/* ---------- 1. the states built into the page ---------- */

function settingsOf({model, kernel, alpha, field, align, R, beta}) {
  return {model, kernel, alpha, field, align, range: R, beta};
}

assert.equal(curated.length, 13, 'number of built-in states');
const builtIn = new Map();
for (const {id, t, params, file, rng} of curated) {
  assert(params.kernel in CODES.kernel && params.field in CODES.field, `${id}: kernel and field`);
  assertRng(rng, id);
  const occ = latticeFrom(Buffer.from(file.binGzB64, 'base64'), params.L, file.sha256, id);
  assert(occ.every(count => count >= 0), `${id}: a channel has a negative count`);
  builtIn.set(id, {id, L: params.L, t, occ, rng: Uint32Array.from(rng), settings: settingsOf(params), params});
}
assert.equal(builtIn.size, curated.length, 'the built-in states have different ids');
pass(`${builtIn.size} built-in states: lattice sizes, SHA-256, generator states and settings`);

assert(glue.includes('_lgca_set_interaction_range'), 'the engine has no adjustable interaction range');
const trimmed = text => text.replace(/^\n+|\n+$/g, '');
if (existsSync(LAB)) {
  assert.equal(sha256(trimmed(glue)), sha256(trimmed(scriptBlock(readFileSync(LAB, 'utf8'), 'wasmEngine', LAB))),
    'the Viewer and the Lab have different engines');
  pass('the engine is the Lab\'s, byte for byte');
} else console.log('SKIP comparison with the Lab\'s engine: lgca-lab.html is not in this folder');
if (existsSync(WORKER))
  assert.equal(trimmed(workerSource), trimmed(readFileSync(WORKER, 'utf8')),
    'the page has another version of live_worker.js: rebuild it with build_viewer.py');

/* ---------- 2. continuing from a checkpoint made here, and from the built-in ones ---------- */

const direct = await Direct.load();
const encounter = builtIn.get('encounter-a0.8-L90');
assert.equal(encounter.t, 0);
assertSame(direct.create(encounter.L, encounter.settings, encounter.params.seed, encounter.params.dens).state(), encounter,
  'the random start is the engine\'s own initial fill');

/* The states of the encounter run at the steps used below, from the engine alone. */
const SEPARATE = [424, 430], JOINED = [425, 426, 427, 428, 429];
const reference = new Map();
direct.restore(encounter);
for (const t of [99, 100, 169, 170, 174, 175, 424, ...JOINED, 430]) reference.set(t, direct.runTo(t));

{
  const player = new Player();
  const ready = await player.load({...encounter, ...reference.get(100)});
  assert.deepEqual([ready.kind, ready.t0], ['exact', 100]);
  assertSame(await player.seek(430), reference.get(430), 'checkpoint at 100, continued to 430');
  player.close();
  pass('a checkpoint at t = 100, loaded with another seed, reaches the uninterrupted run at t = 430');
}
{
  const player = new Player(true), late = [...builtIn.values()].filter(state => state.t > 0);
  for (const state of late) {
    const expected = direct.restore(state).runTo(state.t + 25);
    const ready = await player.load(state);
    assert.deepEqual([ready.kind, ready.t0], ['exact', state.t]);
    assertSame(await player.seek(state.t + 25), expected, `${state.id}, 25 steps on`);
  }
  player.close();
  pass(`${late.length} saved built-in states (t = ${Math.min(...late.map(s => s.t)).toLocaleString('en')} to `
    + `${Math.max(...late.map(s => s.t)).toLocaleString('en')}), 25 steps on, equal the engine called directly`);
}

/* ---------- 3. from one checkpoint of a saved run to a later one ---------- */

if (existsSync(RUNS)) {
  let pairs = 0;
  for (const run of ['size/both-L90-a0-d0.4-seed12345', 'side-a0.8/both-L90-a0.8-d0.4-seed12345', 'size/both-L90-a1-d0.4-seed12345']) {
    const {job, snaps} = JSON.parse(readFileSync(join(RUNS, run, 'trace.json'), 'utf8'));
    const settings = {model: 'boson', kernel: 'power', alpha: job.alpha, field: job.field, align: 'polar',
      range: job.interactionRange ?? -1, beta: job.sens};      // -1: the range that goes with the field
    const saved = t => {
      const snap = snaps.find(s => s.t === t);
      assert(snap, `${run} has no checkpoint at t = ${t}`);
      assertRng(snap.rng, `${run}, t = ${t}`);
      return {L: job.size, t, rng: snap.rng, settings, sha: snap.sha256,
        occ: latticeFrom(readFileSync(join(RUNS, run, `state-t${t}.bin.gz`)), job.size, snap.sha256, `${run}, t = ${t}`)};
    };
    for (const [from, to] of [[100, 500], [500, 1000]]) {
      const player = new Player(), end = saved(to), what = `${run}, ${from} to ${to}`;
      await player.load(saved(from));
      const frame = await player.seek(to);
      assert.equal(hashOf(frame.occ), end.sha, `${what}: SHA-256 in trace.json`);
      assert(bytesOf(frame.occ).equals(bytesOf(end.occ)), `${what}: saved lattice`);
      assertSame(frame, end, what);
      player.close();
      console.log(`     ${what}: lattice and generator state equal the saved ones`);
      pairs++;
    }
  }
  pass(`${pairs} pairs of checkpoints of saved runs`);
} else console.log('SKIP pairs of checkpoints of saved runs: runs/ is not in this checkout');

/* ---------- 4. two piles meet: one island at steps 425 to 429, and the pile followed ---------- */

const L = encounter.L, siteAt = (i, j) => j * L + i;
const FOLLOWED = new Map([[424, 54], [425, 53], [426, 52], [427, 51], [428, 50], [429, 49], [430, 48]]);   // t -> i; j = 23

function assertFollowed(frame, what) {
  const {t, track, occ} = frame;
  assert.deepEqual(track, {site: siteAt(FOLLOWED.get(t), 23), lost: false}, `${what}: the pile followed at t = ${t}`);
  assert.equal(particlesAt(occ, track.site), 254, `${what}: its particles at t = ${t}`);
}

function assertIslands({t, occ}) {
  const islands = islandsOf(occ, L), pile = siteAt(FOLLOWED.get(t), 23);
  const small = islands.find(island => island.sites.has(pile));
  if (SEPARATE.includes(t)) {
    assert.deepEqual([islands[0].mass, islands[0].nmax], [t === 424 ? 4761 : 4762, 946], `large island at t = ${t}`);
    assert.deepEqual([small.mass, small.nmax, small.peak], [1948, 254, [FOLLOWED.get(t), 23]], `small island at t = ${t}`);
    if (t === 424) assert.deepEqual(islands[0].peak, [49, 19], 'peak of the large island at t = 424');
  } else {
    assert.equal(small, islands[0], `one island at t = ${t}`);
    assert(small.mass === 6709 || small.mass === 6710, `mass ${small.mass} at t = ${t}`);
    assert.equal(small.nmax, 946, `peak at t = ${t}`);
  }
}

const player = new Player();
const {bufferSteps} = await player.load(encounter);
assert.equal(bufferSteps, 256);
const forward = new Map();
{
  const start = await player.seek(424);
  assertSame(start, reference.get(424), 'the encounter');
  assertIslands(start);
  player.setTrack(siteAt(54, 23));
  for (const t of [...JOINED, 430]) {
    const frame = await costing(1, `step to ${t}`, () => player.step(1));
    assertSame(frame, reference.get(t), 'the encounter');
    assertIslands(frame);
    assertFollowed(frame, 'forward');
    forward.set(t, frame);
  }
  pass('the encounter: two islands at t = 424, one at 425 to 429, two at 430; the pile of 254 is followed throughout');
}

{
  /* A pile named in a list made at t = 424, picked when that step is no longer in memory, is
     the pile followed since then. */
  const site = siteAt(54, 23), follow = {cmd: 'setTrack', site, t: 424}, tracks = [];
  for (const listed of [false, true]) {
    const other = new Player();
    await other.load(encounter);
    await other.seek(424);
    other.port.postMessage(listed ? {cmd: 'setList', name: 'list', t: 424, sites: [siteAt(49, 19), site]} : follow);
    await other.seek(424 + 2 * bufferSteps);
    if (listed) other.port.postMessage(follow);
    tracks.push((await other.step(1)).track);
    other.close();
  }
  assert(!tracks[0].lost);
  assert.deepEqual(tracks[1], tracks[0], 'a pile picked from an old list');
  pass(`a pile picked from a list ${2 * bufferSteps} steps old is the one listed`);
}

/* ---------- 5. going back, repeating, cancelling ---------- */

for (let t = 429; t >= 424; t--) {
  const frame = await costing(0, `back to ${t}`, () => player.step(-1));
  assertSame(frame, reference.get(t), 'stepping back');
  assertFollowed(frame, 'stepping back');
}
pass('six steps back from t = 430: same lattices, generator states and pile, from memory');

{
  /* At t = 430 the last 256 states, 175 to 430, are at hand. An earlier one is computed
     again from the checkpoint, which also leaves the states before it at hand. */
  assertSame(await player.seek(430), reference.get(430), 'forward again');
  for (const t of [100, 170]) {
    assertSame(await costing(t, `seek ${t}`, () => player.seek(t)), reference.get(t), 'computed again');
    assertSame(await costing(0, `back to ${t - 1}`, () => player.step(-1)), reference.get(t - 1), 'one step further back');
    assertSame(await player.seek(430), reference.get(430), 'forward again');
  }
  assertSame(await costing(0, 'seek 175', () => player.seek(175)), reference.get(175), 'the oldest state at hand');
  assertSame(await costing(174, 'back to 174', () => player.step(-1)), reference.get(174), 'one step past the states at hand');
  const start = await costing(0, 'seek 0', () => player.seek(0));
  assertSame(start, encounter, 'the checkpoint');
  pass('states no longer in memory (t = 170, 174, 100) are computed again from the checkpoint, and are the same');
}

{
  /* Saved without its generator state: a new random sequence, but always the same one. */
  const state = {...builtIn.get('escape-a0.8-L90'), rng: null}, ends = [];
  for (const seed of [12345, 12345, null, null]) {
    const other = new Player();
    if (ends.length % 2) { await other.load(encounter); await other.seek(10); }   // what ran before must not matter
    assert.equal((await other.load(state, {seed})).kind, 'random');
    const end = await other.seek(state.t + 20);
    await other.seek(state.t);
    assertSame(await other.seek(state.t + 20), end, 'a second time from the checkpoint');
    assert.equal(end.kind, 'random');
    ends.push(end);
    other.close();
  }
  assertSame(ends[1], ends[0], 'two loads without a generator state');
  assertSame(ends[3], ends[2], 'two loads without a generator state or a seed');
  assert.notEqual(hashOf(ends[0].occ), hashOf(direct.restore(builtIn.get(state.id)).runTo(state.t + 20).occ),
    'without its generator state a run cannot be continued exactly');
  pass('a checkpoint without its generator state continues the same way at every load');
}

{
  /* Stopping a seek forward: the frame is the step reached, and belongs to the pause. */
  let from = player.events.length;
  const far = player.send('seek', {t: 10_000_000});
  await player.until(e => e.ev === 'progress' && e.gen === far, 'progress of a long seek');
  const stopped = await player.pause();
  assert(stopped.t > 0 && stopped.t < 10_000_000, `stopped at ${stopped.t}`);
  assertSame(stopped, direct.restore(encounter).runTo(stopped.t), 'a seek stopped on the way');
  await pause(60);
  let heard = player.events.slice(from);
  assert.equal(heard.filter(e => e.ev === 'frame').length, 1, 'one frame answers the pause, none the seek');
  assert.equal(heard.at(-1), stopped, 'nothing follows the pause');

  /* Stopping a seek backward: the state shown before it, with its pile. */
  assertSame(await player.seek(430), reference.get(430), 'back to 430');
  const shown = await player.seek(4000);
  player.setTrack(siteAt(10, 10));
  const {track} = await player.step(1);
  const before = stepsRun;
  player.send('seek', {t: 3000});
  const returned = await player.pause();
  assert(stepsRun > before && stepsRun - before < 3000, 'the seek had started and was not finished');
  assert.deepEqual(returned.track, track);
  assertSame(await player.step(-1), shown, 'a seek backward stopped on the way');
  pass('pause stops a seek under way: forward at the step reached, backward at the state shown before');

  /* A later seek replaces an earlier one; a step waits for the seek before it. */
  await player.seek(0);
  from = player.events.length;
  player.send('seek', {t: 9_000_000});
  const kept = player.send('seek', {t: 429}), next = player.send('step', {delta: 1});
  assertSame(await player.settled(next, 'step after a seek'), reference.get(430), 'a step sent during a seek');
  heard = player.events.slice(from).filter(e => e.ev === 'frame');
  assert.deepEqual(heard.map(e => [e.gen, e.t]), [[kept, 429], [next, 430]], 'frames after a replaced seek');

  /* Playing: no more frames than buffers until one is given back, each under the gen of the
     play; none after the pause that ends it. Loading makes all three buffers free. */
  await player.load(encounter);
  from = player.events.length;
  const playing = player.send('play', {speed: 'max'});
  const frames = () => player.events.slice(from).filter(e => e.ev === 'frame' && !e.settled);
  await player.until(() => frames().length === 3, 'three play frames');
  await pause(60);
  assert.equal(frames().length, 3, 'play frames without a free buffer');
  const [first] = frames(), {t, rng} = first;
  assert.equal(rng, undefined, 'a play frame carries no generator state');
  assert.equal(hashOf(first.occ), hashOf(direct.restore(encounter).runTo(t).occ), `play frame at t = ${t}`);
  player.port.postMessage({cmd: 'recycle', buffer: first.occ.buffer}, [first.occ.buffer]);
  await player.until(() => frames().length === 4, 'a play frame in the buffer given back');
  const end = await player.pause();
  await pause(60);
  heard = player.events.slice(from);
  assert(frames().every(e => e.gen === playing && e.t <= end.t) && end.gen > playing);
  assert.equal(heard.at(-1), end, 'nothing follows the pause');
  assertSame(end, direct.restore(encounter).runTo(end.t), 'the end of a play');
  pass('every reply belongs to its command: nothing arrives for a replaced seek or after a pause');
}
player.close();

console.log('All viewer continuation checks passed.');
