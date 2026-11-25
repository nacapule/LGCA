#!/usr/bin/env node
// Independent hex-range geometry, legacy trajectories, native/Wasm/JS agreement,
// normalization endpoints, conservation and live range changes. No browser required.
import assert from 'node:assert/strict';
import {execFileSync} from 'node:child_process';
import {readFileSync, writeFileSync, mkdtempSync, rmSync} from 'node:fs';
import {tmpdir} from 'node:os';
import {dirname, join} from 'node:path';
import {fileURLToPath} from 'node:url';
import {createRequire} from 'node:module';

const here=dirname(fileURLToPath(import.meta.url)), root=dirname(here);
const html=readFileSync(join(here,'lgca-lab.html'),'utf8');
const block=id=>html.match(new RegExp(`<script id="${id}"[^>]*>([\\s\\S]*?)</script>`))[1];
const {LGCA,JP,JN,WasmSim,loadWasmEngine}=new Function(block('engineSrc')+'\n'+block('workerSrc')+'\nreturn {LGCA,JP,JN,WasmSim,loadWasmEngine};')();
globalThis.require=createRequire(import.meta.url);
globalThis.__dirname=here;
globalThis.__filename=join(here,'lgca-lab.html');
const wasm=await loadWasmEngine(block('wasmEngine'));
const temp=mkdtempSync(join(tmpdir(),'lgca-range-'));

// A native probe uses the real engine, including its private collision probability
// routine. Deterministic occupancies let geometry be checked independently of sampling.
const cpp=String.raw`
#include "lgca_engine.hpp"
#include <algorithm>
#include <cstdlib>
#include <iomanip>
#include <iostream>
namespace lgca { struct LgcaProbe {
    static void cdf(const Lgca& s,int i,int j,double sens,double* out) {
        int n=0; for(int k=0;k<6;k++) n+=s.occ()[((j*s.W()+i)*6)+k];
        s.collision_cdf(i,j,n,sens,out);
    }
}; }
int main(int argc,char** v) {
    if(argc!=13) return 2;
    lgca::Params p;
    p.W=std::atoi(v[2]); p.H=std::atoi(v[3]); p.dens=std::atof(v[4]); p.seed=424242;
    p.model=std::atoi(v[5])?lgca::Model::Boson:lgca::Model::Fermion;
    p.kernel=static_cast<lgca::Kernel>(std::atoi(v[6])); p.alpha=std::atof(v[7]);
    p.boson_field=static_cast<lgca::BosonField>(std::atoi(v[8]));
    p.boson_align=static_cast<lgca::BosonAlign>(std::atoi(v[9]));
    p.interaction_range=std::atoi(v[10]);
    const int steps=std::atoi(v[11]); const double sens=std::atof(v[12]);
    lgca::Lgca s(p); std::cout<<std::setprecision(17);
    if(v[1][0]=='f') {
        for(std::size_t q=0;q<s.cell_count();q++) s.occ()[q]=(q*17+q/6*3+5)%11;
        for(const auto pos: {std::pair<int,int>{0,0},{p.W-1,p.H-1},{p.W/2,p.H/2}}) {
            double cdf[6]; lgca::LgcaProbe::cdf(s,pos.first,pos.second,sens,cdf);
            for(double x:cdf) std::cout<<x<<' '; std::cout<<'\n';
        }
    } else for(int t=1;t<=steps;t++) {
        s.step(sens);
        if(t%50==0 || t==steps) {
            std::cout<<t<<' '; uint32_t rng[33];s.get_rng_state(rng);
            for(auto x:rng) std::cout<<x<<' ';
            for(std::size_t q=0;q<s.cell_count();q++) std::cout<<s.occ()[q]<<' ';
            std::cout<<'\n';
        }
    }
}
`;
writeFileSync(join(temp,'probe.cpp'),cpp);
execFileSync('c++',['-std=c++17','-O2','-ffp-contract=off','-I',join(root,'native'),join(temp,'probe.cpp'),join(root,'native/lgca_engine.cpp'),'-o',join(temp,'probe')]);
const base={model:'boson',W:23,H:19,dens:0.4,seed:424242,kernel:'power',alpha:0.8,bosonField:'both',bosonAlign:'polar'};
function native(mode,o,steps=1,sens=6){
  return execFileSync(join(temp,'probe'),[mode,o.W,o.H,o.dens,o.model==='boson'?1:0,
    {sum:0,avg:1,power:2}[o.kernel],o.alpha,{site:0,neigh:1,both:2}[o.bosonField],
    o.bosonAlign==='polar'?1:0,o.interactionRange??-1,steps,sens].map(String),{encoding:'utf8',maxBuffer:32e6})
    .trim().split('\n').map(line=>line.trim().split(/\s+/).map(Number));
}
// Breadth-first traversal on the finite periodic graph, not the offset formula used
// by the engines. Each visited physical site contributes once.
function neighborhood(W,H,i,j,r){
  const visited=new Set([j*W+i]), queue=[[i,j,0]];
  for(let p=0;p<queue.length;p++){
    const [x,y,d]=queue[p]; if(d===r) continue;
    for(const [dx,dy] of [[1,0],[1,-1],[0,-1],[-1,0],[-1,1],[0,1]]){
      const xx=(x+dx+W)%W,yy=(y+dy+H)%H,key=yy*W+xx;
      if(!visited.has(key)){visited.add(key);queue.push([xx,yy,d+1]);}
    }
  }
  return visited;
}
function same(a,b,label){
  assert.deepEqual(Array.from(a.occ),Array.from(b.occ),label+' lattice');
  assert.deepEqual(Array.from(a.rng.getState()),Array.from(b.rng.getState()),label+' RNG');
}
try {
  let geometry=0;
  for(const [W,H] of [[23,19],[11,7],[4,5]]) for(let r=0;r<=9;r++) for(const align of ['polar','nematic']){
    const o={...base,W,H,dens:0,interactionRange:r,bosonAlign:align};
    const sim=new LGCA(o), nativeCdf=native('field',o,1,0.3);
    for(let q=0;q<sim.occ.length;q++) sim.occ[q]=(q*17+Math.floor(q/6)*3+5)%11;
    let row=0;
    for(const [i,j] of [[0,0],[W-1,H-1],[Math.floor(W/2),Math.floor(H/2)]]){
      const sites=neighborhood(W,H,i,j,r),m=Array(6).fill(0),J=align==='polar'?JP:JN;
      if(W===23) assert.equal(sites.size,1+3*r*(r+1));
      for(const site of sites) for(let k=0;k<6;k++) m[k]+=sim.occ[site*6+k];
      const M=m.reduce((a,b)=>a+b,0),weights=Array.from({length:6},(_,c)=>0.3*m.reduce((s,n,k)=>s+n*J[k][c],0));
      const mx=Math.max(...weights),w=weights.map(x=>Math.exp((x-mx)/M**o.alpha)),z=w.reduce((a,b)=>a+b,0);
      let cum=0; const expected=w.map(x=>(cum+=x/z));
      const n=sim.occ.slice((j*W+i)*6,(j*W+i+1)*6).reduce((a,b)=>a+b,0);
      sim.collideBoson(i,j,0.3,n);
      for(let k=0;k<6;k++){
        assert(Math.abs(sim.prob[k]-expected[k])<2e-13,`JS CDF ${W}x${H} R${r} ${align}`);
        assert(Math.abs(nativeCdf[row][k]-expected[k])<2e-13,`native CDF ${W}x${H} R${r} ${align}`);
      }
      row++;geometry++;
    }
  }
  console.log(`PASS ${geometry} independent BFS neighborhood/CDF checks, including torus overlap`);

  let trajectories=0;
  for(let r=0;r<=9;r++) for(const kernel of ['sum','avg','power']) for(const align of ['polar','nematic']){
    const o={...base,W:13,H:11,kernel,bosonAlign:align,interactionRange:r}, js=new LGCA(o), sim=new WasmSim(wasm,o);
    const nativeState=native('run',o,60);
    const legacy=r<=1?new LGCA({...o,interactionRange:null,bosonField:r===0?'site':'both'}):null;
    for(let t=1;t<=60;t++){
      js.step(6); sim.step(6); same(js,sim,`R${r} ${kernel} ${align} t${t}`);
      if(legacy){legacy.step(6);same(js,legacy,`legacy R${r} t${t}`);}
      if(t===50||t===60){
        const state=nativeState[t===50?0:1];
        assert.deepEqual(state,[t,...js.rng.getState(),...js.occ],`native R${r} ${kernel} ${align} t${t}`);
      }
      assert.equal(js.occ.reduce((a,b)=>a+b,0),js.nuparts);
    }
    sim.destroy();trajectories++;
  }
  console.log(`PASS ${trajectories} native/Wasm/JS trajectories for all ranges, kernels and alignments`);

  // Longer rectangular, dense and high-sensitivity runs, with complete checkpoints.
  for(const o of [
    {...base,W:96,H:60,interactionRange:2},
    {...base,W:17,H:11,dens:2.25,interactionRange:9,bosonAlign:'nematic'},
    {...base,W:96,H:60,dens:0.85,model:'fermion',interactionRange:9},
  ]){
    const js=new LGCA(o),sim=new WasmSim(wasm,o),states=native('run',o,300,12);
    const legacy=o.model==='fermion'?new LGCA({...o,interactionRange:null}):null;
    for(let t=1;t<=300;t++){
      js.step(12);sim.step(12);same(js,sim,`long ${o.model} R${o.interactionRange} t${t}`);
      if(legacy){legacy.step(12);same(js,legacy,'fermion unchanged');}
      if(t%50===0) assert.deepEqual(states[t/50-1],[t,...js.rng.getState(),...js.occ]);
    }
    sim.destroy();
  }
  console.log('PASS 300-step rectangular/dense checkpoints and unchanged fermions');

  const o={...base,W:13,H:11},js=new LGCA(o),sim=new WasmSim(wasm,o);
  for(const r of [2,9,0,1,null,3,undefined]){
    js.interactionRange=r;sim.interactionRange=r;
    js.bosonField='neigh';sim.bosonField='neigh';
    for(let t=0;t<20;t++){js.step(6);sim.step(6);same(js,sim,'range switching');}
  }
  const saved={occ:js.occ.slice(),rng:js.rng.getState(),t:js.t};
  js.interactionRange=4;sim.interactionRange=4;
  for(let t=0;t<20;t++){js.step(6);sim.step(6);}
  const end=js.occ.slice(),endRng=js.rng.getState();
  for(const s of [js,sim]){s.occ.set(saved.occ);s.rng.setState(saved.rng);s.t=saved.t;for(let t=0;t<20;t++)s.step(6);}
  assert.deepEqual(js.occ,end);assert.deepEqual(js.rng.getState(),endRng);same(js,sim,'range replay');
  for(const bad of [-1,10,1.5,NaN,Infinity,'2']) for(const s of [js,sim]){
    const before=s.interactionRange;assert.throws(()=>{s.interactionRange=bad;},RangeError);assert.equal(s.interactionRange,before);
  }
  for(const alpha of [0,1]) for(const r of [0,1,2,9]){
    const a=new LGCA({...o,interactionRange:r,kernel:'power',alpha});
    const b=new LGCA({...o,interactionRange:r,kernel:alpha===0?'sum':'avg'});
    for(let t=0;t<50;t++){a.step(6);b.step(6);same(a,b,'normalization endpoint');}
  }
  sim.destroy();
  console.log('PASS live range changes, legacy clearing, replay, invalid values and normalization endpoints');
  console.log('All interaction-range checks passed.');
} finally {rmSync(temp,{recursive:true,force:true});}
