// Offline regression test. No server, training data or model files required.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import vm from 'node:vm';
const source=n=>readFileSync(new URL('../../static/'+n,import.meta.url));
const self={};
vm.runInNewContext(source('region-worker.js').toString(),{self,WebAssembly});
const seq='ARNDCQEGHILKMFPSTWYV'.repeat(5);
const ca=Array.from(seq,(_,k)=>[2.3*Math.cos(k*1.7),2.3*Math.sin(k*1.7),1.5*k]).flat();
const chains=[{seq,ca},{seq,ca}];
function dispatch(data){
  return new Promise(resolve=>{
    self.postMessage=value=>resolve(JSON.parse(JSON.stringify(value)));
    self.onmessage({data:{chains,first:23,last:67,side:0,...data}});
  });
}
for (const side of [0,1]){
  const answer=await dispatch({side,bytes:source('region.wasm')});
  assert.ok(answer.pairs?.length>=8);
  assert.ok(answer.pairs.every(p=>p[side]>=23&&p[side]<=67));
  assert.ok(answer.pairs.every(([a,b],k,rows)=>!k||a>rows[k-1][0]&&b>rows[k-1][1]));
}
for(const bad of [{side:2},{first:-1},{last:seq.length},{first:69},{chains:[{seq:'X'+seq.slice(1),ca},chains[1]]}]){
  assert.ok((await dispatch({...bad,bytes:source('region.wasm')})).error);
}
console.log('Region aligner passed both directions, bounds and residue checks');
