// Run with node tests/browser/regions.mjs. No browser or atlas data needed.
import {readFileSync} from 'node:fs';
import {runInNewContext} from 'node:vm';
import assert from 'node:assert/strict';
const source=readFileSync(new URL('../../static/correspondence.js',import.meta.url),'utf8');
const pairColumns=runInNewContext(source+'\n;pairColumns');
const plain=x=>JSON.parse(JSON.stringify(x));
function makeFit(qLen,tLen,pairs,ids) {
  const a=new Int32Array(qLen).fill(-1);
  const b=new Int32Array(ids?.length ?? tLen).fill(-1);
  const observed=ids?new Int32Array(tLen).fill(-1):null;
  ids?.forEach((n,k)=>{observed[n-1]=k;});
  for(const [x,y] of pairs) {a[x]=y;b[y]=x;}
  return {a,b,observed,j:{pairs,b:{author_numbers:ids}}};
}
function check(fit) {
  const {lengths,columns,lookup,runs}=pairColumns(fit);
  const expected=fit.j.pairs.map(([x,y])=>[x,fit.j.b.author_numbers?fit.j.b.author_numbers[y]-1:y]);
  assert.equal(columns.length,lengths[0]+lengths[1]-expected.length);
  assert.deepEqual(plain(columns.filter(c=>c.every(v=>v>=0))),expected);
  const path=[];
  let last;
  for(const r of runs) {
    assert.ok(r.n>=1);
    if(last)assert.ok(last[0]+1<r.q || last[1]+1<r.t);
    for(let i=0;i<r.n;i++) path.push([r.q+i,r.t+i]);
    last=path.at(-1);
  }
  assert.deepEqual(path,expected);
  for(const s of [0,1]) {
    let pos=0;
    for(const [c,col] of columns.entries()) {
      assert.ok(col.some(x=>x>=0));
      if(col[s]<0)continue;
      assert.equal(lookup[s][pos],c);
      assert.equal(col[s],pos++);
    }
    assert.equal(pos,lengths[s]);
  }
  return plain(runs);
}
// Simultaneous insertions, an internal unresolved stretch and a trailing gap.
assert.deepEqual(check(makeFit(9,11,[[0,0],[1,1],[2,2],[5,5],[6,6]],[1,2,5,6,7,8,9])),[
  {q:0,t:0,n:2},{q:2,t:4,n:1},{q:5,t:7,n:2}
]);
check(makeFit(56,16,[]));
check(makeFit(1,1,[[0,0]]));
for(const pairs of [[[1,3],[3,1]],[[0,1],[0,2]],[[2,1],[3,1]],[[1,5]],[[3,0],[1,2]],[[1.6,2]]])
  assert.throws(()=>pairColumns(makeFit(4,4,pairs)),/Unordered/);
let x=7;
const random=()=>((x=Math.imul(x,1664525)+1013904223>>>0)/4294967296);
for(let n=0;n<250;n++) {
  const a=1+Math.floor(1e3*random()),b=1+Math.floor(1e3*random()),pairs=[];
  const ids=Array.from({length:b},(_,i)=>i+1).filter(()=>random()>.09);
  for(let i=0,j=0;i<a && j<ids.length;){
    if(random()<.52) pairs.push([i++,j++]);
    else if(random()<.5)i++;
    else j++;
  }
  check(makeFit(a,b,pairs,ids));
  check(makeFit(a,b,pairs));
}
console.log('Sequence columns and consecutive blocks agree for 503 paths. Invalid alignments rejected.');
