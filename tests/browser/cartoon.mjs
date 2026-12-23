// Run from the repository root with node tests/browser/cartoon.mjs
import fs from 'node:fs';
import assert from 'node:assert/strict';
import vm from 'node:vm';
const source=fs.readFileSync(process.argv[2]||'static/ribbon.js','utf8');
const mesh=vm.runInNewContext(source+'\n;atlasCartoon');
const trace=Array.from({length:12},(_,i)=>[3.8*i,0,0]);
const geo=mesh(trace,[],'CCEEEEEECCCC');
function radius(m,i) {
 const k=i*m.steps*m.sides*7;
 return Math.hypot(...[0,1,2].map(t=>m.vertices[k+t]-m.vertices[k+m.sides/2*7+t]))/2;
}
assert.ok(radius(geo,6)>radius(geo,4) && radius(geo,7)<.2 && radius(geo,8)<.4,'arrows point to the C terminus');
assert.equal(mesh(trace,[]).ss,'C'.repeat(12),'isolated extension has no sheet partner');
assert.equal(mesh(trace,[],'HHE').known,false);
assert.equal(mesh(trace,[],'-------------').known,false);
const helix=Array.from({length:12},(_,i)=>[2.3*Math.cos(i*Math.PI/1.8),2.3*Math.sin(i*Math.PI/1.8),i*1.5]);
assert.equal(mesh(helix,[]).ss,'H'.repeat(12));
assert.ok(radius(mesh(helix,[]),4)>1.5);
const split=mesh(helix,[4]);
assert.ok(split.ss.startsWith('CCCC'),'no window can span the break');
function check(m,n,expectedCuts) {
 const {indices,vertices,count,steps,sides,rings}=m;
 assert.equal(count,(n-1-expectedCuts.length)*steps*sides*6);
 assert.equal(count,indices.length);
 assert.equal(vertices.length,7*rings*sides);
 assert.ok(vertices.every(Number.isFinite));
 for(let i=0;i<count;i+=3) {
   const p=indices[i],q=indices[i+2];
   const a=vertices[p*7+6], b=vertices[q*7+6];
   assert.ok(p<rings*sides && q<rings*sides && b>=a && b-a<.26);
   for(const cut of expectedCuts)assert.ok(b<=cut-1||a>=cut);
 }
 for(let i=0;i<vertices.length;i+=7) {
   if(vertices[i+6]===0 && i>=sides*7)continue; // unused gap rings
   assert.ok(Math.abs(Math.hypot(vertices[i+3],vertices[i+4],vertices[i+5])-1)<1e-5);
 }
}
check(split,12,[4]);
check(geo,12,[]);
check(mesh([[0,0,0],[1,0,0],[1,0,0],[4.8,0,0]]),4,[1,2]);
console.log('Cartoon geometry and gap tests passed');
