/* Compute a new 0p alignment with the selected interval as query.
 * Keep the unrotated, full-chain environments for the 55 structural features.
 * Only the selected rows enter local alignment and query composition bias. */
'use strict';
const alphabet='ARNDCQEGHILKMFPSTWYV', maxChain=2699;
async function createAligner(bytes) {
  const unsupported=()=>{throw Error('Unsupported WASI operation');};
  const {instance}=await WebAssembly.instantiate(bytes,{wasi_snapshot_preview1:{
    fd_close:unsupported,fd_seek:unsupported,fd_write:unsupported,poll_oneoff:unsupported
  }});
  const w=instance.exports;
  w._initialize();
  return ({chains,first,last,side})=>{
    if (![0,1].includes(side) || chains.length!==2 || !Number.isInteger(first) || !Number.isInteger(last) ||
        first<0 || last<first || last>=chains[side].seq.length) throw Error('Invalid selection');
    const blocks=[];
    const alloc=size=>{
      const p=w.malloc(size);
      if (!p) throw Error('Out of memory');
      blocks.push(p);return p;
    };
    function store({seq,ca}) {
      const n=seq.length;
      if (!n || n>maxChain || ca.length!==3*n) throw Error('Invalid chain');
      const coords=alloc(n*12), aa=alloc(n);
      const x=new Float32Array(w.memory.buffer,coords,3*n), residues=new Uint8Array(w.memory.buffer,aa,n);
      for (let i=0;i<n;i++) {
        const letter=alphabet.indexOf(seq[i]);
        if (letter<0) throw Error('Unrecognized residue');
        residues[i]=letter;
        for (let c=0;c<3;c++) {
          const u=ca[3*i+c];
          if (!Number.isFinite(u) || Math.abs(u)>100000) throw Error('Invalid coordinates');
          x[c*n+i]=u;
        }
      }
      return [coords,aa,n];
    }
    try {
      const query=store(chains[side]), target=store(chains[1-side]);
      const capacity=Math.min(last-first+1,target[2]);
      const ptr=alloc(4*capacity);
      const n=w.align_region(...query,first,last,...target,ptr);
      if (n<0 || n>capacity) throw Error('Invalid alignment length');
      const path=new Int16Array(w.memory.buffer,ptr,2*n);
      const pairs=[];
      for (let k=0;k<n;k++) {
        const i=path[2*k],j=path[2*k+1];
        if (i<first || i>last || j<0 || j>=target[2] ||
            (k && (i<=path[2*k-2] || j<=path[2*k-1]))) throw Error('Invalid traceback');
        pairs.push(side?[j,i]:[i,j]);
      }
      return pairs;
    } finally {
      for (const p of blocks) w.free(p);
    }
  };
}

let aligner;
self.onmessage=async({data})=>{
  try {
    aligner ||= createAligner(data.bytes || await (await fetch('region.wasm')).arrayBuffer());
    const align=await aligner;
    self.postMessage({id:data.id,pairs:align(data)});
  } catch {
    aligner=null;
    self.postMessage({id:data.id,error:true});
  }
};

