/* Read the actual exported decimal text as fractions before download.
   This is a serialization check. It never alters a solver result or tolerance. */
(function(root){
'use strict';
const api=typeof module!=='undefined'&&module.exports?require('./interval.js'):root.GazeInterval;
const {F,zero}=api,thousand=new F(1000n);
function decimal(raw){
 if(!/^-?\d+(\.\d{1,12})?$/.test(raw))throw Error('Bad decimal field.');
 const [a,b='']=raw.split('.');
 return new F(BigInt(a+b),10n**BigInt(b.length));
}
function check(result,d=null){
 const pose=d!==null,{model,z}=result;
 if(!model.D||model.over)throw Error('No export for these limits.');
 const csv=pose?api.fullCSV(result,d):api.worldCSV(result);
 const events=pose?api.bake(result,d).events:model.events;
 const fields=pose?['t','h','g','y','x','error','pin']:['t','g','x','error','pin'];
 const lines=csv.trim().split(/\r?\n/).slice(1);
 if(lines.length!==events.length)throw Error('Missing export rows.');
 const excess={cap:zero,pin:zero,angle:zero,speed:zero,composedCap:zero,composedPin:zero,
  derivedAngle:zero,derivedSpeed:zero,sum:zero,errorColumn:zero};
 const note=(k,x)=>{if(x.cmp(excess[k])>0)excess[k]=x};
 let prev=null,rounded=false;
 for(let i=0;i<lines.length;i++){
  const e=events[i],r=lines[i].split(',').map(decimal),p={};
  if(r.length!==fields.length)throw Error('Missing export columns.');
  fields.forEach((key,n)=>{
   p[key]=r[n];
   if(key==='pin'){if(Number(r[n].n)!==e.pin||r[n].d!==1n)throw Error('Pin changed.')}
   else if(r[n].cmp(e[key]))rounded=true;
  });
  if(p.t.cmp(e.t))throw Error('Key time changed. Preserve the exact decision file.');
  const dt=prev?p.t.minus(prev.t):null;
  if(dt&&dt.n<=0n)throw Error('Key times were merged.');
  const w=p.x.minus(e.g).abs();
  note('cap',w.minus(z.B));if(e.pin)note('pin',w);
  note('errorColumn',p.error.minus(p.x).plus(p.g).abs());
  if(pose){
   p.derived=p.x.minus(p.h);
   const sum=p.h.plus(p.y),delta=sum.minus(e.g).abs();
   note('sum',sum.minus(p.x).abs());
   note('angle',p.y.abs().minus(z.A));note('derivedAngle',p.derived.abs().minus(z.A));
   note('composedCap',delta.minus(z.B));if(e.pin)note('composedPin',delta);
   if(prev){
    const speed=k=>p[k].minus(prev[k]).abs().over(dt).minus(z.V).times(thousand);
    note('speed',speed('y'));note('derivedSpeed',speed('derived'));
   }
  }else{
   note('angle',e.low.minus(p.x));note('angle',p.x.minus(e.high));
   if(prev){
    const slope=p.x.minus(prev.x).over(dt);
    note('speed',e.p.minus(slope).times(thousand));note('speed',slope.minus(e.q).times(thousand));
   }
  }
  prev=p;
 }
 const has=keys=>keys.some(k=>excess[k].n>0n);
 const direct=has(['cap','pin','angle','speed']);
 const reconstructed=has(['composedCap','composedPin','derivedAngle','derivedSpeed']);
 return {csv,rounded,direct,reconstructed,flag:direct||reconstructed,inconsistent:has(['sum','errorColumn']),excess};
}
const mod={check};
if(typeof module!=='undefined'&&module.exports)module.exports=mod;else root.GazeTransfer=mod;
})(globalThis);
