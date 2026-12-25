/* Run the unchanged interval checker and capture its exact public and export results. */
'use strict';
const fs=require('fs'),path=require('path');
const [input,fixtures,filename]=process.argv.slice(2);
const api=require(path.resolve(input));
const {cases}=JSON.parse(fs.readFileSync(fixtures,'utf8'));
const repr=x=>x==null?null:x.n.toString()+'/'+x.d.toString();
const exportTry=fn=>{try{return {ok:true,text:fn()}}catch(e){return {ok:false,reason:e.message}}};
const rows=[];
for(const item of cases){
 const out={id:item.id};rows.push(out);
 try{
  const cfg=item.cfg;
  if(item.example>=0){
   const a=api.examples[item.example];
   if(a.raw!==item.raw||['a','b','A','V'].some(k=>String(a[k])!==cfg[k])||((item.id==='turn_20'||item.example>0)&&a.B!==cfg.B))throw Error('Built-in changed.');
  }
  const s=api.solve(item.raw,cfg);
  out.R=repr(s.R);out.D=repr(s.model.D);out.decision=s.decision;
  out.samples=s.samples.map(p=>[repr(p.d),repr(p.r)]);
  out.hard=s.hard?repr(s.hard.d):null;
  out.shared_reason=s.model.reason?.type||'';
  out.exact_world=s.model.events.map(p=>[repr(p.t),repr(p.g),repr(p.x),repr(p.error),p.pin]);
  out.world=exportTry(()=>api.worldCSV(s));
  const mid=s.z.a.plus(s.z.b).over(new api.F(2n));
  out.full=[s.z.a,mid,s.z.b].map(d=>{
   const a=exportTry(()=>api.fullCSV(s,d));
   a.d=repr(d);
   if(a.ok)a.exact=api.bake(s,d).events.map(p=>[repr(p.t),repr(p.h),repr(p.g),repr(p.y),repr(p.x),repr(p.error),p.pin]);
   return a;
  });
 }catch(e){out.exception=e.message}
}
fs.writeFileSync(filename,JSON.stringify(rows,null,2)+'\n',{flag:'wx'});
console.log(JSON.stringify({settings:rows.length,exceptions:rows.filter(x=>x.exception).map(x=>x.id),
 shared:rows.filter(x=>x.world?.ok).length,full:rows.reduce((n,x)=>n+(x.full||[]).filter(f=>f.ok).length,0)}));
