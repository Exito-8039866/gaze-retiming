/* Offline regression check against the independent CSV readback tables.
   Called by check_interval.py with a temporary directory. */
'use strict';
const fs=require('fs'),path=require('path'),assert=require('node:assert/strict');
const api=require('../docs/interval.js'),guard=require('../docs/transfer.js');
const load=f=>fs.readFileSync(path.join(process.argv[2],f),'utf8');
const [head,...rows]=load('checks/exports.csv').trim().split(/\r?\n/);
const names=head.split(',');
const table=new Map(rows.map(line=>{
 const rec=Object.fromEntries(line.split(',').map((v,i)=>[names[i],v]));
 return [rec.id+':'+rec.export,rec];
}));
let total=0,flags=0,blocked=0,consistency=0;
const keys=['cap_deg','pin_deg','angle_deg','speed_deg_s','local_cap_deg','local_pin_deg','derived_eye_deg','derived_speed_deg_s','sum_deg','error_column_deg'];
for(const item of JSON.parse(load('cases.json')).cases){
 const r=api.solve(item.raw,item.cfg),{a,b}=r.z;
 const middle=a.plus(b).over(new api.F(2n));
 for(const [tag,d] of [['world',null],['first',a],['middle',middle],['last',b]]){
  const key=item.id+':'+tag,exp=table.get(key);
  if(!exp){assert.throws(()=>guard.check(r,d),/No export/);blocked++;continue}
  const got=guard.check(r,d);
  assert.equal(+got.flag,+exp.numeric_recheck,key);
  assert.equal(+got.direct,+exp.direct_excess,key);
  assert.equal(+got.reconstructed,+exp.reconstructed_excess,key);
  assert.equal(+got.inconsistent,+exp.consistency_recheck,key);
  assert.equal(+got.rounded,+(exp.round_max!=='0'),key);
  flags+=+got.flag;consistency+=+got.inconsistent;total++;
  Object.values(got.excess).forEach((v,i)=>{
   const text=String(v.n)+(v.d===1n?'':'/'+String(v.d));
   assert.equal(text,exp[keys[i]],key+' '+keys[i]);
  });
 }
}
assert.deepEqual([total,blocked,flags,consistency],[268,204,92,118]);
console.log({csvRequests:total,blocked,flags,consistency,matchedResiduals:total*keys.length});
