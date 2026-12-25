/* Offline interval checker. No DOM, server or third-party library.
 * Exact rational inputs and decisions. Only the chart and CSV exports round.
 * Single-delay primitives follow shot.html. See Sections 3 and S6 of the paper.
 */
(function(root){
'use strict';
const absI=n=>n<0n?-n:n;
function gcdI(a,b){a=absI(a);b=absI(b);while(b)[a,b]=[b,a%b];return a}
class F{
 constructor(n,d=1n){
  if(!d)throw Error('Zero denominator.');
  if(d<0n){n=-n;d=-d}
  const c=gcdI(n,d);this.n=n/c;this.d=d/c;
 }
 plus(v){return new F(this.n*v.d+this.d*v.n,this.d*v.d)}
 minus(v){return new F(this.n*v.d-this.d*v.n,this.d*v.d)}
 times(v){return new F(this.n*v.n,this.d*v.d)}
 over(v){return new F(this.n*v.d,this.d*v.n)}
 abs(){return this.n<0n?new F(-this.n,this.d):this}
 neg(){return new F(-this.n,this.d)}
 cmp(v){let x=this.n*v.d-this.d*v.n;return x<0n?-1:x>0n?1:0}
 num(){return Number(this.out(15))}
 out(k=12){
  const m=10n**BigInt(k),r=(2n*absI(this.n)*m+this.d)/(2n*this.d);
  const f=(r%m).toString().padStart(k,'0').replace(/0+$/,'');
  return (this.n<0n&&r?'-':'')+String(r/m)+(f&&k?'.'+f:'');
 }
}
const zero=new F(0n),two=new F(2n),thousand=new F(1000n);
const minF=(a,b)=>a.cmp(b)<0?a:b,maxF=(a,b)=>a.cmp(b)>0?a:b;
function numberF(raw,where){
 const t=String(raw).trim();
 if(t.length>44||!/^[-+]?(?:\d+\.?\d*|\.\d+)(?:e[-+]?\d{1,2})?$/i.test(t))throw Error(where+' needs a decimal number.');
 const [p,e='0']=t.toLowerCase().split('e'),x=p.split('.'),digits=BigInt(x.join('')),scale=(x[1]||'').length-Number(e);
 const f=scale>=0?new F(digits,10n**BigInt(scale)):new F(digits*10n**BigInt(-scale));
 if(1000000000n%f.d!==0n||absI(f.n)>1000000000n*f.d)throw Error(where+' accepts at most 9 decimal places and magnitude 1,000,000,000.');
 return f;
}
const inputHeader='time_ms,head_deg,target_deg,pin';
const outputHeader='time_ms,head_deg,target_deg,eye_deg,world_deg,error_deg,pin';
const sampleS1=inputHeader+'\n0,0,0,1\n40,0,0,0\n80,-2.4,0,0\n120,-2.4,9.6,0\n160,-2.4,19.2,0\n1000,-2.4,19.2,1\n';
const sampleConflict=inputHeader+'\n0,0,0,1\n40,0,4,0\n80,0,18,1\n100,0,24,1\n200,0,20,0\n';
function readShot(text){
 const lines=text.trim().split(/\r\n|\r|\n/);
 if(lines.length>10001)throw Error('Use up to 10,000 data rows.');
 const fields=l=>l.split(',').map(v=>v.trim().replace(/^"([^"]*)"$/,'$1').trim());
 if(fields(lines[0]).join(',')!==inputHeader)throw Error('The header must be '+inputHeader+'.');
 const rows=[];
 for(let i=1;i<lines.length;i++){
  if(!lines[i].trim())continue;
  const a=fields(lines[i]),name='Line '+(i+1);
  if(a.length!==4||!['0','1'].includes(a[3]))throw Error(name+' needs four fields and pin 0 or 1.');
  const [t,h,g]=a.slice(0,3).map((s,j)=>numberF(s,name+', '+inputHeader.split(',')[j]));
  if(!rows.length?t.n!==0n:t.cmp(rows[rows.length-1].t)<=0)throw Error(name+' has an invalid time. Start at 0 and increase strictly.');
  rows.push({t,h,g,pin:Number(a[3])});
 }
 if(rows.length<2)throw Error('Provide at least two times, starting at 0 ms.');
 return rows;
}
function sourceCSV(rows){
 return [inputHeader,...rows.map(p=>[p.t.out(),p.h.out(),p.g.out(),p.pin].join(','))].join('\r\n')+'\r\n';
}
function resultCSV(result){
 if(!result||result.hard.length||!result.r)throw Error('A feasible preview is required.');
 return [outputHeader,...result.events.map(p=>[p.t,p.h,p.g,p.y,p.x,p.error].map(x=>x.out()).concat(p.pin).join(','))].join('\r\n')+'\r\n';
}
function options(d,a,v,b){
 const [delay,A,V,B]=[d,a,v,b].map((x,i)=>numberF(x,['Delay','Eye range','Speed','Budget'][i]));
 if([A,V,B].some(x=>x.n<0n))throw Error('Eye range, speed and budget must be nonnegative.');
 return {delay,A,V:V.over(thousand),B};
}
function analyze(rows,settings){
 const {delay,A,V,B}=settings,T=rows[rows.length-1].t;
 const key=t=>t.out(9);
 const original=new Map(rows.map(p=>[key(p.t),p]));
 const times=new Map(rows.map(p=>[key(p.t),p.t]));
 for(const row of rows){
  const td=row.t.plus(delay);
  if(td.n>=0n&&td.cmp(T)<=0)times.set(key(td),td);
 }
 function sampler(field){
  let k=0;
  return t=>{
   if(t.n<=0n)return rows[0][field];
   if(t.cmp(T)>=0)return rows[rows.length-1][field];
   while(rows[k+1].t.cmp(t)<=0)k++;
   const p=rows[k],q=rows[k+1];
   return p[field].plus(q[field].minus(p[field]).times(t.minus(p.t)).over(q.t.minus(p.t)));
  };
 }
 const head=sampler('h'),target=sampler('g');
 const events=Array.from(times.values()).sort((a,b)=>a.cmp(b)).map(t=>{
  const h=head(t.minus(delay)),g=target(t),pin=original.get(key(t))?.pin||0;
  return {t,h,g,pin,c:1-pin,f:g.minus(h),vt:t.times(V)};
 });
 const hard=[],prior=[[null,null],[null,null]];
 let r=zero,witness={type:'zero'},last=null;
 function candidate(v,w){if(v.cmp(r)>0){r=v;witness=w}}
 for(const p of events){
  const excess=p.f.abs().minus(A);
  if(p.pin){
   if(excess.n>0n)hard.push({type:'angle',p,excess});
   if(last){
    const need=p.f.minus(last.f).abs(),can=p.vt.minus(last.vt);
    if(need.cmp(can)>0)hard.push({type:'speed',p,q:last,need,can,excess:need.minus(can)});
   }
   last=p;
  }else if(excess.n>0n)candidate(excess,{type:'angle',p});
  for(let sign=0;sign<2;sign++){
   const z=(sign?p.f.neg():p.f).minus(p.vt);
   for(const b of prior[sign]){
    if(!b)continue;
    const count=p.c+b.p.c;
    if(!count)continue;
    const v=z.minus(b.z);
    if(v.n>0n)candidate(count===2?v.over(two):v,{type:'speed',p,q:b.p,count});
   }
   const old=prior[sign][p.c];
   if(!old||z.cmp(old.z)<0)prior[sign][p.c]={z,p};
  }
 }
 if(hard.length)return {hard,events,settings,r:null};
 // Intersect the bands, then propagate lower and upper speed cones in both directions.
 for(const p of events){
  const b=p.pin?zero:r;
  p.lo=maxF(A.neg(),p.f.minus(b));p.hi=minF(A,p.f.plus(b));
 }
 function pass(i,j){
  const p=events[i],prev=events[j],step=p.vt.minus(prev.vt).abs();
  p.lo=maxF(p.lo,prev.lo.minus(step));p.hi=minF(p.hi,prev.hi.plus(step));
 }
 for(let i=1;i<events.length;i++)pass(i,i-1);
 for(let i=events.length-2;i>=0;i--)pass(i,i+1);
 let peak=zero,prev=null;
 for(const p of events){
  p.y=p.lo.plus(p.hi).over(two);p.x=p.h.plus(p.y);p.error=p.x.minus(p.g);
  if(p.lo.cmp(p.hi)>0||p.y.abs().cmp(A)>0||(p.pin&&p.error.n)||(prev&&p.y.minus(prev.y).abs().cmp(p.vt.minus(prev.vt))>0))throw Error('Internal feasibility check failed. Export blocked.');
  prev=p;peak=maxF(peak,p.error.abs());
 }
 if(peak.cmp(r)!==0)throw Error('Internal peak check failed. Export blocked.');
 return {hard,events,r,settings,witness,over:r.cmp(B)>0};
}

const examples=[
 {id:'turn',name:'A delayed turn',a:'40',b:'80',A:'22',V:'240',B:'2',t:'120',raw:sampleS1},
 {id:'gap',name:'A hidden pin conflict',a:'0',b:'80',A:'22',V:'720',B:'2',t:'80',raw:inputHeader+'\n0,0,0,0\n40,24,0,0\n80,0,0,1\n160,0,0,0\n'},
 {id:'lock',name:'A steady target',a:'0',b:'60',A:'22',V:'240',B:'0',t:'175',raw:inputHeader+'\n0,-6,0,1\n80,-6,0,0\n160,2,0,0\n240,8,0,0\n360,8,0,1\n'}
];
const keyOf=x=>x.n+'/'+x.d;
function knots(times){
 const unique=new Map();
 for(const t of times)unique.set(keyOf(t),t);
 return [...unique.values()].sort((x,y)=>x.cmp(y));
}
function at(rows,field,t){
 if(t.cmp(rows[0].t)<=0)return rows[0][field];
 let i=0,j=rows.length-1;
 if(t.cmp(rows[j].t)>=0)return rows[j][field];
 while(j-i>1){const m=(i+j)>>1;if(rows[m].t.cmp(t)<=0)i=m;else j=m}
 const p=rows[i],q=rows[j];
 return p[field].plus(q[field].minus(p[field]).times(t.minus(p.t)).over(q.t.minus(p.t)));
}
function span(config){
 const {delay:a,A,V,B}=options(config.a,config.A,config.V,config.B);
 const b=numberF(config.b,'Last delay');
 if(a.cmp(b)>0)throw Error('First delay must not exceed last delay.');
 return {a,b,A,V,B};
}
// For a fixed upper bound on the peak error, feasibility on either end
// extends across each cell: interpolate the two lists of event values.
// A coincident event takes the same value under every one of its labels.
function boundaryTests(rows,z){
 const {a,b}=z;
 const cuts=[a,b];
 for(const t of rows)for(const h of rows){
  const d=t.t.minus(h.t);
  if(d.cmp(a)>=0&&d.cmp(b)<=0)cuts.push(d);
 }
 return knots(cuts);
}
function one(rows,z,d){
 if(d.cmp(z.a)<0||d.cmp(z.b)>0)throw Error('Select a delay in the interval.');
 return analyze(rows,{...z,delay:d});
}
function common(rows,z){
 const {a,b,A,V,B}=z,T=rows[rows.length-1].t;
 const base=new Map(rows.map(p=>[keyOf(p.t),p]));
 const moments=rows.map(p=>p.t),segs=[];
 for(let k=0;k<rows.length;k++){
  const p=rows[k];
  for(const d of [a,b]){
   const u=p.t.plus(d);
   if(u.cmp(zero)>=0&&u.cmp(T)<=0)moments.push(u);
  }
  if(k){const q=rows[k-1];segs.push({l:q.t,r:p.t,s:p.h.minus(q.h).over(p.t.minus(q.t))})}
 }
 const events=[],first=knots(moments);
 let last=null;
 for(const t of first){
  const u=t.minus(b),v=t.minus(a);
  let mn=at(rows,'h',u),mx=mn;
  const add=h=>{mn=minF(mn,h);mx=maxF(mx,h)};
  add(at(rows,'h',v));
  for(const r of rows)if(r.t.cmp(u)>0&&r.t.cmp(v)<0)add(r.h);
  const pin=base.get(keyOf(t))?.pin||0;
  const e={t,g:at(rows,'g',t),pin,c:1-pin,low:mx.minus(A),high:mn.plus(A),P:zero,Q:zero};
  if(last){
   const mid=t.plus(last.t).over(two);
   const L=mid.minus(b),R=mid.minus(a);
   const speeds=segs.filter(s=>s.r.cmp(L)>0&&s.l.cmp(R)<0).map(s=>s.s);
   if(L.n<0n||R.cmp(T)>0)speeds.push(zero);
   if(!speeds.length)throw Error('Empty slope set. Export blocked.');
   e.p=speeds.reduce(maxF).minus(V);
   e.q=speeds.reduce(minF).plus(V);
   if(e.p.cmp(e.q)>0)return {D:null,reason:{type:'velocity',l:last.t,r:t,p:e.p,q:e.q},events:[]};
   const dt=t.minus(last.t);
   e.P=last.P.plus(e.p.times(dt));e.Q=last.Q.plus(e.q.times(dt));
  }
  events.push(e);last=e;
 }
 // Compare every lower term at i against upper terms at j plus directed travel.
 // Each pass needs only the strongest prior upper term for each cap coefficient.
 let D=zero,witness={type:'zero'},reason=null;
 function scan(rev){
  const best=[null,null],prop=rev?'P':'Q';
  for(let k=0;k<events.length;k++){
   const e=events[rev?events.length-1-k:k];
   function insert(){
    for(const [v,c,what] of [[e.high,0,'range'],[e.g,e.c,e.pin?'pin':'target']]){
     const m=e[prop].minus(v);
     if(!best[c]||best[c].m.cmp(m)<0)best[c]={m,e,what};
    }
   }
   if(!rev)insert();
   for(const [v,c,what] of [[e.low,0,'range'],[e.g,e.c,e.pin?'pin':'target']]){
    for(let r=0;r<2;r++){
     if(!best[r])continue;
     const num=v.minus(e[prop]).plus(best[r].m);
     if(num.n<=0n)continue;
     const w={type:'pair',i:e.t,j:best[r].e.t,low:what,high:best[r].what,excess:num,count:c+r};
     if(!w.count){reason=w;return}
     const value=w.count===2?num.over(two):num;
     if(value.cmp(D)>0){D=value;witness=w}
    }
   }
   if(rev)insert();
  }
 }
 scan(false);if(!reason)scan(true);
 if(reason)return {D:null,reason,events:[]};
 // Propagate the feasible bands both ways. Their pointwise midpoint is feasible.
 for(const p of events){
  const b=p.pin?zero:D;
  p.lo=maxF(p.low,p.g.minus(b));p.hi=minF(p.high,p.g.plus(b));
 }
 for(let k=1;k<events.length;k++){
  const p=events[k],q=events[k-1],dt=p.t.minus(q.t);
  p.lo=maxF(p.lo,q.lo.plus(p.p.times(dt)));
  p.hi=minF(p.hi,q.hi.plus(p.q.times(dt)));
 }
 for(let k=events.length-1;k>0;k--){
  const p=events[k],q=events[k-1],dt=p.t.minus(q.t);
  q.lo=maxF(q.lo,p.lo.minus(p.q.times(dt)));
  q.hi=minF(q.hi,p.hi.minus(p.p.times(dt)));
 }
 let peak=zero;last=null;
 for(const p of events){
  p.x=p.lo.plus(p.hi).over(two);p.error=p.x.minus(p.g);
  if(p.lo.cmp(p.hi)>0||p.x.cmp(p.low)<0||p.x.cmp(p.high)>0||(p.pin&&p.error.n))throw Error('Inconsistent shared band. Export blocked.');
  if(last){
   const slope=p.x.minus(last.x).over(p.t.minus(last.t));
   if(slope.cmp(p.p)<0||slope.cmp(p.q)>0)throw Error('Inconsistent shared speed. Export blocked.');
  }
  peak=maxF(peak,p.error.abs());last=p;
 }
 if(D.cmp(peak)!==0)throw Error('Shared lower bound and peak differ. Export blocked.');
 return {D,events,witness,over:D.cmp(B)>0};
}
function solve(input,config){
 const rows=readShot(input);
 if(rows.length>64)throw Error('This interval demo accepts 2 to 64 knots. Use a shorter shot.');
 const z=span(config);
 const checks=boundaryTests(rows,z);
 let R=zero,hard=null,atR=z.a;
 const samples=[];
 for(const d of checks){
  const fit=one(rows,z,d);
  if(!fit.r){
   if(!hard)hard={d,block:fit.hard[0]};
  }else if(fit.r.cmp(R)>0){R=fit.r;atR=d}
  samples.push({d,r:fit.r});
 }
 const model=common(rows,z);
 if(hard)R=null;
 if(model.D&&(!R||model.D.cmp(R)<0))throw Error('Inconsistent delay bounds. Export blocked.');
 const decision=hard?'pin':R.cmp(z.B)>0?'cap':!model.D||model.over?'adapt':model.D.n?'share':'track';
 return {rows,z,checks,samples,model,R,atR,hard,decision};
}
// Merge head events into the shared world curve for a selected delay.
// Omitting these events would give a wrong local eye command between keys.
function bake(result,d){
 const {rows,z,model}=result;
 if(!model.D||model.over)throw Error('The shared curve does not meet the cap.');
 if(d.cmp(z.a)<0||d.cmp(z.b)>0)throw Error('Delay outside the verified interval.');
 const T=rows.at(-1).t;
 const pins=new Set(rows.filter(r=>r.pin).map(r=>keyOf(r.t)));
 const tt=model.events.map(p=>p.t);
 for(const r of rows){const t=r.t.plus(d);if(t.n>=0n&&t.cmp(T)<=0)tt.push(t)}
 let prev=null,peak=zero;
 const events=knots(tt).map(t=>{
  const x=at(model.events,'x',t),h=at(rows,'h',t.minus(d)),g=at(rows,'g',t),y=x.minus(h),error=x.minus(g);
  const pin=+pins.has(keyOf(t));
  if((pin&&error.n)||y.abs().cmp(z.A)>0||(prev&&y.minus(prev.y).abs().cmp(z.V.times(t.minus(prev.t)))>0))throw Error('Baked curve verification failed.');
  peak=maxF(peak,error.abs());
  return prev={t,h,g,y,x,error,pin};
 });
 if(peak.cmp(model.D)!==0)throw Error('Baked peak verification failed.');
 return {events,r:peak,hard:[]};
}
function fullCSV(r,delay){return resultCSV(bake(r,delay))}
function worldCSV(r){
 if(!r.model.D||r.model.over)throw Error('The shared curve does not meet the cap.');
 return ['time_ms,target_deg,world_deg,error_deg,pin',...r.model.events.map(e=>[e.t,e.g,e.x,e.error].map(v=>v.out()).concat(e.pin).join(','))].join('\r\n')+'\r\n';
}
const api={F,zero,numberF,sourceCSV,resultCSV,at,solve,one,bake,fullCSV,worldCSV,examples};
if(typeof module!=='undefined'&&module.exports)module.exports=api;else root.GazeInterval=api;
})(globalThis);
