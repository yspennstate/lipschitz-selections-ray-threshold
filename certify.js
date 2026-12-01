// Outward-rounded integer intervals. All final assertions are independent of
// floating-point error. Floating point proposes only a sequence of turn signs.
"use strict";
const Q=10n**96n;
const zero=[0n,0n], one=[Q,Q];
function down(a,b){if(b<=0n)throw Error("denominator");return a>=0n?a/b:-((-a+b-1n)/b);}
const up=(a,b)=>-down(-a,b);
const frac=(a,b)=>[down(BigInt(a)*Q,BigInt(b)),up(BigInt(a)*Q,BigInt(b))];
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]];
const sub=(a,b)=>add(a,neg(b));
function mul(a,b){
  const z=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];
  return [down(z.reduce((s,v)=>s<v?s:v),Q),up(z.reduce((s,v)=>s>v?s:v),Q)];
}
function div(a,b){if(b[0]<=0n)throw Error("division");return mul(a,[down(Q*Q,b[1]),up(Q*Q,b[0])]);}
function sqrtInt(a){
  if(a<0n)throw Error("negative radicand"); if(a<2n)return a;
  let x=1n<<BigInt(Math.ceil(a.toString(2).length/2));
  while(true){const y=(x+a/x)/2n;if(y>=x)return x;x=y;}
}
const sqrt=a=>[sqrtInt(a[0]*Q),sqrtInt(a[1]*Q)+1n];
const integer=n=>frac(n,1);
function pow(x,n){let y=one;while(n>0){if(n%2)y=mul(y,x);n=Math.floor(n/2);if(n)x=mul(x,x);}return y;}
const mid=x=>Number(x[0]+x[1])/(2*Number(Q));
const positive=(x,reason)=>{if(x[0]<=0n)throw Error(reason);};
const complex=(x,y)=>[sub(mul(x[0],y[0]),mul(x[1],y[1])),add(mul(x[0],y[1]),mul(x[1],y[0]))];
const unit=[one,zero];
function cpow(z,n){let v=unit;while(n>0){if(n%2)v=complex(v,z);n=Math.floor(n/2);if(n)z=complex(z,z);}return v;}
// The classical inequalities below enclose pi. The alternating remainders
// give explicit single-sided bounds for arctan and cosine on our ranges.
const piBox=[frac(3141592653589793238n,10n**18n)[0],frac(3141592653589793239n,10n**18n)[1]];
function atan(t){
  const t2=mul(t,t);let p=t,s=zero,lo,hi;
  for(let j=0;j<=31;j++){const term=div(p,integer(2*j+1));s=j%2?sub(s,term):add(s,term);
    if(j===30)hi=s[1];if(j===31)lo=s[0];p=mul(p,t2);}
  return [lo,hi];
}
function cosUpper(x){
  let term=one,s=one;
  for(let j=1;j<=8;j++){term=div(mul(term,mul(x,x)),integer(2*j*(2*j-1)));
    s=j%2?sub(s,term):add(s,term);}
  return s[1];
}
function branch(steps, numerator, h0){
  const t=frac(numerator,1e9), t2=mul(t,t), den=add(one,t2);
  const c=div(sub(one,t2),den), s=div(add(t,t),den), turns=[];
  let h=h0,v=sqrt(sub(one,mul(h,h)));
  for(let i=0;i<steps;i++){
    const h1=div(h,c), v1=sqrt(sub(one,mul(h1,h1)));
    turns.push([div(mul(c,v1),v),div(s,v)]);
    h=h1;v=v1;
  }
  return {turns,h,v,rotation:cpow([c,s],steps),span:mul(integer(2*steps),atan(t))};
}
function chooseSigns(turns){
  const angles=turns.map(z=>Math.atan2(mid(z[1]),mid(z[0])));
  const order=angles.map((v,i)=>[v,i]).sort((a,b)=>b[0]-a[0]);
  let phi=0,signs=angles.map(()=>1);
  for(const [v,i] of order){signs[i]=phi<Math.PI?1:-1;phi+=signs[i]*v;}
  for(let pass=0;pass<5;pass++)for(let i=0;i<angles.length;i++){
    const test=phi-2*signs[i]*angles[i];
    if(Math.abs(Math.cos(test/2))<Math.abs(Math.cos(phi/2))){phi=test;signs[i]*=-1;}
  }
  if(turns.length<10)for(let mask=0;mask<2**turns.length;mask++){
    const s=angles.map((_,i)=>mask>>i&1?1:-1);
    const z=angles.reduce((v,t,i)=>v+s[i]*t,0);
    if(Math.abs(Math.cos(z/2))<Math.abs(Math.cos(phi/2))){phi=z;signs=s;}
  }
  return signs;
}
// Print certified positive lower bounds rounded downward to 9 places.
function lower(x){return String(down(x[0]*10n**9n,Q))+"e-9";}
function certificate(n, bp, bq, leftSteps, t1, t2){
  const b=frac(bp,bq), h2=sub(one,mul(b,b)), h0=sqrt(h2);
  const arg=div(mul(integer(2),piBox),integer(n));
  const upper=cosUpper(arg), capMargin=sub(h2,pow([upper,upper],n));
  positive(capMargin,"n-1 upper theorem");
  const L=branch(leftSteps,t1,h0),R=branch(n-1-leftSteps,t2,h0);
  const span=add(L.span,R.span);
  positive(sub(span,piBox),"path must exceed pi");
  positive(sub(mul(integer(2),piBox),span),"path must be shorter than 2pi");
  const cosD=complex(L.rotation,R.rotation)[0];
  const turns=[...L.turns].reverse().concat(R.turns), signs=chooseSigns(turns);
  let z=unit;turns.forEach((v,i)=>{z=complex(z,[v[0],signs[i]>0?v[1]:neg(v[1])]);});
  const heights=mul(L.h,R.h),horizontal=mul(mul(L.v,R.v),z[0]);
  const violation=sub(cosD,add(heights,horizontal));
  const flip=sub(sub(heights,horizontal),cosD);
  positive(violation,"forced closing comparison");positive(flip,"legal seam interpolation");
  console.log([bp+"/"+bq,n,lower(capMargin),lower(violation),lower(flip)].join("  "));
}
console.log("b  exact minimum sites  safe-count margin  forced-dot violation  flipped-dot margin");
certificate(6,99,100,2,520438083,453185839);
certificate(19,4,5,9,158384440,158384440);
certificate(68,1,2,33,45896816,45236397);
certificate(305,1,4,152,10267003,10267003);
certificate(1964,1,10,981,1599183,1598370);
