/* Pure geometry, millimetres. Horizontal axes X, frame height Y, depth Z. */
(function(G){
'use strict';
const eps=1e-8, num=v=>Number(String(v).trim().replace(',','.'));
const defaults={W:300,H:300,a:40,b:40,t:2,g:1,r:4,orientation:0,material:'S235',density:7850,type:'square',autoRadius:true};
const profiles=[]; for(const [a,b,ts] of [[20,20,[1.5,2]],[25,25,[1.5,2]],[30,20,[1.5,2]],[30,30,[1.5,2,3]],[40,20,[1.5,2,3]],[40,25,[1.5,2]],[40,40,[1.5,2,3,4]],[50,25,[2,3]],[50,50,[2,3,4]],[60,30,[2,3]],[60,40,[1.5,2,3,4]],[60,60,[2,3,4]],[80,40,[2,3,4]],[80,60,[2,3,4]],[80,80,[3,4,5]],[100,50,[3,4]],[100,100,[3,4,5]],[120,60,[3,4,5]],[120,80,[3,4,5]]]) for(const t of ts) profiles.push({a,b,t,r:2*t,name:`${a}×${b}×${t}`});
function calc(raw){const p={...defaults,...raw};for(const k of ['W','H','a','b','t','g','r','density'])p[k]=num(p[k]);const errors=[]; const bad=(condition,key)=>{if(condition)errors.push(key)};
bad(Object.keys(p).some(k=>['W','H','a','b','t','g','r','density'].includes(k)&&(!Number.isFinite(p[k])||String(raw[k]??p[k]).trim()==='')),'number');
const {W,H,t,g,r,density}=p;const a=Number(p.orientation)===90?p.b:p.a,b=Number(p.orientation)===90?p.a:p.b;const n=a+g,L=H-2*(t+g),iw=W-2*a,ih=H-2*a;
bad(Math.min(a,b,t,W,H,density)<=0||g<0||r<0,'positive');bad(a<=2*t||b<=2*t,'wall');bad(r>Math.min(a,b)/2,'radius');bad(r>0&&r<t,'radiusSmall');bad(W<=2*n||H<=2*a||L<=0||t+g>=a,'size');bad(p.type==='square'&&Math.abs(p.a-p.b)>eps,'square');if(errors.length)return {errors,p};
const outer=rounded(a,b,r),inner=rounded(a-2*t,b-2*t,Math.max(0,r-t),t,t),strip=clip(outer,0,t,true);const A=area(outer)-area(inner),S=area(strip);const exactOuter=a*b-(4-Math.PI)*r*r,ri=Math.max(0,r-t),exactInner=(a-2*t)*(b-2*t)-(4-Math.PI)*ri*ri;const exactA=exactOuter-exactInner;
// Integral of the rounded outer profile from y=0 to t, exact circular segment.
const h=Math.min(t,r);const arc=r>0?0.5*((h-r)*Math.sqrt(Math.max(0,r*r-(h-r)**2))+r*r*(Math.asin((h-r)/r)+Math.PI/2)):0;const exactS=r===0?b*t:(b-2*r)*h+2*arc+b*Math.max(0,t-r);
const volH=exactA*(W-2*n)+2*n*exactS,volV=exactA*L,kg=v=>v*density/1e9;
return {errors,p,W,H,a,b,t,g,r,n,L,iw,ih,outer,inner,strip,A,S,exactA,exactS,volH,volV,kgH:kg(volH),kgV:kg(volV),mass:2*kg(volH+volV),stock:2*(W+L),depth:a-t,insert:a-t-g,clearance:{x:g,y:g},meshError:Math.abs(A-exactA)/exactA};}
// Equal angular sampling ensures outer/inner rings have corresponding points even at radius 0.
function rounded(a,b,r,y=0,z=0){const centers=[[a-r,b-r],[r,b-r],[r,r],[a-r,r]],out=[];for(let c=0;c<4;c++){for(let i=0;i<=16;i++){let th=(c*90+i*90/16)*Math.PI/180;out.push([y+centers[c][0]+r*Math.cos(th),z+centers[c][1]+r*Math.sin(th)]);}}return out;}
function area(poly){return Math.abs(poly.reduce((s,p,i)=>{const q=poly[(i+1)%poly.length];return s+p[0]*q[1]-q[0]*p[1]},0)/2)}
function clip(poly,axis,v,less){const out=[]; const inside=p=>less?p[axis]<=v+eps:p[axis]>=v-eps;for(let i=0;i<poly.length;i++){const a=poly[i],b=poly[(i+1)%poly.length],ia=inside(a),ib=inside(b);if(ia)out.push(a);if(ia!==ib){const f=(v-a[axis])/(b[axis]-a[axis]);out.push(a.map((x,j)=>x+(b[j]-x)*f));}}return out;}
function mesh(m){if(m.errors.length)return [];const {W,H,a,b,t,n,L,outer,inner,strip,g}=m;const parts=[];
function make(id,name,color,map,notched,len){let tris=[];const tri=(u,v,w)=>{const p=map(...u),q=map(...(id==='H2'||id==='V1'?w:v)),r=map(...(id==='H2'||id==='V1'?v:w));const ab=q.map((x,i)=>x-p[i]),ac=r.map((x,i)=>x-p[i]);const nn=[ab[1]*ac[2]-ab[2]*ac[1],ab[2]*ac[0]-ab[0]*ac[2],ab[0]*ac[1]-ab[1]*ac[0]],mag=Math.hypot(...nn);if(mag>eps)tris.push({p:[p,q,r],n:nn.map(x=>x/mag)});};const point=(x,p)=>[x,...p];
function sweep(poly,x0,x1,reverse=false){for(let i=0;i<poly.length;i++){const p=poly[i],q=poly[(i+1)%poly.length];const A=point(x0,p),B=point(x0,q),C=point(x1,q),D=point(x1,p);if(reverse){tri(A,C,B);tri(A,D,C)}else{tri(A,B,C);tri(A,C,D)}}}
function cap(poly,x,reverse){for(let i=1;i<poly.length-1;i++){const A=point(x,poly[0]),B=point(x,poly[i]),C=point(x,poly[i+1]);if(reverse)tri(A,C,B);else tri(A,B,C)}}
function ringcap(x,reverse,shoulder){for(let i=0;i<outer.length;i++){let j=(i+1)%outer.length;for(let poly of [[outer[i],outer[j],inner[j]],[outer[i],inner[j],inner[i]]]){if(shoulder)poly=clip(poly,0,t,false);cap(poly,x,reverse)}}}
if(notched){sweep(strip,0,n);sweep(strip,len-n,len);sweep(outer,n,len-n);sweep(inner,n,len-n,true);cap(strip,0,true);cap(strip,len,false);ringcap(n,true,true);ringcap(len-n,false,true);}else{sweep(outer,0,len);sweep(inner,0,len,true);ringcap(0,true,false);ringcap(len,false,false)}
parts.push({id,name,color,tris,center:tris.reduce((s,o)=>s.map((v,i)=>v+o.p[0][i]/tris.length),[0,0,0])});}
make('H1','H1',[0.27,0.61,0.86],(x,y,z)=>[x,y,z],true,W);make('H2','H2',[0.27,0.61,0.86],(x,y,z)=>[x,H-y,z],true,W);make('V1','V1',[0.88,0.59,0.28],(x,y,z)=>[y,x+t+g,z],false,L);make('V2','V2',[0.88,0.59,0.28],(x,y,z)=>[W-y,x+t+g,z],false,L);return parts;}
function outline(m){const {W,H,a,t,n,L,g}=m;const h=[[0,0],[W,0],[W,t],[W-n,t],[W-n,a],[n,a],[n,t],[0,t]];return [h,h.map(([x,y])=>[x,H-y]),[[0,t+g],[a,t+g],[a,H-t-g],[0,H-t-g]],[[W-a,t+g],[W,t+g],[W,H-t-g],[W-a,H-t-g]]];}
// Exact separating planes: horizontal end strip y<=t; central tube x>=a+g.
function check(m){if(m.errors.length)return {ok:false};let {g,iw,ih,H,t}=m;return {ok:g>=0&&iw>0&&ih>0&&H>2*t,min:g,proof:'axis-aligned separating planes; applies to this joint only',pairs:[g,g,g,g,iw,ih]};}
G.FrameGeom={defaults,profiles,num,calc,mesh,outline,check,area,clip};
})(typeof window==='undefined'?globalThis:window);
