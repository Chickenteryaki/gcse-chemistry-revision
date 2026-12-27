// The background of the home page and of each topic's front page: real molecules, drawn as lit balls and sticks, that drift and turn.
// It is switched off everywhere else, so nothing moves behind a question, a lesson, a flashcard or a paper. The large molecule on the home page uses the same drawing.
// Every ball is shaded once and then only copied, so a frame costs very little.
const Sky=(()=>{
 const TAU=Math.PI*2,cl=(x,a,b)=>x<a?a:x>b?b:x,nrm=v=>{const l=Math.hypot(...v)||1;return v.map(x=>x/l)},add=(a,b,k=1)=>a.map((x,i)=>x+b[i]*k),crs=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
 // ---- the molecules: atoms [element, place] and bonds [from, to, how many pairs]. The angles are the real ones
 const RAD={H:.37,C:.5,N:.5,O:.49,Cl:.62,Na:.4,He:.42,Ne:.55,Ar:.66,nuc:.46,el:.15},XH=1.16,XX=1.45,TET=109.47*Math.PI/180;
 const mol=(a,b,up=[0,0,1])=>({a:a.map(([e,p])=>({e,p,r:RAD[e]})),b:b.map(([i,j,n=1])=>({i,j,n})),up,R:Math.max(...a.map(([e,p])=>Math.hypot(...p)+RAD[e]))});
 const mid=a=>{const c=a.reduce((s,x)=>add(s,x[1]),[0,0,0]).map(x=>x/a.length);return a.map(([e,p])=>[e,add(p,c,-1)])};
 const pair=(e,f,n,l)=>mol([[e,[-l/2,0,0]],[f,[l/2,0,0]]],[[0,1,n]]);
 // a chain of carbon atoms, with an OH group on the end if it is an alcohol. Every carbon atom has four bonds at 109.5 degrees
 function chain(n,oh){const h=TET/2,step=k=>[Math.sin(h)*XX,(k%2?-1:1)*Math.cos(h)*XX,0],A=[],B=[];let p=[0,0,0];const N=n+(oh?1:0);for(let k=0;k<N;k++){A.push([k<n?'C':'O',p]);if(k)B.push([k-1,k]);p=add(p,step(k))}
  const H=(k,d)=>{B.push([k,A.length]);A.push(['H',add(A[k][1],nrm(d),XH)])},to=(i,j)=>nrm(add(A[j][1],A[i][1],-1));
  for(let k=0;k<N;k++){const nb=[k-1,k+1].filter(j=>j>=0&&j<N).map(j=>to(k,j));if(nb.length===2){const o=nrm(add(nb[0],nb[1]).map(x=>-x)),q=nrm(crs(nb[0],nb[1]));for(const s of[1,-1])H(k,add(o.map(x=>x*Math.cos(h)),q,s*Math.sin(h)))}
   else{const a=nb[0]||[1,0,0],w=[0,0,1],u=nrm(crs(w,a)),v=crs(a,u),j=k?k-1:1,far=k?k-2:2,ref=N>2?to(j,far):[0,1,0],f0=Math.atan2(dot(ref,v),dot(ref,u)),L=A[k][0]==='O'?[Math.PI]:[Math.PI/3,Math.PI,-Math.PI/3];for(const f of L)H(k,add(add(a.map(x=>x*Math.cos(TET)),u,Math.sin(TET)*Math.cos(f0+f)),v,Math.sin(TET)*Math.sin(f0+f)))}}
  return mol(mid(A),B)}
 const s107=Math.sqrt((1-Math.cos(107*Math.PI/180))/1.5),w=52.25*Math.PI/180,c6=.5,s6=Math.sqrt(3)/2,T4=[[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]].map(v=>nrm(v).map(x=>x*XH));
 const cube=()=>{const A=[];for(let x=-1;x<2;x++)for(let y=-1;y<2;y++)for(let z=-1;z<2;z++)A.push([(x+y+z)&1?'Na':'Cl',[x*1.06,y*1.06,z*1.06]]);return mol(A,[])};
 // buckminsterfullerene: sixty carbon atoms, each with three bonds, on twelve pentagons and twenty hexagons
 const bucky=()=>{const f=(1+Math.sqrt(5))/2,P=[];for(const[a,b,c]of[[0,1,3*f],[1,2+f,2*f],[f,2,2*f+1]])for(const x of a?[a,-a]:[0])for(const y of[b,-b])for(const z of[c,-c])P.push([x,y,z],[y,z,x],[z,x,y]);const B=[];P.forEach((p,i)=>P.forEach((q,j)=>{if(j>i&&Math.abs(Math.hypot(...add(p,q,-1))-2)<.01)B.push([i,j])}));const m=mol(P.map(p=>['C',p]),B);m.a.forEach(a=>a.r=.47);m.br=.15;return m};
 const shell=(L,e)=>({s:L,e,a:[],b:[],R:1+.62*(L.length-1)+.15});
 const M={H2:()=>pair('H','H',1,1),O2:()=>pair('O','O',2,1.34),N2:()=>pair('N','N',3,1.3),Cl2:()=>pair('Cl','Cl',1,1.75),HCl:()=>pair('Cl','H',1,1.4),
  H2O:()=>mol(mid([['O',[0,0,0]],['H',[Math.sin(w)*XH,Math.cos(w)*XH,0]],['H',[-Math.sin(w)*XH,Math.cos(w)*XH,0]]]),[[0,1],[0,2]]),
  CO2:()=>mol([['C',[0,0,0]],['O',[1.42,0,0]],['O',[-1.42,0,0]]],[[0,1,2],[0,2,2]]),
  NH3:()=>mol(mid([['N',[0,0,0]],...[0,1,2].map(k=>['H',[s107*Math.cos(k*TAU/3)*XH,s107*Math.sin(k*TAU/3)*XH,Math.sqrt(1-s107*s107)*XH]])]),[[0,1],[0,2],[0,3]]),
  CH4:()=>mol([['C',[0,0,0]],...T4.map(p=>['H',p])],[[0,1],[0,2],[0,3],[0,4]]),
  C2H4:()=>mol([['C',[-.68,0,0]],['C',[.68,0,0]],...[[-1,1],[-1,-1],[1,1],[1,-1]].map(([a,b])=>['H',[a*(.68+c6*XH),b*s6*XH,0]])],[[0,1,2],[0,2],[0,3],[1,4],[1,5]]),
  C2H6:()=>chain(2),C3H8:()=>chain(3),ethanol:()=>chain(2,1),NaCl:cube,C60:bucky,
  Ar:()=>mol([['Ar',[0,0,0]]],[]),He:()=>shell([2],'n1'),Li:()=>shell([2,1],'n2'),C:()=>shell([2,4],'n1'),O:()=>shell([2,6],'n2'),Ne:()=>shell([2,8],'n1'),Na:()=>shell([2,8,1],'n2')};
 const made={},get=k=>made[k]??=M[k]();
 // which ones each page shows: the first are the nearest and largest
 const SETS={0:'ethanol H2O CO2 CH4 O2 NH3 C N2 H2O O2 CO2 H2 CH4 H2O Cl2 N2 NH3 O2 H2 CO2',1:'Ne Li C O He Na C Ne Li O He C Na Li Ne O He C Li He',2:'NaCl H2O CH4 CO2 Cl2 NH3 NaCl N2 O2 H2O HCl H2 CH4 Cl2 H2O CO2 O2 H2 N2 HCl',3:'CH4 CO2 H2O O2 NH3 N2 CO2 H2O O2 CH4 H2 N2 H2O O2 CO2 H2 NH3 O2 H2O N2',4:'HCl H2O Cl2 H2 O2 HCl H2O CO2 H2 Cl2 O2 HCl H2O H2 O2 H2O Cl2 H2 CO2 HCl',5:'CH4 O2 H2O H2 CO2 O2 HCl H2 H2O O2 Cl2 H2 O2 H2O CO2 H2 O2 HCl H2O H2',6:'NH3 N2 H2 H2 CO2 H2 N2 H2 NH3 H2 O2 H2 N2 H2 NH3 H2 CO2 H2 N2 H2',7:'ethanol C3H8 C2H4 CH4 C2H6 C2H4 H2O ethanol CH4 C2H4 C2H6 H2 C3H8 CH4 O2 C2H4 H2O CO2 CH4 C2H6',8:'Cl2 CO2 O2 H2 H2O CO2 Cl2 H2 O2 CO2 H2 O2 H2O Cl2 H2 O2 CO2 H2 O2 Cl2',9:'CO2 N2 O2 H2O CH4 N2 Ar O2 N2 CO2 N2 O2 N2 H2O N2 O2 CH4 N2 O2 N2',10:'NH3 H2O N2 H2 O2 NH3 H2 H2O N2 H2 CO2 H2O NH3 H2 O2 N2 H2 H2O H2 N2'};SETS[11]=SETS[4];
 // ---- light on a ball or a stick, worked out for each pixel
 const HUE={dark:{H:'#eef2f7',C:'#59636f',N:'#4d78ff',O:'#ff5348',Cl:'#37c96a',Na:'#a184f5',Ar:'#5fd0ee',n1:'#a98bff',n2:'#ff9a5c',el:'#7feadd',bond:'#b9c2ce',ring:'#8b95a5',bg:'#090d13'},light:{H:'#f4f6f9',C:'#454d59',N:'#3f6bf5',O:'#f2463c',Cl:'#2bb95b',Na:'#8a6bea',Ar:'#3fbce0',n1:'#8560ea',n2:'#ee7b36',el:'#0c9c8c',bond:'#b7bfca',ring:'#a3adba',bg:'#f3f6f9'}};
 const hex=h=>[1,3,5].map(i=>parseInt(h.slice(i,i+2),16)/255),lin=c=>c<=.04045?c/12.92:((c+.055)/1.055)**2.4,srg=c=>c<=.0031308?c*12.92:1.055*c**(1/2.4)-.055;
 const L=nrm([-.5,-.66,.62]),HV=nrm(add(L,[0,0,1])),L2=nrm([.75,.6,.25]);let th='dark',C=HUE.dark;
 function lit(n,b){const k=dot(n,L)*.5+.5,h=Math.max(0,dot(n,HV)),f=(1-cl(n[2],0,1))**2.4,back=Math.max(0,dot(n,L2)),dk=th==='dark',s=h**70*.62+h**14*.1;return b.map((c,i)=>{let v=c*(.07+k*k*1.12)+s+c*back*.18;v=dk?v+[.35,.75,.9][i]*f*(.1+back*.38):v*(1-f*.3);return srg(cl(v,0,1))})}
 let spr=new Map();const cvs=(w,h)=>{const c=document.createElement('canvas');c.width=w;c.height=h;return c};
 const SZ=[16,32,64,128,256];
 function ball(e,fog,soft,px){let i=0;while(i<4&&SZ[i]-2<px)i++;const key=e+'|'+fog+'|'+soft+'|'+i;let c=spr.get(key);if(c)return c;const N=SZ[i],R=N/2-1,b=hex(C[e]).map(lin),bg=hex(C.bg);c=cvs(N,N);const x=c.getContext('2d'),d=x.createImageData(N,N);
  for(let y=0,p=0;y<N;y++)for(let X=0;X<N;X++,p+=4){const u=(X+.5-N/2)/R,v=(y+.5-N/2)/R,l=Math.hypot(u,v);let a=soft?cl((1-l)/soft,0,1):cl((1-l)*R+.5,0,1);if(!a)continue;if(soft)a=a*a*(3-2*a);const k=l>1?1/l:1,n=[u*k,v*k,Math.sqrt(Math.max(0,1-l*l))],o=lit(n,b);for(let j=0;j<3;j++)d.data[p+j]=255*(o[j]+(bg[j]-o[j])*fog);d.data[p+3]=255*a}
  x.putImageData(d,0,0);spr.set(key,c);return c}
 const TURN=32;
 function stick(t,fog,soft){const key='b'+t+'|'+fog+'|'+soft;let c=spr.get(key);if(c)return c;const N=24,b=hex(C.bond).map(lin),bg=hex(C.bg),a=t/TURN*TAU,sx=-Math.sin(a),sy=Math.cos(a);c=cvs(4,N);const x=c.getContext('2d'),d=x.createImageData(4,N);for(let y=0;y<N;y++){const v=(y+.5-N/2)/(N/2-1),l=Math.abs(v),al=soft?cl((1-l)/(soft*1.6),0,1):cl((1-l)*(N/2-1)+.5,0,1),q=cl(v,-1,1),o=lit([sx*q,sy*q,Math.sqrt(1-q*q)],b);for(let X=0;X<4;X++){const p=(y*4+X)*4;for(let j=0;j<3;j++)d.data[p+j]=255*(o[j]+(bg[j]-o[j])*fog);d.data[p+3]=255*al}}x.putImageData(d,0,0);spr.set(key,c);return c}
 // ---- turning and drawing. R is nine numbers, dp is the number of real pixels to one
 const rot=(ax,a)=>{const[x,y,z]=ax,c=Math.cos(a),s=Math.sin(a),t=1-c;return[t*x*x+c,t*x*y-s*z,t*x*z+s*y,t*x*y+s*z,t*y*y+c,t*y*z-s*x,t*x*z-s*y,t*y*z+s*x,t*z*z+c]},mul=(a,b)=>{const o=[];for(let i=0;i<3;i++)for(let j=0;j<3;j++)o.push(a[i*3]*b[j]+a[i*3+1]*b[j+3]+a[i*3+2]*b[j+6]);return o};
 const Q=[];const byz=(a,b)=>a.z-b.z;
 function draw(cx,m,X,Y,s,R,fog,o){const dp=o.dp,soft=o.soft||0,persp=o.persp||0,W=o.W||(W0=>W0),grow=o.grow??1,stk=o.stk??1;Q.length=0;
  if(m.s){const nx=R[2],ny=R[5],nz=R[8],col=hex(C.ring),bg=hex(C.bg);cx.setTransform(dp,0,0,dp,0,0);cx.strokeStyle=`rgb(${col.map((c,i)=>255*(c+(bg[i]-c)*(fog*.7+.3))|0)})`;cx.lineWidth=Math.max(1,s*.05);m.s.forEach((k,i)=>{const r=(1+.62*i)*s;cx.beginPath();cx.ellipse(X,Y,r,r*Math.abs(nz),Math.atan2(ny,nx)+Math.PI/2,0,TAU);cx.stroke();for(let j=0;j<k;j++){const a=j/k*TAU+(o.t||0)*(.9-.22*i)*(i%2?-1:1),u=Math.cos(a)*r/s,v=Math.sin(a)*r/s;Q.push({z:R[6]*u+R[7]*v,x:R[0]*u+R[1]*v,y:R[3]*u+R[4]*v,r:.15,e:'el'})}});Q.push({z:0,x:0,y:0,r:.46,e:m.e})}
  const P=m.a.map((a,i)=>{const p=o.at?o.at(a,i):a.p,x=R[0]*p[0]+R[1]*p[1]+R[2]*p[2],y=R[3]*p[0]+R[4]*p[1]+R[5]*p[2],z=R[6]*p[0]+R[7]*p[1]+R[8]*p[2],q={x,y,z,r:a.r*grow,e:a.e};Q.push(q);return q});
  if(stk>0&&m.b.length){const u=m.up,ux=R[0]*u[0]+R[1]*u[1]+R[2]*u[2],uy=R[3]*u[0]+R[4]*u[1]+R[5]*u[2],uz=R[6]*u[0]+R[7]*u[1]+R[8]*u[2];for(const b of m.b){const A=P[b.i],B=P[b.j],n=b.n,g=n===1?0:n===2?.17:.21,br=(n===1?m.br||.14:n===2?.085:.07);for(let k=0;k<n;k++){const f=(k-(n-1)/2)*(n===2?2:1)*g;Q.push({z:(A.z+B.z)/2+uz*f,A,B,ox:ux*f,oy:uy*f,br})}}}
  Q.sort(byz);const F=z=>persp?persp/(persp-z):1,fg=z=>o.deep?Math.round(cl(fog+(1-(z/m.R+1)/2)*o.deep,0,1)*12)/12:fog;
  for(const q of Q)if(q.A){const{A,B}=q,l=Math.hypot(B.x-A.x,B.y-A.y,B.z-A.z)||1,ka=Math.sqrt(Math.max(0,A.r*A.r-q.br*q.br))*.93/l,kb=1-Math.sqrt(Math.max(0,B.r*B.r-q.br*q.br))*.93/l,half=.5*(1-stk),a=ka+(kb-ka)*half,b=kb-(kb-ka)*half,z1=A.z+(B.z-A.z)*a,z2=A.z+(B.z-A.z)*b,f1=F(z1),f2=F(z2),x1=X+(A.x+(B.x-A.x)*a+q.ox)*s*f1,y1=Y+(A.y+(B.y-A.y)*a+q.oy)*s*f1,x2=X+(A.x+(B.x-A.x)*b+q.ox)*s*f2,y2=Y+(A.y+(B.y-A.y)*b+q.oy)*s*f2,dx=x2-x1,dy=y2-y1,len=Math.hypot(dx,dy);if(b<=a||len<.4)continue;const h=q.br*s*(f1+f2)/2*(24/22),c=dx/len,d=dy/len;cx.setTransform(dp*c,dp*d,-dp*d,dp*c,dp*x1,dp*y1);cx.drawImage(stick(((Math.round(Math.atan2(dy,dx)/TAU*TURN)%TURN)+TURN)%TURN,fg(q.z),soft),1,0,2,24,0,-h,len,h*2)}
   else{const f=F(q.z),r=q.r*s*f;if(r<.3)continue;const im=ball(q.e,fg(q.z),soft,r*2*dp),k=im.width/(im.width-2)*r;cx.setTransform(dp,0,0,dp,0,0);cx.drawImage(im,X+q.x*s*f-k,Y+q.y*s*f-k,k*2,k*2)}}
 // ---- the background. A place depends only on the clock, so the next page carries on where this one stopped
 const CALMED=matchMedia('(prefers-reduced-motion:reduce)').matches,R1=n=>{const x=Math.sin(n*127.1+31.7)*43758.5453;return x-Math.floor(x)},wrap=x=>x-Math.floor(x);
 const LAY=[{n:4,s:32,fog:.08,soft:0,vx:1/150,vy:-1/900,par:.14},{n:8,s:20,fog:.32,soft:0,vx:-1/210,vy:1/1100,par:.08},{n:12,s:11.5,fog:.58,soft:.32,vx:1/320,vy:1/1500,par:.035}];
 let cv,cx,W=0,H=0,dp=1,all=[],on=false,id=0,mx=-1e4,my=-1e4,prev=0,hz=[],tick0=0,heroes=[],spent=0;
 function plan(){const set=(SETS[document.body.dataset.g||0]||SETS[0]).split(' ');let k=0;all=[];LAY.forEach((l,j)=>{for(let i=0;i<l.n;i++,k++){const a=k+j*50+1;all.push({m:get(set[k%set.length]),l,x:(i+.5+(R1(a)-.5)*.5)/l.n,y:wrap(i*.618034+.2+j*.31+(R1(a+7)-.5)*.1),ax:nrm([R1(a+1)-.5,R1(a+2)-.5+.3,R1(a+3)-.5]),w:(.14+R1(a+4)*.16)*(R1(a+5)<.5?-1:1),ph:R1(a+6)*TAU,ox:0,oy:0,vx:0,vy:0})}});all.reverse()}
 // words that sit straight on the background get a soft clear patch behind them, so that they stay easy to read
 const SEL='main h1,main h2,main .lead,main .foot,.lb>span,.lb em,.prog .days,.prog .stn,.prog .stp,.prog .wk,.prog .plan',PANEL='.th,.card,.part,.v-grid,dialog,.cheer';
 function zones(){hz=[];const r=document.createRange();for(const e of document.querySelectorAll(SEL)){if(e.closest(PANEL)||!e.offsetParent)continue;r.selectNodeContents(e);const b=r.getBoundingClientRect();if(b.width&&b.height)hz.push([b.x,b.y+scrollY,b.width,b.height,e.closest('.prog')?15:37])}
  // and nothing passes behind the large molecule
  for(const h of heroes){const b=h.c.getBoundingClientRect(),r=Math.min(b.width,b.height)*.86;hz.push([b.x+(b.width-r)/2,b.y+scrollY+(b.height-r)/2,r,r,37])}}
 let blob=null;const BL=64;function soft(){if(blob)return blob;blob=cvs(BL,BL);const x=blob.getContext('2d'),d=x.createImageData(BL,BL),e=t=>{t=cl(t,0,1);return t*t*(3-2*t)};for(let y=0;y<BL;y++)for(let X=0;X<BL;X++)d.data[(y*BL+X)*4+3]=255*.93*e(Math.min(X,BL-1-X)/28)*e(Math.min(y,BL-1-y)/28);x.putImageData(d,0,0);return blob}
 function clear(){const b=soft();cx.globalCompositeOperation='destination-out';cx.setTransform(dp,0,0,dp,0,0);for(const z of hz){const p=z[4],g=p+1,x=z[0]-g,y=z[1]-scrollY-g,w=z[2]+2*g,h=z[3]+2*g;if(y>H||y+h<0)continue;const q=Math.min(p,w/2,h/2),xs=[x,x+q,x+w-q,x+w],ys=[y,y+q,y+h-q,y+h],s=[0,31,33,64];for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(xs[i+1]>xs[i]&&ys[j+1]>ys[j])cx.drawImage(b,s[i],s[j],s[i+1]-s[i],s[j+1]-s[j],xs[i],ys[j],xs[i+1]-xs[i],ys[j+1]-ys[j])}cx.globalCompositeOperation='source-over'}
 function frame(d){if(!W||!on)return;const t=CALMED?1e6:Date.now()/1000,z=cl(Math.sqrt(W*H/1049600),.8,1.35),sy=CALMED?0:scrollY;cx.setTransform(1,0,0,1,0,0);cx.clearRect(0,0,cv.width,cv.height);
  for(const q of all){const l=q.l,s=l.s*z,g=q.m.R*s+14,x=wrap(q.x+t*l.vx)*(W+2*g)-g,y=wrap(q.y+t*l.vy+Math.sin(t*.17+q.ph)*.012-sy*l.par/H)*(H+2*g)-g;
   if(d){const dx=x+q.ox-mx,dy=y+q.oy-my,r=Math.hypot(dx,dy),far=120+g;let ax=-q.ox*.012,ay=-q.oy*.012;if(r<far){const f=(1-r/far)**2*1.1*(1-l.fog)/(r||1);ax+=dx*f;ay+=dy*f}const m=.93**d;q.vx=(q.vx+ax*d)*m;q.vy=(q.vy+ay*d)*m;q.ox+=q.vx*d;q.oy+=q.vy*d}
   const T=q.m.s?mul(rot([0,1,0],Math.sin(t*q.w*.7+q.ph)*.5),rot([1,0,0],1.02+Math.sin(t*q.w+q.ph)*.22)):rot(q.ax,q.ph+t*q.w);draw(cx,q.m,x+q.ox,y+q.oy,s,T,Math.round(l.fog*12)/12,{dp,soft:l.soft,t,deep:l.soft?0:.22})}
  if(hz.length)clear()}
 const step=now=>{id=0;const a=performance.now(),d=cl((now-(prev||now))/16.7,0,3);prev=now;if(cv&&on){if(now-tick0>400){tick0=now;zones()}frame(d)}for(const h of heroes)h.step(now,d);spent=spent*.95+(performance.now()-a)*.05;go()};
 const go=()=>{if(!id&&!CALMED&&(on&&cv||heroes.some(h=>h.vis)))id=requestAnimationFrame(step);if(!id)prev=0},still=()=>{if(cv&&on&&!id){zones();frame(0)}};
 function size(){const w=cv.clientWidth,h=cv.clientHeight;if(!w||!h)return;W=w;H=h;dp=Math.min(devicePixelRatio||1,2);cv.width=W*dp;cv.height=H*dp;zones();frame(0)}
 const tint=()=>{const n=document.documentElement.dataset.theme==='dark'?'dark':'light';if(n===th&&spr.size)return;th=n;C=HUE[n];spr=new Map()};
 function start(){cv=document.querySelector('.sky canvas');if(!cv)return;cx=cv.getContext('2d');tint();plan();size();new ResizeObserver(size).observe(cv);addEventListener('pointermove',e=>{if(e.pointerType==='mouse'){mx=e.clientX;my=e.clientY}},{passive:true});document.documentElement.addEventListener('pointerleave',()=>{mx=my=-1e4});addEventListener('scroll',still,{passive:true});document.fonts?.ready.then(()=>{zones();still()});go()}
 addEventListener('gch-theme',()=>{tint();if(cv){zones();frame(0)}heroes.forEach(h=>h.paint())});
 function show(x){on=x;document.documentElement.classList.toggle('flying',x);if(!cv)return;if(!x){cx.setTransform(1,0,0,1,0,0);cx.clearRect(0,0,cv.width,cv.height);return}zones();frame(0);go()}
 // ---- the large molecule on the home page. It turns by itself, and it can be turned by hand
 function hero(c,o={}){const x=c.getContext('2d'),m=get('C60'),h={vis:true,c,M:()=>M};let w=0,ht=0,r=1,M=mul(rot([1,0,0],.32),rot([0,0,1],.2)),sx=0,sp=0,hold=null,t0=0,k=o.intro&&!CALMED?0:1;const base=.0032,far=m.a.map((_,i)=>[R1(i+300)*2-1,R1(i+400)*2-1,R1(i+500)*2-1].map(v=>v*17));
  const io=t=>1-(1-cl(t,0,1))**4;
  h.paint=()=>{if(!w)return;x.setTransform(1,0,0,1,0,0);x.clearRect(0,0,c.width,c.height);const p=k<1;draw(x,m,w/2,ht/2,Math.min(w,ht)*.415/m.R,M,0,{dp:r,persp:26,deep:.62,grow:p?io(k*1.7):1,stk:p?io((k-.62)/.38):1,at:p?(a,i)=>{const e=io((k-R1(i+9)*.22)/.62);return[0,1,2].map(j=>far[i][j]*(1-e)+a.p[j]*e)}:null})};
  h.step=(now,d)=>{if(!h.vis)return;if(k<1){t0||=now;k=Math.min(1,(now-t0)/2000)}if(!hold){sx+=(base-sx)*.03*d;sp+=(0-sp)*.03*d}else{sx*=.6**d;sp*=.6**d}if(!hold)M=mul(rot([0,1,0],sx*d),mul(rot([1,0,0],sp*d),M));const a=nrm(M.slice(0,3)),b=nrm(add(M.slice(3,6),a,-dot(a,M.slice(3,6))));M=[...a,...b,...crs(a,b)];h.paint()};
  new ResizeObserver(()=>{w=c.clientWidth;ht=c.clientHeight;r=Math.min(devicePixelRatio||1,2);c.width=w*r;c.height=ht*r;h.paint()}).observe(c);new IntersectionObserver(e=>{h.vis=e[0].isIntersecting;go()}).observe(c);
  c.addEventListener('pointerdown',e=>{if(e.button)return;hold=[e.clientX,e.clientY];try{c.setPointerCapture(e.pointerId)}catch(_){}c.classList.add('held')});c.addEventListener('pointermove',e=>{if(!hold)return;const X=e.clientX-hold[0],Y=e.clientY-hold[1];hold=[e.clientX,e.clientY];M=mul(rot([0,1,0],X*.008),mul(rot([1,0,0],-Y*.008),M));sx=cl(X*.006,-.12,.12);sp=cl(-Y*.006,-.12,.12);if(CALMED)h.paint()});['pointerup','pointercancel','lostpointercapture'].forEach(n=>c.addEventListener(n,()=>{hold=null;c.classList.remove('held')}));tint();heroes.push(h);go();return h}
 document.addEventListener('DOMContentLoaded',start);
 return{show,hero,turn:()=>heroes[0]?.M(),get,names:Object.keys(M),sets:SETS,cost:()=>spent}
})();
