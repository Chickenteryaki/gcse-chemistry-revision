// The periodic table: choose an element to see it, or a family to light it up. The values are the ones on AQA's data sheet.
document.addEventListener('DOMContentLoaded',()=>{
 const E=GCH.elements,by=Object.fromEntries(E.map(e=>[e.s,e])),cells=$$('.el'),box=$('.eld'),fam=$('.famt'),B=$$('.fams button');let now='';
 const GAS=new Set('H He N O F Ne Cl Ar Kr Xe Rn'.split(' ')),LIQ=new Set(['Br','Hg']);
 const FAM={all:['','Choose an element to see its atom. Choose a family to light it up.'],
  g1:['Group 1: the alkali metals','Soft, reactive metals with 1 outer electron. They form 1+ ions. They get more reactive going down the group.'],
  g7:['Group 7: the halogens','Non-metals made of molecules with two atoms. They have 7 outer electrons and form 1− ions with metals. They get less reactive going down the group.'],
  g0:['Group 0: the noble gases','Unreactive gases made of single atoms. Their atoms have stable arrangements of electrons. Boiling points increase going down the group.'],
  tm:['Transition metals','Hard, strong metals with high melting points and densities. They form ions with different charges and coloured compounds, and many are useful catalysts.'],
  me:['Metals','Metals are on the left and towards the bottom. They react to form positive ions.'],
  nm:['Non-metals','Non-metals are on the right and towards the top. They do not form positive ions.']};
 const inFam=(e,f)=>f==='all'||(f==='g1'?e.g==='1'&&e.s!=='H':f==='g7'?e.g==='7':f==='g0'?e.g==='0':f==='tm'?e.g==='T':f==='me'?e.k==='m':e.k==='n');
 function family(f){press(B.find(b=>b.dataset.f===f),B);cells.forEach((c,i)=>{const on=inFam(by[c.dataset.s],f);c.classList.toggle('dim',!on);if(on&&f!=='all')Motion.go(c,[{transform:'none'},{transform:'scale(1.16)',offset:.4},{transform:'none'}],{duration:380,delay:Math.min(i*6,420)})});fam.innerHTML=(FAM[f][0]?`<b>${FAM[f][0]}.</b> `:'')+FAM[f][1]}
 // the shells of the first twenty elements
 function shells(e){const L=e.e,R=26+17*L.length,z=R*2+12,c=z/2;let s='';L.forEach((k,i)=>{const r=26+17*(i+1);s+=`<circle class="ln" cx="${c}" cy="${c}" r="${r}"/>`;const P=i===0?(k<2?[[-90,0]]:[[-90,-1],[-90,1]]):[0,1,2,3].flatMap(j=>{const m=Math.floor(k/4)+(j<k%4?1:0);return m===1?[[-90+90*j,0]]:m===2?[[-90+90*j,-1],[-90+90*j,1]]:[]});P.forEach(([a,o])=>{const t=a*Math.PI/180+o*6.2/r;s+=`<circle class="pt" cx="${c+r*Math.cos(t)}" cy="${c+r*Math.sin(t)}" r="4.4"/>`})});
  return`<svg class="fg" viewBox="0 0 ${z} ${z}" width="${z}" height="${z}" role="img" aria-label="Electrons in shells: ${L.join(', ')}">${s}<circle class="nuc" cx="${c}" cy="${c}" r="18"/><text class="b" x="${c}" y="${c+5}">${e.s}</text></svg>`}
 function pick(s,quiet){const e=by[s];if(!e)return;now=s;cells.forEach(c=>{c.setAttribute('aria-pressed',c.dataset.s===s);c.tabIndex=c.dataset.s===s?0:-1});const G=e.g==='T'?'Transition metals':e.g==='-'?'None: hydrogen is on its own':'Group '+e.g,ion=e.s==='H'?'':e.g==='1'?'1+':e.g==='2'?'2+':e.g==='7'?'1−':'';
  box.innerHTML=`<div class="elh"><span class="elb"><em>${e.a}</em><b>${e.s}</b><i>${e.z}</i></span><div><h2>${e.n}</h2><p>${e.k==='m'?'Metal':'Non-metal'}, ${GAS.has(s)?'gas':LIQ.has(s)?'liquid':'solid'} at room temperature</p></div></div><dl><div><dt>Relative atomic mass</dt><dd>${e.a}</dd></div><div><dt>Atomic (proton) number</dt><dd>${e.z}</dd></div><div><dt>Electrons in an atom</dt><dd>${e.z}</dd></div><div><dt>Group</dt><dd>${G}</dd></div><div><dt>Period</dt><dd>${e.p}</dd></div>${e.e?`<div><dt>Electronic structure</dt><dd>${e.e.join(',')}</dd></div>`:''}${ion?`<div><dt>Charge on its ion</dt><dd>${ion}</dd></div>`:''}</dl>${e.e?`<figure>${shells(e)}</figure>`:''}`;
  if(!quiet){Motion.lines([...box.children],{gap:50,y:8,t:300});history.replaceState(null,'','#'+s);if(innerWidth<=900)box.scrollIntoView({block:'nearest',behavior:CALM?'auto':'smooth'})}}
 cells.forEach(c=>c.onclick=()=>pick(c.dataset.s));B.forEach(b=>b.onclick=()=>family(b.dataset.f));
 // the arrow keys move around the table
 $('.ptab').addEventListener('keydown',e=>{const d={ArrowLeft:[0,-1],ArrowRight:[0,1],ArrowUp:[-1,0],ArrowDown:[1,0]}[e.key];if(!d||!e.target.matches('.el'))return;e.preventDefault();let r=+e.target.dataset.r,c=+e.target.dataset.c;for(let i=0;i<18;i++){r+=d[0];c+=d[1];const x=cells.find(k=>+k.dataset.r===r&&+k.dataset.c===c);if(x){x.focus();pick(x.dataset.s);return}}});
 $('.print').onclick=()=>print();family('all');pick(by[location.hash.slice(1)]?location.hash.slice(1):'Na',1);
 if(!CALM)cells.forEach(c=>Motion.go(c,[{opacity:0,transform:'scale(.7)'},{opacity:1,transform:'none'}],{duration:340,delay:(+c.dataset.r+ +c.dataset.c)*16,fill:'backwards'}))
});
