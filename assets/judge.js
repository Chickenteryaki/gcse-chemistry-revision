// Reading typed answers. Nothing here touches the page, so check.py can test every model answer with it.
const SUB='₀₁₂₃₄₅₆₇₈₉',SUP='⁰¹²³⁴⁵⁶⁷⁸⁹';
const flatDigits=t=>t.replace(/[₀-₉]/g,c=>SUB.indexOf(c)).replace(/[−–—]/g,'-').replace(/[\u00a0\u202f\u2009]/g,' ');
// ---- numbers: 3/4, 2.5, 4.5 × 10^-6, −7, 3+ (a charge)
function readAnswer(t){
 let s=flatDigits(t).replace(/[⁻⁺⁰¹²³⁴-⁹]+/g,x=>'^'+[...x].map(c=>c==='⁻'?'-':c==='⁺'?'':SUP.indexOf(c)).join('')).trim().toLowerCase().replace(/[−–—]/g,'-').replace(/\u202f|\u00a0/g,' ').replace(/^[a-z]\s*=\s*/,'').replace(/£/g,'').replace(/(\d),(?=\d{3}(?!\d))/g,'$1').replace(/(\d) (?=\d{3}(?!\d))/g,'$1');
 s=s.replace(/sqrt|root/g,'√').replace(/\bpi\b|pi/g,'π').replace(/×|\*/g,'*').replace(/÷/g,'/').replace(/²/g,'^2').replace(/³/g,'^3');
 s=s.replace(/(\d)\s*x\s*(?=10\s*[\^-])/g,'$1*').replace(/(\d)e([+-]?\d+)/g,'$1*10^$2').replace(/(\*\s*10)\s*(-\s*\d+)/g,'$1^$2').replace(/^(\d+)\s*([+-])$/,'$2$1');
 // units that were typed after the number
 s=s.replace(/\s*(°?c\s*(\/|per)\s*(g|gram|cm\^?3)|(kj|g)\s*(\/|per)\s*mol(e)?|mol\s*\/\s*dm\^?3|[km]j|v|volts?)\s*$/,'');s=s.replace(/\s*(%|°|degrees?|(cm|dm|m)\^?3\s*(\/|per)\s*(s|sec|secs|seconds?|min|minutes?)|(nm|pm|cm|dm|mm|km|m)(\^?[23])?|g\/[cd]m\^?3|g\/s|kg\/m\^?3|°c|km\/h|mph|m\/s(\^2)?|kg|g|ml|litres?|hours?|minutes?|mins?|seconds?|secs?|s|h|days?|years?|p|n)\s*$/,'');
 s=s.replace(/^(about|pattern|year|the)\s+/,'').replace(/^(\d+)(st|nd|rd|th)\b/,'$1');
 s=s.replace(/(\s+(?:[a-z]{2,}|m|g|s|h)(\^[23])?|\s*%|\s*°c?)+\s*$/,'');
 s=s.replace(/^(-?\d+)\s+(\d+)\s*\/\s*(\d+)$/,(m,a,b,c)=>a[0]==='-'?`(${a}-${b}/${c})`:`(${a}+${b}/${c})`);
 if(!s||!/^[\d.+\-*/^()√π\s]+$/.test(s))return NaN;
 const k=s.match(/\d+\.?\d*|\.\d+|[+\-*/^()√π]/g)||[];if(k.join('')!==s.replace(/\s/g,''))return NaN;let i=0;
 const sum=()=>{let v=prod();while(k[i]==='+'||k[i]==='-')v=k[i++]==='+'?v+prod():v-prod();return v};
 const prod=()=>{let v=neg();for(;;){if(k[i]==='*'){i++;v*=neg()}else if(k[i]==='/'){i++;v/=neg()}else if(i<k.length&&(/[(√π]/.test(k[i][0])||/[\d.]/.test(k[i][0])&&/[)π]/.test(k[i-1])))v*=pow();else return v}};
 const neg=()=>k[i]==='-'?(i++,-neg()):k[i]==='+'?(i++,neg()):pow();
 const pow=()=>{const v=atom();if(k[i]==='^'){i++;return v**neg()}return v};
 const atom=()=>{const c=k[i++];if(c==='('){const v=sum();if(k[i++]!==')')throw 0;return v}if(c==='√')return Math.sqrt(k[i]==='√'?atom():atom());if(c==='π')return Math.PI;if(c===undefined||!/[\d.]/.test(c[0]))throw 0;return +c};
 try{const v=sum();return i===k.length&&Number.isFinite(v)?v:NaN}catch(e){return NaN}}
// ---- formulae and equations: H2O, Ca2+ or Ca^2+, 2Na + Cl2 -> 2NaCl
const Chem=(()=>{
 const ST=/^\((s|l|g|aq)\)/i;
 const norm=t=>flatDigits(t).replace(/[⁰¹²³⁴-⁹]/g,c=>SUP.indexOf(c)).replace(/⁺/g,'+').replace(/⁻/g,'-').replace(/½/g,'1/2').replace(/[·•∙⋅]/g,'.').replace(/<\s*[-=]+\s*>/g,' > ').replace(/[⟶→⇌⇋↔⇄⇒➔]/g,' > ').replace(/(?<=[A-Za-z0-9)^])-->/g,'- > ').replace(/[-=]+>/g,' > ').replace(/=/g,' > ').replace(/[{}_]/g,'').replace(/\s+/g,' ').trim();
 // a plus sign joins two substances when a substance follows it. Otherwise it is a charge
 function terms(s){const out=[];let a='';for(let i=0;i<s.length;i++){const r=s.slice(i+1).trimStart();if(s[i]==='+'&&a.trim()&&!/\^\d*$/.test(a)&&/^[A-Za-z0-9(]/.test(r)&&!ST.test(r)){out.push(a.trim());a=''}else a+=s[i]}out.push(a.trim());return out}
 function read(t){const s=norm(t);if(!s||!/^[A-Za-z0-9()+\-^>/. ]+$/.test(s))return null;const p=s.split('>');if(p.length>2||p.some(x=>!x.trim()))return null;const S=p.map(()=>[]);
  for(let i=0;i<p.length;i++)for(let x of terms(p[i])){const e=x.match(/^(.+?)\s*-\s*(\d*)\s*e\s*\^?-?$/);if(e&&p.length===2){S[1-i].push({n:+(e[2]||1),f:'e-',st:''});x=e[1].trim()}
   const m=x.match(/^(\d+\/\d+|\d*\.?\d+)?\s*(.+?)\s*(\((?:s|l|g|aq)\))?$/i);if(!m)return null;let f=m[2].replace(/[\s^]/g,'');if(!/^[A-Za-z(]/.test(f))return null;if(f==='e')f='e-';const n=m[1]?(m[1].includes('/')?m[1].split('/').reduce((a,b)=>a/b):+m[1]):1;const old=S[i].find(y=>y.f===f);if(old)old.n+=n;else S[i].push({n,f,st:(m[3]||'').toLowerCase()})}
  return S}
 // ok, or the kind of mistake: case, state, coef (formulae right, numbers wrong), no, bad
 function same(A,B,low,st){if(A.length!==B.length)return'no';let k=0,co=true,ss=true;for(let i=0;i<A.length;i++){if(A[i].length!==B[i].length)return'no';for(const b of B[i]){const a=A[i].find(a=>low?a.f.toLowerCase()===b.f.toLowerCase():a.f===b.f);if(!a)return'no';const r=a.n/b.n;k||=r;if(Math.abs(r-k)>1e-9)co=false;if(st&&a.st!==b.st)ss=false}}if(B.length===1&&k!==1)co=false;return!co||!(k>0)?'coef':!ss?'state':'ok'}
 function judge(text,acc,st){const A=read(text);if(!A)return'bad';let best='no';for(const x of acc){const B=read(x),r=same(A,B,false,st);if(r==='ok')return'ok';if(r!=='no')best=r;else if(best==='no'&&same(A,B,true,0)!=='no')best='case'}return best}
 const sub=f=>f.replace(/(?<=[A-Za-z)])(\d+)/g,'<sub>$1</sub>').replace('.','·');
 function one(x){const m=x.match(/^(\d+\/\d+|\d*\.?\d+)?\s*(.*?)\s*(\((?:s|l|g|aq)\))?$/i);let f=m[2].replace(/\s/g,''),q='';const c=f.match(/^(.*?)\^(\d*[+-]?)$/);if(c){f=c[1];q=c[2]}else{const d=f.match(/^(.*?)(\d*)([+-])$/);if(d){f=d[1];if(!d[2])q=d[3];else if(/^[A-Z][a-z]?$/.test(f))q=d[2]+d[3];else if(d[2].length>1){f+=d[2].slice(0,-1);q=d[2].slice(-1)+d[3]}else{f+=d[2];q=d[3]}}}
  return (m[1]||'')+sub(f)+(q?`<sup>${q.replace('-','−')}</sup>`:'')+(m[3]?`<span class="ss">${m[3].toLowerCase()}</span>`:'')}
 // how the typed text will be read, set out properly
 const show=t=>{const rv=/[⇌⇋↔⇄]|<\s*[-=]+\s*>/.test(t),s=norm(t).replace(/[^A-Za-z0-9()+\-^>/. ]/g,'');return s.split('>').map(p=>terms(p).map(x=>{const e=x.match(/^(.+?)\s*-\s*(\d*)\s*e\s*\^?-?$/);return e?one(e[1].trim())+' − '+e[2]+'e<sup>−</sup>':one(x)}).join(' + ')).join(` <span class="ar">${rv?'⇌':'→'}</span> `)};
 return{read,judge,show}})();
// ---- words. ok, near (one or two letters out), no
const plainWord=t=>t.toLowerCase().replace(/[−–—-]/g,' ').replace(/[^a-z0-9() ]/g,' ').replace(/\s+/g,' ').trim().replace(/^(an?|the|it is|its) /,'').replace(/sulph/g,'sulf').replace(/aluminum/g,'aluminium');
function lev(a,b){const d=[...Array(b.length+1).keys()];for(let i=1;i<=a.length;i++){let p=d[0];d[0]=i;for(let j=1;j<=b.length;j++){const t=d[j];d[j]=Math.min(d[j]+1,d[j-1]+1,p+(a[i-1]===b[j-1]?0:1));p=t}}return d[b.length]}
// ethane, ethene and ethanol are different substances, so one is never a spelling mistake for another
const STEM='(?:(?:di|tri|tetra)?(?:chloro|bromo|fluoro|iodo))?(?:meth|eth|prop|but|pent|hex|hept|oct|non|dec)',ORG=new RegExp('^(?:(?:meth|eth|prop|but)yl )?(?:poly\\()?'+STEM+'(?:an|en)(?:e|ol|al|oate|oic acid|ediol|edioic acid)s?\\)?$|^(?:alkanes?|alkenes?|alcohols?|esters?|ethers?|polyesters?|polymers?|monomers?|carboxylic acids?)$');
const organic=w=>w.replace(/\bpoly ?\(? ?((?:chloro|fluoro|bromo|tetra|di)*(?:eth|prop|but|pent|styr|chlor|fluor)[a-z]*) ?\)?/,'poly($1)').replace(/^((?:meth|eth|prop|but)yl)(?=(?:meth|eth|prop|but)an)/,'$1 ').replace(/^poly\(thene\)$|^polythene$/,'poly(ethene)');
// chloride and chlorine, sulfate and sulfide, or iron(II) and iron(III) are different too. An answer with ^ in it is the symbol of an ion
const INORG=/\b(?:chlor|brom|iod|fluor|sulf|nitr|carbon|ox|hydrox)(?:ide|ine|ate|ite)s?\b|\b(?:iron|copper)\(i+\)/g,inorg=w=>(w.match(INORG)||[]).join(' ');
const nameOf=t=>organic(plainWord(t)).replace(/\b(iron|copper) ?\(? ?(iii|ii|3|2)(?![a-z0-9]) ?\)?/,(m,a,n)=>a+'('+({2:'ii',3:'iii'}[n]||n)+')');
function judgeWord(t,acc){const S=acc.filter(x=>x.includes('^'));if(S.length&&/[+\-⁺⁻−–]\s*$/.test(t)&&Chem.judge(t,S)==='ok')return'ok';acc=acc.filter(x=>!x.includes('^'));const a=nameOf(t);if(!a)return'bad';const L=acc.map(nameOf);if(!L.includes(a)&&/aerobic/.test(a)&&!L.some(b=>/anaerobic/.test(a)===/anaerobic/.test(b)))return'no';return L.includes(a)?'ok':ORG.test(a.replace(/^\d /,'').replace(/ \d /g,''))?(L.some(b=>b===a+'s'||a===b+'s')?'ok':'no'):L.some(b=>b.length>5&&lev(a,b)<=(b.length>11?2:1)&&(!inorg(a)||inorg(a)===inorg(b)))?'near':'no'}
const judgeShells=(t,acc)=>{const a=(flatDigits(t).match(/\d+/g)||[]).join(',');return!a?'bad':acc.includes(a)?'ok':'no'};
// boxes for the numbers in front of each formula. An empty box means 1. Any multiple is fine
function judgeBalance(v,c,fixed){const x=v.map(s=>s.trim()===''?1:/^\d+$/.test(s.trim())?+s:NaN);if(x.some(Number.isNaN))return'bad';const k=x[0]/c[0];return k>0&&x.every((y,i)=>Math.abs(y/c[i]-k)<1e-9)&&(!fixed||k===1)?'ok':'no'}
function judgeNumbers(p,texts){const x=texts.map(readAnswer),each=x.map((v,i)=>{const b=p.z?Math.abs(p.v[i]):p.v[i];if(p.z)v=Math.abs(v);return Number.isNaN(v)?'bad':Math.abs(v-b)<=p.e*1.0001+1e-9*Math.abs(b)?'ok':b&&Math.abs(v+b)<=1e-9*Math.abs(b)?'sign':Math.abs(v-b)<=.02*Math.abs(b)||[1,2,3].some(k=>v!==b&&(v%1||Math.abs(b)>=1000)&&+v.toPrecision(k)===b)?'near':'no'});
 return{r:each.includes('bad')?'bad':each.every(e=>e==='ok')?'ok':each.includes('no')?'no':each.includes('sign')?'sign':'near',each}}
if(typeof module!=='undefined')module.exports={readAnswer,Chem,judgeWord,judgeShells,judgeBalance,judgeNumbers};
