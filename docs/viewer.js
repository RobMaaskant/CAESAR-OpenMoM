'use strict';
const $=id=>document.getElementById(id), rad=Math.PI/180;
const briefs=window.projects;
// Aggregate only on the canonical public site. No visitor IDs or user input.
function countAction(kind,item){
 if(window.embedded||location.origin!=='https://robmaaskant.github.io'||
    !location.pathname.startsWith('/CAESAR-OpenMoM/')||navigator.globalPrivacyControl||
    navigator.doNotTrack==='1'||navigator.webdriver)return;
 try{
  fetch('https://caesar-openmom-impact.pages.dev/e',{method:'POST',
   mode:'no-cors',credentials:'omit',referrerPolicy:'strict-origin',
   keepalive:true,body:kind+':'+item}).catch(()=>{});
 }catch{}
}
if(!window.embedded){
 const visit=()=>{if(document.visibilityState==='visible'){
   document.removeEventListener('visibilitychange',visit);
   countAction('visit','home');
 }};
 document.addEventListener('visibilitychange',visit);visit();
 document.addEventListener('click',e=>{
  const a=e.target.closest('a');
  if(!a||!e.isTrusted)return;
  const link=a.getAttribute('href')||'';
  if(link==='Examples.zip'||link.endsWith('-Examples.zip'))countAction('zip','examples');
  if(link==='main.pdf')countAction('pdf','theory');
  if(link==='challenges/pythonmom.zip')countAction('zip','pythonmom');
  const study=briefs.find(p=>link==='challenges/'+p.id+'.pdf');
  if(study)countAction('pdf',study.id);
  if(a.id==='reference-source'){
   const key=Object.keys(window.referenceScripts||{}).find(k=>window.referenceScripts[k][0]===a.download);
   if(key)countAction('ref',key);
  }
 },true);
}
// Standard GitHub project Pages URLs identify the release owner and repo.
// The standalone file already includes the exact starter for its version.
if(!window.embedded){
 const owner=location.hostname.match(/^([a-z0-9-]+)\.github\.io$/i);
 const repo=location.pathname.split('/')[1];
 if(owner&&/^[a-z0-9_-][a-z0-9._-]*$/i.test(repo)&&repo!=='index.html'){
  const release=document.createElement('a');
  release.href=location.origin==='https://robmaaskant.github.io'&&repo==='CAESAR-OpenMoM'
   ?'https://github.com/RobMaaskant/CAESAR-OpenMoM/releases/download/v0.1.0/CAESAR-OpenMoM-0.1.0-Examples.zip':'Examples.zip';
  release.textContent='Download Examples ZIP ↓';
  release.className='button';
  document.querySelector('#try .actions').prepend(release);
 }
}
$('copy-start').onclick=async e=>{
 const p=$('first-message');
 try{await navigator.clipboard.writeText(p.textContent);countAction('copy','starter');$('copy-start').textContent='Copied ✓'}
 catch{const range=document.createRange();range.selectNodeContents(p);window.getSelection().removeAllRanges();window.getSelection().addRange(range);$('copy-start').textContent='Selected · copy text'}
};
function projectCard(p,i,hero=false){
 const card=document.createElement('article');
 card.className=hero?'feature':'project';
 const file='challenges/'+p.id;
 const source=p.id==='pythonmom'&&window.referenceScripts?'<a href="'+file+'.zip" download="pythonmom.zip">Python package ↓</a>':'';
 const links='<div class="links"><button>Copy prompt</button><a href="'+file+'.pdf" download="'+p.id+'.pdf">Report PDF ↓</a>'+source+'</div>';
 const title='<small>'+String(i+1).padStart(2,'0')+' &nbsp; / &nbsp; '+p.tag.toUpperCase()+'</small>';
 const image='<button class="inspect" aria-label="Explore '+p.title+'"><img src="'+file+'.png" alt="'+p.caption+'"><span>Explore ↗</span></button>';
 card.innerHTML=title+'<h3>'+p.title+'</h3>'+image+'<strong>'+p.heading+'</strong><p>'+p.prompt+'</p>'+links;
 if(window.embedded)card.querySelectorAll('a,img').forEach(el=>{
  const attr=el.tagName==='IMG'?'src':'href',path=el.getAttribute(attr);el.setAttribute(attr,window.embedded[path])
 });
 card.querySelector('.inspect').onclick=()=>openStudy(p);
 const options={array:['3D beam','2D cut','Voltages'],plate:['Currents','60°','90°','RCS curve'],yagi:['3D beam','2D cuts','Currents'],lens:['3D beam','2D cut','Gap sweep'],coupling:['Resistance','Reactance','S-parameters','Gain'],huygens:['Electric J','Magnetic M','Field','Error'],mie:['Ex','Ez','Hy','Real Ex','Imaginary Ex'],focus:['Focus','Steering','Equal V','2D cut','Drives'],pythonmom:['Impedance','2D pattern'],printed:['Reflection','Coupling','2D cuts','Even / odd']};
 const views=document.createElement('div');views.className='quickviews';
 options[p.id].forEach((name,j)=>{const b=document.createElement('button');b.textContent=name;b.onclick=()=>openStudy(p,j);views.append(b)});
 card.querySelector('.inspect').after(views);
 const btn=card.querySelector('.links button');
 btn.onclick=async()=>{
  const task='Read AGENTS.md and docs/API.md. Work in a new project folder. '+p.prompt+' Produce a PDF showing the geometry, excitation, mesh, numerical results, independent checks and limitations. Include the AI product, exact model when available, software versions, hardware and commands. Attach the PDF, source code and numerical samples. Mark all unexecuted tests explicitly.';
  try{await navigator.clipboard.writeText(task);countAction('copy',p.id);btn.textContent='Copied ✓';setTimeout(()=>btn.textContent='Copy prompt',2500)}
  catch{let t=card.querySelector('textarea')||document.createElement('textarea');t.value=task;card.append(t);t.select()}
 };
 return card
}
$('featured').append(projectCard(briefs[0],0,true));
briefs.slice(1).forEach((p,i)=>$('cards').append(projectCard(p,i+1)));
const custom=document.createElement('article');
custom.className='project custom';
custom.innerHTML='<small>YOUR PROJECT</small><h3>What would you change?</h3><p>Start from a challenge and ask a new question. Your draft stays in this browser.</p><label>Starting point<select id="seed"></select></label><label>Your change<textarea id="variation" rows="4">Move the focus to (0.5, 0, 1.8) wavelengths. Repeat with one failed element and compare the peak field and sidelobes.</textarea></label><div class="links"><button>Copy custom prompt</button><a href="#try">How to run it ↓</a></div>';
$('cards').append(custom);
briefs.forEach(p=>$('seed').add(new Option(p.title,p.id)));
$('seed').value='focus';
$('seed').onchange=()=>{$('variation').value='';$('variation').placeholder='Describe the new geometry, excitation or output you want.'};
custom.querySelector('button').onclick=async e=>{
 const p=briefs.find(v=>v.id===$('seed').value);
 const draft='Read AGENTS.md and docs/API.md. In a separate folder adapt this brief. '+p.prompt+' '+$('variation').value.trim()+' State assumptions and keep original files unchanged. Deliver runnable code, samples and an illustrated PDF with geometry, setup, validation, limitations, commands, solver versions and AI model if known. Flag any tests you could not execute.';
 try{await navigator.clipboard.writeText(draft);countAction('copy','custom');e.target.textContent='Copied ✓';setTimeout(()=>e.target.textContent='Copy custom prompt',2500)}
 catch{const box=$('draft')||document.createElement('textarea');box.id='draft';box.value=draft;custom.append(box);box.select()}
};
const initialVariation=$('variation').value;
const topics={
 'All projects':null,'Python solver':['pythonmom'],'Antenna design':['yagi','printed','lens','focus'],
 'Fields & synthesis':['focus','mie','huygens'],'Scattering':['plate','mie'],'Coupling':['coupling','printed']
};
for(const [topic,keys] of Object.entries(topics)){
 const button=document.createElement('button');button.textContent=topic;button.setAttribute('aria-pressed',String(!keys));
 button.onclick=()=>{
  for(const other of $('filters').children)other.setAttribute('aria-pressed',String(other===button));
  briefs.slice(1).forEach((p,i)=>$('cards').children[i].hidden=!!keys&&!keys.includes(p.id));
  if(keys&&(!$('variation').value.trim()||$('variation').value===initialVariation)){
   $('seed').value=keys[0];$('seed').onchange();
  }
 };
 $('filters').append(button);
}
const palette=[[32,38,106],[22,139,218],[104,241,206],[255,212,96],[255,103,73]];
function color(t){
 let x=Math.max(0,Math.min(3.999,t*4)),i=Math.floor(x);
 return 'rgb('+palette[i].map((v,j)=>Math.round(v+(x-i)*(palette[i+1][j]-v))).join(',')+')';
}
function surface(c){
 const w=c.clientWidth,h=c.clientHeight,r=Math.min(devicePixelRatio,2);
 if(c.width!==Math.round(w*r)||c.height!==Math.round(h*r)){c.width=w*r;c.height=h*r}
 const ctx=c.getContext('2d');ctx.setTransform(r,0,0,r,0,0);ctx.clearRect(0,0,w,h);
 return [ctx,w,h]
}
const scene=$('scene'),choices={
 sphere:['MoM current','Mie current','Instantaneous |J|'],
 box:['CFIE current','EFIE current','MFIE current','3D scattering + box','Scattering only'],
 dipole:['Gain + current','Gain only','Strip current']
};
let model='sphere',angle=-.62,tilt=.32,drag=null,spin=!matchMedia('(prefers-reduced-motion: reduce)').matches,last=0,phase=0;
function gainMesh(p,rcs=false){
 const vertices=[],faces=[],values=[],peak=Math.max(...p.flat());
 p.forEach((row,i)=>row.forEach((g,j)=>{
  let a=i*5*rad,b=j*5*rad,r=rcs?Math.sqrt(g/peak):g/peak;
  vertices.push([r*Math.cos(a)*Math.sin(b),r*Math.sin(a)*Math.sin(b),r*Math.cos(b)]);
  values.push(g);
  if(j<36){let u=i*37+j,v=((i+1)%72)*37+j;faces.push([u,v,u+1],[v,v+1,u+1])}
 }));
 return {vertices,faces,current:faces.map(f=>10*Math.log10(Math.max(1e-6,f.reduce((v,i)=>v+values[i],0)/3)))}
}
const pattern=gainMesh(gallery.dipole.pattern),rcsMesh=gainMesh(scattering.sigma_m2,true);
function reset(){angle=model==='dipole'?-.4:-.62;tilt=model==='dipole'?.6:model==='box'?.52:.32;phase=0;draw()}
function draw(){
 const [ctx,w,h]=surface(scene),sel=$('layer').selectedIndex,data=gallery[model],gain=model==='dipole'&&sel!==2;
 const size=Math.min(w*.405,(h-145)*.47),cx=w*.49,cy=h*.50,rcs=model==='box'&&sel>2;
 const sa=Math.sin(angle),ca=Math.cos(angle),st=Math.sin(tilt),ct=Math.cos(tilt);
 function project([x,y,z]){
  const X=x*ca-y*sa,Y=x*sa+y*ca;
  return [cx+size*X,cy+size*(st*Y-ct*z),ct*Y+st*z]
 }
 ctx.strokeStyle='#7898bd38';ctx.lineWidth=.8;
 for(let r of [1.035,1.12]){
  ctx.beginPath();ctx.arc(cx,cy,r*size,0,Math.PI*2);ctx.stroke()
 }
 for(let i=0;i<360;i+=5){
  const c=Math.cos(i*rad),s=Math.sin(i*rad),r=i%30===0?1.08:1.101;
  ctx.beginPath();ctx.moveTo(cx+size*r*c,cy+size*r*s);ctx.lineTo(cx+size*1.12*c,cy+size*1.12*s);ctx.stroke()
 }
 function paint(d,vals,scale,low,high,alpha){
  const points=d.vertices.map(([x,y,z])=>project([x*scale,y*scale,(z+(d===gallery.box?.1:0))*scale]));
  const polys=d.faces.map(([a,b,c],i)=>[points[a],points[b],points[c],vals[i],points[a][2]+points[b][2]+points[c][2]]);
  polys.sort((a,b)=>a[4]-b[4]);
  ctx.globalAlpha=alpha;
  for(let [a,b,c,v,z] of polys){
   if(model==='sphere' && z<-.3)continue;
   ctx.fillStyle=color((v-low)/(high-low));
   ctx.strokeStyle=alpha===1?'rgba(0,15,32,.38)':'rgba(170,245,255,.28)';
   ctx.lineWidth=alpha===1?.58:.46;
   ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.lineTo(c[0],c[1]);ctx.closePath();
   ctx.fill();ctx.stroke()
  }
  ctx.globalAlpha=1;
 }
 let vals=data.current;
 if(model==='sphere'&&sel===1)vals=data.mie;
 if(model==='sphere'&&sel===2)vals=data.re.map((row,i)=>20*Math.log10(Math.max(1e-12,Math.hypot(...row.map((v,k)=>v*Math.cos(phase)-data.im[i][k]*Math.sin(phase))))));
 if(model==='box'&&!rcs)vals=data.methods.map(row=>row[[2,0,1][sel]]);
 let high=Math.ceil(Math.max(...data.current)),low=high-30;
 if(rcs){
  high=Math.ceil(10*Math.log10(Math.max(...scattering.sigma_m2.flat())));low=high-25;
  paint(rcsMesh,rcsMesh.current,1,low,high,.78);
  if(sel===3)paint(data,data.current,.63,Math.max(...data.current)-30,Math.max(...data.current),.92)
 }else if(gain){
  paint(pattern,pattern.current,1,-12,2.2,.72);
  high=2.2;low=-12;
  if(sel===0)paint(data,data.current,2.25,Math.max(...data.current)-30,Math.max(...data.current),1)
 }else paint(data,vals,model==='sphere'?1:model==='box'?1.91:3.85,low,high,1);
 ctx.font='11px monospace';ctx.lineWidth=1.5;
 [[1,0,0],[0,1,0],[0,0,1]].forEach((v,i)=>{
  const [x,y]=project(v),a=39,b=h-65;
  ctx.strokeStyle=ctx.fillStyle=['#ffbe87','#61ebc8','#8cc3ff'][i];
  ctx.beginPath();ctx.moveTo(a,b);ctx.lineTo(a+25*(x-cx)/size,b+25*(y-cy)/size);ctx.stroke();
  ctx.fillText('xyz'[i],a+34*(x-cx)/size-3,b+34*(y-cy)/size+3)
 });
 $('hi').textContent=high;$('lo').textContent=low;
 $('case').textContent=({sphere:'SPHERE   /   2,420 TRIANGLES',box:'PEC BOX   /   1,848 RWGs',dipole:'DIPOLE   /   1 GHz'})[model];
 $('explain').textContent=rcs?'CFIE · radius ∝ √σ · color in dBsm · 5° grid'+(sel===3?' · inset current spans 30 dB':''):gain?'Radius ∝ linear gain · color in dBi · 5° grid'+(sel===0?' · strip current spans 30 dB':''):'Surface current · dB re 1 A/m · drag to rotate'+(model==='sphere'&&sel===2?' · phase '+Math.round(phase/rad%360)+'°':'');
}
function choose(name){
 if(window.referenceScripts){
 const ref=$('reference-source'),[file,data]=window.referenceScripts[name];
 ref.textContent='MATLAB · '+({sphere:'Dielectric sphere',dipole:'Dipole',box:'PEC box'})[name]+' ↓';
 ref.href='data:text/plain;base64,'+data;ref.download=file;
 }
 model=name;$('layer').replaceChildren(...choices[name].map(x=>new Option(x,x)));
 if(name==='box')$('layer').selectedIndex=3;
 document.querySelectorAll('[data-model]').forEach(b=>b.classList.toggle('on',b.dataset.model===name));reset()
}
document.querySelectorAll('[data-model]').forEach(b=>b.onclick=()=>choose(b.dataset.model));
$('layer').onchange=draw;$('reset').onclick=reset;
function setSpin(s){spin=s;$('spin').textContent=s?'Pause':'Rotate'}
$('spin').onclick=()=>setSpin(!spin);
scene.onpointerdown=e=>{drag=[e.clientX,e.clientY];scene.setPointerCapture(e.pointerId);setSpin(false)};
scene.onpointermove=e=>{if(!drag)return;angle+=(e.clientX-drag[0])*.009;tilt+=(e.clientY-drag[1])*.009;drag=[e.clientX,e.clientY];draw()};
scene.onpointerup=scene.onpointercancel=()=>drag=null;
scene.onkeydown=e=>{if(!e.key.startsWith('Arrow'))return;e.preventDefault();setSpin(false);angle+=e.key==='ArrowRight'?.12:e.key==='ArrowLeft'?-.12:0;tilt+=e.key==='ArrowUp'?.12:e.key==='ArrowDown'?-.12:0;draw()};
function frame(t){
 if(spin&&t-last>48&&scene.getBoundingClientRect().bottom>0&&scene.getBoundingClientRect().top<innerHeight){
  let dt=Math.min(100,t-last);last=t;
  if(model==='sphere'&&$('layer').selectedIndex===2)phase+=dt*.0015;else angle+=dt*.00012;
  draw()
 }
 requestAnimationFrame(frame)
}
choose(model);setSpin(spin);requestAnimationFrame(frame);

const sphere=results.sphere,patchData=gallery.patch;
$('stats').innerHTML=[['7,260','unknowns'],...sphere.relativeL2.map((v,i)=>[(100*v).toFixed(2)+'%',(i?'Hy':'Ex')+' relative L2 error'])].map(([n,k])=>'<span><strong>'+n+'</strong>'+k+'</span>').join('');
function plot(id,out,x,lines,labels,unit,axis,initial,shade=false){
 const el=$(id),[ctx,w,h]=surface(el),left=48,right=w-15,top=28,bottom=h-46;
 const colors=['#63edce','#ffb36b','#baabff'],flat=lines.flat().filter(Number.isFinite),min=Math.min(...flat),max=Math.max(...flat);
 const X=v=>left+(right-left)*(v-x[0])/(x.at(-1)-x[0]||1),Y=v=>bottom-(bottom-top)*(v-min)/(max-min||1);
 if(shade){ctx.fillStyle='#153653';ctx.fillRect(X(-1),top,X(1)-X(-1),bottom-top)}
 ctx.font='12px system-ui';ctx.fillStyle='#b4c7d8';ctx.textAlign='right';
 for(let i=0;i<5;i++){
  let y=min+(max-min)*i/4;
  ctx.fillText(y.toFixed(max-min<1?3:1),left-6,Y(y)+4);
  ctx.strokeStyle='#38506a';ctx.beginPath();ctx.moveTo(left,Y(y));ctx.lineTo(right,Y(y));ctx.stroke()
 }
 ctx.textAlign='center';const n=w<500?2:4;
 for(let i=0;i<=n;i++){let v=x[0]+(x.at(-1)-x[0])*i/n;ctx.fillText(+v.toFixed(3),X(v),bottom+18)}
 ctx.fillText(axis,(left+right)/2,h-5);ctx.fillText(unit,left,15);
 lines.forEach((ys,j)=>{
  ctx.strokeStyle=colors[j];ctx.lineWidth=j?1.8:3;ctx.setLineDash(j===1?[6,4]:j===2?[2,3]:[]);
  ctx.beginPath();ys.forEach((v,i)=>{
   if(!Number.isFinite(v))return;
   let a=X(x[i]),b=Y(v);
   if(ys.includes(null)){ctx.fillStyle=colors[j];ctx.fillRect(a-3.5,b-3.5,7,7);return}
   if(i===0||(shade||axis==="z / λ")&&x[i]-x[i-1]>.015)ctx.moveTo(a,b);else ctx.lineTo(a,b);
   if(x.length<10){ctx.fillStyle=colors[j];ctx.fillRect(a-3,b-3,6,6)}
  });ctx.stroke()
 });
 ctx.setLineDash([]);
 const show=i=>$(out).textContent=axis+' '+x[i].toFixed(3)+'   ·   '+lines.map((l,j)=>labels[j]+' '+(l[i]===null?'—':l[i].toFixed(3)+' '+unit)).join('   /   ');
 show(initial);
 el.onpointermove=e=>show(x.reduce((best,v,i)=>Math.abs(X(v)-e.offsetX)<Math.abs(X(x[best])-e.offsetX)?i:best,0));
}
function loadPower(matched=false){
 const a=results.dipole,[r,x]=a.ohm,z=+$('load').value;
 const ratio=matched?1:4*r*z/((r+z)**2+x**2);
 $('ohms').textContent=matched?'89.33 − j41.15 Ω':z+' Ω';
 $('power').textContent=(ratio*a.load_uW).toFixed(4)+' µW';
 $('fill').style.width=100*ratio+'%';$('eff').textContent=(100*ratio).toFixed(2)+'% of available power';
 $('match').classList.toggle('on',matched);$('real').classList.toggle('on',!matched&&z===50);
}
$('match').onclick=()=>loadPower(true);$('real').onclick=()=>{$('load').value=50;loadPower()};
$('load').oninput=()=>loadPower();loadPower();
const ideal=u=>Math.abs(u)>=1?0:Math.cos(Math.PI*u/2)**2/(1-u*u);
let mean=0;
for(let i=0;i<10000;i++)mean+=ideal((i+.5)/10000)/10000;
const angles=Array.from({length:361},(_,i)=>i),wire=angles.map(a=>ideal(Math.cos(a*rad))/mean);
function charts(){
 const linear=$('linear').checked,fmt=x=>linear?x:Math.max(-40,10*Math.log10(x));
 plot('cut','cutRead',angles,[results.dipole.gainCut_dBi.map(v=>fmt(10**(v/10))),wire.map(fmt)],['Strip','Wire'],linear?'linear':'dBi','φ (deg)',90);
 const d=$('delta').checked,q=$('quantity').selectedIndex;
 plot('axial','axisRead',sphere.zLambda,d?[sphere.Ex.map((v,i)=>v-sphere.mieEx[i])]:[sphere.Ex,sphere.mieEx],d?['MoM − Mie']:['MoM','Mie'],'V/m','z / λ',sphere.zLambda.indexOf(0),true);
 plot('overlay','patchRead',q<2?patchData.degrees:patchData.freq,[1,0,2].map(j=>q<2?patchData.gain.map(row=>row[q][j]):(q===2?patchData.resistance:patchData.reactance).map(row=>row[j])),['CAESAR','HFSS','openEMS'],q<2?'dBi':'Ω',q<2?'θ (deg)':'GHz',q<2?patchData.degrees.indexOf(0):2)
}
$('linear').onchange=$('delta').onchange=$('quantity').onchange=charts;window.onresize=()=>{draw();charts()};charts();
const examples=[
 ["01  /  Half-wave dipole","Let's start with the first Matlab example. I want to simulate a lambda/2 dipole and validate its broadside gain. How would you propose to model the dipole and its feed using RWGs?","Example1_dipole_antenna.m","dipole"],
 ["02  /  Dielectric sphere","Now clean up this file and make it work without needing external functions to create a nice mesh on a sphere.","Example2_scattering_from_dielectric_sphere.m","sphere"],
 ["05  /  Board-edge patch","Do a full comparison, current, pattern, input impedance.","Example5_BoardEdgePatch.m","patch"]
];
for(const [title,quote,file,key] of examples){
 let a=document.createElement('article');
 a.innerHTML='<button>Copy task</button><small>'+title+'</small><p>“'+quote+'”</p><code>'+file+'</code>';
 a.querySelector('button').onclick=async e=>{
  const task='Read AGENTS.md and docs/API.md. Open src/matlab/projects/'+file+'. '+quote+' Preserve the original. Report commands, quantitative checks and limitations. Distinguish saved data from fresh solves.';
  try{await navigator.clipboard.writeText(task);e.target.textContent='Copied'}catch{let t=document.createElement('textarea');t.value=task;a.append(t);t.select()}
 };
 $('prompts').append(a)
}
