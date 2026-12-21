'use strict';
// This panel reads measured samples. Radius in the 3D views is field amplitude.
const openStudy=(()=>{
 const panel=$('explorer'),canvas=$('figure'),mode=$('view-mode');
 const views={
  printed:['Reflection','Coupling','2D gain cuts','Even and odd drives'],
  mie:['|Ex|','|Ez|','|Hy|','Real Ex','Imaginary Ex'],
  focus:['Optimized field','Phase steering','Equal voltages','Target cut','Feed amplitudes'],
  pythonmom:['Input impedance','Gain cut'],
  array:['Upper hemisphere','Optimized vs uniform feeds','Feed voltages'],
  yagi:['Radiation pattern','Principal planes','Current on the seven strips'],
  lens:['Directivity pattern','With and without sphere','Gap sweep'],
  plate:['Normal incidence','60° incidence','Grazing incidence','Radar cross section'],
  coupling:['Modal resistance','Modal reactance','Scattering parameters','Gain at λ/4'],
  huygens:['Electric sheet current','Magnetic sheet current','Exterior E field','Quadrature refinement']
 };
 let active,d,az,el,turn=false,drag,frameHandle,blob,triangles,info;
 const text=(message,note)=>{$('readout').textContent=message;$('visual-note').textContent=note};
 const column=(rows,n)=>rows.map(r=>r[n]);
 const floor=ys=>ys.map(v=>Math.max(v,-40));
 function is3D(){return (['lens','array','yagi'].includes(active)&&mode.selectedIndex===0)||(active==='huygens'&&mode.selectedIndex<2)}
 function sphere(){
  const shell=active==='huygens', yagi=active==='yagi';
  const V=shell?(mode.selectedIndex?d.M_Vpm:d.J_mApm):yagi?d.gain_dBi.map(row=>row.map(g=>10**(g/10))):d.surface;
  const peak=Math.max(...V.flat()),phi=shell?d.azimuth_deg:yagi?d.phi_deg:d.phi;
  const th=yagi?d.theta_deg:d.theta;
  const coordinates=V.map((row,i)=>row.map((v,j)=>{
   const a=phi[j]*rad,r=shell?1:Math.sqrt(Math.max(0,v)/peak);
   if(shell){
    const u=d.mu[i],s=Math.sqrt(Math.max(0,1-u*u));
    return [u,s*Math.cos(a),s*Math.sin(a),20*Math.log10(Math.max(v/peak,1e-8))];
   }
   const b=th[i]*rad;
   return [r*Math.sin(b)*Math.cos(a),r*Math.sin(b)*Math.sin(a),r*Math.cos(b),20*Math.log10(Math.max(r,1e-8))];
  }));
  if(shell){
   const cap=(u,row)=>row.map(point=>[u,0,0,point[3]]);
   coordinates.unshift(cap(Math.sign(d.mu[0]),coordinates[0]));
   coordinates.push(cap(Math.sign(d.mu.at(-1)),coordinates.at(-1)));
  }
  const facets=[];
  for(let i=1;i<coordinates.length;i++){
   for(let j=0;j<phi.length-(shell?0:1);j++){
    const next=(j+1)%phi.length;
    const points=[coordinates[i-1][j],coordinates[i-1][next],coordinates[i][next],coordinates[i][j]];
    facets.push({points,tone:color(1+points.reduce((s,p)=>s+p[3],0)/100)});
   }
  }
  info=shell?'Peak '+peak.toPrecision(4)+(mode.selectedIndex?' V/m':' mA/m'):
     'Peak '+(10*Math.log10(peak)).toFixed(3)+' dBi on the sampled grid';
  return facets;
 }
 function render3D(){
  const [ctx,w,h]=surface(canvas),ca=Math.cos(az),sa=Math.sin(az),ct=Math.cos(el),st=Math.sin(el);
  const r=Math.min(w*.415,h*.425),cx=w*.49,cy=h*.49;
  function project(p){
   let [x,y,z]=p,u=x*ca-y*sa,v=x*sa+y*ca;
   return [cx+u*r,cy-(z*ct+v*st)*r,z*st-v*ct];
  }
  ctx.strokeStyle='#395674';ctx.lineWidth=.7;
  for(let i of [.5,1]){ctx.beginPath();ctx.arc(cx,cy,i*r,0,2*Math.PI);ctx.stroke()}
  const shapes=triangles.map(face=>{
   let points=face.points.map(project);
   return {points,tone:face.tone,depth:points.reduce((s,p)=>s+p[2],0)};
  }).sort((a,b)=>a.depth-b.depth);
  ctx.strokeStyle='#091e435e';ctx.lineWidth=.5;
  for(const f of shapes){
   ctx.fillStyle=f.tone;ctx.beginPath();
   for(const p of f.points)ctx.lineTo(p[0],p[1]);
   ctx.closePath();ctx.fill();ctx.stroke();
  }
  ctx.font='12px system-ui';ctx.textAlign='center';
  [[1,0,0],[0,1,0],[0,0,1]].forEach((q,i)=>{
   let [x,y]=project(q);x=(x-cx)/r;y=(y-cy)/r;
   ctx.fillStyle=ctx.strokeStyle=['#ffaf72','#7ae7be','#94bfff'][i];
   ctx.lineWidth=1.5;ctx.beginPath();ctx.moveTo(40,h-49);ctx.lineTo(40+x*24,h-49+y*24);ctx.stroke();
   ctx.fillText('xyz'[i],40+x*35,h-45+y*35);
  });
  for(let i=0;i<120;i++){ctx.fillStyle=color(i/119);ctx.fillRect(w-23,h/2+60-i,8,2)}
  ctx.fillStyle='#bad5ee';ctx.fillText('0',w-19,h/2-67);ctx.fillText('−25',w-19,h/2+76);
  text(info+' · '+Math.round(az/rad)%360+'° azimuth rotation',
   'Drag or use arrow keys to rotate. Colors span 25 dB relative to the peak. '+
   (active==='huygens'?'Currents are sampled on the original spherical integration surface.':'Radius follows normalized field magnitude. The wireframe interpolates between computed angles.'));
 }
 function flat(){
  const i=mode.selectedIndex;
  canvas.onpointermove=null;
  const graph=(x,ys,names,unit,label,index,note)=>{
   $('legend-plot').innerHTML=names.map(n=>'<b>'+n+'</b>').join('');
   plot('figure','readout',x,ys,names,unit,label,Math.min(index,x.length-1));
   $('visual-note').textContent=note+' Move across the curve for samples.';
  };
  if(active==='printed'){
   const m=d.caesar,f=d.openEMS.fine;
   if(i===3)graph(m.angle,d.modes.map(t=>floor(t.yz)),['Even','Odd'],'dBi','θ (deg)',180,'yz cut at 1 GHz. Equal incident waves with 0° or 180° phase difference. The odd broadside null is clipped at −40 dBi.');
   else if(i===2)graph(m.angle,[floor(m.xz),floor(m.yz)],['xz','yz'],'dBi','θ (deg)',180,'1 GHz MoM gain referenced to total accepted power. One port driven, one matched. Display floor −40 dBi.');
   else{
    const rows=m.records.slice(2),key=i?'S21':'S11',x=f.GHz;
    const db=v=>20*Math.log10(Math.max(1e-12,Math.hypot(...v)));
    const hf=d.hfss.sweep[key].map(db);hf[6]=db(d.hfss[key]);
    const mom=x.map(freq=>{const t=rows.find(t=>Math.abs(t.GHz-freq)<1e-6);return t?db(t[key]):null});
    graph(x,[mom,f[key].map(db),hf],['MoM','openEMS','HFSS'],'dB','GHz',6,key+' at 50 Ω. Squares show three MoM solves. HFSS uses its adaptive result at 1 GHz. '+(d.hfss.converged?'':'Adaptive target not met.'));
   }
  }else if(active==='mie'){
   const key=['Ex','Ez','Hy','Ex','Ex'][i],j=[0,0,0,2,4][i],s=d.data;
   graph(s.z,[column(s[key],j),column(s[key],j+1)],['MoM','Mie'],i===2?'A/m':'V/m','z / λ',Math.floor(s.z.length/2),'x = 0.15λ. Two gaps exclude points within 0.04λ of the interface. Errors include all complex components.');
  }else if(active==='focus'){
   const a=d.axis_lambda,fields=[d.focus_Vpm,d.geometric_Vpm,d.broad_Vpm];
   if(i===3)graph(a,fields.map(f=>f[25]),['Optimized','Geometric','Equal V'],'V/m','x / λ',37,'Cut through the target at y = −0.25λ. Each drive accepts 1 W.');
   else if(i===4)graph(d.vabs_V.map((_,n)=>n+1),[d.vabs_V],['Peak voltage'],'V','Port',12,'Port order follows centers_lambda in the numerical record.');
   else {
    const [ctx,w,h]=surface(canvas),n=a.length,l=Math.min(w-66,h-54),x=(w-l)/2-5,y=22,step=l/n;
    const peak=Math.max(...fields.flat(2));
    fields[i].forEach((row,r)=>row.forEach((v,j)=>{ctx.fillStyle=color(v/peak);ctx.fillRect(x+j*step,y+(n-1-r)*step,step+.6,step+.6)}));
    ctx.strokeStyle='#fff';ctx.beginPath();
    const cx=x+37.5*step,cy=y+35.5*step;
    ctx.moveTo(cx-10,cy);ctx.lineTo(cx+10,cy);ctx.moveTo(cx,cy-10);ctx.lineTo(cx,cy+10);ctx.stroke();
    ctx.fillStyle='#D3E5F4';ctx.font='12px system-ui';ctx.textAlign='center';ctx.fillText('x / λ',x+l/2,y+l+20);ctx.fillText('y / λ',x-17,y+l/2);
    for(let n=0;n<100;n++){ctx.fillStyle=color(n/99);ctx.fillRect(x+l+6,y+(99-n)*l/100,6,l/100+1)}
    const show=(j,r)=>text('x '+a[j].toFixed(2)+'λ · y '+a[r].toFixed(2)+'λ · '+fields[i][r][j].toFixed(3)+' V/m','|Ex| at z = 1.35λ. Both axes run from −1.5λ to +1.5λ. The scale runs from 0 to '+peak.toFixed(2)+' V/m. White cross marks the target.');
    show(37,25);canvas.onpointermove=e=>{const j=Math.floor((e.offsetX-x)/step),r=n-1-Math.floor((e.offsetY-y)/step);if(j>=0&&j<n&&r>=0&&r<n)show(j,r)};
   }
  }else if(active==='pythonmom'){
   if(!i)graph(d.sweep.map(t=>t.GHz),['R','X'].map(k=>d.sweep.map(t=>t[k])),['Resistance','Reactance'],'Ω','GHz',16,'Fixed 149.896 mm strip. The center frequency is 1 GHz.');
   else graph(d.samples.map(t=>t.phi_deg),[floor(d.samples.map(t=>t.gain_dBi))],['Python EFIE'],'dBi','φ (deg)',18,'xy cut. The dipole axis is x. Display floor −40 dBi.');
  }else if(active==='array'){
   if(i===1)graph(d.angle,[0,1,2].map(n=>floor(column(d.yz,n))),['Optimized','Equal V','Equal I'],'dBi','θ (deg)',180,'yz cut through +z. Display floor −40 dBi.');
   else graph([1,2,3,4,5],[0,1,2].map(n=>column(d.Vabs,n)),['Optimized','Equal V','Equal I'],'V','Port',2,'Peak feed voltages in order of increasing y. Each case accepts 1 W.');
  }else if(active==='lens'){
   if(i===1)graph(d.angle,[floor(column(d.xz,1)),floor(column(d.xz,0))],['Lens','Bare'],'dBi','θ (deg)',360,'Directivity in the xz cut. Display floor −40 dBi.');
   else graph(d.sweep.map(s=>s.gap),[d.sweep.map(s=>s.gain)],['Coarse sweep'],'dBi','Gap / λ',0,'Only the best sampled clearance was refined. A smaller gap might perform differently.');
  }else if(active==='yagi'){
   if(i===1)graph(d.alpha_deg,[floor(d.E_dBi),floor(d.H_dBi)],['E plane','H plane'],'dBi','α (deg)',360,'Angles measured from +y. Display floor −40 dBi.');
   else {
    const [ctx,w,h]=surface(canvas);const peak=Math.max(...d.Iabs_mA.flat());
    d.y_mm.forEach((y,j)=>{
     let x=25+(w-50)*(y-d.y_mm[0])/(d.y_mm.at(-1)-d.y_mm[0]);
     for(let q=1;q<d.x_mm.length;q++){
      const a=d.x_mm[q-1][j],b=d.x_mm[q][j];
      ctx.fillStyle=color(d.Iabs_mA[q][j]/peak);
      ctx.fillRect(x-5,h*.47-a*h/200,10,-(b-a)*h/200-1);
     }
     ctx.fillStyle='#a5d6e0';ctx.textAlign='center';ctx.fillText(['R','F','D1','D2','D3','D4','D5'][j],x,.92*h)
    });
    text('Peak current '+peak.toFixed(2)+' mA at 1 V peak drive','Reflector at left, followed by the driven strip and five directors. Color shows the axial current magnitude, from blue at zero to red at the peak.');
   }
  }else if(active==='plate'){
   if(i===3){
    const db=x=>x.map(z=>10*Math.log10(Math.max(z,1e-6)));
    graph(d.theta_deg,[db(d.runs.at(-1).rcs_m2),db(d.po_m2)],['MoM','Physical optics'],'dBsm','θ (deg)',180,'Monostatic return in the xz plane. Display floor −60 dBsm.');
   }else{
    const [ctx,w,h]=surface(canvas),scale=Math.min(w*.44,h*.86)/d.lambda_m;
    const peak=Math.max(...d.J_mAm.flat());
    d.faces.forEach((f,t)=>{
     ctx.fillStyle=ctx.strokeStyle=color(1+20*Math.log10(Math.max(1e-8,d.J_mAm[t][i]/peak))/35);
     ctx.lineWidth=.45;ctx.beginPath();
     for(const id of f){const [x,y]=d.nodes_m[id-1];ctx.lineTo(w/2+x*scale,h/2-y*scale)}
     ctx.closePath();ctx.fill();ctx.stroke();
    });
    text('Incidence '+d.current_deg[i]+'° · peak '+Math.max(...column(d.J_mAm,i)).toFixed(3)+' mA/m','The current scale spans 35 dB below the maximum across the three angles. Select a different angle to inspect the edges.');
   }
  }else if(active==='coupling'){
   if(i<2)graph(d.spacing,[2,3].map(n=>column(i?d.X:d.R,n)),['Even','Odd'],'Ω','Spacing / λ',8,'Modal impedance from two independent port solves.');
   if(i===2)graph(d.spacing,[0,1].map(n=>column(d.SdB,n)),['S11','S21'],'dB','Spacing / λ',8,'Both ports are referenced to 50 Ω.');
   if(i===3)graph(d.gain.map((_,j)=>j*5),[0,1].map(n=>floor(column(d.gain,n))),['Even','Odd'],'dBi','φ (deg)',18,'xy cut at λ/4 spacing. Display floor −40 dBi.');
  }else if(i===2)graph(d.alpha_deg,[d.Eref_Vpm,d.Eeq_Vpm],['Direct','Equivalent'],'V/m','α (deg)',90,'Exterior field at radius 0.8λ. Curves overlap at this resolution.');
  else graph(d.checks.map(s=>s.n),['extE','intE'].map(n=>d.checks.map(s=>Math.log10(s[n]))),['Outside','Inside'],'log10','Order',4,'Electric-field errors relative to the exterior norm. Lower is better.');
 }
 function draw(){if(panel.open){if(is3D())render3D();else flat()}}
 function rotate(flag){turn=flag;$('motion').textContent=turn?'Pause':'Rotate';cancelAnimationFrame(frameHandle);
  let prev=0;function tick(t){if(!turn||!panel.open)return;if(t-prev>44){az+=.013;prev=t;draw()}frameHandle=requestAnimationFrame(tick)}
  if(turn)frameHandle=requestAnimationFrame(tick)
 }
 function reset(){az=active==='yagi'?-.9:-1.1;el=.39;draw()}
 function change(){
  drag=null;rotate(false);canvas.onpointermove=null;$('legend-plot').replaceChildren();
  $('motion').hidden=$('reset-view').hidden=!is3D();
  canvas.style.cursor=is3D()?'grab':'crosshair';
  if(is3D()){triangles=sphere();canvas.onpointermove=e=>{if(drag){az+=(e.clientX-drag[0])*.009;el+=(e.clientY-drag[1])*.009;drag=[e.clientX,e.clientY];draw()}}}
  reset()
 }
 canvas.onpointerdown=e=>{if(is3D()){rotate(false);drag=[e.clientX,e.clientY];canvas.setPointerCapture(e.pointerId)}};
 canvas.onpointerup=canvas.onpointercancel=()=>drag=null;
 canvas.onkeydown=e=>{if(!is3D()||!e.key.startsWith('Arrow'))return;e.preventDefault();rotate(false);az+=e.key==='ArrowRight'?.1:e.key==='ArrowLeft'?-.1:0;el+=e.key==='ArrowUp'?.1:e.key==='ArrowDown'?-.1:0;draw()};
 window.addEventListener('resize',draw);mode.onchange=change;
 $('dismiss').onclick=()=>panel.close();$('motion').onclick=()=>rotate(!turn);$('reset-view').onclick=reset;
 panel.onclose=()=>{rotate(false);URL.revokeObjectURL(blob)};
 return (p,index=0)=>{
  countAction('study',p.id);
  active=p.id;d=window.samples[active];
  $('explore-title').textContent=p.title;
  mode.replaceChildren(...views[active].map(v=>new Option(v,v)));
  blob=URL.createObjectURL(new Blob([JSON.stringify(d)],{type:'application/json'}));
  $('raw').href=blob;$('raw').download=active+'.json';
  mode.selectedIndex=index;panel.showModal();change();
 }
})();
