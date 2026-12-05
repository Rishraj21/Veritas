import {beam} from './beam.mjs';
const byId=id=>document.getElementById(id);
const canvas=byId('diagram'), ctx=canvas.getContext('2d');
let profile=[];
const display=v=>String(Number(v.toPrecision(8)));
function draw() {
  ctx.clearRect(0,0,canvas.width,canvas.height);
  if (!profile.length) return;
  const key=byId('chart').value, ys=profile.map(p=>p[key]);
  const lo=Math.min(0,...ys), hi=Math.max(0,...ys);
  const span=profile.at(-1).x;
  const px=x=>65+710*x/span, py=v=>hi===lo ? 125 : 215-185*(v-lo)/(hi-lo);
  ctx.strokeStyle='#9aafaa'; ctx.lineWidth=1;
  ctx.beginPath(); ctx.moveTo(px(0),py(0)); ctx.lineTo(px(span),py(0));ctx.stroke();
  ctx.strokeStyle='#075b59';ctx.lineWidth=3;ctx.beginPath();
  profile.forEach((p,i)=>i ? ctx.lineTo(px(p.x),py(p[key])) : ctx.moveTo(px(p.x),py(p[key])));
  ctx.stroke();ctx.fillStyle='#183c3b';ctx.font='14px system-ui';
  ctx.fillText(display(hi),3,py(hi)+5);if (lo!==hi) ctx.fillText(display(lo),3,py(lo)+5);
  ctx.fillText('0 m',px(0),249);ctx.textAlign='right';ctx.fillText(display(span)+' m',px(span),249);ctx.textAlign='left';
}
function render() {
  try {
    const data={};
    for (const k of ['length','modulus','inertia']) data[k]=byId(k).valueAsNumber;
    for (const k of ['points','segments']) data[k]=JSON.parse(byId(k).value);
    if (!Array.isArray(data.points) || !Array.isArray(data.segments) || data.points.length+data.segments.length>256)
      throw Error('Use up to 256 point and uniform loads');
    const x=byId('station').valueAsNumber;
    const stations=Array.from({length:201},(_,i)=>data.length*(i/200));
    // Include load boundaries so moment corners occur at their actual coordinates.
    stations.push(...data.points.map(p=>p[0]),...data.segments.flatMap(s=>s.slice(0,2)));
    const answer=beam(data,[x,...stations.sort((a,b)=>a-b)]), s=answer.stations[0];
    profile=answer.stations.slice(1);
    byId('output').textContent=[
      'Support reactions: '+display(answer.left)+' N (left), '+display(answer.right)+' N (right)',
      'At '+display(x)+' m: shear '+display(s.shear)+' N, moment '+display(s.moment)+' N·m',
      'Slope '+display(s.slope)+' rad, deflection '+display(s.deflection)+' m',
    ].join('\n');
  } catch (e) { profile=[];byId('output').textContent=e.message; }
  draw();
}
byId('form').addEventListener('submit', e=>{e.preventDefault();render();});
byId('chart').addEventListener('change',draw);
render();
