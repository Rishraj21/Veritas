import {transport,axialBar} from './field-solvers.mjs';
const el=id=>document.getElementById(id), num=id=>el(id).valueAsNumber;
const canvas=el('plot'),ctx=canvas.getContext('2d'), fmt=x=>String(Number(x.toPrecision(7)));
function draw(r,l) {
  const lo=Math.min(...r.y,...r.exact,0),hi=Math.max(...r.y,...r.exact,0);
  const px=x=>85+680*x/l, py=y=>lo===hi?120:225-185*(y-lo)/(hi-lo);
  for(const [data,color,dash] of [[r.y,'#075b59',[]],[r.exact,'#b35a1b',[5,5]]]) {
    ctx.strokeStyle=color;ctx.lineWidth=2;ctx.setLineDash(dash);ctx.beginPath();
    data.forEach((y,i)=>i ? ctx.lineTo(px(r.x[i]),py(y)) : ctx.moveTo(px(r.x[i]),py(y)));
    ctx.stroke();
  }
  ctx.setLineDash([]);ctx.fillStyle='#183c3b';ctx.font='14px system-ui';
  ctx.fillText(fmt(hi),3,py(hi)+5);if (lo!==hi) ctx.fillText(fmt(lo),3,py(lo)+5);
  ctx.fillText('0 m',85,260);ctx.textAlign='right';ctx.fillText(fmt(l)+' m',765,260);ctx.textAlign='left';
}
function render() {
  ctx.clearRect(0,0,canvas.width,canvas.height);
  const flow=el('problem').value==='flow';
  for (const id of ['flow','bar']) el(id).hidden=el(id).disabled=(id==='flow')!==flow;
  el('scope').textContent=flow?'Steady scalar transport with constant coefficients, zero source, left value 0 and right value 1. Values are evaluated at cell centers.'
    :'Uniform linearly elastic bar, fixed at the left, with a uniform axial line load and an end force. Displacement is evaluated at nodes.';
  try {
    const l=num('length'),n=num('n');
    const r=flow?transport(n,l,num('velocity'),num('diffusivity'),el('scheme').value):axialBar(n,l,num('modulus'),num('area'),num('q'),num('tip'));
    el('result').textContent=flow?'Maximum scalar error: '+fmt(r.error)+'\nMaximum cell flux imbalance: '+fmt(r.residual)+' m/s'
      :'Maximum nodal displacement error: '+fmt(r.error)+' m\nMaximum free-node force residual: '+fmt(r.residual)+' N\nLeft reaction: '+fmt(r.reaction)+' N';
    draw(r,l);
  } catch(e) {el('result').textContent=e.message;}
}
el('compute').addEventListener('submit',e=>{e.preventDefault();render();});
el('problem').addEventListener('change',render);
render();
