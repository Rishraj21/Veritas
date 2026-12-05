import {truss} from './truss.mjs';
const canvas = document.querySelector('#diagram'), ctx = canvas.getContext('2d');
const results = document.querySelector('#results'), message = document.querySelector('#message');
const format = v => String(Number(v.toPrecision(8)));
function draw(model, forces) {
  const {width:w, height:h} = canvas, margin=42;
  const xs=model.joints.map(p=>p[0]), ys=model.joints.map(p=>p[1]);
  const xmin=Math.min(...xs), ymin=Math.min(...ys);
  const dx=Math.max(...xs)-xmin, dy=Math.max(...ys)-ymin;
  const scale=Math.min(dx ? (w-2*margin)/dx : Infinity, dy ? (h-2*margin)/dy : Infinity);
  const points=model.joints.map(([x,y])=>[(w-dx*scale)/2+(x-xmin)*scale,(h+dy*scale)/2-(y-ymin)*scale]);
  ctx.lineWidth=3;
  model.members.forEach(([i,j],k) => {
    ctx.strokeStyle=forces[k]>0 ? '#006b63' : forces[k]<0 ? '#ad442e' : '#697676';
    ctx.beginPath(); ctx.moveTo(...points[i]); ctx.lineTo(...points[j]); ctx.stroke();
  });
  ctx.font='18px system-ui';
  points.forEach(([x,y],i) => {
    ctx.fillStyle='#183c3b'; ctx.beginPath(); ctx.arc(x,y,5,0,2*Math.PI); ctx.fill();
    ctx.fillText(String(i),x+8,y-7);
  });
}
function render() {
  ctx.clearRect(0,0,canvas.width,canvas.height); results.replaceChildren(); message.textContent='';
  try {
    const model=JSON.parse(document.querySelector('#model').value), r=truss(model);
    draw(model,r.member_forces);
    const table=document.createElement('table');
    const header=table.createTHead().insertRow();
    for (const s of ['Member or support','Signed force (N)','Direction']) {
      const th=document.createElement('th'); th.textContent=s; header.append(th);
    }
    const body=table.createTBody();
    function row(values) { const tr=body.insertRow(); values.forEach(v=>tr.insertCell().textContent=v); }
    r.member_forces.forEach((v,i)=>row([model.members[i].join(' – '), format(v), v>0?'Tension':v<0?'Compression':'Zero']));
    r.reactions.forEach((v,i)=>row(['Reaction at joint '+model.supports[i][0], format(v),'Along '+model.supports[i].slice(1).join(', ')]));
    const summary=document.createElement('p');
    summary.textContent='Largest joint equilibrium residual: '+format(r.max_joint_residual)+' N';
    results.append(table,summary);
  } catch (error) { message.textContent=error.message; }
}
document.querySelector('#form').addEventListener('submit', e=>{e.preventDefault();render();});
render();
