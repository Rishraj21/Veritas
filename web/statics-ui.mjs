import {pressure_path,polyline_load} from './statics.mjs';
const $=id=>document.getElementById(id);
const fmt=x=>String(Number(x.toPrecision(10)));
const rows=$('path-rows'),add=$('path-add');
function refresh(){const all=[...rows.children];all.forEach((row,i)=>{row.querySelector('legend').textContent='Segment '+(i+1);row.querySelector('button').disabled=all.length===1;});add.disabled=all.length>=100;}
function row(rho=1000,dz=0){
 if(rows.children.length>=100)return;
 const el=document.createElement('fieldset');
 const legend=document.createElement('legend');el.append(legend);
 for(const [name,key,value] of [['Density (kg/m³)','density',rho],['Upward elevation change (m)','dz',dz]]){
  const label=document.createElement('label'),input=document.createElement('input');
  label.textContent=name+' ';input.type='number';input.required=true;input.step='any';input.value=value;input.dataset[key]='';label.append(input);el.append(label);
 }
 const remove=document.createElement('button');remove.type='button';remove.textContent='Remove segment';remove.onclick=()=>{if(rows.children.length>1){el.remove();refresh();}};
 el.append(remove);rows.append(el);refresh();
}
row(1000,-2);row(800,1);add.onclick=()=>row();
$('path-form').addEventListener('submit',e=>{
 e.preventDefault();
 try{
  const segments=Array.from(rows.children,el=>[el.querySelector('[data-density]').valueAsNumber,el.querySelector('[data-dz]').valueAsNumber]);
  const result=pressure_path(segments,$('path-start').valueAsNumber,$('path-g').valueAsNumber);
  $('path-output').textContent='Pressure change: '+fmt(result.delta)+' Pa\nFinal pressure: '+fmt(result.pressure)+' Pa';
 }catch(err){$('path-output').textContent=err.message;}
});
$('profile-form').addEventListener('submit',e=>{
 e.preventDefault();
 try{
  const lines=$('profile-points').value.trim().split(/\r?\n/).filter(s=>s.trim());
  if(lines.length>10000)throw Error('Maximum 10000 points');
  const points=lines.map(line=>{const fields=line.split(',');if(fields.length!==2||fields.some(s=>!s.trim()))throw Error('Expected x,z on each line');return fields.map(Number);});
  const r=polyline_load(points,$('profile-rho').valueAsNumber,$('profile-width').valueAsNumber,$('profile-g').valueAsNumber);
  $('profile-output').textContent='Fx: '+fmt(r.fx)+' N\nFz: '+fmt(r.fz)+' N\nMoment: '+fmt(r.moment)+' N·m';
 }catch(err){$('profile-output').textContent=err.message;}
});
