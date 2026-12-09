import * as v from './vibrations.mjs';
const $=id=>document.getElementById(id),form=$('vibration-form');
const read=(form,name)=>form.elements.namedItem(name).valueAsNumber;
const system=()=>['m','c','k'].map(k=>read(form,k));
function bind(id,out,fn,onError=()=>{}){$(id).addEventListener('submit',e=>{e.preventDefault();try{$(out).textContent=JSON.stringify(fn(e.currentTarget),null,2);}catch(err){$(out).textContent='Error: '+err.message;onError();}});}
const svg=$('trace'),range=$('plot-range');
function clear(){svg.replaceChildren();range.textContent='';}
bind('vibration-form','vibration-output',()=>{
 const args=system(),t=read(form,'t'),load=read(form,'load'),mode=form.elements.namedItem('mode').value;
 const fn=mode==='free'?s=>v.free_response(...args,read(form,'x'),read(form,'v'),s):mode==='step'?s=>v.step_response(...args,load,s):s=>v.impulse_response(...args,load,s);
 const result=fn(t),samples=Float64Array.from({length:201},(_,i)=>fn(t*(i/200)).displacement),scale=Math.max(...samples.map(Math.abs))||1;
 clear();const ns='http://www.w3.org/2000/svg',line=document.createElementNS(ns,'line'),path=document.createElementNS(ns,'polyline');
 for(const [k,val] of Object.entries({x1:20,x2:580,y1:100,y2:100,stroke:'#a0b6b5'}))line.setAttribute(k,val);
 path.setAttribute('points',Array.from(samples,(x,i)=>[20+560*i/200,100-85*(x/scale)].join(',')).join(' '));path.setAttribute('fill','none');path.setAttribute('stroke','#075b59');path.setAttribute('stroke-width','2');svg.append(line,path);
 range.textContent='0–'+t+' s; vertical range ±'+scale.toPrecision(5)+' m. 201 samples; high frequencies may be undersampled.';
 return {...v.natural_properties(...args),...result};
},clear);
bind('harmonic-form','harmonic-output',f=>v.harmonic_response(...system(),read(f,'omega'),read(f,'force')));
bind('decrement-form','decrement-output',f=>v.logarithmic_decrement(read(f,'first'),read(f,'last'),read(f,'cycles')));
form.requestSubmit();
