import * as c from './control.mjs';\nimport * as ss from './state-space.mjs';
const $=id=>document.getElementById(id),form=$('control-form'),input=$('control-input'),output=$('control-output'),svg=$('control-trace'),range=$('control-range');
function clear(){svg.replaceChildren();range.textContent='';}
function plot(time,values){
 clear();const ns='http://www.w3.org/2000/svg',line=document.createElementNS(ns,'line'),path=document.createElementNS(ns,'polyline');
 for(const [k,v] of Object.entries({x1:36,x2:620,y1:112,y2:112,stroke:'#9bb2b0'}))line.setAttribute(k,v);
 const scale=Math.max(...values.map(Math.abs))||1;
 path.setAttribute('points',values.map((v,i)=>[36+584*i/(values.length-1),112-88*v/scale].join(',')).join(' '));
 path.setAttribute('fill','none');path.setAttribute('stroke','#075b59');path.setAttribute('stroke-width','2');
 svg.append(line,path);range.textContent='Time: 0–'+time.at(-1)+' s; output range ±'+scale.toPrecision(5)+'. '+values.length+' RK4 samples.';
}
form.addEventListener('submit',event=>{
 event.preventDefault();
 try{
  const model=JSON.parse(input.value),plant=c.transferFunction(model.numerator,model.denominator);
  const gain=model.feedback_gain===undefined?0:model.feedback_gain;
  const system=gain===0?plant:c.negativeFeedback(plant,gain);
  const kind=model.response??'step',response=c.simulateResponse(system,model.duration??5,model.step_size??.05,{kind});
  const start=model.frequency_start??.1,stop=model.frequency_stop??100,n=model.frequency_samples??40;
  const sweep=c.frequencySweep(system,start,stop,n),analysis=c.routhHurwitz(system);
  const result={
   plant:{numerator:plant.numerator,denominator:plant.denominator},
   analysed_system:{numerator:system.numerator,denominator:system.denominator},
   feedback_gain:gain,
   analysis:{poles:c.poles(system),zeros:c.zeros(system),stability:analysis.stability,routh_table:analysis.table,first_column:analysis.first_column,state_space:c.stateSpace(system)},
   response:{kind:response.kind,sample_count:response.time.length,initial:response.output[0],final:response.output.at(-1),impulse_weight:response.impulse_weight,time:response.time,output:response.output,step_size:response.step_size},
   frequency_response:sweep.map(v=>({omega_rad_s:v.omega_rad_s,magnitude:v.magnitude,magnitude_db:v.magnitude>0?20*Math.log10(v.magnitude):null,phase_rad:v.phase_rad,phase_deg:v.phase_rad*180/Math.PI}))
  };
  output.textContent=JSON.stringify(result,null,2);plot(response.time,response.output);
 }catch(error){clear();output.textContent='Error: '+error.message;}
});
form.requestSubmit();

const stateInput=$('state-input'),stateOutput=$('state-output');
$('state-analyse').addEventListener('click',()=>{
 try{
  const model=JSON.parse(stateInput.value);
  const result=ss.structuralAnalysis(ss.stateSpaceModel(model.A,model.B,model.C,model.D??0));
  stateOutput.textContent=JSON.stringify(result,null,2);
 }catch(error){stateOutput.textContent='Error: '+error.message;}
});
