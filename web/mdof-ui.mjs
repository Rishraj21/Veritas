import {analyze,freeResponse,harmonicResponse} from './mdof.mjs';
const form=document.querySelector('#mdof-form'),input=document.querySelector('#mdof-input'),out=document.querySelector('#mdof-output');
function calculate(){try{if(input.value.length>250000)throw Error('Model input too large');const {masses,K,x0,v0,t,omega,force,alpha=0,beta=0}=JSON.parse(input.value);const result=analyze(masses,K);result.free=freeResponse(masses,K,x0,v0,t);try{result.harmonic=harmonicResponse(masses,K,omega,force,alpha,beta);}catch(e){result.harmonic_error=e.message;}out.textContent=JSON.stringify(result,null,2);}catch(e){out.textContent='Error: '+e.message;}}
form.addEventListener('submit',e=>{e.preventDefault();calculate();});calculate();
