import {continuous_modes} from './continuous-vibrations.mjs';
const form=document.querySelector('#continuous-form'),input=document.querySelector('#continuous-input'),out=document.querySelector('#continuous-output');
form.addEventListener('submit',event=>{event.preventDefault();try{if(input.value.length>20000)throw Error('Model input too large');out.textContent=JSON.stringify(continuous_modes(JSON.parse(input.value)),null,2);}catch(error){out.textContent='Error: '+error.message;}});
form.requestSubmit();
