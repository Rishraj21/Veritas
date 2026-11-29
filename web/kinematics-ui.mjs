import {affine_field,diagnostics,trace} from './kinematics.mjs';
const $=id=>document.getElementById(id);
const list=id=>$(id).value.split(',').map(s=>{if(!s.trim())throw Error('Empty vector component');return Number(s);});
$('kin-form').addEventListener('submit',e=>{
 e.preventDefault();
 try{
 const J=list('kin-J'),b=list('kin-offset'),c=list('kin-local'),x=list('kin-seed'),t=Number($('kin-time').value),h=Number($('kin-step').value),n=Number($('kin-steps').value);
 if(n>10000)throw Error('Browser form supports at most 10000 steps');
 const field=affine_field(b,J,c),u=field(x,t),r=diagnostics(u,J,c),path=trace(field,x,t,h,n,$('kin-mode').value==='streamline');
 $('kin-output').textContent=JSON.stringify({velocity:u,...r,finalPosition:Array.from(path.slice(-3)),samples:path.length/3},null,2);
 }catch(err){$('kin-output').textContent='Error: '+err.message;}
});
