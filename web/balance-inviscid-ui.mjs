import {control_volume_reaction,mechanical_head,required_shaft_power} from './balances.mjs';
import {bernoulli_pressure,grade_lines,cylinder_flow} from './inviscid.mjs';
const $=id=>document.getElementById(id);
function form(id,out,fn){$(id).addEventListener('submit',e=>{e.preventDefault();try{$(out).textContent=JSON.stringify(fn(),null,2);}catch(err){$(out).textContent='Error: '+err.message;}});}
const input=id=>JSON.parse($(id).value);
form('balance-form','balance-output',()=>{const ports=input('balance-ports'),args=input('balance-extra');if(!Array.isArray(ports)||ports.length>1000||!Array.isArray(args)||args.length!==5)throw Error('Expected up to 1000 ports and five storage/force entries');return control_volume_reaction(ports,...args);});
form('head-form','head-output',()=>{const [rho,g,Q,p1,v1,z1,p2,v2,z2,loss]=input('head-values');const h1=mechanical_head(p1,rho,v1,z1,g),h2=mechanical_head(p2,rho,v2,z2,g);return {head1:h1,head2:h2,shaftPowerIntoFluid:required_shaft_power(rho,Q,h1,h2,loss,g)};});
form('bern-form','bern-output',()=>{const [p1,rho,v1,z1,v2,z2,g]=input('bern-values');const pressure2=bernoulli_pressure(p1,rho,v1,z1,v2,z2,g);return {pressure2,gradeLines1:grade_lines(p1,rho,v1,z1,g),gradeLines2:grade_lines(pressure2,rho,v2,z2,g)};});
form('cyl-form','cyl-output',()=>{const v=input('cyl-values');if(!Array.isArray(v)||v.length!==5)throw Error('Five entries required');return cylinder_flow(...v);});
