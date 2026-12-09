const finite=(x,name='value')=>{if(typeof x!=='number'||!Number.isFinite(x))throw Error(name+' must be a finite real number');return x;};
const positive=(x,name)=>{finite(x,name);if(x<=0)throw Error(name+' must be positive');return x;};
const count=(x,name,min=1)=>{if(!Number.isSafeInteger(x)||x<min)throw Error(name+' must be an integer >= '+min);return x;};
function coefficients(values,name){
 if(!Array.isArray(values)||values.length===0)throw Error(name+' must be a nonempty array of real coefficients');
 const a=values.map(x=>finite(x,name+' coefficient'));
 let i=0;while(i<a.length-1&&a[i]===0)i++;
 return a.slice(i);
}
function roots(a){
 const degree=a.length-1;if(degree===0)return [];
 if(degree===1)return [{real:-a[1]/a[0],imag:0}];
 if(degree!==2)throw Error('Only first- and second-order polynomial roots are supported');
 const scale=Math.max(...a.map(Math.abs)),[aa,b,c]=a.map(x=>x/scale),disc=b*b-4*aa*c;
 if(disc<0){const re=-b/(2*aa),im=Math.sqrt(-disc)/(2*aa);return [{real:re,imag:im},{real:re,imag:-im}];}
 const root=Math.sqrt(disc),q=-.5*(b+(b<0?-root:root));
 if(q===0){const x=-b/(2*aa);return [{real:x,imag:0},{real:x,imag:0}];}
 return [{real:q/aa,imag:0},{real:c/q,imag:0}];
}
export function transferFunction(numerator,denominator){
 let num=coefficients(numerator,'numerator'),den=coefficients(denominator,'denominator');
 if(den.length!==2&&den.length!==3)throw Error('denominator must describe a first- or second-order system');
 if(num.length>den.length)throw Error('transfer function must be proper (numerator order <= denominator order)');
 if(num.every(x=>x===0))throw Error('numerator must not be identically zero');
 const lead=den[0];den=den.map(x=>finite(x/lead,'normalized denominator coefficient'));num=num.map(x=>finite(x/lead,'normalized numerator coefficient'));
 const order=den.length-1,padded=Array(order+1-num.length).fill(0).concat(num),D=padded[0];
 let A,B,C;
 if(order===1){const a0=den[1];A=[[-a0]];B=[1];C=[padded[1]-D*a0];}
 else {const [a1,a0]=den.slice(1);A=[[0,1],[-a0,-a1]];B=[0,1];C=[padded[2]-D*a0,padded[1]-D*a1];}
 return {numerator:num,denominator:den,order,A,B,C,D};
}
export function poles(system){return roots(system.denominator);}
export function zeros(system){return roots(system.numerator);}
export function stateSpace(system){return {A:system.A.map(r=>r.slice()),B:system.B.slice(),C:system.C.slice(),D:system.D};}
export function routhHurwitz(system){
 let table,status;
 if(system.order===1){const a0=system.denominator[1];table=[[1],[a0]];status=a0>0?'stable':a0===0?'marginal':'unstable';}
 else {const [a1,a0]=system.denominator.slice(1);table=[[1,a0],[a1,0],[a0]];status=a0<0||a1<0?'unstable':a0===0||a1===0?'marginal':'stable';}
 return {table,first_column:table.map(r=>r[0]),stability:status,asymptotically_stable:status==='stable'};
}
export function negativeFeedback(system,feedbackGain=1){
 const gain=finite(feedbackGain,'feedback_gain'),num=Array(system.denominator.length-system.numerator.length).fill(0).concat(system.numerator);
 const den=system.denominator.map((a,i)=>finite(a+gain*num[i],'closed-loop denominator coefficient'));
 return transferFunction(system.numerator,den);
}
const mul=(a,b)=>({real:a.real*b.real-a.imag*b.imag,imag:a.real*b.imag+a.imag*b.real});
const add=(a,b)=>({real:a.real+b.real,imag:a.imag+b.imag});
function polyval(a,z){let v={real:0,imag:0};for(const c of a)v=add(mul(v,z),{real:c,imag:0});return v;}
export function frequencyResponse(system,omegaRadS){
 const omega=finite(omegaRadS,'omega_rad_s');if(omega<0)throw Error('omega_rad_s must be nonnegative');
 const z={real:0,imag:omega},n=polyval(system.numerator,z),d=polyval(system.denominator,z);
 if(d.real===0&&d.imag===0)throw Error('frequency lies on a pole');
 let real,imag;
 if(Math.abs(d.real)>=Math.abs(d.imag)){
  const ratio=d.imag/d.real,den=d.real+d.imag*ratio;
  real=(n.real+n.imag*ratio)/den;imag=(n.imag-n.real*ratio)/den;
 }else{
  const ratio=d.real/d.imag,den=d.imag+d.real*ratio;
  real=(n.real*ratio+n.imag)/den;imag=(n.imag*ratio-n.real)/den;
 }
 const magnitude=Math.hypot(real,imag),phase=Math.atan2(imag,real);
 [real,imag,magnitude,phase].forEach(x=>finite(x,'frequency response'));
 return {omega_rad_s:omega,real,imag,magnitude,phase_rad:phase};
}
export function frequencySweep(system,startRadS,stopRadS,samples=80){
 const start=positive(startRadS,'start_rad_s'),stop=positive(stopRadS,'stop_rad_s');count(samples,'samples',2);
 if(stop<start)throw Error('stop_rad_s must be >= start_rad_s');if(samples>2000)throw Error('samples must not exceed 2000');
 const lo=Math.log(start),span=Math.log(stop)-lo;
 return Array.from({length:samples},(_,i)=>frequencyResponse(system,Math.exp(lo+span*i/(samples-1))));
}
export function simulateResponse(system,duration,stepSize,{kind='step'}={}){
 positive(duration,'duration');positive(stepSize,'step_size');if(kind!=='step'&&kind!=='impulse')throw Error("kind must be 'step' or 'impulse'");
 const steps=Math.max(1,Math.ceil(duration/stepSize));if(steps>20000)throw Error('response grid must not exceed 20001 samples');
 const h=duration/steps,n=system.order;let x=Array(n).fill(0);if(kind==='impulse')x=system.B.slice();
 const rhs=state=>{
  if(n===1)return [finite(system.A[0][0]*state[0]+(kind==='step'?system.B[0]:0),'state derivative')];
  return [finite(state[1],'state derivative'),finite(system.A[1][0]*state[0]+system.A[1][1]*state[1]+(kind==='step'?system.B[1]:0),'state derivative')];
 };
 const shifted=(state,slope,factor)=>state.map((v,i)=>finite(v+factor*slope[i],'state'));
 const output=state=>finite(system.C.reduce((s,c,i)=>s+c*state[i],0)+(kind==='step'?system.D:0),'response');
 const time=[0],values=[output(x)];
 for(let i=0;i<steps;i++){
  const k1=rhs(x),k2=rhs(shifted(x,k1,h/2)),k3=rhs(shifted(x,k2,h/2)),k4=rhs(shifted(x,k3,h));
  x=x.map((v,j)=>finite(v+h*(k1[j]+2*k2[j]+2*k3[j]+k4[j])/6,'state'));
  time.push(i===steps-1?duration:(i+1)*h);values.push(output(x));
 }
 return {time,output:values,kind,step_size:h,impulse_weight:kind==='impulse'?system.D:0};
}
