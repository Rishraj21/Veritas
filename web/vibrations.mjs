const f=x=>{if(typeof x!=='number'||!Number.isFinite(x))throw Error('Finite number required');return x;};
const p=x=>{if(f(x)<=0)throw Error('Positive value required');return x;};
const nn=x=>{if(f(x)<0)throw Error('Nonnegative value required');return x;};
function parameters(m,c,k){m=p(m);c=nn(c);k=p(k);const w2=p(k/m),w=Math.sqrt(w2),a=f((c/m)/2);return {m,c,k,w2,w,a};}
export function natural_properties(m,c,k){const {w,a}=parameters(m,c,k);return {omega_n:w,frequency_hz:w/(2*Math.PI),critical_damping:f(2*(m*w)),damping_ratio:f(a/w),omega_d:a<w?Math.sqrt(w-a)*Math.sqrt(w+a):null};}
export function free_response(m,c,k,x0,v0,t){
 const {w2,w,a}=parameters(m,c,k);x0=f(x0);v0=f(v0);t=nn(t);let x=x0,v=v0;
 if(t!==0){let C,S;
  if(a<w){const q=Math.sqrt(w-a)*Math.sqrt(w+a),z=f(q*t),e=Math.exp(-a*t);C=e*Math.cos(z);S=e*(q?Math.sin(z)/q:t);}
  else if(a===w){C=Math.exp(-a*t);S=C*t;}
  else {const q=Math.sqrt(a-w)*Math.sqrt(a+w),b=f(a+q),E=Math.exp(-(w2/b)*t);C=(E+Math.exp(-b*t))/2;S=q?E*(-Math.expm1(-2*q*t))/(2*q):E*t;}
  x=f(x0*C+(v0+a*x0)*S);v=f(v0*C-(w2*x0+a*v0)*S);
 }
 return {displacement:x,velocity:v,acceleration:f(-2*a*v-w2*x)};
}
export function harmonic_response(m,c,k,omega,force){
 const {w,a}=parameters(m,c,k);omega=nn(omega);force=nn(force);
 const r=f(omega/w),re=f((1-r)*(1+r)),im=f(2*(a/w)*r),den=p(Math.hypot(re,im)),gain=f(1/den),tr=f(Math.hypot(1,im)/den);
 return {displacement_amplitude:f((force/k)*gain),phase_lag:Math.atan2(im,re),magnification:gain,force_transmissibility:tr,base_displacement_transmissibility:tr,relative_base_transmissibility:f((r/den)*r)};
}
export function step_response(m,c,k,force,t){parameters(m,c,k);const offset=f(f(force)/k),r=free_response(m,c,k,-offset,0,t);return {...r,displacement:f(offset+r.displacement)};}
export function impulse_response(m,c,k,impulse,t){parameters(m,c,k);return free_response(m,c,k,0,f(f(impulse)/m),t);}
export function logarithmic_decrement(first,last,cycles=1){first=p(first);last=p(last);if(last>first||!Number.isSafeInteger(cycles)||cycles<1)throw Error('Invalid peak pair or cycle count');const delta=(Math.log(first)-Math.log(last))/cycles;return {decrement:delta,damping_ratio:delta/Math.hypot(2*Math.PI,delta)};}
