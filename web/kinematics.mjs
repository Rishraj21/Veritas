// Cartesian SI, dependency-free binary64 kernels.
const f=x=>{if(typeof x!=='number'||!Number.isFinite(x))throw Error('Expected finite number');return x;};
const vec=(v,n)=>{if(!v||v.length!==n)throw Error('Expected '+n+' components');return Array.from(v,f);};
export function material_derivative(velocity,gradient,local){
 const u=vec(velocity,3),g=vec(gradient,3);return f(f(local)+u[0]*g[0]+u[1]*g[1]+u[2]*g[2]);
}
export function diagnostics(velocity,gradient,local=[0,0,0]){
 const u=vec(velocity,3),J=vec(gradient,9),t=vec(local,3);
 const convective=t.map((_,i)=>f(J[3*i]*u[0]+J[3*i+1]*u[1]+J[3*i+2]*u[2]));
 const strain=J.map((v,k)=>f(v/2+J[3*(k%3)+Math.floor(k/3)]/2));
 const spin=J.map((v,k)=>f(v/2-J[3*(k%3)+Math.floor(k/3)]/2));
 return {acceleration:t.map((v,i)=>f(v+convective[i])),local:t,convective,
 divergence:f(J[0]+J[4]+J[8]),vorticity:[f(J[7]-J[5]),f(J[2]-J[6]),f(J[3]-J[1])],strain,spin};
}
export function affine_field(offset,gradient,local=[0,0,0]){
 const b=vec(offset,3),J=vec(gradient,9),c=vec(local,3);
 return (x,t)=>{x=vec(x,3);t=f(t);return b.map((v,i)=>f(v+(J[3*i]*x[0]+J[3*i+1]*x[1]+J[3*i+2]*x[2])+c[i]*t));};
}
export function streamfunction_2d(x,y,coefficients){
 x=f(x);y=f(y);const [c,a,b,q,r,s]=vec(coefficients,6);
 return {psi:f(c+a*x+b*y+q*x*x+r*x*y+s*y*y),velocity:[f(b+r*x+2*s*y),f(-a-2*q*x-r*y),0],gradient:[r,f(2*s),0,f(-2*q),-r,0,0,0,0]};
}
export function circulation(points,velocities){
 const p=Array.from(points,v=>vec(v,3)),u=Array.from(velocities,v=>vec(v,3)),n=p.length;
 if(n<3||n!==u.length)throw Error('At least three matching points and velocities required');
 let sum=0,correction=0;
 for(let i=0;i<n;i++){const k=(i+1)%n;let v=0;for(let j=0;j<3;j++)v+=(u[i][j]/2+u[k][j]/2)*(p[k][j]-p[i][j]);
 const next=f(sum+f(v));correction=f(correction+(Math.abs(sum)>=Math.abs(v)?(sum-next)+v:(v-next)+sum));sum=next;}
 return f(sum+correction);
}
export function trace(field,seed,time,step,steps,frozen=true){
 let x=vec(seed,3);const t=f(time),h=f(step);
 if(!h||!Number.isInteger(steps)||steps<1||steps>100000||typeof frozen!=='boolean'||typeof field!=='function')throw Error('Invalid trace arguments');
 const result=new Float64Array(3*(steps+1));result.set(x);
 const add=(x,k,s)=>x.map((v,j)=>f(v+s*k[j]));
 for(let i=0;i<steps;i++){
 const a=frozen?t:f(t+i*h),b=frozen?a:f(a+h/2),d=frozen?a:f(a+h);
 const k1=vec(field(x,a),3),k2=vec(field(add(x,k1,h/2),b),3),k3=vec(field(add(x,k2,h/2),b),3),k4=vec(field(add(x,k3,h),d),3);
 x=x.map((v,j)=>f(v+h*(k1[j]/6+k2[j]/3+k3[j]/3+k4[j]/6)));
 result.set(x,3*(i+1));
 }return result;
}
