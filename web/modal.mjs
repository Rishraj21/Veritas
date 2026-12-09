function f(x){if(typeof x!=='number'||!Number.isFinite(x))throw Error('Expected finite real number');return x;}
function nn(x){if(f(x)<0)throw Error('Expected nonnegative value');return x;}
function pair(x){if(!Array.isArray(x)||x.length!==2)throw Error('Expected two components');return x.map(f);}
export function modes(m1,m2,k1,kc,k2){
 m1=f(m1);m2=f(m2);if(Math.min(m1,m2)<=0)throw Error('Masses must be positive');
 k1=nn(k1);kc=nn(kc);k2=nn(k2);
 const [g1,c1,c2,g2]=[k1/m1,kc/m1,kc/m2,k2/m2].map(f);
 let a=f(g1+c1),d=f(g2+c2),s=Math.max(a,d),lo=0,hi=0,hx=0,hy=1;
 if(s!==0){a/=s;d/=s;const b=-Math.sqrt(c1/s)*Math.sqrt(c2/s),h=(a+d)/2+Math.hypot((a-d)/2,b),det=(g1/s)*(g2/s)+(g1/s)*(c2/s)+(g2/s)*(c1/s);lo=f(s*(det/h));hi=f(s*h);
 if(b===0){[hx,hy]=a>=d?[1,0]:[0,1];}else if(a>=d){hx=1;hy=b/(h-d);}else{hx=b/(h-a);hy=1;}
 const n=Math.hypot(hx,hy);hx/=n;hy/=n;}
 return {eigenvalues:[lo,hi],omega:[Math.sqrt(lo),Math.sqrt(hi)],modes:[[-hy/Math.sqrt(m1),hx/Math.sqrt(m2)],[hx/Math.sqrt(m1),hy/Math.sqrt(m2)]]};
}
export function free_response(m1,m2,k1,kc,k2,x0,v0,t){
 x0=pair(x0);v0=pair(v0);t=nn(t);const r=modes(m1,m2,k1,kc,k2),x=[0,0],v=[0,0];
 for(let j=0;j<2;j++){const w=r.omega[j],p=r.modes[j],q=f(p[0]*m1*x0[0]+p[1]*m2*x0[1]),u=f(p[0]*m1*v0[0]+p[1]*m2*v0[1]),z=f(w*t),C=Math.cos(z),S=w?Math.sin(z)/w:t,qt=f(q*C+u*S),ut=f(u*C-q*w*Math.sin(z));
 for(let i=0;i<2;i++){x[i]=f(x[i]+p[i]*qt);v[i]=f(v[i]+p[i]*ut);}}
 return {displacement:x,velocity:v};
}
export function harmonic_response(m1,m2,k1,kc,k2,omega,force,alpha=0,beta=0){
 omega=nn(omega);alpha=nn(alpha);beta=nn(beta);force=pair(force);const r=modes(m1,m2,k1,kc,k2),real=[0,0],imag=[0,0];
 for(let j=0;j<2;j++){const lam=r.eigenvalues[j],p=r.modes[j],a=omega===Math.sqrt(lam)?0:f(lam-omega*omega),b=f(omega*(alpha+beta*lam)),mag=Math.hypot(a,b);
 if(!mag||!Number.isFinite(mag))throw Error('Singular or unrepresentable dynamic stiffness');
 const q=f((p[0]*force[0]+p[1]*force[1])/mag);
 for(let i=0;i<2;i++){real[i]=f(real[i]+p[i]*q*(a/mag));imag[i]=f(imag[i]-p[i]*q*(b/mag));}}
 return {real,imag,amplitude:real.map((v,i)=>f(Math.hypot(v,imag[i])))};
}
