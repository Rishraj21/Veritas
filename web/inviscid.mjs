const f=x=>{if(typeof x!=='number'||!Number.isFinite(x))throw Error('Finite number required');return x;};
const p=x=>{if(f(x)<=0)throw Error('Positive number required');return x;};
const speed=x=>{if(f(x)<0)throw Error('Nonnegative speed required');return x;};
const vec=(x,n)=>{if(!x||x.length!==n)throw Error('Wrong vector length');return Array.from(x,f);};
export function bernoulli_pressure(p1,rho,v1,z1,v2,z2,g=9.80665){rho=p(rho);g=p(g);const a=speed(v1),b=speed(v2);return f(f(p1)+rho*(a-b)*(a/2+b/2)+rho*g*(f(z1)-f(z2)));}
export function stagnation_pressure(pressure,rho,v){v=speed(v);return f(f(pressure)+p(rho)*(v/2)*v);}
export function grade_lines(pressure,rho,v,z,g=9.80665){g=p(g);v=speed(v);const h=f(f(pressure)/p(rho)/g+f(z));return [h,f(h+(v/2)*v/g)];}
export function torricelli_speed(h,g=9.80665){return f(Math.sqrt(p(g))*Math.sqrt(speed(h))*Math.sqrt(2));}
export function euler_pressure_gradient(rho,acceleration,g=9.80665){rho=p(rho);g=p(g);const a=vec(acceleration,3);return [f(-rho*a[0]),f(-rho*a[1]),f(-rho*(a[2]+g))].map(x=>x===0?0:x);}
export function potential_flow(x,y,uniform=[0,0],elements=[]){
 x=f(x);y=f(y);const [u,v]=vec(uniform,2),sums=[u,v,f(u*x+v*y),f(u*y-v*x)],corr=[0,0,0,0];
 for(const [kind,cx,cy,strength] of elements){
  const dx=f(x-f(cx)),dy=f(y-f(cy)),R=p(Math.hypot(dx,dy)),c=dx/R,s=dy/R;
  let k=f(strength),row;
  if(kind==='source'){k/=2*Math.PI;row=[k/R*c,k/R*s,k*Math.log(R),k*Math.atan2(dy,dx)];}
  else if(kind==='vortex'){k/=2*Math.PI;row=[-k/R*s,k/R*c,k*Math.atan2(dy,dx),-k*Math.log(R)];}
  else if(kind==='doublet'){const q=k/R/R;row=[q*(s*s-c*c),-2*q*c*s,k/R*c,-k/R*s];}
  else throw Error('Unknown potential element');
  row.forEach((v,i)=>{const old=sums[i],next=f(old+f(v));corr[i]=f(corr[i]+(Math.abs(old)>=Math.abs(v)?(old-next)+v:(v-next)+old));sums[i]=next;});
 }
 const [U,V,phi,psi]=sums.map((v,i)=>f(v+corr[i]));return {u:U,v:V,phi,psi};
}
export function cylinder_flow(x,y,radius,U,G=0){
 x=f(x);y=f(y);const a=p(radius);U=p(U);G=f(G)/(2*Math.PI);const R=Math.hypot(x,y);
 if(R<a)throw Error('Point inside cylinder');const c=x/R,s=y/R,k=(a/R)**2,vr=U*(1-k)*c,vt=-U*(1+k)*s+G/R;
 const u=f(vr*c-vt*s),v=f(vr*s+vt*c);return {u,v,psi:f(U*y*(1-k)-G*(Math.log(R)-Math.log(a))),cp:f(1-(Math.hypot(u,v)/U)**2)};
}
