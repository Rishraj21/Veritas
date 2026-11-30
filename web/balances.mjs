const f=x=>{if(typeof x!=='number'||!Number.isFinite(x))throw Error('Finite number required');return x;};
const p=x=>{if(f(x)<=0)throw Error('Positive number required');return x;};
const vec=x=>{if(x.length!==3)throw Error('Three components required');return Array.from(x,f);};
const cross=(a,b)=>[[1,2],[2,0],[0,1]].map(([i,j])=>f(a[i]*b[j]-a[j]*b[i]));
export function port_balance(ports){
 const s=new Float64Array(13),c=new Float64Array(13);let n=0;
 for(let [rho,A,u,pressure,r] of ports){
 A=vec(A);u=vec(u);r=vec(r);if(!A.some(Boolean))throw Error('Zero area');
 const m=f(p(rho)*(A[0]*u[0]+A[1]*u[1]+A[2]*u[2])),F=A.map(a=>f(-f(pressure)*a));
 const row=[m,...u.map(v=>f(m*v)),...cross(r,u).map(v=>f(m*v)),...F,...cross(r,F)];
 row.forEach((v,i)=>{const t=f(s[i]+v);c[i]=f(c[i]+(Math.abs(s[i])>=Math.abs(v)?(s[i]-t)+v:(v-t)+s[i]));s[i]=t;});n++;
 }
 if(!n)throw Error('At least one port required');
 const v=Array.from(s,(x,i)=>f(x+c[i]));
 return {mass_flux:v[0],momentum_flux:v.slice(1,4),angular_flux:v.slice(4,7),pressure_force:v.slice(7,10),pressure_moment:v.slice(10,13)};
}
export function mechanical_head(pressure,rho,speed,z,g=9.80665,alpha=1){
 if(f(speed)<0||f(alpha)<1)throw Error('Invalid speed or alpha');return f(f(pressure)/p(rho)/p(g)+alpha*speed**2/(2*g)+f(z));
}
export function required_shaft_power(rho,Q,h1,h2,loss,g=9.80665){
 if(f(Q)<0||f(loss)<0)throw Error('Nonnegative flow and loss required');return f(p(rho)*p(g)*Q*(f(h2)-f(h1)+loss));
}

export function control_volume_reaction(ports,mass_storage=0,momentum_storage=[0,0,0],angular_storage=[0,0,0],known_force=[0,0,0],known_moment=[0,0,0]){
 const v=port_balance(ports),S=vec(momentum_storage),T=vec(angular_storage),F=vec(known_force),M=vec(known_moment);
 const wall_force=S.map((x,i)=>f(x+v.momentum_flux[i]-v.pressure_force[i]-F[i]));
 const wall_moment=T.map((x,i)=>f(x+v.angular_flux[i]-v.pressure_moment[i]-M[i]));
 return {...v,mass_residual:f(f(mass_storage)+v.mass_flux),wall_force,wall_moment,fluid_on_wall_force:wall_force.map(x=>x===0?0:-x),fluid_on_wall_moment:wall_moment.map(x=>x===0?0:-x)};
}
