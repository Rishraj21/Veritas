const f=x=>{if(typeof x!=='number'||!Number.isFinite(x))throw Error('Expected finite real number');return x;};
const p=x=>{if(f(x)<=0)throw Error('Expected positive number');return x;};
const nn=x=>{if(f(x)<0)throw Error('Expected nonnegative number');return x;};
export function pressure_path(segments, surface_pressure=0,g=9.80665){g=p(g);const initial=f(surface_pressure);let total=0,correction=0;for(const [rho,dz] of segments){const term=f(-p(rho)*g*f(dz)),updated=f(total+term);correction=f(correction+(Math.abs(total)>=Math.abs(term)?(total-updated)+term:(term-updated)+total));total=updated;}const delta=f(total+correction);return {delta,pressure:f(initial+delta)};}
export const staticsModels=[
 ['gas_pressure','Ideal gas hydrostatic pressure','Pa','p = p₀ exp(−g Δz/(RT₀) · log1p(x)/x), x = LΔz/T₀',[['Absolute reference pressure','Pa',101325],['Elevation change','m',4000],['Gas constant','J/(kg K)',287.05],['Reference temperature','K',293.15],['Temperature gradient','K/m',0],['Gravity','m/s²',9.81]],(p0,dz,R,T,L,g)=>{const x=f(f(L)*f(dz)/p(T));if(x<=-1)throw Error('Temperature must stay positive');return p(p(p0)*Math.exp(-p(g)*dz/p(R)/T*(x?Math.log1p(x)/x:1)));}],
 ['liquid_pressure_change','Constant bulk-modulus pressure change','Pa','Δp = −K log1p(−ρgh/K)',[['Reference density','kg/m³',1000],['Downward depth change','m',10000],['Bulk modulus','Pa',2.2e9],['Gravity','m/s²',9.81]],(rho,h,K,g)=>{const x=f(p(rho)*p(g)*f(h)/p(K));if(x>=1)throw Error('Constant-K model singularity');return f(-K*Math.log1p(-x));}],
 ['plane_force','Net planar force','N','F = A p_c',[['Area','m²',6],['Net centroid pressure','Pa',29620]],(a,c)=>f(p(a)*f(c))],
 ['plane_moment','Planar pressure moment','N·m','M = ρg I sinθ',[['Density','kg/m³',1000],['Centroidal second moment','m⁴',4.5],['Inclination','rad',Math.PI/6],['Gravity','m/s²',9.81]],(rho,I,t,g)=>{if(f(t)<0||t>Math.PI/2)throw Error('Angle must be in [0, π/2]');return f(p(rho)*p(g)*nn(I)*Math.sin(t));}],
 ['pressure_offset','Center of pressure offset','m','s = M/F',[['Signed force','N',177720],['Signed moment','N·m',22072.5]],(F,M)=>{if(!f(F))throw Error('Zero resultant has no unique pressure center');return f(f(M)/F);}],
 ['floating_fraction','Floating submerged fraction','1','V_sub/V = ρ_body/ρ_fluid',[['Body density','kg/m³',800],['Fluid density','kg/m³',1000]],(a,b)=>{const r=p(a)/p(b);if(r>1)throw Error('Body cannot float in this fluid');return f(r);}],
 ['metacentric_height','Initial metacentric height','m','GM = KB − KG + I/V',[['Buoyancy center elevation','m',.5],['Gravity center elevation','m',.8],['Waterplane second moment','m⁴',.6],['Displaced volume','m³',1]],(kb,kg,I,V)=>f(f(kb)-f(kg)+nn(I)/p(V))],
 ['translating_pressure_change','Accelerating tank pressure difference','Pa','Δp = −ρ[aₓ Δx + (g+a_z) Δz]',[['Density','kg/m³',1000],['Horizontal displacement','m',2],['Upward displacement','m',1],['Horizontal acceleration','m/s²',3],['Upward acceleration','m/s²',0],['Gravity','m/s²',9.81]],(rho,dx,dz,ax,az,g)=>f(-p(rho)*(f(ax)*f(dx)+(p(g)+f(az))*f(dz)))],
 ['rotation_level_change','Rotating free-surface level change','m','Δz = ω²(r₂−r₁)(r₂+r₁)/(2g)',[['Angular speed','rad/s',4],['Initial radius','m',0],['Final radius','m',2],['Gravity','m/s²',9.81]],(w,a,b,g)=>f(f(w)*w*(nn(b)-nn(a))*(b+a)/(2*p(g)))],
];

function gate(rho,b,L,d,g){rho=p(rho);b=p(b);L=p(L);d=f(d);g=p(g);const wet=Math.min(L,Math.max(0,f(d+L))),a=Math.max(0,d);return [f(rho*g*b*wet*(a+wet/2)),L-wet,wet,a];}
function gateCenter(...args){const [F,dry,wet,a]=gate(...args);if(!F)throw Error('Dry gate or zero resultant');return f(dry+wet*((a/2+wet/3)/(a+wet/2)));}
function arc(rho,b,R,d,g,k){R=p(R);return f(p(rho)*p(g)*p(b)*R*(nn(d)+k*R));}
function layerCenter(r1,v1,z1,r2,v2,z2){const m1=f(p(r1)*nn(v1)),m2=f(p(r2)*nn(v2)),m=f(m1+m2);z1=f(z1);z2=f(z2);if(!m)throw Error('Zero displaced mass');return f(m1/m*z1+m2/m*z2);}
function tankDepths(mean,H,q){mean=nn(mean);H=p(H);q=nn(q);if(mean>H)throw Error('Initial depth exceeds tank height');if(!mean)return [0,0];const rim=Math.min(H,mean>=q/2?f(mean+q/2):f(Math.sqrt(q)*Math.sqrt(2*mean)));const retained=rim>=q?rim-q/2:(rim/q)*rim/2;return [rim,Math.min(mean,nn(retained))];}
function tank(R,H,mean,w,g){R=p(R);const q=f((f(w)*R)**2/(2*p(g))),[rim,retained]=tankDepths(mean,H,q);return [R,rim,retained,q];}
const gateFields=[['Density','kg/m³',1000],['Width','m',2],['Gate length','m',3],['Top depth (negative above surface)','m',-1],['Gravity','m/s²',10]];
const arcFields=[['Density','kg/m³',1000],['Width','m',3],['Radius','m',2],['Circle center depth','m',1],['Gravity','m/s²',10]];
const tankFields=[['Radius','m',1],['Tank height','m',1.6],['Initial liquid depth','m',1.5],['Angular speed','rad/s',2],['Gravity','m/s²',1]];
staticsModels.push(
 ['partial_gate_force','Partly immersed vertical gate force','N','F = ρgb Lwet (a + Lwet/2)',gateFields,(...args)=>gate(...args)[0]],
 ['partial_gate_center','Partly immersed gate pressure center from top','m','s = Ldry + Lwet (a/2 + Lwet/3)/(a + Lwet/2)',gateFields,gateCenter],
 ['quarter_arc_horizontal','Lower-right quadrant inward horizontal load','N','Fₓ = ρgbR(d + R/2)',arcFields,(...args)=>arc(...args,.5)],
 ['quarter_arc_vertical','Lower-right quadrant inward upward load','N','Fᵤ = ρgbR(d + πR/4)',arcFields,(...args)=>arc(...args,Math.PI/4)],
 ['layered_buoyancy','Two-layer buoyancy','N','F = g(ρ₁V₁ + ρ₂V₂)',[['Density 1','kg/m³',800],['Displaced volume 1','m³',1],['Density 2','kg/m³',1000],['Displaced volume 2','m³',2],['Gravity','m/s²',10]],(r1,v1,r2,v2,g)=>f(p(g)*(p(r1)*nn(v1)+p(r2)*nn(v2)))],
 ['layered_buoyancy_center','Two-layer buoyancy center elevation','m','z = (ρ₁V₁z₁ + ρ₂V₂z₂)/(ρ₁V₁ + ρ₂V₂)',[['Density 1','kg/m³',800],['Volume 1','m³',1],['Centroid 1 upward elevation','m',2],['Density 2','kg/m³',1000],['Volume 2','m³',2],['Centroid 2 upward elevation','m',0]],layerCenter],
 ['manometer_three','Manometer: final pressure (three connected segments)','Pa','p = p₀ − g ΣρᵢΔzᵢ; upward Δz positive; unused Δz = 0',[['Starting pressure (common datum)','Pa',101325],['Density 1','kg/m³',1000],['Elevation change 1','m',-2],['Density 2','kg/m³',800],['Elevation change 2','m',1],['Density 3','kg/m³',1000],['Elevation change 3','m',0],['Gravity','m/s²',10]],(p0,r1,z1,r2,z2,r3,z3,g)=>pressure_path([[r1,z1],[r2,z2],[r3,z3]],p0,g).pressure],
 ['rotating_tank_rim','Rotating open cylinder rim depth','m','Volume-constrained paraboloid, rim capped at tank height',tankFields,(...args)=>tank(...args)[1]],
 ['rotating_tank_retained','Rotating open cylinder retained volume','m³','V = πR² mean wet depth',tankFields,(...args)=>{const [R,,h]=tank(...args);return f(Math.PI*R*R*h);}],
 ['rotating_tank_spill','Rotating open cylinder spilled volume','m³','Vspill = πR²(initial depth − retained mean depth)',tankFields,(...args)=>{const [R,,h]=tank(...args);return f(Math.PI*R*R*Math.max(0,args[2]-h));}],
 ['rotating_tank_dry_radius','Rotating open cylinder dry floor radius','m','Rdry = R sqrt(max(0,1 − rim/rise))',tankFields,(...args)=>{const [R,rim,,q]=tank(...args);return !args[2]?R:q?f(R*Math.sqrt(Math.max(0,1-rim/q))):0;}],
 ['translating_tank_retained','Horizontally accelerating open rectangular tank retained volume','m³','V = Lb mean wet depth; rise = |aₓ|L/g',[['Length along acceleration','m',2],['Width','m',3],['Tank height','m',1.6],['Initial liquid depth','m',1.5],['Horizontal acceleration','m/s²',1],['Gravity','m/s²',1]],(L,b,H,mean,ax,g)=>{L=p(L);b=p(b);const [,h]=tankDepths(mean,H,f(Math.abs(f(ax))*L/p(g)));return f(L*b*h);}]
);


// Exact integration on a directed piecewise-linear profile; z=0 free surface.
export function polyline_load(points,rho,width,g=9.80665){
 const gammaB=f(p(rho)*p(g)*p(width)), totals=[0,0,0], corrections=[0,0,0];
 let previous=null,count=0;
 for(const pt of points){
  if(!pt||pt.length!==2)throw Error('Expected x,z point pair');
  const x=f(pt[0]),z=f(pt[1]);
  if(previous===null){previous=[x,z];continue;}
  count++;
  let [a,c]=previous,b=x,d=z;previous=[x,z];
  if(c>=0&&d>=0)continue;
  if(c>0){a=f(a+(b-a)*(c/(c-d)));c=0;}
  else if(d>0){b=f(a+(b-a)*(c/(c-d)));d=0;}
  const dx=f(b-a),dz=f(d-c),h0=-c,h1=-d,h=f(h0+h1);
  if(!h)continue;
  const t=(h0/h+2*(h1/h))/3,k=f(gammaB*(h/2)),fx=f(-dz*k),fz=f(dx*k);
  const terms=[fx,fz,f((a+t*dx)*fz-(c+t*dz)*fx)];
  for(let i=0;i<3;i++){const old=totals[i],v=terms[i],next=f(old+v);corrections[i]=f(corrections[i]+(Math.abs(old)>=Math.abs(v)?(old-next)+v:(v-next)+old));totals[i]=next;}
 }
 if(!count)throw Error('At least two points required');
 const [fx,fz,moment]=totals.map((v,i)=>f(v+corrections[i]));
 return {fx,fz,moment};
}
function prism(A,lo,hi,H,ru,rl){
 A=p(A);lo=f(lo);hi=f(hi);H=p(H);ru=p(ru);rl=p(rl);
 if(hi<=lo)throw Error('Top must exceed bottom');
 if(rl<ru)throw Error('Lower liquid must not be lighter than upper liquid');
 const part=(a,b,r)=>b>a?[f(r*A*f(b-a)),f(a/2+b/2)]:[0,0];
 return [...part(Math.max(lo,-H),Math.min(hi,0),ru),...part(lo,Math.min(hi,-H),rl)];
}
export function prism_buoyancy(A,lo,hi,H,ru,rl,g=9.80665){const [m1,,m2]=prism(A,lo,hi,H,ru,rl);return f(p(g)*f(m1+m2));}
export function prism_buoyancy_center(...args){const [m1,z1,m2,z2]=prism(...args),m=f(m1+m2);if(!m)throw Error('Zero displaced mass');return f(m1/m*z1+m2/m*z2);}
const prismFields=[['Prism cross-sectional area','m²',2],['Bottom elevation','m',-3],['Top elevation','m',1],['Upper layer thickness','m',1],['Upper density','kg/m³',800],['Lower density','kg/m³',1000]];
staticsModels.push(
 ['prism_buoyancy','Two-layer vertical prism buoyancy','N','Automatic clipping at z=0 and z=−H',[...prismFields,['Gravity','m/s²',10]],prism_buoyancy],
 ['prism_buoyancy_center','Two-layer prism displaced centroid elevation','m','z = Σρᵢ Vᵢ zᵢ / Σρᵢ Vᵢ',prismFields,prism_buoyancy_center]
);
