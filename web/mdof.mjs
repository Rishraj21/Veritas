function finite(x){if(typeof x!=="number"||!Number.isFinite(x))throw Error("Expected finite number");return x;}
function vector(x,n){if(!Array.isArray(x)||x.length!==n)throw Error("Invalid vector length");return x.map(finite);}
function nonnegative(x){if(finite(x)<0)throw Error("Expected nonnegative value");return x;}
export function analyze(masses,K){
 if(!Array.isArray(masses)||masses.length<1||masses.length>64)throw Error("Use 1 to 64 masses");
 const n=masses.length,m=vector(masses,n);if(m.some(x=>x<=0))throw Error("Masses must be positive");
 if(!Array.isArray(K)||K.length!==n)throw Error("Invalid stiffness matrix");
 const root=m.map(Math.sqrt),a=K.map(row=>vector(row,n));
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)a[i][j]=finite(a[i][j]/root[i]/root[j]);
 let scale=0;for(const row of a)for(const x of row)scale=Math.max(scale,Math.abs(x));
 const s=scale||1,A=a.map(row=>row.map(x=>x/s));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(Math.abs(A[i][j]-A[j][i])>1e-12)throw Error("Stiffness must be symmetric");A[i][j]=A[j][i]=(A[i][j]+A[j][i])/2;}
 const orig=A.map(row=>row.slice()),V=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
 let sweeps=0;
 const off=()=>{let r=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)r=Math.max(r,Math.abs(A[i][j]));return r;};
 while(off()>1e-14&&sweeps<60){
  for(let p=0;p<n;p++)for(let q=p+1;q<n;q++){
   const b=A[p][q];if(Math.abs(b)<=1e-16)continue;
   const tau=(A[q][q]-A[p][p])/(2*b),t=(tau>=0?1:-1)/(Math.abs(tau)+Math.hypot(1,tau)),c=1/Math.hypot(1,t),h=t*c;
   A[p][p]-=t*b;A[q][q]+=t*b;A[p][q]=A[q][p]=0;
   for(let k=0;k<n;k++){
    if(k!==p&&k!==q){const u=A[k][p],v=A[k][q];A[k][p]=A[p][k]=c*u-h*v;A[k][q]=A[q][k]=h*u+c*v;}
    const u=V[k][p],v=V[k][q];V[k][p]=c*u-h*v;V[k][q]=h*u+c*v;
   }
  }sweeps++;
 }
 if(off()>1e-14)throw Error("Jacobi iteration did not converge");
 const order=Array.from({length:n},(_,i)=>i).sort((i,j)=>A[i][i]-A[j][j]);
 const eigenvalues=[],modes=[],unresolved=[];let residual=0,orthogonality=0;
 for(const j of order){let l=A[j][j];if(l < -1e-12)throw Error("Stiffness has a negative mode");
  if(Math.abs(l)<=1e-12){unresolved.push(eigenvalues.length);l=0;}
  eigenvalues.push(finite(l*s));modes.push(V.map((row,i)=>finite(row[j]/root[i])));
  for(let i=0;i<n;i++){let r=-l*V[i][j];for(let k=0;k<n;k++)r+=orig[i][k]*V[k][j];residual=Math.max(residual,Math.abs(r));}
 }
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){let r=-(i===j);for(let k=0;k<n;k++)r+=V[k][i]*V[k][j];orthogonality=Math.max(orthogonality,Math.abs(r));}
 return {eigenvalues,omega:eigenvalues.map(Math.sqrt),modes,unresolved,sweeps,scaled_residual:residual,orthogonality_error:orthogonality};
}
export function freeResponse(masses,K,x0,v0,t){
 const r=analyze(masses,K),n=masses.length;x0=vector(x0,n);v0=vector(v0,n);t=nonnegative(t);const x=Array(n).fill(0),v=x.slice();
 for(let j=0;j<n;j++){const p=r.modes[j],w=r.omega[j],z=finite(w*t),C=Math.cos(z),S=w?Math.sin(z)/w:t;let q=0,u=0;
  for(let i=0;i<n;i++){q+=p[i]*masses[i]*x0[i];u+=p[i]*masses[i]*v0[i];}
  const qt=finite(q*C+u*S),ut=finite(u*C-q*w*Math.sin(z));
  for(let i=0;i<n;i++){x[i]=finite(x[i]+p[i]*qt);v[i]=finite(v[i]+p[i]*ut);}
 }return {displacement:x,velocity:v};
}
export function harmonicResponse(masses,K,omega,F,alpha=0,beta=0){
 const r=analyze(masses,K),n=masses.length;omega=nonnegative(omega);alpha=nonnegative(alpha);beta=nonnegative(beta);F=vector(F,n);
 const real=Array(n).fill(0),imag=real.slice();
 for(let j=0;j<n;j++){const l=r.eigenvalues[j],p=r.modes[j],a=omega===r.omega[j]?0:finite(l-omega*omega),b=finite(omega*(alpha+beta*l)),d=Math.hypot(a,b);
  if(!d||!Number.isFinite(d))throw Error("Singular dynamic stiffness");let q=0;for(let i=0;i<n;i++)q+=p[i]*F[i];q=finite(q/d);
  for(let i=0;i<n;i++){real[i]=finite(real[i]+p[i]*q*a/d);imag[i]=finite(imag[i]-p[i]*q*b/d);}
 }return {real,imag,amplitude:real.map((v,i)=>finite(Math.hypot(v,imag[i])))};
}
