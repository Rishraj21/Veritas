// Uniform verification problems for the browser, using three matrix diagonals.
const positive=(v,name)=>{
  if (!Number.isFinite(v) || v<=0) throw Error(name+' must be positive and finite');
  return v;
};
const finite=v=>{if (!Number.isFinite(v)) throw Error('Nonfinite input or result');return v;};
function size(n) { if (!Number.isInteger(n) || n<2 || n>4096) throw Error('Choose 2–4096 cells or elements'); }
function tridiagonal(lower,diagonal,upper,rhs) {
  const n=diagonal.length;
  // The assembly produces diagonally dominant transport or restrained SPD bar systems.
  for (let i=1;i<n;i++) {
    if (diagonal[i-1]===0) throw Error('Zero tridiagonal pivot');
    const m=lower[i-1]/diagonal[i-1];
    diagonal[i]-=m*upper[i-1];
    rhs[i]-=m*rhs[i-1];
  }
  const x=new Float64Array(n);
  x[n-1]=finite(rhs[n-1]/diagonal[n-1]);
  for (let i=n-2;i>=0;i--) x[i]=finite((rhs[i]-upper[i]*x[i+1])/diagonal[i]);
  return x;
}
export function transport(n,length,u,d,scheme) {
  size(n);positive(length,'Length');finite(u);positive(d,'Diffusivity');
  if (!['central','upwind'].includes(scheme)) throw Error('Choose upwind or central');
  const h=positive(length/n,'Cell width'), k=positive(d/h,'Face diffusivity'), pe=finite(u/k);
  if (scheme==='central' && Math.abs(pe)>2) throw Error('Central scheme requires |cell Peclet| ≤ 2');
  let a,b,bl,ar,br;
  if (scheme==='central') {a=k+u/2;b=k-u/2;bl=ar=2*k;br=2*k-u;}
  else {a=k+Math.max(u,0);b=k+Math.max(-u,0);bl=br=2*k+Math.max(-u,0);ar=2*k+Math.max(u,0);}
  const diag=new Float64Array(n).fill(a+b), rhs=new Float64Array(n);
  diag[0]+=bl-b; diag[n-1]+=ar-a; rhs[n-1]=br;
  const v=tridiagonal(new Float64Array(n-1).fill(-a),diag,new Float64Array(n-1).fill(-b),rhs);
  const totalPe=finite(pe*n), x=[], y=[], exact=[];
  let error=0, imbalance=0, previous=-bl*v[0];
  for (let i=0;i<n;i++) {
    const xi=(i+0.5)/n;
    // Evaluate the exact solution without exponentiating a large positive Peclet number.
    const ref=totalPe===0 ? xi : totalPe>0 ? Math.exp(totalPe*(xi-1))*(-Math.expm1(-totalPe*xi))/(-Math.expm1(-totalPe))
      : Math.expm1(totalPe*xi)/Math.expm1(totalPe);
    const flux=i===n-1 ? ar*v[i]-br : a*v[i]-b*v[i+1];
    imbalance=Math.max(imbalance,Math.abs(flux-previous)); previous=flux;
    error=Math.max(error,Math.abs(ref-v[i]));
    x.push(xi*length); y.push(v[i]); exact.push(ref);
  }
  return {x,y,exact,error:finite(error),residual:finite(imbalance)};
}
export function axialBar(n,length,modulus,area,q,tip) {
  size(n);positive(length,'Length');positive(modulus,'Young’s modulus');positive(area,'Area');finite(q);finite(tip);
  const h=positive(length/n,'Element length'), ea=positive(modulus*area,'Axial rigidity'), k=positive(ea/h,'Element stiffness');
  // Node zero is fixed. Unknowns run from physical node 1 through the free tip.
  const diag=new Float64Array(n).fill(2*k), rhs=new Float64Array(n).fill(q*h);
  diag[n-1]=k; rhs[n-1]=q*h/2+tip;
  const free=tridiagonal(new Float64Array(n-1).fill(-k),diag,new Float64Array(n-1).fill(-k),rhs);
  const y=[0,...free], x=[], exact=[];
  let error=0,residual=0;
  for (let i=0;i<=n;i++) {
    const position=length*(i/n), ref=finite(position*(tip+q*(length-position/2))/ea);
    x.push(position);exact.push(ref);error=Math.max(error,Math.abs(y[i]-ref));
    if (i>0) {
      const internal=k*(y[i]-y[i-1])-(i<n?k*(y[i+1]-y[i]):0);
      residual=Math.max(residual,Math.abs(internal-(i===n?tip+q*h/2:q*h)));
    }
  }
  return {x,y,exact,error:finite(error),residual:finite(residual),reaction:finite(-k*y[1]-q*h/2)};
}
