function finite(x) {
  if (!Number.isFinite(x)) throw Error('Expected a finite number');
  return x;
}
export function beam({length, modulus, inertia, points, segments}, stations) {
  if (![length,modulus,inertia].every(v=>Number.isFinite(v) && v>0)) throw Error('Span, E and I must be positive');
  const rigidity=finite(modulus*inertia);
  if (rigidity===0) throw Error('Flexural rigidity is below numerical range');
  const location=x=>{
    if (finite(x)<0 || x>length) throw Error('Position lies outside the beam');
  };
  if (![points,segments,stations].every(Array.isArray)) throw Error('Expected load and station arrays');
  let total=0, torque=0;
  for (const p of points) {
    if (!Array.isArray(p) || p.length!==2) throw Error('Use [position, force] for point loads');
    const [a,f]=p; location(a); finite(f);
    total+=f; torque+=f*a;
  }
  for (const segment of segments) {
    if (!Array.isArray(segment) || segment.length!==3) throw Error('Use [start, end, intensity] for uniform loads');
    const [a,b,w]=segment; location(a); location(b); finite(w);
    if (a>=b) throw Error('End of load must follow start');
    const load=w*(b-a);
    total+=load; torque+=load*(a+(b-a)/2);
  }
  const right=finite(torque/length), left=finite(total-right);
  function integrate(x) {
    let shear=left, moment=left*x, rotation=moment*x/2, displacement=rotation*x/3;
    for (const [a,f] of points) {
      if (x<a) continue;
      const d=x-a;
      shear-=f; moment-=f*d; rotation-=f*d*d/2; displacement-=f*d**3/6;
    }
    for (const [a,b,w] of segments) {
      const l=Math.max(0,Math.min(x,b)-a), d=Math.max(0,x-b), f=w*l;
      shear-=f; moment-=f*(d+l/2);
      rotation-=f*(d*d/2+d*l/2+l*l/6);
      displacement-=f*(d**3/6+d*d*l/4+d*l*l/6+l**3/24);
    }
    return [shear,moment,rotation,displacement];
  }
  const constant=-integrate(length)[3]/length;
  return {left,right,stations:stations.map(x=>{
    location(x);
    const [v,m,r,d]=integrate(x);
    return {x,shear:finite(x===length?v+right:v),moment:finite(m),slope:finite((r+constant)/rigidity),
      deflection:finite((d+constant*x)/rigidity)};
  })};
}
