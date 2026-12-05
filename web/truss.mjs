// Determinate planar truss equilibrium, two Cartesian equations per joint.
function pair(value) {
  if (!Array.isArray(value) || value.length !== 2 || !value.every(Number.isFinite))
    throw Error('Expected two finite components');
  return value;
}
function unit(x, y) {
  const length = Math.hypot(x, y);
  if (!(length > 0 && Number.isFinite(length))) throw Error('Invalid member length or support direction');
  return [x/length, y/length];
}
function solve(matrix, rhs) {
  const n = rhs.length;
  const a = matrix.map(row => row.slice()), b = rhs.slice();
  const scale = a.map(row => Math.max(...row.map(Math.abs)));
  if (scale.some(s => s === 0)) throw Error('Unrestrained equilibrium equation');
  for (let k = 0; k < n; k++) {
    let pivot = k;
    for (let i = k + 1; i < n; i++)
      if (Math.abs(a[i][k])/scale[i] > Math.abs(a[pivot][k])/scale[pivot]) pivot = i;
    if (Math.abs(a[pivot][k])/scale[pivot] <= 1e-14) throw Error('Singular or nearly singular truss geometry');
    [a[pivot], a[k]] = [a[k], a[pivot]];
    [b[pivot], b[k]] = [b[k], b[pivot]];
    [scale[pivot], scale[k]] = [scale[k], scale[pivot]];
    for (let i = k + 1; i < n; i++) {
      const multiplier = a[i][k]/a[k][k];
      for (let j = k + 1; j < n; j++) a[i][j] -= multiplier*a[k][j];
      b[i] -= multiplier*b[k];
    }
  }
  const x = Array(n).fill(0);
  for (let i = n-1; i >= 0; i--) {
    let value = b[i];
    for (let j = i+1; j < n; j++) value -= a[i][j]*x[j];
    x[i] = value/a[i][i];
  }
  if (!x.every(Number.isFinite)) throw Error('Nonfinite solution');
  return x;
}
export function truss({joints, members, supports, loads}) {
  if (!Array.isArray(joints) || joints.length < 2 || joints.length > 64) throw Error('Use 2–64 joints');
  joints.forEach(pair);
  if (new Set(joints.map(p=>p.join(','))).size !== joints.length) throw Error('Joint positions must be distinct');
  const n = joints.length, size = 2*n;
  if (![members,supports,loads].every(Array.isArray) || members.length+supports.length !== size || loads.length !== n)
    throw Error('Need one force pair per joint and 2j = m + r');
  loads.forEach(pair);
  const a = Array.from({length:size}, () => Array(size).fill(0));
  const index = i => {
    if (!Number.isInteger(i) || i<0 || i>=n) throw Error('Invalid zero-based joint index');
  };
  const edges = new Set();
  members.forEach((member,k) => {
    const [i,j] = pair(member);
    index(i); index(j);
    const key = [Math.min(i,j),Math.max(i,j)].join(',');
    if (i === j || edges.has(key)) throw Error('Duplicate or zero-length member');
    edges.add(key);
    const [x,y] = unit(joints[j][0]-joints[i][0], joints[j][1]-joints[i][1]);
    a[2*i][k]=x; a[2*i+1][k]=y; a[2*j][k]=-x; a[2*j+1][k]=-y;
  });
  supports.forEach((support,s) => {
    if (!Array.isArray(support) || support.length !== 3) throw Error('Expected joint and two support direction components');
    const [i,dx,dy] = support;
    index(i); pair([dx,dy]);
    const k = s+members.length;
    [a[2*i][k],a[2*i+1][k]] = unit(dx,dy);
  });
  const b = loads.flat().map(f=>-f);
  const solution = solve(a,b);
  let residual=0, norm=0;
  a.forEach((row,i) => {
    residual=Math.max(residual,Math.abs(row.reduce((sum,v,j)=>sum+v*solution[j],0)-b[i]));
    norm=Math.max(norm,row.reduce((sum,v)=>sum+Math.abs(v),0));
  });
  const denominator=norm*Math.max(...solution.map(Math.abs))+Math.max(...b.map(Math.abs));
  if (![residual,denominator].every(Number.isFinite)) throw Error('Nonfinite residual calculation');
  return {member_forces:solution.slice(0,members.length), reactions:solution.slice(members.length),
    max_joint_residual:residual, backward_error:denominator ? residual/denominator : 0};
}
