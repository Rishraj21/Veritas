const finite=(v,n)=>{if(typeof v!=='number'||!Number.isFinite(v))throw Error(n+' must be finite');return v;};
function matrix(value,name){
 if(!Array.isArray(value)||!value.length||!Array.isArray(value[0])||!value[0].length)throw Error(name+' must be a nonempty matrix');
 const cols=value[0].length;
 if(value.some(row=>!Array.isArray(row)||row.length!==cols))throw Error(name+' must be rectangular');
 return value.map(row=>row.map(v=>finite(v,name+' entry')));
}
export function stateSpaceModel(A,B,C,D=0){
 const a=matrix(A,'A'),b=matrix(B,'B'),c=matrix(C,'C'),n=a.length;
 if(n>6||a.some(row=>row.length!==n))throw Error('A must be square with 1 to 6 states');
 if(b.length!==n||b[0].length!==1)throw Error('B must have shape n×1');
 if(c.length!==1||c[0].length!==n)throw Error('C must have shape 1×n');
 return {A:a,B:b.map(row=>row[0]),C:c[0],D:finite(D,'D'),states:n};
}
const multiply=(a,b)=>a.map(row=>b[0].map((_,j)=>row.reduce((s,v,k)=>s+v*b[k][j],0)));
export function controllabilityMatrix(m){
 const cols=[];let current=m.B.map(v=>[v]);
 for(let k=0;k<m.states;k++){cols.push(current.map(row=>row[0]));current=multiply(m.A,current);}
 return m.A.map((_,i)=>cols.map(col=>col[i]));
}
export function observabilityMatrix(m){
 const rows=[];let current=[m.C.slice()];
 for(let k=0;k<m.states;k++){rows.push(current[0]);current=multiply(current,m.A);}
 return rows;
}
export function matrixRank(matrix,tolerance=1e-10){
 const a=matrix.map(row=>row.slice()),rows=a.length,cols=a[0].length;
 finite(tolerance,'tolerance');if(tolerance<=0)throw Error('tolerance must be positive');
 const scale=Math.max(...a.flat().map(Math.abs));if(scale===0)return 0;
 const threshold=tolerance*Math.max(rows,cols)*scale;let rank=0;
 for(let col=0;col<cols&&rank<rows;col++){
  let pivot=rank;for(let r=rank+1;r<rows;r++)if(Math.abs(a[r][col])>Math.abs(a[pivot][col]))pivot=r;
  if(Math.abs(a[pivot][col])<=threshold)continue;
  [a[rank],a[pivot]]=[a[pivot],a[rank]];
  const value=a[rank][col];for(let j=col;j<cols;j++)a[rank][j]/=value;
  for(let i=0;i<rows;i++){if(i===rank)continue;const f=a[i][col];for(let j=col;j<cols;j++)a[i][j]-=f*a[rank][j];}
  rank++;
 }
 return rank;
}
export function structuralAnalysis(m,tolerance=1e-10){
 const controllability_matrix=controllabilityMatrix(m),observability_matrix=observabilityMatrix(m);
 const controllability_rank=matrixRank(controllability_matrix,tolerance),observability_rank=matrixRank(observability_matrix,tolerance);
 return {controllability_matrix,observability_matrix,controllability_rank,observability_rank,controllable:controllability_rank===m.states,observable:observability_rank===m.states,tolerance};
}
