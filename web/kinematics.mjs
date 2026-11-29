function finite(x){if(typeof x!=="number"||!Number.isFinite(x))throw new Error("Expected finite real");return x;}
function vec(x,n){if(!Array.isArray(x)||x.length!==n)throw new Error("Invalid vector shape");return x.map(finite);}
function mat(g,n){if(!Array.isArray(g)||g.length!==n)throw new Error("Invalid matrix shape");return g.map(r=>vec(r,n));}
function dot(a,b){return finite(a.reduce((s,v,i)=>s+v*b[i],0));}
export function diagnostics(velocity,gradient,local=[0,0,0]){
 const u=vec(velocity,3),g=mat(gradient,3),t=vec(local,3);
 const strain=g.map((r,i)=>r.map((v,j)=>finite(v/2+g[j][i]/2)));
 const spin=g.map((r,i)=>r.map((v,j)=>finite(v/2-g[j][i]/2)));
 return {acceleration:g.map((r,i)=>finite(t[i]+dot(r,u))),divergence:finite(g[0][0]+g[1][1]+g[2][2]),vorticity:[finite(g[2][1]-g[1][2]),finite(g[0][2]-g[2][0]),finite(g[1][0]-g[0][1])],strain,spin};
}
export function materialDerivative(velocity,gradient,local=0){return finite(finite(local)+dot(vec(velocity,3),vec(gradient,3)));}
export function streamVelocity(x,y,c){x=finite(x);y=finite(y);const [a,b,d,e,f]=vec(c,5);return [finite(b+e*x+f*y),finite(-a-d*x-e*y)];}
export function circulation(points,velocity){if(!Array.isArray(points)||points.length<3)throw new Error("Need at least three vertices");const p=points.map(x=>vec(x,2));let total=0;for(let i=0;i<p.length;i++){const a=p[i],b=p[(i+1)%p.length],u=vec(velocity(a),2),v=vec(velocity(b),2);total=finite(total+dot([u[0]/2+v[0]/2,u[1]/2+v[1]/2],[b[0]-a[0],b[1]-a[1]]));}return total;}
export function trace(field,start,time,step,steps,frozen=false){let x=vec(start,2);time=finite(time);step=finite(step);if(!step||!Number.isInteger(steps)||steps<0||steps>100000)throw new Error("Invalid integration budget");const out=[x];const add=(a,b,h)=>a.map((v,i)=>finite(v+h*b[i]));for(let i=0;i<steps;i++){const t=frozen?time:finite(time+i*step),mid=frozen?t:finite(t+step/2),end=frozen?t:finite(t+step);const k1=vec(field(x,t),2),k2=vec(field(add(x,k1,step/2),mid),2),k3=vec(field(add(x,k2,step/2),mid),2),k4=vec(field(add(x,k3,step),end),2);x=x.map((v,j)=>finite(v+step*(k1[j]/6+k2[j]/3+k3[j]/3+k4[j]/6)));out.push(x);}return out;}
