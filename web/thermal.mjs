// Scalar SI inputs. The same descriptors drive form fields and domain validation.
const field=(label,def,domain='positive')=>[label,def,domain];
const cp=field('Specific heat cp (J/kg/K)',1004.5), gas=field('Gas constant R (J/kg/K)',287);
function gasCheck(c,r) { if (c<=r) throw Error('cp must exceed the specific gas constant'); }
function lmtd(a,b) {
  if (a<=0 || b<=0) throw Error('Both terminal temperature differences must be positive');
  if (a===b) return a;
  const lo=Math.min(a,b), hi=Math.max(a,b), delta=hi-lo;
  return delta/(delta<=lo ? Math.log1p(delta/lo) : Math.log(hi)-Math.log(lo));
}
const specs=[
  ['polytropic','Ideal gas','Polytropic process','Fixed-mass ideal gas with constant specific heats and quasistatic boundary work. Work out and heat in are positive.',
    [field('Initial absolute pressure (Pa)',100000),field('Initial temperature (K)',300),field('Final / initial volume',2),field('Polytropic exponent n',1.2,'signed'),cp,gas],
    ['Final pressure (Pa)','Final temperature (K)','Work out (J/kg)','Internal energy change (J/kg)','Heat in (J/kg)','Entropy change (J/kg/K)'],
    (p,t,v,n,c,r)=>{
      gasCheck(c,r);
      const lv=Math.log(v),lt=(1-n)*lv,change=Math.expm1(lt);
      const w=r*t*(n===1?lv:change/(1-n)),du=(c-r)*t*change;
      const p2=p*Math.exp(-n*lv),t2=t*Math.exp(lt);
      if (p2===0 || t2===0) throw Error('Final state below numerical range');
      return [p2,t2,w,du,w+du,((c-r)*(1-n)+r)*lv];
    }],
  ['brayton','Ideal gas','Air-standard Brayton cycle','Constant cp and R. Adiabatic compressor and turbine, no pressure losses. The model requires a positive net-work cycle.',
    [field('Compressor inlet temperature (K)',300),field('Turbine inlet temperature (K)',1250),field('Compressor pressure ratio',8),cp,gas,field('Compressor efficiency',0.85),field('Turbine efficiency',0.88)],
    ['Compressor exit (K)','Turbine exit (K)','Compressor work in (J/kg)','Turbine work out (J/kg)','Net work (J/kg)','Heat supplied (J/kg)','Heat rejected (J/kg)','Thermal efficiency'],
    (t1,t3,p,c,r,ec,et)=>{
      gasCheck(c,r);
      if (p<=1 || ec>1 || et>1) throw Error('Use pressure ratio >1 and efficiencies ≤1');
      const lt=r/c*Math.log(p),rise=t1*Math.expm1(lt)/ec,drop=-et*t3*Math.expm1(-lt);
      const t2=t1+rise,t4=t3-drop,q=c*(t3-t2),net=c*(drop-rise);
      if (q<=0 || net<=0) throw Error('Cycle requires positive heat input and net work');
      return [t2,t4,c*rise,c*drop,net,q,c*(t4-t1),net/q];
    }],
  ...['parallel','counterflow'].map(arr=>['rating_'+arr,'Heat exchangers','Outlet temperatures — '+arr,
    'Constant heat-capacity rates and overall U, negligible heat exchange with the surroundings.',
    [field('Hot inlet (K)',400),field('Cold inlet (K)',300),field('Hot capacity rate (W/K)',2000),field('Cold capacity rate (W/K)',1000),field('Conductance UA (W/K)',1600,'nonnegative')],
    ['Heat rate to cold stream (W)','Hot outlet (K)','Cold outlet (K)','Effectiveness','NTU'],(h,c,ch,cc,ua)=>{
      if (h<c) throw Error('Hot inlet must be at least as warm as the cold inlet');
      const min=Math.min(ch,cc),cr=min/Math.max(ch,cc),ntu=ua/min;
      let eff;
      if (arr==='parallel') eff=-Math.expm1(-ntu*(1+cr))/(1+cr);
      else {
        const phi=cr===1?ntu:-Math.expm1(-ntu*(1-cr))/(1-cr);
        eff=phi/(1+cr*phi);
      }
      const q=eff*min*(h-c);
      return [q,h-q/ch,c+q/cc,eff,ntu];
    }]),
  ...['parallel','counterflow'].map(arr=>['area_'+arr,'Heat exchangers','Required area — '+arr,
    'Specified duty and terminal temperatures. Constant overall U, correction factor F = 1, positive local driving temperature differences.',
    [field('Heat rate into cold stream (W)',20000,'nonnegative'),field('Overall U (W/m²/K)',500),field('Hot inlet (K)',390),field('Hot outlet (K)',370),field('Cold inlet (K)',300),field('Cold outlet (K)',340)],
    ['Area (m²)','Log mean difference (K)'],(q,u,h1,h2,c1,c2)=>{
      if (h2>h1 || c2<c1) throw Error('Check stream temperature directions');
      if ((q===0)!==(h1===h2) || (q===0)!==(c1===c2)) throw Error('Duty and temperature changes must agree');
      const mean=arr==='parallel'?lmtd(h1-c1,h2-c2):lmtd(h1-c2,h2-c1);
      return [q/u/mean,mean];
    }]),
];
export const thermalModels=specs.map(([id,topic,title,scope,fields,outputs])=>({id,topic,title,scope,fields,outputs}));
export function evaluateThermal(id,args) {
  const spec=specs.find(row=>row[0]===id);
  if (!spec || !Array.isArray(args) || args.length!==spec[4].length) throw Error('Invalid thermal model or inputs');
  spec[4].forEach(([label,,domain],i)=>{
    const x=args[i];
    if (!Number.isFinite(x) || (domain==='positive' && x<=0) || (domain==='nonnegative' && x<0)) throw Error('Invalid '+label);
  });
  const values=spec[6](...args);
  if (!values.every(Number.isFinite)) throw Error('Result outside the finite numerical range');
  return values;
}
