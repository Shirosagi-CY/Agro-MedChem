// Four-parameter increasing log-logistic regression on individual observations.
// Internal response units are fractions. The public curve uses percent points.
const logistic = z => 1 / (1 + Math.exp(-z));
const dot = (a,b) => a.reduce((s,v,i) => s + v*b[i],0);

export function sigmoidPercent({bottom,top,logMid,hill},x) {
  return bottom + (top-bottom)*logistic(Math.LN10*hill*(x-logMid));
}

// For fixed midpoint and shape, the two plateaus solve a linear least-squares
// problem. Optimizing only these two nonlinear variables improves conditioning.
function profile(z,y,mean,mid,logK) {
  const k=Math.exp(logK);
  const p=z.map(v=>logistic(k*(v-mid)));
  const pm=p.reduce((s,v)=>s+v,0)/p.length;
  let cross=0,ss=0;
  for (let i=0;i<p.length;i++) {
    const h=p[i]-pm;
    cross+=h*(y[i]-mean);
    ss+=h*h;
  }
  if (!(ss>1e-18 && cross>0)) return null;
  const amplitude=cross/ss, bottom=mean-amplitude*pm;
  let error=0;
  for (let i=0;i<p.length;i++) error+=((y[i]-mean)-amplitude*(p[i]-pm))**2;
  if (!Number.isFinite(error)) return null;
  return {mid,logK,k,bottom,top:bottom+amplitude,error};
}

// Multistart 2D Nelder–Mead on scaled log doses. Do not report an optimum
// that reaches the numerical search boundary as a converged dose-response.
function solve(z,y,mean) {
  const attempt=(m,k)=>{
    if (m >= -2 && m <= 3 && k >= -6 && k <= 10) {
      const q=profile(z,y,mean,m,k);
      if(q) return q;
    }
    return {mid:m,logK:k,error:Infinity};
  };
  const rank=(a,b)=>a.error-b.error;
  const candidates=[];
  const doses=[...new Set(z)].sort((a,b)=>a-b);
  for (const k of [1.5,5,14,40,110]) {
    const seeds=[];
    for (let j=1;j<doses.length;j++)
      seeds.push(attempt((doses[j]+doses[j-1])/2,Math.log(k)));
    const first=seeds.sort(rank)[0];
    if (Number.isFinite(first.error)) candidates.push(first);
  }
  let best=null;
  for (const start of candidates) {
    const tri=[start,attempt(start.mid+Math.min(.15,1/start.k),start.logK),
               attempt(start.mid,start.logK+.3)];
    for (let it=0;it<240;it++) {
      const [a,b,c]=tri.sort(rank);
      if (Math.max(Math.abs(a.mid-b.mid),Math.abs(a.mid-c.mid),
                   Math.abs(a.logK-b.logK),Math.abs(a.logK-c.logK))<1e-9) {
        if (!best || a.error<best.error) best=a;
        break;
      }
      const m=(a.mid+b.mid)/2, k=(a.logK+b.logK)/2;
      const move=t=>attempt(m+t*(m-c.mid),k+t*(k-c.logK));
      const r=move(1);
      if (r.error<a.error) {
        const e=move(2);
        tri[2]=e.error<r.error ? e : r;
      } else if (r.error<b.error) {
        tri[2]=r;
      } else {
        const h=move(r.error<c.error ? .5 : -.5);
        if(h.error<Math.min(c.error,r.error)) tri[2]=h;
        else {
          tri[1]=attempt((a.mid+b.mid)/2,(a.logK+b.logK)/2);
          tri[2]=attempt((a.mid+c.mid)/2,(a.logK+c.logK)/2);
        }
      }
    }
  }
  if (!best || best.mid<=-1.99999 || best.mid>=2.99999 ||
      best.logK<=-5.99999 || best.logK>=9.99999) return null;
  return best;
}

// Modified Gram–Schmidt, with a second pass. If J=QR, then for a functional
// with gradient g, g' (J'J)^-1 g = ||R^-T g||². Avoid normal equations.
function covariance(z,{bottom,top,k,mid}) {
  const p=z.map(v=>logistic(k*(v-mid)));
  const d=p.map(v=>(top-bottom)*v*(1-v)*k);
  const cols=[p.map(v=>1-v),p,d.map(v=>-v),d.map((v,i)=>v*(z[i]-mid))];
  const r=cols.map(()=>Array(4).fill(0));
  const norms2=cols.map(v=>dot(v,v));
  const scale=Math.sqrt(Math.max(...norms2));
  for(let j=0;j<4;j++){
    const v=cols[j];
    for(let pass=0;pass<2;pass++) for(let i=0;i<j;i++){
      const proj=dot(v,cols[i]);
      r[i][j]+=proj;
      for(let u=0;u<v.length;u++) v[u]-=proj*cols[i][u];
    }
    r[j][j]=Math.sqrt(dot(v,v));
    if (!(r[j][j]>1e-8*scale)) return null;
    for(let u=0;u<v.length;u++) v[u]/=r[j][j];
  }
  const variance=g=>{
    const v=g.slice();
    for(let i=0;i<4;i++){
      for(let j=0;j<i;j++) v[i]-=r[j][i]*v[j];
      v[i]/=r[i][i];
    }
    return dot(v,v);
  };
  // The individual QR diagonals can look adequate even when several parameters
  // jointly approach the linear limit. Also check the Frobenius condition.
  const inverseNorm2=r.reduce((s,_,i)=>s+variance(r.map((_,j)=>Number(i===j))),0);
  if (!(inverseNorm2*norms2.reduce((s,v)=>s+v,0)<1/Number.EPSILON)) return null;
  return variance;
}

export function fitSigmoid(x,y,means,warnings,critical95) {
  const n=x.length, df=n-4, levels=means.length;
  const result={method:'sigmoid',n,levels,df,critical:df>0?critical95(df):null,
    slope:null,intercept:null,params:null,r2:null,logEC50:null,logLower:null,
    logUpper:null,ec50:null,lower:null,upper:null,warnings};
  function stop(message) { warnings.push(message); return result; }
  if (levels<5) return stop('S 型四参数拟合至少需要 5 种不同的正浓度');
  if (new Set(x).size!==levels) return stop('浓度取对数后无法区分，请核对数值精度');
  const xmin=Math.min(...x), xmax=Math.max(...x), span=xmax-xmin;
  const z=x.map(v=>(v-xmin)/span);
  const mean=y[0]+y.reduce((s,v)=>s+(v-y[0]),0)/n;
  const total=y.reduce((s,v)=>s+(v-mean)**2,0);
  if (!(total>0 && Number.isFinite(total))) return stop('读数无变异或超出数值范围，无法拟合 S 型曲线');
  if (!(z.reduce((s,v,i)=>s+v*(y[i]-mean),0)>0)) return stop('未观察到总体上升趋势，无法报告上升 S 型拟合');
  const q=solve(z,y,mean);
  const variance=q && covariance(z,q);
  if (!variance) return stop('四参数未收敛或不可辨识，不能可靠估计 S 型曲线');
  const {bottom,top,k,mid,error}=q;
  result.params={bottom:100*bottom,top:100*top,logMid:xmin+span*mid,hill:k/Math.LN10/span};
  result.r2=1-error/total;
  if (top>1+1e-8) warnings.push('拟合上平台超过 100%，请复核平台覆盖和模型适用性');
  if (Math.min(...means)>.5 || Math.max(...means)<.5)
    return stop('各浓度的重复均值未覆盖 50% 抑制率，不外推 S 型 EC50');
  if (!(bottom<.5 && top>.5)) return stop('拟合平台未跨越 50% 抑制率，没有有限的 EC50');
  // Invert the curve at 0.50, not at the midpoint of the two fitted plateaus.
  const offset=Math.log((.5-bottom)/(top-.5))/k;
  const point=xmin+span*(mid+offset);
  if (!(point>=xmin-1e-10*span && point<=xmax+1e-10*span))
    return stop('拟合的 50% 交点在实测范围外，不外推 S 型 EC50');
  const ec50=10**point;
  if (!(ec50>0 && Number.isFinite(ec50))) return stop('EC50 超出浓度数值范围');
  result.logEC50=point;
  result.ec50=ec50;
  // Approximate two-sided Wald interval for log10(EC50), propagating all
  // four parameters, including their covariance and fitted plateau uncertainty.
  const g=[-1/(.5-bottom)/k,-1/(top-.5)/k,1,-offset];
  const margin=v=>result.critical*Math.sqrt(variance(v)*error/df);
  if (bottom+margin([1,0,0,0])>=.5 || top-margin([0,1,0,0])<=.5)
    warnings.push('拟合平台的近似 95% 区间触及 50%，EC50 与区间需复核');
  const width=span*margin(g);
  const lower=10**(point-width), upper=10**(point+width);
  if (!(lower>0 && Number.isFinite(upper))) return stop('S 型 95% 置信限超出数值范围，仅保留点估计');
  result.logLower=point-width;
  result.logUpper=point+width;
  result.lower=lower;
  result.upper=upper;
  if (result.logLower<xmin || result.logUpper>xmax) warnings.push('S 型 95% 置信限超出实测浓度范围，需复核');
  return result;
}
