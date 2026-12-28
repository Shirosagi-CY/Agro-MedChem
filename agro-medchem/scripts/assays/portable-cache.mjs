// ExcelJS writes formulas but has no evaluation engine. Populate only caches of
// generated templates from the validated, unrounded data used by the analysis.
// On opening in Excel, formulas recalculate; a 4PL fit remains a checked snapshot.
import {linearAudit,r2Warning} from './ec50-fit.mjs';
const numeric=Number.isFinite;
const sum=xs=>xs.reduce((n,y)=>n+y,0);
const formats=new Map();
function fixed(number,digits){
  if(!formats.has(digits))formats.set(digits,new Intl.NumberFormat('en-US',{
    useGrouping:false,minimumFractionDigits:digits,maximumFractionDigits:digits
  }));
  return formats.get(digits).format(number);
}
const rounded=(x,n)=>numeric(x)?Number(fixed(x,n)):'n.a.';
const rateText=(x,sd)=>fixed(x*100,2)+' ± '+fixed(sd*100,2);

export function cacheSimple([raw,out],{groups,keys}){
  groups.forEach(g=>{
    raw.cache('F'+g.k,g.mean,g.values.filter(numeric).length===1?'← 单次 CK':'← CK 平均值');
    g.rows.forEach(({rates},i)=>raw.cache('F'+(g.k+i+1),...rates.values,rateText(rates.mean,rates.sd)));
  });
  if(out)keys.forEach((key,j)=>out.cache('C'+(j+5),...groups.map(g=>{
    const row=g.map.get(key);
    return row?raw.getRange('I'+row).values[0][0]:'';
  })));
}

export function cacheDetailed([out,control,treated],{controls,results}){
  for(const x of controls)control.cache('N'+x.row,'有效',...x.values,x.n,x.mean,x.sd);
  for(const x of results){
    const {ck,row,dose,negative}=x;
    const warn=negative?(dose==null?'负值，缺浓度':'含负值'):(dose==null?'未填浓度':'');
    const text=rateText(x.rate,x.rateSD);
    treated.cache('L'+row,ck.row-7,ck.unit,ck.base,ck.mean,'有效',...x.values,...x.rates,
      x.n,x.mean,x.sd,x.rate,x.rateSD,text,warn);
    const id=treated.getRange('B'+row).values[0][0];
    out.cache('B'+row,x.compound,dose,x.doseUnit,ck.target,ck.type,
      ck.metric+'（'+(ck.unit==='计数比'?'%':ck.unit)+'）',id,ck.n,x.n,text,warn);
  }
}

function coefficient(n){
  const x=Math.abs(n);
  if(x===0)return '0';
  if(x>=10000||x<0.0001){
    const [a,b]=x.toExponential(3).split('e');
    return a+'E'+b[0]+b.slice(1).padStart(2,'0');
  }
  return fixed(x,Math.max(0,3-Math.floor(Math.log10(x))));
}
function equation(f){
  return 'Y = '+(f.slope<0?'-':'')+coefficient(f.slope)+'*X '+(f.intercept<0?'- ':'+ ')+coefficient(f.intercept);
}

function cacheLinear(a,g,capacity){
  const {u,v,fit:f}=g;
  if(!f){
    a.cache('C'+u,0,0);
    a.cache('H'+u,0,0,0);
    return;
  }
  const {xm,ym,sxx,sxy,syy,sse}=linearAudit(f);
  const first=u-capacity-1,xs=[],means=[];
  a.cache('B'+(first-2),g.fungus+'   '+g.compound);
  g.rows.forEach(([c,...rates],i)=>{
    if(!numeric(c))return;
    const x=Math.log10(c),y=[0,1,2].map(j=>numeric(rates[j])?10*rates[j]:null);
    const values=y.filter(numeric),count=values.length,total=sum(values);
    const squared=t=>sum(values.map(z=>(z-t)**2));
    a.cache('B'+(first+i),'有效',x,...y,count,total,x*count,count*(x-xm)**2,
      (x-xm)*(total-count*ym),squared(ym),squared(f.slope*x+f.intercept),total/count);
    xs.push(x);means.push(total/count);
  });
  a.cache('B'+u,'有效',f.n,f.levels,f.df,xm,ym,sxx,sxy,syy,f.slope,f.intercept,sse,f.r2??'n.a.');
  const h=f.critical**2*sse/f.df,A=f.slope**2-h/sxx;
  const bounded=numeric(f.logLower)&&numeric(f.logUpper);
  const memo=f.slope<=0?'斜率非正':!numeric(f.ec50)?'超出数值范围':
    A<=0?'区间无界':!numeric(f.lower)||!numeric(f.upper)?'区间超出范围':
    f.logEC50<Math.min(...xs)-1e-12||f.logEC50>Math.max(...xs)+1e-12?'EC50 外推':
    Math.min(...means)>5+1e-12||Math.max(...means)<5-1e-12?'均值未覆盖 50%':
    g.rows.some(row=>row.slice(1).some(x=>x<0))?'含负抑制率':'';
  a.cache('B'+v,f.critical,h,A,5-ym,bounded?(f.logUpper-f.logLower)/2:null,
    bounded?(f.logUpper+f.logLower)/2:null,f.logEC50,f.logLower,f.logUpper,f.ec50,f.lower,f.upper,memo);
  return memo;
}

export function cacheEC(tables,d,{OUT,RAW,IMP,AUD,S_METHOD,P_METHOD,diagnostics}){
  const out=tables[OUT],raw=tables[RAW],prism=tables[IMP],a=tables[AUD];
  const curved=d.method==='sigmoid';
  out.cache('D7','EC50 ('+d.unit+')');
  if(prism&&raw)prism.cache('C5',d.unit);
  [...d.groups,...d.imported].forEach((g,i)=>{
    const f=g.fit,r=8+i;
    let memo='';
    if(g.rows){
      if(!curved)memo=cacheLinear(a,g,d.capacity);
      else if(f){
        a.cache('B'+g.u,'有效');
        for(let j=0;j<d.capacity;j++)a.cache('F'+(g.u+4+j),'一致');
        memo=diagnostics(f);
      }
      if(!f)return;
      raw.cache('D'+(g.k+1),'有效');
    }else{
      prism.cache('I'+(r-d.groups.length),10**g.x,10**g.l,10**g.u,'有效');
      if(d.pending)memo='请核对单位';
    }
    const [estimate,lower,upper,r2]=f?[f.ec50,f.lower,f.upper,f.r2]:[10**g.x,10**g.l,10**g.u,g.r];
    const value=rounded(estimate,d.digits);
    const interval=numeric(lower)&&numeric(upper)?fixed(lower,d.digits)+' - '+fixed(upper,d.digits):'n.a.';
    const method=curved?(f?S_METHOD:P_METHOD):(f?equation(f):g.equation);
    const warning=[r2Warning(r2),memo,value===0?'增大小数位':''].filter(Boolean).join(' ');
    out.cache('B'+r,g.fungus,g.compound,value,method,interval,rounded(r2,4));
    out.cache('I'+r,warning,f?(curved?'S 型拟合':'逐点拟合'):'对数换算');
    if(f)[value,interval,rounded(r2,4),method,warning].forEach((x,j)=>raw.cache('H'+(g.k+1+j),x));
  });
}
