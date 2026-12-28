// Shared SVG and native Canvas drawing coordinates are points, 72 per inch.
import {student,adjust,stars} from './plot-stats.mjs';

export const palette=['#B33422','#E09C1B','#5B7314','#89A6BB','#D9700E','#EEBE04','#C3D6CE','#454B87'];
export const sequence=[7,0,2,1,3,4,5,6].map(i=>palette[i]);
export function asColor(s){
  const raw=String(s).trim();
  if(/^#?[0-9a-f]{6}$/i.test(raw))return '#'+raw.replace('#','').toUpperCase();
  const rgb=raw.replace(/^rgb\((.*)\)$/i,'$1').trim().split(/\s*[,，]\s*|\s+/);
  if(rgb.length===3&&rgb.every(k=>/^\d{1,3}$/.test(k)&&+k<=255))return '#'+rgb.map(k=>(+k).toString(16).padStart(2,'0')).join('').toUpperCase();
  throw Error('请使用六位 HEX 或三个 0–255 的 RGB 整数，例如 #B33422 或 179, 52, 34。');
}
// Default strokes and text are #000000, including caps, tick marks and axis titles.
export const W=210*72/25.4,ink='#000000',muted='#48616B',rule='#E0E7E9',azure='#217C83',
  orange='#DF8B00',blue='#4169A4',gray='#889AA4';
const esc=s=>String(s).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/"/g,'&quot;');
const short=x=>Number(x.toPrecision(5)).toString();
const nfmt=(x,digits=3)=>Math.abs(x)>=10000||Math.abs(x)>0&&Math.abs(x)<10**(-digits)?x.toExponential(digits-1):x.toFixed(digits);
// The report uses four significant figures for the regression coefficients.
function linearEquation(f){
  if(f.equation)return f.equation;
  const number=v=>{
    const a=Math.abs(v);
    if(!a)return '0';
    if(a<.0001||a>=10000)return a.toExponential(3).replace(/e([+-])(\d+)$/,(_,s,i)=>'E'+s+i.padStart(2,'0'));
    return a.toFixed(Math.max(0,3-Math.floor(Math.log10(a))));
  };
  return 'Y = '+(f.slope<0?'-':'')+number(f.slope)+'*X '+(f.intercept<0?'-':'+')+' '+number(f.intercept);
}
// Preserve which side of a decision boundary the unrounded statistic lies on.
function r2Label(x){
  if(!Number.isFinite(x))return 'n/a';
  const s=x.toFixed(4);
  return [0.8,0.9].some(c=>x<c&&Number(s)===c)?'< '+s:s;
}
function qualityLine(r2){
  if(!Number.isFinite(r2))return 'R² is unavailable. Review the measurements before reporting.';
  if(r2<.8)return 'R² < 0.80. Additional data or repeat measurements are strongly recommended.';
  if(r2<.9)return 'R² < 0.90. Interpret this estimate with caution.';
  return '';
}
const pct=x=>(Math.sign(x)*Math.round(Math.abs(x)+1e-10))+'%';
export const allowed=s=>typeof s==='string'&&s.trim()!==''&&/^[\x20-\x7E\u00A0-\u024F\u0370-\u03FF\u2010-\u2014\u2212\u2265]+$/u.test(s);
// Preserve the legacy alias and unit policy. Only validated display text may add CJK.
export const displayAllowed=s=>typeof s==='string'&&allowed(s.replace(/[\u3000-\u303F\u3400-\u9FFF\uFF01-\uFF60]/gu,'x'));
export const chineseText=s=>/[\u3000-\u303F\u3400-\u9FFF\uFF01-\uFF60]/u.test(s);
const cjkFamily='Arial, Microsoft YaHei, Noto Sans CJK SC, Source Han Sans SC, SimSun, sans-serif';
const latinFamily='Times New Roman, Liberation Serif, serif';
export function fungusFace(entry,mode,label){
  return entry&&(mode==='abbr'||mode==='latin')&&entry[mode]===label&&label?'latin':null;
}
// Switch only display fields. Source names and row indexes still drive all calculations.
export function switchFungusMode(g,o,mode){
  if(!['abbr','latin','zh'].includes(mode))throw Error('真菌图签应选缩写、拉丁全名或中文。');
  if(!g.naming)return;
  const {entries}=g.naming;
  o.fungusMode=mode;
  if(g.kind==='profile'){
    entries.forEach((a,i)=>{if(a)o.flabels[i]=a[mode]||a.fallback;});
  }else{
    const a=entries[0],old=o.fungusPrefix;
    const next=a[mode]||a.fallback;
    if(old&&(o.title===old||o.title.startsWith(old+' ')))o.title=next+o.title.slice(old.length);
    o.fungusPrefix=next;
    o.fungusFace=fungusFace(a,mode,next);
  }
}
const norm=a=>a.filter(Number.isFinite);
export function defaults(g) {
  return {direction:g.rows.length>12?'horizontal':'vertical',error:'sd',adjust:'none',
    ref:g.ck?'ck':'none',values:true,sign:true,ns:true,legend:true,
    colors:g.rows.map((r,i)=>g.kind==='fit'?sequence[i%8]:g.kind==='dose'?palette[2]:g.kind==='ec50'?palette[7]:palette[3]),
    show:g.rows.map(()=>true),labels:g.rows.map(v=>v.label),title:g.title};
}
// The comparison family is fixed before display filtering.
export function describe(g,opt){
  const comp=g.kind==='inhibition'||g.kind==='dose';
  const ref=comp?opt.ref:'none';
  const base=ref==='ck'?g.ck:ref==='none'?null:g.rows[Number(ref)]?.values;
  if(ref!=='none'&&!base)throw Error('找不到比较基准。');
  const results=g.rows.map((a,i)=>{
    const v=norm(a.values||[]),target=String(i)===String(ref),label=opt.labels[i];
    const stat=base&&!target?student(v,norm(base)):{t:null,p:null,df:null,reason:''};
    const test=g.kind==='ec50'?'CI':opt.error;
    const err=a.sd==null?null:a.sd/(test==='sem'?Math.sqrt(v.length):1);
    const lower=comp?a.mean-err:a.lower,upper=comp?a.mean+err:a.upper;
    return {...a,...stat,index:i,n:v.length,label,target,lower,upper};
  });
  const used=adjust(results.map(z=>z.p),opt.adjust);
  return results.map((a,i)=>{
    const code=stars(used[i]);
    return {...a,used:used[i],code,mark:!opt.sign?'':code==='ns'&&!opt.ns?'':code,
      value:g.kind==='ec50'?nfmt(a.mean,g.digits):pct(Math.max(0,a.mean))};
  });
}

export function makeScene(height,measure){
  const draw=[];
  const line=(x,y,x1,y1,c=ink,dash=false)=>draw.push({kind:'line',x,y,x1,y1,c,dash});
  const rect=(x,y,w,h,c,row)=>draw.push({kind:'rect',x,y,w,h,c,row});
  const dot=(x,y,r,c)=>draw.push({kind:'dot',x,y,r,c});
  const text=(s,x,y,size=10,anchor='start',bold=false,c=ink,angle=0,row,face=null)=>{
    if(!s)return;
    if(!displayAllowed(s))throw Error('图签含不支持的字符，请使用中文、拉丁字母、数字或常用符号。');
    draw.push({kind:'text',s:String(s),x,y,size,anchor,bold,c,angle,row,face});
  };
  return {width:W,height,draw,text,rect,line,dot,measure};
}
export function ticks(lo,hi,max=6){
  const raw=(hi-lo)/max,ten=10**Math.floor(Math.log10(raw));
  const step=ten*([1,2,2.5,5,10].find(n=>n>=raw/ten-1e-10)||10);
  if(!Number.isFinite(step)||step<=0)throw Error('坐标范围过小，请核对原始数值。');
  const ticks=[],first=Math.ceil(lo/step-1e-10),last=Math.floor(hi/step+1e-10);
  if(!Number.isSafeInteger(first)||last-first>100)throw Error('刻度精度不足，请核对原始数值。');
  for(let i=first;i<=last;i++)ticks.push(+((i*step).toPrecision(9)));
  return ticks;
}
export function formatTick(x){return Math.abs(x)<1e-12?'0':short(x);}
// Explicit positions keep SVG and Canvas identical, including non-unit vertical scales.
export function minorTicks(sc,majors,position,origin,horizontal=false,length=4){
  for(let i=1;i<majors.length;i++){
    const mid=(position(majors[i-1])+position(majors[i]))/2;
    if(horizontal)sc.line(mid,origin,mid,origin+length/2);
    else sc.line(origin-length/2,mid,origin,mid);
  }
}
function wrap(s,width,measure,size=9){
  const lines=[];
  let row='';
  for(const word of s.split(' ')){
    const trial=row?row+' '+word:word;
    if(measure(trial,size,false)>width&&row){lines.push(row);row=word;}
    else row=trial;
  }
  if(row)lines.push(row);
  return lines;
}
export function notes(sc,lines,x,y){
  sc.line(x,y,W-17,y,rule);
  lines.forEach((q,i)=>sc.text(q,x,y+13+12*i,9,'start',false,muted));
}
export function header(sc,opt,left){
  if(!opt.title)return;
  const tag=opt.fungusPrefix;
  const named=tag&&(opt.title===tag||opt.title.startsWith(tag+' '));
  const a=named?tag:opt.title,b=named?opt.title.slice(a.length).trimStart():'';
  const f=named?opt.fungusFace:null;
  for(const size of [15,14,13,12,11,10]){
    const width=sc.measure(a,size,!f,f),gap=b?size*.42:0;
    if(width+gap+(b?sc.measure(b,size,true):0)>W-left-19)continue;
    sc.text(a,left,19,size,'start',!f,ink,0,undefined,f);
    if(b){
      sc.text(b,left+width+gap,19,size,'start',true);
      sc.draw.at(-1).titleSuffix=true;
    }
    return;
  }
  throw Error('图题过长，请改用缩写或缩短图题。');
}
function foot(g,opt,all,rows){
  const useTests=opt.sign&&opt.ref!=='none';
  const ref=opt.ref==='ck'?'CK':opt.ref==='none'?'':all[Number(opt.ref)]?.label;
  const list=[];
  if(g.kind==='ec50'){
    list.push('Error bars show 95% confidence intervals.'+(rows.some(a=>a.lower==null||a.upper==null)?' Missing intervals were not estimable.':''));
    if(g.pending)list.push('The concentration unit requires confirmation.');
    const severe=rows.filter(a=>Number.isFinite(a.r2)&&a.r2<.8);
    const moderate=rows.filter(a=>a.r2>=.8&&a.r2<.9);
    for(const subset of [severe,moderate])if(subset.length){
      const which=subset.length>6?subset.length+' estimates':subset.map(a=>a.label).join(', ');
      list.push(which+'   '+qualityLine(subset[0].r2));
    }
    if(!severe.length&&!moderate.length&&!g.pending&&rows.some(a=>a.warning))list.push('Check flagged estimates in the results before reporting.');
  } else {
    if(rows.some(a=>a.rawMean<0))list.push('Negative means are shown at 0%. Statistics use the original data.');
    const ns=rows.map(a=>a.n),a=Math.min(...ns),b=Math.max(...ns);
    const n=a===b?a:a+'-'+b;
    const sample='Mean ± '+opt.error.toUpperCase()+' (n = '+n+')';
    const info=useTests?"Two-sided Student's t-test vs "+ref+(opt.ref==='ck'?' (n = '+norm(g.ck).length+')':'')+'.':'';
    list.push(sample+'. '+info);
    if(useTests&&rows.some(a=>a.used!=null)){
      const cuts=['* P < 0.05','** P < 0.01','*** P < 0.001','**** P < 0.0001'];
      if(opt.ns)cuts.push('ns P ≥ 0.05');
      list.push((opt.adjust==='holm'?'Holm-adjusted. ':'Unadjusted. ')+cuts.join('    '));
    }
    if(useTests&&rows.some(a=>a.reason))list.push('No test symbol where replication or pooled variance was insufficient.');
  }
  return list;
}
function bars(g,opt,measure){
  const all=describe(g,opt),rows=all.filter(a=>opt.show[a.index]).map(a=>g.kind==='ec50'?a:
    {...a,rawMean:a.mean,mean:Math.max(0,a.mean),lower:Math.max(0,a.lower),upper:Math.max(0,a.upper)});
  const count=rows.length;
  if(!count)throw Error('请至少勾选一项。');
  if(rows.some(a=>!displayAllowed(a.label)))throw Error('请为所选项目填写有效图签。');
  if(new Set(rows.map(a=>a.label)).size!==count)throw Error('所选项目的图签不能重复。');
  if(opt.sign&&opt.ref!=='ck'&&opt.ref!=='none'&&!displayAllowed(opt.labels[Number(opt.ref)]))throw Error('请设置比较基准的图签。');
  const horizontal=opt.direction==='horizontal',ec=g.kind==='ec50';
  const units=ec?'EC50 ('+g.unit+')':'Inhibition (%)';
  const maximum=Math.max(ec?0:100,...rows.map(a=>a.upper??a.mean));
  if(!ec&&maximum>2000)throw Error('误差范围过大，请复核 CK 和读数。');
  const minimum=Math.min(0,...rows.map(a=>a.lower??a.mean));
  const span=maximum-minimum;
  if(!(span>0&&Number.isFinite(span)))throw Error('当前数据超出可绘制范围。');
  const marks=ec?ticks(minimum,maximum):Array.from({length:1+Math.floor(maximum/20)},(_,i)=>20*i);
  const maxLabel=Math.max(...rows.map(a=>measure(a.label,10,true)));
  const valueWidth=Math.max(...rows.map(a=>(opt.values?measure(a.value,10.5,true)+5:0)+(a.mark?measure(a.mark,10.5,true)+5:0)));
  const maxTick=Math.max(...marks.map(x=>measure(formatTick(x),10,false)));
  const hasNeg=minimum<0,negMean=rows.some(a=>a.mean<0);
  const left=horizontal?Math.max(57,maxLabel+18):Math.max(53,maxTick+33);
  const right=horizontal?W-18-Math.max(maxTick/2,valueWidth+7):W-17;
  const top=opt.title?42:16;
  const start=horizontal?left+(negMean?valueWidth+8:0):left;
  const block=horizontal?Math.max(182,Math.min(32,288/count)*count,20*count):225;
  const step=(horizontal?block:right-left)/count;
  const rotate=!horizontal&&maxLabel+6>step;
  if(horizontal&&(right-start<235||count>80))throw Error('请缩短图签或分图展示，每幅横图最多 80 项。');
  const need=rows.reduce((n,a)=>Math.max(n,opt.values?measure(a.value,10.5,true):0,a.mark?measure(a.mark,10.5,true):0),16);
  if(!horizontal&&(step<need+3||maxLabel>152))throw Error('图签或数值过密，请换用横图、缩短名称或减少展示项。');
  const thick=Math.min(37,step*0.62),cap=Math.min(5,thick*0.31);
  const starHeight=rows.some(a=>a.mark)?14:0;
  const extra=(opt.values?14:0)+starHeight+8;
  const plotTop=horizontal?top:top+extra;
  const bottom=plotTop+block,base=bottom+(negMean&&!horizontal?extra:0);
  const end=horizontal?bottom+43:base+(rotate?maxLabel+14:28);
  const noteX=17,legend=opt.legend?foot(g,opt,all,rows).flatMap(s=>wrap(s,W-35,measure)):[];
  const sc=makeScene(Math.ceil(end+(legend.length?12*legend.length+15:5)),measure);
  const {text,line,rect}=sc;
  const value=x=>horizontal?start+(x-minimum)/span*(right-start):bottom-(x-minimum)/span*block;
  const zero=value(0);
  header(sc,opt,left);
  minorTicks(sc,marks,value,horizontal?bottom:left,horizontal);
  for(const t of marks){
    const at=value(t);
    if(horizontal){
      line(at,bottom,at,bottom+4);text(formatTick(t),at,bottom+14,10,'middle');
    }else{
      line(left-4,at,left,at);text(formatTick(t),left-8,at,10,'end');
    }
  }
  if(horizontal){
    line(start,top,start,bottom);line(start,bottom,right,bottom);
    text(units,(start+right)/2,bottom+32,11,'middle',true);
  }else{
    line(left,plotTop-3,left,bottom);
    if(hasNeg)line(left,bottom,right,bottom);
    text(units,15,(plotTop+bottom)/2,11,'middle',true,ink,-90);
  }
  rows.forEach((a,i)=>{
    const mid=(horizontal?top:left)+(i+0.5)*step;
    const m=value(a.mean),low=value(a.lower??a.mean),hi=value(a.upper??a.mean);
    const dir=a.mean<0?-1:1;
    const color=asColor(opt.colors[a.index]);
    const [min,len]=[Math.min(m,zero),Math.abs(m-zero)];
    if(horizontal){
      if(len>0)rect(min,mid-thick/2,len,thick,color,a.index);
      text(a.label,left-9,mid,10,'end',true,ink,0,a.index);
    }else{
      if(len>0)rect(mid-thick/2,min,thick,len,color,a.index);
      text(a.label,mid,base+(rotate?8:14),10,rotate?'end':'middle',true,ink,rotate?-90:0,a.index);
    }
    if(a.lower!=null&&a.upper!=null){
      if(horizontal){
        line(low,mid,hi,mid);
        for(const x of new Set([low,hi]))line(x,mid-cap,x,mid+cap);
      }else{
        line(mid,low,mid,hi);
        for(const y of new Set([low,hi]))line(mid-cap,y,mid+cap,y);
      }
    }
    const outside=dir>0?hi:low;
    function annotate(s,x,y,anchor){
      const w=measure(s,10.5,true);
      rect(x-(anchor==='middle'?w/2:anchor==='end'?w:0)-1,y-5.5,w+2,11,'#ffffff');
      text(s,x,y,10.5,anchor,true);
    }
    if(horizontal){
      const anchor=dir>0?'start':'end';
      let x=outside+dir*6;
      if(opt.values){annotate(a.value,x,mid,anchor);x+=dir*(measure(a.value,10.5,true)+5);}
      if(a.mark)annotate(a.mark,x,mid+(a.mark==='ns'?0:1.8),anchor);
    }else{
      let y=outside-dir*10;
      if(opt.values){annotate(a.value,mid,y,'middle');y-=dir*13;}
      if(a.mark)annotate(a.mark,mid,y+(a.mark==='ns'?0:2),'middle');
    }
  });
  if(horizontal)line(zero,top,zero,bottom);else line(left,zero,right,zero);
  if(legend.length)notes(sc,legend,noteX,end);
  return sc;
}

function curve(g,opt,measure){
  const fit=g.fit, data=g.rows.flatMap(row=>row.values.map(y=>[Math.log10(row.dose),Math.max(0,y*100)]));
  const xs=data.map(a=>a[0]),ys=data.map(a=>a[1]);
  const xmin=Math.min(...xs),xmax=Math.max(...xs);
  // A rejected one-concentration 4PL series still has observed points to display.
  const span=xmax-xmin,collapsed=span<1e-11*Math.max(1,Math.abs(xmin),Math.abs(xmax));
  const sigmoid=fit.method==='sigmoid',pts=g.curvePoints||[];
  const f=x=>10*(fit.slope*x+fit.intercept);
  const ymin=0,ymax=Math.max(100,...ys,...(sigmoid?pts.map(p=>p[1]):[f(xmin),f(xmax)]));
  if(ymax>2000||!Number.isFinite(ymax))throw Error('回归纵轴跨度异常，请复核抑制率输入。');
  const l=57,r=W-22,t=opt.title?49:22,b=t+216;
  const X=x=>collapsed?(l+r)/2:l+6+(r-l-12)*(x-xmin)/span;
  const Y=y=>b-(b-t-5)*(y-ymin)/(ymax-ymin);
  const model=sigmoid?(pts.length>1?'Four-parameter logistic fit.':'Observations only. No reliable curve.'):
    linearEquation(fit)+'.  X = log10(C / '+g.unit+').  Y = 10 × inhibition fraction.';
  const quality=r2Label(fit.r2);
  const num=x=>nfmt(x,g.digits);
  const interval=fit.lower==null||fit.upper==null?'No bounded 95% CI.':'95% CI = '+num(fit.lower)+' - '+num(fit.upper)+' '+g.unit+'.';
  const est=fit.ec50==null?'EC50 not estimable.':`EC50 = ${num(fit.ec50)} ${g.unit}.  ${interval}${fit.logEC50<xmin||fit.logEC50>xmax?' Extrapolated.':''}`;
  const summary=opt.legend?wrap(est+'   R² '+(quality.startsWith('<')?'':'= ')+quality+'   ·   n = '+fit.n,W-35,(s,size)=>measure(s,size,true),11):[];
  const note=[model];
  if(qualityLine(fit.r2))note.push(qualityLine(fit.r2));
  if(g.rows.some(row=>row.values.some(y=>y<0)))note.push('Negative observations are displayed at 0%. The fit uses original data.');
  const legend=opt.legend?note.flatMap(x=>wrap(x,W-34,measure)):[];
  const sc=makeScene(b+51+(legend.length?16*summary.length+12*legend.length+14:0),measure);
  const {line,text,dot}=sc;
  header(sc,opt,l);
  const marks=Array.from({length:1+Math.floor(ymax/20)},(_,i)=>i*20);
  minorTicks(sc,marks,Y,l);
  for(const v of marks){
    line(l-4,Y(v),l,Y(v));
    text(formatTick(v),l-8,Y(v),10,'end');
  }
  for(const v of collapsed?[xmin]:ticks(xmin,xmax,6)){
    line(X(v),b,X(v),b+4);text(formatTick(v),X(v),b+14,10,'middle');
  }
  line(l,t,l,b);line(l,b,r,b);
  text('Inhibition (%)',15,(t+b)/2,11,'middle',true,ink,-90);
  text('log10(Concentration / '+g.unit+')',(l+r)/2,b+34,11,'middle',true);
  if(sigmoid){
    if(pts.length>1)sc.draw.push({kind:'path',points:pts.map(([x,y])=>[X(x),Y(y)]),c:asColor(opt.colors[0])});
  }else if(Math.max(f(xmin),f(xmax))>0){
    const a=f(xmin)<0?-fit.intercept/fit.slope:xmin,bx=f(xmax)<0?-fit.intercept/fit.slope:xmax;
    line(X(a),Y(f(a)),X(bx),Y(f(bx)),asColor(opt.colors[0]));
  }
  for(const [x,y] of data)dot(X(x),Y(y),3.3,asColor(opt.colors[1]||palette[0]));
  if(fit.ec50!=null&&fit.logEC50>=xmin&&fit.logEC50<=xmax&&(!sigmoid||pts.length>1))
    dot(X(fit.logEC50),Y(50),3.7,orange);
  if(legend.length){
    line(17,b+46,W-17,b+46,rule);
    summary.forEach((s,i)=>text(s,17,b+62+16*i,11,'start',true));
    legend.forEach((s,i)=>text(s,17,b+62+16*summary.length+12*i,9,'start',false,muted));
  }
  return sc;
}
export function scene(g,opt,measure){
  return g.kind==='fit'?curve(g,opt,measure):bars(g,opt,measure);
}
export function svg(sc,interactive=false){
  const xml=[`<svg xmlns="http://www.w3.org/2000/svg" width="210mm" height="${(sc.height*25.4/72).toFixed(5)}mm" viewBox="0 0 ${W} ${sc.height}" font-family="Arial" stroke-width="1">`,
    `<rect x="0" y="0" width="${W}" height="${sc.height}" fill="#ffffff"/>`];
  for(const p of sc.draw){
    const {kind,x,y,c}=p;
    const row=interactive&&Number.isInteger(p.row)?' data-row="'+p.row+'"':'';
    if(kind==='text'){
      const family=textFamily(p.s,p.face);
      const style=(p.face==='latin'?' font-style="italic"':'')+(interactive&&p.titleSuffix?' data-title-suffix="true"':'');
      xml.push(`<text${row} x="${x}" y="${y}" font-family="${family}"${style} font-size="${p.size}" font-weight="${p.bold?'bold':'normal'}" text-anchor="${p.anchor}" dy="0.34em" fill="${c}"${p.angle?' transform="rotate('+p.angle+' '+x+' '+y+')"':''}>${esc(p.s)}</text>`);
    }
    if(kind==='line')xml.push(`<line x1="${x}" y1="${y}" x2="${p.x1}" y2="${p.y1}" stroke="${c}" stroke-width="1"${p.dash?' stroke-dasharray="4 3"':''}/>`);
    if(kind==='path'){
      const pts=p.points.map(q=>q.map(v=>+v.toFixed(4)).join(',')).join(' ');
      xml.push('<'+(p.closed?'polygon':'polyline')+' points="'+pts+'" fill="'+(p.fill?c:'none')+'" fill-opacity="0.075" stroke="'+c+'" stroke-width="1" stroke-opacity="'+(p.alpha??1)+'" stroke-linejoin="round" stroke-linecap="round"/>');
    }
    if(kind==='rect')xml.push(`<rect${row} x="${x}" y="${y}" width="${p.w}" height="${p.h}" fill="${c}"/>`);
    if(kind==='dot')xml.push(`<circle cx="${x}" cy="${y}" r="${p.r}" fill="${c}" stroke="white" stroke-width="1"/>`);
  }
  return xml.join('\n')+'\n</svg>';
}
const textFamily=(s,face)=>face==='latin'?latinFamily:chineseText(s)?cjkFamily:'Arial';
const cssFont=(size,bold,s,face)=>(face==='latin'?'italic ':'')+(bold?'bold ':'')+size+'px '+
  textFamily(s,face).split(', ').map(t=>t.includes(' ')?'"'+t+'"':t).join(', ');
export function measurer(ctx){
  return (v,size,bold=false,face=null)=>{ctx.font=cssFont(size,bold,v,face);return ctx.measureText(v).width;};
}
export function paint(sc,create,dpi=600){
  const w=Math.round(210*dpi/25.4),h=Math.ceil(sc.height*w/W);
  if(w*h>94000000||h>16000)throw Error('PNG 高度超出安全渲染范围，请减少项目或使用 300 dpi。');
  const canvas=create(w,h),ctx=canvas.getContext('2d');
  ctx.fillStyle='#ffffff';ctx.fillRect(0,0,w,h);ctx.scale(w/W,w/W);
  ctx.lineWidth=1;
  for(const p of sc.draw){
    ctx.fillStyle=p.c;ctx.strokeStyle=p.c;
    if(p.kind==='path'){
      ctx.save();ctx.setLineDash([]);ctx.lineJoin='round';ctx.lineCap='round';ctx.beginPath();
      p.points.forEach(([px,py],i)=>i?ctx.lineTo(px,py):ctx.moveTo(px,py));
      if(p.closed)ctx.closePath();
      if(p.fill){ctx.globalAlpha=.075;ctx.fill();ctx.globalAlpha=1;}
      ctx.globalAlpha=p.alpha??1;ctx.stroke();ctx.restore();
    }
    if(p.kind==='rect')ctx.fillRect(p.x,p.y,p.w,p.h);
    if(p.kind==='line'){
      ctx.setLineDash(p.dash?[4,3]:[]);ctx.beginPath();ctx.moveTo(p.x,p.y);ctx.lineTo(p.x1,p.y1);ctx.stroke();
    }
    if(p.kind==='dot'){
      ctx.setLineDash([]);ctx.beginPath();ctx.arc(p.x,p.y,p.r,0,Math.PI*2);ctx.fill();ctx.strokeStyle='#ffffff';ctx.stroke();
    }
    if(p.kind==='text'){
      ctx.save();ctx.translate(p.x,p.y);ctx.rotate(p.angle*Math.PI/180);
      ctx.font=cssFont(p.size,p.bold,p.s,p.face);ctx.textAlign=p.anchor==='middle'?'center':p.anchor;
      ctx.textBaseline='alphabetic';ctx.fillText(p.s,0,p.size*0.34);ctx.restore();
    }
  }
  return canvas;
}
// Canvas encoders may default to 96 dpi. Set pixels/metre without resampling.
export function pngDpi(bytes,dpi){
  const view=new DataView(bytes.buffer,bytes.byteOffset,bytes.byteLength);
  const phys=new Uint8Array(21),meta=new DataView(phys.buffer);
  meta.setUint32(0,9);meta.setUint32(4,0x70485973);
  for(const i of [8,12])meta.setUint32(i,Math.round(dpi/0.0254));
  phys[16]=1;let crc=0xffffffff;
  for(const v of phys.slice(4,17)){
    crc^=v;
    for(let j=0;j<8;j++)crc=(crc>>>1)^((crc&1)?0xedb88320:0);
  }
  meta.setUint32(17,~crc);
  const output=new Uint8Array(bytes.length+21);
  output.set(bytes.subarray(0,33));output.set(phys,33);
  let off=54;
  for(let i=33;i<bytes.length;){
    const end=i+view.getUint32(i)+12;
    if(view.getUint32(i+4)!==0x70485973){output.set(bytes.subarray(i,end),off);off+=end-i;}
    i=end;
  }
  return output.subarray(0,off);
}
export function auditText(g,opt){
  const data=describe(g,opt);
  const base=opt.ref==='ck'?'CK':opt.ref==='none'?'':data[Number(opt.ref)].name;
  const out=[['group','kind','original','label','shown','unit','mean','error_type','low','high','n','reference','reference_n','t','df','p','adjustment','p_used','symbol','note','plotted_mean','color']];
  if(g.kind==='ec50')out[0].push('method','R²');
  for(const a of data){
    const testing=opt.ref!=='none'&&!a.target;
    const type=g.kind==='ec50'?'95% CI':opt.error.toUpperCase();
    const cn=opt.ref==='ck'?norm(g.ck).length:data[Number(opt.ref)]?.n;
    out.push([g.name,g.kind,a.name,a.label,opt.show[a.index]?1:0,g.kind==='ec50'?g.unit:'%',a.mean,type,a.lower,a.upper,a.n||'',base,cn,a.t,a.df,a.p,testing?opt.adjust:'',a.used,a.mark,a.reason||a.warning,g.kind==='ec50'?a.mean:Math.max(0,a.mean),opt.colors[a.index]]);
    if(g.kind==='ec50')out.at(-1).push(a.method,a.r2);
  }
  const field=x=>typeof x==='string'?x.replace(/[\r\n\t]/g,' ').replace(/^[=+\-@]/,"'$&"):x??'';
  return '\uFEFF'+out.map(row=>row.map(field).join('\t')).join('\r\n')+'\r\n';
}
