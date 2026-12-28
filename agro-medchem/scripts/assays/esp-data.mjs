// Multiwfn/P1.5.2 surface areas. Integrate using the area weights of each interval.
import fs from 'node:fs/promises';
import path from 'node:path';

const factors=new Map([['kcal/mol',1],['eV',627.5094740631/27.211386245988],['a.u.',627.5094740631]]);
const requireData=(ok,msg)=>{if(!ok)throw Error(msg);};
const sum=a=>a.reduce((x,y)=>x+y,0);
function number(s){
  const x=Number(s);
  requireData(typeof s==='string'&&/^[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i.test(s)&&Number.isFinite(x),'ESP 表中存在缺失或非法数值。');
  return x;
}
async function optional(file){
  try{return await fs.readFile(file,'utf8');}
  catch(e){if(e.code!=='ENOENT')throw e;return null;}
}
async function selectFile(input){
  if(!(await fs.stat(input)).isDirectory()){
    if(path.basename(input)==='esp.json')return path.join(path.dirname(input),'histogram.csv');
    return input;
  }
  for(const item of ['histogram.csv','multiwfn.log','area/multiwfn.log']){
    const file=path.join(input,item);
    try{if((await fs.stat(file)).isFile())return file;}
    catch(e){if(e.code!=='ENOENT')throw e;}
  }
  throw Error('请提供 ESP 面积目录、histogram.csv 或附有 menu.txt 的 Multiwfn 面积日志。');
}

function fromTable(text,meta){
  const [head,...data]=text.trim().split(/\r?\n/).filter(s=>s.trim());
  const cols=s=>s.split(/[,\t]/).map(x=>x.trim().replace(/^"([^"]*)"$/,'$1'));
  const keys=cols(head||'');
  const weighted=keys.includes('esp');
  const required=weighted?['esp','unit','area_A2']:['lower','upper','unit','area_A2'];
  requireData(data.length&&required.every(k=>keys.includes(k))&&new Set(keys).size===keys.length,
    '请使用 P1.5.2 面积分箱表或含 esp、unit、area_A2 的加权数据，不能按顶点个数计算面积。');
  requireData(weighted||keys.includes('area_percent')||meta?.area_A2!=null,'分箱表需带 area_percent 或对应 esp.json 才能核对总面积。');
  requireData(!weighted||!keys.some(k=>['lower','upper'].includes(k)),'加权点和区间不能混用。');
  let unit;
  const rows=data.map(line=>{
    const values=cols(line);
    requireData(values.length===keys.length,'ESP 表列数不符。');
    const get=k=>values[keys.indexOf(k)],num=k=>number(get(k));
    unit??=get('unit');
    const factor=factors.get(unit);
    requireData(factor&&get('unit')===unit,'需统一使用 kcal/mol、eV 或 a.u.。');
    const lo=num(weighted?'esp':'lower')*factor;
    const hi=weighted?lo:num('upper')*factor;
    if(!weighted&&keys.includes('center'))requireData(Math.abs((hi+lo)/2-num('center')*factor)<0.0002,'ESP 分箱中心与边界不符。');
    return {lo,hi,area:num('area_A2'),pct:keys.includes('area_percent')?num('area_percent'):null};
  });
  if(meta){
    requireData(!weighted&&meta.unit===unit&&meta.bins===rows.length&&meta.quantity==='surface electrostatic potential',
      'esp.json 与分箱表的单位、区间数或物理量不符。');
    const [lo,hi]=meta.limits||[];
    requireData(Math.abs(lo*factors.get(unit)-rows[0].lo)<1e-7&&Math.abs(hi*factors.get(unit)-rows.at(-1).hi)<1e-7,
      'esp.json 与分箱表的范围不符。');
  }
  return {rows,weighted,unit,total:meta?.area_A2,iso:meta?.density_iso_au};
}

function fromLog(text,menu){
  // The log prints a choice of units, not the user's response. Read the archived stdin.
  const m=menu?.replace(/\r/g,'').match(/^\s*9\nall\n([^,\n]+),([^\n]+)\n(\d+)\n3\s*$/m);
  requireData(m,'需提供同目录下的 menu.txt，确认选择全部表面和单位 3（kcal/mol）。');
  const blocks=text.split(/Begin\s+End\s+Center\s+Area\s+%/);
  const info=blocks[0];
  const surface=info.match(/Overall surface area:.*?\(\s*([\d.]+)\s+Angstrom/);
  const iso=Array.from(info.matchAll(/Electron density, iso:\s+([\d.]+)/g)).at(-1);
  requireData(blocks.length===2&&surface&&/Electrostatic potential \(ESP\)/i.test(info)&&/Area unit is in Angstrom\^2/.test(info),
    '需要一张完整的 Multiwfn ESP 表面积分布表。');
  const area=number(surface[1]);
  const rows=[];
  let complete=false;
  for(const line of blocks[1].trim().split(/\r?\n/)){
    const fields=line.trim().split(/\s+/);
    if(fields[0]==='Sum:'){
      complete=Math.abs(number(fields[1])-area)<=.001&&Math.abs(number(fields[2])-100)<.002;
      break;
    }
    requireData(fields.length===5,'Multiwfn 面积日志格式异常。');
    const [lo,hi,center,weight,pct]=fields.map(number);
    requireData(Math.abs((hi+lo)/2-center)<.0002,'面积日志的区间中心异常。');
    rows.push({lo,hi,area:weight,pct});
  }
  const lo=number(m[1].trim()),hi=number(m[2].trim()),n=number(m[3]);
  const edge=i=>lo+(hi-lo)*i/n;
  requireData(complete&&rows.length===n&&n>0&&rows.every((r,i)=>Math.abs(edge(i)-r.lo)<.0002&&Math.abs(edge(i+1)-r.hi)<.0002),
    '面积日志与 menu.txt 范围、分箱数或表面总面积不符。');
  // Recover the input edges instead of propagating the log's four-decimal rounding.
  rows.forEach((r,i)=>{r.lo=edge(i);r.hi=edge(i+1);});
  return {rows,weighted:false,unit:'kcal/mol',total:area,iso:iso?number(iso[1]):null};
}

async function readProfile(input){
  const file=await selectFile(input.path),dir=path.dirname(file);
  const text=await fs.readFile(file,'utf8');
  const p=/\.log$/i.test(file)
    ?fromLog(text,await optional(path.join(dir,'menu.txt')))
    :fromTable(text,path.basename(file).toLowerCase()==='histogram.csv'?JSON.parse(await optional(path.join(dir,'esp.json'))):null);
  const {rows,total,weighted}=p;
  const area=sum(rows.map(a=>a.area));
  // Multiwfn rounds both areas and percentages independently to four decimals.
  const tol=rows.length*.00006+.0002;
  requireData(Number.isFinite(area)&&area>0&&(total==null||Number.isFinite(total)&&total>0&&Math.abs(total-area)<=tol),'ESP 总面积异常或不完整。');
  if(rows[0].pct!=null)requireData(Math.abs(sum(rows.map(r=>r.pct))-100)<=tol,'ESP 面积百分数合计不为 100%。');
  let lo=Infinity,hi=-Infinity;
  for(const [i,r] of rows.entries()){
    requireData(r.area>=0&&Number.isFinite(r.lo)&&Number.isFinite(r.hi),'ESP 面积不能为负，电势必须为有限数值。');
    if(!weighted)requireData(r.hi>r.lo&&(!i||Math.abs(r.lo-rows[i-1].hi)<1e-7),'ESP 分箱应按电势递增，不能重复、重叠或缺失。');
    if(r.pct!=null)requireData(r.pct>=0&&r.pct<=100&&Math.abs(r.pct-100*r.area/(total??area))<=.00006+100*(.00006+(total==null?tol:.00001)*r.pct/100)/area,
      'ESP 面积百分数与各区间面积不符。');
    lo=Math.min(lo,r.lo); hi=Math.max(hi,r.hi);
  }
  return {...p,lo,hi,area,name:input.name.trim(),file:path.basename(file)};
}

// Snap only floating point unit-conversion roundoff close to an exact boundary.
function fractional(v,width){
  const x=v/width;
  return Math.abs(x-Math.round(x))<1e-10?Math.round(x):x;
}
function merge(profiles,width){
  const min=Math.min(...profiles.map(p=>Math.floor(fractional(p.lo,width))));
  const max=Math.max(...profiles.map(p=>p.weighted?Math.floor(fractional(p.hi,width))+1:Math.ceil(fractional(p.hi,width))));
  requireData(Number.isSafeInteger(min)&&Number.isSafeInteger(max)&&max>min&&max-min<=2000,'请核对 ESP 数值及单位，区间超出范围。');
  const edges=Array.from({length:max-min+1},(_,i)=>(min+i)*width);
  const series=profiles.map(({name,label,rows,weighted,area})=>{
    const weights=Array(max-min).fill(0);
    for(const r of rows){
      if(!r.area)continue;
      const i=Math.floor(fractional(r.lo,width));
      requireData(weighted||Math.ceil(fractional(r.hi,width))===i+1,
        name+' 的区间跨越 '+width+' kcal/mol 的分箱边界，无法无损拆分。请用 Multiwfn 导出边界为 5 的整数倍、宽 5 kcal/mol 的面积表。');
      weights[i-min]+=r.area;
    }
    const values=weights.map(w=>100*w/area);
    requireData(Math.abs(sum(values)-100)<1e-7,'合并后的面积百分数不守恒。');
    return {name,label,values};
  });
  return {edges,series};
}

export async function espGroup(inputs){
  requireData(Array.isArray(inputs)&&inputs.length>0&&inputs.every(i=>typeof i?.name==='string'&&i.name.trim()&&typeof i.path==='string'&&i.path.trim()),'请指定 ESP 样品名及数据路径。');
  const profiles=[],names=new Set(inputs.map(i=>i.name.trim()));
  requireData(names.size===inputs.length,'请使用不同的 ESP 样品名。');
  for(const v of inputs){
    try{profiles.push(await readProfile(v));}
    catch(e){throw Error(v.name+' / '+path.basename(v.path)+' · '+(e.code?'无法读取 ESP 文件（'+e.code+'）':e.message));}
  }
  const surfaces=new Set(profiles.map(p=>p.iso).filter(a=>a!=null));
  requireData(surfaces.size<=1,'ESP 表面等密度值不一致，请分开绘制。');
  let alias=1;
  for(const p of profiles){
    p.label=p.name;
    if(!/^[\x20-\x7E\u00A0-\u024F\u0370-\u03FF]{1,26}$/u.test(p.name)){
      while(names.has('C'+alias))alias++;
      p.label='C'+alias++;
    }
  }
  const bins={},unavailable={};
  for(const w of [5,10]){
    try{bins[w]=merge(profiles,w);}
    catch(e){unavailable[w]=e.message;}
  }
  requireData(Object.keys(bins).length,unavailable[5]+' '+unavailable[10]);
  return {kind:'esp',name:'静电势表面积分布',title:'Surface electrostatic potential',
    source:profiles.map(p=>p.name+' / '+p.file).join(' · '),bins,unavailable,
    profiles:profiles.map(p=>({name:p.name,area_A2:p.total??p.area,unit:p.unit,density_iso_au:p.iso??null,weighted:p.weighted}))};
}
