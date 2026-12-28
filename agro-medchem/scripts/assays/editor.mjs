// JSON bridge for editing recorded observations. Review and fit do no spreadsheet I/O.
import fs from 'node:fs/promises';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
import {label,summarize} from './statistics.mjs';
import {fit,equation,predictPercent} from './ec50-fit.mjs';
import {assemble,demoData,readBlocks,simpleBook,verifySimple,screenUnit} from './simple.mjs';

const empty=x=>x==null||x==='';
const any=a=>a.some(x=>!empty(x));
const avg=a=>a.reduce((s,v)=>s+v,0)/a.length;
const text=v=>empty(v)?'':String(v);
const pad=(a,n=6)=>Array.from({length:n},(_,i)=>empty(a[i])?null:a[i]);
const assert=(ok,msg)=>{if(!ok)throw Error(msg);};
const modes=['screen','diameter','rates'];
const modeOf=p=>{assert(modes.includes(p?.mode),'请选择 screen、diameter 或 rates。');return p.mode;};
const marker=m=>m==='sigmoid'?'4PL':'Linear';
const numberPattern=/^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?$/;
const toPercent=v=>empty(v)?'':String(Number((100*v).toPrecision(15)));

function cellNumber(v,percent=false){
  if(empty(v))return null;
  const s=percent?text(v).replace(/[%％]$/,''):text(v);
  if(!numberPattern.test(s)||!Number.isFinite(Number(s)))return NaN;
  return Number(s)/(percent?100:1);
}
function checkedCells(a,n,what){
  assert(Array.isArray(a)&&a.length<=64&&a.every(x=>x==null||typeof x==='string'&&x.length<=512||Number.isFinite(x)),what+' 的单元格格式无效。');
  assert(!any(a.slice(n)),what+' 超出可用列，请检查粘贴范围。');
  return pad(a,n);
}

export function review(p,doFit=false){
  const mode=modeOf(p),screen=mode==='screen',direct=mode==='rates',n=screen?3:6,width=screen?4:8;
  const method=p.method??'linear',unit=screen?screenUnit(p.unit):label(p.unit??'μM','浓度单位');
  assert(['linear','sigmoid'].includes(method),'请选择 linear 或 sigmoid。');
  assert(p.demo==null||typeof p.demo==='boolean','模拟标记无效。');
  assert(Array.isArray(p.blocks)&&p.blocks.length<=(screen?100:50),'请核对区块数量。');
  const groups=[],errors=[],seen=new Set(),out={ok:true,mode,unit,demo:p.demo===true,method,groups,errors};
  let count=0;
  for(const [block,b] of p.blocks.entries()){
    assert(b&&Array.isArray(b.rows)&&b.rows.length<=10000,'区块须包含读数行。');
    function error(row,col,message){errors.push({block,row,col,message});}
    function safeName(v,what,row){
      try{return label(v,what,true);}catch(e){error(row,0,e.message);return null;}
    }
    function values(a,row,first,initial,percent=false){
      const v=a.map(x=>cellNumber(x,percent));
      v.forEach((x,i)=>{
        if(x===null)return;
        if(!Number.isFinite(x))error(row,i+first,'请填数值，缺测留空。');
        else if(percent?x>1:x<initial)error(row,i+first,percent?'抑制率不能超过 100%。':'读数不可小于初始值 '+initial+'。');
      });
      if(v.filter(Number.isFinite).length<(row===-1?1:2))error(row,first,row===-1?'请填写本区 CK。':'请填写 2 至 '+n+' 个重复。');
      return v;
    }
    const before=errors.length;
    const lines=[];
    for(const [i,r] of b.rows.entries()){
      if(!Array.isArray(r)){error(i,0,'读数必须为一行。');continue;}
      if(!any(r))continue;
      try{lines.push([i,checkedCells(r,width,'读数')]);}catch(e){error(i,width-1,e.message);}
    }
    if(!lines.length&&!any(b.ck??[])&&empty(b.fungus)&&(!b.initial||b.initial==='0'))continue;
    count+=lines.length+(screen?5:0);
    if(count>(screen?10000:2000)||(!screen&&!direct&&lines.length>200))error(-2,0,'表格行数超过模板上限。');
    const prior=errors.length;
    const fungus=safeName(screen&&empty(b.fungus)?'真菌 '+(block+1):b.fungus,'真菌名称',-2);
    if(fungus&&seen.has(fungus))error(-2,0,'真菌名称重复，请区分区块。');
    if(fungus)seen.add(fungus);
    let initial=0,ck=[],ckMean=null;
    if(!direct){
      initial=empty(b.initial)?0:cellNumber(b.initial);
      if(!Number.isFinite(initial)||initial<0||screen&&initial!==0)
        error(-2,1,screen?'初筛简表不支持扣除初始值。':'初始直径须为非负数值。');
      try{ck=values(checkedCells(b.ck??[],n,'CK'),-1,0,initial);}catch(e){error(-1,0,e.message);}
      const validCK=ck.filter(Number.isFinite);
      ckMean=screen&&validCK.length>=2?summarize(validCK).mean:avg(validCK);
      if(Number.isFinite(ckMean)&&ckMean<=initial)error(-1,0,'CK 均值须大于初始值。');
      if(ck.some(Number.isFinite)&&!Number.isFinite(ckMean))error(-1,0,'CK 均值超出数值范围。');
    }
    if(!lines.length&&errors.length===before)error(-2,0,'本区没有处理数据。');
    const invalidBlock=errors.length>prior,byName=new Map();
    for(const [index,r] of lines){
      const previous=errors.length,compound=safeName(r[0],'化合物编号',index);
      const concentration=screen?null:cellNumber(r[1]);
      if(screen&&['CK','化合物名称','真菌名称'].includes(compound?.toUpperCase()))error(index,0,'编号与记录表头重名。');
      if(!screen&&!(concentration>0))error(index,1,'浓度须是正数。');
      const old=byName.get(compound);
      if(old?.rows.some(x=>x.concentration===concentration))error(index,screen?0:1,screen?'本区化合物编号重复。':'同一化合物的浓度重复。');
      const v=values(r.slice(width-n),index,width-n,initial,direct);
      if(invalidBlock||errors.length!==previous)continue;
      const rates=direct?v:v.map(x=>x===null?null:(ckMean-x)/(ckMean-initial)),valid=rates.filter(Number.isFinite);
      if(valid.length!==rates.filter(x=>x!==null).length){error(index,width-n,'读数超出计算范围。');continue;}
      const stats=screen?summarize(rates):null;
      const mean=stats?.mean??avg(valid);
      const sd=stats?.sd??Math.sqrt(valid.reduce((s,x)=>s+(x-mean)**2,0)/(valid.length-1));
      if(![mean,sd].every(Number.isFinite)){error(index,width-n,'读数超出计算范围。');continue;}
      if(!screen&&(!old&&groups.length>=100||old?.rows.length>=100)){error(index,0,'最多 100 组，每个组合最多 100 个浓度。');continue;}
      const g=old??{id:groups.length+1,block,fungus,compound,ck,ckMean,initial,rows:[],warnings:[]};
      if(!old){
        if(ck.filter(Number.isFinite).length===1)g.warnings.push('仅一项 CK，按给定对照计算。');
        if(screen&&empty(b.fungus))g.warnings.push('真菌名未填，按区块顺序编号。');
        groups.push(g);byName.set(compound,g);
      }
      if(valid.some(x=>x<0))g.warnings.push('第 '+(index+1)+' 行有负抑制率，已保留原值。');
      g.rows.push({block,index,concentration,diameters:direct?[]:v,rates,n:valid.length,mean,sd});
    }
  }
  if(doFit){
    assert(!screen,'初筛数据不进行 EC50 拟合。');
    if(!groups.length&&errors.length)return out;
    assert(groups.length,'请先填写有效的浓度数据。');
    if(p.group!=null){
      const selected=groups.find(g=>g.id===p.group);
      assert(selected,'请选择有效的组号。');
      out.groups=[selected];
    }
    // Never fit partial series silently when observations are invalid.
    if(errors.length)return out;
    for(const g of out.groups){
      try{
        const f=fit(g.rows.map(r=>[r.concentration,...r.rates]),method,6);
        f.equation=method==='linear'?equation(f):null;
        const logs=g.rows.map(r=>Math.log10(r.concentration)),a=Math.min(...logs),b=Math.max(...logs);
        f.curve=Array.from({length:101},(_,i)=>{
          const x=a+(b-a)*i/100;
          return [x,predictPercent(f,x)];
        }).filter(pair=>pair.every(Number.isFinite));
        g.fit=f;
      }catch(e){errors.push({block:g.block,row:g.rows[0].index,col:1,message:g.compound+' '+e.message});}
    }
  }
  return out;
}

function asBlocks(result){
  const blocks=new Map();
  for(const g of result.groups){
    if(!blocks.has(g.block))blocks.set(g.block,{fungus:g.fungus,initial:g.initial,ck:g.ck,lines:[]});
    for(const row of g.rows)blocks.get(g.block).lines.push({...row,compound:g.compound});
  }
  const list=[...blocks.values()];
  list.forEach(b=>b.lines.sort((a,b)=>a.index-b.index));
  return list;
}
function payload(mode,d,blocks){
  const out={ok:true,mode,method:d.method??'linear',unit:d.unit??(mode==='screen'?'':'μM'),demo:d.demo===true,blocks};
  if(!blocks.length)blocks.push({fungus:'',initial:'0',ck:[],rows:[]});
  for(const b of blocks){
    b.fungus=text(b.fungus);b.initial=text(b.initial??0);
    b.ck=pad(b.ck??[],mode==='screen'?3:6).map(text);
    b.rows=b.rows.map(r=>pad(r,mode==='screen'?4:8).map(text));
  }
  return out;
}
function screenPayload(d){
  const list=d.blocks?d.blocks.map(b=>({fungus:b.name,ck:b.ck,rows:b.lines.map(l=>l.data)})):
    d.groups.map(g=>({fungus:g.name,ck:g.values,rows:g.rows.map(r=>[r.key,...r.values])}));
  return payload('screen',d,list);
}
function diameterPayload(d){
  return payload('diameter',d,d.blocks.map(b=>({fungus:b.fungus,initial:b.initial,ck:b.ck,
    rows:b.lines.map(l=>[l.compound,l.concentration,...l.diameters])})));
}
function ratesPayload(d){
  assert(!d.imported?.length||d.groups.length,'Prism 汇总没有逐次原始读数，无法作为百分数录入。');
  const blocks=new Map(),used=new Set();
  function append(fungus,compound,dose,rates){
    if(!blocks.has(fungus))blocks.set(fungus,{fungus,rows:[]});
    assert(rates.every(v=>empty(v)||Number.isFinite(v)),'工作簿内的百分数必须为 Excel 数值。');
    blocks.get(fungus).rows.push([compound,dose,...rates.map(toPercent)]);
  }
  if(d.lines){
    for(const [fungus,compound,dose,...rates] of d.lines)append(fungus,compound,dose,rates);
  }else for(const g of d.groups){
    const key=JSON.stringify([g.fungus,g.compound]);
    assert(!used.has(key),'同一真菌与化合物组合重复，无法自动合并。');used.add(key);
    for(const [dose,...rates] of g.rows){
      if(!any([dose,...rates]))continue;
      append(g.fungus,g.compound,dose,rates);
    }
  }
  const out=payload('rates',d,[...blocks.values()]);
  if(d.imported?.length)out.warnings=['仅导入原始读数，另有 '+d.imported.length+' 个 Prism 汇总组未导入。'];
  return out;
}

async function demo(mode){
  if(mode==='screen')return screenPayload({...demoData(),unit:'mm'});
  const {sample,asEC}=await import('./diameter.mjs');
  const d=sample(2,14,true);
  return mode==='diameter'?diameterPayload(d):ratesPayload({...asEC(d),demo:true});
}

const RATE='百分数录入',REPORT='论文结果',RHEAD=['真菌名称','化合物编号','浓度',...Array.from({length:6},(_,i)=>'抑制率 '+(i+1)),'均值','标准差'];
const titleOf=demo=>'EC50 抑制率记录'+(demo?'  ·  模拟数据':'');
const find=(w,name)=>w.worksheets.items.find(s=>s.name===name);

export function parseRates(w,source='',rawOnly=false){
  const sheet=find(w,RATE);
  assert(sheet&&w.worksheets.items.every(s=>s.name===RATE||s.name===REPORT),'请选择百分数录入工作簿。');
  const last=sheet.getUsedRange(true).address.replace(/\$/g,'').match(/([A-Z]+)(\d+)$/);
  assert(last&&last[1]==='L'&&Number(last[2])>=8&&Number(last[2])<=2007,'百分数录入范围不正确。');
  const range=sheet.getRange('A1:L'+last[2]),a=range.values,ff=range.formulas;
  assert(RHEAD.every((h,i)=>a[6][1+i]===h)&&[titleOf(true),titleOf(false)].includes(a[1][1]),'请保留百分数录入表标题和全部列。');
  assert(!ff[4][2]&&!ff[2][6]&&!ff[1][1]&&['4PL','Linear'].includes(a[2][6]),'拟合方法或单位标记异常。');
  const d={method:a[2][6]==='4PL'?'sigmoid':'linear',unit:label(a[4][2],'浓度单位'),demo:a[1][1]===titleOf(true),
    groups:[],imported:[],source,directRates:true};
  const map=new Map();
  if(rawOnly)d.lines=[];
  for(let i=7;i<a.length;i++){
    const row=a[i].slice(1,10),at='百分数录入第 '+(i+1)+' 行，';
    assert(!ff[i].slice(0,10).some(Boolean)&&empty(a[i][0]),at+'原始输入不接受公式，首列需留空。');
    assert(!a[i].slice(10).some((v,j)=>!empty(v)&&!ff[i][j+10]),at+'均值和标准差列请勿填入读数。');
    if(!any(row))continue;
    if(rawOnly){
      d.lines.push(row);
      continue;
    }
    const fungus=label(row[0],at+'真菌名称',true),compound=label(row[1],at+'化合物编号',true);
    const key=JSON.stringify([fungus,compound]);
    if(!map.has(key)){
      const g={fungus,compound,offset:i+1,rows:[]};
      d.groups.push(g);map.set(key,g);
    }
    const g=map.get(key),rates=row.slice(3).filter(x=>!empty(x));
    assert(Number.isFinite(row[2])&&row[2]>0&&!g.rows.some(r=>r[0]===row[2]),at+'浓度须为唯一正数。');
    assert(rates.length>=2&&rates.every(x=>Number.isFinite(x)&&x<=1),at+'请填 2 至 6 个 Excel 百分数，不能超过 100%。');
    g.rows.push([row[2],...pad(row.slice(3))]);
  }
  if(!rawOnly)assert(d.groups.length>0&&d.groups.length<=100&&d.groups.every(g=>g.rows.length<=100),'请核对百分数录入的组数和每组浓度数。');
  return d;
}
function section(s,widths,title,names,last){
  s.showGridLines=false;
  s.getRange('A1').format.columnWidth=2;
  widths.forEach((v,i)=>s.getCell(0,i+1).format.columnWidth=v);
  const grid=s.getRangeByIndexes(0,1,last,widths.length);
  grid.format.font={name:'等线',size:10,color:'#153D47'};
  grid.format.rowHeight=21;
  grid.format.verticalAlignment='center';
  s.getRange('B2:F2').merge();s.getRange('B2').values=[[title]];
  s.getRange('B2:F2').format.font={name:'等线',size:14,bold:true,color:'#10685C'};
  s.getRange('B2').format.rowHeight=30;
  const h=s.getRangeByIndexes(6,1,1,names.length);
  h.values=[names];h.format.fill='#153D47';h.format.font={name:'等线',size:10,bold:true,color:'#FFFFFF'};
  s.freezePanes.freezeRows(7);
}
const rateLines=d=>d.lines??d.groups.flatMap(g=>g.rows.map(r=>[g.fungus,g.compound,...r]));
function rateBook(Workbook,d,report=false){
  const w=Workbook.create({defaultFont:'等线'});
  w.calculationSettings={...w.calculationSettings,mode:'auto'};
  const out=report?w.worksheets.add(REPORT):null,s=w.worksheets.add(RATE);
  const rows=rateLines(d),last=rows.length+7;
  section(s,[18,18,14,...Array(8).fill(12)],titleOf(d.demo),RHEAD,last);
  s.getRange('B5:C5').values=[['浓度单位',d.unit]];
  s.getRange('F3:G3').values=[['拟合方法',marker(d.method)]];
  s.getRange('D5:L5').merge();
  s.getRange('D5').values=[['每个浓度一行。Excel 中请输入 50% 或 0.5，缺测留空。改动后请重新拟合。']];
  s.getRange('B8:C'+last).setNumberFormat('@');
  const raw=s.getRange('B8:J'+last);
  raw.values=rows;raw.format.fill='#EAF3FA';raw.format.font={name:'等线',size:10,color:'#174E87'};
  s.getRange('E8:L'+last).setNumberFormat('0.00%');
  s.getRange('K8:L'+last).format.fill='#EAF5F1';
  for(const [j,r] of rows.entries()){
    const i=j+8,x=r.slice(3).filter(Number.isFinite),m=avg(x),sd=Math.sqrt(x.reduce((s,v)=>s+(v-m)**2,0)/(x.length-1));
    for(const [col,fn,v] of [['K','AVERAGE',m],['L','STDEV',sd]]){
      const ref='E'+i+':J'+i;
      s.getRange(col+i).formulas=[['=IF(COUNT('+ref+')>=2,'+fn+'('+ref+'),"")']];
      s.cache?.(col+i,v);
    }
  }
  if(out){
    const fmt='0.'+'0'.repeat(d.digits),last=d.groups.length+7;
    section(out,[18,18,16,17,17,12,32,52],'EC50 拟合'+(d.demo?'  ·  模拟数据':''),d.paper[0],last);
    out.getRange('B5:I5').merge();
    out.getRange('B5').values=[['本页是拟合快照。编辑百分数录入表后，请重新拟合。'+(d.method==='linear'?'X = log10（浓度数值），Y = 10 × 抑制率小数。':'目标为绝对抑制率 50%。')]];
    out.getRange('B8:I'+last).values=d.paper.slice(1);
    out.getRange('D8:F'+last).setNumberFormat(fmt);
    out.getRange('D8:D'+last).format.fill='#EAF5F1';
    out.getRange('G8:G'+last).setNumberFormat('0.0000');
    out.getRange('I8:I'+last).format.wrapText=true;
    d.paper.slice(1).forEach((r,i)=>out.getRange('I'+(i+8)).format.rowHeight=26+16*Math.floor(r[7].length/25));
  }
  w.recalculate();
  return w;
}
function verifyRates(w,d){
  const other=parseRates(w);
  assert(other.method===d.method&&other.unit===d.unit&&other.demo===!!d.demo&&other.groups.length===d.groups.length,'核对百分数表失败。');
  const close=(a,b)=>a===b||empty(a)&&empty(b)||Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=1e-12*Math.max(1,Math.abs(a));
  const check=(vals,expected)=>assert(expected.every((v,i)=>close(vals[i],v)),'百分数录入或结果回读不一致。');
  const lines=rateLines(d),savedRows=find(w,RATE).getRange('B8:L'+(7+lines.length)).values;
  lines.forEach((r,i)=>{
    const x=r.slice(3).filter(Number.isFinite),m=avg(x);
    check(savedRows[i],[...r,m,Math.sqrt(x.reduce((s,v)=>s+(v-m)**2,0)/(x.length-1))]);
  });
  for(const [i,g] of d.groups.entries()){
    const o=other.groups[i];
    assert(o.fungus===g.fungus&&o.compound===g.compound&&o.rows.length===g.rows.length,'百分数组别回读不一致。');
    for(const [j,r] of g.rows.entries())check(o.rows[j],r);
  }
  if(d.paper){
    const saved=find(w,REPORT).getRange('B7:I'+(6+d.paper.length)).values;
    d.paper.forEach((r,i)=>check(saved[i],r));
  }
}
async function exportBook(file,w,verify,extra=[]){
  const {SpreadsheetFile,open,checkErrors}=await import('./assay.mjs');
  assert(/\.xlsx$/i.test(file),'请选择 .xlsx 输出文件。');
  await fs.mkdir(path.dirname(file),{recursive:true});
  for(const p of [file,...extra.map(([p])=>p)])assert(!await fs.stat(p).catch(()=>null),'不会覆盖已有文件 '+path.basename(p));
  const temp=await fs.mkdtemp(path.join(path.dirname(file),'.editor-')),tmp=path.join(temp,'data.xlsx');
  try{
    await (await SpreadsheetFile.exportXlsx(w)).save(tmp);
    const reopened=await open(tmp);
    await verify(reopened);await checkErrors(reopened);
    await fs.copyFile(tmp,file,1);
    for(const [p,value] of extra)await fs.writeFile(p,value,{flag:'wx'});
  }finally{
    for(const f of [tmp,tmp+'.inspect.ndjson'])await fs.unlink(f).catch(()=>{});
    await fs.rmdir(temp).catch(()=>{});
  }
}

export async function publishRates(file,d,kind='fit'){
  const {Workbook}=await import('./assay.mjs');
  const {prepare}=await import('./ec50.mjs');
  const prefix=file.slice(0,-5),extra=[];
  if(d.selection!=null){
    assert(Number.isSafeInteger(d.selection)&&d.selection>=1&&d.selection<=d.groups.length,'请选择有效组号。');
    d.groups=[d.groups[d.selection-1]];
  }
  const summary=review(ratesPayload(d));
  assert(!summary.errors.length,'核对百分数分组失败。');
  const groups=summary.groups;
  assert(groups.length===d.groups.length&&groups.every((g,i)=>g.fungus===d.groups[i].fungus&&g.compound===d.groups[i].compound),
    '请将同种真菌的数据连续排放，以免组合顺序改变。');
  const remark=s=>[d.demo?'模拟数据':'',s].filter(Boolean).join('。');
  const tsv=rows=>'\uFEFF'+rows.map(row=>row.join('\t')).join('\r\n')+'\r\n';
  if(kind==='fit'){
    prepare(d);
    d.paper=[['真菌名称','化合物编号','EC50 ('+d.unit+')','95% CI 下限','95% CI 上限','R²',d.method==='linear'?'直线方程':'拟合方法','核对提示']];
    for(const [i,g] of d.groups.entries()){
      const f=g.fit;
      groups[i].fit=f;
      if(d.selection)groups[i].id=d.selection;
      d.paper.push([g.fungus,g.compound,f.ec50??'n.a.',f.lower??'n.a.',f.upper??'n.a.',f.r2??'n.a.',f.equation??'4PL',remark(f.warnings.join(' '))]);
    }
    extra.push([prefix+'.tsv',tsv(d.paper.map((row,i)=>row.map((x,j)=>i&&Number.isFinite(x)?x.toFixed(j===5?4:d.digits):x)))]);
  }else{
    const table=[['组合',...RHEAD.slice(0,3),'浓度单位',...RHEAD.slice(3),'核对提示']];
    for(const g of groups)for(const r of g.rows)
      table.push([g.id,g.fungus,g.compound,r.concentration,d.unit,...r.rates,r.mean,r.sd,remark(g.warnings.join(' '))]);
    extra.push([prefix+'.tsv',tsv(table)]);
  }
  extra.push([prefix+'.json',JSON.stringify({version:1,mode:'rates',kind,unit:d.unit,demo:d.demo,method:d.method,groups},null,2)]);
  await exportBook(file,rateBook(Workbook,d,kind==='fit'),w=>verifyRates(w,d),extra);
  console.log(JSON.stringify({kind,out:file,unit:d.unit,groups:groups.length,method:kind==='fit'?d.method:undefined,
    warnings:groups.flatMap(g=>[...g.warnings,...(g.fit?.warnings??[])].map(w=>g.fungus+' / '+g.compound+' '+w))}));
}

function xlsx(file){
  assert(typeof file==='string'&&path.isAbsolute(file)&&/\.xlsx$/i.test(file),'请选择 .xlsx 文件的绝对路径。');
  return file;
}
async function save(p,result){
  const file=xlsx(p.file);
  assert(!result.errors.length&&result.groups.length,'请先更正数据或添加有效读数。');
  const {Workbook}=await import('./assay.mjs');
  const {mode,demo,method,unit}=result,blocks=asBlocks(result);
  if(mode==='screen'){
    let at=5;
    const data=assemble(blocks.map(b=>{
      const raw={at,name:b.fungus,ck:b.ck,lines:b.lines.map((r,j)=>({line:at+1+j,data:[r.compound,...r.diameters]}))};
      at+=b.lines.length+5;return raw;
    }),demo);
    data.unit=unit;
    await exportBook(file,simpleBook(Workbook,data),w=>verifySimple(w,data));
  }else if(mode==='diameter'){
    const {analyzeDiameter,createDiameter,verifyDiameter}=await import('./diameter.mjs');
    let k=7;
    for(const b of blocks){
      b.k=k;b.count=b.lines.length;
      b.lines.forEach((r,i)=>r.row=k+3+i);
      k+=b.count+4;
    }
    const d={blocks,method,...analyzeDiameter(blocks,unit,demo)};
    await exportBook(file,createDiameter(d,'input'),w=>verifyDiameter(w,d,'input'));
  }else{
    const d={unit,demo,method,groups:result.groups.map(g=>({fungus:g.fungus,compound:g.compound,rows:g.rows.map(r=>[r.concentration,...r.rates])}))};
    d.lines=blocks.flatMap(b=>b.lines.map(r=>[b.fungus,r.compound,r.concentration,...r.rates]));
    await exportBook(file,rateBook(Workbook,d),w=>verifyRates(w,d));
  }
  return {ok:true,mode,unit,method,demo,file,groups:result.groups,errors:[]};
}
async function read(file){
  file=xlsx(file);
  const {open,readData}=await import('./assay.mjs'),w=await open(file);
  if(find(w,'直径录入'))return diameterPayload((await import('./diameter.mjs')).parseDiameter(w,true));
  if(find(w,RATE))return ratesPayload(parseRates(w,'',true));
  if(find(w,'抑制率录入'))return ratesPayload(await (await import('./ec50.mjs')).loadEC(file,w,true));
  const simple=readBlocks(w,true);
  if(simple)return screenPayload(simple);
  if(w.worksheets.items.length===1&&w.worksheets.getItemAt(0).getRange('B5').values[0][0]==='CK')
    return screenPayload(await readData(file,'legacy'));
  throw Error('请选择初筛实验记录、直径录入或抑制率原始数据表。');
}

export async function main(cmd,p){
  if(cmd==='demo')return demo(modeOf(p));
  if(cmd==='read')return read(p.file);
  if(cmd==='review'||cmd==='fit')return review(p,cmd==='fit');
  if(cmd==='save'){
    const r=review(p);
    if(r.errors.length)throw Object.assign(Error('请先更正输入。'),{errors:r.errors});
    return save(p,r);
  }
  throw Error('用法 editor.mjs review|fit|save|read|demo，标准输入为 JSON。');
}

if(process.argv[1]&&path.resolve(process.argv[1])===fileURLToPath(import.meta.url)){
  console.log=console.error;
  try{
    process.stdin.setEncoding('utf8');
    let raw='';
    for await(const chunk of process.stdin){
      raw+=chunk;assert(raw.length<=16*1024*1024,'编辑内容过大。');
    }
    const p=JSON.parse(raw.replace(/^\uFEFF/,''));
    const result=await main(process.argv[2],p);
    process.stdout.write(JSON.stringify(result)+'\n');
  }catch(e){
    const message=e instanceof SyntaxError?'JSON 输入无效。':String(e.message||e);
    process.stdout.write(JSON.stringify({ok:false,error:message,message,errors:e.errors??[]})+'\n');
    process.exitCode=1;
  }
}
