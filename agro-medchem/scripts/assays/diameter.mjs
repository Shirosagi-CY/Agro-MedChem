// Completed measurements only. All calculations use the raw cells, never workbook formula caches.
import fs from 'node:fs/promises';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
import {Workbook,SpreadsheetFile,open,checkErrors} from './assay.mjs';
import {label} from './statistics.mjs';
import {fit,equation} from './ec50-fit.mjs';
export {equation};

export const DIAMETER='直径录入';
const DETAIL='抑制率核对', FIT='论文结果', MODEL='拟合底稿';
const blank=x=>x==null||x==='';
const present=x=>!blank(x);
const six=values=>Array.from({length:6},(_,i)=>present(values[i])?values[i]:null);
const mean=v=>v.reduce((a,b)=>a+b,0)/v.length;
const finite=Number.isFinite;
const col=i=>String.fromCharCode(65+i);
const series=fn=>Array.from({length:6},(_,i)=>fn(i));
const colLabels=series(i=>'直径 '+(i+1));
const rateLabels=series(i=>'抑制率 '+(i+1));
const headers=['化合物编号','浓度',...colLabels,'重复数','抑制率均值','标准差','核对提示',...rateLabels];
const grid=(sheet,addr)=>sheet.getRange(addr);
const write=(sheet,addr,v)=>{grid(sheet,addr).values=[[v]];};
const val=(sheet,addr)=>grid(sheet,addr).values[0][0];
const formula=(sheet,addr,s,v)=>{grid(sheet,addr).formulas=[['='+s]];sheet.cache?.(addr,v??'');};
const ckNote='仅一项 CK';
const negative='有负值，保留';
const bad=(r,msg)=>{throw Error((r?'直径录入第 '+r+' 行，':'')+msg);};
const nonEmpty=(row,a,b)=>row.slice(a,b).some(present);
const unique=new Set([DIAMETER,DETAIL,FIT,MODEL]);
const unitLabel=x=>label(x,'浓度单位');
const threshold='CK 均值须大于初始直径。';
const modeLabel=method=>method==='sigmoid'?'4PL':'Linear';

function validateMeasurements(list,r,initial=0,control=false){
  const nums=list.filter(present);
  if(nums.length<(control?1:2))bad(r,control?'请填写本区 CK。':'每行填写 2 至 6 个直径读数。');
  if(nums.length>6||nums.some(n=>!finite(n)||n<initial))bad(r,'直径须为数值且不小于初始直径，每行最多 6 个。');
  return nums;
}

export function analyzeDiameter(blocks,unit='μM',demo=false){
  const groups=[],names=new Set();
  unit=unitLabel(unit);
  for(const b of blocks){
    if(!b.lines.length&&blank(b.fungus)&&!b.ck.some(present)&&(blank(b.initial)||b.initial===0))continue;
    const fungus=label(b.fungus,'第 '+b.k+' 行真菌名称',true);
    if(names.has(fungus))bad(b.k,'同名区块有多个 CK。请注明批次并分别分析。');
    names.add(fungus);
    if(!finite(b.initial)||b.initial<0)bad(b.k,'初始直径须为非负数。不做直径扣除时填 0。');
    const ckValues=validateMeasurements(b.ck,b.k+1,b.initial,true);
    const ckMean=mean(ckValues);
    if(!finite(ckMean)||ckMean<=b.initial)bad(b.k+1,threshold);
    if(!b.lines.length)bad(b.k,'有 CK 或真菌信息，但没有处理数据。');
    const inBlock=new Map();
    for(const item of b.lines){
      const {row,concentration:c,diameters}=item;
      const compound=label(item.compound,'第 '+row+' 行化合物编号',true);
      if(!finite(c)||c<=0)bad(row,'浓度必须为正数，CK 只在本区对照栏登记。');
      if(!inBlock.has(compound)){
        const g={id:groups.length+1,fungus,compound,ck:six(b.ck),ckMean,ckRow:b.k+1,initial:b.initial,rows:[],
          warnings:ckValues.length===1?[ckNote+'，区间以给定对照为条件。']:[]};
        groups.push(g);inBlock.set(compound,g);
      }
      const g=inBlock.get(compound);
      if(g.rows.some(x=>x.concentration===c))bad(row,compound+' 存在重复浓度，请核查重复值与批次。');
      const values=validateMeasurements(diameters,row,b.initial);
      const rates=six(diameters).map(d=>blank(d)?null:(ckMean-d)/(ckMean-b.initial));
      const p=rates.filter(present),avg=mean(p);
      const sd=Math.sqrt(p.reduce((sum,v)=>sum+(v-avg)**2,0)/(p.length-1));
      if(![avg,sd,...p].every(finite))bad(row,'读数超出计算范围。');
      if(p.some(v=>v<0))g.warnings.push('第 '+row+' 行'+negative+'。');
      g.rows.push({row,concentration:c,diameters:six(diameters),rates,mean:avg,sd,n:values.length});
    }
  }
  if(groups.length>100||groups.some(g=>g.rows.length>100))bad(0,'最多 100 组，每个组合最多 100 个浓度。');
  return {version:1,unit,demo,groups};
}

export function sample(blockCount=2,count=24,demo=false){
  if(!Number.isInteger(blockCount)||blockCount<1||blockCount>50||!Number.isInteger(count)||count<3||count>200||count*blockCount>2000)
    bad(0,'请设 1 至 50 个区块，每区 3 至 200 个浓度行，总行数至多 2000。');
  if(demo&&(blockCount<2||count<14))bad(0,'示例需要至少两个区块，每区至少 14 行。');
  const blocks=Array.from({length:blockCount},(_,i)=>({
    k:7+i*(count+4),count,initial:0,ck:six([]),fungus:null,lines:[]
  }));
  if(demo){
    // Synthetic software fixtures, not measured results.
    const levels=[1,2,4,8,16,32,64];
    const series=(b,id,values)=>{
      for(const [i,v] of values.entries()){
        const offsets=id==='A2'&&i===1?[-1,-.5,-.3,.3,.5,1]:id==='A2'&&i===4?[-.6,.6]:[-.7,0,.7];
        b.lines.push({row:b.k+3+b.lines.length,compound:id,concentration:levels[i],
          diameters:six(offsets.map(delta=>Number((v+delta).toFixed(2))))});
      }
    };
    Object.assign(blocks[0],{fungus:'示例甲',ck:six([59,60,61])});
    Object.assign(blocks[1],{fungus:'示例乙',ck:six([49,51,50])});
    series(blocks[0],'A1',[56,52,44,30,17,9,5]);
    series(blocks[0],'A2',[58,56,51,44,32,18,10]);
    series(blocks[1],'A1',[47,44,39,32,20,11,6]);
  }
  return {blocks,...analyzeDiameter(blocks,'μM',demo)};
}

function rawBlocks(sheet,rawOnly=false){
  const address=sheet.getUsedRange(true)?.address||'';
  const end=address.replace(/\$/g,'').match(/([A-Z]+)(\d+)$/);
  const n=Number(end?.[2]);
  if(!n||n>2500||end[1].length>1||end[1]>'S')bad(0,'直径录入页列数或行数超出范围，请核对模板。');
  const all=grid(sheet,'A1:S'+n);
  const rows=all.values,formulas=all.formulas;
  function rejectFormula(r,first,last){
    if(formulas[r-1].slice(first,last).some(Boolean))bad(r,'输入区只接受原始数值，不接受公式或缓存值。');
  }
  rejectFormula(5,2,3);
  const unit=unitLabel(rows[4]?.[2]);
  const starts=[];
  for(let i=6;i<n;i++)if(rows[i][1]==='真菌名称'&&rows[i][3]==='初始直径')starts.push(i+1);
  if(starts[0]!==7)bad(7,'请保留直径模板的区块标题。');
  let slots=0;
  const blocks=starts.map((k,i)=>{
    const stop=i+1<starts.length?starts[i+1]-1:n+1;
    const count=stop-k-3;
    slots+=count;
    if(k+3>n||count<1||count>200||slots>2000||starts.length>50)bad(k,'浓度区范围异常。');
    if(rows[k][1]!=='CK'||headers.some((h,j)=>rows[k+1][j+1]!==h))bad(k+1,'请保留 CK 和完整表头，勿插入或重排读数列。');
    if(i+1<starts.length&&nonEmpty(rows[stop-1],1,9))bad(stop,'区块间的空行里有数据。');
    rejectFormula(k,1,5);rejectFormula(k+1,1,9);
    if(rows[k][9]!=='CK 均值'||nonEmpty(rows[k],11,12)||nonEmpty(rows[k],13,19))bad(k+1,'CK 读数须在 D 至 I 列。');
    const fungus=rows[k-1][2];
    const b={k,count,initial:rows[k-1][4],fungus:blank(fungus)?null:label(fungus,'第 '+k+' 行真菌名称',true),ck:six(rows[k].slice(3,9)),lines:[]};
    for(let r=k+3;r<stop;r++){
      const row=rows[r-1];
      rejectFormula(r,1,9);
      if(row.slice(9,19).some((v,j)=>present(v)&&!formulas[r-1][j+9]))bad(r,'计算列含手填值，处理直径只能填写 D 至 I 列。');
      if(nonEmpty(row,1,9))b.lines.push({row:r,compound:rawOnly?row[1]:label(row[1],'第 '+r+' 行化合物编号',true),concentration:row[2],diameters:six(row.slice(3,9))});
    }
    return b;
  });
  const marker=rows[2][9];
  if(!blank(marker)&&!['4PL','Linear'].includes(marker))bad(3,'拟合标记错误。');
  const demo=String(rows[1][1]).includes('模拟数据');
  const method=marker==='4PL'?'sigmoid':'linear';
  if(rawOnly)return {blocks,unit,demo,method};
  return {blocks,...analyzeDiameter(blocks,unit,demo),method};
}

export function parseDiameter(w,rawOnly=false){
  const s=w.worksheets.items.find(x=>x.name===DIAMETER);
  if(!s||w.worksheets.items.some(x=>!unique.has(x.name)))bad(0,'请选择 EC50 直径工作簿并核对工作表名称。');
  const d=rawBlocks(s,rawOnly);
  if(!rawOnly&&!d.groups.length)bad(0,'直径表中没有数据。');
  return d;
}

export function asEC(d,source=''){
  return {groups:d.groups.map(g=>({fungus:g.fungus,compound:g.compound,offset:g.rows[0].row,
      rows:g.rows.map(r=>[r.concentration,...r.rates])})),
    imported:[],unit:d.unit,method:d.method??'linear',source,diameter:d};
}

export function selectAndFit(d,method,group){
  if(!['linear','sigmoid'].includes(method))bad(0,'拟合方法请选择 linear 或 sigmoid。');
  if(group!=null){
    if(!Number.isSafeInteger(group)||group<1||group>d.groups.length)bad(0,'请选择有效的真菌与化合物组合序号。');
    const selected=d.groups[group-1];
    d.groups=[selected];
    const keep=new Set(selected.rows.map(r=>r.row));
    d.blocks=d.blocks.map(b=>b.k===selected.ckRow-1?{...b,lines:b.lines.filter(r=>keep.has(r.row))}:
      {...b,initial:0,ck:six([]),fungus:null,lines:[]});
  }
  d.method=method;
  for(const g of d.groups){
    try{
      const f=fit(g.rows.map(r=>[r.concentration,...r.rates]),method,6);
      if(method==='linear')f.equation=equation(f);
      g.fit=f;
    }catch(e){
      throw Error(g.fungus+' / '+g.compound+' '+e.message);
    }
  }
  return d;
}


export async function publishDiameter(out,d,kind,digits=3){
  return save(out,d,kind,digits);
}


const ink='#153D47',teal='#10685C',muted='#4A6776',line='#BDD5D3';
const font=(color=ink,bold=false,size=10)=>({name:'等线',color,bold,size});
const alert={fill:'#FFEBDE',font:font('#8E3818',true)};
const pct='0.00%';
const numbers='0.00';
const scale=(s,a,fmt)=>{grid(s,a).setNumberFormat(fmt);grid(s,a).format.horizontalAlignment='right';};
function rangeStyle(s,a,fill,style){
  const r=grid(s,a);
  r.format.fill=fill;r.format.font=style;
  return r;
}
function marker(sheet,row){
  write(sheet,'A'+row,'x');grid(sheet,'A'+row).format.font=font('#B9D0CF');
}
function heading(sheet,row,labels){
  marker(sheet,row);
  const a=grid(sheet,'B'+row+':'+col(labels.length)+row);
  a.values=[labels];
  a.format.fill=teal;a.format.font=font('#FFFFFF',true);a.format.horizontalAlignment='center';
  a.format.borders={insideVertical:{style:'thin',color:'#FFFFFF'}};
  a.format.rowHeight=23;
}
function input(s,a){
  const r=rangeStyle(s,a,'#FFF1CB',font('#164F8D'));
  r.format.borders={insideVertical:{style:'thin',color:'#FFFFFF'},insideHorizontal:{style:'thin',color:'#FFFFFF'}};
}
function sheetTitle(s,title,widths,n,demo){
  s.showGridLines=false;
  const end=col(widths.length);
  const all=grid(s,'A1:'+end+Math.max(15,n));
  all.format.font=font();all.format.verticalAlignment='center';all.format.rowHeight=20;
  grid(s,'A1').format.columnWidth=2;
  widths.forEach((size,i)=>s.getCell(0,i+1).format.columnWidth=size);
  write(s,'B2',title+(demo?'（模拟数据）':''));
  grid(s,'B2').format.font=font(ink,true,14);
  grid(s,'B2:'+end+'2').format.borders={bottom:{style:'thin',color:line}};
  write(s,'B3',s.name);
  grid(s,'B3').format.font=font(teal,true);
  [7,28,18,6].forEach((height,i)=>s.getCell(i,1).format.rowHeight=height);
}
function note(s,a,text){
  write(s,a,text);
  grid(s,a).format.font=font(muted);
}
function rawSheet(s,d,kind){
  const last=d.blocks.at(-1);
  sheetTitle(s,'EC50 菌盘直径与抑制率',[17,16,...series(()=>10),11,15,12,21,...series(()=>12)],last.k+last.count+2,d.demo);
  if(kind==='fit'||kind==='input'){
    write(s,'I3','拟合方法');
    write(s,'J3',modeLabel(d.method));
    note(s,'K3',kind==='fit'?'改动直径后请重新拟合。':'预选方法，拟合时仍可更改。');
  }
  write(s,'B5','浓度单位');write(s,'C5',d.unit);input(s,'C5');
  note(s,'D5','每个浓度一行，填 2 至 6 个直径（mm）。缺测留空，实测零值填 0。');
  grid(s,'B6').format.rowHeight=5;
  const all=new Map(d.groups.flatMap(g=>g.rows.map(r=>[r.row,r])));
  for(const b of d.blocks){
    const k=b.k,c=k+1,h=k+2,first=k+3,last=h+b.count;
    marker(s,k);
    rangeStyle(s,'B'+k+':S'+k,'#DDEFEA',font(ink,true));
    write(s,'B'+k,'真菌名称');write(s,'C'+k,b.fungus);input(s,'C'+k);
    grid(s,'C'+k).setNumberFormat('@');
    write(s,'D'+k,'初始直径');write(s,'E'+k,b.initial);input(s,'E'+k);
    scale(s,'E'+k,numbers);
    note(s,'F'+k,'mm。若不扣除初始直径，保留 0。');
    write(s,'B'+c,'CK');write(s,'C'+c,'直径（mm）');
    grid(s,'D'+c+':I'+c).values=[b.ck];input(s,'D'+c+':I'+c);
    scale(s,'D'+c+':I'+c,numbers);
    write(s,'J'+c,'CK 均值');
    const ck='D'+c+':I'+c;
    const g=d.groups.find(g=>g.ckRow===c);
    const z='$E$'+k,average='$K$'+c;
    formula(s,'K'+c,'IF(COUNT('+ck+')>0,AVERAGE('+ck+'),"")',g?.ckMean);
    scale(s,'K'+c,numbers);
    rangeStyle(s,'K'+c,'#EAF5F1',font(teal,true));
    formula(s,'M'+c,'IF(COUNTA('+ck+')=0,IF(COUNTA(C'+k+')=0,"","缺少 CK"),IF(OR(COUNT('+ck+')<>COUNTA('+ck+'),COUNT('+z+')<>1,'+z+'<0,MIN('+ck+')<'+z+','+average+'<='+z+'),"请核对 CK",IF(COUNT('+ck+')=1,"'+ckNote+'","")))',g?.ck.filter(present).length===1?ckNote:'');
    heading(s,h,headers);
    const lines=new Map(b.lines.map(x=>[x.row,x]));
    const body='B'+first+':I'+last;
    if(b.lines.length){
      grid(s,body).values=Array.from({length:b.count},(_,i)=>{
        const x=lines.get(first+i);
        return x?[x.compound,x.concentration,...x.diameters]:Array(8).fill(null);
      });
    }
    input(s,body);grid(s,'B'+first+':B'+last).setNumberFormat('@');
    grid(s,'C'+first+':C'+last).format.horizontalAlignment='right';
    grid(s,'B'+first+':B'+last).format.font=font('#194E82',true);
    scale(s,'D'+first+':I'+last,numbers);
    scale(s,'J'+first+':J'+last,'0');
    scale(s,'K'+first+':L'+last,pct);
    scale(s,'N'+first+':S'+last,pct);
    rangeStyle(s,'K'+first+':K'+last,'#EAF5F1',font(teal,true));
    grid(s,'J'+first+':S'+last).format.borders={insideHorizontal:{style:'thin',color:'#E1ECEA'}};
    for(const range of ['D'+c+':I'+c,'D'+first+':I'+last,'E'+k])
      s.dataValidations.add({range,rule:{type:'decimal',operator:'greaterThanOrEqual',formula1:0}});
    s.dataValidations.add({range:'C'+first+':C'+last,rule:{type:'decimal',operator:'greaterThan',formula1:0}});
    const formulas=[];
    for(let r=first;r<=last;r++){
      const input='D'+r+':I'+r,out='N'+r+':S'+r;
      const flag='IF(COUNTA(B'+r+':I'+r+')=0,"",IF(OR(COUNTA($C$'+k+')=0,COUNTA(B'+r+')=0,COUNT(C'+r+')<>1,C'+r+'<=0),"补名称或浓度",IF(OR(COUNT('+average+')<>1,$M$'+c+'="请核对 CK"),"请核对 CK",IF(OR(COUNT('+input+')<2,COUNT('+input+')<>COUNTA('+input+'),MIN('+input+')<'+z+'),"请核对直径",IF(MAX('+input+')>'+average+',"'+negative+'","")))))';
      const rates=series(i=>{
        const addr=col(3+i)+r;
        return '=IF(COUNTA('+addr+')=0,"",IF(AND(OR($M'+r+'="",$M'+r+'="'+negative+'"),'+average+'>'+z+'),('+average+'-'+addr+')/('+average+'-'+z+'),"n.a."))';
      });
      formulas.push(['=IF(COUNTA(B'+r+':I'+r+')=0,"",COUNT('+input+'))',
        '=IF(COUNT('+out+')>=2,AVERAGE('+out+'),IF(COUNTA(B'+r+':I'+r+')=0,"","n.a."))',
        '=IF(COUNT('+out+')>=2,STDEV('+out+'),IF(COUNTA(B'+r+':I'+r+')=0,"","n.a."))','='+flag,...rates]);
    }
    grid(s,'J'+first+':S'+last).formulas=formulas;
    if(s.cache)for(let r=first;r<=last;r++){
      const obs=all.get(r);
      if(obs)s.cache('J'+r,obs.n,obs.mean,obs.sd,obs.rates.some(x=>x<0)?negative:'',...obs.rates);
    }
    grid(s,'M'+first+':M'+last).conditionalFormats.addCustom('=M'+first+'<>""',alert);
    grid(s,'M'+c).conditionalFormats.addCustom('=M'+c+'<>""',alert);
  }
  s.freezePanes.freezeRows(5);
}
function reviewSheet(s,d){
  const data=d.groups.flatMap(g=>g.rows.map(r=>({g,r})));
  sheetTitle(s,'逐次抑制率与样本标准差',[10,13,15,11,12,12,10,...series(()=>11),13,11,17,10],data.length+8,d.demo);
  note(s,'B5','抑制率 =（CK 均值 − 处理直径）÷（CK 均值 − 初始直径）。直径单位为 mm，负值按原值保留。');
  note(s,'B6','原始数据见「直径录入」。若新增、修改、移动或删除读数，请在工作台重新核对。');
  heading(s,7,['组合号','真菌','化合物编号','浓度','CK 均值','初始直径','重复数',...rateLabels,'抑制率均值','标准差','核对提示','源行']);
  formula(s,'E3',"'"+DIAMETER+"'!C5",d.unit);write(s,'D3','浓度单位');
  const last=7+data.length;
  scale(s,'F8:G'+last,numbers);scale(s,'I8:P'+last,pct);
  grid(s,'B8:R'+last).format.borders={insideHorizontal:{style:'thin',color:line}};
  grid(s,'B8:B'+last).format.horizontalAlignment='center';
  rangeStyle(s,'O8:O'+last,'#EAF5F1',font(teal,true));
  grid(s,'D8:D'+last).format.font=font(ink,true);
  data.forEach(({g,r},i)=>{
    const y=8+i,k=g.ckRow;
    write(s,'B'+y,g.id);write(s,'R'+y,r.row);
    const src=['C'+(k-1),'B'+r.row,'C'+r.row,'K'+k,'E'+(k-1),'J'+r.row,...series(i=>col(i+13)+r.row),'K'+r.row,'L'+r.row,'M'+r.row];
    const values=[g.fungus,g.compound,r.concentration,g.ckMean,g.initial,r.n,...r.rates,r.mean,r.sd,r.rates.some(x=>x<0)?negative:''];
    grid(s,'C'+y+':Q'+y).formulas=[src.map((a,j)=>{
      const cell="'"+DIAMETER+"'!"+a;
      return [0,1,2,4].includes(j)?'=IF(COUNTA('+cell+')=0,"",'+cell+')':'='+cell;
    })];
    s.cache?.('C'+y,...values);
  });
  grid(s,'Q8:Q'+last).conditionalFormats.addCustom('=Q8<>""',alert);
  s.freezePanes.freezeRows(7);
}


const reportLabels=d=>['Fungi','Compound','EC50 ('+d.unit+')',d.method==='linear'?'Toxic regression equation':'Fit method','95% confidence interval','R²','复核提示'];
const round=(x,dp)=>finite(x)?x.toFixed(dp):'n.a.';
const interval=(f,digits)=>finite(f.lower)&&finite(f.upper)?round(f.lower,digits)+' - '+round(f.upper,digits):'n.a.';
const warnings=g=>[...new Set([...g.warnings.filter(w=>!w.includes(negative)),...g.fit.warnings])].join('。');
const summary=(g,digits)=>[g.fungus,g.compound,round(g.fit.ec50,digits),g.fit.equation??'4PL (absolute 50%)',interval(g.fit,digits),round(g.fit.r2,4),warnings(g)];

function tsv(d,kind,digits){
  const remark=text=>[d.demo?'模拟数据':'',text].filter(Boolean).join('。');
  const lines=kind==='fit'?[reportLabels(d),...d.groups.map(g=>{const row=summary(g,digits);row[6]=remark(row[6]);return row;})]:
    [['组合','真菌','化合物','浓度','浓度单位','源行','初始直径 (mm)','CK 均值 (mm)',...series(i=>'CK '+(i+1)),...colLabels,...rateLabels,'抑制率均值','样本标准差','复核提示'],
     ...d.groups.flatMap(g=>g.rows.map(r=>[g.id,g.fungus,g.compound,r.concentration,d.unit,r.row,g.initial,g.ckMean,...g.ck,...r.diameters,...r.rates,r.mean,r.sd,remark(g.warnings.join('。'))]))];
  return '\uFEFF'+lines.map(a=>a.join('\t')).join('\r\n')+'\r\n';
}

function publicInfo(d,kind){
  const result={version:1,demo:d.demo,unit:d.unit,groups:d.groups};
  if(kind==='fit')result.method=d.method;
  return result;
}
function comparable(x,y){
  return x===y||(blank(x)&&blank(y))||(finite(x)&&finite(y)&&Math.abs(x-y)<=1e-9*Math.max(1,Math.abs(x),Math.abs(y)));
}
function checkRow(s,start,row,expected,requireFormula=false){
  const a=s.getRangeByIndexes(row-1,start,1,expected.length);
  const values=a.values[0],formulas=a.formulas[0];
  expected.forEach((v,i)=>{
    if(!comparable(values[i],v)||(requireFormula&&!formulas[i]))
      throw Error(s.name+'!'+col(start+i)+row+' 复核不一致。应为 '+String(v)+'，实际为 '+String(values[i]));
  });
}

export function createDiameter(d,kind,digits=3,Book=Workbook){
  if(![3,4].includes(digits))bad(0,'小数位可选 3 或 4。');
  const book=Book.create({defaultFont:'等线'});
  book.calculationSettings={...book.calculationSettings,mode:'auto'};
  const report=kind==='fit'?book.worksheets.add(FIT):null;
  const detail=['review','fit'].includes(kind)?book.worksheets.add(DETAIL):null;
  const raw=book.worksheets.add(DIAMETER);
  const model=report?book.worksheets.add(MODEL):null;
  rawSheet(raw,d,kind);
  if(detail)reviewSheet(detail,d);
  if(report)reportSheet(report,model,d,digits);
  book.recalculate();
  return book;
}

export async function verifyDiameter(book,d,kind,digits=3){
  const raw=book.worksheets.getItem(DIAMETER);
  const data=rawBlocks(raw);
  if(data.unit!==d.unit||data.groups.length!==d.groups.length||data.blocks.length!==d.blocks.length||data.demo!==d.demo)
    throw Error('直径分区、演示标记或浓度单位不一致。');
  const detail=book.worksheets.items.find(s=>s.name===DETAIL);
  const report=book.worksheets.items.find(s=>s.name===FIT);
  if((kind==='fit')!==!!report||(['fit','review'].includes(kind))!==!!detail)throw Error('工作表核对失败。');
  let link=8;
  for(const [i,g] of d.groups.entries()){
    const saved=data.groups[i];
    if(saved.fungus!==g.fungus||saved.compound!==g.compound||saved.rows.length!==g.rows.length||saved.initial!==g.initial)
      throw Error('组名、初始直径或浓度行数不符。');
    checkRow(raw,3,g.ckRow,g.ck);
    checkRow(raw,10,g.ckRow,[g.ckMean],true);
    for(const [j,r] of g.rows.entries()){
      if(saved.rows[j].row!==r.row)throw Error('原始读数行号不一致。');
      checkRow(raw,2,r.row,[r.concentration,...r.diameters]);
      const flag=r.rates.some(v=>v<0)?negative:'';
      checkRow(raw,9,r.row,[r.n,r.mean,r.sd,flag,...r.rates],true);
      if(detail)checkRow(detail,2,link++,[g.fungus,g.compound,r.concentration,g.ckMean,g.initial,r.n,...r.rates,r.mean,r.sd,flag],true);
    }
    if(report){
      const fields=summary(g,digits);
      fields[2]=g.fit.ec50??'n.a.';fields[5]=g.fit.r2??'n.a.';
      checkRow(report,1,i+8,fields,true);
    }
  }
  await checkErrors(book);
}

async function save(out,d,kind,digits){
  if(!/\.xlsx$/i.test(out))throw Error('需要 .xlsx 输出路径。');
  const prefix=out.slice(0,-5),metadata=['review','fit'].includes(kind);
  const outputs=metadata?[out,prefix+'.json',prefix+'.tsv']:[out];
  for(const p of outputs)if(await fs.stat(p).catch(()=>null))throw Error('不会覆盖已有文件 '+p);
  const book=createDiameter(d,kind,digits);
  await fs.mkdir(path.dirname(out),{recursive:true});
  const temp=await fs.mkdtemp(path.join(path.dirname(out),'.ec50-diameter-'));
  const file=path.join(temp,'data.xlsx');
  try{
    await (await SpreadsheetFile.exportXlsx(book)).save(file);
    const reopened=await open(file);
    await verifyDiameter(reopened,d,kind,digits);
    if(metadata){
      await fs.writeFile(prefix+'.json',JSON.stringify(publicInfo(d,kind),null,2),{flag:'wx'});
      await fs.writeFile(prefix+'.tsv',tsv(d,kind,digits),{flag:'wx'});
    }
    await fs.copyFile(file,out,1);
  }finally{
    for(const f of [file,file+'.inspect.ndjson'])await fs.unlink(f).catch(()=>{});
    await fs.rmdir(temp).catch(()=>{});
  }
  console.log(JSON.stringify({kind,out,method:kind==='fit'?d.method:undefined,groups:d.groups.length,unit:d.unit,
    warnings:d.groups.flatMap(g=>[...g.warnings,...(g.fit?.warnings??[])].map(msg=>g.fungus+' / '+g.compound+' '+msg))}));
}

export async function main([kind,out,...args]){
  if(!out||!['template','demo','review','fit'].includes(kind))
    throw Error('用法 diameter.mjs template|demo 输出.xlsx 或 review|fit 输出.xlsx 输入.xlsx 。拟合另需 --method=linear|sigmoid。');
  const input=['review','fit'].includes(kind)?args.shift():null;
  const options={};
  for(const a of args){
    const m=a.match(/^--(rows|blocks|group|digits|method)=(.+)$/);
    const k=m?m[1]:a==='--plots'?'plots':'';
    const valid=kind==='fit'?['group','method','digits','plots']:kind==='review'?[]:['rows','blocks'];
    if(!valid.includes(k)||Object.hasOwn(options,k))throw Error('不支持或重复的选项 '+a);
    options[k]=m?m[2]:true;
  }
  if(!['review','fit'].includes(kind))return publishDiameter(out,sample(Number(options.blocks??2),Number(options.rows??24),kind==='demo'),kind);
  if(!input||!/\.xlsx$/i.test(input))throw Error('请选择一份直径录入或核对工作簿。');
  const workbook=await open(input);
  if(workbook.worksheets.items.some(s=>s.name==='百分数录入')){
    const {parseRates,publishRates}=await import('./editor.mjs');
    const data=parseRates(workbook,path.basename(input));
    data.digits=Number(options.digits??3);
    data.capacity=Math.max(6,...data.groups.map(g=>g.rows.length));
    if(options.group!=null)data.selection=Number(options.group);
    if(options.method)data.method=options.method;
    await publishRates(out,data,kind);
  }else{
    const d=parseDiameter(workbook);
    if(kind==='fit')selectAndFit(d,options.method,options.group==null?null:Number(options.group));
    await publishDiameter(out,d,kind,Number(options.digits??3));
  }
  if(options.plots){
    const {fromFiles}=await import('./plots.mjs');
    await fromFiles(out.slice(0,-5)+'-figures',['ec50='+out,'--direction=both','--digits='+(options.digits??3)]);
  }
}
if(process.argv[1]&&path.resolve(process.argv[1])===fileURLToPath(import.meta.url)){
  main(process.argv.slice(2)).catch(e=>{console.error(e.stack?.slice(-1600)||String(e));process.exitCode=1;});
}


// Static fit coefficients are snapshots. Suppress every published estimate when
// any source row or method changes, including an added row in an unused block.
function snapshotRows(d){
  const rows=[];
  for(const b of d.blocks){
    const meas=new Map(b.lines.map(r=>[r.row,r]));
    rows.push({row:b.k,values:['真菌名称',b.fungus,'初始直径',b.initial],len:4});
    rows.push({row:b.k+1,values:['CK','直径（mm）',...b.ck],len:8});
    for(let row=b.k+3;row<b.k+3+b.count;row++){
      const r=meas.get(row);
      rows.push({row,values:r?[r.compound,r.concentration,...r.diameters]:Array(8).fill(null),len:8});
    }
  }
  return rows;
}
export function checkDiameterReport(workbook,d){
  const model=workbook.worksheets.items.find(s=>s.name===MODEL);
  const report=workbook.worksheets.items.find(s=>s.name===FIT);
  if(!report||!model)throw Error('请先选择拟合方法并完成直径表拟合。');
  try{
    checkRow(model,2,5,[d.unit,modeLabel(d.method)]);
    const snapshot=snapshotRows(d);
    for(const [i,r] of snapshot.entries())checkRow(model,1,i+10+d.groups.length,[r.row,...r.values]);
    for(const [i,g] of d.groups.entries()){
      const f=fit(g.rows.map(r=>[r.concentration,...r.rates]),d.method,6);
      checkRow(model,1,i+8,[g.fungus,g.compound,f.n,f.ec50??'n.a.',f.lower??'n.a.',f.upper??'n.a.',f.r2??'n.a.']);
    }
  }catch{
    throw Error('当前直径或单位与拟合底稿不符，需重新拟合后再导入。');
  }
}

function reportSheet(s,model,d,digits){
  const first=10+d.groups.length,rows=snapshotRows(d),end=first+rows.length-1;
  const fmt='0.'+'0'.repeat(digits),curved=d.method==='sigmoid';
  sheetTitle(model,'拟合参数与原始读数快照',[15,15,14,15,13,12,13,34,44,14],end,d.demo);
  grid(model,'B5:E5').values=[['单位和方法',d.unit,modeLabel(d.method),'输入状态']];
  const source="'"+DIAMETER+"'!";
  formula(model,'F5','IF(AND(EXACT(C5,'+source+'C5),EXACT(D5,'+source+'J3),SUM(K'+first+':K'+end+')=0),"有效","需重新拟合")','有效');
  note(model,'H5','保留本次拟合输入。改动后请用工作台重新拟合。');
  heading(model,7,['真菌','编号','观测数','EC50','95% 下限','95% 上限','R²',curved?'拟合方法':'回归方程','复核提示']);
  const last=7+d.groups.length;
  scale(model,'E8:G'+last,fmt);scale(model,'H8:H'+last,'0.0000');
  grid(model,'B8:J'+last).values=d.groups.map(g=>{
    const f=g.fit;
    return [g.fungus,g.compound,f.n,...[f.ec50,f.lower,f.upper,f.r2].map(v=>v??'n.a.'),f.equation??'4PL (absolute 50%)',warnings(g)||'无'];
  });
  grid(model,'J8:J'+last).format.wrapText=true;
  heading(model,first-1,['源行','原 B 列','原 C 列','原 D 列','原 E 列','原 F 列','原 G 列','原 H 列','原 I 列','变动行']);
  grid(model,'B'+first+':J'+end).values=rows.map(r=>[r.row,...Array.from({length:8},(_,j)=>r.values[j]??null)]);
  grid(model,'K'+first+':K'+end).formulas=rows.map(({row,values,len},i)=>{
    const t=first+i;
    const a=source+'B'+row+':'+col(len)+row;
    if(!values.some(present))return ['=IF(COUNTA('+a+')=0,0,1)'];
    const rules=['COUNTA('+a+')=COUNTA(C'+t+':'+col(len+1)+t+')'];
    for(let j=0;j<len;j++){
      const ref=source+col(j+1)+row;
      const test=col(j+2)+t;
      rules.push(blank(values[j])?'COUNTA('+ref+')=0':typeof values[j]==='string'?'EXACT('+test+','+ref+')':'AND(COUNT('+ref+')=1,'+ref+'='+test+')');
    }
    return ['=IF(AND('+rules.join(',')+'),0,1)'];
  });
  if(model.cache)rows.forEach((r,i)=>model.cache('K'+(first+i),0));
  grid(model,'K'+first+':K'+end).conditionalFormats.addCustom('=K'+first+'>0',alert);
  model.freezePanes.freezeRows(5);
  sheetTitle(s,'EC50 '+(curved?'S 型四参数拟合':'直线回归')+'结果',[15,15,15,34,27,11,42],last+2,d.demo);
  note(s,'B5',curved?'按每个重复拟合。估计绝对抑制率 50% 对应的浓度，95% 区间按对数浓度的 Delta 法计算。':
    'X = log10（浓度数值），Y = 10 × 抑制率小数。50% 对应 Y = 5，按均值置信带反演 95% 区间。');
  note(s,'B6','同区使用同一 CK 均值。区间以该对照为条件，未另计 CK 估计误差。改动读数后须重新拟合。');
  heading(s,7,reportLabels(d));
  scale(s,'D8:D'+last,fmt);
  scale(s,'G8:G'+last,'0.0000');
  grid(s,'E8:E'+last).format.horizontalAlignment='center';
  grid(model,'I8:I'+last).format.horizontalAlignment='center';
  grid(s,'F8:F'+last).format.horizontalAlignment='right';
  grid(s,'C8:C'+last).format.font=font(ink,true);
  grid(s,'B8:H'+last).format.borders={insideHorizontal:{style:'thin',color:line}};
  grid(s,'H8:H'+last).format.wrapText=true;
  rangeStyle(s,'D8:D'+last,'#EAF5F1',font(teal,true));
  const ref="'"+MODEL+"'!";
  d.groups.forEach((g,i)=>{
    const r=i+8,f=g.fit,warning=warnings(g);
    const height=Math.max(26,18*(Math.ceil(warning.length/18)+1));
    grid(s,'B'+r).format.rowHeight=height;grid(model,'B'+r).format.rowHeight=height;
    const valid=ref+'$F$5="有效"';
    function put(c,expr,value){
      formula(s,c+r,'IF('+valid+','+expr+',"'+(c==='H'?'需重新拟合':'n.a.')+'")',value);
    }
    put('B',ref+'B'+r,g.fungus);
    put('C',ref+'C'+r,g.compound);
    put('D',ref+'E'+r,f.ec50??'n.a.');
    put('E',ref+'I'+r,f.equation??'4PL (absolute 50%)');
    const lo=ref+'F'+r,hi=ref+'G'+r;
    put('F','IF(COUNT('+lo+','+hi+')=2,TEXT('+lo+',"'+fmt+'")&" - "&TEXT('+hi+',"'+fmt+'"),"n.a.")',interval(f,digits));
    put('G',ref+'H'+r,f.r2??'n.a.');
    put('H','IF('+ref+'J'+r+'="无","",'+ref+'J'+r+')',warning);
  });
  grid(s,'H8:H'+last).conditionalFormats.addCustom('=H8<>""',alert);
  if(last>16)s.freezePanes.freezeRows(7);
}
