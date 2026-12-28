// XLSX frontend for descriptive summaries of completed measurements.
import fs from 'node:fs/promises';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
import {spreadsheet} from './runtime.mjs';
import {analyze} from './statistics.mjs';
import {createBlank,demoData,fromOriginal,readBlocks,simpleBook,verifySimple,previewSimple} from './simple.mjs';

export const {Workbook,SpreadsheetFile,FileBlob,backend='artifact'}=await spreadsheet();
const CK='对照记录', TX='处理记录', OUT='论文结果', GUIDE='填写说明';
const kinds=['体外抑制','活体抑制','孢子萌发','孢子生长','摇菌','其他'];
const ch=['组号','类型','对象','指标','读数单位','共同扣除值','CK 1','CK 2','CK 3','总数 1','总数 2','总数 3'];
const th=['组号','化合物','浓度','浓度单位','处理 1','处理 2','处理 3','总数 1','总数 2','总数 3'];
const oh=['化合物','浓度','浓度单位','对象','类型','指标（单位）','组号','CK n','处理 n','抑制率 ± SD (%)','复核提示'];
const blank=x=>x==null||x==='';
const any=row=>row.some(x=>!blank(x));
const addr=(s,a)=>s.getRange(a);
const put=(s,a,v)=>{addr(s,a).values=[[v]]};
const ink='#153549',teal='#07645E',muted='#486578',edge='#BDD3DB',accent='#FFF2CD',blue='#194F89';
const font=(size=10,color=ink,bold=false)=>({name:'Helvetica Neue',size,color,bold});
const titles=[OUT,CK,TX,GUIDE];
const fnums='0.0000', pct='0.00%';
const col=n=>n<=26?String.fromCharCode(n+64):'A'+String.fromCharCode(n+38);
const rows=(n,fn)=>Array.from({length:n},(_,i)=>fn(i+8));
function layout(s,title,widths,sz,lines){
  const end=col(widths.length+1),last=Math.max(8,sz+7);
  s.showGridLines=false;
  const all=addr(s,`A1:${end}${last}`);
  all.format.font=font();
  all.format.verticalAlignment='center';
  all.format.rowHeight=21;
  addr(s,'A1').format.columnWidth=2;
  widths.forEach((w,i)=>s.getCell(0,i+1).format.columnWidth=w);
  put(s,'B2',title);
  addr(s,'B2').format.font=font(14,ink,true);
  addr(s,`B2:${end}2`).format.borders={bottom:{style:'thin',color:edge}};
  put(s,'B3',s.name);
  addr(s,'B3').format.font=font(10,teal,true);
  [8,28,16,6].forEach((h,i)=>s.getCell(i,1).format.rowHeight=h);
  lines.forEach((t,i)=>{put(s,'B'+(5+i),t);s.getCell(4+i,1).format.font=font(10,i?muted:ink,!i);});
  return end;
}
function header(s,list,last,key,freeze){
  const end=col(list.length+1), h=addr(s,`B7:${end}7`);
  h.values=[list];
  if(key){
    const table=s.tables.add(`B7:${end}${last}`,true,key);
    table.showFilterButton=true;
    table.showBandedRows=false;
    table.style='TableStyleLight1';
  }
  h.format.fill=ink;
  h.format.font=font(10,'#FFFFFF',true);
  h.format.rowHeight=29;
  h.format.horizontalAlignment='center';
  h.format.wrapText=true;
  h.format.borders={insideVertical:{style:'thin',color:'#FFFFFF'}};
  marker(s,7);
  const body=addr(s,`B8:${end}${last}`);
  body.format.borders={insideHorizontal:{style:'thin',color:'#DFE9EC'}};
  body.format.rowHeight=24;
  if(last>22||key){s.freezePanes.freezeRows(7);s.freezePanes.freezeColumns(freeze);}
}
function marker(s,r){put(s,'A'+r,'x');addr(s,'A'+r).format.font=font(10,'#B8CECF');}
function inputs(s,range){
  const a=addr(s,range);
  a.format.fill=accent;a.format.font=font(10,blue);
  a.format.borders={insideVertical:{style:'thin',color:'#FFFFFF'},insideHorizontal:{style:'thin',color:'#FFFFFF'}};
}
function align(s,range,fmt){
  const a=addr(s,range);
  a.format.horizontalAlignment='right';
  if(fmt)a.setNumberFormat(fmt);
}
function warn(s,r,test){
  addr(s,r).conditionalFormats.addCustom(test,{fill:'#FCE6DD',font:{color:'#8C2B16',bold:true}});
}
function validate(s,r,type='decimal'){
  s.dataValidations.add({range:r,rule:{type,operator:'greaterThanOrEqual',formula1:type==='whole'?1:0}});
}
function formulaBlock(s,start,end,n,fn){
  addr(s,`${start}8:${end}${7+n}`).formulas=rows(n,fn);
}
function writeInputs(s,data,ncols){
  if(data.length)s.getRangeByIndexes(7,1,data.length,ncols).values=data;
}
// Ordered predicates make the first missing prerequisite visible.
function diagnosis(tests,success='"有效"'){
  return tests.reduceRight((v,[cond,txt])=>`IF(${cond},"${txt}",${v})`,success);
}
function validateReadings(r,m,d,u,b){
  const x=[...m].map(k=>k+r),y=[...d].map(k=>k+r),a=x[0]+':'+x[2],bnd=y[0]+':'+y[2];
  const bad=x.map((v,i)=>`OR(COUNT(${v})<>COUNT(${y[i]}),${v}>${y[i]},${v}<>INT(${v}),${y[i]}<>INT(${y[i]}))`).join(',');
  return [
    [`COUNT(${a})<>COUNTA(${a})`,'读数须为数字'],
    [`COUNT(${a})<2`,'至少填两次'],
    [`MIN(${a})<0`,'读数为负'],
    [`AND(OR(${u}="计数比",${u}="%"),${b}>0)`,'比例不能扣除'],
    [`AND(${u}="%",MAX(${a})>1)`,'请用百分号'],
    [`AND(${u}<>"计数比",COUNTA(${bnd})>0)`,'请清空总数'],
    [`AND(${u}="计数比",OR(COUNT(${bnd})<>COUNTA(${bnd}),MIN(${bnd})<=0))`,'总数须为正数'],
    [`AND(${u}="计数比",OR(${bad}))`,'核对逐次计数'],
    [`MIN(${a})<${b}`,'低于扣除值']
  ];
}
function converted(r,m,d,u,b,status){
  return [...m].map((c,i)=>`=IF(OR(${status}<>"有效",COUNT(${c}${r})=0),"",IF(${u}="计数比",${c}${r}/${d[i]}${r},${c}${r}-${b}))`);
}
function summary(a,b){
  return [`=IF(COUNT(${a}:${b})<2,"",COUNT(${a}:${b}))`,`=IF(COUNT(${a}:${b})<2,"",AVERAGE(${a}:${b}))`,`=IF(COUNT(${a}:${b})<2,"",STDEV(${a}:${b}))`];
}
function controlFormula(r,ce){
  const status=diagnosis([
    [`COUNTA(B${r}:M${r})=0`,''],
    [`OR(TRIM(B${r})="",TRIM(C${r})="",TRIM(D${r})="",TRIM(E${r})="",TRIM(F${r})="")`,'请填齐组信息'],
    [`COUNTIF($B$8:$B$${ce},B${r})<>1`,'组号重复'],
    [`NOT(OR(${kinds.map(k=>`C${r}="${k}"`).join(',')}))`,'核对类型'],
    [`OR(COUNT(G${r})<>COUNTA(G${r}),G${r}<0)`,'核对扣除值'],
    ...validateReadings(r,'HIJ','KLM','F'+r,'G'+r),
    [`MAX(H${r}:J${r})<=G${r}`,'CK 均值须为正']
  ]);
  return ['='+status,...converted(r,'HIJ','KLM','F'+r,'G'+r,'N'+r),...summary('O'+r,'Q'+r)];
}

function treatmentFormula(r,ce,te){
  const ids=`'${CK}'!$B$8:$B$${ce}`;
  const link=c=>`INDEX('${CK}'!$${c}$8:$${c}$${ce},L${r})`;
  const ready=`L${r}=""`;
  const status=diagnosis([
    [`COUNTA(B${r}:K${r})=0`,''],
    [`OR(TRIM(B${r})="",TRIM(C${r})="")`,'缺组号或名称'],
    [ready,'核对 CK 组号'],
    [`O${r}=""`,'核对 CK 读数'],
    [`OR(COUNT(D${r})<>COUNTA(D${r}),D${r}<0,COUNTA(D${r})<>COUNTA(E${r}))`,'核对浓度和单位'],
    [`COUNTIFS($B$8:$B$${te},B${r},$C$8:$C$${te},C${r},$D$8:$D$${te},D${r},$E$8:$E$${te},E${r})>1`,'核对重复行'],
    ...validateReadings(r,'FGH','IJK','M'+r,'N'+r)
  ]);
  const [n,mean,sd]=summary('Q'+r,'S'+r);
  const [,avg,sdRate]=summary('T'+r,'V'+r);
  return [
    `=IF(OR(B${r}="",COUNTIF(${ids},B${r})<>1),"",MATCH(B${r},${ids},0))`,
    `=IF(${ready},"",${link('F')})`,
    `=IF(${ready},"",SUM(${link('G')}))`,
    `=IF(${ready},"",IF(${link('N')}="有效",${link('S')},""))`,
    '='+status,...converted(r,'FGH','IJK','M'+r,'N'+r,'P'+r),
    ...[...'QRS'].map(c=>`=IF(COUNT(${c}${r})=0,"",($O${r}-${c}${r})/$O${r})`),
    n,mean,sd,avg,sdRate,
    `=IF(P${r}="","",IF(P${r}="有效",TEXT(Z${r}*100,"0.00")&" ± "&TEXT(AA${r}*100,"0.00"),"n.a."))`,
    `=IF(P${r}<>"有效",P${r},IF(MIN(T${r}:V${r})<0,IF(COUNT(D${r})=0,"负值，缺浓度","含负值"),IF(COUNT(D${r})=0,"未填浓度","")))`
  ];
}
function outputFormula(r,ce){
  const ref=c=>`'${TX}'!${c}${r}`;
  const link=c=>`INDEX('${CK}'!$${c}$8:$${c}$${ce},${ref('L')})`;
  const raw=c=>`=IF(COUNTA(${ref(c)})=0,"",${ref(c)})`;
  const valid=expr=>`=IF(${ref('P')}="有效",${expr},"")`;
  const units=`IF(${ref('M')}="计数比","%",${ref('M')})`;
  return [raw('C'),raw('D'),raw('E'),valid(link('D')),valid(link('C')),
    valid(`${link('E')}&"（"&${units}&"）"`),raw('B'),valid(link('R')),
    '='+ref('W'),'='+ref('AB'),'='+ref('AC')];
}
function guide(s,source,cn,tn){
  const notes=[
    ['填写顺序', '在“对照记录”登记 CK，再到“处理记录”输入同组化合物。结果页自动更新。'],
    ['组号', '每个对象、指标、批次、时间点和对照条件单独编号。共用 CK 的处理填同一个组号。'],
    ['编号格式', '用英文字母开头，后接字母、数字、短横线或下划线，最多 24 位。组号不区分大小写。'],
    ['重复读数', '各填 2 或 3 个独立重复。缺测留空，实测为零填 0。同一样本的多次测量先汇总成一个读数。'],
    ['浓度', '按原记录分别填数值和单位。同一组号、化合物、浓度及单位只占一行。缺浓度时两格均留空。'],
    ['怎样选择读数单位',null],
    ['体外或活体抑制', '菌落直径、病斑直径等直接填实测值及单位。共同扣除值默认为 0，填入后从两组每个读数中扣除。'],
    ['孢子萌发', '用“计数比”时，读数填萌发数，总数按相同编号逐次填入。每次先求比例，再对各重复等权统计。'],
    ['已有百分率', '读数单位填 %，填 80% 或 0.8。按 0–1 的比例存储。百分率和计数比均不扣除基线。'],
    ['孢子生长或摇菌', '可填长度、质量、吸光度等连续读数及其单位。仅“计数比”用到总数列。'],
    ['抑制率的统计口径',null],
    ['适用条件', '指标须随生长或病害程度增加而增大。若结果已是抑制率，不能再次套用本表。'],
    ['每次抑制率', '（CK 有效读数均值 − 单次处理有效读数）÷ CK 有效读数均值。CK 均值须大于 0。'],
    ['论文结果', '取逐次抑制率的均值和样本标准差（n − 1）。两者同乘 100，展示时保留两位小数。'],
    ['变异来源', 'SD 反映同一 CK 均值下各处理重复的离散程度，不含估计 CK 均值的不确定性。'],
    ['复核', '负值原样保留。n.a. 表示无法计算，先检查对应行的提示。处理记录右侧列出逐次结果与数值列。'],
    ['交给技能汇总', '保存副本后提交填好的文件。技能重新校验原始值，生成可复制表格。请勿修改表头或在输入区粘贴公式。'],
    ['表格范围', `本表含 ${cn} 行 CK 和 ${tn} 行处理。需要增加行数时可让技能生成更大模板。`],
    ['数据来源',source]
  ];
  layout(s,'如何填写与核对抑制率',[26,112],notes.length+2,[]);
  notes.forEach(([a,b],i)=>{
    const r=i+5,row=addr(s,`B${r}:C${r}`);
    row.values=[[a,b]];
    addr(s,'B'+r).format.font=font(10,teal,true);
    if(!b){marker(s,r);row.format.fill='#D9ECEB';row.format.rowHeight=24;}
    else {row.format.wrapText=true;row.format.rowHeight=31;row.format.borders={bottom:{style:'thin',color:'#DBE6E9'}};}
  });
}
function build(data,cn,tn,summary){
  const w=Workbook.create({defaultFont:'Helvetica Neue'});
  w.calculationSettings={...w.calculationSettings,mode:'auto'};
  const [o,c,t,g]=titles.map(k=>w.worksheets.add(k));
  const ce=cn+7,te=tn+7;
  const src=data.source, title=data.mode==='demo'?'抗真菌抑制率统计示例（模拟数据）':data.mode==='legacy'?'抗真菌抑制率复算（原表样例）':'抗真菌抑制率汇总';
  layout(o,title,[17,10,12,16,14,23,13,8,9,22,19],tn,[
    data.mode==='template'?'先填“对照记录”，再填“处理记录”。每组填 2 或 3 个独立重复，结果会按组号匹配。':
      data.mode==='legacy'?'原表未标明对象、读数单位和浓度。请在对应记录中补全后再用于正文。':'每行对应一个处理条件。组号标识共用同一 CK 的记录。',
    '均值 ± 样本标准差，均按百分数尺度显示。SD 取自处理重复，负值保留。复制到论文时请选择“粘贴为值”。'
  ]);
  header(o,oh,te,null,2);
  for(const col of ['D','L'])addr(o,col+'8:'+col+te).format.horizontalAlignment='center';
  align(o,`C8:C${te}`);align(o,`I8:K${te}`);
  addr(o,`K8:K${te}`).format.fill='#E1F2F0';addr(o,`K8:K${te}`).format.font=font(10,teal,true);
  addr(o,`K8:K${te}`).format.borders={insideHorizontal:{style:'thin',color:'#FFFFFF'}};
  warn(o,`L8:L${te}`,'=L8<>""');
  warn(o,`K8:K${te}`,'=K8="n.a."');
  layout(c,'CK 对照与原始读数',[15,16,17,18,14,15,11,11,11,12,12,12,20,14,14,14,9,14,14],cn,[
    '每组 CK 填一行。相同条件下的多个处理共用组号。共同扣除值留空按 0 计。',
    src
  ]);
  header(c,[...ch,'录入检查','有效值 1','有效值 2','有效值 3','CK n','CK 均值','CK SD'],ce,'CKRecords',2);
  inputs(c,`B8:M${ce}`);align(c,`G8:M${ce}`);align(c,`O8:Q${ce}`,fnums);align(c,`R8:R${ce}`);align(c,`S8:T${ce}`,fnums);
  addr(c,`N8:N${ce}`).format.horizontalAlignment='center';
  addr(c,`B8:B${ce}`).setNumberFormat('@');
  addr(c,`C8:C${ce}`).dataValidation={rule:{type:'list',values:kinds}};
  validate(c,`G8:J${ce}`);validate(c,`K8:M${ce}`,'whole');
  warn(c,`N8:N${ce}`,'=AND(N8<>"",N8<>"有效")');
  layout(t,'化合物处理与逐次抑制率',[15,17,11,15,12,12,12,12,12,12,13,15,15,14,20,14,14,14,15,15,15,12,15,14,16,16,23,20],tn,[
    '按组号关联 CK。每个化合物和浓度填一行。两次重复时，第三格留空。仅计数比需要填写对应总数。',
    src
  ]);
  header(t,[...th,'CK 序号','读数单位','共同扣除值','CK 均值','录入检查','有效值 1','有效值 2','有效值 3','抑制率 1','抑制率 2','抑制率 3','处理 n','处理均值','处理 SD','平均抑制率','抑制率 SD','均值 ± SD (%)','复核提示'],te,'Treatments',3);
  inputs(t,`B8:K${te}`);align(t,`D8:D${te}`);align(t,`F8:L${te}`);align(t,`N8:O${te}`,fnums);
  align(t,`Q8:S${te}`,fnums);align(t,`T8:V${te}`,pct);align(t,`W8:W${te}`);align(t,`X8:Y${te}`,fnums);
  align(t,`Z8:AA${te}`,pct);align(t,`AB8:AB${te}`);
  for(const col of ['E','M','P','AC'])addr(t,col+'8:'+col+te).format.horizontalAlignment='center';
  addr(t,`B8:C${te}`).setNumberFormat('@');
  validate(t,`D8:D${te}`);validate(t,`F8:H${te}`);validate(t,`I8:K${te}`,'whole');
  warn(t,`P8:P${te}`,'=AND(P8<>"",P8<>"有效")');
  warn(t,`T8:V${te}`,'=AND(T8<>"",T8<0)');
  warn(t,`AC8:AC${te}`,'=AC8<>""');
  writeInputs(c,data.c,12);writeInputs(t,data.t,10);
  formulaBlock(c,'N','T',cn,r=>controlFormula(r,ce));
  formulaBlock(t,'L','AC',tn,r=>treatmentFormula(r,ce,te));
  formulaBlock(o,'B','L',tn,r=>outputFormula(r,ce));
  guide(g,src,cn,tn);
  w.cacheDetailed?.(summary);
  w.recalculate();
  return w;
}

function demo(){
  const c=[
    ['A01','体外抑制','样本甲','菌落直径','mm',5,44,45,46],
    ['B01','活体抑制','样本乙','病斑直径','mm',null,12,14],
    ['C01','孢子萌发','样本丙','萌发率','计数比',null,80,45,null,100,50],
    ['D01','孢子生长','样本丁','芽管长度','μm',null,18,20,22],
    ['E01','摇菌','样本戊','吸光度','OD',0.1,0.89,0.91],
    ['F01','孢子萌发','样本己','萌发率','%',null,0.8,null,0.9]
  ];
  const t=[
    ['A01','示例 01',10,'mg/L',24,25,26],['A01','示例 02',10,'mg/L',5,5],
    ['B01','示例 03',20,'mg/L',4,5],['C01','示例 04',10,'mg/L',40,25,null,100,50],
    ['D01','示例 05',5,'mg/L',19,21],['E01','示例 06',1,'mg/L',0.51,0.49,0.5],
    ['F01','示例 07',10,'mg/L',0.4,null,0.45]
  ];
  const pad=n=>a=>Array.from({length:n},(_,i)=>a[i]??null);
  return {c:c.map(pad(12)),t:t.map(pad(10)),mode:'demo',source:'数据来源为模拟示例，仅演示填写和复算。计数比与百分率的有效值均按 0–1 比例显示。'};
}
export async function open(file){return SpreadsheetFile.importXlsx(await FileBlob.load(file));}
function records(s,h){
  const head=s.getRangeByIndexes(6,1,1,h.length).values[0];
  if(h.some((label,i)=>label!==head[i])) throw Error(s.name+'第 7 行表头不匹配，请使用本技能的完整模板。');
  const last=lastRow(s);
  if(last<8)return [];
  const input=s.getRangeByIndexes(7,1,last-7,h.length);
  for(const [i,line] of input.formulas.entries())if(line.some(Boolean))throw Error(s.name+'第 '+(i+8)+' 行含公式，请在输入区粘贴数值。');
  const a=input.values;
  while(a.length&&!any(a.at(-1)))a.pop();
  return a;
}
function lastRow(s){
  const address=s.getUsedRange(true)?.address||'A1';
  const n=Number(address.match(/\d+$/)?.[0]);
  if(!n||n>10000)throw Error('请检查表格使用范围或分批提交。');
  return n;
}
function legacy(w,src){
  if(w.worksheets.items.length!==1)throw Error('旧版仅支持单表，请单独提交目标表。');
  const s=w.worksheets.getItemAt(0);
  if(addr(s,'B5').values[0][0]!=='CK'||!String(addr(s,'B3').values[0][0]).includes('化合物'))throw Error('未找到原版表头及 B5 的 CK。');
  const last=lastRow(s),block=addr(s,`B5:E${last}`), vals=block.values, f=block.formulas;
  const mean=addr(s,`F5:F${last}`), output=mean.values,computed=mean.formulas;
  const t=[];let ended=false;
  for(let i=0;i<vals.length;i++){
    const [name,...nums]=vals[i];
    if(f[i].some(Boolean))throw Error('原表第 '+(i+5)+' 行输入区含公式。');
    if(!ended&&any(vals[i])&&!String(name).startsWith('抑制率算法')&&!blank(output[i][0])&&!computed[i][0])
      throw Error('原表 F'+(i+5)+' 覆盖了计算列，初筛读数请仅填 C 至 E 列。');
    if(i===0)continue;
    if(!any(vals[i])||String(name).startsWith('抑制率算法')){ended=true;continue;}
    if(ended){
      if(nums.some(x=>typeof x==='number'))throw Error('原表有不连续的数据行，请检查第 '+(i+5)+' 行。');
      continue;
    }
    if(name==='CK')throw Error('发现多个 CK，请分组填写新版表格。');
    t.push(['CK1',name,null,null,...nums,null,null,null]);
  }
  return {mode:'legacy',source:`原始读数取自 ${src} 的 ${s.name} B5:E${5+t.length}。未注明读数单位、对象与浓度。`,
    c:[['CK1','体外抑制','未注明','菌落直径','未注明',null,...vals[0].slice(1),null,null,null]],t};
}
export async function readData(file,mode){
  const w=await open(file),src=path.basename(file);
  const simple=readBlocks(w);
  if(simple)return simple;
  if(mode==='legacy'||(w.worksheets.items.length===1&&addr(w.worksheets.getItemAt(0),'B5').values[0][0]==='CK'))
    return fromOriginal(legacy(w,src));
  if(![CK,TX].every(name=>w.worksheets.items.some(s=>s.name===name)))throw Error('缺少对照记录或处理记录。原版单 CK 模板请使用 legacy。');
  const [c,t]=[CK,TX].map(k=>w.worksheets.getItem(k));
  const isDemo=String(addr(c,'B6').values[0][0]).includes('模拟示例');
  return {mode:isDemo?'demo':'analyze',source:`${isDemo?'模拟示例。':''}数据来源为 ${src} 中的对照记录和处理记录。`,c:records(c,ch),t:records(t,th)};
}
export function checked(data){
  if(data.mode==='template')return {results:[],controls:[],errors:[],warnings:[]};
  const a=analyze(data.c,data.t);
  if(a.errors.length)throw Error(a.errors.join('\n'));
  return a;
}
function compare(w,a){
  const [o,c,t]=titles.map(name=>w.worksheets.getItem(name));
  function test(s,key,x){
    const v=addr(s,key).values[0][0];
    if(blank(x)&&blank(v))return;
    if(typeof x==='number'&&typeof v==='number'&&Math.abs(x-v)<=1e-10*Math.max(1,Math.abs(x)))return;
    if(v!==x)throw Error(`复算不符 ${s.name}!${key} 应为 ${x}，实际为 ${v}`);
  }
  for(const x of a.controls){
    test(c,'N'+x.row,'有效');
    [...x.values,x.n,x.mean,x.sd].forEach((v,i)=>test(c,col(15+i)+x.row,v));
  }
  for(const x of a.results){
    const r=x.row;
    test(t,'P'+r,'有效');test(t,'O'+r,x.ck.mean);
    [...x.values,...x.rates,x.n,x.mean,x.sd,x.rate,x.rateSD].forEach((v,i)=>test(t,col(17+i)+r,v));
    test(o,'I'+r,x.ck.n);test(o,'J'+r,x.n);
    test(o,'C'+r,x.dose);test(o,'D'+r,x.doseUnit);test(o,'F'+r,x.ck.type);
    for(const [column,want] of [['B',x.compound],['E',x.ck.target],['H',x.id]]){
      const actual=String(addr(o,column+r).values[0][0]);
      if((column==='H'?actual.toUpperCase():actual)!==(column==='H'?want.toUpperCase():want))
        throw Error('请核对结果标识 '+column+r);
    }
    const k=String(addr(o,'K'+r).values[0][0]);
    const p=k.split(' ± ').map(Number);
    if(p.length!==2||p.some((v,i)=>!Number.isFinite(v)||Math.abs(v-100*[x.rate,x.rateSD][i])>0.0050001))throw Error(`请检查论文结果 K${r}，读到 ${k}`);
    if(x.negative&&!String(addr(o,'L'+r).values[0][0]).includes('负值'))throw Error('负值提示丢失');
  }
  if(!a.results.length)test(o,'K8','');
}
async function verify(w,a){
  if(w.worksheets.items.map(s=>s.name).join()!==titles.join())throw Error('缺少工作表或顺序错误');
  compare(w,a);
  for(const [name,start,end] of [[CK,'N','T'],[TX,'L','AC'],[OUT,'B','L']]){
    const s=w.worksheets.getItem(name),last=lastRow(s);
    for(const r of new Set([8,Math.ceil((last+8)/2),last])){
      if(addr(s,`${start}${r}:${end}${r}`).formulas[0].some(f=>!f))throw Error(name+'公式缺失 '+r);
    }
  }
  await checkErrors(w);
}
export async function checkErrors(w){
  const errors=await w.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#N/A|#NUM!|#NULL!|#SPILL!|#CALC!',options:{useRegex:true,maxResults:10}});
  if(/#(REF!|DIV\/0!|VALUE!|NAME\?|N\/A|NUM!|NULL!|SPILL!|CALC!)/.test(errors.ndjson))throw Error(errors.ndjson);
}
async function previews(w,dir){
  await fs.mkdir(dir,{recursive:true});
  for(const [name,range] of [[OUT,'A1:L15'],[CK,'A1:N14'],[TX,'A1:P15'],[TX,'P7:AC15'],[GUIDE,'A1:C23']]){
    const b=await w.render({sheetName:name,range,scale:1,format:'png'});
    await fs.writeFile(path.join(dir,name+range.split(':')[0]+'.png'),new Uint8Array(await b.arrayBuffer()));
    const inspected=await w.inspect({kind:'table',range:name+'!'+range,include:'values,formulas',tableMaxCols:20,tableMaxRows:15,maxChars:5000});
    await fs.writeFile(path.join(dir,name+range.split(':')[0]+'.txt'),inspected.ndjson);
  }
}
function asText(w,a){
  const s=w.worksheets.getItem(OUT);
  const lines=[oh.concat(['抑制率均值 (%)','样本 SD (百分点)'])];
  for(const x of a.results){
    const row=addr(s,`B${x.row}:L${x.row}`).values[0];
    lines.push([...row,(x.rate*100).toFixed(6),(x.rateSD*100).toFixed(6)]);
  }
  return '\uFEFF'+lines.map(x=>x.join('\t')).join('\r\n')+'\r\n';
}
async function main(args){
  const [command,out,input,...options]=args;
  const detailed=command==='detailed'||command==='detailed-demo';
  const mode=detailed?(command==='detailed'?'template':'demo'):command;
  if(!out||!['template','demo','legacy','analyze'].includes(mode)||!out.toLowerCase().endsWith('.xlsx')||(['legacy','analyze'].includes(mode)&&!input))throw Error('用法: node assay.mjs template 输出.xlsx [真菌数 每种化合物行数] 或 demo 输出.xlsx 或 analyze|legacy 输出.xlsx 输入.xlsx');
  const tsv=out.slice(0,-5)+'.tsv';
  for(const f of mode==='template'?[out]:[out,tsv])if(await fs.stat(f).catch(()=>null))throw Error('不会覆盖已有文件 '+f);
  const data=!detailed&&mode==='template'?createBlank(Number(input??6),Number(options[0]??10)):
    !detailed&&mode==='demo'?demoData():
    mode==='template'?{mode,c:[],t:[],source:'请填原始数值。百分率按 80% 或 0.8 填写。按计数统计时，读数单位填“计数比”，并填写逐次总数。'}:
    mode==='demo'?demo():await readData(input,mode);
  const simple=!!data.groups;
  const a=simple?{controls:data.empty?[]:data.groups,results:data.groups.flatMap(g=>g.rows),warnings:data.warnings}:checked(data);
  let w;
  if(simple){
    w=simpleBook(Workbook,data);
    verifySimple(w,data);
  }else{
    const [cn,tn]=mode==='template'?[Number(input??16),Number(options[0]??60)]:[data.c.length,data.t.length];
    if(![cn,tn].every(n=>Number.isInteger(n)&&n>0&&n<=2000))throw Error('每表行数为 1 至 2000，请检查或分批导出。');
    w=build(data,cn,tn,a);
    compare(w,a);
  }
  await fs.mkdir(path.dirname(out),{recursive:true});
  const temp=await fs.mkdtemp(path.join(path.dirname(out),'.assay-'));
  const file=path.join(temp,'result.xlsx');
  try{
    const x=await SpreadsheetFile.exportXlsx(w);
    await x.save(file);
    const saved=await open(file);
    let text;
    if(simple){
      text=verifySimple(saved,data);
      await checkErrors(saved);
      if(process.env.ASSAY_PREVIEW)await previewSimple(saved,data,process.env.ASSAY_PREVIEW);
    }else{
      await verify(saved,a);
      if(process.env.ASSAY_PREVIEW)await previews(saved,process.env.ASSAY_PREVIEW);
      if(a.results.length)text=asText(saved,a);
    }
    if(text)await fs.writeFile(tsv,text,{flag:'wx'});
    await fs.copyFile(file,out,1);
  }finally{
    for(const f of [file,file+'.inspect.ndjson'])await fs.unlink(f).catch(()=>{});
    await fs.rmdir(temp).catch(()=>{});
  }
  console.log(JSON.stringify({out,controls:a.controls.length,results:a.results.length,warnings:a.warnings}));
}
if(process.argv[1]&&path.resolve(process.argv[1])===fileURLToPath(import.meta.url)){
  const cli=process.argv.slice(2);
  const withPlots=cli.includes('--plots');
  const params=cli.filter(a=>a!=='--plots');
  main(params).then(async()=>{
    if(!withPlots||params[0]==='template'||params[0]==='detailed')return;
    const {fromFiles}=await import('./plots.mjs');
    await fromFiles(params[1].slice(0,-5)+'-figures',['assay='+params[1],'--direction=both']);
  }).catch(e=>{console.error(e.stack?.slice(-1800)||String(e));process.exitCode=1;});
}
