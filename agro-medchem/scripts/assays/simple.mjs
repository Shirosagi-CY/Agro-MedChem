// Single-sheet layout. The only grouping key is the local CK row.
import {label, summarize} from './statistics.mjs';
import fs from 'node:fs/promises';
import path from 'node:path';

const sheetName='实验记录', resultName='论文汇总';
const blank=x=>x==null||x==='';
const any=a=>a.some(v=>!blank(v));
const range=(s,address)=>s.getRange(address);
const put=(s,address,value)=>{range(s,address).values=[[value]];};
const get=(s,address)=>range(s,address).values[0][0];
const readingHeader=unit=>unit?'平行实验数据（'+unit+'）':'平行实验数据';
export function screenUnit(value){
  if(blank(value))return '';
  const unit=label(value,'读数单位');
  if(unit.length>24)throw Error('读数单位请控制在 24 个字符内。');
  return unit;
}
const pad=a=>Array.from({length:3},(_,i)=>blank(a[i])?null:a[i]);
const example=[
  ['真菌甲',[10,10,10],[['C1',4,6],['C2',2,3,4],['C3',0,0]]],
  ['真菌乙',[20],[['C2',8,10,12],['C1',4,6],['C4',12,13,14]]]
];

function measured(a,row,isCK=false){
  const v=pad(a);
  if(v.some(x=>x!==null&&(!Number.isFinite(x)||x<0)))
    throw Error('第 '+row+' 行的读数需为非负数，缺测留空。');
  const valid=v.filter(x=>x!==null);
  if(isCK&&valid.length===1)return {values:v,mean:valid[0]};
  if(valid.length<2)throw Error('第 '+row+(isCK?' 行请填写本区 CK。':' 行请填两次或三次读数。'));
  return summarize(v);
}
function nameOf(x,r){
  try{return label(x,'名称',true);}
  catch(e){throw Error('第 '+r+' 行'+e.message);}
}
function limits(count,n){
  if(!Number.isInteger(count)||!Number.isInteger(n)||count<1||count>100||n<1||count*(n+5)>10000)
    throw Error('请使用 1 至 100 个真菌区、每区至少 1 种化合物，工作表总行数不超过 10000。');
}
function createBlank(count,n){
  limits(count,n);
  return {groups:Array.from({length:count},()=>({name:null,values:[null,null,null],rows:[],size:n})),warnings:[],empty:true};
}
export function assemble(raw,demo=false){
  const groups=[],warnings=[],used=new Set();
  for(const [index,{name,ck,lines,at}] of raw.entries()){
    if(blank(name)&&!any(ck)&&!lines.length)continue;
    const title=blank(name)?'真菌 '+(index+1):nameOf(name,at-3);
    if(blank(name))warnings.push('第 '+at+' 行 CK 未注明真菌名，按区序标为“'+title+'”。');
    if(used.has(title))throw Error('真菌名重复，请区分“'+title+'”对应的两个记录区。');
    used.add(title);
    const {values,mean}=measured(ck,at,true);
    if(values.filter(x=>x!==null).length===1)warnings.push('第 '+at+' 行使用单次 CK 读数。');
    if(mean<=0)throw Error('第 '+at+' 行 CK 均值必须大于零。');
    const seen=new Set(), rows=[];
    for(const {data:[compound,...vals],line} of lines){
      const key=nameOf(compound,line);
      if(key.toUpperCase()==='CK'||seen.has(key))throw Error('第 '+line+' 行化合物名在本区重复或与 CK 重名。');
      seen.add(key);
      const x=measured(vals,line);
      const rates=summarize(x.values.map(v=>v===null?null:(mean-v)/mean));
      if(rates.values.some(v=>v!==null&&v<0))warnings.push('第 '+line+' 行 '+title+' / '+key+' 存在负抑制率，已保留。');
      rows.push({key,values:x.values,rates});
    }
    if(!rows.length)throw Error('第 '+at+' 行 CK 下没有化合物数据。');
    groups.push({name:title,values,mean,rows,size:rows.length});
  }
  if(!groups.length)throw Error('没有读到已填写的真菌记录区。');
  if(groups.length>100)throw Error('请分批处理，每批最多 100 个真菌区。');
  return {groups,warnings,demo};
}
export function demoData(){
  return assemble(example.map(([name,ck,items],i)=>({name,ck,at:5+i*8,
    lines:items.map((data,j)=>({data,line:6+i*8+j}))})),true);
}
export function fromOriginal(data){
  return assemble([{name:null,at:5,ck:data.c[0].slice(6,9),
    lines:data.t.map((a,i)=>({data:[a[1],...a.slice(4,7)],line:i+6}))}]);
}
export function readBlocks(w,rawOnly=false){
  const s=w.worksheets.getItemAt(0);
  if(get(s,'B2')!=='真菌名称')return null;
  if(w.worksheets.items.slice(1).some(a=>a.name!==resultName))
    throw Error('发现额外的工作表，请确认各表的 CK 和数据范围。');
  const last=Number(s.getUsedRange(true).address.match(/\d+$/)?.[0]);
  if(!last||last>10000)throw Error('请检查实验记录的使用范围。');
  const source=s.getRange('B1:I'+last), vals=source.values, formulas=source.formulas;
  const blocks=[];
  let unit='';
  for(let r=1;r<=last;r++){
    const row=vals[r-1].slice(0,4), b=row[0];
    if(formulas[r-1].slice(0,4).some(Boolean))throw Error('第 '+r+' 行的原始输入含公式，请粘贴数值。');
    if(b==='真菌名称'){
      if(vals[r]?.[0]!=='化合物名称'||vals[r+2]?.[0]!=='CK')
        throw Error('第 '+r+' 行真菌记录区缺少表头或本区 CK，请核对。');
      const header=String(vals[r][1]??''),match=header.match(/^平行实验数据（(.+)）$/u);
      if(header.startsWith('平行实验数据（')&&!match)throw Error('请核对 C'+(r+1)+' 的读数单位。');
      const current=screenUnit(match?.[1]);
      if(blocks.length&&current!==unit)throw Error('C'+(r+1)+' 的读数单位与首区不一致，请分表导入或核对原表。');
      unit=current;
      blocks.push({at:r+3,name:row[1],ck:vals[r+2].slice(1,4),lines:[]});
      continue;
    }
    const block=blocks.at(-1);
    if(block&&r>=block.at){
      // CK uses F for its mean. G:I may contain fixed captions in older templates.
      const end=r===block.at?5:8;
      for(let j=4;j<end;j++)if(!blank(vals[r-1][j])&&!formulas[r-1][j])
        throw Error('单元格 '+'BCDEFGHI'[j]+r+' 覆盖了计算列，初筛读数请仅填 C 至 E 列。');
    }
    if(!any(row))continue;
    if(!block)throw Error('第 '+r+' 行未归入真菌记录区。');
    if(r===block.at-2||r===block.at)continue;
    if(r<block.at||b==='CK'||b==='化合物名称')throw Error('第 '+r+' 行格式异常，无法确定对应的 CK。');
    block.lines.push({data:row,line:r});
  }
  const demo=String(get(s,'F2')).includes('模拟数据');
  return rawOnly?{blocks,demo,unit}:{...assemble(blocks,demo),unit};
}

const ink='#183C49',blue='#174E87',teal='#145D56',edge='#C5D4D9';
const font=(color=ink,bold=false)=>({name:'等线',size:11,color,bold});
function span(s,ref,text){
  range(s,ref).merge();
  if(text!=null)put(s,ref.split(':')[0],text);
}
function setup(s,widths,end){
  s.showGridLines=false;
  range(s,'A1').format.columnWidth=2;
  widths.forEach((x,i)=>s.getCell(0,i+1).format.columnWidth=x);
  const area=s.getRangeByIndexes(0,1,end,widths.length);
  area.format.font=font();
  area.format.horizontalAlignment='center';
  area.format.verticalAlignment='center';
  area.format.rowHeight=20;
  range(s,'B1').format.rowHeight=7;
}
function formulas(r,k){
  // Pin column F but keep the row relative when an entire block is copied.
  const ck='$F'+k,raw=`C${r}:E${r}`,rates=`F${r}:H${r}`;
  const single=[...'CDE'].map(c=>`=IF(OR(COUNT(${ck})=0,COUNT(${c}${r})=0,${c}${r}<0),"",(${ck}-${c}${r})/${ck})`);
  const text=`TEXT(AVERAGE(${rates})*100,"0.00")&" ± "&TEXT(STDEV(${rates})*100,"0.00")`;
  const value=`=IF(COUNTA(B${r}:E${r})=0,"",IF(TRIM(B${r})="","请填化合物名称",IF(COUNT(${ck})=0,"请核对本区 CK",IF(OR(COUNT(${raw})<>COUNTA(${raw}),MIN(${raw})<0),"请核对读数",IF(COUNT(${rates})<2,"请补足两次读数",${text})))))`;
  return [...single,value];
}
function writeBlock(s,g,k,info,unit){
  const top=k-3,h=k-2,first=k+1,last=k+g.size;
  const band=range(s,`B${top}:I${top}`);
  band.format.rowHeight=25;
  band.format.fill='#E2EFF1';
  band.format.font=font(ink,true);
  put(s,'B'+top,'真菌名称');
  span(s,`C${top}:E${top}`,g.name);
  const field=range(s,`C${top}:E${top}`);
  field.format.fill='#FFF2C9';field.format.font=font(blue,true);
  field.setNumberFormat('@');
  span(s,`F${top}:I${top}`,info);
  range(s,'F'+top).format.font=font('#496670');
  put(s,'B'+h,'化合物名称');
  span(s,`C${h}:E${h}`,readingHeader(unit));
  span(s,`F${h}:H${h}`,'单次抑制率');
  put(s,'I'+h,'最终结果（%）');
  range(s,`B${h}:I${h}`).format.font=font(ink,true);
  range(s,'B'+(k-1)).format.rowHeight=3;
  const area=range(s,`B${k}:I${last}`);
  area.format.borders={preset:'all',style:'thin',color:edge};
  for(const [p,q] of [['B','B'],['C','E'],['F','H'],['I','I']])
    range(s,`${p}${k}:${q}${last}`).format.borders={preset:'outside',style:'thin',color:'#77939C'};
  range(s,`B${k}:I${k}`).format.fill='#EDF5F6';
  range(s,`B${k}:I${k}`).format.font=font(ink,true);
  put(s,'B'+k,'CK');
  range(s,`C${k}:E${k}`).values=[g.values];
  const ck=`C${k}:E${k}`;
  range(s,'F'+k).formulas=[[`=IF(COUNTA(${ck})=0,"",IF(OR(B${k}<>"CK",COUNT(${ck})<1,COUNTA(${ck})<>COUNT(${ck}),MIN(${ck})<0,MAX(${ck})<=0),"核对 CK",AVERAGE(${ck})))`]];
  range(s,'F'+k).setNumberFormat('0.0000');
  span(s,`G${k}:H${k}`,null);
  range(s,'G'+k).formulas=[[`=IF(COUNT(${ck})=1,"← 单次 CK","← CK 平均值")`]];
  put(s,'I'+k,'均值 ± 标准差');
  range(s,`B${first}:B${last}`).setNumberFormat('@');
  range(s,`B${first}:E${last}`).format.font=font(blue);
  range(s,`C${k}:E${k}`).format.fill='#FFF7E0';
  range(s,`C${k}:E${k}`).format.font=font(blue,true);
  s.dataValidations.add({range:`C${k}:E${last}`,rule:{type:'decimal',operator:'greaterThanOrEqual',formula1:0}});
  if(g.rows.length)s.getRangeByIndexes(k,1,g.rows.length,4).values=g.rows.map(x=>[x.key,...x.values]);
  range(s,`F${first}:I${last}`).formulas=Array.from({length:g.size},(_,j)=>formulas(first+j,k));
  const rates=range(s,`F${first}:H${last}`);
  rates.setNumberFormat('0.00%');
  rates.format.font=font('#425962');
  const final=range(s,`I${first}:I${last}`);
  final.format.fill='#EFF8F4';final.format.font=font(teal,true);
  const warning={fill:'#FCE5DA',font:{bold:true,color:'#923419'}};
  rates.conditionalFormats.addCustom(`=AND(F${first}<>"",F${first}<0)`,warning);
  final.conditionalFormats.addCustom(`=OR(LEFT(I${first},1)="请",MIN(F${first}:H${first})<0)`,warning);
  range(s,'F'+k).conditionalFormats.addCustom(`=F${k}="核对 CK"`,warning);
  if(last<10000)range(s,'B'+(last+1)).format.rowHeight=12;
}

function writeReport(s,data){
  const {groups,keys}=data;
  setup(s,[22,...groups.map(g=>Math.min(50,Math.max(23,g.name.length*2+3)))],4+keys.length);
  put(s,'B2',data.demo?'抑制率（%，模拟数据）':'抑制率（%）');
  range(s,'B2').format.font=font(ink,true);
  put(s,'C2','均值 ± 样本标准差');
  if(groups.length>1)put(s,'D2','空白表示未测');
  const head=s.getRangeByIndexes(3,1,1,groups.length+1);
  head.values=[['化合物名称',...groups.map(g=>g.name)]];
  head.format.fill=ink;head.format.font=font('#FFFFFF',true);head.format.rowHeight=26;
  head.format.wrapText=true;
  const body=s.getRangeByIndexes(4,1,keys.length,groups.length+1);
  body.format.borders={insideHorizontal:{style:'thin',color:edge},bottom:{style:'thin',color:ink}};
  s.getRangeByIndexes(4,1,keys.length,1).values=keys.map(x=>[x]);
  groups.forEach((g,i)=>{
    const cells=s.getRangeByIndexes(4,2+i,keys.length,1);
    cells.formulas=keys.map((key,j)=>{
      const row=g.map.get(key);
      if(!row)return ['=""'];
      const src=`'${sheetName}'!`;
      return [`=IF(AND(${src}B${row}=$B${j+5},${src}C${g.k-3}=${column(i+3)}$4),${src}I${row},"请重新汇总")`];
    });
  });
  if(keys.length>15||groups.length>5){s.freezePanes.freezeRows(4);s.freezePanes.freezeColumns(2);}
}
function column(n){return n>26?column(Math.floor((n-1)/26))+column((n-1)%26+1):String.fromCharCode(n+64);}
export function simpleBook(Workbook,data){
  const w=Workbook.create({defaultFont:'等线'});
  w.calculationSettings={...w.calculationSettings,mode:'auto'};
  const s=w.worksheets.add(sheetName);
  const out=data.empty?null:w.worksheets.add(resultName);
  const len=data.groups.reduce((n,g)=>n+g.size+5,0);
  setup(s,[18,13,13,13,14,13,13,23],len);
  let k=5;
  const info=data.demo?'模拟数据。同种真菌的所有化合物共用这一行 CK。':'CK 填 1 至 3 个读数，化合物填 2 至 3 个。其余留空。';
  for(const g of data.groups){
    g.k=k;
    g.map=new Map(g.rows.map((x,i)=>[x.key,k+i+1]));
    writeBlock(s,g,k,info,data.unit);
    k+=g.size+5;
  }
  data.keys=[...new Set(data.groups.flatMap(g=>g.rows.map(x=>x.key)))];
  if(out)writeReport(out,data);
  w.cacheSimple?.(data);
  w.recalculate();
  return w;
}
export function verifySimple(w,data){
  const [s,out]=w.worksheets.items;
  if(s.name!==sheetName||(data.empty?!!out:out?.name!==resultName))throw Error('简表工作表异常');
  const check=(address,expected)=>{
    const actual=get(s,address);
    if((blank(expected)&&blank(actual))||actual===expected)return;
    if(typeof actual==='number'&&typeof expected==='number'&&Math.abs(actual-expected)<1e-10*Math.max(1,Math.abs(expected)))return;
    throw Error(`复核失败 ${address} 读到 ${actual}，应为 ${expected}`);
  };
  for(const g of data.groups){
    const k=g.k;
    check('B'+k,'CK');check('C'+(k-3),g.name);check('F'+k,g.mean);
    check('C'+(k-2),readingHeader(data.unit));
    check('G'+k,g.values.filter(x=>x!==null).length===1?'← 单次 CK':'← CK 平均值');
    const ff=range(s,`F${k+1}:I${k+g.size}`).formulas;
    if(ff.some(row=>row.some(v=>!v)||row.slice(0,3).some(v=>!v.includes('COUNT($F'+k+')'))))throw Error('请核对第 '+k+' 行的 CK 引用。');
    if(!g.rows.length)check('I'+(k+1),'');
    g.rows.forEach(({rates,key},i)=>{
      const r=k+i+1;
      check('B'+r,key);
      rates.values.forEach((v,j)=>check('FGH'[j]+r,v));
      const text=get(s,'I'+r);
      const nums=String(text).split(' ± ').map(Number);
      if(nums.length!==2||nums.some((v,j)=>!Number.isFinite(v)||Math.abs(v-100*[rates.mean,rates.sd][j])>0.0050001))
        throw Error('第 '+r+' 行抑制率与原始值复算不一致，读到 '+text);
    });
  }
  if(!out)return;
  const block=out.getRangeByIndexes(3,1,data.keys.length+1,data.groups.length+1).values;
  data.groups.forEach((g,i)=>{
    if(block[0][i+1]!==g.name)throw Error('请检查真菌名称。');
    data.keys.forEach((key,j)=>{
      const r=g.map.get(key),v=block[j+1][i+1];
      if(block[j+1][0]!==key||(r?get(s,'I'+r)!==v:!blank(v)))throw Error('汇总未对齐 '+g.name+' / '+key);
    });
  });
  return '\uFEFF'+block.map(row=>row.join('\t')).join('\r\n')+'\r\n';
}
export async function previewSimple(w,data,dir){
  await fs.mkdir(dir,{recursive:true});
  for(const [i,s] of w.worksheets.items.entries()){
    const box=i?`A1:${column(Math.max(4,Math.min(10,data.groups.length+2)))}${Math.min(25,data.keys.length+5)}`:
      'A1:I'+Math.min(34,data.groups.reduce((n,g)=>n+g.size+5,0));
    const image=await w.render({sheetName:s.name,range:box,scale:1.15,format:'png'});
    await fs.writeFile(path.join(dir,'sheet'+i+'.png'),new Uint8Array(await image.arrayBuffer()));
    const trace=await w.inspect({kind:'table',range:s.name+'!'+box,include:'values,formulas',tableMaxRows:34,tableMaxCols:10,maxChars:7000});
    await fs.writeFile(path.join(dir,'sheet'+i+'.txt'),trace.ndjson);
  }
}
export {createBlank};
