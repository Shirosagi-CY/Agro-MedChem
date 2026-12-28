// Read the metric exports only. Never infer chain identity from the order of atoms.
import fs from 'node:fs/promises';
import path from 'node:path';

const requireData=(ok,message)=>{if(!ok)throw Error(message)};
const maxRows=100000;
const specs={
  rmsf:['RMSF','各链残基 RMSF','Residue RMSF','RMSF (nm)'],
  rmsd:['RMSD','蛋白质与配体 RMSD','Protein and ligand RMSD','RMSD (nm)'],
  rg:['trend','回转半径','Radius of gyration','Rg (nm)'],
  hbond:['trend','氢键数','Protein-ligand hydrogen bonds','Hydrogen bonds'],
  sasa:['trend','溶剂可及表面积','Solvent-accessible surface area','SASA (nm²)']
};
const columns=[
  // Assign a shared color order by metric, then system. Labels distinguish fit frames.
  ['rmsd','protein','Protein',1],
  ['rmsd','ligand_global','Ligand (BB fit)',1],
  ['rmsd','ligand_internal','Ligand (self fit)'],
  ['rmsd','ligand_pose','Ligand (pocket fit)'],
  ['rmsd','ligand_dock','Ligand (dock ref.)'],
  ['rmsd','pocket_global','Pocket (BB fit)'],
  ['rmsd','pocket_local','Pocket (self fit)'],
  ['rg','Rg_Protein','Protein',1],
  ['rg','Rg_LIG','Ligand'],
  ['rg','Rg_Protein_LIG','Complex'],
  ['hbond','nHbond','Protein-LIG',1],
  ['hbond','nHbond_pocket','Pocket-LIG'],
  ['sasa','complex','Complex',1],
  ['sasa','protein_bound','Protein (bound)'],
  ['sasa','ligand_bound','Ligand (bound)'],
  ['sasa','protein_alone','Protein (alone)'],
  ['sasa','ligand_alone','Ligand (alone)']
];
async function exists(file){
  try{await fs.access(file);return true}catch(e){if(e.code==='ENOENT')return false;throw e}
}
async function read(file){
  requireData((await fs.stat(file)).size<=64*1024*1024,'单份 MD 表超过 64 MiB，请先按所需时间段导出。');
  return (await fs.readFile(file,'utf8')).replace(/^\uFEFF/,'');
}
function number(s,where,nullable=false){
  if(nullable&&s==='')return null;
  requireData(/^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i.test(s)&&Number.isFinite(+s),where+' 需要有限数值。');
  return +s;
}
function fields(line,sep){
  if(!line.includes('"'))return line.split(sep).map(s=>s.trim());
  const ans=[];
  let val='',quoted=false;
  for(let i=0;i<line.length;i++){
    const ch=line[i];
    if(ch==='"'){
      if(quoted&&line[i+1]==='"'){val+='"';i++}else quoted=!quoted;
    }else if(ch===sep&&!quoted){ans.push(val.trim());val=''}
    else val+=ch;
  }
  requireData(!quoted,'MD 表含未闭合引号或跨行字段。');
  return [...ans,val.trim()];
}
async function load(file){
  const lines=(await read(file)).replace(/[\r\n]+$/,'').split(/\r?\n/);
  const sep=lines[0].includes('\t')?'\t':',';
  const header=fields(lines[0],sep);
  requireData(header.every(Boolean)&&header.length===new Set(header).size&&header.length<=256,'请检查 MD 表的列名是否为空或重复。');
  requireData(lines.length>1&&lines.length<=maxRows+1,'MD 表只支持 1 至 '+maxRows+' 行数据。');
  const has=k=>header.includes(k);
  const rows=function*(keys){
    const positions=keys.map(k=>header.indexOf(k));
    for(let i=1;i<lines.length;i++){
      const cells=fields(lines[i],sep);
      requireData(cells.length===header.length,path.basename(file)+' 第 '+(i+1)+' 行列数不符。');
      yield positions.map(p=>p<0?'':cells[p]);
    }
  };
  return {has,rows,count:lines.length-1,source:path.basename(file)};
}
function unit(table,key,suffixes){
  const found=suffixes.filter(([ext])=>table.has(key+ext));
  requireData(found.length<=1,key+' 有多个单位，请只保留一种。');
  return found.length?{column:key+found[0][0],divisor:found[0][1]}:null;
}
const lengths=[['_nm',1],['_A',10]];
const byID=(a,b)=>(a<b?-1:a>b?1:0);
function residues(table,system){
  const data=unit(table,'RMSF',lengths);
  requireData(data&&table.has('chain')&&table.has('resid'),'RMSF 表需要 chain、resid 和 RMSF_A 或 RMSF_nm。');
  const insertion=['icode','insertion_code','inscode','iCode','ins_code'].find(table.has);
  const map=new Map();
  for(const [chain,raw,code,fit,group,atom,residue,s] of table.rows(['chain','resid',insertion,'fit','group','atom','residue',data.column])){
    if((fit&&fit!=='protein')||(group&&group!=='C_alpha')||(atom&&atom!=='CA'))continue;
    const m=/^(-?\d+)([a-zA-Z]?)$/.exec(raw);
    requireData(chain&&m&&Number.isSafeInteger(+m[1])&&/^[a-zA-Z]?$/.test(code)&&(!code||!m[2]||m[2]===code),
      '残基编号或插入码无效 '+chain+' / '+raw+' '+code);
    const id=+m[1],ins=code||m[2],key=JSON.stringify([chain,id,ins]);
    requireData(!map.has(key),'重复的 Cα 残基 '+chain+' / '+raw+ins);
    const v=number(s,data.column,true);
    requireData(v===null||v>=0,'RMSF 不能为负。');
    map.set(key,{key,chain,id,ins,residue,value:v===null?null:v/data.divisor});
  }
  requireData([...map.values()].some(r=>r.value!==null),'未找到蛋白质拟合后的有效 Cα 残基 RMSF。');
  system.residues=map;
  system.residueFile=table.source;
}
function timeseries(table,system,budget){
  const time=unit(table,'relative',[['_ps',1000],['_ns',1]])||unit(table,'time',[['_ps',1000],['_ns',1]]);
  requireData(time,'时间列需标注 relative_ps、relative_ns、time_ps 或 time_ns。');
  const keys=[];
  for(const [type,key] of columns){
    const field=unit(table,key,type==='sasa'?[['_nm2',1],['_A2',100]]:type==='hbond'?[['',1]]:lengths);
    if(!field)continue;
    requireData(!system.metrics.has(key),'同一体系的指标重复 '+field.column);
    const entry={...field,kind:type,clock:time.column.split('_')[0],source:table.source,values:new Map()};
    keys.push(entry);
    system.metrics.set(key,entry);
  }
  requireData(keys.length,'未找到支持的 RMSD、Rg、SASA 或 nHbond 指标，请核对列名和单位。');
  budget.remaining-=keys.length*table.count;
  requireData(budget.remaining>=0,'MD 表超过 300 万个指标值，请减少输入体系或时间范围。');
  let previous=-Infinity;
  for(const row of table.rows([time.column,...keys.map(v=>v.column)])){
    const t=number(row[0],time.column)/time.divisor;
    requireData(t>previous,'时间必须严格递增，存在重复或倒序的时间点 '+t+' ns。');
    previous=t;
    keys.forEach((key,i)=>{
      const value=number(row[i+1],key.column,true);
      requireData(value===null||value>=0&&(key.kind!=='hbond'||Number.isSafeInteger(value)),key.column+' 观测值无效。');
      key.values.set(t,value===null?null:value/key.divisor);
    });
  }
}
async function systemData(input,index,budget){
  const {name}=input;
  requireData(typeof name==='string'&&name.trim()&&!/[\r\n\t\\/]/.test(name),'请给出简短的体系名称。');
  const folder=(await fs.stat(input.path)).isDirectory();
  let dir=folder?input.path:path.dirname(input.path);
  if(folder&&await exists(path.join(dir,'metrics','timeseries.csv')))dir=path.join(dir,'metrics');
  const files=[];
  if(!folder)files.push(input.path);
  else{
    for(const file of ['residues.csv','rmsf.csv','timeseries.csv','sasa.csv']){
      if(file==='rmsf.csv'&&files.length)continue;
      const item=path.join(dir,file);
      if(await exists(item))files.push(item);
    }
  }
  requireData(files.length,name+' 未找到 MD 结果 CSV 文件。');
  const record=path.join(dir,'result.json'),manifest=path.join(dir,'..','manifest.json');
  let meta={};
  if(await exists(record))meta=JSON.parse(await read(record));
  else if(path.basename(path.dirname(path.resolve(dir)))==='surface'){
    // P2.8.2 puts separate surface exports under a shared synthetic manifest.
    if(await exists(manifest)){
      const m=JSON.parse(await read(manifest));
      if(m.schema==='agro-282-surface-1'&&m.mode==='SYNTHETIC')meta.preview=true;
    }
  }
  const label=/^[ -~]{1,20}$/.test(name)?name:'S'+(index+1);
  const system={name,label,metrics:new Map(),meta};
  for(const file of files){
    const table=await load(file);
    if(table.has('resid')||table.has('RMSF_A')||table.has('RMSF_nm'))residues(table,system);
    else timeseries(table,system,budget);
  }
  return system;
}

function alignResidues(systems,group){
  const byKey=new Map();
  for(const member of systems)for(const [key,p] of member.residues){
    const previous=byKey.get(key);
    requireData(!previous?.residue||!p.residue||previous.residue===p.residue,'同号残基名称不同，请先核对序列比对 '+p.chain+' / '+p.id+p.ins);
    if(!previous?.residue)byKey.set(key,p);
  }
  const points=[...byKey.values()].sort((a,b)=>byID(a.chain,b.chain)||byID(a.id,b.id)||byID(a.ins,b.ins));
  group.x=points.map(p=>p.id);
  group.chains=points.map(p=>p.chain);
  group.insertionCodes=points.map(p=>p.ins);
  group.residueLabels=points.map(p=>p.id+p.ins);
  group.breakBefore=points.map((p,i)=>i>0&&(p.chain!==points[i-1].chain||p.id-points[i-1].id>1));
  group.series=systems.map((s,i)=>({name:s.name,label:s.label,selected:i<4,values:points.map(p=>s.residues.get(p.key)?.value??null)}));
}
function alignTime(systems,group,type){
  const times=new Set(),clocks=new Set(),all=[];
  for(const [kind,key,description,initial] of columns){
    if(type!==kind)continue;
    for(const s of systems){
      const entry=s.metrics.get(key);
      if(!entry)continue;
      clocks.add(entry.clock);
      for(const t of entry.values.keys())times.add(t);
      if([...entry.values.values()].some(Number.isFinite))all.push({entry,key,description,initial,s});
    }
  }
  requireData(clocks.size===1,'同图时间基准不一致，请先统一生产相对时间和绝对时间。');
  requireData(times.size<=maxRows&&times.size*all.length<=1500000,'时间序列过大，请先选择较少体系或较短区间。');
  group.x=[...times].sort((a,b)=>a-b);
  const anyDefault=all.some(v=>v.initial);
  let selected=0;
  group.series=all.map(({entry,key,description,initial,s})=>({
    name:s.name+' / '+description,label:s.label+' / '+description,metric:key,
    selected:!!(initial||!anyDefault)&&selected++<4,values:group.x.map(t=>entry.values.get(t)??null)
  }));
  requireData(group.series.length,group.name+' 无有效数据。');
}
function compatible(systems,kind){
  const previews=new Set(),references=new Set();
  for(const s of systems){
    const m=s.meta;
    if(m.preview!=null||m.synthetic_only!=null)previews.add(!!(m.preview||m.synthetic_only));
    if(kind==='rmsd'||kind==='rmsf'){
      const p=m.selections?.protein,ref=p?.reference||m.reference;
      if(ref)references.add(JSON.stringify([ref==='production'?'production_start':ref,p?.fit_group,p?.fit_weight,p?.rmsd_weight]));
    }
  }
  requireData(previews.size<=1,'不能将预演数据与正式结果混在同一图中。');
  requireData(references.size<=1,'不同体系的参考结构类型、拟合组或权重不一致。');
  return previews.has(true);
}
export async function mdGroups(inputs){
  requireData(Array.isArray(inputs)&&inputs.length>=1&&inputs.length<=8,'请指定 1 至 8 个 MD 体系。');
  const systems=[],budget={remaining:3000000};
  for(const input of inputs)systems.push(await systemData(input,systems.length,budget));
  requireData(new Set(systems.map(s=>s.name)).size===systems.length,'请使用不重复的体系名称。');
  const used=new Set(),reserved=new Set(systems.map(s=>s.name));
  for(const s of systems){
    while(used.has(s.label)||s.label!==s.name&&reserved.has(s.label))s.label+='-1';
    used.add(s.label);
  }
  const out=[];
  for(const [type,[id,name,title,yTitle]] of Object.entries(specs)){
    const members=systems.filter(s=>type==='rmsf'?s.residues:[...s.metrics.values()].some(e=>e.kind===type));
    if(!members.length)continue;
    const preview=compatible(members,type);
    const source=members.map(s=>{
      const names=type==='rmsf'?[s.residueFile]:[...s.metrics.values()].filter(e=>e.kind===type).map(e=>e.source);
      return s.name+' / '+[...new Set(names)].join(', ');
    }).join(' | ');
    const group={kind:id.toLowerCase(),name,title:title+(preview?' (simulated)':''),preview,source,
      xTitle:type==='rmsf'?'Residue':'Time (ns)',yTitle};
    if(type==='rmsf')alignResidues(members,group);
    else alignTime(members,group,type);
    out.push(group);
  }
  return out;
}
