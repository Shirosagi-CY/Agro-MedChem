// Generate offline previews and publication figures from the existing assay workbooks.
import fs from 'node:fs/promises';
import path from 'node:path';
import {dependency} from './runtime.mjs';
import {fileURLToPath} from 'node:url';
import {readData,checked} from './assay.mjs';
import {loadEC,prepare} from './ec50.mjs';
import {predictPercent,r2Warning} from './ec50-fit.mjs';
import {allowed,displayAllowed,chineseText,asColor,measurer,svg,paint,pngDpi} from './plot-core.mjs';
import {isMulti,configure,drawFigure,statisticsTSV} from './plot-extra.mjs';
import {profileGroup,profileExample} from './profiles.mjs';
import {mdGroups} from './series-data.mjs';
import {espGroup} from './esp-data.mjs';

const dir=path.dirname(fileURLToPath(import.meta.url));
const valid=a=>a.filter(Number.isFinite);
function moments(v){
  const z=valid(v),n=z.length;
  if(n<2)throw Error('每行至少需两次有效读数。');
  const d=z.map(x=>x-z[0]),avg=d.reduce((a,b)=>a+b,0)/n;
  return {mean:100*(z[0]+avg),sd:100*Math.hypot(...d.map(x=>x-avg))/Math.sqrt(n-1)};
}
const alias=(s,fallback)=>allowed(s)&&s.length<=25?s:fallback;
function distinctLabels(rows){
  // Reserve genuine short IDs before assigning aliases to names outside Arial.
  const reserved=new Set(),used=new Set(),explicit=new Set();
  for(const a of rows)if(a.displayName){
    if(explicit.has(a.label))throw Error('展示名重复，请核对编号和名称。');
    explicit.add(a.label);
  }
  for(const a of rows)if(a.name===a.label&&!a.displayName){
    if(explicit.has(a.label))throw Error('展示名与另一编号相同，请核对编号和名称。');
    reserved.add(a.label);
  }
  for(const a of rows){
    if(a.displayName)continue;
    const stem=a.label;
    let n=1;
    while(used.has(a.label)||explicit.has(a.label)||a.name!==a.label&&reserved.has(a.label))a.label=stem+'-'+(++n);
    used.add(a.label);
  }
}
function inhibition(name,values,rows,demo=false){
  const ck=valid(values);
  return {kind:'inhibition',name,title:'Inhibition'+(demo?' (simulated)':''),
    ck,rows:rows.map(({key,compound,values,rates},i)=>({
      name:key,compound:compound??key,label:alias(key,'C'+(i+1)),values:valid(values),...moments(Array.isArray(rates)?rates:rates.values)
    }))};
}
export function assayGroups(d){
  if(d.groups)return d.groups.map(g=>inhibition(g.name,g.values,g.rows,d.demo));
  const a=checked(d);
  return a.controls.flatMap(ck=>{
    const rows=a.results.filter(x=>x.ck===ck).map(x=>({key:x.compound+(x.dose!=null?' '+x.dose+' '+x.doseUnit:''),compound:x.compound,values:x.values,rates:x.rates}));
    if(!rows.length)return [];
    const group=inhibition(ck.id+'  '+ck.target+'  '+ck.metric,ck.values,rows,d.mode==='demo');
    group.method=JSON.stringify([ck.type,ck.metric,ck.unit,ck.base]);
    group.target=ck.target;
    return [group];
  });
}
// Use the same fitted model for static and offline exports. Do not refit displayed
// means or extrapolate a fitted curve beyond the measured log concentrations.
function sigmoidPoints(f,rows){
  if(!f.params)return [];
  const left=Math.log10(rows[0].dose),right=Math.log10(rows.at(-1).dose);
  const xs=new Set(Array.from({length:257},(_,i)=>left+(right-left)*i/256));
  // Keep the inflection and the absolute 50% crossing distinct, including for steep fits.
  const {logMid,hill}=f.params;
  for(const x of [f.logEC50,logMid,...Array.from({length:81},(_,i)=>logMid+(i-40)/(10*hill))]){
    if(Number.isFinite(x)&&x>=left&&x<=right)xs.add(x);
  }
  const points=[...xs].sort((x,y)=>x-y).map(x=>[x,predictPercent(f,x)]);
  if(points.some(([,y])=>!Number.isFinite(y)))throw Error('S 型曲线计算出现非有限值，请核对拟合。');
  // As in the linear view, stop at zero instead of drawing a false horizontal segment.
  const first=points.findIndex(([,y])=>y>=0);
  if(first<0)return [];
  if(!first)return points;
  const [x0,y0]=points[first-1],[x1,y1]=points[first];
  return [[x0-y0*(x1-x0)/(y1-y0),0],...points.slice(first)];
}
export function ecGroups(d){
  const out=[],summaries=new Map(),omitted=[];
  const unit=d.unit??'μM';
  if(!allowed(unit))throw Error('请输入可用 Arial 显示的单位，例如 μM 或 mg/L。');
  const imported=d.imported??[],digits=d.digits===4?4:3;
  prepare({...d,imported,unit,digits,capacity:Math.max(6,...d.groups.map(g=>g.rows.length))});
  for(const a of [...d.groups,...imported]){
    const group=a.fungus;
    if(!summaries.has(group))summaries.set(group,{kind:'ec50',name:group,fungus:group,unit,digits,pending:false,rows:[]});
    const e=summaries.get(group),f=a.fit,tag=a.fungus+' / '+a.compound;
    const title=alias(group,'F'+summaries.size);
    e.titleFungus=title;
    e.title=title+'   EC50';
    if(!f&&(d.pending||d.unit==null))e.pending=true;
    const method=f?f.method??d.method??'linear':'prism',sigmoid=method==='sigmoid';
    const warning=f?f.warnings.join('。'):[e.pending?'原表未给单位，请确认':'',r2Warning(a.r)].filter(Boolean).join('。');
    if(f&&f.ec50==null)omitted.push(tag+' 无有效 EC50，未画估计值。'+warning);
    else e.rows.push({name:a.compound,label:alias(a.compound,'C'+(e.rows.length+1)),values:[],
      mean:f?f.ec50:10**a.x,lower:f?f.lower:10**a.l,upper:f?f.upper:10**a.u,
      method,r2:f?f.r2:a.r,warning,origin:f?(sigmoid?'S 型 · 4PL':'直线拟合'):'已有对数值换算'});
    if(f){
      const rows=a.rows.filter(row=>row.some(x=>x!=null&&x!=='')).map(([dose,...v])=>({
        dose,label:String(dose),name:String(dose),values:valid(v),...moments(v)
      })).sort((a,b)=>a.dose-b.dose);
      if(!rows.length)continue;
      const titleCompound=alias(a.compound,'Compound '+(out.length/2+1));
      const id=title+' / '+titleCompound;
      const curvePoints=sigmoid?sigmoidPoints(f,rows):undefined;
      const identity={name:tag,fungus:group,compound:a.compound,unit,rows,digits,titleFungus:title,titleCompound};
      out.push({kind:'dose',...identity,title:id+'   Inhibition by concentration ('+unit+')'},
        {kind:'fit',...identity,title:id+(sigmoid?'   EC50 sigmoid (4PL)':'   EC50 regression'),
          fit:sigmoid?{method,n:f.n,r2:f.r2,ec50:f.ec50,lower:f.lower,upper:f.upper,logEC50:f.logEC50,warnings:f.warnings}:f,
          curvePoints});
    }
  }
  const result=[...[...summaries.values()].filter(g=>g.rows.length),...out];
  if(omitted.length){console.warn(omitted.join('\n'));for(const g of result)g.omitted=omitted;}
  return result;
}
export function example(){
  const ck=[49,50,51],values=[[35,36,37],[12,14,16],[46,48,49],[23,25,27],[40,44,46],[8,9,10],[46,47,47],[18,21,20],[27,30,31],[3,4,5]];
  return inhibition('十项筛选示例',ck,values.map((v,i)=>({key:'C'+String(i+1).padStart(2,'0'),values:v,rates:v.map(x=>1-x/50)})),true);
}
// Read a project-scoped label snapshot provided by the worker. Never use names as paths.
async function plotLabelSource(){
  const filename=process.env.AGRO_PLOT_LABELS;
  if(!filename)return null;
  if(!path.isAbsolute(filename))throw Error('绘图名称表应来自当前课题工作进程。');
  const stat=await fs.stat(filename);
  if(!stat.isFile()||stat.size>8*1024*1024)throw Error('请核对绘图名称表，文件不得超过 8 MB。');
  return JSON.parse((await fs.readFile(filename,'utf8')).replace(/^\uFEFF/,''));
}
// Presentation is applied after the biological/chemical joins, never before.
// No unused names, unmatched compounds or project identifiers enter the preview.
export function applyPlotLabels(groups,source,groupNumber){
  const {mode='abbr',fungi=[],compounds={}}=source??{};
  if(!['abbr','latin','zh'].includes(mode)||!Array.isArray(fungi)||!compounds||typeof compounds!=='object'||Array.isArray(compounds))
    throw Error('绘图名称表的模式或格式有误。');
  const db=new Map();
  for(const a of fungi){
    if(!a||typeof a.name!=='string'||!a.name.trim()||db.has(a.name))throw Error('绘图名称表包含空白或重复的真菌名称。');
    db.set(a.name,a);
  }
  const clean=(v,latin=false)=>{
    if(v==null||v==='')return '';
    if(typeof v!=='string'||v.length>160||v.trim()&&!(latin?allowed:displayAllowed)(v))
      throw Error('图签含不支持的字符或长度超过 160，请检查名称表。');
    return v.trim();
  };
  const lookup=(name,fallback)=>{
    const a=db.get(name);
    return a?{fallback,zh:clean(a.zh),latin:clean(a.latin,true),abbr:clean(a.abbr,true)}:null;
  };
  const compoundName=key=>Object.hasOwn(compounds,key)?clean(compounds[key]):'';
  return groups.map((original,index)=>{
    const g={...original,rows:original.rows.map(row=>({...row}))};
    if(g.kind==='inhibition'&&!g.titleFungus){
      const tag=g.source==='模拟数据'||/^真菌 \d+$/.test(g.name)?'Growth':alias(g.name,'F'+Number(groupNumber||index+1));
      g.titleFungus=tag;
      g.title=tag+' '+(tag==='Growth'?g.title.toLowerCase():g.title);
    }
    if(['ec50','inhibition','profile','esp'].includes(g.kind)){
      for(const r of g.rows){
        const key=r.compound??r.name,label=compoundName(key);
        if(!label)continue;
        const suffix=r.name.startsWith(key+' ')?r.name.slice(key.length):'';
        r.label=label+suffix;
        r.displayName=true;
      }
    }
    if(g.kind==='profile'){
      const entries=g.fungi.map(f=>lookup(f.name,f.label));
      if(entries.some(Boolean)){
        g.naming={mode,entries};
        g.fungi=g.fungi.map((f,i)=>({...f,label:entries[i]?.[mode]||f.label}));
      }
    }else if(['inhibition','dose','fit','ec50'].includes(g.kind)){
      const key=g.fungus??g.target??g.name;
      const entry=lookup(key,g.titleFungus||key);
      if(entry)g.naming={mode,entries:[entry]};
      if(g.titleCompound){
        const label=compoundName(g.compound);
        if(label){
          const prefix=g.titleFungus+' / ';
          g.title=prefix+label+g.title.slice(prefix.length+g.titleCompound.length);
          g.titleCompound=label;
          g.renamed=true;
        }
      }
      if(entry&&entry[mode]&&g.title.startsWith(entry.fallback+' '))
        g.title=entry[mode]+g.title.slice(entry.fallback.length);
    }
    return g;
  });
}
function noteFonts(fonts,options){
  const messages=[];
  if(options.some(o=>o.fungusFace||o.fungusMode&&o.fungusMode!=='zh')){
    const family=fonts.families.find(f=>f.family==='Times New Roman');
    if(!family?.styles.some(s=>s.style==='italic')){
      messages.push('未检测到 Times New Roman 斜体。请安装授权字体或设置 TIMES_NEW_ROMAN_ITALIC，当前允许使用 Liberation Serif 等后备字体。');
    }
  }
  if(options.some(o=>[o.title,...o.labels,...(o.flabels||[])].some(chineseText))&&
     !['Microsoft YaHei','Noto Sans CJK SC','Source Han Sans SC','SimSun'].some(f=>fonts.has(f)))
    messages.push('未检测到常用中文字体。请安装 Noto Sans CJK SC 或提供 CJK_REGULAR，导出后核对中文显示。');
  for(const s of messages)console.warn(s);
  return messages;
}
function pick(s,n){
  const x=new Set();
  for(const part of s.split(',')){
    const m=part.match(/^(\d+)(?:-(\d+))?$/);
    if(!m||+m[1]<1||+(m[2]||m[1])>n||+m[1]>+(m[2]||m[1]))throw Error('选择序号超出记录范围 '+part);
    for(let i=+m[1];i<=+(m[2]||m[1]);i++)x.add(i-1);
  }
  return Array.from({length:n},(_,i)=>x.has(i));
}
// Only the trusted worker may supply a registry. Never infer identity from a
// mutable plot label, the title, the concentration or the name of an input file.
export async function plotCards(groups){
  const source=process.env.AGRO_PLOT_STRUCTURES;
  if(!source)return [];
  if(!path.isAbsolute(source))throw Error('结构索引需要来自当前工作进程。');
  const records=JSON.parse(await fs.readFile(source,'utf8'));
  const keys=new Set(),matched=[];
  for(const g of groups){
    if(g.kind==='fit'||g.kind==='dose')keys.add(g.compound);
    if(['ec50','inhibition','profile','esp'].includes(g.kind))
      for(const row of g.rows)keys.add(row.compound??row.name);
  }
  for(const key of keys){
    if(typeof key!=='string'||!key||!Object.hasOwn(records,key))continue;
    const card=records[key];
    if(!card||card.code!==key||!Number.isFinite(card.mw)||card.mw<=0||typeof card.png!=='string'||
      card.png.length>2000000||!/^data:image\/png;base64,iVBORw0KGgo[A-Za-z0-9+/]*={0,2}$/.test(card.png))continue;
    const bytes=Buffer.from(card.png.slice(22),'base64');
    if(bytes.length<32||bytes.readUInt32BE(16)*bytes.readUInt32BE(20)>8000000)continue;
    matched.push([key,{mw:card.mw,png:card.png,formula:typeof card.formula==='string'?card.formula.slice(0,160):'',
      revision:Number.isSafeInteger(card.revision)?card.revision:null}]);
  }
  return matched;
}
async function preview(groups,options,dpi){
  const [stats,core,extra,page]=await Promise.all(['plot-stats.mjs','plot-core.mjs','plot-extra.mjs','plot-page.html'].map(f=>fs.readFile(path.join(dir,f),'utf8')));
  const code=(stats+'\n'+core+'\n'+extra).replace(/^import .*?;$/gm,'').replace(/^export /gm,'');
  const data=JSON.stringify({groups,options,dpi,cards:await plotCards(groups)}).replace(/</g,'\\u003c').replace(/>/g,'\\u003e').replace(/&/g,'\\u0026');
  return page.replace('/*ENGINE*/',()=>code).replace('/*INPUT*/',()=>data);
}
export async function render(out,groups,config={}){
  if(!groups.length)throw Error('没有可绘制的已测数据。');
  const {createCanvas,GlobalFonts}=dependency('@napi-rs/canvas');
  if(process.env.ARIAL_REGULAR)GlobalFonts.registerFromPath(process.env.ARIAL_REGULAR,'Arial');
  if(process.env.ARIAL_BOLD)GlobalFonts.registerFromPath(process.env.ARIAL_BOLD,'Arial');
  if(process.env.TIMES_NEW_ROMAN_ITALIC)GlobalFonts.registerFromPath(process.env.TIMES_NEW_ROMAN_ITALIC,'Times New Roman');
  if(process.env.CJK_REGULAR)GlobalFonts.registerFromPath(process.env.CJK_REGULAR,'Noto Sans CJK SC');
  if(!GlobalFonts.has('Arial'))throw Error('未找到 Arial，请指定已获授权的 Arial 字体文件 ARIAL_REGULAR 和 ARIAL_BOLD。');
  const measure=measurer(createCanvas(10,10).getContext('2d'));
  const dpi=Number(config.dpi||600);
  if(![300,600].includes(dpi))throw Error('分辨率请选择 300 或 600 dpi。');
  if(config.group)groups=groups.filter((_,i)=>i===Number(config.group)-1);
  if(!groups.length)throw Error('找不到指定的图组。');
  if((config.show||config.fungi||(config.ref&&config.ref!=='none'))&&groups.length>1)throw Error('多图时请用 --group=序号 指定单图，或在预览中逐图选择。');
  groups=applyPlotLabels(groups,await plotLabelSource(),config.group);
  const options=groups.map((g,i)=>{
    distinctLabels(g.rows);
    const o=configure(g);
    if(g.kind==='profile'){
      if(config.fungi)o.fungi=pick(config.fungi,g.fungi.length);
      if(config.view&&!['radar','line','both'].includes(config.view))throw Error('请选择 radar、line 或 both。');
      if(config.view==='line')o.view='line';
    }
    if(config.window&&o.window!=null){
      if(![0,.1,.5,1,2].includes(Number(config.window)))throw Error('时间窗请选择 0、0.1、0.5、1 或 2 ns。');
      o.window=Number(config.window);
    }
    if(config.bin&&g.kind==='esp'){
      if(!Object.hasOwn(g.bins,config.bin))throw Error(g.unavailable[config.bin]||'请选择 5 或 10 kcal/mol。');
      o.bin=config.bin;
    }
    if(config.colors){
      const colors=config.colors.split(';').map(asColor);
      o.colors=o.colors.map((_,j)=>colors[j%colors.length]);
    }
    const number=Number(config.group||i+1);
    g.id=String(number).padStart(2,'0')+'-'+g.kind;
    if(!g.naming&&!g.renamed&&!isMulti(g)&&measure(g.title,15,true)>410){
      const text={inhibition:g.title.includes('(simulated)')?'Inhibition (simulated)':'Inhibition',
        dose:'Inhibition by concentration ('+g.unit+')',ec50:'EC50',fit:g.fit?.method==='sigmoid'?'EC50 sigmoid (4PL)':'EC50 regression'};
      g.title='Group '+number+'   '+text[g.kind];
    }
    if(g.yTitle!=='Hydrogen bonds'&&!g.naming)o.title=g.title;
    if(config.show&&g.kind!=='fit')o.show=pick(config.show,g.rows.length);
    if(config.ref&&['dose','inhibition'].includes(g.kind)){
      const v=config.ref;
      if(v==='ck'&&!g.ck)throw Error('该图没有 CK，请选择有效的比较组序号或 none。');
      if(!['ck','none'].includes(v)&&(!Number.isInteger(+v)||+v<1||+v>g.rows.length))throw Error('比较基准不存在。');
      o.ref=['ck','none'].includes(v)?v:String(+v-1);
    }
    if(config.adjust)o.adjust=config.adjust;
    if(config.error){
      if(!['sd','sem'].includes(config.error))throw Error('请选择 sd 或 sem。');
      o.error=config.error;
    }
    if(config.direction&&config.direction!=='both'){
      if(!['vertical','horizontal'].includes(config.direction))throw Error('请选择 vertical、horizontal 或 both。');
      o.direction=config.direction;
    }
    return o;
  });
  if(!out)throw Error('请指定新的绘图目录。');
  await fs.mkdir(path.dirname(path.resolve(out)),{recursive:true});
  await fs.mkdir(out);
  const files=[],notes=noteFonts(GlobalFonts,options);
  const save=async(f,bytes)=>{await fs.writeFile(path.join(out,f),bytes,{flag:'wx'});files.push(f);};
  for(const [i,g] of groups.entries()){
    const o=options[i];
    const dirs=g.kind==='profile'?config.view&&config.view!=='both'?[o.view]:['radar','line']:
      g.kind==='esp'?(config.bin?[o.bin]:Object.keys(g.bins)):
      isMulti(g)||g.kind==='fit'?['fit']:config.direction==='both'?['vertical','horizontal']:[o.direction];
    if(g.kind!=='fit'&&g.kind!=='esp')await save(g.id+'-statistics.tsv',statisticsTSV(g,o));
    let any=false;
    for(const direction of dirs){
      let sc;
      try{
        const opts={...o,direction};
        if(g.kind==='profile')opts.view=direction;
        if(g.kind==='esp'){
          opts.bin=direction;
          await save(g.id+'-'+direction+'-statistics.tsv',statisticsTSV(g,opts));
        }
        sc=drawFigure(g,opts,measure);
      }catch(err){
        if(g.kind==='fit'||(isMulti(g)&&config.group)||!err.message.includes('过密')&&!err.message.includes('请缩短'))throw err;
        notes.push(g.id+' '+direction+' '+err.message);
        if(direction==='vertical'&&!config.direction){o.direction='horizontal';dirs.push('horizontal');}
        if(direction==='vertical'&&config.direction==='both')o.direction='horizontal';
        continue;
      }
      const prefix=g.id+(direction==='fit'?'':'-'+direction);
      const xml=svg(sc);
      await save(prefix+'.svg',xml);
      try{
        const canvas=paint(sc,createCanvas,dpi);
        await save(prefix+'.png',pngDpi(await canvas.encode('png'),dpi));
        canvas.width=1;canvas.height=1;
      }catch(e){if(!e.message.includes('PNG 高度'))throw e;notes.push(g.id+' '+e.message);}
      any=true;
    }
    if(!any)notes.push(g.id+' 请在预览中减少展示项。');
  }
  await save('preview.html',await preview(groups,options,dpi));
  await save('figures.json',JSON.stringify({widthMM:210,dpi,notes,figures:groups.map((g,i)=>({
    id:g.id,source:g.source,name:g.name,compound:g.compound,fungus:g.fungus,title:options[i].title,method:g.fit?.method,r2:g.fit?.r2,
    fungusMode:options[i].fungusMode,fungusLabel:options[i].fungusPrefix,
    ...(g.fit?{unit:g.unit,n:g.fit.n,ec50:g.fit.ec50,lower:g.fit.lower,upper:g.fit.upper,
      slope:g.fit.slope,intercept:g.fit.intercept}:{}),
    series:g.rows.map((a,j)=>({name:a.name,label:options[i].labels[j],shown:options[i].show[j],color:options[i].colors[j],
      ...(g.kind==='ec50'?{method:a.method,r2:a.r2,warning:a.warning}:{})})),
    fungi:g.fungi?.map((f,j)=>({...f,selected:options[i].fungi[j]})),windowNs:options[i].window,binWidths:g.bins?Object.keys(g.bins):undefined,pending:g.pending,warnings:g.fit?.warnings,omitted:g.omitted}))},null,2));
  console.log(JSON.stringify({out,figures:groups.length,files:files.length,dpi,notes}));
}
export async function fromFiles(out,args){
  const config={},groups=[],systems=[],surfaces=[];
  const methodArgs=args.filter(x=>x.startsWith('--method='));
  const method=methodArgs[0]?.slice(9);
  const places=args.filter(x=>x.startsWith('--digits='));
  if(places.length&&(places.length!==1||!/^--digits=[34]$/.test(places[0])||!args.some(x=>x.startsWith('ec50='))))
    throw Error('EC50 图中小数位数仅可指定一次，可选 --digits=3 或 --digits=4。');
  if(methodArgs.length&&(methodArgs.length!==1||!['linear','sigmoid'].includes(method)||!args.some(x=>x.startsWith('ec50='))))
    throw Error('请为 EC50 原始数据选择一次 --method=linear 或 --method=sigmoid。');
  for(const v of args.filter(x=>!x.startsWith('--method=')&&!x.startsWith('--digits='))){
    const flag=v.match(/^--(group|ref|show|adjust|direction|error|dpi|view|fungi|colors|bin|window)=(.+)$/);
    if(flag){config[flag[1]]=flag[2];continue;}
    if(v==='--profile-demo'){groups.push(profileExample());continue;}
    const series=v.match(/^(md|esp)=([^=]+)=(.+)$/);
    if(series){
      (series[1]==='md'?systems:surfaces).push({name:series[2],path:series[3]});
      continue;
    }
    if(v==='--demo'){groups.push({...example(),source:'模拟数据'});continue;}
    const m=v.match(/^(assay|ec50)=(.+)$/);
    if(!m)throw Error('用法: plots.mjs 新目录 assay=抑制率.xlsx 或 ec50=结果.xlsx，可加 --direction=both');
    const book=m[1]==='ec50'?await loadEC(m[2]):null;
    if(book&&places.length)book.digits=Number(places[0].slice(9));
    if(book&&method){
      if(method==='sigmoid'&&!book.groups.length)throw Error('仅有 Prism 汇总，无法绘制 S 型拟合曲线，请提供逐次抑制率。');
      book.method=method;
    }
    const data=book?ecGroups(book):assayGroups(await readData(m[2],'analyze'));
    if(m[1]==='assay'){
      const methods=new Map();
      for(const g of data){
        if(!methods.has(g.method))methods.set(g.method,[]);
        methods.get(g.method).push(g);
      }
      for(const batch of methods.values()){
        const names=batch.map(g=>g.target??g.name);
        if(new Set(names).size!==names.length){
          console.warn('同一指标下真菌名重复，保留各 CK 的柱状图，跨真菌图请先区分批次。');
          continue;
        }
        const profile=profileGroup(batch.map((g,i)=>({...g,name:names[i]})));
        if(profile){
          if(batch[0].method)profile.name+=' / '+JSON.parse(batch[0].method).slice(0,2).join(' ');
          data.push(profile);
        }
      }
    }
    for(const g of data)groups.push({...g,source:path.basename(m[2])});
  }
  if(surfaces.length){
    const g=await espGroup(surfaces);
    g.rows=Object.values(g.bins)[0].series.map(({name,label})=>({name,label}));
    groups.push(g);
  }
  if(systems.length)for(const g of await mdGroups(systems)){
    g.rows=g.series;delete g.series;groups.push(g);
  }
  return render(out,groups,config);
}
if(process.argv[1]&&path.resolve(process.argv[1])===fileURLToPath(import.meta.url)){
  fromFiles(process.argv[2],process.argv.slice(3)).catch(e=>{console.error(e.stack);process.exitCode=1;});
}
