// Minimal workbook surface used by the assay templates. ExcelJS is loaded lazily
// so the independent SVG/PNG and trajectory plots do not require an XLSX engine.
import {dependency} from './runtime.mjs';
import {readFile} from 'node:fs/promises';
import {cacheSimple,cacheDetailed,cacheEC} from './portable-cache.mjs';

export const backend='portable';
const typeFormula=6, typeMerge=1; // ExcelJS.ValueType.Formula and .Merge
function col(n){
  return n>26?col(Math.floor((n-1)/26))+col((n-1)%26+1):String.fromCharCode(n+64);
}
function parse(address){
  const m=address.match(/^([A-Z]+)([1-9]\d*)$/);
  if(!m)throw Error('单元格地址无效 '+address);
  return [+m[2],[...m[1]].reduce((s,c)=>26*s+c.charCodeAt(0)-64,0)];
}
const matrix=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const color=x=>({argb:'FF'+x.slice(1)});
const font=x=>({...x,color:color(x.color)});
const fill=x=>({type:'pattern',pattern:'solid',fgColor:color(x),bgColor:color(x)});

function read(cell){
  if(cell.type===typeMerge)return null; // Only the anchor contains a value.
  const x=cell.type===typeFormula?cell.result:cell.value;
  if(x?.richText)return x.richText.map(a=>a.text).join('');
  if(x?.hyperlink)return x.text;
  if(x?.error)return x.error;
  if(x instanceof Date)throw Error(cell.address+' 检测到日期，请核对录入格式。');
  return x??null;
}
function borders(cell,spec,edges){
  const result={...cell.border};
  for(const [key,isEdge] of Object.entries(edges)){
    const v=spec.preset==='all'||(spec.preset==='outside'&&isEdge)?spec:
      isEdge?spec[key]:key==='bottom'?spec.insideHorizontal:key==='right'?spec.insideVertical:null;
    if(v)result[key]={style:v.style,color:color(v.color)};
  }
  cell.border=result;
}
function validate(rule){
  const {type,operator,values,formula1}=rule;
  return {type,operator,allowBlank:true,showErrorMessage:true,
    formulae:[values?'"'+values.join(',')+'"':formula1]};
}
function format(range,prop,v){
  const {s,r,c,h,w}=range;
  if(prop==='rowHeight'){
    for(let i=r;i<r+h;i++)s.getRow(i).height=v;
  }else if(prop==='columnWidth'){
    for(let j=c;j<c+w;j++)s.getColumn(j).width=v;
  }else{
    range.each((cell,i,j)=>{
      if(prop==='font')cell.font=font(v);
      else if(prop==='fill')cell.fill=fill(v);
      else if(prop==='borders')borders(cell,v,{top:!i,bottom:i===h-1,left:!j,right:j===w-1});
      else if(['horizontalAlignment','verticalAlignment','wrapText'].includes(prop)){
        cell.alignment={...cell.alignment,[prop.replace('Alignment','')]:v==='center'&&prop==='verticalAlignment'?'middle':v};
      }else throw Error('未支持的单元格样式 '+prop);
    });
  }
  return true;
}
class Range{
  constructor(s,r,c,h,w){
    this.s=s;this.r=r;this.c=c;this.h=h;this.w=w;
    this.address=col(c)+r+':'+col(c+w-1)+(r+h-1);
    this.format=new Proxy({},{set:(_,k,v)=>format(this,k,v)});
    this.conditionalFormats={addCustom:(formula,style)=>s.addConditionalFormatting({
      ref:this.address,rules:[{type:'expression',formulae:[formula.replace(/^=/,'')],
        style:{font:font(style.font),fill:fill(style.fill)}}]})};
  }
  each(fn){
    for(let i=0;i<this.h;i++)for(let j=0;j<this.w;j++)fn(this.s.getCell(this.r+i,this.c+j),i,j);
  }
  get(fn){return matrix(this.h,i=>matrix(this.w,j=>fn(this.s.getCell(this.r+i,this.c+j))));}
  get values(){return this.get(read);}
  get formulas(){return this.get(x=>x.type===typeFormula?'='+(x.formula||''):'');}
  set values(rows){this.each((x,i,j)=>{x.value=rows[i][j]??null;});}
  set formulas(rows){
    this.each((x,i,j)=>{
      const f=rows[i][j];
      if(!f?.startsWith('='))throw Error('缺少公式 '+x.address);
      x.value={formula:f.slice(1),result:''};
    });
  }
  setNumberFormat(numFmt){this.each(x=>{x.numFmt=numFmt;});}
  set dataValidation({rule}){this.s.dataValidations.add(this.address,validate(rule));}
  merge(){this.s.mergeCells(this.address);}
}

class Sheet{
  constructor(s){
    this.sheet=s;
    this.name=s.name;
    this.view={showGridLines:true};
    this.freezePanes={freezeRows:n=>this.freeze({ySplit:n}),freezeColumns:n=>this.freeze({xSplit:n})};
    this.dataValidations={add:({range,rule})=>s.dataValidations.add(range,validate(rule))};
    this.tables={add:(range,_headers,name)=>{
      const a=this.getRange(range);
      const columns=matrix(a.w,i=>({name:s.getCell(a.r,a.c+i).value,filterButton:true}));
      return s.addTable({name,ref:col(a.c)+a.r,headerRow:true,totalsRow:false,columns,
        style:{theme:'TableStyleLight1',showRowStripes:false},rows:matrix(a.h-1,()=>Array(a.w).fill(null))});
    }};
  }
  freeze(opts){
    Object.assign(this.view,{state:'frozen'},opts);
    this.sheet.views=[this.view];
  }
  set showGridLines(value){this.view.showGridLines=value;this.sheet.views=[this.view];}
  getRange(address){
    const [start,end=start]=address.split(':'),[r,c]=parse(start),[i,j]=parse(end);
    return new Range(this.sheet,r,c,i-r+1,j-c+1);
  }
  getRangeByIndexes(i,j,h,w){return new Range(this.sheet,i+1,j+1,h,w);}
  getCell(i,j){return this.getRangeByIndexes(i,j,1,1);}
  getUsedRange(){
    const d=this.sheet.dimensions;
    return {address:'A1:'+col(Math.max(d.right,1))+Math.max(d.bottom,1)};
  }
  cache(address,...values){
    const [r,c]=parse(address);
    values.forEach((result,i)=>{
      const cell=this.sheet.getCell(r,c+i);
      if(cell.type!==typeFormula)throw Error('试图覆盖录入区 '+this.name+'!'+cell.address);
      if(typeof result==='number'&&!Number.isFinite(result))throw Error('数值超出范围 '+this.name+'!'+cell.address);
      cell.value={formula:cell.formula,result:result??''};
    });
  }
}

class Book{
  constructor(xlsx){
    this.excel=xlsx;
    const items=xlsx.worksheets.map(s=>new Sheet(s));
    this.worksheets={items,getItemAt:i=>items[i],getItem:name=>items.find(a=>a.name===name),
      add:name=>{const s=new Sheet(xlsx.addWorksheet(name));items.push(s);return s;}};
  }
  // Only populate caches for this application's own generated formulas.
  // Never execute expressions from user-provided workbooks.
  cacheSimple(data){cacheSimple(this.worksheets.items,data);}
  cacheDetailed(data){cacheDetailed(this.worksheets.items,data);}
  cacheEC(tables,data,options){cacheEC(tables,data,options);}
  recalculate(){this.excel.calcProperties.fullCalcOnLoad=true;}
  async render({sheetName,range,scale}){
    const {thumbnail}=await import('./portable-preview.mjs');
    const a=this.worksheets.getItem(sheetName).getRange(range);
    return new Blob([thumbnail(a,read,scale)]);
  }
  async inspect({kind,range,searchTerm,maxChars=8000,options}){
    if(kind==='match'){
      const re=new RegExp(searchTerm),errors=[];
      for(const sheet of this.worksheets.items)sheet.sheet.eachRow(row=>row.eachCell(cell=>{
        if(errors.length>=options.maxResults)return;
        const val=read(cell);
        if(re.test(val)||re.test(cell.formula))errors.push([sheet.name,cell.address,val,cell.formula]);
      }));
      return {ndjson:errors.map(x=>JSON.stringify(x)).join('\n')};
    }
    const [sheet,ref]=range.split('!'),a=this.worksheets.getItem(sheet).getRange(ref);
    return {ndjson:JSON.stringify({range,values:a.values,formulas:a.formulas}).slice(0,maxChars)};
  }
}
export const Workbook={create(){return new Book(new (dependency('exceljs').Workbook)());}};
export const FileBlob={load:file=>file};
// The previous workbook writer uses the x: prefix for SpreadsheetML. ExcelJS
// expects the equivalent default namespace. Normalize tags in memory only.
async function compatibleXlsx(file){
  const input=await readFile(file);
  const zip=await dependency('jszip').loadAsync(input);
  const manifest=zip.file('xl/workbook.xml');
  if(!manifest)throw Error('请使用有效的 .xlsx 工作簿。');
  let changed=false;
  const prefixed=(await manifest.async('string')).includes('<x:workbook');
  for(const entry of prefixed?zip.file(/^xl\/.*\.xml$/):[]){
    const xml=await entry.async('string');
    if(xml.includes('xmlns:x="http://schemas.openxmlformats.org/spreadsheetml/2006/main"')){
      zip.file(entry.name,xml.replace('xmlns:x=','xmlns=').replace(/<(\/?)x:/g,'<$1'));
      changed=true;
    }
  }
  // OOXML writers including openpyxl may use an absolute table relationship.
  for(const entry of zip.file(/^xl\/worksheets\/_rels\/sheet\d+\.xml\.rels$/)){
    const xml=await entry.async('string');
    const relative=xml.replace(/Target="\/xl\/tables\//g,'Target="../tables/');
    if(relative!==xml){zip.file(entry.name,relative);changed=true;}
  }
  return changed?zip.generateAsync({type:'nodebuffer'}):input;
}
export const SpreadsheetFile={
  async importXlsx(file){
    const book=Workbook.create();
    await book.excel.xlsx.load(await compatibleXlsx(file));
    return new Book(book.excel);
  },
  exportXlsx:book=>({save:file=>book.excel.xlsx.writeFile(file)})
};
