// Absolute 50% inhibition. The Excel OLS model stays live, while 4PL
// estimates are tied to a verified snapshot and become invalid after edits.
import fs from 'node:fs/promises';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
import {Workbook,SpreadsheetFile,open,checkErrors} from './assay.mjs';
import {fit,critical95,r2Warning} from './ec50-fit.mjs';
import {label} from './statistics.mjs';
import {DIAMETER,asEC,parseDiameter,selectAndFit,publishDiameter,equation} from './diameter.mjs';

const RAW='抑制率录入',OUT='论文结果',AUD='回归核对',IMP='Prism 数据';
const S_METHOD='4PL (absolute 50%)',P_METHOD='Prism (as supplied)';
const ref=(name,c)=>`'${name}'!${c}`;
const blank=x=>x==null||x==='';
const any=row=>row.some(x=>!blank(x));
const cell=(s,a)=>s.getRange(a);
const val=(s,a)=>cell(s,a).values[0][0];
const write=(s,a,v)=>{cell(s,a).values=[[v]];};
const fx=(s,a,f)=>{cell(s,a).formulas=[['='+f]];};
const col=i=>String.fromCharCode(65+i);
const ink='#153D47',teal='#116457',muted='#486272',line='#B7CDD2';
const font=(color=ink,bold=false,size=11)=>({name:'等线',size,bold,color});
function sheet(s,widths,last,title){
  s.showGridLines=false;
  const r=s.getRangeByIndexes(0,1,last,widths.length);
  r.format.font=font();r.format.verticalAlignment='center';r.format.rowHeight=22;
  cell(s,'A1').format.columnWidth=2;
  widths.forEach((w,i)=>s.getCell(0,i+1).format.columnWidth=w);
  write(s,'B2',title);cell(s,'B2').format.font=font(ink,true,15);
  s.getRangeByIndexes(1,1,1,widths.length).format.borders={bottom:{style:'thin',color:line}};
  write(s,'B3',s.name);cell(s,'B3').format.font=font(teal,true,10);
  [7,29,17,6].forEach((h,i)=>s.getCell(i,1).format.rowHeight=h);
}
function band(s,row,labels,start=1,light=false){
  const a=s.getRangeByIndexes(row-1,start,1,labels.length);
  a.values=[labels];a.format.fill=light?'#E4EFF0':ink;
  a.format.font=font(light?ink:'#FFFFFF',true,10);
  a.format.horizontalAlignment='center';
  a.format.borders={insideVertical:{style:'thin',color:'#FFFFFF'}};
}
function manual(r){
  r.format.fill='#FFF3D3';r.format.font=font('#16598E');
  r.format.borders={insideHorizontal:{style:'thin',color:'#FFFFFF'},insideVertical:{style:'thin',color:'#FFFFFF'}};
}
const bad={fill:'#FCE4D8',font:{bold:true,color:'#913C18'}};
function mark(s,r){write(s,'A'+r,'x');cell(s,'A'+r).format.font=font('#C6D9D8');}
function status(tests,success='""'){
  return tests.reduceRight((alt,[test,msg])=>`IF(${test},"${msg}",${alt})`,success);
}
function plain(s,a){if(cell(s,a).formulas[0][0])throw Error(s.name+'!'+a+' 请粘贴数值，不读取公式缓存。');return val(s,a);}
function lastRow(s){
  const n=Number(s.getUsedRange(true)?.address.match(/\d+$/)?.[0]);
  if(!n||n>15000)throw Error('请核对工作表数据范围。');
  return n;
}
const numeric=Number.isFinite;
export function prism(s){
  const h=val(s,'B7')==='真菌菌种'?7:11;
  const hd=cell(s,'B'+h+':H'+h).values[0];
  if(hd[0]!=='真菌菌种'||hd[1]!=='化合物'||!String(hd[2]).includes('EC50')||!String(hd[3]).includes('回归')||!String(hd[4]).includes('95%')||!['R平方','R²'].includes(hd[6]))throw Error('无法识别拟合模板，请核对 B11:H11 的列顺序。');
  const obs=[],last=lastRow(s);
  for(let i=h+1;i<=last;i++){
    const raw=[...'BCDEFGH'].map(c=>plain(s,c+i));
    if(!any(raw))continue;
    const [a,b,x,q,l,u,r]=raw;
    if(![x,l,u,r].every(numeric)||r<0||r>1||l>x||x>u||l< -307||u>307)
      throw Error('Prism 第 '+i+' 行请核对 logEC50、上下限和 R²。');
    obs.push({fungus:label(a,'真菌',true),compound:label(b,'化合物',true),x,equation:label(q,'方程'),l,u,r});
  }
  if(!obs.length)throw Error('未找到 Prism 拟合值。');
  return obs;
}
function readRaw(s){
  const n=lastRow(s),groups=[];
  const rows=cell(s,'B1:E'+n).values,ff=cell(s,'B1:E'+n).formulas;
  let group;
  for(let j=5;j<n;j++){
    const row=rows[j];
    if(row[0]==='真菌名称'&&row[1]==='化合物'){
      if(rows[j+2]?.[0]!=='测试浓度')throw Error('第 '+(j+1)+' 行后缺少浓度表头。');
      group={fungus:plain(s,'B'+(j+2)),compound:plain(s,'C'+(j+2)),rows:[],offset:j+4};
      groups.push(group);j+=2;continue;
    }
    if(!group&&any(row))throw Error('无法确定第 '+(j+1)+' 行的分组。');
    if(ff[j].some(Boolean))throw Error('第 '+(j+1)+' 行请粘贴原始值。');
    if(group)group.rows.push(row);
  }
  for(const g of groups)while(g.rows.length&&!any(g.rows.at(-1)))g.rows.pop();
  return groups.filter(g=>g.rows.length||any([g.fungus,g.compound]));
}
export async function loadEC(file,workbook=null,allowEmpty=false){
  const w=workbook??await open(file),by=name=>w.worksheets.items.find(s=>s.name===name);
  if(by(DIAMETER))return asEC(parseDiameter(w),path.basename(file));
  if(by('百分数录入'))return (await import('./editor.mjs')).parseRates(w,path.basename(file));
  const s=by(RAW),p=by(IMP);
  if(!s&&!p&&w.worksheets.items.length!==1)throw Error('请提供单页拟合模板或 EC50 简表。');
  if((s||p)&&w.worksheets.items.some(a=>![OUT,AUD,RAW,IMP].includes(a.name)))throw Error('检测到额外工作表，请核对取数范围。');
  const groups=s?readRaw(s):[],imported=p?prism(p):s?[]:prism(w.worksheets.getItemAt(0));
  if(!allowEmpty&&!groups.length&&!imported.length)throw Error('没有已填写的测量数据。');
  const unit=s?plain(s,'C5'):p?plain(p,'C5'):null;
  if((s||p)&&blank(unit))throw Error('请补填浓度单位。');
  const pending=!!p&&String(val(p,'B6')).includes('待确认单位');
  const marker=s?plain(s,'G3'):null;
  if(!blank(marker)&&!['4PL','Linear'].includes(marker))throw Error('请检查抑制率录入页 G3 的拟合方法。');
  const method=marker==='4PL'?'sigmoid':'linear';
  if(s&&by(OUT)&&((val(by(OUT),'E7')==='Fit method')!==(method==='sigmoid')))
    throw Error('拟合方法标记和结果页不一致。请通过 --method 切换拟合方法。');
  return {groups,imported,unit,pending,method,source:path.basename(file)};
}
export function prepare(d){
  const seen=new Set();
  d.method??='linear';
  if(!['linear','sigmoid'].includes(d.method))throw Error('拟合方法可选 linear 或 sigmoid。');
  if(d.method==='sigmoid'&&!d.groups.length)throw Error('S 型拟合需要原始浓度和抑制率。已有 Prism 汇总只支持换算。');
  if(![3,4].includes(d.digits))throw Error('小数位可选 3 或 4。');
  d.unit=label(d.unit,'浓度单位');
  const rowCount=d.diameter||d.directRates?d.groups.reduce((total,g)=>total+g.rows.length,0):d.groups.length*d.capacity;
  if(!Number.isInteger(d.capacity)||d.capacity<3||d.capacity>100||d.groups.length>100||
    rowCount>2000||d.imported.length>2000)throw Error('每组 3 至 100 行，最多 100 组，浓度总行数或导入记录各不超过 2000。');
  if(d.empty)return;
  for(const g of [...d.groups,...d.imported]){
    try{
      g.fungus=label(g.fungus,'真菌名',true);g.compound=label(g.compound,'化合物',true);
      const key=JSON.stringify([g.fungus,g.compound]);
      if(seen.has(key))throw Error('同一组合重复，不能合并不同来源或批次。');
      seen.add(key);
      if(g.rows){
        if(g.rows.length>d.capacity)throw Error('数据行数超过容量。');
        g.fit=fit(g.rows,d.method,d.diameter||d.directRates?6:3);
        if((d.diameter||d.directRates)&&d.method==='linear')g.fit.equation=equation(g.fit);
      }
    }catch(e){throw Error([g.offset?'数据起始行 '+g.offset:'',g.fungus,g.compound,e.message].filter(Boolean).join(' '));}
  }
}
function inputSheet(s,d){
  const curved=d.method==='sigmoid';
  sheet(s,[19,19,16,16,3,17,46],5+d.groups.length*(d.capacity+4),'EC50 浓度与抑制率');
  write(s,'G3',curved?'4PL':'Linear');
  write(s,'H3',curved?'改变读数后请重新运行 S 型拟合。':'线性结果随录入更新。可另选 S 型拟合。');
  cell(s,'G3:H3').format.font=font(muted,false,10);
  write(s,'B5','浓度单位');write(s,'C5',d.unit);manual(cell(s,'C5'));
  write(s,'D5','抑制率填 0.5 或 50%，不乘 10。每个浓度填 2 或 3 个读数。');
  cell(s,'D5').format.font=font(muted,false,10);
  d.groups.forEach((g,i)=>{
    const k=g.k=6+i*(d.capacity+4),r=k+1,f=k+3,end=f+d.capacity-1,p=i+8;
    mark(s,k);
    band(s,k,['真菌名称','化合物','录入检查',''],1,true);
    cell(s,`D${k}:E${k}`).merge();
    cell(s,`D${r}:E${r}`).merge();
    manual(cell(s,`B${r}:C${r}`));cell(s,`B${r}:C${r}`).setNumberFormat('@');
    if(!d.empty){
      write(s,'B'+r,g.fungus);write(s,'C'+r,g.compound);
      s.getRangeByIndexes(f-1,1,g.rows.length,4).values=g.rows.map(a=>Array.from({length:4},(_,j)=>a[j]??null));
    }
    band(s,k+2,['测试浓度','抑制率 1','抑制率 2','抑制率 3']);
    const a=cell(s,`B${f}:E${end}`);
    manual(a);a.format.horizontalAlignment='right';
    s.dataValidations.add({range:`B${f}:B${end}`,rule:{type:'decimal',operator:'greaterThan',formula1:0}});
    s.dataValidations.add({range:`C${f}:E${end}`,rule:{type:'decimal',operator:'lessThanOrEqual',formula1:1}});
    band(s,k,['本组结果',''],6,true);cell(s,`G${k}:H${k}`).merge();
    const list=['EC50','95% 置信区间','R²',curved?'拟合方法':'回归方程','复核提示'];
    s.getRangeByIndexes(k,6,5,1).values=list.map(v=>[v]);
    s.getRangeByIndexes(k,7,5,1).formulas=[...'DFGEI'].map(c=>['='+ref(OUT,c+p)]);
    const box=cell(s,`G${r}:H${r+4}`);
    box.format.borders={insideHorizontal:{style:'thin',color:line}};
    cell(s,`H${r}:H${r+4}`).format.horizontalAlignment='right';
    cell(s,'H'+r).setNumberFormat(d.fmt);cell(s,'H'+(r+2)).setNumberFormat('0.0000');
    cell(s,'H'+r).format.font=font(teal,true);
    cell(s,'H'+(r+4)).conditionalFormats.addCustom(`=H${r+4}<>""`,bad);
    cell(s,'H'+(r+4)).format.wrapText=true;
    cell(s,'H'+(r+4)).format.rowHeight=noticeHeight(g.fit,curved);
    cell(s,'D'+r).conditionalFormats.addCustom(`=AND(D${r}<>"",D${r}<>"有效")`,bad);
    cell(s,'D'+r).format.horizontalAlignment='center';
  });
  if(d.source){write(s,'D3','数据来源为 '+d.source);cell(s,'D3').format.font=font(muted,false,10);}
}
function auditFrame(s,d){
  const n=3*d.capacity-2;
  sheet(s,[18,14,13,13,13,13,15,15,15,15,15,15,24,3,10,16],
    Math.max(5+n,5+(d.capacity+9)*d.groups.length),'逐次回归与 95% 置信区间');
  write(s,'B5','X = log₁₀(浓度)，Y = 10 × 抑制率（比例）。每个读数分别参与拟合。Y = 5 与拟合均值置信带的交点给出区间。');
  band(s,5,['自由度','t (97.5%)'],15,true);
  s.getRangeByIndexes(5,15,n,2).values=Array.from({length:n},(_,i)=>[i+1,critical95(i+1)]);
  cell(s,'Q6:Q'+(5+n)).setNumberFormat('0.000000');
}
function audit(s,entry,g,i,d){
  const k=6+i*(d.capacity+9),first=k+2,end=first+d.capacity-1,u=g.u=end+2,v=g.v=u+3;
  const row=g.k+1,src=a=>ref(RAW,a),rng=c=>c+first+':'+c+end;
  mark(s,k);
  fx(s,'B'+k,`IF(COUNTA(${src('B'+row+':C'+row)})=0,"",${src('B'+row)}&"   "&${src('C'+row)})`);
  cell(s,'B'+k).format.font=font(teal,true);
  band(s,k+1,['读数检查','X','Y₁','Y₂','Y₃','点数','ΣY','ΣX','Sxx 分量','Sxy 分量','Syy 分量','残差平方和','本行 Y 均值']);
  const body=cell(s,`B${first}:N${end}`);
  body.setNumberFormat('0.00000');cell(s,`G${first}:G${end}`).setNumberFormat('0');
  body.formulas=Array.from({length:d.capacity},(_,j)=>{
    const r=first+j,b=g.k+3+j,c=src('B'+b),ys=src('C'+b+':E'+b),all=src('B'+b+':E'+b);
    const valid=status([
      [`COUNTA(${all})=0`,''],[`OR(COUNT(${c})=0,${c}<=0)`,'浓度须为正'],
      [`COUNTIF(${src('B'+(g.k+3)+':B'+(g.k+2+d.capacity))},${c})>1`,'浓度重复'],
      [`COUNT(${ys})<>COUNTA(${ys})`,'请填数字'],[`COUNT(${ys})<2`,'缺少重复'],
      [`MAX(${ys})>1`,'请填比例']
    ],'"有效"');
    const when=f=>`=IF(B${r}="有效",${f},"")`;
    const parts=expr=>[...'DEF'].map(c=>`IF(COUNT(${c}${r})=1,(${c}${r}-(${expr}))^2,0)`).join('+');
    return ['='+valid,when(`LOG10(${c})`),
      ...[...'CDE'].map(a=>when(`IF(COUNT(${src(a+b)})=1,10*${src(a+b)},"")`)),
      when(`COUNT(D${r}:F${r})`),when(`SUM(D${r}:F${r})`),when(`C${r}*G${r}`),
      when(`G${r}*(C${r}-F${u})^2`),when(`(C${r}-F${u})*(H${r}-G${r}*G${u})`),
      when(parts('G'+u)),`=IF(AND(B${r}="有效",B${u}="有效"),${parts('K'+u+'*C'+r+'+L'+u)},"")`,
      when(`H${r}/G${r}`)];
  });
  cell(s,'B'+first+':B'+end).conditionalFormats.addCustom(`=AND(B${first}<>"",B${first}<>"有效")`,bad);
  band(s,u-1,['组检查','观测数','浓度数','自由度','X 均值','Y 均值','Sxx','Sxy','Syy','斜率','截距','残差平方和','R²'],1,true);
  const sum=c=>`SUM(${rng(c)})`;
  const ok=f=>`=IF(B${u}="有效",${f},"")`;
  const ready=status([
    [`AND(COUNTA(${src('B'+row+':C'+row)})=0,COUNTA(${src('B'+(g.k+3)+':E'+(g.k+2+d.capacity))})=0)`,''],
    [`OR(TRIM(${src('B'+row)})="",TRIM(${src('C'+row)})="",TRIM(${src('C5')})="")`,'缺名称或单位'],
    [`COUNTIF(${rng('B')},"?*")>D${u}`,'核对读数'],
    [`D${u}<3`,'至少三个浓度'],[`H${u}<=0`,'核对浓度']
  ],'"有效"');
  cell(s,`B${u}:N${u}`).formulas=[['='+ready,'='+sum('G'),`=COUNT(${rng('C')})`,ok('C'+u+'-2'),
    ...['I','H'].map(c=>`=IF(C${u}>0,${sum(c)}/C${u},"")`),...['J','K','L'].map(c=>'='+sum(c)),
    ok(`IF(ABS(I${u})<=7.11E-15*SQRT(H${u}*J${u}),0,I${u}/H${u})`),ok(`G${u}-K${u}*F${u}`),
    ok(`IF(${sum('M')}<=5.05E-29*J${u},0,${sum('M')})`),ok(`IF(J${u}>0,MAX(0,1-M${u}/J${u}),"n.a.")`)]];
  cell(s,`F${u}:N${u}`).setNumberFormat('0.000000');
  fx(entry,'D'+row,ref(AUD,'B'+u));
  band(s,v-1,['t (97.5%)','t² × MSE','二次项 A','5 − Y 均值','区间半宽','区间中心','log EC50','log 下限','log 上限','EC50','下限','上限','复核提示'],1,true);
  const bounded=f=>ok(`IF(AND(K${u}>0,D${v}>0),${f},"")`);
  const pow=c=>ok(`IF(COUNT(${c}${v})=0,"",IF(ABS(${c}${v})>307,"",10^${c}${v}))`);
  const warning=status([
    [`K${u}<=0`,'斜率非正'],[`COUNT(K${v})=0`,'超出数值范围'],
    [`D${v}<=0`,'区间无界'],[`COUNT(L${v}:M${v})<2`,'区间超出范围'],
    [`OR(H${v}<MIN(${rng('C')})-1E-12,H${v}>MAX(${rng('C')})+1E-12)`,'EC50 外推'],
    [`OR(MIN(${rng('N')})>5+1E-12,MAX(${rng('N')})<5-1E-12)`,'均值未覆盖 50%'],
    [`MIN(D${first}:F${end})<0`,'含负抑制率']
  ]);
  cell(s,`B${v}:N${v}`).formulas=[[
    ok(`INDEX($Q$6:$Q$${3*d.capacity+3},E${u})`),ok(`B${v}^2*M${u}/E${u}`),
    ok(`K${u}^2-C${v}/H${u}`),ok(`5-G${u}`),
    bounded(`SQRT(C${v}*(D${v}/C${u}+E${v}^2/H${u}))/D${v}`),
    bounded(`F${u}+K${u}*E${v}/D${v}`),ok(`IF(K${u}>0,F${u}+E${v}/K${u},"")`),
    bounded(`G${v}-F${v}`),bounded(`G${v}+F${v}`),...['H','I','J'].map(pow),ok(warning)]];
  cell(s,`B${v}:M${v}`).setNumberFormat('0.000000');
}

function diagnostics(f){
  const refs=f.warnings.filter(w=>w!==r2Warning(f.r2));
  const negative=refs.filter(w=>w.includes('有负抑制率'));
  if(negative.length<2)return refs.join('。');
  return [`含负抑制率的浓度行共 ${negative.length} 行，已保留原值`,...refs.filter(w=>!negative.includes(w))].join('。');
}
function noticeHeight(f,curved){
  if(!curved||!f)return 46;
  return Math.min(390,Math.max(32,18*Math.ceil((diagnostics(f)+r2Warning(f.r2)).length/17)+12));
}
function sigmoidAudit(s,entry,d){
  sheet(s,[26,14,14,14,16,16,16,15,44],5+(d.capacity+6)*d.groups.length,'S 型拟合结果与原始读数核对');
  write(s,'B5','每个重复均参与拟合。95% 区间用对数浓度的 Delta 法估算。修改录入后请重新运行拟合。');
  d.groups.forEach((g,i)=>{
    const k=6+i*(d.capacity+6),u=g.u=k+1,first=k+5,last=first+d.capacity-1;
    const source=c=>ref(RAW,c+(g.k+1)),f=g.fit;
    mark(s,k);
    band(s,k,['组检查','观测数','浓度数','自由度','EC50','95% 下限','95% 上限','R²','复核提示']);
    band(s,k+2,['真菌名称','化合物','浓度单位'],1,true);
    band(s,k+4,['拟合时浓度','抑制率 1','抑制率 2','抑制率 3','录入比对'],1,true);
    cell(s,`B${k+3}:D${k+3}`).setNumberFormat('@');
    cell(s,`B${k+3}:D${k+3}`).values=[[g.fungus??null,g.compound??null,d.unit]];
    if(f){
      const memo=diagnostics(f);
      cell(s,`C${u}:J${u}`).values=[[f.n,f.levels,f.df,f.ec50??'n.a.',f.lower??'n.a.',f.upper??'n.a.',f.r2??'n.a.',memo||null]];
      cell(s,`F${u}:I${u}`).setNumberFormat('0.000000');
      cell(s,'J'+u).format.wrapText=true;
      if(memo)cell(s,'J'+u).format.rowHeight=noticeHeight(f,true);
      cell(s,`B${first}:E${last}`).values=Array.from({length:d.capacity},(_,a)=>Array.from({length:4},(_,b)=>g.rows[a]?.[b]??null));
      cell(s,`C${first}:E${last}`).setNumberFormat('0.00%');
      cell(s,`F${first}:F${last}`).format.horizontalAlignment='center';
      cell(s,`F${first}:F${last}`).formulas=Array.from({length:d.capacity},(_,j)=>{
        const a=first+j,b=g.k+3+j;
        const same=[...'BCDE'].map(c=>{
          const x=ref(RAW,c+b),y=c+a;
          return `AND(COUNTA(${x})=COUNTA(${y}),${x}=${y})`;
        });
        return [`=IF(AND(${same.join(',')}),"一致","变更")`];
      });
      const names=`EXACT(${source('B')},B${k+3}),EXACT(${source('C')},C${k+3}),EXACT(${ref(RAW,'C5')},D${k+3})`;
      fx(s,'B'+u,`IF(AND(${names},COUNTIF(F${first}:F${last},"一致")=${d.capacity}),"有效","变更后请重新拟合")`);
    }else{
      const names=ref(RAW,'B'+(g.k+1)+':C'+(g.k+1)),data=ref(RAW,'B'+(g.k+3)+':E'+(g.k+2+d.capacity));
      fx(s,'B'+u,`IF(COUNTA(${names},${data})=0,"","请用 Skill 拟合")`);
    }
    fx(entry,'D'+(g.k+1),ref(AUD,'B'+u));
  });
}
// Compare unrounded values so a displayed 0.9000 may still need review.
function quality(r){
  return status([[`COUNT(${r})=0`,r2Warning(null)],[`${r}<0.8`,r2Warning(.79)],[`${r}<0.9`,r2Warning(.85)]]);
}
function prismSheet(s,d){
  sheet(s,[18,19,15,32,16,16,13,15,15,15,20],7+d.imported.length,'已有回归结果的浓度换算');
  write(s,'B5','浓度单位');
  if(d.groups.length)fx(s,'C5',ref(RAW,'C5'));else {write(s,'C5',d.unit);manual(cell(s,'C5'));}
  write(s,'D5','D、F、G 列填 log₁₀ 值。转换使用原有精度，不从方程反推数据。');
  write(s,'B6','数据来源为 '+(d.prismSource||d.source)+(d.pending?'（待确认单位）':''));cell(s,'B6').format.font=font(muted,false,10);
  band(s,7,['真菌菌种','化合物','log EC50','毒力回归方程','95% log 下限','95% log 上限','R²','EC50','下限','上限','检查']);
  const last=7+d.imported.length;
  manual(cell(s,'B8:H'+last));
  cell(s,'D8:D'+last).setNumberFormat('0.0000');cell(s,'F8:H'+last).setNumberFormat('0.0000');
  cell(s,'I8:K'+last).setNumberFormat(d.fmt);
  cell(s,'L8:L'+last).format.horizontalAlignment='center';cell(s,'E8:E'+last).format.horizontalAlignment='center';
  d.imported.forEach((g,i)=>{
    const r=8+i;
    cell(s,`B${r}:H${r}`).values=[[g.fungus,g.compound,g.x,g.equation,g.l,g.u,g.r]];
    fx(s,'L'+r,status([[`OR(COUNTA(B${r}:H${r})<7,COUNT(D${r},F${r}:H${r})<>4,C5="")`,'请补齐数据'],
      [`OR(F${r}>D${r},G${r}<D${r},F${r}< -307,G${r}>307,H${r}<0,H${r}>1)`,'请核对范围']],'"有效"'));
    cell(s,`I${r}:K${r}`).formulas=[['D','F','G'].map(c=>`=IF(L${r}="有效",10^${c}${r},"")`)];
  });
}
function coefficient(c){
  const x='ABS('+c+')';
  return `IF(${x}=0,"0",IF(OR(${x}>=10000,${x}<0.0001),TEXT(${x},"0.000E+00"),TEXT(${x},IF(${x}>=1000,"0","0."&REPT("0",3-INT(LOG10(${x})))))))`;
}
function report(s,d){
  const num=d.groups.length+d.imported.length,last=num+7;
  const curved=d.method==='sigmoid';
  sheet(s,[21,17,17,curved?24:33,26,12,3,43,17],last,curved?'S 型拟合与 EC50':'EC50 与毒力回归方程');
  write(s,'B5',curved?'四参数 Logistic 模型，以绝对抑制率 50% 计算 EC50。修改录入后请重新运行拟合。':'X = log₁₀(浓度)，Y = 10 × 抑制率（比例）。在 Y = 5 处反算 EC50。');
  write(s,'B6','复制 B 至 G 列前，先核对单位和右侧提示。R² 按未舍入数值判断。');
  cell(s,'B6').format.font=font(muted,false,10);
  band(s,7,['Fungi','Compound','EC50',curved?'Fit method':'Toxic regression equation','95% confidence interval','R²']);
  band(s,7,['复核提示','来源'],8,true);
  const unit=ref(d.groups.length?RAW:IMP,'C5');
  fx(s,'D7',`IF(${unit}="","缺浓度单位","EC50 ("&${unit}&")")`);
  cell(s,'B7:J7').format.rowHeight=28;
  cell(s,'B8:G'+last).format.borders={insideHorizontal:{style:'thin',color:line},bottom:{style:'thin',color:ink}};
  cell(s,'D8:D'+last).setNumberFormat(d.fmt);cell(s,'G8:G'+last).setNumberFormat('0.0000');
  cell(s,'D8:D'+last).format.font=font(teal,true);
  cell(s,'D8:D'+last).format.fill='#E9F6F1';
  cell(s,'D8:G'+last).format.horizontalAlignment='right';
  cell(s,'E8:F'+last).format.horizontalAlignment='center';
  cell(s,'I8:J'+last).format.horizontalAlignment='center';
  cell(s,'I8:I'+last).conditionalFormats.addCustom('=I8<>""',bad);
  cell(s,'I8:I'+last).format.wrapText=true;
  [...d.groups,...d.imported].forEach((g,i)=>{
    const r=i+8,raw=!!g.rows,src=raw?RAW:IMP,origin=raw?g.k+1:i-d.groups.length+8;
    const checked=raw?ref(AUD,'B'+g.u):ref(IMP,'L'+origin);
    const name=c=>`=IF(COUNTA(${ref(src,c+origin)})=0,"",${ref(src,c+origin)})`;
    const [e,lo,hi,r2]=raw?curved?[...'FGHI'].map(c=>ref(AUD,c+g.u)):[ref(AUD,'K'+g.v),ref(AUD,'L'+g.v),ref(AUD,'M'+g.v),ref(AUD,'N'+g.u)]:
      ['I','J','K','H'].map(c=>ref(IMP,c+origin));
    const a=ref(AUD,'K'+g.u),b=ref(AUD,'L'+g.u);
    const eq=raw?`"Y = "&IF(${a}<0,"-","")&${coefficient(a)}&"*X"&IF(${b}<0," - "," + ")&${coefficient(b)}`:ref(IMP,'E'+origin);
    const ifValid=x=>`=IF(${checked}="有效",${x},IF(${checked}="","","n.a."))`;
    const rounded=x=>`IF(COUNT(${x})=1,ROUND(${x},${d.digits}),"n.a.")`;
    const labelNum=x=>`TEXT(ROUND(${x},${d.digits}),"${d.fmt}")`;
    const method=curved?`"${raw?S_METHOD:P_METHOD}"`:eq;
    cell(s,`B${r}:G${r}`).formulas=[[name('B'),name('C'),ifValid(rounded(e)),ifValid(method),
      ifValid(`IF(COUNT(${lo},${hi})=2,${labelNum(lo)}&" - "&${labelNum(hi)},"n.a.")`),
      ifValid(`IF(COUNT(${r2})=1,ROUND(${r2},4),"n.a.")`)]];
    const warn=raw?(curved?ref(AUD,'J'+g.u):ref(AUD,'N'+g.v)):(d.pending?'"请核对单位"':'""');
    const extra=`IF(${warn}<>""," "&${warn},"")`;
    const small=`IF(AND(COUNT(${e})=1,D${r}=0)," 增大小数位","")`;
    fx(s,'I'+r,`IF(${checked}="有效",TRIM(${quality(r2)}&${extra}&${small}),${checked})`);
    fx(s,'J'+r,`IF(${checked}="","","${raw?(curved?'S 型拟合':'逐点拟合'):'对数换算'}")`);
    cell(s,'I'+r).format.rowHeight=noticeHeight(g.fit,curved);
  });
  if(num>12)s.freezePanes.freezeRows(7);
}
function build(d){
  prepare(d);
  d.fmt='0.'+'0'.repeat(d.digits);
  const w=Workbook.create({defaultFont:'等线'});
  w.calculationSettings={...w.calculationSettings,mode:'auto'};
  const names=d.empty?[RAW,OUT,AUD]:[OUT,...(d.groups.length?[RAW,AUD]:[]),...(d.imported.length?[IMP]:[])];
  const tables=Object.fromEntries(names.map(n=>[n,w.worksheets.add(n)]));
  if(tables[RAW]){
    inputSheet(tables[RAW],d);
    if(d.method==='sigmoid')sigmoidAudit(tables[AUD],tables[RAW],d);
    else{
      auditFrame(tables[AUD],d);
      d.groups.forEach((g,i)=>audit(tables[AUD],tables[RAW],g,i,d));
    }
  }
  if(tables[IMP])prismSheet(tables[IMP],d);
  report(tables[OUT],d);
  w.cacheEC?.(tables,d,{RAW,OUT,AUD,IMP,S_METHOD,P_METHOD,diagnostics});
  w.recalculate();return w;
}
function verify(w,d){
  const s=w.worksheets.getItem(OUT);
  const data=[...d.groups,...d.imported];
  const titles=cell(s,'B7:G7').values[0];
  const lines=[titles];
  if(!titles[2]?.includes(d.unit))throw Error('请核对浓度单位 '+titles[2]);
  function compare(a,k,v,tol=1e-8){
    const z=val(a,k);
    if(v==null&&(blank(z)||z==='n.a.'))return;
    if(z===v||(numeric(v)&&numeric(z)&&Math.abs(v-z)<=tol*Math.max(1,Math.abs(v))))return;
    throw Error(`复算不一致 ${a.name}!${k} 应为 ${v}，实际 ${z}`);
  }
  data.forEach((g,i)=>{
    const r=i+8;
    if(cell(s,`B${r}:G${r}`).formulas[0].some(f=>!f))throw Error('结果公式缺失');
    if(d.empty){compare(s,'D'+r,null);return;}
    const f=g.fit;
    if(f&&d.method==='sigmoid'){
      const a=w.worksheets.getItem(AUD);
      compare(a,'B'+g.u,'有效');
      for(const [c,x] of [['C',f.n],['D',f.levels],['E',f.df],['F',f.ec50],['G',f.lower],['H',f.upper],['I',f.r2]])compare(a,c+g.u,x);
    }else if(f){
      const a=w.worksheets.getItem(AUD);
      const obs=[['C',f.n],['D',f.levels],['E',f.df],['K',f.slope],['L',f.intercept],['N',f.r2]];
      for(const [c,x] of obs)compare(a,c+g.u,x);
      for(const [c,x] of [['B',f.critical],['H',f.logEC50],['I',f.logLower],['J',f.logUpper],['K',f.ec50],['L',f.lower],['M',f.upper]])compare(a,c+g.v,x);
    }
    const [est,l,h,r2]=f?[f.ec50,f.lower,f.upper,f.r2]:[10**g.x,10**g.l,10**g.u,g.r];
    compare(s,'B'+r,g.fungus);compare(s,'C'+r,g.compound);
    const rounded=(x,v,n)=>{if(x==null?v!=='n.a.':!numeric(v)||Math.abs(x-v)>0.50001*10**(-n))throw Error('第 '+r+' 行数值复核失败 '+x+' / '+v);};
    const row=cell(s,`B${r}:G${r}`).values[0];
    rounded(est,row[2],d.digits);rounded(r2,row[5],4);
    if(l==null||h==null)compare(s,'F'+r,'n.a.');
    else{
      const ci=String(row[4]).split(' - ').map(Number);
      rounded(l,ci[0],d.digits);rounded(h,ci[1],d.digits);
    }
    const caution=r2Warning(r2);
    if(caution&&!String(val(s,'I'+r)).includes(caution))throw Error('第 '+r+' 行 R² 提示与未舍入结果不一致。');
    if(d.method==='sigmoid')compare(s,'E'+r,f?S_METHOD:P_METHOD);
    else if(!f)compare(s,'E'+r,g.equation);
    else {
      const m=String(row[3]).match(/^Y = ([-+0-9.E]+)\*X ([-+]) ([0-9.E+-]+)$/);
      if(!m||![[Number(m[1]),f.slope],[Number(m[2]+m[3]),f.intercept]].every(([a,b])=>Math.abs(a-b)<=0.00051*Math.max(1e-12,Math.abs(b))))
        throw Error('请核对第 '+r+' 行方程 '+row[3]);
    }
    const text=(x,p)=>numeric(x)?x.toFixed(p):x;
    lines.push([...row.slice(0,2),text(row[2],d.digits),row[3],row[4],text(row[5],4),val(s,'I'+r)]);
  });
  lines[0]=[...titles,'复核提示'];
  return '\uFEFF'+lines.map(a=>a.join('\t')).join('\r\n')+'\r\n';
}
async function preview(w,dir){
  await fs.mkdir(dir,{recursive:true});
  for(const s of w.worksheets.items){
    const box=({[RAW]:'A1:H24',[AUD]:'A1:Q24',[IMP]:'A1:L12',[OUT]:'A1:J14'})[s.name];
    const b=await w.render({sheetName:s.name,range:box,scale:1,format:'png'});
    await fs.writeFile(path.join(dir,s.name+'.png'),new Uint8Array(await b.arrayBuffer()));
    const table=await w.inspect({kind:'table',range:s.name+'!'+box,include:'values,formulas',tableMaxRows:24,tableMaxCols:18,maxChars:8000});
    await fs.writeFile(path.join(dir,s.name+'.txt'),table.ndjson);
  }
}
export async function publish(out,d){
  if(d.directRates)return (await import('./editor.mjs')).publishRates(out,d);
  if(d.diameter){
    if(d.unit!==d.diameter.unit)throw Error('不得更改直径表的单位。');
    return publishDiameter(out,selectAndFit(d.diameter,d.method??'linear',d.selection),'fit',d.digits??3);
  }
  const tsv=out.slice(0,-5)+'.tsv';
  for(const p of d.empty?[out]:[out,tsv])if(await fs.stat(p).catch(()=>null))throw Error('不会覆盖已有文件 '+p);
  const w=build(d);
  verify(w,d);
  await fs.mkdir(path.dirname(out),{recursive:true});
  const folder=await fs.mkdtemp(path.join(path.dirname(out),'.ec50-'));
  const temp=path.join(folder,'ec50.xlsx');
  try{
    const x=await SpreadsheetFile.exportXlsx(w);
    await x.save(temp);
    const saved=await open(temp);
    const content=verify(saved,d);
    await checkErrors(saved);
    if(process.env.ASSAY_PREVIEW)await preview(saved,process.env.ASSAY_PREVIEW);
    if(!d.empty)await fs.writeFile(tsv,content,{flag:'wx'});
    await fs.copyFile(temp,out,1);
  }finally{
    for(const f of [temp,temp+'.inspect.ndjson'])await fs.unlink(f).catch(()=>{});
    await fs.rmdir(folder).catch(()=>{});
  }
  const warnings=d.groups.flatMap(g=>g.fit?.warnings.map(m=>[g.fungus,g.compound,m].join(' '))||[]);
  for(const g of d.imported)if(r2Warning(g.r))warnings.push([g.fungus,g.compound,r2Warning(g.r)].join(' '));
  if(d.pending)warnings.push('导入的对数结果未注明单位，请核对。');
  console.log(JSON.stringify({out,method:d.method,unit:d.unit,digits:d.digits,fit:d.empty?0:d.groups.length,imported:d.imported.length,warnings}));
}
async function main([cmd,out,...args]){
  const options={},pos=[];
  for(const x of args){
    const m=x.match(/^--(unit|digits|method|group)=(.+)$/);
    if(m)options[m[1]]=m[2];else pos.push(x);
  }
  if(!out?.toLowerCase().endsWith('.xlsx')||!['template','fit'].includes(cmd)||
      (cmd==='fit'?pos.length!==1:pos.length>2))
    throw Error('用法: ec50.mjs template 输出.xlsx [组数 每组行数] 或 fit 输出.xlsx 输入.xlsx [--method=linear|sigmoid] [--digits=3] [--unit=μM]');
  const digits=Number(options.digits??3);
  if(cmd==='template'){
    if(options.group)throw Error('仅 EC50 直径数据拟合支持 --group 选组。');
    const n=Number(pos[0]??6),capacity=Number(pos[1]??8);
    if(!Number.isInteger(n)||n<1||n>100)throw Error('组数为 1 至 100。');
    if(options.method==='sigmoid'&&capacity<5)throw Error('S 型拟合模板至少预留 5 个浓度。');
    return publish(out,{groups:Array.from({length:n},()=>({rows:[]})),imported:[],unit:options.unit??'μM',method:options.method,empty:true,capacity,digits});
  }
  const d=await loadEC(pos[0]);
  if(options.group){
    if(!d.diameter&&!d.directRates)throw Error('仅 EC50 直径和百分数录入表支持 --group 选组。');
    d.selection=Number(options.group);
  }
  d.method=options.method??d.method;
  if(d.unit&&options.unit&&options.unit!==d.unit)throw Error('输入表已有浓度单位，不可直接替换单位。');
  d.pending=!options.unit&&(d.unit===null||d.pending);
  if(d.pending)console.warn('原表没有浓度单位，暂用参考示例的单位，请在使用前核对。');
  return publish(out,{...d,capacity:Math.max(6,...d.groups.map(g=>g.rows.length)),unit:options.unit??d.unit??'μM',digits});
}
if(process.argv[1]&&path.resolve(process.argv[1])===fileURLToPath(import.meta.url)){
  const cli=process.argv.slice(2);
  const withPlots=cli.includes('--plots');
  const params=cli.filter(a=>a!=='--plots');
  main(params).then(async()=>{
    if(!withPlots||params[0]==='template'||params[0]==='detailed')return;
    const {fromFiles}=await import('./plots.mjs');
    await fromFiles(params[1].slice(0,-5)+'-figures',['ec50='+params[1],'--direction=both',...params.filter(s=>s.startsWith('--digits='))]);
  }).catch(e=>{console.error(e.stack?.slice(-1600)||String(e));process.exitCode=1;});
}
