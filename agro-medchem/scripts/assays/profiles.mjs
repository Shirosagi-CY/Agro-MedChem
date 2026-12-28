// Join measured records by compound ID within one source workbook only.
import {allowed} from './plot-core.mjs';
export function profileGroup(groups){
  if(groups.length<3)return null;
  const ids=new Map(),codes=new Map();
  groups.forEach((g,i)=>{
    for(const a of g.rows){
      const id=a.compound??a.name;
      if(codes.has(a.name)&&codes.get(a.name)!==id)throw Error('同一展示名称对应多个化合物编号，不能合并。');
      codes.set(a.name,id);
      if(!ids.has(a.name))ids.set(a.name,new Map());
      const map=ids.get(a.name);
      if(map.has(i))throw Error('同一真菌中有重复化合物标识，请区分浓度和批次。');
      map.set(i,a.mean);
    }
  });
  const candidates=Array.from(ids).filter(([,m])=>m.size>=3);
  if(candidates.length<2)return null;
  // A frequently observed pair makes a usable initial subset even with missing cells.
  const sorted=candidates.slice().sort((a,b)=>b[1].size-a[1].size);
  let keys=[],shared=[];
  for(let i=0;i<sorted.length-1&&!keys.length;i++){
    const [id,a]=sorted[i];
    for(let j=i+1;j<sorted.length;j++){
      const [other,b]=sorted[j];
      const common=[...a.keys()].filter(k=>b.has(k));
      if(common.length>=3){keys=[id,other];shared=common.slice(0,8);break;}
    }
  }
  if(!keys.length)return null;
  const third=candidates.find(([id,r])=>!keys.includes(id)&&shared.every(k=>r.has(k)));
  if(third)keys.push(third[0]);
  const chosen=ids=>{const names=new Set(ids);return (v,i,pre)=>{
    if(allowed(v)&&v.length<=23)return v;
    let code=pre+(i+1);
    while(names.has(code))code+='a';
    names.add(code);return code;
  }};
  const label=chosen(groups.map(g=>g.name)),key=chosen(candidates.map(a=>a[0]));
  const demo=groups.some(g=>g.title.includes('(simulated)'));
  return {kind:'profile',name:'跨真菌抑制率'+(demo?'（模拟数据）':''),title:'Growth inhibition (%)'+(demo?' (simulated)':''),
    fungi:groups.map((g,i)=>({name:g.name,label:label(g.name,i,'F'),selected:shared.includes(i)})),
    rows:candidates.map(([name,v],i)=>({name,compound:codes.get(name),label:key(name,i,'C'),selected:keys.includes(name),values:groups.map((_,j)=>v.get(j)??null)})),
    omitted:[...ids.keys()].filter(k=>ids.get(k).size<3).map(k=>k+' 有效真菌数不足 3，未列入跨真菌比较。')};
}

export function profileExample(){
  const m=[[87,72,51,89,67,58,83,66],[62,91,74,55,81,68,46,89],[48,56,88,77,49,93,64,-4]];
  const groups=Array.from({length:8},(_,j)=>({
    name:'F'+String(j+1).padStart(2,'0'),title:'Inhibition (simulated)',
    rows:m.map((v,i)=>({name:'C0'+(i+1),mean:v[j]}))
  }));
  groups[1].rows.reverse();
  return {...profileGroup(groups),source:'八种真菌和三种化合物的模拟均值，仅作展示'};
}
