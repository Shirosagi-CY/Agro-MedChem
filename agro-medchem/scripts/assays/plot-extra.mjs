// The same drawing routines are used by Node exports and the standalone page.
import {displayAllowed,asColor,sequence,defaults,scene,auditText,makeScene,W,ink,rule,ticks,formatTick,header,notes,minorTicks,switchFungusMode,fungusFace} from './plot-core.mjs';

export const isMulti=g=>['profile','esp','rmsf','rmsd','trend'].includes(g.kind);
export function configure(g){
  const o=defaults(g);
  if(g.naming&&g.kind!=='profile')switchFungusMode(g,o,g.naming.mode);
  if(!isMulti(g))return o;
  o.colors=g.rows.map((a,i)=>sequence[i%8]);
  o.show=g.rows.map((a,i)=>a.selected??i<Math.min(g.kind==='esp'?8:4,g.rows.length));
  o.values=false;
  if(g.kind==='profile'){
    o.view='radar';
    o.fungi=g.fungi.map(f=>f.selected);
    o.flabels=g.fungi.map(f=>f.label);
    if(g.naming)switchFungusMode(g,o,g.naming.mode);
  }
  if(g.kind==='esp')o.bin=Object.keys(g.bins)[0];
  if(g.kind==='trend'||g.kind==='rmsd')o.window=0;
  if(g.yTitle==='Hydrogen bonds'){
    o.title=g.preview?'Hydrogen bonds (simulated)':'';
    o.labels=o.labels.map(s=>s.replace(/ \/ Protein-LIG$/,''));
    o.colors[0]='#C16150';
    if(o.colors.length>1)o.colors[1]='#51ADB2';
  }
  return o;
}
export function selectedRows(g,o){
  return g.rows.flatMap((r,i)=>o.show[i]?[{...r,index:i,label:o.labels[i],color:asColor(o.colors[i]),
    values:g.kind==='esp'?g.bins[o.bin].series[i].values:r.values}]:[]);
}
function pathLine(sc,points,c,closed=false,fill=false,alpha=1){
  if(points.length===1)sc.dot(...points[0],2.3,c);
  if(points.length>1)sc.draw.push({kind:'path',points,c,closed,fill,alpha});
}
function legend(sc,rows,top,bars=false){
  let lines=[[]],width=0;
  for(const row of rows){
    const item=sc.measure(row.label,10,true)+31;
    if(item>W-44)throw Error('请缩短图例名称。');
    if(width+item>W-39){lines.push([]);width=0;}
    lines.at(-1).push({row,item});width+=item;
  }
  for(const line of lines){
    let x=(W-line.reduce((n,r)=>n+r.item,0)+9)/2;
    for(const {row:r,item} of line){
      if(bars)sc.rect(x,top-4,13,8,r.color);
      else{sc.line(x,top,x+16,top,r.color);sc.dot(x+8,top,3.2,r.color);}
      sc.text(r.label,x+20,top,10,'start',true,ink,0,r.index);x+=item;
    }
    top+=16;
  }
  return top;
}
function startScene(o,measure,rows,left,bar=false){
  const sc=makeScene(0,measure);
  header(sc,o,left);
  const top=o.title?43:16;
  const y=o.legend?legend(sc,rows,top,bar)+10:top;
  return {sc,y};
}
function scaleY(sc,left,right,top,bottom,low,high,unit,step20=false){
  const sy=n=>bottom-(n-low)/(high-low)*(bottom-top);
  const majors=step20?[0,20,40,60,80,100]:ticks(low,high,6);
  for(const tick of majors){
    const y=sy(tick);
    sc.line(left-4,y,left,y);sc.text(formatTick(tick),left-8,y,9.5,'end');
  }
  minorTicks(sc,majors,sy,left);
  sc.line(left,top,left,bottom);sc.line(left,bottom,right,bottom);
  sc.text(unit,15,(top+bottom)/2,11,'middle',true,ink,-90);
  return sy;
}
function profileFigure(g,o,rows,measure){
  const axes=g.fungi.flatMap((f,i)=>o.fungi[i]?[{index:i,label:o.flabels[i],name:f.name,
    face:fungusFace(g.naming?.entries[i],o.fungusMode,o.flabels[i])}]:[]);
  const n=axes.length;
  if(n<3||n>8||rows.length<2||rows.length>3)throw Error('请选择 3–8 种真菌和 2–3 种化合物。');
  if(axes.some(f=>!displayAllowed(f.label))||new Set(axes.map(f=>f.label)).size<n)throw Error('请给每种真菌设置不同的有效图签。');
  for(const r of rows)for(const a of axes)if(!Number.isFinite(r.values[a.index]))throw Error('缺少 '+r.name+' 在 '+a.name+' 的读数。请更改勾选项，缺测值不会补零。');
  const values=rows.map(r=>axes.map(a=>Math.max(0,r.values[a.index])));
  const negative=rows.some(r=>axes.some(a=>r.values[a.index]<0));
  const {sc,y}=startScene(o,measure,rows,31);
  const widthOf=(a,size=10)=>measure(a.label,size,!a.face,a.face);
  const longest=Math.max(...axes.map(a=>widthOf(a)));
  let edge;
  if(o.view==='radar'){
    const cx=W/2,radius=147,cy=y+radius+27;
    const point=(i,r)=>[cx+r*Math.sin(i*2*Math.PI/n),cy-r*Math.cos(i*2*Math.PI/n)];
    // The only axis is the calibrated radius. No polygon grid or guide spokes.
    axes.forEach((a,i)=>{
      const [x,y2]=point(i,radius+15);
      const anchor=Math.abs(x-cx)<5?'middle':x>cx?'start':'end';
      const available=anchor==='middle'?W-24:Math.min(x,W-x)-11;
      let lines=[a.label],size=10;
      const fits=()=>lines.every(s=>measure(s,size,!a.face,a.face)<=available);
      if(!fits()&&a.label.includes(' '))lines=a.label.trim().split(/\s+/);
      while(!fits()&&size>8)size-=.5;
      if(!fits()||lines.length>3)throw Error('请缩短真菌图签以适应雷达图。');
      lines.forEach((s,k)=>sc.text(s,x,y2+(k-(lines.length-1)/2)*12,size,anchor,!a.face,ink,0,undefined,a.face));
    });
    rows.forEach((r,i)=>pathLine(sc,values[i].map((v,j)=>point(j,radius*v/100)),r.color,true,true));
    sc.line(cx,cy,cx,cy-radius);
    minorTicks(sc,[0,20,40,60,80,100],v=>cy-radius*v/100,cx);
    for(let k=0;k<=100;k+=20){
      const yy=cy-radius*k/100;
      sc.line(cx-4,yy,cx,yy);
      const label=k+'%',tw=measure(label,8.5,false);
      sc.rect(cx-10-tw,yy-5,tw+4,10,'#FFFFFF');sc.text(label,cx-8,yy,8.5,'end');
    }
    rows.forEach((r,i)=>values[i].forEach((v,j)=>sc.dot(...point(j,radius*v/100),3.3,r.color)));
    edge=cy+radius*(n%2?Math.cos(Math.PI/n):1)+32;
  }else{
    const left=55,right=W-23,bottom=y+222,step=(right-left)/n;
    const X=i=>left+(i+.5)*step;
    const Y=scaleY(sc,left,right,y,bottom,0,100,'Inhibition (%)',true);
    const rotate=longest+6>step;
    if(longest>235)throw Error('请缩短真菌图签。');
    axes.forEach((a,i)=>{
      sc.line(X(i),bottom,X(i),bottom+4);
      sc.text(a.label,X(i),bottom+(rotate?9:15),10,rotate?'end':'middle',!a.face,ink,rotate?-90:0,undefined,a.face);
    });
    rows.forEach((r,i)=>{
      const pts=values[i].map((v,j)=>[X(j),Y(v)]);
      pathLine(sc,pts,r.color);
      pts.forEach(p=>sc.dot(...p,3.4,r.color));
    });
    edge=bottom+(rotate?longest+19:30);
  }
  if(o.values){
    const rowWidth=Math.max(...rows.map(a=>measure(a.label,9,true)))+8;
    const pitch=(W-36-rowWidth)/n;
    if(pitch<31)throw Error('请缩短图签以显示数值。');
    sc.line(18,edge,W-18,edge,rule);edge+=12;
    const mid=i=>18+rowWidth+pitch*(i+.5);
    axes.forEach((a,i)=>{
      const small=widthOf(a,9)>pitch-3;
      sc.text(small?'#'+(i+1):a.label,mid(i),edge,9,'middle',small||!a.face,ink,0,undefined,small?null:a.face);
    });
    rows.forEach((r,i)=>{
      edge+=15;sc.rect(18,edge-4,3,8,r.color);sc.text(r.label,25,edge,9,'start',true,ink,0,r.index);
      values[i].forEach((v,j)=>sc.text(Math.round(v+1e-9)+'%',mid(j),edge,9,'middle'));
    });
    edge+=13;
  }
  if(negative){notes(sc,['Negative means are displayed at 0%. Original values are retained in the data table.'],18,edge);edge+=17;}
  sc.height=Math.ceil(edge+7);
  return sc;
}
function espFigure(g,o,rows,measure){
  const {edges}=g.bins[o.bin],n=edges.length-1;
  const {sc,y}=startScene(o,measure,rows,53,true);
  const left=53,right=W-22,bottom=y+222,step=(right-left)/n;
  if(step/rows.length<1.3)throw Error('数据过密，请改用较宽区间或减少化合物。');
  const high=Math.max(1,...rows.map(a=>Math.max(...a.values)))*1.08;
  const Y=scaleY(sc,left,right,y,bottom,0,high,'Surface area (%)');
  const sx=i=>left+i*step;
  const skip=Math.max(1,Math.ceil((Math.max(...edges.map(v=>measure(String(v),9,false)))+6)/step));
  edges.forEach((v,i)=>{
    const labelled=Math.round(v/Number(o.bin))%skip===0;
    sc.line(sx(i),bottom,sx(i),bottom+(labelled?4:2));
    if(labelled)sc.text(String(v),sx(i),bottom+14,9,'middle');
  });
  const dw=step*.81/rows.length;
  rows.forEach((row,j)=>row.values.forEach((p,i)=>{
    const x=sx(i)+.095*step+dw*j;
    if(p>0)sc.rect(x,Y(p),dw*.96,bottom-Y(p),row.color);
  }));
  sc.text('Electrostatic potential (kcal/mol)',(left+right)/2,bottom+34,11,'middle',true);
  if(o.legend)notes(sc,['Bin width = '+o.bin+' kcal/mol. Each distribution is normalized to its own total surface area.'],18,bottom+49);
  sc.height=Math.ceil(bottom+(o.legend?75:49));
  return sc;
}
function limitsOf(rows){
  let min=Infinity,max=-Infinity;
  for(const r of rows)for(const v of r.values)if(Number.isFinite(v)){min=Math.min(min,v);max=Math.max(max,v);}
  if(!Number.isFinite(min))throw Error('没有可用的有限数值。');
  return [min,max];
}
// Non-overlapping time windows. Retain the last endpoint and leave empty windows disconnected.
export function timeBlocks(x,rows,width){
  const count=Math.max(1,Math.ceil((x.at(-1)-x[0])/width-1e-9));
  if(count>100000)throw Error('时间跨度过大，请选择原始序列或更宽的时间窗。');
  const blocks=Array.from({length:count},(_,i)=>({start:x[0]+i*width,end:Math.min(x.at(-1),x[0]+(i+1)*width),sum:rows.map(()=>0),n:rows.map(()=>0)}));
  x.forEach((v,i)=>{
    const b=blocks[Math.min(count-1,Math.floor((v-x[0])/width+1e-9))];
    rows.forEach((r,j)=>{if(Number.isFinite(r.values[i])){b.sum[j]+=r.values[i];b.n[j]++;}});
  });
  return blocks.map(b=>({x:(b.start+b.end)/2,values:b.sum.map((s,j)=>b.n[j]?s/b.n[j]:null)}));
}
function hydrogenFigure(g,o,rows,measure){
  const sc=makeScene(0,measure),left=61,right=W-24;
  const top=o.title?51:24,bottom=top+294;
  const a=g.x[0],b=g.x.at(-1);
  const maxCount=limitsOf(rows)[1];
  const keySize=rows.length<=3?16:11;
  const keyHeight=o.legend?rows.length*(keySize+7)+5:0;
  const max=Math.max(3,Math.ceil(maxCount*282/(282-keyHeight)));
  const X=t=>a===b?(left+right)/2:left+(right-left)*(t-a)/(b-a);
  const Y=v=>bottom-v/max*(bottom-top);
  const major=max<=8?Array.from({length:max+1},(_,i)=>i):ticks(0,max,6);
  const black=ink;
  header(sc,o,left);
  const xt=a===b?[a]:[a,(a+b)/2,b];
  for(let i=0;i<xt.length;i++){
    const x=X(xt[i]);
    sc.line(x,bottom,x,bottom+8,black);
    sc.text(formatTick(xt[i]),x,bottom+22,15,'middle',false,black);
    if(i)for(const f of [1,2]){
      const h=X(xt[i-1]+(xt[i]-xt[i-1])*f/3);
      sc.line(h,bottom,h,bottom+4,black);
    }
  }
  for(const k of major){
    sc.line(left-8,Y(k),left,Y(k),black);
    sc.text(String(k),left-13,Y(k),15,'end',false,black);
  }
  minorTicks(sc,major,Y,left,false,8);
  // Each point is an actual observation. Keep time gaps and use alpha for overlapping series.
  for(const r of [...rows].reverse()){
    let pts=[];
    const finish=()=>{pathLine(sc,pts,r.color,false,false,rows.length>1 ? .74 : 1);pts=[];};
    r.values.forEach((v,i)=>{
      if(!Number.isFinite(v)){finish();return;}
      if(!Number.isSafeInteger(v)||v<0)throw Error('原始氢键数应为非负整数。');
      pts.push([X(g.x[i]),Y(v)]);
    });
    finish();
  }
  sc.line(left,top,left,bottom,black);sc.line(left,bottom,right,bottom,black);
  sc.text('Number of H-bonds',16,(bottom+top)/2,17,'middle',false,black,-90);
  sc.text('Time (ns)',(left+right)/2,bottom+46,17,'middle',false,black);
  if(o.legend){
    const w=Math.max(...rows.map(r=>measure(r.label,keySize,true)));
    if(w>right-left-50)throw Error('请缩短图例名称。');
    const x=right-w-1;
    rows.forEach((r,i)=>{
      const y=top+5+i*(keySize+7);
      sc.line(x-34,y,x-6,y,r.color);
      sc.text(r.label,x,y,keySize,'start',true,black);
    });
  }
  sc.height=Math.ceil(bottom+64);
  return sc;
}
function motionFigure(g,o,rows,measure){
  if(g.yTitle==='Hydrogen bonds'&&!o.window)return hydrogenFigure(g,o,rows,measure);
  const domain=[g.x[0],g.x.at(-1)];
  if(o.window){
    const blocks=timeBlocks(g.x,rows,o.window);
    rows=rows.map((r,i)=>({...r,values:blocks.map(b=>b.values[i])}));
    g={...g,x:blocks.map(b=>b.x)};
  }
  const rmsf=g.kind==='rmsf',N=g.x.length;
  const left=57,right=W-23;
  const {sc,y}=startScene(o,measure,rows,left);
  const top=y+(rmsf?20:0),bottom=top+217;
  const [low,high]=limitsOf(rows);
  const close=low>0&&low>.48*high;
  const pad=Math.max((high-low)*.09,high*.025,1e-5);
  const min=close?Math.max(0,low-pad):Math.min(low,0),max=high+pad;
  const Y=scaleY(sc,left,right,top,bottom,min,max,g.yTitle);
  const a=rmsf?-.5:domain[0],b=rmsf?N-.5:domain[1];
  const X=v=>a===b?(left+right)/2:left+(right-left)*(v-a)/(b-a);
  const at=i=>X(rmsf?i:g.x[i]);
  if(rmsf){
    let last=-Infinity;
    for(let i=0;i<N;){
      let j=i+1;
      while(j<N&&g.chains[j]===g.chains[i])j++;
      const l=X(i-.5),r=X(j-.5),span=r-l;
      const name='Chain '+g.chains[i],ids=g.residueLabels||g.x;
      const range=name+'  ('+ids[i]+'–'+ids[j-1]+')';
      const tag=measure(range,10,true)<span-5?range:measure(name,10,true)<span-4?name:g.chains[i];
      if(measure(tag,10,true)>span+2)throw Error('单链区间过密，无法同时显示链标。');
      sc.rect(l+.5,top-19,Math.max(.5,span-1),14,'#EAF1F4');
      sc.text(tag,(l+r)/2,top-12,10,'middle',true);
      const label=k=>g.residueLabels?.[k]??String(g.x[k]);
      const endWidth=measure(label(j-1),9,false);
      for(let k=i;k<j;k++){
        const w=measure(label(k),9,false),pos=at(k);
        if(k!==i&&k!==j-1&&(g.x[k]%20||pos+w/2+9>at(j-1)-endWidth/2))continue;
        if(pos-w/2<last+6)continue;
        sc.line(pos,bottom,pos,bottom+4);sc.text(label(k),pos,bottom+14,9,'middle');
        last=pos+w/2;
      }
      i=j;
    }
  }else{
    for(const t of a===b?[a]:ticks(a,b,8)){
      sc.line(X(t),bottom,X(t),bottom+4);sc.text(formatTick(t),X(t),bottom+14,9.5,'middle');
    }
  }
  rows.forEach(r=>{
    let pts=[];
    const finish=()=>{pathLine(sc,pts,r.color);pts=[];};
    r.values.forEach((v,i)=>{
      if(g.breakBefore?.[i]||!Number.isFinite(v))finish();
      if(Number.isFinite(v))pts.push([at(i),Y(v)]);
    });
    finish();
  });
  sc.text(g.xTitle,(left+right)/2,bottom+34,11,'middle',true);
  if(o.window)notes(sc,['Mean per '+o.window+' ns interval. Non-overlapping windows.'],18,bottom+49);
  sc.height=Math.ceil(bottom+(o.window?75:49));
  return sc;
}
export function drawFigure(g,o,measure){
  if(!isMulti(g))return scene(g,o,measure);
  const rows=selectedRows(g,o);
  if(!rows.length||rows.length>8)throw Error('请勾选 1–8 条数据系列。');
  if(rows.some(r=>!displayAllowed(r.label))||new Set(rows.map(r=>r.label)).size!==rows.length)throw Error('请给所选系列填写不重复的有效图签。');
  if(g.kind==='profile')return profileFigure(g,o,rows,measure);
  if(g.kind==='esp')return espFigure(g,o,rows,measure);
  return motionFigure(g,o,rows,measure);
}
export function statisticsTSV(g,o){
  if(!isMulti(g))return auditText(g,o);
  const field=v=>typeof v==='string'?v.replace(/[\t\n\r]/g,' ').replace(/^[=+\-@]/,"'$&"):v??'';
  const data=[],append=r=>data.push(r.map(field).join('\t'));
  const profile=g.kind==='profile',esp=g.kind==='esp',rmsf=g.kind==='rmsf';
  const xs=profile?g.fungi.map(f=>f.name):esp?g.bins[o.bin].edges.slice(0,-1):g.x;
  const blocks=o.window?timeBlocks(g.x,g.rows,o.window):null;
  const prefix=profile?['fungus','label','shown']:esp?['lower_kcal/mol','upper_kcal/mol']:rmsf?['chain','residue','insertion']:['time_ns'];
  if(blocks)prefix.push('time_block_center_ns');
  append([...prefix,...g.rows.flatMap((r,i)=>{
    const tag=[r.name,o.labels[i],o.show[i]?'shown':'hidden',o.colors[i]].join(' / ');
    if(blocks)return [tag+' / raw '+g.yTitle,tag+' / '+o.window+' ns mean '+g.yTitle];
    return profile?[tag+' / raw %',tag+' / plotted %']:[tag+' / '+(esp?'area %':g.yTitle)];
  })]);
  xs.forEach((x,i)=>{
    const keys=profile?[x,o.flabels[i],+o.fungi[i]]:esp?[x,g.bins[o.bin].edges[i+1]]:rmsf?[g.chains[i],x,g.insertionCodes?.[i]]:[x];
    const k=blocks?Math.min(blocks.length-1,Math.floor((x-g.x[0])/o.window+1e-9)):null;
    if(blocks)keys.push(blocks[k].x);
    append([...keys,...g.rows.flatMap((r,j)=>{
      const value=esp?g.bins[o.bin].series[j].values[i]:r.values[i];
      if(blocks)return [value,blocks[k].values[j]];
      return profile?[value,value==null?null:Math.max(0,value)]:[value];
    })]);
  });
  return '\uFEFF'+data.join('\r\n')+'\r\n';
}
