// Optional workbook thumbnails. Publication plots have a separate, exact
// renderer; these previews approximate Excel font metrics and column widths.
import {dependency} from './runtime.mjs';
const hex=(c,fallback)=>c?.argb?'#'+c.argb.slice(-6):fallback;
const offsets=(n,measure)=>{
  const positions=[0];
  for(let j=0;j<n;j++)positions.push(positions[j]+Math.round(measure(j)));
  return positions;
};
function display(x,pattern){
  if(!Number.isFinite(x))return String(x??'');
  const m=pattern?.match(/^0(?:\.(0+))?(%)?$/);
  return m?(m[2]?100*x:x).toFixed(m[1]?.length||0)+(m[2]||''):String(x);
}
function lines(ctx,text,maxWidth){
  const out=[];
  let current='';
  for(const c of text){
    if(c==='\n'||(current&&ctx.measureText(current+c).width>maxWidth)){
      out.push(current);current='';
    }
    if(c!=='\n')current+=c;
  }
  return out.concat(current);
}
export function thumbnail(a,read,scale){
  const {createCanvas,GlobalFonts}=dependency('@napi-rs/canvas');
  const font=['Microsoft YaHei','Noto Sans CJK SC','DengXian','SimSun'].find(f=>GlobalFonts.has(f))||'sans-serif';
  const {s,r,c,h,w}=a;
  const xs=offsets(w,i=>(s.getColumn(c+i).width||9)*7.5+4);
  const ys=offsets(h,i=>(s.getRow(r+i).height||15)*4/3);
  const canvas=createCanvas(Math.ceil(xs[w]*scale),Math.ceil(ys[h]*scale));
  const ctx=canvas.getContext('2d');
  ctx.scale(scale,scale);
  ctx.fillStyle='#ffffff';ctx.fillRect(0,0,xs[w],ys[h]);
  a.each((cell,i,j)=>{
    const x=xs[j],y=ys[i],x1=xs[j+1],y1=ys[i+1];
    ctx.fillStyle=hex(cell.fill?.fgColor,'#ffffff');
    ctx.fillRect(x,y,x1-x,y1-y);
    const segments={top:[x,y,x1,y],bottom:[x,y1,x1,y1],left:[x,y,x,y1],right:[x1,y,x1,y1]};
    for(const [key,coords] of Object.entries(segments)){
      const edge=cell.border?.[key];
      if(!edge)continue;
      if(key==='left'&&j&&s.getCell(r+i,c+j-1).master===cell.master)continue;
      if(key==='right'&&j+1<w&&s.getCell(r+i,c+j+1).master===cell.master)continue;
      ctx.strokeStyle=hex(edge.color,'#bcc6cb');ctx.beginPath();
      ctx.moveTo(coords[0],coords[1]);ctx.lineTo(coords[2],coords[3]);ctx.stroke();
    }
  });
  a.each((cell,i,j)=>{
    const value=read(cell),text=display(value,cell.numFmt);
    if(!text)return;
    const f=cell.font||{},layout=cell.alignment||{},size=(f.size||11)*4/3;
    let end=j+1;
    const align=layout.horizontal||(typeof value==='number'?'right':'left');
    while(end<w){
      const next=s.getCell(r+i,c+end);
      if(next.master===cell||(!cell.isMerged&&align==='left'&&read(next)==null&&!next.isMerged))end++;
      else break;
    }
    const x=xs[j],y=ys[i],ww=xs[end]-x,hh=ys[i+1]-y;
    ctx.save();ctx.beginPath();ctx.rect(x,y,ww,hh);ctx.clip();
    ctx.fillStyle=hex(f.color,'#153549');
    ctx.font=(f.bold?'bold ':'')+size+'px Arial, "'+font+'", sans-serif';
    ctx.textBaseline='middle';ctx.textAlign=align;
    const rows=layout.wrapText?lines(ctx,text,ww-8):[text];
    const xx=x+(align==='right'?ww-4:align==='center'?ww/2:4);
    rows.forEach((v,k)=>ctx.fillText(v,xx,y+hh/2+(k-(rows.length-1)/2)*size*1.15));
    ctx.restore();
  });
  return canvas.toBuffer('image/png');
}
