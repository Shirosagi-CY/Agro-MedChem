"""Write self-contained VMD views, area plots and a portable offline result."""
from html import escape
from pathlib import Path
import os
import shutil
import csv
import subprocess
import tempfile
from mw import require, save, binary


def render_view(exe,folder,mode):
    from PIL import Image
    path=Path(exe or os.getenv('VMD_EXE','vmd'))
    if not exe and not os.getenv('VMD_EXE') and not shutil.which('vmd') and os.name=='nt':
        for root in ['ProgramFiles','ProgramFiles(x86)']:
            test=Path(os.getenv(root,'.'))/'University of Illinois'/'VMD'/'vmd.exe'
            if test.is_file():
                path=test
                break
    path=binary(path,[])
    env=os.environ.copy()
    if os.name=='nt':
        env['VMDDIR']=str(path.parent)
    # VMD may return 0 for Tcl errors. Check the post-render sentinels and image.
    with tempfile.TemporaryDirectory(prefix='agrovmd_') as td:
        wd=Path(td)
        for name in (['density.cub','ESP.cub'] if mode!='points' else ['mol.pdb','vtx.pdb','point-values.txt'])+[
                      'config.tcl','draw.tcl',mode+'.vmd']:
            shutil.copyfile(folder/name,wd/name)
        save(wd/'render.tcl','if {[catch {\nsource '+mode+'.vmd\nrender TachyonInternal view.tga\n'
             'puts "AGRO_RENDER_OK"\n} err]} {puts $errorInfo}\nquit\n')
        with (folder/(mode+'-vmd.log')).open('xb') as log:
            p=subprocess.run([str(path),'-dispdev','text','-size','1400','1400','-eofexit','-e','render.tcl'],
                  cwd=td,env=env,stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT,
                  timeout=1200,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        log=(folder/(mode+'-vmd.log')).read_text(errors='replace')
        require(p.returncode==0 and 'AGRO_ESP_OK '+mode in log and 'AGRO_RENDER_OK' in log and
                (wd/'view.tga').is_file(),'VMD render failed, see '+mode+'-vmd.log')
        with Image.open(wd/'view.tga') as im:
            require(im.convert('L').getextrema()[0]<180,'Blank image')
            im.save(folder/(mode+'.png'))


def chart(folder,info,rows):
    unit=info['unit']
    lo,hi=info['limits']
    axis='#334155'
    def label(x,y,text,size=15,align='middle'):
        return f'<text x="{x}" y="{y}" fill="{axis}" font-size="{size}" text-anchor="{align}">{text}</text>'
    def start(height):
        return (f'<svg xmlns="http://www.w3.org/2000/svg" width="210mm" height="{210*height/800:.5f}mm" '
                f'viewBox="0 0 800 {height}" stroke-width="{800*25.4/(72*210):.8f}" '
                'font-family="Arial"><rect width="100%" height="100%" fill="white"/>')
    defs=('<defs><linearGradient id="bwr"><stop stop-color="#0000ff"/>'
          '<stop offset=".5" stop-color="#fff"/><stop offset="1" stop-color="#ff0000"/></linearGradient></defs>')
    def ticks(y):
        return ''.join(label(80+i*170,y,f'{lo+i*(hi-lo)/4:.5g}') for i in range(5))
    bar=start(105)+defs+'<rect x="80" y="12" width="680" height="25" fill="url(#bwr)" stroke="#ccd4df"/>'
    save(folder/'colorbar.svg',bar+ticks(59)+label(420,91,f'ESP ({unit})',18)+'</svg>')
    h=start(383)+label(80,30,'Surface area (%)',17,'start')
    high=max(r['area_percent'] for r in rows)*1.06
    for i in range(5):
        y=310-i*65
        h+=f'<path d="M72 {y}h8" stroke="{axis}"/>'+label(68,y+5,f'{high*i/4:.3g}',14,'end')
        if i<4:
            h+=f'<path d="M76 {y-32.5}h4" stroke="{axis}"/>'
    dx=680/len(rows)
    for i,row in enumerate(rows):
        height=260*row['area_percent']/high
        color='#454B87' if row['center']<0 else '#B33422'
        tip=(f"{row['lower']:.5g} … {row['upper']:.5g} {unit} | "
             f"{row['area_A2']:.4f} Å² | {row['area_percent']:.4f}%")
        h+=(f'<rect x="{80+i*dx+.04*dx}" y="{310-height}" width="{.92*dx}" height="{height}" '
            f'fill="{color}"><title>{tip}</title></rect>')
    h+=f'<path d="M80 50v260h680" stroke="{axis}" fill="none"/>'
    save(folder/'histogram.svg',h+ticks(336)+label(420,370,f'ESP ({unit})',18)+'</svg>')


def plot(folder,info,rows,vmd,render):
    lo,hi=info['limits']
    unit=info['unit']
    def mark(r):
        color='blue' if r['kind']=='min' else 'red'
        return '{%s %s %s %s %s}'%(color,*[float(r[j]) for j in ('x_A','y_A','z_A','value')])
    marks=' '.join(mark(info[k]) for k in ('min','max'))
    with (folder/'extrema.csv').open(encoding='utf-8-sig') as f:
        points=' '.join(mark(r) for r in csv.DictReader(f))
    save(folder/'config.tcl',f'set lo {lo:.12g}\nset hi {hi:.12g}\nset unit {{{unit}}}\nset marks {{{marks}}}\nset locals {{{points}}}\n')
    shutil.copyfile(Path(__file__).with_name('draw.tcl'),folder/'draw.tcl')
    for mode in ('iso','points','extrema'):
        save(folder/(mode+'.vmd'),'set agdir [file dirname [file normalize [info script]]]\n'
             'source [file join $agdir draw.tcl]\nagro_esp $agdir '+mode+'\n')
        if render:
            render_view(vmd,folder,mode)
    chart(folder,info,rows)
    title=escape(info['label'])
    content=(f'<h1>{title}</h1><p>表面静电势 · {unit}　｜　ρ = 0.001 a.u.　｜　'
             f'表面积 {info["area_A2"]:.4f} Å²　｜　色标 {lo:.6g} 至 {hi:.6g} {unit}</p>')
    content+='<table><tr><th>表面极值</th><th>ESP ('+unit+')</th><th>X (Å)</th><th>Y (Å)</th><th>Z (Å)</th><th>最近原子 · 文件行</th></tr>'
    for k,t in [('min','最小值'),('max','最大值')]:
        r=info[k]
        content+=f'<tr class="{k}"><th>{t}</th><td>{r["value"]:.8g}</td>'
        content+=''.join(f'<td>{r[j+"_A"]:.6f}</td>' for j in 'xyz')
        content+=f'<td>{r["nearest_file_row"]}</td></tr>'
    content+='</table><section>'
    if render:
        content+='<div><img id="v" src="iso.png"><center><button onclick="document.getElementById(\'v\').src=\'iso.png\'">等值面</button> <button onclick="document.getElementById(\'v\').src=\'points.png\'">点云</button></center></div>'
    content+='<div><h2>按静电势分区的表面积</h2><object data="histogram.svg"></object><img src="colorbar.svg"></div></section>'
    content+='<p>坐标沿用波函数文件坐标系。蓝球和红球分别标出全局极小值与极大值。每组柱高来自 Multiwfn 表面积积分。</p>'
    content+=' '.join(f'<a href="{p}">{p}</a>' for p in ['histogram.csv','extrema.csv','esp.json','iso.vmd','points.vmd','extrema.vmd','density.cub','ESP.cub']+(['extrema.png'] if render else []))
    save(folder/'index.html','''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>'''+title+''' | ESP</title><style>
body{max-width:1140px;margin:4vh auto;padding:0 3vw;font:16px/1.65 system-ui,sans-serif;color:#142d44}
h1{font-size:32px;margin:0}h2{font-size:19px}table{width:100%;text-align:right;border-collapse:collapse;font-variant-numeric:tabular-nums}
td,th{padding:10px;border-bottom:1px solid #d5dfe7}.min{color:#174dac}.max{color:#b63338}
section{display:flex;align-items:center;gap:2vw}div{flex:1}object,img{width:100%;display:block}
a,button{color:#164d86;background:#edf4fa;padding:6px 12px;border:0;border-radius:5px;display:inline-block;margin:4px;cursor:pointer}
@media(max-width:720px){section{display:block}table{display:block;overflow-x:auto;font-size:13px}}
</style>'''+content+'</html>')
