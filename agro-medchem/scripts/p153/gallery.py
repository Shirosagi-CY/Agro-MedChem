"""Portable energy diagrams, paired plates and offline synchronized comparisons."""
from html import escape
import json
from pathlib import Path
from mw import save,table

PHASE={'gas':'气相','water':'水相','opt':'优化层级'}


def levels(folder,spec):
    rows=spec['levels'][::-1]
    h=max(380,90+40*len(rows))
    top,bottom=rows[0]['eV'],rows[-1]['eV']
    def y(value):
        return 64+(h-126)*(top-value)/max(top-bottom,1e-8)
    text=[f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 600 {h}" font-family="Arial,sans-serif">',
          f'<rect width="600" height="{h}" fill="white"/>',
          '<text x="25" y="26" font-size="15" fill="#425b70">E / eV</text>',
          f'<path d="M57 44 V{h-40}" stroke="#8a9aa8"/>']
    for i in range(5):
        v=top-i*(top-bottom)/4
        pos=y(v)
        text.extend([f'<path d="M51 {pos}H57" stroke="#627484"/>',
              f'<text x="47" y="{pos+5}" text-anchor="end" font-size="12" fill="#627484">{v:.1f}</text>'])
        if i < 4:
            text.append(f'<path d="M54 {y(v-(top-bottom)/8)}H57" stroke="#627484"/>')
    labels=[y(r['eV']) for r in rows]
    for i in range(1,len(labels)):
        labels[i]=max(labels[i],labels[i-1]+31)
    labels[-1]=min(labels[-1],h-35)
    for i in range(len(labels)-2,-1,-1):
        labels[i]=min(labels[i],labels[i+1]-31)
    for r,baseline in zip(rows,labels):
        name=r['label']
        pos=y(r['eV'])
        shade='#174ca2' if r['occupation']==2 else '#ac4527'
        width=5 if name in ['HOMO','LUMO'] else 2
        text.extend([f'<path d="M85 {pos}H245" stroke="{shade}" stroke-width="{width}"/>',
            f'<path d="M247 {pos}L365 {baseline}" fill="none" stroke="#b7c6d2"/>',
            f'<text x="375" y="{baseline+5}" font-size="15" fill="{shade}">{name}</text>',
            f'<text x="576" y="{baseline+5}" text-anchor="end" font-size="15" fill="#162f46">{r["eV"]:.5f}</text>'])
    a,b=y(spec['LUMO_eV']),y(spec['HOMO_eV'])
    text.append(f'<path d="M156 {a}h14m-7 0V{b}m-7 0h14" stroke="#526574" stroke-width="1.5"/>')
    t=(a+b)/2 if b-a>54 else h-22
    text.append(f'<rect x="86" y="{t-15}" width="155" height="30" fill="#e5f3ef" rx="5"/>')
    text.append(f'<text x="163" y="{t+5}" text-anchor="middle" font-size="16" fill="#096452">Δε  {spec["gap_eV"]:.5f} eV</text></svg>')
    save(folder/'levels.svg',''.join(text))


def pair(out,p,spec,entries):
    from PIL import Image,ImageDraw,ImageFont
    def font(sz):
        for name in ['arial.ttf','DejaVuSans.ttf','LiberationSans-Regular.ttf']:
            try:
                return ImageFont.truetype(name,sz)
            except OSError:
                pass
        return ImageFont.load_default()
    with Image.open(out/entries[p+'/HOMO']['image']) as im:
        n=im.width
    plate=Image.new('RGB',(n*2,round(n*1.16)),'white')
    draw=ImageDraw.Draw(plate)
    for i,k in enumerate(['HOMO','LUMO']):
        view=entries[p+'/'+k]
        with Image.open(out/view['image']) as im:
            plate.paste(im,(i*n,round(n*.08)))
        draw.text(((i+.5)*n,.055*n),f"{k}   /   {spec[k+'_eV']:.5f} eV",anchor='mm',
                  fill='#152e45',font=font(round(n*.036)))
        for j,(sign,key) in enumerate([('+','positive'),('-','negative')]):
            draw.text(((i+.5+(j-.5)*.25)*n,1.102*n),f"{sign}{view['level']:.5g} a.u.",anchor='mm',
                      fill=view[key],font=font(round(n*.026)))
    plate.save(out/p/'frontier/HOMO-LUMO.png')


def publish(out,data,view):
    summary=[]
    sections=[]
    fd=data['methods']==['fd']
    for p,m in data['phases'].items():
        if fd:
            for r in m['fields']:
                summary.append(dict(phase=p,field=r['key'],integral=r['integral'],
                       integral_error=r['integral_error'],minimum=r['minimum'],maximum=r['maximum']))
                sections.append(f"<article><h3>{PHASE[p]}　{r['key']}</h3>格点积分 {r['integral']:.7f}</article>")
            continue
        spec=m['spectrum']
        r=dict(molecule=data['molecule'],phase=p,method=m['method'],basis=m['basis'],
               HOMO=spec['HOMO'],LUMO=spec['LUMO'],HOMO_eV=spec['HOMO_eV'],LUMO_eV=spec['LUMO_eV'],
               gap_eV=spec['gap_eV'],gap_hartree=spec['gap_hartree'],warnings=' / '.join(m['warnings']))
        summary.append(r)
        if data['frontier'] or data['levels_only']:
            levels(out/p/'frontier',spec)
            links=f'<a href="{p}/frontier/levels.csv">能级 CSV</a>'
            if data['frontier'] and view['status']=='rendered':
                pair(out,p,spec,{v['key']:v for v in view['views']})
                links+=f'<a href="{p}/frontier/HOMO-LUMO.png">双图 PNG</a>'
            if 'ow' in data['methods']:
                links+=f'<a href="{p}/fukui/ow/weights.csv">OW 权重</a>'
            sections.append(f'<article><h3>{PHASE[p]}　Δε = {spec["gap_eV"]:.5f} eV</h3>'
                            f'<a href="{p}/frontier/levels.svg"><img src="{p}/frontier/levels.svg"></a>'
                            f'<div class="links">{links}</div></article>')
        elif 'ow' in data['methods']:
            sections.append(f'<a href="{p}/fukui/ow/weights.csv">{PHASE[p]} OW 权重</a>')
    table(out/'summary.csv',summary)
    warnings=view['warnings']+[p+' · '+w for p,m in data['phases'].items() for w in m['warnings']]
    items=[]
    for v in view['views']:
        phase,key=v['key'].split('/',1)
        label=key.replace('frozen/','冻结轨道 · ').replace('ow/','OW · ').replace('f_plus','f⁺').replace(
              'f_minus','f⁻').replace('f_zero','f⁰').replace('DD','Δf')
        label=label.replace('fd/','有限差分 · ')
        spec=data['phases'][phase].get('spectrum',{'levels':[]})
        mo=next((r for r in spec['levels'] if r['label']==key),None)
        if mo:
            label+=f"　{mo['eV']:.4f} eV"
        items.append(dict(v,title=PHASE[phase]+'　'+label))
    links='<a href="summary.csv">能级汇总</a><a href="analysis.json">分析记录</a>'
    if fd:
        links=links.replace('能级汇总','积分与极值')+'<a href="fd-atoms.csv">逐原子指数</a><a href="fd-ranking.csv">位点排序</a><a href="import.json">三态核验</a>'
    if (out/'atom-map.csv').exists():
        links+='<a href="atom-map.csv">原子映射</a>'
    if items:
        links+='<a href="vmd/view.vmd">VMD 脚本</a><a href="style.yaml">绘图参数</a><a href="views.csv">图件清单</a>'
    if view['status']=='rendered':
        links+='<a href="vmd/camera-check.csv">视角核验</a>'
    data_json=json.dumps(items,ensure_ascii=False).replace('<',r'\u003c')
    status={'rendered':'固定视角 · 已渲染','no fields':'仅能级','scripts only':'已生成绘图脚本',
            'VMD unavailable':'未找到 VMD · 已保留脚本'}[view['status']]
    model=' / '.join(dict.fromkeys(m['method']+' · '+m['basis'] for m in data['phases'].values()))
    note='　'.join(escape(w) for w in warnings)
    delta=next(iter(data['phases'].values())).get('ow_delta_hartree')
    if delta:
        model+=f'　OW 展宽 {delta:g} Eh'
    template=Path(__file__).with_name('gallery.html').read_text(encoding='utf8')
    if fd:
        template=template.replace('能级与轨道能隙','三态有限差分 · 同一网格').replace(
            'Δε = ε(LUMO) − ε(HOMO)。该能级差不直接代表实验光学激发能。',
            'f⁺ 与 f⁻ 的积分应接近 1，双描述符积分应接近 0。所有场保留正负值。').replace(
            '轨道正负表示相位。','f⁺ = ρ(N+1) − ρ(N)，f⁻ = ρ(N) − ρ(N−1)。')
    for k,v in {'NAME':escape(data['molecule']),'MODEL':escape(model),'STATUS':status,'LINKS':links,
                'WARN':note,'SECTIONS':''.join(sections),'RENDERED':json.dumps(view['status']=='rendered'),
                'VIEWS':data_json}.items():
        template=template.replace('@@'+k+'@@',v)
    save(out/'index.html',template)
