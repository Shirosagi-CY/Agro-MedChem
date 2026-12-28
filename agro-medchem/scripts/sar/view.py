"""Offline handoff. Render only explicitly selected discussion sections."""
from html import escape
from pathlib import Path
import json
from chemistry import svg
from registry import table

MODES={'off':'不讨论','simple':'简单 · 取代基与构型','medium':'中等 · RDKit','deep':'深入 · RDKit 与 xTB'}
STYLE="""
*{box-sizing:border-box}body{margin:0;background:#f2f6f6;color:#183845;font:15px/1.72 Arial,"Microsoft YaHei",sans-serif}
main{max-width:1170px;margin:auto;padding:34px 26px 64px}header,nav,.flex{display:flex;justify-content:space-between;align-items:center;gap:14px;flex-wrap:wrap}
header small{font:bold 13px Arial;letter-spacing:.15em;color:#13746e}h1{font-size:clamp(24px,3.1vw,35px);margin:.1em 0;line-height:1.5}h2{font-size:20px;margin:0 0 10px}h3{font-size:17px;color:#095f5b;margin:15px 0 6px}p{margin:.55em 0;overflow-wrap:anywhere}
a{color:#11635f;text-underline-offset:4px}nav{justify-content:start;font-size:14px;margin:12px auto 0}button,.go{background:#0b655e;padding:10px 18px;border:0;border-radius:7px;text-decoration:none;color:white;font-weight:bold}
.light{background:#e5f2ef;color:#125e59}.link{background:transparent;padding:0 6px;color:#884226}
section{background:white;border:1px solid #d6e3e3;border-radius:14px;margin-top:19px;padding:22px 25px}
.boxes{display:grid;gap:17px;grid-template-columns:repeat(auto-fit,minmax(min(270px,100%),1fr))}
article{border:1px solid #dce6e7;border-radius:10px;padding:14px 17px;min-width:0}
figure{max-width:320px;margin:2px auto}svg{width:100%;height:auto;display:block}
b{color:#0b5856}.badge{display:inline-block;color:#115c59;background:#e9f4f1;border-radius:6px;padding:2px 9px;font-size:13px}
code,small{font-size:13px;overflow-wrap:anywhere;color:#526a76}code{display:block;padding-top:6px}
aside{padding:12px 17px;background:#fff4db;color:#744212;margin-top:15px;border-radius:8px;overflow-wrap:anywhere}
.scroll{overflow-x:auto}table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums;font-size:14px;white-space:nowrap}
td,th{border-bottom:1px solid #e3ebed;text-align:left;padding:9px 10px}th{background:#f1f6f6;color:#43606b}
.obs{background:#eff7f5;border-radius:6px;padding:9px 12px}.warn{color:#8c4609}summary{cursor:pointer}
section.pair{break-inside:avoid}.note{white-space:pre-wrap;font-size:16px}.model{border-left:4px solid #14796e}
@media(max-width:720px){main{padding:20px 10px}section{padding:16px 13px}}
@media print{header a,nav{display:none}body{background:white}main{padding:0}article,section{break-inside:avoid}.scroll{overflow:visible}td,th{white-space:normal;font-size:10px;padding:4px;overflow-wrap:anywhere}}
"""


def h(v):
    return escape(str(v))


def val(v):
    return '%.5g'%v if isinstance(v,float) else str(v)


def grid(headers,rows):
    return ('<div class="scroll"><table><thead><tr>'+''.join('<th>'+h(s)+'</th>' for s in headers)+
            '</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+h(val(c))+'</td>' for c in row)+'</tr>' for row in rows)+
            '</tbody></table></div>')


def render(out,r,notes,options):
    mode=MODES[r['mode']]
    title='结构与活性对照'
    entries=r['entries']
    raw=r['measurements']
    desc=r['descriptors']
    calc=r['calculations']
    pairs=r['pairs']
    msg=mode+'　·　计算解释'+('已开启' if r['explain'] else '已关闭')
    lines=['# '+title,'',msg,'']
    page=['<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">',
          '<title>'+title+'</title><style>'+STYLE+'</style><main><header><div><small>AGRO-MEDCHEM　 /　SAR</small><h1>'+title+
          '</h1>'+msg+'</div><a class="go" href="edit.html">编辑编号、SMILES 与讨论选项</a></header>']
    links=[('structures.csv','结构登记表'),('history.tsv','版本历史'),('measurements.tsv','实验明细'),('descriptors.tsv','结构参数'),
           ('comparisons.tsv','同条件比较'),('calculations.tsv','计算明细'),('discussion.md','讨论文本')]
    page.append('<nav>'+''.join('<a href="'+f+'">'+name+'</a>' for f,name in links if (out/f).exists() or f=='discussion.md')+'</nav>')
    if r['notes']:
        page.append('<aside>'+'<br>'.join(h(s) for s in r['notes'])+'</aside>')
        lines+=['- '+n for n in r['notes']]+['']
    if not entries:
        page.append('<section><h2>从第一条结构开始</h2><p>点击右上方编辑按钮。填入编号和 SMILES，或直接把现有实验结果交给 Skill，先生成待补结构清单。</p></section>')
    for key,name in [('sar','构效关系讨论'),('calculation','计算结果与活性')]:
        note=notes.get(key,'').strip()
        if note:
            page.append('<section class="model"><small>大模型讨论草稿 · 请核对后引用</small><h2>'+name+'</h2><p class="note">'+h(note)+'</p></section>')
            lines+=['## 大模型讨论草稿 · '+name,'',note,'']
    if entries:
        page.append('<section><h2>样品与结构　'+str(len(entries))+'</h2><div class="boxes">')
        for e in entries:
            tag='先导 · ' if e['key']==r['lead'] else ''
            card='<article><div class="flex"><b>'+h(e['label'])+'</b><span class="badge">'+tag+'结构 v'+str(e['revision'])+'</span></div>'
            if e['canonical']:
                card+='<figure>'+svg(e['canonical'])+'</figure><small>'+h(e['stereo'])+'</small><code>'+h(e['smiles'])+'</code>'
            else:
                card+='<p>待填 SMILES</p>'
            if e['label']!=e['compound']:
                card+='<small>初始编号 '+h(e['compound'])+'</small>'
            if e['note']:
                card+='<p>'+h(e['note'])+'</p>'
            for warn in e['warnings']:
                card+='<p class="warn">'+h(warn)+'</p>'
            page.append(card+'</article>')
        page.append('</div><p><small>图中立体标记按规范 SMILES 识别。原子序号仅供此页定位，不能用于替代对接和 RESP2 全氢映射。</small></p></section>')
    if raw:
        rows=[]
        for m in raw:
            value=m['qualifier']+val(m['value'])
            if 'sd' in m:
                value+=' ± '+val(m['sd'])
            if 'low' in m:
                value+=' ['+val(m['low'])+', '+val(m['high'])+']'
            endpoint={'ec50':'EC50','inhibition':'抑制率'}.get(m['endpoint'],m['endpoint'])
            rows.append([m['label'],m['target'],endpoint,m['dose'] or '—',value,m['unit'],m['condition'],
                         ('模拟 ' if m['demo'] else '')+('复核' if m['review'] else '')])
        page.append('<section><h2>实验数据　'+str(len(rows))+'</h2>'+grid(['编号','真菌','指标','浓度','数值 ± SD 或 [区间]','单位','条件','标记'],rows))
        warnings=list(dict.fromkeys(m['warning'] for m in raw if m['warning']))
        page.append('<small>'+h(' · '.join(warnings))+'</small></section>')
    if desc:
        attrs=[('mw','MW'),('clogp','cLogP'),('tpsa','TPSA / Å²'),('hbd','HBD'),('hba','HBA'),('rotatable','可旋转键'),
               ('aromatic_rings','芳香环'),('aromatic_atoms','芳香原子'),('branch_C','支化 sp³ 碳'),('fsp3','Fsp³'),
               ('labute_asa','ASA / Å²'),('mr','MR'),('charge_min','最小电荷 / e'),('charge_max','最大电荷 / e')]
        page.append('<section><h2>结构参数　RDKit '+h(r['rdkit'])+'</h2>'+grid(['编号']+[v for k,v in attrs],
            [[e['label']]+[desc[e['key']].get(k,'—') for k,v in attrs] for e in entries if e['key'] in desc]))
        page.append('<small>ASA 为 Labute 近似表面积，MR 为摩尔折射率，电荷取重原子 Gasteiger 范围。完整精度见参数表。</small>')
        if r['mode']=='deep':
            rows=[]
            for e in entries:
                q=desc.get(e['key'],{}).get('xtb')
                if q:
                    rows.append([e['label'],q['version'],q['forcefield'],q['charge'],q['homo_eV'],q['lumo_eV'],q['gap_eV'],q['dipole_D']])
            if rows:
                page.append('<h3>GFN2-xTB · 气相单点</h3>'+grid(['编号','版本','预优化','电荷','HOMO / eV','LUMO / eV','能隙 / eV','偶极矩 / D'],rows))
                page.append('<small>每种结构使用一个预优化构象。带电分子的偶极矩依赖坐标原点，不能直接比较。</small>')
        page.append('</section>')

    if calc:
        methods=list(dict.fromkeys(c['protocol'] for c in calc))
        rows=[[c['label'],c['method'],c['metric'],c['value'],c['unit'],1+methods.index(c['protocol']),c['status']] for c in calc]
        page.append('<section><h2>已核对结构的计算记录</h2>'+grid(['编号','方法','指标','数值','单位','方案','状态'],rows))
        page.append('<ol>'+''.join('<li>'+h(k)+'</li>' for k in methods)+'</ol>')
        page.append('<small>'+h(' · '.join(dict.fromkeys(c['warning'] for c in calc if c['warning'])))+'</small></section>')
    if pairs:
        caution='下列比较由本地规则生成。点估计方向不等于统计显著性。不同菌种、条件、批次和单位分别比较。'
        lines+=[caution,'']
        page.append('<p>'+caution+'</p>')
    for p in pairs:
        name=p['left']+' → '+p['right']
        page.append('<section class="pair"><h2>'+h(name)+'</h2>')
        lines+=['## '+name,'']
        for obs in p['observations']:
            s=('模拟 · ' if obs['demo'] else '')+obs['context']+'　'+obs['message']
            page.append('<p class="obs">'+h(s)+'</p>')
            lines+=['- '+s]
        for field,title in [('structure','结构对照'),('calculation','计算对照')]:
            if p[field]:
                page.append('<h3>'+title+'</h3>')
                lines+=['','### '+title,'']
                for s in p[field]:
                    page.append('<p>'+h(s)+'</p>')
                    lines+=[s,'']
        page.append('</section>')
    page.append('</main></html>')
    (out/'discussion.md').write_text('\n'.join(lines),encoding='utf8')
    (out/'index.html').write_text(''.join(page),encoding='utf8')
    html=Path(__file__).with_name('edit.html').read_text('utf8')
    data=json.dumps(options, ensure_ascii=True).replace('<',r'\u003c')
    (out/'edit.html').write_text(html.replace('/*STYLE*/',STYLE).replace('/*OPTIONS*/',data),encoding='utf8')
