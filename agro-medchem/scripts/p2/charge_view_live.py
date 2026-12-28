"""Build the offline 3ABV Pyd charge and row viewer from a validated zero-step export."""
import argparse
import csv
import hashlib
import io
import math
import json
import re
from decimal import Decimal as D
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D


NAMES = ('R-Pyd', 'S-Pyd')
MODELS = {'PB': 'mbondi_pb2', 'GB': 'mbondi2'}
LIMIT = D('1e-8')


def check(value, message):
    if not value:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text(encoding='utf8'))


def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f)
        check(len(set(reader.fieldnames)) == len(reader.fieldnames), 'Duplicate CSV column')
        return list(reader)


def ligand(path):
    """Read Amber fixed-width fields, including adjacent Cl labels."""
    result = {}
    for block in re.split(r'(?m)^%FLAG ', path.read_text('ascii'))[1:]:
        key, fmt, *data = block.splitlines()
        if key not in {'ATOM_NAME', 'CHARGE', 'RADII', 'SCREEN'}:
            continue
        check(key not in result, 'Repeated PRMTOP field')
        width = int(re.search(r'[aAEe](\d+)', fmt)[1])
        result[key] = [line[i:i+width].strip() for line in data for i in range(0, len(line), width)
                       if line[i:i+width].strip()]
        check(len(result[key]) == 42, 'Wrong ligand PRMTOP length')
    check(len(result) == 4, 'Incomplete ligand topology')
    return result


def inspect(root, csv_path, preflight):
    release = read(root/'live-dft/charges-ready.json')
    evidence = root/'live-md/evidence.json'
    delivery = root/'live-dft/charges/delivery'
    manifest = read(delivery/'manifest.json')
    check(release['profile'] == 'pyd' and release['reference'] == NAMES[0]
          and release['audit']['delta'] == 0.5 and release['audit'] == read(evidence)['resp2']
          and release['audit']['delivery_sha256'] == sha(delivery/'manifest.json')
          and release['job_sha256'] == manifest['job_sha256'], 'Wrong RESP2 release')
    source = rows(csv_path)
    found = {(v['molecule'], v['model'], int(v['member_row'])): v for v in source}
    check(len(source) == len(found) == 168 and set(found) == {
        (n, m, i) for n in NAMES for m in MODELS for i in range(1, 43)}, 'Bad or repeated readback rows')
    molecules, data = [], []
    for idx, name in enumerate(NAMES):
        pose = root/'live-pose/md'/name/'pose.sdf'
        d = preflight/name
        report = read(d/'preflight.json')
        check(report['member'] == name and report['preview_only'] is True and report['nsteps'] == 0
              and report['mdrun'] is False and report['real_RESP2'] is True
              and report['evidence'] == sha(evidence), 'Wrong zero-step source')
        check(sha(pose) == manifest['files'][name+'/pose.sdf'] and
              sha(delivery/name/'resp2.csv') == manifest['files'][name+'/resp2.csv'], 'Changed pose or charge file')
        mol = next(Chem.ForwardSDMolSupplier(io.BytesIO(pose.read_bytes()), removeHs=False))
        check(mol is not None and mol.GetNumAtoms() == 42 and mol.GetNumBonds() == 43 and
              Chem.FindMolChiralCenters(mol, includeUnassigned=True) == [(12, name[0])], 'C13 or graph mismatch')
        molecules.append(mol)
        ref = list(map(int, mol.GetProp('RESP2_REFERENCE_ROWS').split()))
        check(sorted(ref) == list(range(1, 43)) and ref[27:29] == ([29, 28] if idx else [28, 29])
              and (idx or ref == list(range(1, 43))), 'Reference mapping changed')
        io_rows, mapped = rows(delivery/name/'resp2.csv'), rows(d/'charge-map.csv')
        check(len(io_rows) == len(mapped) == 42 and mapped == rows(root/'live-md'/name/'charge-map.csv'),
              'Inconsistent topology and MD exports')
        prm = {}
        for model, label in MODELS.items():
            stamp = report['models'][model]
            check(stamp['radii'] == label, 'Wrong radius set')
            for part in ('LIG', 'REC', 'COM'):
                check(sha(d/model/(part+'.prmtop')) == stamp['components'][part]['sha256'], 'Changed PRMTOP')
            prm[model] = ligand(d/model/'LIG.prmtop')
        by_ref = {}
        for i, (base, charge, rr) in enumerate(zip(mapped, io_rows, ref)):
            atom = mol.GetAtomWithIdx(i)
            parent = atom.GetNeighbors()[0].GetIdx()+1 if atom.GetAtomicNum() == 1 else None
            check(all(base[k] == v for k, v in charge.items()) and base['reference'] == NAMES[0]
                  and int(base['member_row']) == i+1 and int(base['reference_row']) == rr
                  and int(base['system_row']) == 7549+i and base['atom'] == atom.GetSymbol()+str(i+1)
                  and base['element'] == atom.GetSymbol() and base['pose_id'] == mol.GetProp('POSE_ID')
                  and base['parent_row'] == (str(parent) if parent else ''), 'Atom, parent or source mismatch')
            check(all(abs(x-float(base[k+'_A'])) <= 0.000051 for x,k in
                      zip(mol.GetConformer().GetAtomPosition(i), 'xyz')), 'Pose coordinates changed')
            q = D(base['resp2_e'])
            check(q == (D(base['gas_e'])+D(base['water_e']))/2, 'Incorrect phase average')
            current = dict(atom=base['atom'], row=i+1, system=7549+i,
                           parent=mapped[parent-1]['atom'] if parent else '',
                           gas=base['gas_e'], water=base['water_e'], q=base['resp2_e'])
            for model, fields in prm.items():
                row = found[name, model, i+1]
                actual = D(fields['CHARGE'][i])/D('18.2223')
                err = abs(actual-q)
                check(all(row[k] == v for k,v in base.items()) and fields['ATOM_NAME'][i] == base['atom']
                      and round(actual,12) == D(row['PRMTOP_e']) and err == D(row['abs_error_e'])
                      and err < LIMIT and D(row['radius_A']) == D(fields['RADII'][i])
                      and D(row['screen']) == D(fields['SCREEN'][i]), 'Incorrect charge, radius or screening')
                current[model] = dict(q=f'{actual:.12f}', error=f'{err:.3e}',
                                      radius=f"{D(row['radius_A']):.2f}", screen=f"{D(row['screen']):.2f}")
            by_ref[rr] = current
        check(abs(sum(D(item['q']) for item in by_ref.values())) < D('1e-5')
              and by_ref[28]['q'] != by_ref[29]['q'] and by_ref[28]['parent'] == by_ref[29]['parent'] == 'C9',
              'Invalid charge sum or CH2 identity')
        data.append(by_ref)
    pairs = [[a[i] for a in data] for i in range(1, 43)]
    check(all(s['row'] == i or pairs[s['row']-1][1]['row'] == i for i,(_,s) in enumerate(pairs,1)),
          'Viewer supports fixed points and pairwise exchanges')
    check(all(r[k] == s[k] for r,s in pairs for k in ('parent','gas','water','q','PB','GB')),
          'Mapped charge mismatch')
    return molecules, pairs, max(D(row['abs_error_e']) for row in source)


def palette(q):
    t = min(abs(float(q))/.75, 1.)**.75
    target = (21, 101, 131) if float(q) < 0 else (183, 69, 24)
    rgb = [round((1-t)*x + t*y) for x,y in zip((244,247,248),target)]
    fg = '#fff' if sum(x*w for x,w in zip(rgb,(.21,.72,.07))) < 141 else '#102a3a'
    return '#%02x%02x%02x' % tuple(rgb), fg


def diagram(mol, pairs, idx):
    """Draw only on an in-memory copy. The source 3D pose remains untouched."""
    obj = Chem.Mol(mol)
    rdDepictor.Compute2DCoords(obj, forceRDKit=True)
    # Leave enough space for round atom labels where the depiction shortens terminal H bonds.
    conf = obj.GetConformer()
    for atom in obj.GetAtoms():
        if atom.GetAtomicNum() != 1:
            continue
        i, j = atom.GetIdx(), atom.GetNeighbors()[0].GetIdx()
        pos, anchor = conf.GetAtomPosition(i), conf.GetAtomPosition(j)
        if pos.Distance(anchor) >= 1.10:
            continue
        theta = math.atan2(pos.y-anchor.y, pos.x-anchor.x)
        candidates = [(anchor.x+1.20*math.cos(theta+d*.05),anchor.y+1.20*math.sin(theta+d*.05))
                      for d in range(-7,8)]
        rest = [conf.GetAtomPosition(k) for k in range(obj.GetNumAtoms()) if k not in (i,j)]
        x,y = max(candidates,key=lambda v:min(math.hypot(v[0]-p.x,v[1]-p.y) for p in rest))
        conf.SetAtomPosition(i,(x,y,0.))
    draw = rdMolDraw2D.MolDraw2DSVG(720, 500)
    options = draw.drawOptions()
    options.useBWAtomPalette()
    options.noAtomLabels = True
    options.clearBackground = False
    options.padding = .054
    draw.DrawMolecule(obj)
    draw.FinishDrawing()
    # Keep RDKit bond paths and stereo wedges; all atom labels remain live SVG text.
    paths = re.findall(r"<path\s[^>]*?/>", draw.GetDrawingText(), re.S)
    check(paths, 'Missing SVG bonds')
    out = ['<svg class="diagram" viewBox="0 0 720 500" role="group" aria-label="%s">' % NAMES[idx]]
    out += [s.replace('#000000','#53687a') for s in paths]
    for j, pair in enumerate(pairs,1):
        q = pair[idx]
        pos = draw.GetDrawCoords(q['row']-1)
        fill, ink = palette(q['q'])
        radius = 19.5 if len(q['atom']) == 4 else 16.5 if q['parent'] else 17.5
        out.append(f"""<g class="node" data-i="{j}" transform="translate({pos.x:.2f} {pos.y:.2f})"
            role="button" tabindex="0" aria-label="{NAMES[idx]} {q['atom']}">
            <title>{q['atom']} · {q['q']} e · 体系行 {q['system']}</title>
            <circle class="halo" r="{radius+2.5}"/><circle class="ball" r="{radius}" fill="{fill}"/>
            <text y="5" fill="{ink}">{q['atom']}</text></g>""")
    return ''.join(out)+'</svg>'


PAGE = r'''<!doctype html>
<html lang="zh-CN">
<head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; base-uri 'none'">
<title>R/S-Pyd · RESP2 电荷与原子映射</title>
<style>
*{box-sizing:border-box}
:root{--ink:#142e40;--muted:#51697a;--line:#dae3e8;--teal:#026861;--pale:#e3f4f0;--num:Consolas,"Liberation Mono",monospace}
body{margin:auto;padding:30px clamp(12px,3vw,48px) 44px;background:#f4f7f8;color:var(--ink);font:15px/1.55 system-ui,"Microsoft YaHei",sans-serif;max-width:1330px}
h1,h2,h3,p{margin:0}h1{font-size:clamp(23px,3vw,32px);line-height:1.32;letter-spacing:-.02em}h2{font-size:18px}
button,input,select{font:inherit;color:inherit;cursor:pointer;border:1px solid var(--line);background:white;border-radius:7px;padding:6px 12px}
button:hover,select:hover{background:#edf5f4}button:focus-visible,input:focus-visible,select:focus-visible{outline:3px solid #167bce;outline-offset:2px}
header,.line,.tools,.row,.legend{display:flex;align-items:center;gap:12px;justify-content:space-between}
header{margin-bottom:14px}.eyebrow{font-size:12px;letter-spacing:.11em;font-weight:700;color:var(--teal);margin-bottom:6px}
.print{font-weight:600;font-size:14px;white-space:nowrap}
.note{display:flex;gap:10px 22px;flex-wrap:wrap;align-items:center;color:var(--muted);font-size:14px;margin-bottom:20px}
.note strong{color:var(--ink)}.note span{white-space:nowrap}
.pair{display:grid;grid-template-columns:1.55fr minmax(420px,1fr);gap:16px;align-items:stretch}
.panel,.list{border:1px solid var(--line);background:white;border-radius:16px;padding:20px 24px;min-width:0;box-shadow:0 3px 8px #11364b03}
.graph{display:flex;flex-direction:column;justify-content:space-between;padding:18px}
.switch{display:flex;gap:3px;padding:3px;background:#ecf1f4;border-radius:9px}
.switch button{background:none;font-weight:600;border:0;font-size:15px;padding:5px 14px;white-space:nowrap}
.switch button[aria-pressed=true]{color:white;background:var(--ink)}
#choose{font-size:14px;max-width:53%}
.diagram{display:block;width:100%;max-height:506px;min-height:0;overflow:visible}
.node{cursor:pointer;outline:none}.node text{font:bold 14px Arial,sans-serif;text-anchor:middle;pointer-events:none}
.ball{stroke:#334c641f;stroke-width:1}.halo{fill:white;stroke:transparent;stroke-width:2.6}
.node[aria-pressed=true] .halo,.node:hover .halo{stroke:#0a5557}.node:focus-visible .halo{stroke:#087dbc}
.legend{gap:10px;font-size:12px;color:var(--muted);justify-content:center;font-variant-numeric:tabular-nums;flex-wrap:wrap}
.gradient{display:inline-block;border-radius:3px;width:132px;height:10px;background:linear-gradient(90deg,#156583,#f4f7f8 50%,#b74518)}
.small{font-size:13px;color:var(--muted)}.graph .small{text-align:center;margin-top:8px}
.detail{display:flex;flex-direction:column;gap:14px}
.chip{font-size:13px;color:var(--teal);font-weight:600;background:var(--pale);padding:3px 9px;border-radius:18px}
.mapping{display:grid;grid-template-columns:1fr 21% 1fr;grid-template-rows:auto 1fr;align-items:center;gap:5px 0}
.mapping h3{font-size:13px;color:var(--muted);text-align:center;font-weight:500}
.ends{display:grid;gap:7px}.end{font-size:13px;display:flex;justify-content:center;align-items:center;gap:8px;color:var(--muted);padding:5px 7px}
.end b{font-size:16px}.end[aria-pressed=true]{color:var(--teal);border-color:var(--teal);background:#e8f5f2}
.join{width:100%;height:100%;min-height:0;contain:size;overflow:visible}.join path{stroke:#b3c5cc;stroke-width:2;fill:none;vector-effect:non-scaling-stroke}.join .active{stroke:var(--teal);stroke-width:3}
.value{padding:12px 0;border-block:1px solid var(--line)}
.value b{font:bold clamp(22px,2vw,30px)/1.4 var(--num);letter-spacing:-.04em;color:var(--teal)}
.line{gap:6px 12px;flex-wrap:wrap}.value .line:first-child{font-size:14px;font-weight:600}
.phase{font-size:13px;display:flex;gap:8px 18px;justify-content:space-between;flex-wrap:wrap;color:var(--muted);margin-top:4px}
code{font-family:var(--num);white-space:nowrap}
table{border-collapse:collapse;font-variant-numeric:tabular-nums;width:100%;text-align:right}
td,th{border-bottom:1px solid #e1e9ed;padding:6px 7px;white-space:nowrap}
td:first-child,th:first-child{text-align:left;padding-left:0}td:last-child,th:last-child{padding-right:0}
th{color:var(--muted);font-weight:500}td{font-family:var(--num)}
#models{font-size:13px}#models tr:last-child td{border:none}#models td:first-child{font-weight:700}
.explain{padding-top:2px;font-size:13px;color:var(--muted)}.fact{margin-top:auto;background:#f3f7fa;border-radius:10px;padding:11px 13px;font-size:13px;color:#3e596e}
.fact strong{color:var(--ink)}
.list{margin-top:18px}.tools{flex-wrap:wrap;margin:4px 0 14px}
.tools label{display:flex;align-items:center;gap:5px;font-size:14px;cursor:pointer}
input[type=search]{width:230px;font-size:14px;cursor:text}input[type=checkbox]{accent-color:var(--teal)}
.search{display:flex;gap:14px;align-items:center;flex-wrap:wrap}.scroll{overflow:auto}
#all{font-size:14px}#all tbody tr{cursor:pointer}
#all th{background:#eff4f6}#all td:first-child,#all th:first-child{padding-left:10px}
#all td:last-child,#all th:last-child{padding-right:10px}#all tbody tr[aria-selected=true]{background:#e5f5f1}
#all tbody tr:hover{background:#f0f6f7}#all button{border:none;padding:0;color:var(--teal);font-weight:bold;background:none}
#all .different{color:#8b451d;font-weight:700}#count{margin-left:9px;font-size:13px;white-space:nowrap}
#empty{padding:20px 0;text-align:center}.source{margin-top:12px;overflow-wrap:anywhere}.source code{white-space:normal}
footer{padding-top:13px}noscript{color:#923f0e}
@media(max-width:1000px){.pair{grid-template-columns:1fr}.panel,.list{padding:18px}.value b{font-size:26px}}
@media(max-width:540px){body{padding:18px 9px}header{align-items:flex-start}.print{display:none}.note{gap:4px 12px;font-size:12px}.panel,.list{padding:13px}.diagram{width:100%;margin:9px 0}.switch button{font-size:13px;padding:5px 9px}#choose{font-size:13px;padding:6px}.legend{gap:4px 6px}.gradient{width:95px}.line{gap:6px}.end{gap:4px;font-size:12px}.value b{font-size:22px}#models{font-size:12px}#models th,#models td{padding:6px 3px}.phase{font-size:12px;gap:4px 6px}.detail{gap:12px}}
@page{size:A4 portrait;margin:11mm 10mm}
@media print{
*{print-color-adjust:exact;-webkit-print-color-adjust:exact}
body{padding:0;background:white;font-size:11px}h1{font-size:22px}h2{font-size:16px}
header{margin-bottom:8px}.note{font-size:11px;gap:10px;margin-bottom:10px}.print,.search,#count,.graph .small,#choose,#empty{display:none!important}
.pair{display:block}.panel,.list{border:0;box-shadow:none;padding:0}.diagram{height:101mm}.legend{font-size:10px}
.switch{padding:0}.switch button{padding:3px 8px;font-size:11px}.switch button[aria-pressed=false]{display:none}
.detail{margin-top:5mm;gap:7px}.mapping{margin:auto;width:85%}.end{padding:3px 5px}.end b{font-size:14px}.value{padding:6px 0}.value b{font-size:21px}
.detail .small,.fact,.explain,.phase{font-size:11px}.fact{padding:6px 10px}.list{break-before:page;margin-top:0}
.tools{margin-bottom:4px}.scroll{overflow:visible}#all{font-size:10px}#all th,#all td{padding:1px 3px}
#all tbody tr[hidden]{display:table-row!important}#all th:first-child,#all td:first-child{padding-left:3px}
#all th:last-child,#all td:last-child{padding-right:3px}#all th{font-size:9px}
footer,.source{font-size:10px!important;margin-top:3px;padding-top:3px}
}
</style>
</head>
<body>
<header><div><p class="eyebrow">3ABV &nbsp; / &nbsp; SDH 简化模式 B &nbsp; · &nbsp; GAFF 2.2.30</p>
<h1>R/S-Pyd 电荷与原子映射</h1></div><button class="print" id="print">打印或保存 PDF</button></header>
<div class="note"><span><strong>RESP2(0.5)</strong>　R 构型实算</span><span><strong>42 对原子</strong>　含 16 对氢</span><span><strong>12 份 PRMTOP</strong>　零步拓扑回读</span></div>
<noscript>请在支持 JavaScript 的浏览器中打开本地页面以查看交互数据。</noscript>
<main>
<div class="pair" id="view">
<section class="panel graph">
<div class="row"><div class="switch"><button id="R">R-Pyd</button><button id="S">S-Pyd</button></div>
<select id="choose" aria-label="按构型选择原子和体系行号"></select></div>
<div id="structure">__SVG__</div>
<div><div class="legend"><span>负电荷</span><span>−0.75</span><span class="gradient"></span><span>+0.75 e</span><span>正电荷</span></div>
<p class="small">点击原子查看对应关系。切换构型时保留同一 R 参考行。</p></div>
</section>
<section class="panel detail">
<div class="line"><h2>原子对应关系</h2><span id="parent" class="chip"></span></div>
<div><div class="mapping"><h3>R-Pyd · 体系行</h3><div></div><h3>S-Pyd · 体系行</h3>
<div id="from" class="ends"></div><svg class="join" viewBox="0 0 100 100" preserveAspectRatio="none" aria-hidden="true"></svg>
<div id="to" class="ends"></div></div><p id="caption" class="explain"></p></div>
<div class="value" aria-live="polite"><div class="line">RESP2(0.5) / e <b id="q"></b></div>
<div class="phase"><span>气相 <code id="gas"></code></span><span>水相 <code id="water"></code></span></div></div>
<div><h2>拓扑回读</h2><div class="scroll"><table id="models"><thead><tr><th>模型</th><th>电荷 / e</th><th>半径 / Å</th><th>SCREEN</th></tr></thead><tbody id="terms"></tbody></table></div>
<p class="explain">PB 使用 mbondi_pb2，GB 使用 mbondi2。表中两构型对应原子的电荷和半径一致。</p></div>
<p class="fact"><strong>C9 上的两个氢可区分。</strong> 第二阶段单独拟合 H28、H29，保留甲基等价约束。S 的电荷已按其原子顺序写回，不应再次置换。</p>
</section></div>
<section class="list">
<div class="tools"><h2>全部对应关系<span class="small" id="count"></span></h2>
<div class="search"><input id="query" type="search" placeholder="查原子或体系行，如 S H28" aria-label="查原子或体系行"><label><input id="different" type="checkbox">仅显示编号变化</label></div></div>
<div class="scroll"><table id="all"><thead><tr><th>R 原子</th><th>R 体系行</th><th>S 原子</th><th>S 体系行</th><th>氢母原子</th><th>RESP2 / e</th><th>PB 半径 / Å</th><th>GB 半径 / Å</th></tr></thead><tbody id="body"></tbody></table></div>
<p class="small" id="empty" hidden>未找到对应原子，请检查构型、编号或筛选条件。</p>
</section></main>
<footer class="small">气相与水相各占 50%。168 行配体拓扑记录的最大电荷回读误差为 __ERROR__ e。
体系行按原始全氢复合物从 1 开始计数。二维示意图只表示连接和手性。零步拓扑仅供检查，结合能分析须使用正式生产轨迹重新转换的拓扑。
<p class="source">charge-readback.csv &nbsp; SHA-256 &nbsp; <code>__SHA__</code></p></footer>
<script>
'use strict';
const pairs=__DATA__, $=id=>document.getElementById(id), diagrams=[...document.querySelectorAll('.diagram')];
let selected=28, side=0;
const sign=v=>v[0]==='-'?'−'+v.slice(1):'+'+v;
const ref=i=>pairs[i-1];
function draw(){
  const [a,b]=ref(selected), swap=a.row!==b.row;
  ['R','S'].forEach((name,i)=>{
    $(name).setAttribute('aria-pressed',i===side);
    diagrams[i].style.display=i===side?'block':'none';
  });
  $('choose').value=selected;
  document.querySelectorAll('.node').forEach(el=>el.setAttribute('aria-pressed',Number(el.dataset.i)===selected));
  document.querySelectorAll('#body tr').forEach(el=>el.setAttribute('aria-selected',Number(el.dataset.i)===selected));
  const group=swap?[selected,b.row].sort((i,j)=>i-j):[selected];
  ['from','to'].forEach((id,i)=>{
    const order=[...group].sort((x,y)=>ref(x)[i].row-ref(y)[i].row);
    $(id).innerHTML=order.map(k=>{
      const item=ref(k)[i];
      return '<button class="end" data-i="'+k+'" data-side="'+i+'" aria-pressed="'+(selected===k)+'"><b>'+item.atom+'</b>'+item.system+'</button>';
    }).join('');
  });
  const path=k=>{
    const x=swap?(group[0]===k?23:77):50, y=100-x;
    return '<path class="'+(k===selected?'active':'')+'" d="M0 '+x+' C45 '+x+' 55 '+y+' 100 '+y+'"/>';
  };
  document.querySelector('.join').innerHTML=group.filter(k=>k!==selected).map(path).join('')+path(selected);
  $('parent').textContent=a.parent?'母原子 '+a.parent:(a.row===13?'手性中心 C13':'R 参考行 '+a.row);
  $('caption').textContent='R '+a.atom+' → S '+b.atom+'。'+(swap?'编号交叉，按参考行传递电荷。':'局部编号保持一致。');
  ['q','gas','water'].forEach(k=>$(k).textContent=sign(a[k]));
  $('terms').innerHTML=['PB','GB'].map(k=>'<tr><td>'+k+'</td><td>'+sign(a[k].q)+'</td><td>'+a[k].radius+'</td><td>'+a[k].screen+'</td></tr>').join('');
}
function change(i){
  side=i;
  $('choose').innerHTML=pairs.map((p,k)=>[k+1,p[i]]).sort((x,y)=>x[1].row-y[1].row).map(([k,x])=>
    '<option value="'+k+'">'+x.atom+'　体系行 '+x.system+'</option>').join('');
  draw();
}
function filter(){
  const query=$('query').value.toUpperCase().trim().replace(/\s+/g,'');
  const prefix=/^[RS]/.test(query)?query[0]:'';
  const term=prefix?query.slice(1):query;
  let count=0;
  [...$('body').rows].forEach((row,k)=>{
    const [r,s]=pairs[k], target=prefix?[prefix==='R'?r:s]:[r,s];
    const found=target.some(x=>x.atom.toUpperCase().includes(term)||String(x.system)===term);
    row.hidden=!found||($('different').checked&&r.row===s.row);
    if(!row.hidden)++count;
  });
  $('count').textContent=count+' / 42';
  $('empty').hidden=!!count;
}
$('body').innerHTML=pairs.map(([r,s],k)=>'<tr data-i="'+(k+1)+'"><td><button>'+r.atom+'</button></td><td>'+r.system
  +'</td><td class="'+(r.row!==s.row?'different':'')+'">'+s.atom+'</td><td>'+s.system+'</td><td>'+(r.parent||'—')
  +'</td><td>'+sign(r.q)+'</td><td>'+r.PB.radius+'</td><td>'+r.GB.radius+'</td></tr>').join('');
document.addEventListener('click',ev=>{
  const el=ev.target.closest('[data-i]');
  if(!el)return;
  selected=Number(el.dataset.i);
  if(el.dataset.side!==undefined)change(Number(el.dataset.side));else draw();
  if(el.closest('#body'))$('view').scrollIntoView({block:'start'});
});
document.addEventListener('keydown',ev=>{
  if(ev.target.matches('.node')&&['Enter',' '].includes(ev.key)){
    ev.preventDefault();selected=Number(ev.target.dataset.i);draw();
  }
});
$('choose').onchange=e=>{selected=Number(e.target.value);draw()};
$('query').oninput=filter;$('different').onchange=filter;
$('print').onclick=()=>window.print();
$('R').onclick=()=>change(0);$('S').onclick=()=>change(1);
change(0);filter();
</script></body></html>
'''


def build(root, csv_path, preflight, dest):
    molecules, pairs, err = inspect(root, csv_path, preflight)
    svg = ''.join(diagram(mol,pairs,i) for i,mol in enumerate(molecules))
    data = json.dumps(pairs, ensure_ascii=True, separators=(',',':'), allow_nan=False).replace('<', r'\u003c')
    page = PAGE.replace('__SVG__',svg).replace('__DATA__',data).replace('__SHA__',sha(csv_path))
    page = page.replace('__ERROR__',f'{err:.3e}')
    check(dest.suffix.lower()=='.html' and not dest.is_symlink(), 'Use a separate HTML output file')
    dest.parent.mkdir(parents=True,exist_ok=True)
    with dest.open('w', encoding='utf8', newline='\n') as out:
        out.write(page)
    print('Verified 42 mapped pairs and 168 topology entries', dest)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--root', type=Path, default=Path('linux-3abv/results'))
    cli.add_argument('--csv', type=Path, default=Path('linux-3abv/charge-readback.csv'))
    cli.add_argument('--preflight',type=Path,help='Zero-step report folder, defaults to ROOT/linux-validation/charge292')
    cli.add_argument('--out', type=Path, default=Path('linux-3abv/charge-map.html'))
    args=cli.parse_args()
    build(args.root,args.csv,args.preflight or args.root/'linux-validation/charge292',args.out)
