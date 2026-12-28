"""Offline lookup of identities in one sealed P2.9.1 preview. No network or solver."""
import argparse
import json
import sys
from pathlib import Path
from handoff291 import open_package

PAGE = """<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>3ABV · R/S-Pyd 原子与残基编号</title>
<style>
*{box-sizing:border-box}body{background:#f3f6f8;color:#142c40;margin:0;font:15px/1.65 system-ui,"Microsoft YaHei",sans-serif}
main{max-width:1220px;margin:auto;padding:32px 4%}h1{font-size:clamp(25px,4vw,35px);line-height:1.25;margin:10px 0}
header{border-top:4px solid #177a79;padding:16px 0}b,button{font-weight:600}p{margin:8px 0;overflow-wrap:anywhere}
small{color:#346666;font-weight:600;letter-spacing:1px}aside{padding:10px 14px;background:#fff4da;color:#764617;border-left:4px solid #d89834}
section{margin:20px 0;background:white;border:1px solid #d8e2e8;padding:20px;border-radius:12px}
input,button{font:inherit;border:1px solid #b3c7ce;border-radius:6px;background:white;color:#164562;padding:6px 11px;margin:3px 4px 3px 0}
button{cursor:pointer}button:hover{background:#def4ef}input{width:min(100%,365px)}button:disabled{opacity:.42;cursor:default}
.scroll{overflow:auto}table{border-collapse:collapse;white-space:nowrap;width:100%;font-variant-numeric:tabular-nums}
td,th{text-align:left;padding:8px 12px;border-bottom:1px solid #e1e9ee}th{background:#173850;color:white}
tr.swap{background:#e2f5ef}tr.swap td:nth-last-child(-n+2){font-weight:bold;color:#126355}
footer{display:flex;align-items:center;flex-wrap:wrap;justify-content:space-between;color:#456177;margin-top:14px}
code{font-size:14px}output{font-weight:600;color:#14595b}details{padding:9px 0}summary{cursor:pointer}
</style><main><header><small>AGRO-MEDCHEM　/　P2.9.1　·　合成轨迹预演</small>
<h1>3ABV　R/S-Pyd 原子与残基编号</h1>
<p id="scope"></p></header>
<aside>当前电荷为占位值。R、S 两列显示各成员引用的 R 量化原子行号。COM 残基号是假设保序时的预计值，尚未转换 Amber 拓扑。</aside>
<section><label>查询　<input id="query" placeholder="原子名、全局编号、B:173、PDB=6058" autocomplete="off"></label>
<button data-query="交换">四对交换</button><button data-query="L:1">全配体</button><button data-query="关键">关键残基</button><button data-query="">全部原子</button>
<p>绿色行标记电荷参考行互换。蛋白质和配体分别按自己的 ITP 编号，坐标始终按全局行读取。</p>
<div class="scroll"><table><thead><tr>
<th>全局行</th><th>残基</th><th>原子</th><th>元素</th><th>PDB 序号</th><th>ITP 行</th><th>母原子 / 全局行</th><th>预计 COM 残基</th><th>R 参考</th><th>S 参考</th>
</tr></thead><tbody id="rows"></tbody></table></div>
<footer><output id="count" aria-live="polite"></output><div><button id="prev">上一页</button><button id="next">下一页</button></div></footer></section>
<details open><summary>编号与来源</summary>
<p>可输入精确的全局行、原子名、链及残基号，也可用 <code>COM=165</code> 查预计复合物残基或 <code>PDB=6058</code> 查原始 PDB 序号。新增氢、末端氧及配体无蛋白质原始 PDB 序号。C13 分别为 R 和 S。H28、H29 连接 C9，全局行 7557。</p>
<p id="origin"></p></details></main>
<script>
const data=__PAYLOAD__, get=id=>document.getElementById(id), limit=50;
let offset=0;
function select(query) {
 const q=query.trim().toUpperCase();
 return data.rows.filter(a=>!q || (q==='交换' && a[8]!==a[9]) ||
 (q==='关键' && ['B:173','C:46','D:91'].includes(a[1].split(' ')[0])) ||
 [a[0],a[1].split(' ')[0],a[1].split(' ')[1],a[2].toUpperCase(),'COM='+a[7],a[4]?'PDB='+a[4]:null].includes(q));
}
function show(reset){
 if(reset)offset=0;
 const hits=select(get('query').value), body=get('rows');body.textContent='';
 for(const a of hits.slice(offset,offset+limit)){
  const tr=document.createElement('tr');if(a[8]!==a[9])tr.className='swap';
  for(const item of a){const td=document.createElement('td');td.textContent=item||'—';tr.appendChild(td)}
  body.appendChild(tr)
 }
 get('count').textContent=hits.length?(offset+1)+'–'+Math.min(offset+limit,hits.length)+' / '+hits.length+' 个原子':'没有匹配记录';
 get('prev').disabled=offset===0;get('next').disabled=offset+limit>=hits.length;
}
document.querySelectorAll('button[data-query]').forEach(b=>b.onclick=()=>{get('query').value=b.dataset.query;show(true)});
get('scope').textContent=data.scope;get('origin').textContent=data.origin;
get('query').oninput=()=>show(true);get('query').value='交换';
get('prev').onclick=()=>{offset-=limit;show(false)};get('next').onclick=()=>{offset+=limit;show(false)};
show(true);
</script></html>"""


def report(root, out):
    meta, _, _ = open_package(root)
    from poses import csvrows
    from mw import require, save, sha
    require(root.resolve() not in out.resolve().parents and out.suffix.lower()=='.html'
            and not out.exists() and not out.is_symlink(), 'Choose a new HTML file outside the sealed package')
    r, s = [csvrows(root/n/'atom-crosswalk.csv') for n in ('R-Pyd', 'S-Pyd')]
    rows = []
    for a, b in zip(r, s):
        require(all(a[k] == b[k] for k in ('site', 'atom', 'element', 'system_row', 'itp_row',
                                            'pdb_serial', 'parent_system')), 'Common labels required')
        rows.append([a['system_row'], a['site']+' '+a['residue'], a['atom'], a['element'], a['pdb_serial'],
                     a['itp_row'], (a['parent_atom']+' / '+a['parent_system']) if a['parent_system'] else '',
                     str(a['planned_com_res']), a['reference_row'], b['reference_row']])
    member = meta['members']['R-Pyd']
    payload = dict(rows=rows, scope='简化模式 B　·　每成员 {:,} 帧　/　{:,} 个原子　/　{:,} 个氢　/　{} 个残基（含配体）'.format(
        member['frames'], member['atoms'], member['hydrogens'], member['residues']),
        origin='清单 SHA-256　'+sha(root/'manifest.json'))
    save(out, PAGE.replace('__PAYLOAD__', json.dumps(payload,ensure_ascii=False).replace('<',r'\u003c')))


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument('--check', type=Path, required=True)
    cli.add_argument('--out', type=Path, required=True)
    args = cli.parse_args()
    try:
        report(args.check, args.out)
    except Exception as exc:
        sys.exit('P2.9.1 report REVIEW '+str(exc))
