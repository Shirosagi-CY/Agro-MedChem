"""Portable, offline selector. All filtering uses the actual unrounded distances."""
from pathlib import Path
import json
from dock import sha, save


def render(dest,meta,opts,flat,summary):
    poses=[]
    for r,f in zip(meta['poses'],flat):
        p={k:r.get(k) for k in ('id','lid','ligand','score','status','engine','cluster','delta',
                     'edge_A','edge_row','axis','reason','hbonds','distances','support','valid_units',
                     'planned_units','charge_status','boundary','cip')}
        p.update(selected=f['rank'],recurrent=f['recurrent'])
        poses.append(p)
    data=dict(dataset=sha(dest.parent/'dataset.json'),receptor=meta['receptor'],opts=opts,
              names=meta['names'],poses=poses,summary=summary,errors=meta['errors'])
    body=json.dumps(data,ensure_ascii=False,separators=(',',':'),allow_nan=False).replace('<',r'\u003c')
    page=Path(__file__).with_name('selector.html').read_text(encoding='utf8')
    save(dest/'index.html',page.replace('/*payload*/',body))
