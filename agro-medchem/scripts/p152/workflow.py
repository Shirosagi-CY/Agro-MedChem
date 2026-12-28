"""P1.5.2. Only the explicit run --execute subcommand can start Gaussian."""
import argparse
import sys
from pathlib import Path
import shutil
import tempfile
from html import escape
import numpy as np
from mw import Engine, require, fit, save, read, sha, table
from jobs import (preflight, verify, snapshot, collect, local, WAVE, ROUTES, from_coordinates,
                  read_fchk, coordinates)
from inputs import safe_stem
from multiwfn_io import distribute
from surface import analyze_surface, FACTORS


def parser():
    cli=argparse.ArgumentParser(description=__doc__)
    commands=cli.add_subparsers(dest='action',required=True)
    for name in ('check','run','import','analyze','surface','format'):
        p=commands.add_parser(name)
        p.add_argument('--out',type=Path,required=True)
        if name not in ('surface','format'):
            p.add_argument('--job',type=Path,required=True)
        if name=='run':
            p.add_argument('--execute',action='store_true')
            p.add_argument('--stage',choices=['all']+list(ROUTES),default='all')
            p.add_argument('--gaussian')
            p.add_argument('--scratch',type=Path)
            p.add_argument('--allow-low-memory',action='store_true')
        if name in ('run','format'):
            p.add_argument('--formchk')
        if name=='format':
            p.add_argument('--chk',type=Path,required=True)
        if name in ('import','analyze'):
            p.add_argument('--results',type=Path)
            for key in ROUTES:
                p.add_argument('--'+key,type=Path,nargs='+')
        if name=='analyze':
            p.add_argument('--resp',choices=['both','gas','water','off'],default='both')
            p.add_argument('--esp',choices=['both','gas','water','off'],default='both')
            p.add_argument('--policy',choices=['auto','standard'],default='auto')
            p.add_argument('--protect',nargs='+',type=int,help='CH2 parent rows in reference numbering')
        if name=='surface':
            p.add_argument('--wave',required=True,nargs='+',type=Path,action='append')
        if name in ('surface','analyze'):
            p.add_argument('--multiwfn')
            p.add_argument('--settings',type=Path)
            p.add_argument('--threads',type=int,default=4)
            p.add_argument('--unit',choices=list(FACTORS),default='kcal/mol')
            p.add_argument('--grid',choices=['low','medium','high'],default='medium')
            p.add_argument('--bins',type=int,help='Explicit interval count. Default aligns kcal/mol tables to 5 kcal/mol.')
            p.add_argument('--spacing',type=float,default=.15)
            p.add_argument('--limits',type=float,nargs=2)
            p.add_argument('--render',action='store_true')
            p.add_argument('--vmd',help='VMD executable for --render')
    return cli


def phases(selection):
    return {'off':[],'both':['gas','water']}.get(selection,[selection])


def publish(folder,args,job,mols,sources,charges,meta,verified):
    results=distribute(job,mols,charges['gas'],charges['water'])
    names=[safe_stem(r['name']) for r in job['members']]
    require(len(set(s.casefold() for s in names))==len(names),'Ambiguous member output names')
    trace=[]
    for i,(rows,q) in enumerate(results):
        table(folder/f'member-{i}-resp2.csv',rows)
        lines=[]
        for row,(x,y,z),v in zip(rows,coordinates(mols[i]),q):
            k=row['reference_row']-1
            phase_rows={p+'_file_row':sources[p][2]['row_map'][k] for p in ('gas','water')}
            trace.append(dict(row,**phase_rows))
            lines.append(f"{row['element']:<3} {x:14.8f} {y:14.8f} {z:14.8f} {v:16.11f}\n")
        save(folder/f'member-{i}-resp2.chg',''.join(lines))
    table(folder/'trace.csv',trace)
    meta.update(delta=.5,members=[m['name'] for m in job['members']],
                charge_coordinates='individual selected poses' if job.get('origin')=='confirmed_pose' else 'P0 templates',
                fit_sha256={key:sha(folder/key) for key in ['inspection.json','resp-gas/phase.chg',
                                                              'resp-water/phase.chg']})
    meta['delivery']='verified' if verified else 'review only'
    if not verified:
        return
    with tempfile.TemporaryDirectory(dir=str(args.out)) as temp:
        staging=Path(temp)/'delivery'
        for i,member in enumerate(job['members']):
            dest=staging/names[i]
            dest.mkdir(parents=True)
            shutil.copyfile(args.job/member['template'],dest/'pose.sdf')
            require(sha(dest/'pose.sdf')==member['sha256'],'Changed member coordinates')
            shutil.copyfile(folder/f'member-{i}-resp2.chg',dest/'pose-resp2.chg')
            shutil.copyfile(folder/f'member-{i}-resp2.csv',dest/'resp2.csv')
        save(staging/'manifest.json',dict(job_sha256=meta['job_sha256'],coordinates=meta['charge_coordinates'],
             protocols={k:r['protocol'] for k,r in meta['resp'].items()},
             files={f.relative_to(staging).as_posix():sha(f) for f in staging.rglob('*') if f.is_file()}))
        staging.rename(args.out/'delivery')


def overview(root,entries):
    rows=[]
    links=[]
    for name,data in entries.items():
        link=(root/name/'index.html').relative_to(root).as_posix()
        for k in ['min','max']:
            rows.append(dict(molecule=data['label'],**data[k],low=data['limits'][0],high=data['limits'][1],
                             total_A2=data['area_A2'],report=link))
        preview=f'<img src="{escape(name)}/iso.png">' if (root/name/'iso.png').is_file() else ''
        links.append(f'<article><h2><a href="{escape(link)}">{escape(data["label"])} ↗</a></h2>'
              f'<p>{data["min"]["value"]:.6g} 至 {data["max"]["value"]:.6g} {data["unit"]} · '
              f'{data["area_A2"]:.4f} Å²</p>{preview}<img src="{escape(name)}/histogram.svg">'
              f'<a href="{escape(name)}/global-extrema.csv">极值坐标</a>　'
              f'<a href="{escape(name)}/histogram.csv">面积分布</a>　'
              f'<a href="{escape(name)}/iso.vmd">VMD</a></article>')
    if rows:
        table(root/'esp-summary.csv',rows)
        save(root/'index.html','''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>ESP · 表面静电势</title>
<style>body{margin:4vw auto;padding:0 4vw;max-width:1120px;font:16px/1.6 system-ui,sans-serif;color:#1b344a}
main{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,420px),1fr));gap:24px}
a{color:#18558c}img{display:block;width:100%}article{padding:0 22px 20px;border:1px solid #dbe4ed;border-radius:12px}</style>
<h1>表面静电势</h1><p>ρ = 0.001 a.u. · 点击分子名查看极值位置、点云与等值面。比较不同分子时请核对色标范围。　
<a href="esp-summary.csv">汇总数据</a></p><main>'''+''.join(links)+'</main></html>')


def batch(args,engine):
    waves=[p.resolve(strict=True) for part in args.wave for p in part]
    require(1<=len(waves)<=50 and len(waves)==len(set(waves)),'Select 1..50 distinct wavefunctions')
    entries={}
    errors={}
    for i,file in enumerate(waves,1):
        key=f'{i:03d}-'+safe_stem(file.stem)
        try:
            require(file.suffix.lower() in WAVE,'Expected FCH/FCHK')
            raw=read_fchk(file)
            xyz=raw['xyz']
            mol=from_coordinates(raw['z'],xyz)
            source=(file,xyz,dict(row_map=list(range(1,len(xyz)+1))))
            entries[key]=analyze_surface(engine,source,mol,args.out/key,file.stem,args)
        except Exception as exc:
            errors[key]=str(exc)
    overview(args.out,entries)
    save(args.out/'batch.json',dict(completed=list(entries),errors=errors))
    require(not errors,'Review batch failures '+str(errors))


def run_analysis(args,engine,folder,job,mols,sources,summary):
    resp=phases(args.resp)
    esp=phases(args.esp)
    need=set(resp+esp)
    require(need and need<=set(sources),'Select available phases. Missing '+str(need-set(sources)))
    meta=dict(reference=job['reference'],job_sha256=sha(args.job/'job.json'),resp={},esp={},
              delivery='none',executable=str(engine.exe),threads=engine.threads)
    charges={}
    protect=args.protect
    if args.policy=='auto' and protect is None and not job['members'][0]['cip']:
        protect=[]
    for p in resp:
        charges[p],meta['resp'][p]=fit(engine,sources[p],mols[0],folder/('resp-'+p),job['charge'],
                                      args.policy,protect)
    if len(resp)==2:
        require(meta['resp']['gas']['selected_groups']==meta['resp']['water']['selected_groups'],
                'Gas and water equivalence constraints differ')
        publish(folder,args,job,mols,sources,charges,meta,summary['verified_for_delivery'])
    save(folder/'resp-status.json',meta)
    errors={}
    for p in esp:
        key='esp-'+p
        try:
            meta['esp'][p]=analyze_surface(engine,sources[p],mols[0],folder/key,job['reference']+' · '+p,args)
        except Exception as exc:
            errors[p]=str(exc)
    meta['esp_errors']=errors
    overview(folder,{'esp-'+k:v for k,v in meta['esp'].items()})
    save(folder/'analysis.json',meta)
    print('Charge delivery:',meta['delivery'])
    require(not errors,'Incomplete ESP analysis '+str(errors))


def main(args):
    if args.action=='run':
        require(args.execute,'Explicit --execute is needed to start Gaussian')
        if args.out.exists():
            require(read(args.out/'.agro-medchem-run.json')==dict(stage='P1.5.2',action='run'),
                    'Not a resumable P1.5.2 run')
    if args.action not in ('surface','format'):
        job,mols,rows,report=preflight(args.job)
        print('Representative',job['reference'],'atoms',report['atom_count'],'H',report['hydrogens'])
        print('GJF',[(p,r['mem_GiB'],r['cores']) for p,r in report['stages'].items()],
              'free GiB',report['resources']['free_at_generation_GiB'],'memory warning',report['memory_warning'])
    if args.action!='run' or not args.out.exists():
        args.out.mkdir(parents=True)
        save(args.out/'.agro-medchem-run.json',dict(stage='P1.5.2',action=args.action))
    if args.action=='format':
        from jobs import format_only
        return format_only(args)
    if args.action in ('analyze','surface'):
        engine=Engine(args.threads,args.multiwfn,args.settings)
        if args.action=='surface':
            return batch(args,engine)
    root=args.out if args.action!='run' else Path(tempfile.mkdtemp(prefix='session-',dir=str(args.out.resolve())))
    inputs=root/'inputs'
    inputs.mkdir()
    save(inputs/'preflight.json',report)
    table(inputs/'mapping.csv',rows)
    for k in ROUTES:
        shutil.copyfile(args.job/(k+'.gjf'),inputs/(k+'.gjf'))
    if args.action=='check':
        return
    files=local(args,job,mols[0],report) if args.action=='run' else snapshot(collect(args),root/'imported')
    summary,sources=verify(job,mols[0],files,report)
    folder=root/'analysis'
    folder.mkdir()
    save(folder/'inspection.json',summary)
    print('Verified wavefunctions',list(sources),'complete provenance',summary['verified_for_delivery'])
    if args.action=='analyze':
        run_analysis(args,engine,folder,job,mols,sources,summary)


if __name__=='__main__':
    options=parser().parse_args()
    try:
        main(options)
    except Exception as exc:
        print('REVIEW:',exc,file=sys.stderr)
        sys.exit(2)
