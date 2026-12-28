"""Real trajectory analysis CLI. Requires both accepted production and matching raw exports."""
from pathlib import Path
import argparse
import shutil
import numpy as np
import trajectory_live_analysis as tr
import bundle_live_md as bundle
import export281
import surface282 as surface
from mw import read,save,table,require,sha

MEMBERS = tr.assets.MEMBERS


def xwrite(f,ix,x,b):
    f.write(np.asarray(x/10,dtype=np.float32)[None],time=np.array([ix['relative_ps']],np.float32),
            step=np.array([ix['step']],np.int32),box=np.asarray(b/10,dtype=np.float32)[None])


def sasa(c,stream,cache,out,gmx):
    """GROMACS nonperiodic SASA on the continuous trajectory. Probe 1.4 A, 240 dots."""
    from mdtraj.formats import XTCTrajectoryFile
    tools = gmx,gmx.resolve().parent.parent/'share/gromacs/top'
    out.mkdir(parents=True)
    tmp = out/'input'
    tmp.mkdir()
    rows = c.rows
    require(set(r['element'] for r in rows)==set(surface.RADII), 'Unknown element for SASA')
    save(tmp/'solute.pdb',export281.pdb(rows,c.ref).replace('SYNTHETIC PREVIEW ONLY',
         'SYNTHETIC TEST' if c.status['synthetic_analysis'] else 'PRODUCTION SOLUTE'))
    subset = ('Protein_LIG','Protein','LIG','Pocket')
    save(tmp/'solute.ndx',bundle.ndx({k:c.groups[k]+1 for k in subset}))
    boxes = np.load(cache/'boxes_A.npy',allow_pickle=False)
    ixlist = []
    with XTCTrajectoryFile(str(tmp/'sample.xtc'),'w') as f:
        for i,(ix,x) in enumerate(stream()):
            if i%10:
                continue
            if not i:
                with XTCTrajectoryFile(str(tmp/'single.xtc'),'w') as first:
                    xwrite(first,ix,x,boxes[i])
            ixlist.append(ix)
            xwrite(f,ix,x,boxes[i])
    ids = sorted({next(i for i,r in enumerate(rows) if r['element']==el) for el in surface.RADII} |
                 {i for i,r in enumerate(rows) if r['element'] in ('Cl','F')})
    radii = []
    for i in ids:
        element=rows[i]['element']
        area,_=surface.native(tmp,tools,'single.xtc','atomnr '+str(i+1),'radius%d.xvg'%i,240,.14,[0.])
        expect=4*np.pi*(surface.RADII[element]+.14)**2
        require(abs(float(area[0,0])-expect)<.0011,'Unverified radius '+rows[i]['atom'])
        radii.append(dict(system_row=i+1,element=element,radius_nm=surface.RADII[element],
                          analytic_nm2=expect,gmx_nm2=float(area[0,0])))
    table(out/'radii.csv',radii)
    values,cmd=surface.measure(tmp,tools,out,'sample.xtc',[v['relative_ps'] for v in ixlist],240,.14,'sasa')
    samples=[dict(ix,**v) for ix,v in zip(ixlist,values)]
    table(out/'sasa.csv',samples)
    save(out/'result.json',dict(preview=c.status['synthetic_analysis'],gromacs=sha(gmx),commands=cmd,
                                nonperiodic=True,interval_ps=100,frames=len(samples)))
    return samples


def execute(a):
    import contacts_live_analysis as contacts
    import modes_live_analysis as modes
    import metrics_live_analysis as metrics
    ctx,streams={},{}
    a.out.mkdir(exist_ok=True,parents=True)
    for n in MEMBERS:
        print('Validating',n,flush=True)
        ctx[n],streams[n] = tr.import_run(a.md,a.raw,a.out/n/'cache',n)
    tr.check_pair(*(ctx[n] for n in MEMBERS))
    if a.action=='cache':
        return
    if a.action in ('metrics','contacts','all'):
        for n in MEMBERS:
            c,stream,d = ctx[n],streams[n],a.out/n
            if a.action!='contacts':
                rows = sasa(c,stream,d/'cache',d/'surface',a.gmx)
                metrics.analyze(c,stream(),d/'metrics',sasa=rows)
            if a.action!='metrics':
                contacts.analyze(c,stream(),d/'contacts')
        if a.action!='contacts':
            metrics.compare(*(a.out/n/'metrics' for n in MEMBERS),a.out/'metrics')
        if a.action!='metrics':
            contacts.compare(*(a.out/n/'contacts' for n in MEMBERS),a.out/'contacts')
    if a.action in ('modes','all'):
        modes.analyze(ctx,streams,a.out/'modes')
    save(a.out/(a.action+'-receipt.json'),dict(synthetic=False,frames_per_member=10001,
         members={n:dict(source=sha(a.raw/n/'handoff.json'),cache=sha(a.out/n/'cache/cache.json'),
                    identity=ctx[n].identity) for n in MEMBERS}))


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('action',choices=('cache','metrics','contacts','modes','all'))
    cli.add_argument('--raw',type=Path,default=Path('live-raw'))
    cli.add_argument('--md',type=Path,default=Path('live-md'))
    cli.add_argument('--out',type=Path,default=Path('live-analysis'))
    cli.add_argument('--gmx',default='gmx')
    args=cli.parse_args()
    args.gmx = Path(shutil.which(args.gmx) or args.gmx).absolute()
    execute(args)
