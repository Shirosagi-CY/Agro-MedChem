"""Signed distances of five 3ABV/Pyd ligand atoms to ordered neighbour planes."""
import argparse
from pathlib import Path
import tempfile
import numpy as np

import trajectory_live_analysis as tr
from mw import read, require, save, sha, table
from poses import csvrows

MEMBERS = tr.assets.MEMBERS
# Centre, then its three bonded neighbours. No reordering by distance or element.
SITES = {'C1': ('C2','C3','C6'), 'C2': ('C1','N4','C12'),
         'C6': ('C1','N7','H27'), 'N7': ('C24','C6','N4'), 'N8': ('C3','C13','O20')}
PS = np.arange(0,100001,10)
WINDOWS = {'full': PS>=0, 'late': PS>20000, 'late100ps': (PS>20000)&(PS%100==0)}
SCHEMA = '3abv-ordered-planes-1'
BAND = .05


def signed_height(points):
    """(..., 4, 3) in the order X,A,B,C. A right-handed normal fixes the sign."""
    x = np.asarray(points,dtype=float)
    require(x.shape[-2:]==(4,3) and np.isfinite(x).all(),'Invalid plane coordinates')
    delta = x-x[...,1:2,:]
    normal = np.cross(delta[...,2,:],delta[...,3,:])
    area2 = np.linalg.norm(normal,axis=-1)
    require(np.all(area2>1.e-6),'Degenerate neighbour plane')
    return np.sum(delta[...,0,:]*normal,axis=-1)/area2


def site_indices(c):
    """Bind ordered reference IDs to the current member and verify each ITP bond."""
    by_ref = {int(v['reference_row']):v for v in c.lig}
    require(len(by_ref)==len(c.lig)==42 and set(by_ref)==set(range(1,43)),'Incomplete ligand map')
    indices=[]
    for centre,neighbours in SITES.items():
        ids=[]
        for label in (centre,*neighbours):
            row=by_ref[int(label[1:])]
            j=int(row['system_row'])-1
            require(row['atom']==label and int(row['member_row'])==int(label[1:])
                    and j==tr.P+int(label[1:])-1 and c.rows[j]['atom']==label,'Changed plane identity '+label)
            ids.append(j)
        require(c.adj[ids[0]]==set(ids[1:]),'Changed neighbours at '+centre)
        indices.append(ids)
    return np.array(indices)


def prepare(md,raw,analysis):
    # import_run can build a cache when absent. Require BOTH complete first.
    files=('cache.json','continuous_A.npy','boxes_A.npy','solute.csv','atom-map.csv','pbc.csv')
    caches={name:analysis/name/'cache' for name in MEMBERS}
    for n,d in caches.items():
        require(not d.is_symlink() and all((d/k).is_file() and not (d/k).is_symlink() for k in files),
                'Requires a complete existing production cache for '+n)
        record=read(d/'cache.json')
        require(record['synthetic'] is False and record['name']==n
                and record['clock']['frames']==len(PS),'Expected real 100 ns cache for '+n)
    ctx,streams={},{}
    for n,d in caches.items():
        ctx[n],streams[n]=tr.import_run(md,raw,d,n)
        require(ctx[n].status['synthetic_analysis'] is False and
                all(v['mode']=='production' and v['charge_source']=='RESP2(0.5)' for v in ctx[n].lig),
                'Unverified charge or production mode')
    tr.check_pair(*[ctx[n] for n in MEMBERS])
    return ctx,streams


def measure(c,stream):
    ids=site_indices(c)
    h=np.empty((len(PS),len(SITES)))
    count=0
    for j,(ix,x) in enumerate(stream()):
        require(j<len(PS) and ix['row']==j+1 and ix['relative_ps']==PS[j] and
                ix['step']==c.clock['initial_step']+5000*j,'Missing or reordered frame')
        require(x.shape==(tr.N,3) and np.isfinite(x).all(),'Invalid solute frame')
        c.tracker.validate(x)
        h[j]=signed_height(x[ids])
        count+=1
    require(count==len(PS),'Incomplete production trajectory')
    return h,dict(ordered_system_rows=(ids+1).tolist(),identity=c.identity,
                  docking_signed_A=dict(zip(SITES,signed_height(c.dock[ids]).tolist())))


def switches(h,band):
    """Count changes of side, retaining the last outside sign through the central band."""
    h=np.asarray(h,float)
    signs=np.sign(h[np.abs(h)>band])
    return int(np.count_nonzero(signs[1:]!=signs[:-1]))


def describe(h):
    h=np.asarray(h,float)
    require(h.ndim==1 and len(h)>1 and np.isfinite(h).all(),'Invalid height trace')
    q=np.abs(h)
    return dict(frames=len(h),mean_A=float(h.mean()),sd_A=float(h.std(ddof=1)),
                mean_abs_A=float(q.mean()),median_abs_A=float(np.median(q)),
                p05_abs_A=float(np.percentile(q,5)),p95_abs_A=float(np.percentile(q,95)),
                max_abs_A=float(q.max()),negative=int((h < -BAND).sum()),
                central=int((q<=BAND).sum()),positive=int((h>BAND).sum()),
                adjacent_opposite=int(np.count_nonzero(h[1:]*h[:-1]<0)),
                switches_005A=switches(h,BAND),switches_010A=switches(h,.10))


def summary(data):
    return [dict(member=n,window=w,site=s,**describe(data[n][mask,j]))
            for n in MEMBERS for w,mask in WINDOWS.items() for j,s in enumerate(SITES)]


def records(data,first):
    return [dict(row=i+1,relative_ps=int(t),step=first+5000*i,
                 **{n[0]+'_'+s+'_A':float(data[n][i,j]) for n in MEMBERS for j,s in enumerate(SITES)})
            for i,t in enumerate(PS)]

def figure(data,out):
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt
    ink='#19334a'
    colors=('#00776b','#b55225')
    with plt.rc_context({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.edgecolor':'#a7b6bf','pdf.fonttype':42,'text.color':ink,
                         'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink}):
        fig=plt.figure(figsize=(11,8.4))
        grid=fig.add_gridspec(3,2,left=.09,right=.97,top=.84,bottom=.119,hspace=.53,wspace=.21,
                              height_ratios=(1,1,1.05))
        fig.text(.09,.94,'3ABV   /   Ligand geometry across 100 ns',fontsize=18,weight='bold')
        fig.text(.09,.897,'Dots show every 10 ps sample. Lines show 1 ns medians. '
                          'The sign-change criterion excludes heights within ±0.05 Å.')
        for row,s in enumerate(('N7','N8')):
            j=list(SITES).index(s)
            limit=max(.12,1.08*max(np.max(abs(data[n][:,j])) for n in MEMBERS))
            for col,(n,color) in enumerate(zip(MEMBERS,colors)):
                ax=fig.add_subplot(grid[row,col])
                h=data[n][:,j]
                from publication_axes import numeric_y
                numeric_y(ax)
                ax.scatter(PS/1000,h,s=3,lw=0,alpha=.22,rasterized=True,color=color)
                blocks=[np.median(h[100*i+(i>0):100*(i+1)+1]) for i in range(100)]
                ax.step(np.arange(101),np.r_[blocks,blocks[-1]],where='post',lw=1.2,color=ink)
                ax.set(xlim=(0,100),ylim=(-limit,limit),xticks=np.arange(0,101,20))
                ax.set_title(n+'    '+s+'   /   '+' · '.join(SITES[s]),loc='left',weight='bold',color=color)
                if col==0:
                    ax.set_ylabel('Signed height (Å)')
                if row==1:
                    ax.set_xlabel('Production time (ns)')
        ax=fig.add_subplot(grid[2,:])
        ax.set_title('Absolute height from 20 to 100 ns   /   Median and 5th–95th percentiles',
                     loc='left',weight='bold',color=ink,fontsize=11)
        for n,color,offset,marker in zip(MEMBERS,colors,(-.09,.09),('o','s')):
            q=np.percentile(abs(data[n][WINDOWS['late']]),[5,50,95],axis=0)
            ax.errorbar(np.arange(5)+offset,q[1],yerr=[q[1]-q[0],q[2]-q[1]],fmt=marker,
                        color=color,capsize=4,label=n,markersize=6,lw=1.5)
        ax.set(xticks=range(5),xticklabels=list(SITES),ylabel='Absolute height (Å)',xlim=(-.5,4.5))
        ax.set_ylim(bottom=0)
        numeric_y(ax)
        ax.legend(frameon=False,loc='upper left',ncol=2)
        fig.text(.09,.044,'Ordered plane normals define the signs. Reflections reverse signs. '
                         'Observed changes of side do not establish inversion kinetics.',fontsize=9)
        for ext in ('pdf','png'):
            fig.savefig(out/('planes.'+ext),dpi=300,facecolor='white')
        plt.close(fig)


def verify(out):
    require(sha(out/'result.json')==(out/'result.sha256').read_text().strip(),'Changed geometry result')
    doc=read(out/'result.json')
    require(doc['schema']==SCHEMA and doc['synthetic'] is False and doc['frames']==len(PS)
            and doc['neighbours']=={s:list(v) for s,v in SITES.items()} and doc['central_band_A']==BAND
            and list(doc.get('members',{}))==list(MEMBERS) and doc['interval_ps']==10
            and all(doc['members'][n]['identity']['cip']=={'13':n[0]} for n in MEMBERS)
            and set(doc['files'])=={'planes.csv','summary.csv','planes.pdf','planes.png'}
            and all(sha(out/k)==h for k,h in doc['files'].items()),'Changed geometry records')
    verify_records(out,doc['first_step'])
    return doc


def verify_records(out,first):
    rows=csvrows(out/'planes.csv')
    require(len(rows)==len(PS) and all(int(r['row'])==i+1 and int(r['relative_ps'])==PS[i]
            and int(r['step'])==first+5000*i for i,r in enumerate(rows)),'Wrong frame grid')
    data={n:np.array([[float(r[n[0]+'_'+s+'_A']) for s in SITES] for r in rows]) for n in MEMBERS}
    actual=csvrows(out/'summary.csv')
    expected=summary(data)
    require(len(actual)==len(expected) and all(a.keys()==e.keys() and all(
        a[k]==v if isinstance(v,str) else abs(float(a[k])-v)<1.e-11 for k,v in e.items())
        for a,e in zip(actual,expected)),'Summary does not reproduce from signed heights')


def analyze(md,raw,analysis,out):
    require(not out.exists() and not out.is_symlink(),'Use a new result directory')
    for source in (md,raw,analysis):
        require(source.resolve() not in out.resolve().parents,'Choose output outside input trees')
    ctx,streams=prepare(md,raw,analysis)
    data,proof={},{}
    for n in MEMBERS:
        data[n],proof[n]=measure(ctx[n],streams[n])
        proof[n].update(handoff=sha(raw/n/'handoff.json'),cache=sha(analysis/n/'cache/cache.json'),
                        production=sha(md/n/'prod-pass.json'))
    first=ctx[MEMBERS[0]].clock['initial_step']
    out.parent.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=str(out.parent)) as tmp:
        d=Path(tmp)/'planes'
        d.mkdir()
        table(d/'planes.csv',records(data,first))
        table(d/'summary.csv',summary(data))
        figure(data,d)
        doc=dict(schema=SCHEMA,synthetic=False,frames=len(PS),first_step=first,interval_ps=10,
                 evidence=sha(md/'evidence.json'),members=proof,neighbours=SITES,central_band_A=BAND,
                 windows={k:dict(first_ps=int(PS[v][0]),last_ps=int(PS[v][-1]),frames=int(v.sum()),
                                 stride_ps=int(np.diff(PS[v])[0])) for k,v in WINDOWS.items()},
                 files={f.name:sha(f) for f in d.iterdir()})
        save(d/'result.json',doc)
        save(d/'result.sha256',sha(d/'result.json'))
        verified=verify(d)
        require(not out.exists(),'Concurrent geometry output')
        d.rename(out)
    return verified


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--md',type=Path,default=Path('live-md'))
    cli.add_argument('--raw',type=Path,default=Path('live-raw'))
    cli.add_argument('--analysis',type=Path,default=Path('live-analysis'))
    cli.add_argument('--out',type=Path,default=Path('live-planes'))
    cli.add_argument('--verify',action='store_true')
    a=cli.parse_args()
    doc=verify(a.out) if a.verify else analyze(a.md,a.raw,a.analysis,a.out)
    print(doc['schema'],doc['frames'],'frames per member',a.out)
