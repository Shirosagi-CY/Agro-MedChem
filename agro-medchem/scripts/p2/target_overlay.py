"""Compare two fixed 3ABV side-chain donor–O16 pairs across verified Vina and MD records."""
import argparse
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
import contacts_live_analysis as ct
from mw import read, require, save, sha, table
from poses import csvrows

NAMES = ('R-Pyd', 'S-Pyd')
SITES = {'B:173': ('TRP', 'NE1', 'HE1'), 'D:91': ('TYR', 'OH', 'HH')}
PS = np.arange(0,100001,10)
WINDOWS = {'full': slice(0,None), 'late': slice(2001,None)}
MD = dict(DA_A=3.5,DHA_deg=150.)
DOCK = dict(donor_acceptor_A=3.5,hydrogen_acceptor_A=2.5,min_DHA_deg=120.)
FIELDS = ('DA_A','HA_A','DHA_deg')


def classify(da,ha,angle):
    """Nonexclusive failure flags, preserving the absence of an MD H-A distance test."""
    da,ha,angle = np.asarray([da,ha,angle],float)
    require(np.isfinite([da,ha,angle]).all() and np.all(da>0) and np.all(ha>0) and
            np.all((angle>=0)&(angle<=180)), 'Invalid D-H-A geometry')
    f = dict(fail_DA=da>MD['DA_A'],fail_MD_angle=angle<MD['DHA_deg'],
             fail_dock_angle=angle<DOCK['min_DHA_deg'],fail_dock_HA=ha>DOCK['hydrogen_acceptor_A'])
    md = ~(f['fail_DA']|f['fail_MD_angle'])
    dock = ~(f['fail_DA']|f['fail_dock_angle']|f['fail_dock_HA'])
    return dict(md=md,dock_geometry=dock,common=md&dock,**f)


def docking(root):
    # P1.4's verifier re-derives all accepted and rejected geometry from the original atom tables.
    subprocess.run([sys.executable,'-B','-X','utf8',str(Path(__file__).resolve().parents[1]/'p14/target_geometry.py'),
                    '--out',str(root),'--verify'], check=True)
    d = root/'batch/results'
    doc = read(root/'selection.json')
    handoff = read(d/'chosen/handoff.json')
    require(doc['mode']=='B' and doc['receptor']=='3ABV' and doc['chains']==list('BCD') and
            doc['criteria']==read(d/'dataset.json')['selection'] and
            all(doc['criteria'][k]==v for k,v in DOCK.items()) and
            doc['ranking_sha256']==sha(root/'ranking.csv') and handoff['confirmed'] is True and
            len(handoff['md'])==len(doc['selected'])==2,'Wrong receptor, selection or docking criteria')
    rows = csvrows(root/'target_geometry.csv')
    chosen,points = {},{}
    for name in NAMES:
        sel, = [r for r in doc['selected'] if r['ligand']==name]
        src, = [r for r in handoff['md'] if r['ligand']==name]
        pose = src['pose_id']
        path = d/'chosen/selected'/pose/'atoms.csv'
        require(src['engine']==sel['engine']=='vina' and sel['status']=='PASS' and sel['pose_id']==pose
                and sel['cip']=={'13':name[0]} and sha(path)==src['atoms_sha256'], 'Wrong selected pose')
        chosen[name] = (pose,csvrows(path))
        for site,(res,donor,h) in SITES.items():
            row, = [r for r in rows if r['pose_id']==pose and r['residue']==site and
                    r['donor']==donor and r['acceptor']=='O16']
            require(row['ligand']==name and row['selected']=='True' and row['status']=='PASS'
                    and row['amino_acid']==res and row['hydrogen']==h
                    and row['member_row']==row['reference_row']=='16','Wrong docked donor or acceptor')
            flags = classify(*np.array([float(row[k]) for k in FIELDS]))
            require(bool(flags['dock_geometry'])==(row['counted']=='True'),'Inconsistent Vina H-bond')
            points[name,site] = dict(row,**{k:int(v) for k,v in flags.items()})
    return chosen,points


def pose_identity(name,lig,chosen):
    pose,original = chosen
    fields = ('molecule','element','member_row','reference_row','parent_row','source_row','source_id')
    require(len(lig)==len(original)==42 and all(r['pose_id']==pose and r['molecule']==name
            and int(r['system_row'])==7548+i and int(r['member_row'])==i and r['atom']==r['element']+str(i)
            and all(r[k]==a[k] for k in fields) and all(float(r[k+'_A'])==float(a[k+'_A']) for k in 'xyz')
            for i,(r,a) in enumerate(zip(lig,original),1)),'Wrong Vina pose or atom map')


def lineage(root,name,d,q,chosen):
    """Bind P2.8's production receipt to the contact maps and the original Vina coordinates."""
    path = next((root/k for k in ('all-receipt.json','contacts-receipt.json') if (root/k).is_file()),None)
    require(path is not None,'Missing P2.8 production receipt')
    receipt = read(path)
    proof = receipt['members'][name]
    cache = root/name/'cache/cache.json'
    data = read(cache)
    require(receipt['synthetic'] is False and receipt['frames_per_member']==len(PS)
            and data['synthetic'] is False and data['name']==name and sha(cache)==proof['cache']
            and data['source']==proof['source'] and data['identity']==proof['identity']
            and data['identity']['cip']==q['cip'] and data['identity']['H28_H29_reference']==q['reference_H28_H29']
            and data['clock']['initial_step']==q['first']['step'] and data['clock']['frames']==q['count']
            and data['files']['solute.csv']==q['files']['solute.csv']
            and data['files']['atom-map.csv']==q['files']['atoms.csv'],'Wrong P2.8 production lineage')
    lig = csvrows(d/'atoms.csv')
    require(all(r['mode']=='production' and r['charge_source']=='RESP2(0.5)' for r in lig),
            'Real RESP2 production map required')
    pose_identity(name,lig,chosen)
    return dict(receipt=sha(path),**proof)


def trace(d,q,name,points,preview):
    st = q['settings']
    require(q['member']==name and q['preview'] is preview and q['count']==len(PS) and st['stride']==5000
            and st['interval_ps']==10 and all(st[k]==v for k,v in MD.items())
            and q['cip']=={'13':name[0]} and q['hydrogen_parents']==3812 and
            q['reference_H28_H29']==([28,29] if name==NAMES[0] else [29,28]), 'Wrong MD settings or identity')
    atoms = csvrows(d/'solute.csv')
    t = csvrows(d/'timeseries.csv')
    require(len(t)==len(PS) and len(atoms)==7590, 'Incomplete contact trace')
    def col(k):
        return np.array([float(row[k]) for row in t])
    keys = read(d/'features.json')['keys']
    with np.load(d/'fingerprints.npz',allow_pickle=False) as f:
        require(all(np.array_equal(f[k],col(k)) for k in ct.it.TIME) and
                np.array_equal(col('relative_ps'),PS) and np.array_equal(col('step'),PS*500+q['first']['step'])
                and np.array_equal(col('row'),np.arange(len(PS))+q['first']['row'])
                and (preview or q['first']['row']==1),'Missing, duplicated or off-clock frame')
        masks = f['masks']
    result = {}
    for site,(res,donor,h) in SITES.items():
        ids = q['donor_H_O16_system_rows'][site]
        a,b,c = [atoms[i-1] for i in ids]
        require([int(x['system_row']) for x in (a,b,c)]==ids and ids[2]==7564
                and all(x['chain']+':'+x['resid']==site and x['residue']==res for x in (a,b))
                and a['pdb_serial']==points[name,site]['donor_PDB'] and a['atom']==donor
                and b['atom']==h and b['parent_system']==a['system_row']
                and c['atom']=='O16' and c['reference_row']==c['local_row']=='16','Broken D-H-O16 map')
        xyz = [col(site+'|'+k) for k in ('donor-O16_A','H-O16_A','DHA_deg')]
        hits = classify(*xyz)
        any_hb = (masks[:,keys.index(site)] & q['bits']['HB'])!=0
        require(np.array_equal(col(site+'|donor-O16_HB'),hits['md']) and
                np.array_equal(col(site.replace(':','')+'_Hbond'),any_hb) and
                np.all(~hits['md']|any_hb) and abs(100*hits['md'].mean()-q['donor_O16_HB_pct'][site])<1.e-8,
                'Inconsistent MD pair or residue history')
        result[site] = (xyz,dict(hits,residue_any_md=any_hb))
    return result,[{k:r[k] for k in ('row','step','part')} for r in t]


def occupancy(name,series,portion,window,preview):
    hits = {k:v[1] for k,v in series.items()}
    left,right = hits.values()
    # Simultaneous pass requires both sites. Its failure flags mean either site failed that test.
    hits['both_sites'] = {k: (left[k]|right[k] if k.startswith('fail_') else left[k]&right[k]) for k in left}
    t = PS[portion]
    for site,checks in hits.items():
        row = dict(preview=preview,member=name,window=window,site=site,first_ps=int(t[0]),last_ps=int(t[-1]),frames=len(t))
        for k,v in checks.items():
            count = int(v[portion].sum())
            row[k+'_frames'] = count
            row[k+'_pct'] = 100*count/len(t)
        yield row


def figures(out,data,points,preview):
    plt = ct.pyplot()
    from matplotlib.colors import LogNorm
    from matplotlib.lines import Line2D
    maximum = max([float(p['DA_A']) for p in points.values()] +
                  [float(x[0].max()) for series in data.values() for x,_ in series.values()])
    # Keep the same near-contact resolution when one trajectory shows large separations.
    edges = np.linspace(0,6,121)
    if maximum>6:
        edges = np.r_[edges, np.geomspace(6,maximum+.1,81)[1:]]
    angles = np.arange(0,181,2)
    images = {}
    for window,ix in WINDOWS.items():
        for n,series in data.items():
            for site,((da,ha,angle),_) in series.items():
                h = np.histogram2d(da[ix],angle[ix],bins=(edges,angles))[0]
                require(h.sum()==len(PS[ix]),'Lost observations in density plot')
                images[window,n,site] = (100*h/h.sum()/np.diff(edges)[:,None]/2).T
    peak = max(h.max() for h in images.values())
    norm = LogNorm(min(h[h>0].min() for h in images.values())*.99,peak)
    labels = [('Vina pose','#bd1e40',''),('D–A ≤ 3.5 Å','#293856','--'),
              ('MD ≥ 150°','#126668','-.'),('Dock ≥ 120°','#bd5713',':')]
    for window,ix in WINDOWS.items():
        fig,axes = plt.subplots(2,2,figsize=(11,8.2),sharex=True,sharey=True)
        fig.subplots_adjust(top=.79,bottom=.13,left=.085,right=.87,hspace=.37,wspace=.13)
        period = '[0, 100]' if window=='full' else '(20, 100]'
        prefix = 'SYNTHETIC MD  /  unrelated Vina reference' if preview else 'Production MD  /  selected Vina poses'
        fig.suptitle(prefix+'     ·     '+period+' ns     ·     '+f'{len(PS[ix]):,} frames each',
                     fontsize=15,weight='bold',color='#19334a',y=.967)
        fig.legend([Line2D([],[],color=c,ls=ls,marker='*' if not ls else None,markersize=12)
                    for _,c,ls in labels[:1]],[labels[0][0]+"    /    D–A ≤ 3.5 Å    /    MD ≥ 150°    /    Dock ≥ 120°"],frameon=False,ncol=1,
                   loc='upper center',bbox_to_anchor=(.49,.923))
        for i,(site,(res,atom,h)) in enumerate(SITES.items()):
            for j,n in enumerate(NAMES):
                ax = axes[i,j]
                p = points[n,site]
                flags = data[n][site][1]
                ax.set_facecolor('#edf2f5')
                im = ax.pcolormesh(edges,angles,images[window,n,site],norm=norm,cmap='viridis',rasterized=True)
                if maximum>6:
                    # Explicit transforms keep the 6 Å transition identical on old and new Matplotlib.
                    ax.set_xscale('function',functions=(
                        lambda x:np.minimum(x,6)+1.5*np.log(np.maximum(x,6)/6),
                        lambda x:np.minimum(x,6)+6*np.expm1(np.maximum(x-6,0)/1.5)))
                    ax.set_xticks([k for k in (0,1,2,3,4,5,6,10,20,50,100,200,500) if k<=edges[-1]])
                    ax.xaxis.set_major_formatter(plt.ScalarFormatter())
                from publication_axes import numeric_y
                numeric_y(ax)
                ax.scatter(float(p['DA_A']),float(p['DHA_deg']),marker='*',s=195,c=labels[0][1],
                           edgecolors='white',lw=.85,zorder=4)
                ax.set_yticks(range(0,181,30))
                ax.set_xlim(0,edges[-1])
                pct = [100*flags[k][ix].mean() for k in ('md','dock_geometry','common')]
                ax.set_title(f'{n}   /   {site} {res} {atom}–{h}···O16\n'
                             'MD %.2f%%    Dock geometry %.2f%%    Both %.2f%%'%tuple(pct),
                             fontsize=10.3,loc='left',pad=7,color='#19334a')
                if j==0:
                    ax.set_ylabel('D–H···A angle (°)')
                if i==1:
                    ax.set_xlabel('D–A distance (Å)')
        fig.colorbar(im,cax=fig.add_axes([.898,.19,.016,.54]),label='Frame density (% per Å per degree)')
        fig.text(.086,.036,'Dock geometry also requires H–A ≤ 2.5 Å. Both means both definitions for the same pair. '
                 'Pale bins have no frames.',color='#324968',fontsize=9.3)
        ct.figure_files(plt,fig,out/('geometry-'+window))


def analyze(dock,analysis,out,*,preview=False):
    dock,analysis,out = map(Path,(dock,analysis,out))
    ct.it.p.fresh(out,dock,analysis)
    chosen,points = docking(dock)
    comparison = analysis/('comparison' if preview else 'contacts')
    result = read(comparison/'result.json')
    require(result['schema']==ct.SCHEMA+'-comparison' and result['preview'] is preview and
            result['count']==len(PS) and sha(comparison/'result.json')==(comparison/'result.sha256').read_text().strip()
            and all(sha(comparison/k)==v for k,v in result['files'].items()), 'Wrong comparison or preview mode')
    sources,data,summary,clock,blocks = {},{},{},{},[]
    for name in NAMES:
        d = analysis/name[0] if preview else analysis/name/'contacts'
        q = ct.verify(d)
        ref = sha(d/'result.json')
        require(result[name[0]+'_sha256']==ref,'Comparison points to a different contact analysis')
        sources[name] = dict(contacts=ref,md_pose=csvrows(d/'atoms.csv')[0]['pose_id'],vina_pose=chosen[name][0])
        if not preview:
            sources[name].update(lineage(analysis,name,d,q,chosen[name]))
        data[name],clock[name] = trace(d,q,name,points,preview)
        series = data[name]
        summary[name] = [r for win,part in WINDOWS.items() for r in occupancy(name,series,part,win,preview)]
        require(summary[name][2]['residue_any_md_frames']==q['both_targets_HB_frames'],'Joint residue mismatch')
        for j in range(10):
            part = slice(1000*j+int(j>0),1000*(j+1)+1)
            blocks.extend(occupancy(name,series,part,j+1,preview))
    require([r['step'] for r in clock[NAMES[0]]]==[r['step'] for r in clock[NAMES[1]]],
            'Member step grids differ')
    with tempfile.TemporaryDirectory(dir=str(out.parent)) as tmp:
        dest = Path(tmp)/'overlay'
        dest.mkdir()
        table(dest/'docking.csv',[dict(preview=preview,**p) for p in points.values()])
        table(dest/'occupancy.csv',[v for rows in summary.values() for v in rows])
        table(dest/'blocks.csv',blocks)
        frames = [dict(preview=preview,member=n,site=k,time_ps=t,**clock[n][i],
                       **dict(zip(FIELDS,(a[i] for a in g))),**{key:int(v[i]) for key,v in flags.items()})
                  for n,series in data.items() for k,(g,flags) in series.items() for i,t in enumerate(PS)]
        table(dest/'frames.csv',frames)
        figures(dest,data,points,preview)
        doc = dict(schema='3abv-target-overlay-v1',preview=preview,md=MD,docking=DOCK,
                   selection=sha(dock/'selection.json'),geometry=sha(dock/'target_geometry.csv'),
                   comparison=sha(comparison/'result.json'),members=sources,frames=len(PS))
        ct.seal(dest,doc)
        ct.it.p.commit(dest,out)
    return doc


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--dock',type=Path,default=Path('live-dock'))
    p.add_argument('--analysis',type=Path,default=Path('live-analysis'))
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--preview',action='store_true',help='Only the historical synthetic P2.8 full1 test')
    a = p.parse_args()
    doc = analyze(a.dock,a.analysis,a.out,preview=a.preview)
    print('SYNTHETIC TEST ONLY' if a.preview else 'PRODUCTION',doc['frames'],'frames per member',a.out)
