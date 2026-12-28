"""Single-trajectory endpoint calculations for 3ABV on the verified live production pair."""
from pathlib import Path
import argparse
import os
import re
import shutil
import tempfile
import numpy as np
from scipy.spatial import cKDTree
import trajectory_live_analysis as tr
import amber_live_energy as amber
import solver_live_energy as solver
import mpi_live_energy as mpi
import report_live_energy as report
from runner_live_md import digest, exclusive
from mw import save, read, require, table, sha
from poses import csvrows

MEMBERS=tr.assets.MEMBERS
MODELS=('GB','PB')
# Retain the old clock when reading an existing archive through the Python API.
# The CLI always resolves and locks a window before opening the trajectory.
LEGACY_TIMES=tuple(range(20100,100001,100))
TIMES=list(LEGACY_TIMES)
TEST=np.linspace(0,len(TIMES)-1,10).round().astype(int).tolist()


def configure(times):
    times=list(times)
    require(10<=len(times)<=1000 and all(type(t) is int for t in times)
            and times[0]>=100 and times[-1]<=100000 and times[0]%100==0
            and times==list(range(times[0],times[-1]+1,100)),
            'Expected a complete window on the production 100 ps grid, at least 10 samples')
    report.configure(times)
    TIMES[:]=times
    TEST[:]=np.linspace(0,len(TIMES)-1,10).round().astype(int).tolist()


def window():
    return dict(interval_ps=100,start_excluded_ps=TIMES[0]-100,end_ps=TIMES[-1])


def selected_frames(c,stream):
    """Read and validate the entire production clock, yielding the requested subset only."""
    require(not c.status['synthetic_analysis'] and c.clock['frames']==10001,
            'Only a complete production trajectory can be sampled')
    count=0
    i=0
    for j,(ix,x) in enumerate(stream()):
        require(j<10001 and ix['row']==j+1 and ix['relative_ps']==j*10
                and ix['step']==c.clock['initial_step']+5000*j,'Off-clock source frame')
        count+=1
        if i<len(TIMES) and ix['relative_ps']==TIMES[i]:
            yield i,ix,x
            i+=1
    require(count==10001 and i==len(TIMES),'Incomplete production clock or sample window')


def sample(c,stream,root):
    """One 100 ns trajectory per enantiomer. No reassignment to a nearer protein image."""
    root.mkdir(parents=True)
    rows=[]
    g=c.groups
    ph,lh=g['Protein_Heavy'],g['LIG_Heavy']
    arr=np.lib.format.open_memmap(root/'samples_A.npy',mode='w+',dtype=np.float32,shape=(len(TIMES),tr.N,3))
    for i,ix,x in selected_frames(c,stream):
        c.tracker.validate(x)
        fit=tr.pbc.fit(x,c.ref,g['Backbone'])
        y=tr.pbc.transform(x,fit)
        # Intended for implicit-solvent analysis; no periodic cell in the exported coordinates.
        near=float(cKDTree(y[ph]).query(y[lh])[0].min())
        pocket=float(cKDTree(y[g['Pocket_Heavy']]).query(y[lh])[0].min())
        require(near>.8 and np.max(abs(y))<990, 'Severe clash or coordinate overflow')
        arr[i]=y
        rows.append(dict(frame=i+1,time_ps=ix['relative_ps'],source_row=ix['row'],step=ix['step'],
                         nearest_A=near,pocket_A=pocket,detached=near>report.CUTOFF_A,
                         pocket_far=pocket>report.CUTOFF_A,pilot=i in TEST))
    require([r['time_ps'] for r in rows]==TIMES,'Missing sample or wrong time window')
    arr.flush()
    del arr
    table(root/'times.csv',rows)
    return {k:sum(r[k] for r in rows) for k in ('detached','pocket_far')}


def separation(out,info,action,reviewed):
    """Audit all sampled distances. The pocket is a subset of the protein."""
    path=out/'samples/times.csv'
    token=info['files']['samples/times.csv']
    rows=csvrows(path)
    require(len(rows)==len(TIMES) and digest(path)==token,'Changed sampling evidence')
    counts=dict(detached=0,pocket_far=0)
    for i,(row,t) in enumerate(zip(rows,TIMES),1):
        near,pocket=float(row['nearest_A']),float(row['pocket_A'])
        require(int(row['frame'])==i and float(row['time_ps'])==t and int(row['source_row'])==t//10+1
                and .8<near<=pocket and np.isfinite(pocket),'Invalid sample distance or time')
        for key,d in (('detached',near),('pocket_far',pocket)):
            far=d>report.CUTOFF_A
            require(row.get(key,str(far))==str(far),'Incorrect sample flag '+key)
            counts[key]+=int(far)
    require(info['detached']==counts['detached'] and info.get('pocket_far',counts['pocket_far'])==counts['pocket_far'],
            'Separation totals disagree with samples')
    record=dict(**counts,frames=len(rows),cutoff_A=report.CUTOFF_A,times_sha256=token,
                review='not_required' if not counts['pocket_far'] else 'pending')
    if counts['pocket_far'] and action!='prepare':
        prior=out/'separation-review.json'
        record['review']='--reviewed-separation'
        if not prior.exists():
            require(reviewed and action in ('pilot','run'),
                    'Inspect times.csv for pocket or protein separation before --reviewed-separation')
            save(prior,record)
        require(read(prior)==record,'Review does not match this sampling window')
    return record


def mapping(c,base):
    sites={}
    amap=csvrows(base/'atom-map.csv')
    require(len(amap)==tr.N,'Incomplete Amber mapping')
    for i,(a,v) in enumerate(zip(amap,c.rows),1):
        hydrogen=v['element']=='H'
        parent=v['parent_system']
        require(int(a['system_row'])==int(v['system_row'])==i and all(a[k]==v[k] for k in
                ('chain','resid','atom','reference_row')) and
                a['parent_system']==(parent if hydrogen else '') and
                a['construction_parent_system']==('' if hydrogen else parent),
                'Amber index disagreement '+str(i))
        if parent:
            require(c.adj[i-1]=={int(parent)-1} and
                    (hydrogen or (v['element']=='O' and v['atom'] in ('OC1','OC2'))),
                    'Unexpected atom parent in covalent graph '+str(i))
        key=int(a['com_residue'])
        label=(a['chain']+':'+a['resid'],v['residue'])
        require(sites.setdefault(key,label)==label,'Ambiguous residue')
    require(set(sites)==set(range(1,481)) and {x[0] for x in sites.values()}==report.ALL_SITES and
            sites[480]==('L:1','LIG'),'Invalid residue coverage')
    return sites


def topfiles(base,k):
    return {part:base/k/(part+'.prmtop') for part in ('COM','REC','LIG')}


def prepare(a):
    contexts,streams={},{}
    for n in MEMBERS:
        receipt=a.out/n/'prepared.json'
        if receipt.exists():
            origin=read(receipt)['origin']
            require(all(origin.get(k)==v for k,v in window().items()),
                    'A different sampling window is already bound to this output. Use a new --out.')
        else:
            require(a.action=='prepare','Run prepare before calculating energies')
            require(not any(p.exists() for p in (a.out/n/'runs',a.out/'tables'/n,a.out/'report')),
                    'Unbound energy results present. Prepare in a new output folder.')
    for n in MEMBERS:
        contexts[n],streams[n]=tr.import_run(a.md,a.raw,a.analysis/n/'cache',n)
    tr.check_pair(*contexts.values())
    for n in MEMBERS:
        out=a.out/n
        src=a.raw/n
        origin=dict(source=sha(src/'handoff.json'),cache=sha(a.analysis/n/'cache/cache.json'),
                    member=n,**window())
        group=out/'samples'
        base=out/'amber'
        if not (out/'prepared.json').exists():
            require(a.action=='prepare','Run prepare before calculating energies')
            out.mkdir(parents=True,exist_ok=True)
            if not base.exists():
                amber.convert(src,base,a.parmed_dir)
            audit=read(base/'audit.json')
            require(audit['source']==origin['source'] and
                    all(digest(base/k)==h for k,h in audit['files'].items()),'Wrong Amber input')
            if group.exists():
                raise ValueError('Incomplete samples. Inspect before restarting in a new output folder')
            counts=sample(contexts[n],streams[n],group)
            save(out/'prepared.json',dict(origin=origin,**counts,
                 files={f.relative_to(out).as_posix():digest(f) for root in (base,group)
                        for f in root.rglob('*') if f.is_file()}))
        info=read(out/'prepared.json')
        require(info['origin']==origin and all(digest(out/k)==v for k,v in info['files'].items()),
                'Changed endpoint inputs')
        for k in MODELS:
            amber.check_existing(src,k,topfiles(base,k),a.parmed_dir)
        sites=mapping(contexts[n],base)
        evidence=separation(out,info,a.action,a.reviewed_separation)
        print(n,len(TIMES),'samples, far from pocket',evidence['pocket_far'],'far from protein',evidence['detached'],
              'review',evidence['review'],flush=True)
        yield n,(sites,evidence)


def mdcrd(path,data,ids):
    with path.open('x',encoding='ascii',newline='\n') as f:
        f.write('Continuous, protein-aligned 3ABV complex in angstrom, no box\n')
        for j in ids:
            flat=data[j].ravel()
            require(flat.shape==(3*tr.N,) and np.isfinite(flat).all() and np.max(abs(flat))<990,
                    'Invalid coordinate range')
            np.savetxt(f,flat.reshape(-1,10),fmt='%8.3f',delimiter='')
    check_mdcrd(path,data,ids)


def check_mdcrd(path,data,ids):
    with path.open('r',encoding='ascii') as f:
        next(f)
        for j in ids:
            s=''.join(next(f).rstrip('\n') for _ in range(3*tr.N//10))
            x=np.frombuffer(s.encode('ascii'),dtype='S8').astype(float).reshape(-1,3)
            require(x.shape==data[j].shape and np.max(abs(x-data[j]))<=.000501, 'MDCRD precision/order')
        require(f.read()=='','Unexpected MDCRD frame')


def backend_names(source,actual,label):
    """Compare against a *predicted* Amber rewrite of the audited 3ABV source.

    Never infer a permutation or infer protonation from an engine label. Every
    non-name field, including screening, hydrogen bonds and exclusions, must
    match byte for byte after the timestamp line.
    """
    def sections(p):
        header,body=p.read_bytes().split(b'\n',1)
        require(header.startswith(b'%VERSION  VERSION_STAMP = V0001.000  DATE = '),'Invalid PRMTOP')
        parts=body.split(b'%FLAG ')
        require(not parts[0],'Unexpected PRMTOP preamble')
        entries=[s.split(b'\n',1) for s in parts[1:]]
        result=dict(entries)
        require(len(result)==len(entries),'Repeated PRMTOP section')
        return result
    src,dst=sections(source),sections(actual)
    require(list(src)==list(dst),'Changed PRMTOP flags '+label)
    counts=dict(ILE_CD1=0,terminal_O=0,HIE=0)
    def unpack(key):
        fmt,*rows=src[key].splitlines()
        require(fmt==b'%FORMAT(20a4)' and all(len(r)%4==0 for r in rows),'Unexpected A4 field')
        return [row[j:j+4].strip() for row in rows for j in range(0,len(row),4)]
    def pack(values):
        raw=b''.join(v.ljust(4) for v in values)
        return b'%FORMAT(20a4)\n'+b''.join(raw[j:j+80]+b'\n' for j in range(0,len(raw),80))
    if src[b'TITLE']!=dst[b'TITLE']:
        title=unpack(b'TITLE')
        require(len(title)==3 and title[0]==b'AGRO' and title[1] in (b'GB',b'PB')
                and title[2] in (b'RPyd',b'SPyd'),'Unexpected live title')
        src[b'TITLE']=pack(title)
    if label in ('COM','REC') and (src[b'ATOM_NAME']!=dst[b'ATOM_NAME'] or
                                    src[b'RESIDUE_LABEL']!=dst[b'RESIDUE_LABEL']):
        names,labs=unpack(b'ATOM_NAME'),unpack(b'RESIDUE_LABEL')
        ptr=[int(s)-1 for s in src[b'RESIDUE_POINTER'].split(b'\n',1)[1].split()]+[len(names)]
        require(len(ptr)==len(labs)+1 and ptr[479]==7548,'Invalid protein extent')
        termini={239:b'GLU',377:b'MET',479:b'LEU'}
        for j,res in enumerate(labs[:479]):
            lo,hi=ptr[j:j+2]
            atoms=names[lo:hi]
            if res==b'HIS':
                require(atoms.count(b'HE2')==1 and b'HD1' not in atoms,'Not epsilon-protonated His')
                labs[j]=b'HIE'
                counts['HIE']+=1
            if res==b'ILE':
                require(atoms.count(b'CD')==1 and b'CD1' not in atoms,'Ambiguous ILE side chain')
                names[lo+atoms.index(b'CD')]=b'CD1'
                counts['ILE_CD1']+=1
            if j+1 in termini:
                require(res==termini[j+1] and atoms[-3:]==[b'C',b'OC1',b'OC2'],'Unexpected C terminus')
                names[hi-2:hi]=[b'O',b'OXT']
                counts['terminal_O']+=2
        require(counts==dict(ILE_CD1=30,terminal_O=6,HIE=12),'Unexpected 3ABV name inventory')
        src[b'ATOM_NAME'],src[b'RESIDUE_LABEL']=pack(names),pack(labs)
    for key,value in src.items():
        require(value==dst[key],'Backend changed '+label+' '+key.decode('ascii'))
    return counts


def validate(folder,model,base):
    log=(folder/'engine.log').read_text('utf8',errors='replace')
    require('Finalized...' in log and 'Run completed with 0 errors' in log and '[ERROR' not in log and
            all('Radii for '+k+': '+amber.amber.MODELS[model] in log
                for k in ('complex','receptor','ligand')), 'Incomplete run or changed radii')
    aliases={label:backend_names(p,folder/(label+'.prmtop'),label)
             for label,p in topfiles(base,model).items()}
    require(aliases['COM']==aliases['REC'],'Different COM and REC label changes')
    save(folder/'backend-names.json',aliases)
    mdouts=list(folder.glob('_GMXMMPBSA_*_*.mdout.*'))
    require(mdouts and all(any('_'+p+'_' in path.name for path in mdouts)
            for p in ('complex','receptor','ligand')), 'Missing Sander diagnostics')
    for p in mdouts:
        data=p.read_text('utf8',errors='replace')
        require(not re.search(r'(?i)PB bomb|not converged|convergence failure|failed to converge|'
                 r'no convergence|(?:^|\s)(?:NaN|[-+]?Infinity|[-+]?Inf)(?:\s|$)',data),
                 'Nonconvergence or invalid term in '+p.name)
    return [s for s in log.splitlines() if s.startswith('[WARNING')]


def segment(a,name,model,label,idx,sites,data,*,run):
    from parse_live_energy import parse
    base=a.out/name
    out=base/'runs'/model/label
    out.parent.mkdir(exist_ok=True,parents=True)
    ranks=min(a.ranks,len(idx))
    token=dict(model=model,prepared_sha=sha(base/'prepared.json'),indices=idx,
               input=solver.namelist(model,len(idx)),wrapper=sha(Path(solver.__file__)),
               engine=sha(a.exe),sander=digest(a.amberhome/'bin/sander'),ranks=ranks)
    # Old requests had no window field. Their only legal origin is (20,100] ns.
    if tuple(TIMES)!=LEGACY_TIMES:
        token['window']=window()
    times=[TIMES[j] for j in idx]
    if not out.exists():
        require(run and a.execute,'Missing accepted segment '+label)
        require(shutil.disk_usage(base).free>8*1024**3,'Insufficient space')
        temp=Path(tempfile.mkdtemp(prefix=label+'-attempt-',dir=str(out.parent.resolve())))
        print(name,model,label,'start',temp.name,flush=True)
        save(temp/'request.json',token)
        save(temp/'model.in',token['input'])
        mdcrd(temp/'sample.mdcrd',data,idx)
        command=solver.invoke(temp,a.exe,topfiles(base/'amber',model),'sample.mdcrd',
                              ':1-479',':480',ranks=ranks,mpi=a.amberhome/'bin/mpirun')
        notes=validate(temp,model,base/'amber')
        parse(temp,model,times,sites)
        mpi.split_coords(temp,len(idx),ranks,data,idx)
        from surface_live_energy import audit
        audit(temp,model,len(idx),ranks)
        files={p.name:digest(p) for p in temp.iterdir() if p.is_file() and
               (p.suffix in ('.csv','.mdin','.prmtop','.log','.json','.in','.dat') or '.mdout.' in p.name
                or '.mdcrd.' in p.name or '_gb_surf.dat.' in p.name or p.name=='sample.mdcrd')}
        save(temp/'accepted.json',dict(token=token,command=command,warnings=notes,files=files))
        temp.rename(out)
    stamp=read(out/'accepted.json')
    require(token==stamp['token'] and all(digest(out/k)==h for k,h in stamp['files'].items()),
            'Stale or changed energy block '+label)
    check_mdcrd(out/'sample.mdcrd',data,idx)
    mpi.split_coords(out,len(idx),ranks,data,idx)
    from surface_live_energy import audit
    audit(out,model,len(idx),ranks)
    return parse(out,model,times,sites)


def run_batches(a):
    pairs=dict(prepare(a))
    if a.action=='prepare':
        return
    for pilot in (True,False):
        if a.action=='pilot' and not pilot:
            break
        for n,(sites,screen) in pairs.items():
            data=np.load(a.out/n/'samples/samples_A.npy',mmap_mode='r',allow_pickle=False)
            for k in MODELS:
                if pilot:
                    segment(a,n,k,'pilot',TEST,sites,data,run=a.action in ('pilot','run'))
                    continue
                energy,decomp=[],[]
                evidence={}
                for label,ix in mpi.blocks(len(TIMES)):
                    offset=ix[0]
                    e,d=segment(a,n,k,label,ix,sites,data,run=a.action=='run')
                    require(len(e)==len(ix) and len(d)==len(ix)*480,'Incomplete parsed batch')
                    for seq in (e,d):
                        for row in seq:
                            row['frame']+=offset
                    energy.extend(e)
                    decomp.extend(d)
                    evidence[label]=sha(a.out/n/'runs'/k/label/'accepted.json')
                require([r['time_ps'] for r in energy]==TIMES,'Incomplete production energy clock')
                trial,_=segment(a,n,k,'pilot',TEST,sites,data,run=False)
                # cpptraj fits to each invocation's first frame. A different
                # reference can change F8.3 rounding and the PB grid orientation.
                # Never average the pilot or replace a frame. Require the original
                # tolerance on the exact effective input to Sander.
                from copy import copy
                replay=copy(a)
                replay.ranks=min(2,a.ranks)
                folder=a.out/n/'runs'/k
                comparisons=mpi.deltas(trial,energy,TEST,report.TERMS)
                for diff in comparisons:
                    if not mpi.needs_replay(diff,report.TERMS):
                        continue
                    j=diff['index']
                    label,ids=mpi.replay(j,len(TIMES))
                    print(n,k,'checking matched reference',label,flush=True)
                    control,_=segment(replay,n,k,label,ids,sites,data,run=a.action=='run')
                    mpi.confirm(folder,j,energy,control)
                    diff['matched_reference']=sha(folder/label/'accepted.json')
                proof=folder/'pilot-comparison.json'
                if not proof.exists() and a.action=='run':
                    save(proof,comparisons)
                if proof.exists():
                    require(read(proof)==comparisons,'Different pilot/production comparison')
                dest=a.out/'tables'/n/k
                if not dest.exists():
                    dest.parent.mkdir(exist_ok=True,parents=True)
                    with tempfile.TemporaryDirectory(dir=str(dest.parent)) as tmp:
                        d=Path(tmp)/'payload'
                        d.mkdir()
                        table(d/'energy.csv',energy)
                        table(d/'decomp.csv',decomp)
                        save(d/'segments.json',evidence)
                        save(d/'manifest.json',dict(synthetic=False,model=k,member=n,unit='kcal/mol',
                           converged=True,detached=screen['detached'],separation=screen,window=window(),
                           files={p.name:sha(p) for p in d.iterdir()}))
                        d.rename(dest)
                import csv
                for filename,items in [('energy.csv',energy),('decomp.csv',decomp)]:
                    with (dest/filename).open(encoding='utf-8-sig',newline='') as f:
                        parsed=csv.DictReader(f,strict=True)
                        require(all(next(parsed,None)=={key:str(value) for key,value in row.items()}
                                    for row in items) and next(parsed,None) is None,
                                'Saved energy table differs from parsed output '+filename)
                require(read(dest/'segments.json')==evidence,'Mismatched parsed segments')
                manifest=read(dest/'manifest.json')
                require(manifest.get('window')==window() or
                        ('window' not in manifest and tuple(TIMES)==LEGACY_TIMES),
                        'Different sampling window in energy table')
                require(manifest.get('separation',screen)==screen and manifest['detached']==screen['detached'],
                        'Different separation review in energy table')
                del decomp
    if a.action in ('run','verify'):
        if (a.out/'report').exists():
            report.verify(a.out/'report',a.out/'tables')
        else:
            report.analyze(a.out/'tables',a.out/'report')


if __name__=='__main__':
    from window_live_energy import add_window_args,resolve_window
    cli=argparse.ArgumentParser(description=__doc__)
    add_window_args(cli)
    cli.add_argument('action',choices=('prepare','pilot','run','verify'))
    cli.add_argument('--out',type=Path,help='Defaults to live-energy-START-ENDns. Always specify --out to reuse a custom directory.')
    cli.add_argument('--raw',type=Path,default=Path('live-raw'))
    cli.add_argument('--md',type=Path,default=Path('live-md'))
    cli.add_argument('--analysis',type=Path,default=Path('live-analysis'))
    cli.add_argument('--parmed-dir',type=Path)
    cli.add_argument('--execute',action='store_true')
    cli.add_argument('--reviewed-separation',action='store_true')
    cli.add_argument('--exe',type=Path,help='amber_MMPBSA from gmx_MMPBSA 1.7.1')
    cli.add_argument('--ranks',type=int,default=4)
    cli.add_argument('--amberhome',type=Path,default=os.environ.get('AMBERHOME'))
    a=cli.parse_args()
    require(a.execute==(a.action in ('pilot','run')),'Only pilot/run require --execute')
    configure(resolve_window(a))
    if a.out is None:
        from window_live_energy import energy_folder
        a.out=Path(energy_folder(TIMES))
    if a.action!='prepare':
        require(1<=a.ranks<=len(TEST),'Use between 1 and 10 MPI ranks for the 10-frame pilot')
        a.exe=Path(a.exe or shutil.which('amber_MMPBSA') or 'amber_MMPBSA').absolute()
        require(a.amberhome and a.exe.is_file() and a.exe.name=='amber_MMPBSA','Specify --exe and --amberhome')
        a.amberhome=a.amberhome.absolute()
        os.environ.update(AMBERHOME=str(a.amberhome),OPAL_PREFIX=str(a.amberhome))
        for var,path in [('PATH',a.amberhome/'bin'),('LD_LIBRARY_PATH',a.amberhome/'lib')]:
            os.environ[var]=os.pathsep.join([str(path),os.environ.get(var,'')])
    a.out.mkdir(exist_ok=True,parents=True)
    with exclusive(a.out):
        run_batches(a)
