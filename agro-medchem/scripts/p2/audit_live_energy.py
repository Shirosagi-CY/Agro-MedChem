"""Read-only verification of transferred 3ABV endpoint results. No solver executable needed."""
import argparse
import csv
import json
from pathlib import Path
import re
import numpy as np

import live_energy as run
from live_energy import require, digest, read, tr, solver, report
from parse_live_energy import parse
import mpi_live_energy as mpi
import surface_live_energy as surface


def coordinates(ctx,stream,folder):
    rows=run.csvrows(folder/'samples/times.csv')
    x=np.load(folder/'samples/samples_A.npy',mmap_mode='r',allow_pickle=False)
    require(len(rows)==len(run.TIMES) and x.shape==(len(run.TIMES),tr.N,3)
            and x.dtype==np.float32,'Bad sample array')
    worst=0.
    checked=0
    for i,ix,raw in run.selected_frames(ctx,stream):
        rec=rows[i]
        require(ix['row']==int(rec['source_row']) and ix['relative_ps']==run.TIMES[i]==float(rec['time_ps']) and
                ix['step']==int(rec['step']) and rec['pilot']==str(i in run.TEST),'Changed sample clock')
        ctx.tracker.validate(raw)
        ref=tr.pbc.transform(raw,tr.pbc.fit(raw,ctx.ref,ctx.groups['Backbone']))
        err=float(np.max(abs(ref-x[i])))
        require(err<=1.e-5,'Different aligned coordinates at '+str(ix['row']))
        for col,key in [('nearest_A','Protein_Heavy'),('pocket_A','Pocket_Heavy')]:
            value=run.cKDTree(ref[ctx.groups[key]]).query(ref[ctx.groups['LIG_Heavy']])[0].min()
            require(abs(value-float(rec[col]))<1.e-7,'Different sample distance')
        worst=max(worst,err)
        checked+=1
    require(checked==len(rows)==len(run.TIMES),'Wrong sample count')
    return x,worst


def segment(folder,model,indices,sites,data,tools):
    root=folder.parents[2]
    record=read(folder/'accepted.json')
    token=record['token']
    ranks=token['ranks']
    require(token.get('window')==run.window() or
            ('window' not in token and tuple(run.TIMES)==run.LEGACY_TIMES),'Changed block sampling window')
    require(type(ranks) is int and 1<=ranks<=min(10,len(indices)) and token==read(folder/'request.json') and
            token['model']==model and token['indices']==indices and
            token['prepared_sha']==digest(root/'prepared.json') and
            token['input']==solver.namelist(model,len(indices)) and
            token['wrapper']==digest(Path(solver.__file__)),'Wrong solver request '+str(folder))
    for k in ('sander','engine','wrapper'):
        require(re.fullmatch('[0-9a-f]{64}',token[k]) and tools.setdefault(k,token[k])==token[k],
                'Inconsistent solver identity '+k)
    files=record['files']
    needed={'backend-names.json','request.json','model.in','summary.dat','decomposition.dat',
            'raw-residues.csv','raw-terms.csv','engine.log','sample.mdcrd'}
    needed.update(k+'.prmtop' for k in ('COM','REC','LIG'))
    needed.update('_GMXMMPBSA_'+model.lower()+'_decomp_'+k+'.mdin' for k in ('com','rec','lig'))
    mdouts={'_GMXMMPBSA_'+k+'_'+model.lower()+'.mdout.'+str(i)
            for k in ('complex','receptor','ligand') for i in range(ranks)}
    require(mdouts=={p.name for p in folder.glob('_GMXMMPBSA_*_*.mdout.*')},
            'Wrong number of Sander files '+str(folder))
    require(needed|mdouts<=set(files),'Missing evidence '+str((needed|mdouts)-set(files)))
    for rel,token in files.items():
        path=folder/rel
        require(path.resolve().parent==folder.resolve() and not path.is_symlink()
                and digest(path)==token,'Changed archive file '+str(path))
    aliases=read(folder/'backend-names.json')
    for label,top in run.topfiles(root/'amber',model).items():
        require(run.backend_names(top,folder/top.name,label)==aliases[label],'Changed Amber names')
    require(aliases['COM']==aliases['REC'],'Backend COM/REC mismatch')
    run.check_mdcrd(folder/'sample.mdcrd',data,indices)
    coords=mpi.split_coords(folder,len(indices),ranks,data,indices)
    actual=parse(folder,model,[run.TIMES[i] for i in indices],sites)
    surf=surface.audit(folder,model,len(indices),ranks)
    return actual,dict(accepted=digest(folder/'accepted.json'),ranks=ranks,count=len(indices),surface=surf,mpi=coords)


def match(rows,reader,offset):
    for expected in rows:
        actual=next(reader,None)
        require(actual is not None and actual.keys()==expected.keys(),'Missing row or wrong columns')
        for key,v in expected.items():
            if key=='frame':
                v+=offset
            item=actual[key]
            same=(item==v if isinstance(v,str) else abs(float(item)-v)<1.e-9)
            require(same,'Different normalized energy '+str((offset,key,v,item)))


def batch(base,name,model,x,sites,tools,limited):
    folder=base/name/'runs'/model
    (trial,_),test=segment(folder/'pilot',model,run.TEST,sites,x,tools)
    result={'pilot':test}
    if limited:
        return result
    dest=base/'tables'/name/model
    expected=read(dest/'segments.json')
    chunks=dict(mpi.blocks(len(run.TIMES)))
    require(set(expected)==set(chunks),'Incomplete batch')
    manifest=read(dest/'manifest.json')
    require(manifest.get('window')==run.window() or
            ('window' not in manifest and tuple(run.TIMES)==run.LEGACY_TIMES),'Changed batch sampling window')
    require(manifest['files']['segments.json']==digest(dest/'segments.json'),
            'Changed segment list')
    energies=[]
    with (dest/'energy.csv').open(encoding='utf-8-sig',newline='') as e, \
         (dest/'decomp.csv').open(encoding='utf-8-sig',newline='') as d:
        readers=[csv.DictReader(f,strict=True) for f in (e,d)]
        for label,idx in chunks.items():
            data,proof=segment(folder/label,model,idx,sites,x,tools)
            require(proof['accepted']==expected[label] and proof['ranks']==min(test['ranks'],len(idx)),
                    'Wrong segment or rank count '+label)
            energies.extend(data[0])
            for rows,reader in zip(data,readers):
                match(rows,reader,idx[0])
            result[label]=proof
            print(name,model,label,'OK',flush=True)
        require(all(next(reader,None) is None for reader in readers),'Trailing normalized rows')
    for diff in mpi.deltas(trial,energies,run.TEST,report.TERMS):
        if mpi.needs_replay(diff,report.TERMS):
            i=diff['index']
            label,idx=mpi.replay(i,len(run.TIMES))
            (ctrl,_),proof=segment(folder/label,model,idx,sites,x,tools)
            require(proof['ranks']==min(2,test['ranks']),'Wrong rank count for '+label)
            mpi.confirm(folder,i,energies,ctrl)
            result[label]=proof
    return result


def main():
    from window_live_energy import add_window_args,resolve_window
    cli=argparse.ArgumentParser(description=__doc__)
    add_window_args(cli)
    cli.add_argument('--root',type=Path,default=Path('.'),help='Parent of live-md, live-raw, live-analysis, live-energy')
    cli.add_argument('--energy',type=Path,help='Override the energy archive directory')
    cli.add_argument('--analysis',type=Path,help='Override the trajectory analysis directory')
    cli.add_argument('--parmed-dir',type=Path)
    cli.add_argument('--pilots-only',action='store_true')
    cli.add_argument('--out',type=Path,required=True)
    a=cli.parse_args()
    a.md,a.raw=a.root/'live-md',a.root/'live-raw'
    a.analysis=a.analysis or a.root/'live-analysis'
    dest=a.out
    if a.energy is None:
        from window_live_energy import energy_folder
        a.out=None
        a.energy=a.root/energy_folder(resolve_window(a))
        if not a.energy.exists() and not any((a.recommend,a.window_ns,a.window_file,a.duration_ns)):
            a.energy=a.root/'live-energy'
    a.out=a.energy
    require(not dest.exists(),'Use a new receipt path')
    a.action='verify'
    a.reviewed_separation=False
    run.configure(resolve_window(a))
    for n in run.MEMBERS:
        require((a.analysis/n/'cache/cache.json').is_file() and (a.out/n/'prepared.json').is_file(),
                'Missing read-only archive')
    pairs=dict(run.prepare(a))
    evidence=dict(schema='agro-endpoint-readback-1',scope='pilots' if a.pilots_only else 'production',
                  members={},tools={},window=run.window())
    for n,(sites,screen) in pairs.items():
        ctx,stream=tr.import_run(a.md,a.raw,a.analysis/n/'cache',n)
        x,worst=coordinates(ctx,stream,a.out/n)
        row=dict(samples=len(run.TIMES),max_sample_A=worst,separation=screen)
        print(n,'rechecked',len(run.TIMES),'samples, max coordinate error',worst,flush=True)
        for m in run.MODELS:
            row[m]=batch(a.out,n,m,x,sites,evidence['tools'],a.pilots_only)
        evidence['members'][n]=row
    if not a.pilots_only:
        manifest=report.verify(a.out/'report',a.out/'tables')
        require(manifest['synthetic'] is False and manifest['full_coverage'] and
                manifest['frames']==len(run.TIMES) and manifest['entropy_included'] is False,'Invalid physical report')
        evidence['report']=digest(a.out/'report/manifest.json')
    with dest.open('x',encoding='utf8',newline='\n') as f:
        json.dump(evidence,f,indent=2,allow_nan=False,sort_keys=True)
    print(evidence['scope'],'verified',dest)


if __name__=='__main__':
    main()
