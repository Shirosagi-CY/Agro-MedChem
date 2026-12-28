"""P1.5.3.4. Prepare vertical ions, audit external states, or evaluate finite differences. Never submits jobs."""
import argparse
import csv
import shutil
import sys
from pathlib import Path
import numpy as np
from electronic import inspect,save,read,sha,table,require,Engine,from_coordinates
from gaussian_io import resources
from fd_states import STATES,PT,frame,state,TOL


def cli():
    parser=argparse.ArgumentParser(description=__doc__)
    subs=parser.add_subparsers(dest='action',required=True)
    c=subs.add_parser('prepare',help='Write fixed-coordinate N+1 and N-1 inputs')
    c.add_argument('--out',type=Path,required=True)
    c.add_argument('--phase',nargs='+',choices=['gas','water'],default=['gas'])
    source=c.add_mutually_exclusive_group(required=True)
    source.add_argument('--wave',type=Path)
    source.add_argument('--results',type=Path)
    c.add_argument('--job',type=Path)
    c.add_argument('--log',type=Path)
    c.add_argument('--gjf',type=Path,help='Original input for standalone legacy N.wfn')
    c.add_argument('--mem',type=int)
    c.add_argument('--cores',type=int)
    c.set_defaults(near=.10,window=0,orbitals=[])
    for action in ('import','analyze'):
        c=subs.add_parser(action)
        c.add_argument('--out',type=Path,required=True)
        c.add_argument('--prepared',type=Path,required=True,help='One prepared gas or water folder')
        for k in ('plus','minus'):
            c.add_argument('--'+k,nargs='+',type=Path,required=True,help='Wavefunction and optional log for N'+('+' if k=='plus' else '-')+'1')
        if action=='analyze':
            c.add_argument('--threads',type=int,default=4)
            c.add_argument('--multiwfn')
            c.add_argument('--settings',type=Path)
            c.add_argument('--grid',choices=['low','medium','high'],default='medium')
            c.add_argument('--extent',type=float,default=8.,help='Grid padding in bohr')
            c.add_argument('--spacing',type=float,help='Override spacing in bohr')
            c.add_argument('--no-render',action='store_true')
            c.add_argument('--vmd')
            c.add_argument('--size',type=int)
            c.add_argument('--style',type=Path)
            c.add_argument('--zoom',type=float)
            c.add_argument('--rotate',type=float,nargs=3)
            c.add_argument('--auto-iso',action='store_true')
            c.set_defaults(mo_iso=None,mo_colors=None)
            for name in ('f','dd'):
                c.add_argument('--'+name+'-iso',type=float)
                c.add_argument('--'+name+'-colors',nargs=2)
    return parser


def manifest(folder,name,obj):
    save(folder/(name+'.json'),obj)
    save(folder/(name+'.sha256'),sha(folder/(name+'.json'))+'\n')


def write_ions(folder,meta,ram):
    level=meta['level']
    phase=level['phase']
    legacy=any(f['name'].lower().endswith('.wfn') for f in meta['source'])
    route=' '.join(['#p','u'+level['method']+'/'+level['basis']]+level['settings']+['sp','nosymm'])
    if legacy:
        route+=' out=wfn'
    positions=''.join(f'{PT.GetElementSymbol(z):<3} {x:18.12f} {y:18.12f} {v:18.12f}\n'
                      for z,(x,y,v) in zip(meta['z'],meta['xyz_A']))
    tasks={}
    for key,label in (('N+1','Nplus1'),('N-1','Nminus1')):
        q=meta['charge']-STATES[key]
        file=folder/(key+'.gjf')
        tail=f'{phase}_{label}.wfn\n\n' if legacy else ''
        save(file,f"%mem={ram['mem_gb']}GB\n%nprocshared={ram['nprocshared']}\n%chk={phase}_{label}.chk\n"
                  f'{route}\n\nVertical {key} {phase} at fixed N coordinates\n\n{q} 2\n'+positions+'\n'+tail)
        tasks[key]=dict(file=file.name,sha256=sha(file),charge=q,multiplicity=2,
                        electrons=meta['electrons']+STATES[key],route=route)
    return tasks


def parents(z,xyz):
    mol=from_coordinates(z,np.array(xyz))
    result=[]
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum()==1:
            require(atom.GetDegree()==1,'Cannot establish unique hydrogen parent')
            result.append(atom.GetNeighbors()[0].GetIdx()+1)
        else:
            result.append(None)
    return result


def prepare(args):
    ram=resources(args.mem,args.cores)
    print('Gaussian input defaults/overrides:',ram,flush=True)
    if args.job:
        require(not args.gjf,'A verified job needs a formatted checkpoint')
        desc,_,_=inspect(args)
        files=read(args.out/'inspection.json')['files']
        paths={p:[Path(x['file']) for x in files[p]] for p in args.phase}
        with (args.out/'atom-map.csv').open(encoding='utf-8-sig') as f:
            members=list(csv.DictReader(f))
        title=desc['molecule']
    else:
        require(args.wave and len(args.phase)==1,'Use --job with --results or supply one --wave and phase')
        title=args.wave.stem
        members=[]
        paths={args.phase[0]:[f for f in (args.wave,args.gjf,args.log) if f]}
        args.out.mkdir(parents=True)
    for p,inputs in paths.items():
        folder=args.out/p
        folder.mkdir()
        wave,rec=state(inputs,p,'N')
        if args.job:
            prior=desc['phases'][p]
            require(sha(wave)==prior['wave_sha256'],'N source changed')
            idx=prior['reference_to_native']
        else:
            idx=list(range(1,len(rec['z'])+1))
        n=len(idx)
        require(sorted(idx)==list(range(1,n+1)) and n>=2,'Check reference IDs')
        z=[rec['z'][i-1] for i in idx]
        xyz=[rec['xyz'][i-1] for i in idx]
        parent=parents(z,xyz)
        if members:
            for row in members:
                j=int(row['reference_row'])-1
                require(row['element']==PT.GetElementSymbol(z[j]) and str(parent[j] or '')==row['reference_parent'],
                        'Hydrogen parent or element disagrees with job')
            table(folder/'members.csv',members)
        raw=folder/'source'
        raw.mkdir()
        for original,info in zip(inputs,rec['files']):
            copy=raw/info['name']
            require(not copy.exists(),'Duplicate source filename')
            shutil.copyfile(original,copy)
            require(sha(copy)==info['sha256'],'Changed N input')
        meta=dict(schema='agro-fd-prepared-1',molecule=title,phase=p,level=rec['level'],
                  source=rec['files'],reference_to_N=idx,charge=rec['charge'],electrons=rec['electrons'],
                  z=z,xyz_A=xyz,parent=parent,resources=ram,
                  job_sha256=desc['job_sha256'] if args.job else None,
                  members_sha256=sha(folder/'members.csv') if members else None)
        meta['tasks']=write_ions(folder,meta,ram)
        table(folder/'atoms.csv',[dict(reference_row=i+1,element=PT.GetElementSymbol(z[i]),
              parent=parent[i],N_row=idx[i],Nplus1_gjf_row=i+1,Nminus1_gjf_row=i+1,
              x_A=xyz[i][0],y_A=xyz[i][1],z_A=xyz[i][2]) for i in range(n)])
        manifest(folder,'prepared',meta)
        print(title,p,n,'atoms, written N+1 and N-1 GJF. Awaiting external results.')


def load_states(args):
    base=args.prepared.resolve(strict=True)
    require(sha(base/'prepared.json')==(base/'prepared.sha256').read_text().strip(),'Changed preparation manifest')
    meta=read(base/'prepared.json')
    require(meta['schema']=='agro-fd-prepared-1','Unknown preparation')
    p=meta['phase']
    source=[]
    for item in meta['source']:
        f=base/'source'/item['name']
        require(f.resolve().parent==base/'source' and sha(f)==item['sha256'],'Changed N input')
        source.append(f)
    inputs={'N':source,'N+1':args.plus,'N-1':args.minus}
    files={}
    states={}
    warnings=[]
    for key,paths in inputs.items():
        file,rec=state(paths,p,key,meta['charge'])
        require(rec['level']==meta['level'] and rec['electrons']==meta['electrons']+STATES[key],
                'Inconsistent method, basis, solvent, dispersion or electron count for '+key)
        align=frame(meta['z'],meta['xyz_A'],rec['z'],rec['xyz'])
        if key=='N':
            require(align['native_rows']==meta['reference_to_N'],'Changed N atom mapping')
        rec['frame']=align
        ids=[rec['basis_ids'][i-1] for i in align['native_rows']]
        if key=='N':
            basis=ids
        else:
            require(rec['format']==states['N']['format'] and ids==basis,'Basis centers or primitives changed')
        if rec['termination']!='normal':
            warnings.append(key+' 缺少可核对的正常终止日志。')
        if key!='N' and rec['s2'] is None:
            warnings.append(key+' 缺少自旋污染检查数据。')
        files[key]=file
        states[key]=rec
    if states['N']['format']=='wfn':
        warnings.append('WFN 层级来自配套 GJF，需人工核对计算来源。')
    ea=states['N']['energy']-states['N+1']['energy']
    if ea<=0:
        warnings.append('垂直电子亲和能非正，请复核阴离子束缚性及弥散基组。')
    rows=[]
    for i,z in enumerate(meta['z']):
        r=dict(reference_row=i+1,element=PT.GetElementSymbol(z),parent=meta['parent'][i],
               x_A=meta['xyz_A'][i][0],y_A=meta['xyz_A'][i][1],z_A=meta['xyz_A'][i][2])
        for k,s in states.items():
            r[k+'_row']=s['frame']['native_rows'][i]
            r[k+'_error_A']=s['frame']['errors_A'][i]
        rows.append(r)
    audit=dict(schema='agro-fd-import-1',phase=p,molecule=meta['molecule'],states=states,
               prepared_sha256=sha(base/'prepared.json'),tolerance_A=TOL,vertical_EA_Eh=ea,
               warnings=warnings,status='REVIEW' if warnings else 'MATCHED')
    args.out.mkdir(parents=True)
    table(args.out/'atom-map.csv',rows)
    if meta['members_sha256']:
        require(sha(base/'members.csv')==meta['members_sha256'],'Changed member reference')
        shutil.copyfile(base/'members.csv',args.out/'members.csv')
    manifest(args.out,'import',audit)
    for k,s in states.items():
        print(k,s['electrons'],'electrons, max atom error (A)',s['frame']['max_error_A'])
    for warning in warnings:
        print('REVIEW',warning)
    return meta,files,audit


def main(args):
    if args.action=='prepare':
        return prepare(args)
    info=load_states(args)
    if args.action=='analyze':
        from fd_grid import analyze
        analyze(args,*info)


if __name__=='__main__':
    try:
        main(cli().parse_args())
    except Exception as exc:
        sys.exit('REVIEW: '+str(exc))
