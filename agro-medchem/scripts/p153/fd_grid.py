"""Evaluate total densities on the SAME physical points, including rotated Gaussian orientations."""
import io
import re
import shutil
import numpy as np
from mw import Engine,require,read,save,table,sha,scratch
from fd_states import STATES,PT,BOHR
from condensed import rank
from fields import record
from scene import prepare_views
from gallery import publish


def grid_spec(xyz,spacing,pad):
    require(np.isfinite([spacing,pad]).all() and .03<=spacing<=.5 and 4<=pad<=50,
            'Use grid spacing 0.03..0.50 bohr and padding 4..50 bohr')
    a=np.array(xyz)/BOHR
    size=(np.ptp(a,axis=0)+2*pad)/spacing+1
    step=np.array([2,2,6])
    dims=(np.ceil(size/step)*step).astype(int)
    require(0<np.prod(dims)<=6000000,'Grid exceeds 6 million points. Increase spacing or reduce padding.')
    origin=np.round((a.max(0)+a.min(0)-(dims-1)*spacing)/2,10)
    return dict(shape=dims.tolist(),origin_bohr=origin.tolist(),axes_bohr=(np.eye(3)*spacing).tolist(),
                order='x outer, y middle, z inner',points=int(np.prod(dims)),padding_bohr=pad)


def coordinates(grid):
    u=np.indices(grid['shape']).reshape(3,-1).T
    return u@np.asarray(grid['axes_bohr'])+grid['origin_bohr']


def read_points(file,expected):
    """Reject shuffled, missing or off-grid rows. Multiwfn prints xyz to 7 decimals."""
    with file.open() as stream:
        n=int(stream.readline())
        values=np.fromstring(stream.read(),sep=' ')
    require(n==len(expected) and values.size==4*n and np.isfinite(values).all(),'Invalid density point count')
    a=values.reshape(n,4)
    err=float(np.max(abs(a[:,:3]-expected)))
    require(err<5.2e-8,'Multiwfn returned a shifted, rotated or shuffled grid')
    require(a[:,3].min()>=-1.e-10 and a[:,3].max()>0,'Not a total electron density')
    return a[:,3].copy(),err


def charges(file,rec,log):
    require('Hirshfeld charge of atom' in log,'Missing Hirshfeld data')
    counts=re.search(r'Total/Alpha/Beta electrons:\s+(\S+)\s+(\S+)\s+(\S+)',log)
    require(counts and tuple(map(float,counts.groups()))==(rec['electrons'],rec['alpha'],rec['beta']),
            'Multiwfn read different total or spin electron counts')
    rows=[r.split() for r in file.read_text().splitlines() if r.strip()]
    require(len(rows)==len(rec['z']) and all(len(r)==5 for r in rows)
            and [PT.GetAtomicNumber(r[0].capitalize()) for r in rows]==rec['z']
            and np.allclose([list(map(float,r[1:4])) for r in rows],rec['xyz'],atol=3.e-6,rtol=0),
            'Multiwfn CHG atom or coordinate mismatch')
    q=np.array([r[4] for r in rows],float)
    before=re.findall(r'Summing up all charges:\s+(\S+)',log)
    require(before and abs(float(before[-1])-rec['charge'])<.003 and
            abs(sum(q)-rec['charge'])<1.e-5,'Hirshfeld charge balance failed')
    return q[np.asarray(rec['frame']['native_rows'])-1],float(before[-1])


def evaluate(engine,file,rec,points,dest):
    frame=rec['frame']
    native=points@frame['rotation']+np.array(frame['shift_A'])/BOHR
    # Save only reproducible parameters, hashes and validated densities. The exchanged
    # text files contain up to several hundred MB of redundant coordinates per state.
    with scratch('fd_points_') as wd:
        tmp=wd/'run'
        text=io.StringIO()
        text.write(str(len(native))+'\n')
        np.savetxt(text,native,fmt='%.11f')
        menu='7\n1\n1\ny\n0\n5\n1\n100\npoints.txt\nrho.txt\nq\n'
        log=engine.run(file,tmp,menu,['phase.chg','rho.txt'],inputs={'points.txt':text.getvalue()})
        text.close()
        dest.mkdir(parents=True)
        for name in ('multiwfn.log','menu.txt','command.json','phase.chg'):
            shutil.copyfile(tmp/name,dest/name)
        require('1 Electron density (rho)' in log and 'All units are in a.u.' in log,
                'Unrecognized Multiwfn arbitrary point menu')
        rho,err=read_points(tmp/'rho.txt',native)
        q,raw=charges(tmp/'phase.chg',rec,log)
        proof=dict(points_sha256=sha(tmp/'points.txt'),returned_sha256=sha(tmp/'rho.txt'),
                   max_component_error_bohr=err,points=len(native),raw_charge_sum=raw,charge_sum=float(sum(q)))
    return rho,q,proof


def cube_header(ref,g):
    def triplet(x):
        return ''.join(f' {v:17.10f}' for v in x)+'\n'
    h=f"{len(ref['z']):5d}"+triplet(g['origin_bohr'])
    for n,axis in zip(g['shape'],g['axes_bohr']):
        h+=f'{n:5d}'+triplet(axis)
    for z,xyz in zip(ref['z'],ref['xyz']):
        h+=f'{z:5d} {z:10.6f}'+triplet(np.asarray(xyz)/BOHR)
    return h


def write_cube(path,header,values):
    with path.open('x',encoding='ascii',newline='\n') as out:
        out.write('FD '+path.stem+' / total electronic density convention, atomic units\n')
        out.write('N native center IDs. X outer, Y middle, Z inner\n'+header)
        np.savetxt(out,values.reshape(-1,6),fmt='%.12E')


def checked_cube(path,header,g):
    with path.open() as f:
        f.readline()
        f.readline()
        actual=''.join(f.readline() for _ in range(4+int(header.split()[0])))
        require(actual==header,'Mismatch of Cube center IDs, geometry, origin, steps or dimensions')
        a=np.fromstring(f.read(),sep=' ')
    require(a.size==g['points'] and np.isfinite(a).all(),'Corrupt Cube scalar array')
    return a


def difference(n,plus,minus):
    a=plus-n
    b=n-minus
    return dict(f_plus=a,f_minus=b,f_zero=(a+b)/2,DD=a-b)


def atomic(out,meta,states,q):
    # Hirshfeld net charges are nuclear charge minus electronic populations.
    vals=difference(-q['N'],-q['N+1'],-q['N-1'])
    sums={k:float(v.sum()) for k,v in vals.items()}
    require(all(abs(v-(0 if k=='DD' else 1))<5.e-5 for k,v in sums.items()),'Condensed FD sum failed')
    rows=[]
    for i,z in enumerate(meta['z']):
        el=PT.GetElementSymbol(z)
        row=dict(reference_row=i+1,atom=el+str(i+1),element=el,parent=meta['parent'][i],
                 wave_row=states['N']['frame']['native_rows'][i])
        for key in STATES:
            row[key+'_row']=states[key]['frame']['native_rows'][i]
            row['q_'+key]=float(q[key][i])
        row.update({k:float(v[i]) for k,v in vals.items()})
        rows.append(row)
    table(out/'fd-atoms.csv',rows)
    table(out/'fd-ranking.csv',rank(rows))
    return sums


def analyze(args,meta,files,audit):
    p=meta['phase']
    out=args.out
    folder=out/p/'fd'
    folder.mkdir(parents=True)
    engine=Engine(args.threads,args.multiwfn,args.settings)
    settings=sha(engine.settings) if engine.settings.is_file() else None
    exe=sha(engine.exe)
    states=audit['states']
    ref=states['N']
    dx=args.spacing if args.spacing is not None else dict(low=.32,medium=.24,high=.16)[args.grid]
    require(round(dx,10)==dx,'Use at most ten decimals for grid spacing')
    grid=grid_spec(meta['xyz_A'],dx,args.extent)
    points=coordinates(grid)
    header=cube_header(ref,grid)
    dv=abs(np.linalg.det(grid['axes_bohr']))
    stats=dict(reference_to_native=meta['reference_to_N'],xyz_A=meta['xyz_A'],atomic_numbers=meta['z'],
               method=meta['level']['method'],basis=meta['level']['basis'],warnings=list(audit['warnings']),
               fields=[],grid=grid,density_checks={},density_files={})
    rho={}
    q={}
    for key,rec in states.items():
        print('Multiwfn',key,grid['shape'],grid['points'],'points',flush=True)
        digest=next(r['sha256'] for r in rec['files'] if r['name']==rec['wave'])
        require(sha(files[key])==digest,'Changed wavefunction')
        dest=out/'multiwfn'/key
        vals,q[key],proof=evaluate(engine,files[key],rec,points,dest)
        cmd=read(dest/'command.json')
        require(sha(files[key])==cmd['sha256']==digest and sha(engine.exe)==exe and
                cmd['settings_sha256']==settings,'State, Multiwfn or settings changed while sampling')
        path=folder/('rho_'+key+'.cub')
        write_cube(path,header,vals)
        rho[key]=checked_cube(path,header,grid)
        require(np.allclose(rho[key],vals,rtol=1.e-12,atol=1.e-15),'Density export mismatch')
        count=float(rho[key].sum()*dv)
        proof.update(integrated_electrons=count,electron_error=count-rec['electrons'])
        require(abs(proof['electron_error'])<max(.75,.05*rec['electrons']),
                'Density integral too inaccurate. Decrease --spacing')
        if abs(proof['electron_error'])>max(.1,.01*rec['electrons']):
            stats['warnings'].append(key+' 电子密度积分偏差较大，建议加密网格。')
        stats['density_checks'][key]=proof
        stats['density_files'][path.relative_to(out).as_posix()]=sha(path)
    del points
    stats['atom_sums']=atomic(out,meta,states,q)
    values=difference(rho['N'],rho['N+1'],rho['N-1'])
    for name,a in values.items():
        path=folder/(name+'.cub')
        write_cube(path,header,a)
        values[name]=checked_cube(path,header,grid)
        kind='dual_descriptor' if name=='DD' else 'fukui'
        rec=record(path,out/p,'fd/'+name,kind,stats,values[name].reshape(grid['shape']),grid['axes_bohr'])
        rec.update(signed=True,visible=True)
        require(rec['integral_error']<.08,'FD integral failed. Increase padding or reduce spacing.')
        stats['fields'].append(rec)
    err=dict(f_plus=np.max(abs(values['f_plus']-(rho['N+1']-rho['N']))),
             f_minus=np.max(abs(values['f_minus']-(rho['N']-rho['N-1']))),
             f_zero=np.max(abs(values['f_zero']-(rho['N+1']-rho['N-1'])/2)),
             DD=np.max(abs(values['DD']-(rho['N+1']+rho['N-1']-2*rho['N']))))
    require(max(err.values())<1.e-9,'FD pointwise identities failed')
    stats['max_identity_errors']={k:float(v) for k,v in err.items()}
    save(out/'grid.json',stats)
    data=dict(schema='agro-electronic-1',molecule=meta['molecule'],phases={p:stats},
              frontier=False,levels_only=False,methods=['fd'],multiwfn_sha256=exe,settings_sha256=settings)
    data['auxiliary']={f.relative_to(out).as_posix():sha(f) for f in out.rglob('*')
                       if f.is_file() and f.suffix!='.cub'}
    data['auxiliary'].update(stats['density_files'])
    save(out/'analysis.json',data)
    save(out/'analysis.sha256',sha(out/'analysis.json')+'\n')
    view=prepare_views(args,data)
    publish(out,data,view)
    print('VMD',view['status'],'integrals',[(r['key'],round(r['integral'],7)) for r in stats['fields']])
    for w in stats['warnings'][len(audit['warnings']):]+view['warnings']:
        print('REVIEW',w)
