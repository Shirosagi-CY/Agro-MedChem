"""Read closed-shell orbital records. Generate and check native-order scalar fields."""
import re
import time
from pathlib import Path
import numpy as np
from mw import save, sha, table, require
from gaussian_read import read_fchk
from p15.electronic import EV, validate, functions, frozen_grids, grid

TAGS={'f+':'f_plus','f-':'f_minus','f0':'f_zero','DD':'DD'}


def rename_export(src,dest):
    # On Windows, the indexing service may briefly hold an exported volume.
    for attempt in range(8):
        try:
            src.rename(dest)
            return
        except OSError as error:
            if getattr(error,'winerror',None) not in (5,32) or attempt==7:
                raise
            time.sleep(.05*2**attempt)


def label(i,h):
    if i<=h:
        return 'HOMO' if i==h else 'HOMO-'+str(h-i)
    return 'LUMO' if i==h+1 else 'LUMO+'+str(i-h-1)


def spectrum(file,args):
    h,eps=read_fchk(file,frontier=True)
    window=args.window
    chosen=sorted(set(range(h-window,h+2+window)) | set(args.orbitals))
    require(min(chosen)>=1 and max(chosen)<=len(eps),'Orbital number outside the FCHK range')
    rows=[dict(index=i,label=label(i,h),occupation=2 if i<=h else 0,
               hartree=float(eps[i-1]),eV=float(eps[i-1]*EV)) for i in chosen]
    gap=float(eps[h]-eps[h-1])
    require(gap>=0,'Negative orbital gap, review occupations')
    spacings={label(i,h)+' / '+label(i+1,h):float((eps[i]-eps[i-1])*EV)
              for i in [h-1,h+1] if 0<i<len(eps)}
    return dict(HOMO=h,LUMO=h+1,HOMO_eV=float(eps[h-1]*EV),LUMO_eV=float(eps[h]*EV),
                gap_hartree=gap,gap_eV=gap*EV,adjacent_eV=spacings,threshold_eV=args.near,
                close_neighbors=[k for k,v in spacings.items() if v<args.near],levels=rows)


def orbital_weights(log,h,delta):
    value=re.search(r'Delta parameter:\s*(\S+)\s*a\.u\.',log)
    require(value and abs(float(value[1])-delta)<5.1e-7,'OW width differs from input')
    side=None
    rows=[]
    for line in log.splitlines():
        title=re.search(r'Highest weights in orbital-weighted (f[+-])',line)
        if title:
            side=title[1]
        entry=re.search(r'Orbital\s+(\d+).*?Weight:\s*([\d.]+)\s*%\s*E_diff:\s*(\S+)',line)
        if entry:
            i=int(entry[1])
            require(side==('f+' if i>h else 'f-') and 0<=float(entry[2])<=100,'Incorrect OW orbital side')
            rows.append(dict(field=side,index=i,label=label(i,h),printed_percent=float(entry[2]),
                             E_diff_eV=float(entry[3])))
    ids=[r['index'] for r in rows]
    require({h,h+1}<=set(ids) and len(set(ids))==len(ids),'Missing or duplicated OW weights')
    return rows


def read_array(path):
    head,vals=grid(path)
    axes=np.array([line.split() for line in head[3:6]],float)
    dims=axes[:,0].astype(int)
    return vals.reshape(tuple(dims)),np.array(head[2].split()[1:4],float),axes[:,1:4]


def record(file,base,key,kind,stats,arr=None,axes=None):
    if arr is None:
        arr,_,axes=read_array(file)
    dv=abs(float(np.linalg.det(axes)))
    edge=max(float(np.max(abs(np.take(arr,[0,-1],axis=i)))) for i in range(3))
    val=float(np.sum(arr**2 if kind=='orbital' else arr)*dv)
    expected=0. if kind=='dual_descriptor' else 1.
    error=abs(val-expected)
    if error>.03:
        stats['warnings'].append(f'{key}: finite-grid integral {val:.6f}, inspect extent and resolution')
    require(np.isfinite(val) and error<.20,f'{key}: abnormal grid integral {val:.6f}, increase extent or quality')
    return dict(key=key,kind=kind,file=file.relative_to(base).as_posix(),sha256=sha(file),
                minimum=float(arr.min()),maximum=float(arr.max()),edge_abs_max=edge,
                integral=val,integrand='psi_squared' if kind=='orbital' else 'field',integral_error=error)


def fields(base,src,mol,engine,args,meta):
    """Generate a single MO set shared by frontier plots and the frozen approximation."""
    file,xyz,mapping=src
    orbitals=base/'frontier'
    spec=meta['spectrum']
    h=spec['HOMO']
    menu_grid=f"-10\n{args.extent:.6f}\n"+str({'low':1,'medium':2,'high':3}[args.grid])
    items=[]
    shared=None
    def check(directory,names):
        nonlocal shared
        header=validate(directory,names,mol,xyz,mapping)
        require(shared is None or header==shared,'MO and OW grids differ in axes or origin')
        shared=header
        meta['grid']=header
    if args.frontier or 'frozen' in args.fukui:
        ids=[row['index'] for row in spec['levels']] if args.frontier else [h,h+1]
        menu='200\n3\n'+','.join(map(str,ids))+'\n'+menu_grid+'\n1\n0\nq\n'
        names=['orb%06d.cub'%i for i in ids]
        log=engine.run(file,orbitals,menu,names)
        for i,name in zip(ids,names):
            require(re.search(r'Orbital\s+'+str(i)+r'\s+has been exported to '+re.escape(name),log),
                    'Multiwfn did not confirm MO '+str(i))
            rename_export(orbitals/name,orbitals/(label(i,h)+'.cub'))
        check(orbitals,[label(i,h) for i in ids])
        for i in ids:
            tag=label(i,h)
            rec=record(orbitals/(tag+'.cub'),base,tag,'orbital',meta)
            rec.update(mo_index=i,visible=args.frontier)
            items.append(rec)
    if args.frontier or args.levels_only:
        orbitals.mkdir(exist_ok=True)
        table(orbitals/'levels.csv',spec['levels'])
        save(orbitals/'gap.json',spec)
    for method in args.fukui:
        folder=base/'fukui'/method
        folder.parent.mkdir(exist_ok=True)
        pre='OW_' if method=='ow' else ''
        tags=[pre+t for t in TAGS]
        if method=='ow':
            menu=f'22\n4\n{args.delta:.10f}\n5\n7\n{menu_grid}\n5\n6\n7\n8\n0\n0\nq\n'
            log=engine.run(file,folder,menu,[k+'.cub' for k in tags])
            weights=orbital_weights(log,h,args.delta)
            table(folder/'weights.csv',weights)
            meta['ow_delta_hartree']=args.delta
        else:
            frozen_grids(orbitals,folder)
        check(folder,tags)
        plus,minus=[grid(folder/(t+'.cub'))[1] for t in tags[:2]]
        require(min(plus.min(),minus.min())>=-1e-10,'Unexpected negative frozen/OW density')
        expected=functions(plus,minus)
        tolerance=max(1e-10,float(np.max(plus+minus))*3e-5)
        residuals={}
        for k in ('f0','DD'):
            diff=float(np.max(abs(grid(folder/(pre+k+'.cub'))[1]-expected[k])))
            require(diff<=tolerance,method+' inconsistent '+k)
            residuals[k]=diff
        meta[method+'_max_residuals']=residuals
        for k,slug in TAGS.items():
            path=folder/(pre+k+'.cub')
            target=folder/(slug+'.cub')
            if path!=target:
                rename_export(path,target)
            rec=record(target,base,method+'/'+slug,'dual_descriptor' if k=='DD' else 'fukui',meta)
            rec.update(method=method,visible=True)
            items.append(rec)
    if items:
        table(base/'grids.csv',[{k:r[k] for k in ('key','file','kind','visible','minimum','maximum',
              'edge_abs_max','integral','integrand','integral_error','sha256')} for r in items])
    meta['fields']=items
