"""Independent all-electron quadrature for an audited gas-phase N/N+1/N-1 calculation.

Equal-size Becke partition, J. Chem. Phys. 88, 2547 (1988), doi:10.1063/1.454033.
No fitting to electron counts. The sampled CUBEs and atomic charges are never changed.
"""
import argparse
import hashlib
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.spatial.distance import cdist
from finite import load_states, read, require, save, sha, table, Engine
from fd_grid import evaluate, BOHR

SHELLS=(0.,.08,.4,1.5,4.,10.,30.)
RULES=((12,16),(16,24))
STATES=('N','N+1','N-1')


def local_rule(nr, nt, offset=0.):
    """Radial Gauss-Legendre in six shells, GL in cos(theta), periodic azimuth."""
    x,w=np.polynomial.legendre.leggauss(nr)
    nodes=np.concatenate([(a+b+(b-a)*x)*.5 for a,b in zip(SHELLS,SHELLS[1:])])
    weights=np.concatenate([(b-a)*.5*w for a,b in zip(SHELLS,SHELLS[1:])])
    mu,v=np.polynomial.legendre.leggauss(nt)
    m=2*nt
    phi=(np.arange(m)+offset)*2*np.pi/m
    u=np.sqrt(1.-mu**2)
    unit=np.stack((np.outer(u,np.cos(phi)),np.outer(u,np.sin(phi)),np.outer(mu,np.ones(m))),axis=2)
    points=nodes[:,None,None]*unit.reshape(1,-1,3)
    quadrature=np.outer(weights*nodes**2,np.repeat(v,m)*(2*np.pi/m))
    return points.reshape(-1,3),quadrature.ravel()


def partition(points, xyz):
    """Return a row-stochastic matrix of weights, one column per nucleus."""
    centers=cdist(xyz,xyz)
    i,j=np.tril_indices(len(xyz),-1)
    require(np.all(centers[i,j]>.1),'Coincident atoms')
    d=cdist(xyz,points)
    raw=np.ones_like(d)
    # Process all pairs of a nucleus in one batch. Neither pair products nor
    # atomic partitions are measures of electron count or of fitted charge.
    for a in range(1,len(xyz)):
        t=(d[a]-d[:a])/centers[a,:a,None]
        np.clip(t,-1.,1.,out=t)
        for _ in range(3):
            t*=1.5-.5*t*t
        f=np.clip(.5-.5*t,0.,1.)
        raw[a]=np.prod(f,axis=0)
        raw[:a]*=1.-f
    den=raw.sum(axis=0)
    require(np.all(den>0.) and np.isfinite(den).all(),'Undefined partition')
    return (raw/den).T


def grid(xyz,nr,nt,offset):
    local,v=local_rule(nr,nt,offset)
    require(len(local)*len(xyz)<=6000000,'Atom quadrature exceeds six million points per pass')
    weights,points=[],[]
    for a,center in enumerate(xyz):
        p=local+center
        w=np.empty(len(p))
        for first in range(0,len(p),4096):
            sl=slice(first,first+4096)
            w[sl]=partition(p[sl],xyz)[:,a]
        # Exclude only samples with exactly zero numerical partition weight.
        mask=w>0.
        points.append(p[mask])
        weights.append(w[mask]*v[mask])
    return np.concatenate(points),np.concatenate(weights)


def checksum(a):
    return hashlib.sha256(np.ascontiguousarray(a,dtype='<f8').tobytes()).hexdigest()


def audit(root,out,threads,multiwfn):
    require(not out.exists(),'Use a new output directory')
    checks={}
    for key in ('fd-inputs','N+1','N-1','fd'):
        stamp=root/(key+'.done.json')
        entries=read(stamp)['files']
        require(entries and all(sha(root/key/f)==h for f,h in entries.items()),'Changed '+key)
        checks[key]=sha(stamp)
    args=SimpleNamespace(out=out/'states',prepared=root/'fd-inputs/gas',
             plus=[root/'N+1/N+1.log',root/'N+1/N+1.fchk'],minus=[root/'N-1/N-1.log',root/'N-1/N-1.fchk'])
    meta,files,doc=load_states(args)
    old=read(root/'fd/import.json')
    require(doc['prepared_sha256']==old['prepared_sha256'] and doc['phase']=='gas','Changed reference')
    for key in STATES:
        now=doc['states'][key]
        orig=old['states'][key]
        require(now['termination']=='normal' and
                all(now[k]==orig[k] for k in ('files','level','electrons','z','charge','multiplicity'))
                and now['frame']['native_rows']==orig['frame']['native_rows'],'Different states or atom order')
    mw=Engine(threads,multiwfn)
    analysis=read(root/'fd/analysis.json')
    settings=sha(mw.settings) if mw.settings.is_file() else None
    require(sha(mw.exe)==analysis['multiwfn_sha256'] and settings==analysis['settings_sha256'],
            'Changed Multiwfn program or settings')
    xyz=np.array(meta['xyz_A'])/BOHR
    rows=[]
    proofs=[]
    for step,(nr,nt) in enumerate(RULES):
        print('Generating quadrature',nr,nt,flush=True)
        points,w=grid(xyz,nr,nt,.5*step)
        info=dict(point_count=len(w),points_sha256=checksum(points),weights_sha256=checksum(w),
                  radial_per_shell=nr,polar=nt,azimuthal=2*nt,azimuth_offset=.5*step,states={})
        counts={}
        for key in STATES:
            print('Integrating',key,len(w),flush=True)
            source=doc['states'][key]
            dest=out/('rule-'+str(step+1))/key
            y,q,check=evaluate(mw,files[key],source,points,dest)
            cmd=read(dest/'command.json')
            require(cmd['sha256']==sha(files[key])==next(r['sha256'] for r in source['files']
                    if r['name']==source['wave']) and cmd['settings_sha256']==settings and
                    sha(mw.exe)==analysis['multiwfn_sha256'],'Changed density source')
            require(sha(dest/'phase.chg')==sha(root/'fd/multiwfn'/key/'phase.chg'),
                    'Changed Hirshfeld reference')
            n=float(w@y)
            counts[key]=n
            check.update(electrons=n,expected=source['electrons'],error=n-source['electrons'])
            info['states'][key]=check
        a,b=counts['N+1']-counts['N'],counts['N']-counts['N-1']
        rows.append(dict(rule=step+1,points=len(w),**counts,f_plus=a,f_minus=b,f_zero=.5*(a+b),DD=a-b))
        proofs.append(info)
        print(rows[-1],flush=True)
        del points,w,y
    max_change=max(abs(rows[1][k]-rows[0][k]) for k in STATES)
    max_error=max(abs(r['error']) for r in proofs[1]['states'].values())
    table(out/'integrals.csv',rows)
    status='PASS' if max_change<.02 and max_error<.005 else 'REVIEW'
    save(out/'audit.json',dict(algorithm='equal sizes, Becke 3 iterations',shells_bohr=SHELLS,
        states=checks,orders=proofs,integrals=rows,max_change=max_change,max_error=max_error,
        numerical_check=status,physical_warnings=doc['warnings'],altered_cubes=False))
    print('Electron count check',status,'max_change',max_change,'max_error',max_error)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=Path('live-dft'))
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--threads',type=int,default=4)
    p.add_argument('--multiwfn')
    audit(**vars(p.parse_args()))
