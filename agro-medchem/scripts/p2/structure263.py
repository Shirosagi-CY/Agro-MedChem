"""Mode B structural monitoring from ordered coordinates. All lengths here are angstroms."""
import re
import numpy as np
import frame253 as fr
from mw import require
from poses import validate_xyz
from stereo_map import labels,placed,stereo


def masses(c):
    counts=[int(i) for i in re.findall(r'#molecules\s*=\s*(\d+)',c.parts[0])]
    require(len(counts)==len(c.parts)-1,'Molecular block count')
    mass=0.
    n=0
    for k,part in zip(counts,c.parts[1:]):
        m=np.array(re.findall(r'ptype=\s*\w+,\s*m=\s*([^,]+),',part),float)
        mass+=k*float(m.sum())
        n+=k*len(m)
    require(n==len(c.ref) and mass>0,'Incomplete system mass readback')
    return mass


def setup(c,shift,keys):
    ref=c.ref[:c.n]
    c.keys={}
    c.back=np.array([i for i,r in enumerate(c.sol) if r['chain'] in 'BCD' and r['atom'] in ('N','CA','C')])
    c.chains=[np.array([i for i in c.back if c.sol[i]['chain']==k]) for k in 'BCD']
    for k in keys:
        ids=[i for i,r in enumerate(c.sol) if r['chain']+':'+r['resid']==k and r['element']!='H']
        require(ids and re.fullmatch('[BCD]:[0-9]+',k),'Missing residue '+k)
        donor=[(j,h) for j in ids if c.sol[j]['element'] in ('N','O') for h in sorted(c.adj[j])
              if c.sol[h]['element']=='H']
        c.keys[k[0]+c.sol[ids[0]]['residue']+k[2:]]=(np.array(ids),donor)
    c.hrows=np.array([i for i,r in enumerate(c.sol) if r['element']=='H'])
    c.parents=np.array([int(c.sol[i]['parent_system'])-1 for i in c.hrows])
    require(all(c.adj[i]=={j} for i,j in zip(c.hrows,c.parents)),'Hydrogen connectivity')
    c.hlength=np.linalg.norm(ref[c.hrows]-ref[c.parents],axis=1)
    c.centers=np.array([i for i,neighbors in enumerate(c.adj) if len(neighbors)==4])
    c.quads=np.array([sorted(c.adj[i]) for i in c.centers])
    c.orientation=np.sign(volumes(c,ref))
    c.c9=int(np.flatnonzero(c.centers==c.ids[8])[0])
    c.sh=np.array([i for i in c.hrows if c.sol[i]['residue']=='CYS' and c.sol[i]['atom']=='HG'])
    c.sh2=np.array([int(c.sol[i]['parent_system'])-1 for i in c.sh])
    c.glupairs=np.array([v[:2] for k,v in c.monitor.items() if 'GLU247' in k])-1
    c.dock=c.p['xyz']+np.array(shift)*10
    c.resolved_cip=labels(c.p['mol'])
    c.mass_da=masses(c)
    c.plane={c.names[i].split(':')[-1]:(i,*sorted(c.adj[i])) for i in c.ids[6:8]}
    require(np.max(abs(c.dock-ref[c.ids]))<.01 and len(c.fit)>=3 and len(c.heavy)==26
        and len(c.hrows)==3812 and len(c.centers)==1545 and c.resolved_cip=={'13':c.name[0]},
        'Unexpected ligand, hydrogen or stereo baseline')
    c.targets=np.array([next(i for i,r in enumerate(c.sol) if
        r['chain']=='B' and r['resid']=='84' and r['atom']=='O'),c.ids[15]])
    ow=c.ref[c.n:c.n+c.nw*c.k:c.k]
    # Select a fixed local water probe set for the synthetic stream, not a hydration-shell estimate.
    d=ow[None]-ref[c.targets][:,None]
    d-=np.rint(d@np.linalg.inv(c.box))@c.box
    c.probes=ow[np.unique(np.argsort((d*d).sum(2),axis=1)[:,:48])]
    c.bend=np.sin((ref-ref[c.fit].mean(0))[:,[1,2,0]]/12.)
    c.bend[c.hrows]=c.bend[c.parents]
    c.bend[c.ids]=0.
    c.ordered=np.arange(1,c.n+1)
    c.hhb=np.array(c.hh,dtype=int)
    return c


def volumes(c,x):
    v=x[c.quads]
    return np.linalg.det(v[:,:3]-v[:,3:4])


def align(x,ref,fit):
    p,q=x[fit],ref[fit]
    u,s,vt=np.linalg.svd((p-p.mean(0)).T@(q-q.mean(0)))
    require(s[1]>1e-6,'Degenerate pocket fit')
    rot=u@np.diag([1.,1.,np.sign(np.linalg.det(u@vt))])@vt
    require(np.linalg.det(rot)>.99999,'Improper rotation')
    return (x-p.mean(0))@rot+q.mean(0)


def measure(c,ids,wrapped,box,water):
    require(np.array_equal(ids,c.ordered),'ATOM_NUMBER_CHANGED')
    require(wrapped.shape==(c.n,3) and np.isfinite(wrapped).all(),'INVALID_COORDINATES')
    ref=c.ref[:c.n]
    # Image each atom against its own reference relative to the fixed pocket anchor.
    d=wrapped-ref
    d-=d[c.fit[0]].copy()
    x=wrapped-np.rint(d@np.linalg.inv(box))@box
    delta=(x[c.ids]-ref[c.ids]).mean(0)-(x[c.fit]-ref[c.fit]).mean(0)
    x[c.ids]+=fr.nearest(delta,box)-delta
    volume=volumes(c,x)
    changed=np.flatnonzero(volume*c.orientation<=1e-5)
    if len(changed):
        i=int(c.centers[changed[0]])
        raise ValueError('LOCAL_INVERSION '+c.names[i]+' global='+str(i+1)+' neighbors='+
                         ','.join(str(j+1) for j in sorted(c.adj[i])))
    h=np.linalg.norm(x[c.hrows]-x[c.parents],axis=1)
    wrong=np.flatnonzero(abs(h/c.hlength-1)>.10)
    if len(wrong):
        k=int(wrong[0])
        raise ValueError('HYDROGEN_PARENT global='+str(c.hrows[k]+1)+' parent='+str(c.parents[k]+1))
    validate_xyz(c.p['mol'],x[c.ids])
    require(labels(stereo(placed(c.p['mol'],x[c.ids])))==c.resolved_cip,'CIP_CHANGED')
    aligned=align(x,ref,c.fit)
    diff=aligned-ref
    def rms(d):
        return float(np.sqrt(np.mean((d*d).sum(axis=1))))
    def plane(i,j,k,l):
        normal=np.cross(x[j]-x[l],x[k]-x[l])
        return abs(float((x[i]-x[l])@normal))/np.linalg.norm(normal)
    chains=[x[a].mean(0) for a in c.chains]
    ow=fr.nearest(water[None]-x[c.targets][:,None],box)
    near=np.linalg.norm(ow,axis=-1).min(1)
    def pair(arr):
        return np.linalg.norm(x[arr[:,0]]-x[arr[:,1]],axis=1)
    sulfur=np.linalg.norm(x[c.sh]-x[c.sh2],axis=1)
    row=dict(ligand_A=rms(diff[c.heavy]),dock_A=rms(aligned[c.heavy]-c.dock[c.heavy-c.ids[0]]),
        all_H_A=rms(diff[c.ids]),com_A=np.linalg.norm(np.average(diff[c.ids],weights=c.mass,axis=0)),
        pocket_A=rms(diff[c.fit]),backbone_A=rms(align(x,ref,c.back)[c.back]-ref[c.back]),
        BC_A=np.linalg.norm(chains[0]-chains[1]),BD_A=np.linalg.norm(chains[0]-chains[2]),
        CD_A=np.linalg.norm(chains[1]-chains[2]),SH_min_A=sulfur.min(),SH_max_A=sulfur.max(),
        Glu247_min_A=pair(c.glupairs).min(),tracked_HH_min_A=pair(c.hhb).min() if len(c.hhb) else 0.,
        B84_OW_probe_A=near[0],O16_OW_probe_A=near[1],C9_volume6_A3=volume[c.c9],
        max_H_change_A=abs(h-c.hlength).max())
    for key,ab in c.plane.items():
        row[key+'_plane_A']=plane(*ab)
    acceptor=x[c.ids[15]]
    for key,(group,donors) in c.keys.items():
        distance=np.linalg.norm(x[group,None]-x[c.heavy],axis=2).min()
        is_hb=False
        for j,k in donors:
            if np.linalg.norm(x[j]-acceptor)>3.5:
                continue
            u=x[j]-x[k]
            v=acceptor-x[k]
            if u@v<=np.cos(np.deg2rad(150))*np.linalg.norm(u)*np.linalg.norm(v):
                is_hb=True
        row[key+'_min_A']=distance
        row[key+'_O16_A']=np.linalg.norm(x[group]-acceptor,axis=1).min()
        row[key+'_contact']=int(distance<=4.)
        row[key+'_O16_hbond']=int(is_hb)
    require(all(np.isfinite(v) for v in row.values()),'Invalid structural measurement')
    return dict({k:round(float(v),7) for k,v in row.items()},C13=c.resolved_cip['13'],
            H28_reference=int(c.rows[27]['reference_row']),H29_reference=int(c.rows[28]['reference_row']))
