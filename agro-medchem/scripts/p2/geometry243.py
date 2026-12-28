"""P2.4.3 periodic geometry, unwrapped solute and per-water provenance (nm)."""
from itertools import product
from collections import Counter
import math,re
import numpy as np
from scipy.spatial import cKDTree
import static24 as st
from poses import validate_xyz
from mw import require

NAMES=('OW','HW1','HW2','MW')
FACTOR=0.602214076


def cell_text(m):
    values=list(np.diag(m))
    if not np.all(m==np.diag(values)):
        values.extend(m[[0,0,1,1,2,2],[1,2,0,2,0,1]])
    return ''.join(f'{x:11.5f}' for x in values)


def neighbours(m):
    v=np.array(list(product(range(-1,2),repeat=3)))@m
    return v[np.any(v!=0,axis=1)]


def clearance(x,m):
    # Distances to bisectors between the cell center and surrounding lattice sites.
    v=neighbours(m)
    r=np.linalg.norm(v,axis=1)
    return float(np.min(r/2-np.max(x@(v/r[:,None]).T,axis=0)))


def common(dry,cfg,poses):
    edge=cfg['edge_nm']
    originals={}
    for name,p in poses.items():
        file=dry/name
        raw=(file/'complex.gro').read_text('ascii').splitlines()
        x=coords(raw[2:-1],8)
        protein=x[:-len(p['rows'])]
        if originals:
            require(np.array_equal(protein,shared) and cell==(file/'static/cell.txt').read_text(),'Mismatched receptors/cells')
        else:
            shared=protein
            cell=(file/'static/cell.txt').read_text()
        originals[name]=(raw[2:-1],x)
    origin=shared.mean(0)
    base=st.vectors(cell,cfg['box'],edge)
    for _,x in originals.values():
        gap=clearance(x-origin,base)
        if gap<cfg['padding_nm']:
            edge=max(edge,math.ceil(1000*(cfg['edge_nm']+2*(cfg['padding_nm']-gap)+.0001))/1000)
    m=st.vectors(cell_text(base*edge/cfg['edge_nm']),cfg['box'],edge)
    shift=(m.sum(0)/2-origin).round(8)
    require(all(clearance(x+shift-m.sum(0)/2,m)>=cfg['padding_nm']-1.e-7
                for _,x in originals.values()),'Solute outside common cell margin')
    info=dict(box=cfg['box'],padding_nm=cfg['padding_nm'],edge_nm=edge,cell_nm=m.tolist(),
        center_nm=(m.sum(0)/2).tolist(),translation_nm=shift.tolist(),
        volume_nm3=round(float(np.linalg.det(m)),9))
    return info,originals,m,shift


def periodic_nearest(query,target,m,omit_zero=False):
    """Search translated queries with an exact fractional-coordinate lower bound."""
    tree=cKDTree(target)
    # Establish finite upper bounds first. Limit all other images via reciprocal vectors.
    initial=m[0] if omit_zero else np.zeros(3)
    dist,ids=tree.query(query+initial)
    inv=np.linalg.inv(m)
    a,b=query@inv,target@inv
    radius=np.linalg.norm(inv,axis=0)*dist.max()+1.e-9
    lo=np.ceil(b.min(0)-a.max(0)-radius).astype(int)
    hi=np.floor(b.max(0)-a.min(0)+radius).astype(int)
    low,high=target.min(0),target.max(0)
    for indices in product(*(range(i,j+1) for i,j in zip(lo,hi))):
        step=np.array(indices)@m
        if (omit_zero and not any(indices)) or np.array_equal(initial,step):
            continue
        z=query+step
        active=np.where(np.all((z>low-dist[:,None])&(z<high+dist[:,None]),axis=1))[0]
        if len(active):
            d,i=tree.query(z[active])
            loc=d<dist[active]
            sel=active[loc]
            dist[sel],ids[sel]=d[loc],i[loc]
    return dist,ids


def image_check(x,m,padding):
    margin=clearance(x-m.sum(0)/2,m)
    # Only images within the current best bound can improve the global minimum.
    tree=cKDTree(x)
    gap=float('inf')
    for step in sorted(neighbours(m),key=np.linalg.norm):
        lower=np.linalg.norm(np.maximum(np.abs(step)-np.ptp(x,axis=0),0))
        if lower<gap:
            gap=min(gap,float(tree.query(x+step,distance_upper_bound=gap)[0].min()))
    # Further lattice vectors can be relevant for skewed cells.
    a=x@np.linalg.inv(m)
    bounds=np.floor(np.ptp(a,axis=0)+gap*np.linalg.norm(np.linalg.inv(m),axis=0)+1.e-9).astype(int)
    for v in product(*(range(-k,k+1) for k in bounds)):
        if max(map(abs,v))>1:
            gap=min(gap,float(tree.query(x+np.array(v)@m,distance_upper_bound=gap)[0].min()))
    require(margin+1.e-7>=padding and gap+1.e-7>=2*padding,'Insufficient periodic margin')
    return dict(minimum_face_gap_nm=round(margin,8),nearest_periodic_image_nm=round(gap,8))


def salt(volume,conc,q):
    require(0<conc<=2 and volume>0 and int(q)==q,'Invalid molarity, volume or charge')
    pairs=int(math.floor(conc*FACTOR*volume+.5))
    require(pairs>0,'Salt concentration rounds to zero pairs')
    na,cl=pairs+max(0,-q),pairs+max(0,q)
    return dict(target_mol_L=conc,pairs=pairs,extra_NA=na-pairs,extra_CL=cl-pairs,
         NA=na,CL=cl,water_replaced=na+cl,after_neutralization_e=q+na-cl,
         salt_mol_L=round(pairs/(FACTOR*volume),10),NA_mol_L=round(na/(FACTOR*volume),10),
         CL_mol_L=round(cl/(FACTOR*volume),10))


def coords(lines,prec=3):
    w=prec+5
    require(all(len(s)==20+w*3 for s in lines),'Unexpected GRO width or velocities')
    a=np.array([[float(s[k:k+w]) for k in range(20,20+w*3,w)] for s in lines])
    require(a.shape==(len(lines),3) and np.isfinite(a).all(),'Non-finite GRO coordinates')
    return a


def raw_gro(text,m,base,xyz,p):
    lines=text.splitlines()
    require(len(lines)>3 and int(lines[1])==len(lines)-3 and
            np.allclose(list(map(float,lines[-1].split())),list(map(float,cell_text(m).split())),
                        atol=1.e-6,rtol=0),'GRO box/count changed')
    lines=lines[2:-1]
    n=len(base)
    require(len(lines)>n and all(int(s[15:20])==i%100000 for i,s in enumerate(lines,1)),
            'Non-sequential printed index after rollover')
    require(all(s[5:15]==t[5:15] for s,t in zip(lines,base)),'Solute identity/order changed')
    arr=coords(lines)
    delta=float(np.max(np.abs(arr[:n]-xyz)))
    require(delta<=.000504,'Solute moved or permuted in GROMACS')
    validate_xyz(p['mol'],arr[n-len(p['rows']):n]*10)
    return lines[n:],arr[n:],round(delta,9)


def water_blocks(lines,k):
    require(len(lines)%k==0 and len(lines)>0,'Incomplete solvent')
    for i,s in enumerate(lines):
        j=i%k
        require(s[5:10].strip()=='SOL' and s[10:15].strip()==NAMES[j]
                and s[:5]==lines[i-j][:5] and (j or not i or s[:5]!=lines[i-1][:5]),
                'Incomplete, reordered or non-water SOL group')
    return len(lines)//k


def replacements(log,n,nw,k,plan,seed):
    found=re.findall(r'Replacing solvent molecule\s+(\d+) \(atom\s+(\d+)\) with (\w+)',log)
    require(len(found)==plan['water_replaced'] and
        f'Will try to add {plan["NA"]} NA ions and {plan["CL"]} CL ions' in log and
        f'Using random seed {seed}.' in log,'Ion count/seed mismatch')
    replaced={}
    for a,b,kind in found:
        i=int(a)
        require(0<=i<nw and int(b)==n+i*k and i not in replaced,'Invalid solvent replacement')
        replaced[i]=kind
    require(Counter(replaced.values())=={'NA':plan['NA'],'CL':plan['CL']},'Wrong Na/Cl counts')
    return replaced


def verify_change(n,k,source,final,lines,replaced,plan):
    waters=source.reshape(-1,k,3)
    kept=[i for i in range(len(waters)) if i not in replaced]
    end=k*len(kept)
    require(end>0 and len(final)==end+len(replaced) and water_blocks(lines[:end],k)==len(kept),
            'Final water count mismatch')
    require(np.array_equal(waters[kept].reshape(-1,3),final[:end]),'Surviving solvent changed')
    ions=[]
    for kind in ['NA','CL']:
        for i in sorted(j for j in replaced if replaced[j]==kind):
            index=end+len(ions)
            require(lines[index][5:10].strip()==kind==lines[index][10:15].strip()
                    and np.array_equal(final[index],waters[i,0]),'Misplaced ion or incorrect order')
            ions.append(dict(ion=kind,system_row=n+index+1,dump_index=n+index,
                 water_before=i+1,oxygen_before=n+k*i+1,x_nm=final[index,0],
                 y_nm=final[index,1],z_nm=final[index,2]))
    require(len(ions)==plan['water_replaced'],'Miscounted ions')
    return kept,ions


def contacts(x,fluid,ions,k,m,solute,pocket,rmin):
    n=len(x)
    y=fluid[-len(ions):]
    d,ids=periodic_nearest(y,x,m)
    # Explicitly check all inter-ion periodic images.
    # Avoid a dense N_ion squared matrix for larger cells.
    sep=cKDTree(y).query(y,k=2)[0][:,1]
    ion_gap=min(float(sep.min()),float(periodic_nearest(y,y,m,True)[0].min()))
    require(d.min()>=rmin-2.e-5 and ion_gap>=rmin-2.e-5,'Ion violates placement distance')
    for r,s,j in zip(ions,d,ids):
        r.update(nearest_solute_row=int(j)+1,nearest_solute_nm=round(float(s),7))
    ow=fluid[:-len(ions):k]
    near,ix=periodic_nearest(x,ow,m)
    require(float(near.min())>.1,'Severe water oxygen overlap')
    watchers=[]
    for i,r in enumerate(solute):
        if r['element']=='H':
            continue
        site=r['chain']+':'+r['resid']
        reason=''
        if r['chain']=='L':
            reason='halogen' if r['element'].upper() in ('CL','F','BR','I') else 'ligand'
        elif (r['chain']=='B' and int(r['resid']) in st.rec.COORD_CYS and r['atom']=='SG') or (
                site in ('C:101','D:79') and r['atom'] in ('ND1','NE2')):
            reason='former_coordination'
        elif site in pocket:
            reason='pocket'
        if reason:
            watchers.append(dict(group=reason,site=site,atom=r['atom'],system_row=i+1,
                nearest_OW_row=n+k*int(ix[i])+1,distance_A=round(float(near[i])*10,6)))
    return dict(ion_solute_nm=round(float(d.min()),7),ion_ion_nm=round(ion_gap,7),
        water_oxygen_solute_nm=round(float(near.min()),7)),sorted(watchers,key=lambda z:z['distance_A'])
