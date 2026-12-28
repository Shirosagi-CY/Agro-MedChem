"""Geometric repair of the 3ABV truncated model. Fixed atom indices. All distances here in A."""
from collections import defaultdict
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
import quality244 as qc
from mw import require


def unit(v):
    length=np.linalg.norm(v)
    require(length>1.e-8,'Undefined direction')
    return v/length


def turns(axis,degrees):
    return Rotation.from_rotvec(np.deg2rad(degrees[:,None])*unit(axis))


def site(r):
    return r['chain']+':'+r['residue']+r['resid']


def hh(x,solute):
    ids=np.array([i for i,r in enumerate(solute) if r['chain']!='L' and r['element']=='H'])
    pairs=cKDTree(x[ids]).query_pairs(1.8,output_type='ndarray')
    return sorted((int(i),int(j)) for i,j in ids[pairs] if site(solute[i])!=site(solute[j]))


def network(parts,solute):
    bonds,b0=qc.parameterized(parts,'BONDS','b0A')
    angles,t0=qc.parameterized(parts,'ANGLES','thA')
    adj=[set() for _ in solute]
    for i,j in bonds:
        adj[i].add(j)
        adj[j].add(i)
    lengths={tuple(sorted(ids)):float(d*10) for ids,d in zip(bonds,b0)}
    bends={(min(i,k),j,max(i,k)):float(d) for (i,j,k),d in zip(angles,t0)}
    return adj,lengths,bends


def protein(original,solute,parts):
    x=original.copy()
    adj,lengths,bends=network(parts,solute)
    excluded=qc.excluded(adj)
    index={(site(r),r['atom']):i for i,r in enumerate(solute) if r['chain']!='L'}
    hh_before=hh(original,solute)
    mobile={i for pair in hh_before for i in pair}
    prot=np.array([i for i,r in enumerate(solute) if r['chain']!='L'])
    is_h=np.array([r['element']=='H' for r in solute])
    actions={}
    def distance(i,j):
        return lengths[tuple(sorted((i,j)))]
    def angle(i,j,k):
        return bends[min(i,k),j,max(i,k)]
    def mark(i,method,theta):
        require(i not in actions and solute[i]['chain']!='L','Duplicate/forbidden repair')
        actions[i]=(method,int(theta))

    # The new terminal oxygen must lie in the carboxyl plane. Fit both angle targets
    # with equal weights given the experimental CA-C-OC2 angle, then rotate the pair.
    ca,c,u,v=[index['B:GLU247',s] for s in ('CA','C','OC1','OC2')]
    require(not solute[u]['pdb_serial'] and solute[v]['pdb_serial'] and adj[u]==adj[v]=={c},
            'Unrecognized B247 terminus')
    axis=unit(x[ca]-x[c])
    old=unit(x[v]-x[c])
    phi=np.arccos(np.clip(axis@old,-1,1))
    theta=(np.deg2rad(angle(ca,c,u)+360-angle(u,c,v))-phi)/2
    ray=axis*np.cos(theta)-unit(old-axis*(axis@old))*np.sin(theta)
    steps=np.arange(-60,61)
    rotations=turns(axis,steps)
    trials=np.stack([rotations.apply(ray*distance(c,u)),rotations.apply(x[v]-x[c])],axis=1)+x[c]
    eligible=np.ones(len(steps),bool)
    for idx,j in enumerate([u,v]):
        local=[i for i in prot if i not in (u,v) and (min(i,j),max(i,j)) not in excluded
               and np.linalg.norm(x[i]-x[c])<5.]
        distances=np.linalg.norm(trials[:,idx,None]-x[local],axis=-1)
        eligible &= (distances>=np.where(is_h[local],1.60,2.40)).all(axis=1)
    require(eligible.any(),'B247: no planar orientation with enough clearance')
    q=int(np.argmin(np.where(eligible,abs(steps),999)))
    x[[u,v]]=trials[q]
    for j in (u,v):
        mark(j,'terminal_carboxyl',steps[q])

    # Only terminal rotors. Never rotate a single methyl hydrogen or move an amide.
    for parent in prot:
        hs=sorted(j for j in adj[parent] if is_h[j])
        others=[j for j in adj[parent] if not is_h[j]]
        r=solute[parent]
        cys=r['residue']=='CYS' and r['atom']=='SG'
        if not cys and not mobile.intersection(hs):
            continue
        hydroxy=r['atom'] in ('OG','OG1','OH') and r['residue'] in ('SER','THR','TYR')
        trio=len(hs)==3 and r['element'] in ('N','C')
        if not (cys or hydroxy or trio):
            continue
        require(len(others)==1 and len(hs)==(3 if trio else 1),'Unexpected rotor graph')
        anchor=others[0]
        center=x[parent]
        axis=unit(x[anchor]-center)
        if trio:
            steps=np.arange(-45,46)
            start=x[hs]-center
        else:
            t=np.deg2rad(angle(anchor,parent,hs[0]))
            v0=x[hs[0]]-center
            start=np.array([distance(parent,hs[0])*(np.cos(t)*axis+np.sin(t)*unit(v0-(v0@axis)*axis))])
            steps=np.arange(-180,180,2)
        candidates=np.stack(
            [center+turns(axis,steps).apply(v0) for v0 in start],axis=1)
        # Compare against the common receptor. Both ligand environments are re-screened below.
        local=prot[np.linalg.norm(x[prot]-center,axis=1)<4.2]
        cost=np.zeros(len(steps))
        blocked=np.zeros(len(steps),bool)
        for j,h in enumerate(hs):
            ids=[i for i in local if i not in hs and (min(i,h),max(i,h)) not in excluded]
            if not ids:
                continue
            dist=np.linalg.norm(candidates[:,j,None,:]-x[ids],axis=2)
            target=np.where(is_h[ids],1.86,1.62)
            blocked|=(dist<np.where(is_h[ids],1.24,1.44)).any(axis=1)
            cost+=np.sum(np.maximum(target-dist,0.)**2,axis=1)
        require(not blocked.all(),'No allowed rotor at '+site(r))
        # Stay at the input torsion when there is already clearance.
        best=int(np.argmin(np.where(blocked,np.inf,np.round(cost,9)+1.e-7*steps**2)))
        if not cys and not steps[best]:
            continue
        if not cys and cost[best]>=cost[steps==0][0]-1.e-8 and not blocked[steps==0][0]:
            continue
        x[hs]=candidates[best]
        for j in hs:
            mark(j,'CYS_SH' if cys else 'hydroxyl' if hydroxy else 'terminal_trio',steps[best])
    x=np.round(x,7)
    require(sum(tag=='CYS_SH' for tag,deg in actions.values())==18,'Incomplete 3ABV sulfhydryl set')
    delta=[]
    for i,(method,deg) in sorted(actions.items()):
        r=solute[i]
        delta.append(dict(system_row=i+1,site=site(r),atom=r['atom'],pdb_serial=r['pdb_serial'],
            parent_system=r['parent_system'],operation=method,rotation_deg=deg,
            displacement_A=round(float(np.linalg.norm(x[i]-original[i])),7),
            x_before_A=original[i,0],y_before_A=original[i,1],z_before_A=original[i,2],
            x_after_A=x[i,0],y_after_A=x[i,1],z_after_A=x[i,2]))
    after=hh(x,solute)
    changes=[]
    for i,j in sorted(set(hh_before)|set(after)):
        changes.append(dict(i=i+1,site_i=site(solute[i])+':'+solute[i]['atom'],j=j+1,
            site_j=site(solute[j])+':'+solute[j]['atom'],
            before_A=round(float(np.linalg.norm(original[i]-original[j])),6),
            after_A=round(float(np.linalg.norm(x[i]-x[j])),6),under_1_8_A=(i,j) in after))
    return x,delta,changes


def water_shifts(x,m,n,k,nw,solute,flags):
    # Pairwise distance constraints on rigid translations. No forces, potentials or time integration.
    end=n+nw*k
    ws=np.full(len(x),-1,int)
    ws[n:end]=np.repeat(np.arange(nw),k)
    triggers=defaultdict(set)
    targets=set()
    for row in flags:
        i,j=row['i']-1,row['j']-1
        for a in (i,j):
            if ws[a]>=0:
                triggers[ws[a]].add(row['scope'])
                targets.add((i,j))
    if not triggers:
        return x.copy(),[],0,[]
    h=np.zeros(len(x),bool)
    h[:n]=[r['element']=='H' for r in solute]
    h[n+1:end:k]=h[n+2:end:k]=True
    active=np.zeros(nw+1,bool) # last entry (-1) denotes fixed solute and ions
    active[list(triggers)]=True
    movers=np.flatnonzero(active[ws])
    cap=1.20
    reach=2.5+2*cap
    inverse=np.linalg.inv(m)
    cutoff=reach*np.linalg.norm(inverse,2)
    require(cutoff<.5,'Cell too small for bounded translation search')
    f=x@inverse
    wrapped=f%1.
    wrapped[wrapped>=1.]=0.
    tree=cKDTree(wrapped,boxsize=1.)
    hits=tree.query_ball_point(wrapped[movers],cutoff)
    i=np.repeat(movers,[len(seq) for seq in hits])
    j=np.concatenate(hits).astype(int)
    keep=(ws[i]!=ws[j])&((~active[ws[j]])|(i<j))
    if k==4:
        # M sites move with the water but are not additional nuclei.
        keep&=((i-n)%k!=3)&((ws[j]==-1)|((j-n)%k!=3))
    i,j=i[keep],j[keep]
    d=x[i]-x[j]-np.rint(f[i]-f[j])@m
    keep=np.linalg.norm(d,axis=1)<reach
    i,j,d=i[keep],j[keep],d[keep]
    order=np.lexsort((j,i))
    i,j,d=i[order],j[order],d[order]
    a,b=ws[i],ws[j]
    kind=h[i].astype(int)+h[j].astype(int)
    initial=np.array([(min(u,v),max(u,v)) in targets for u,v in zip(i,j)])
    require(int(initial.sum())==len(targets),'Missing contact in local solvent window')
    bounds=np.where(initial,np.array([2.41,1.57,1.32])[kind],np.array([2.07,1.43,1.22])[kind])
    delta=np.zeros((nw+1,3))
    # Correct the separation along the actual triclinic minimum-image direction.
    # Split equally between two movable waters, otherwise leave the partner fixed.
    for iteration in range(601):
        current=d+delta[a]-delta[b]
        norms=np.linalg.norm(current,axis=1)
        fix=np.flatnonzero(norms<bounds-1.e-5)
        if not len(fix):
            break
        # A crowded, fixed solute may leave too little room for a rigid molecule.
        # Reduce only the extra solute-side clearance, keeping the audit thresholds fixed.
        if iteration and iteration%150==0:
            difficult=np.unique(a[fix])
            limited=initial&(kind==0)&(j<n)&np.isin(a,difficult)
            if limited.any():
                bounds[limited]=np.maximum(2.2,bounds[limited]-.07)
                delta[difficult]=0.
                continue
        for t in fix:
            u,v=a[t],b[t]
            diff=d[t]+delta[u]-delta[v]
            sep=np.linalg.norm(diff)
            if sep>=bounds[t]:
                continue
            require(sep>1.e-6,'Coincident centers require special handling')
            move=diff*((bounds[t]-sep)/sep)
            if active[v]:
                delta[v]-=move*.5
                move*=.5
            delta[u]+=move
        require(np.linalg.norm(delta,axis=1).max()<=cap,'Water translation limit exceeded')
    else:
        raise ValueError('Local packing needs review; cannot meet rigid translation bounds')
    delta=delta.round(7)
    new=(x+delta[ws]).round(7)
    changes=[]
    for w in sorted(triggers):
        dx=delta[w]
        if np.linalg.norm(dx)>0:
            changes.append(dict(water_number=w+1,oxygen_row=n+w*k+1,last_site=n+w*k+k,
                reason='|'.join(sorted(triggers[w])),dx_A=dx[0],dy_A=dx[1],dz_A=dx[2],
                shift_A=round(float(np.linalg.norm(dx)),7)))
    limits=[dict(oxygen_row=int(n+a[t]*k+1),solute_row=int(j[t]+1),target_A=round(float(bounds[t]),2))
            for t in np.flatnonzero(initial&(kind==0)&(j<n)&(bounds<2.409))]
    return new,changes,iteration,limits
