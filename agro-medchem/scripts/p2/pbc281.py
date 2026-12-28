"""Whole covalent components, continuous lattice images, chirality and independent rigid fits."""
from itertools import product
import numpy as np
from groups281 import CHAIN,P,N,SIZES,FITS
from mw import require
from stereo_map import stereo,placed,labels

OFFSETS=np.array(list(product((-1,0,1),repeat=3)),dtype=int)
START=np.cumsum([0,*SIZES[:-1]])
COMPONENT=np.repeat(np.arange(4),SIZES)
CHAINS=((0,1),(0,2),(1,2))


def lattice(box):
    require(box.shape==(3,3) and np.isfinite(box).all() and np.linalg.det(box)>0,'INVALID_CELL')
    inv=np.linalg.inv(box)
    spacing=1./np.linalg.norm(inv,axis=0).max()
    require(spacing>12 and np.linalg.cond(box)<10,'UNSUPPORTED_OR_SINGULAR_CELL')
    return inv,spacing


def nearest(delta,box,inv,spacing,margin):
    """Find integer shifts for row vectors. Reject when the search boundary cannot certify uniqueness."""
    q=np.rint(delta@inv).astype(np.int64)
    vectors=delta[:,None,:]-(q[:,None,:]+OFFSETS)@box
    lengths=np.linalg.norm(vectors,axis=2)
    best=lengths.argmin(1)
    two=np.partition(lengths,1,axis=1)[:,:2]
    # Outside the searched cube at least one fractional coordinate has magnitude >=1.5.
    gap=np.minimum(two[:,1],1.5*spacing)-two[:,0]
    if margin is not None:
        bad=np.flatnonzero(gap<=margin)
        if len(bad):
            raise ValueError('AMBIGUOUS_IMAGE '+CHAIN[bad[0]]+' gap_A=%.6f'%gap[bad[0]])
    return -q-OFFSETS[best],two[:,0],gap


def traversal(c):
    """Euler walks allow integer path sums without traversing 7590 Python objects per frame."""
    path=[]
    seen=set()
    first=np.zeros(N,int)
    for root,size in zip(START,SIZES):
        path.append(root)
        first[root]=len(path)-1
        seen.add(root)
        stack=[(root,iter(sorted(c.adj[root])))]
        while stack:
            v,it=stack[-1]
            child=next(it,None)
            if child is None:
                stack.pop()
                if stack:
                    path.append(stack[-1][0])
            elif child not in seen:
                seen.add(child)
                first[child]=len(path)
                path.append(child)
                stack.append((child,iter(sorted(c.adj[child]))))
        require(len(seen)==root+size,'DISCONNECTED_CHAIN '+str(root+1))
    path=np.array(path)
    return path,first,first[START]


def signed(x,quads):
    a,b,c,d=x[quads.T]
    return np.einsum('ij,ij->i',np.cross(a-d,b-d),c-d)


def norm(x):
    return np.sqrt(np.einsum('ij,ij->i',x,x))


def fit(x,ref,ids,weights=None):
    p=x[ids]
    q=ref[ids]
    if weights is None:
        pc,qc=p.mean(0),q.mean(0)
        cov=(p-pc).T@(q-qc)
    else:
        w=weights[ids,None]
        pc,qc=(p*w).sum(0)/w.sum(),(q*w).sum(0)/w.sum()
        cov=((p-pc)*w).T@(q-qc)
    u,s,v=np.linalg.svd(cov)
    require(s[1]>1e-7,'DEGENERATE_FIT')
    rot=u@v
    if np.linalg.det(rot)<0:
        u[:,-1]*=-1
        rot=u@v
    shift=qc-pc@rot
    require(abs(np.linalg.det(rot)-1)<1e-9 and np.max(abs(rot.T@rot-np.eye(3)))<1e-9,
            'INVALID_ROTATION')
    return np.vstack((rot,shift))


def transform(x,m):
    return x@m[:3]+m[3]


def transforms(c,x,choices,mass):
    result=[]
    for key in choices:
        ids=c.groups[FITS[key]]
        ref=c.dock if key=='docking' else c.ref
        result.append(fit(x,ref,ids,c.mass if mass else None))
    return np.array(result)


def com(x,c):
    return np.add.reduceat(x*c.mass[:,None],START,axis=0)/c.totals


class Tracker:
    def __init__(self,c,margin=.5,max_jump=None):
        self.c=c
        self.margin=margin
        self.max_jump=max_jump
        require(.001<=margin<=5 and (max_jump is None or .01<=max_jump<=1000),'Invalid PBC margin or limit')
        self.path,self.first,self.roots=traversal(c)
        self.i,self.j=c.edges.T
        self.length=norm(c.ref[self.i]-c.ref[self.j])
        self.centers=np.array([i for i,v in enumerate(c.adj) if len(v)==4])
        self.quads=np.array([sorted(c.adj[i]) for i in self.centers])
        self.initial=signed(c.ref,self.quads)
        self.c9=int(np.flatnonzero(self.centers==P+8)[0])
        self.h0=norm(c.ref[c.h]-c.ref[c.par])
        self.h_tolerance=self.h0*.10
        c.totals=np.add.reduceat(c.mass,START)[:,None]
        require(len(self.centers)==1545 and (abs(self.initial)>.001).all() and
            np.sign(self.initial[self.c9])==c.identity['c9_sign'] and np.all((self.length>.6)&(self.length<2.4)),
            'Bad reference geometry')
        self.prev=com(c.ref,c)
        self.last=c.clock['initial_step']
        self.part=2
        self.order=np.arange(1,N+1)
        # Track native C-alpha contacts across each interface without holding subunits together.
        self.interfaces=[]
        ca=c.groups['C_alpha']
        for i,j in CHAINS:
            a,b=[ca[COMPONENT[ca]==k] for k in (i,j)]
            dist=np.linalg.norm(c.ref[a,None]-c.ref[b],axis=2)
            u,v=np.where(dist<=10.)
            self.interfaces.append((a[u],b[v]))

    def validate(self,x):
        delta=abs(norm(x[self.i]-x[self.j])-self.length)
        dv=signed(x,self.quads)
        wrong=np.flatnonzero(dv*np.sign(self.initial)<1e-4)
        if len(wrong):
            k=int(wrong[0])
            site=self.centers[k]
            raise ValueError('LOCAL_INVERSION '+self.c.rows[site]['atom']+' global='+str(site+1)+
                             ' neighbors='+','.join(str(i+1) for i in self.quads[k]))
        dh=abs(norm(x[self.c.h]-x[self.c.par])-self.h0)
        wrong=np.flatnonzero(dh>self.h_tolerance)
        if len(wrong):
            k=wrong[0]
            raise ValueError('HYDROGEN_PARENT '+str(self.c.h[k]+1)+' -> '+str(self.c.par[k]+1))
        k=delta.argmax()
        require(delta[k]<=.25,'BOND_OR_CYCLE '+str(self.i[k]+1)+'-'+str(self.j[k]+1))
        require(labels(stereo(placed(self.c.mol,x[P:])))==self.c.identity['cip'],'C13_CIP_CHANGED')
        return float(delta[k]),float(dh.max()),float(dv[self.c9])

    def step(self,ids,raw,box,step,part):
        c=self.c
        clock=c.clock
        stride=clock['intervals_steps']['nstxout-compressed']
        rec=c.status['recovery']
        expected=3 if rec and step>rec['checkpoint_step'] else 2
        require(step==self.last+stride and step<=clock['target_step'] and part==expected,'STEP_OR_PART')
        require(np.array_equal(ids,self.order),'ATOM_ORDER_CHANGED')
        require(raw.shape==(N,3) and np.isfinite(raw).all() and abs(raw).max()<1.e7,'INVALID_COORDINATES')
        inv,spacing=lattice(box)
        # All covalent bonds are far shorter than half the narrowest face spacing.
        frac=raw@inv
        offset=np.rint(frac[self.i]-frac[self.j])
        if offset.any():
            dif=np.rint(np.diff(frac[self.path],axis=0)).astype(np.int64)
            dif[self.roots[1:]-1]=0
            total=np.zeros((len(self.path),3),dtype=np.int64)
            np.cumsum(dif,axis=0,out=total[1:])
            lifts=-total[self.first]
            require(np.array_equal(lifts[self.j]-lifts[self.i],offset),'INCONSISTENT_BOND_CYCLE')
            x=raw+lifts@box
        else:
            lifts=np.zeros((N,3),dtype=np.int64)
            x=raw
        # Only the preceding unwrapped positions determine image choice, never the pocket.
        centers=com(x,c)
        shifts,jumps,gaps=nearest(centers-self.prev,box,inv,spacing,self.margin)
        limit=self.max_jump if self.max_jump is not None else .48*spacing
        require(jumps.max()<=limit,'UNCERTAIN_JUMP '+CHAIN[int(jumps.argmax())]+' %.4f A'%jumps.max())
        if shifts.any():
            lifts+=shifts[COMPONENT]
            x=raw+lifts@box
            centers=com(x,c)
        db,dh,v9=self.validate(x)
        stats=dict(part_boundary=int(part!=self.part),shifted_atoms=int(np.count_nonzero(lifts.any(axis=1))),
            broken_edges=int(np.count_nonzero(offset.any(axis=1))),max_com_step_A=float(jumps.max()),
            min_image_gap_A=float(gaps.min()),max_bond_delta_A=db,max_H_delta_A=dh,C9_volume6_A3=v9,
            C13=c.name[0],H28_reference=c.identity['H28_H29_reference'][0],
            H29_reference=c.identity['H28_H29_reference'][1])
        for (i,j),(u,v) in zip(CHAINS,self.interfaces):
            key=CHAIN[i]+CHAIN[j]
            stats[key+'_COM_A']=float(np.linalg.norm(centers[i]-centers[j]))
            stats[key+'_native_CA10']=int(np.count_nonzero(norm(x[u]-x[v])<=10.))
        pocket=x[c.groups['Pocket_Backbone']].mean(0)
        vec=centers[-1]-pocket
        _,dist,gap=nearest(vec[None],box,inv,spacing,None)
        require(gap[0]>=0,'UNSUPPORTED_CELL_FOR_DISTANCE')
        stats.update(ligand_to_pocket_A=float(np.linalg.norm(vec)),nearest_image_A=float(dist[0]),
            ligand_com_x_A=float(centers[-1,0]),ligand_com_y_A=float(centers[-1,1]),ligand_com_z_A=float(centers[-1,2]))
        self.prev=centers
        self.part=part
        self.last=step
        return x,lifts,stats
