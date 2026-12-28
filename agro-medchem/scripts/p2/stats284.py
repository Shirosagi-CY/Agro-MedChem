"""Shared PCA, Cartesian DCCM, occupied-bin landscapes and joint partitioning."""
import numpy as np
from scipy import ndimage
from scipy.spatial.distance import cdist
from mw import require

R_KCAL=0.00198720425864083


def paired_pca(groups):
    """Equal member lengths and atom weights. Eigensystem of population covariance, Angstrom."""
    require(len(groups)==2 and groups[0].shape==groups[1].shape and
        all(x.ndim==3 and x.shape[2]==3 and np.isfinite(x).all() for x in groups),'Unmatched PCA samples')
    x=[u.reshape(len(u),-1) for u in groups]
    centers=np.stack([u.mean(0) for u in x])
    mean=centers.mean(axis=0)
    within=np.zeros((mean.size,mean.size))
    for u,m in zip(x,centers):
        v=u-m
        within+=v.T@v/(2*len(v))
    between=(centers-mean).T@(centers-mean)*.5
    cov=within+between
    val,vec=np.linalg.eigh(cov)
    val=val[::-1]
    require(val[0]>1e-16 and val.min()>-1.e-10*val[0],'No resolved PCA variation or invalid covariance')
    val=np.maximum(val,0)
    top=int(np.sum(val>max(1.e-18,val[0]*1.e-12)))
    require(top>=2,'No resolved second mode, cannot make a two-dimensional PC landscape')
    axes=vec[:,::-1][:,:min(top,20)].copy()
    axes*=np.sign(axes[np.abs(axes).argmax(0),np.arange(axes.shape[1])])
    scores=np.stack([(u-mean)@axes for u in x])
    require(np.allclose(axes.T@axes,np.eye(axes.shape[1]),atol=1e-9) and
        np.allclose(scores.var((0,1)),val[:axes.shape[1]],rtol=1e-7,atol=1.e-12),'PCA trace mismatch')
    split=np.sum((axes.T@(centers-mean).T)**2,axis=1)*.5
    ratio=val/val.sum()
    return dict(mean_A=mean,member_means_A=centers,axes=axes,values_A2=val,ratios=ratio,
        between_A2=split,within_A2=scores.var(axis=1).mean(axis=0),scores_A=scores,
        numerical_rank=np.array(top),between_fraction=np.array(np.trace(between)/np.trace(cov)))


def dccm(x,eps=1.e-9):
    """Correlate 3-vector fluctuations, independently centered in each member."""
    require(x.ndim==3 and len(x)>=2 and x.shape[-1]==3 and np.isfinite(x).all(),'Bad DCCM input')
    m=x.mean(0)
    cov=np.zeros((len(m),len(m)))
    for k in range(3):
        a=x[:,:,k]-m[:,k]
        cov+=a.T@a/len(x)
    rms=np.sqrt(cov.diagonal())
    valid=rms>eps
    valid=valid[:,None]&valid
    matrix=np.full_like(cov,np.nan)
    np.divide(cov,np.outer(rms,rms),out=matrix,where=valid)
    require(np.all(np.abs(matrix[valid])<1.00000001),'Impossible correlation')
    return np.clip(matrix,-1.,1.),rms


def common_edges(values,bins):
    flat=values.reshape(-1,2)
    low,high=flat.min(0),flat.max(0)
    require(np.isfinite(flat).all() and np.all(high-low>1.e-10),'Degenerate surface coordinates')
    margin=(high-low)*.02
    return tuple(np.linspace(u,v,bins+1) for u,v in zip(low-margin,high+margin))


def energy(counts,temp):
    require(0<temp<1000 and counts.max()>0 and counts.min()>=0,'Invalid histogram')
    field=np.full(counts.shape,np.nan)
    valid=counts>0
    field[valid]=-R_KCAL*temp*np.log(counts[valid]/counts.max())
    field[counts==counts.max()]=0.
    return field


def landscape(z,edges,temp,threshold,min_hits,limit):
    """8-connected sublevel regions. Rows are x-bins, columns y-bins. No pseudocounts."""
    require(z.ndim==2 and z.shape[1]==2 and 0<=threshold<100 and min_hits>=1 and limit>=1,
            'Invalid FEL settings')
    h=np.histogram2d(*z.T,bins=edges)[0].astype(int)
    require(h.sum()==len(z) and all(np.all(np.diff(v)>0) for v in edges),'Out of range or invalid FEL grid')
    b=np.stack([np.minimum(len(u)-2,np.searchsorted(u,v,side='right')-1) for v,u in zip(z.T,edges)],axis=1)
    field=energy(h,temp)
    labels,num=ndimage.label((field<=threshold)&(h>=min_hits),structure=np.ones((3,3),int))
    require(num>0,'No low region has adequate sampling. Check bins and minimum count')
    sizes=np.bincount(labels.ravel(),weights=h.ravel())
    peaks=ndimage.maximum(h,labels,index=np.arange(1,num+1))
    order=sorted(range(1,num+1),key=lambda i:(-int(peaks[i-1]),-int(sizes[i]),i))
    mapping=np.zeros(num+1,dtype=int)
    mapping[order]=np.arange(1,num+1)
    regions=mapping[labels]
    assignment=regions[tuple(b.T)]
    picks=[]
    for k in range(1,min(limit,num)+1):
        index=np.flatnonzero(assignment==k)
        highest=h[regions==k].max()
        choices=index[h[tuple(b[index].T)]==highest]
        center=z[index].mean(0)
        scaled=(z[choices]-center)/np.array([v[1]-v[0] for v in edges])
        i=int(choices[np.argmin(np.einsum('ij,ij->i',scaled,scaled))])
        ix,iy=b[i]
        picks.append(dict(region=k,index=i,region_frames=len(index),region_pct=100*len(index)/len(z),
            cells=int(np.sum(regions==k)),peak_frames=int(highest),bin_x=int(ix),bin_y=int(iy),
            delta_kcal=float(field[ix,iy])))
    return dict(count=h,dG=field,x_edges=edges[0],y_edges=edges[1],regions=regions,
        frame_bin=b,frame_region=assignment),picks


def partition(x,k,seed,repeats=10):
    """Lloyd k-means with seeded D-squared restarts. Relabel by ascending PC centers."""
    require(np.isfinite(x).all() and 2<=k<=min(12,len(x)//2),'Invalid cluster count or data')
    rng=np.random.default_rng(seed)
    best=None
    for attempt in range(repeats):
        init=[int(rng.integers(len(x)))]
        for _ in range(1,k):
            d=cdist(x,x[init],'sqeuclidean').min(1)
            require(d.sum()>1e-18,'Too few distinct frames for clustering')
            init.append(int(rng.choice(len(x),p=d/d.sum())))
        centers=x[init]
        old=None
        for _ in range(300):
            labels=cdist(x,centers,'sqeuclidean').argmin(1)
            if len(np.unique(labels))!=k:
                break
            if old is not None and np.array_equal(old,labels):
                value=float(np.sum((x-centers[labels])**2))
                if best is None or value<best[0]:
                    best=(value,centers.copy())
                break
            centers=np.array([x[labels==i].mean(0) for i in range(k)])
            old=labels
    require(best is not None,'No converged nonempty cluster partition')
    centers=np.array(sorted(best[1],key=tuple))
    labels=cdist(x,centers,'sqeuclidean').argmin(1)
    return centers,labels+1,best[0]


def medoid(x,index):
    """Exact minimum sum of distances among sampled members of this cluster, in bounded memory."""
    require(len(index)>0,'Empty subset')
    pts=x[index]
    sums=np.empty(len(pts))
    for start in range(0,len(pts),128):
        sums[start:start+128]=cdist(pts[start:start+128],pts).sum(axis=1)
    i=int(np.argmin(sums))
    return int(index[i]),float(sums[i]/len(index))


def silhouette(x,labels):
    """Deterministic sample of time origins against all frames, not an independent validation set."""
    ids=np.linspace(0,len(x)-1,min(600,len(x)),dtype=int)
    res=[]
    for start in range(0,len(ids),100):
        block=ids[start:start+100]
        d=cdist(x[block],x)
        l=labels[block]
        other=np.full(len(block),np.inf)
        own=np.zeros(len(block))
        single=np.zeros(len(block),bool)
        for k in np.unique(labels):
            same=l==k
            cols=labels==k
            total=d[:,cols].sum(1)
            own[same]=total[same]/max(1,int(cols.sum())-1)
            if cols.sum()==1:
                single[same]=True
            other[~same]=np.minimum(other[~same],total[~same]/cols.sum())
        s=(other-own)/np.maximum(1.e-15,np.maximum(own,other))
        s[single]=0.
        res.extend(s)
    return float(np.mean(res)),len(ids)
