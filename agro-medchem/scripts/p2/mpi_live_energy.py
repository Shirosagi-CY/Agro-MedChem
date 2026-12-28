"""Check the MPI inputs after cpptraj's block-specific fit to the first frame."""
import numpy as np
import hashlib


def check(ok,msg):
    if not ok:
        raise ValueError(msg)


def blocks(count):
    """Split in production order, avoiding a singleton final statistics block."""
    check(type(count) is int and count>=2,'Need at least two frames')
    start=0
    number=1
    while start<count:
        size=39 if count-start==41 else min(40,count-start)
        yield 'chunk-%03d'%number,list(range(start,start+size))
        number+=1
        start+=size


def split_coords(folder,count,ranks,data,indices):
    """Check every atom in every aligned frame, including the two isolated components."""
    all_parts=[]
    keys={}
    common=None
    for key,n in [('complex',7590),('receptor',7548),('ligand',42)]:
        files=[folder/('_GMXMMPBSA_'+key+'.mdcrd.'+str(i)) for i in range(ranks)]
        check(set(folder.glob('_GMXMMPBSA_'+key+'.mdcrd.*'))==set(files),'Unexpected MPI slices')
        parts=[]
        for f in files:
            raw=f.read_bytes()
            keys[f.name]=hashlib.sha256(raw).hexdigest()
            title,body=raw.split(b'\n',1)
            check(title.strip()==b'Cpptraj Generated trajectory','Missing cpptraj stamp')
            ar=np.frombuffer(body.replace(b'\n',b'').replace(b'\r',b''),dtype='S8').astype(float)
            parts.append(ar.reshape(-1,n,3))
        lengths=list(map(len,parts))
        if common is None:
            common=lengths
        check(lengths==common and all(lengths) and sum(common)==count,'Inconsistent MPI slice sizes')
        all_parts.append(np.concatenate(parts))
    x=all_parts[0]
    check(np.array_equal(x,np.concatenate(all_parts[1:],axis=1)),'Mismatch COM vs REC + LIG')
    ref=np.round(np.asarray(data[indices],dtype=float),3)
    a=x-x.mean(axis=1,keepdims=True)
    b=ref-ref.mean(axis=1,keepdims=True)
    u,s,v=np.linalg.svd(a.transpose(0,2,1)@b)
    rot=u@v
    check(np.all(np.linalg.det(rot)>.999999),'Improper rotation in backend')
    d=a@rot-b
    worst=float(abs(d).max())
    rms=float(np.sqrt(np.mean((d*d).sum(axis=-1),axis=1)).max())
    check(worst<=.0016 and rms<=.0006,'Nonrigid cpptraj transformation or atom order')
    return dict(max_A=worst,max_rmsd_A=rms,rank_frames=common,sha256=keys)


def deltas(pilot,rows,test,terms):
    return [dict(index=i,frame=i+1,**{k:float(rows[i][k]-trial[k]) for k in terms})
            for i,trial in zip(test,pilot)]


def needs_replay(row,terms):
    return max(abs(row[k]) for k in terms)>.03000001


def target(index,count):
    check(type(index) is int and 0<=index<count,'Outside selected window')
    return next((label,idx) for label,idx in blocks(count) if idx[0]<=index<=idx[-1])


def replay(index,count=800):
    """Repeat both this block's fit reference and the overlapping pilot frame."""
    check(index!=0,'Different energy for identical reference frames')
    _,idx=target(index,count)
    # When the pilot frame is itself the next block's reference use its
    # immediate successor too. The pilot was fit to the very first block.
    return 'replay-%03d'%(index+1),[idx[0],index if index!=idx[0] else idx[1]]


def effective(folder):
    files=sorted(folder.glob('_GMXMMPBSA_complex.mdcrd.*'),key=lambda p:int(p.suffix[1:]))
    for f in files:
        data=f.read_bytes().split(b'\n',1)[1].replace(b'\r',b'').replace(b'\n',b'')
        for frame in np.frombuffer(data,dtype='S8').reshape(-1,7590,3):
            yield frame.tobytes()


def confirm(folder,index,rows,control):
    """Never relax the term tolerance. Compare energies at the same F8.3 points."""
    label,ids=replay(index,len(rows))
    chunk,indices=target(index,len(rows))
    actual=list(effective(folder/chunk))
    check(len(actual)==len(indices) and list(effective(folder/label))==[actual[i-indices[0]] for i in ids],
          'Different input points after matched-reference replay')
    check(len(control)==2 and all(abs(row[k]-rows[i][k])<=.03000001
          for i,row in zip(ids,control) for k in ('vdw','eel','polar','nonpolar','total')),
          'Energy not reproducible at the same coordinates')

