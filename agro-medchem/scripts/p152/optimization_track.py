"""Trace native Gaussian centers across large torsional relaxations using all printed geometries."""
from pathlib import Path
import re
import numpy as np
from mw import require,sha
from gaussian_read import read_log, compare
from stereo_map import (coordinates,match,placed,from_coordinates,proper_rotation,
                        permutation,signed)


ORIENTATION=re.compile(r'(?m)^[ \t]*(?:Standard|Input|Z-Matrix) orientation:[ \t]*$')


def orientations(text,n):
    for head in ORIENTATION.finditer(text):
        rows=[]
        for line in text[head.end():head.end()+1024+n*120].splitlines():
            t=line.split()
            if len(t)==6 and t[0].isdigit():
                require(int(t[0])==len(rows)+1 and t[2]=='0','Unexpected Gaussian center or ghost')
                rows.append(t)
            elif rows:
                break
        require(len(rows)==n,'Truncated optimization geometry')
        yield [int(r[1]) for r in rows],np.array([r[3:] for r in rows],float)


def trace(path,ref):
    path=Path(path)
    final=read_log(path)
    require(final['optimization_complete'] and final['frequencies'] and min(final['frequencies'])>0,
            'A verified minimum is required for a long optimization path')
    text=path.read_text(errors='replace')
    n=ref.GetNumAtoms()
    # In an opt/freq log the frequency pass can start a second step counter.
    # Duplicate Input/Standard tables must not mask a missing optimization step.
    opt=text.split('Optimization completed',1)[0]
    steps=list(re.finditer(r'(?m)^[ \t]*Step number\s+(\d+)\s+out of',opt))
    require(len(steps)>1 and all(int(step[1])==i for i,step in enumerate(steps,1)),
            'Non-contiguous optimization steps')
    previous=0
    for step in steps:
        require(ORIENTATION.search(opt,previous,step.start()) is not None,
                'Missing optimization geometry at step '+step[1])
        previous=step.end()
    original=coordinates(ref)
    heavy=np.array([a.GetAtomicNum()>1 for a in ref.GetAtoms()])
    expected=[a.GetAtomicNum() for a in ref.GetAtoms()]
    quads=[sorted(v.GetIdx() for v in a.GetNeighbors()) for a in ref.GetAtoms() if a.GetDegree()==4]
    hids=[a.GetIdx() for a in ref.GetAtoms() if a.GetAtomicNum()==1]
    prev=original
    maximum=peak=0.
    count=0
    for count,(z,x) in enumerate(orientations(text,n),1):
        require(z==expected,'Changed element sequence in optimization')
        assignment=match(placed(ref,prev),from_coordinates(z,x),external=True)
        require(np.array_equal(permutation(assignment),np.arange(n)),
                'Non-native center mapping at optimization orientation '+str(count))
        if count==1:
            compare(original,x)
        require(all(signed(original[q])*signed(x[q])>.0001 for q in quads),
                'Inverted local tetrahedron during optimization')
        a=prev-prev[heavy].mean(axis=0)
        b=x-x[heavy].mean(axis=0)
        shift=np.linalg.norm(a@proper_rotation(a[heavy],b[heavy])-b,axis=1)
        rms=float(np.sqrt(np.mean(shift[heavy]**2)))
        require(rms<.55 and shift.max()<1.5,'Discontinuous optimization at orientation '+str(count))
        maximum=max(maximum,float(shift.max()))
        peak=max(peak,rms)
        prev=x
    require(count>=len(steps),'Missing optimization path')
    compare(final['xyz'],prev)
    a=original[heavy]-original[heavy].mean(0)
    b=prev[heavy]-prev[heavy].mean(0)
    rms=np.sqrt(np.mean(np.sum((a@proper_rotation(a,b)-b)**2,axis=1)))
    evidence=dict(log_sha256=sha(path),steps=len(steps),tables=count,heavy_rms_A=round(float(rms),7),
        largest_step_rms_A=round(peak,7),largest_atom_step_A=round(maximum,7),
        checked_H=len(hids),native_center_order=True,local_tetrahedra=len(quads))
    return placed(ref,prev),evidence
