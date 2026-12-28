"""Integer-step joins and reversible, nonphysical P2.7.3 solute frames, in angstroms."""
import math
import numpy as np
import worker273 as w
from mw import require

sim=w.sim
cp=w.cp


def stitch(clock,kind,end,parts):
    """Take (part, rows, committed_end) in acquisition order. Never sort, splice gaps or extrapolate."""
    stride=clock['intervals_steps'][{'frames':'nstxout-compressed','energy':'nstenergy'}[kind]]
    initial=clock['initial_step']
    require(initial<=end<=clock['target_step'] and (end-initial)%stride==0,'Off-grid endpoint')
    out=[]
    sections=[]
    last=initial
    for number,rows,cut in parts:
        require(number==len(sections)+2 and last<=cut<=end and (cut-initial)%stride==0,'Wrong part or CPT')
        rec=dict(part=number,after_step=last,through_step=cut,retained=0,excluded_tail=0,
                 equal_repeats=0,replayed_prefix=0,first_excluded=None,last_excluded=None)
        prev=None
        for r in rows:
            step=r['step']
            require(type(step) is int and initial<step<=clock['target_step'] and (step-initial)%stride==0,
                    'Off-grid '+kind+' step '+str(step))
            stamp=sim.stamp(clock,step)
            require(all(r[k]==v for k,v in stamp.items()),'Time mismatch '+kind+' step '+str(step))
            require(prev is None or prev<=step,'Time reversal '+kind+' step '+str(step))
            if step>cut:
                # The old trajectory beyond its selected checkpoint is not a candidate for deduplication.
                require(cut<end and last==cut,'Unexpected tail or missing checkpoint boundary')
                rec['excluded_tail']+=1
                rec['first_excluded']=rec['first_excluded'] or step
                rec['last_excluded']=step
            elif step<=last:
                original=out[(step-initial)//stride-1]
                require(original==r,'Conflicting duplicate '+kind+' step '+str(step))
                rec['replayed_prefix' if step<=rec['after_step'] and step!=prev else 'equal_repeats']+=1
            else:
                require(step==last+stride,'Missing '+kind+' step '+str(last+stride)+' before '+str(step))
                out.append(r)
                last=step
                rec['retained']+=1
            prev=step
        require(last==cut,'Missing tail '+kind+' after step '+str(last)+' expected '+str(cut))
        sections.append(rec)
    require(last==end and sections,'Incomplete segment set')
    return out,dict(stride_steps=stride,count=len(out),remaining=(clock['target_step']-end)//stride,
                    segments=sections,interpolated=0,first=out[0]['step'] if out else None,last=last)


def collect(folder,prior,plan,s):
    clock=plan['clock']
    result={}
    report={}
    rec=s['recovery']
    for kind in ('energy','frames'):
        rows=list(cp.data(folder,kind))
        parts=[]
        if rec:
            parts.append((2,cp.data(prior,kind),rec['checkpoint_step']))
        parts.append((s['part'],rows,s['observed_step']))
        result[kind],report[kind]=stitch(clock,kind,s['observed_step'],parts)
        require(result[kind]==rows,'P2.7.3 canonical stream differs from segment join')
        if rec:
            first,second=report[kind]['segments']
            require(first['excluded_tail']==rec['discarded_frames' if kind=='frames' else 'discarded_energy_samples']
                    and first['retained']==second['replayed_prefix'] and second['retained']>0,
                    'Incorrect prefix or rollback accounting')
    return result['energy'],result['frames'],report


def digest(x,box):
    return cp.digest(np.asarray(x,dtype='<f8').tobytes()+np.asarray(box,dtype='<f8').tobytes())


def replay(out,c,plan,energy,frames,recovery):
    """Regenerate every ordered solute and remeasure it, including alternating periodic images."""
    clock=plan['clock']
    job=plan['jobs'][c.name]
    case=job['signal']
    m=w.watch.Monitor(plan,c.name)
    tick=plan['tick_steps']
    ne=tick//clock['intervals_steps']['nstenergy']
    nf=tick//clock['intervals_steps']['nstxout-compressed']
    require(len(energy)%ne==len(frames)%nf==0 and len(energy)//ne==len(frames)//nf,'Incomplete heartbeat')
    index=[]
    ligand=[]
    coeff=[]
    shifts=[]
    boxes=[]
    for i in range(len(energy)//ne):
        e=energy[i*ne:(i+1)*ne]
        f=frames[i*nf:(i+1)*nf]
        for row in e:
            require(row==sim.thermal(c,job,clock,row['step'],case),'Energy does not match fixture '+str(row['step']))
        for row in f:
            t=row['relative_ps']
            step=row['step']
            require(row==sim.frame(c,clock,step,case),'Frame differs from ordered replay at '+str(step))
            x,box,shift=sim.coords(c,t,case)
            require(np.linalg.det(box)>0 and np.isfinite(x).all(),'Invalid box or solute')
            part=3 if recovery and step>recovery['checkpoint_step'] else 2
            index.append(dict(**sim.stamp(clock,step),part=part,row=len(index)+1,xyz_box_sha256=digest(x,box)))
            shifts.append(shift)
            coeff.append(.1*math.sin(.008*t))
            ligand.append(x[c.ids])
            boxes.append(box)
        m.push(e,f,e[-1]['step'])
        if len(index)%2500==0:
            print(c.name,len(index),'ordered solute frames checked',flush=True)
    if frames:
        cp.store(out,'index',index)
        # The fixture has a single bend basis and a uniform translation. Store the ligand explicitly.
        np.savez_compressed(out/'solute.npz',reference_A=c.ref[:c.n],basis=c.bend,amplitude_A=coeff,
            shift_A=shifts,ligand_A=ligand,box_A=boxes,ligand_rows=c.ids+1,fit_rows=c.fit+1,
            backbone_rows=c.back+1,heavy_rows=c.heavy+1,step=[v['step'] for v in index])
    return m


def solute(folder):
    """Yield one-based index records, contiguous pre-fit solute xyz and cell in A. No solvent or velocities."""
    import csv,gzip
    with np.load(folder/'solute.npz',allow_pickle=False) as f:
        a={k:f[k] for k in f.files}
    ids=a['ligand_rows']-1
    ref=a['reference_A']
    steps=a['step']
    count=len(steps)
    require(count and ref.shape==(7590,3) and a['basis'].shape==ref.shape and
            np.array_equal(ids,np.arange(7548,7590)) and a['ligand_A'].shape==(count,42,3) and
            a['shift_A'].shape==(count,3) and a['box_A'].shape==(count,3,3) and
            a['amplitude_A'].shape==(count,) and np.all(np.diff(steps)>0),'Unusable synthetic coordinates')
    with gzip.open(folder/'index.csv.gz','rt',encoding='ascii',newline='') as fp:
        rows=csv.DictReader(fp)
        for i,step in enumerate(steps):
            row=next(rows,None)
            x=ref+a['shift_A'][i]+a['basis']*a['amplitude_A'][i]
            x[ids]=a['ligand_A'][i]
            box=a['box_A'][i]
            require(row and int(row['row'])==i+1 and int(row['step'])==step and
                    row['xyz_box_sha256']==digest(x,box),'Unverified solute index or xyz at '+str(step))
            yield row,x,box
        require(next(rows,None) is None,'Extra coordinate index')
