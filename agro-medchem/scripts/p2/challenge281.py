"""Deterministic P2.8.1 stress tests on copies of authorized, synthetic 3ABV solute frames."""
import argparse,tempfile,sys
from pathlib import Path
from itertools import islice
import numpy as np
import prep281 as p
from prep281 import g,b,audit
from mw import require,save,sha,table


def reject(results,key,fn,expected):
    try:
        fn()
    except Exception as exc:
        require(expected in str(exc),'Wrong rejection '+key+' '+str(exc))
        results[key]=str(exc)
        return
    raise ValueError('Missed '+key)


def negatives(c):
    t=b.Tracker(c)
    initial=t.last
    step=initial+c.clock['intervals_steps']['nstxout-compressed']
    box=c.box0
    bad={}
    def probe(x=c.ref,cell=box,ids=t.order,i=step,part=2):
        return t.step(ids,x,cell,i,part)
    def swap(i,j):
        x=c.ref.copy()
        x[[i,j]]=x[[j,i]]
        return x
    for h in (28,35,38):
        reject(bad,'H%d_H%d'%(h,h+1),lambda:probe(swap(g.P+h-1,g.P+h)),'LOCAL_INVERSION')
    reject(bad,'C13_exchange_N8_H31',lambda:probe(swap(g.P+7,g.P+30)),'LOCAL_INVERSION C13')
    u=c.ref.copy()
    u[:,0]=2*t.prev[b.COMPONENT,0]-u[:,0]
    reject(bad,'mirror',lambda:probe(u),'LOCAL_INVERSION')
    u=c.ref.copy()
    u[7575]+=.25*(u[7575]-u[7556])
    reject(bad,'displaced_H28',lambda:probe(u),'HYDROGEN_PARENT')
    u=c.ref.copy()
    u[g.P:]+=box[0]/2
    reject(bad,'half_cell',lambda:probe(u),'AMBIGUOUS_IMAGE')
    u=c.ref.copy()
    u[g.P:]+=box[0]*.42
    reject(bad,'jump',lambda:probe(u),'UNCERTAIN_JUMP')
    reject(bad,'wrong_order',lambda:probe(ids=t.order[::-1]),'ATOM_ORDER')
    reject(bad,'gap',lambda:probe(i=step+1),'STEP_OR_PART')
    reject(bad,'bad_part',lambda:probe(part=3),'STEP_OR_PART')
    reject(bad,'singular_box',lambda:probe(cell=box*0),'INVALID_CELL')
    reject(bad,'bad_box_sign',lambda:probe(cell=box[::-1]),'INVALID_CELL')
    u=c.ref.copy()
    u[5]=np.nan
    reject(bad,'nan',lambda:probe(u),'INVALID_COORDINATES')
    reject(bad,'degenerate_fit',lambda:b.fit(c.ref,c.ref,np.array([0,0,0])),'DEGENERATE_FIT')
    reject(bad,'wrong_residue',lambda:g.selections(c.rows,c.groups['Original_Pocket_Backbone'],['D:444']),'unknown residue')
    reject(bad,'repeated_residue',lambda:g.selections(c.rows,c.groups['Original_Pocket_Backbone'],['D:91','D:91']),'unique')
    require(t.last==initial,'Rejected state was committed')
    probe()
    reject(bad,'duplicate_frame',probe,'STEP_OR_PART')
    return bad


def rigid(c):
    values={}
    groups,_=g.selections(c.rows,c.groups['Original_Pocket_Backbone'],['B:173','C:46','D:91'])
    require(len(groups['Pocket_Backbone'])==9,'Wrong custom pocket size')
    center=c.ref[:g.P].mean(0)
    angle=.65
    z=np.array([[np.cos(angle),np.sin(angle),0],[-np.sin(angle),np.cos(angle),0],[0,0,1.]])
    x=(c.ref-center)@z+center+[1,3,-2]
    for mass in (False,True):
        for name in (*g.DEFAULT,'ca','chain-B','chain-C','chain-D','custom'):
            ids=groups['Pocket_Backbone'] if name=='custom' else c.groups[g.FITS[name]]
            fit=b.fit(x,c.ref,ids,c.mass if mass else None)
            err=float(np.max(abs(b.transform(x,fit)-c.ref)))
            require(err<1e-8,'Rigid reference not recovered')
            values[name+('_mass' if mass else '_equal')]=err
    # An independently translated ligand must retain motion in the pocket frame.
    shifted=c.ref.copy()
    shifted[g.P:]+=[4.,-2.,1.]
    protein,pocket,ligand=b.transforms(c,shifted,g.DEFAULT,False)
    require(np.max(abs(b.transform(shifted,ligand)[g.P:]-c.ref[g.P:]))<1e-8 and
        np.max(abs(b.transform(shifted,pocket)-shifted))<1e-8 and
        np.max(abs(b.transform(shifted,protein)-shifted))<1e-8,'Wrong fit selection for ligand motion')
    return values


def stress(c,source,out,count):
    reject_log=negatives(c)
    fits=rigid(c)
    rng=np.random.default_rng(281)
    tracker=b.Tracker(c)
    sub=b.Tracker(c)
    records=[]
    peak=0.
    ncut=0
    ix0=0
    span=0.
    for ix,base,box in islice(audit.analyze(source,c.name),count):
        frame=int(ix['row'])
        part=int(ix['part'])
        step=int(ix['step'])
        # Deliberately move a ligand farther than one box before the default part 2 -> 3 join.
        wanted=base.copy()
        distance=.8*(frame-1)
        wanted[g.P:,0]+=distance
        mode=frame%3
        if mode==1:
            shifts=rng.integers(-2,3,(4,3))[b.COMPONENT]
        elif mode==2:
            shifts=rng.integers(-2,3,(g.N,3))
        else:
            shifts=-np.floor(wanted@np.linalg.inv(box)).astype(int)
        y,lifts,stats=tracker.step(tracker.order,wanted+shifts@box,box,step,part)
        require(np.array_equal(lifts,-shifts),'Unexpected lattice choice at '+str(step))
        err=float(np.max(abs(y-wanted)))
        require(err<1e-8,'Lost continuous ligand translation')
        peak=max(peak,err)
        ncut+=stats['part_boundary']
        # Separate fixture with moving chain D. No cluster forcing or ligand anchor.
        split=base.copy()
        split[c.groups['Chain_D'],1]+=.65*(frame-1)
        wrapped=split-np.floor(split@np.linalg.inv(box))@box
        ideal,_,second=sub.step(sub.order,wrapped,box,step,part)
        e=float(np.max(abs(ideal-split)))
        require(e<1e-8,'Lost real subunit separation')
        peak=max(peak,e)
        m=b.transforms(c,y,g.DEFAULT,False)
        reference=b.transforms(c,base,g.DEFAULT,False)
        diff=[float(np.linalg.norm((b.transform(y[g.P:],v)-b.transform(base[g.P:],v0)).mean(0)))
              for v,v0 in zip(m,reference)]
        require(max(abs(diff[0]-distance),abs(diff[1]-distance),diff[2])<1.e-7,'Fit concealed relative motion')
        if frame==1:
            ix0=stats['ligand_to_pocket_A']
        span=max(span,stats['ligand_to_pocket_A']-stats['nearest_image_A'])
        records.append(dict(row=frame,step=step,relative_ps=ix['relative_ps'],part=part,mode=mode,
            part_boundary=stats['part_boundary'],box_a_A=box[0,0],imposed_dx_A=distance,
            continuous_A=stats['ligand_to_pocket_A'],nearest_image_A=stats['nearest_image_A'],
            protein_fit_displacement_A=diff[0],pocket_fit_displacement_A=diff[1],
            self_fit_displacement_A=diff[2],broken_edges=stats['broken_edges'],error_A=err,
            independent_D_shift_A=.65*(frame-1),D_error_A=e,BD_contacts=second['BD_native_CA10'],
            CD_contacts=second['CD_native_CA10']))
    require(len(records)==count and span>100 and records[-1]['continuous_A']>ix0+100 and
            records[-1]['BD_contacts']==records[-1]['CD_contacts']==0,'Incomplete displacement test')
    table(out/(c.name+'-trace.csv'),records)
    return dict(member=c.name,frames=count,negative=reject_log,rigid_max_error_A=fits,
        max_recovery_error_A=peak,boundaries=ncut,observed_parts=sorted(set(r['part'] for r in records)),
        ligand_translation_A=records[-1]['imposed_dx_A'],D_translation_A=records[-1]['independent_D_shift_A'],
        final_continuous_A=records[-1]['continuous_A'],final_nearest_A=records[-1]['nearest_image_A'],
        max_image_difference_A=span,fit_cases=len(fits),negative_count=len(reject_log))


def run(a):
    args=[a.source,a.checked,a.dry]
    p.fresh(a.out,*args)
    hashes=[sha(q/'manifest.json') for q in args]
    doc=g.sources(*args)
    require(260<=a.count<=1000,'Choose 260–1000 effective frames')
    with tempfile.TemporaryDirectory(dir=str(a.out.parent),prefix='challenge281_') as work:
        root=Path(work)/'out'
        root.mkdir()
        results={}
        for name in doc['accepted']:
            c=g.context(*args,name,doc)
            r=stress(c,a.source,root,a.count)
            print(name,r['negative_count'],'negative cases and',r['fit_cases'],'fits, step continuity OK',flush=True)
            results[name]=r
        require(all(p.seal(q) and sha(q/'manifest.json')==key for q,key in zip(args,hashes)),'Input changed')
        p.w.r.minimize.publish(root,dict(schema='agro-281-stress-1',**p.FLAGS,source=hashes[0],seed=281,
            results=results,synthetic_analysis=False))
        p.seal(root)
        p.commit(root,a.out)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    for arg in ('source','checked','dry','out'):
        parser.add_argument('--'+arg,type=Path,required=True)
    parser.add_argument('--count',type=int,default=260)
    try:
        run(parser.parse_args())
    except Exception as exc:
        sys.exit('P2.8.1 challenge REVIEW '+str(exc))
