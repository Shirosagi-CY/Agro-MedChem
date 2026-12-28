"""Read and unwrap one or more contiguous, labelled-by-provenance synthetic XTC segments.
Only matching P2.7.4 solute copies are accepted. This check never authorizes physical analysis.
"""
import argparse,sys,tempfile
from pathlib import Path
import numpy as np
import prep281 as p,native272 as native
from prep281 import b,g,audit
from mw import require,sha,table


def validate(c,tools,paths,expected,first,last):
    tr=b.Tracker(c)
    records=[]
    prev=None
    end=c.clock['initial_step']
    for path in paths:
        before=len(records)
        for step,t,x,box in native.trajectory(tools,path,g.N):
            i=first+len(records)
            require(i<=last,'Unexpected trailing XTC frame')
            ix,ref,cell=next(expected)
            while int(ix['row'])<i:
                prev=ref
                ix,ref,cell=next(expected)
            if not records and first>1:
                require(prev is not None,'Cannot initialize the image before the selected range')
                tr.prev=b.com(prev,c)
                tr.last=step-c.clock['intervals_steps']['nstxout-compressed']
                if c.status['recovery'] and tr.last>c.status['recovery']['checkpoint_step']:
                    tr.part=3
            require(step==int(ix['step']) and abs(float(ix['time_ps'])-t)<.001 and int(ix['row'])==i,
                'Wrong XTC time, duplicate or missing frame at row '+str(i))
            cell_error=float(np.max(abs(box*10-cell)))
            require(cell_error<.0008,'Wrong box at '+str(step))
            whole,lifts,q=tr.step(tr.order,x*10,box*10,step,int(ix['part']))
            # Use the bound, unrounded cell for comparison across multiple lattice translations.
            restored=x*10+lifts@cell
            error=float(np.max(abs(restored-ref)))
            require(error<=.0053,'XTC is not this ordered synthetic solute at '+str(step))
            require(float(np.max(abs(whole-ref)))<=.0053+np.abs(lifts).sum(axis=1).max()*cell_error,
                    'Incorrect box image at '+str(step))
            records.append(dict(step=step,time_ps=t,relative_ps=float(ix['relative_ps']),source_row=i,
                file_number=paths.index(path)+1,error_A=error,box_error_A=cell_error,**q))
            end=step
        require(len(records)>before,'Empty XTC')
    require(len(records)==last-first+1,'Missing XTC tail after step '+str(end))
    return records


def run(a):
    p.fresh(a.out,a.source,a.checked,a.dry)
    paths=a.xtc
    require(len({x.resolve() for x in paths})==len(paths) and all(x.is_file() and
        not x.is_symlink() and x.suffix.lower()=='.xtc' for x in paths),'Require distinct local XTC parts')
    hashes=[sha(x) for x in paths]
    origin=[a.source,a.checked,a.dry]
    inputs=[sha(d/'manifest.json') for d in origin]
    doc=g.sources(*origin)
    c=g.context(*origin,a.member,doc)
    tools=p.w.prepare.tools(a)
    end=doc['clock']['xtc_intervals']
    last=a.last if a.last is not None else end
    require(1<=a.first<=last<=end,'Select a valid contiguous 1-based range')
    rows=validate(c,tools,paths,audit.analyze(a.source,a.member),a.first,last)
    require(all(p.seal(d) and sha(d/'manifest.json')==key for d,key in zip(origin,inputs)) and
            [sha(x) for x in paths]==hashes,'Source changed during import')
    with tempfile.TemporaryDirectory(dir=str(a.out.parent),prefix='import281_') as work:
        dest=Path(work)/'out'
        dest.mkdir()
        table(dest/'readback.csv',rows)
        p.w.r.minimize.publish(dest,dict(schema='agro-281-xtc-import-check-1',**p.FLAGS,inputs=inputs,
            member=a.member,first=a.first,last=last,frame_count=len(rows),synthetic_analysis=False,
            source_sha256=hashes,max_error_A=max(r['error_A'] for r in rows),
            shifted_frames=sum(bool(r['shifted_atoms']) for r in rows),gmx_sha256=sha(Path(tools[0]))))
        p.seal(dest)
        p.commit(dest,a.out)
    print(a.member,len(rows),'synthetic XTC frames matched. Use the verified full-precision archive for fitting.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    for k in ('source','checked','dry','out'):
        parser.add_argument('--'+k,type=Path,required=True)
    parser.add_argument('--member',required=True,choices=audit.NAMES)
    parser.add_argument('--first',type=int,default=1)
    parser.add_argument('--last',type=int)
    parser.add_argument('--xtc',type=Path,required=True,action='append')
    parser.add_argument('--gmx')
    parser.add_argument('--gmxlib',type=Path)
    try:
        run(parser.parse_args())
    except Exception as exc:
        sys.exit('P2.8.1 XTC REVIEW '+str(exc))
