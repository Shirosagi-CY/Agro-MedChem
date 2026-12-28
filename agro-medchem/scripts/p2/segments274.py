"""Read-only comparison of detached synthetic segments against one sealed P2.7.4 run."""
import sys,argparse,csv,gzip
from pathlib import Path
import numpy as np
import finish274 as audit,native272 as native
from mw import require,sha,save

tr=audit.tr


def detached(path):
    with gzip.open(path,'rt',encoding='ascii',newline='') as fp:
        reader=csv.DictReader(fp)
        require(reader.fieldnames and len(set(reader.fieldnames))==len(reader.fieldnames),'Repeated field name')
        for row in reader:
            yield {k:v if k=='C13' else int(v) if k in ('step','H28_reference','H29_reference') else float(v)
                   for k,v in row.items()}


def xtc(path,tools,clock,folder,cut):
    reference=tr.solute(folder)
    last=None
    for step,t,x,box in native.trajectory(tools,path,7590):
        stamp=tr.sim.stamp(clock,step)
        require(abs(t-stamp['time_ps'])<1.e-4 and np.linalg.det(box)>0,'XTC time or cell mismatch')
        if step<=cut:
            while last is None or int(last[0]['step'])<step:
                last=next(reference,None)
                require(last is not None,'Unexpected end of reference')
            require(int(last[0]['step'])==step,'No corresponding ordered frame or reversed time')
            require(np.max(abs(x-last[1]/10))<=.00051 and np.max(abs(box-last[2]/10))<.00008,
                    'XTC ordered solute or box mismatch at '+str(step))
        yield dict(stamp,xyz_box_sha256=tr.digest(x,box))


def check(root,name,kind,paths,tools=None):
    doc=audit.verify(root)
    s=doc['members'][name]
    rec=s['recovery']
    require('part' in s and s['step']>doc['clock']['initial_step'] and len(paths)==(2 if rec else 1),
            'Supply the original parts in acquisition order for a recorded interval')
    folder=root/name
    clock=doc['clock']
    hashes=[]
    parts=[]
    stream='frames' if kind=='xtc' else kind
    for i,path in enumerate(paths):
        require(path.is_file() and not path.is_symlink() and
            (path.suffix=='.xtc' if kind=='xtc' else path.name.endswith('.csv.gz')),'Unexpected segment')
        hashes.append(sha(path))
        cut=rec['checkpoint_step'] if rec and not i else s['step']
        rows=xtc(path,tools,clock,folder,cut) if kind=='xtc' else detached(path)
        parts.append((2+i,rows,cut))
    joined,result=tr.stitch(clock,stream,s['step'],parts)
    if kind!='xtc':
        require(joined==list(audit.cp.data(folder,stream)),'Derived stream disagrees with sealed audit')
    require(result['count']==s['series'][stream]['count'] and hashes==[sha(p) for p in paths],
            'Changed segment or missing records')
    return dict(schema='agro-274-segments-1',**audit.FLAGS,source=sha(root/'manifest.json'),member=name,
                stream=kind,part_sha256=hashes,join=result,source_coverage=s['coverage'],promotes_input=False)


def main():
    p=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    p.add_argument('--check',type=Path,required=True)
    p.add_argument('--member',choices=audit.NAMES,required=True)
    p.add_argument('--kind',choices=('energy','frames','xtc'),required=True)
    p.add_argument('--part',type=Path,action='append',required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--gmx')
    p.add_argument('--gmxlib',type=Path)
    a=p.parse_args()
    require(not a.out.exists() and not a.out.is_symlink() and a.check.resolve() not in a.out.resolve().parents,
            'Choose a fresh destination outside the audit')
    result=check(a.check,a.member,a.kind,a.part,audit.w.prepare.tools(a) if a.kind=='xtc' else None)
    a.out.mkdir(parents=True)
    save(a.out/'segments.json',result)
    print('P2.7.4 SYNTHETIC SEGMENTS',result['join'])


if __name__=='__main__':
    try:
        main()
    except Exception as ex:
        sys.exit('P2.7.4 REVIEW '+str(ex))
