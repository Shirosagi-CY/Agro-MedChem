"""P2.2.1. Compare GAFF2 from parmchk2 with protected Sobtop ligand drafts, without running MD."""
import argparse
import hashlib
from pathlib import Path
import sys
from collections import Counter
from itertools import permutations
import shutil
import subprocess

import ligands
from mw import require,read,save,table,sha,Review,scratch
from poses import load_poses,crosswalk,local_sites,csvrows
import gaff
import parmchk
import frcmod
import comparison

SCHEMA='agro-p221-check-1'
OK={'MATCH','MATCH_PRINT_ROUNDING','MASS_DELTA_LE_0.00501_U'}


def source(job,root):
    poses,proof=load_poses(job)
    doc=ligands.verify(root,proof,poses)
    require(doc['action']=='build' and doc['charges']=='WAITING_RESP2' and not doc['simulation_ready']
            and doc['reference']==proof['reference'],'Supply an uncharged P2.2 build with matching reference')
    ff=read(root/'forcefield.json')
    require(ff['profile']==doc['forcefield']==gaff.VERSION and ff['parameter_sha256']==gaff.PARAMS and
            ff['typing_sha256']==gaff.TYPING and ff['source_sha256']==gaff.REF_HASH and ff['entries']==12999,
            'P2.2 GAFF2 fingerprint or type definition mismatch')
    crosswalk(poses,proof['reference'])
    return poses,proof,sha(root/'manifest.json')


def local_order(raw,center,near):
    slots=[]
    neighbors=[]
    for line,s in enumerate(raw):
        if s.startswith('BOND'):
            a,b=map(int,s.split()[2:4])
            if center in (a,b):
                slots.append(line)
                neighbors.append(a+b-center)
    require(len(slots)==3 and sorted(neighbors)==near[center],'Wrong improper coordination')
    for order in permutations(range(3)):
        lines=list(raw)
        for j,k in enumerate(order):
            lines[slots[j]]=raw[slots[j]][:9]+raw[slots[k]][9:]
        yield tuple(neighbors[k] for k in order),'\n'.join(lines)+'\n'


def probe_orders(p,types,lib,exe,env,folder,centers):
    """Change only enumeration of a center's three AC bond records, never the chemical bond orders."""
    raw=(folder/'typed.ac').read_text('ascii').splitlines()
    full,extra=frcmod.read_pair(folder)
    all_probes=[]
    output=[]
    for center in centers:
        center.update(order_trials=0,source_sensitive='',values_sensitive='',key_multiplicity=0)
        key=center['parmchk2_key']
        if not key:
            continue
        center['key_multiplicity']=sum(c['parmchk2_key']==key for c in centers)
        if center['status']=='MATCH':
            continue
        i=center['center_row']
        bonds={tuple(sorted(map(int,s.split()[2:4]))):int(s.split()[4]) for s in raw if s.startswith('BOND')}
        tag=frcmod.pattern('IMPROPER',tuple(key.split('-')))
        sources=set()
        values=set()
        for index,(seq,text) in enumerate(local_order(raw,i,p['near'])):
            control=index!=0
            if control:
                with scratch('p221_order_') as wd:
                    save(wd/'typed.ac',text)
                    ac=wd/'typed.ac'
                    parmchk.validate_ac(ac,p,types,bonds)
                    stages=wd/'run'
                    stages.mkdir()
                    data,supp=parmchk.run(exe,env,ac,stages)
                    all_probes.append(dict(center_row=i,neighbor_order=seq,ac_sha256=sha(ac),
                        all_sha256=sha(stages/'all.frcmod'),supplement_sha256=sha(stages/'supplement.frcmod'),
                        all_frcmod=(stages/'all.frcmod').read_bytes().decode('ascii'),
                        supplement_frcmod=(stages/'supplement.frcmod').read_bytes().decode('ascii')))
            else:
                data,supp=full,extra
            terms=data['IMPROPER'].get(tag,[])
            kind,origin,score=frcmod.origin(terms,tag in supp['IMPROPER'])
            src,line=comparison.classify_improper(terms,kind,origin,lib,tag)
            sources.add((kind,src,score))
            val=tuple(t.native for t in terms)
            values.add(val)
            output.append(dict(molecule=p['molecule'],center=center['center'],reference_center=center['reference_center'],
                               neighbor_order=comparison.join(seq),original=not control,parmchk2_key=key,
                               kind=kind,source_rule=src,gaff2_dat_line=line,penalty_score=score,
                               amber_pk_phase_n=comparison.values_string(val),
                               note=' | '.join(t.note for t in terms if t.note)))
        center.update(order_trials=6,source_sensitive=len(sources)>1,values_sensitive=len(values)>1)
    if all_probes:
        save(folder/'order-tests.json',all_probes)
    return output


def run(job,root,out,home=None):
    poses,proof,prior=source(job,root)
    exe,env,lib,flags,engine=parmchk.installation(home)
    ref=proof['reference']
    out=out.resolve()
    require(all(path.resolve() not in (out,*out.parents) for path in (root,job.parent)),
            'Keep P1.5 and P2.2 inputs read-only. Use a new output tree')
    out.mkdir(parents=True)
    save(out/'engine.json',engine)
    all_rows,centers,series,mapping,summary,probes=[],[],[],[],[],[]
    doc=dict(schema=SCHEMA,reference=ref,job_sha256=proof['job_sha256'],p22_manifest_sha256=prior,
             profile=gaff.VERSION,members={},simulation_ready=False,charges='WAITING_RESP2',
             modified_topologies=False,mdrun=False)
    for name in [ref]+[n for n in poses if n!=ref]:
        p=poses[name]
        src=root/name
        folder=out/name
        folder.mkdir()
        sites=local_sites(poses[ref],p)
        if sites:
            table(folder/'local-stereo.csv',sites)
        types,ids,at,entries,sob,record=parmchk.inputs(src,p,lib,flags)
        ac=folder/'typed.ac'
        shutil.copyfile(src/'raw/typed.ac',ac)
        require(sha(ac)==record['ac_sha256'],'AC input changed')
        full,extra=parmchk.run(exe,env,ac,folder)
        rows,impropers,options,amber=comparison.compare(p,types,at,entries,lib,flags,full,extra)
        probes.extend(probe_orders(p,types,lib,exe,env,folder,impropers))
        record.update(source_sensitive=[c['center'] for c in impropers if c['source_sensitive']],
                      values_sensitive=[c['center'] for c in impropers if c['values_sensitive']])
        if name==ref:
            baseline=(sob,amber)
        equal=baseline==(sob,amber)
        if not equal:
            save(folder/'reference-differences.json',
                 {label:dict(reference_only=list(map(str,(a-b).elements())),
                             member_only=list(map(str,(b-a).elements())))
                  for label,a,b in zip(['sobtop','parmchk2'],baseline,(sob,amber))})
        mapping.extend(ids)
        all_rows.extend(rows)
        centers.extend(impropers)
        series.extend(options)
        counts={s:dict(Counter(r['status'] for r in rows if r['section']==s)) for s in full}
        pending=sum(r['status'] not in OK for r in rows)
        record.update(counts=counts,matches_reference=equal,review_rows=pending,
                      status='REVIEW_PARAMETERS' if pending or not equal else 'CROSSCHECKED')
        doc['members'][name]=record
        summary.append(dict(molecule=name,atoms=record['atom_count'],hydrogens=record['hydrogens'],
                  cip=' '.join(k+v for k,v in record['cip'].items()),improper_centers=len(impropers),
                  improper_review=sum(c['status']!='MATCH' for c in impropers),
                  proper_review=sum(r['section']=='DIHEDRAL' and r['status'] not in OK for r in rows),
                  total_review=pending,matches_reference=equal,status=record['status'],
                  charges=doc['charges'],simulation_ready=False))
        print(name,record['status'],pending,'review rows. Mapped R/S parameter agreement:',equal)
    review=[r for r in all_rows if r['status'] not in OK]
    for filename,data in [('atom-map',mapping),('comparison',all_rows),('improper-centers',centers),
                          ('order-sensitivity',probes),('proper-series',series),('review',review),('summary',summary)]:
        if data:
            table(out/(filename+'.csv'),data)
    require(all(sha(Path(x['path']))==x['sha256'] for x in engine['files'].values()),
            'AmberTools installation changed during analysis')
    require(sha(root/'manifest.json')==prior and read(root/'manifest.json')['files']==ligands.hashes(root),
            'P2.2 files changed during analysis')
    doc['status']='REVIEW_PARAMETERS' if any(s['status']=='REVIEW_PARAMETERS' for s in summary) else 'CROSSCHECKED'
    doc['files']=ligands.hashes(out)
    save(out/'manifest.json',doc)
    save(out/'manifest.sha256',sha(out/'manifest.json')+'\n')
    return verify(job,root,out)


def verify_probes(out,p):
    """Check each AC permutation and both original program outputs without an engine."""
    folder=out/p['molecule']
    if not (out/'improper-centers.csv').exists():
        return
    raw=(folder/'typed.ac').read_text('ascii').splitlines()
    hashes={}
    for r in csvrows(out/'improper-centers.csv'):
        if r['molecule']!=p['molecule'] or r['order_trials']=='0':
            continue
        center=int(r['center_row'])
        for seq,text in list(local_order(raw,center,p['near']))[1:]:
            hashes[center,seq]=hashlib.sha256(text.encode('ascii')).hexdigest()
    if not hashes:
        return
    for item in read(folder/'order-tests.json'):
        key=(item['center_row'],tuple(item['neighbor_order']))
        require(hashes.pop(key,None)==item['ac_sha256'],'Incorrect order-test AC')
        for name in parmchk.RUNS:
            value=hashlib.sha256(item[name+'_frcmod'].encode('ascii')).hexdigest()
            require(value==item[name+'_sha256'],'Corrupt order-test frcmod')
    require(not hashes,'Missing order-test records')


def verify(job,root,out):
    """Portable integrity check with original job and P2.2 tree, no AmberTools required."""
    poses,proof,prior=source(job,root)
    require(sha(out/'manifest.json')==(out/'manifest.sha256').read_text().strip(),'Crosscheck manifest changed')
    doc=read(out/'manifest.json')
    require(doc['schema']==SCHEMA and doc['job_sha256']==proof['job_sha256'] and
            doc['reference']==proof['reference'] and doc['p22_manifest_sha256']==prior and
            set(doc['members'])==set(poses) and doc['files']==ligands.hashes(out)
            and not any(doc[k] for k in ('simulation_ready','modified_topologies','mdrun'))
            and doc['charges']=='WAITING_RESP2','Crosscheck inputs, status or output files changed')
    mapped=csvrows(out/'atom-map.csv')
    expected=[]
    for name,p in poses.items():
        local_sites(poses[doc['reference']],p)
        src=root/name
        require(sha(out/name/'typed.ac')==sha(src/'raw/typed.ac')==doc['members'][name]['ac_sha256'],
                'Changed parmchk2 input')
        expected.extend(dict(r,parmchk2_input_row=str(i)) for i,r in enumerate(csvrows(src/'atom-map.csv'),1))
        frcmod.read_pair(out/name)
        verify_probes(out,p)
    require(mapped==expected,'AC, ITP or hydrogen mapping changed')
    print('Verified',len(mapped),'atoms.',doc['status'],doc['charges'],'MD disabled')
    return doc


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_subparsers(dest='action',required=True)
    for name in ('run','verify'):
        p=mode.add_parser(name)
        p.add_argument('--job',required=True,type=Path,help='P1.5.1 qm directory')
        p.add_argument('--from',dest='previous',required=True,type=Path,help='P2.2 build directory')
        if name=='run':
            p.add_argument('--amber-home',type=Path,help='AmberTools prefix with bin/ and dat/')
            p.add_argument('--out',required=True,type=Path)
        else:
            p.add_argument('--check',required=True,type=Path,help='P2.2.1 output directory')
    args=parser.parse_args()
    if args.action=='run':
        run(args.job,args.previous,args.out,args.amber_home)
    else:
        verify(args.job,args.previous,args.check)


if __name__=='__main__':
    try:
        main()
    except (OSError,Review,ValueError,KeyError,IndexError,subprocess.SubprocessError) as exc:
        sys.exit('P2.2.1 stopped: '+str(exc))
