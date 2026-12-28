"""Build a P1.1-compatible pose-derived job and independent MD coordinates. Never launch Gaussian."""
from pathlib import Path
import argparse
import csv
import json
import shutil
import sys
import numpy as np
from rdkit import Chem

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'p11'))
from main import load_job, sha, read, save, table, template
from gaussian_io import resources, gjf, ROUTES
from chemistry import Review, signature, read_gjf
from stereo_map import coordinates, labels, match, permutation, priority, signed, stereo, placed
from inputs import safe_stem


def ensure(ok,reason):
    if not ok:
        raise Review(reason)


def child(root,name):
    p=(root/name).resolve()
    ensure(p.parent==root.resolve() and p.name==name,'Invalid directory ID')
    return p


def graph(m):
    return ([(a.GetAtomicNum(),a.GetFormalCharge(),a.GetIsotope()) for a in m.GetAtoms()],
        sorted((min(b.GetBeginAtomIdx(),b.GetEndAtomIdx()),max(b.GetBeginAtomIdx(),b.GetEndAtomIdx()),
                str(b.GetBondType())) for b in m.GetBonds()))


def check_order(original,pose):
    ensure(graph(original)==graph(pose) and signature(original)==signature(pose)
           and labels(original)==labels(pose),'Atom order, topology or stereochemistry changed')
    for a in original.GetAtoms():
        if a.GetDegree()==4:
            ix=[n.GetIdx() for n in a.GetNeighbors()]
            ensure(signed(coordinates(original)[ix])*signed(coordinates(pose)[ix])>0,
                   'Local tetrahedron or hydrogen order inverted at row '+str(a.GetIdx()+1))


def source(handoff,pair):
    selection=read(handoff)
    ensure(selection.get('confirmed') is True and selection['md'] and not selection['optimized'],
           'Use a confirmed P1.4 selection containing original poses')
    results=handoff.resolve().parents[1]
    root=results.parent
    for f in (results/'dataset',root/'plan'):
        ensure(sha(f.with_suffix('.json'))==f.with_suffix('.sha256').read_text().strip(),'Changed source '+f.name)
    meta=read(results/'dataset.json')
    plan=read(root/'plan.json')
    ensure(selection['dataset']==sha(results/'dataset.json') and meta['plan_sha256']==sha(root/'plan.json'),
           'Wrong source dataset or batch')
    choices=selection['md']
    pairs={x['pair'] for x in choices}
    ensure(pair in pairs or pair is None and len(pairs)==1,'Select the required --pair')
    pair=pair or next(iter(pairs))
    picks=[x for x in choices if x['pair']==pair]
    parent=child(root/'inputs/jobs',pair)
    job,mols=load_job(parent)
    for p in [parent/'job.json',root/'inputs/receptor/protein.pdb']:
        ensure(sha(p)==plan['inputs'][p.relative_to(root/'inputs').as_posix()],'Input snapshot changed')
    ensure(len(picks)==len(mols) and len({p['ligand'] for p in picks})==len(mols)
           and {p['ligand'] for p in picks}=={m['name'] for m in job['members']},
           'Select one MD pose for every member of this parent pair')
    ensure(job['reference']==job['members'][0]['name'] and priority(mols[0])==min(map(priority,mols)),
           'Parent job lacks the structure-preferred reference')
    if len(mols)==2:
        expected=match(mols[0],mols[1],mirror=True)
        for k in ('row_map','equivalent_charge_required','mirror'):
            ensure(expected[k]==job['members'][1]['mapping'][k],'Parent mirror mapping changed')
    ensure(permutation(job['members'][0]['mapping']).tolist()==list(range(mols[0].GetNumAtoms())),
           'Reference is not in original row order')
    qm=selection.get('qm')
    if qm and qm['pair']==pair:
        ensure(qm['ligand']==job['reference'] and qm['pose_id'] in [i['pose_id'] for i in picks],
               'Select the reference MD pose itself for the quantum seed')
    sources=[]
    for idx,(member,m) in enumerate(zip(job['members'],mols)):
        name=member['name']
        ensure(safe_stem(name)==name and name not in ('','.','..'),'Unsafe member name')
        pick=next(x for x in picks if x['ligand']==name)
        pid=pick['pose_id']
        folder=child(handoff.parent/'selected',pid)
        records=[r for r in meta['poses'] if r['id']==pid]
        ensure(len(records)==1 and records[0]['status']=='PASS','Pose not uniquely verified')
        r=records[0]
        ensure((r['pair'],r['ligand'],r['engine'])==(pair,name,pick['engine']),'Member or source mismatch')
        for filename in ('pose.sdf','pose.json','atoms.csv'):
            ensure(sha(folder/filename)==meta['files']['poses/'+pid+'/'+filename],'Changed '+filename)
        info=read(folder/'pose.json')
        ensure(info['pose_id']==pid and info['molecule']==name and info['optimized'] is False,
               'Wrong pose provenance')
        for key,file in [('job',parent/'job.json'),('template',parent/member['template']),
                         ('sdf',folder/'pose.sdf'),('atoms',folder/'atoms.csv')]:
            ensure(sha(file)==pick[key+'_sha256']==info[key+'_sha256'],'Wrong '+key+' digest')
        ligand=child(root/'inputs',r['lid'])/'ligand.json'
        ensure(sha(ligand)==info['ligand_sha256']==plan['inputs'][r['lid']+'/ligand.json'],'Wrong ligand snapshot')
        original=read(ligand)
        ensure(original['member_index']==idx and original['job_sha256']==pick['job_sha256'],'Wrong ligand job')
        pose=template(folder/'pose.sdf')
        check_order(m,pose)
        with (folder/'atoms.csv').open(encoding='utf-8-sig',newline='') as fp:
            rows=list(csv.DictReader(fp))
        inv=np.argsort(permutation(member['mapping']))+1
        ensure(len(rows)==len(original['atoms'])==len(inv)==m.GetNumAtoms(),'Missing rows')
        saved=Chem.SDMolSupplier(str(folder/'pose.sdf'),removeHs=False)[0]
        ensure(saved.GetProp('POSE_ID')==pid and list(map(int,saved.GetProp('P0_ROWS').split()))==list(range(1,len(rows)+1))
               and list(map(int,saved.GetProp('RESP2_REFERENCE_ROWS').split()))==inv.tolist(),'SDF identifiers changed')
        xyz=coordinates(pose)
        for i,(row,a) in enumerate(zip(rows,original['atoms'])):
            atom=pose.GetAtomWithIdx(i)
            parent_row=str(atom.GetNeighbors()[0].GetIdx()+1) if atom.GetAtomicNum()==1 else ''
            ensure(all(row[k]==str(v) for k,v in a.items()) and row['parent_row']==parent_row and
                   int(row['member_row'])==i+1 and int(row['reference_row'])==inv[i] and
                   atom.GetSymbol()==mols[0].GetAtomWithIdx(int(inv[i]-1)).GetSymbol()==row['element'],
                   'Inconsistent member/parent/reference row '+str(i+1))
            center=np.asarray([row[k+'_A'] for k in 'xyz'],float)
            ensure(np.allclose(center,xyz[i],rtol=0,atol=.000051 if not row['pdbqt_serial'] else 0),
                   'Coordinate mismatch at row '+str(i+1))
        sources.append((pick,folder,pose,rows))
    return job,parent,sources,root,selection


def check_gjf(folder):
    job,mols=load_job(folder)
    seed=read_gjf((folder/'opt.gjf').read_text(encoding='utf-8-sig'),[])
    ensure([a.GetAtomicNum() for a in seed.GetAtoms()]==[a.GetAtomicNum() for a in mols[0].GetAtoms()]
           and np.array_equal(coordinates(seed),coordinates(mols[0])),'Gaussian seed changed')
    check_order(mols[0],stereo(placed(mols[0],coordinates(seed))))
    for phase in ('gas','water'):
        text=(folder/(phase+'.gjf')).read_text().lower()
        ensure('%oldchk=opt.chk' in text and '%chk='+phase+'.chk' in text and 'geom=allcheck' in text,
               'Checkpoint mismatch')


def prepare(args):
    job,parent,sources,root,selection=source(args.handoff,args.pair)
    info=resources(args.mem,args.cores)
    routes={k:getattr(args,k+'_route') or v for k,v in ROUTES.items()}
    inputs=gjf(sources[0][2],info,routes,'Selected pose '+sources[0][0]['pose_id'])
    out=args.out
    out.mkdir(parents=True,exist_ok=False)
    save(out/'.agro-medchem-run.json',dict(stage='P1.5.1'))
    qm=out/'qm'
    qm.mkdir()
    md=out/'md'
    md.mkdir()
    provenance=out/'provenance'
    provenance.mkdir()
    shutil.copyfile(parent/'job.json',provenance/'parent-job.json')
    shutil.copyfile(args.handoff,provenance/'handoff.json')
    shutil.copyfile(root/'inputs/receptor/protein.pdb',md/'protein.pdb')
    maps=[]
    manifest=[]
    for index,(member,(pick,folder,pose,rows)) in enumerate(zip(job['members'],sources)):
        dst=child(md,member['name'])
        dst.mkdir()
        for f in ('pose.sdf','pose.json','atoms.csv'):
            shutil.copyfile(folder/f,dst/f)
        # The MD preview is built from the verified original heavy protein plus ligand.
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'p14'))
        from analysis import preview
        preview((md/'protein.pdb').read_text(encoding='ascii').splitlines(),dst,dst)
        member.update(parent_template_sha256=member['sha256'],sha256=pick['sdf_sha256'],
                      template=f'member-{index}.sdf',pose_id=pick['pose_id'])
        shutil.copyfile(dst/'pose.sdf',qm/member['template'])
        ensure(sha(qm/member['template'])==pick['sdf_sha256'],'Snapshot copy failed')
        for a in rows:
            maps.append(dict(pose_id=pick['pose_id'],molecule=member['name'],member_row=a['member_row'],
                       source_row=a['source_row'],element=a['element'],parent_row=a['parent_row'],
                       pdbqt_serial=a['pdbqt_serial'],reference=job['reference'],reference_row=a['reference_row'],
                       gjf_input_row=a['reference_row'],reference_parent=sources[0][3][int(a['reference_row'])-1]['parent_row'],
                       coordinate_source=a['coordinate_source'],resp2_e=''))
        manifest.append(dict(name=member['name'],pose_id=pick['pose_id'],cip=labels(pose),atoms=len(rows),
                 hydrogens=sum(a['element']=='H' for a in rows),source_sdf_sha256=pick['sdf_sha256'],
                 member_index=index,md_folder='md/'+member['name']))
    table(qm/'atom_map.csv',maps)
    for k,v in inputs.items():
        save(qm/(k+'.gjf'),v)
    job.update(resources=info,initial_routes=routes,initial_gjf_sha256={k:sha(qm/(k+'.gjf')) for k in routes},
               origin='confirmed_pose',parent_job_sha256=sha(parent/'job.json'),dataset_sha256=selection['dataset'],
               seed_pose_id=manifest[0]['pose_id'],map_sha256=sha(qm/'atom_map.csv'))
    save(qm/'job.json',job)
    save(qm/'job.sha256',sha(qm/'job.json')+'\n')
    check_gjf(qm)
    save(out/'audit.json',dict(reference=job['reference'],members=manifest,resources=info,charge_status='pending',
         quantum_started=False,optimized_after_recovery=False,md_started=False,
         postprocessing=dict(enabled=False,options=['--frontier','--fukui ow','--fukui frozen']),
         files={p.relative_to(out).as_posix():sha(p) for p in sorted(out.rglob('*')) if p.is_file()}))
    save(out/'audit.sha256',sha(out/'audit.json')+'\n')
    print(json.dumps(dict(reference=job['reference'],resources=info,poses=[x['pose_id'] for x in manifest],
                          status='PREPARED ONLY',job=str(qm)),ensure_ascii=False))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--handoff',required=True,type=Path)
    p.add_argument('--pair')
    p.add_argument('--out',required=True,type=Path)
    p.add_argument('--mem',type=int)
    p.add_argument('--cores',type=int)
    for k in ROUTES:
        p.add_argument('--'+k+'-route')
    try:
        prepare(p.parse_args())
    except (OSError,ValueError,TypeError,RuntimeError,KeyError,IndexError) as exc:
        sys.exit('REVIEW: '+str(exc))
