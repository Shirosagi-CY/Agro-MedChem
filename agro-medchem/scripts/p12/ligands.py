"""Reversible Meeko preparation and full-H restoration for Vina."""
import argparse
import hashlib
from importlib.metadata import version
import re
import shutil
from pathlib import Path
import sys
import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import rdPartialCharges

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'p11'))
from main import load_job, load_record, read, save, sha, table, template
from chemistry import Review
from inputs import safe_stem
from p0 import molecule_slot
from stereo_map import coordinates, labels, match, permutation
from pdbqt import parse, require, frames, models
from recovery import recover, export_pose, charges

ENGINES=('vina',)
AD_TYPES={'C':{'A','C'},'H':{'HD'},'N':{'N','NA'},'O':{'OA','O'},
          'S':{'S','SA'},'F':{'F'},'Cl':{'Cl'},'Br':{'Br'},'I':{'I'},'P':{'P'}}


def new_root(out):
    out.mkdir(parents=True,exist_ok=False)
    save(out/'.agro-medchem-run.json',dict(stage='P1.2'))


def atom_name(m,i):
    name=m.GetAtomWithIdx(i-1).GetSymbol()+str(i)
    require(len(name)<=4,'P0 number too long for a unique PDBQT name')
    return name


def make_text(m):
    import meeko
    prep=meeko.MoleculePreparation(merge_these_atom_types=('H',))
    setups=prep.prepare(Chem.Mol(m))
    require(len(setups)==1,'Ambiguous Meeko setup')
    raw,ok,err=meeko.PDBQTWriterLegacy.write_string(setups[0],add_index_map=True)
    require(ok,'Meeko: '+str(err))
    p=parse(raw)
    inv={s:i for i,s in p['index'].items()}
    require(set(inv)==set(p['atoms']) and set(inv.values())<=set(range(1,m.GetNumAtoms()+1)),
            'Unexpected pseudo atoms, missing serial or INDEX MAP')
    lines=[]
    for line in raw.splitlines():
        if line.startswith(('ATOM  ','HETATM')):
            i=inv[int(line[6:11])]
            name=atom_name(m,i)
            name=(' '+name).ljust(4) if len(name)<4 and len(m.GetAtomWithIdx(i-1).GetSymbol())==1 else name.ljust(4)
            line=line[:12]+name+line[16:]
        if not line.startswith('REMARK Flexibility Score:'):
            lines.append(line)
    return '\n'.join(lines)+'\n'


def records(m,base,orig,member,job):
    idx=base['index']
    groups=frames(m,base)
    xyz=coordinates(m)
    calc=Chem.Mol(m)
    rdPartialCharges.ComputeGasteigerCharges(calc,throwOnParamFailure=True)
    raw=[a.GetDoubleProp('_GasteigerCharge') for a in calc.GetAtoms()]
    require(np.isfinite(raw).all() and abs(sum(raw)-job['charge'])<1e-6,'Invalid Gasteiger charges')
    ref=np.argsort(permutation(member['mapping']))+1
    require(len(ref)==len(raw),'Bad P1.1 atom count')
    combined=np.asarray(raw).copy()
    rows=[]
    for i,a in enumerate(m.GetAtoms(),1):
        h=a.GetAtomicNum()==1
        parent=a.GetNeighbors()[0].GetIdx()+1 if h else ''
        require(not h or (a.GetDegree()==1 and parent in idx),'Missing hydrogen parent')
        if i not in idx:
            require(h and m.GetAtomWithIdx(parent-1).GetAtomicNum()==6,
                    f'Missing heavy atom or polar H at P0 {i}')
            combined[parent-1]+=raw[i-1]
            combined[i-1]=0.
        elif h:
            require(m.GetAtomWithIdx(parent-1).GetAtomicNum()!=6,'Unexpected carbon H retained')
        s=idx.get(i,'')
        atom=base['atoms'][s if s else idx[parent]]
        if s:
            require(atom['name']==atom_name(m,i) and atom['type'] in AD_TYPES.get(a.GetSymbol(),set()),
                    f'Unrecognized docking type at P0 {i}')
            require(np.max(abs(np.asarray(atom['xyz'])-xyz[i-1]))<=.000501,'Wrong INDEX MAP coordinates')
        rows.append(dict(molecule=member['name'],member_row=i,source_row=orig[i-1]['source_row'],
                         source_id=orig[i-1]['source_id'],element=a.GetSymbol(),parent_row=parent,
                         reference=job['reference'],reference_row=int(ref[i-1]),
                         pdbqt_serial=s,parent_serial=idx[parent] if h else '',
                         pdbqt_name=atom['name'] if s else '',ad_type=atom['type'] if s else '',
                         gasteiger_full_e=round(raw[i-1],10),pdbqt_e=atom['q'] if s else '',
                         coordinate_source='explicit' if s else 'reconstructed',
                         frame_rows=' '.join(map(str,groups[atom['body']])) if not s else ''))
    for i,s in idx.items():
        require(abs(combined[i-1]-base['atoms'][s]['q'])<=.000501,
                f'Nonpolar H charge merge mismatch for P0 {i}')
    require(abs(sum(a['q'] for a in base['atoms'].values())-job['charge'])<=len(idx)*.000501,
            'PDBQT charge sum outside rounding bounds')
    return rows


def prepare_one(out,p0,job_dir,job,mols,n):
    import meeko
    member=job['members'][n]
    m=mols[n]
    name=member['name']
    require(name==safe_stem(name) and name not in ('.','..'),'Unsafe P0 record name')
    rec=load_record(p0,p0/'records'/(name+'.json'))
    require(rec['name']==name and sha(rec['src'])==member['sha256'],'P0 and P1.1 templates differ')
    expected=match(mols[0],m,mirror=True)['row_map'] if n else list(range(1,m.GetNumAtoms()+1))
    require(expected==member['mapping']['row_map'],'P1.1 mapping mismatch')
    raw=make_text(m)
    base=parse(raw)
    rows=records(m,base,rec['atom_map'],member,job)
    recovered,stats=recover(m,base,base)
    diff=float(np.max(np.linalg.norm(coordinates(recovered)-coordinates(m),axis=1)))
    require(diff<.01,'Template recovery check failed')
    prefix=job_dir.name+'/'+name
    folder=out/job_dir.name/name
    engines={}
    jobhash=sha(job_dir/'job.json')
    texts={}
    for engine in ENGINES:
        token=hashlib.sha256((jobhash+member['sha256']+engine+raw).encode()).hexdigest()[:32]
        tag=f'REMARK AGRO P12 {engine} {token}'
        text=tag+'\n'+raw
        check=parse(text)
        require(check['tags']==[tag] and check['index']==base['index'],'Missing identity marker')
        filename=name+'.'+engine+'.pdbqt'
        engines[engine]=dict(file=filename,tag=tag)
        texts[engine]=text
    summary=dict(folder=prefix,molecule=name,cip=labels(m),full_atoms=len(rows),
                 explicit_atoms=len(base['atoms']),merged_H=len(rows)-len(base['atoms']),
                 polar_H=sum(bool(r['pdbqt_serial']) and r['element']=='H' for r in rows),
                 serial_changed=sum(i!=s for i,s in base['index'].items()),torsdof=base['torsdof'],
                 ligand_types=sorted(set(a['type'] for a in base['atoms'].values())),
                 pdbqt_net_e=round(sum(a['q'] for a in base['atoms'].values()),6),
                 roundtrip_max_A=diff)
    folder.mkdir(parents=True,exist_ok=False)
    shutil.copyfile(rec['src'],folder/'template.sdf')
    table(folder/'atom_map.csv',rows)
    for key,record in engines.items():
        path=folder/record['file']
        save(path,texts[key])
        record['sha256']=sha(path)
    bundle=dict(**summary,member_index=n,job_sha256=jobhash,template_sha256=member['sha256'],
                map_sha256=sha(folder/'atom_map.csv'),engines=engines,atoms=rows,
                serial_to_p0={s:i for i,s in base['index'].items()},
                charge_model='Gasteiger, C-H charges merged onto carbon, rounded to 0.001 e',
                formal_charge=job['charge'],versions=dict(rdkit=rdBase.rdkitVersion,
                meeko_package=version('meeko'),meeko_module=meeko.__version__))
    save(folder/'ligand.json',bundle)
    save(folder/'ligand.sha256',sha(folder/'ligand.json')+'\n')
    return summary


def prepare(args):
    batch=read(args.p11/'batch.json')
    require(batch['jobs'],'Empty P1.1 batch')
    new_root(args.out)
    results=[]
    issues=[]
    for entry in batch['jobs']:
        try:
            require(re.fullmatch(r'pair-\d+',entry['folder']),'Unexpected group name')
            path=args.p11/entry['folder']
            job,mols=load_job(path)
            require(entry['members']==[m['name'] for m in job['members']] and
                    entry['representative']==job['reference']==entry['members'][0],
                    'Inconsistent P1.1 batch')
            for n in range(len(mols)):
                try:
                    with molecule_slot():
                        results.append(prepare_one(args.out,args.p0,path,job,mols,n))
                    print(results[-1])
                except (ValueError,RuntimeError,OSError,KeyError,IndexError,TypeError) as exc:
                    issues.append(dict(record=entry['members'][n],reason=str(exc)))
        except (ValueError,RuntimeError,OSError,KeyError,IndexError) as exc:
            issues.append(dict(record=entry['folder'],reason=str(exc)))
    save(args.out/'batch.json',dict(prepared=results,review=issues,p11_review=batch.get('review',[])))
    if issues:
        raise Review(str(issues))


def load_bundle(folder,engine):
    require(sha(folder/'ligand.json')==(folder/'ligand.sha256').read_text().strip(),
            'Changed ligand manifest')
    require(engine=='vina','Expected Vina ligand')
    manifest=read(folder/'ligand.json')
    data=manifest['engines'][engine]
    path=folder/data['file']
    require(sha(path)==data['sha256'] and sha(folder/'template.sdf')==manifest['template_sha256']
            and sha(folder/'atom_map.csv')==manifest['map_sha256'],'Changed PDBQT, template or mapping')
    mol=template(folder/'template.sdf')
    base=parse(path.read_text(encoding='utf8'))
    require(base['tags']==[data['tag']] and base['index']==
            {r['member_row']:r['pdbqt_serial'] for r in manifest['atoms'] if r['pdbqt_serial']},
            'Unverified preparation mapping')
    return manifest,mol,base


def restore(args):
    bundle,mol,base=load_bundle(args.ligand,args.engine)
    require(bool(args.job)==bool(args.analysis),'Provide --analysis together with --job')
    q,proof=charges(bundle,args.job,args.analysis) if args.analysis else (None,None)
    blocks=models(args.poses.read_text(encoding='utf-8',errors='replace'),args.engine)
    if args.model:
        require(set(args.model)<=set(blocks),'Unknown model number')
        blocks={k:v for k,v in blocks.items() if k in args.model}
    new_root(args.out)
    issues=[]
    restored=[]
    pose_hash=sha(args.poses)
    for model,(run,text) in blocks.items():
        try:
            full,info=recover(mol,base,parse(text))
            info.update(model=model,run=run,engine=args.engine,molecule=bundle['molecule'],
                        ligand_sha256=sha(args.ligand/'ligand.json'),poses_sha256=pose_hash,
                        charge_status='verified' if q else 'pending',analysis_sha256=proof)
            dest=args.out/f'model-{model:04d}'
            export_pose(dest,full,info,bundle,q)
            restored.append(dict(folder=dest.name,model=model,run=run,**{'cip':info['cip']}))
        except (ValueError,RuntimeError,KeyError,IndexError,OSError) as exc:
            issues.append(dict(model=model,reason=str(exc)))
    save(args.out/'restoration.json',dict(restored=restored,review=issues,
         charge_status='verified' if q else 'pending'))
    print(bundle['molecule'],args.engine,len(restored),'restored,',len(issues),'review')
    if issues:
        raise Review(str(issues))


def cli():
    parser=argparse.ArgumentParser(description=__doc__)
    subs=parser.add_subparsers(dest='action',required=True)
    prep=subs.add_parser('prepare',help='Write Vina inputs for each P1.1 member')
    prep.add_argument('--p0',type=Path,required=True)
    prep.add_argument('--p11',type=Path,required=True)
    back=subs.add_parser('restore',help='Restore a Vina multi-model output')
    back.add_argument('--ligand',type=Path,required=True,help='Prepared directory with ligand.json')
    back.add_argument('--engine',choices=ENGINES,default='vina')
    back.add_argument('--poses',type=Path,required=True)
    back.add_argument('--model',nargs='+',type=int)
    back.add_argument('--analysis',type=Path,help='P1.1 analysis directory containing RESP2 tables')
    back.add_argument('--job',type=Path,help='P1.1 pair directory matching the analysis')
    for sub in (prep,back):
        sub.add_argument('--out',type=Path,required=True,help='New directory')
    args=parser.parse_args()
    try:
        if args.action=='prepare':
            prepare(args)
        else:
            with molecule_slot():
                restore(args)
        return 0
    except (ValueError,RuntimeError,ImportError,KeyError,OSError,IndexError,TypeError) as exc:
        print('REVIEW:',exc,file=sys.stderr)
        return 1


if __name__=='__main__':
    sys.exit(cli())
