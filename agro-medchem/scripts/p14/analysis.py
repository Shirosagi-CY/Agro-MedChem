"""Offline P1.4 extraction, clustering and exports. No engine invocation."""
from collections import defaultdict
from pathlib import Path
import csv
import math
import re
import shutil
import statistics
import numpy as np
from rdkit import Chem, rdBase
from dock import (verified, raw_models, read, save, sha, require, load_bundle, parse,
                  verify_files, config, digest, integer, stamp)
from recovery import recover, export_pose, charges
from spatial import Pocket, rmsd, permutations

GEOMETRY=('cluster_rmsd_A','boundary_warning_A','heavy_clash_ratio',
          'contact_A','donor_acceptor_A','hydrogen_acceptor_A','min_DHA_deg')


def write_table(path,rows,fields=('pose_id',)):
    with path.open('x',encoding='utf-8-sig',newline='') as f:
        keys=dict.fromkeys(fields)
        for r in rows:
            keys.update(dict.fromkeys(r))
        w=csv.DictWriter(f,fieldnames=list(keys))
        w.writeheader()
        w.writerows(rows)


def validate(o,names):
    def number(v):
        return type(v) in (int,float) and math.isfinite(v) and v>=0
    require(integer(o['top']) and type(o['min_hbonds'])==int and o['min_hbonds']>=0,'Invalid top or min_hbonds')
    require(o['rank_by'] in ('energy','hbonds','key_hbonds','distance'),'Invalid rank_by')
    for k in GEOMETRY:
        require(number(o[k]) and o[k]>0,'Invalid '+k)
    require(o['min_DHA_deg']<=180 and o['heavy_clash_ratio']<=1,'Check angles and clash ratio')
    require(number(o['support_window_kcal']) and
            (o['max_delta_kcal'] is None or number(o['max_delta_kcal'])),'Invalid score window')
    require(isinstance(o['max_distance_A'],dict) and all(number(v) for v in o['max_distance_A'].values()),
            'Expected residue-to-distance mapping')
    for k in ('key_residues','required_hbond_residues'):
        require(isinstance(o[k],list) and len(set(o[k]))==len(o[k]),'Invalid '+k)
    keys=o['key_residues']+o['required_hbond_residues']+list(o['max_distance_A'])
    for k in keys:
        require(k in names,'Unknown residue '+str(k)+' (use chain:number)')
    require(o['key_residues'] or o['rank_by'] in ('energy','hbonds'),'Define key_residues for ranking')


def scores(t,folder,blocks):
    result={}
    require(t['engine']=='vina','Expected Vina scores')
    entries=[l.split() for l in (folder/'vina.log').read_text(errors='replace').splitlines()
             if re.match(r'^\s*\d+\s+[-+.\d]+\s+[-+.\d]+\s+[-+.\d]+\s*$',l)]
    log={int(a):list(map(float,vals)) for a,*vals in entries}
    require(set(log)==set(blocks)==set(range(1,len(entries)+1)),'Vina model/log mismatch')
    for n,(_,text) in blocks.items():
        values=re.findall(r'(?m)^REMARK VINA RESULT:\s*(.*)$',text)
        require(len(values)==1,'Missing or duplicate Vina score')
        x=list(map(float,values[0].split()))
        require(len(x)==3 and np.isfinite(x).all() and np.allclose(x,log[n],rtol=0,atol=.051),
                'Vina affinity or RMSD differs from log')
        result[n]=dict(score=x[0],lb_A=x[1],ub_A=x[2])
    return result


def groups(rows):
    result=defaultdict(list)
    for r in rows:
        if r['status']=='PASS':
            result[(r['lid'],r['engine'])].append(r)
    for part in result.values():
        part.sort(key=lambda r:(r['score'],r['id']))
    return result


def cluster(rows,coords,sym,o,tasks):
    by=groups(rows)
    clusters=[]
    for (lid,engine),part in sorted(by.items()):
        def distance(a,b):
            return rmsd(coords[a['id']],coords[b['id']],sym[lid])
        leaders=[]
        for r in part:
            idx=len(leaders)
            d,i=min(((distance(r,p[0]),j) for j,p in enumerate(leaders)),default=(math.inf,idx))
            if d>o['cluster_rmsd_A']:
                i=idx
                d=0.
                leaders.append([])
            leaders[i].append(r)
            r.update(cluster=i+1,leader_rmsd_A=d,delta=round(r['score']-part[0]['score'],6))
        planned=sum(t['lid']==lid for t in tasks)
        def unit(r):
            return (r['task'],r['run'])
        valid=len(set(map(unit,part)))
        for group in leaders:
            leader=group[0]
            independent={}
            for r in group:
                independent.setdefault(unit(r),r['score'])
            vals=list(independent.values())
            meta=dict(support=len(vals),valid_units=valid,planned_units=planned)
            for r in group:
                r.update(meta)
            clusters.append(dict(pose_id=leader['id'],ligand=leader['ligand'],engine=engine,
                      cluster=leader['cluster'],size=len(group),**meta,median=statistics.median(vals),
                      best=min(vals),worst=max(vals),members=' '.join(r['id'] for r in group)))
    return clusters


def inputs(root):
    require(sha(root/'plan.json')==(root/'plan.sha256').read_text().strip(),'Changed plan')
    spec=read(root/'plan.json')
    require(set(spec['engines'])=={'vina'} and all(t['engine']=='vina' for t in spec['tasks']),
            'Expected a Vina-only batch')
    verify_files(root/'inputs',spec['inputs'])
    return spec


def create(folder):
    folder.mkdir(parents=True)
    save(folder/'.agro-medchem-run.json',dict(stage='P1.4'))


def collect(args):
    root=args.batch.resolve()
    spec=inputs(root)
    o=config(args.config or (root/'settings.yaml'))['selection']
    pocket=Pocket(root/'inputs/receptor')
    validate(o,pocket.names)
    box=read(root/'inputs/receptor/box.json')
    analyses={}
    for item in args.analysis:
        pair,sep,path=item.partition('=')
        require(sep and pair not in analyses and pair in {t['pair'] for t in spec['tasks']},'Use PAIR=PATH')
        analyses[pair]=Path(path)
    out=root/args.name
    create(out)
    (out/'poses').mkdir()
    rows,errors,stats=[],[],[]
    coords,sym,hashes={},{},{}
    for t in spec['tasks']:
        lid,engine,task=t['lid'],t['engine'],t['id']
        record=dict(task=task,ligand=t['ligand'],engine=engine,limit=t['limit'],status='ERROR',
                    parsed=0,restored=0,passed=0)
        stats.append(record)
        folder=root/'inputs'/lid
        bundle,mol,base=load_bundle(folder,engine)
        sym[lid]=permutations(mol)
        pair=t['pair']
        q,proof=charges(bundle,root/'inputs/jobs'/pair,analyses[pair]) if pair in analyses else (None,None)
        common=dict(ligand=t['ligand'],lid=lid,engine=engine,task=task,seed=t['seed'],pair=pair,
                    charge_status='verified' if q else 'pending')
        try:
            attempt=verified(root,t)
            blocks,raw=raw_models(attempt,t)
            metrics=scores(t,attempt,blocks)
            record.update(status='PASS',parsed=len(blocks),sha256=sha(raw),source=raw.relative_to(root).as_posix())
        except (ValueError,OSError,KeyError,IndexError) as exc:
            record['error']=str(exc)
            errors.append(dict(task=task,reason=str(exc),status='ERROR'))
            continue
        for n,(run,text) in blocks.items():
            pid=task+f'-m{n:03d}'
            row=dict(id=pid,model=n,run=run,**common,**metrics[n])
            try:
                full,info=recover(mol,base,parse(text))
                full.SetProp('POSE_ID',pid)
                info.update(pose_id=pid,model=n,run=run,engine=engine,molecule=bundle['molecule'],
                    ligand_sha256=sha(folder/'ligand.json'),poses_sha256=record['sha256'],
                    charge_status=row['charge_status'],analysis_sha256=proof,job_sha256=bundle['job_sha256'],
                    template_sha256=bundle['template_sha256'],score=row['score'],optimized=False)
                dest=out/'poses'/pid
                export_pose(dest,full,info,bundle,q)
                record['restored']+=1
                hashes.update({p.relative_to(out).as_posix():sha(p) for p in dest.iterdir()})
                geom,coords[pid]=pocket.evaluate(full,bundle,box,engine,o)
                row.update(cip=info['cip'],rigid_max_error_A=info['rigid_max_error_A'],**geom)
                record['passed']+=int(row['status']=='PASS')
            except (ValueError,RuntimeError,KeyError,IndexError) as exc:
                row.update(status='ERROR',reason=str(exc))
                errors.append(dict(pose_id=pid,task=task,reason=str(exc),status='ERROR'))
            rows.append(row)
        print(task,record['parsed'],'parsed',record['restored'],'restored',record['passed'],'PASS',flush=True)
    cs=cluster(rows,coords,sym,o,spec['tasks'])
    meta=dict(plan_sha256=sha(root/'plan.json'),created=stamp(),receptor=spec['receptor'],
              version=rdBase.rdkitVersion,selection=o,tasks=stats,names=pocket.names,
              symmetries={k:len(v) for k,v in sym.items()},poses=rows,files=hashes,errors=errors)
    save(out/'dataset.json',meta)
    save(out/'dataset.sha256',sha(out/'dataset.json'))
    write_table(out/'tasks.csv',stats,('task',))
    write_table(out/'clusters.csv',cs)
    for k in ('hbonds','contacts','clashes'):
        write_table(out/(k+'.csv'),[dict(pose_id=r['id'],**item) for r in rows for item in r.get(k,[])],
                    ('pose_id','residue'))
    write_review(out,errors,rows)
    select_to(out,meta,o,'default')
    print('Results:',out,'Errors:',errors[:3],flush=True)
    return int(bool(errors) or not groups(rows))


def write_review(out,errors,rows):
    reviews=[dict(pose_id=r['id'],status=r['status'],reason=r['reason'],ligand=r['ligand'],
                  engine=r['engine'],edge_row=r['edge_row'],axis=r['axis'],edge_A=r['edge_A'],
                  clash_count=len(r['clashes'])) for r in rows if r['status']=='REVIEW']
    write_table(out/'review.csv',errors+reviews,('pose_id','status','reason'))


def rank_rows(dataset,o):
    """Apply filters before selecting the best member of each existing pose cluster."""
    names=list(dataset['names'])
    keys=o['key_residues']
    displayed=list(dict.fromkeys(keys+o['required_hbond_residues']+list(o['max_distance_A'])))
    positions={s:names.index(s) for s in displayed}
    by=groups(dataset['poses'])
    flat={}
    for r in dataset['poses']:
        dist={s:r['distances'][i] for s,i in positions.items()} if 'distances' in r else {}
        hb=[b['residue'] for b in r.get('hbonds',[])]
        f=dict(pose_id=r['id'],ligand=r['ligand'],engine=r['engine'],score_kcal_mol=r['score'],
               status=r['status'],reason=r.get('reason',''),cluster=r.get('cluster'),
               hbonds=len(hb),key_hbonds=sum(s in keys for s in hb),hbond_residues=' '.join(hb),
               mean_key_A=statistics.mean(dist[s] for s in keys) if keys and dist else None)
        for s,v in dist.items():
            f['min_'+s+'_A']=v
        for k in ('delta','support','valid_units','planned_units',
                  'leader_rmsd_A','edge_A','axis','edge_row','boundary','charge_status','cip','rigid_max_error_A',
                  'task','seed','model','lb_A','ub_A'):
            f[k]=r.get(k)
        f.update(contacts=' '.join(c['residue'] for c in r.get('contacts',[])),eligible=False,
                 rank=None,energy_rank=None,recurrent=False)
        if r['status']=='PASS':
            f['eligible']=(len(hb)>=o['min_hbonds'] and set(o['required_hbond_residues'])<=set(hb)
                  and all(dist[k]<=v for k,v in o['max_distance_A'].items())
                  and (o['max_delta_kcal'] is None or r['delta']<=o['max_delta_kcal']))
        flat[r['id']]=f
    top,energy,summary=[],[],[]
    for lid,engine in sorted({(p['lid'],p['engine']) for p in dataset['poses']}):
        raw=[r for r in dataset['poses'] if r['lid']==lid and r['engine']==engine]
        part=by.get((lid,engine),[])
        for i,r in enumerate(part,1):
            f=flat[r['id']]
            f['energy_rank']=i
            if i<=o['top']:
                energy.append(f)
        eligible=[flat[r['id']] for r in part if flat[r['id']]['eligible']]
        def order(f):
            metric={'energy':0,'hbonds':-f['hbonds'],'key_hbonds':-f['key_hbonds'],'distance':f['mean_key_A']}
            return (metric[o['rank_by']],f['score_kcal_mol'],f['pose_id'])
        chosen={}
        for f in sorted(eligible,key=order):
            chosen.setdefault(f['cluster'],f)
        window=[f for f in chosen.values() if f['delta']<=o['support_window_kcal']]
        if window:
            best=min(window,key=lambda f:(-f['support'],f['score_kcal_mol'],f['pose_id']))
            best['recurrent']=True
        reps=list(chosen.values())[:o['top']]
        for i,f in enumerate(reps,1):
            f['rank']=i
            top.append(f)
        summary.append(dict(ligand=raw[0]['ligand'],engine=engine,parsed=len(raw),passed=len(part),
            eligible=len(eligible),available_clusters=len(chosen),candidates=len(reps),
            raw_best=min(r['score'] for r in raw),passed_best=part[0]['score'] if part else None,
            first=reps[0]['pose_id'] if reps else None,most_supported=best['pose_id'] if window else None))
    return list(flat.values()),top,energy,summary


def preview(protein,pose,out):
    # PDB serials are global. Only pose.sdf/atoms.csv are authoritative for ligand indexing.
    lines=[s for s in protein if s.startswith(('ATOM  ','TER'))]
    start=max(int(s[6:11]) for s in lines if s.startswith('ATOM  '))
    mol=Chem.SDMolSupplier(str(pose/'pose.sdf'),removeHs=False)[0]
    require(start+mol.GetNumAtoms()<100000,'PDB preview serial overflow')
    for s in Chem.MolToPDBBlock(mol).splitlines():
        if s.startswith(('HETATM','ATOM  ')):
            lines.append('HETATM%5d'%(int(s[6:11])+start)+s[11:17]+'LIG Z   1'+s[26:])
        if s.startswith('CONECT'):
            nums=[start+int(s[i:i+5]) for i in range(6,len(s.rstrip()),5)]
            lines.append('CONECT'+''.join('%5d'%n for n in nums))
    save(out/'complex.pdb','\n'.join(lines+['END','']))


def copy_poses(results,dest,ids):
    src=results.parent/'inputs/receptor/protein.pdb'
    protein=src.read_text(encoding='ascii').splitlines()
    dest.mkdir()
    shutil.copyfile(src,dest/'protein.pdb')
    programs=defaultdict(list)
    for pid in ids:
        d=dest/pid
        shutil.copytree(results/'poses'/pid,d)
        preview(protein,d,d)
        programs['-'.join(pid.split('-')[:2])].append(pid)
    for group,members in programs.items():
        lines=['load protein.pdb, receptor','hide everything','show cartoon, receptor',
               'color gray80, receptor','set retain_order, 1']
        for i,pid in enumerate(members,1):
            lines+=['load '+pid+'/pose.sdf, pose_'+str(i),'show sticks, pose_'+str(i),
                    'color '+['teal','orange','slate','salmon','lime'][(i-1)%5]+', pose_'+str(i)+' and elem C']
        lines+=['select pocket, byres (receptor within 4 of pose_*)','show sticks, pocket',
                'hide sticks, hydro','zoom pose_*, 6','deselect']
        save(dest/(group+'.pml'),'\n'.join(lines)+'\n')


def handoff(results,meta,pids,confirmed,qm=None):
    current={r['id']:r for r in meta['poses'] if r['status']=='PASS'}
    def link(pid):
        require(pid in current,'Expected verified PASS pose '+str(pid))
        r=current[pid]
        info=read(results/'poses'/pid/'pose.json')
        return dict(pose_id=pid,ligand=r['ligand'],engine=r['engine'],pair=r['pair'],
             charge_status=r['charge_status'],job_sha256=info['job_sha256'],template_sha256=info['template_sha256'],
             sdf_sha256=info['sdf_sha256'],atoms_sha256=info['atoms_sha256'],folder='selected/'+pid)
    picks=[link(i) for i in pids]
    if confirmed:
        require(len(set(x['ligand'] for x in picks))==len(picks),'Choose only one MD pose per ligand')
    reference=link(qm) if qm else None
    if qm:
        job=read(results.parent/'inputs/jobs'/reference['pair']/'job.json')
        require(reference['ligand']==job['reference'],'Only the P1.1 reference can be the QM seed')
        reference['requires_new_job']=True
    return dict(dataset=sha(results/'dataset.json'),confirmed=confirmed,
                md=picks if confirmed else [],candidates=[] if confirmed else picks,qm=reference,
                optimized=False,md_started=False,qm_started=False)


def select_to(results,meta,o,name):
    from report import render
    validate(o,meta['names'])
    require(all(meta['selection'][k]==o[k] for k in GEOMETRY),'Geometry changed. Use collect --name NEW.')
    flat,top,energy,summary=rank_rows(meta,o)
    dest=results/name
    create(dest)
    for file,rows in [('all_poses',flat),('shortlist',top),('energy_top',energy)]:
        write_table(dest/(file+'.csv'),rows,('pose_id','ligand','engine','score_kcal_mol','rank'))
    write_table(dest/'summary.csv',summary,('ligand','engine'))
    save(dest/'selection.json',o)
    ids=[r['pose_id'] for r in top]
    copy_poses(results,dest/'selected',ids)
    save(dest/'handoff.json',handoff(results,meta,ids,False))
    render(dest,meta,o,flat,summary)
    print('Shortlist:',dest/'shortlist.csv',len(top),'candidates')


def offline(args):
    path=args.results.resolve()
    h=sha(path/'dataset.json')
    require(h==(path/'dataset.sha256').read_text().strip(),'Changed dataset')
    meta=read(path/'dataset.json')
    require(meta['plan_sha256']==sha(path.parent/'plan.json'),'Wrong batch')
    inputs(path.parent)
    verify_files(path,meta['files'])
    if args.action=='select':
        import yaml
        config(args.config)
        overrides=yaml.safe_load(args.config.read_text(encoding='utf-8-sig')).get('selection',{})
        o=dict(meta['selection'],**overrides)
        select_to(path,meta,o,args.name)
    else:
        picks=args.pose
        if args.choice:
            choice=read(args.choice)
            require(choice['dataset']==h and not picks,'Choose matching JSON or explicit pose IDs')
            picks=choice['poses']
        require(picks or args.qm,'Provide --pose, --choice or --qm')
        require(isinstance(picks,list) and all(isinstance(k,str) for k in picks)
                and len(picks)==len(set(picks)),'Select distinct pose IDs')
        entry=handoff(path,meta,picks,not args.preview,args.qm)
        dest=path/args.name
        create(dest)
        copy_poses(path,dest/'selected',list(dict.fromkeys(picks+([args.qm] if args.qm else []))))
        save(dest/'handoff.json',entry)
        print('Automatic selection:' if getattr(args,'automatic',False) else 'Manual selection:',
              dest/'handoff.json')
    return 0
