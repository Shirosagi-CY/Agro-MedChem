"""P1.4. Verified input snapshots, isolated batch searches and offline pose selection."""
from pathlib import Path
import argparse
import concurrent.futures as futures
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
import numpy as np
import yaml

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'p12'))
from ligands import load_bundle, sha, read, save, table, require, models, parse
from main import load_job
from p0 import atomic, claim, molecule_slot


def stamp():
    return datetime.now(timezone.utc).isoformat()


def digest(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True,allow_nan=False).encode()).hexdigest()


def integer(x):
    return type(x)==int and 0<x<2147483647


def config(path):
    defaults=yaml.safe_load((HERE/'defaults.yaml').read_text(encoding='utf8'))
    custom=yaml.safe_load(path.read_text(encoding='utf-8-sig'))
    def update(d,c):
        require(isinstance(c,dict),'Expected a YAML mapping')
        for k,v in c.items():
            require(k in d,'Unknown option '+str(k))
            if isinstance(d[k],dict) and k!='max_distance_A':
                update(d[k],v)
            else:
                d[k]=v
    update(defaults,custom)
    return defaults


def verify_files(folder,entries):
    for name,h in entries.items():
        p=(folder/name).resolve()
        require(folder.resolve() in p.parents and sha(p)==h,'File missing or changed: '+str(p))


def validated_engine(e,c):
    require(e=='vina' and c['enabled'] is True,'Enable Vina')
    seeds=c['seeds']
    require(isinstance(seeds,list) and seeds and all(map(integer,seeds)) and len(set(seeds))==len(seeds),'Invalid Vina seeds')
    for k in ('exhaustiveness','cpu','num_modes'):
        require(integer(c[k]),'Bad '+k)
    v=c['energy_range']
    require(type(v) in (int,float) and math.isfinite(v) and v>=0,'Bad energy_range')
    return seeds


def make_vina(c,seed,box):
    lines=['receptor = receptor.vina.pdbqt','ligand = ligand.pdbqt','seed = '+str(seed)]
    for group,key in [('center','center_A'),('size','vina_size_A')]:
        lines.extend(f'{group}_{axis} = {v}' for axis,v in zip('xyz',box[key]))
    lines.extend(f'{k} = {c[k]}' for k in ('exhaustiveness','num_modes','energy_range','cpu'))
    return '\n'.join(lines)+'\n'


def plan(c,exe):
    options=c['inputs']
    root=Path(options['receptor']).resolve()
    batch=Path(options['p12_batch']).resolve()
    manifest=read(root/'manifest.json')
    verify_files(root,manifest['files'])
    box=read(root/'box.json')
    sources={}
    def add(key,p):
        require(p.is_file(),'Missing '+str(p))
        sources[key]=p
    for file in ('manifest.json','box.json','protein.pdb','atom_map.csv'):
        add('receptor/'+file,root/file)
    schedule=c['scheduling']
    for name,v in schedule.items():
        require(integer(v) or (name=='retries_on_transient_failure' and v==0),'Invalid '+name)
    require(schedule['max_active_ligands']<=50 and schedule['max_processes']<=50,'Limit is 50')
    engines={}
    for engine,settings in c['engines'].items():
        require(type(settings['enabled'])==bool,'enabled must be boolean')
        if not settings['enabled']:
            continue
        seeds=validated_engine(engine,settings)
        cmd=shutil.which(exe[engine] or os.getenv('VINA_EXE') or 'vina')
        require(cmd,'Missing executable '+engine)
        engines[engine]=dict(executable=str(Path(cmd).resolve()),sha256=sha(Path(cmd)),seeds=seeds)
        add('receptor/vina/receptor.vina.pdbqt',root/'vina/receptor.vina.pdbqt')
        require(settings['cpu']<=schedule['cpu_budget'],'Vina CPU exceeds budget')
    require(engines,'No engines enabled')
    items=read(batch/'batch.json')['prepared']
    wanted=options.get('ligands') or [r['molecule'] for r in items]
    require(isinstance(wanted,list) and wanted and len(wanted)==len(set(wanted)),'Select distinct ligands')
    tasks=[]
    for i,name in enumerate(wanted,1):
        matches=[r for r in items if r['molecule']==name]
        require(len(matches)==1,'Ambiguous or missing ligand '+name)
        folder=(batch/matches[0]['folder']).resolve()
        require(batch in folder.parents,'Invalid P1.2 folder')
        pair=folder.parent.name
        job_path=Path(options['p11_root']).resolve()/pair
        job,mols=load_job(job_path)
        lid=f'L{i:03d}'
        for file in ['job.json','job.sha256']+[m['template'] for m in job['members']]:
            add('jobs/'+pair+'/'+file,job_path/file)
        for file in ('ligand.json','ligand.sha256','template.sdf','atom_map.csv'):
            add(lid+'/'+file,folder/file)
        for e,meta in engines.items():
            b,m,base=load_bundle(folder,e)
            member=job['members'][b['member_index']]
            require(b['molecule']==member['name']==name and sha(job_path/'job.json')==b['job_sha256']
                    and b['template_sha256']==member['sha256'],'P1.1/P1.2 identity mismatch')
            inv=np.argsort(member['mapping']['row_map'])+1
            require([a['reference_row'] for a in b['atoms']]==inv.tolist(),'Incorrect P1.1 charge index')
            ligand=b['engines'][e]['file']
            require(Path(ligand).name==ligand,'Invalid ligand filename')
            add(lid+'/'+ligand,folder/ligand)
            settings=c['engines'][e]
            for n,seed in enumerate(meta['seeds'],1):
                param=make_vina(settings,seed,box)
                tasks.append(dict(id=f'{lid}-{e}-{n:02d}',lid=lid,ligand=name,pair=pair,engine=e,seed=seed,
                    input=lid+'/'+ligand,cpu=settings.get('cpu',1),parameters=param,
                    limit=settings['num_modes']))
    hashes={k:sha(v) for k,v in sources.items()}
    tasks.sort(key=lambda t:t['id'])
    blueprint=dict(receptor=options['receptor_id'],tasks=tasks,engines=engines,inputs=hashes)
    return blueprint,sources


def raw_models(folder,t):
    engine=t['engine']
    require(engine=='vina','Expected Vina batch')
    path=folder/'out.pdbqt'
    blocks=models(path.read_text(encoding='utf8',errors='replace'),engine)
    log=(folder/'vina.log').read_text(errors='replace')
    used=re.findall(r'(?:Using random seed: |Performing docking \(random seed: )(-?\d+)',log)
    complete='Writing output ... done' in log or ('Performing docking (random seed:' in log and 'affinity' in log)
    require(complete and used==[str(t['seed'])] and 0<len(blocks)<=t['limit'],'Wrong or incomplete Vina run')
    return blocks,path


def verified(root,t):
    td=root/'raw'/t['id']
    rec=read(td/'status.json')
    require(rec['task_hash']==digest(t) and rec['status']=='PASS','Incomplete task '+t['id'])
    require(re.fullmatch('attempt-[0-9]+',rec['attempt']),'Invalid result directory')
    result=td/rec['attempt']
    needed={'vina.txt','out.pdbqt','vina.log'}
    require(needed<=set(rec['files']) and rec.get('returncode')==0,'Missing verified outputs')
    verify_files(result,rec['files'])
    require((result/'vina.txt').read_text()==t['parameters'],
            'Unexpected parameter file')
    return result


def launch(root,plan,t,retries):
    td=root/'raw'/t['id']
    td.mkdir(exist_ok=True,parents=True)
    if (td/'status.json').exists():
        try:
            verified(root,t)
            print('verified',t['id'],flush=True)
            return True
        except (ValueError,OSError,KeyError):
            pass
    exe=plan['engines'][t['engine']]['executable']
    pname='vina.txt'
    cmd=[exe,'--config',pname,'--out','out.pdbqt']
    for turn in range(retries+1):
        idx=1
        while (td/f'attempt-{idx}').exists():
            idx+=1
        out=td/f'attempt-{idx}'
        out.mkdir()
        rec=dict(task_hash=digest(t),attempt=out.name,started=stamp(),command=cmd,status='RUNNING')
        atomic(td/'status.json',rec)
        print(rec['started'],t['id'],'RUNNING',flush=True)
        try:
            save(out/pname,t['parameters'])
            with molecule_slot(),tempfile.TemporaryDirectory(prefix='agro_dock_') as tmp:
                wd=Path(tmp)
                require(sha(Path(exe))==plan['engines'][t['engine']]['sha256'],'Executable changed')
                shutil.copyfile(out/pname,wd/pname)
                shutil.copyfile(root/'inputs'/t['input'],wd/'ligand.pdbqt')
                require(sha(wd/'ligand.pdbqt')==plan['inputs'][t['input']],'Ligand changed')
                inputs=root/'inputs/receptor'/t['engine']
                shutil.copyfile(inputs/'receptor.vina.pdbqt',wd/'receptor.vina.pdbqt')
                for p in wd.glob('receptor.*'):
                    require(sha(p)==plan['inputs']['receptor/'+t['engine']+'/'+p.name],'Receptor changed')
                with (out/'console.log').open('xb') as fp:
                    run=subprocess.run(cmd,cwd=wd,stdin=subprocess.DEVNULL,stdout=fp,stderr=subprocess.STDOUT)
                rec['returncode']=run.returncode
                shutil.copyfile(out/'console.log',out/'vina.log')
                if (wd/'out.pdbqt').exists():
                    shutil.copyfile(wd/'out.pdbqt',out/'out.pdbqt')
                require(not run.returncode,'Engine failed, see console.log')
            blocks,_=raw_models(out,t)
            rec.update(status='PASS',count=len(blocks),files={p.name:sha(p) for p in out.iterdir() if p.is_file()})
        except Exception as exc:
            rec.update(status='ERROR',error=str(exc))
            again=isinstance(exc,OSError) and turn<retries
        rec['finished']=stamp()
        atomic(out/'record.json',rec)
        atomic(td/'status.json',rec)
        print(rec['finished'],t['id'],rec['status'],rec.get('error',rec.get('count')),flush=True)
        if rec['status']=='PASS':
            return True
        if not again:
            return False


def dispatch(root,plan,s):
    queue=plan['tasks'][:]
    active={}
    failed=[]
    with futures.ThreadPoolExecutor(s['max_processes']) as pool:
        while queue or active:
            for t in queue[:]:
                if len(active)>=s['max_processes']:
                    break
                if t['cpu']+sum(j['cpu'] for j in active.values())>s['cpu_budget']:
                    continue
                if len({j['lid'] for j in active.values()}|{t['lid']})>s['max_active_ligands']:
                    continue
                queue.remove(t)
                active[pool.submit(launch,root,plan,t,s['retries_on_transient_failure'])]=t
            require(active,'No task fits scheduler')
            for future in futures.wait(active,return_when=futures.FIRST_COMPLETED)[0]:
                item=active.pop(future)
                if not future.result():
                    failed.append(item['id'])
    atomic(root/'completion.json',dict(finished=stamp(),failed=failed))
    return int(bool(failed))


def prepare(args):
    c=config(args.config)
    spec,sources=plan(c,dict(vina=args.vina))
    from spatial import Pocket
    from analysis import validate
    validate(c['selection'],Pocket(sources['receptor/atom_map.csv'].parent).names)
    root=args.out
    if root.exists():
        require(args.resume and read(root/'plan.json')==spec and
                sha(root/'plan.json')==(root/'plan.sha256').read_text().strip(),
                'Use new output or --resume with identical inputs')
        verify_files(root/'inputs',spec['inputs'])
    else:
        root.mkdir(parents=True)
        save(root/'.agro-medchem-run.json',dict(stage='P1.4'))
        for key,src in sources.items():
            dest=root/'inputs'/key
            dest.parent.mkdir(exist_ok=True,parents=True)
            shutil.copyfile(src,dest)
        verify_files(root/'inputs',spec['inputs'])
        save(root/'plan.json',spec)
        save(root/'plan.sha256',sha(root/'plan.json'))
        save(root/'settings.yaml',yaml.safe_dump(c,sort_keys=False,allow_unicode=True))
        table(root/'tasks.csv',[{k:v for k,v in t.items() if k!='parameters'} for t in spec['tasks']])
    print(len(spec['tasks']),'tasks. Upper bound',sum(t['limit'] for t in spec['tasks']),flush=True)
    if args.action=='plan':
        return 0
    with claim(root/'.run.lock') as acquired:
        require(acquired,'Batch already in use')
        return dispatch(root,spec,c['scheduling'])


def cli():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest='action',required=True)
    for stage in ('plan','run'):
        parser=sub.add_parser(stage)
        parser.add_argument('--config',type=Path,required=True)
        parser.add_argument('--out',type=Path,required=True)
        parser.add_argument('--vina')
        parser.add_argument('--resume',action='store_true')
    for stage in ('collect','select','export'):
        parser=sub.add_parser(stage)
        parser.add_argument('--name',default={'collect':'results','select':'custom','export':None}[stage])
        if stage=='collect':
            parser.add_argument('--batch',type=Path,required=True)
            parser.add_argument('--analysis',action='append',default=[],metavar='PAIR=PATH')
        else:
            parser.add_argument('--results',type=Path,required=True)
        if stage=='export':
            parser.add_argument('--preview',action='store_true',help='Keep as unconfirmed candidates without MD picks')
            parser.add_argument('--pose',action='append',default=[])
            parser.add_argument('--choice',type=Path)
            parser.add_argument('--qm')
        else:
            parser.add_argument('--config',type=Path,required=stage=='select')
    args=p.parse_args()
    try:
        if args.action not in ('plan','run'):
            if args.action=='export' and args.name is None:
                args.name='preview' if args.preview else 'confirmed'
            require(re.fullmatch('[a-zA-Z0-9_][a-zA-Z0-9_.-]*',args.name),'Use a new simple directory name')
            from analysis import collect, offline
            return collect(args) if args.action=='collect' else offline(args)
        return prepare(args)
    except (ValueError,KeyError,OSError,RuntimeError,TypeError,IndexError,ImportError,yaml.YAMLError) as exc:
        print('REVIEW:',exc,file=sys.stderr)
        return 1


if __name__=='__main__':
    sys.modules['dock']=sys.modules[__name__]
    sys.exit(cli())
