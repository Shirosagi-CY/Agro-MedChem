"""P2.7.2. 3ABV BCD production preparation and hardware checks. Never starts or queues a simulation."""
from argparse import ArgumentParser
import sys,gzip,tempfile,time,copy
import numpy as np
from pathlib import Path
import production as prod,source271 as src,protocol271 as protocol
import build262 as build,checkpoint262 as cp,static243 as ev,static251 as chk
import minimize,gpu272 as gpu
from poses import csvrows
from mw import save,read,sha,require,table

SCHEMA='agro-3abv-production-readiness-272-1'
FLAGS=dict(queued=False,gaussian=False,mdrun=False,steps_executed=0,permit_execution=False,
           simulation_ready=False,actual_restart=False,production_ready=False)


def preview_pair(a,base,plan,c,timing,rows):
    n=c.name
    gate=read(base/'upstream.json')
    e=gate['endpoint']
    stat=read(base/'checks.json')
    phase=plan['terminal']
    start,last,dt=build.times(plan['protocol'],phase)
    label=gzip.decompress((base/'start.g96.gz').read_bytes())
    require(src.end.fingerprint(label)==e['test_g96_sha256'] and
            sha(base/'index.ndx')==gate['source']['index']==sha(c.folder/'index.ndx') and
            sha(base/'system-map.csv.gz')==gate['source']['system_map'] and
            sha(a.prepared/'charge-map.csv')==stat['ligand_mapping_sha256']==gate['source']['charge_map'],
            'Wrong source, index or charge ledger')
    text=ev.archive(base/'checkpoint-dump.txt.gz')
    state,info=cp.parse(text,len(c.ref),n,phase+'-END264',start,last,dt,'handoff',True)
    require(not info['outputs'] and info['x_sha256']==e['printed_X_sha256'] and
            info['v_sha256']==e['printed_V_sha256'],'Synthetic checkpoint mismatch')
    local=copy.copy(c)
    local.box=np.array(e['box_nm'])*10
    raw=label.decode('ascii')
    require(raw.startswith('TITLE\nSYNTHETIC P264 '+n+' '+phase+' '+str(last)+' TEST ONLY\n'),
            'Wrong member or stage in test G96')
    x=src.end.fr.g96(raw,local)/10
    cp.compare(x,state[0],'preview coordinates')
    cp.compare(local.box/10,state[2],'preview box')
    require(build.identity(c,x,local.box/10)==build.identity(c,state[0],state[2])==e['identity'],
            'G96/CPT hydrogen or stereochemistry mismatch')
    cfg=protocol.configure(plan['protocol'],phase,timing)
    ctx=src.hand.origin(a,c.p,cfg,plan['seeds'],None)
    params=protocol.parameters(ctx,timing)
    prod.proof(c,stat,e,timing,params)
    # Recheck the archived grompp output without writing any simulation inputs.
    dumped=ev.archive(base/'dump.txt.gz')
    parts=ev.blocks(dumped)
    build.audit.method((base/'effective.mdp').read_text('utf8'),parts[0],params,state_input=True)
    ff=chk.functions(parts[0])
    require(build.audit.common(parts,ff)==ctx.baseline['other'] and
            build.audit.membership(parts[-1],ctx.groups)==stat['thermostat'] and
            len(build.audit.conversion(parts,ff,ctx.baseline['bonds'],c.sol))==len(c.hrows) and
            not any(v.startswith('POSRES,') for v in ff),'Topology mismatch')
    xyz,v,cell=[chk.vectors(parts[-1],key,size) for key,size in [('x',len(x)),('v',len(x)),('box',3)]]
    require(cp.digest(xyz)==info['x_sha256'] and cp.digest(v)==info['v_sha256'] and
            state[2].tolist()==cell.tolist()==stat['box_nm'],'CPT/TPR states differ')
    refs=csvrows(base/'ligand-readback.csv')
    require(len(refs)==len(rows) and all(all(r[k]==r2[k] for k in r2 if k in r) and
        int(r2['production_row'])==i and r2['production_reference_row']==r['reference_row'] and
        float(r2['compiled_A_e'])==float(r2['compiled_B_e'])==0 and r2['source']=='ZERO_PLACEHOLDER'
        for i,(r,r2) in enumerate(zip(rows,refs),1)),'Unexpected ligand readback')
    ev.charge_readback(parts[4],[prod.Decimal(0)]*len(rows))
    return dict(terminal_step=last,terminal_ps=round(last*dt,9),checked_atoms=len(x),
                hydrogen_constraints=stat['h_constraints'],orientations=stat['orientation_count'],
                c13=stat['cip']['13'],c9_sign=stat['c9_sign'],coordinate_digest=info['x_sha256'],
                velocity_digest=info['v_sha256'])


def inspect_preview(a,folder,context):
    old=src.sealed(folder)
    plan=read(folder/'plan.json')
    require(old['schema']==prod.SCHEMA and old['mode']==plan['mode']=='SYNTHETIC' and old['plan']==plan
            and not any(old[k] or plan[k] for k in ('permit_execution','formal_tpr','compiled_steps','mdrun','queued'))
            and all(plan['inputs'][k]==v for k,v in context.hashes.items())
            and tuple(plan['members'])==src.hand.NAMES,'Invalid preview lineage')
    route=plan['route']
    cfg=plan['protocol']
    require((route=='simple' and cfg==src.short.protocol()) or
            (route=='standard' and cfg==src.pt.validate(cfg)),'Unexpected route or protocol')
    phases=src.short.PHASES if route=='simple' else src.pt.PHASES
    timing=protocol.schedule(cfg,phases[-1],plan['options'])
    require(timing==plan['schedule'] and phases[-1]==plan['terminal'],'Wrong production timing')
    src.hand.validate_seeds(plan['seeds'])
    rows=[]
    work=[]
    for n,c in context.systems.items():
        base=folder/n
        result=read(base/'result.json')
        gate=read(base/'upstream.json')
        status=src.check_gate(gate,n,phases,plan['batch'],timing)
        upstream=plan['members'][n]
        ok=status=='PASS'
        require(sha(base/'upstream.json')==upstream['handoff_sha256']==result['handoff_sha256']
            and gate['source']['atom_map']==sha(base/'atoms.csv') and gate['source']['seeds']==plan['seeds'][n]
            and gate['source']['preparation']==context.hashes['prepared']
            and gate['source']['original_pose']==sha(c.p['source']/'pose.sdf')
            and result['member']==n and result['phase']==phases[-1] and result['mode']=='SYNTHETIC'
            and status==upstream['upstream']==result['upstream'] and result['reasons']==upstream['reasons']
            and result['status']==old['members'][n]==('TEST_PASS' if ok else 'BLOCKED')
            and result['compiled']==upstream['eligible_for_preview']==ok
            and not any(result[k] for k in ('production_ready','permit_execution','mdrun','steps_executed','compiled_steps')),
            'Inconsistent member status or handoff')
        atoms=src.mapping(c,base)
        pair={}
        if ok:
            pair=preview_pair(a,base,plan,c,timing,atoms)
            work.append((len(c.ref),timing['xtc_intervals']+1))
        else:
            require({p.name for p in base.iterdir()}=={'upstream.json','atoms.csv','result.json'},
                    'Unexpected files for blocked member')
        rows.append(dict(archive=folder.name,route=route,case=plan['case'],member=n,upstream=status,
            result=result['status'],reasons=' | '.join(result['reasons']),phase=phases[-1],
            H28=int(atoms[27]['system_row']),H29=int(atoms[28]['system_row']),C9=int(atoms[8]['system_row']),
            H28_reference=int(atoms[27]['reference_row']),H29_reference=int(atoms[28]['reference_row']),
            formal_tpr=False,production_ready=False,**pair))
        print(folder.name,n,status,result['status'],flush=True)
    require(old['compiled_members']==len(work) and src.sealed(folder)==old,'Preview changed')
    return dict(archive=folder.name,sha256=sha(folder/'manifest.json'),timing=timing,rows=rows),work


def hardware(a,root,work):
    device=gpu.detect(a)
    plan=gpu.plan(a,device,root,work)
    save(root/'device.json',device)
    save(root/'resources.json',plan)
    print(plan['recommendation'],plan['gpu_evidence'],plan['blockers'],flush=True)
    return plan


def preview(a,root):
    context=src.short.inputs(a)
    files=[]
    budget=[]
    require(len(set(x.name for x in a.checked))==len(a.checked),'Repeated archive name')
    for folder in a.checked:
        info,work=inspect_preview(a,folder,context)
        files.append(info)
        # Archives are alternative cases, not additional replicas.
        if sum(n*m for n,m in work)>sum(n*m for n,m in budget):
            budget=work
    resources=hardware(a,root,budget)
    rows=[r for item in files for r in item['rows']]
    fields=dict.fromkeys([k for r in rows for k in r],'')
    table(root/'summary.csv',[dict(fields,**r) for r in rows])
    table(root/'atoms.csv',[r for c in context.systems.values() for r in c.rows])
    return dict(mode='SYNTHETIC',sources=files,formal_tpr=False,may_prepare_production=False,
                recommendation=resources['recommendation'],inputs=context.hashes,blockers=context.prepared['blockers']+
                ['SYNTHETIC_INPUT','ACCEPTED_REAL_EM3_AND_EQUILIBRATION_REQUIRED'])


def verify(root):
    report=src.sealed(root)
    require(report['schema']==SCHEMA and all(report[k]==v for k,v in FLAGS.items())
        and report['mode'] in ('PROBE','SYNTHETIC','IMPORTED','PREPARED')
        and not (root/'.worker.lock').exists(),'Invalid P2.7.2 archive')
    mode=report['mode']
    if mode!='IMPORTED':
        device=read(root/'device.json')
        resources=read(root/'resources.json')
        require(not device['runtime_verified'] and not device['kernels_launched'] and
                not resources['executed'] and not resources['queued'] and
                report['recommendation']==resources['recommendation'],'Unexpected execution evidence')
    if mode=='SYNTHETIC':
        rows=[dict(r) for s in report['sources'] for r in s['rows']]
        tab=csvrows(root/'summary.csv')
        require(len(rows)==len(tab) and all(all(str(r.get(k,''))==v for k,v in t.items())
                for r,t in zip(rows,tab)) and not report['may_prepare_production'],'Wrong synthetic summary')
    if mode in ('IMPORTED','PREPARED'):
        import formal272
        formal272.verify(root,report)
    else:
        require(not report['formal_tpr'] and not any(f.suffix.lower() in
            ('.tpr','.cpt','.edr','.xtc','.g96','.trr','.mdp') for f in root.rglob('*')),'Binary in preview')
    return report


def parser():
    cli=ArgumentParser(description=__doc__,allow_abbrev=False)
    sub=cli.add_subparsers(dest='action',required=True)
    for action in ('probe','preview','verify','import','prepare'):
        p=sub.add_parser(action,allow_abbrev=False)
        if action=='verify':
            p.add_argument('--check',type=Path,required=True)
            continue
        p.add_argument('--out',type=Path,required=True)
        if action!='import':
            gpu.options(p)
        else:
            p.add_argument('--gmx')
        if action=='preview':
            for k in src.short.INPUTS:
                p.add_argument('--'+k,type=Path,required=True)
            p.add_argument('--checked',action='append',type=Path,required=True)
        if action in ('import','prepare'):
            p.add_argument('--inputs',type=Path,required=True)
            p.add_argument('--gmxlib',type=Path)
            p.add_argument('--amber-home',type=Path)
        if action=='prepare':
            p.add_argument('--accepted',type=Path,required=True)
            for k in protocol.DEFAULTS:
                p.add_argument('--'+k.replace('_','-'),action=prod.Once)
            for k in ('config','mdp'):
                p.add_argument('--'+k,type=Path,action=prod.Once)
    return cli


def run(a):
    if a.action=='verify':
        report=verify(a.check)
    else:
        out=a.out.resolve()
        require(not out.exists() and not a.out.is_symlink(),'Use a fresh output directory')
        inputs=[v for k,v in vars(a).items() if k!='out' and isinstance(v,Path)]+getattr(a,'checked',[])
        require(all(p.resolve() not in out.parents for p in inputs),'Do not write inside an input archive')
        out.parent.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=str(out.parent),prefix='p272_') as d:
            root=Path(d)/'new'
            root.mkdir()
            if a.action=='probe':
                advice=hardware(a,root,[])
                record=dict(mode='PROBE',formal_tpr=False,recommendation=advice['recommendation'])
            elif a.action=='preview':
                record=preview(a,root)
            else:
                import formal272
                record=formal272.process(a,root,hardware)
            minimize.publish(root,dict(record,schema=SCHEMA,**FLAGS))
            report=verify(root)
            for i in range(9):
                require(not out.exists() and not out.is_symlink(),'Output destination already exists')
                try:
                    root.rename(out)
                    break
                except OSError as exc:
                    if getattr(exc,'winerror',None) not in (5,32) or i==8:
                        raise
                    time.sleep(.05*2**i)
    print('P2.7.2',a.action,report['mode'],'| archive checked | no execution or queue')
    if a.action!='verify' and (report.get('recommendation')=='HOLD' or
            (report['mode']=='IMPORTED' and not report['may_prepare_production'])):
        return 2
    return 0


if __name__=='__main__':
    try:
        sys.exit(run(parser().parse_args()))
    except Exception as exc:
        sys.exit('P2.7.2 REVIEW: '+str(exc))
