"""P2.7.1. 3ABV BCD synthetic handoff and zero-step production input checks only."""
from argparse import ArgumentParser,Action
from pathlib import Path
import json,sys,tempfile,shutil,re
from decimal import Decimal
import source271 as src,protocol271 as protocol,build262 as build,static243 as ev
import minimize,prepare,equilibrate as eq
from mw import require,read,sha

SCHEMA='agro-3abv-production-static-271-1'


class Once(Action):
    def __call__(self,parser,namespace,values,option_string=None):
        if getattr(namespace,self.dest,None) is not None:
            parser.error('Repeated option '+option_string)
        setattr(namespace,self.dest,values)


def proof(c,stat,endpoint,timing,clock):
    require(stat['nsteps']==stat['steps_executed']==0 and stat['phase']=='PROD' and
        stat['source']=='TEST_CPT' and stat['gen_vel']=='no' and stat['gen_seed'] is None and
        stat['continuation']=='yes' and stat['init_step']==endpoint['step']==timing['initial_step'] and
        stat['planned_last_step']==timing['target_step'] and stat['dt_ps']==timing['dt_ps'] and
        clock['ld-seed']==stat['ld_seed'],'Unexpected production clock or velocity generation')
    require(not any(stat['position_restraints'].values()) and stat['import_rows']==len(c.ref)
        and stat['h_constraints']==len(c.hrows)==stat['parents'] and
        stat['thermostat']=={'Protein_LIG':c.n,'Water_and_ions':len(c.ref)-c.n}
        and stat['ligand_charge_source']=='ZERO_PLACEHOLDER','Unexpected restraints, charge or group')
    require(stat['compiled_x_sha256']==endpoint['printed_X_sha256'] and
            stat['compiled_v_sha256']==endpoint['printed_V_sha256'],'CPT and TPR printed state differ')
    ident=endpoint['identity']
    require(all(stat[key]==val for key,val in ident.items()) and stat['c9_sign']==-1
        and stat['cip']=={'13':c.name[0]} and stat['orientation_count']==len(c.centers),
        'Hydrogen, hand or orientation changed in compiled state')


def ledger(c,rows,state,compiled,folder,verify):
    """Keep member order. Attach reference IDs only, never apply the mirror map twice."""
    parts=ev.blocks(ev.archive(folder/'dump.txt.gz'))
    charges=ev.charge_readback(parts[4],[Decimal('0')]*len(rows))
    out=[]
    for i,(r,q) in enumerate(zip(rows,charges)):
        j=int(c.ids[i])
        values={k:r[k] for k in ('molecule','pose_id','atom','element','member_row','itp_row','system_row',
                   'dump_index','parent_row','parent_system','reference_row','reference_parent','resp2_e')}
        out.append(dict(values,production_row=i+1,production_reference_row=r['reference_row'],
            source='ZERO_PLACEHOLDER',compiled_A_e=q['q_e'],compiled_B_e=q['qB_e'],
            dx_max_nm=float(max(abs(compiled[0][j]-state[0][j]))),
            dv_max_nm_ps=float(max(abs(compiled[1][j]-state[1][j])))))
    eq.emit(folder,'ligand-readback.csv',out,verify)
    return out


def member(a,plan,c,folder,tools,verify):
    n=c.name
    decision=plan['members'][n]
    result=dict(member=n,phase=plan['terminal'],upstream=decision['upstream'],mode='SYNTHETIC',
        handoff_sha256=decision['handoff_sha256'],reasons=decision['reasons'],blockers=decision['blockers'],
        production_ready=False,permit_execution=False,mdrun=False,compiled_steps=0,steps_executed=0)
    if not verify:
        folder.mkdir()
    rows=src.mapping(c,a.audit/n)
    eq.copy(a.audit/n/'handoff.json',folder/'upstream.json',verify)
    eq.copy(a.audit/n/'atoms.csv',folder/'atoms.csv',verify)
    if not decision['eligible_for_preview']:
        result.update(status='BLOCKED',compiled=False)
        require({p.name for p in folder.iterdir()}<=set(['upstream.json','atoms.csv','result.json']),
                'Blocked member cannot have production inputs')
    else:
        state,data,label,e=src.endpoint(a,c,plan,folder,tools,verify)
        timing=plan['schedule']
        cfg=protocol.configure(plan['protocol'],plan['terminal'],timing)
        ctx=src.hand.origin(a,c.p,cfg,plan['seeds'],tools)
        ctx.start=label
        require(ctx.synthetic and sha(ctx.c.folder/'index.ndx')==sha(a.repaired/n/'index.ndx') and
            sha(a.audit/n/'index.ndx')==sha(ctx.c.folder/'index.ndx'),'Changed index or non-preview input')
        params=protocol.parameters(ctx,timing)
        eq.emit(folder,'production.mdp.in',protocol.design(params,timing),verify)
        bounds=(timing['initial_step'],timing['target_step'],timing['dt_ps'])
        stat,compiled=build.assess_stage(ctx,'PROD',folder,state,data,verify,params,bounds)
        proof(c,stat,e,timing,params)
        checkpoint_box=build.chk.vectors(ev.archive(folder/'checkpoint-dump.txt.gz'),'box',3)
        require(stat['box_nm']==checkpoint_box.tolist(),'CPT and TPR printed box differ')
        # Confirm every single clock field exactly, including large cumulative counters.
        head=ev.archive(folder/'dump.txt.gz').partition('topology:')[0]
        for key in ('nsteps','init-step','ld-seed',*timing['intervals_steps']):
            require(re.findall(r'(?m)^\s*'+key+r'\s*=\s*(-?\d+)\s*$',head)==[str(params[key])],
                    'Incorrect exact TPR field '+key)
        effective=protocol.base.pairs((folder/'effective.mdp').read_text('utf8'))
        require(not effective.get('compressed-x-grps') and effective['define']=='-DAGRO_P24_PREVIEW',
                'Subset output or uncovered input')
        mapped=ledger(c,rows,state,compiled,folder,verify)
        eq.copy(a.audit/n/'index.ndx',folder/'index.ndx',verify)
        eq.copy(a.audit/n/'system-map.csv.gz',folder/'system-map.csv.gz',verify)
        result.update(status='TEST_PASS',compiled=True,terminal_step=e['step'],terminal_time_ps=e['time_ps'],
            planned_steps=timing['planned_steps'],planned_final_step=timing['target_step'],
            planned_final_time_ps=timing['target_time_ps'],checkpoint_recreated=True,restartable=False,
            real_checkpoint=None,real_coordinates=None,physical_equilibration=False,
            test_g96_sha256=e['test_g96_sha256'],test_cpt_sha256=e['temporary_cpt_sha256'],
            velocity_source=e['velocity_source'],identity=e['identity'],checked_atoms=len(c.ref),
            h_constraints=stat['h_constraints'],charge_source=stat['ligand_charge_source'],
            exact_H28_H29=mapped[27:29],position_restraints=sum(stat['position_restraints'].values()),
            max_delta_x_nm=stat['max_dump_delta_x_nm'],max_delta_v_nm_ps=stat['max_dump_delta_v_nm_ps'],
            max_delta_box_nm=stat['max_dump_delta_box_nm'],
            source_x_sha256=e['printed_X_sha256'],compiled_x_sha256=stat['compiled_x_sha256'],
            source_v_sha256=e['printed_V_sha256'],compiled_v_sha256=stat['compiled_v_sha256'])
    eq.emit(folder,'result.json',result,verify)
    print(n,decision['upstream'],'->',result['status'],'0 steps | production disabled',flush=True)
    return result


def summary(result):
    keys=('member','phase','upstream','status','compiled','terminal_step','terminal_time_ps','planned_steps',
          'planned_final_step','planned_final_time_ps','compiled_steps','steps_executed','checked_atoms',
          'h_constraints','position_restraints','max_delta_x_nm','max_delta_v_nm_ps','max_delta_box_nm',
          'charge_source','production_ready')
    return dict({k:result.get(k,'') for k in keys},reasons=' | '.join(result['reasons']))


def process(a,folder,verify=False):
    old=src.sealed(folder) if verify else None
    if verify:
        require(old['schema']==SCHEMA and old['mode']=='SYNTHETIC','Wrong production preview')
    plan=src.sources(a,old['plan']['options'] if verify else None)
    print('Replaying sealed',plan['route'],'equilibration audit...',flush=True)
    ctx=src.replay(a,plan)
    if not verify:
        folder.mkdir()
    eq.emit(folder,'plan.json',plan,verify)
    for fname in ('ligand-map.csv','hydrogens.csv','alignment.ndx'):
        eq.copy(a.audit/fname,folder/fname,verify)
    tools=None if verify or not any(x['eligible_for_preview'] for x in plan['members'].values()) else prepare.tools(a)
    results={name:member(a,plan,c,folder/name,tools,verify) for name,c in ctx.systems.items()}
    eq.emit(folder,'summary.csv',[summary(x) for x in results.values()],verify)
    passed=[x for x in results.values() if x['compiled']]
    status='TEST_PASS' if len(passed)==len(results) else ('PARTIAL' if passed else 'BLOCKED')
    require(not any(p.suffix.lower() in ('.tpr','.cpt','.trr','.xtc','.edr','.chk') for p in folder.rglob('*')),
            'Unexpected binary output')
    record=dict(schema=SCHEMA,mode='SYNTHETIC',status=status,plan=plan,compiled_members=len(passed),
        members={k:v['status'] for k,v in results.items()},formal_tpr=False,compiled_steps=0,
        permit_execution=False,**src.watch.FLAGS)
    require(src.sources(a,plan['options'])==plan,'Upstream changed during preview')
    if verify:
        require(dict(record,files=old['files'])==old==src.sealed(folder),'Archived preview differs')
    else:
        minimize.publish(folder,record)
    return status


def parser():
    cli=ArgumentParser(description=__doc__,allow_abbrev=False)
    sub=cli.add_subparsers(dest='action',required=True)
    for verb in ('plan','preview','verify'):
        p=sub.add_parser(verb,allow_abbrev=False)
        for k in (*src.relay.INPUTS,'batch','audit','paused'):
            p.add_argument('--'+k,type=Path,action=Once,required=k not in ('states','templates','paused'))
        if verb!='verify':
            for k,d in protocol.DEFAULTS.items():
                p.add_argument('--'+k.replace('_','-'),action=Once,help='default '+str(d))
            p.add_argument('--config',type=Path,action=Once,help='Production schedule YAML')
            p.add_argument('--mdp',type=Path,action=Once,help='Output schedule excerpt only')
        if verb=='preview':
            p.add_argument('--out',required=True,type=Path,action=Once)
            p.add_argument('--gmx',action=Once)
            p.add_argument('--gmxlib',type=Path,action=Once)
        if verb=='verify':
            p.add_argument('--check',required=True,type=Path,action=Once)
    return cli


def run(a):
    if a.action=='plan':
        print(json.dumps(src.sources(a),indent=2))
        return 0
    if a.action=='verify':
        status=process(a,a.check,True)
    else:
        out=src.short.new_dir(a)
        out.parent.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=str(out.parent),prefix='stage271_') as tmp:
            folder=Path(tmp)/'preview'
            status=process(a,folder)
            require(not out.exists() and not out.is_symlink(),'Output already exists')
            try:
                folder.rename(out)
            except OSError as exc:
                if getattr(exc,'winerror',None) not in (5,32):
                    raise
                shutil.copytree(folder,out)
                require(src.sealed(out)==src.sealed(folder),'Published output differs')
    print('P2.7.1',a.action,status,'| zero steps | no production permission')
    return 0 if a.action=='verify' or status=='TEST_PASS' else 2


if __name__=='__main__':
    try:
        sys.exit(run(parser().parse_args()))
    except Exception as exc:
        sys.exit('P2.7.1 REVIEW: '+str(exc))
