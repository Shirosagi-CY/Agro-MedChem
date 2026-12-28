"""Bind the monitored series to a sealed P2.6.2 test pair. Never accepts formal input."""
import io,csv,hashlib
from types import SimpleNamespace
import numpy as np
import minimize,protocol261 as pt,build262 as build,handoff262 as hand,checkpoint262 as cp
import static243 as ev,static251 as chk,structure263 as geom,series263 as stream,frame253 as fr
from mw import require,sha,read,scratch
from poses import load_poses,csvrows

INPUTS=('states','templates','prepared','stages','repaired','dry','job')
NAMES=hand.NAMES


def attest(a):
    return {k:sha(getattr(a,k)/('job.json' if k=='job' else 'manifest.json')) for k in INPUTS}


def inputs(a,keys):
    hashes=attest(a)
    for k in INPUTS:
        d=getattr(a,k)
        require(not d.is_symlink() and d.is_dir(),'Missing or linked archive '+k)
    states,tpl,prepared,stages,repaired,dry=[minimize.verify_files(getattr(a,k)) for k in INPUTS[:-1]]
    require(states['schema']==hand.SCHEMA and states['mode']=='SYNTHETIC' and states['test']=='PASS'
        and states['checkpoint_readback_test'] and states['restart_preflight_test']
        and not any(states[k] for k in ['mdrun','gaussian','steps_executed','queued','formal_tpr',
              'physical_em3','simulation_ready','actual_restart']),'Only P2.6.2 synthetic preview is accepted')
    require(tpl['static_only'] and tpl['static']=='PASS' and prepared['mode']=='preview' and
        not prepared['formal_topology'] and states['templates_sha256']==hashes['templates'] and
        tpl['prepared_sha256']==hashes['prepared'] and tpl['stages_sha256']==prepared['stages_sha256']==hashes['stages']
        and tpl['repaired_sha256']==stages['repaired_sha256']==hashes['repaired'] and
        repaired['inputs']==dry['inputs']==stages['inputs'] and dry['inputs']['job_sha256']==hashes['job'],
        'Mismatched preparation, charge or coordinate lineage')
    cfg=pt.validate(read(a.states/'protocol.json'))
    require(cfg==tpl['protocol'] and tuple(states['members'])==NAMES and
            read(a.states/'seeds.json')==states['seeds'],'Protocol or seed binding changed')
    hand.validate_seeds(states['seeds'])
    for k in ('ligand-map.csv','hydrogens.csv'):
        require(sha(a.states/k)==sha(a.templates/k),'Changed atom mapping')
    mapped=csvrows(a.states/'ligand-map.csv')
    require([r for r in mapped if r['element']=='H']==csvrows(a.states/'hydrogens.csv'),
            'Hydrogen file differs from parent map')
    poses,_=load_poses(a.job)
    require(tuple(poses)==NAMES and len(mapped)==84,'Expected the two confirmed Pyd molecules')
    ctx=SimpleNamespace(a=a,cfg=cfg,states=states,hashes=hashes,systems={},bindings={})
    for name,p in poses.items():
        c=geom.setup(fr.System(a,p),repaired['box']['translation_nm'],keys)
        ctx.systems[name]=c
        require(sha(c.folder/'original-pose.sdf')==sha(p['source']/'pose.sdf') and
                sha(c.folder/'original-atoms.csv')==sha(p['source']/'atoms.csv'),'Original pose changed')
        refs=[int(r['reference_row']) for r in c.rows]
        member=[r for r in mapped if r['molecule']==name]
        require(len(member)==len(c.ids)==42 and len(set(refs))==42 and
                refs[27:29]==([28,29] if name=='R-Pyd' else [29,28]),'Ligand permutation')
        for i,(r,pose,charge) in enumerate(zip(member,p['rows'],c.rows)):
            require(all(r[k]==charge[k] for k in ('atom','member_row','pose_id','element','itp_row',
                'dump_index','system_row','reference_row','parent_system','parent_row','resp2_e'))
                and int(r['reference_row'])==pose['reference_row'] and r['atom']==pose['atom']
                and int(r['system_row'])-1==int(r['dump_index'])==c.ids[i]
                and all(int(r[ph+'_reference_row'])==refs[i] for ph in pt.PHASES),
                'Member/charge correspondence at '+name+' '+str(i+1))
        identity=build.identity(c,c.ref/10,c.box/10)
        prev=None
        ctx.bindings[name]={}
        for phase in pt.PHASES:
            base=a.states/name/phase
            checks=read(base/'checks.json')
            checkpoint=read(base/'checkpoint.json')
            template=tpl['members'][name]['stages'][phase]
            first,end,dt,stride,xtc=stream.grid(cfg,phase)
            seed=states['seeds'][name]
            require(checks['phase']==phase and checks['molecule']==name and checks['init_step']==first
                and checks['planned_last_step']==end and checks['dt_ps']==dt and checks['nsteps']==0
                and checks['ld_seed']==seed['ld_seed'] and checks['gen_seed']==(None if prev else seed['gen_seed'])
                and checks['gen_vel']==('no' if prev else 'yes') and checks['pcoupl']==cfg[phase]['pcoupl']
                and checks['import_rows']==len(c.ref) and checks['h_constraints']==len(c.hrows)
                and checks['ligand_mapping_sha256']==sha(a.prepared/'charge-map.csv') and
                checks['position_restraints']==template['static']['counts']
                and template['markers']['decoded_reference_rows']==refs
                and all(checks[k]==v for k,v in identity.items()),'Incorrect state evidence '+name+' '+phase)
            if prev:
                require(prev['step']==first and prev['x_sha256']==checks['compiled_x_sha256'] and
                    prev['v_sha256']==checks['compiled_v_sha256'] and prev['box_nm']==checks['box_nm'],
                    'Cross-stage state mismatch')
            final=phase=='NPT3'
            require(checkpoint['member']==name and checkpoint['stage']==phase and checkpoint['synthetic']
                    and checkpoint['identity']==identity and not checkpoint['restartable'] and
                    checkpoint['step']==((first+end)//2 if final else end)
                    and checkpoint['kind']==('resume' if final else 'handoff')
                    and checkpoint['natoms']==len(c.ref) and abs(checkpoint['time_ps']-dt*checkpoint['step'])<1.e-6,
                    'Invalid checkpoint identity or clock')
            ctx.bindings[name][phase]=dict(compiled=sha(base/'dump.txt.gz'),state=sha(base/'checks.json'),
                cpt=sha(base/'checkpoint.json'),mapping=sha(a.states/'ligand-map.csv'),seeds=seed,
                restraints=sum(checks['position_restraints'].values()),start_step=first,end_step=end,
                cpt_step=checkpoint['step'],checkpoint_sha256=checkpoint['cpt_sha256'])
            prev=checkpoint
        c.v0=None
    return ctx


def recover_fixture(ctx,c,step):
    """Rebuild the exact disposable P2.6.2 XDR and exercise file-prefix recovery."""
    folder=ctx.a.states/c.name
    record=read(folder/'NPT3/checkpoint.json')
    first,end,dt,stride,xtc=stream.grid(ctx.cfg,'NPT3')
    require(first<step<end and (step-first)%xtc==0 and step==record['step'],'Misaligned restart')
    text=ev.archive(folder/'NPT3/checkpoint.txt.gz')
    state,info=cp.parse(text,len(c.ref),c.name,'NPT3',first,end,dt,'resume',True)
    require(all(record[k]==v for k,v in info.items()) and record['prefix_recovery_test'],'Wrong CPT metadata')
    x=fr.g96(build.g96(c,c.ref/10,c.box/10,'TEST'),c)/10+np.array([.004,-.0016,.0024])
    if c.v0 is None:
        c.v0=chk.vectors(ev.archive(folder/'NVT/dump.txt.gz'),'v',len(c.ref))
    v=c.v0*1.08
    box=c.box/10*1.002
    for got,ref,label in zip(state,(x,v,box),('x','v','box')):
        cp.compare(got,ref,label)
    payload={k:(cp.LABEL+c.name+' NPT3 '+k).encode('ascii') for k in cp.OUTPUTS}
    binary=cp.synthetic(x,v,box,step,step*dt,c.name,'NPT3',payload)
    with scratch('cpt263_') as wd:
        f=wd/'eq.cpt'
        f.write_bytes(binary)
        cp.inspect_binary(f)
        require(sha(f)==record['cpt_sha256'],'Reconstructed CPT differs from P2.6.2')
        for k,p in payload.items():
            (wd/k).write_bytes(p+b' UNCOMMITTED')
        hand.recovery_copy(wd,wd/'resume',f,info['outputs'])
        require(all((wd/'resume'/k).read_bytes()==p and (wd/k).read_bytes()==p+b' UNCOMMITTED'
                    for k,p in payload.items()),'Failed checkpoint prefix copy')
    require(build.identity(c,state[0],state[2])==record['identity'],'CPT structure mismatch')
    return dict(cpt_sha256=record['cpt_sha256'],x=info['x_sha256'],v=info['v_sha256'],
            box=info['box_nm'],outputs=info['outputs'],part=info['part'],step=step,
            remaining=end-step,temporary_prefix_check=True,reseed=False,actual_restart=False)


def csv_bytes(rows):
    out=io.StringIO(newline='')
    writer=csv.DictWriter(out,list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue().encode('utf-8-sig')


def offsets(energy,frames):
    out={}
    for k,rows in [('energy.csv',energy),('frames.csv',frames)]:
        payload=csv_bytes(rows)
        out[k]=dict(size=len(payload),rows=len(rows),sha256=hashlib.sha256(payload).hexdigest())
    return out


def read_prefix(d,token):
    """Read only sealed samples. Check each prefix digest before any suffix is generated."""
    rows=[]
    for k in ('energy.csv','frames.csv'):
        meta=token['offsets'][k]
        f=d/k
        require(not f.is_symlink() and f.stat().st_size==meta['size'] and sha(f)==meta['sha256'],
                'Checkpoint stream mismatch '+k)
        raw=csvrows(f)
        require(len(raw)==meta['rows'] and int(raw[-1]['step'])==token['fixture']['step'],'Wrong committed step')
        rows.append([{key:(int(v) if key in ('step','H28_reference','H29_reference') else
                     v if key=='C13' else float(v)) for key,v in row.items()} for row in raw])
    require(offsets(*rows)==token['offsets'],'Prefix readback changed')
    return tuple(rows)
