"""Real engine adapter. Imported only for an approved full-system batch."""
from pathlib import Path
from decimal import Decimal
import os,shutil,sqlite3,subprocess
import numpy as np
import export252 as xp,static251 as check,static243 as ev,protocol251 as pt,receptor24 as rec
from mw import require,save,sha,read,scratch
from p0 import STATE


def eligible(doc):
    require(doc['mode']=='prepare' and doc['formal_topology'] and doc['em1_prepared'] and
            not doc['blockers'] and doc['charge_proof'] and all(entry['em1_tpr_sha256']
            for entry in doc['members'].values()),'Genuine P2.5.2 formal preparation required')


def queue_clear(root,resume,confirmed):
    db=STATE/'md/queue.sqlite3'
    if db.is_file():
        con=sqlite3.connect(db.resolve().as_uri()+'?mode=ro',uri=True)
        try:
            require(not con.execute("SELECT 1 FROM jobs WHERE state IN ('queued','running') LIMIT 1").fetchone(),
                    'An older MD job is waiting or running')
        finally:
            con.close()
    marker=STATE/'p253-active.json'
    if marker.exists():
        require(resume and confirmed and read(marker)['root']==str(root),
                'Check the interrupted process and resume that batch with --confirmed-stopped')
        marker.unlink()


def next_input(a,c,stage,prior,folder,params,tools,verify):
    """Compile a changed -c only after the preceding frame and its hashes passed."""
    require(stage in ('EM2','EM3') and prior.name=='end.g96','Missing accepted predecessor')
    base=a.stages/c.name/stage
    active='-DPOSRES_' in params.get('define','')
    cmd=['grompp','-f','em.mdp','-c','start.g96','-p','topol.top','-n','index.ndx',
         '-pp','expanded.top','-po','effective.mdp','-o','em.tpr']
    if active:
        cmd+=['-r','system.gro']
    wd=folder/'member'
    if not verify:
        wd.mkdir()
        shutil.copytree(c.folder.parent/'receptor',folder/'receptor')
        for name in ('system.gro','index.ndx','ligand.itp','ligand_types.itp'):
            shutil.copyfile(c.folder/name,wd/name)
        shutil.copyfile(prior,wd/'start.g96')
    require(sha(prior)==sha(wd/'start.g96') and sha(c.folder/'system.gro')==sha(wd/'system.gro'),
            'Stage coordinate source changed')
    files=xp.topology(base/'stage.top',base,'prepare',stage)
    files['em.mdp']=xp.mdp(params,'prepare')
    for file,value in files.items():
        value=value.replace('; P2.5.2 | EM1 PREPARED','; P2.5.3 | '+stage+' PREPARED')
        require('AGRO_' not in value and 'PREVIEW' not in value,'Unapproved topology directives')
        xp.em.preview.emit(wd,file,value,verify)
    xp.em.preview.emit(wd,'compile.json',dict(argv=cmd),verify)
    if not verify:
        log=rec.execute(*tools,cmd,wd)
        save(wd/'grompp.log',log)
        ev.check_log(log,0)
        ev.archive(wd/'dump.txt.gz',rec.execute(*tools,['dump','-s','em.tpr'],wd))
    log=(wd/'grompp.log').read_text('utf8')
    ev.check_log(log,0)
    require(('-r system.gro' in log)==active and '-c start.g96' in log and '-maxwarn' not in log,'Wrong grompp arguments')
    dump=ev.archive(wd/'dump.txt.gz')
    if verify:
        with scratch('check253_') as tmp:
            shutil.copyfile(wd/'em.tpr',tmp/'em.tpr')
            actual=rec.execute(*tools,['dump','-s','em.tpr'],tmp)
            require(xp.normalized(actual)==xp.normalized(dump),'Stage TPR differs from verified dump')
    mdp=(wd/'effective.mdp').read_text('utf8')
    check.method_values(mdp,dump.partition('topology:')[0],params)
    require(pt.pairs(mdp).get('define','')==params.get('define',''),'Unexpected macro')
    parts=ev.blocks(dump)
    ff=check.functions(parts[0])
    title=' '+stage+' PREPARED\n'
    txt=(wd/'expanded.top').read_text('utf8')
    require(txt.count(title)==1,'Unexpected system title')
    invariant,restraints=check.expanded_data(txt.replace(title,' ionized preview\n'))
    require((invariant,check.invariant(parts,ff))==check.baseline(base),'Topology changed relative to reviewed stage')
    import frame253
    xyz=frame253.g96(prior.read_text('ascii'),c)/10
    coords=check.vectors(parts[-1],'x',len(c.ref))
    ref=check.vectors(c.parts[-1],'x',len(c.ref))
    require(np.allclose(xyz,coords,atol=1e-6,rtol=6e-6) and np.allclose(
            check.vectors(parts[-1],'box',3),c.box/10,atol=6e-5,rtol=0),'Changed -c coordinates or box')
    selected=pt.selections(c.sol,read(a.stages/'protocol.json')[stage])
    check.restraints(parts,ff,restraints,selected,c.sol,ref)
    xp.trace(c.p,c.rows,[Decimal(r['resp2_e']) for r in c.rows],parts[4],txt,'prepare')
    return wd/'em.tpr'


def input_tpr(a,c,stage,prior,folder,cfg,tools,verify):
    params=xp.parameters(cfg,'prepare',stage)
    require(params['integrator']=='steep' and params['nsteps']>0 and
            all(r['charge_source']=='RESP2(0.5)' and r['mode']=='prepare' for r in c.rows),
            'Not an approved steepest descent input')
    if stage=='EM1':
        src=c.folder/'em1.tpr'
        require(sha(src)==read(c.folder/'checks.json')['em1_tpr_sha256'] and
                prior==c.folder/'system.gro','EM1 source changed')
    else:
        src=next_input(a,c,stage,prior,folder,params,tools,verify)
    if verify:
        with scratch('edr253_') as tmp:
            shutil.copyfile(folder/'em.edr',tmp/'em.edr')
            rec.execute(*tools,['energy','-f','em.edr','-o','potential.xvg','-xvg','none','-dp'],tmp,'Potential\n0\n')
            require(sha(tmp/'potential.xvg')==sha(folder/'potential.xvg'),'EDR no longer matches archived extraction')
    else:
        shutil.copyfile(src,folder/'input.tpr')
    require(sha(src)==sha(folder/'input.tpr'),'Staged input changed')


def execute(a,folder,tools,root):
    gmx,lib=tools
    argv=[str(gmx),'mdrun','-s','input.tpr','-deffnm','em','-v','-c','end.g96','-ntomp',str(a.threads)]
    env=dict(os.environ,LC_ALL='C',GMXLIB=str(lib),GMX_MAXBACKUP='-1')
    save(folder/'command.json',dict(argv=argv,binary_sha256=sha(Path(gmx)),library=str(lib)))
    marker=STATE/'p253-active.json'
    save(marker,dict(root=str(root),stage=str(folder)))
    with (folder/'console.log').open('xb') as out:
        proc=subprocess.run(argv,cwd=folder,env=env,stdin=subprocess.DEVNULL,stdout=out,stderr=subprocess.STDOUT)
    marker.unlink()
    save(folder/'exit.json',dict(code=proc.returncode))
    require(proc.returncode==0,'mdrun failed, inspect console.log')
    cmd=['energy','-f','em.edr','-o','potential.xvg','-xvg','none','-dp']
    save(folder/'energy.log',rec.execute(gmx,lib,cmd,folder,'Potential\n0\n'))


def check_edr(folder,rows,summary):
    require((folder/'em.edr').stat().st_size>0,'No EDR')
    data=np.loadtxt(str(folder/'potential.xvg'),ndmin=2)
    observed=np.array([[r['step'],r['potential_kJ_mol']] for r in rows if r['accepted']])
    require(data.shape==observed.shape and np.isfinite(data).all() and np.array_equal(data[:,0],observed[:,0])
            and np.allclose(data[:,1],observed[:,1],atol=.0001,rtol=5.2e-6) and
            np.isclose(data[-1,1],summary['final_kJ_mol'],atol=.0001,rtol=2e-7),
            'EDR and accepted energy history differ')
    summary.update(edr_first_kJ_mol=float(data[0,1]),edr_last_kJ_mol=float(data[-1,1]),
                   edr_delta_kJ_mol=float(data[-1,1]-data[0,1]))
