"""Nonphysical absolute-clock fixtures for the Pyd production rehearsal."""
import copy,gzip,math
import numpy as np
import readiness as r,structure263 as geom,series263 as stream
from mw import require

CASES=('normal','spike','motion','hot','density','h-swap','chirality','numbering','nan','gap',
       'lincs','settle','fatal','abnormal-exit','cuda','disk','io','low-vram','wrong-gpu','gpu-hot',
       'stalled','lag','stale-cpt','unknown-owner','interrupt','missing-cpt','bad-cpt')
LOG={'cuda':'CUDA error: no kernel image is available','lincs':'LINCS WARNING atom {atom} parent {parent}',
     'settle':'Water could not be settled','io':'I/O error: cannot write','fatal':'Fatal error: test abort',
     'nan':'Potential energy = nan'}
INTERRUPT=('interrupt','missing-cpt','bad-cpt')
TICK_PS=50
WALL_S=30


def start(c,folder):
    c=copy.copy(c)
    label=gzip.decompress((folder/'start.g96.gz').read_bytes()).decode('ascii')
    box=np.array(label.splitlines()[-2].split(),float)[[0,3,4,5,1,6,7,8,2]].reshape(3,3)
    c.box=box*10
    x=geom.fr.g96(label,c)
    c.ref=geom.fr.whole(c,x)
    c.hlength=np.linalg.norm(c.ref[c.hrows]-c.ref[c.parents],axis=1)
    c.v0=r.cp.vector(r.ev.archive(folder/'checkpoint-dump.txt.gz'),'v',len(c.ref))
    ident=r.build.identity(c,c.ref/10,box)
    require(r.cp.digest(c.v0)==r.read(folder/'checks.json')['compiled_v_sha256'] and
            ident==r.read(folder/'result.json')['identity'],'Invalid production origin')
    c.mass_factor=stream.DALTON*c.mass_da
    c.phase_shift=.73 if c.name=='S-Pyd' else 0.
    return c


def stamp(clock,step):
    return dict(step=step,time_ps=round(step*clock['dt_ps'],8),
                relative_ps=round((step-clock['initial_step'])*clock['dt_ps'],8))


def scale(t,case):
    return 1.+.00045*math.sin(.043*t)+(.005*(t%1000)/1000 if case=='density' else 0.)


def thermal(c,job,clock,step,case):
    row=stamp(clock,step)
    t=row['relative_ps']
    v=job['volume_nm3']*scale(t,case)**3
    w=t+c.phase_shift
    base=job['temperature_K']+(4 if case=='hot' else 0)
    p=job['pressure_bar']+82*math.cos(.4*w)+38*math.sin(.11*w)
    if case=='spike' and t==200:
        p+=1350
    row.update(T_Protein_LIG_K=round(base+1.7*math.sin(.32*w),6),
        T_Water_and_ions_K=round(base+1.1*math.cos(.26*w),6),
        volume_nm3=round(v,8),density_kg_m3=round(c.mass_factor/v,8),
        pressure_bar=round(p,6),potential_kJ_mol=round(job['npt']['potential_kJ_mol']+
            560*math.cos(.24*w)+120*math.sin(.031*w),6),posres_kJ_mol=0.)
    return row


def coords(c,t,case):
    box=c.box*scale(t,case)
    shift=np.array([.12,.04,-.13])*math.sin(t*.018)
    x=c.ref[:c.n]+shift+c.bend*(.1*math.sin(.008*t))
    delta=np.array([.46*math.sin(t*.021),.31*math.sin(t*.011),.22*math.sin(t*.008)])
    if case=='motion' and 200<=t<=650:
        delta[0]+=3.
    x[c.ids]+=delta
    return x,box,shift


def frame(c,clock,step,case):
    row=stamp(clock,step)
    t=row['relative_ps']
    x,box,shift=coords(c,t,case)
    # Exercise triclinic imaging with alternating ligand atoms in adjacent images.
    x[c.ids[::2]]+=box[2]
    x[c.ids[1::2]]-=box[0]
    ids=c.ordered.copy()
    if t==200:
        if case=='h-swap':
            x[c.ids[27:29]]=x[c.ids[27:29][::-1]]
        if case=='chirality':
            pair=sorted(c.adj[c.ids[12]])[:2]
            x[pair]=x[pair[::-1]]
        if case=='numbering':
            ids[0],ids[1]=ids[1],ids[0]
    return dict(row,**geom.measure(c,ids,x,box,c.probes+shift))


def full(c,t,case):
    solute,box,shift=coords(c,t,case)
    x=c.ref+shift
    x[:c.n]=solute
    return x/10,c.v0*(1.+.003*math.sin(.04*t)),box/10


def samples(c,plan,prev,step,case):
    clock=plan['clock']
    job=plan['jobs'][c.name]
    si=clock['intervals_steps']
    energy=[thermal(c,job,clock,i,case) for i in range(prev+si['nstenergy'],step+1,si['nstenergy'])]
    xyz=[frame(c,clock,i,case) for i in range(prev+si['nstxout-compressed'],step+1,si['nstxout-compressed'])]
    if case=='gap' and energy[-1]['relative_ps']==200:
        energy.pop(0)
    return energy,xyz


def instrument(c,plan,case,step,t,wall,age):
    a=plan['resources']
    gpu=a['gpu_id'] is not None
    msg='Step '+str(step)+' Time '+str(t)+' ps'
    row=dict(owner='TEST_WORKER',gpu_id=a['gpu_id'],device_key=a['device_key'],pme=a['pme'],
        gpu_util_pct=round(78+12*math.sin(t),2) if gpu else None,
        gpu_free_MiB=a['free_MiB']-int(300+45*math.sin(t)) if gpu else None,
        gpu_temp_C=round(63+5*math.cos(t),2) if gpu else None,
        disk_free_GiB=round(a['free_bytes']/2**30-t*.00004,4),
        no_progress_s=0,cpt_age_s=age,monitor_lag_ps=0,heartbeat_s=wall)
    code=None
    if t==200:
        if case in LOG:
            msg+='\n'+LOG[case].format(atom=int(c.ids[27])+1,parent=int(c.ids[8])+1)
        if case=='abnormal-exit':
            code=1
        if case=='wrong-gpu':
            row['gpu_id']=99
        if case=='gpu-hot':
            row['gpu_temp_C']=96
        if case=='low-vram':
            row['gpu_free_MiB']=0
        if case=='disk':
            row['disk_free_GiB']=.1
        if case=='unknown-owner':
            row['owner']='UNKNOWN'
        if case=='stalled':
            row['no_progress_s']=300
        if case=='lag':
            row['monitor_lag_ps']=150
    return row,msg+'\n',code
