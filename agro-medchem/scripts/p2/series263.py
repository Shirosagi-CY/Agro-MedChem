"""Deterministic, nonphysical analytical test streams. No integration or engine calls."""
import math
import numpy as np
import build262 as build,protocol261 as pt,structure263 as geom
from mw import require

CASES={'normal':'','interrupt':'NPT3','temperature':'NVT','spike':'NPT3',
 'pressure-offset':'NPT3','pressure-noise':'NPT3','correlated':'NPT3','pressure-growth':'NPT2','density':'NPT2',
 'volume':'NPT1','energy':'NPT3','ligand-warn':'NPT2','ligand-drift':'NPT3',
 'backbone-drift':'NPT3','h-swap':'NPT2','chirality':'NPT1','numbering':'NVT',
 'lincs':'NPT1','settle':'NPT2','nan':'NVT','clock-gap':'NPT1','box':'NVT',
 'bad-density':'NPT2','early-end':'NPT2','missing-cpt':'NPT2','abnormal-exit':'NPT1'}
SCALE=(1.,1.,1.001,.999,1.002)
BOX=['box_'+str(i)+str(j)+'_nm' for i in range(3) for j in range(3)]
# 1 Da/nm^3 in kg/m^3
DALTON=1.6605390666


def grid(cfg,phase):
    start,end,dt=build.times(cfg,phase)
    stride=pt.steps(cfg['common']['energy_ps'],dt)
    xtc=pt.steps(cfg['common']['trajectory_ps'],dt)
    require((end-start)%xtc==xtc%stride==0 and xtc/stride>=1 and
        cfg['common']['trajectory_ps']<=5 and cfg['common']['energy_ps']<=1,
        'Use complete stages with aligned thermal and structural sampling')
    return start,end,dt,stride,xtc


def clock(cfg,phase,step):
    start,end,dt,_,_=grid(cfg,phase)
    return dict(step=int(step),time_ps=round(step*dt,9),stage_ps=round((step-start)*dt,9))


def instruments(c,cfg,phase,case):
    """Synthetic console messages and completion markers. No real files are manufactured."""
    first,end,dt,stride,_=grid(cfg,phase)
    alarms={}
    tick=first+((end-first)//(2*stride))*stride
    if case=='lincs':
        alarms[tick]='LINCS WARNING global='+str(c.ids[27]+1)+' parent='+str(c.ids[8]+1)
    elif case=='settle':
        alarms[tick]='SETTLE FAILURE water_OW_global='+str(c.n+1)
    return dict(alarms=alarms,exit_code=1 if case=='abnormal-exit' else 0,
                cpt_present=case!='missing-cpt')


def thermo(c,cfg,phase,case,seed,after=None,until=None):
    """Each sample has an absolute counter. A restart uses the first uncommitted sample."""
    first,end,dt,stride,xtc=grid(cfg,phase)
    phase_id=1 if phase=='NPT' else pt.PHASES.index(phase)
    lo=first if after is None else after
    hi=end if until is None else until
    require(first<=lo<hi<=end and (lo-first)%stride==(hi-first)%stride==0,'Invalid stream span')
    idx=np.arange(lo+stride,hi+1,stride,dtype=np.int64)
    t=(idx-first)*dt
    p=(idx-first)/(end-first)
    shift=0. if c.name=='R-Pyd' else .63
    # Fixed count of uniform variates consumed at each energy step, also for a resumed segment.
    bit=np.random.PCG64([seed,phase_id,int(c.name=='S-Pyd')])
    bit.advance(int(6*((lo-first)//stride)))
    a,b,u,v,w,z=(np.random.Generator(bit).random((len(idx),6)).T-.5)*2
    factor=cfg['common']['temperature_K']
    hot=factor+2.2*a+.45*np.sin(.35*t+shift)+4*np.exp(-t/4)
    cold=factor+1.2*b+.22*np.cos(.23*t+shift)-2*np.exp(-t/6)
    pressure=cfg['common']['pressure_bar']+50*u+11*np.sin(2*np.pi*t/2.5+shift)
    if not phase_id:
        pressure+=32
    volume_noise=.00027*v+.00032*np.sin(.41*t+shift)
    reach=np.minimum(p*5,1)
    s=SCALE[phase_id]+(SCALE[phase_id+1]-SCALE[phase_id])*reach
    if phase_id:
        s+=volume_noise*np.minimum(1,p*20)
        if phase!='NPT':
            s[(p==1)|((phase_id==3)&(p==.5))]=SCALE[phase_id+1]
    pot=-1400000.+400*w+5000*np.exp(-t/8)+100*np.cos(.12*t)
    restrained=cfg[phase]['protein']!='none' or cfg[phase]['ligand']!='none'
    restr=(3-phase_id)*(350+25*z) if restrained else np.zeros(len(idx))
    mid=idx==first+((end-first)//(2*stride))*stride
    if case=='temperature':
        hot+=3.5
        cold-=2.2
    elif case=='spike':
        pressure[mid]+=1300
    elif case=='pressure-offset':
        pressure+=19
    elif case=='pressure-noise':
        pressure+=700*u
    elif case=='correlated':
        pressure=cfg['common']['pressure_bar']+np.where(p<.6,-3.,3.)+.5*u
    elif case=='pressure-growth':
        pressure=cfg['common']['pressure_bar']+20*u*np.exp(4*p)
    elif case=='density':
        s+=.025*np.maximum(p-.5,0)
    elif case=='volume':
        s+=.017*np.sin(t)
    elif case=='energy':
        pot+=16000*p
    elif case=='nan':
        hot[mid]=np.nan
    elif case=='box':
        s[mid]*=1.02
    box=c.box[None,:,:]*s[:,None,None]/10.
    volume=np.linalg.det(box)
    rho=c.mass_da*DALTON/volume
    if case=='bad-density':
        rho[mid]+=15
    for i,step in enumerate(idx):
        if case=='clock-gap' and mid[i]:
            continue
        if case=='early-end' and step>=end-stride:
            break
        row=dict(step=int(step),time_ps=round(step*dt,9),stage_ps=round(t[i],9),
            T_Protein_LIG_K=hot[i],T_Water_and_ions_K=cold[i],pressure_bar=pressure[i],
            density_kg_m3=rho[i],volume_nm3=volume[i],potential_kJ_mol=pot[i],posres_kJ_mol=restr[i],
            **dict(zip(BOX,box[i].ravel())))
        yield {k:(round(float(v0),9) if k!='step' else int(v0)) for k,v0 in row.items()}


def geometry(c,cfg,phase,step,box,case):
    first,end,dt,_,xtc=grid(cfg,phase)
    j=1 if phase=='NPT' else pt.PHASES.index(phase)
    t=(step-first)*dt
    p=(step-first)/(end-first)
    shift=.73 if c.name=='S-Pyd' else 0.
    # Match P2.6.2 boundary translations. Solute is intentionally split across periodic images.
    blend=min(1.,p*2) if j==3 else p
    offset=np.array([.01,-.004,.006])*(j+blend)
    amplitude=min(1.,(p if j==3 else min(p,1.-p))*50.) if phase!='NPT' else min(1.,t/20.)
    if j==3:
        amplitude=min(amplitude,abs(p-.5)*50)
    bend=amplitude*(.07+.028*j)*math.sin(t*.17+shift)
    if case=='backbone-drift':
        bend+=1.8*max(0.,(p-.55)/.45)
    x=c.ref[:c.n]+offset+c.bend*bend
    delta=amplitude*(.14+.063*j)*np.array([math.sin(.19*t+shift),math.cos(.24*t),math.sin(.26*t)])
    if .66<=p<.98 and case in ('ligand-warn','ligand-drift'):
        delta[0]+=1.55 if case=='ligand-warn' else 3.
    x[c.ids]+=delta
    x[c.ids[::2]]+=box[2]
    x[c.ids[1::2]]-=box[0]
    ids=c.ordered.copy()
    if step==first+xtc*max(1,(end-first)//(2*xtc)):
        if case=='h-swap':
            ix=c.ids[27:29]
            x[ix]=x[ix[::-1]]
        elif case=='chirality':
            i=c.ids[12]
            q=np.array(sorted(c.adj[i]))[:2]
            x[q]=x[q[::-1]]
        elif case=='numbering':
            ids[c.ids[27:29]]=ids[c.ids[27:29][::-1]]
    return ids,x,offset


def frame(c,cfg,phase,step,box,case):
    ids,x,offset=geometry(c,cfg,phase,step,box,case)
    return geom.measure(c,ids,x,box,c.probes+offset)


def validate(c,row,phase,expected,dt,first):
    require(int(row['step'])==expected and abs(row['time_ps']-expected*dt)<1e-7 and
        abs(row['stage_ps']-(expected-first)*dt)<1e-7,'TIME_GAP_OR_DUPLICATE')
    require(all(math.isfinite(v) for v in row.values()),'NONFINITE')
    require(min(row['T_Protein_LIG_K'],row['T_Water_and_ions_K'],row['density_kg_m3'],row['volume_nm3'])>0,
            'NONPOSITIVE_STATE')
    box=np.array([row[k] for k in BOX]).reshape(3,3)
    ratio=box[0,0]/(c.box[0,0]/10)
    require(ratio>0 and np.allclose(box,c.box/10*ratio,rtol=1.e-6,atol=1.e-8)
            and (phase!='NVT' or abs(ratio-1.)<1.e-7),'BOX_CHANGED')
    v=np.linalg.det(box)
    require(abs(row['volume_nm3']-v)<1.e-4 and abs(row['density_kg_m3']*v-c.mass_da*DALTON)<.01,
            'DENSITY_VOLUME_MISMATCH')
    return box*10
