"""P2.7.1. Fixed physical protocol, configurable production length and output clock."""
from decimal import Decimal,InvalidOperation
from copy import deepcopy
import protocol261 as pt,protocol251 as base
from mw import require

DEFAULTS=dict(duration_ns=100,energy_ps=1,log_ps=10,xtc_ps=10)
MDP={'nsteps':'duration_ns','nstenergy':'energy_ps','nstlog':'log_ps','nstxout-compressed':'xtc_ps'}


def number(s):
    try:
        x=Decimal(str(s))
    except InvalidOperation:
        raise ValueError('Invalid duration or interval')
    require(x.is_finite() and Decimal('0')<x<Decimal('1e9'),'Use finite positive durations')
    return x


def options(a,dt):
    """Accept only scheduling fields. Unrelated physics stays bound to the final NPT."""
    chosen={}
    if a.config:
        fields=base.yaml_options(a.config)
        require(isinstance(fields,dict) and fields and set(fields)<=set(DEFAULTS),'Unknown or empty YAML schedule')
        chosen.update(fields)
    if a.mdp:
        fields=base.pairs(a.mdp.read_text('utf-8-sig'))
        require(fields and set(fields)<=set(MDP),'Use only output intervals and nsteps in MDP excerpt')
        for field,raw in fields.items():
            key=MDP[field]
            count=number(raw)
            require(count==int(count) and key not in chosen,'Conflicting or fractional MDP clock')
            chosen[key]=count*Decimal(str(dt))/(1000 if key=='duration_ns' else 1)
    for key in DEFAULTS:
        v=getattr(a,key)
        if v is not None:
            require(key not in chosen,'Repeated override '+key)
            chosen[key]=v
    return {k:str(number(chosen.get(k,d)).normalize()) for k,d in DEFAULTS.items()}


def schedule(protocol,phase,spec):
    require(set(spec)==set(DEFAULTS),'Incomplete production schedule')
    require(phase==('NPT' if 'NPT' in protocol else 'NPT3'),'Not a final NPT stage')
    final=protocol[phase]
    require(all(final[k]=='none' and final[k+'_k']==0 for k in ('protein','ligand'))
        and final['pcoupl'] in ('Parrinello-Rahman','C-rescale'),'Unsupported or restrained endpoint')
    dt=protocol['common']['dt_ps']
    _,last,_=bounds(protocol,phase)
    steps=pt.steps(number(spec['duration_ns'])*1000,dt)
    stamps={k:pt.steps(number(spec[k]),dt) for k in ('energy_ps','log_ps','xtc_ps')}
    calc=pt.steps(.1,dt)
    require(100%calc==0 and calc%10==0 and stamps['energy_ps']%calc==0 and
        stamps['log_ps']%calc==0 and stamps['xtc_ps']%10==0 and steps>=max(stamps.values()),
        'Incompatible production output interval or requested duration')
    out=dict(dt_ps=dt,duration_ns=float(number(spec['duration_ns'])),planned_steps=steps,
        initial_step=last,target_step=last+steps,initial_time_ps=round(last*dt,9),
        target_time_ps=round((last+steps)*dt,9),tinit=0,
        intervals_steps=dict(nstcalcenergy=calc,nstenergy=stamps['energy_ps'],nstlog=stamps['log_ps'],
                            **{'nstxout-compressed':stamps['xtc_ps']}))
    out['xtc_intervals']=steps//stamps['xtc_ps']
    return out


def bounds(cfg,phase):
    import build262
    return build262.times(cfg,phase)


def configure(protocol,phase,timing):
    cfg=dict(common=deepcopy(protocol['common']),PROD=deepcopy(protocol[phase]))
    cfg['PROD']['duration_ps']=float(Decimal(str(timing['dt_ps']))*timing['planned_steps'])
    for field,key in [('energy_ps','nstenergy'),('log_ps','nstlog'),('trajectory_ps','nstxout-compressed')]:
        cfg['common'][field]=float(Decimal(str(timing['dt_ps']))*timing['intervals_steps'][key])
    return cfg


def parameters(ctx,timing):
    p=pt.parameters(ctx.cfg,'PROD',ctx.nonbonded)
    p.update(timing['intervals_steps'])
    p.update({'init-step':timing['initial_step'],'tinit':0,'ld-seed':ctx.seeds['ld_seed'],
              'compressed-x-precision':1000})
    protect(p,timing,ctx.seeds)
    return p


def protect(p,timing,seeds):
    require(p['nsteps']==0 and p['define']=='-DAGRO_P24_PREVIEW' and p['integrator']=='md' and
        p['continuation']=='yes' and p['gen-vel']=='no' and 'gen-seed' not in p and
        p['ld-seed']==seeds['ld_seed'] and p['tinit']==0 and p['init-step']==timing['initial_step'] and
        p['dt']==timing['dt_ps'] and p['constraints']=='h-bonds' and 'refcoord-scaling' not in p and
        all(p[k]==v for k,v in timing['intervals_steps'].items()),'Unsafe preview or wrong production clock')


def design(p,timing):
    """The full design is text for review. No executable positive-step MDP."""
    params=dict(p,nsteps=timing['planned_steps'],define='')
    text='; P2.7.1 | DESIGN ONLY | NOT RUNNABLE | requires approved real handoff\n'
    text+='; Columns use ps and absolute init-step. No initial velocity generation.\n'
    text+=''.join(f'; {k:<24} = {v}\n' for k,v in params.items())
    require(not base.pairs(text) and base.pairs('\n'.join(s[2:] for s in text.splitlines()[2:]))==
            {k.lower():str(v) for k,v in params.items()},'Design round trip failed')
    return text
