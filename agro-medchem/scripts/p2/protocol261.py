"""Protected four-stage equilibration settings. No TPR with a positive step count."""
from copy import deepcopy
from decimal import Decimal as D
from pathlib import Path
import protocol251 as pt
from mw import require

PHASES=('NVT','NPT1','NPT2','NPT3')
GROUPS=('Protein_LIG','Water_and_ions')
DEFAULTS=dict(common=dict(dt_ps=.002,temperature_K=300.,tau_t_ps=1.,pressure_bar=1.,
    compressibility=4.5e-5,energy_ps=.1,log_ps=1.,trajectory_ps=2.,lincs_order=4,lincs_iter=1),
    NVT=dict(duration_ps=100.,protein='heavy',protein_k=1000.,ligand='heavy',ligand_k=1000.,
             pcoupl='no',tau_p_ps=0.),
    NPT1=dict(duration_ps=200.,protein='backbone',protein_k=250.,ligand='heavy',ligand_k=500.,
              pcoupl='Berendsen',tau_p_ps=2.),
    NPT2=dict(duration_ps=200.,protein='ca',protein_k=100.,ligand='heavy',ligand_k=100.,
              pcoupl='Berendsen',tau_p_ps=2.),
    NPT3=dict(duration_ps=500.,protein='none',protein_k=0.,ligand='none',ligand_k=0.,
              pcoupl='Parrinello-Rahman',tau_p_ps=5.))


def steps(ps,dt):
    n=D(str(ps))/D(str(dt))
    require(n==int(n) and 0<n<2**31,'Duration or output interval must be a positive whole number of steps')
    return int(n)


def validate(data):
    cfg=deepcopy(DEFAULTS)
    require(isinstance(data,dict) and set(data)==set(cfg),'Wrong equilibration sections')
    for name,fields in data.items():
        require(isinstance(fields,dict) and set(fields)==set(cfg[name]),'Wrong options in '+name)
        for key,v in fields.items():
            if key in ('protein','ligand'):
                choices=('none','heavy','backbone','ca') if key=='protein' else ('none','heavy')
                require(v in choices,'Unknown restraint selection for '+key)
            elif key=='pcoupl':
                options=['no'] if name=='NVT' else ['C-rescale','Parrinello-Rahman']
                if name in ('NPT1','NPT2'):
                    options.append('Berendsen')
                require(v in options,'Unsupported pressure method in '+name)
            else:
                if name=='NVT' and key=='tau_p_ps':
                    require(type(v) in (int,float,str) and float(v)==0,'No NVT barostat')
                    v=0.
                else:
                    v=pt.number(key,v)
                if key in ('lincs_order','lincs_iter'):
                    require(int(v)==v,'LINCS options must be integers')
                    v=int(v)
            cfg[name][key]=v
    c=cfg['common']
    dt=c['dt_ps']
    require(dt<=.002 and 1<=c['lincs_order']<=12 and 1<=c['lincs_iter']<=8,
            'Check dt (maximum 2 fs for this protocol) and LINCS settings')
    require(c['tau_t_ps']>=10*dt,'Temperature coupling faster than its update')
    energy,log,traj=[steps(c[key+'_ps'],dt) for key in ('energy','log','trajectory')]
    require(energy%10==0 and log%energy==0 and traj%10==0,'Check energy, log and trajectory output multiples')
    for name in PHASES:
        s=cfg[name]
        for k in ('protein','ligand'):
            require((s[k]=='none')==(s[k+'_k']==0),'Set k to zero exactly for none selections')
        require(name=='NVT' or s['tau_p_ps']>=10*dt,'Pressure coupling faster than its update')
        n=steps(s['duration_ps'],dt)
        require(n>=max(energy,traj,log),'Output less frequent than entire phase')
    return cfg


def resolve(a):
    cfg=deepcopy(DEFAULTS)
    if a.config:
        data=pt.yaml_options(a.config)
        require(isinstance(data,dict) and set(data)<=set(cfg),'Unknown protocol section')
        for k,opts in data.items():
            require(isinstance(opts,dict) and set(opts)<=set(cfg[k]),'Unexpected options in '+k)
            cfg[k].update(opts)
    # MDP excerpts can update the common protocol. Reject conflicting declarations across files.
    shared={}
    durations={}
    seen=set()
    for arg in a.mdp:
        name,sep,path=arg.partition('=')
        require(sep and name in PHASES and name not in seen,'Use --mdp NPT1=path once per phase')
        seen.add(name)
        fields=pt.pairs(Path(path).read_text('utf-8-sig'))
        require(fields,'Empty MDP')
        for key,v in fields.items():
            if key in ('pcoupl','tau-p'):
                cfg[name][{'pcoupl':'pcoupl','tau-p':'tau_p_ps'}[key]]=v
                continue
            if key=='nsteps':
                durations[name]=pt.number('nsteps',v)
                continue
            alias={'ref-t':'temperature_K','tau-t':'tau_t_ps','dt':'dt_ps','ref-p':'pressure_bar',
                'compressibility':'compressibility','lincs-order':'lincs_order','lincs-iter':'lincs_iter'}
            require(key in alias,'Protected or unsupported MDP option '+key)
            values=v.split()
            require(len(values)==(2 if key in ('ref-t','tau-t') else 1) and
                    len({pt.number(key,x) for x in values})==1,'Expected matching group settings for '+key)
            key=alias[key]
            require(key not in shared or shared[key]==float(values[0]),'Conflicting MDP settings '+key)
            shared[key]=float(values[0])
    cfg['common'].update(shared)
    for name,n in durations.items():
        cfg[name]['duration_ps']=float(D(n)*D(str(cfg['common']['dt_ps'])))
    keys=set()
    for item in a.overrides:
        path,eq,value=item.partition('=')
        name,_,key=path.partition('.')
        require(eq and path not in keys and name in cfg and key in cfg[name],'Bad or repeated --set '+path)
        cfg[name][key]=value
        keys.add(path)
    return validate(cfg)


def parameters(cfg,name,nonbonded):
    c=cfg['common']
    stage=cfg[name]
    dt=c['dt_ps']
    nvt=name=='NVT'
    macros=' '.join(['-DAGRO_P24_PREVIEW']+[tag+name for k,tag in
        [('protein','-DPOSRES_'),('ligand','-DPOSRES_LIG_')] if stage[k]!='none'])
    params=dict(pt.BASE)
    params.update({k:nonbonded[k] for k in ('rcoulomb','rvdw','fourierspacing','pme-order')})
    energy=steps(c['energy_ps'],dt)
    params.update({'integrator':'md','dt':dt,'nsteps':0,'gen-vel':'no','continuation':'no' if nvt else 'yes',
        'ld-seed':261,'constraints':'h-bonds','constraint-algorithm':'lincs',
        'lincs-order':c['lincs_order'],'lincs-iter':c['lincs_iter'],'nstlist':20,'verlet-buffer-tolerance':.005,
        'tcoupl':'V-rescale','tc-grps':' '.join(GROUPS),'nsttcouple':10,
        'tau-t':' '.join([str(c['tau_t_ps'])]*2),'ref-t':' '.join([str(c['temperature_K'])]*2),
        'pcoupl':stage['pcoupl'],'comm-mode':'Linear','comm-grps':'System','nstcomm':100,
        'nstcalcenergy':energy,'nstenergy':energy,'nstlog':steps(c['log_ps'],dt),
        'nstxout-compressed':steps(c['trajectory_ps'],dt),'nstxout':0,'nstvout':0,'nstfout':0,'define':macros})
    if not nvt:
        params.update({'pcoupltype':'isotropic','tau-p':stage['tau_p_ps'],'nstpcouple':10,
                       'ref-p':c['pressure_bar'],'compressibility':c['compressibility']})
        if '-DPOSRES_' in macros:
            params['refcoord-scaling']='all'
    return params


def files(source,cfg,name,nonbonded,selected):
    params=parameters(cfg,name,nonbonded)
    stage=cfg[name]
    n=steps(stage['duration_ps'],params['dt'])
    out=pt.inputs(source/'topol.top',name,selected)
    out={k:v.replace('P2.5.1','P2.6.1') for k,v in out.items()}
    out['stage.top']=out['stage.top'].replace('"../receptor/','"../../receptor/').replace(
        '"ligand.itp"','"../ligand.itp"').replace('"ligand_types.itp"','"../ligand_types.itp"')
    fmt=lambda opts:''.join(f'{k:<24} = {v}\n' for k,v in opts.items())
    out['preview.mdp']=(f'; P2.6.1 STATIC ONLY {name} | planned {n} steps at {params["dt"]} ps\n'
        '; Repaired coordinates only. No physical endpoint, velocity generation or checkpoint.\n'+fmt(params))
    planned=dict(params,nsteps=n)
    planned['ld-seed']='@THERMOSTAT_SEED@'
    planned['define']=' '.join(params['define'].split()[1:])
    if name=='NVT':
        planned.update({'gen-vel':'yes','gen-temp':cfg['common']['temperature_K'],'gen-seed':'@MEMBER_SEED@'})
    out['planned.mdp.in']=('; P2.6.1 DESIGN ONLY | incomplete, requires approved upstream and separate topology.\n'
                           '; This template is never passed to grompp.\n'+fmt(planned))
    return out,params,n
