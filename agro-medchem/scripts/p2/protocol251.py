"""P2.5.1. Resolve a bounded EM plan and write only zero-step MDPs."""
from pathlib import Path
from copy import deepcopy
import math,re
import ligands
from mw import require

BASE={'integrator':'steep','constraints':'none','continuation':'no','cutoff-scheme':'Verlet',
      'pbc':'xyz','coulombtype':'PME','rcoulomb':1.,'pme-order':4,'fourierspacing':.12,
      'vdwtype':'Cut-off','rvdw':1.,'DispCorr':'EnerPres','tcoupl':'no','pcoupl':'no',
      'gen-vel':'no','nstenergy':100,'nstlog':100,'ld-seed':251}
STAGES={
    'EM1':dict(protein='heavy',protein_k=1000,ligand='heavy',ligand_k=1000,nsteps=10000,emstep=.005,emtol=1000),
    'EM2':dict(protein='backbone',protein_k=250,ligand='heavy',ligand_k=500,nsteps=15000,emstep=.005,emtol=500),
    'EM3':dict(protein='none',protein_k=0,ligand='none',ligand_k=0,nsteps=25000,emstep=.002,emtol=250)}
COMMON=('rcoulomb','rvdw','fourierspacing','pme-order','nstenergy','nstlog')
TERMS=('nsteps','emstep','emtol')
CHAINS=('B','C','D','L')
BACKBONE=('N','CA','C')


def number(key,v):
    require(type(v) in (int,float,str) and re.fullmatch(r'[+]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?',str(v)),
            'Invalid numeric option '+key)
    x=float(v)
    require(math.isfinite(x) and x>=0 and (x>0 or key.endswith('_k')), 'Invalid range '+key)
    if key in ('nsteps','nstenergy','nstlog','pme-order'):
        require(x.is_integer() and x<2**31,'Expected positive integer '+key)
        return int(x)
    return x


def validate(config):
    require(isinstance(config,dict) and set(config)=={'common','pocket_A',*STAGES},'Unexpected plan keys')
    out={'common':{},'pocket_A':number('pocket_A',config['pocket_A'])}
    for name in ('common',*STAGES):
        fields=config[name]
        require(isinstance(fields,dict) and set(fields)==set(COMMON if name=='common' else STAGES[name]),
                'Wrong fields in '+name)
        out[name]={}
        for k,v in fields.items():
            if k in ('protein','ligand'):
                options=('heavy','none','backbone','ca') if k=='protein' else ('heavy','none')
                require(v in options,'Unknown restraint selection '+k)
                out[name][k]=v
            else:
                out[name][k]=number(k,v)
        if name!='common':
            for k in ('protein','ligand'):
                require((fields[k]=='none')==(out[name][k+'_k']==0),'Set selection none and k=0 together')
    c=out['common']
    require(c['rvdw']==c['rcoulomb'] and 3<=c['pme-order']<=12,'Check PME cutoffs or interpolation order')
    return out


def yaml_options(path):
    import yaml
    class Unique(yaml.SafeLoader):
        def construct_mapping(self,node,deep=False):
            data=super().construct_mapping(node,deep=deep)
            require(len(data)==len(node.value),'Repeated YAML key')
            return data
    return yaml.load(path.read_text('utf-8-sig'),Loader=Unique)


def pairs(text):
    result={}
    for line in text.splitlines():
        line=line.partition(';')[0].strip()
        if not line:
            continue
        key,eq,v=line.partition('=')
        key=key.strip().lower().replace('_','-')
        require(eq and key and key not in result,'Duplicate or malformed MDP field '+key)
        result[key]=v.strip()
    return result


def resolve(a):
    cfg=dict(common={k:BASE[k] for k in COMMON},pocket_A=5.,**deepcopy(STAGES))
    if a.config:
        data=yaml_options(a.config)
        require(isinstance(data,dict) and set(data)<=set(cfg),'Unknown plan section')
        for name,fields in data.items():
            if name=='pocket_A':
                cfg[name]=fields
            else:
                require(isinstance(fields,dict) and set(fields)<=set(cfg[name]),'Unknown plan field '+name)
                cfg[name].update(fields)
    seen=set()
    for item in a.mdp:
        name,eq,file=item.partition('=')
        require(eq and name in STAGES and name not in seen,'Use --mdp EM1=path once per stage')
        seen.add(name)
        data=pairs(Path(file).read_text('utf-8-sig'))
        require(data,'Empty MDP')
        for key,v in data.items():
            if key in TERMS:
                cfg[name][key]=v
            else:
                k=next((k for k in BASE if k.lower()==key),None)
                require(k is not None,'Unsupported or protected MDP field '+key)
                b=cfg['common'].get(k,BASE[k])
                require((v.lower()==b.lower() if isinstance(b,str) else number(k,v)==float(b)),
                        'Conflicting common MDP setting '+key+'; change common parameters in YAML')
    changed=set()
    for item in a.overrides:
        path,eq,v=item.partition('=')
        require(eq and path not in changed,'Repeated or malformed option')
        changed.add(path)
        name,_,key=path.partition('.')
        if path=='pocket_A':
            cfg[path]=v
        else:
            require(name in ('common',*STAGES) and key in cfg[name],'Unknown option '+path)
            cfg[name][key]=v
    return validate(cfg)


def parameters(cfg,name):
    stage=cfg[name]
    macros=['-DAGRO_P24_PREVIEW']
    for k,tag in [('protein','POSRES_'),('ligand','POSRES_LIG_')]:
        if stage[k]!='none':
            macros.append('-D'+tag+name)
    return {**BASE,**cfg['common'],'emstep':stage['emstep'],'emtol':stage['emtol'],
            'nsteps':0,'define':' '.join(macros)}


def mdp_text(cfg,name):
    s='; P2.5.1 STATIC PREVIEW ONLY | '+name+' | no energies, no dynamics\n'
    s+='; Planned step limit (metadata only) = '+str(cfg[name]['nsteps'])+'\n'
    return s+''.join(f'{k:<20} = {v}\n' for k,v in parameters(cfg,name).items())


def selections(solute,stage):
    selected={c:{} for c in CHAINS}
    counts=dict.fromkeys(CHAINS,0)
    for i,r in enumerate(solute,1):
        c=r['chain']
        counts[c]+=1
        j=counts[c]
        require(int(r['system_row'])==i and int(r['local_row'])==j and int(r['dump_index'])==i-1 and
                r['molecule_type']==('LIG' if c=='L' else 'Protein_chain_'+c),'Local / global row mismatch')
        group='ligand' if c=='L' else 'protein'
        mode=stage[group]
        if r['element']=='H' or mode=='none':
            continue
        if mode=='heavy' or (mode=='ca' and r['atom']=='CA') or (mode=='backbone' and r['atom'] in BACKBONE):
            selected[c][j]=stage[group+'_k']
    for c in CHAINS:
        require(bool(selected[c])==(stage['ligand' if c=='L' else 'protein']!='none'),'Empty selection')
    return selected


def posre(values):
    return ('; P2.5.1 PREVIEW | local 1-based IDs | kJ mol^-1 nm^-2\n[ position_restraints ]\n'
            +''.join(f'{i} 1 {v} {v} {v}\n' for i,v in values.items()))


def inputs(source,name,selected):
    # Existing POSRES and POSRES_LIG remain undefined. Insert each new section
    # after the appropriate moleculetype, before any following definition.
    text=source.read_text('ascii')
    out={}
    for c,values in selected.items():
        if not values:
            continue
        lig=c=='L'
        base='ligand' if lig else '../receptor/chain_'+c
        token='#include "'+base+'.itp"\n'
        require(text.count(token)==1,'Ambiguous topology include '+base)
        macro=('POSRES_LIG_' if lig else 'POSRES_')+name
        file='posre_'+('ligand' if lig else 'chain_'+c)+'.itp'
        text=text.replace(token,token+'#ifdef '+macro+'\n#include "'+file+'"\n#endif\n')
        out[file]=posre(values)
    out['stage.top']='; P2.5.1 | STATIC PREVIEW ONLY | '+name+'\n'+text
    return out
