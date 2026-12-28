"""Explicit box sources only. Units are full lengths in angstrom."""
from pathlib import Path
import math
import numpy as np


def require(test, message):
    if not test:
        raise ValueError(message)


def fmt(x):
    return f'{x:.8f}'.rstrip('0').rstrip('.') if x else '0'


def triple(values):
    return ' '.join(fmt(x) for x in values)


def vina_settings(path):
    """Import only numeric box/search keys. Never follow receptor or output paths."""
    fields=[p+'_'+a for p in ('center','size') for a in 'xyz']
    controls=('exhaustiveness','energy_range','num_modes')
    data={}
    if path:
        for line in path.read_text(encoding='utf-8-sig').splitlines():
            key,sep,value=line.split('#')[0].partition('=')
            key=key.strip().lower()
            if key not in fields and key not in controls:
                continue
            require(sep and key not in data,'Invalid or duplicate config key '+key)
            x=float(value)
            require(math.isfinite(x),'Nonfinite config value '+key)
            if key in controls:
                require(x>=0 if key=='energy_range' else x>0 and x.is_integer(),
                        'Bad Vina option '+key)
            data[key]=x
    def group(name):
        keys=[name+'_'+a for a in 'xyz']
        if not any(k in data for k in keys):
            return None
        require(all(k in data for k in keys),'Incomplete XYZ: '+name)
        return [data[k] for k in keys]
    return group('center'),group('size'),{k:data[k] for k in controls if k in data}


def calculate(args,protein):
    center,size,controls=vina_settings(args.config)
    center_mode='config'
    source='config'
    pts=None
    if args.center is not None:
        center=args.center
        center_mode='xyz'
    if args.anchor or args.residues:
        require(protein,'Protein selection needs --pdb')
        requested=args.residues or [args.anchor]
        require(len(requested)==len(set(requested)),'Duplicate selector')
        chosen=[]
        for selector in requested:
            parts=selector.split(':')
            require(len(parts)==(3 if args.anchor else 2),'Use chain:resSeq[:atom]')
            hits=[v for (ch,res,num,name),v in protein.items()
                  if (ch or '_')==parts[0] and num==parts[1]
                  and (not args.anchor or name==parts[2])]
            require(hits and (not args.anchor or len(hits)==1),
                    'Missing or ambiguous protein selection '+selector)
            chosen.extend(hits)
        pts=np.array([r['xyz'] for r in chosen])
        center=((pts.min(0)+pts.max(0))/2).tolist()
        center_mode='atom' if args.anchor else 'residue_bounds'
    require(center is not None,'Specify --config, --center, --anchor or --residues')
    require(math.isfinite(args.padding) and args.padding>=0 and
            math.isfinite(args.minimum) and args.minimum>0,'Bad padding or minimum')
    if args.size is not None:
        size=args.size
        source='xyz'
    elif size is None:
        if args.residues:
            size=np.maximum(np.ptp(pts,axis=0)+2*args.padding,args.minimum).tolist()
            source='residue_bounds'
        else:
            size=[args.minimum]*3
            source='default'
    require(all(map(math.isfinite,center+size)) and min(size)>0,'Invalid center or size')
    result=dict(units='angstrom',center_mode=center_mode,size_mode=source,
                center_A=center,requested_size_A=size,vina_size_A=size,
                vina_options=controls,warnings=[])
    if args.config:
        result['config']=args.config.name
    if pts is not None:
        result.update(selection=requested,selected_atoms=len(pts))
        margins=np.array(size)/2-abs(pts-center).max(0)
        result['selection_margins_A']=np.round(margins,6).tolist()
        if min(margins)<-1e-7:
            result['warnings'].append('Requested box excludes selected protein atoms')
    if args.residues:
        result.update(padding_A=args.padding,minimum_A=args.minimum)
    if protein:
        keys=list(protein)
        dif=np.array([r['xyz'] for r in protein.values()])-center
        dist=np.linalg.norm(dif,axis=1)
        result.update(nearest_protein_atom=':'.join(keys[int(dist.argmin())]),
                      nearest_protein_distance_A=round(float(dist.min()),6))
        engine='vina'
        mask=(abs(dif)<=np.asarray(result[engine+'_size_A'])/2+1e-8).all(axis=1)
        result[engine+'_protein_atoms']=int(mask.sum())
        result[engine+'_chains']=sorted(set(k[0] for k,m in zip(keys,mask) if m))
        if not mask.any():
            result['warnings'].append(engine+': no protein heavy atoms inside box. Check frame.')
    return result


def vina_config(box,receptor=False):
    result=['receptor = receptor.vina.pdbqt'] if receptor else []
    for field,value in [('center',box['center_A']),('size',box['vina_size_A'])]:
        result.extend(f'{field}_{axis} = {fmt(v)}' for axis,v in zip('xyz',value))
    result.extend(f'{k} = {fmt(v)}' for k,v in box['vina_options'].items())
    return '\n'.join(result)+'\n'


def preview(box):
    # Explicit edge list. Overlay this file on the original receptor without alignment.
    text=['REMARK Vina box. Units Angstrom.']
    edges=[]
    j,res,key=0,'VNA','vina_size_A'
    for i in range(8):
        n=8*j+i+1
        point=[c+box[key][k]*(.5 if i&(1<<k) else -.5) for k,c in enumerate(box['center_A'])]
        require(all(-999.999<=v<=9999.999 for v in point),'Outside box preview PDB range')
        text.append(f'HETATM{n:5d}  C{i+1:<2} {res} {res[0]}{j+1:4d}    '+
                    ''.join(f'{v:8.3f}' for v in point)+'  1.00  0.00           C')
        edges.append('CONECT'+f'{n:5d}'+''.join(f'{(i^axis)+1+8*j:5d}' for axis in (1,2,4)))
    return '\n'.join(text+edges+['END',''])
