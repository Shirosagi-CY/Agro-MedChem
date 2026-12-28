"""Generate a separate mode B export, validate EM1, and never start mdrun."""
from decimal import Decimal as D
from pathlib import Path
import re,shutil
import numpy as np
import em,review252,charge_io,protocol251 as pt,static251 as check,static243 as ev
import receptor24 as rec,assembly24 as asm
from mw import require,read,save,sha,scratch
from poses import validate_xyz,csvrows
from stereo_map import labels,stereo,placed

MODES={'preview':'PROTECTED PREVIEW','benchmark':'TEMPLATE TEST ONLY','prepare':'EM1 PREPARED'}
GUARDS={'preview':'AGRO_P252_PREVIEW','benchmark':'AGRO_P252_TEMPLATE'}


def header(mode):
    return '; P2.5.2 | '+MODES[mode]+'\n'


def wrap(body,mode):
    if mode=='prepare':
        return header(mode)+body
    return header(mode)+'#ifdef '+GUARDS[mode]+'\n'+body+'#endif\n'


def tail(file):
    title,sep,text=file.read_text('utf8').partition('\n')
    require(title.startswith('; P2.') and sep,'Expected an archived topology header')
    return text


def ligand(source,p,rows,q,mode):
    template=mode=='benchmark'
    require((q is not None or mode=='preview') and (q is None or any(q)),'Verified values required')
    types=[r['gaff2_type' if template else 'system_type'] for r in rows]
    values=q if q is not None else [D(0)]*len(rows)
    body=tail(source)
    start='#ifdef '+('AGRO_STATIC_CHECK' if template else 'AGRO_P24_PREVIEW')+'\n'
    end='#ifdef POSRES_LIG\n#include "posre_lig.itp"\n#endif\n#endif\n'
    require(body.startswith(start) and body.endswith(end),'Unknown ligand guards')
    atoms,terms=charge_io.inspect(body,p,types,values)
    body=body[len(start):-len(end)]
    require('#' not in body and all(r[6]==format(v,'.11f') for r,v in zip(atoms,values)),
            'Invalid source charge precision or directives')
    # Render in ITP order. Never assign the reference permutation a second time.
    index=iter(values)
    def write(m):
        return m[1]+format(next(index),'.11f')+m[2]
    new,n=re.subn(r'(?m)^([ \t]*\d+[ \t]+\S+[ \t]+1[ \t]+LIG[ \t]+\S+[ \t]+\d+[ \t]+)\S+([ \t]+[^\n]+)$',write,body)
    require(n==len(rows) and new==body and charge_io.inspect(new,p,types,values)==(atoms,terms),
            'Atom, parameter or charge changed in export')
    return wrap(new,mode)


def receptor(folder,mode):
    data={'project.itp':header(mode)+tail(folder/'project.itp')}
    for c in 'BCD':
        name='chain_'+c+'.itp'
        old=tail(folder/name)
        part,sep,rest=old.partition('; Include Position restraint file\n')
        require(sep and rest.strip()=='#ifdef POSRES\n#include "posre_Protein_chain_'+c+'.itp"\n#endif'
                and '#' not in part,'Unexpected legacy chain restraints')
        data[name]=header(mode)+part
    return data


def parameters(cfg,mode,phase='EM1'):
    params=pt.parameters(cfg,phase)
    macro=params.pop('define').split()
    require(macro.pop(0)=='-DAGRO_P24_PREVIEW','Unexpected macros')
    if mode=='prepare':
        params['nsteps']=cfg[phase]['nsteps']
    else:
        macro.insert(0,'-D'+GUARDS[mode])
    if macro:
        params['define']=' '.join(macro)
    return params


def mdp(params,mode):
    return header(mode)+''.join(f'{k:<20} = {v}\n' for k,v in params.items())


def topology(source,stages,mode,phase='EM1'):
    # Subsequent stages require a previously accepted endpoint in P2.5.3.
    txt=source.read_text('utf8')
    start='#ifdef AGRO_P24_PREVIEW\n'
    require(txt.count(start)==1 and txt.endswith('#endif\n'),'Unexpected preview topology')
    body=txt.split(start)[1][:-len('#endif\n')]
    require(body.count(' ionized preview\n')==1,'Wrong system title')
    title=MODES[mode] if phase=='EM1' else 'PREPARED'
    body=body.replace(' ionized preview\n',' '+phase+' '+title+'\n')
    files={k.name:k.read_text('utf8').split('\n',1)[1] for k in stages.glob('posre_*.itp')}
    require(sorted(re.findall(r'#include "(posre_[^"]+)"',body))==sorted(files),'Unknown restraint include')
    out={k:header(mode)+v for k,v in files.items()}
    out['topol.top']=wrap(body,mode)
    return out


def commands(active,template):
    cmd=['grompp','-f','em1.mdp','-c','system.gro','-p','topol.top','-pp','expanded.top',
         '-po','effective.mdp','-o','em1.tpr']
    if active:
        cmd+=['-r','system.gro']
    if not template:
        cmd+=['-n','index.ndx']
    return [cmd,['dump','-s','em1.tpr']]


def compile_em1(folder,mode,params,tools,verify):
    formal=mode=='prepare'
    template=mode=='benchmark'
    require(params['integrator']=='steep' and (params['nsteps']>0 if formal else params['nsteps']==0),
            'Unexpected EM1 settings')
    active='-DPOSRES_' in params.get('define','')
    steps=commands(active,template)
    em.preview.emit(folder,'commands.json',dict(argv=steps,mode=mode,temporary_tpr=not formal,
        compiled_steps=params['nsteps'],steps_executed=0,mdrun=False),verify)
    if not verify:
        with scratch('agro252_') as root:
            wd=root/'member'
            wd.mkdir()
            if not template:
                shutil.copytree(folder.parent/'receptor',root/'receptor')
            for f in folder.iterdir():
                if f.suffix in ('.top','.itp','.mdp','.gro','.ndx'):
                    shutil.copyfile(f,wd/f.name)
            log=rec.execute(*tools,steps[0],wd)
            ev.check_log(log,0)
            save(folder/'grompp.log',log)
            save(folder/'effective.mdp',(wd/'effective.mdp').read_text('utf8',errors='replace'))
            ev.archive(folder/'expanded.txt.gz',(wd/'expanded.top').read_text('utf8'))
            ev.archive(folder/'dump.txt.gz',rec.execute(*tools,steps[1],wd))
            if formal:
                shutil.copyfile(wd/'em1.tpr',folder/'em1.tpr')
    log=(folder/'grompp.log').read_text('utf8')
    ev.check_log(log,0)
    require('grompp' in log and '-maxwarn' not in log and ('-r system.gro' in log)==active,'Compilation log mismatch')
    dump=ev.archive(folder/'dump.txt.gz')
    if formal and verify:
        with scratch('tpr252_') as tmp:
            shutil.copyfile(folder/'em1.tpr',tmp/'em1.tpr')
            actual=rec.execute(*tools,steps[1],tmp)
            require(actual.partition('inputrec:')[2]==dump.partition('inputrec:')[2] or
                normalized(actual)==normalized(dump),'EM1 TPR and archived dump differ')
    check.method_values((folder/'effective.mdp').read_text('utf8'),dump.partition('topology:')[0],params)
    return dump,ev.archive(folder/'expanded.txt.gz')


def normalized(text):
    require('inputrec:' in text,'Missing compiled settings')
    return re.sub(r'(?m)^GROMACS reminds you:.*$','',text.partition('inputrec:')[2])


def trace(p,rows,q,dump_block,expanded,mode):
    out=[]
    values=q if q is not None else [D(0)]*len(rows)
    readback=ev.charge_readback(dump_block,values)
    atoms=ev.templates(expanded,['LIG'])['LIG']
    require(len(atoms)==len(rows),'Wrong number of ligand atoms')
    for j,(r,atom,value,ab) in enumerate(zip(rows,atoms,values,readback),1):
        require(len(atom)==8 and int(atom[0])==j==int(r['itp_row']) and atom[4]==r['atom']
                and D(atom[6])==value,'Expanded charge or identity mismatch')
        item={k:r.get(k,'') for k in ('molecule','pose_id','atom','element','member_row','reference_row',
             'parent_row','reference_parent','parent_system','itp_row','system_row','dump_index',
             'gas_file_row','water_file_row','gas_e','water_e','resp2_e')}
        item.update(mode=mode,charge_source='ZERO_PLACEHOLDER' if q is None else 'RESP2(0.5)',
                    expanded_e=atom[6],dump_A_e=ab['q_e'],dump_B_e=ab['qB_e'],error_e=ab['error_e'],tol_e=ab['tol_e'])
        out.append(item)
    return out


def member(a,doc,out,p,rows,q,mode,tools,verify):
    name=p['molecule']
    formal=mode=='prepare'
    folder=out/name
    src=a.repaired/name
    stage=a.stages/name/'EM1'
    if not verify:
        folder.mkdir()
    emit=lambda key,v:em.preview.emit(folder,key,v,verify)
    params=parameters(doc['protocol'],mode)
    files=topology(stage/'stage.top',stage,mode)
    files.update({'ligand_types.itp':header(mode)+tail(src/'ligand_types.itp'),
        'ligand.itp':ligand(src/'ligand.itp',p,rows,q,mode),'em1.mdp':mdp(params,mode)})
    for key,val in files.items():
        if formal:
            require(not any(k in val for k in ('AGRO_','WAITING_RESP2','PREVIEW','NONPHYSICAL','AGRO_PENDING')),
                    'Legacy preview or marker in formal topology')
        emit(key,val)
    for f in ('index.ndx','original-pose.sdf','original-atoms.csv','system-map.csv.gz'):
        em.repair.copy_checked(src/f,folder/f,verify)
    original=(src/'ionized.gro').read_text('ascii')
    emit('system.gro','P2.5.2 | '+MODES[mode]+' | '+name+'\n'+original.partition('\n')[2])
    require((folder/'system.gro').read_bytes().split(b'\n',1)[1]==(src/'ionized.gro').read_bytes().split(b'\n',1)[1],
            'Coordinate records changed')
    dump,expanded=compile_em1(folder,mode,params,tools,verify)
    parts=ev.blocks(dump)
    ff=check.functions(parts[0])
    base=check.baseline(stage)
    require(expanded.count(' EM1 '+MODES[mode]+'\n')==1,'Unexpected expanded title')
    top,restr=check.expanded_data(expanded.replace(' EM1 '+MODES[mode]+'\n',' ionized preview\n'))
    require((top,check.invariant(parts,ff))==base,'Molecular or force field definitions changed')
    sol=csvrows(a.dry/name/'system-map.csv')
    selected=pt.selections(sol,doc['protocol']['EM1'])
    xyz=em.accept.geo_coords(src)
    coords=check.vectors(parts[-1],'x',len(xyz))
    require(np.allclose(coords,xyz,rtol=6e-6,atol=1e-6) and
        np.allclose(check.vectors(parts[-1],'box',3),read(a.repaired/'manifest.json')['box']['cell_nm'],
                    atol=.00006,rtol=0),'Compiled coordinates or box changed')
    counts=check.restraints(parts,ff,restr,selected,sol,coords)
    baseline=doc['members'][name]['stages']['EM1']['static']
    require(counts==baseline['counts'] and check.digest(coords.tobytes().hex())==baseline['coordinates_sha256'],
            'Changed EM1 selection or atom order')
    lig=coords[[int(r['system_row'])-1 for r in rows]]*10
    validate_xyz(p['mol'],lig)
    mapping=trace(p,rows,q,parts[4],expanded,mode)
    status=dict(molecule=name,pose_id=p['pose_id'],atoms=len(coords),cip=labels(stereo(placed(p['mol'],lig))),
        restraints=counts,ligand_atoms=len(rows),hydrogens=sum(r['element']=='H' for r in rows),
        charge_status=doc['charge_status'],sum_resp2_e=str(sum(q)) if q is not None else '',
        max_print_error_e=str(max(D(r['error_e']) for r in mapping)),same_coordinates=True,
        compiled_steps=params['nsteps'],steps_executed=0,mdrun=False,
        em1_tpr_sha256=sha(folder/'em1.tpr') if formal else None)
    emit('checks.json',status)
    return status,mapping
