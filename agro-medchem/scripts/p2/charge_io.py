"""Single-column ITP update and static GROMACS readback for P2 topology drafts."""
from decimal import Decimal as D
import re, shutil, subprocess
import numpy as np
import ligands, leap_top, topology
from mw import require, save, sha, scratch
from poses import validate_xyz
from resp_source import net

TEXT_FILES=('ligand.top','ligand_types.itp','ligand.itp','posre_lig.itp')
MDP=('integrator = md\nnsteps = 0\ngen-vel = no\ncontinuation = yes\n'
     'define = -DAGRO_STATIC_CHECK -DPOSRES_LIG\ncutoff-scheme = Verlet\n'
     'pbc = xyz\nrcoulomb = 1.0\nrvdw = 1.0\nconstraints = none\n')


def sections(text):
    result=[]
    for line in text.splitlines():
        data=line.partition(';')[0].strip()
        if not data or data.startswith('#'):
            continue
        if data.startswith('['):
            require(data.endswith(']'),'Malformed topology section')
            result.append((data.strip('[] ').strip(),[]))
        else:
            require(result,'Unexpected GROMACS data')
            result[-1][1].append(data.split())
    return result


def inspect(body,p,types,q):
    atoms=[]
    entries={s:[] for s in topology.ARITY}
    for key,lines in sections(body):
        if key=='atoms':
            require(not atoms,'Repeated [ atoms ]')
            atoms=lines
        elif key in ('bonds','angles','dihedrals','pairs'):
            for r in lines:
                sec=('impropers' if r[4]=='4' else 'propers') if key=='dihedrals' else key
                size=topology.ARITY[sec]
                fn,width=topology.SPEC[sec]
                require(len(r)==width and r[size]==fn,'Unexpected fields, explicit pair charges or function')
                entries[sec].append((tuple(map(int,r[:size])),tuple(r[size:]),''))
        else:
            require(key in ('moleculetype','defaults','atomtypes','system','molecules','position_restraints'),
                    'Unexpected topology section '+key)
    require(len(atoms)==len(q)==len(types)==len(p['names']),'Missing or duplicated atom')
    for i,(r,name,ty,val) in enumerate(zip(atoms,p['names'],types,q),1):
        require(len(r)==8 and r[:6]==[str(i),ty,'1','LIG',name,str(i)] and float(r[7])>0,
                'Atom, type, mass or B-state columns changed at row '+str(i))
        require(r[6]=='AGRO_PENDING' if val is None else D(r[6])==val,
                'ITP charge mismatch at '+name)
    topology.coverage(p,entries)
    return atoms,entries


def make_text(src,p,types,q,probe,template):
    mode='NONPHYSICAL ROW TEST' if probe else ('P0 TEMPLATE TEST' if template else 'CONFIRMED POSE')
    label='TEST ONLY' if probe else 'RESP2(0.5) | REVIEW_PARAMETERS'
    result={}
    for f in TEXT_FILES:
        text=(src/f).read_text('utf8')
        line,content=text.split('\n',1)
        require(line.startswith('; P2.2.2 GAFF 2.2.30 | ') and 'WAITING_RESP2' in line,
                'Need original protected P2.2.2 input')
        header='; P2.3 GAFF 2.2.30 | '+line.split('|')[1].strip()+' | '+mode+' | '+label+' | NO PRODUCTION USE\n'
        if f=='ligand.itp':
            orig,old=inspect(content,p,types,[None]*len(q))
            require(content.startswith('#ifdef AGRO_STATIC_CHECK\n#define AGRO_PENDING 0.0000000000\n')
                    and content.endswith('#undef AGRO_PENDING\n#endif\n'),'Missing draft protection')
            content=content.replace('#define AGRO_PENDING 0.0000000000\n','').replace('#undef AGRO_PENDING\n','')
            idx=iter(q)
            content,n=re.subn(r'(?m)(?<= )AGRO_PENDING(?= )',lambda m:format(next(idx),'.11f'),content)
            require(n==len(q) and 'AGRO_PENDING' not in content,'Placeholder count mismatch')
            actual,after=inspect(content,p,types,q)
            require(old==after and all(a[:6]+a[7:]==b[:6]+b[7:] for a,b in zip(orig,actual)),
                    'Non-charge fields changed')
        result[f]=header+content
    return result


def compile_static(src,p,texts,dest,gmx):
    dest.mkdir()
    with scratch('gmx_p23_') as wd:
        for name,text in texts.items():
            save(wd/name,text)
        edge=max(12.,float(np.ptp(p['xyz'],axis=0).max()/10+4))
        lines=(src/'ligand.gro').read_text('utf8').splitlines()
        save(wd/'check.gro','\n'.join(lines[:-1])+'\n'+(' %12.6f'%edge)*3+'\n')
        save(wd/'check.mdp',MDP)
        save(dest/'check.mdp',MDP)
        commands=[]
        for cmd,log in [(['grompp','-f','check.mdp','-p','ligand.top','-c','check.gro',
                          '-r','check.gro','-pp','expanded.top','-o','check.tpr'],'preprocess.log'),
                        (['dump','-s','check.tpr'],'readback.log')]:
            commands.append([str(gmx)]+cmd)
            res=subprocess.run(commands[-1],cwd=wd,stdin=subprocess.DEVNULL,
                               stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=100)
            raw=(res.stdout+b'\n'+res.stderr).decode(errors='replace').replace('\r','')
            save(dest/log,raw)
            require(res.returncode==0 and not re.search(r'(?im)^\s*WARNING\b',raw),
                    'Failed grompp/dump or unexpected warning, inspect '+str(dest/log))
        shutil.copyfile(wd/'expanded.top',dest/'expanded.txt')
        save(dest/'commands.json',dict(commands=commands,gmx_sha256=sha(gmx),temporary_box_nm=edge,
             mdrun=False,steps_executed=0))


def read_dump(text,p,types,q):
    def get(pattern):
        pairs=re.findall(pattern,text,re.M)
        require([int(i) for i,v in pairs]==list(range(len(q))),'Missing or reordered dump records')
        return [v for i,v in pairs]
    names=get(r'^\s*atom\[\s*(\d+)\]=\{name="([^"]+)"')
    atomtypes=get(r'^\s*type\[\s*(\d+)\]=\{name="([^"]+)"')
    require(names==p['names'] and types==atomtypes,'Dump atom name or type differs')
    xyz=np.array([v.split(',') for v in get(r'^\s*x\[\s*(\d+)\]=\{([^}]+)\}')],float)*10
    require(np.allclose(xyz,p['xyz'],rtol=6.e-6,atol=1.e-5),'Dump coordinates differ from original')
    validate_xyz(p['mol'],xyz)
    vals=[]
    for field in ('q','qB'):
        vals.append(get(r'^\s*atom\[\s*(\d+)\]=\{type=.*?\b'+field+r'=\s*([^,]+),'))
    out=[]
    for i,(a,b,target) in enumerate(zip(*vals,q),1):
        x,y=D(a),D(b)
        require(x.is_finite() and x==y and re.fullmatch(r'-?\d\.\d{5,}[eE][+-]\d+',a.strip()),
                'Non-finite, low-precision or different A/B state charge at row '+str(i))
        # Printed decimal half-unit plus the actual possible float32 conversion error.
        single=D.from_float(float(np.float32(float(target))))
        tol=D('0.5').scaleb(x.as_tuple().exponent)+abs(single-target)
        require(abs(x-target)<=tol and (target!=0 or x==0),'TPR charge mismatch at row '+str(i))
        out.append((x,y,abs(x-target),tol))
    return out,float(np.max(abs(xyz-p['xyz'])))


def readback(src,folder,p,types,q,texts,probe):
    names,xyz=topology.gro(src/'ligand.gro',8)
    require(names==p['names'] and np.max(abs(xyz-p['xyz']))<5.01e-8,'Changed GRO coordinates')
    validate_xyz(p['mol'],xyz)
    if not probe:
        require(all((folder/f).read_text('utf8')==data for f,data in texts.items())
                and sha(src/'ligand.gro')==sha(folder/'ligand.gro'),'Changed topology or coordinates')
        texts={f:(folder/f).read_text('utf8') for f in texts}
    atoms,entries=inspect(texts['ligand.itp'],p,types,q)
    dest=folder/'static'
    require((dest/'check.mdp').read_text('utf8')==MDP,'Changed static settings')
    body=(dest/'expanded.txt').read_text('utf8')
    expanded=texts['ligand.top']
    for f in TEXT_FILES[1:]:
        expanded=expanded.replace('#include "'+f+'"',texts[f])
    require(sections(body)==sections(expanded),'Expanded topology changed atoms, parameters or interactions')
    pp,_=inspect(body,p,types,q)
    text=(dest/'readback.log').read_text('utf8')
    rows,error=read_dump(text,p,types,q)
    compiled=ligands.check_compiled(text,p,entries)
    torsions=leap_top.check_dump(dest/'readback.log',entries,atoms)
    target=0 if probe else p['charge']
    net([D(r[6]) for r in atoms],target,'ITP')
    net([D(r[6]) for r in pp],target,'expanded topology')
    residual=sum(v[0] for v in rows)-target
    require(abs(residual)<=sum(v[3] for v in rows)+D('.00001'),'TPR net charge outside printing bounds')
    return [(a[6],b[6],*v) for a,b,v in zip(atoms,pp,rows)],dict(
        interactions=compiled,torsions=torsions,max_coordinate_error_A=error,
        max_text_error_e='0',max_dump_error_e=str(max(v[2] for v in rows)),
        dump_sum_minus_target_e=str(residual),dump_sum_print_bound_e=str(sum(v[3] for v in rows)),
        steps_executed=0,mdrun=False)
