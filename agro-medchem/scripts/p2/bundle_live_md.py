"""Build new GROMACS structures from sealed components. Only zero-step grompp here."""
import copy
import re
import os
import shutil
import subprocess
import time
import numpy as np
from scipy.spatial import cKDTree
from assets_live_md import (N, NPROT, NLIG, MEMBERS, CHAINS, FF, read, save, sha, require, table,
                            sections, library, inspect, charges)
from geometry243 import cell_text, raw_gro, clearance, salt, water_blocks, neighbours, coords
from poses import validate_xyz
import protocol251 as em
import protocol261 as eq

TOPICS=('force_field','N7','N8','simplified_model','protonation','geometry','charge_mapping')
SCHEMA='agro-pyd-live-1'
PREFIX='PYD_'
STEPS=50_000_000


def invoke(gmx,wd,argv,stem,stdin='',threads=1):
    cmd=[str(gmx)]+[str(x) for x in argv]
    env=dict(os.environ,GMX_MAXBACKUP='-1',OMP_NUM_THREADS=str(threads),LC_ALL='C')
    support=gmx.resolve().parent.parent/'share/gromacs/top'
    if (support/'spc216.gro').is_file():
        env['GMXLIB']=str(support)
    log=wd/(stem+'.stdout')
    with log.open('ab') as f:
        f.write((' '.join(cmd)+'\n').encode('utf8'))
        f.flush()
        result=subprocess.run(cmd,input=stdin.encode(),cwd=wd,stdout=f,stderr=subprocess.STDOUT,env=env)
    if result.returncode:
        with log.open('rb') as f:
            f.seek(max(0,log.stat().st_size-2400))
            raise RuntimeError(f'{log} return {result.returncode}\n'+f.read().decode('utf8','replace'))
    return log


def version(gmx,out):
    log=invoke(gmx,out,['--version'],'gromacs').read_text('utf8',errors='replace')
    v=re.search(r'GROMACS version:\s*(\S+)',log)
    gpu=re.search(r'GPU support:\s*([^\r\n]+)',log)
    require(v and gpu,'GROMACS version information unavailable')
    return dict(version=v[1],gpu=gpu[1].strip(),sha256=sha(gmx))


def protocol(route,barostat,seed):
    cfg={k.lower():v for k,v in em.STAGES.items()}
    cfg.update({k.lower():dict(eq.DEFAULTS[k]) for k in eq.PHASES})
    cfg['npt1']['pcoupl']=cfg['npt2']['pcoupl']=barostat
    if route=='short':
        del cfg['npt1'],cfg['npt2']
        cfg['npt']=dict(cfg.pop('npt3'),duration_ps=100.)
    cfg['prod']=dict(eq.DEFAULTS['NPT3'],duration_ps=100000.)
    start=0
    result={}
    for j,(name,r) in enumerate(cfg.items()):
        p=dict(em.BASE)
        if name.startswith('em'):
            p.update({k:r[k] for k in em.TERMS})
        else:
            prod=name=='prod'
            vel=name=='nvt'
            steps=int(r['duration_ps']*500)
            p.update({'integrator':'md','dt':.002,'nsteps':steps,'init-step':start,
                'tinit':0,'constraints':'h-bonds','constraint-algorithm':'lincs','lincs-order':4,'lincs-iter':1,
                'continuation':'no' if vel else 'yes','gen-vel':'yes' if vel else 'no',
                'ld-seed':seed+j,'tcoupl':'V-rescale','tc-grps':'Protein_LIG Water_and_ions',
                'tau-t':'1 1','ref-t':'300 300','pcoupl':r['pcoupl'],
                'nstcalcenergy':100 if prod else 50,'nstenergy':500 if prod else 50,
                'nstlog':5000 if prod else 500,'nstxout-compressed':5000 if prod else 1000,
                'compressed-x-precision':1000,'nstxout':0,'nstvout':0,'nstfout':0})
            if vel:
                p.update({'gen-temp':300,'gen-seed':seed})
            else:
                p.update({'pcoupltype':'isotropic','tau-p':r['tau_p_ps'],'ref-p':1,'compressibility':'4.5e-5'})
                if r['protein_k']:
                    p['refcoord-scaling']='com'
            start+=steps
        if r['protein_k']:
            p['define']='-DRESTRAIN_'+name.upper()
        result[name]=dict(mdp=p,restraints={k:r[k] for k in ('protein','protein_k','ligand','ligand_k')})
    require(result['prod']['mdp']['nsteps']==STEPS,'Require 100 ns production')
    return result


def mdp(data):
    return ''.join(f'{k} = {v}\n' for k,v in data.items())


def render(d):
    return '\n'.join('[ '+k+' ]\n'+''.join(' '.join(r)+'\n' for r in rows) for k,rows in d.items())


def position(d,ligand,plan):
    s=render(d)
    target='ligand' if ligand else 'protein'
    for name,v in plan.items():
        r=v['restraints']
        k=r[target+'_k']
        if not k:
            continue
        mask=r[target]
        selected=[t[0] for t in d['atoms'] if (mask=='heavy' and float(t[7])>2.1)
                  or (mask=='backbone' and t[4] in em.BACKBONE) or (mask=='ca' and t[4]=='CA')]
        require(selected and len(selected)<len(d['atoms']),'Invalid restraint selection')
        s+=f'\n#ifdef RESTRAIN_{name.upper()}\n[ position_restraints ]\n'
        s+=''.join(f'{i} 1 {k:g} {k:g} {k:g}\n' for i in selected)+'#endif\n'
    return s


def topology(out,lib,p,rows,plan):
    for f in FF:
        shutil.copyfile(lib['ff']/f,out/f)
    for c in CHAINS:
        save(out/('chain_'+c+'.itp'),position(lib['chains'][c],False,plan))
    d,t=copy.deepcopy(lib['ligand']),copy.deepcopy(lib['types'])
    for ty in t['atomtypes']:
        ty[0]=PREFIX+ty[0]
    for i,(a,r) in enumerate(zip(d['atoms'],rows),1):
        require(a[0]==str(i) and r['system_row']==NPROT+i and a[4]==r['atom'],'Atom order changed')
        a[1]=PREFIX+a[1]
        a[6]=r['resp2_e']
    require(len(rows)==NLIG and abs(sum(float(a[6]) for a in d['atoms']))<1.e-5,'Wrong net ligand charge')
    save(out/'ligand.itp',position(d,True,plan))
    save(out/'ligand_types.itp',render(t))
    require(sections(out/'ligand.itp')['atoms']==d['atoms'],'Ligand itp readback mismatch')
    table(out/'charge-map.csv',rows)
    shutil.copyfile(lib['protein']/'protein-map.csv',out/'protein-map.csv')
    shutil.copyfile(p['source']/'pose.sdf',out/'pose.sdf')
    shutil.copyfile(p['source']/'pose.json',out/'pose.json')


def top(waters=0,ions=None):
    includes=['ffnonbonded','ffbonded','ligand_types','chain_B','chain_C','chain_D','ligand','spce','ions']
    s='#define _FF_AMBER\n#define _FF_AMBER99SBILDN\n[ defaults ]\n1 2 yes 0.5 0.833333333333\n'
    s+=''.join('#include "'+x+'.itp"\n' for x in includes)
    s+='\n[ system ]\n3ABV (B C D) and Pyd\n[ molecules ]\n'
    s+=''.join('Protein_chain_'+c+' 1\n' for c in CHAINS)+'LIG 1\n'
    if waters:
        s+=f'SOL {waters}\n'
    if ions:
        s+=f"NA {ions['NA']}\nCL {ions['CL']}\n"
    return s


def ndx(groups):
    s=''
    for k,g in groups.items():
        s+=f'[ {k} ]\n'
        for i in range(0,len(g),15):
            s+=' '.join(map(str,g[i:i+15]))+'\n'
    return s


def box(lib,poses):
    origin=lib['xyz'].mean(axis=0)/10
    edge=11.814
    m=np.array([[edge,0,0],[0,edge,0],[edge/2,edge/2,edge/np.sqrt(2)]]).round(5)
    shift=(m.sum(0)/2-origin).round(8)
    for p in poses.values():
        x=np.vstack((lib['xyz'],p['xyz']))/10+shift
        require(clearance(x-m.sum(0)/2,m)>=1.2-1.e-6,'Pose exceeds the audited 1.2 nm margin')
    return m,shift


def labels(lib,p):
    rows=[f"{int(r['resid']):5}{r['residue']:<5}{r['atom']:>5}" for r in lib['atoms']]
    rows+=[f"{1:5}{'LIG':<5}{n:>5}" for n in p['names']]
    return rows


def gro(labels,xyz,m):
    lines=['3ABV mode B and Pyd',str(len(labels))]
    require(len(labels)==len(xyz) and np.isfinite(xyz).all(),'Inconsistent coordinate count')
    lines.extend(f'{s[:15]}{j%100000:5}'+''.join(f'{x:13.8f}' for x in point)
                 for j,(s,point) in enumerate(zip(labels,xyz),1))
    return '\n'.join(lines+[cell_text(m)])+'\n'


def no_clashes(water,solute,m):
    """Exclude complete waters in close contact across the skew cell; no solute editing."""
    w=water.reshape(-1,3,3)
    oxygen=w[:,0]
    ow=cKDTree(oxygen)
    # Check the closest molecule pairs including images on opposite faces.
    bad=set()
    for shift in np.vstack((np.zeros(3),neighbours(m))):
        if np.linalg.norm(np.maximum(np.abs(shift)-np.ptp(oxygen,axis=0),0))>.36:
            continue
        pairs=ow.sparse_distance_matrix(cKDTree(oxygen+shift),.36,output_type='coo_matrix')
        i,j=pairs.row,pairs.col
        keep=i<j
        i,j=i[keep],j[keep]
        if len(i):
            d=np.linalg.norm(w[i,:,None,:]-w[j,None,:,:]-shift,axis=3)
            reject=np.any(d<np.array([[.223,.135,.135],[.135,.09,.09],[.135,.09,.09]]),axis=(1,2))
            bad.update(j[reject].tolist())
    # GROMACS solvate can retain waters adjacent to a translated solute.
    so=cKDTree(solute)
    for shift in np.vstack((np.zeros(3),neighbours(m))):
        # solvate uses the brick, so include translations for solute contacts too.
        x=oxygen+shift
        lower=solute.min(0)-.35
        upper=solute.max(0)+.35
        sel=np.flatnonzero(np.all((x>=lower)&(x<=upper),axis=1))
        if len(sel):
            dist=so.query(w[sel]+shift,distance_upper_bound=.25)[0]
            bad.update(sel[np.any(dist<np.array([.17,.119,.119]),axis=1)].tolist())
    return np.repeat(~np.isin(np.arange(len(w)),list(bad)),3)


def tpr_check(gmx,out,stem,nsteps):
    previous=out/(stem+'-readback.stdout')
    if previous.exists():
        previous.rename(out/(stem+'-readback-'+str(time.time_ns())+'.stdout'))
    log=invoke(gmx,out,['dump','-s',stem+'.tpr'],stem+'-readback')
    # Read molecular blocks and discard full coordinate arrays from the in-memory report.
    with log.open(encoding='utf-8',errors='replace') as f:
        lines=[]
        for s in f:
            if s.lstrip().startswith('x ('):
                break
            lines.append(s)
    header,*blocks=re.split(r'(?m)^\s*moltype \(\d+\):\s*$', ''.join(lines))
    require(re.search(r'(?m)^\s*nsteps\s*=\s*'+str(nsteps)+r'\s*$',header),'Wrong TPR step count')
    order=re.findall(r'moltype\s*=\s*\d+ "([^"]+)"\s+#molecules\s*=\s*(\d+)',header)
    require(order==[tuple(row) for row in sections(out/'topol.top')['molecules']]
            and len(blocks)==len(order)==7,'Unexpected compiled molecular blocks')
    for block,k in zip(blocks,['chain_B','chain_C','chain_D','ligand']):
        names=re.findall(r'atom\[\s*(\d+)\]=\{name="([^"]+)"',block)
        types=re.findall(r'\btype\[\s*(\d+)\]=\{name="([^"]+)",nameB="([^"]+)"',block)
        qs=re.findall(r'atom\[\s*(\d+)\]=\{type=[^\n]*? q=\s*([^,]+), mB=\s*([^,]+), qB=\s*([^,]+),',block)
        rows=sections(out/(k+'.itp'))['atoms']
        require(len(names)==len(qs)==len(types)==len(rows),'Wrong TPR atom count in '+k)
        for i,(row,name,typ,q) in enumerate(zip(rows,names,types,qs)):
            require(name[0]==typ[0]==q[0]==str(i) and name[1]==row[4] and typ[1]==typ[2]==row[1]
                    and q[1]==q[3] and abs(float(q[1])-float(row[6]))<2.e-6,
                    'TPR identity/charge mismatch in '+k+' '+str(i+1))
    log.unlink()
    return dict(molecules=order,solute_atoms=N,atom_order_charge_verified=True)


def solvate(gmx,out,lib,p,m,shift):
    x=np.vstack((lib['xyz'],p['xyz']))/10+shift
    base=labels(lib,p)
    save(out/'complex.gro',gro(base,x,m))
    save(out/'complex.top',top())
    invoke(gmx,out,['solvate','-cp','complex.gro','-cs','spc216.gro','-o','solvent.gro'],'solvate')
    water,w,delta=raw_gro((out/'solvent.gro').read_text('ascii'),m,base,x,p)
    nw=water_blocks(water,3)
    mask=no_clashes(w,x,m)
    keep=[s for s,b in zip(water,mask) if b]
    count=water_blocks(keep,3)
    require(count>0.96*nw,'Unexpected loss of solvent during PBC filtering')
    save(out/'pruned.gro',gro(base+keep,np.vstack((x,w[mask])),m))
    save(out/'water.ndx',ndx({'SOL':range(N+1,N+3*count+1)}))
    save(out/'preion.top',top(count))
    ions=salt(float(np.linalg.det(m)),.154,9)
    neutral=dict(em.BASE,nsteps=0,coulombtype='Cut-off')
    save(out/'ions.mdp',mdp(neutral))
    invoke(gmx,out,['grompp','-f','ions.mdp','-c','pruned.gro','-p','preion.top',
                   '-o','ions.tpr','-po','ions-used.mdp'],'preion')
    invoke(gmx,out,['genion','-s','ions.tpr','-o','ions.gro','-n','water.ndx','-np',ions['NA'],
           '-nn',ions['CL'],'-pname','NA','-nname','CL','-seed',243,'-rmin',.6],'genion','SOL\n')
    wet,y,delta2=raw_gro((out/'ions.gro').read_text('ascii'),m,base,x,p)
    after=count-ions['water_replaced']
    require(after==water_blocks(wet[:after*3],3) and
            [s[10:15].strip() for s in wet[after*3:]]==['NA']*ions['NA']+['CL']*ions['CL'],
            'Invalid ionization order or count')
    total=N+len(wet)
    save(out/'topol.top',top(after,ions))
    save(out/'system.gro',gro(base+wet,np.vstack((x,y)),m))
    restored=coords((out/'system.gro').read_text('ascii').splitlines()[2:2+N],8)
    require(np.max(abs(restored-x))<1e-8,'Loss of original pose coordinates')
    validate_xyz(p['mol'],(restored[NPROT:]-shift)*10)
    save(out/'index.ndx',ndx({'System':range(1,total+1),'Protein_LIG':range(1,N+1),
        'Protein':range(1,NPROT+1),'LIG':range(NPROT+1,N+1),'Water_and_ions':range(N+1,total+1)}))
    save(out/'static.mdp',mdp(dict(em.BASE,nsteps=0)))
    invoke(gmx,out,['grompp','-f','static.mdp','-c','system.gro','-p','topol.top',
               '-o','static.tpr','-po','static-used.mdp','-pp','expanded.top'],'static')
    check=tpr_check(gmx,out,'static',0)
    return dict(salt=ions,total_atoms=total,water_count=after,excluded_waters=nw-count,
        gmx_rounding_nm=max(delta,delta2),restored_coordinates=True,static=check)


def assemble(a):
    lib=library(a.assets)
    poses,doc=inspect(lib,a.job)
    require(all(x['pass_minimum'] for info in doc['members'].values() for x in info['contacts']),
            'Severe protein-ligand clash; inspect the chosen Vina pose')
    values,proof=charges(poses,a.job,a.analysis)
    require(proof['job_sha256']==doc['job_sha256'],'Changed quantum job')
    require(0<a.seed<2**31-100,'Invalid random seed')
    m,shift=box(lib,poses)
    a.out.mkdir(parents=True)
    build=version(a.gmx,a.out)
    barostat=a.barostat
    if barostat=='auto':
        barostat='C-rescale' if int(build['version'][:4])>=2022 else 'Berendsen'
    doc.update(schema=SCHEMA,gromacs=build,resp2=proof,route=a.route,barostat=barostat,
               cell_nm=m.tolist(),translation_nm=shift.tolist(),review_required=True)
    for j,(name,p) in enumerate(poses.items()):
        out=a.out/name
        out.mkdir()
        rows=values[name]
        plan=protocol(a.route,barostat,a.seed+10*j)
        topology(out,lib,p,rows,plan)
        info=solvate(a.gmx,out,lib,p,m,shift)
        for stage,opts in plan.items():
            save(out/(stage+'.mdp'),mdp(opts['mdp']))
        doc['members'][name].update(assembly=info,protocol=plan,
            hydrogens=[r for r in rows if r['member_row'] in (28,29)],
            net_charge_e=sum(float(r['resp2_e']) for r in rows),
            files={f.name:sha(f) for f in sorted(out.iterdir()) if f.is_file()})
    save(a.out/'evidence.json',doc)
    save(a.out/'review-template.json',dict(evidence_sha256=sha(a.out/'evidence.json'),
        decisions={k:dict(decision='pending',reviewer='',reason='') for k in TOPICS}))
    return dict(status='REVIEW_REQUIRED',out=str(a.out),mdrun=False)
