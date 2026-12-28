"""Compile only in scratch. Expand molecular blocks explicitly, including GROMACS 2020.6."""
from collections import Counter
from decimal import Decimal as D
import re,gzip,shutil
import numpy as np
import receptor24 as rec, leap_top
from poses import validate_xyz
from mw import save,require,scratch

MDP=('integrator = md\nnsteps = 0\ndt = 0.0005\ncontinuation = yes\ngen_vel = no\n'
     'constraints = none\ncutoff-scheme = Verlet\npbc = xyz\nrcoulomb = 1.0\nrvdw = 1.0\n'
     'define = -DAGRO_P24_PREVIEW')


def compile_static(root,name,cfg,tools,markers):
    gmx,lib=tools
    folder=root/name
    dest=folder/'static'
    dest.mkdir()
    with scratch('gmx24_') as tmp:
        wd=tmp/'member'
        wd.mkdir()
        (tmp/'receptor').mkdir()
        for f in (root/'receptor').glob('*.itp'):
            shutil.copyfile(f,tmp/'receptor'/f.name)
        for f in ('complex.gro','topol.top','ligand.itp','posre_lig.itp','ligand_types.itp'):
            shutil.copyfile(folder/f,wd/f)
        commands=[['editconf','-f','complex.gro','-bt',cfg['box'],'-box',str(cfg['edge_nm']),'-noc','-o','cell.gro']]
        save(dest/'editconf.log',rec.execute(gmx,lib,commands[0],wd))
        cell=(wd/'cell.gro').read_text('ascii').splitlines()[-1]
        save(dest/'cell.txt',cell+'\n')
        # Only use the cell vectors. Keep unshifted 8-decimal solute coordinates.
        save(wd/'check.gro','\n'.join((wd/'complex.gro').read_text('ascii').splitlines()[:-1]+[cell])+'\n')
        for tag in ('zero','markers'):
            mdp=MDP+(' -DPOSRES -DPOSRES_LIG' if tag=='zero' else '')+'\n'
            save(dest/(tag+'.mdp'),mdp)
            save(wd/(tag+'.mdp'),mdp)
            if tag=='markers':
                with (wd/'ligand.itp').open('w',encoding='ascii',newline='\n') as f:
                    f.write(markers)
            args=['grompp','-f',tag+'.mdp','-c','check.gro','-p','topol.top','-pp',tag+'.top','-o',tag+'.tpr']
            if tag=='zero':
                args+=['-r','check.gro']
            commands.append(args)
            log=rec.execute(gmx,lib,args,wd)
            require(not re.search(r'(?im)^\s*WARNING\b',log),'Review preprocessing warnings')
            save(dest/(tag+'.log'),log)
            commands.append(['dump','-s',tag+'.tpr'])
            dump=rec.execute(gmx,lib,commands[-1],wd)
            for k,data in [('dump',dump),('expanded',(wd/(tag+'.top')).read_text('utf8',errors='replace'))]:
                with gzip.open(dest/(tag+'-'+k+'.txt.gz'),'xb',compresslevel=3) as f:
                    f.write(data.encode('utf8'))
        save(dest/'commands.json',dict(commands=commands,mdrun=False,nsteps=0,temporary_tpr=True))


def vectors(cell,box,edge):
    a=list(map(float,cell.split()))
    require(len(a)==(3 if box=='cubic' else 9),'Incorrect cell field count')
    m=np.diag(a[:3])
    if len(a)==9:
        m[0,1],m[0,2],m[1,0],m[1,2],m[2,0],m[2,1]=a[3:]
    u=m/np.linalg.norm(m,axis=1)[:,None]
    target={'cubic':[0,0,0],'dodecahedron':[0,.5,.5],'octahedron':[1/3,-1/3,1/3]}[box]
    require(np.allclose(np.linalg.norm(m,axis=1),edge,rtol=0,atol=1.e-5) and
            np.allclose((u@u.T)[np.triu_indices(3,1)],target,atol=2.e-6),'Wrong validation cell')
    return m


def interactions(block,code):
    return [(int(t),tuple(int(x)+1 for x in ids.split())) for t,ids in re.findall(
             r'(?m)^\s*\d+\s+type=\s*(\d+) \('+code+r'\)[ \t]*([0-9 \t]+)$',block)]


def close(a,b):
    return abs(float(a)-float(b))<=max(1.e-13,abs(float(b))*6.e-6)


def check_lj(text,atomtypes,types,ids,block):
    # GROMACS may merge equivalent LJ types. Use compiled indices, not their text order.
    atnr=int(re.search(r'\batnr=(\d+)',text)[1])
    params={int(i):(float(a),float(b)) for i,a,b in re.findall(
        r'functype\[(\d+)\]=LJ_SR,\s+c6=\s*([^,]+),\s*c12=\s*(\S+)',text)}
    require(len(params)==atnr**2,'LJ combination matrix incomplete')
    def check(a,b,actual,scale):
        sa,ea=atomtypes[a]
        sb,eb=atomtypes[b]
        c=4*(ea*eb)**.5*scale
        require(all(close(x,c*((sa+sb)/2)**power) for x,power in zip(actual,[6,12])),
                'LJ mismatch '+a+'/'+b)
    for a in types:
        for b in ids:
            check(a,b,params[ids[a]*atnr+ids[b]],1.)
    special={int(i):(float(a),float(b)) for i,a,b in re.findall(
        r'functype\[(\d+)\]=LJ14,\s+c6A=\s*([^,]+),\s*c12A=\s*([^,]+)',text)}
    for n,(i,j) in interactions(block,'LJ14'):
        check(types[i-1],types[j-1],special[n],.5)
    return len(set(types))*len(ids)


def inspect(dump,expanded,cell,cfg,prot,p,rows,lig,entries,tag):
    tagmode=tag=='markers'
    expect=['Protein_chain_'+c for c in rec.CHAINS]+['LIG']
    chunks=re.split(r'(?m)^\s*moltype \(\d+\):\s*$',dump)
    header=chunks[0]
    blocks=chunks[1:]
    order=re.findall(r'moltype\s*=\s*(\d+) "([^"]+)"\s+#molecules\s*=\s*(\d+)',header)
    require(len(blocks)==4 and order==[(str(i),s,'1') for i,s in enumerate(expect)]
            and rec.section(expanded,'molecules')==[[s,'1'] for s in expect],
            'Changed molecular block order or multiplicity')
    require(rec.section(expanded,'defaults')==[['1','2','yes','0.5','0.833333333333']]
            and close(re.search(r'fudgeQQ\s*=\s*(\S+)',header)[1],1/1.2),'Wrong global scaling')
    require(re.search(r'(?m)^\s*nsteps\s*=\s*0\s*$',header),'Static check must use zero steps')
    at=rec.section(expanded,'atomtypes')
    atomtypes={r[0]:tuple(map(float,r[-2:])) for r in at}
    require(len(at)==len(atomtypes),'Overlapping atom types')
    mols=re.split(r'(?m)^\s*\[\s*moleculetype\s*\].*$',expanded)[1:]
    require(len(mols)>=5,'Missing definitions')
    typeids={}
    n=poscount=0
    fullcharge=D(0)
    decoded=[]
    compiled_q=[]
    for molecule,part,block in zip(expect,mols,blocks):
        target=prot['chains'].get(molecule)
        fields=target['atoms'] if target else lig
        require(re.search(r'\bname="([^"]+)"',block)[1]==molecule and
                rec.section('[ moleculetype ]\n'+part,'moleculetype')==[[molecule,'3']]
                and rec.section(part,'atoms')==fields,'Expanded atom table differs for '+molecule)
        names=re.findall(r'atom\[\s*(\d+)\]=\{name="([^"]+)"',block)
        types=re.findall(r'\btype\[\s*(\d+)\]=\{name="([^"]+)",nameB="([^"]+)"',block)
        details=re.findall(r'atom\[\s*(\d+)\]=\{type=\s*(\d+),\s*typeB=\s*(\d+),[^\n]*?\bm=\s*([^,]+), q=\s*([^,]+), mB=\s*([^,]+), qB=\s*([^,]+), resind=\s*(\d+)',block)
        residues={i:(num,r) for i,r,num in re.findall(r'residue\[\s*(\d+)\]=\{name="([^"]+)", nr=\s*(\d+)',block)}
        require(len(names)==len(fields)==len(details)==len(types),'Compiled atom count '+molecule)
        for j,(atoms,an,ty,r) in enumerate(zip(details,names,types,fields)):
            idx,k,kb,m,q,mb,qb,ri=atoms
            require(idx==an[0]==ty[0]==str(j) and k==kb and an[1]==r[4] and ty[1]==ty[2]==r[1]
                    and residues[ri]==tuple(r[2:4]) and m==mb and q==qb and close(m,r[7]) and close(q,r[6]),
                    'Compiled type/label/mass/charge/residue mismatch '+molecule+' row '+str(j+1))
            require(typeids.setdefault(r[1],int(k))==int(k),'Conflicting type index')
            if not target and tagmode:
                mapped=(D(q)*1000+len(rows)+1)/2
                require(mapped==int(rows[j]['reference_row']) and n+j+1==rows[j]['system_row'],
                        'Wrong global offset or H marker')
                decoded.append(int(mapped))
            fullcharge+=D(r[6])
            compiled_q.append(float(q))
        expected=target['heavy'] if target else [i+1 for i,r in enumerate(rows) if r['element']!='H']
        pos=[ids[0] for ntype,ids in interactions(block,'POSRES')]
        require(pos==([] if tagmode else expected) and [int(r[0]) for r in
             rec.section(part,'position_restraints')]==pos,'Misplaced restraints')
        poscount+=len(pos)
        if target:
            bonds=[tuple(sorted(ids)) for _,ids in interactions(block,'BONDS')]
            require(Counter(bonds)==Counter(tuple(sorted(ids)) for ids in target['bonds']),'Protein connectivity changed')
        else:
            for sec,code in [('bonds','BONDS'),('angles','ANGLES'),('pairs','LJ14'),
                             ('propers','PDIHS'),('impropers','PIDIHS')]:
                out=Counter(ids for _,ids in interactions(block,code))
                ref=Counter(ids for ids,params,_ in entries[sec])
                if sec=='propers' and out!=ref:
                    ref=Counter(ids for ids,params,_ in entries[sec] if float(params[2])!=0)
                require(out==ref,'Changed ligand '+sec)
        n+=len(fields)
    # Compare to exact chain texts. Each chain has passed an independent integer-charge
    # check. Some Amber03 terminal templates round by several microelectrons per chain.
    expected=sum(D(r['charge_e']) for r in prot['rows'])
    total=sum(s['charge_e'] for s in prot['summary'])
    require(n==len(prot['rows'])+len(rows) and fullcharge==expected
            and abs(sum(compiled_q)-float(expected))<.001,'Unexpected dry system charge')
    coords=re.findall(r'(?m)^\s*x\[\s*(\d+)\]=\{([^}]+)\}',dump)
    require([int(i) for i,_ in coords]==list(range(n)),'Invalid coordinate sequence')
    xyz=np.array([v.split(',') for i,v in coords],float)*10
    ref=np.vstack([prot['xyz'],p['xyz']])
    require(np.allclose(xyz,ref,atol=1.e-5,rtol=6.e-6),'Global coordinates changed')
    validate_xyz(p['mol'],xyz[-len(rows):])
    box=np.array([v.split(',') for v in re.findall(r'(?m)^\s*box\[\s*\d+\]=\{([^}]+)\}',dump)],float)
    require(box.shape==(3,3) and np.allclose(box,cell,atol=6.e-5,rtol=0),'Compiled box differs')
    with scratch('check24_') as wd:
        save(wd/'lig.log',header+blocks[-1])
        torsion=leap_top.check_dump(wd/'lig.log',entries,lig)
    mixed=check_lj(header,atomtypes,[r[1] for r in lig],typeids,blocks[-1])
    return dict(atoms=n,ligand_offset=n-len(rows),system_charge_e=str(fullcharge),formal_charge_e=total,
         protein_rounding_e=str(expected-total),restraints=poscount,
         lj_type_pairs=mixed,ligand_pairs14=len(entries['pairs']),torsions=torsion,
         max_xyz_component_error_A=float(np.max(abs(xyz-ref))),decoded_reference_rows=decoded)


def replay(folder,cfg,prot,p,rows,pairs):
    cell=vectors((folder/'cell.txt').read_text(),cfg['box'],cfg['edge_nm'])
    result={}
    for tag,(_,lig,entries) in zip(('zero','markers'),pairs):
        def load(key):
            with gzip.open(folder/(tag+'-'+key+'.txt.gz'),'rt',encoding='utf8') as f:
                return f.read()
        result[tag]=inspect(load('dump'),load('expanded'),cell,cfg,prot,p,rows,lig,entries,tag)
    return result
