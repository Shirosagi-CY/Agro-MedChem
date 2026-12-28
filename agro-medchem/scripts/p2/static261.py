"""Independent readback of GROMACS zero-step equilibration templates."""
from decimal import Decimal as D
import os,re,shutil,subprocess
import numpy as np
import protocol251,static251 as check,static243 as ev,static24 as st,protocol261 as pt,receptor24 as rec
from mw import require,save,scratch
from poses import validate_xyz
from stereo_map import labels,stereo,placed

RECEPTOR=['project.itp','chain_B.itp','chain_C.itp','chain_D.itp']
MEMBER=['ionized.gro','index.ndx','ligand_types.itp','ligand.itp']


def commands(active):
    argv=['grompp','-f','preview.mdp','-c','../ionized.gro','-n','../index.ndx','-p','stage.top',
          '-po','effective.mdp','-pp','expanded.top','-o','preview.tpr']
    if active:
        argv+=['-r','../ionized.gro']
    return [argv,['dump','-s','preview.tpr']]


def compile_only(tools,stage,files,marker=None):
    out=stage if marker is None else stage/'markers'
    if marker is not None:
        out.mkdir()
    argv=commands(any(k.startswith('posre_') for k in files))
    with scratch('eq261_') as tmp:
        work=tmp/'member'/'stage'
        work.mkdir(parents=True)
        shutil.copytree(stage.parent.parent/'receptor',tmp/'receptor')
        for k in MEMBER:
            if marker is not None and k=='ligand.itp':
                save(work.parent/k,marker)
            else:
                shutil.copyfile(stage.parent/k,work.parent/k)
        for key,value in files.items():
            if key!='planned.mdp.in':
                save(work/key,value)
        params=protocol251.pairs((work/'preview.mdp').read_text('utf8'))
        require(params['nsteps']=='0' and params['gen-vel']=='no' and params['integrator']=='md' and
                params['define'].split()[0]=='-DAGRO_P24_PREVIEW','Only protected zero steps permitted')
        log=rec.execute(*tools,argv[0],work)
        ev.check_log(log,0)
        save(out/'grompp.log',log)
        save(out/'effective.mdp',(work/'effective.mdp').read_text('utf8',errors='replace'))
        ev.archive(out/'expanded.txt.gz',(work/'expanded.top').read_text('utf8'))
        # The Windows banner is written to stderr while the final velocity
        # records are still buffered on stdout. Never merge those two streams.
        gmx,lib=tools
        proc=subprocess.run([str(gmx),*argv[1]],cwd=work,stdin=subprocess.DEVNULL,
            env=dict(os.environ,GMXLIB=str(lib),LC_ALL='C',GMX_MAXBACKUP='-1'),
            stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=180,
            creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        err=proc.stderr.decode('utf8',errors='replace').replace('\r','')
        require(proc.returncode==0 and 'Fatal error:' not in err,'gmx dump failed '+err[-1200:])
        save(out/'dump.log',err)
        ev.archive(out/'dump.txt.gz',proc.stdout.decode('utf8').replace('\r',''))


def index_groups(path,sol,n):
    groups={}
    current=None
    for raw in path.read_text('ascii').splitlines():
        line=raw.partition(';')[0].strip()
        if not line:
            continue
        name=re.fullmatch(r'\[\s*([^\]]+?)\s*\]',line)
        if name:
            current=name[1]
            require(current not in groups,'Duplicate index group '+current)
            groups[current]=[]
        else:
            require(current,'Missing index group header')
            groups[current].extend(map(int,line.split()))
    require(groups['System']==list(range(1,n+1)) and
            groups['Protein_LIG']==groups['Protein']+groups['LIG']==list(range(1,len(sol)+1))
            and groups['Water_and_ions']==groups['SOL']+groups['NA']+groups['CL']==list(range(len(sol)+1,n+1)),
            'Overlapping, incomplete or incorrect coupling indices')
    for c in 'BCD':
        require(groups['Chain_'+c]==[i for i,r in enumerate(sol,1) if r['chain']==c],'Incorrect chain index')
    require(groups['LIG']==[i for i,r in enumerate(sol,1) if r['chain']=='L'] and
            groups['LIG_Heavy']==[i for i,r in enumerate(sol,1) if r['chain']=='L' and r['element']!='H'],
            'Wrong ligand selection')
    return {k:groups[k] for k in pt.GROUPS}


def membership(tail,groups):
    require(re.search(r'grp\[T-Coupling\s*\]\s*nr=2,\s*name=\[\s*Protein_LIG\s+Water_and_ions\s*\]',tail)
            and re.search(r'grp\[VCM\s*\]\s*nr=1,\s*name=\[\s*System\s*\]',tail),'Incorrect coupling group names')
    sequence=[(i-1,j) for j,k in enumerate(pt.GROUPS) for i in groups[k]]
    actual=[(int(i),int(t)) for i,t in re.findall(
        r'(?m)^[ \t]*groupnr\[\s*(\d+)\]\s*=\s*(\d+)(?:[ \t]+0){9}[ \t]*$',tail)]
    require(sequence==actual,'Compiled coupling assignment differs at one or more global rows')
    return {k:len(v) for k,v in groups.items()}


def method(mdp,head,params,state_input=False):
    opts=protocol251.pairs(mdp)
    def same(a,b):
        if a.lower()==b.lower():
            return True
        try:
            return float(a)==float(b)
        except ValueError:
            return False
    for key,v in params.items():
        expected=str(v).split()
        got=opts.get(key.lower(),'').split()
        require(len(got)==len(expected) and all(same(a,b) for a,b in zip(got,expected)),
                'Changed effective parameter '+key)
    if not state_input:
        require(opts['gen-vel']=='no' and opts['nsteps']=='0','Expected zero-step preview without velocities')
    require(not opts.get('include')
            and opts['constraints']=='h-bonds' and opts['define']==params['define'] and
            opts['tc-grps']==params['tc-grps'] and opts['comm-grps']=='System','Unprotected MDP or wrong groups')
    prefix=head.partition('topology:')[0]
    skip=('define','gen-vel','gen-seed','gen-temp','constraints','ref-t','tau-t','tc-grps','comm-grps','ref-p','compressibility')
    values={k:v for k,v in params.items() if k not in skip}
    values.setdefault('refcoord-scaling','no')
    for key,v in values.items():
        field='vdw-type' if key=='vdwtype' else key
        hits=re.findall(r'(?mi)^\s*'+field+r'\s*=\s*(\S+)',prefix)
        if key=='continuation':
            v='true' if v=='yes' else 'false'
        require(len(hits)==1 and (hits[0].lower()==v.lower() if isinstance(v,str) else st.close(hits[0],v)),
                'Wrong TPR field '+key)
    for k in ('ref-t','tau-t'):
        actual=re.search(r'(?m)^\s*'+k+r':([^\n]+)',prefix)
        require(actual and len(actual[1].split())==2 and all(st.close(a,b) for a,b in
                zip(actual[1].split(),params[k].split())),'Temperature group values changed '+k)
    if params['pcoupl']!='no':
        for k in ('ref-p','compressibility'):
            require(np.allclose(check.vectors(prefix,k,3),np.eye(3)*params[k],rtol=6e-6,atol=1e-12),
                    'Incorrect pressure coupling matrix '+k)
    require(re.search(r'annealing:\s+No\s+No\s',prefix) and re.search(r'nfreeze:\s+N\s+N\s+N\s',prefix),
            'Unexpected annealing or freeze group')


def common(parts,ff):
    # Compare every other interaction by resolved parameters, including water,
    # 1-4 pairs, angles, impropers and proper torsions. Bonds are checked below.
    blocks=re.findall(r'moltype\s*=\s*(\d+) "([^"]+)"\s+#molecules\s*=\s*(\d+)',parts[0])
    require(len(parts)==8 and len(blocks)==7 and 'FBPOSRES,' not in parts[0] and
            st.close(re.search(r'fudgeQQ\s*=\s*(\S+)',parts[0])[1],1/1.2),'Unexpected molecular layout')
    items=[blocks,[v for v in ff if not v.startswith(('POSRES,','CONSTR,','BONDS,'))]]
    for part in parts[1:]:
        block=part.partition('\ngrp[')[0]
        block=re.sub(r'(?ms)^      (Bond|Constraint|Position Rest\.):.*?(?=^      \S)','',block)
        items.append(check.digest(re.sub(r' type=\s*(\d+) \(',lambda m:' type='+ff[int(m[1])]+' (',block)))
    return check.digest(repr(items))


def bonds(parts,functions,kind):
    result={}
    for c,block in zip('BCDL',parts[1:5]):
        label='Constraint' if kind=='CONSTR' else 'Bond'
        number=int(re.search(r'(?m)^      '+label+r':\s+nr:\s*(\d+)',block)[1])
        terms=st.interactions(block,kind)
        require(number==3*len(terms),'Incorrect '+kind+' count on '+c)
        for t,pair in terms:
            require(len(pair)==2 and functions[t].startswith(kind+','),'Bad parameter or pair '+kind)
            key=(c,*sorted(pair))
            require(key not in result,'Repeated '+kind)
            result[key]=functions[t]
    return result


def baseline(path):
    parts=ev.blocks(ev.archive(path/'dump.txt.gz'))
    ff=check.functions(parts[0])
    return dict(other=common(parts,ff),bonds=bonds(parts,ff,'BONDS'),
                expanded=check.expanded_data(ev.archive(path/'expanded.txt.gz'))[0])


def conversion(parts,ff,original,solute):
    flexible=bonds(parts,ff,'BONDS')
    constrained=bonds(parts,ff,'CONSTR')
    expected=dict(original)
    rows=[]
    for i,r in enumerate(solute,1):
        if r['element']!='H':
            continue
        parent=int(r['parent_system'])
        heavy=solute[parent-1]
        require(parent>0 and heavy['chain']==r['chain'] and heavy['element']!='H','Wrong hydrogen parent')
        key=(r['chain'],*sorted((int(r['local_row']),int(heavy['local_row']))))
        require(key in expected and key in constrained,'Missing hydrogen constraint for row '+str(i))
        start=expected.pop(key)
        end=constrained.pop(key)
        ref=[float(re.search('b0'+s+r'=\s*([^,]+)',start)[1]) for s in 'AB']
        dist=[float(re.search('d'+s+r'=\s*([^,]+)',end)[1]) for s in 'AB']
        require(all(a>0 and st.close(b,a) for a,b in zip(ref,dist)),'Wrong constraint length at '+str(i))
        rows.append(dict(chain=r['chain'],resid=r['resid'],residue=r['residue'],atom=r['atom'],system_row=i,
            local_row=r['local_row'],parent_system=parent,parent=heavy['atom'],parent_local=heavy['local_row'],
            reference_row=r['reference_row'],bond_A_nm=ref[0],bond_B_nm=ref[1],constraint_A_nm=dist[0],
            constraint_B_nm=dist[1]))
    require(not constrained and flexible==expected,'Unexpected heavy constraint, missing or modified bond')
    require(not any(st.interactions(p,'CONSTRNC') for p in parts[1:]) and not any(
            st.interactions(p,'CONSTR') for p in parts[5:]),'Unexpected extra constraint')
    settles=st.interactions(parts[5],'SETTLE')
    require(len(settles)==1 and settles[0][1]==(1,2,3) and ff[settles[0][0]].startswith('SETTLE,'),
            'Missing rigid-water SETTLE')
    return rows

def audit(out,base,params,selected,solute,xyz,box,p,rows,values,marker,groups):
    log=(out/'grompp.log').read_text('utf8')
    ev.check_log(log,0)
    active=any(selected.values())
    command=log.partition('Command line:')[2].strip().splitlines()[0]
    require('grompp' in command and '-maxwarn' not in command and ('-r ../ionized.gro' in command)==active
            and '-c ../ionized.gro' in command and '-t ' not in command and '-n ../index.ndx' in command,
            'Incorrect coordinate, checkpoint or index source')
    parts=ev.blocks(ev.archive(out/'dump.txt.gz'))
    method((out/'effective.mdp').read_text('utf8'),parts[0],params)
    tc=membership(parts[-1],groups)
    dof={k:float(v) for k,v in re.findall(r'degrees of freedom in T-Coupling group (\S+) is\s+(\S+)',log)}
    require(set(dof)==set(tc) and all(np.isfinite(v) and v>0 for v in dof.values()),'Invalid group DOF')
    dump_dof=re.search(r'nrdf:\s*(\S+)\s+(\S+)',parts[0])
    require(dump_dof and all(st.close(dump_dof[i],dof[k]) for i,k in enumerate(pt.GROUPS,1)),'Group DOF differ')
    top,pos=check.expanded_data(ev.archive(out/'expanded.txt.gz'))
    ff=check.functions(parts[0])
    require(top==base['expanded'] and common(parts,ff)==base['other'],'Unexpected force-field or topology change')
    pairs=conversion(parts,ff,base['bonds'],solute)
    counts=re.findall(r'moltype\s*=\s*(\d+) "([^"]+)"\s+#molecules\s*=\s*(\d+)',parts[0])
    nw=int(counts[4][-1])
    require(abs(sum(dof.values())-(3*len(xyz)-len(pairs)-3*nw-3))<.1,'Wrong total group DOF')
    coords=check.vectors(parts[-1],'x',len(xyz))
    require(np.allclose(coords,xyz,rtol=6e-6,atol=1.e-6) and
            np.allclose(check.vectors(parts[-1],'box',3),box,atol=6e-5,rtol=0),'Wrong coordinates or box')
    require(not np.any(check.vectors(parts[-1],'v',len(xyz))),'Unexpected initial velocity')
    scaled=params.get('refcoord-scaling')=='all'
    counts=check.restraints(parts,ff,pos,selected,solute,xyz if scaled else coords,
                            np.asarray(box) if scaled else None)
    ids=[int(r['system_row'])-1 for r in rows]
    require(ids==list(range(len(solute)-len(rows),len(solute))),'Wrong ligand offset')
    lig=coords[ids]*10
    validate_xyz(p['mol'],lig)
    cip=labels(stereo(placed(p['mol'],lig)))
    n=len(rows)
    q=[D(2*int(r['reference_row'])-n-1)/1000 for r in rows] if marker else (
        values if values is not None else [D(0)]*n)
    readback=ev.charge_readback(parts[4],q)
    decoded=[]
    if marker:
        for item in readback:
            tag=(D(item['q_e'])*1000+n+1)/2
            require(tag==int(tag),'Invalid compiled row tag')
            decoded.append(int(tag))
        check.mapped(rows,p,values,decoded)
    notes=[' '.join(v.split()) for v in re.findall(r'(?ms)^NOTE \d+ .*?:\n(.*?)\n\n',log)]
    return dict(counts=counts,atoms=len(coords),cip=cip,ligand_bonds=len(p['graph']['bonds']),
        max_dump_delta_nm=round(float(abs(coords-xyz).max()),9),ligand_AB_rows=len(readback),
        decoded_reference_rows=decoded,notes=notes,thermostat=tc,dof=dof,waters_settle=nw,
        hydrogen_constraints=len(pairs),flexible_bonds=len(base['bonds'])-len(pairs),
        reference_frame='fractional' if scaled else 'cartesian_nm' if active else 'none',
        zero_velocities=True,coordinates_sha256=check.digest(coords.tobytes().hex()),
        nonrestraint_sha256=check.invariant(parts,ff)),pairs

