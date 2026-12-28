"""Real 3ABV/Pyd production to Amber COM/REC/LIG, with independent TPR validation."""
from collections import defaultdict
from decimal import Decimal
from pathlib import Path
from types import SimpleNamespace
import argparse
import gzip
import re
import json
import numpy as np
from rdkit import Chem
from assets_live_md import N, NPROT, MEMBERS, P222, P245, read, save, sha, require, table, csvrows
from bundle_live_md import SCHEMA
from runner_live_md import approved, digest, xtc_index
import amber292 as amber
import gmx292 as gmx
from gmx292 import close, key, sorted_pair
from poses import validate_xyz

PARTS=('COM','REC','LIG')


def source(src):
    h=read(src/'handoff.json')
    name=h['member']
    require(name in MEMBERS and h['selection']=='Protein_LIG' and h['raw_pbc'] is True
            and h['trajectory']['frames']==10001 and h['trajectory']['atoms']==N,
            'Only a verified full 100 ns live_md extract can be converted')
    required={'pose.sdf','pose.json','protein-map.csv','charge-map.csv','complex.top','complex.gro',
              'expanded.top','production-topology.txt.gz','production-acceptance.json','md-evidence.json','md-review.json',
              'solute.tpr','solute.gro','solute.xtc','ligand.itp','ligand_types.itp','chain_B.itp',
              'chain_C.itp','chain_D.itp','ffbonded.itp','ffnonbonded.itp','spce.itp','ions.itp'}
    require(required<=set(h['files']),'Incomplete live production archive')
    for k,v in h['files'].items():
        f=src/k
        require(f.parent==src and not f.is_symlink() and digest(f)==v,'Changed handoff file '+k)
    run=read(src/'production-acceptance.json')
    md=read(src/'md-evidence.json')
    approved(md,src/'md-evidence.json',src/'md-review.json')
    require(h['source_run']==sha(src/'production-acceptance.json') and run['member']==name and
        run['stage']=='prod' and run['signature']['evidence']==sha(src/'md-evidence.json') and
        run['signature']['review']==sha(src/'md-review.json') and md['schema']==SCHEMA
        and md['library']['parameters']==P222 and md['library']['repair']==P245
        and md['resp2']['job_sha256']==md['job_sha256'] and md['resp2']['delta']==.5,
        'Missing production, mode B or quantum provenance')
    info=md['members'][name]
    require(all(info['files'][k]==h['files'][k] for k in info['files'].keys() & h['files'].keys())
            and info['sha256']==h['files']['pose.sdf'] and info['pose_id']==read(src/'pose.json')['pose_id']
            and read(src/'pose.json')['engine']=='vina','Changed production inputs or ligand pose')
    report=run['report']
    p=info['protocol']['prod']['mdp']
    start=p['init-step']
    require(p['nsteps']==50_000_000 and start in (100000,500000) and p['dt']==.002
            and p['nstxout-compressed']==5000 and report['trajectory']['frames']==10001
            and report['checkpoint']['step']==start+p['nsteps']
            and report['endpoint']['ligand_cip_and_local_order'] is True
            and report['files']['prod.xtc']==report['trajectory']['sha256']
            and report['files']['prod.cpt']==report['checkpoint']['sha256'],
            'Incomplete physical endpoint')
    actual=xtc_index(src/'solute.xtc',N,start,start+p['nsteps'],5000)
    require(actual==h['trajectory'],'Mismatched trajectory clock')
    return name,info


def normalize(text):
    """Conserve all solute parameters, with reversible four-character type aliases."""
    seen,output,mols=[],[],[]
    aliases,types,atoms,pairs={},set(),[],set()
    active=True
    for sec,v in gmx.sections(text):
        if v is None:
            if sec=='moleculetype':
                continue
            if sec in ('system','molecules'):
                active=False
            if active:
                require(sec in ('defaults','atomtypes','bondtypes','constrainttypes','angletypes',
                     'dihedraltypes','atoms','bonds','pairs','angles','dihedrals'),
                     'Unexpected or restrained production force field '+sec)
                output.append('[ '+sec+' ]')
            continue
        if sec=='moleculetype':
            active=v[0] in gmx.MOLECULES
            if active:
                require(v[1:]==['3'],'Wrong nrexcl')
                seen.append(v[0])
                output.append('[ moleculetype ]')
                offset=len(atoms)
        if sec=='molecules':
            mols.append(v)
        if not active:
            continue
        if sec=='defaults':
            require(v[:3]==['1','2','yes'] and float(v[3])==.5 and abs(float(v[4])-5/6)<1.e-10,
                    'Invalid 1-4 scaling or combination rule')
        elif sec=='atomtypes':
            name=v[0]
            require(len(v)==7 and name not in types,'Duplicate or unsupported atom type')
            types.add(name)
            if name.startswith('PYD_'):
                aliases[name]='Q'+name[4:]
                v[0]=aliases[name]
        elif sec=='atoms':
            require(len(v)==8 and int(v[0])==len(atoms)-offset+1 and v[1] in types,'Invalid ITP row')
            atom=dict(itp_row=int(v[0]),gromacs_type=v[1],resnum=int(v[2]),residue=v[3],
                      name=v[4],charge=float(v[6]),mass=float(v[7]),alias=aliases.get(v[1],v[1]))
            atoms.append(atom)
            v[1]=atom['alias']
        elif sec=='pairs':
            ij=sorted_pair(offset+int(v[0])-1,offset+int(v[1])-1)
            require(v[2:]==['1'] and ij not in pairs,'Duplicate or exceptional 1-4')
            pairs.add(ij)
        output.append(' '.join(v))
    known={k.upper() for k in types if k not in aliases}
    short={v.upper() for v in aliases.values()}
    require(not known & short and len(short)==len(aliases)==17 and all(len(t)<=4 for t in short),
            'Non-bijective Amber alias table')
    require(seen==gmx.MOLECULES and mols[:4]==[[k,'1'] for k in seen] and len(mols)==7
            and mols[4][0]=='SOL' and int(mols[4][1])>0 and mols[5:]==[['NA','108'],['CL','117']]
            and len(atoms)==N,'Missing BCD, ligand or incorrect salt')
    output+=['[ system ]','3ABV and Pyd solute','[ molecules ]']+[c+' 1' for c in seen]
    return SimpleNamespace(top='\n'.join(output)+'\n',atoms=atoms,aliases=aliases,small=False,
           terms=defaultdict(list),exclusions=set(),pairs={},lj={},edges=set(),parents={},
           expected_pairs=pairs,molecules=mols,restraints=0)


def interaction(ref,ff,kind,num,ids):
    typ,t=ff[int(num)]
    require(typ==kind and all(t[k[:-1]+'B']==v for k,v in t.items() if k.endswith('A')),
            'Mismatched or perturbed GROMACS term')
    if kind=='LJ14':
        require(key(ids) not in ref.pairs,'Duplicate LJ14')
        ref.pairs[key(ids)]=t['c6A'],t['c12A']
    elif kind in ('PDIHS','PIDIHS'):
        ref.terms[kind,key(ids,kind=='PIDIHS')].append((t['mult'],t['phiA'],t['cpA']))
    elif kind in ('BONDS','CONSTR'):
        ref.edges.add(key(ids))
        ref.terms['BOND',key(ids)].append((t['b0A'],t['cbA']) if kind=='BONDS' else (t['dA'],None))
        for i,j in (ids,ids[::-1]):
            if ref.atoms[i]['z']==1:
                require(i not in ref.parents and ref.atoms[j]['z']!=1,'Ambiguous hydrogen parent')
                ref.parents[i]=j
    elif kind=='ANGLES':
        ref.terms['ANGLE',key(ids)].append((t['thA'],t['ctA']))
    else:
        raise ValueError('Unsupported TPR interaction '+kind)


def tpr(ref,dump):
    """Check the independent GROMACS dump including constraints and the LJ matrix."""
    header,*blocks=re.split(r'(?m)^\s*moltype \(\d+\):\s*$',dump,maxsplit=5)
    order=re.findall(r'moltype\s*=\s*\d+ "([^"]+)"\s+#molecules\s*=\s*(\d+)',header)
    require(order==list(map(tuple,ref.molecules)),'TPR vs topology molecular blocks differ')
    count=int(re.search(r'\batnr=\s*(\d+)',header)[1])
    close(float(re.search(r'fudgeQQ\s*=\s*(\S+)',header)[1]),5/6,'fudgeQQ')
    ff=gmx.parameters(header)
    for i in range(count**2):
        kind,params=ff[i]
        require(kind=='LJ_SR','Missing LJ pair')
        ref.lj[divmod(i,count)]=params['c6'],params['c12']
    start,resbase=0,0
    for block,mol in zip(blocks,gmx.MOLECULES):
        require(block.strip().startswith('name="'+mol+'"'),'Wrong molecule in TPR')
        rows=re.findall(r'atom\[\s*(\d+)\]=\{type=([^}]+)\}',block)
        names=re.findall(r'atom\[\s*(\d+)\]=\{name="([^"]+)"',block)
        residues=re.findall(r'residue\[\s*(\d+)\]=\{name="([^"]+)", nr=\s*(\d+)',block)
        require(len(rows)==len(names)>0 and residues,'Missing TPR atom or residue table')
        for j,(idx,line) in enumerate(rows):
            atom=ref.atoms[start+j]
            v=dict(re.findall(r'(\w+)=\s*([^, ]+)','type='+line))
            rid=int(v['resind'])
            require(int(idx)==j and names[j]==(str(j),atom['name']) and v['type']==v['typeB']
                    and residues[rid]==(str(rid),atom['residue'],str(atom['resnum'])),'TPR atom identity')
            for postfix in ('','B'):
                close(atom['charge'],float(v['q'+postfix]),'TPR charge',0.,5.e-6)
                close(atom['mass'],float(v['m'+postfix]),'TPR mass',1.e-5)
            atom.update(z=int(v['atomnumber']),lj=int(v['type']),residue_index=resbase+rid+1,
                        dump_charge=float(v['q']),chain='L' if mol=='LIG' else mol[-1])
        pairs=re.findall(r'excls\[\s*(\d+)\]\[[^\]]+\]=\{([^}]*)\}',block)
        require(len(pairs)==len(rows),'Incomplete TPR exclusion list')
        for k,(ix,data) in enumerate(pairs):
            ids=list(map(int,data.split(',')))
            require(k==int(ix) and k in ids and len(ids)==len(set(ids)) and min(ids)>=0 and max(ids)<len(rows),
                    'Invalid exclusions')
            ref.exclusions.update(sorted_pair(k+start,j+start) for j in ids if j!=k)
        for num,kind,data in re.findall(r'type=(\d+) \((\w+)\)[ \t]+([0-9 \t]+)',block):
            ids=tuple(start+int(i) for i in data.split())
            require(min(ids)>=start and max(ids)<start+len(rows),'Cross-molecule interaction')
            interaction(ref,ff,kind,num,ids)
        start+=len(rows)
        resbase+=len(residues)
    require(start==N and resbase==480 and len(ref.parents)==3812 and ref.expected_pairs==set(ref.pairs)
            and ref.expected_pairs<=ref.exclusions and len(ref.pairs)==19974
            and sum(i>=NPROT for i,j in ref.pairs)==87,'Incomplete GROMACS source terms or hydrogen graph')
    return ref


def construction_parents(prot,ref):
    """Keep the build anchor of a newly added terminal oxygen apart from X-H edges."""
    links={}
    for i,row in enumerate(prot):
        if row['element']=='H':
            continue
        if row['origin']!='new_terminal_oxygen':
            require(not row['parent_system'] and not row['parent_local'],'Unexpected heavy-atom anchor')
            continue
        j=int(row['parent_system'])-1
        require(0<=j<len(prot) and j!=i and row['parent_local']==prot[j]['chain_row']
                and row['element']=='O' and row['atom'] in ('OC1','OC2') and not row['pdb_serial']
                and prot[j]['element']=='C' and prot[j]['atom']=='C'
                and all(row[k]==prot[j][k] for k in ('chain','resid','residue'))
                and [e for e in ref.edges if i in e]==[sorted_pair(i,j)] and i not in ref.parents,
                'Invalid terminal oxygen build anchor at '+str(i+1))
        links[i]=j
    return links


def validate_atoms(src,ref,name,info):
    prot=csvrows(src/'protein-map.csv')
    lig=csvrows(src/'charge-map.csv')
    require(len(prot)==NPROT and len(lig)==42 and sorted(int(r['reference_row']) for r in lig)==list(range(1,43)),
            'Invalid member or protein mapping')
    ref.construction=construction_parents(prot,ref)
    for i,(row,atom) in enumerate(zip(prot+lig,ref.atoms)):
        require(int(row['system_row'])==i+1 and row['atom']==atom['name']
                and Chem.GetPeriodicTable().GetAtomicNumber(row['element'])==atom['z'],'Atom sequence mismatch')
        if i<NPROT:
            require(row['chain']==atom['chain'] and int(row['resid'])==atom['resnum']
                    and row['atom_type']==atom['gromacs_type'] and float(row['charge_e'])==atom['charge'],
                    'Protein numbering, charge or type mismatch')
            if atom['z']==1:
                require(int(row['parent_system'])==ref.parents[i]+1,'Protein H parent mismatch')
        else:
            q=Decimal(row['resp2_e'])
            require(row['molecule']==name and int(row['member_row'])==atom['itp_row']==i-NPROT+1
                    and q==(Decimal(row['gas_e'])+Decimal(row['water_e']))/2 and float(q)==atom['charge'],
                    'Changed RESP2 value, phase or ligand row')
            if atom['z']==1:
                require(int(row['parent_row'])+NPROT==ref.parents[i]+1,'Ligand H parent mismatch')
    require(lig[27]['resp2_e']!=lig[28]['resp2_e'] and
            all(all(str(record[k])==lig[i][k] for k in ('member_row','reference_row','resp2_e','parent_row'))
                for i,record in enumerate(info['hydrogens'],27)) and len(info['hydrogens'])==2,
            'Incorrect H28/H29 transfer')
    mol=Chem.MolFromMolFile(str(src/'pose.sdf'),removeHs=False)
    xyz=np.array([[r[k+'_A'] for k in 'xyz'] for r in lig],float)
    require(mol is not None and mol.GetNumAtoms()==42 and np.max(abs(mol.GetConformer().GetPositions()-xyz))<=.000051
            and mol.GetAtomWithIdx(12).GetProp('_CIPCode')==name[0],'Wrong chiral pose')
    validate_xyz(mol,xyz)
    return lig


def reference(src):
    name,info=source(src)
    text=(src/'expanded.top').read_text('utf8')
    with gzip.open(src/'production-topology.txt.gz','rt',encoding='utf8',errors='replace') as f:
        dump=f.read()
    require(re.search(r'(?m)^\s*nsteps\s*=\s*50000000\s*$',dump)
            and not re.search(r'(?i)PREVIEW|SYNTHETIC|WAITING_RESP2|AGRO_PENDING',text),
            'A real 100 ns production dump and physical topology are required')
    ref=tpr(normalize(text),dump)
    ref.name=name
    ref.ligand_rows=validate_atoms(src,ref,name,info)
    return ref


def centers(ref):
    rows=[]
    targets={1:(2,3,1,6),2:(1,4,2,12),6:(1,7,6,27),7:(24,6,7,4),8:None}
    for i,ids in targets.items():
        keys=[k for tag,k in ref.terms if tag=='PIDIHS' and k[2]==NPROT+i-1]
        require(len(keys)==int(ids is not None),'Wrong improper count at ligand center '+str(i))
        row=dict(center=ref.atoms[NPROT+i-1]['name'],system_row=NPROT+i,
                 policy='library' if i<7 else 'estimated' if i==7 else 'no_explicit_term',
                 local_order='',period='',phase_deg='',k_kJ_mol='')
        if ids:
            order=keys[0]
            require(tuple(j-NPROT+1 for j in order)==ids,'Improper center/order mismatch')
            terms=ref.terms['PIDIHS',order]
            require(len(terms)==1,'Unexpected improper multiplicity')
            n,ang,k=terms[0]
            close(k,4.6024 if i==7 else 43.932,'Improper k')
            close(ang,180.,'Improper phase')
            close(n,2.,'Improper periodicity')
            row.update(local_order='-'.join(map(str,ids)),period=n,phase_deg=ang,k_kJ_mol=k)
        rows.append(row)
    return rows


def compare(pm,ref,model,paths,*,fixture=False):
    require(model in amber.MODELS and set(paths)==set(PARTS),'Expected PB or GB, with COM, REC and LIG')
    records,components,interactions={},{},{}
    for label in PARTS:
        path=Path(paths[label])
        q=pm.amber.AmberParm(str(path))
        title=''.join(q.parm_data['TITLE']).replace(' ','').upper()
        if fixture:
            require('PREVIEW' in title,'Fixture must carry a preview marker')
        else:
            require(not re.search('PREVIEW|SYNTHETIC|NO(SOLVER|MD)|TEMPLATE|FIXTURE',title),
                    'Refusing a nonphysical topology')
        require(amber.MODELS[model] in q.parm_data['RADIUS_SET'][0] and not q.ptr('IFBOX'),
                'Wrong implicit-solvent radii or residual box')
        summary,atomdata,pairs,_=amber.audit(q,ref,label,model)
        components[label]=dict(summary,sha256=sha(path))
        records[label]=atomdata
        interactions[label]=pairs
    require(interactions['COM']=={**interactions['REC'],**interactions['LIG']},
            'COM 1-4 interactions disagree with isolated REC and LIG')
    for i,(com,part) in enumerate(zip(records['COM'],records['REC']+records['LIG'])):
        require(com[2:]==part[2:],'Component charge/radius conflict at row '+str(i+1))
    return dict(model=model,radii=amber.MODELS[model],components=components,
                improper_centers=centers(ref)),records['COM'],interactions['COM']


def check_existing(src,model,paths,parmed_dir=None):
    """Recheck every external product against the accepted GROMACS run, without editing the inputs."""
    src=Path(src)
    ref=reference(src)
    pm=amber.dependency(parmed_dir)
    amber.prepare(pm,ref)  # independent unconstrained bond and zero-carrier reference
    summary,_,_=compare(pm,ref,model,paths)
    return dict(summary,member=ref.name,source=sha(src/'handoff.json'),parmed=amber.identity(pm))


def write(pm,ref,out,*,fixture=False):
    from parmed.tools.changeradii import ChRad
    obj=amber.prepare(pm,ref)
    paths,results,records,interactions={},{},{},{}
    for model,radii in amber.MODELS.items():
        ChRad(obj,radii)
        d=out/model
        d.mkdir()
        files={}
        if fixture:
            title=['TEST',' PRE','VIEW',' ONL','Y']
        else:
            title=['AGRO',' '+model+' ',ref.name[0]+'Pyd']
        for label in PARTS:
            component=amber.component(obj,label)
            component.parm_data['TITLE']=title
            files[label]=d/(label+'.prmtop')
            component.write_parm(str(files[label]))
        paths[model]=files
        results[model],records[model],interactions[model]=compare(pm,ref,model,files,fixture=fixture)
    require(interactions['PB']==interactions['GB'],'Different PB/GB MM terms')
    require(all(a[:3]==b[:3] for a,b in zip(records['PB'],records['GB'])),'Different PB/GB charge maps')
    if fixture:
        return paths,results
    table(out/'type-alias.csv',[dict(gromacs=k,amber=v) for k,v in ref.aliases.items()])
    table(out/'improper-centers.csv',centers(ref))
    table(out/'pairs14.csv',[dict(first=i+1,second=j+1,component='LIG' if i>=NPROT else 'REC',
            scee=s,scnb=l,zero_lj=z,zero_barrier_carrier=c,c6_14=ref.pairs[i,j][0],c12_14=ref.pairs[i,j][1])
            for (i,j),(s,l,z,c) in sorted(interactions['PB'].items())])
    rows=[]
    for i,atom in enumerate(ref.atoms):
        comp='LIG' if i>=NPROT else 'REC'
        source=ref.ligand_rows[i-NPROT] if comp=='LIG' else {}
        output=dict(system_row=i+1,chain=atom['chain'],resid=atom['resnum'],com_residue=atom['residue_index'],
            component=comp,component_row=i-NPROT+1 if comp=='LIG' else i+1,
            atom=atom['name'],parent_system=ref.parents[i]+1 if i in ref.parents else '',
            construction_parent_system=ref.construction[i]+1 if i in ref.construction else '',
            reference_row=source.get('reference_row',''),gas_e=source.get('gas_e',''),
            water_e=source.get('water_e',''),resp2_e=source.get('resp2_e',''),gromacs_e=atom['charge'],
            tpr_e=atom['dump_charge'],amber_e=records['PB'][i][2],pb_radius_A=records['PB'][i][3],
            gb_radius_A=records['GB'][i][3],pb_screen=records['PB'][i][4],gb_screen=records['GB'][i][4])
        rows.append(output)
    table(out/'atom-map.csv',rows)
    save(out/'solute-amber.top',ref.top)
    return paths,results


def convert(src,out,parmed_dir=None):
    """Build audited physical PRMTOPs and return paths indexed by model, then component."""
    src,out=Path(src),Path(out)
    ref=reference(src)
    pm=amber.dependency(parmed_dir)
    out.mkdir(parents=True)
    paths,results=write(pm,ref,out)
    save(out/'audit.json',dict(schema='agro-amber-live-1',member=ref.name,
         source=sha(src/'handoff.json'),parmed=amber.identity(pm),models=results,
         files={f.relative_to(out).as_posix():sha(f) for f in sorted(out.rglob('*')) if f.is_file()}))
    return paths


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('convert','check'))
    p.add_argument('--src',type=Path,required=True)
    p.add_argument('--parmed-dir',type=Path)
    p.add_argument('--out',type=Path)
    p.add_argument('--model',choices=tuple(amber.MODELS))
    for label in PARTS:
        p.add_argument('--'+label.lower(),type=Path)
    a=p.parse_args()
    if a.action=='convert':
        require(a.out,'Pass --out')
        data=convert(a.src,a.out,a.parmed_dir)
    else:
        paths={k:getattr(a,k.lower()) for k in PARTS}
        require(a.model and all(paths.values()),'Pass --model, --com, --rec and --lig')
        data=check_existing(a.src,a.model,paths,a.parmed_dir)
    print(json.dumps(data,default=str,indent=2))


if __name__=='__main__':
    main()
