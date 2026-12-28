"""Atom-wise Hirshfeld Fukui indices. Multiwfn center IDs are always native, one based."""
import csv
import math
import re
import numpy as np
from rdkit import Chem
from mw import Engine, read, save, table, sha, require
from multiwfn_io import check_rows
from stereo_map import permutation
from fields import orbital_weights

COLUMNS=('f_plus','f_minus','f_zero','DD')
ATOM=r'(\d+)\s*\(\s*([A-Za-z]{1,2})\s*\)'
# Printed OW and MO fractions are both resolved to 1e-5. Do not assign
# an attack preference to a difference of only one last printed digit.
SIGN_TOL=1.01e-5


def native_atoms(path,mol,xyz,mapping):
    lines=path.read_text(encoding='ascii').splitlines()
    rows=[r.split() for r in lines[2:] if r.strip()]
    require(int(lines[0])==len(rows)==mol.GetNumAtoms() and all(len(r)==4 for r in rows),
            'Unexpected Multiwfn atom list')
    symbols=[r[0].capitalize() for r in rows]
    z=[Chem.GetPeriodicTable().GetAtomicNumber(s) for s in symbols]
    check_rows(z,np.array([r[1:] for r in rows],float),mol,xyz,mapping)
    return symbols


def indexed(rows,symbols,width):
    """Key by explicit ID rather than line order, including repeated elements."""
    records={}
    for idx,symbol,*values in rows:
        i=int(idx)
        require(1<=i<=len(symbols) and i not in records and symbols[i-1]==symbol.capitalize(),
                f'Duplicate, invalid or mismatched Multiwfn center {i}')
        records[i]=list(map(float,values))
    require(len(records)==len(symbols),'Incomplete atomic index table')
    values=np.array([records[i+1] for i in range(len(symbols))])
    require(values.shape==(len(symbols),width) and np.isfinite(values).all(),'Bad atomic values')
    return values


def parse_ow(log,symbols,spec,delta):
    weights=orbital_weights(log,spec['HOMO'],delta)
    block=re.findall(r'Atom index\s+OW f\+\s+OW f-\s+OW f0\s+OW DD(.*?)'
                     r'Sum of orbital weighted f\+\s+(\S+)\s+Sum of orbital weighted f-\s+(\S+)',log,re.S)
    require(len(block)==1,'Expected a single condensed OW table in Multiwfn output')
    records,a,b=block[0]
    rows=re.findall(r'(?m)^[ \t]*'+ATOM+r'[ \t]+(\S+)[ \t]+(\S+)[ \t]+(\S+)[ \t]+(\S+)[ \t]*$',records)
    x=indexed(rows,symbols,4)
    sums=[float(a),float(b)]
    require(np.max(abs(x[:,:2].sum(axis=0)-sums))<=len(x)*5.01e-6+1.e-6,
            'Printed OW sums inconsistent with atom table')
    return x,dict(delta_Eh=delta,printed_sums=sums,weights=weights,
                  source='Multiwfn 22/6, native printed Hirshfeld OW values')


def parse_frozen(log,symbols,spec):
    # Multiwfn 8/8/1 uses built-in free atom densities. Its MO compositions
    # are printed after normalization. Keep that convention, without rescaling.
    require('Use build-in sphericalized atomic densities' in log or
            'Use built-in sphericalized atomic densities' in log,'Check Hirshfeld density option')
    blocks=re.findall(r'Orbital:\s*(\d+)\s+Energy\(a\.u\.\):\s*(\S+)\s+Occ:\s*(\S+)'
                      r'.*?sum of contributions before normalization\s+(\S+)\s*%'
                      r'\s*Contributions after normalization:(.*?)Orbital delocalization index:',log,re.S)
    require(len(blocks)==2,'Expected two Hirshfeld orbital contributions')
    expected={r['index']:r for r in spec['levels'] if r['label'] in ('HOMO','LUMO')}
    mo={}
    totals={}
    for number,energy,occ,total,atoms in blocks:
        i=int(number)
        require(i in expected and i not in mo and float(occ)==expected[i]['occupation'] and
                abs(float(energy)-expected[i]['hartree'])<=1.1e-6,'MO ID, energy or occupation mismatch')
        totals[expected[i]['label']]=float(total)
        require(abs(float(total)-100)<=.5,'Poor unnormalized Hirshfeld integral')
        rows=re.findall(r'(?m)^\s*Atom\s+'+ATOM+r'\s*:\s*(\S+)\s*%',atoms)
        mo[i]=indexed(rows,symbols,1)[:,0]/100.
    plus,minus=mo[spec['LUMO']],mo[spec['HOMO']]
    return np.column_stack([plus,minus,(plus+minus)/2,plus-minus]),dict(
        source='Multiwfn 8/8/1, normalized Hirshfeld LUMO/HOMO contributions divided by 100',
        raw_percent_sums=totals,HOMO=spec['HOMO'],LUMO=spec['LUMO'])


def validate_values(x):
    plus,minus,zero,dd=x.T
    err0=float(np.max(abs(zero-(plus+minus)/2)))
    errd=float(np.max(abs(dd-(plus-minus))))
    require(np.isfinite(x).all() and np.min(x[:,:3])>=0 and err0<=1.01e-5 and errd<=1.51e-5,
            'Inconsistent condensed Fukui values or DD sign')
    sums=x.sum(axis=0)
    require(np.max(abs(sums[:3]-1))<=.005 and abs(sums[3])<=.01,'Review atomic quadrature sums')
    return dict(sums=dict(zip(COLUMNS,sums.tolist())),max_f_zero_residual=err0,max_DD_residual=errd)


def group_label(groups,i):
    return '|'.join(','.join(str(v) for v in sorted(g)) for g in groups if i in g)


def reference_atoms(mol):
    refs=[]
    for atom in mol.GetAtoms():
        i=atom.GetIdx()+1
        parent=''
        if atom.GetAtomicNum()==1:
            require(atom.GetDegree()==1,'Ambiguous H parent at reference row '+str(i))
            parent=atom.GetNeighbors()[0].GetIdx()+1
        refs.append(dict(atom=atom.GetSymbol()+str(i),element=atom.GetSymbol(),
                         reference_row=i,reference_parent=parent))
    return refs


def read_correspondence(args,data,refs):
    if not args.job:
        return [{**r,'member':data['molecule'],'member_row':r['reference_row'],
                 'member_parent':r['reference_parent'],'original_input_row':'','member_group':''} for r in refs]
    require(sha(args.job/'job.json')==data['job_sha256'],'Job changed after inspection')
    job=read(args.job/'job.json')
    groups={m['name']:m['mapping']['equivalent_charge_required'] for m in job['members']}
    pose=job.get('origin')=='confirmed_pose'
    if pose:
        require(sha(args.job/'atom_map.csv')==job['map_sha256'],'Pose atom map changed')
    with (args.job/'atom_map.csv').open(encoding='utf-8-sig') as stream:
        original=list(csv.DictReader(stream))
    by_member={(r['molecule' if pose else 'member'],int(r['member_row'])):r for r in original}
    with (args.out/'atom-map.csv').open(encoding='utf-8-sig') as stream:
        audited=list(csv.DictReader(stream))
    require(len(by_member)==len(original)==len(audited)==len(groups)*len(refs),'Atom key count mismatch')
    result=[]
    for a in audited:
        member=a['molecule']
        j=int(a['member_row'])
        i=int(a['reference_row'])
        raw=by_member[member,j]
        ref=refs[i-1]
        require(raw['reference']==data['molecule'] and int(raw['reference_row' if pose else 'ref_row'])==i
              and raw['element']==a['element']==ref['element']
              and raw['parent_row' if pose else 'member_parent']==a['parent_row']
              and raw['reference_parent' if pose else 'ref_parent']==str(ref['reference_parent']),
              'Member or H parent differs from the job atom table')
        result.append(dict(ref,member=member,member_row=j,member_parent=a['parent_row'],
                           original_input_row=raw['source_row' if pose else 'original_row'],
                           member_group=group_label(groups[member],i)))
    return result


def map_rows(refs,mapping,symbols,native):
    idx=permutation(mapping)
    require(len(refs)==len(idx)==len(symbols)==len(native),'Wrong number of atoms')
    aligned=native[idx]
    require(np.array_equal(aligned[np.argsort(idx)],native),'Atomic-index round trip failed')
    result=[]
    for ref,j,values in zip(refs,idx.tolist(),aligned):
        i=ref['reference_row']
        require(ref['element']==symbols[j],'Element mismatch at reference row '+str(i))
        parent=ref['reference_parent']
        result.append(dict(ref,wave_row=j+1,wave_parent=int(idx[parent-1])+1 if parent else '',
                           reference_group=group_label(mapping['equivalent_charge_required'],i),
                           **{k:round(float(v),6) for k,v in zip(COLUMNS,values)}))
    return result


def rank(rows):
    result=[]
    for group in ('all','heavy'):
        candidates=[r for r in rows if group=='all' or r['element']!='H']
        for key,field,sign in [('f_plus','f_plus',1),('f_minus','f_minus',1),('f_zero','f_zero',1),
                               ('DD_positive','DD',1),('DD_negative','DD',-1)]:
            selected=[r for r in candidates if field!='DD' or r[field]*sign>SIGN_TOL]
            ordered=sorted(selected,key=lambda r:(-sign*r[field],r['reference_row']))
            if not ordered:
                result.append(dict(scope=group,index=key,rank='',atom='',reference_row='',wave_row='',value=''))
            last=None
            for pos,r in enumerate(ordered,1):
                if r[field]!=last:
                    position=pos
                last=r[field]
                result.append(dict(scope=group,index=key,rank=position,atom=r['atom'],
                              reference_row=r['reference_row'],wave_row=r['wave_row'],value=r[field]))
    return result


def calculate_sites(args,data,mol,sources):
    methods=list(dict.fromkeys(args.fukui or ['ow','frozen']))
    require(math.isfinite(args.delta) and args.delta>0,'Invalid OW width')
    engine=Engine(args.threads,args.multiwfn,args.settings)
    refs=reference_atoms(mol)
    members=read_correspondence(args,data,refs)
    out=args.out
    info=dict(reference=data['molecule'],origin=data['origin'],job_sha256=data['job_sha256'],
              partition='Hirshfeld',unit='dimensionless',methods=methods,multiwfn_sha256=sha(engine.exe),
              DD_sign_tolerance=SIGN_TOL,phases={})
    params,ranking,maps=[],[],[]
    for phase,meta in data['phases'].items():
        file,xyz,mapping=sources[phase]
        spec=meta['spectrum']
        folder=out/phase
        menu='100\n2\n2\natoms.xyz\n0\n'
        if 'frozen' in methods:
            menu+=f"8\n8\n1\n{spec['HOMO']}\n{spec['LUMO']}\n0\n-10\n"
        if 'ow' in methods:
            menu+=f'22\n4\n{args.delta:.10f}\n5\n6\n0\n'
        log=engine.run(file,folder,menu+'q\n',['atoms.xyz'])
        require(sha(file)==meta['wave_sha256']==read(folder/'command.json')['sha256'],'Changed wavefunction')
        symbols=native_atoms(folder/'atoms.xyz',mol,xyz,mapping)
        details=dict(wave_sha256=meta['wave_sha256'],route_level=[meta['method'],meta['basis']],
                     warnings=meta['warnings'],xyz_sha256=sha(folder/'atoms.xyz'),log_sha256=sha(folder/'multiwfn.log'))
        info['phases'][phase]=details
        for method in methods:
            x,stats=parse_ow(log,symbols,spec,args.delta) if method=='ow' else parse_frozen(log,symbols,spec)
            stats.update(validate_values(x))
            details[method]=stats
            if method=='ow':
                table(folder/'weights.csv',stats.pop('weights'))
            mapped=map_rows(refs,mapping,symbols,x)
            base=dict(reference=data['molecule'],phase=phase,method=method)
            params.extend([dict(base,**r) for r in mapped])
            ranking.extend([dict(base,**r) for r in rank(mapped)])
        for r in members:
            m=mapped[r['reference_row']-1]
            link=dict(r)
            link['reference_atom']=link.pop('atom')
            maps.append(dict(reference=data['molecule'],phase=phase,**link,
                             member_atom=r['element']+str(r['member_row']),
                             wave_atom=r['element']+str(m['wave_row']),wave_row=m['wave_row'],
                             wave_parent=m['wave_parent'],reference_group=m['reference_group']))
        print(phase,'verified',len(refs),'wavefunction centers, methods',methods,flush=True)
    table(out/'parameters.csv',params)
    table(out/'correspondence.csv',maps)
    table(out/'ranking.csv',ranking)
    table(out/'sites.csv',[r for r in ranking if r['rank'] in (1,'')])
    info['files']={f.name:sha(f) for f in out.glob('*.csv')}
    save(out/'condensed.json',info)
    print('Atomic indices:',out/'parameters.csv')
