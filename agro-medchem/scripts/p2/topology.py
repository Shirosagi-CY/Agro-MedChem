"""Normalize native Sobtop indices without permuting individual interaction terms."""
from collections import Counter,defaultdict
from itertools import permutations
import re
import numpy as np
from mw import require,save
from poses import validate_xyz

ARITY={'bonds':2,'angles':3,'propers':4,'impropers':4,'pairs':2}
SECTION={'bonds':'BOND','angles':'ANGLE','propers':'DIHEDRAL','impropers':'IMPROPER'}
SPEC={'bonds':('1',5),'angles':('1',6),'propers':('9',8),'impropers':('4',8),'pairs':('1',3)}
HEADER='; P2.2 DRAFT | WAITING_RESP2 | No production use. See parameter-audit.csv\n'


def read_top(file):
    current=None
    result={}
    for line in file.read_text(encoding='utf8',errors='replace').splitlines():
        data,_,comment=line.partition(';')
        data=data.strip()
        if not data:
            continue
        if data.startswith('['):
            current=data.strip('[] ').lower()
            if current=='dihedrals':
                current=comment.strip().lower()
            require(current in ('atoms','atomtypes','moleculetype',*ARITY) and current not in result,
                    'Unknown or duplicate topology section '+line)
            result[current]=[]
        else:
            require(current and not data.startswith('#'),'Unsupported Sobtop ITP line')
            result[current].append((data.split(),comment.strip()))
    require({'atoms','atomtypes','moleculetype','bonds'}<=set(result),'Incomplete Sobtop topology')
    require(len(result['moleculetype'])==1 and result['moleculetype'][0][0][-1]=='3','Unexpected nrexcl')
    for key in ARITY:
        result.setdefault(key,[])
    return result


def gro(path,precision=3):
    lines=path.read_text(encoding='ascii').splitlines()
    require(int(lines[1])==len(lines)-3,'Wrong GRO count')
    names=[]
    xyz=[]
    w=precision+5
    for nr,l in enumerate(lines[2:-1],1):
        require(int(l[15:20])==nr,'Bad GRO row number')
        names.append(l[10:15].strip())
        xyz.append([float(l[20+i*w:20+(i+1)*w])*10 for i in range(3)])
    return names,np.array(xyz)


def native_map(pose,names,xyz):
    """GRO is rounded to 0.001 nm. Match by all three coordinates, including H."""
    n=len(pose['rows'])
    require(len(names)==len(xyz)==n,'GRO lost centers')
    matches=np.max(abs(xyz[:,None,:]-pose['xyz'][None,:,:]),axis=2)<=.00501
    require((matches.sum(0)==1).all() and (matches.sum(1)==1).all(),'Nonunique or shifted Sobtop coordinates')
    idx=matches.argmax(1)
    require([pose['names'][i] for i in idx]==names,'GRO labels conflict with matched coordinates')
    aligned=xyz[np.argsort(idx)]
    validate_xyz(pose['mol'],aligned)
    return (idx+1).tolist(),float(np.max(abs(aligned-pose['xyz'])))


def read_raw(folder,pose,types):
    root=folder/'raw'
    raw=read_top(root/'out.itp')
    text=(root/'out.top').read_text(errors='replace')
    require(re.search(r'(?m)^\s*1\s+2\s+yes\s+0\.5\s+0\.8333\s*$',text)
            and text.count('#include "out.itp"')==1,'Check 1-4 scaling and generated include')
    names,xyz=gro(root/'out.gro')
    order,error=native_map(pose,names,xyz)
    require(len(raw['atoms'])==len(order)==len(types),'Wrong number of topology atoms')
    atoms=[None]*len(order)
    for i,(cells,_) in enumerate(raw['atoms'],1):
        j=order[i-1]
        require(len(cells)==8 and int(cells[0])==i and cells[4]==names[i-1] and
                cells[1]==types[j-1] and float(cells[6])==0 and float(cells[7])>0,
                'ITP/GRO name, type, charge or index conflict at '+str(i))
        atoms[j-1]=[str(j),cells[1],'1','LIG',cells[4],str(j),'AGRO_PENDING',cells[7]]
    entries={k:[] for k in ARITY}
    for section,n in ARITY.items():
        for tokens,comment in raw[section]:
            function,width=SPEC[section]
            require(len(tokens)==width and tokens[n]==function and np.isfinite(np.array(tokens,float)).all(),
                    'Unknown, missing or non-finite '+section+' fields')
            old=tuple(map(int,tokens[:n]))
            require(len(set(old))==n and min(old)>0 and max(old)<=len(order),'Invalid '+section+' indices')
            ids=tuple(order[j-1] for j in old)
            entries[section].append((ids,tuple(tokens[n:]),comment))
    return order,error,atoms,raw['atomtypes'],entries


def canon(ids):
    return min(ids,ids[::-1])


def coverage(pose,entries):
    for key,expected in pose['graph'].items():
        observed=[canon(ids) for ids,_,_ in entries[key]]
        require(set(observed)==expected and (key=='propers' or len(set(observed))==len(observed)),
                'Omitted, duplicated or incorrect '+key+' in topology')
    centers=[]
    for ids,_,_ in entries['impropers']:
        i=ids[2]
        require(i not in centers and set(pose['near'][i])==set(ids)-{i},'Improper center/connectivity error')
        centers.append(i)
    return centers


def close(actual,expected):
    return len(actual)==len(expected) and np.allclose(actual,expected,rtol=1.2e-6,atol=5.1e-6)


def convert(sec,v):
    if sec=='BOND':
        return [v[1]/10,v[0]*836.8]
    if sec=='ANGLE':
        return [v[1],v[0]*8.368]
    if sec=='LJ':
        return [v[0]*.2/(2**(1/6)),v[1]*4.184]
    if sec=='IMPROPER':
        return [v[1],v[0]*4.184,abs(v[2])]
    return [v[2],v[1]/v[0]*4.184,abs(v[3])]


def compatible(key,actual,improper):
    pattern=key.split('-')
    if improper:
        variants=((x,y,actual[2],z) for x,y,z in permutations([actual[0],actual[1],actual[3]]))
    else:
        variants=[actual,actual[::-1]]
    return len(pattern)==len(actual) and any(all(a=='X' or a==b for a,b in zip(pattern,row)) for row in variants)


def audit(pose,types,atoms,at,entries,lib):
    """Check functional forms, units and the complete Fourier series chosen by Sobtop."""
    centers=coverage(pose,entries)
    rows=[]
    issues=[]
    lj={}
    def report(section,ids,source,key,lines,values,note=''):
        tag='-'.join(pose['names'][i-1] for i in ids)
        entry=dict(section=section,atoms=tag,types='-'.join(types[i-1] for i in ids),
                   status=source,source_key=key,library_lines=lines,gromacs_values=values,note=note)
        rows.append(entry)
        if source in ('SOBTOP_FALLBACK','NO_IMPROPER','ESTIMATE'):
            issues.append(entry)
    for rec,_ in at:
        require(len(rec)==7 and rec[4]=='A' and rec[0] not in lj and float(rec[3])==0,'Invalid atom type')
        name=rec[0]
        locs=[i+1 for i,t in enumerate(types) if t==name]
        require(locs and all(pose['mol'].GetAtomWithIdx(i-1).GetAtomicNum()==int(rec[1])
                and abs(float(atoms[i-1][7])-float(rec[2]))<.0001 for i in locs),
                'Element or mass mismatch for '+name)
        source=lib.get(('LJ',name),[])
        require(len(source)==1 and close(list(map(float,rec[5:])),convert('LJ',source[0][1])),
                'Unverified sigma or epsilon for '+name)
        lj[name]=rec
        report('LJ',locs,'GAFF2',name,source[0][0],' '.join(rec[5:]))
    require(set(types)==set(lj),'Incomplete LJ coverage')
    fourier=defaultdict(list)
    for key in SECTION:
        sec=SECTION[key]
        for ids,params,comment in entries[key]:
            ty=[types[i-1] for i in ids]
            vals=list(map(float,params[1:]))
            if 'guess' in comment.lower():
                if sec=='IMPROPER' and 'ca-ha' in comment:
                    row=lib['IMPROPER','X-X-ca-ha'][0]
                    require(close(vals,convert(sec,row[1])),'Unrecognized improper fallback')
                    report(sec,ids,'SOBTOP_FALLBACK','X-X-ca-ha',row[0],' '.join(params[1:]),comment)
                else:
                    report(sec,ids,'ESTIMATE','',None,' '.join(params[1:]),comment)
                continue
            m=re.search(r'\bprebuilt\s+(\S+)\s*$',comment)
            require(m and compatible(m[1],ty,key=='impropers'),'Unverified assignment '+comment)
            rule=m[1]
            source=lib.get((sec,rule),[])
            hits=[line for line,v in source if close(vals,convert(sec,v))]
            require(hits,'Parameter conversion or source mismatch '+comment)
            if key=='propers':
                fourier[canon(ids),rule].append(vals)
            report(sec,ids,'GAFF2_WILDCARD' if 'X' in rule else 'GAFF2',rule,
                   ','.join(map(str,hits)),' '.join(params[1:]))
    series=[]
    for (ids,rule),observed in fourier.items():
        groups=[]
        current=[]
        for line,raw in lib['DIHEDRAL',rule]:
            current.append((line,convert('DIHEDRAL',raw)))
            if raw[-1]>0:
                groups.append(current)
                current=[]
        matched=[group for group in groups if len(group)==len(observed) and
                 all(close(v,r[1]) for v,r in zip(sorted(observed),sorted(group,key=lambda a:a[1])))]
        require(matched,'Incomplete Fourier series for '+str(ids))
        if len(groups)>1:
            series.append(dict(member_rows=list(ids),key=rule,alternatives=len(groups),
                          matched_library_lines=[v[0] for v in matched[-1]]))
    # A GAFF ring carbon can be typed cc/cd. Sobtop dev5 does not always
    # generate a planarity term for these sites. Do not silently add parameters.
    for i,near in pose['near'].items():
        atom=pose['mol'].GetAtomWithIdx(i-1)
        if len(near)==3 and atom.GetHybridization().name=='SP2' and i not in centers:
            report('IMPROPER',(near[0],near[1],i,near[2]),'NO_IMPROPER','',None,'',
                   'Three-coordinate sp2 center without explicit improper. Review planarity before use.')
    return rows,issues,series


def signature(pose,atoms,at,entries):
    ref={r['member_row']:r['reference_row'] for r in pose['rows']}
    values=Counter()
    for a in atoms:
        values[('atom',ref[int(a[0])],a[1],float(a[7]))]+=1
    for a,_ in at:
        values[('LJ',a[0],float(a[5]),float(a[6]))]+=1
    for sec,data in entries.items():
        for ids,params,_ in data:
            nums=tuple(ref[i] for i in ids)
            # Never sort an improper. Its center is third and ordering matters.
            values[(sec,nums if sec=='impropers' else canon(nums),tuple(map(float,params)))]+=1
    return values


def write_draft(folder,pose,atoms,at,entries):
    # Topology cannot instantiate LIG until reviewed. The temporary validation
    # branch is used only by a static preprocessor in an isolated directory.
    save(folder/'ligand_types.itp',HEADER+'[ atomtypes ]\n'+''.join(' '.join(a)+'\n' for a,_ in at))
    body=HEADER+'#ifdef AGRO_STATIC_CHECK\n#define AGRO_PENDING 0.0000000000\n'
    body+='[ moleculetype ]\nLIG 3\n\n[ atoms ]\n; nr type resnr residue atom cgnr charge mass\n'
    body+=''.join(' '.join(a)+'\n' for a in atoms)
    for sec in ('bonds','angles','propers','pairs','impropers'):
        key='dihedrals' if sec in ('propers','impropers') else sec
        body+=f'\n[ {key} ] ; {sec}\n'
        for ids,params,comment in entries[sec]:
            body+=' '.join(map(str,ids))+' '+' '.join(params)+' ; '+comment+'\n'
    body+='\n#ifdef POSRES_LIG\n#include "posre_lig.itp"\n#endif\n#undef AGRO_PENDING\n#endif\n'
    save(folder/'ligand.itp',body)
    save(folder/'posre_lig.itp',HEADER+'[ position_restraints ]\n; local IDs, optional 1000 kJ mol^-1 nm^-2\n'+
         ''.join(f"{r['member_row']} 1 1000 1000 1000\n" for r in pose['rows'] if r['element']!='H'))
    save(folder/'ligand.top',HEADER+'[ defaults ]\n1 2 yes 0.5 0.8333\n\n#include "ligand_types.itp"\n'
         '#include "ligand.itp"\n\n[ system ]\nLigand draft\n\n[ molecules ]\nLIG 1\n')
    text=pose['molecule']+' | isolated original docking frame (nm)\n'+str(len(atoms))+'\n'
    for i,(label,xyz) in enumerate(zip(pose['names'],pose['xyz']),1):
        text+=f'{1:5d}{"LIG":<5}{label:>5}{i:5d}'+''.join(f'{x/10:13.8f}' for x in xyz)+'\n'
    save(folder/'ligand.gro',text+'   0.00000   0.00000   0.00000\n')
    labels,xyz=gro(folder/'ligand.gro',8)
    require(labels==pose['names'] and np.max(abs(xyz-pose['xyz']))<5.01e-8,'GRO precision/order lost')
    validate_xyz(pose['mol'],xyz)
    return float(np.max(abs(xyz-pose['xyz'])))
