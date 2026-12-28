"""Audit a single-residue, nonperiodic Amber topology against a verified all-H pose."""
from collections import defaultdict,Counter
import math,re
import numpy as np
from mw import require
from poses import validate_xyz
import topology as top
from frcmod import same_values


def decode(path):
    fields={}
    for group in path.read_text('ascii').split('%FLAG ')[1:]:
        lines=group.splitlines()
        key=lines[0].strip()
        require(key not in fields,'Duplicate prmtop field '+key)
        lines=[line for line in lines[1:] if not line.startswith('%COMMENT')]
        spec=re.fullmatch(r'%FORMAT\(\d+([AaIiEeFf])(\d+)(?:\.\d+)?\)',lines[0].strip())
        require(spec,'Unknown prmtop format '+key)
        w=int(spec[2])
        cast={'a':str,'i':int,'e':float,'f':float}[spec[1].lower()]
        # Adjacent 4-character names like Cl18Cl19 must not be joined.
        fields[key]=[cast(s[j:j+w].strip()) for s in lines[1:] for j in range(0,len(s),w)
                     if s[j:j+w].strip()]
        if cast==float:
            require(all(math.isfinite(x) for x in fields[key]),'Non-finite '+key)
    return fields


def check_atoms(d,folder,p,types,lib,masses):
    n=len(types)
    require(d['POINTERS'][0]==n and d['RESIDUE_POINTER']==[1] and d['ATOM_NAME']==p['names']
            and d['AMBER_ATOM_TYPE']==types and d['ATOMIC_NUMBER']==[a.GetAtomicNum() for a in p['mol'].GetAtoms()]
            and d['CHARGE']==[0.]*n and d['MASS']==[masses[t] for t in types],
            'Amber label, element, type, mass or placeholder charge changed')
    lines=(folder/'ligand.inpcrd').read_text('ascii').splitlines()
    require(lines[1].split()==[str(n)],'Invalid inpcrd atom count')
    xyz=np.array([float(s[j:j+12]) for s in lines[2:] for j in range(0,len(s),12) if s[j:j+12].strip()]).reshape(n,3)
    error=float(np.max(abs(xyz-p['xyz'])))
    require(error<=5.1e-8,'Amber atom order or coordinates changed')
    validate_xyz(p['mol'],xyz)
    nt=d['POINTERS'][1]
    ix=d['ATOM_TYPE_INDEX']
    require(len(ix)==n and set(ix)==set(range(1,nt+1)) and len(d['NONBONDED_PARM_INDEX'])==nt*nt,
            'Invalid LJ type indices')
    bytype={}
    for t,k in zip(types,ix):
        require(bytype.setdefault(t,k)==k,'Inconsistent LJ type index')
    # Amber may collapse identical LJ types. Test the entire mixing matrix in native units.
    for a,i in bytype.items():
        ra,ea=lib['LJ',a][0][1]
        for b,j in bytype.items():
            rb,eb=lib['LJ',b][0][1]
            k=d['NONBONDED_PARM_INDEX'][(i-1)*nt+j-1]-1
            require(0<=k<len(d['LENNARD_JONES_ACOEF']),'Non-LJ interaction detected')
            r=ra+rb
            e=math.sqrt(ea*eb)
            for param,expected in [('ACOEF',e*r**12),('BCOEF',2*e*r**6)]:
                require(math.isclose(d['LENNARD_JONES_'+param][k],expected,rel_tol=1e-6,abs_tol=1e-9),
                        'Amber LJ combination mismatch '+a+'-'+b)
    return error


def improper_order(ids,near):
    # Sign-encoded Amber indices cannot store negative zero. LEaP may reverse
    # all four atoms. Only a complete reversal preserves this torsion exactly.
    options=[q for q in (ids,ids[::-1]) if set(near[q[2]])==set(q)-{q[2]}]
    require(len(options)==1,'Ambiguous or disconnected improper '+str(ids))
    return options[0]


def check_dump(file,entries,atoms):
    """Read amplitudes, phases, multiplicities and actual atom IDs back from gmx dump."""
    text=file.read_text('utf8')
    fudge=re.search(r'fudgeQQ\s*=\s*(\S+)',text)
    require(fudge and abs(float(fudge[1])-1/1.2)<1e-6,'Wrong compiled Coulomb scaling')
    masses=re.findall(r'atom\[\s*(\d+)\]=\{type=[^\n]*?\bm=\s*([^,]+),',text)
    require(len(masses)==len(atoms) and all(int(i)==j and abs(float(m)-float(atoms[j][7]))<.00001
            for j,(i,m) in enumerate(masses)),'Compiled mass or atom index differs')
    counts={}
    for sec,code in [('propers','PDIHS'),('impropers','PIDIHS')]:
        params={}
        for i,phase,k,m in re.findall(r'functype\[(\d+)\]='+code+
                r',\s*phiA=\s*([^,]+),\s*cpA=\s*([^,]+),[^\n]*?mult=\s*(\d+)',text):
            params[int(i)]=[float(phase),float(k),int(m)]
        compiled=defaultdict(list)
        for t,ids in re.findall(r'(?m)^\s*\d+\s+type=\s*(\d+) \('+code+r'\)[ \t]*([0-9 \t]+)$',text):
            compiled[tuple(int(i)+1 for i in ids.split())].append(params[int(t)])
        target=defaultdict(list)
        for ids,values,_ in entries[sec]:
            if sec=='impropers' or float(values[2])!=0:
                target[ids].append(list(map(float,values[1:])))
        nonzero={k:[v for v in group if v[1]!=0 or sec=='impropers'] for k,group in compiled.items()}
        require(all(same_values(nonzero.get(k,[]),target.get(k,[])) for k in set(nonzero)|set(target)),
                'GROMACS torsion value or order mismatch for '+sec)
        counts[sec]=sum(len(v) for v in target.values())
    return counts


def exclusions(d,p):
    expected=p['graph']['bonds']|p['graph']['pairs']|{(i,k) for i,_,k in p['graph']['angles']}
    off=0
    seen=[]
    require(len(d['NUMBER_EXCLUDED_ATOMS'])==len(p['rows']),'Missing exclusions')
    for i,size in enumerate(d['NUMBER_EXCLUDED_ATOMS'],1):
        row=d['EXCLUDED_ATOMS_LIST'][off:off+size]
        require(len(row)==size and (row==[0] or all(j>i for j in row)),'Invalid exclusion')
        seen.extend((i,j) for j in row if j)
        off+=size
    require(off==len(d['EXCLUDED_ATOMS_LIST']) and Counter(seen)==Counter(expected),'1-2/1-3/1-4 exclusions differ')


def angle(deg):
    # LEaP rounds its radian conversion constant.
    return round(deg) if abs(deg-round(deg))<.0002 else deg


def inspect(folder,p,types,lib,masses,entries):
    d=decode(folder/'ligand.prmtop')
    error=check_atoms(d,folder,p,types,lib,masses)
    exclusions(d,p)
    check=defaultdict(list)
    native={}
    pairs=[]
    for key,sec,width in [('BONDS','bonds',3),('ANGLES','angles',4),('DIHEDRALS','propers',5)]:
        for tail in ('_INC_HYDROGEN','_WITHOUT_HYDROGEN'):
            vals=d[key+tail]
            require(len(vals)%width==0,'Truncated Amber interactions')
            for start in range(0,len(vals),width):
                row=vals[start:start+width]
                offsets=row[:-1]
                ids=tuple(abs(v)//3+1 for v in offsets)
                k=row[-1]-1
                require(k>=0 and len(set(ids))==width-1 and max(ids)<=len(types) and
                        all(v%3==0 for v in offsets) and all(v>=0 for v in offsets[:2]),'Invalid Amber indices')
                if sec=='bonds':
                    v=[d['BOND_EQUIL_VALUE'][k]/10,d['BOND_FORCE_CONSTANT'][k]*836.8]
                elif sec=='angles':
                    v=[math.degrees(d['ANGLE_EQUIL_VALUE'][k]),d['ANGLE_FORCE_CONSTANT'][k]*8.368]
                else:
                    phase=angle(math.degrees(d['DIHEDRAL_PHASE'][k]))
                    periodicity=d['DIHEDRAL_PERIODICITY'][k]
                    require(periodicity>0 and periodicity.is_integer(),'Invalid torsion period')
                    v=[phase,d['DIHEDRAL_FORCE_CONSTANT'][k]*4.184,int(periodicity)]
                    if offsets[3]<0:
                        q=improper_order(ids,p['near'])
                        require(offsets[2]<0 and q[2] not in native,'Unsupported repeated improper or 1-4 term')
                        native[q[2]]=dict(raw=ids,ids=q,values=v)
                        continue
                    if offsets[2]>=0:
                        require(abs(d['SCEE_SCALE_FACTOR'][k]-1.2)<1e-7 and
                                abs(d['SCNB_SCALE_FACTOR'][k]-2)<1e-7,'Wrong 1-4 scaling')
                        pairs.append(top.canon((ids[0],ids[3])))
                check[sec,top.canon(ids)].append(v)
    require(Counter(pairs)==Counter(p['graph']['pairs']),'Wrong Amber 1-4 pair list')
    expected=defaultdict(list)
    for sec in ('bonds','angles','propers'):
        for ids,params,_ in entries[sec]:
            expected[sec,top.canon(ids)].append(list(map(float,params[1:])))
    require(set(check)==set(expected),'Amber and Sobtop interactions differ')
    for key,rows in check.items():
        require(same_values(rows,expected[key]),'Amber and Sobtop disagree '+str((key,rows,expected[key])))
    log=(folder/'leap.log').read_text('ascii',errors='replace')
    warnings=re.findall(r'No sp2 improper torsion term for\s+([^\r\n]+)\s+atoms are:\s+([^\r\n]+)',log)
    missing=[]
    for ty,names in warnings:
        ids=tuple(p['names'].index(name)+1 for name in names.split())
        require(len(ids)==4 and '-'.join(types[i-1] for i in ids)==ty.strip() and
                set(ids)-{ids[2]}==set(p['near'][ids[2]]) and ids[2] not in native,'Ambiguous LEaP warning')
        missing.append(ids[2])
    require(len(re.findall(r'(?i)Warning:',log))==len(missing),'Unexpected LEaP warning')
    require(len(native)==int(re.search(r'total\s+(\d+) improper torsion',log)[1]),'Improper count mismatch')
    return native,dict(unassigned=sorted(missing),impropers=len(native),coordinate_error_A=error,
                       proper_terms=sum(len(v) for (s,_),v in check.items() if s=='propers'),
                       pairs14=len(pairs),lj_combinations=len(set(types))**2)
