"""GROMACS zero-step assembly evidence. No dynamics or energy evaluation."""
import re,gzip
from decimal import Decimal as D
import numpy as np
import static24 as st, receptor24 as rec
from mw import require,save
from poses import validate_xyz


def archive(path,text=None):
    if text is None:
        with gzip.open(path,'rt',encoding='utf8') as f:
            return f.read()
    with path.open('xb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,compresslevel=2,mtime=0) as f:
            f.write(text.encode('utf8'))
    return text


def check_log(log,charge):
    require(not re.search(r'(?im)^\s*(WARNING|Fatal error)\b',log),'Review GROMACS preprocessing warning')
    values=re.findall(r'System has non-zero total charge:\s*(\S+)',log)
    require((len(values)==1 and abs(float(values[0])-charge)<.0001)
            if charge else not values or (len(values)==1 and abs(float(values[0]))<.0001),
            'Preprocessing charge inconsistent with molecular inventory')


def blocks(dump):
    return re.split(r'(?m)^\s*moltype \(\d+\):\s*$',dump)


def canonical(block):
    # ffparams indices shift with the size of the Lennard-Jones matrix.
    return re.sub(r' type=\d+ \(', ' type=X (',block.split('\ngrp[')[0]).strip()


def body(text):
    return [s.partition(';')[0].strip() for s in text.partition('[ system ]')[0].splitlines()
            if s.partition(';')[0].strip()]


def templates(text,names):
    out={}
    for piece in re.split(r'(?m)^\s*\[\s*moleculetype\s*\].*$',text)[1:]:
        name=rec.section('[ moleculetype ]\n'+piece,'moleculetype')[0][0]
        if name in names:
            require(name not in out,'Duplicate topology definition')
            out[name]=rec.section(piece,'atoms')
    return out


def assign(text,values):
    # Replace only the validated, still-zero seventh column of the single LIG atom table.
    hit=[]
    def row(match):
        i=len(hit)
        require(i<len(values) and int(match[1])==i+1 and D(match[2])==0,'Invalid base LIG table')
        hit.append(i)
        return match[0][:match.start(2)-match.start()]+format(values[i],'.11f')+match[3]
    changed=re.sub(r'(?m)^[ \t]*(\d+)[ \t]+PYD_\w+[ \t]+1[ \t]+LIG[ \t]+\S+[ \t]+\d+[ \t]+(\S+)([ \t]+[^\n]+)$',row,text)
    require(len(hit)==len(values)>0,'Ambiguous LIG atom table')
    return changed


def charge_readback(block,values):
    ab=re.findall(r'\bq=\s*([^,]+), mB=\s*[^,]+, qB=\s*([^,]+),',block)
    require(len(ab)==len(values)>0,'Incomplete charge readback')
    checked=[]
    for (a,b),v in zip(ab,values):
        x,y=D(a),D(b)
        require(x.is_finite() and x==y and re.fullmatch(r'-?\d\.\d{5,}[eE][+-]\d+',a.strip()),
                'Invalid A/B charge or precision')
        tol=D('.5').scaleb(x.as_tuple().exponent)+abs(D.from_float(float(np.float32(float(v))))-v)
        require(x.is_zero()==v.is_zero() and abs(x-v)<=tol and st.close(x,v),
                'Compiled charge differs from accepted member row')
        checked.append(dict(q_e=str(x),qB_e=str(y),error_e=str(abs(x-v)),tol_e=str(tol)))
    return checked


def check_expanded(src,expanded,mode,molecules,values=None):
    old=archive(src/'static'/(mode+'-expanded.txt.gz'))
    if values is not None:
        old=assign(old,values)
    require(body(old)==body(expanded),'Force field, parameter or solute definitions changed')
    require(rec.section(expanded,'molecules')==[[t,str(count)] for t,count in molecules.items()],
            'Wrong expanded molecule numbers')
    return templates(expanded,molecules)


def solute_evidence(dump,src,mode,rows,values=None):
    parts=blocks(dump)
    old=blocks(archive(src/'static'/(mode+'-dump.txt.gz')))
    def match(j):
        a,b=canonical(old[j]),canonical(parts[j])
        if values is not None and j==4:
            # A/B values are verified separately, never mask mass/type/index fields.
            charge_readback(parts[j],values)
            mask=r'\b(qB?)=\s*[^,]+,'
            return re.sub(mask,r'\1=*,',a)==re.sub(mask,r'\1=*,',b)
        return a==b
    require(len(old)==5 and all(match(j) for j in range(1,5)),
            'Compiled solute differs from validated dry topology')
    # Check the actual values behind renumbered bonded function indices.
    def bonded(p):
        table={int(i):v for i,v in re.findall(r'functype\[\s*(\d+)\]=([^\n]*)',p[0])}
        return [table[int(i)] for b in p[1:5] for i in re.findall(r' type=(\d+) \(',b)]
    require(bonded(parts)==bonded(old),'Solute interaction parameters changed')
    q=re.findall(r'\bq=\s*([^,]+), mB=',parts[4])
    require(len(q)==len(rows),'Incorrect ligand atom count')
    if mode=='markers':
        decoded=[(D(s)*1000+len(rows)+1)/2 for s in q]
        require(decoded==[int(r['reference_row']) for r in rows],'Incorrect hydrogen or charge mapping')
        ids=list(map(int,decoded))
    else:
        if values is None:
            require(all(D(s)==0 for s in q),'Unexpected physical ligand charge in preview')
        ids=[]
    return parts,ids


def inspect(dump,expanded,mode,src,p,rows,molecules,xyz,m,charge,values=None):
    require(values is None or mode=='zero','Conflicting charge and marker modes')
    fields=check_expanded(src,expanded,mode,molecules,values)
    parts,decoded=solute_evidence(dump,src,mode,rows,values)
    head=parts[0]
    order=re.findall(r'moltype\s*=\s*(\d+) "([^"]+)"\s+#molecules\s*=\s*(\d+)',head)
    require(len(parts)==len(molecules)+1 and order==[(str(i),s,str(v)) for i,(s,v) in enumerate(molecules.items())],
            'Incorrect TPR molecule blocks')
    require(st.close(re.search(r'fudgeQQ\s*=\s*(\S+)',head)[1],1/1.2)
            and re.search(r'(?m)^\s*nsteps\s*=\s*0\s*$',head),'Wrong static settings')
    ff={r[0]:r for r in rec.section(expanded,'atomtypes')}
    lj={t:tuple(map(float,r[-2:])) for t,r in ff.items()}
    qsum=0.
    total=D(0)
    typeids={}
    offset=0
    parameters=[]
    for index,(mol,count) in enumerate(molecules.items(),1):
        block=parts[index]
        atoms=fields[mol]
        require(re.search(r'\bname="([^"]+)"',block)[1]==mol,'Bad compiled molecule name')
        data=re.findall(r'atom\[\s*(\d+)\]=\{type=\s*(\d+),\s*typeB=\s*(\d+),[^\n]*?\bm=\s*([^,]+), q=\s*([^,]+), mB=\s*([^,]+), qB=\s*([^,]+), resind=',block)
        names=re.findall(r'atom\[\s*\d+\]=\{name="([^"]+)"',block)
        types=re.findall(r'\btype\[\s*\d+\]=\{name="([^"]+)",nameB="([^"]+)"',block)
        require(len(data)==len(atoms)==len(types)==len(names),'Wrong atom table size')
        if mol=='LIG':
            require([int(r['system_row']) for r in rows]==list(range(offset+1,offset+1+len(rows))),
                    'Ligand offset changed')
        qmol=D(0)
        for i,(detail,a) in enumerate(zip(data,atoms)):
            j,idx,idxb,mass,q,massb,qb=detail
            typ=a[1]
            ref_mass=a[7] if len(a)>7 else ff[typ][-5]
            require(j==str(i) and names[i]==a[4] and types[i]==(typ,typ) and idx==idxb and
                mass==massb and q==qb and st.close(q,a[6]) and st.close(mass,ref_mass) and
                typeids.setdefault(typ,int(idx))==int(idx),'TPR mass/charge/type mismatch in '+mol)
            qmol+=D(a[6])
            qsum+=float(q)*count
            if index>4:
                parameters.append(dict(molecule=mol,atom=a[4],atomtype=typ,mass=float(mass),
                    charge_e=float(q),sigma_nm=lj[typ][0],epsilon_kJ_mol=lj[typ][1]))
        if index>4:
            require(qmol=={'SOL':0,'NA':1,'CL':-1}[mol],'Invalid water or ion charge')
            if mol=='SOL':
                require(names==['OW','HW1','HW2','MW'][:len(atoms)] and
                        [a for _,a in st.interactions(block,'SETTLE')]==[(1,2,3)],'Invalid water model')
                if len(atoms)==4:
                    require('VSITE' in block,'Missing water virtual site')
            else:
                require(names==[mol] and all(x>0 for x in lj[atoms[0][1]]),'Ion name or LJ missing')
        offset+=len(atoms)*count
        total+=qmol*count
    require(offset==len(xyz) and abs(total-charge)<D('.0001') and abs(qsum-charge)<.001,
            'TPR net charge/count mismatch')
    mixed=st.check_lj(head,lj,[r[1] for r in fields['LIG']],typeids,parts[4])
    vectors=np.array([v.split(',') for v in re.findall(r'(?m)^\s*box\[\s*\d+\]=\{([^}]+)\}',dump)],float)
    require(vectors.shape==(3,3) and np.allclose(vectors,m,atol=.00006,rtol=0),'Compiled box mismatch')
    coord=re.findall(r'(?m)^\s*x\[\s*(\d+)\]=\{([^}]+)\}',dump)
    require(len(coord)==len(xyz) and all(int(i)==j for j,(i,v) in enumerate(coord)),
            'Nonsequential compiled global atom indices')
    got=np.array([v.split(',') for i,v in coord],float)
    require(got.shape==xyz.shape and np.allclose(got,xyz,rtol=6.e-6,atol=1.e-6),'Compiled coordinate mismatch')
    validate_xyz(p['mol'],got[[int(r['system_row'])-1 for r in rows]]*10)
    result=dict(atoms=len(xyz),charge_e=str(total),formal_charge_e=charge,compiled_charge_e=round(qsum,8),
        max_dump_delta_nm=round(float(np.max(np.abs(got-xyz))),9),lj_checks=mixed,
        decoded_reference_rows=decoded,solvent_parameters=parameters)
    if values is not None:
        result['charge_readback']=charge_readback(parts[4],values)
    return result
