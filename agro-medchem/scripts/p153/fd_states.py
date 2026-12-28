"""Fixed-nuclei electronic states. Coordinates are in angstrom, IDs are one based."""
from hashlib import sha256
import re
import numpy as np
from rdkit import Chem
from mw import require,sha
from gaussian_read import read_fchk,read_log,check_phase,BOHR
from stereo_map import proper_rotation

PT=Chem.GetPeriodicTable()
STATES={'N':0,'N+1':1,'N-1':-1}
TOL=1.e-5


def frame(z,xyz,numbers,coords):
    """Get native rows and reference -> native proper transform. No nearest-H guesses."""
    a,b=np.asarray(xyz,float),np.asarray(coords,float)
    n=len(z)
    require(sorted(z)==sorted(numbers) and a.shape==b.shape==(n,3)
            and np.isfinite(a).all() and np.isfinite(b).all(),'Different nuclei or invalid geometry')
    colors=np.equal.outer(z,numbers)
    def distances(x,y):
        return np.linalg.norm(x[:,None]-y[None,:],axis=2)
    direct=colors & (distances(a,b)<=TOL)
    def unique(candidates):
        return (candidates.sum(0)==1).all() and (candidates.sum(1)==1).all()
    if unique(direct):
        idx=direct.argmax(axis=1)
        rot=np.eye(3)
        shift=np.zeros(3)
    else:
        def signatures(x,ids):
            ids=np.asarray(ids)
            d=distances(x,x)
            return np.concatenate([np.sort(d[:,ids==k],axis=1) for k in sorted(set(ids))],axis=1)
        u,v=signatures(a,z),signatures(b,numbers)
        candidates=colors & np.array([np.max(abs(v-row),axis=1)<=2*TOL for row in u])
        require(unique(candidates),'Changed geometry or ambiguous atom mapping in rotated frame. Supply NoSymm states.')
        idx=candidates.argmax(axis=1)
        ac,bc=a-a.mean(0),b[idx]-b.mean(0)
        require(np.linalg.matrix_rank(ac,tol=TOL)>=2,'Linear molecule needs the original frame')
        rot=proper_rotation(ac,bc)
        shift=b.mean(0)-a.mean(0)@rot
    err=np.linalg.norm(a@rot+shift-b[idx],axis=1)
    require(np.linalg.det(rot)>.999999 and np.max(err)<=TOL,'Reflection or changed nuclear coordinates')
    return dict(native_rows=(idx+1).tolist(),rotation=rot.tolist(),shift_A=shift.tolist(),
                max_error_A=float(max(err)),errors_A=err.tolist())


def level(method,basis,route,phase):
    """Recognize a single DFT point and reproduce only supported physical settings."""
    check_phase(route,phase)
    m=method.lower()
    m=m[1:] if m[:1] in ('r','u') else m
    require(m in ('m062x','m06','b3lyp','pbe1pbe','wb97xd','b3pw91','cam-b3lyp','b3lyp5',
                  'bp86','tpsstpss','b97d','pbepbe'),'Unsupported reference functional '+m)
    basis=basis.lower()
    require(re.fullmatch(r'[a-z0-9+,()*-]+',basis) and basis not in ('gen','genecp'),
            'Use a named Gaussian basis')
    txt=re.sub(r'\s*([=/,])\s*',r'\1',route.lower().strip())
    txt=re.sub(r'^#(?:[pnt]\b)?','',txt).strip()
    tokens=txt.replace('/',' ').split()
    require(len([v for v in tokens if v in (m,'r'+m,'u'+m)])==1 and tokens.count(basis)==1,
            'Route and wavefunction method/basis disagree')
    keep=[]
    for v in tokens:
        if v in (m,'r'+m,'u'+m,basis,'geom=allcheck','nosymm','nosymmetry','sp','out=wfn'):
            continue
        if v.startswith('scf=') and re.fullmatch(r'scf=[a-z0-9(),=]+',v) and 'read' not in v:
            continue
        v=v.replace('empiricaldispersion=','em=').replace('integral=','int=')
        if v=='scrf=(solvent=water,smd)':
            v='scrf=(smd,solvent=water)'
        require(v in ('em=gd3','em=gd3bj','em=gd2','scrf=(smd,solvent=water)','5d','6d','7f','10f')
                or re.fullmatch(r'int=(?:grid=)?(?:fine|ultrafine|superfine)(?:grid)?',v),
                'Unsupported route keyword. Review before generating or mixing states: '+v)
        keep.append(v)
    require(keep.count('scrf=(smd,solvent=water)')==int(phase=='water'),'Only gas or explicit SMD water supported')
    require(all(sum(k.startswith(prefix) for k in keep)<=1 for prefix in ('em=','int=')),
            'Ambiguous dispersion or integration grid settings')
    return dict(method=m,basis=basis,settings=sorted(keep),phase=phase)


def wfn(path,gjf):
    """Legacy occupied-orbital WFN needs a matched Cartesian Gaussian input."""
    raw=path.read_text(encoding='ascii',errors='replace')
    lines=raw.splitlines()
    header=re.fullmatch(r'GAUSSIAN\s+(\d+) MOL ORBITALS\s+(\d+) PRIMITIVES\s+(\d+) NUCLEI\s*',lines[1])
    require(header,'Expected a Gaussian WFN')
    nmo,nprim,n=map(int,header.groups())
    z=[]
    xyz=[]
    for i,line in enumerate(lines[2:2+n],1):
        symbol,number,center,point,charge=re.fullmatch(
            r'\s*(\w+)\s+(\d+)\s+\(CENTRE\s+(\d+)\)\s+(.+?)\s+CHARGE\s*=\s*(\S+)\s*',line).groups()
        k=PT.GetAtomicNumber(symbol.capitalize())
        require(int(number)==int(center)==i and k==float(charge),'WFN center mismatch')
        xyz.append([float(x)*BOHR for x in point.split()])
        z.append(k)
    def vector(label,dtype):
        seq=[dtype(v.replace('D','E')) for l in lines if l.startswith(label) for v in l[len(label):].split()]
        require(len(seq)==nprim and np.isfinite(seq).all(),'Incomplete WFN '+label)
        return seq
    prim=[[] for _ in z]
    for i,t,e in zip(vector('CENTRE ASSIGNMENTS',int),vector('TYPE ASSIGNMENTS',int),vector('EXPONENTS',float)):
        require(0<i<=n and t>0 and e>0,'Bad WFN primitive')
        prim[i-1].append((t,e))
    require(all(prim) and 'END DATA' in raw,'Missing WFN basis or terminator')
    blocks=re.split(r'(?m)^MO\s+',raw.split('END DATA')[0])[1:]
    require(len(blocks)==nmo,'Missing WFN orbital')
    occ=[]
    ids=[]
    for block in blocks:
        title,values=block.split('\n',1)
        ids.append(int(title.split()[0]))
        occ.append(float(re.search(r'OCC NO\s*=\s*(\S+)',title)[1]))
        v=np.fromstring(values.replace('D','E'),sep=' ')
        require(len(v)==nprim and np.isfinite(v).all(),'Incomplete WFN orbital')
    energy_record=re.search(r'(?:TOTAL|HF)\s+ENERGY\s*=\s*(\S+)',raw)
    require(energy_record,'Missing WFN total energy')
    energy=float(energy_record[1].replace('D','E'))
    sections=re.split(r'\n\s*\n',gjf.read_text(encoding='utf-8-sig').strip())
    route=sections[0][sections[0].index('#'):].replace('\n',' ')
    method,basis=re.search(r'(\S+)/(\S+)',route).groups()
    geom=sections[2].splitlines()
    q,mult=map(int,geom[0].split())
    na=nmo if mult==1 else (nmo+1)//2
    nb=nmo if mult==1 else nmo-na
    require(ids[:na]==list(range(1,na+1)) and (mult==1 or
            (ids[na]>na and ids[na:]==list(range(ids[na],ids[na]+nb)))),
            'Unexpected WFN occupied orbital indices')
    require(len(geom)==n+1 and sum(z)-sum(occ)==q and mult in (1,2)
            and set(occ)=={2. if mult==1 else 1.},'WFN/GJF charge, occupations or multiplicity mismatch')
    coords=[l.split() for l in geom[1:]]
    require([PT.GetAtomicNumber(r[0].capitalize()) for r in coords]==z and
            np.allclose(xyz,np.array([r[1:] for r in coords],float),rtol=0,atol=TOL),
            'WFN/GJF coordinate or row mismatch')
    return dict(z=z,xyz=np.array(xyz),charge=q,multiplicity=mult,energy=energy,route=route,
                method=method,basis=basis,basis_ids=[sha256(repr(r).encode()).hexdigest() for r in prim],
                alpha=na,beta=nb,s2=None,termination='WFN with input metadata only')


def state(paths,phase,key,net=None):
    paths=[p.resolve(strict=True) for p in paths]
    def pick(ext):
        matched=[f for f in paths if f.suffix.lower() in ext]
        require(len(matched)<=1,'Duplicated files for '+key)
        return matched[0] if matched else None
    file=pick(('.fch','.fchk','.wfn'))
    log=pick(('.log','.out'))
    gjf=pick(('.gjf','.com'))
    require(file and len(paths)==sum(bool(f) for f in (file,log,gjf)),
            key+' needs one FCH/FCHK or WFN. Logs alone do not contain the electron density.')
    legacy=file.suffix.lower()=='.wfn'
    require(legacy==bool(gjf),'Use WFN with its original GJF or FCH/FCHK with optional LOG')
    rec=wfn(file,gjf) if legacy else read_fchk(file,fd=True)
    if legacy:
        require(not (rec['method'].lower().startswith('r') and key!='N') and
                not (rec['method'].lower().startswith('u') and key=='N'),'Inconsistent WFN reference type')
    rec.update(wave=file.name,files=[dict(name=p.name,sha256=sha(p)) for p in paths],
               format='wfn' if legacy else 'fchk',electrons=sum(rec['z'])-rec['charge'])
    require(np.isfinite(rec['energy']) and np.isfinite(rec['xyz']).all(),'Invalid density source')
    mult=1 if key=='N' else 2
    require(rec['multiplicity']==mult and (net is None or rec['charge']==net-STATES[key])
            and rec['electrons']%2==mult-1,'Wrong charge or multiplicity for '+key)
    if log:
        obj=read_log(log)
        require(obj['z']==rec['z'] and obj['charge']==rec['charge'] and obj['multiplicity']==mult and
                obj['basis'] and abs(obj['energy']-rec['energy'])<1.e-4,'LOG state, atom order or energy mismatch')
        check=frame(rec['z'],rec['xyz'],obj['z'],obj['xyz'])
        require(check['native_rows']==list(range(1,len(rec['z'])+1)),'LOG atom IDs disagree with wavefunction')
        rec['route']=rec['route'] or obj['route']
        rec['termination']=obj['termination']
        require(level(obj['method'],obj['basis'],obj['route'],phase)==
                level(rec['method'],rec['basis'],rec['route'],phase),'LOG method mismatch')
        s=re.findall(r'S\*\*2 before annihilation\s+([\d.]+)',log.read_text(errors='replace'))
        if s:
            require(rec['s2'] is None or abs(rec['s2']-float(s[-1]))<.002,'Inconsistent S**2')
            rec['s2']=float(s[-1])
    rec['level']=level(rec['method'],rec['basis'],rec['route'],phase)
    if mult==2 and rec['s2'] is not None:
        require(abs(rec['s2']-.75)<=.10,'Review doublet spin contamination before differencing')
    rec['xyz']=rec['xyz'].tolist()
    return file,rec
