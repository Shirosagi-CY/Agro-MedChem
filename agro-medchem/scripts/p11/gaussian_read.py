"""Read Gaussian log and fch/fchk. Do not infer atom identities from atomic numbers alone."""
import re
import numpy as np
from chemistry import Review
from stereo_map import from_coordinates, match, proper_rotation, permutation

BOHR = 0.529177210903


def terminated(text):
    return bool(re.search(r'Normal termination of Gaussian[^\n]*\s*\Z',text)) and 'Error termination' not in text


def norm_level(value):
    return re.sub(r'[^a-z0-9+*(),-]', '', value.lower())


def read_fchk(path, frontier=False, fd=False):
    text = path.read_text(encoding="ascii", errors="replace")
    def scalar(key, cast):
        m = re.search(r"^"+re.escape(key)+r" +[IR] +(\S+)",text,re.M)
        if m is None:
            raise Review("Missing FCHK field "+key)
        return cast(m[1])
    def array(key, dtype=float, required=True):
        m = re.search(r"^"+re.escape(key)+r" +[IR] +N= +(\d+)[ \t]*\n",text,re.M)
        if m is None:
            if not required:
                return []
            raise Review("Missing FCHK array "+key)
        n = int(m[1])
        data = []
        for line in text[m.end():m.end()+n*24+160].splitlines():
            data.extend(line.replace('D','E').split())
            if len(data)>=n:
                break
        if len(data)!=n:
            raise Review("Incomplete "+key)
        return list(map(dtype,data))
    n = scalar("Number of atoms",int)
    z = array("Atomic numbers",int)
    if n!=len(z) or n<1 or min(z)<1:
        raise Review("Bad atom count or ghost centers")
    coords = np.asarray(array("Current cartesian coordinates")).reshape(n,3)*BOHR
    m = re.search(r"^Route +C +N= +(\d+)[ \t]*\n",text,re.M)
    route = ''
    if m:
        route=''.join(text[m.end():].splitlines()[:(int(m[1])+4)//5]).strip()
    vib = array("Vib-E2",required=False)
    freq = vib[:scalar('Number of Normal Modes',int)] if vib else []
    if vib and (not np.isfinite(freq).all() or len(freq)!=scalar('Number of Normal Modes',int)):
        raise Review("Invalid vibrational modes")
    nb=scalar('Number of basis functions',int)
    ni=scalar('Number of independent functions',int)
    ns=scalar('Number of contracted shells',int)
    np_=scalar('Number of primitive shells',int)
    expected={'Shell types':ns, 'Number of primitives per shell':ns, 'Shell to atom map':ns,
              'Primitive exponents':np_, 'Contraction coefficients':np_,
              'Alpha MO coefficients':nb*ni,'Total SCF Density':nb*(nb+1)//2}
    for key, length in expected.items():
        values=array(key,int if key in ('Shell types','Number of primitives per shell',
                                        'Shell to atom map') else float)
        if length<=0 or len(values)!=length or not np.isfinite(values).all():
            raise Review("Incomplete or invalid wavefunction: "+key)
        if key=='Shell to atom map':
            if set(values)!=set(range(1,n+1)):
                raise Review("Invalid or missing basis center IDs")
            # Detect reordering of nuclei alone in a wavefunction. The shell
            # sequence and MO coefficients must always stay in their native order.
            centers=np.asarray(array("Coordinates of each shell")).reshape(ns,3)*BOHR
            if not np.allclose(centers,coords[np.asarray(values)-1],rtol=0,atol=1e-5):
                raise Review("Basis shell centers disagree with atom IDs and coordinates")
        if key=='Number of primitives per shell' and sum(values)!=np_:
            raise Review("Primitive shell count mismatch")
    if scalar('Number of electrons',int)!=sum(z)-scalar("Charge",int):
        raise Review("Electron count mismatch")
    head=text.splitlines()[1].split()
    if len(head)<3:
        raise Review("Unrecognized FCHK method and basis")
    if frontier:
        na=scalar('Number of alpha electrons',int)
        ne=scalar('Number of beta electrons',int)
        eps=np.asarray(array('Alpha Orbital Energies'))
        if (na!=ne or na+ne!=scalar('Number of electrons',int) or scalar('Multiplicity',int)!=1
                or 'Beta MO coefficients' in text or 'Beta Orbital Energies' in text
                or not head[1].upper().startswith('R') or not 0<na<ni or len(eps)!=ni
                or not np.isfinite(eps).all() or np.any(np.diff(eps)<-1e-7)):
            raise Review("Expected closed-shell restricted canonical orbitals with virtual levels")
        return na,eps
    extra={}
    if fd:
        import hashlib
        na=scalar('Number of alpha electrons',int)
        nbeta=scalar('Number of beta electrons',int)
        mult=scalar('Multiplicity',int)
        if not (0<=nbeta<=na<=ni and na+nbeta==scalar('Number of electrons',int)
                and na-nbeta==mult-1 and mult in (1,2)):
            raise Review('Inconsistent alpha/beta occupations')
        if (mult==2)!=(head[1][:1].upper()=='U') or (mult==1 and 'Beta MO coefficients' in text):
            raise Review('Expected restricted singlet or unrestricted doublet')
        checks={'Alpha Orbital Energies':ni}
        if mult==2:
            checks.update({'Beta Orbital Energies':ni,'Beta MO coefficients':nb*ni,
                           'Spin SCF Density':nb*(nb+1)//2})
        for name,length in checks.items():
            values=array(name)
            if len(values)!=length or not np.isfinite(values).all():
                raise Review('Invalid open-shell wavefunction or orbital data: '+name)
        if not np.allclose(array('Nuclear charges'),z,rtol=0,atol=1e-8):
            raise Review('Effective core potentials need separate electron accounting')
        rows=[[] for _ in z]
        exp=array('Primitive exponents')
        co=array('Contraction coefficients')
        sp=array('P(S=P) Contraction coefficients',required=-1 in array('Shell types',int)) or [0.]*np_
        if len(sp)!=np_ or not np.isfinite(sp).all():
            raise Review('Bad SP coefficients')
        offset=0
        for i,k,count in zip(array('Shell to atom map',int),array('Shell types',int),
                             array('Number of primitives per shell',int)):
            sl=slice(offset,offset+count)
            rows[i-1].append((k,exp[sl],co[sl],sp[sl]))
            offset+=count
        extra=dict(alpha=na,beta=nbeta,basis_ids=[hashlib.sha256(repr(row).encode()).hexdigest()
                                                 for row in rows],
                   s2=scalar('S**2',float) if re.search(r'(?m)^S\*\*2 +R ',text) else None)
    return dict(z=z,xyz=coords,charge=scalar('Charge',int),multiplicity=scalar('Multiplicity',int),
                route=route,wave=True,energy=scalar('Total Energy',float),frequencies=freq,
                termination="not recorded in FCHK",method=head[1],basis=head[2],**extra)


def read_log(path):
    text = path.read_text(encoding='utf-8',errors='replace')
    if not terminated(text) or len(re.findall(r'(?m)^ *Entering Gaussian System,', text))>1:
        raise Review("Incomplete/failed Gaussian log: "+path.name)
    headers=list(re.finditer(r'(?m)^\s*(?:Standard|Input|Z-Matrix) orientation:\s*$',text))
    if not headers:
        raise Review("No Gaussian orientation table in "+path.name)
    tail = text[headers[-1].end():].splitlines()
    lines=[]
    for line in tail:
        cols=line.split()
        if len(cols)==6 and cols[0].isdigit():
            if int(cols[0])!=len(lines)+1:
                raise Review("Invalid center IDs in log")
            lines.append(cols)
        elif lines:
            break
    if not lines:
        raise Review("Empty orientation table")
    z=[int(r[1]) for r in lines]
    if min(z)<1:
        raise Review("Ghost or dummy center in log")
    q=re.findall(r'Charge\s*=\s*([+-]?\d+)\s+Multiplicity\s*=\s*(\d+)',text)
    en=re.findall(r'SCF Done:\s+.*?=\s+([-+0-9.EeDd]+)',text)
    methods=re.findall(r'SCF Done:\s+E\(([^)]+)\)',text)
    basis=re.findall(r'Standard basis:\s+(\S+)',text)
    routes=re.findall(r'(?ms)^[ \t]*(#[^\n]*\n.*?)^[ \t]*-{5,}',text)
    if not q or not en or not methods:
        raise Review("Missing charge/multiplicity or SCF energy in "+path.name)
    freq=[float(x) for l in re.findall(r'Frequencies --\s*([^\n]+)',text) for x in l.split()]
    return dict(z=z,xyz=np.array([l[3:] for l in lines],dtype=float),
                charge=int(q[-1][0]),multiplicity=int(q[-1][1]),wave=False,
                route=''.join(s.strip() for s in routes[0].splitlines()) if routes else '',
                energy=float(en[-1].replace('D','E')),frequencies=freq,
                termination='normal',optimization_complete='Optimization completed' in text,
                method=methods[-1],basis=basis[-1] if basis else None)


def compare(a,b):
    a=a-a.mean(axis=0)
    b=b-b.mean(axis=0)
    delta=np.linalg.norm(a@proper_rotation(a,b)-b,axis=1)
    if float(max(delta))>.002:
        raise Review(f"Different geometries after atom mapping, max error {max(delta):.5f} A")
    return float(max(delta))


def check_phase(route, phase):
    txt=re.sub(r'\s+', '', route.lower())
    if not txt:
        raise Review("No Gaussian route in file. Supply a matching normally terminated log.")
    if phase=='water' and ('scrf' not in txt or not re.search(r'solvent\s*=\s*water\b',route,re.I)):
        raise Review("Expected explicitly specified water solvent")
    if phase=='gas' and 'scrf' in txt:
        raise Review("Gas result has a solvent keyword")
    if phase!='opt' and re.search(r'\bopt\b|\bfreq\b',route.lower()):
        raise Review("Expected a single-point file, not opt/freq")
    if phase=='opt' and 'opt' not in txt:
        raise Review("Expected geometry optimization")
    if re.search(r'\b(oniom|external|counterpoise|charge|field|fragment|embedcharge)\b', route,re.I):
        raise Review("External or fragment environments need a separate protocol")


def inspect_files(job, template, files):
    checked, sources, baseline = {}, {}, None
    for phase, paths in files.items():
        if not paths:
            continue
        phase_info=[]
        for path in paths:
            path=path.resolve(strict=True)
            if path.suffix.lower() in ('.fchk','.fch'):
                obj=read_fchk(path)
                if phase in sources:
                    raise Review("Select one wavefunction per stage")
            elif path.suffix.lower() in ('.out','.log'):
                obj=read_log(path)
                if phase=='opt' and not obj["optimization_complete"]:
                    raise Review("Optimization not completed")
            else:
                raise Review("Use Gaussian .fchk, .fch, .log or .out")
            if obj['charge']!=job['charge'] or obj['multiplicity']!=job['multiplicity']:
                raise Review("Charge/multiplicity mismatch")
            if not np.isfinite(obj['energy']):
                raise Review("Non-finite energy")
            if phase=='opt':
                freq=obj['frequencies']
                if not np.isfinite(freq).all() or any(x<0 for x in freq):
                    raise Review("Invalid or imaginary frequency, inspect the stationary point")
                if freq or re.search(r'\bfreq\b',obj['route'],re.I):
                    # Full, unconstrained vibrational analysis for a nonlinear or linear molecule.
                    n=len(obj['z'])
                    if not freq or len(freq) not in (3*n-6,3*n-5):
                        raise Review("Incomplete vibrational mode count")
            xyz = obj.pop('xyz')
            geometry=from_coordinates(obj['z'],xyz)
            mapping=match(template,geometry,external=True)
            aligned=xyz[permutation(mapping)]
            if baseline is None:
                baseline=aligned
            obj.update(file=str(path),atom_check=mapping,
                       max_delta_to_first_A=compare(baseline,aligned))
            if obj['wave']:
                sources[phase]=(path,xyz,mapping)
            phase_info.append(obj)
        if len(phase_info)>1:
            if np.ptp([r['energy'] for r in phase_info])>1e-4:
                raise Review("Log and FCHK energies disagree. Verify provenance.")
        routes=[r['route'] for r in phase_info if r['route']]
        if not routes:
            raise Review("No phase metadata, add matching Gaussian log")
        for route in routes:
            check_phase(route,phase)
        for key in ('method','basis'):
            if len({norm_level(r[key]) for r in phase_info if r[key]})>1:
                raise Review("Inconsistent "+key+" in "+phase+" files")
        checked[phase]=phase_info
    if not checked:
        raise Review("Supply at least one Gaussian result")
    if 'gas' in checked and 'water' in checked:
        for key in ('method','basis'):
            if len({norm_level(r[key]) for p in ('gas','water') for r in checked[p] if r[key]})>1:
                raise Review("Gas and water "+key+" do not agree")
    return checked,sources
