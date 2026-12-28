"""P2.9.2 Amber conversion and physical-parameter checks. No coordinates or energies are evaluated."""
from collections import Counter, defaultdict
from pathlib import Path
import math
import os
import sys
import tempfile
import warnings

from gmx292 import key, sorted_pair, close, require, P
from mw import sha

MODELS = {'PB':'mbondi_pb2', 'GB':'mbondi2'}
SCREEN = {1:.85, 6:.72, 7:.79, 8:.85, 9:.88, 16:.96, 17:.8}
RADII = {6:1.7, 7:1.55, 8:1.5, 9:1.5, 16:1.8, 17:1.7}


def dependency(folder=None):
    if folder is None:
        folder = os.environ.get('AGRO_PARMED_DIR')
    if folder is None and os.name == 'nt' and 'LOCALAPPDATA' in os.environ:
        local = Path(os.environ['LOCALAPPDATA'])/'agro-medchem'/'parmed-4.3.1-p292'
        if (local/'parmed'/'__init__.py').is_file():
            folder = local
    if folder:
        require((Path(folder)/'parmed'/'__init__.py').is_file(), 'Pass the parent of the parmed package')
        sys.path.insert(0, str(Path(folder).resolve()))
    import parmed as pm
    require(pm.__version__ == '4.3.1', 'P2.9.2 validated with ParmEd 4.3.1 only')
    if folder:
        require(Path(pm.__file__).resolve().parent.parent == Path(folder).resolve(), 'Conflicting ParmEd import')
    return pm


def identity(pm):
    base = Path(pm.__file__).parent
    return dict(version=pm.__version__, modules={k:sha(base/k) for k in
                ('tools/changeradii.py','gromacs/gromacstop.py','amber/_amberparm.py','amber/amberformat.py')})


def bounds(ref):
    return {'LIG': (0,9)} if ref.small else {'COM':(0,7590), 'REC':(0,P), 'LIG':(P,7590)}


def component(amber, label):
    if label == 'COM':
        return amber
    pick = slice(None,P) if label == 'REC' else slice(P,None)
    part = amber[pick]
    # ParmEd 4.3.1 slicing can keep all 45 COM types' A/B coefficients while
    # writing NTYPES=28 for REC. Project the occupied type submatrix exactly.
    old = amber.parm_data['ATOM_TYPE_INDEX'][pick]
    unique = sorted(set(old))
    new = {k:i for i,k in enumerate(unique,1)}
    for a,idx in zip(part.atoms,old):
        a.nb_idx = new[idx]
    pd, src = part.parm_data, amber.parm_data
    require('LENNARD_JONES_CCOEF' not in src, 'Unsupported LJ 12-6-4')
    ids = [src['NONBONDED_PARM_INDEX'][(i-1)*amber.ptr('NTYPES')+j-1]-1
           for u,i in enumerate(unique) for j in unique[:u+1]]
    require(min(ids)>=0,'Unsupported nonstandard LJ pair')
    for k in ('LENNARD_JONES_ACOEF','LENNARD_JONES_BCOEF'):
        pd[k] = [src[k][i] for i in ids]
    pd['NONBONDED_PARM_INDEX'] = [max(i,j)*(max(i,j)+1)//2+min(i,j)+1
                                  for i in range(len(unique)) for j in range(len(unique))]
    from parmed.constants import PrmtopPointers
    pd['POINTERS'][PrmtopPointers.NTYPES] = len(unique)
    part.pointers['NTYPES'] = len(unique)
    pd['RADIUS_SET'] = list(src['RADIUS_SET'])
    part.LJ_types = {a.type:a.nb_idx for a in part.atoms}
    part.LJ_radius = [amber.LJ_radius[i-1] for i in unique]
    part.LJ_depth = [amber.LJ_depth[i-1] for i in unique]
    return part


def prepare(pm, ref):
    with tempfile.TemporaryDirectory(prefix='p292_') as temp:
        path = Path(temp)/'solute.top'
        path.write_text(ref.top,encoding='ascii')
        with warnings.catch_warnings():
            warnings.simplefilter('error', pm.exceptions.ParameterWarning)
            source = pm.gromacs.GromacsTopologyFile(str(path))
            require(len(source.atoms)==len(ref.atoms) and not source.unknown_functional, 'Unsupported force field')
            # Save complete unconstrained bond parameters, including those compiled as CONSTR.
            ref.bonds = {sorted_pair(t.atom1.idx,t.atom2.idx):(t.type.req/10, t.type.k*2*4.184*100)
                         for t in source.bonds}
            require(set(ref.bonds)==ref.edges and len(ref.bonds)==len(source.bonds), 'Source bond mismatch')
            amber = pm.amber.AmberParm.from_structure(source)
    amber.box = None
    # Match gmx_MMPBSA's periodicity convention for empty 1-4 carriers only.
    fixes = 0
    for t in amber.dihedral_types:
        if t.per==0:
            require(t.phi_k==0, 'Cannot normalize a nonzero term with zero periodicity')
            t.per = 1
            fixes += 1
    ref.normalized_types = fixes
    ref.zero_terms = Counter((key(tuple(a.idx for a in (d.atom1,d.atom2,d.atom3,d.atom4))),
                              d.type.per, round(d.type.phase,5), bool(d.ignore_end))
                             for d in amber.dihedrals if d.type.phi_k==0)
    return amber


def write(amber, ref, dest, model):
    from parmed.tools.changeradii import ChRad
    dest.mkdir()
    ChRad(amber,MODELS[model])
    for label in bounds(ref):
        obj = amber if ref.small else component(amber,label)
        obj.parm_data['TITLE'] = ['P292',' PRE','VIEW',' ONL','Y NO',' SOL','VER ']
        obj.write_parm(str(dest/(label+'.prmtop')))


def radius(ref, i, model):
    z = ref.atoms[i]['z']
    if z==1:
        parent = ref.atoms[ref.parents[i]]['z']
        if model=='PB':
            return 1.3 if parent in (6,7) else (.8 if parent in (8,16) else 1.2)
        return 1.3 if parent==7 else 1.2
    return 1.76 if model=='PB' and z==17 else RADII[z]


def atom_audit(q, ref, lo, hi, model):
    require(len(q.atoms)==hi-lo and len(q.residues)==ref.atoms[hi-1]['residue_index']-
            ref.atoms[lo]['residue_index']+1, 'Wrong Amber component size')
    records, max_err = [], 0.
    for j, a in enumerate(q.atoms):
        i = j + lo
        v = ref.atoms[i]
        require(a.idx==j and (a.name, a.type, a.atomic_number, a.residue.name, a.residue.idx)==
                (v['name'], v['alias'], v['z'], v['residue'], v['residue_index']-ref.atoms[lo]['residue_index']),
                'Amber identity/type mismatch at system row %d' % (i+1))
        if a.atomic_number==1:
            require([b.idx+lo for b in a.bond_partners]==[ref.parents[i]], 'Amber hydrogen parent mismatch')
        close(a.mass,v['mass'],'mass')
        close(a.charge,v['charge'],'Amber charge at row '+str(i+1),0.,1e-6)
        max_err=max(max_err,abs(a.charge-v['charge']))
        close(a.solvent_radius,radius(ref,i,model),model+' radius at row '+str(i+1))
        close(a.screen,SCREEN[v['z']],'SCREEN')
        records.append((a.idx+1,a.residue.idx+1,a.charge,a.solvent_radius,a.screen))
    net = math.fsum(x.charge for x in q.atoms)
    close(net,math.fsum(v['charge'] for v in ref.atoms[lo:hi]), 'net charge vs TOP',0,2e-6)
    close(net,0. if ref.small or lo else 9.,'component net charge',0,2e-5)
    return records, net, max_err


def excluded(q, lo):
    pd = q.parm_data
    allids = pd['EXCLUDED_ATOMS_LIST']
    start, out = 0, set()
    for j, size in enumerate(pd['NUMBER_EXCLUDED_ATOMS']):
        ids = allids[start:start+size]
        require(len(ids)==size and size>0 and (ids==[0] or all(j+1<i<=len(q.atoms) for i in ids))
                and len(set(ids))==size, 'Malformed PRMTOP exclusion list')
        out.update((lo+j,lo+i-1) for i in ids if i)
        start += size
    require(start==len(allids) and len(pd['NUMBER_EXCLUDED_ATOMS'])==len(q.atoms), 'Exclusion count differs')
    return out


def lj(q, a, b):
    # Return GROMACS c6 and c12 in kJ/mol * nm^6 or nm^12, including any cross-type overrides.
    n = q.ptr('NTYPES')
    require(1<=a<=n and 1<=b<=n, 'Invalid LJ atom type')
    ix = q.parm_data['NONBONDED_PARM_INDEX'][(a-1)*n+b-1]-1
    require(0<=ix<len(q.parm_data['LENNARD_JONES_ACOEF']), 'Unsupported LJ index')
    return (q.parm_data['LENNARD_JONES_BCOEF'][ix]*4.184e-6,
            q.parm_data['LENNARD_JONES_ACOEF'][ix]*4.184e-12)


def lj_compare(actual, expected, label):
    for v,w in zip(actual,expected):
        close(v,w,label,5e-6,1e-20)


def audit(q, ref, label, model):
    lo,hi = bounds(ref)[label]
    records, net, max_err = atom_audit(q,ref,lo,hi,model)
    ex = excluded(q,lo)
    require(ex=={p for p in ref.exclusions if lo<=p[0]<hi and lo<=p[1]<hi}, 'GROMACS/Amber exclusion mismatch')
    ids = q.parm_data['ATOM_TYPE_INDEX']
    types = set((ref.atoms[i+lo]['lj'],value) for i,value in enumerate(ids))
    for a,b in types:
        for c,d in types:
            lj_compare(lj(q,b,d),ref.lj[a,c],'LJ matrix mismatch')
    terms, pairs, zeros = defaultdict(list), {}, Counter()
    for b in q.bonds:
        val = (b.type.req/10,b.type.k*2*4.184*100)
        pair = sorted_pair(lo+b.atom1.idx,lo+b.atom2.idx)
        terms['BOND',pair].append(val)
        for x,y in zip(val,ref.bonds[pair]):
            close(x,y,'Unconstrained TOP bond '+str(pair))
    for a in q.angles:
        idx = key((lo+a.atom1.idx,lo+a.atom2.idx,lo+a.atom3.idx))
        terms['ANGLE',idx].append((a.type.theteq,a.type.k*2*4.184))
    for d in q.dihedrals:
        idx = tuple(lo+u.idx for u in (d.atom1,d.atom2,d.atom3,d.atom4))
        t = d.type
        require(t.per>=1 and int(t.per)==t.per, 'Invalid periodicity')
        # Amber marks impropers / suppressed end interactions with negative
        # coordinate offsets. A zero offset has no sign. ParmEd reverses the
        # entire torsion (6,1,3,2 in LIG) to encode C1; never sort outer atoms.
        if d.improper and ('PIDIHS',idx) not in ref.terms:
            require(('PIDIHS',idx[::-1]) in ref.terms and lo in idx[:2],
                    'Unexpected improper order '+str(idx))
            idx = idx[::-1]
        if t.phi_k==0:
            require(not d.improper, 'Unexpected zero improper')
            zeros[(key(idx), t.per, round(t.phase,5), bool(d.ignore_end))] += 1
        else:
            terms['PIDIHS' if d.improper else 'PDIHS',key(idx,d.improper)].append((t.per,t.phase,t.phi_k*4.184))
        if d.ignore_end:
            continue
        edge = sorted_pair(idx[0],idx[-1])
        require(not d.improper and edge in ref.pairs and edge not in pairs, 'Duplicate or extra 1-4 '+str(edge))
        close(t.scee,1.2,'SCEE')
        both = ref.pairs[edge]
        unscaled = lj(q,ids[edge[0]-lo],ids[edge[1]-lo])
        zero = unscaled==(0.,0.) and both==(0.,0.)
        require(abs(t.scnb-2.)<1e-7 or (zero and t.scnb==1e10), 'SCNB outside allowed zero-LJ exception')
        lj_compare(tuple(v/t.scnb for v in unscaled),both,'LJ14 '+str(edge))
        pairs[edge]=(t.scee,t.scnb,int(zero),int(t.phi_k==0))
    require(set(pairs)=={e for e in ref.pairs if lo<=e[0]<hi and lo<=e[1]<hi}, 'Missing active 1-4')
    require(zeros==Counter({k:v for k,v in ref.zero_terms.items() if lo<=k[0][0]<hi}),
            'Zero-barrier 1-4 terms changed')
    expected = {k:v for k,v in ref.terms.items() if lo<=k[1][0]<hi}
    require(terms.keys()==expected.keys(), 'Missing or extra bonded terms '+str(list(terms.keys()^expected.keys())[:2]))
    counts = Counter()
    for k, values in terms.items():
        require(len(values)==len(expected[k]), 'Bonded multiplicity '+str(k))
        for row, target in zip(sorted(values),sorted(expected[k])):
            for x,y in zip(row,target):
                if y is not None:
                    close(x,y,'Bonded term '+str(k), r=8e-6, a=1e-7)
            counts[k[0]]+=1
    return dict(model=model, component=label, atoms=len(q.atoms), residues=len(q.residues),
                net_e=net, max_charge_error_e=max_err, bonds=counts['BOND'], angles=counts['ANGLE'],
                proper_nonzero=counts['PDIHS'], improper=counts['PIDIHS'], pairs14=len(pairs),
                zero_lj_scnb_sentinel=sum(v[1]==1e10 for v in pairs.values()),
                zero_barrier_terms=sum(zeros.values()), active_zero_barrier=sum(v[3] for v in pairs.values()),
                excluded_pairs=len(ex), lj_matrix_checks=len(types)**2), records, pairs, terms
