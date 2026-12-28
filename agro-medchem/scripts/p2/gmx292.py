"""P2.9.2 static source reference. Read archived GROMACS exports without running GROMACS."""
from collections import defaultdict
from types import SimpleNamespace
import gzip
import math
import re
import mapping291 as m
from mw import require
from poses import csvrows

P = m.mo.P
NAMES = m.NAMES
SMALL = ('sample-02', 'sample-01')
CENTERS = ('C1', 'C2', 'C6', 'N7', 'N8')
MOLECULES = ['Protein_chain_B', 'Protein_chain_C', 'Protein_chain_D', 'LIG']


def close(x, y, desc, r=3e-6, a=1e-10):
    if not math.isfinite(x) or not math.isfinite(y) or abs(x-y) > a+r*max(abs(x), abs(y)):
        raise ValueError('%s: %.12g vs %.12g' % (desc, x, y))


def sorted_pair(i, j):
    return (i, j) if i < j else (j, i)


def key(ids, improper=False):
    return ids if improper else min(ids, ids[::-1])


def sections(text, allow_macros=False):
    current = None
    for line in text.splitlines():
        line = line.split(';', 1)[0].strip()
        if not line:
            continue
        if line.startswith('#'):
            require(allow_macros, 'Expected fully preprocessed GROMACS topology')
            continue
        if line.startswith('['):
            current = line.strip('[] ').lower()
            yield current, None
        else:
            require(current, 'Missing GROMACS section')
            yield current, line.split()


def ligand_sections(text):
    result = defaultdict(list)
    for name, parts in sections(text, True):
        if parts and name in ('atoms','bonds','angles','dihedrals','pairs','atomtypes'):
            result[name].append(parts)
    return result


def normalize(d, draft=None):
    """Build one isolated solute view, preserving the order of all parameter records."""
    small = draft is None
    expected = MOLECULES[-1:] if small else MOLECULES
    with gzip.open(d/'expanded.txt.gz', 'rt', encoding='utf-8-sig') as fp:
        text = fp.read()
    entries = list(sections(text))
    aliases, original, seen, output, mols = {}, set(), [], [], []
    atoms, types, pairs = [], {}, set()
    active, current, offset = True, None, 0
    for sec, v in entries:
        if v is None:
            if sec == 'moleculetype':
                continue
            if sec in ('system','molecules'):
                active = False
            if sec == 'position_restraints':
                require(small, 'Unexpected production restraint')
                continue
            if active:
                require(sec in ('defaults','atomtypes','bondtypes','constrainttypes','angletypes',
                        'dihedraltypes','atoms','bonds','pairs','angles','dihedrals'),
                        'Unsupported interaction '+sec)
                output.append('[ '+sec+' ]')
            continue
        if sec == 'moleculetype':
            current = v[0]
            active = current in expected
            if active:
                require(v[1:] == ['3'], 'Unexpected nrexcl')
                offset = len(atoms)
                seen.append(current)
                output.append('[ moleculetype ]')
        if sec == 'molecules':
            mols.append(v)
        if not active or sec == 'position_restraints':
            continue
        if sec == 'defaults':
            require(v[:3] == ['1','2','yes'] and float(v[3]) == .5
                    and abs(float(v[4])-1/1.2) < 1e-10, 'Unexpected combination or 1-4 defaults')
        if sec == 'atomtypes':
            name = v[0]
            require(name not in original and len(v) == 7, 'Duplicate or unsupported atom type '+name)
            original.add(name)
            if name.startswith('PYD_'):
                short = 'Q'+name[4:]
                require(len(short) <= 4 and short.upper() not in {x.upper() for x in
                        original.union(aliases.values())}, 'Amber short-name collision')
                aliases[name] = short
            v[0] = aliases.get(name, name)
            require(v[0] not in types, 'Invalid Amber type')
            types[v[0]] = v[1:]
        if sec == 'atoms':
            require(len(v) == 8 and int(v[0]) == len(atoms)-offset+1 and v[1] in original
                    and len(aliases.get(v[1],v[1])) <= 4, 'Bad ITP row')
            atoms.append(dict(itp_row=int(v[0]), gromacs_type=v[1], resnum=int(v[2]), residue=v[3],
                              name=v[4], charge=float(v[6]), mass=float(v[7]), alias=aliases.get(v[1],v[1])))
            v[1] = atoms[-1]['alias']
        if sec == 'pairs':
            edge = sorted_pair(int(v[0])+offset-1,int(v[1])+offset-1)
            require(v[2:] == ['1'] and edge not in pairs, 'Duplicate or exceptional GROMACS pair')
            pairs.add(edge)
        output.append(' '.join(v))
    require(seen == expected and mols == [[n,'1'] for n in expected]+
            ([] if small else [['SOL','35615'],['NA','108'],['CL','117']]), 'Unexpected molecule order')
    require(len(atoms) == (9 if small else 7590) and len(aliases) == (0 if small else 17),
            'Invalid atom or type count')
    if not small:
        # Both are charged-pending drafts. Compare every parameterized ligand term including order.
        src = ligand_sections((draft/'ligand.itp').read_text('utf8'))
        lig = ligand_sections(text.split('LIG 3\n')[-1].split('[ moleculetype ]')[0])
        for row in src['atoms']:
            row[1] = 'PYD_'+row[1]
            require(row[6]=='AGRO_PENDING', 'Real Pyd charges are not allowed')
            row[6] = '0.00000000000'
        for u, v in zip(src['atoms'], lig['atoms']):
            require(float(v[6]) == 0, 'Nonzero Pyd placeholder')
            u[6] = v[6]
        require(src == lig, 'GAFF 2.2.30 ligand ITP mismatch')
        orig_types = ligand_sections((draft/'ligand_types.itp').read_text('utf8'))['atomtypes']
        require(len(orig_types) == len(aliases) and all(types[aliases['PYD_'+u[0]]] == u[1:]
                for u in orig_types), 'GAFF 2.2.30 nonbonded table mismatch')
    output += ['[ system ]', 'P2.9.2 SYNTHETIC OR TEMPLATE ONLY - NO PRODUCTION',
               '[ molecules ]']+[n+' 1' for n in expected]
    return '\n'.join(output)+'\n', atoms, aliases, pairs


def parameters(text):
    ff = {}
    for i, kind, tail in re.findall(r'functype\[(\d+)\]=(\w+),([^\n]*)', text):
        values = {k:float(v) for k,v in re.findall(r'(\w+)=\s*([-+.0-9eE]+)',tail)}
        ff[int(i)] = (kind, values)
    return ff


def reference(d, draft=None):
    """Read physical interactions from the archived zero-step TPR dump, independently of ParmEd."""
    top, atoms, aliases, pairs = normalize(d, draft)
    small = draft is None
    with gzip.open(d/'dump.txt.gz', 'rt', encoding='ascii',errors='replace') as fp:
        chunks = re.split(r'\n\s*moltype \(\d+\):\s*\n',fp.read(),maxsplit=2 if small else 5)
    head = chunks[0]
    atnr = int(re.search(r'\batnr=(\d+)', head)[1])
    close(float(re.search(r'fudgeQQ\s*=\s*(\S+)',head)[1]),1/1.2,'fudgeQQ')
    ff = parameters(head)
    ref = SimpleNamespace(top=top,atoms=atoms,aliases=aliases,small=small,terms=defaultdict(list),
                          exclusions=set(),pairs={},lj={},edges=set(),parents={},restraints=0)
    for i in range(atnr**2):
        typ,t = ff[i]
        require(typ=='LJ_SR','LJ matrix missing')
        ref.lj[divmod(i,atnr)] = t['c6'], t['c12']
    pos, resbase = 0, 0
    for block, mol in zip(chunks[1:],MOLECULES[-1:] if small else MOLECULES):
        require(block.strip().startswith('name="'+mol+'"'),'Bad TPR molecule order')
        rows = re.findall(r'atom\[\s*(\d+)\]=\{type=([^}]+)\}',block)
        names = re.findall(r'atom\[(\d+)\]=\{name="([^"]+)"',block)
        residues = re.findall(r'residue\[(\d+)\]=\{name="([^"]+)", nr=\s*(\d+), ic=\' \'',block)
        size = len(rows)
        require(len(names)==size and size>0 and residues,'TPR identity labels missing')
        for j,(idx,line) in enumerate(rows):
            a = atoms[pos+j]
            info = {k:v for k,v in re.findall(r'(\w+)=\s*([^, ]+)','type='+line)}
            rid = int(info['resind'])
            require(int(idx)==j and names[j]==(str(j),a['name']) and info['type']==info['typeB']
                    and residues[rid]==(str(rid),a['residue'],str(a['resnum'])), 'TPR atom identity differs')
            for postfix in ('','B'):
                close(a['charge'],float(info['q'+postfix]),'TPR charge',0.,5e-6)
                close(a['mass'],float(info['m'+postfix]),'TPR mass',1e-5)
            a.update(z=int(info['atomnumber']), lj=int(info['type']), residue_index=resbase+rid+1,
                     dump_charge=float(info['q']), chain='L' if mol=='LIG' else mol[-1])
        excls = re.findall(r'excls\[(\d+)\]\[[^\]]+\]=\{([^}]*)\}',block)
        require(len(excls)==size,'Incomplete TPR exclusions')
        for k,(ix,content) in enumerate(excls):
            ids = list(map(int,content.split(',')))
            require(k==int(ix) and k in ids and len(set(ids))==len(ids) and min(ids)>=0 and max(ids)<size,
                    'Invalid exclusion list')
            for j in ids:
                if k!=j:
                    ref.exclusions.add(sorted_pair(pos+k,pos+j))
        for num,kind,items in re.findall(r'type=(\d+) \((\w+)\)[ \t]+([0-9 \t]+)',block):
            if kind == 'POSRES' and small:
                ref.restraints += 1
                continue
            ids = tuple(pos+int(k) for k in items.split())
            ft,t = ff[int(num)]
            require(kind==ft and min(ids)>=pos and max(ids)<pos+size,'Bad interaction index')
            require(all(t[k[:-1]+'B']==v for k,v in t.items() if k.endswith('A')),'A/B parameters differ')
            if kind=='LJ14':
                pair=key(ids)
                require(pair not in ref.pairs,'Duplicate LJ14')
                ref.pairs[pair] = (t['c6A'],t['c12A'])
            elif kind in ('PDIHS','PIDIHS'):
                ref.terms[kind,key(ids,kind=='PIDIHS')].append((t['mult'], t['phiA'], t['cpA']))
            elif kind in ('BONDS','CONSTR'):
                ref.edges.add(key(ids))
                ref.terms['BOND',key(ids)].append((t['b0A'], t['cbA']) if kind=='BONDS' else (t['dA'],None))
                for i,j in (ids,ids[::-1]):
                    if atoms[i]['z']==1:
                        require(i not in ref.parents and atoms[j]['z']!=1,'Hydrogen bond ambiguity')
                        ref.parents[i] = j
            elif kind=='ANGLES':
                ref.terms['ANGLE',key(ids)].append((t['thA'],t['ctA']))
            else:
                raise ValueError('Unsupported TPR interaction '+kind)
        pos += size
        resbase += len(residues)
    require(pos==len(atoms) and resbase==(1 if small else 480) and pairs==set(ref.pairs)
            and pairs <= ref.exclusions and len(ref.parents)==(5 if small else 3812),
            'TPR coverage or explicit 1-4 inventory mismatch')
    return ref
