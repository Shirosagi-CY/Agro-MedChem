"""Vina ligand PDBQT. Serialized atom IDs are one-based."""
import re
import numpy as np
from chemistry import Review


def require(ok, message):
    if not ok:
        raise Review(message)


def parse(text):
    """Retain the tree and each serial's rigid body. File line numbers are irrelevant."""
    atoms, index, tags, tree, stack = {}, {}, [], [], []
    links, tor = [], None
    state = 'before'
    for line in text.splitlines():
        fields = line.split()
        if not fields:
            continue
        op = fields[0]
        if line.startswith('REMARK INDEX MAP'):
            nums = list(map(int, fields[3:]))
            require(nums and len(nums)%2 == 0, 'Malformed INDEX MAP')
            for i, j in zip(nums[::2], nums[1::2]):
                require(i>0 and j>0 and i not in index, 'Bad or duplicate INDEX MAP key')
                index[i] = j
        elif line.startswith('REMARK AGRO '):
            tags.append(line.strip())
        elif line.startswith(('REMARK SMILES ', 'REMARK H PARENT')):
            tree.append(' '.join(fields))
        elif op in ('REMARK','USER','TER','END','WARNING'):
            continue
        elif op in ('ROOT','ENDROOT'):
            require((op=='ROOT' and state=='before') or
                    (op=='ENDROOT' and state=='root' and atoms), 'Invalid ROOT block')
            state = 'root' if op=='ROOT' else 'branches'
            tree.append(op)
        elif op in ('BRANCH','ENDBRANCH'):
            require(state=='branches' and len(fields)==3, 'Invalid BRANCH placement')
            a,b=map(int,fields[1:])
            if op=='BRANCH':
                require(a in atoms and atoms[a]['body']==(stack[-1][1] if stack else 0)
                        and b>0 and b not in atoms, 'Bad torsion endpoints')
                stack.append((a,b))
                links.append((a,b))
            else:
                require(stack and stack.pop()==(a,b) and b in atoms and atoms[b]['body']==b,
                        'Unbalanced torsion tree')
            tree.append(f'{op} {a} {b}')
        elif op=='TORSDOF':
            require(state=='branches' and not stack and len(fields)==2,'Bad TORSDOF')
            state='done'
            tor=int(fields[1])
        elif op in ('ATOM','HETATM'):
            require((state=='root' or stack) and len(line)>=78, 'Atom outside tree or truncated')
            sid=int(line[6:11])
            require(sid>0 and sid not in atoms, 'Bad or duplicate PDBQT serial')
            xyz=[float(line[k:k+8]) for k in (30,38,46)]
            charge=float(line[70:76])
            require(np.isfinite(xyz+[charge]).all(), 'Non-finite PDBQT values')
            atoms[sid]=dict(name=line[12:16].strip(),type=line[77:].strip(),
                            body=stack[-1][1] if stack else 0, xyz=xyz,q=charge)
        else:
            raise Review('Unsupported record in ligand: '+op)
    require(state=='done' and tor is not None and tor>=0 and atoms,'Incomplete ligand')
    require(len(set(index.values()))==len(index),'Duplicate INDEX MAP serial')
    return dict(atoms=atoms,index=index,tags=tags,tree=tree,links=links,torsdof=tor)


def models(text,engine):
    lines=text.splitlines()
    require(engine=='vina','Only Vina multi-model PDBQT is supported')
    require(lines,'Empty docking output')
    blocks={}
    current=None
    buffer=[]
    for line in lines:
        first=(line.split() or [''])[0]
        if first=='MODEL':
            key=int(line.split()[1])
            require(key>0 and current is None and key not in blocks,'Duplicate or nested MODEL')
            current=key
            buffer=[]
        elif first=='ENDMDL':
            require(current is not None,'Unmatched ENDMDL')
            block='\n'.join(buffer)
            run=None
            blocks[current]=(run,block)
            current=None
        elif current is not None:
            buffer.append(line)
        elif first and first not in ('REMARK','END'):
            raise Review('Data outside MODEL')
    require(blocks and current is None,'Missing or incomplete MODEL')
    return blocks


def verify_pose(base, pose):
    for key in ('tags','tree','torsdof','index'):
        require(base[key]==pose[key], 'Task tag, mapping or torsion mismatch: '+key)
    require(set(base['atoms'])==set(pose['atoms']), 'Missing or extra serial')
    for s,a in base['atoms'].items():
        b=pose['atoms'][s]
        require(all(a[k]==b[k] for k in ('name','type','body','q')),
                f'Changed identity, atom type, body or charge at serial {s}')


def frames(mol, pdb):
    """All atoms in a rigid unit, plus the opposite endpoint of each incident axis,
    move by a single proper rotation. The latter anchors resolve even a CH2 linker.
    """
    inverse={v:k for k,v in pdb['index'].items()}
    require(set(inverse)==set(pdb['atoms']), 'INDEX MAP does not cover the ligand')
    cuts=set()
    groups={}
    for sid,atom in pdb['atoms'].items():
        groups.setdefault(atom['body'],set()).add(inverse[sid])
    for a,b in pdb['links']:
        u,v=inverse[a],inverse[b]
        bond=mol.GetBondBetweenAtoms(u-1,v-1)
        require(bond and not bond.IsInRing() and bond.GetBondTypeAsDouble()==1,
                'Torsion does not match a non-ring single bond')
        cuts.add(tuple(sorted((u,v))))
        groups[pdb['atoms'][a]['body']].add(v)
        groups[b].add(u)
    for bond in mol.GetBonds():
        i,j=bond.GetBeginAtomIdx()+1,bond.GetEndAtomIdx()+1
        if i in pdb['index'] and j in pdb['index']:
            different=(pdb['atoms'][pdb['index'][i]]['body']!=pdb['atoms'][pdb['index'][j]]['body'])
            require(different==(tuple(sorted((i,j))) in cuts),'Rigid body conflicts with template')
    return {body:sorted(ids) for body,ids in groups.items()}
