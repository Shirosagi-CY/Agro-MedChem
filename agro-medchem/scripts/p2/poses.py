"""Carry the P1.5.1 all-H pose, parent IDs and reference-to-member bijection forward."""
import csv
from itertools import combinations
import re
import numpy as np
from rdkit import Chem
from mw import read,require,sha,save
from jobs import preflight
from chemistry import obabel,check_mol2_table,mol2_rows,indexed_graph,check_geometry
from stereo_map import labels,stereo,placed,coordinates,signed


def csvrows(file):
    with file.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))


def validate_xyz(mol,xyz):
    obj=stereo(placed(mol,xyz))
    require(labels(obj)==labels(mol),'CIP changed at an atomic stereocenter')
    check_geometry(obj)
    for atom in mol.GetAtoms():
        if atom.GetDegree()!=4:
            continue
        ids=[a.GetIdx() for a in atom.GetNeighbors()]
        require(signed(coordinates(mol)[ids])*signed(xyz[ids])>0,
                'Local orientation changed at center '+str(atom.GetIdx()+1))


def graph(mol):
    n=mol.GetNumAtoms()
    near={i+1:sorted(a.GetIdx()+1 for a in mol.GetAtomWithIdx(i).GetNeighbors()) for i in range(n)}
    bonds={(i,j) for i in near for j in near[i] if i<j}
    angles={(i,j,k) for j in near for i,k in combinations(near[j],2)}
    proper={min((i,j,k,l),(l,k,j,i)) for j,k in bonds for i in near[j] for l in near[k]
            if i!=k and l!=j and l!=i}
    pairs={(i+1,j+1) for i,j in zip(*np.where(np.triu(Chem.GetDistanceMatrix(mol)==3)))}
    return dict(bonds=bonds,angles=angles,propers=proper,pairs=pairs),near


def load_poses(folder):
    job,mols,rows,report=preflight(folder)
    require(job.get('origin')=='confirmed_pose','Use the P1.5.1 confirmed-pose qm directory')
    require(len(job['members'])==len(mols) and 0<len(mols)<=50,'Check molecule count')
    poses={}
    for member,mol in zip(job['members'],mols):
        name=member['name']
        require(name not in poses and name not in ('','.','..') and not re.search(r'[/\\:]',name),
                'Duplicate or unsafe member name')
        root=folder.parent/'md'/name
        raw=csvrows(root/'atoms.csv')
        mr=[a for a in rows if a['molecule']==name]
        n=mol.GetNumAtoms()
        require(len(raw)==len(mr)==n and sorted(r['reference_row'] for r in mr)==list(range(1,n+1))
                and len({r['source_row'] for r in raw})==n,'Invalid atom map')
        require(sha(root/'pose.sdf')==member['sha256'] and read(root/'pose.json')['pose_id']==member['pose_id'],
                'Wrong pose ID or geometry')
        xyz=np.array([[r[a+'_A'] for a in 'xyz'] for r in raw],float)
        require(np.allclose(xyz,coordinates(mol),atol=.000051,rtol=0),'Pose CSV and SDF coordinates disagree')
        validate_xyz(mol,xyz)
        names=[]
        for i,(r,m) in enumerate(zip(raw,mr),1):
            require(int(r['member_row'])==i and r['reference']==job['reference'] and
                    all(r[k]==str(m[k]) for k in ('molecule','element','member_row','reference_row','parent_row')),
                    'Pose and quantum map disagree at row '+str(i))
            names.append(r['element']+str(i))
            require(len(names[-1])<=5,'Name exceeds GRO width')
            m.update(source_row=int(r['source_row']),source_id=r['source_id'],reference=job['reference'],
                     pose_id=member['pose_id'],coordinate_source=r['coordinate_source'],atom=names[-1],
                     x_A=float(xyz[i-1,0]),y_A=float(xyz[i-1,1]),z_A=float(xyz[i-1,2]),
                     gas_file_row='',water_file_row='',resp2_e='',system_row='')
        geom,near=graph(mol)
        poses[name]=dict(mol=mol,xyz=xyz,rows=mr,names=names,graph=geom,near=near,
                         molecule=name,pose_id=member['pose_id'],source=root,
                         charge=job['charge'],mirror=member['mapping']['mirror'])
    return poses,report


def local_sites(ref,pose):
    """Sign of an ordered tetrahedron changes under reflection, including CH2/CF2."""
    perm={r['reference_row']:r['member_row'] for r in pose['rows']}
    results=[]
    for center,neighbors in ref['near'].items():
        if len(neighbors)!=4:
            continue
        targets=[perm[i] for i in neighbors]
        require(sorted(targets)==pose['near'][perm[center]],'Wrong local graph')
        a=signed(ref['xyz'][np.array(neighbors)-1])
        b=signed(pose['xyz'][np.array(targets)-1])
        require(min(abs(a),abs(b))>.01 and (a*b<0)==pose['mirror'],'Wrong order of H/halogen or stereocenter')
        results.append(dict(reference_center=center,member_center=perm[center],
                      reference_order=' '.join(map(str,neighbors)),member_order=' '.join(map(str,targets)),
                      reference_det_A3=a,member_det_A3=b,mirror=pose['mirror']))
    return results


def mol2(pose,exe,out):
    """Retain Open Babel Tripos types, with unambiguous SDF single/double bonds for atomtype."""
    mol,xyz,names=pose['mol'],pose['xyz'],pose['names']
    log={}
    text=obabel(str(exe),(pose['source']/'pose.sdf').read_text(encoding='utf-8-sig'),'sdf','mol2',log)
    check_mol2_table(text)
    typed=mol2_rows(text)
    require(len(typed)==len(names),'Open Babel changed atom count')
    # The exchange format must not inherit Open Babel partial charges.
    lines=['@<TRIPOS>MOLECULE','LIG',f'{len(names)} {mol.GetNumBonds()} 1 0 0',
           'SMALL','NO_CHARGES','','@<TRIPOS>ATOM']
    for j,(r,atom,pt) in enumerate(zip(typed,mol.GetAtoms(),xyz),1):
        require(r[5].split('.')[0].capitalize()==atom.GetSymbol() and
                np.allclose(np.array(r[2:5],float),pt,atol=.00011,rtol=0),'MOL2 atom changed')
        lines.append(f'{j:5d} {names[j-1]:5} '+ ' '.join(f'{v:.10f}' for v in pt)+f' {r[5]} 1 LIG 0.00000000')
    kek=Chem.Mol(mol)
    Chem.Kekulize(kek,clearAromaticFlags=True)
    orders={tuple(sorted([b.GetBeginAtomIdx()+1,b.GetEndAtomIdx()+1])):int(b.GetBondTypeAsDouble())
            for b in kek.GetBonds()}
    section=text.split('@<TRIPOS>BOND')[1].split('@<TRIPOS>')[0]
    lines.append('@<TRIPOS>BOND')
    seen=set()
    for row in section.splitlines():
        if not row.strip():
            continue
        _,a,b,t=row.split()[:4]
        key=tuple(sorted((int(a),int(b))))
        require(key not in seen and key in orders,'Duplicate or different Open Babel bond')
        seen.add(key)
        bond=mol.GetBondBetweenAtoms(key[0]-1,key[1]-1)
        require((t=='ar' and bond.GetIsAromatic()) or (t=='am' and orders[key]==1) or
                t==str(orders[key]) or (bond.GetIsAromatic() and t in ('1','2')),'Changed bond order')
        label='am' if t=='am' else str(orders[key])
        lines.append(f'{len(seen):5d} {a:>4} {b:>4} {label}')
    require(seen==set(orders),'Missing bond')
    lines.extend(['@<TRIPOS>SUBSTRUCTURE','1 LIG 1 GROUP 0 **** **** 0 ROOT'])
    data='\n'.join(lines)+'\n'
    check_mol2_table(data)
    parsed=Chem.MolFromMol2Block(data,removeHs=False)
    require(parsed is not None and indexed_graph(parsed)==indexed_graph(mol) and
            np.allclose(coordinates(parsed),xyz,rtol=0,atol=1.e-9),'Round-trip MOL2 chemistry or geometry changed')
    validate_xyz(mol,coordinates(parsed))
    save(out/'lig.mol2',data)
    save(out/'conversion.json',dict(openbabel=log,pose_sha256=sha(pose['source']/'pose.sdf'),
         atoms_sha256=sha(pose['source']/'atoms.csv'),mol2_sha256=sha(out/'lig.mol2'),
         charges='WAITING_RESP2',aromatic_encoding='Kekule using the validated SDF graph',
         bond_orders=[[i,j,orders[i,j]] for i,j in sorted(orders)]))
    return orders


def crosswalk(poses,reference):
    ref=poses[reference]
    result=[]
    for name,p in poses.items():
        byref={r['reference_row']:r for r in p['rows']}
        require(len(byref)==len(ref['rows']),'Non-bijective mapping')
        for r in ref['rows']:
            i=r['member_row']
            s=byref[i]
            require(r['element']==s['element'] and
                    (not r['parent_row'] or byref[r['parent_row']]['member_row']==s['parent_row']),
                    'Atom or hydrogen parent changed in crosswalk')
            result.append(dict(reference=reference,reference_row=i,reference_atom=r['atom'],
                  molecule=name,member_row=s['member_row'],member_atom=s['atom'],parent=s['parent_row'],
                  itp_row=s.get('itp_row',''),resp2_e=''))
    return result
