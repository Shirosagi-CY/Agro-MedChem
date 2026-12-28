"""Transfer only verified pose coordinates onto the original full-H graph."""
import csv
import numpy as np
from rdkit import Chem
from chemistry import check_geometry, signature
from stereo_map import (coordinates, labels, permutation, placed, proper_rotation, signed,
                        stereo, verify_equivalence, match, from_coordinates)
from pdbqt import require, frames, verify_pose
from main import load_job, read, sha, table, save
from multiwfn_io import distribute
from gaussian_read import compare


def recover(mol, base, pose):
    verify_pose(base,pose)
    groups=frames(mol,base)
    src=coordinates(mol)
    xyz=np.full_like(src,np.nan)
    for p,s in base['index'].items():
        xyz[p-1]=pose['atoms'][s]['xyz']
    rot={}
    maxdev=0.
    for body,ids in groups.items():
        ix=np.asarray(ids)-1
        start=src[ix]-src[ix].mean(axis=0)
        end=xyz[ix]-xyz[ix].mean(axis=0)
        r=proper_rotation(start,end)
        deviation=float(np.linalg.norm(start@r-end,axis=1).max())
        require(deviation<.01, f'Rigid fragment changed at {ids}, deviation {deviation:.5f} A')
        maxdev=max(maxdev,deviation)
        rot[body]=(r,np.linalg.matrix_rank(start,tol=.01))
    for atom in mol.GetAtoms():
        i=atom.GetIdx()
        if i+1 in base['index']:
            continue
        require(atom.GetAtomicNum()==1 and atom.GetDegree()==1,'Missing non-terminal H or heavy atom')
        j=atom.GetNeighbors()[0].GetIdx()
        body=base['atoms'][base['index'][j+1]]['body']
        r,rank=rot[body]
        require(rank>=2, f'Insufficient non-collinear anchors for merged H {i+1}')
        xyz[i]=xyz[j]+(src[i]-src[j])@r
    full=stereo(placed(mol,xyz))
    require(labels(mol)==labels(full) and signature(mol)==signature(full),'Stereo changed in pose')
    for atom in mol.GetAtoms():
        if atom.GetDegree()==4:
            adj=[b.GetIdx() for b in atom.GetNeighbors()]
            require(signed(src[adj])*signed(xyz[adj])>0,
                    f'Local tetrahedron inverted at P0 {atom.GetIdx()+1}')
    geometry=check_geometry(full)
    for i,s in base['index'].items():
        require(pose['atoms'][s]['xyz']==list(xyz[i-1]),
                'Explicit coordinate changed')
    return full,dict(cip=labels(full),rigid_max_error_A=maxdev,**geometry)


def charges(bundle, job_dir, analysis):
    """Recheck P1.1 phase outputs and keyed CSVs, including the opposite member."""
    job,mols=load_job(job_dir)
    require(sha(job_dir/'job.json')==bundle['job_sha256'],'Wrong P1.1 job')
    meta=read(analysis/'analysis.json')
    require(meta.get('delivery','verified')=='verified','Provisional charges cannot be used for recovery')
    audit=read(analysis/'inspection.json')
    if 'job_sha256' in meta or 'fit_sha256' in meta:
        require(meta['job_sha256']==bundle['job_sha256'],'Analysis belongs to a different P1.1 job')
        for name in ('inspection.json','resp-gas/phase.chg','resp-water/phase.chg'):
            require(meta['fit_sha256'][name]==sha(analysis/name),'Changed analysis file '+name)
    require(meta['reference']==audit['reference']==job['reference'] and meta['delta']==.5
            and meta['members']==[m['name'] for m in job['members']], 'Unexpected RESP2 analysis')
    phase=[]
    geom=[]
    files=['analysis.json','inspection.json']
    for key in ('gas','water'):
        file='resp-'+key+'/phase.chg'
        files.append(file)
        raw=[l.split() for l in (analysis/file).read_text().splitlines() if l.strip()]
        require(len(raw)==mols[0].GetNumAtoms() and all(len(r)==5 for r in raw),
                'Bad RESP charge table')
        z=[Chem.GetPeriodicTable().GetAtomicNumber(r[0].capitalize()) for r in raw]
        xyz=np.asarray([r[1:4] for r in raw],float)
        mapped=match(mols[0],from_coordinates(z,xyz),external=True)
        audit_phase=[r for r in audit['files'][key] if r['wave']]
        require(len(audit_phase)==1 and audit_phase[0]['z']==z and
                audit_phase[0]['atom_check']['row_map']==mapped['row_map'],
                'P1.1 phase atom order differs from inspection')
        perm=permutation(mapped)
        geom.append(xyz[perm])
        q=np.asarray([r[-1] for r in raw],float)[perm]
        verify_equivalence(mapped,q)
        phase.append(q)
    compare(*geom)
    values=distribute(job,mols,*phase)
    for j,(rows,_) in enumerate(values):
        name=f'member-{j}-resp2.csv'
        files.append(name)
        with (analysis/name).open(encoding='utf-8-sig',newline='') as f:
            supplied=list(csv.DictReader(f))
        entries={int(a['member_row']):a for a in supplied}
        require(len(supplied)==len(entries)==len(rows),'Missing/duplicate charge rows')
        for row in rows:
            rec=entries[row['member_row']]
            require(all(rec[k]==str(v) for k,v in row.items()),
                    f'P1.1 charges or IDs differ for {name} row {row["member_row"]}')
    expected=values[bundle['member_index']][0]
    result=[]
    for atom,charge in zip(bundle['atoms'],expected):
        require(all(atom[k]==charge[k] for k in
                    ('molecule','member_row','reference_row','element','parent_row')),
                'RESP2 and full-H atom keys do not correspond')
        result.append(charge['resp2_e'])
    require(len(result)==len(bundle['atoms']),'Incomplete RESP2 coverage')
    return result,{f:sha(analysis/f) for f in files}


def export_pose(out, full, info, bundle, q):
    rows=[]
    xyz=coordinates(full)
    for i,atom in enumerate(bundle['atoms']):
        row=dict(atom,resp2_e=q[i] if q else '',x_A=xyz[i,0],y_A=xyz[i,1],z_A=xyz[i,2])
        rows.append(row)
    full.SetProp('_Name',bundle['molecule'])
    full.SetProp('P0_ROWS',' '.join(str(r['member_row']) for r in rows))
    full.SetProp('RESP2_REFERENCE_ROWS',' '.join(str(r['reference_row']) for r in rows))
    full.SetProp('COORDINATE_SOURCE',' '.join(r['coordinate_source'] for r in rows))
    if q:
        full.SetProp('RESP2_0.5_E',' '.join(q))
    out.mkdir()
    with Chem.SDWriter(str(out/'pose.sdf')) as w:
        w.write(full)
    reread=Chem.SDMolSupplier(str(out/'pose.sdf'),removeHs=False)[0]
    require(reread is not None and signature(stereo(reread))==signature(full)
            and labels(stereo(reread))==labels(full)
            and [a.GetSymbol() for a in reread.GetAtoms()]==[r['element'] for r in rows]
            and np.allclose(coordinates(reread),xyz,atol=.000051,rtol=0),
            'SDF round trip failed')
    visible=[j for j,r in enumerate(rows) if r['pdbqt_serial']!='']
    require(np.array_equal(coordinates(reread)[visible],xyz[visible]),'Explicit pose moved in SDF')
    table(out/'atoms.csv',rows)
    if q:
        lines=[f"{r['element']:<3} {x:14.8f} {y:14.8f} {z:14.8f} {v}\n"
               for r,(x,y,z),v in zip(rows,xyz,q)]
        save(out/'pose-resp2.chg',''.join(lines))
    info['sdf_sha256']=sha(out/'pose.sdf')
    info['atoms_sha256']=sha(out/'atoms.csv')
    save(out/'pose.json',info)
