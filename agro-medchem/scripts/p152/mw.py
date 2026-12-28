"""Isolate each Multiwfn invocation. Archive exactly the menus and constraints used."""
from pathlib import Path
import os
import shutil
import subprocess
import tempfile
import time
from contextlib import contextmanager
import sys
import re
import numpy as np
from rdkit import Chem

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'p11'))
from main import save, read, sha, table
from chemistry import Review
from gaussian_io import binary
from stereo_map import permutation, verify_equivalence
from multiwfn_io import check_rows


def require(ok,msg):
    if not ok:
        raise Review(msg)


@contextmanager
def scratch(prefix):
    """Short-lived Windows file handles can outlive a completed export."""
    wd=Path(tempfile.mkdtemp(prefix=prefix))
    try:
        yield wd
    finally:
        for attempt in range(8):
            try:
                shutil.rmtree(wd)
                break
            except OSError as error:
                if getattr(error,'winerror',None) not in (5,32,145) or attempt==7:
                    raise
                time.sleep(.05*2**attempt)


class Engine:
    def __init__(self,threads,exe=None,settings=None):
        self.exe=binary(exe or os.getenv('MULTIWFN_EXE'),['Multiwfn','Multiwfn_noGUI','multiwfn'])
        self.settings=Path(settings).resolve(strict=True) if settings else self.exe.parent/'settings.ini'
        require(threads>0,'Set positive Multiwfn thread count')
        self.threads=threads

    def run(self,source,out,menu,names,extra=(),inputs=None):
        out.mkdir(parents=True)
        save(out/'menu.txt',menu)
        with scratch(prefix='mw152_') as wd:
            copy_as='phase.wfn' if Path(source).suffix.lower()=='.wfn' else 'phase.fch'
            shutil.copyfile(source,wd/copy_as)
            cmd=[str(self.exe),copy_as,'-nt',str(self.threads)]
            if self.settings.is_file():
                cmd+=['-set',str(self.settings)]
            cmd+=list(extra)
            for name,txt in (inputs or {}).items():
                save(out/name,txt)
                shutil.copyfile(out/name,wd/name)
            save(out/'command.json',dict(argv=cmd,source=str(source),sha256=sha(source),
                 settings_sha256=sha(self.settings) if self.settings.is_file() else None,
                 stdin='menu.txt',copy_as=copy_as,additional_inputs=list(inputs or {})))
            with (out/'multiwfn.log').open('xb') as log:
                res=subprocess.run(cmd,cwd=wd,input=menu.replace('\n',os.linesep).encode('ascii'),
                                   stdout=log,stderr=subprocess.STDOUT,timeout=86400)
            text=(out/'multiwfn.log').read_text(encoding='utf8',errors='replace')
            require(not res.returncode and not re.search(r'(?im)^\s*(?:forrtl: severe|fatal error)',text),
                    'Multiwfn failed, inspect '+str(out/'multiwfn.log'))
            for name in names:
                require((wd/name).exists() and (wd/name).stat().st_size,'Missing Multiwfn result '+str(out/name))
                shutil.copyfile(wd/name,out/name)
        return text


def sites(mol):
    """1-based reference rows. Protect tetrahedral methylenes with two heavy anchors."""
    groups=[]
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum()!=6 or atom.GetDegree()!=4:
            continue
        h=sorted(a.GetIdx()+1 for a in atom.GetNeighbors() if a.GetAtomicNum()==1)
        if len(h) in (2,3):
            groups.append(dict(parent=atom.GetIdx()+1,hydrogens=h,
                        anchors=sorted(a.GetIdx()+1 for a in atom.GetNeighbors() if a.GetAtomicNum()!=1)))
    return groups


def constraints(text):
    return sorted([sorted(map(int,re.findall(r'(\d+)\s*\(',line)))
                   for line in re.findall(r'(?m)^\s*Constraint\s+\d+:\s*([^\n]+)',text) if '(' in line])


def fit(engine,source,mol,folder,charge,policy='auto',protect=None):
    """Indexed arrays are 0-based. External records and audit fields are 1-based."""
    file,xyz,mapping=source
    idx=permutation(mapping)
    reverse=np.argsort(idx)
    n=len(idx)
    def to_reference(groups):
        return sorted(sorted(int(reverse[j-1])+1 for j in g) for g in groups)
    def native(group):
        return sorted(int(idx[i-1])+1 for i in group)

    def run(name,menu,inputs=None):
        wd=folder/name
        text=engine.run(file,wd,menu,['phase.chg'],['-ispecial','1'],inputs)
        rows=[l.split() for l in (wd/'phase.chg').read_text().splitlines() if l.strip()]
        require(len(rows)==n and all(len(r)==5 for r in rows),'Malformed CHG')
        z=[Chem.GetPeriodicTable().GetAtomicNumber(r[0].capitalize()) for r in rows]
        check_rows(z,np.array([r[1:4] for r in rows],float),mol,xyz,mapping)
        q=np.array([r[4] for r in rows],float)
        require(np.isfinite(q).all() and abs(q.sum()-charge)<=1e-5,'Invalid phase net charge')
        verify_equivalence(mapping,q[idx])
        stats=re.findall(r'\bRMSE:\s+(\S+)\s+RRMSE:\s+(\S+)',text)
        points=re.findall(r'Number of MK fitting points used:\s+(\d+)',text)
        ab=re.findall(r'restraint strength \(a\):\s+(\S+)\s+Tightness \(b\):\s+(\S+)',text)
        require(points and stats and np.isfinite(np.array(stats,float)).all() and
                'Successfully converged' in text and ab,'Unverified MK sampling, fit statistics or convergence')
        met=dict(rmse=float(stats[-1][0]),rrmse=float(stats[-1][1]),charge_sum=float(q.sum()),
                 mk_points=int(points[-1]),restraints=np.array(ab,float).tolist(),chg_sha256=sha(wd/'phase.chg'))
        save(wd/'fit.json',met)
        return text,q,met

    std,q0,metrics=run('standard','7\n18\n1\ny\n0\n0\nq\n')
    require('**** Stage 2:' in std and '**** Stage 1:' in std,'Unrecognized two-stage log')
    stage=std.split('**** Stage 2:',1)[1].split('Center       Charge')[0]
    skip='skipped since no atom' in stage
    require(skip or (std.count('Successfully converged')>=2 and
            metrics['restraints']==[[.0005,.1],[.001,.1]]),'Unexpected stage 2 parameters')
    groups=constraints(stage)
    active_block=re.search(r'Indices of these atoms:(.*?)Convergence criterion',stage,re.S)
    active=sorted(map(int,re.findall(r'(\d+)[A-Za-z]',active_block[1]))) if active_block else []
    require(skip or (active and len(set(active))==len(active) and min(active)>0 and max(active)<=n),
            'Cannot verify stage 2 active centers')
    require(all(len(g)>=2 and set(g)<=set(active) for g in groups),'Invalid stage 2 equivalences')
    frozen=sorted(set(range(1,n+1))-set(active))
    ch2={s['parent']:native(s['hydrogens']) for s in sites(mol) if len(s['hydrogens'])==2}
    ch3=[native(s['hydrogens']) for s in sites(mol) if len(s['hydrogens'])==3]
    targets=set(protect if protect is not None else (ch2 if policy=='auto' else []))
    require(targets<=set(ch2) and not (targets and policy=='standard'),'Invalid protected CH2 parent(s)')
    drop=[ch2[i] for i in sorted(targets)]
    require(all(g in groups for g in ch3+list(ch2.values())),'Unverified CH2/CH3 groups, inspect connectivity')
    chosen=[g for g in groups if g not in drop]
    require(not any(set(g)&set(pair) for g in chosen for pair in drop),'CH2 still tied to another group')
    for g in groups:
        require(np.ptp(q0[np.array(g)-1])<=1e-6,'Inconsistent standard equivalence')
    audit=dict(standard=metrics,standard_groups=to_reference(groups),selected_groups=to_reference(chosen),
               released_CH2=to_reference(drop),active_file_rows=active,frozen_file_rows=frozen,
               reference_to_file=mapping['row_map'],standard_groups_file=groups,selected_groups_file=chosen)
    save(folder/'stage2.json',audit)
    q=q0
    pick='standard'
    if drop:
        require('No atom equivalence constraint is imposed' in std.split('**** Stage 1:')[0],
                'First-stage constraints require review')
        def refit(name,eq):
            menu='7\n18\n4\n2\n0.001\n0\n5\n'
            inputs={}
            if eq:
                inputs['eqvcons.txt']=''.join(','.join(map(str,g))+'\n' for g in eq)
                menu+='1\neqvcons.txt\n'
            else:
                menu+='0\n'
            if frozen:
                inputs['chgcons.txt']=''.join(f'{i} {q0[i-1]:.10f}\n' for i in frozen)
                menu+='6\n1\nchgcons.txt\n'
            log,q1,rec=run(name,menu+'2\ny\n0\n0\nq\n',inputs)
            require(rec['mk_points']==audit['standard']['mk_points'] and rec['restraints']==[[.001,.1]]
                    and constraints(log)==eq and (eq or 'No atom equivalence constraint is imposed' in log),
                    'Unexpected constrained fit groups or penalty')
            require(all(abs(q1[i-1]-q0[i-1])<=1e-7 for i in frozen) and
                    all(np.ptp(q1[np.array(g)-1])<=1e-6 for g in eq),'Frozen or equivalent charges violated')
            return q1,rec
        check,audit['control']=refit('control',groups)
        diff=float(np.max(np.abs(check-q0)))
        require(diff<=1e-6,f'Standard stage 2 reproduction error {diff} e')
        audit['control_max_delta_e']=diff
        pick='independent'
        q,metrics=refit(pick,chosen)
    shutil.copyfile(folder/pick/'phase.chg',folder/'phase.chg')
    audit.update(selected=pick,metrics=metrics,protocol='standard' if not drop else 'custom stage 2, CH2 released',
                 CH2=[dict(parent=i,reference_rows=to_reference([g])[0],
                      independent=i in targets,charges_e=[float(q[idx[j-1]]) for j in to_reference([g])[0]])
                      for i,g in ch2.items()])
    save(folder/'selected.json',audit)
    return q[idx],audit
