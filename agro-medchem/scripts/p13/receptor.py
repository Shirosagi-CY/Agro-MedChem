"""P1.3. Protein-only PDB preparation and explicit receptor box selection."""
import argparse
import csv
import hashlib
import json
import math
import os
from collections import Counter, defaultdict
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np
from box import calculate, preview, require, vina_config

AA=dict(ALA=5,ARG=11,ASN=8,ASP=8,CYS=6,GLN=9,GLU=9,GLY=4,HIS=10,ILE=8,
        LEU=8,LYS=9,MET=8,PHE=11,PRO=7,SER=6,THR=7,TRP=14,TYR=12,VAL=7)
TYPES={'C':('C','A'),'N':('N','NA'),'S':('S','SA'),'O':('O','OA')}
LIGAND_TYPES=set('C A N NA OA HD SA S F Cl Br I P'.split())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path,data):
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('x',encoding='utf8',newline='\n') as f:
        if isinstance(data,str):
            f.write(data)
        else:
            json.dump(data,f,indent=2,ensure_ascii=False,allow_nan=False)


def key(line):
    return line[21].strip(),line[17:20].strip(),line[22:27].strip(),line[12:16].strip()


def point(line):
    xyz=[float(line[i:i+8]) for i in (30,38,46)]
    require(all(map(math.isfinite,xyz)),'Non-finite protein coordinates')
    return xyz


def protein_only(path,model,chains):
    lines=path.read_text(encoding='utf-8-sig',errors='replace').splitlines()
    explicit=any(l.startswith('MODEL ') for l in lines)
    active=not explicit and model==1
    seen=set()
    raw=defaultdict(list)
    drop=Counter()
    for line in lines:
        if line.startswith('MODEL '):
            m=int(line.split()[1])
            require(m not in seen,'Duplicate PDB model')
            seen.add(m)
            active=m==model
        if line.startswith('ENDMDL'):
            active=False
        if not active:
            continue
        if line.startswith('HETATM'):
            # Never use HETATM identity or coordinates to infer a site.
            drop['hetero_atoms']+=1
            continue
        if not line.startswith('ATOM  '):
            continue
        ch,res,num,name=key(line)
        if chains and (ch or '_') not in chains:
            drop['unselected_chain_atoms']+=1
            continue
        if res not in AA:
            drop['other_ATOM_records']+=1
            continue
        elem=line[76:78].strip().upper() or name.lstrip('0123456789')[:1]
        if elem in ('H','D'):
            drop['input_hydrogens']+=1
            continue
        require(elem in TYPES and name.startswith(elem),'Unsupported heavy atom '+line[:27])
        occ=float(line[54:60].strip() or '1')
        require(math.isfinite(occ) and occ>=0,'Bad occupancy')
        raw[(ch,res,num)].append((line,elem,occ))
    require(raw,'No standard protein ATOM records in selected model/chains')
    present=sorted(set(ch or '_' for ch,_,_ in raw))
    require(not chains or set(chains)<=set(present),'Requested chain missing')
    require(len({(ch,num) for ch,_,num in raw})==len(raw),'Competing residue identities')
    selected={}
    alts={}
    incomplete=[]
    for site,rows in raw.items():
        scores=defaultdict(list)
        for line,elem,occ in rows:
            if line[16]!=' ':
                scores[line[16]].append(occ)
        if scores:
            alt=min(scores,key=lambda a:(-sum(scores[a])/len(scores[a]),a))
            alts[':'.join(site)]=alt
        else:
            alt=' '
        names=set()
        for line,elem,occ in rows:
            if line[16] not in (' ',alt):
                drop['other_altloc_atoms']+=1
                continue
            k=key(line)
            require(k not in selected,'Duplicate protein atom '+str(k))
            names.add(k[-1])
            selected[k]=dict(line=line[:16]+' '+line[17:],elem=elem,xyz=point(line),
                             serial=int(line[6:11]),altloc=line[16].strip())
        if len(names-{'OXT'})!=AA[site[1]] or not {'N','CA','C','O'}<=names:
            incomplete.append(':'.join(site))
    ids=[v['serial'] for v in selected.values()]
    require(len(set(ids))==len(ids),'Duplicate protein serials')
    clean=[]
    previous=None
    for k,v in selected.items():
        if previous is not None and k[0]!=previous:
            clean.append('TER')
        clean.append(v['line'])
        previous=k[0]
    summary=dict(input_sha256=sha(path),input_name=path.name,model=model,chains=present,
                 heavy_atoms=len(selected),residues=len(raw),removed=dict(drop),
                 altloc=alts,incomplete_residues=incomplete)
    return selected,'\n'.join(clean+['TER','END','']),summary


def receptor_tools(args):
    root=args.mgltools or os.environ.get('MGLTOOLS_HOME')
    if root:
        root=Path(root).expanduser().resolve()
    scripts=([root/'Lib/site-packages',root/'MGLToolsPckgs',root/'lib/python2.7/site-packages']
             if root else [])
    found=shutil.which('prepare_receptor4.py')
    candidates=[d/'AutoDockTools/Utilities24/prepare_receptor4.py' for d in scripts]
    if found:
        candidates.append(Path(found))
    script=args.prepare_script or next((s for s in candidates if s.is_file()),None)
    launchers=[root/'python.exe',root/'bin/pythonsh',root/'bin/python'] if root else []
    exe=args.pythonsh or next((p for p in launchers if p.is_file()),None) or shutil.which('pythonsh')
    require(script and Path(script).is_file() and exe and Path(exe).is_file(),
            'Specify --mgltools or --pythonsh and --prepare-script. Box-only mode needs no MGLTools.')
    return Path(exe).resolve(),Path(script).resolve()


def run_adt(args,clean):
    exe,script=receptor_tools(args)
    with tempfile.TemporaryDirectory(prefix='agro_rec_') as d:
        wd=Path(d)
        write(wd/'protein.pdb',clean)
        flags=['-r','protein.pdb','-A','hydrogens','-U','nphs_lps','-o','receptor.pdbqt']
        cmd=[str(exe)]+(['-B'] if exe.name.lower().startswith('python') and 'sh' not in exe.name else [])
        run=subprocess.run(cmd+[str(script)]+flags,cwd=wd,stdin=subprocess.DEVNULL,
                           stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=300)
        msg=run.stdout.decode('utf8',errors='replace')
        dest=wd/'receptor.pdbqt'
        require(run.returncode==0 and dest.is_file() and dest.stat().st_size>0 and
                'Traceback (most recent call last)' not in msg,'ADT preparation failed: '+msg[-750:])
        return (dest.read_text(encoding='ascii'),msg,
                dict(executable=str(exe),script=str(script),script_sha256=sha(script),options=flags,
                     charge_method='AutoDockTools Gasteiger',protonation='ADT automatic, no pH prediction'))


def verify_receptor(text,protein):
    atoms={}
    ids=set()
    coords=defaultdict(list)
    kinds=Counter()
    charge=[]
    max_error=0.
    heavy=set()
    for line in text.splitlines():
        if not line.startswith('ATOM  '):
            require(not line.strip() or line.split()[0] in ('REMARK','TER','END'),
                    'Non-protein or flexible record in PDBQT')
            continue
        k=key(line)
        sid=int(line[6:11])
        xyz=point(line)
        typ=line[77:].strip()
        q=float(line[70:76])
        require(sid>0 and sid not in ids and k not in atoms,'Duplicate receptor identity')
        require(math.isfinite(q),'Nonfinite charge')
        if typ=='HD':
            require(k not in protein and k[-1].lstrip('0123456789').startswith('H'),
                    'Unexpected added hydrogen')
        else:
            require(k in protein and typ in TYPES[protein[k]['elem']],'Changed atom identity '+str(k))
            delta=max(abs(x-y) for x,y in zip(xyz,protein[k]['xyz']))
            require(delta<=.000501,'Heavy atom moved '+str(k))
            max_error=max(max_error,delta)
            coords[k[:3]].append((k,np.array(xyz)))
            heavy.add(k)
        ids.add(sid)
        kinds[typ]+=1
        charge.append(q)
        atoms[k]=(sid,typ,q,xyz)
    require(heavy==set(protein),'Protein atoms missing in PDBQT')
    require(kinds['HD']>0 and any(q!=0 for q in charge),'Missing polar H or charges')
    rows=[]
    for k,(sid,typ,q,xyz) in atoms.items():
        v=protein.get(k,{})
        parent=''
        if typ=='HD':
            options=[(np.linalg.norm(pos-xyz),a) for a,pos in coords[k[:3]]]
            require(options,'No residue for added hydrogen')
            dist,a=min(options)
            require(.65<dist<1.55 and protein[a]['elem'] in ('N','O','S'),
                    'No polar parent for '+str(k))
            parent=protein[a]['serial']
        rows.append(dict(chain=k[0],residue=k[1],resseq_icode=k[2],atom=k[3],
                         original_altloc=v.get('altloc',''),original_serial=v.get('serial',''),
                         parent_original_serial=parent,pdbqt_serial=sid,ad_type=typ,
                         docking_charge_e=q,x_A=xyz[0],y_A=xyz[1],z_A=xyz[2]))
    return rows,dict(heavy_atoms=len(heavy),polar_H=kinds['HD'],records=len(atoms),
                     max_heavy_axis_error_A=max_error,types=dict(kinds),
                     rounded_partial_charge_sum_e=round(sum(charge),6))


def ligand_types(args):
    if args.p12:
        batch=json.loads((args.p12/'batch.json').read_text(encoding='utf-8-sig'))
        types=set()
        require(batch['prepared'],'Empty P1.2 batch')
        for entry in batch['prepared']:
            folder=(args.p12/entry['folder']).resolve()
            require(args.p12.resolve() in folder.parents,'Invalid ligand directory')
            require(sha(folder/'ligand.json')==(folder/'ligand.sha256').read_text().strip(),
                    'Changed P1.2 ligand manifest')
            data=json.loads((folder/'ligand.json').read_text(encoding='utf8'))
            record=data['engines']['vina']
            path=(folder/record['file']).resolve()
            require(path.parent==folder and sha(path)==record['sha256'],'Changed Vina input')
            actual={l[77:].strip() for l in path.read_text().splitlines()
                    if l.startswith(('ATOM  ','HETATM'))}
            require(actual==set(entry['ligand_types'])==set(data['ligand_types']),
                    'Ligand type mismatch')
            types.update(actual)
    else:
        types=set(args.ligand_types or [])
    require(types<=LIGAND_TYPES,'Unknown ligand atom type')
    return sorted(types)


def run(args):
    require(not args.out.exists(),'Use a new output directory')
    protein,clean,summary=({},None,{})
    if args.pdb:
        protein,clean,summary=protein_only(args.pdb,args.model,args.chains)
    box=calculate(args,protein)
    if args.config:
        box['config_sha256']=sha(args.config)
    edges=preview(box)
    settings=vina_config(box,args.action=='prepare')
    out=args.out
    if args.action=='prepare':
        require(not summary['incomplete_residues'],'Check incomplete residues: '+
                ', '.join(summary['incomplete_residues'][:12]))
        types=ligand_types(args)
        text,msg,adt=run_adt(args,clean)
        rows,qc=verify_receptor(text,protein)
    out.mkdir(parents=True,exist_ok=False)
    write(out/'.agro-medchem-run.json',dict(stage='P1.3',action=args.action))
    write(out/'box.json',box)
    write(out/'boxes.pdb',edges)
    write(out/'vina/config.txt',settings)
    if args.action=='prepare':
        write(out/'protein.pdb',clean)
        write(out/'preparation.log',msg)
        write(out/'vina/receptor.vina.pdbqt',text)
        path=out/'vina/receptor.vina.pdbqt'
        require(verify_receptor(path.read_text(),protein)[0]==rows,'Serialized identities changed')
        with (out/'atom_map.csv').open('x',encoding='utf-8-sig',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        summary.update(preparation=adt,quality=qc,ligand_types=types,
                       policy='standard protein only, no co-crystal site detection')
    summary['files']={p.relative_to(out).as_posix():sha(p) for p in sorted(out.rglob('*')) if p.is_file()}
    write(out/'manifest.json',summary)
    print(json.dumps(dict(box=box,quality=summary.get('quality'),output=str(out)),indent=2))


def cli():
    parser=argparse.ArgumentParser(description=__doc__)
    subs=parser.add_subparsers(dest='action',required=True)
    for action in ('box','prepare'):
        sub=subs.add_parser(action)
        sub.add_argument('--pdb',type=Path,required=action=='prepare')
        sub.add_argument('--model',type=int,default=1)
        sub.add_argument('--chains',nargs='+')
        sub.add_argument('--out',type=Path,required=True)
        sub.add_argument('--config',type=Path,help='Vina config, only numeric box and search settings')
        center=sub.add_mutually_exclusive_group()
        center.add_argument('--center',type=float,nargs=3)
        center.add_argument('--anchor',help='Protein chain:resSeq:atom, e.g. D:91:OH')
        center.add_argument('--residues',nargs='+',help='Protein chain:resSeq selections')
        sub.add_argument('--size',type=float,nargs=3)
        sub.add_argument('--padding',type=float,default=6.)
        sub.add_argument('--minimum',type=float,default=20.)
        if action=='prepare':
            sub.add_argument('--mgltools',type=Path)
            sub.add_argument('--pythonsh',type=Path)
            sub.add_argument('--prepare-script',type=Path)
            lig=sub.add_mutually_exclusive_group()
            lig.add_argument('--p12',type=Path)
            lig.add_argument('--ligand-types',nargs='+')
    args=parser.parse_args()
    try:
        run(args)
        return 0
    except (OSError,ValueError,RuntimeError,KeyError,IndexError,TypeError,subprocess.TimeoutExpired) as e:
        print('REVIEW:',e,file=sys.stderr)
        return 1


if __name__=='__main__':
    sys.exit(cli())
