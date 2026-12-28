"""Fingerprint Sobtop's effective GAFF subset, type a copy and keep native evidence."""
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
from collections import defaultdict,Counter
import numpy as np
from mw import require,save,sha,scratch

VERSION='GAFF 2.2.20'
REF='https://raw.githubusercontent.com/openmm/openmmforcefields/main/openmmforcefields/ffxml/amber/gaff/dat/gaff-2.2.20.dat'
REF_HASH='14ad62c8e532c47e2e400e2ca6ad8052b33bda4c4b9bc6f49b6a528e527512be'
TYPING='7a076ac2e667ab87057befc7a5985be4cead83e01ff5d2d3dab9f1d65bff637e'
PARAMS='1296bfb49ef791be9c222b2c1c0c881cf6df1270a7f2996e03ab4b23b474df39'
SIZES={'BOND':2,'ANGLE':2,'DIHEDRAL':4,'IMPROPER':3,'LJ':2}
NAMES=('ATOMTYPE_GFF.DEF','bonded_param.dat','LJ_param.dat')
# Menu -2 reads the *adjusted* type list. Option 4 reports non-library
# terms. The caller keeps them in a blocked draft and lists every fallback.
MENU='lig.mol2\n2\nout.gro\n1\n-2\ntypes.txt\n9\n0\n4\nout.top\nout.itp\n0\n'


def parse_term(section,line):
    text=line.split(';')[0].strip()
    if not text:
        return
    if section=='LJ':
        words=text.split()
    else:
        n={'BOND':2,'ANGLE':3,'DIHEDRAL':4,'IMPROPER':4}[section]
        m=re.match(r'^((?:[A-Za-z0-9_*+]+\s*-\s*){'+str(n-1)+r'}[A-Za-z0-9_*+]+)\s+(.*)',text)
        require(m,'Unknown library row '+text[:75])
        words=[re.sub(r'\s+','',m[1])]+m[2].split()
    values=tuple(map(float,words[1:1+SIZES[section]]))
    require(len(values)==SIZES[section] and np.isfinite(values).all(),'Incomplete library term '+words[0])
    return section,words[0],values


def digest(rows):
    lines=[' '.join([sec,key]+[format(v,'.15g') for v in vals]) for sec,key,vals in rows]
    return hashlib.sha256(('\n'.join(sorted(lines))+'\n').encode()).hexdigest()


def libraries(paths):
    library=defaultdict(list)
    terms=[]
    for fn in NAMES[1:]:
        section='LJ' if fn=='LJ_param.dat' else ''
        for num,line in enumerate(paths[fn].read_text(encoding='ascii',errors='replace').splitlines(),1):
            if line.startswith('$'):
                section=line[1:].strip()
            elif section in SIZES:
                row=parse_term(section,line)
                if row and re.fullmatch(r'[a-z0-9X+-]+',row[1]):
                    terms.append(row)
                    library[(section,row[1])].append((num,row[2]))
    fingerprint=digest(terms)
    typing=hashlib.sha256(paths[NAMES[0]].read_bytes().replace(b'\r\n',b'\n')).hexdigest()
    require(typing==TYPING,'Unknown atom type rules. Expected Amber ATOMTYPE_GFF2.DEF')
    require(fingerprint==PARAMS,'GAFF 2.2.20 library mismatch. Check --profile bundled or supply the correct data.')
    return library,dict(profile=VERSION,parameter_sha256=fingerprint,typing_sha256=typing,
             source=REF,source_sha256=REF_HASH,typing_source='https://github.com/Amber-MD/AmberClassic/blob/main/dat/antechamber/ATOMTYPE_GFF2.DEF',
             counts=dict(Counter(r[0] for r in terms)),entries=len(terms))


def installation(folder,profile):
    path=folder or os.environ.get('SOBTOP_DIR')
    if not path:
        exe=shutil.which('sobtop')
        require(exe,'Set --sobtop-dir or SOBTOP_DIR to the installed Sobtop directory')
        path=Path(exe).parent
    root=Path(path).resolve(strict=True)
    ext='.exe' if os.name=='nt' else ''
    names=['sobtop'+ext,'atomtype'+ext,'sobtop.ini','CORR_NAME_TYPE.DAT','bondcrit.dat','assign_AT.dat']
    if ext and (root/'libiomp5md.dll').is_file():
        names.append('libiomp5md.dll')
    paths={f:root/f for f in names}
    bundled=root/'examples/GAFF2'
    compare={}
    for name in NAMES:
        other=bundled/('ATOMTYPE_GFF2.DEF' if name==NAMES[0] else name)
        paths[name]=other if profile=='bundled' else root/name
        compare[name]=other.is_file() and (root/name).is_file() and sha(other)==sha(root/name)
    for f in paths.values():
        require(f.is_file(),'Missing Sobtop component '+str(f))
    hashes={k:sha(v) for k,v in paths.items()}
    lib,proof=libraries(paths)
    proof.update(directory=str(root),requested=profile,installed_matches_example=compare,
                 files={k:dict(source=str(v),sha256=hashes[k]) for k,v in paths.items()},
                 bonded_header_mentions_181='1.81' in paths['bonded_param.dat'].read_text(errors='replace')[:800])
    return paths,lib,proof


def invoke(cwd,cmd,stdin,dest):
    env=dict(os.environ)
    env['PATH']=str(cwd)+os.pathsep+env.get('PATH','')
    env['LC_ALL']='C'
    with dest.open('xb') as f:
        result=subprocess.run(cmd,cwd=cwd,env=env,input=stdin.replace('\n',os.linesep).encode('ascii'),
            stdout=f,stderr=subprocess.STDOUT,timeout=90,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
    text=dest.read_text(encoding='utf8',errors='replace')
    require(result.returncode==0 and not re.search(r'(?im)^\s*(?:forrtl:|error\b|fatal\b|warning:)',text),
            'Inspect Sobtop/atomtype output at '+str(dest))
    return text


def ac_types(ac,xyz,names,bonds):
    types=[]
    seen=set()
    for line in ac.read_text(encoding='ascii').splitlines():
        r=line.split()
        if not r:
            continue
        if r[0]=='ATOM':
            j=len(types)
            # AC uses contiguous fixed-width atom/residue columns (e.g. Cl18LIG).
            require(j<len(xyz) and int(r[1])==j+1 and line[12:17].strip()==names[j] and
                    np.allclose(np.array(r[-5:-2],float),xyz[j],atol=.00051,rtol=0),
                    'atomtype center ID, name or coordinates changed')
            require(re.fullmatch('[a-z][a-z0-9+]*',r[-1]),'Unknown or non-GAFF type '+r[-1])
            types.append(r[-1])
        elif r[0]=='BOND':
            pair=tuple(sorted(map(int,r[2:4])))
            require(pair not in seen and pair in bonds and int(r[4])==bonds[pair],'atomtype changed bond or order')
            seen.add(pair)
    require(len(types)==len(names) and seen==set(bonds),'Incomplete atomtype result')
    return types


def sobtop(install,folder,xyz,names,bonds):
    paths,lib,proof=install
    out=folder/'raw'
    out.mkdir()
    ext='.exe' if os.name=='nt' else ''
    with scratch('pyd_sob_') as wd:
        for k,f in paths.items():
            shutil.copy(f,wd/k)
            require(sha(wd/k)==proof['files'][k]['sha256'],'Changed Sobtop file '+k)
        shutil.copyfile(folder/'lig.mol2',wd/'lig.mol2')
        # Never load CHG geometry and never call a QM engine.
        ini=wd/'sobtop.ini'
        data,n=re.subn(rb'(?m)^([ \t]*ichggeom\s*=\s*)[01]',rb'\g<1>0',ini.read_bytes())
        require(n==1 and re.search(rb'iskipgendih\s*=\s*0',data),'Check sobtop.ini flags')
        ini.write_bytes(data)
        ac=['atomtype'+ext,'-i','lig.mol2','-f','mol2','-o','typed.ac','-d',NAMES[0],'-a','1']
        save(out/'commands.json',dict(atomtype=ac,sobtop=['sobtop'+ext],stdin='menu.txt',ichggeom=0,
             local_ini_sha256=sha(ini),mol2_sha256=sha(wd/'lig.mol2')))
        save(out/'menu.txt',MENU)
        invoke(wd,[str(wd/ac[0])]+ac[1:],'',out/'atomtype.log')
        shutil.copyfile(wd/'typed.ac',out/'typed.ac')
        types=ac_types(out/'typed.ac',xyz,names,bonds)
        require(all(('LJ',t) in lib for t in types),'Non-GAFF atom type or missing LJ data')
        save(out/'types.txt','\n'.join(types)+'\n')
        shutil.copyfile(out/'types.txt',wd/'types.txt')
        text=invoke(wd,[str(wd/('sobtop'+ext))],MENU,out/'sobtop.log')
        version=re.search(r'Version\s+(\S+)',text)
        require(version and 'Outputting finished!' in text and 'bonded_param.dat' in text and
                'LJ_param.dat' in text,'Unexpected Sobtop version or incomplete output')
        for f in ('out.gro','out.top','out.itp'):
            shutil.copyfile(wd/f,out/f)
        for name in NAMES:
            require(sha(wd/name)==proof['files'][name]['sha256'],'Sobtop data changed during run')
    return types,version[1]
