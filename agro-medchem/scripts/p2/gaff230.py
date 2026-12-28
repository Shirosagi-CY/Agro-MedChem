"""P2.2.2 standalone AmberTools/Sobtop engines. Keep GAFF 2.2.20 untouched."""
from collections import defaultdict
from pathlib import Path
import os,shutil,hashlib,subprocess,re
from mw import require,sha,save,scratch
import gaff
from amber_versions import ALTERNATE
from poses import validate_xyz

VERSION='GAFF 2.2.30'
DIGEST='35d43d65aa50fef1e91c20c24f9020d3681548a4cc6f30cbf62b817296a0fc7e'
# File offsets are only valid for the authenticated, newline-normalized snapshot.
BLOCKS=[('BOND',105,1440,5,2),('ANGLE',1441,11153,8,2),('DIHEDRAL',11154,12968,11,4),
        ('IMPROPER',12969,13011,11,3),('LJ',13016,13114,0,2)]
DATA={'dat/leap/parm/gaff2.dat':ALTERNATE,
      'dat/leap/cmd/leaprc.gaff2':'47d749188bf70b2c4b878ce5a66cc3a94a4baaa8c359f725acc795cf35a71900',
      'dat/antechamber/ATOMTYPE_GFF2.DEF':gaff.TYPING,
      'dat/antechamber/PARMCHK.DAT':'5fc9aa69b118b58dfb377817de7ba0c2b08cd2a50542d63c83b70a62c8385a43',
      'dat/antechamber/PARM_BLBA_GAFF2.DAT':'a3c1e51a38c8c9c2132278c66785df0df8f88d25bf2a9ab34b5c1c87484fb0e3'}


def read_pinned(file,expected):
    data=file.read_bytes().replace(b'\r\n',b'\n')
    require(hashlib.sha256(data).hexdigest()==expected,'Expected AmberTools 26 / GAFF 2.2.30: '+str(file))
    return data.decode('ascii',errors='replace')


def materialize(dat,dest):
    """Generate only GAFF2 records. Never append newer entries to a Sobtop data table."""
    lines=read_pinned(dat,ALTERNATE).splitlines()
    lib=defaultdict(list)
    masses={}
    for line in lines[1:103]:
        key,mass=line.split()[:2]
        require(masses.setdefault(key,float(mass))==float(mass),'Conflicting masses for '+key)
    bonded=[]
    counts={}
    records=[]
    for sec,start,end,w,n in BLOCKS:
        section=[]
        for index in range(start,end):
            raw=lines[index]
            key=raw[:w].replace(' ','') if w else raw.split()[0]
            numbers=(raw[w:].split() if w else raw.split()[1:])[:n]
            values=tuple(map(float,numbers))
            require(len(values)==n,'Incomplete GAFF table')
            lib[sec,key].append((index+1,values))
            records.append((sec,key,values))
            section.append((raw[:w] if w else key)+'    '+'   '.join(numbers))
        counts[sec]=len(section)
        if sec=='LJ':
            save(dest/'LJ_param.dat','\n'.join(section)+'\n')
        else:
            if sec=='IMPROPER':
                bonded+=['$HARM_DIH','$end']
            bonded+=['$'+sec]+section+['$end']
    save(dest/'bonded_param.dat','\n'.join(bonded)+'\n')
    readback=[]
    for name in ('bonded_param.dat','LJ_param.dat'):
        sec='LJ'
        for s in (dest/name).read_text('ascii').splitlines():
            if s.startswith('$'):
                sec=s[1:]
            else:
                readback.append(gaff.parse_term(sec,s))
    require(gaff.digest(records)==DIGEST and records==readback,'GAFF table readback failed')
    return lib,masses,counts


def flags(home):
    file='dat/antechamber/PARMCHK.DAT'
    records=read_pinned(home/file,DATA[file])
    return {row[1]:int(row[2])==1 for row in (line.split() for line in records.splitlines())
            if row and row[0]=='PARM'}


def install(home,sobtop,dest):
    ext='.exe' if os.name=='nt' else ''
    local=Path(os.getenv('LOCALAPPDATA',''))/'agro-medchem/ambertools26-p222'
    home=home or os.getenv('AGRO_AMBER230_HOME') or os.getenv('AMBERHOME')
    if not home and os.name=='nt' and local.is_dir():
        home=local
    if not home and shutil.which('parmchk2'):
        home=Path(shutil.which('parmchk2')).parent.parent
    require(home,'Specify --amber-home containing AmberTools 26 bin/ and dat/')
    home=Path(home).resolve(strict=True)
    binaries={n:home/'bin'/(n+ext) for n in ('atomtype','parmchk2','tleap')}
    if not binaries['tleap'].is_file():
        binaries['tleap']=home/'bin'/('teLeap'+ext)
    evidence={}
    for k,p in binaries.items():
        require(p.is_file(),'Missing '+str(p))
        evidence[k]=p
    for name,expected in DATA.items():
        read_pinned(home/name,expected)
        evidence[name]=home/name
    dat=home/'dat/leap/parm/gaff2.dat'
    lib,masses,counts=materialize(dat,dest)
    path=sobtop or os.getenv('SOBTOP_DIR')
    if not path and shutil.which('sobtop'):
        path=Path(shutil.which('sobtop')).parent
    require(path,'Specify --sobtop-dir or SOBTOP_DIR')
    sb=Path(path).resolve(strict=True)
    files=['sobtop'+ext,'atomtype'+ext,'sobtop.ini','CORR_NAME_TYPE.DAT','bondcrit.dat','assign_AT.dat']
    if ext and (sb/'libiomp5md.dll').is_file():
        files.append('libiomp5md.dll')
    paths={name:sb/name for name in files}
    paths.update({name:dest/name for name in gaff.NAMES[1:]})
    paths[gaff.NAMES[0]]=home/'dat/antechamber/ATOMTYPE_GFF2.DEF'
    record=dict(files={k:dict(sha256=sha(v)) for k,v in paths.items()})
    env=dict(os.environ,AMBERHOME=str(home),LC_ALL='C')
    if ext and not shutil.which('cp.exe'):
        env['PATH']=env.get('PATH','')+os.pathsep+str(Path(os.getenv('ProgramFiles','C:/Program Files'))/'Git/usr/bin')
    if ext and shutil.which('cp.exe',path=env.get('PATH')):
        evidence['cp']=Path(shutil.which('cp.exe',path=env['PATH']))
    proof=dict(profile=VERSION,counts=counts,entries=sum(counts.values()),parameter_sha256=DIGEST,
               home=str(home),sobtop=str(sb),sobtop_stage=record,
               files={k:dict(path=str(v),sha256=sha(v)) for k,v in evidence.items()})
    save(dest/'forcefield.json',proof)
    return dict(home=home,exe=binaries,env=env,lib=lib,masses=masses,flags=flags(home),
                sob=(paths,lib,record),proof=proof)


def command(tool,name,args,wd,output):
    cmd=[str(tool['exe'][name])]+args
    run=subprocess.run(cmd,cwd=wd,env=tool['env'],stdin=subprocess.DEVNULL,stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT,timeout=120,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
    text=run.stdout.decode(errors='replace').replace('\r','')
    save(output,text)
    require(run.returncode==0 and not re.search(r'(?im)^\s*(?:fatal|error)\b',text),
            'Tool failure: '+str(output))
    return text


def type_molecule(tool,folder,pose,bonds,expected):
    """No regenerated conformers. Pass one chemically validated Tripos MOL2 to both typers."""
    with scratch('type230_') as wd:
        shutil.copyfile(folder/'lig.mol2',wd/'lig.mol2')
        shutil.copyfile(tool['home']/'dat/antechamber/ATOMTYPE_GFF2.DEF',wd/'gaff2.def')
        args=['-i','lig.mol2','-f','mol2','-o','typed.ac','-d','gaff2.def','-a','1']
        save(folder/'typing.json',args)
        command(tool,'atomtype',args,wd,folder/'atomtype.log')
        shutil.copyfile(wd/'typed.ac',folder/'typed.ac')
    types=gaff.ac_types(folder/'typed.ac',pose['xyz'],pose['names'],bonds)
    require(types==expected,'Sobtop and AmberTools GAFF2 atom types disagree')
    lines=(folder/'lig.mol2').read_text('ascii').splitlines()
    start=lines.index('@<TRIPOS>ATOM')+1
    lines[4]='USER_CHARGES'
    for j,t in enumerate(types):
        fields=lines[start+j].split()
        require(int(fields[0])==j+1 and fields[1]==pose['names'][j] and len(fields[1])<=4 and
                float(fields[-1])==0,'Unsafe or truncated MOL2 labels or charges')
        fields[5]=t
        lines[start+j]=' '.join(fields)
    save(folder/'typed.mol2','\n'.join(lines)+'\n')


def assemble(tool,folder,variant,extra=''):
    root=folder/'leap'/variant
    root.mkdir(parents=True)
    text='source leaprc.gaff2\n'
    if extra:
        save(root/'extra.frcmod',extra)
        text+='loadamberparams extra.frcmod\n'
    text+='LIG = loadmol2 typed.mol2\ncheck LIG\nsaveamberparm LIG ligand.prmtop ligand.inpcrd\nquit\n'
    save(root/'input.leap',text)
    with scratch('leap230_') as wd:
        for f in [folder/'typed.mol2',root/'input.leap',tool['home']/'dat/leap/cmd/leaprc.gaff2',
                  tool['home']/'dat/leap/parm/gaff2.dat']+([root/'extra.frcmod'] if extra else []):
            shutil.copyfile(f,wd/f.name)
        log=command(tool,'tleap',['-s','-f','input.leap'],wd,root/'stdout.log')
        require('Version 2.2.30' in log and re.search(r'Errors = 0;\s*Warnings = 0;',log),
                'LEaP did not complete cleanly: '+str(root))
        for name in ('leap.log','ligand.prmtop','ligand.inpcrd'):
            shutil.copyfile(wd/name,root/name)
    return root
