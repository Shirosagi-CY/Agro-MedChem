"""Read-only GROMACS checkpoint preflight and disposable XDR test records."""
import hashlib,os,re,struct,subprocess
from pathlib import Path
import numpy as np
import static251 as check
from mw import require,sha

LABEL='SYNTHETIC P262 '
OUTPUTS=('eq.log','eq.edr','eq.xtc')


def dump(tools,folder,kind,file):
    gmx,lib=tools
    require(kind in ('-cp','-s'),'Unexpected dump option')
    proc=subprocess.run([str(gmx),'dump',kind,str(file)],cwd=folder,stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=180,
        env=dict(os.environ,GMXLIB=str(lib),LC_ALL='C',GMX_MAXBACKUP='-1',GMX_NO_QUOTES='1'),
        creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
    err=proc.stderr.decode('utf8','replace').replace('\r','')
    data=proc.stdout.decode('utf8','replace').replace('\r','')
    # Ignore only the optional closing aphorism, never the diagnostic above it.
    diagnostic=re.sub(r'(?m)^\s*GROMACS reminds you:[^\n]*','',err+'\n'+data[-1200:])
    # In release 2020.6 list_checkpoint() goes straight from output files to the
    # footer. Its full reader, used by check -f, also decodes the v21 MD module tree.
    # Accept this single known diagnostic only after an independent full read.
    warning='WARNING: Checkpoint file is corrupted or truncated'
    if kind=='-cp' and not proc.returncode and \
            re.match(r'^2020\.6(?:-|$)',scalar(data,'GROMACS version')) and \
            scalar(data,'checkpoint file version')=='21':
        path=Path(folder)/file
        inspect_binary(path)
        original=sha(path)
        probe=subprocess.run([str(gmx),'check','-f',str(file)],cwd=folder,stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=180,
            env=dict(os.environ,GMXLIB=str(lib),LC_ALL='C',GMX_NO_QUOTES='1'),
            creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        reply=probe.stdout.decode('utf8','replace').replace('\r','')
        require(probe.returncode==0 and not re.search(r'(?i)warning|fatal error|corrupt|truncated',reply)
                and re.findall(r'# Atoms\s+(\d+)',reply)==[scalar(data,'#atoms')]
                and all(re.findall(r'(?m)^'+key+r'[ \t]+(\d+)',reply)==['1']
                        for key in ('Step','Time','Coords','Velocities','Box'))
                and sha(path)==original,'Failed complete GROMACS v21 checkpoint read')
        if data.rstrip().endswith(warning) and data.count(warning)==1:
            diagnostic=diagnostic.replace(warning,'')
            err+='\n'+warning
        err+='\nv21 full-reader validation (gmx check -f):\n'+reply
    require(not proc.returncode and not re.search(r'(?i)fatal error|corrupt|truncated|incomplete checkpoint',
            diagnostic),'Unreadable GROMACS state '+diagnostic[-550:])
    return data,err


def digest(a):
    return hashlib.sha256(np.asarray(a,dtype='<f8').tobytes()).hexdigest()


def scalar(text,key):
    hits=re.findall(r'(?m)^'+re.escape(key)+r'[ \t]*=[ \t]*([^\n]+)$',text)
    require(len(hits)==1,'Missing or duplicate checkpoint field '+key)
    return hits[0].strip()


def vector(text,key,n):
    # dump -cp uses scalar arrays while dump -s uses triplets.
    field=key+' ('+str(n*3)+'):'
    if field not in text:
        return check.vectors(text,key,n)
    group=text.split(field,1)[1].lstrip('\n').split('\n',3*n)[:3*n]
    matches=[re.fullmatch(r'\s*'+key+r'\[\s*(\d+)\]\s*=\s*(\S+)\s*',line) for line in group]
    require(len(matches)==n*3 and all(v and int(v[1])==i for i,v in enumerate(matches)),
            'Truncated or reordered checkpoint '+key)
    values=np.array([v[2] for v in matches],float).reshape(n,3)
    require(np.isfinite(values).all(),'Nonfinite '+key)
    return values


def outputs(text):
    files={}
    for chunk in re.split(r'(?m)^output filename = ',text)[1:]:
        name=chunk.partition('\n')[0].strip()
        require(name in OUTPUTS and name not in files,'Unrecognized or repeated checkpoint output '+name)
        high,low=[int(scalar(chunk,'file_offset_'+end)) for end in ('high','low')]
        offset=(high<<32)+(low&0xffffffff)
        size=int(scalar(chunk,'file_checksum_size'))
        checksum=scalar(chunk,'file_checksum').lower()
        require(offset>0 and size==min(1048576,offset) and re.fullmatch('[a-f0-9]{32}',checksum),
                'Invalid checkpoint output checksum metadata')
        files[name]=dict(offset=offset,size=size,md5=checksum)
    require(len(files)==int(scalar(text,'number of output files')),'Wrong checkpoint file inventory')
    return files


def parse(text,n,member,phase,first,last,dt,kind,synthetic):
    require(kind in ('handoff','resume') and 0<=first<last and dt>0,'Invalid checkpoint role or interval')
    source=scalar(text,'generating program')
    require((source==LABEL+member+' '+phase if synthetic else LABEL not in source and 'SYNTHETIC' not in text),
            'Test/production or member/phase mismatch')
    require(int(scalar(text,'#atoms'))==n and int(scalar(text,'#T-coupling groups'))==2
        and int(scalar(text,'integrator'))==0 and int(scalar(text,'state flags'))&386==386,
        'CPT lacks expected atom count, MD integrator, groups, coordinates, velocities or box')
    step=int(scalar(text,'step'))
    t=float(scalar(text,'t'))
    require((step==last if kind=='handoff' else first<step<last) and
            abs(t-step*dt)<1.1e-6,'Wrong, stale or incomplete checkpoint step/time')
    box=check.vectors(text,'box',3)
    require(np.linalg.det(box)>0 and np.min(np.diag(box))>0 and np.max(abs(np.triu(box,1)))<1e-7,
            'Invalid triclinic checkpoint box')
    x=vector(text,'x',n)
    v=vector(text,'v',n)
    require(np.all(np.max(abs(v),axis=1)>0) and np.max(abs(v))<1000,'Missing or implausible velocity array')
    part=int(scalar(text,'simulation part #'))
    require(part>0,'Invalid checkpoint part')
    info=dict(step=step,time_ps=t,part=part,natoms=n,box_nm=box.tolist(),generator=source,
              x_sha256=digest(x),v_sha256=digest(v),outputs=outputs(text))
    return (x,v,box),info


def check_files(wd,entries):
    require(set(entries)==set(OUTPUTS),'Expected log, EDR and XTC for continuation')
    for name,e in entries.items():
        f=wd/name
        require(name in OUTPUTS and not f.is_symlink() and f.is_file() and f.stat().st_size>=e['offset'],
                'Missing or truncated output '+name)
        with f.open('rb') as inp:
            inp.seek(e['offset']-e['size'])
            buf=inp.read(e['size'])
        require(hashlib.md5(buf).hexdigest()==e['md5'],'CPT output prefix mismatch '+name)


def compare(a,b,what,atol=1.e-6):
    require(a.shape==b.shape and np.isfinite(a).all() and np.isfinite(b).all() and
            np.allclose(a,b,rtol=6.1e-6,atol=atol),'Inherited '+what+' mismatch')
    return float(np.max(np.abs(a-b)))


def inspect_binary(path):
    require(path.is_file() and not path.is_symlink() and path.stat().st_size>32,'Missing or empty checkpoint')
    with path.open('rb') as fp:
        require(fp.read(4)==struct.pack('>i',171817),'Not a GROMACS checkpoint')
        fp.seek(-4,2)
        require(fp.read(4)==struct.pack('>i',171819),'Checkpoint footer is incomplete')


def synthetic(x,v,box,step,t,member,stage,files=None,part=1,version=17):
    """Minimal v17/v21 XDR fixture. No physical coupling history, never a real restart."""
    require(version in (17,21) and type(part) is int and part>0,'Invalid fixture version or part')
    def ints(*values):
        return struct.pack('>'+'i'*len(values),*values)
    def string(s):
        b=s.encode('ascii')
        return ints(len(b))+b+bytes(-len(b)%4)
    def tensor(data):
        return ints(data.size,1)+np.asarray(data,dtype='>f4').tobytes()
    body=ints(171817)+b''.join(map(string,['2020.6','','','',LABEL+member+' '+stage,'TEST ONLY']))
    body+=ints(version,0)+string('TEST')+ints(len(x),2,0,0,0,0,part)+struct.pack('>qd',step,t)
    body+=ints(1,1,1,1,0,386,0,0,0,0,0,0)
    if version==21:
        body+=ints(0)  # pull history flags
    data=body+tensor(box)+tensor(x)+tensor(v)+ints(len(files or {}))
    for name,payload in (files or {}).items():
        data+=string(name)+ints(0,len(payload),len(payload),*hashlib.md5(payload).digest())
    if version==21:
        data+=ints(0)  # empty MD module tree
    return data+ints(171819)
