"""Read-only GROMACS/CUDA inventory and resource policy. No kernel launches."""
import csv, ctypes as C, hashlib, json, math, os, re, shutil, subprocess, sys, tempfile, uuid
from pathlib import Path


def check(ok,message):
    if not ok:
        raise ValueError(message)


def digest(path):
    h=hashlib.sha256()
    with open(path,'rb') as handle:
        for b in iter(lambda:handle.read(1048576),b''):
            h.update(b)
    return h.hexdigest()


def run(cmd,wd=None,timeout=30):
    proc=subprocess.run(list(map(str,cmd)),cwd=wd,stdin=subprocess.DEVNULL,stdout=subprocess.PIPE,
                        stderr=subprocess.STDOUT,timeout=timeout)
    data=proc.stdout.decode('utf8','replace').replace('\r','')
    check(proc.returncode==0,'Exit '+str(proc.returncode)+' '+data[-350:])
    return data


def uid(s):
    return hashlib.sha256(s.strip().lower().encode()).hexdigest()[:16]


def inventory():
    fields='index,name,uuid,compute_cap,driver_version,memory.total,memory.free'
    raw=run(['nvidia-smi','--query-gpu='+fields,'--format=csv,noheader,nounits'])
    rows=[]
    for row in csv.reader(raw.splitlines(),skipinitialspace=True):
        if not row:
            continue
        i,name,ident,cc,driver,total,free=row
        rows.append(dict(physical_index=int(i),name=name,device_key=uid(ident),sm=int(cc.replace('.','')),
                         driver=driver,total_MiB=int(total),free_MiB=int(free)))
    return rows


def driver(index,binary,util,targets):
    # Run only in a child process. Never launch an entry or change the user's GPU settings.
    lib=C.WinDLL('nvcuda.dll') if os.name=='nt' else C.CDLL('libcuda.so.1')
    def call(name,*args):
        code=getattr(lib,name)(*args)
        check(code==0,name+' failed '+str(code))
    call('cuInit',0)
    count,dev,major,minor=(C.c_int() for _ in range(4))
    call('cuDeviceGetCount',C.byref(count))
    check(0<=index<count.value,'Invalid CUDA logical device ID')
    call('cuDeviceGet',C.byref(dev),index)
    call('cuDeviceGetAttribute',C.byref(major),75,dev)
    call('cuDeviceGetAttribute',C.byref(minor),76,dev)
    buf=C.create_string_buffer(16)
    call('cuDeviceGetUuid',buf,dev)
    sm=major.value*10+minor.value
    facts=dict(logical_id=index,visible_devices=count.value,sm=sm,device_key=uid('GPU-'+str(uuid.UUID(bytes=buf.raw))))
    if not targets:
        return facts
    compatible=[n for n in targets if n<=sm]
    check(compatible,'No applicable PTX')
    target=max(compatible)
    with tempfile.TemporaryDirectory(prefix='agro_ptx_') as d:
        run([util,'-xptx','sm_'+str(target),binary],d,90)
        files=sorted(Path(d).glob('*.ptx'))
        check(files,'No extracted PTX')
        ctx=C.c_void_p()
        call('cuDevicePrimaryCtxRetain',C.byref(ctx),dev)
        details=dict(target=target,extracted=len(files),loaded=0,entries=0,errors=[])
        try:
            call('cuCtxSetCurrent',ctx)
            for f in files:
                try:
                    raw=f.read_bytes()
                    check(re.search(rb'\.target\s+sm_'+str(target).encode()+rb'\b',raw),'Unexpected target')
                    module=C.c_void_p()
                    call('cuModuleLoadData',C.byref(module),C.c_char_p(raw))
                    try:
                        for name in re.findall(rb'\.entry\s+([\w$]+)',raw):
                            fun=C.c_void_p()
                            call('cuModuleGetFunction',C.byref(fun),module,C.c_char_p(name))
                            details['entries']+=1
                        details['loaded']+=1
                    finally:
                        call('cuModuleUnload',module)
                except Exception as err:
                    details['errors'].append(dict(file=f.name,error=str(err)))
        finally:
            call('cuCtxSetCurrent',C.c_void_p())
            call('cuDevicePrimaryCtxRelease_v2' if hasattr(lib,'cuDevicePrimaryCtxRelease_v2')
                 else 'cuDevicePrimaryCtxRelease',dev)
        facts['ptx_test']=details
    return facts


def detect(a):
    exe=a.gmx or shutil.which('gmx') or shutil.which('gmx_mpi') or 'gmx'
    gmx=Path(shutil.which(str(exe)) or exe).resolve(strict=True)
    raw=run([gmx,'--version'])
    def value(key):
        m=re.search('^'+re.escape(key)+r':[ \t]*(.*)$',raw,re.M)
        return m[1].strip() if m else ''
    flags=value('CUDA compiler flags')
    build=dict(path=str(gmx),sha256=digest(gmx),version=value('GROMACS version'),cuda_runtime=value('CUDA runtime'),
        gpu=value('GPU support'),cuda_driver=value('CUDA driver'),precision=value('Precision'),
        mpi=value('MPI library'),openmp=value('OpenMP support'),declared_ptx=sorted(set(map(int,re.findall('code=compute_([0-9]+)',flags)))),
        declared_native=sorted(set(map(int,re.findall('code=sm_([0-9]+)',flags)))),
        local_cufft={p.name:digest(p) for p in gmx.parent.glob('cufft*.dll')})
    check(build['version'],'Unknown GROMACS version')
    cpus=os.cpu_count() or 1
    physical=None
    try:
        import psutil
        physical=psutil.cpu_count(logical=False)
        cpus=len(psutil.Process().cpu_affinity())
    except (ImportError,AttributeError,OSError):
        if hasattr(os,'sched_getaffinity'):
            cpus=len(os.sched_getaffinity(0))
    env={k:os.environ[k] for k in ['CUDA_VISIBLE_DEVICES','CUDA_DISABLE_PTX_JIT','CUDA_FORCE_PTX_JIT',
          'CUDA_DISABLE_JIT','CUDA_FORCE_JIT','GMX_GPU_ID','GMX_GPUTASKS','OMP_NUM_THREADS','GMX_DISABLE_GPU_DETECTION']
          if k in os.environ}
    if 'CUDA_VISIBLE_DEVICES' in env:
        env['CUDA_VISIBLE_DEVICES']=re.sub(r'GPU-[\da-fA-F-]+','GPU-<masked>',env['CUDA_VISIBLE_DEVICES'])
    result=dict(gmx=build,environment=env,physical_cores=physical,available_threads=cpus,
                devices=[],driver={},binary={},diagnostics=[],kernels_launched=False,mdrun=False,
                runtime_verified=False,benchmark=False)
    if a.gpu_mode=='cpu':
        check(not a.probe_ptx,'CPU mode does not perform a CUDA test')
        return result
    try:
        result['devices']=inventory()
    except Exception as e:
        result['diagnostics'].append('nvidia-smi '+str(e))
    targets=[]
    tool=shutil.which(str(a.cuobjdump or 'cuobjdump'))
    if tool:
        try:
            tool=str(Path(tool).resolve())
            counts={}
            for k,arg,ext in [('ptx','-lptx','ptx'),('native','-lelf','cubin')]:
                s=run([tool,arg,gmx])
                ids=re.findall(r'\.sm_([0-9]+)\.'+ext+r'\b',s)
                counts[k]={v:ids.count(v) for v in sorted(set(ids),key=int)}
            result['binary']=dict(counts,tool_sha256=digest(tool))
            targets=list(map(int,counts['ptx']))
        except Exception as e:
            result['diagnostics'].append('cuobjdump '+str(e))
    else:
        result['diagnostics'].append('cuobjdump unavailable. Declared targets alone are inconclusive.')
    try:
        args=[sys.executable,'-B','-X','utf8',Path(__file__).resolve(),a.gpu_id,gmx,tool or '-']
        result['driver']=json.loads(run(args+(targets if a.probe_ptx else []),timeout=240))
    except Exception as e:
        result['diagnostics'].append('CUDA '+str(e))
    check(digest(gmx)==build['sha256'],'GROMACS changed during detection')
    return result


def plan(a,d,folder,work):
    g=d['gmx']
    maximum=re.search(r'MAX_THREADS\s*=\s*(\d+)',g['openmp'])
    cap=min(d['available_threads'],int(maximum[1]) if maximum else d['available_threads'])
    if 'enabled' not in g['openmp'].lower():
        cap=1
    threads=a.threads if a.threads is not None else min(8,cap,d['physical_cores'] or cap)
    check(1<=threads<=cap,'OpenMP thread count unavailable')
    check(0<=a.gpu_id and 1<=a.cpt_min<=120 and (a.maxh is None or 0<a.maxh<=8760),'Invalid device or checkpoint limits')
    check(not a.allow_cpu_fallback or a.gpu_mode=='gpu-preferred','Fallback only applies to gpu-preferred')
    env=d['environment']
    reasons=[]
    if 'OMP_NUM_THREADS' in env and env['OMP_NUM_THREADS']!=str(threads):
        reasons.append('OMP_NUM_THREADS_CONFLICT')
    if any(k in env for k in ('GMX_GPU_ID','GMX_GPUTASKS')):
        reasons.append('GMX_DEVICE_OVERRIDE')
    if g['mpi']!='thread_mpi':
        reasons.append('REVIEW_EXTERNAL_MPI')
    if not re.match(r'^2020\.6(?:-|$)',g['version']) or g['precision']!='single':
        reasons.append('REVIEW_GROMACS_BUILD')
    free=shutil.disk_usage(folder).free
    # Estimate retained output on this volume using full float coordinates plus headroom.
    size=sum(12*n*frames for n,frames in work)
    budget=math.ceil(1.3*size)+2*1024**3 if size else 0
    if free<budget:
        reasons.append('INSUFFICIENT_DISK_BUDGET')
    driver=d['driver']
    dev=next((r for r in d['devices'] if r['device_key']==driver.get('device_key') and r['sm']==driver.get('sm')),None)
    sm=str(driver.get('sm'))
    binary=d['binary']
    test=driver.get('ptx_test',{})
    native=sm in binary.get('native',{})
    jit=bool(test and not test['errors'] and test['loaded']==test['extracted']==binary.get('ptx',{}).get(str(test['target']))
             and test['entries']>0)
    blocked=any(env.get(k)=='1' for k in ['CUDA_DISABLE_PTX_JIT','CUDA_DISABLE_JIT'])
    forced=any(env.get(k)=='1' for k in ['CUDA_FORCE_PTX_JIT','CUDA_FORCE_JIT'])
    check(a.min_free_mib>=0,'Invalid GPU memory reserve')
    gpu=False
    if a.gpu_mode=='cpu':
        evidence='CPU_REQUESTED'
    elif (g['gpu']!='CUDA' or not dev or 'GMX_DISABLE_GPU_DETECTION' in env or
          driver.get('logical_id')!=a.gpu_id or a.gpu_id>9):
        evidence='DEVICE_OR_BUILD_UNAVAILABLE'
    elif dev['free_MiB']<a.min_free_mib:
        evidence='LOW_FREE_GPU_MEMORY'
    elif native and not forced:
        evidence='NATIVE_PRESENT_RUNTIME_UNVERIFIED'
        gpu=True
    elif jit and not blocked:
        evidence='PTX_JIT_CHECKED_RUNTIME_UNVERIFIED'
        gpu=True
    else:
        evidence='JIT_DISABLED' if blocked else 'JIT_FAILED' if test else 'GPU_UNVERIFIED'
    fallback=not gpu and a.allow_cpu_fallback
    if not gpu and not fallback and a.gpu_mode!='cpu':
        reasons.append(evidence)
    if (fallback or a.gpu_mode=='cpu') and a.pme=='gpu':
        reasons.append('PME_GPU_REQUEST_CONFLICT')
    args=['-ntmpi','1','-ntomp',str(threads),'-pin','auto','-nb','gpu' if gpu else 'cpu',
          '-pme','gpu' if gpu and a.pme=='gpu' else 'cpu',
          '-bonded','auto' if gpu else 'cpu','-update','cpu','-cpt',str(a.cpt_min)]
    if gpu:
        args+=['-gpu_id',str(a.gpu_id)]
    if a.maxh is not None:
        args+=['-maxh',str(a.maxh)]
    return dict(policy=a.gpu_mode,min_free_MiB=a.min_free_mib,gpu_evidence=evidence,native_exact=native,jit_verified=jit,
                cpu_fallback=fallback,threads=threads,serial=True,parallel_members=1,replicates=1,
                estimated_bytes=budget,free_bytes=free,blockers=reasons,
                recommendation='HOLD' if reasons else 'GPU_CANDIDATE' if gpu else 'CPU_CANDIDATE',
                proposed_options=[] if reasons else args,requires_runtime_validation=True,queued=False,executed=False)


def options(p):
    p.add_argument('--gmx')
    p.add_argument('--gpu-mode',choices=['gpu-preferred','gpu-required','cpu'],default='gpu-preferred')
    p.add_argument('--allow-cpu-fallback',action='store_true')
    p.add_argument('--gpu-id',type=int,default=0)
    p.add_argument('--probe-ptx',action='store_true')
    p.add_argument('--cuobjdump')
    p.add_argument('--threads',type=int)
    p.add_argument('--min-free-mib',type=int,default=2048)
    p.add_argument('--pme',choices=['auto','cpu','gpu'],default='auto')
    p.add_argument('--cpt-min',type=int,default=10)
    p.add_argument('--maxh',type=float)


if __name__=='__main__':
    print(json.dumps(driver(int(sys.argv[1]),sys.argv[2],sys.argv[3],list(map(int,sys.argv[4:])))))
