"""Strict GROMACS 2020.6 energy and full-system trajectory import, without dynamics."""
import os,re,subprocess,tempfile
import numpy as np
import series263 as stream,structure263 as geom,rules263 as rules,static251 as chk
import checkpoint262 as cp,handoff262 as hand
from mw import require

COLUMNS={'Potential':('potential_kJ_mol','kJ/mol'),'Pressure':('pressure_bar','bar'),
    'Volume':('volume_nm3','nm^3'),'Density':('density_kg_m3','kg/m^3'),
    'T-Protein_LIG':('T_Protein_LIG_K','K'),'T-Water_and_ions':('T_Water_and_ions_K','K'),
    'Position Rest.':('posres_kJ_mol','kJ/mol')}


def records(tools,path,kind):
    """Stream dump output by frame. Keep diagnostics separate, including trailing errors."""
    require(kind in ('-e','-f'),'Unsupported observation')
    with tempfile.TemporaryFile() as log:
        p=subprocess.Popen([str(tools[0]),'dump',kind,str(path.resolve())],
            stdin=subprocess.DEVNULL,stdout=subprocess.PIPE,stderr=log,
            env=dict(os.environ,GMXLIB=str(tools[1]),LC_ALL='C',GMX_NO_QUOTES='1'),
            creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        try:
            buf=[]
            for b in p.stdout:
                if (b.lstrip().startswith(b'time:') if kind=='-e' else
                        b' frame ' in b and re.search(rb' frame\s+\d+:\s*$',b)):
                    if buf:
                        yield b''.join(buf).decode('utf8','replace').replace('\r','')
                    buf=[]
                if b.strip():
                    buf.append(b)
            if buf:
                yield b''.join(buf).decode('utf8','replace').replace('\r','')
            rc=p.wait(timeout=30)
            log.seek(0)
            err=log.read().decode('utf8','replace')
            require(rc==0 and not re.search('fatal error|incomplete|truncated|corrupt|magic number|warning',err,re.I),
                    'GROMACS refused or partially read '+path.name+' '+err[-450:])
        finally:
            if p.poll() is None:
                p.kill()
                p.wait()
            p.stdout.close()


def logcheck(text,first,last,dt):
    require(not re.search(r'(?i)fatal error|lincs warning|constraint error|settle (?:error|failure)|'
        r'could not be settled|not finite|\bnan\b|(?<!\w)[+-]?inf\b|SYNTHETIC|PREVIEW',text),
        'Failed or synthetic equilibrium log')
    rows=re.findall(r'(?m)^\s*Step\s+Time\s*\n\s*(\d+)\s+(\S+)',text)
    steps=[int(s) for s,t in rows]
    require(rows and steps[0]==first and steps[-1]==last and all(
        abs(float(t)-int(s)*dt)<1e-4 for s,t in rows) and
        all(a<b for a,b in zip(steps,steps[1:])) and re.search(r'Finished mdrun\b',text),
        'Incomplete or non-continuous equilibrium log')
    return len(rows)


def clock(step,t,prior,first,last,dt,stride):
    require(first<=step<=last and (step==first and prior is None or step==(first if prior is None else prior)+stride)
            and abs(t-step*dt)<=max(1e-5,5.1e-6*abs(t)) and abs(t-step*dt)<.5*dt,
            'Unexpected output time, duplicate, extra frame or gap at step '+str(step))


def energies(tools,f,cfg,phase,mass,cell):
    first,last,dt,stride,_=stream.grid(cfg,phase)
    rows=[]
    gen=records(tools,f,'-e')
    header=next(gen,'')
    units={}
    for name,(_,unit) in COLUMNS.items():
        hits=re.findall(r'(?m)^\s*\d+\s+'+re.escape(name)+r'\s+\(([^)]+)\)\s*$',header)
        if hits:
            require(hits==[unit],'Unexpected or ambiguous EDR unit '+name)
            units[name]=unit
    required=set(COLUMNS)
    restrained=any(cfg[phase][k]!='none' for k in ('protein','ligand'))
    if not restrained:
        required.remove('Position Rest.')
    if phase=='NVT':
        required-={'Volume','Density'}
    require(required<=set(units),'Missing EDR channels '+str(sorted(required-set(units))))
    fixed=float(np.linalg.det(cell))
    prior=None
    for data in gen:
        m=re.match(r'\s*time:\s*(\S+)\s+step:\s*(\d+)',data)
        require(m,'Malformed energy frame')
        step=int(m[2])
        clock(step,float(m[1]),prior,first,last,dt,stride)
        prior=step
        row=stream.clock(cfg,phase,step)
        for k in units:
            values=re.findall(r'(?m)^[ \t]*'+re.escape(k)+r'[ \t]+(\S+)',data)
            require(len(values)==1 and np.isfinite(float(values[0])),'Nonfinite or missing EDR value '+k)
            row[COLUMNS[k][0]]=float(values[0])
        if phase=='NVT':
            row.setdefault('volume_nm3',fixed)
            row.setdefault('density_kg_m3',mass*stream.DALTON/fixed)
            require(np.isclose(row['volume_nm3'],fixed,rtol=2e-5),'NVT volume changed')
        row.setdefault('posres_kJ_mol',0.)
        require((restrained or row['posres_kJ_mol']==0.) and row['volume_nm3']>0
            and min(row[k] for k in rules.THERM[:2])>0 and np.isclose(row['density_kg_m3']*row['volume_nm3'],
                mass*stream.DALTON,rtol=5.e-5),'EDR density, volume, restraint or temperature mismatch')
        if step>first:
            rows.append(row)
    require(rows and prior==last,'Missing final EDR record')
    return rows


def trajectory(tools,f,n):
    count=0
    for data in records(tools,f,'-f'):
        m=re.search(r' frame\s+(\d+):\s+natoms=\s*(\d+)\s+step=\s*(\d+)\s+time=\s*(\S+)\s+prec=\s*(\S+)',data)
        require(m and int(m[1])==count and int(m[2])==n and float(m[5])==1000.,
                'Invalid XTC frame order, precision or system size')
        count+=1
        yield int(m[3]),float(m[4]),chk.vectors(data,'x',n),chk.vectors(data,'box',3)
    require(count,'Missing XTC frames')


def match_xtc(x,box,state,tolerance=.0007):
    cp.compare(box,state[2],'trajectory box')
    delta=x-state[0]
    delta-=np.rint(delta@np.linalg.inv(box))@box
    require(np.max(abs(delta))<tolerance,'XTC coordinates differ from TPR/CPT beyond compression tolerance')


def observe(ctx,phase,folder,initial,final):
    cfg,c=ctx.cfg,ctx.c
    first,last,dt,_,stride=stream.grid(cfg,phase)
    log_count=logcheck((folder/'eq.log').read_text('utf8',errors='replace'),first,last,dt)
    energy=energies(ctx.tools,folder/'eq.edr',cfg,phase,c.mass_da,ctx.box)
    volume={r['step']:r['volume_nm3'] for r in energy}
    prior=None
    frames=[]
    for step,t,x,box in trajectory(ctx.tools,folder/'eq.xtc',len(c.ref)):
        clock(step,t,prior,first,last,dt,stride)
        prior=step
        hand.check_box(ctx,box,phase)
        if step==first:
            # The first NVT frame can move slightly when constraints are initialized.
            match_xtc(x,box,initial,.015 if phase=='NVT' else .0007)
            if phase=='NVT':
                geom.measure(c,c.ordered,x[:c.n]*10,box*10,x[c.n:c.n+c.k*c.nw:c.k]*10)
            continue
        require(np.isclose(volume[step],np.linalg.det(box),rtol=4e-5),'XTC and EDR volumes disagree')
        if step==last:
            match_xtc(x,box,final)
        water=x[c.n:c.n+c.k*c.nw:c.k]
        row=geom.measure(c,c.ordered,x[:c.n]*10,box*10,water*10)
        frames.append(dict(stream.clock(cfg,phase,step),**row))
    require(frames and prior==last,'Missing final XTC frame')
    verdict=rules.decide(phase,energy,frames,cfg,rules.LIMITS,
                         any(cfg[phase][k]!='none' for k in ('protein','ligand')))
    verdict.update(synthetic=ctx.synthetic,equilibrium_confirmed=False,log_records=log_count,
                   energy_records=len(energy),trajectory_records=len(frames))
    return energy,frames,verdict
