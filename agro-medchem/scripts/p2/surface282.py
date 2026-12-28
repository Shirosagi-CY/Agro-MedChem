"""Nonperiodic geometric SASA on verified P2.8.1 synthetic solute frames via gmx sasa."""
from pathlib import Path
import argparse,sys,os,tempfile,subprocess,math,shutil,re
import numpy as np
import prep281 as p,export281 as exp
from mw import require,sha,save,read,table
from poses import csvrows
SCHEMA='agro-282-surface-1'
RADII={'H':.12,'C':.17,'N':.155,'O':.152,'F':.147,'S':.18,'Cl':.175}
BASE=('complex_nm2','protein_bound_nm2','ligand_bound_nm2','pocket_bound_nm2',
      'protein_alone_nm2','ligand_alone_nm2')


def derive(values):
    total,bp,bl,pocket,sp,sl=values
    require(all(math.isfinite(v) and v>=0 for v in values) and sp>0 and sl>0 and
        abs(total-bp-bl)<=.003 and bp<=sp+.002 and bl<=sl+.002 and pocket<=bp+.002,
        'Invalid surface groups or areas')
    return dict(zip(BASE,values),ligand_buried_nm2=sl-bl,ligand_buried_pct=(1.-bl/sl)*100.,
                two_sided_nm2=sp+sl-total)


def write_frame(f,ix,x,box,labels):
    f.write('TIMESTEP\n%15d%15.6f\nEND\nPOSITION\n'%(ix['step'],ix['relative_ps']))
    f.writelines(l+'%15.9f%15.9f%15.9f\n'%tuple(v) for l,v in zip(labels,x/10))
    f.write('END\nBOX\n'+''.join('%15.9f'%v for v in (box/10).ravel()[[0,4,8,1,2,3,5,6,7]])+'\nEND\n')


def native(tmp,tools,trajectory,key,out,ndots,probe,times):
    args=['sasa','-s','solute.pdb','-n','solute.ndx','-f',trajectory,'-nopbc','-normpbc',
          '-surface',key,'-probe',str(probe),'-ndots',str(ndots),'-o',out]
    if key=='group "Protein_LIG"':
        args+=['-output','group "Protein"; group "LIG"; group "Pocket"']
    proc=subprocess.run([str(tools[0]),*args],cwd=str(tmp),stdin=subprocess.DEVNULL,capture_output=True,
         env=dict(os.environ,GMXLIB=str(tools[1]),LC_ALL='C',GMX_NO_QUOTES='1'),
         creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0),timeout=180+len(times)*6)
    text=proc.stderr.decode('utf8','replace')
    require(proc.returncode==0 and not re.search('fatal error|unknown radius|could not find|missing radii|truncated|incomplete frame',text,re.I),
            'SASA failed '+text[-600:])
    raw=(tmp/out).read_text('utf8')
    labels=re.findall(r'(?m)^@\s+s\d+\s+legend\s+"(.*?)"',raw)
    expected=['Total','Protein','LIG','Pocket'] if '-output' in args else ['Total']
    rows=np.array([v.split() for v in raw.splitlines() if v and v[0] not in ('@','#')],float)
    require(labels==expected and rows.shape==(len(times),len(labels)+1) and np.isfinite(rows).all()
        and np.allclose(rows[:,0],times,rtol=0,atol=.001),'Unexpected SASA group, frame count, units or time')
    return rows[:,1:],args


def measure(tmp,tools,out,trajectory,times,ndots,probe,tag):
    pieces=[]
    commands=[]
    for k in ('Protein_LIG','Protein','LIG'):
        fn=tag+'-'+k+'.xvg'
        print(out.name,tag,k,len(times),'SASA frames',flush=True)
        x,args=native(tmp,tools,trajectory,'group "'+k+'"',fn,ndots,probe,times)
        commands.append(args)
        shutil.copyfile(tmp/fn,out/fn)
        pieces.append(x)
    return [derive([float(u) for u in row]) for row in np.hstack(pieces)],commands


def member(a,doc,n,tools,out):
    d=a.source/n
    out.mkdir()
    rows=csvrows(d/'solute.csv')
    labels=['%5d %-5s %-5s%7d'%(int(r['resid']),r['residue'],r['atom'],int(r['system_row'])) for r in rows]
    require(set(r['element'] for r in rows)==set(RADII),'Unverified SASA element')
    samples=[]
    radius=[]
    with tempfile.TemporaryDirectory(prefix='sasa282_') as wd:
        tmp=Path(wd)
        shutil.copyfile(d/'solute.ndx',tmp/'solute.ndx')
        with np.load(d/'references.npz',allow_pickle=False) as f:
            save(tmp/'solute.pdb',exp.pdb(rows,f['production_A']))
        nframes=doc['clock']['xtc_intervals']//a.stride
        require(nframes>0,'No SASA samples in range')
        picks={0,nframes//2,nframes-1}
        require(shutil.disk_usage(tmp).free>nframes*550000+256*1024**2,'Insufficient temporary space')
        with (tmp/'frames.g96').open('w',encoding='ascii',newline='\n') as f, (tmp/'test.g96').open('w',encoding='ascii',newline='\n') as small:
            for fp in (f,small):
                fp.write('TITLE\nSYNTHETIC 3ABV SOLUTE ONLY\nEND\n')
            for ix,x,box,m in p.decoded(a.source,doc,n):
                if ix['row']%a.stride:
                    continue
                if len(samples) in picks:
                    write_frame(small,ix,x,box,labels)
                write_frame(f,ix,x,box,labels)
                samples.append(ix)
        require(len(samples)==nframes,'Sample clock mismatch')
        times=[v['relative_ps'] for v in samples]
        stamps=[times[i] for i in sorted(picks)]
        # Confirm actual gmx radii using isolated atom areas, including every F and Cl.
        ids=sorted({next(i for i,r in enumerate(rows) if r['element']==el) for el in RADII}|
            {i for i,r in enumerate(rows) if r['element'] in ('Cl','F')})
        for i in ids:
            element=rows[i]['element']
            areas,_=native(tmp,tools,'test.g96','atomnr '+str(i+1),'atom%d.xvg'%i,a.ndots,a.probe_nm,stamps)
            expect=4*math.pi*(RADII[element]+a.probe_nm)**2
            require(np.max(abs(areas-expect))<.0011,'Unverified radius '+rows[i]['atom'])
            radius.append(dict(system_row=i+1,atom=rows[i]['atom'],element=element,radius_nm=RADII[element],
                analytic_nm2=expect,gmx_nm2=float(areas[0,0])))
        table(out/'radii.csv',radius)
        calc,commands=measure(tmp,tools,out,'frames.g96',times,a.ndots,a.probe_nm,'area')
        table(out/'sasa.csv',[dict(ix,**v) for ix,v in zip(samples,calc)])
        checks=[]
        for dots in sorted({24,240,960,a.ndots}):
            if dots==a.ndots:
                part=[calc[i] for i in sorted(picks)]
            else:
                part,cmd=measure(tmp,tools,out,'test.g96',stamps,dots,a.probe_nm,'dots'+str(dots))
                commands.extend(cmd)
            checks.extend(dict(relative_ps=t,ndots=dots,**v) for t,v in zip(stamps,part))
        table(out/'resolution.csv',checks)
    save(out/'commands.json',commands)
    return dict(task=doc['members'][n]['task'],count=nframes,first_ps=times[0],last_ps=times[-1],
            checked_atoms=len(radius),solute_atoms=len(rows),periodic=False,explicit_water=False)


def verify(root):
    s=p.seal(root)
    require(s['schema']==SCHEMA and all(s[k]==v for k,v in p.FLAGS.items()) and s['members'] and
        set(s['members'])<=set(p.audit.NAMES) and s['stride']>=1,'Invalid SASA archive')
    for n,q in s['members'].items():
        rows=csvrows(root/n/'sasa.csv')
        require(len(rows)==q['count'] and q['checked_atoms']==10 and not q['periodic'],'Bad SASA evidence')
        require(float(rows[0]['relative_ps'])==q['first_ps'] and float(rows[-1]['relative_ps'])==q['last_ps'],
                'Changed SASA time window')
        raw=[]
        for key in ('Protein_LIG','Protein','LIG'):
            lines=(root/n/('area-'+key+'.xvg')).read_text('utf8').splitlines()
            data=np.array([r.split() for r in lines if r and r[0] not in ('#','@')],float)
            require(data.shape==(len(rows),5 if key=='Protein_LIG' else 2) and
                    np.allclose(data[:,0],[float(r['relative_ps']) for r in rows],rtol=0,atol=.001),
                    'SASA XVG series mismatch')
            raw.append(data[:,1:])
        require(np.array_equal(np.hstack(raw),[[float(v[k]) for k in BASE] for v in rows]),'Changed SASA areas')
        for i,r in enumerate(rows,1):
            require(int(r['row'])==i*s['stride'] and abs(float(r['relative_ps'])-i*s['interval_ps'])<1e-6 and
                all(abs(float(r[k])-v)<1e-7 for k,v in derive([float(r[key]) for key in BASE]).items()),
                'Bad SASA values or time grid')
    return s


def run(a):
    if a.action=='verify':
        return verify(a.check)
    p.fresh(a.out,a.source)
    digest=sha(a.source/'manifest.json')
    doc=p.verify(a.source)
    tools=p.w.prepare.tools(a)
    dt=doc['clock']['dt_ps']*doc['clock']['intervals_steps']['nstxout-compressed']
    a.stride=round(a.interval_ps/dt)
    require(a.stride>=1 and abs(a.stride*dt-a.interval_ps)<1e-6 and .01<=a.probe_nm<=.4 and 12<=a.ndots<=4000,
            'Invalid SASA stride, radius or resolution')
    with tempfile.TemporaryDirectory(dir=str(a.out.parent),prefix='surface282_') as wd:
        root=Path(wd)/'out'
        root.mkdir()
        result={n:member(a,doc,n,tools,root/n) for n in doc['members']}
        require(p.seal(a.source)==doc and sha(a.source/'manifest.json')==digest,'Source changed')
        meta=p.w.r.minimize.publish(root,dict(schema=SCHEMA,**p.FLAGS,source=digest,ndots=a.ndots,
              stride=a.stride,probe_nm=a.probe_nm,interval_ps=a.interval_ps,members=result,
              gmx_sha256=sha(Path(tools[0])),radii_sha256=sha(Path(tools[1])/'vdwradii.dat')))
        require(verify(root)==meta,'Invalid SASA result')
        p.commit(root,a.out)
    return meta


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    sub=cli.add_subparsers(dest='action',required=True)
    sub.add_parser('verify').add_argument('--check',required=True,type=Path)
    arg=sub.add_parser('preview')
    arg.add_argument('--source',required=True,type=Path)
    arg.add_argument('--out',required=True,type=Path)
    arg.add_argument('--interval-ps',type=float,default=100)
    arg.add_argument('--probe-nm',type=float,default=.14)
    arg.add_argument('--ndots',type=int,default=240)
    arg.add_argument('--gmx')
    arg.add_argument('--gmxlib',type=Path)
    try:
        print('SYNTHETIC',run(cli.parse_args())['members'])
    except Exception as exc:
        sys.exit('P2.8.2 SASA REVIEW '+str(exc))
