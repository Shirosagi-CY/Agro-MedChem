"""Optional non-restartable P2.8.1 display trajectories. gmx trjconv + gmx dump, no integrator."""
from pathlib import Path
import argparse,sys,os,subprocess,tempfile,shutil
import numpy as np
import prep281 as p,native272 as native
from mw import save,require,sha,table
from poses import csvrows

N=p.g.N
SCHEMA='agro-281-display-1'


def pdb(rows,x):
    out=['REMARK   SYNTHETIC PREVIEW ONLY  ANGSTROM  FIRST DISPLAY FRAME']
    for i,(r,v) in enumerate(zip(rows,x),1):
        record='HETATM' if r['chain']=='L' else 'ATOM  '
        at=r['atom']
        if len(r['element'])==1 and len(at)<4:
            at=' '+at
        s='%s%5d %-4s %3s %s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s'%(record,i,at,r['residue'],
            r['chain'],int(r['resid']),*v,1.,0.,r['element'].upper())
        require(len(s)==78 and s[12:16].strip()==r['atom'],'PDB name or coordinate overflow')
        out.append(s)
    return '\n'.join(out+['END',''])


def convert(tmp,tools,fp,labels,chunk):
    with (tmp/'input.g96').open('w',encoding='ascii',newline='\n') as f:
        f.write('TITLE\nSYNTHETIC SOLUTE ONLY\nEND\n')
        for ix,x,box in chunk:
            f.write('TIMESTEP\n%15d%15.6f\nEND\nPOSITION\n'%(ix['step'],ix['time_ps']))
            f.writelines(l+'%15.9f%15.9f%15.9f\n'%tuple(v) for l,v in zip(labels,x/10))
            cell=box/10 if box is not None else np.zeros((3,3))
            f.write('END\nBOX\n'+''.join('%15.9f'%v for v in cell.ravel()[[0,4,8,1,2,3,5,6,7]])+'\nEND\n')
    r=subprocess.run([str(tools[0]),'trjconv','-f','input.g96','-o','chunk.xtc','-ndec','3'],cwd=str(tmp),
        env=dict(os.environ,GMXLIB=str(tools[1]),LC_ALL='C',GMX_NO_QUOTES='1'),capture_output=True,
        input=b'0\n',timeout=180,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
    require(r.returncode==0,'trjconv failed '+r.stderr.decode('utf8','replace')[-300:])
    peak=0.
    stream=native.trajectory(tools,tmp/'chunk.xtc',N)
    for ix,x,box in chunk:
        step,t,xyz,got=next(stream)
        err=float(np.max(abs(x-xyz*10)))
        require(step==ix['step'] and abs(t-ix['time_ps'])<.001 and err<.0052 and
                np.max(abs(got*10-(box if box is not None else 0)))<.0008,
                'XTC step, order, box or compression mismatch '+str(step))
        peak=max(peak,err)
    require(next(stream,None) is None,'Extra display frame')
    with (tmp/'chunk.xtc').open('rb') as block:
        shutil.copyfileobj(block,fp)
    (tmp/'chunk.xtc').unlink()
    return peak


def export(a):
    p.fresh(a.out,a.check)
    checksum=sha(a.check/'manifest.json')
    info=p.verify(a.check,deep=False)
    require(a.member in info['members'] and a.every>=1,'Check selected member or interval')
    tools=p.w.prepare.tools(a)
    choices=a.view or ['whole',*info['fits']]
    require(len(choices)==len(set(choices)) and set(choices)<=set(['whole','centered',*info['fits']]),
            'Unknown or repeated fit')
    folder=a.check/a.member
    q=info['members'][a.member]
    final=q['count']
    first=a.first
    last=a.last if a.last is not None else final
    require(1<=first<=last<=final,'Check positive, one-based frame range')
    selected=set(range(first,last+1,a.every))|{last}
    if q['recovery']:
        k=(q['recovery']['checkpoint_step']-info['clock']['initial_step'])//info['clock']['intervals_steps']['nstxout-compressed']
        selected.update(i for i in (k-1,k,k+1) if first<=i<=last)
    rows=csvrows(folder/'solute.csv')
    labels=['%5d %-5s %-5s%7d'%(int(r['resid']),r['residue'],r['atom'],int(r['system_row'])) for r in rows]
    require(all(len(s)==24 for s in labels),'Unrepresentable G96 label')
    with tempfile.TemporaryDirectory(dir=str(a.out.parent),prefix='view281_') as work:
        tmp=Path(work)
        dst=tmp/'result'
        dst.mkdir()
        shutil.copyfile(folder/'solute.ndx',dst/'solute.ndx')
        shutil.copyfile(folder/'solute.csv',dst/'solute.csv')
        shutil.copyfile(folder/'atoms.csv',dst/'atoms.csv')
        index=[]
        cache=[]
        peaks={k:0. for k in choices}
        for ix,x,cell,m in p.decoded(a.check,info,a.member):
            if ix['row'] not in selected:
                continue
            index.append(ix)
            cache.append((ix,x,cell,m))
            if len(cache)==32 or ix['row']==last:
                for key in choices:
                    frames=[(row,*p.views(v,box,mat,info['fits'],key)) for row,v,box,mat in cache]
                    if len(index)==len(cache):
                        save(dst/(key+'.pdb'),pdb(rows,frames[0][1]))
                    with (dst/(key+'.xtc')).open('ab') as fp:
                        peaks[key]=max(peaks[key],convert(tmp,tools,fp,labels,frames))
                cache=[]
            if ix['row']==last:
                break
        require(len(index)==len(selected) and not cache,'Missing frames in selection')
        table(dst/'display.csv',index)
        require(p.seal(a.check)==info and sha(a.check/'manifest.json')==checksum,'Source changed during export')
        receipt=p.w.r.minimize.publish(dst,dict(schema=SCHEMA,**p.FLAGS,source=checksum,member=a.member,
            first=first,last=last,every=a.every,frame_count=len(index),views=choices,fit_reference=info['reference'],
            atom_count=N,xtc_precision_nm=.001,zero_box=[k for k in choices if k not in ('whole','centered')],
            max_abs_error_A=peaks,display_only=True,gmx_sha256=sha(Path(tools[0]))))
        require(p.seal(dst)==receipt,'Export verification failure')
        p.commit(dst,a.out)
    print(a.member,len(index),'display frames, SYNTHETIC ONLY',peaks)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    for key in ('check','out'):
        cli.add_argument('--'+key,required=True,type=Path)
    cli.add_argument('--member',required=True,choices=p.audit.NAMES)
    cli.add_argument('--view',action='append',choices=['whole','centered',*p.g.FITS])
    cli.add_argument('--every',type=int,default=100)
    cli.add_argument('--first',type=int,default=1)
    cli.add_argument('--last',type=int)
    cli.add_argument('--gmx')
    cli.add_argument('--gmxlib',type=Path)
    try:
        export(cli.parse_args())
    except Exception as ex:
        sys.exit('P2.8.1 display REVIEW '+str(ex))
