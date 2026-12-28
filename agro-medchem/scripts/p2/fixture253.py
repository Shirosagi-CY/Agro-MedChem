"""Nonphysical test records for the preview queue. No engine invocation or TPR."""
import gzip
from mw import save

LABEL='SYNTHETIC P2.5.3 | NO ENGINE | NOT A PHYSICAL RESULT'
CASES=('success','precision','swap','truncated','inversion','energy-rise','step-limit','nan','wrong-row')


def energy_table(v,index,active):
    terms={'Bond':7000.,'Angle':9000.,'Proper Dih.':3500.,'Improper Dih.':600.,
           'LJ (SR)':90000.,'Coul. recip.':21000.}
    if active:
        terms['Position Rest.']=25.*index
    terms['Coulomb (SR)']=v-sum(terms.values())
    terms['Potential']=v
    out='   Energies (kJ/mol)\n'
    for start in range(0,len(terms),5):
        cols=list(terms)[start:start+5]
        out+=''.join(f'{k:>15}' for k in cols)+'\n'+''.join(f'{terms[k]:15.5e}' for k in cols)+'\n'
    return out+'\n'


def logs(cfg,atom,phase,case='success'):
    tol=cfg['emtol']
    n=min(7,cfg['nsteps']+1)
    if case=='step-limit':
        n=cfg['nsteps']+1
    e0=-1200000.+5000.*phase
    target=tol*(1.25 if case in ('precision','step-limit') else (.72,.68,.64)[phase-1])
    console=log=LABEL+'\n'
    for i in range(n):
        reject=i==2 and i<n-1
        v=e0-100*i
        if reject:
            v+=150.
        f=target if i==n-1 else tol*(2.+(n-i)/n)
        if case=='energy-rise' and i==n-1:
            v=e0+1000
        end='\r' if reject else '\n'
        console+=(f'Step={i:5d}, Dmax= {cfg["emstep"]:6.1e} nm, Epot= {v:12.5e} '
                  f'Fmax= {f:11.5e}, atom= {atom if i==n-1 else 538}{end}')
        if not reject and i in (0,1,n-1):
            log+=energy_table(v,i,cfg['protein']!='none' or cfg['ligand']!='none')
    msg=f'Steepest Descents converged to Fmax < {tol:g} in {n} steps'
    if case=='precision':
        msg=(f'Steepest Descents converged to machine precision in {n} steps,\n'
             f'but did not reach the requested Fmax < {tol:g}.')
    if case=='step-limit':
        msg=f'Steepest Descents did not converge to Fmax < {tol:g} in {n} steps.'
    tail=(f'\n{msg}\nPotential Energy  = {v:14.7e}\nMaximum force     = {f:14.7e} on atom {atom}\n'
          f'Norm of force     = {f/8:14.7e}\n')
    if case=='nan':
        tail=tail.replace(f'{v:14.7e}','nan')
    return console+tail,log+('' if case=='truncated' else tail)


def frame(c,prior,j,case):
    x=prior.copy()
    x[c.ids,0]+=.01
    if j==2:
        x[c.ids]+=c.box[2]
        x[c.ids[-1]]-=c.box[0]
    if case=='swap':
        x[[7575,7576]]=x[[7576,7575]]
    if case=='inversion':
        x[c.ids,2]=2*x[c.ids[12],2]-x[c.ids,2]
    lines=['TITLE',LABEL+' '+c.name+' EM'+str(j),'END','POSITION']
    for i,(g,v) in enumerate(zip(c.lines,x/10),1):
        row=i if not (case=='wrong-row' and i==7576) else 7577
        lines.append(f'{int(g[:5]):5} {g[5:10].strip():5} {g[10:15].strip():5}{row:7}'+
                     ''.join(f'{t:15.9f}' for t in v))
    vals=(c.box/10).ravel()[[0,4,8,1,2,3,5,6,7]]
    lines+=['END','BOX',''.join(f'{v:15.9f}' for v in vals),'END','']
    return '\n'.join(lines)


def example(c,prior,stage,cfg,case):
    j=int(stage[-1])
    atom=((7576,3836,7561) if c.name=='R-Pyd' else (7577,106321,538))[j-1]
    console,log=logs(cfg,atom,j,case)
    return console,log,frame(c,prior,j,case)


def emit(folder,data):
    con,log,xyz=data
    save(folder/'console.log',con)
    save(folder/'em.log',log)
    with (folder/'end.g96.gz').open('xb') as f:
        f.write(gzip.compress(xyz.encode('ascii'),compresslevel=3,mtime=0))
