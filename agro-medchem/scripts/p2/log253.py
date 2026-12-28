"""Steepest descent (-v). Keep raw CR trial delimiters, compare two independent outputs."""
import math
import re
from mw import require

NUMBER=r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?'
STEP=re.compile(r'Step=\s*(\d+),\s*Dmax=\s*('+NUMBER+r')\s*nm,\s*Epot=\s*('+NUMBER+
                r')\s+Fmax=\s*('+NUMBER+r'),\s*atom=\s*(\d+)[ \t]*(\r\n|\n|\r)')
TAIL=re.compile(r'Potential Energy\s*=\s*('+NUMBER+r')\s+Maximum force\s*=\s*('+NUMBER+
                r')\s+on atom\s+(\d+)\s+Norm of force\s*=\s*('+NUMBER+r')(?=\s|$)')
STOP=re.compile(r'Steepest Descents\s+(?:(converged to|did not converge to) Fmax < ('+NUMBER+
                r') in (\d+) steps\.?|converged to machine precision in (\d+) steps,\s*'
                r'but did not reach the requested Fmax < ('+NUMBER+r')\.)\s*')
BAD=r'(?i)\b(?:nan|inf(?:inity)?)\b|fatal error|segmentation fault|LINCS WARNING|(?:could not|cannot|can not) be settled|SETTLE (?:failure|error|failed)|constraint error|received the (?:TERM|INT) signal'


def summary(text):
    require(not re.search(BAD,text),'Nonfinite value, constraint failure or abort in log')
    hits=list(STOP.finditer(text))
    require(len(hits)==1 and len(TAIL.findall(text))==1,'Missing or repeated final energy/termination record')
    m=hits[0]
    end=TAIL.match(text,m.end())
    require(end,'Final energy block out of order')
    reason='MACHINE_PRECISION' if m[4] else 'TARGET' if m[1]=='converged to' else 'NOT_CONVERGED'
    return dict(reason=reason,tolerance=float(m[2] or m[5]),evaluations=int(m[3] or m[4]),
                final_kJ_mol=float(end[1]),fmax=float(end[2]),atom=int(end[3]),force_norm=float(end[4]))


def components(log):
    # GROMACS writes a right-aligned header and value per 15-character field.
    tables=[]
    for block in re.split(r'Energies \(kJ/mol\):?[ \t]*[\r\n]+',log)[1:]:
        lines=block.splitlines()
        terms={}
        for i in range(0,len(lines)-1,2):
            header=lines[i].rstrip()
            values=lines[i+1].split()
            if not header or not values or not all(re.fullmatch(NUMBER,v) for v in values):
                break
            require(len(header)==15*len(values),'Unrecognized energy column layout')
            for j,v in enumerate(values):
                key=header[j*15:j*15+15].strip()
                require(key and key not in terms and math.isfinite(float(v)),'Invalid energy column')
                terms[key]=float(v)
        require('Potential' in terms,'Missing Potential in energy table')
        tables.append(terms)
    return tables


def analyze(console,log,rc,cfg,size):
    require(type(rc) is int and rc==0,'Unsuccessful engine exit')
    result=summary(log)
    require(result==summary(console),'Disagreement between log and console')
    n=result['evaluations']
    require(1<=n<=cfg['nsteps']+1 and
            math.isclose(result['tolerance'],cfg['emtol'],rel_tol=5.1e-6),'Wrong step count or tolerance')
    require(all(math.isfinite(result[k]) for k in ('force_norm','fmax','final_kJ_mol')) and
            0<=result['force_norm']<=result['fmax'] and 1<=result['atom']<=size,'Invalid force summary')
    rows=[]
    accepted=None
    errors=set()
    for m in STEP.finditer(console):
        i=int(m[1])
        d,e,f=map(float,m.group(2,3,4))
        atom=int(m[5])
        ok=m[6]!='\r'
        require(i==len(rows) and 1<=atom<=size and all(map(math.isfinite,(d,e,f))) and d>0 and f>=0,
                'Invalid or missing trial step')
        require(i or ok,'First step rejected')
        row=dict(step=i,accepted=ok,dmax_nm=d,potential_kJ_mol=e,fmax=f,system_row=atom)
        if accepted is not None:
            prev=accepted['potential_kJ_mol']
            if (ok and e>prev) or (not ok and e<prev):
                errors.add('INCONSISTENT_TRIAL_ENERGY')
            if accepted['fmax']<cfg['emtol']*(1-5.1e-6):
                errors.add('CONTINUED_AFTER_TARGET')
        if ok:
            accepted=row
        rows.append(row)
    require(len(rows)==n==len(re.findall(r'\bStep=\s*',console)) and
            m.end()<=STOP.search(console).start(),'Incomplete or concatenated trial history')
    initial=rows[0]['potential_kJ_mol']
    final=result['final_kJ_mol']
    near=lambda a,b:math.isclose(a,b,rel_tol=5.1e-6,abs_tol=1e-10)
    if not near(accepted['potential_kJ_mol'],final) or (final>initial and not near(initial,final)):
        errors.add('POTENTIAL_MISMATCH_OR_INCREASE')
    if not near(accepted['fmax'],result['fmax']) or accepted['system_row']!=result['atom']:
        errors.add('FINAL_FORCE_MISMATCH')
    if result['reason']!='TARGET':
        errors.add(result['reason'])
    if result['fmax']>=cfg['emtol']:
        errors.add('FMAX_NOT_BELOW_TARGET')
    if result['reason']=='TARGET' and not rows[-1]['accepted']:
        errors.add('TARGET_ON_REJECTED_TRIAL')
    tables=components(log)
    require(tables and near(tables[0]['Potential'],initial) and near(tables[-1]['Potential'],final)
            and tables[0].keys()==tables[-1].keys(),'Energy terms missing or inconsistent with summary')
    terms=[dict(term=k,start_kJ_mol=v,end_kJ_mol=tables[-1][k],
                change_kJ_mol=tables[-1][k]-v) for k,v in tables[0].items()]
    result.update(initial_kJ_mol=initial,delta_kJ_mol=final-initial,accepted_step=accepted['step'],
        rejected=sum(not t['accepted'] for t in rows),initial_fmax=rows[0]['fmax'],
        warnings=sorted(errors),meets_criterion=not errors)
    return result,rows,terms
