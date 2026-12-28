"""Decision rules for P2.6.3. No dependence on the name of a test scenario."""
import math
import numpy as np
from mw import require

LIMITS=dict(temp_K=2.,density1_pct=1.,density_pct=.5,pressure_floor_bar=5.,
    pressure_se_bar=5.,min_effective=5.,lag1_limit=.5,oscillation_pct=2.,
    warn_A=1.,pause_A=2.,hold_ps=20.,drift_A=.5)
THERM=('T_Protein_LIG_K','T_Water_and_ions_K','pressure_bar','density_kg_m3','volume_nm3',
       'potential_kJ_mol','posres_kJ_mol')
GEOM=('ligand_A','dock_A','all_H_A','com_A','pocket_A','backbone_A')
WINDOWS={'NVT':(50.,10.),'NPT1':(100.,20.),'NPT2':(100.,20.),'NPT3':(400.,50.),
         'NPT':(80.,10.)}


def limits(items):
    d=LIMITS.copy()
    seen=set()
    for item in items:
        k,sep,v=item.partition('=')
        require(sep and k in d and k not in seen,'Unknown or repeated threshold '+k)
        seen.add(k)
        d[k]=float(v)
    require(all(math.isfinite(x) and x>0 for x in d.values()) and
        d['warn_A']<d['pause_A'] and d['min_effective']>=2 and d['lag1_limit']<=1,
        'Check finite positive thresholds and ordering')
    return d


def series(rows,key):
    return np.array([r[key] for r in rows],dtype=float)


def sustained(rows,key,cut,period):
    start=None
    for r in rows:
        if r[key]<=cut:
            start=None
        elif start is None:
            start=r['time_ps']
        if start is not None and r['time_ps']-start>=period-1e-8:
            return dict(start_ps=start,detected_ps=r['time_ps'],value=r[key])
    return None


def estimate(values):
    """Diagnostic lag-one and initial-positive autocorrelation estimate, in block units."""
    x=np.asarray(values,dtype=float)
    dx=x-x.mean()
    den=np.dot(dx,dx)
    acf=np.correlate(dx,dx,'full')[len(x)-1:]/den if den>1.e-18 else np.zeros(len(x))
    g=1.
    for value in acf[1:]:
        if value<=0:
            break
        g+=2*float(value)
    n=len(x)
    sd=float(np.std(x,ddof=1))
    return dict(blocks=n,lag1=float(acf[1]),effective=n/g,se=sd/math.sqrt(n/g),
        raw_se=sd/math.sqrt(n),mean=float(x.mean()))


def trend(t,v):
    u=t-t.mean()
    return float(np.dot(u,v-v.mean())/np.dot(u,u)) if len(t)>1 else 0.


def summary(rows,key,edges):
    t=series(rows,'time_ps')
    x=series(rows,key)
    require(t.size>1 and np.isfinite(x).all() and (np.diff(t)>0).all(),'Incomplete series '+key)
    # Right-closed bins: exclude the initial left boundary and never count a junction twice.
    pick=(t>edges[0])&(t<=edges[-1])
    t,x=t[pick],x[pick]
    groups=[x[(t>lo)&(t<=hi)] for lo,hi in zip(edges,edges[1:])]
    require(all(len(g)>0 for g in groups),'Empty block '+key)
    b=np.array([np.mean(g) for g in groups])
    shift=float(np.mean(x[t>edges.mean()])-np.mean(x[t<=edges.mean()]))
    info=dict(mean=float(x.mean()),sd=float(x.std(ddof=1)),lo=float(x.min()),hi=float(x.max()),
        first=float(x[0]),last=float(x[-1]),change=shift,slope_per_ps=trend(t,x),samples=len(x),
        relative_pct=100*abs(shift)/max(abs(float(x.mean())),1.e-12),
        blocks=b.tolist(),block_sd=[float(g.std()) for g in groups])
    if len(b)%2==0:
        halves=np.split(b,2)
        info['difference_se']=float(np.sqrt(sum(np.var(q,ddof=1)/len(q) for q in halves)))
    return info


def directional(b):
    d=np.diff(b)
    return max(sum(d>0),sum(d<0))>=math.ceil(.8*len(d))


def decide(stage,energy,frames,cfg,lim,restricted=False):
    width,unit=WINDOWS[stage]
    end=energy[-1]['time_ps']
    final=stage in ('NPT3','NPT')
    available=cfg[stage]['duration_ps']-(20 if stage=='NPT' else 100 if final else 0)
    report=dict(status='PASS',reasons=[],warnings=[],suggest_ps=0,metrics={},pressure={},
                window_start_ps=end-width,window_end_ps=end,block_ps=unit,synthetic=True,
                equilibrium_confirmed=False)
    reasons=report['reasons']
    warnings=report['warnings']
    review=[]
    if restricted and final:
        review.append('RESTRAINED_FINAL_STAGE')
    hold=lim['hold_ps']
    for threshold,label in [('warn_A','warning'),('pause_A','pause')]:
        record=sustained(frames,'ligand_A',lim[threshold],hold)
        if record:
            report[label]=record
            (warnings if label=='warning' else review).append('LIGAND_RMSD_'+label.upper())
    if available+1e-8<width or not frames or min(frames[0]['time_ps']-cfg['common']['trajectory_ps'],
            energy[0]['time_ps']-cfg['common']['energy_ps'])>end-width+1e-7:
        reasons.append('INSUFFICIENT_WINDOW')
    else:
        edges=np.linspace(end-width,end,int(width/unit)+1)
        m=report['metrics']
        for key in THERM+GEOM:
            m[key]=summary(energy if key in THERM else frames,key,edges)
        temp=cfg['common']['temperature_K']
        for key in THERM[:2]:
            if abs(m[key]['mean']-temp)>lim['temp_K']:
                reasons.append(key+'_OFF_TARGET')
            if abs(m[key]['change'])>lim['temp_K']:
                reasons.append(key+'_DRIFT')
        if abs(m[THERM[0]]['mean']-m[THERM[1]]['mean'])>lim['temp_K']:
            reasons.append('TEMPERATURE_GROUP_SPLIT')
        press=m['pressure_bar']
        report['pressure'][str(int(unit))]=estimate(press['blocks'])
        if stage!='NVT':
            rho=m['density_kg_m3']
            vol=m['volume_nm3']
            tol=lim['density1_pct'] if stage=='NPT1' else lim['density_pct']
            if rho['relative_pct']>tol:
                reasons.append('DENSITY_DRIFT')
            if max(vol['block_sd'])/vol['mean']*100>lim['oscillation_pct']:
                reasons.append('VOLUME_OSCILLATION')
            if stage!='NPT1':
                if vol['relative_pct']>tol:
                    reasons.append('VOLUME_DRIFT')
                if any(q['relative_pct']>tol/2 and directional(q['blocks']) for q in (rho,vol)):
                    reasons.append('MONOTONIC_DENSITY_VOLUME')
                amps=press['block_sd']
                if amps[-1]>2*amps[0] and directional(amps):
                    reasons.append('GROWING_PRESSURE_OSCILLATION')
        if final:
            extra=summary(energy,'pressure_bar',np.linspace(end-width,end,2*int(width/unit)+1))
            report['pressure'][str(int(unit/2))]=estimate(extra['blocks'])
            se=max(v['se'] for v in report['pressure'].values())
            report['pressure_tolerance_bar']=max(lim['pressure_floor_bar'],2*se)
            if abs(press['mean']-cfg['common']['pressure_bar'])>report['pressure_tolerance_bar']:
                reasons.append('PRESSURE_OFFSET')
            if se>lim['pressure_se_bar']:
                reasons.append('PRESSURE_SE')
            if any(q['effective']<lim['min_effective'] or abs(q['lag1'])>=lim['lag1_limit']
                   for q in report['pressure'].values()):
                reasons.append('PRESSURE_CORRELATION')
            u=m['potential_kJ_mol']
            if abs(u['change'])>3*u['difference_se'] and directional(u['blocks']):
                reasons.append('POTENTIAL_TREND')
            for k in ('ligand_A','backbone_A'):
                if abs(m[k]['change'])>lim['drift_A']:
                    review.append(k+'_STRUCTURAL_DRIFT')
        window=[r for r in frames if r['time_ps']>end-width]
        report['contacts']={k:float(np.mean([r[k] for r in window])) for k in frames[0]
                             if k.endswith(('_contact','_hbond'))}
    reasons.extend(review)
    if review:
        report['status']='REVIEW'
    elif reasons:
        report.update(status='EXTEND',suggest_ps=50 if stage in ('NVT','NPT') else 200)
    return report
