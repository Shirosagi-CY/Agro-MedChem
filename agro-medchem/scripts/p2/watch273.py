"""P2.7.3 monitoring rules. No executable or process control."""
import re,math
import numpy as np
import rules263 as rules
from mw import require

LIMITS=dict(temperature_K=2.,density_pct=.5,volume_pct=.5,rmsd_A=2.,hold_ps=200.,
            pressure_spike_bar=1000.,disk_floor_GiB=2.,gpu_temp_C=85.,stall_s=180.)
ALARMS=[
 ('HOLD','CUDA',r'cuda error|cuda driver|illegal memory access|out of memory|no kernel image|device lost'),
 ('HOLD','IO',r'no space left|disk full|i/o error|cannot write|write failed'),
 ('FAILED','CONSTRAINT',r'lincs warning|settle (?:failure|error)|could not be settled|constraint error'),
 ('FAILED','NONFINITE',r'(?<!\w)(?:nan|[-+]?inf(?:inity)?)(?!\w)'),
 ('FAILED','FATAL',r'fatal error|segmentation fault|abnormal exit')]


def read_log(fragment,tail=''):
    """Consume only complete lines. Do not interpret a partial final number or message."""
    text=tail+fragment
    complete,sep,pending=text.rpartition('\n')
    alerts=[]
    for line in complete.splitlines():
        for scope,name,pattern in ALARMS:
            if re.search(pattern,line,re.I):
                alerts.append((scope,name,line))
                break
    return alerts,pending


def health(row,config,limits):
    if row['disk_free_GiB']<limits['disk_floor_GiB']:
        return 'DISK_LOW'
    if row['owner']!='TEST_WORKER':
        return 'OWNER_UNKNOWN'
    if row['gpu_id']!=config['gpu_id'] or row['device_key']!=config['device_key'] or row['pme']!=config['pme']:
        return 'ALLOCATION_MISMATCH'
    if config['gpu_id'] is not None:
        if row['gpu_free_MiB']<config['min_free_MiB']:
            return 'VRAM_LOW'
        if row['gpu_temp_C']>=limits['gpu_temp_C']:
            return 'GPU_TEMPERATURE'
    if row['no_progress_s']>=limits['stall_s']:
        return 'STALLED'
    return None


def event(step,kind,code,detail=''):
    return dict(step=int(step),level=kind,code=code,detail=detail)


def window(rows,base,temp,lim):
    def column(k):
        vals=np.array([r[k] for r in rows],float)
        require(np.isfinite(vals).all(),'Nonfinite monitor value '+k)
        return vals
    result={}
    flags=[]
    for k in rules.THERM[:-1]:
        v=column(k)
        result[k]=round(float(v.mean()),7)
        result[k+'_from_NPT']=round(result[k]-base[k],7)
        if k in ('volume_nm3','density_kg_m3'):
            half=len(v)//2
            drift=100*(v[half:].mean()-v[:half].mean())/v.mean()
            result[k+'_drift_pct']=round(float(drift),6)
            if abs(drift)>lim['volume_pct' if k=='volume_nm3' else 'density_pct']:
                flags.append(k+'_DRIFT')
        if k=='pressure_bar':
            blocks=np.array([q.mean() for q in np.array_split(v,10)])
            estimate=rules.estimate(blocks)
            result['pressure_se_bar']=round(estimate['se'],6)
            result['pressure_effective_blocks']=round(estimate['effective'],4)
            if abs(result[k]-base[k])>max(5.,2*estimate['se']):
                flags.append('PRESSURE_OFFSET')
        if k=='potential_kJ_mol':
            result['potential_slope_kJ_mol_ns']=round(rules.trend(column('relative_ps')/1000,v),6)
            blocks=np.array([q.mean() for q in np.array_split(v,10)])
            if rules.directional(blocks) and abs(blocks[-1]-blocks[0])>3*float(v.std()):
                flags.append('POTENTIAL_TREND')
    t1,t2=(result[k] for k in rules.THERM[:2])
    if max(abs(t1-temp),abs(t2-temp),abs(t1-t2))>lim['temperature_K']:
        flags.append('TEMPERATURE')
    return result,flags


class Monitor:
    def __init__(self,plan,member):
        self.job=plan['jobs'][member]
        self.lim=plan['limits']
        self.clock=plan['clock']
        self.temp=self.job['temperature_K']
        self.energy=[]
        self.frames=[]
        self.batches=[]
        self.windows=[]
        self.events=[]
        self.prev=set()
        self.since=None
        self.marked=False
        self.offset=0
        self.f0=0
        self.last=self.clock['initial_step']

    def push(self,e,f,step):
        clock=self.clock
        for data,key in ((e,'nstenergy'),(f,'nstxout-compressed')):
            stride=clock['intervals_steps'][key]
            expected=list(range(self.last+stride,step+1,stride))
            require(step>self.last and step<=clock['target_step'] and expected and expected[-1]==step and
                [r['step'] for r in data]==expected and all(
                abs(r['time_ps']-r['step']*clock['dt_ps'])<1e-6 and
                abs(r['relative_ps']-(r['step']-clock['initial_step'])*clock['dt_ps'])<1e-6 for r in data),
                'CLOCK_GAP_OR_OVERLAP '+key)
        for r in e:
            require(all(math.isfinite(r[k]) for k in rules.THERM) and
                min(r[k] for k in ('density_kg_m3','volume_nm3',*rules.THERM[:2]))>0 and
                abs(r['density_kg_m3']*r['volume_nm3']/self.job['mass_factor']-1)<1.e-6 and
                r['posres_kJ_mol']==0.,'INVALID_THERMAL')
        for r in f:
            require([r['H28_reference'],r['H29_reference']]==self.job['hydrogen_rows'] and
                r['C13']==self.job['cip'] and r['C9_volume6_A3']*self.job['c9_sign']>0 and
                all(math.isfinite(v) for k,v in r.items() if k!='C13'),'STRUCTURAL_IDENTITY')
        for r in e:
            if abs(r['pressure_bar'])>self.lim['pressure_spike_bar']:
                self.events.append(event(r['step'],'NOTE','PRESSURE_SPIKE',str(r['pressure_bar'])))
        for r in f:
            if r['ligand_A']>self.lim['rmsd_A']:
                if self.since is None:
                    self.since=r['relative_ps']
                if not self.marked and r['relative_ps']-self.since>=self.lim['hold_ps']:
                    self.events.append(event(r['step'],'OBSERVATION','LIGAND_MOTION',
                        dict(start_ps=self.since,rmsd_A=r['ligand_A'],com_A=r['com_A'],
                        contacts={k:v for k,v in r.items() if k.endswith(('_contact','_O16_hbond'))})))
                    self.marked=True
            else:
                self.since=None
                self.marked=False
        self.last=step
        self.energy.extend(e)
        self.frames.extend(f)
        now=e[-1]['relative_ps']
        if now%100:
            return
        er=self.energy[self.offset:]
        fr=self.frames[self.f0:]
        self.offset=len(self.energy)
        self.f0=len(self.frames)
        means={k:round(float(np.mean([r[k] for r in (er if k in rules.THERM else fr)])),6)
               for k in rules.THERM[:-1]+rules.GEOM}
        self.batches.append(dict(step=step,relative_ps=now,**means))
        if now<1000:
            return
        size=int(round(1000/(clock['dt_ps']*clock['intervals_steps']['nstenergy'])))
        metrics,flags=window(self.energy[-size:],self.job['npt'],self.temp,self.lim)
        self.windows.append(dict(step=step,relative_ps=now,nonoverlap=now%1000==0,
            flags=' | '.join(flags),**metrics))
        if now%1000==0:
            for flag in flags:
                self.events.append(event(step,'REVIEW' if flag in self.prev else 'WARN',flag))
            self.prev=set(flags)
