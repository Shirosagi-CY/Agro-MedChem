"""An isolated serial mock worker. No path to the GROMACS execution queue."""
import os,sqlite3,time,socket,json
from collections import deque
import signals273 as sim,watch273 as watch,receipt273 as cp
from mw import Review,require,save,read,table

ACTIVE=('RUNNING','VERIFYING')
DONE=('TEST_COMPLETE','SAMPLED','INTERRUPTED','REVIEW','FAILED','HOLD')
SCHEMA='agro-3abv-production-rehearsal-273-1'


def snapshot(folder):
    """Read one whole generation. Windows may transiently deny open during replacement."""
    for i in range(9):
        try:
            return read(folder/'snapshot.json')
        except (PermissionError,FileNotFoundError):
            if i==8:
                raise
            time.sleep(min(.005*2**i,.2))


class Queue:
    def __init__(self,root,plan,existing):
        self.root=root
        self.plan=plan
        self.actions=[]
        self.process=dict(host=socket.gethostname(),pid=os.getpid(),created=time.time(),
                          executable_sha256=plan['gmx_sha256'],simulation_process=False)
        self.db=sqlite3.connect(':memory:')
        self.db.execute('CREATE TABLE jobs (member TEXT PRIMARY KEY, task TEXT UNIQUE, state TEXT, slot INTEGER UNIQUE)')
        for n,job in plan['jobs'].items():
            state=existing[n]['state'] if n in existing else ('QUEUED' if job['eligible'] else 'BLOCKED')
            self.db.execute('INSERT INTO jobs VALUES(?,?,?,NULL)',(n,job['task'],state))
            self.actions.append(dict(member=n,state=state,allocation=None))
        self.db.commit()
        self.update()

    def update(self,progress=None):
        tmp=self.root/'snapshot.tmp'
        snapshot=dict(mode='SYNTHETIC',worker=self.process,heartbeat=time.time(),queued=False,
            mdrun=False,steps_executed=0,states=dict(self.db.execute('SELECT member,state FROM jobs')),
            progress=progress,active_gpu=next((self.plan['resources']['gpu_id'] for (n,) in
                self.db.execute('SELECT member FROM jobs WHERE slot=1')),None))
        save(tmp,snapshot)
        # On Windows another status reader or indexer can hold the destination open
        # briefly. Keep the last complete snapshot visible throughout the retry.
        for i in range(10):
            try:
                os.replace(tmp,self.root/'snapshot.json')
                break
            except OSError as exc:
                if getattr(exc,'winerror',None) not in (5,32,33) or i==9:
                    raise
                time.sleep(min(.01*2**i,.5))

    def switch(self,n,state):
        with self.db:
            old=self.db.execute('SELECT state FROM jobs WHERE member=?',(n,)).fetchone()[0]
            require((old=='QUEUED' and state=='RUNNING') or (old=='RUNNING' and state in
                ('VERIFYING','FAILED','HOLD','INTERRUPTED','REVIEW')) or
                (old=='VERIFYING' and state in ('TEST_COMPLETE','SAMPLED','REVIEW')),
                'Invalid state transition or repeated claim')
            if state=='RUNNING':
                require(not self.db.execute('SELECT 1 FROM jobs WHERE slot=1 OR state IN ("HOLD","INTERRUPTED")').fetchone()
                    and self.db.execute("SELECT member FROM jobs WHERE state='QUEUED' ORDER BY rowid LIMIT 1").fetchone()==(n,),
                    'Serial slot unavailable or out of order')
            count=self.db.execute('UPDATE jobs SET state=?,slot=? WHERE member=? AND state=?',
                (state,1 if state in ACTIVE else None,n,old)).rowcount
            require(count==1,'Lost job claim')
        self.actions.append(dict(member=n,state=state,allocation=self.plan['resources'] if state=='RUNNING' else None))
        self.update()


def run_member(queue,n,c,tools,restart):
    plan=queue.plan
    clock=plan['clock']
    job=plan['jobs'][n]
    case=job['signal'] if not restart else 'normal'
    res=plan['resources']
    folder=queue.root/n
    folder.mkdir()
    part=3 if restart else 2
    m,resume=restart if restart else (watch.Monitor(plan,n),None)
    if resume:
        save(folder/'recovery.json',resume)
    ledger=job['identity']
    table(folder/'atoms.csv',c.rows)
    start=m.last
    log=['SYNTHETIC ONLY | '+n+' | part '+str(part)+' | '+job['task']+'\n',
         'TEST ALLOCATION '+json.dumps(res,sort_keys=True)+'\n','BEGIN '+str(start)+'\n']
    queue.switch(n,'RUNNING')
    recent=deque([(0,start)],maxlen=11)
    latest=0
    steps=[]
    progress=[]
    status=None
    exit_code=None
    tail=''
    t0=clock['initial_step']
    period=res['cpt_min']*60
    reason=''
    observed=start
    for number,step in enumerate(range(start+plan['tick_steps'],plan['stop_step']+1,plan['tick_steps']),1):
        wall=number*sim.WALL_S
        dt=clock['dt_ps']
        now=sim.stamp(clock,step)
        t=now['relative_ps']
        row,chunk,rc=sim.instrument(c,plan,case,step,t,wall,wall-latest)
        log.append(chunk)
        alerts,tail=watch.read_log(chunk,tail)
        reason=watch.health(row,res,plan['limits'])
        if reason:
            status='HOLD'
        elif alerts:
            status,reason,detail=alerts[0]
            m.events.append(watch.event(step,status,reason,detail))
        elif rc:
            status,reason,exit_code='FAILED','ABNORMAL_EXIT',rc
        else:
            try:
                e,f=sim.samples(c,plan,m.last,step,case)
                m.push(e,f,step)
            except (ValueError,Review) as error:
                status,reason='FAILED',str(error)
        if not status:
            observed=step
            if wall-latest>=period and case!='stale-cpt':
                steps.append(step)
                latest=wall
                row['cpt_age_s']=0
                log.append('COMMITTED '+str(step)+'\n')
            if row['cpt_age_s']==2*period+sim.WALL_S:
                m.events.append(watch.event(step,'WARN','CPT_STALE'))
            if row['monitor_lag_ps']>0:
                m.events.append(watch.event(step,'WARN','ANALYSIS_LAG'))
            if m.events and m.events[-1]['step']==step and any(
                    x['step']==step and x['level']=='REVIEW' for x in m.events[-6:]):
                status,reason='REVIEW','SUSTAINED_DRIFT'
            if case in sim.INTERRUPT and step==plan['pause_step']:
                status,reason,exit_code='INTERRUPTED','TEST_PAUSE',0
        if status and not alerts:
            m.events.append(watch.event(step,status,reason))
        recent.append((wall,observed))
        elapsed=wall-recent[0][0]
        speed=(observed-recent[0][1])*dt/elapsed*86.4 if elapsed>0 else None
        if status in ('HOLD','FAILED') or not speed:
            speed=None
        remaining=clock['target_step']-observed
        measured=sim.stamp(clock,observed)
        row.update(measured,part=part,attempt_step=step,
            percent=round(100*(observed-t0)/clock['planned_steps'],6),
            synthetic_ns_day=round(speed,4) if speed else None,
            synthetic_eta_s=round(remaining*dt*86.4/speed,1) if speed and not status else None,
            latest_cpt_step=steps[-1] if steps else None,
            status=status or 'RUNNING')
        progress.append(row)
        if number%2==0 or status:
            queue.update(row)
        if status:
            break
    require(progress and not tail,'Empty or incomplete test log')
    if not status:
        queue.switch(n,'VERIFYING')
        status='TEST_COMPLETE' if observed==clock['target_step'] else 'SAMPLED'
        exit_code=0
        log.append('COMMITTED '+str(observed)+'\n' if observed not in steps else '')
        log.append('END TEST '+str(observed)+'\n')
    progress[-1]['status']=status
    text=''.join(log)
    save(folder/'production.log',text)
    table(folder/'progress.csv',progress)
    for label,rows in [('energy',m.energy),('frames',m.frames),('batches',m.batches),('windows',m.windows)]:
        cp.store(folder,label,rows)
    save(folder/'events.json',m.events)
    witnesses={}
    if status in ('INTERRUPTED','TEST_COMPLETE'):
        witnesses=cp.checkpoint(folder,plan,c,m,tools,steps,part,text,status=='TEST_COMPLETE')
    if status=='TEST_COMPLETE':
        require(witnesses['terminal']==m.last==observed==clock['target_step'] and
            len(m.energy)*clock['intervals_steps']['nstenergy']==clock['planned_steps'] and
            len(m.frames)*clock['intervals_steps']['nstxout-compressed']==clock['planned_steps'],
            'Incomplete output grid')
    queue.switch(n,status)
    return dict(member=n,task=job['task'],state=status,part=part,exit_code=exit_code,
        worker_stopped=reason!='OWNER_UNKNOWN',reason=reason or '',start_step=start,observed_step=observed,
        target_step=clock['target_step'],percent=progress[-1]['percent'],energy_count=len(m.energy),
        frame_count=len(m.frames),events=[x['code'] for x in m.events],checkpoint_steps=steps,
        witnesses=witnesses,identity=ledger,recovery=resume,simulated_complete=status=='TEST_COMPLETE',
        physical_completion=False,steps_executed=0,mdrun=False)
