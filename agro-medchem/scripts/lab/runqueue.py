"""One local FIFO across the lab. Only the trusted UI can release a compute request."""
from pathlib import Path
import json
import os
import re
import subprocess
import sys
from vault import check, filename, uid, stamp, seal, unseal, audit
from conversations import bind, put
import jobs

IDS=('assay.inhibition','assay.linear','assay.sigmoid','molecules.prepare',
     'sar.register','sar.simple','sar.medium','sar.xtb')
TIPS=('一份初筛 XLSX，按 CK 统计并绘图','一份 EC50 XLSX，直线法、置信区间及图表',
      '一份 EC50 XLSX，4PL、置信区间及图表','同一批内至多 50 个分子，使用 Open Babel 预处理',
      '结构 CSV 含编号和 SMILES','结构 CSV 与活性表，仅取代基讨论',
      '结构 CSV 与活性表，加入 RDKit','结构 CSV 与活性表，在本机使用 xTB')
LABELS={'pending':'待确认','queued':'排队中','running':'运行中','stopping':'正在停止',
        'cancelled':'已取消','failed':'未完成','done':'已归档','lost':'意外中断','revoked':'授权失效'}
ACTIVE=('queued','running','stopping')
RETRY=('cancelled','failed','lost','revoked')
LIMIT=180


def catalog():
    import science
    tools=dict(science.catalog())
    tools.update({k:dict(title=jobs.TASKS[i],description=TIPS[i],
                        risk='compute' if i in (3,7) else 'write') for i,k in enumerate(IDS)})
    return tools


def describe(tool):
    import science
    check(tool in catalog(),'没有这个工具，请查阅当前工具目录')
    if tool in IDS:
        return TIPS[IDS.index(tool)]+'。files 选择所需附件，params 必须是空对象 {}。'
    return str(science.help_text(tool))[:12000]


def layout(records,ids,whole=False):
    """Resolve every file by ID from the authenticated project. No filename-based fallback."""
    check(isinstance(ids,list) and all(type(x)==str for x in ids) and len(set(ids))==len(ids),'请核对输入清单')
    index={f['id']:f for f in records}
    check(all(k in index for k in ids),'只能使用本课题明确选择的文件')
    def root(f):
        return f['group'].partition(' / ')[0]
    groups=list(dict.fromkeys(root(index[k]) for k in ids))
    keys=list(ids)
    if whole:
        keys.extend(k for k,f in index.items() if k not in ids and root(f) and root(f) in groups)
    seen=set()
    result={}
    for k in keys:
        f=index[k]
        folder=f['group'].partition(' / ')[2].replace('\\','/')
        parts=[filename(s) for s in folder.split('/') if s and s!='.']
        if len(groups)>1:
            parts.insert(0,'b%02d'%(groups.index(root(f))+1))
        rel='/'.join(parts+[filename(f['name'])])
        check(rel.casefold() not in seen,'所选材料有重名文件，请保留同一个版本')
        seen.add(rel.casefold())
        result[k]=rel
    return result


def command(req,work):
    import science
    inputs,results=work/'inputs',work/'results'
    if req['tool'] in IDS:
        paths=[inputs/x for x in req['paths'].values()]
        mode=jobs.TASKS[IDS.index(req['tool'])]
        check(req['params']=={},'快捷任务不接受附加参数，请使用相应高级工具')
        if mode==jobs.TASKS[3]:
            check(len(set(f.parent for f in paths))==1 and len(paths)<=50,'每批至多 50 个分子文件，须在同一子目录')
        return jobs.command(mode,paths,results)
    return science.plan(req['tool'],req['params'],inputs,results)


def get(db,p,jid):
    row=db.execute('select * from tasks where id=? and pid=? and uid=?',(jid,p.id,p.owner)).fetchone()
    check(row,'这个任务不属于当前课题')
    return row


def unpack(p,row):
    data=unseal(p.key,row['request'])
    check((data['pid'],data['id'],data['cid'])==(p.id,row['id'],row['cid']))
    return dict(data,state=row['state'],ts=row['ts'],beat=row['beat'],report=unseal(p.key,row['report']))


def alive(pid,started):
    import psutil
    if not pid or not started:
        return False
    try:
        process=psutil.Process(pid)
        return abs(process.create_time()-started)<0.01 and process.is_running() and process.status()!=psutil.STATUS_ZOMBIE
    except psutil.NoSuchProcess:
        return False
    except psutil.Error:
        return True  # Conservatively block another job if the OS cannot verify ownership.


def reap(db):
    db.execute("""update tasks set state='revoked' where state in ('pending','queued') and not exists
               (select 1 from users u where u.id=tasks.uid and u.version=tasks.version and u.wrapped is not null)""")
    for row in db.execute("""select t.id,r.worker,r.ws,r.child,r.cs from tasks t left join running r on t.id=r.id
                      where t.state in ('queued','running','stopping') and t.beat<?""",(stamp()-LIMIT,)).fetchall():
        if alive(row['worker'],row['ws']) or alive(row['child'],row['cs']):
            continue
        db.execute("update tasks set state='lost' where id=?",(row['id'],))
        db.execute('delete from running where id=?',(row['id'],))


def listing(p,jid=None):
    with p.access(True) as db:
        reap(db)
        if jid:
            return unpack(p,get(db,p,jid))
        return [unpack(p,r) for r in db.execute(
            'select * from tasks where pid=? and uid=? order by rowid desc',(p.id,p.owner))]


def submit(p,cid,tool,files,params=None,whole=False,confirm=False,previous='',nonce=''):
    meta=catalog().get(tool)
    check(meta,'未开放该操作，请查看工具目录')
    if params is None:
        params={}
    check(type(params)==dict and len(json.dumps(params,allow_nan=False))<=32000,'参数必须是 JSON 对象，且长度有限')
    check(type(whole)==bool and type(nonce)==str and len(nonce)<=120)
    if tool in IDS:
        check(not params and files,'请选择输入，快捷工具无需附加参数')
    paths=layout(p.assets(),files,whole)
    state='pending' if confirm or meta['risk']=='compute' else 'queued'
    jid=uid()
    req=dict(id=jid,pid=p.id,cid=cid,tool=tool,title=meta['title'],risk=meta['risk'],files=files,
             paths=paths,params=params,whole=whole,previous=previous,nonce=nonce)
    with p.access(True) as db:
        bind(db,p,cid)
        from compounds import version
        req['card_version']=version(db,p)
        if previous:
            old_req=unpack(p,get(db,p,previous))
            check((old_req['tool'],old_req['files'])==(tool,files),'重试不允许更换任务或输入')
            req.update({k:old_req[k] for k in ('card_version','sheet','labels','identity') if k in old_req})
        else:
            from labdata import capture
            req.update(capture(db,p,tool,files))
        reap(db)
        if nonce:
            for other in db.execute('select * from tasks where pid=? and cid=?',(p.id,cid)):
                old=unpack(p,other)
                if old.get('nonce')==nonce:
                    check(all(old[x]==req[x] for x in ('tool','files','params','whole')),'重复提交的内容已改变')
                    return other['id']
        check(db.execute("""select count(*) from tasks where pid=? and state in
               ('pending','queued','running','stopping')""",(p.id,)).fetchone()[0]<50,'本课题任务过多，请等待或取消任务')
        t=stamp()
        db.execute('insert into tasks values(?,?,?,?,?,?,?,?,?,?)',
                   (jid,p.id,cid,p.owner,p.session.version,state,t,t,seal(p.key,req),seal(p.key,{})))
        put(db,p,cid,'工作台',meta['title']+' · '+LABELS[state]+'  #'+jid[:8]+
            ('\n请在「任务队列」核对输入和参数后确认。' if state=='pending' else ''),job=jid)
        audit(db,p.login,'提交任务',jid)
    if state=='queued':
        spawn(p,jid)
    return jid


def approve(p,jid):
    with p.access(True) as db:
        row=get(db,p,jid)
        check(row['state']=='pending' and row['version']==p.session.version,'请求已处理或失效')
        req=unpack(p,row)
        check(catalog()[req['tool']]['risk']==req['risk'],'工具已更新，请重新提交')
        db.execute("update tasks set state='queued',beat=? where id=?",(stamp(),jid))
        audit(db,p.login,'确认任务',jid)
        put(db,p,row['cid'],'工作台','已确认并排队  #'+jid[:8],job=jid)
    spawn(p,jid)


def cancel(p,jid):
    with p.access(True) as db:
        row=get(db,p,jid)
        check(row['state'] in ('pending','queued','running'),'当前状态无法取消')
        state='stopping' if row['state']=='running' else 'cancelled'
        db.execute('update tasks set state=? where id=?',(state,jid))
        audit(db,p.login,'请求停止',jid)
        put(db,p,row['cid'],'工作台',LABELS[state]+'  #'+jid[:8],job=jid)


def recover(p,jid):
    """Reclaim only a validated abandoned workspace. Never mark interrupted artifacts complete."""
    import shutil
    from vault import link
    with p.writing() as (db,created):
        row=get(db,p,jid)
        check(row['state']=='lost' and not db.execute('select 1 from running where id=?',(jid,)).fetchone())
        work=p.session.lab.root/'work'/jid
        check(re.fullmatch('[0-9a-f]{32}',jid) and not any(link(d) for d in (work,work.parent,work/'results')))
        check(work.resolve()==work)
        out=work/'results'
        ids=[]
        if out.is_dir() and any(f.is_file() for f in out.rglob('*')):
            ids=p._batch(db,created,out,'中断副本 · '+unpack(p,row)['title'])
        message='意外中断，已有输出已核对并隔离归档。请用专用续算工具验收检查点。' if ids else '未找到可恢复的输出。'
        db.execute("update tasks set state='failed',report=? where id=?",(seal(p.key,dict(message=message,outputs=ids)),jid))
        put(db,p,row['cid'],'工作台',message,ids,jid)
    if work.is_dir():
        shutil.rmtree(work)
    return message


def retry(p,jid):
    old=listing(p,jid)
    check(old['state'] in RETRY,'仅重试未完成任务')
    return submit(p,old['cid'],old['tool'],old['files'],old['params'],old['whole'],True,jid)


def env():
    names=set(('PATH HOME USERPROFILE HOMEDRIVE HOMEPATH APPDATA LOCALAPPDATA TEMP TMP TMPDIR USER USERNAME '
               'SYSTEMROOT SYSTEMDRIVE WINDIR COMSPEC PATHEXT PROGRAMFILES PROGRAMFILES(X86) PROGRAMDATA '
               'LANG LC_ALL LC_CTYPE TZ DISPLAY XDG_RUNTIME_DIR VIRTUAL_ENV CONDA_PREFIX LD_LIBRARY_PATH '
               'CUDA_VISIBLE_DEVICES CUDA_DISABLE_PTX_JIT CUDA_FORCE_PTX_JIT WSL_DISTRO_NAME AGRO_PYMOL_PYTHON '
               'AGRO_PARMED_DIR AGRO_AMBER230_HOME SOBTOP_DIR AMBERHOME AMBERCLASSICHOME GMXLIB GMXBIN OBABEL '
               'VINA_EXE MGLTOOLS_HOME MULTIWFN_EXE VMD_EXE GAUSSIAN_EXE G16ROOT GAUSS_EXEDIR GAUSS_BSDDIR '
               'SAR_NODE XTB_EXE XTBHOME XTBPATH OMP_NUM_THREADS ASSAY_MODULES ASSAY_BACKEND ARIAL_REGULAR '
               'ARIAL_BOLD TIMES_NEW_ROMAN_ITALIC CJK_REGULAR FONTCONFIG_FILE OPENBLAS_NUM_THREADS MKL_NUM_THREADS').split())
    return dict({k:v for k,v in os.environ.items() if k.upper() in names},
                PYTHONUTF8='1',PYTHONDONTWRITEBYTECODE='1',MPLBACKEND='Agg')


def spawn(p,jid):
    # The detached worker receives one project key via a private pipe. No account/master key.
    import threading
    flags=subprocess.CREATE_NO_WINDOW|subprocess.CREATE_NEW_PROCESS_GROUP if os.name=='nt' else 0
    try:
        proc=subprocess.Popen([sys.executable,'-B','-X','utf8',str(Path(__file__).with_name('worker.py'))],
             cwd=str(Path(__file__).parent),stdin=subprocess.PIPE,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,
             creationflags=flags,start_new_session=os.name!='nt',env=env(),close_fds=True)
        proc.stdin.write(json.dumps([str(p.session.lab.root),jid,p.key.hex()]).encode())
        proc.stdin.close()
        threading.Thread(target=proc.wait,daemon=True).start()
    except Exception:
        with p.session.lab.db() as db:
            db.execute("update tasks set state='failed',report=? where id=? and pid=? and state='queued'",
                       (seal(p.key,{'message':'无法启动工作进程，请检查 Python 安装'}),jid,p.id))
        raise
