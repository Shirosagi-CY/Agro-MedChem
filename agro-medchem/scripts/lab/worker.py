"""Detached, scoped worker. Never loads Agent credentials or accepts a command line from an Agent."""
from pathlib import Path
from types import SimpleNamespace
from contextlib import contextmanager
import json
import os
import shutil
import signal
import subprocess
import sys
import time
import psutil
from vault import Lab, Project, check, link, seal, unseal, stamp, audit
import runqueue as q
from conversations import put


def stop(proc):
    try:
        target=psutil.Process(proc.pid)
        children=target.children(recursive=True)
        for item in children+[target]:
            try:
                item.terminate()
            except psutil.Error:
                pass
        for item in psutil.wait_procs(children+[target],timeout=4)[1]:
            try:
                item.kill()
            except psutil.Error:
                pass
    except psutil.Error:
        pass
    if proc.poll() is None:
        proc.kill()
    proc.wait()


def tail(log,work):
    if not log.is_file() or link(log):
        return ''
    with log.open('rb') as stream:
        stream.seek(max(0,log.stat().st_size-4096))
        return stream.read().decode('utf8','replace').replace(str(work),'<任务目录>').strip()[-1600:]


def valid(db,p,jid):
    row=q.get(db,p,jid)
    account=db.execute("""select u.login, p.profile from users u join projects p on p.owner=u.id
                     where u.id=? and u.version=? and u.wrapped is not null and u.role='student'
                     and p.id=?""",(p.owner,row['version'],p.id)).fetchone()
    if not account:
        return 'revoked'
    p.profile=unseal(p.key,account['profile'])
    check(p.profile['id']==p.id)
    p.login=account['login']
    return row['state']


def claim(lab,p,jid):
    while True:
        with lab.db() as db:
            state=valid(db,p,jid)
            if state!='queued':
                if state=='revoked':
                    db.execute("update tasks set state='revoked' where id=?",(jid,))
                return None
            db.execute('update tasks set beat=? where id=?',(stamp(),jid))
            q.reap(db)
            first=db.execute("""select id from tasks where state in ('running','stopping','queued')
                        order by (state='queued'),rowid limit 1""").fetchone()
            if first and first['id']==jid:
                req=q.unpack(p,q.get(db,p,jid))
                db.execute("insert into running values(?,?,?,?,?)",(jid,os.getpid(),psutil.Process().create_time(),None,None))
                db.execute("update tasks set state='running' where id=?",(jid,))
                return req
        time.sleep(2)


def run(lab,p,req,work):
    jid=req['id']
    inputs,results=work/'inputs',work/'results'
    inputs.mkdir()
    results.mkdir()
    log=work/'stdout.log'
    cards=None
    with lab.db() as db:
        check(valid(db,p,jid)=='running','已停止')
        if req.get('card_version') and req['tool'].startswith(('ec50.','assay.','plots.')):
            from compounds import resolve
            cards=resolve(db,p,req['card_version'])
        for aid,rel in req['paths'].items():
            dest=inputs/rel
            check(inputs in dest.resolve().parents)
            dest.parent.mkdir(parents=True,exist_ok=True)
            check(p._extract(db,aid,dest.parent)==dest)
        db.execute('update tasks set beat=? where id=?',(stamp(),jid))
    metadata=q.catalog()[req['tool']]
    check(req['risk']==metadata['risk'],'任务定义改变，请重新提交')
    cmd=q.command(req,work)
    check(isinstance(cmd,list) and cmd and all(isinstance(x,(str,Path)) for x in cmd),'工具未提供有效入口')
    with lab.db() as db:
        check(valid(db,p,jid)=='running','已停止')
    env=q.env()
    tmp=work/'tmp'
    tmp.mkdir()
    env.update(TEMP=str(tmp),TMP=str(tmp),TMPDIR=str(tmp))
    if req.get('labels'):
        label_file=work/'plot-labels.json'
        label_file.write_text(json.dumps(req['labels'],ensure_ascii=False),encoding='utf8')
        env['AGRO_PLOT_LABELS']=str(label_file)
    if cards:
        private=work/'compound-cards.json'
        private.write_text(json.dumps(cards,ensure_ascii=False),encoding='utf8')
        env['AGRO_PLOT_STRUCTURES']=str(private)
    with log.open('xb') as f:
        proc=subprocess.Popen([str(x) for x in cmd],stdin=subprocess.DEVNULL,stdout=f,stderr=subprocess.STDOUT,
                 cwd=str(work),shell=False,env=env,creationflags=subprocess.CREATE_NO_WINDOW if os.name=='nt' else 0)
        try:
            try:
                started=psutil.Process(proc.pid).create_time()
            except psutil.NoSuchProcess:
                started=None
            with lab.db() as db:
                db.execute('update running set child=?,cs=? where id=?',(proc.pid,started,jid))
            while proc.poll() is None:
                with lab.db() as db:
                    if valid(db,p,jid)!='running':
                        return 'cancelled','用户已停止或授权已失效'
                    info={'message':tail(log,work)[-500:],'pid':proc.pid,
                          'started':started}
                    db.execute('update tasks set beat=?,report=? where id=?',(stamp(),seal(p.key,info),jid))
                try:
                    proc.wait(timeout=1.5)
                except subprocess.TimeoutExpired:
                    pass
        finally:
            if proc.poll() is None:
                stop(proc)
    message=tail(log,work)
    if proc.returncode:
        return 'failed',message or '工具退出码 %d'%proc.returncode
    check(any(x.is_file() for x in results.rglob('*')) or message,'工具没有生成可归档内容')
    return 'done',message


def finish(lab,p,jid,work,state,message):
    with p.writing(lab.db()) as (db,created):
        current=valid(db,p,jid)
        db.execute('delete from running where id=?',(jid,))
        if current=='revoked':
            db.execute("update tasks set state='revoked',report=? where id=?",(seal(p.key,{}),jid))
            return
        if current not in ('running','stopping','queued'):
            return
        if current=='stopping':
            state='cancelled'
        data=q.unpack(p,q.get(db,p,jid))
        paths=[]
        title=data['title']
        if work:
            folder=work/'results'
            if folder.is_dir() and not link(folder):
                partial=state!='done'
                if not partial or any(x.is_file() for x in folder.rglob('*')):
                    with (folder/('工作台日志-'+jid[:8]+'.txt')).open('x',encoding='utf8') as log:
                        from labdata import describe
                        label=describe(data)
                        log.write(title+' · '+q.LABELS[state]+'\n'+(label+'\n' if label else '')+message)
                    paths=p._batch(db,created,folder,('未完成 · ' if partial else '')+title)
        note=title+' · '+q.LABELS[state]+'  #'+jid[:8]
        if paths:
            note+='\n'+('已隔离保存中间文件，请勿作最终结果。' if state!='done' else '')+'共 %s 份文件，见「资料与结果」。'%len(paths)
        if state=='done' and work:
            if data['tool']=='ec50.review':
                note+='\n打开「EC50 分析」核对抑制率，再选择化合物与拟合方法。'
            # A local quality notice, never shared as an Agent result without separate permission.
            for summary in (work/'results'/'ec50.tsv',work/'results'/'screen.tsv'):
                if summary.is_file() and not link(summary) and summary.stat().st_size<=4000000:
                    lines=summary.read_text(encoding='utf-8-sig',errors='replace').splitlines()
                    alerts=[s for s in lines[1:] if '慎重' in s or '强烈建议' in s]
                    alert=' · 请复核 %d 项'%len(alerts) if alerts else ''
                    note+='\n本地结果见 '+summary.name+alert
        if message and state!='done':
            note+='\n'+message[-450:]
        put(db,p,data['cid'],'工作台',note,paths,jid)
        db.execute('update tasks set state=?,beat=?,report=? where id=?',
                   (state,stamp(),seal(p.key,dict(message=message,outputs=paths)),jid))
        audit(db,p.login,q.LABELS[state],jid)


def main():
    if os.name!='nt':
        os.umask(0o077)
    root,jid,key=json.loads(sys.stdin.buffer.read(8192))
    lab=Lab(root)
    with lab.db() as db:
        row=db.execute('select * from tasks where id=?',(jid,)).fetchone()
        check(row and row['state']=='queued')
        p=Project.__new__(Project)
        p.id,p.owner,p.key=row['pid'],row['uid'],bytes.fromhex(key)
        p.session=SimpleNamespace(lab=lab)
        q.unpack(p,row)
    work=None
    try:
        req=claim(lab,p,jid)
        if not req:
            return
        parent=lab.root/'work'
        check(not link(parent))
        parent.mkdir(mode=0o700,exist_ok=True)
        d=parent/jid
        check(d.parent==parent and not link(d))
        d.mkdir(mode=0o700)
        work=d
        state,message=run(lab,p,req,work)
        finish(lab,p,jid,work,state,message)
    except Exception as e:
        text=str(e).replace(str(work),'<任务目录>')[-1500:] or '执行失败'
        try:
            finish(lab,p,jid,work,'failed',text)
        except Exception:
            finish(lab,p,jid,None,'failed','未能安全归档。'+text)
    finally:
        if work and not link(work) and not link(work.parent) and work.resolve()==lab.root/'work'/jid:
            shutil.rmtree(work)


if __name__=='__main__':
    main()
