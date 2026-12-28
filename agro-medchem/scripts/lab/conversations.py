"""Encrypted, role-restricted project chats. The model never supplies an owner, project or SQL query."""
from contextlib import contextmanager
from vault import clean, check, seal, unseal, uid, stamp

TYPES=('已确认事实','结果摘录','待验证假设','分析偏好')


@contextmanager
def passive(p):
    """Background refresh, MCP calls and delayed replies must not defeat idle lock."""
    local=p.session.activity
    saved=getattr(local,'passive',False)
    local.passive=True
    try:
        yield
    finally:
        local.passive=saved


def bind(db,p,cid):
    check(db.execute('select 1 from chats where pid=? and id=?',(p.id,cid)).fetchone(),'对话不属于当前课题')


def start(p,title='新对话'):
    with p.access(True) as db:
        cid=uid()
        db.execute('insert into chats values(?,?,?,?)',(cid,p.id,stamp(),seal(p.key,clean(title,60))))
        return cid


def threads(p):
    with p.access(True) as db:
        return [(r['id'],unseal(p.key,r['body'])) for r in db.execute(
            'select * from chats where pid=? order by ts desc,rowid desc',(p.id,))]


def put(db,p,cid,role,text,files=(),job=''):
    bind(db,p,cid)
    mid=uid()
    from compounds import version
    snapshot=version(db,p)
    if job:
        linked=db.execute('select request from tasks where id=? and pid=?',(job,p.id)).fetchone()
        if linked:
            snapshot=unseal(p.key,linked['request']).get('card_version',0)
    data=dict(role=role,text=text[:60000],files=list(files),job=job,card_version=snapshot)
    if role=='我' and not db.execute('select 1 from turns where pid=? and cid=?',(p.id,cid)).fetchone():
        db.execute('update chats set body=? where pid=? and id=?',(seal(p.key,' '.join(text.split())[:32]),p.id,cid))
    db.execute('insert into turns values(?,?,?,?,?)',(mid,p.id,cid,stamp(),seal(p.key,data)))
    db.execute('update chats set ts=? where pid=? and id=?',(stamp(),p.id,cid))
    return mid


def say(p,cid,role,text,files=()):
    with p.access(True) as db:
        for aid in files:
            check(db.execute('select 1 from assets where pid=? and id=?',(p.id,aid)).fetchone(),'请重新选择附件')
        return put(db,p,cid,role,clean(text.replace('\r',''),60000),files)


def turns(p,cid,limit=200,offset=0):
    with p.access(True) as db:
        bind(db,p,cid)
        return list(reversed([dict(unseal(p.key,r['body']),id=r['id'],ts=r['ts']) for r in db.execute(
            'select * from turns where pid=? and cid=? order by rowid desc limit ? offset ?',
            (p.id,cid,limit,offset))]))


def search(p,query):
    query=clean(query,100).casefold()
    with p.access(True) as db:
        found=[]
        for r in db.execute('select * from turns where pid=? order by rowid desc',(p.id,)):
            msg=unseal(p.key,r['body'])
            pos=msg['text'].casefold().find(query)
            if pos>=0:
                found.append((r['cid'],r['id'],msg['text'][max(0,pos-22):pos+65]))
                if len(found)>=100:
                    break
        return found


def remember(p,kind,text,source=''):
    check(kind in TYPES)
    with p.access(True) as db:
        if source:
            check(db.execute('select 1 from turns where id=? and pid=?',(source,p.id)).fetchone())
        check(db.execute('select count(*) from notes where pid=?',(p.id,)).fetchone()[0]<100,'请先整理课题记忆，最多保留 100 条。')
        from compounds import version
        snapshot=version(db,p)
        if source:
            linked=db.execute('select body from turns where id=? and pid=?',(source,p.id)).fetchone()
            snapshot=unseal(p.key,linked['body']).get('card_version',0)
        mid=uid()
        db.execute('insert into notes values(?,?,?,?)',(mid,p.id,stamp(),
                   seal(p.key,dict(kind=kind,text=clean(text,1200),source=source,card_version=snapshot))))
        return mid


def notes(p):
    with p.access(True) as db:
        return [dict(unseal(p.key,r['body']),id=r['id'],ts=r['ts']) for r in db.execute(
            'select * from notes where pid=? order by rowid desc',(p.id,))]


def forget(p,mid):
    with p.access(True) as db:
        check(db.execute('delete from notes where id=? and pid=?',(mid,p.id)).rowcount==1)


def publish(p,cid,mid):
    with p.access(True) as db:
        bind(db,p,cid)
        r=db.execute('select body from turns where id=? and pid=? and cid=?',(mid,p.id,cid)).fetchone()
        check(r)
        m=unseal(p.key,r['body'])
        p._event(db,'讨论',clean('【'+m['role']+' · 学生选存，需核实】\n'+m['text'],50000),m.get('card_version',0))
