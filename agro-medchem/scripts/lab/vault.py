"""Local lab. Project membership, read/write scope and credential lifetime are checked here."""
import hashlib
import threading
import json
import os
from pathlib import Path
import re
import secrets
import tempfile
import sqlite3
import time
import unicodedata
from contextlib import contextmanager

from nacl.exceptions import CryptoError
from nacl.public import SealedBox, PrivateKey, PublicKey
from nacl.secret import SecretBox
from nacl.pwhash import argon2id
from nacl.bindings.crypto_secretstream import (
    crypto_secretstream_xchacha20poly1305_state as Stream,
    crypto_secretstream_xchacha20poly1305_init_push as start_write,
    crypto_secretstream_xchacha20poly1305_init_pull as start_read,
    crypto_secretstream_xchacha20poly1305_push as push,
    crypto_secretstream_xchacha20poly1305_pull as pull,
    crypto_secretstream_xchacha20poly1305_TAG_FINAL as FINAL,
    crypto_secretstream_xchacha20poly1305_TAG_MESSAGE as MESSAGE,
    crypto_secretstream_xchacha20poly1305_HEADERBYTES as HEADER,
    crypto_secretstream_xchacha20poly1305_ABYTES as MAC)

SCHEMA="""
create table if not exists config(id integer primary key check(id=1), public blob not null);
create table if not exists users(id text primary key,login text unique not null, role text not null,
 salt blob, wrapped blob, recovery blob, version integer default 0, failures integer default 0, locked integer default 0);
create table if not exists tickets(uid text primary key,kind text, sealed blob, expires integer);
create table if not exists projects(id text primary key,owner text, box blob, profile blob, updated integer);
create table if not exists exchanges(job text primary key,pid text,path blob,closed integer);
create table if not exists events(id integer primary key,pid text,ts integer,body blob);
create table if not exists assets(id text primary key,pid text,ts integer,meta blob,digest text,origin text);
create table if not exists audit(id integer primary key,ts integer,actor text,action text,target text);
create index if not exists ev_project on events(pid);
create index if not exists files_project on assets(pid);
create index if not exists file_provenance on assets(digest,pid);
create table if not exists chats(id text primary key,pid text,ts integer,body blob);
create table if not exists turns(id text primary key,pid text,cid text,ts integer,body blob);
create index if not exists talk_scope on turns(pid,cid);
create table if not exists notes(id text primary key,pid text,ts integer,body blob);
create table if not exists tasks(id text primary key,pid text,cid text,uid text,version integer,
 state text,ts integer,beat integer,request blob,report blob);
create index if not exists job_scope on tasks(pid,state);
create table if not exists running(id text primary key,worker integer,ws real,child integer,cs real);
"""
CHUNK=1024*1024
IDLE=15*60


def check(ok,msg='当前账号或课题无权执行此操作'):
    if not ok:
        raise ValueError(msg)


def uid():
    return secrets.token_hex(16)


def clean(s,limit=64):
    s=unicodedata.normalize('NFC',s.strip())
    check(0<len(s)<=limit and not any(unicodedata.category(c) in ('Cc','Cf') and c not in '\n\t' for c in s),
          '请检查输入内容，长度为 1 至 %d 个字符'%limit)
    return s


def account(s):
    s=unicodedata.normalize('NFKC',s.strip()).casefold()
    check(re.fullmatch(r'[\w.-]{1,48}',s) and s not in ('.','..'),'账号限 1–48 位中英文、数字、点、短横线和下划线')
    return s


def filename(s):
    check(s and len(s)<=180 and s==s.strip() and s not in ('.','..') and not s.endswith('.') and
          not re.search(r'[/\\:*?<>|"\x00-\x1f]',s) and not re.fullmatch(r'(?i)(con|prn|aux|nul|com\d|lpt\d)(\..*)?',s),
          '文件名无效，请移除路径或特殊字符')
    return s


def link(p):
    return p.is_symlink() or (p.exists() and bool(getattr(p.lstat(),'st_file_attributes',0)&0x400))


def external(home,p):
    p=Path(p).absolute()
    check(not any(link(v) for v in (p,*p.parents)), '不能使用符号链接或目录联接')
    real=p.resolve()
    check(home!=real and home not in real.parents,'工作库内部文件只能通过课题访问')
    return real


def seal(key,data):
    return bytes(SecretBox(key).encrypt(json.dumps(data,ensure_ascii=False).encode('utf8')))


def unseal(key,data):
    try:
        return json.loads(SecretBox(key).decrypt(data))
    except (CryptoError,ValueError,TypeError):
        raise ValueError('凭证不正确或数据核验未通过') from None


def password_key(password,salt):
    return argon2id.kdf(32,password.encode('utf8'),salt,opslimit=2,memlimit=64*1024*1024)


def wrap(row,password,secret):
    check(12<=len(password)<=256 and password.strip(),'密码请使用 12–256 个字符，建议使用长且独有的口令')
    salt=os.urandom(argon2id.SALTBYTES)
    return salt,seal(password_key(password,salt),[row['id'],row['role'],secret.hex()])


def unlock(row,password):
    data=unseal(password_key(password,row['salt']),row['wrapped'])
    check(data[:2]==[row['id'],row['role']])
    return bytes.fromhex(data[2])


def stamp():
    return int(time.time())


def audit(db,actor,action,target):
    db.execute('insert into audit(ts,actor,action,target) values(?,?,?,?)',(stamp(),actor,action,target))


class Lab:
    def __init__(self,root):
        self.root=Path(root).expanduser().absolute()
        check(not any(link(p) for p in (self.root,*self.root.parents)),'工作库不能是链接')
        self.root.mkdir(mode=0o700,parents=True,exist_ok=True)
        self.root=self.root.resolve()
        check(not (self.root/'INCOMPLETE').exists(),'这是未完成的备份，请使用已核验的工作库')
        self.file=self.root/'lab.sqlite3'
        check(not link(self.file),'数据库不能是链接')
        if not self.file.exists():
            check(not any(self.root.iterdir()),'请选择空目录，或已经初始化的工作库')
        with self.db() as db:
            db.executescript(SCHEMA)
        if os.name!='nt':
            self.file.chmod(0o600)

    @contextmanager
    def db(self):
        db=sqlite3.connect(str(self.file),timeout=15)
        db.row_factory=sqlite3.Row
        try:
            with db:
                db.execute('begin immediate')
                yield db
        finally:
            db.close()

    def ready(self):
        with self.db() as db:
            return bool(db.execute('select id from config').fetchone())

    def initialize(self,login,password):
        first=dict(id=uid(),role='teacher')
        name=account(login)
        master=PrivateKey.generate()
        salt,w=wrap(first,password,bytes(master))
        with self.db() as db:
            check(not db.execute('select * from config').fetchone() and not db.execute('select id from users').fetchone(),
                  '工作库已设置，不能重复初始化')
            db.execute('insert into config values(1,?)',(bytes(master.public_key),))
            db.execute('insert into users(id,login,role,salt,wrapped) values(?,?,?,?,?)',
                       (first['id'],name,'teacher',salt,w))
            audit(db,name,'初始化',name)

    def authenticate(self,login,password,code=None):
        login=account(login)
        error='账号、密码或一次性码无效。连续失败后请稍后重试。'
        check(len(password)<=256,error)
        with self.db() as db:
            row=db.execute('select * from users where login=?',(login,)).fetchone()
            check(row and row['locked']<=stamp(),error)
            secret=None
            try:
                if code is not None:
                    token=db.execute('select * from tickets where uid=?',(row['id'],)).fetchone()
                    check(token and token['expires']>stamp(),error)
                    data=unseal(bytes.fromhex(code.strip()),token['sealed'])
                    check(data[:3]==[row['id'],row['role'],row['version']])
                    secret=bytes.fromhex(data[3])
                else:
                    check(row['wrapped'] is not None,error)
                    secret=unlock(row,password)
            except (ValueError,TypeError,CryptoError):
                failures=row['failures']+1
                db.execute('update users set failures=?,locked=? where id=?',
                           (failures,stamp()+min(900,30*2**min(5,failures-5)) if failures>=5 else 0,row['id']))
                audit(db,login,'验证失败',login)
            if secret is not None:
                if code is not None:
                    salt,w=wrap(row,password,secret)
                    db.execute('update users set salt=?,wrapped=? where id=?',(salt,w,row['id']))
                    db.execute('delete from tickets where uid=?',(row['id'],))
                db.execute('update users set failures=0,locked=0 where id=?',(row['id'],))
                audit(db,login,'登录' if code is None else '凭码设置密码',login)
        check(secret is not None,error)
        return Session(self,row,secret)


class Session:
    def __init__(self,lab,row,key):
        self.lab,self.key=lab,key
        self.activity=threading.local()
        self.id,self.login,self.role,self.version=(row[k] for k in ('id','login','role','version'))
        self.active=None
        self.last=time.monotonic()

    def logout(self):
        self.active=None
        self.key=None

    def verify(self,db,role=None):
        if time.monotonic()-self.last>=IDLE:
            self.logout()
        check(self.key,'登录已失效，请重新登录')
        row=db.execute('select * from users where id=?',(self.id,)).fetchone()
        if not row or row['version']!=self.version or row['role']!=self.role or not row['wrapped']:
            self.logout()
            raise ValueError('账号状态已改变，请重新登录')
        check(not role or self.role==role)
        if not getattr(self.activity,'passive',False):
            self.last=time.monotonic()
        return row

    def change(self,old,new):
        with self.lab.db() as db:
            row=self.verify(db)
            check(unlock(row,old)==self.key)
            salt,w=wrap(row,new,self.key)
            db.execute('update users set salt=?,wrapped=?,version=version+1 where id=?',(salt,w,self.id))
            audit(db,self.login,'修改本人密码',self.login)
        self.logout()

    def accounts(self):
        with self.lab.db() as db:
            self.verify(db,'teacher')
            return [dict(r) for r in db.execute("""select login,role,wrapped is not null active,kind,expires
                from users left join tickets on id=uid order by role,login""")]

    def issue(self,name,role,current,reset=False):
        """One-use enrollment or reset. Reset revokes existing sessions immediately."""
        name=account(name)
        check(role in ('student','teacher'))
        with self.lab.db() as db:
            me=self.verify(db,'teacher')
            check(unlock(me,current)==self.key)
            row=db.execute('select * from users where login=?',(name,)).fetchone()
            if reset:
                check(row and row['role']==role=='student','仅可为学生重置密码')
            elif row:
                check(row['wrapped'] is None and row['role']==role and
                      db.execute('select kind from tickets where uid=?',(row['id'],)).fetchone()[0]=='invite',
                      '该账号已存在')
            if row is None:
                key=self.key if role=='teacher' else os.urandom(32)
                ident=uid()
                recovery=None if role=='teacher' else SealedBox(PrivateKey(self.key).public_key).encrypt(key)
                db.execute('insert into users(id,login,role,recovery) values(?,?,?,?)',(ident,name,role,recovery))
                row=db.execute('select * from users where id=?',(ident,)).fetchone()
            else:
                key=self.key if role=='teacher' else SealedBox(PrivateKey(self.key)).decrypt(row['recovery'])
            raw=os.urandom(32)
            ticket=seal(raw,[row['id'],role,row['version']+1,key.hex()])
            db.execute('update users set version=version+1,wrapped=NULL,salt=NULL,locked=0,failures=0 where id=?',(row['id'],))
            db.execute('insert or replace into tickets values(?,?,?,?)',
                       (row['id'],'reset' if reset else 'invite',ticket,stamp()+(900 if reset else 86400)))
            audit(db,self.login,'重置学生密码' if reset else '邀请'+role,name)
        return raw.hex()

    def _owner_key(self,row):
        if self.role=='teacher':
            return SealedBox(PrivateKey(self.key)).decrypt(row['recovery'])
        check(self.id==row['owner'])
        return self.key

    def projects(self):
        with self.lab.db() as db:
            self.verify(db)
            stmt='select p.*,u.login,u.recovery from projects p join users u on u.id=p.owner'
            args=()
            if self.role=='student':
                stmt+=' where p.owner=?'
                args=(self.id,)
            result=[]
            for r in db.execute(stmt+' order by updated desc',args):
                key=bytes.fromhex(unseal(self._owner_key(r),r['box']))
                info=unseal(key,r['profile'])
                check(info['id']==r['id'])
                result.append(dict(info,login=r['login'],updated=r['updated']))
            return result

    def create(self,name):
        name=clean(name)
        check('\n' not in name and '\t' not in name)
        with self.lab.db() as db:
            self.verify(db,'student')
            for r in db.execute('select * from projects where owner=?',(self.id,)):
                k=bytes.fromhex(unseal(self.key,r['box']))
                check(unseal(k,r['profile'])['title'].casefold()!=name.casefold(),'本人已有同名课题')
            pid,key=uid(),os.urandom(32)
            profile=dict(id=pid,title=name,progress=0,stage='已建档')
            db.execute('insert into projects values(?,?,?,?,?)',
                       (pid,self.id,seal(self.key,key.hex()),seal(key,profile),stamp()))
            audit(db,self.login,'创建课题',pid)
        return pid

    def select(self,pid):
        self.active=None
        with self.lab.db() as db:
            self.verify(db)
            r=db.execute('select p.*,u.login,u.recovery from projects p join users u on u.id=p.owner where p.id=?',
                         (pid,)).fetchone()
            check(r)
            key=bytes.fromhex(unseal(self._owner_key(r),r['box']))
            info=unseal(key,r['profile'])
            check(info['id']==pid)
            audit(db,self.login,'打开课题',pid)
            self.active=uid()
            return Project(self,r,key,info)


def protect(reader,writer,key,binding):
    state=Stream()
    writer.write(start_write(state,key))
    sha=hashlib.sha256()
    while True:
        part=reader.read(CHUNK)
        sha.update(part)
        last=len(part)<CHUNK
        writer.write(push(state,part,binding,FINAL if last else MESSAGE))
        if last:
            return sha.hexdigest()


def restore(reader,writer,key,binding):
    state=Stream()
    start_read(state,reader.read(HEADER),key)
    sha=hashlib.sha256()
    while True:
        part=reader.read(CHUNK+MAC)
        check(part,'文件不完整')
        content,tag=pull(state,part,binding)
        writer.write(content)
        sha.update(content)
        if tag==FINAL:
            check(not reader.read(1),'文件有多余内容')
            return sha.hexdigest()
        check(tag==MESSAGE and len(content)==CHUNK,'文件分段异常')


class Project:
    def __init__(self,session,row,key,profile):
        self.session,self.guard=session,session.active
        self.id,self.owner,self.login=row['id'],row['owner'],row['login']
        self.key,self.profile=key,profile

    @contextmanager
    def access(self,write=False):
        with self.session.lab.db() as db:
            self.session.verify(db,'student' if write else None)
            check(self.guard and self.guard==self.session.active,'已切换课题，请重新选择')
            row=db.execute('select * from projects where id=? and owner=?',(self.id,self.owner)).fetchone()
            check(row and (self.owner==self.session.id or (self.session.role=='teacher' and not write)))
            self.profile=unseal(self.key,row['profile'])
            check(self.profile['id']==self.id)
            yield db

    def _event(self,db,kind,note,card_version=None):
        from compounds import version
        if card_version is None:
            card_version=version(db,self)
        db.execute('insert into events(pid,ts,body) values(?,?,?)',(self.id,stamp(),
                   seal(self.key,dict(kind=kind,text=note,card_version=card_version))))
        db.execute('update projects set profile=?,updated=? where id=?',(seal(self.key,self.profile),stamp(),self.id))

    def record(self,kind,note):
        check(kind in ('实验记录','讨论','计算','绘图','计划'))
        with self.access(True) as db:
            self._event(db,kind,clean(note,50000))

    def progress(self,stage,percent):
        with self.access(True) as db:
            check(type(percent)==int and 0<=percent<=100)
            self.profile.update(stage=clean(stage,60),progress=percent)
            self._event(db,'进展',self.profile['stage']+' · '+str(percent)+'%')

    def events(self):
        with self.access() as db:
            return [dict(unseal(self.key,r['body']),ts=r['ts']) for r in db.execute(
                'select * from events where pid=? order by id desc',(self.id,))]

    def assets(self):
        with self.access() as db:
            return [dict(unseal(self.key,r['meta']),ts=r['ts'],id=r['id'],digest=r['digest']) for r in db.execute(
                'select * from assets where pid=? order by rowid desc',(self.id,))]

    def _path(self,aid):
        p=self.session.lab.root
        for token in (self.owner,self.id,aid):
            check(re.fullmatch('[a-f0-9]{32}',token))
            p=p/token
            check(not link(p),'工作库含非法链接')
        return p

    @contextmanager
    def writing(self,context=None):
        created=[]
        try:
            with (self.access(True) if context is None else context) as db:
                yield db,created
        except Exception:
            # Only the newly allocated ciphertext files from this rolled-back transaction.
            for dest in created:
                if dest.is_file() and not link(dest) and dest.resolve().parent==dest.parent:
                    dest.unlink()
            raise

    def _write(self,db,created,path,kind,group='',name=None):
        name=filename(name or path.name)
        check(not link(path) and path.is_file(),'请选择普通文件')
        aid=uid()
        dest=self._path(aid)
        dest.parent.mkdir(mode=0o700,parents=True,exist_ok=True)
        with path.open('rb') as source,dest.open('xb') as out:
            created.append(dest)
            digest=protect(source,out,self.key,aid.encode())
        if kind=='原始资料' or group.startswith("课题交接"):
            # Check all incoming files, including other projects' originals
            # returned under a new filename. Built-in jobs are scoped at input.
            query="select 1 from assets where digest=? and pid<>?"
            check(not db.execute(query,(digest,self.id)).fetchone(),'该文件已在其他课题中登记，请检查所选材料')
        meta=dict(name=name,kind=kind,group=group,size=path.stat().st_size)
        db.execute('insert into assets values(?,?,?,?,?,?)',(aid,self.id,stamp(),seal(self.key,meta),digest,kind))
        return aid

    def ingest(self,paths):
        check(paths,'请选择要导入的文件')
        with self.writing() as (db,created):
            found=[]
            for p in paths:
                path=external(self.session.lab.root,p)
                check(not any((a/'.agro-scope.json').is_file() for a in path.parents),
                      '课题交接目录只能用原课题的回收入口')
                found.append(self._write(db,created,path,'原始资料'))
            self._event(db,'导入','新增 %d 个文件'%len(found))
            return found

    def _extract(self,db,aid,dest):
        r=db.execute('select * from assets where pid=? and id=?',(self.id,aid)).fetchone()
        check(r,'只能选择当前课题中的资料')
        meta=unseal(self.key,r['meta'])
        output=dest/filename(meta['name'])
        check(not output.exists() and not link(output),'重名文件请分开导出或选择空目录')
        with self._path(aid).open('rb') as source,output.open('xb') as writer:
            try:
                check(restore(source,writer,self.key,aid.encode())==r['digest'],'文件摘要不一致')
            except (OSError,ValueError,CryptoError,RuntimeError):
                writer.close()
                if output.is_file() and not link(output):
                    output.unlink()
                raise
        return output

    def export(self,aid,directory):
        with self.access() as db:
            d=external(self.session.lab.root,directory)
            check(d.is_dir() and not any((a/'.agro-scope.json').exists() for a in [d,*d.parents]),
                  '请另选独立输出目录')
            result=self._extract(db,aid,d)
            audit(db,self.session.login,'导出',self.id)
            return result

    def preview(self,aid):
        import io
        with self.access() as db:
            row=db.execute('select * from assets where pid=? and id=?',(self.id,aid)).fetchone()
            check(row)
            m=unseal(self.key,row['meta'])
            ext=Path(m['name']).suffix.lower()
            check(m['size']<=16*1024*1024 and ext in ('.txt','.csv','.tsv','.md','.log','.json','.smi','.png','.inp','.gjf','.pdb','.mdp','.itp'),
                  '仅预览 16 MB 内的文本和 PNG，其他格式请导出查看。')
            buf=io.BytesIO()
            with self._path(aid).open('rb') as f:
                check(restore(f,buf,self.key,aid.encode())==row['digest'])
            data=buf.getvalue()
            if ext=='.png':
                check(data[:8]==b'\x89PNG\r\n\x1a\n' and int.from_bytes(data[16:20],'big')*int.from_bytes(data[20:24],'big')<=60000000,'图像过大或格式无效')
            return ('image' if ext=='.png' else 'text'),data

    def export_group(self,aid,directory):
        with self.access() as db:
            d=external(self.session.lab.root,directory)
            check(d.is_dir() and not any((a/'.agro-scope.json').exists() for a in (d,*d.parents)))
            records={r['id']:unseal(self.key,r['meta']) for r in db.execute('select * from assets where pid=?',(self.id,))}
            check(aid in records)
            batch=records[aid]['group'].partition(' / ')[0]
            check(batch,'请选择已归档计算批次中的一个结果文件')
            dest=d/('Agro-results-'+self.id[:10]+'-'+uid()[:8])
            dest.mkdir(mode=0o700)
            for k,m in records.items():
                prefix,sep,sub=m['group'].partition(' / ')
                if prefix==batch and sep:
                    folder=dest
                    for part in Path(sub).parts:
                        folder=folder/filename(part)
                        check(not link(folder))
                        folder.mkdir(exist_ok=True)
                    self._extract(db,k,folder)
            audit(db,self.session.login,'整批导出',self.id)
            return dest

    def _batch(self,db,created,folder,what):
        ids=[]
        group=what+' · '+uid()[:16]
        for p in sorted(folder.rglob('*')):
            check(not link(p) and folder.resolve() in p.resolve().parents,'禁止链接到其他目录')
            if p.is_dir():
                continue
            check(p.is_file() and p.stat().st_nlink==1,'只接收独立普通文件')
            ids.append(self._write(db,created,p,'计算结果',group+' / '+str(p.parent.relative_to(folder))))
        check(ids,'目录没有结果文件')
        self._event(db,'计算',group+' 已归档 %d 个文件'%len(ids))
        return ids

    def checkout(self,files,base):
        """An explicit plaintext boundary for tools that cannot consume the encrypted store."""
        d=external(self.session.lab.root,base)
        check(d.is_dir() and not any((p/'.agro-scope.json').exists() for p in (d,*d.parents)))
        with self.access(True) as db:
            job=uid()
            dest=d/('Agro-'+self.id[:10]+'-'+job[:10])
            dest.mkdir(mode=0o700)
            entries={}
            try:
                inputs=dest/'inputs'
                inputs.mkdir()
                (dest/'results').mkdir()
                for aid in files:
                    path=self._extract(db,aid,inputs)
                    entries[path.name]=db.execute('select digest from assets where id=? and pid=?',(aid,self.id)).fetchone()[0]
                history=[unseal(self.key,r[0]) for r in db.execute(
                         'select body from events where pid=? order by id',(self.id,))]
                context=json.dumps(dict(project=self.id,title=self.profile['title'],entries=history),
                                   ensure_ascii=False,indent=2).encode('utf8')
                (dest/'context.json').write_bytes(context)
                data=dict(project=self.id,title=self.profile['title'],job=job,inputs=entries,
                          context_sha256=hashlib.sha256(context).hexdigest())
                data['receipt']=seal(self.key,data).hex()
                (dest/'.agro-scope.json').write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf8')
                db.execute('insert into exchanges values(?,?,?,0)',(job,self.id,seal(self.key,str(dest))))
                self._event(db,'交接','新建明文交接目录 '+dest.name)
            except Exception:
                # Only files just created in our unique, private directory are eligible.
                for obj in dest.rglob('*'):
                    if obj.is_file() and not link(obj):
                        obj.unlink()
                raise
            return dest

    def collect(self,directory):
        from scope import verify
        folder=external(self.session.lab.root,directory)
        with self.writing() as (db,created):
            data=verify(folder)
            ticket=data.pop('receipt')
            check(data['project']==self.id and unseal(self.key,bytes.fromhex(ticket))==data,
                  '只能回收本课题签发的交接目录')
            row=db.execute('select path from exchanges where job=? and pid=? and closed=0',
                           (data['job'],self.id)).fetchone()
            check(row and unseal(self.key,row[0])==str(folder),'交接目录已移动、已回收或无效')
            db.execute('update exchanges set closed=1 where job=?',(data['job'],))
            return self._batch(db,created,folder/'results','课题交接')

    def run(self,mode,files):
        from jobs import execute
        with tempfile.TemporaryDirectory(prefix='agro-') as tmp:
            temp=Path(tmp)
            inputs=temp/'inputs'
            result=temp/'results'
            inputs.mkdir()
            result.mkdir()
            with self.access(True) as db:
                selected=[self._extract(db,aid,inputs) for aid in files]
                grant=(self.owner,self.session.version,self.id)
            execute(mode,selected,result)
            # A timed-out UI cannot read the files. An already running job may
            # finish writing only to its original project unless credentials changed.
            @contextmanager
            def finish():
                with self.session.lab.db() as db:
                    row=db.execute("""select p.profile from projects p join users u on u.id=p.owner
                        where u.id=? and u.version=? and p.id=? and u.role='student'
                        and u.wrapped is not null""",grant).fetchone()
                    check(row and grant[2]==self.id,'账号已重置，结果不能归档')
                    self.profile=unseal(self.key,row['profile'])
                    check(self.profile['id']==self.id)
                    yield db
            with self.writing(finish()) as (db,created):
                return self._batch(db,created,result,mode)
