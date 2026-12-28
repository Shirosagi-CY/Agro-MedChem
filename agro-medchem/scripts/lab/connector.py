"""One external stdio session, one reviewed set of files, one project. Loopback only."""
import json
import socket
import threading
import time
from nacl.public import Box, PrivateKey, PublicKey
import assistant
import conversations as chat
import runqueue as q
from vault import check, uid, audit


def send(sock,payload,box):
    raw=bytes(box.encrypt(json.dumps(payload,ensure_ascii=False,allow_nan=False).encode()))
    check(len(raw)<=2000000,'响应过大，请缩小范围')
    sock.sendall(len(raw).to_bytes(4,'big')+raw)


def read(sock,n):
    parts=bytearray()
    while len(parts)<n:
        block=sock.recv(n-len(parts))
        if not block:
            raise EOFError
        parts+=block
    return bytes(parts)


def receive(sock,box):
    n=int.from_bytes(read(sock,4),'big')
    check(0<n<=2000000)
    return json.loads(box.decrypt(read(sock,n)))


class Grant:
    def __init__(self,p,cid,ids,whole=False,share=False):
        self.p,self.cid,self.share,self.whole=p,cid,share,whole
        self.files=assistant.scope(p,ids,whole)
        self.jobs={}
        self.id=uid()
        self.closed=threading.Event()
        self.until=time.monotonic()+900
        self.sock=None
        with p.access(True) as db:
            chat.bind(db,p,cid)
            audit(db,p.login,'授权外部会话',self.id)

    def alive(self):
        return bool(not self.closed.is_set() and self.p.session.key and
               self.p.guard==self.p.session.active and time.monotonic()<self.until)

    def close(self):
        self.closed.set()
        if self.sock:
            try:
                self.sock.shutdown(socket.SHUT_RDWR)
            except OSError:
                pass
            self.sock.close()

    def call(self,name,args):
        with chat.passive(self.p):
            check(self.alive(),'授权已结束，需在新会话重新配对')
            with self.p.access(True) as db:
                chat.bind(db,self.p,self.cid)
            if name=='agro_files':
                return {k:{'path':v['path'],'bytes':v['size']} for k,v in self.files.items()}
            if name=='agro_read':
                check(self.share,'本次没有授权读取文本摘录')
                return assistant.excerpt(self.p,self.files[args['file']]['id'])
            if name=='agro_submit':
                check(not set(args)-{'tool','files','params','request_id'})
                keys=args['files']
                check(type(keys)==list and all(k in self.files for k in keys))
                ids=[self.files[k]['id'] for k in keys]
                if args['tool'] not in q.IDS:
                    assistant.consistent(self.p,ids,self.whole,self.files)
                nonce=args.get('request_id') or uid()
                check(type(nonce)==str and len(nonce)<=64)
                jid=q.submit(self.p,self.cid,args['tool'],ids,args.get('params',{}),self.whole,
                             confirm=True,nonce=self.id+nonce)
                self.jobs[jid]=True
                return {'job':jid,'notice':'请在当前工作台的任务队列中核对并确认。'}
            if name=='agro_status':
                jid=args['job']
                check(jid in self.jobs)
                job=q.listing(self.p,jid)
                outputs=job['report'].get('outputs',[])
                if outputs and self.jobs[jid] is True:
                    self.jobs[jid]=False
                    self.files=assistant.scope(self.p,[x['id'] for x in self.files.values()]+outputs,False)
                return {'state':job['state'],'output_count':len(outputs),
                        'message':job['report'].get('message','') if self.share else ''}
            raise ValueError('未授权的操作')

    def pair(self,code):
        port,key=code.strip().split('-',1)
        check(1024<=int(port)<=65535 and len(key)==64,'配对码不正确')
        local=PrivateKey.generate()
        box=Box(local,PublicKey(bytes.fromhex(key)))
        self.sock=socket.create_connection(('127.0.0.1',int(port)),timeout=3)
        self.sock.sendall(bytes(local.public_key))
        send(self.sock,{'connected':True},box)
        self.sock.settimeout(90)
        threading.Thread(target=self._serve,args=(box,),daemon=True).start()

    def _serve(self,box):
        import select
        seq=0
        try:
            while self.alive():
                if not select.select([self.sock],[],[],0.5)[0]:
                    continue
                req=receive(self.sock,box)
                seq+=1
                check(req['seq']==seq)
                try:
                    result={'data':self.call(req['name'],req['args'])}
                except (ValueError,KeyError,TypeError) as e:
                    result={'error':str(e)[:400]}
                check(self.alive())
                send(self.sock,dict(result,seq=seq),box)
        except Exception:
            pass
        finally:
            self.close()
