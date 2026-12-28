"""Minimal MCP stdio. No model settings, filesystem tools, database path or lab password."""
import json
import socket
import sys
import time
from nacl.public import PrivateKey,PublicKey,Box
from connector import send,read,receive
from vault import check
import runqueue as q

S={'type':'string'}
TOOLS={
 'agro_connect':('Show a one-time pairing code. The student enters it in the current desktop project. Start a fresh agent session for each project.',{},[]),
 'agro_catalog':('List local workflows. Filter by ID or title.',{'query':S},[]),
 'agro_help':('Read parameter documentation for a workflow.',{'tool':S},['tool']),
 'agro_files':('Only current-grant attachments and results. Use the numeric file keys as strings.',{},[]),
 'agro_read':('Read an explicitly authorized short text excerpt.',{'file':S},['file']),
 'agro_submit':('Propose one job. Every external job requires confirmation on the desktop. Use stable request_id on retries.',
                {'tool':S,'params':{'type':'object'},'files':{'type':'array','items':S},'request_id':S},['tool','files','request_id']),
 'agro_status':('Check a job from this grant. Finished outputs become available through agro_files.',{'job':S},['job'])}


class Client:
    def __init__(self):
        self.listener=self.sock=None
        self.seq=0

    def call(self,name,args):
        _,keys,required=TOOLS[name]
        check(type(args)==dict and set(required)<=args.keys()<=keys.keys(),'参数不正确')
        if name=='agro_catalog':
            query=args.get('query','').casefold()
            return {k:[v['title'],v['risk']] for k,v in q.catalog().items() if query in (k+v['title']).casefold()}
        if name=='agro_help':
            return q.describe(args['tool'])
        if name=='agro_connect':
            check(not self.sock,'本会话已绑定，请另开独立会话')
            if self.listener:
                self.listener.close()
            self.listener=socket.socket()
            self.listener.bind(('127.0.0.1',0))
            self.listener.listen(1)
            self.listener.settimeout(1)
            self.private=PrivateKey.generate()
            self.deadline=time.monotonic()+180
            return {'code':str(self.listener.getsockname()[1])+'-'+bytes(self.private.public_key).hex(),
                    'instructions':'在 3 分钟内将配对码填入工作台的「外部连接」，由学生核对授权。此进程只允许一个课题。'}
        if not self.sock:
            check(self.listener and time.monotonic()<self.deadline,'请先请求配对码并在桌面确认')
            self.sock,_=self.listener.accept()
            self.listener.close()
            self.sock.settimeout(90)
            self.box=Box(self.private,PublicKey(read(self.sock,32)))
            check(receive(self.sock,self.box)['connected'])
        self.seq+=1
        send(self.sock,dict(name=name,args=args,seq=self.seq),self.box)
        result=receive(self.sock,self.box)
        check(result['seq']==self.seq)
        check('error' not in result,result.get('error',''))
        return result['data']


def main():
    client=Client()
    ready=False
    for line in sys.stdin.buffer:
        request={}
        try:
            check(len(line)<=500000)
            request=json.loads(line)
            if 'id' not in request:
                continue
            method=request['method']
            params=request.get('params',{})
            reply=dict(id=request['id'],jsonrpc='2.0')
            if method=='initialize':
                ver=params.get('protocolVersion')
                version=ver if ver in ('2024-11-05','2025-03-26','2025-06-18','2025-11-25') else '2025-06-18'
                reply['result']=dict(protocolVersion=version,capabilities={'tools':{}},serverInfo=dict(name='agro-medchem',version='2.2'))
                ready=True
            elif method=='ping':
                reply['result']={}
            elif ready and method=='tools/list':
                reply['result']={'tools':[dict(name=k,description=d,inputSchema=dict(type='object',properties=props,
                           required=required,additionalProperties=False)) for k,(d,props,required) in TOOLS.items()]}
            elif ready and method=='tools/call':
                failed=False
                try:
                    data=client.call(params['name'],params.get('arguments',{}))
                    text=json.dumps(data,ensure_ascii=False)
                except Exception as e:
                    failed=True
                    text=str(e)[:500] or '未连接或授权已结束。请新建会话再配对。'
                reply['result']=dict(isError=failed,content=[dict(type='text',text=text)])
            else:
                reply['error']=dict(code=-32601,message='Method not found or not initialized')
        except Exception:
            reply=dict(id=None,jsonrpc='2.0',error=dict(code=-32600,message='Invalid request'))
        sys.stdout.buffer.write((json.dumps(reply,ensure_ascii=False)+'\n').encode('utf8'))
        sys.stdout.buffer.flush()


if __name__=='__main__':
    main()
