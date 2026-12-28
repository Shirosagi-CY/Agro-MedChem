"""Local calculator bridge. No user code runs and previews never submit jobs."""
import json
from pathlib import Path
import os,subprocess,tempfile
from jobs import SCRIPTS,node
from runqueue import env
from vault import check

def compute(action,data,work=None):
    check(action in ('review','fit','read','save','demo'))
    options=env()
    if work:options.update(TMP=work,TEMP=work,TMPDIR=work)
    body=json.dumps(data,ensure_ascii=False,allow_nan=False).encode('utf8')
    check(len(body)<16*1024*1024,'录入数据太大，请分批处理')
    r=subprocess.run([node(),str(SCRIPTS/'assays'/'editor.mjs'),action],input=body,
        cwd=work or str(SCRIPTS/'assays'),env=options,capture_output=True,timeout=90,
        creationflags=subprocess.CREATE_NO_WINDOW if os.name=='nt' else 0)
    try:
        result=json.loads(r.stdout.decode('utf-8-sig'))
    except (ValueError,UnicodeError):
        raise ValueError('数据引擎无有效响应，请检查 Node.js、工作簿组件及输入内容。'+r.stderr.decode('utf8','replace')[:300])
    if not result.get('ok') or r.returncode:
        raise ValueError(str(result.get('message') or result.get('error') or '请检查原始记录')[:480])
    return result

def action(kind,data,book=None):
    if kind not in ('save','read'):return compute(kind,data)
    with tempfile.TemporaryDirectory(prefix='am-editor-') as work:
        f=Path(work)/'sheet.xlsx'
        if kind=='read':
            from workbook_view import parse_xlsx
            parse_xlsx(book)  # format and size checks only; importer reads the complete original.
            f.write_bytes(book)
        result=compute(kind,dict(data,file=str(f)),work)
        if kind=='save':
            check(f.is_file() and f.stat().st_size<=16*1024*1024,'生成的工作簿过大或不完整')
            result['book']=f.read_bytes()
        return result

def original(p,aid):
    import io
    from vault import restore,unseal
    with p.access() as conn:
        row=conn.execute('select * from assets where pid=? and id=?',(p.id,aid)).fetchone()
        check(row,'只能打开当前课题的资料')
        m=unseal(p.key,row['meta'])
        check(m['size']<=16*1024*1024 and m['name'].lower().endswith('.xlsx'),'请选择 16 MB 以内的 XLSX')
        buf=io.BytesIO()
        with p._path(aid).open('rb') as reader:
            check(restore(reader,buf,p.key,aid.encode())==row['digest'])
        return buf.getvalue(),m['name']
