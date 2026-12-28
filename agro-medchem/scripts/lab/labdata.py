"""Encrypted per-project labels, editable drafts and immutable submitted versions."""
from copy import deepcopy
import re
from vault import check,uid,seal,unseal,stamp,clean
import compounds

MODES={'screen':'抑制率初筛','diameter':'EC50 · 直径','rates':'EC50 · 已有抑制率'}
FORMATS={'abbr':'缩写','latin':'拉丁名','zh':'中文名'}
STAGES={'dock':'分子对接','dft':'DFT','md':'动力学'}
def stage(tool):
    if tool.startswith(('p11.','p15','p1.5')):return 'dft'
    if tool.startswith(('p12.','p13.','p14.')):return 'dock'
    if tool.startswith(('p2.','md.')):return 'md'
    return ''

def setup(db):
    db.execute('create table if not exists experiment_names(pid text primary key,body blob not null)')
    db.execute('''create table if not exists experiment_sheets(
       pid text not null,doc text not null,rev integer not null,ts integer not null,
       meta blob not null,body blob not null,aid text,primary key(pid,doc,rev))''')
    db.execute('create index if not exists sheet_asset on experiment_sheets(pid,aid)')

def field(s,n=90):
    s=clean(s,n)
    check(not any(c in s for c in '\n\t') and s[0] not in '=+@','名称须为单行文字')
    return s

def defaults():
    return dict(mode='abbr',fungi=[],compounds={},protein='',stages={})

def names_in(db,p):
    setup(db)
    r=db.execute('select body from experiment_names where pid=?',(p.id,)).fetchone()
    if not r:return defaults()
    body=unseal(p.key,r[0])
    check(body.pop('pid')==p.id)
    return body

def names(p):
    with p.access() as db:return names_in(db,p)

def short_name(latin):
    words=latin.split()
    return words[0][0].upper()+'.'+words[1][0].lower() if len(words)>=2 else ''

def write_names(p,obj):
    names=defaults()
    check(obj['mode'] in FORMATS)
    names['mode']=obj['mode']
    names['protein']=field(obj['protein']) if obj.get('protein','').strip() else ''
    check(len(obj['fungi'])<=500,'真菌标签最多 500 个')
    for f in obj['fungi']:
        zh=field(f['zh'],60)
        latin=field(f['latin']) if f['latin'].strip() else ''
        ab=f['abbr'].strip() or short_name(latin)
        for name in (latin,ab):
            check(not name or re.fullmatch(r'[A-Za-z0-9. ×\-\u00c0-\u024f()_]+',name),'拉丁名和缩写请用拉丁字母，可含空格、点号及连字符')
        row=dict(name=zh,zh=zh,latin=latin,abbr=field(ab,28) if ab else '')
        for k in ('zh','abbr','latin'):
            if row[k]:
                check(all(r[k].casefold()!=row[k].casefold() for r in names['fungi']),
                      '同一课题不能重复使用标签 '+row[k]+'，可手动补充区分字符')
        names['fungi'].append(row)
    def aliases(src):
        out={}
        for key,val in src.items():
            if val.strip():
                key=field(key)
                check(key not in out,'化合物编号重复')
                out[key]=field(val)
        check(len(out)<=1000 and len(set(out.values()))==len(out),'请为不同编号设置不同名称')
        return out
    names['compounds']=aliases(obj.get('compounds',{}))
    for tag,config in obj.get('stages',{}).items():
        check(tag in STAGES)
        prot=config['protein'].strip()
        different=aliases(config.get('compounds',{}))
        if prot or different:
            names['stages'][tag]=dict(protein=field(prot) if prot else '',compounds=different)
    with p.access(True) as db:
        setup(db)
        db.execute('insert or replace into experiment_names values(?,?)',(p.id,seal(p.key,dict(names,pid=p.id))))
        p._event(db,'实验记录','更新课题显示名称，登记真菌标签 %d 个。已保存的版本保持原关联。'%len(names['fungi']))
    return names

def capture(db,p,tool,files):
    """Used only after bind() checks the scope, within the task transaction."""
    n=names_in(db,p)
    context={}
    if tool.startswith(('assay.','ec50.','plots.')):
        if len(files)==1:
            r=db.execute('select * from experiment_sheets where pid=? and aid=? and rev>0',(p.id,files[0])).fetchone()
            if r:
                meta=unseal(p.key,r['meta'])
                n=meta['names']
                context.update(sheet=dict(doc=r['doc'],rev=r['rev'],name=meta['name']),card_version=meta['cards'])
        n={k:n[k] for k in ('mode','fungi','compounds','protein')}
        if n['fungi'] or n['compounds']:context['labels']=n
    t=stage(tool)
    if t:
        s=n['stages'].get(t,{})
        prot=s.get('protein') or n['protein']
        mapping={**n['compounds'],**s.get('compounds',{})}
        if prot or mapping:
            context['identity']=dict(stage=STAGES[t],protein=prot,compounds=mapping)
    return context

def describe(req):
    s=req.get('identity',{})
    text=[]
    if 'sheet' in req:
        a=req['sheet']
        text.append('实验表   '+a['name']+'   ·   V'+str(a['rev']))
    if s:
        text.append(s['stage']+'   ·   蛋白质   '+(s['protein'] or '未指定'))
        if s['compounds']:text.append('化合物显示名   '+'    '.join(k+' → '+v for k,v in s['compounds'].items()))
    return '\n'.join(text)

def metadata(doc,data,n,ver):
    return dict(doc=doc,mode=data['mode'],demo=bool(data.get('demo')),name=data['name'].strip() or MODES[data['mode']],
                cards=ver,names=n)

def save_draft(p,doc,data):
    check(re.fullmatch('[0-9a-f]{32}',doc) and data['mode'] in MODES)
    with p.access(True) as db:
        n=names_in(db,p)
        body=seal(p.key,dict(pid=p.id,doc=doc,rev=0,data=data))
        check(len(body)<=16*1024*1024,'当前草稿超过 16 MB，请拆分数据')
        meta=metadata(doc,data,n,compounds.version(db,p))
        db.execute('insert or replace into experiment_sheets values(?,?,?,?,?,?,NULL)',
                   (p.id,doc,0,stamp(),seal(p.key,meta),body))

def history(p,doc=None):
    with p.access() as db:
        setup(db)
        args=[p.id]
        where='pid=?'
        if doc:
            where+=' and doc=?'
            args.append(doc)
        if p.session.role!='student':where+=' and rev>0'
        rows=db.execute('select doc,rev,ts,aid,meta from experiment_sheets where '+where+' order by ts desc,rowid desc',args)
        return [dict(unseal(p.key,r['meta']),rev=r['rev'],ts=r['ts'],aid=r['aid']) for r in rows]

def load(p,doc,rev=0):
    with p.access() as db:
        setup(db)
        check(rev>0 or p.session.role=='student')
        row=db.execute('select body,meta from experiment_sheets where pid=? and doc=? and rev=?',(p.id,doc,rev)).fetchone()
        check(row,'当前课题没有该记录')
        obj=unseal(p.key,row['body'])
        check((obj['pid'],obj['doc'],obj['rev'])==(p.id,doc,rev))
        return obj['data'],unseal(p.key,row['meta'])

def snapshot(p,doc,data,path,expected,card_version):
    """Publish one checked workbook and its exact inputs atomically."""
    with p.writing() as (db,created):
        n=names_in(db,p)
        check(n==expected and card_version==compounds.version(db,p),'名称或结构版本已变更，请重新核对')
        r=db.execute('select body from experiment_sheets where pid=? and doc=? and rev=0',(p.id,doc)).fetchone()
        check(r and unseal(p.key,r[0])['data']==data,'数据刚刚更改，请重新核对后再归档')
        n['mode']=data['display']
        n['fungi']=[f for f in n['fungi'] if any(f['name']==b['fungus'] for b in data['blocks'])]
        codes={row[0].strip() for b in data['blocks'] for row in b['rows'] if row}
        n['compounds']={k:v for k,v in n['compounds'].items() if k in codes}
        n['stages']={}
        n['protein']=''
        rev=db.execute('select coalesce(max(rev),0)+1 from experiment_sheets where pid=? and doc=?',(p.id,doc)).fetchone()[0]
        aid=p._write(db,created,path,'实验表',name='Data-'+doc[:8]+'-V'+str(rev)+'.xlsx')
        meta=metadata(doc,data,n,card_version)
        db.execute('insert into experiment_sheets values(?,?,?,?,?,?,?)',
                   (p.id,doc,rev,stamp(),seal(p.key,meta),seal(p.key,dict(pid=p.id,doc=doc,rev=rev,data=data)),aid))
        p._event(db,'实验记录',('%s  ·  V%d   %s   %s'%(meta['name'],rev,MODES[data['mode']],
                '模拟数据' if meta['demo'] else '已保存输入'))+'   #'+doc[:8],card_version)
        return aid,rev
