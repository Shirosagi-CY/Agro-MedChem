"""Project-local, immutable SMILES registry. Only public structure depictions enter a chart."""
import base64
import csv
import io
import json
import math
import os
import re
import unicodedata

from vault import check, clean, seal, unseal, uid, stamp, audit


def _schema(db):
    # Do not use executescript, which would commit the caller's transaction.
    db.execute("""create table if not exists compound_cards(
        pid text not null, seq integer not null, token text not null, ts integer not null,
        body blob not null, primary key(pid,seq,token))""")
    db.execute('create index if not exists compound_at on compound_cards(pid,token,seq)')


def _guard(db,p,worker=False):
    if hasattr(p.session,'verify'):
        p.session.verify(db)
        check(p.guard and p.guard==p.session.active and
              (p.session.id==p.owner or p.session.role=='teacher'),'课题已切换，请重新打开')
    else:
        # Detached workers have just verified their task and project in worker.valid().
        check(p.profile.get('id')==p.id)
        if worker:
            check(db.execute("""select 1 from tasks t join running r on r.id=t.id
                join users u on u.id=t.uid where t.pid=? and t.uid=? and r.worker=?
                and t.version=u.version and u.wrapped is not null and t.state='running'""",
                (p.id,p.owner,os.getpid())).fetchone(),'后台任务授权已结束')
    check(db.execute('select 1 from projects where id=? and owner=?',(p.id,p.owner)).fetchone())
    _schema(db)


def version(db,p):
    """Get a small reference in an already authorized project/task transaction."""
    _guard(db,p)
    return db.execute('select coalesce(max(seq),0) from compound_cards where pid=?',(p.id,)).fetchone()[0]


def version_at(p,ts):
    """Legacy fallback. Second-resolution timestamps cannot disambiguate same-second edits."""
    with p.access() as db:
        _schema(db)
        return db.execute('select coalesce(max(seq),0) from compound_cards where pid=? and ts<?',
                          (p.id,ts)).fetchone()[0]


def current_version(p):
    with p.access() as db:
        return version(db,p)


def asset_version(p,aid):
    """Input originals use the current version. Do not infer a historical job's structure."""
    with p.access() as db:
        r=db.execute('select meta from assets where pid=? and id=?',(p.id,aid)).fetchone()
        check(r,'仅限当前课题的资料')
        data=unseal(p.key,r['meta'])
        if data.get('kind')=='实验表':
            from labdata import setup
            setup(db)
            meta=db.execute('select meta from experiment_sheets where pid=? and aid=?',(p.id,aid)).fetchone()
            if meta:return unseal(p.key,meta[0])['cards']
        if not data.get('group'):
            return None
        for t in db.execute('select id,request,report from tasks where pid=? and uid=?',(p.id,p.owner)):
            if aid in unseal(p.key,t['report']).get('outputs',[]):
                req=unseal(p.key,t['request'])
                check((req['pid'],req['id'])==(p.id,t['id']))
                return req.get('card_version',0)
        return 0


def _unpack(p,r):
    rec=unseal(p.key,r['body'])
    check((rec.get('pid'),rec.get('key'),rec.get('seq'))==(p.id,r['token'],r['seq']),'结构版本核验失败')
    return rec


def _latest(db,p,seq):
    check(type(seq) is int and 0<=seq<=version(db,p),'未知的课题结构版本')
    if not seq:
        return {}
    rows=db.execute("""select c.* from compound_cards c join
        (select token,max(seq) as last from compound_cards where pid=? and seq<=? group by token) latest
        on latest.token=c.token and latest.last=c.seq where c.pid=?""",(p.id,seq,p.id))
    out={}
    for r in rows:
        item=_unpack(p,r)
        if not item['removed']:
            check(item['code'] not in out,'结构编号冲突，请核对登记记录')
            out[item['code']]=item
    return out


def records(p,version=None):
    with p.access() as db:
        seq=_version(db,p) if version is None else version
        items=_latest(db,p,seq)
        return [items[k] for k in sorted(items,key=str.casefold)]


_version=version


def history(p,key=None):
    with p.access() as db:
        _schema(db)
        sql='select * from compound_cards where pid=?'
        args=[p.id]
        if key:
            sql+=' and token=?'
            args.append(key)
        return [_unpack(p,r) for r in db.execute(sql+' order by seq desc,token',args)]


def _public(item):
    return {k:item[k] for k in ('code','formula','mw','png','revision')}


def resolve(db,p,seq):
    """Resolve a task's saved version. Never send sample keys, SMILES or source data to a worker plot."""
    _guard(db,p,worker=True)
    return {code:_public(row) for code,row in _latest(db,p,seq).items()}


def snapshot(p,version=None):
    with p.access() as db:
        return resolve(db,p,_version(db,p) if version is None else version)


mapping=snapshot


def code_of(value):
    check(isinstance(value,str),'请按文字录入化合物编号')
    s=clean(value,96)
    check(not re.search(r'[\r\n\t]',s) and s not in ('__proto__','prototype','constructor'),
          '请核对编号，勿使用控制字符或保留字')
    return s


def depict(smiles):
    """Keep stereochemistry, salts, explicit isotopes and charge as entered. No normalization of chemistry."""
    check(isinstance(smiles,str),'请填写 SMILES')
    smiles=clean(smiles,2048)
    check(smiles.isascii() and not re.search(r'\s',smiles),'SMILES 请勿附加名称、空格或换行')
    try:
        from rdkit import Chem, rdBase
        from rdkit.Chem import Descriptors, rdMolDescriptors
        from rdkit.Chem.Draw import rdMolDraw2D as drawer
    except (ImportError,OSError):
        raise ValueError('当前 Python 未找到可用的 RDKit。请安装 --rdkit 后重启，旧结构卡仍可查看。') from None
    try:
        with rdBase.BlockLogs():
            mol=Chem.MolFromSmiles(smiles)
            if mol is None or not 0<mol.GetNumAtoms()<=500 or any(a.GetAtomicNum()==0 for a in mol.GetAtoms()):
                raise ValueError
            mw=float(Descriptors.MolWt(mol))
            if not math.isfinite(mw) or mw<=0:
                raise ValueError
            canonical=Chem.MolToSmiles(mol,isomericSmiles=True)
            formula=rdMolDescriptors.CalcMolFormula(mol)
            canvas=drawer.MolDraw2DCairo(528,300)
            opts=canvas.drawOptions()
            opts.includeMetadata=False
            opts.padding=.10
            drawer.PrepareAndDrawMolecule(canvas,mol)
            canvas.FinishDrawing()
            picture=canvas.GetDrawingText()
            if not picture.startswith(b'\x89PNG\r\n\x1a\n'):
                raise ValueError
    except Exception:
        raise ValueError('SMILES 无法解析或绘图。请核对键、支链、环与元素，不支持通配原子或超过 500 个原子的卡片。') from None
    return dict(smiles=smiles,canonical=canonical,formula=formula,mw=mw,rdkit=rdBase.rdkitVersion,
                png='data:image/png;base64,'+base64.b64encode(picture).decode('ascii'))


def _commit(db,p,rows,reason):
    if not rows:
        return []
    seq=version(db,p)+1
    now=stamp()
    for r in rows:
        r.update(pid=p.id,seq=seq,ts=now,action=reason)
        db.execute('insert into compound_cards(pid,seq,token,ts,body) values(?,?,?,?,?)',
                   (p.id,seq,r['key'],now,seal(p.key,r)))
    p._event(db,'结构登记','%s · %d 项 · 登记批次 %d'%(reason,len(rows),seq))
    audit(db,p.login,reason,p.id)
    return rows


def save_many(p,pairs,source='手动录入'):
    """All-or-nothing insert. Corrections need a separately reviewed single-item update."""
    with p.access(True):
        pass
    prepared={}
    for index,(code,smiles) in enumerate(pairs,1):
        code=code_of(code)
        check(code not in prepared,'第 %d 项的编号 %s 重复'%(index,code))
        try:
            prepared[code]=depict(smiles)
        except ValueError as exc:
            raise ValueError('编号 %s · %s'%(code,exc)) from None
    check(prepared,'请先填写化合物编号与 SMILES')
    with p.access(True) as db:
        existing=_latest(db,p,version(db,p))
        changes=[]
        for code,fields in prepared.items():
            if code in existing:
                check(existing[code]['canonical']==fields['canonical'],
                      '%s 已登记为另一结构。请单独选择该编号，核对后使用「更正结构」。本批未写入。'%code)
                continue
            changes.append(dict(fields,key=uid(),code=code,revision=1,removed=False,source=clean(source,180)))
        return _commit(db,p,changes,'新增结构')


def save(p,code,smiles):
    code=code_of(code)
    changed=save_many(p,[(code,smiles)])
    if changed:
        return changed[0]
    return next(row for row in records(p) if row['code']==code)


def _expected(items,code,revision,key=None):
    r=items.get(code_of(code))
    check(r and type(revision) is int and r['revision']==revision and (not key or key==r['key']),
          '编号或结构版本已改变，请刷新后重新核对')
    return r


def update(p,code,smiles,revision,key=None):
    with p.access(True):
        pass
    fields=depict(smiles)
    with p.access(True) as db:
        old=_expected(_latest(db,p,version(db,p)),code,revision,key)
        if old['canonical']==fields['canonical']:
            return old
        new=dict(old,revision=revision+1,source='手动更正',**fields)
        return _commit(db,p,[new],'更正结构')[0]


def remove(p,code,revision,key=None):
    with p.access(True) as db:
        old=_expected(_latest(db,p,version(db,p)),code,revision,key)
        return _commit(db,p,[dict(old,removed=True,revision=revision+1)],'停用结构')[0]


def rename(p,changes,expected=None):
    """Simultaneous renumbering including swaps. A sample keeps its immutable key."""
    with p.access(True) as db:
        seq=version(db,p)
        check(expected is None or seq==expected,'登记表已改变，请刷新后再改号')
        check(type(changes) is dict and changes,'请填写改号对照')
        changed={code_of(x):code_of(y) for x,y in changes.items()}
        check(len(changed)==len(changes),'原编号重复')
        entries=_latest(db,p,seq)
        check(set(changed)<=entries.keys(),'请核对原编号')
        final={changed.get(x,x) for x in entries}
        check(len(final)==len(entries),'改号后会出现重复编号，本批未写入')
        rows=[dict(entries[x],code=y,revision=entries[x]['revision']+1) for x,y in changed.items() if x!=y]
        return _commit(db,p,rows,'修改编号')


def parse(text):
    """Read two-column input or an exported SAR structures.csv, using its current display label."""
    check(isinstance(text,str) and 0<len(text)<=2_000_000,'请选择不超过 200 万字的结构表')
    lines=[s.strip('\r') for s in text.lstrip('\ufeff').splitlines() if s.strip()]
    check(lines,'没有可登记的结构')
    delimiter='\t' if '\t' in lines[0] else ',' if ',' in lines[0] else ''
    try:
        rows=list(csv.reader(lines,delimiter=delimiter,strict=True)) if delimiter else [s.split() for s in lines]
    except csv.Error:
        raise ValueError('结构表引号或分隔符错误') from None
    headers=[x.strip().casefold() for x in rows[0]]
    labels=('compound','化合物','化合物编号','编号','id','code')
    structures=('结构','smiles','异构 smiles','异构smiles')
    cols=[i for i,x in enumerate(headers) if x in labels]
    sm=[i for i,x in enumerate(headers) if x in structures]
    alt=[i for i,x in enumerate(headers) if x in ('label','新编号')]
    if cols and sm:
        check(len(cols)==len(sm)==1 and len(alt)<=1,'结构表表头不唯一')
        rows=rows[1:]
        ci,si,width=cols[0],sm[0],len(headers)
        ai=alt[0] if alt else None
    else:
        ci,si,ai,width=0,1,None,2
    def val(s):
        s=s.strip()
        return s[1:] if len(s)>1 and s[0]=="'" and s[1] in '=+-@' else s
    pairs=[]
    for i,row in enumerate(rows,1):
        if not any(x.strip() for x in row):
            continue
        check(len(row)==width,'第 %d 条的列数不符，请粘贴两列编号和 SMILES'%i)
        if ai is not None and not row[si].strip():
            continue  # Incomplete rows in SAR's exported template are not structural assignments.
        code=(val(row[ai]) if ai is not None else '') or val(row[ci])
        pairs.append((code_of(code),val(row[si])))
    check(pairs,'未找到已填写 SMILES 的结构')
    return pairs


def asset_pairs(p,aid):
    with p.access(True):
        pass
    typ,raw=p.preview(aid)
    check(typ=='text' and len(raw)<=2_000_000,'请使用 2 MB 内的结构 CSV、TSV 或 SAR 项目 JSON')
    try:
        text=raw.decode('utf-8-sig')
    except UnicodeError:
        raise ValueError('请使用 UTF-8 文本') from None
    if not text.lstrip().startswith('{'):
        return parse(text)
    obj=json.loads(text)
    check(type(obj) is dict and type(obj.get('entries')) is list,'请核对 SAR 项目 JSON')
    pairs=[]
    for r in obj['entries']:
        check(type(r) is dict and type(r.get('smiles')) is str,'请核对 SAR 的 SMILES 字段')
        if r['smiles'].strip():
            pairs.append((code_of(r.get('label') or r.get('compound')),r['smiles'].strip()))
    check(pairs,'没有可登记的结构')
    return pairs


def import_asset(p,aid):
    return save_many(p,asset_pairs(p,aid),'课题资料 '+aid[:10])
