"""Immutable input IDs, editable display IDs, versioned structures and measurements."""
import csv
import hashlib
import json
import math
import re
import uuid
from pathlib import Path
from chemistry import standard


def require(valid, msg):
    if not valid:
        raise ValueError(msg)


def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def read(p):
    return json.loads(Path(p).read_text(encoding='utf-8-sig'))


def write(p, obj):
    Path(p).write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False), encoding='utf8')


def text(v):
    t = str(v if v is not None else '').strip()
    require(len(t) <= 4096 and not any(ord(c)<32 for c in t), '单元格过长或包含控制字符')
    return t


def flag(v):
    if isinstance(v, bool):
        return v
    t = text(v).lower()
    require(t in ('','0','1','false','true','否','是','yes','no'), '布尔标志应为是或否')
    return t in ('1','true','是','yes')


def num(v):
    x = float(v)
    require(math.isfinite(x), '数值必须有限')
    return x


def valid_dose(v):
    if re.fullmatch(r'[+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?',v):
        return False
    match=re.fullmatch(r'([+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)\s*([A-Za-zμµ%％]+(?:[/·. \-A-Za-z0-9μµ⁻¹]+)?)',v)
    return bool(match and num(match[1])>0)


def safe(v):
    # Do not let spreadsheet programs interpret data as formulas.
    if isinstance(v,str) and v.lstrip().startswith(('=','+','-','@','\t','\r')):
        return "'"+v
    return v


def table(p, fields, rows):
    with Path(p).open('x', encoding='utf-8-sig', newline='') as f:
        out = csv.writer(f, delimiter='\t' if Path(p).suffix=='.tsv' else ',')
        out.writerow(fields)
        for r in rows:
            out.writerow(safe(r.get(k,'')) for k in fields)


LABELS = {'编号':'compound','化合物编号':'compound','化合物':'compound','新编号':'label','结构':'smiles',
          '真菌':'target','指标':'endpoint','数值':'value','单位':'unit','浓度':'dose','条件':'condition',
          '方向':'direction','模拟':'demo','备注':'note','取代基':'note','对照编号':'reference','来源':'source',
          '标准差':'sd','下限':'low','上限':'high','方法':'method','参数':'metric','方案':'protocol','状态':'status'}


def records(p, required):
    with Path(p).open(encoding='utf-8-sig', newline='') as f:
        rows = csv.reader(f, delimiter='\t' if Path(p).suffix.lower()=='.tsv' else ',', strict=True)
        keys = [LABELS.get(text(k), text(k).lower()) for k in next(rows, [])]
        require(len(set(keys))==len(keys) and set(required)<=set(keys), str(p)+' 表头重复或缺少 '+' / '.join(required))
        out=[]
        for i,row in enumerate(rows,2):
            if not any(text(c) for c in row):
                continue
            require(len(row)==len(keys), '%s 第 %d 行列数不符'%(p,i))
            out.append({k:text(v[1:] if len(v)>1 and v[0]=="'" and v[1] in '=+-@' else v)
                        for k,v in zip(keys,row)})
    return out


def activity(path, default_dose, force_demo):
    custom = path.suffix.lower()=='.csv'
    if custom:
        data = records(path, ['compound','target','endpoint','value','unit'])
    else:
        import assay_import
        data = assay_import.read(path)
    require(data, str(path)+' 中没有可用记录')
    batch=digest(path)
    rows=[]
    for i,r in enumerate(data,2):
        try:
            z={k:text(r.get(k)) for k in ('compound','target','endpoint','unit','dose','condition','direction','source','warning')}
            for k in ('compound','target','endpoint'):
                require(z[k],'未填写 '+k)
            z['source']=z['source'] or path.name
            z['batch']=batch
            z['demo']=force_demo or flag(r.get('demo'))
            e=z['endpoint'].lower().replace('₅₀','50')
            z['endpoint']=e={'抑制率':'inhibition','初筛':'inhibition','ec₅₀':'ec50'}.get(e,e)
            z['direction']={'高':'higher','低':'lower','越高越强':'higher','越低越强':'lower'}.get(z['direction'],z['direction'])
            expected={'ec50':'lower','inhibition':'higher'}.get(e)
            if expected:
                require(not z['direction'] or z['direction']==expected, '指标方向相反')
                z['direction']=expected
            require(z['direction'] in ('lower','higher'), '其他指标需填 higher 或 lower')
            z['review']=flag(r.get('review'))
            def warn(reason):
                z['warning']=(z['warning']+' '+reason).strip()
                z['review']=True
            if e=='inhibition':
                require(z['unit'] in ('%','％'),'抑制率须按百分数点录入，如 73.5')
                z['unit']='%'
                z['dose']=z['dose'] or default_dose
                if not z['dose']:
                    z['review_before_dose']=z['review']
                    warn('缺少初筛浓度，暂不比较。')
                elif not valid_dose(z['dose']):
                    warn('需要正浓度值和单位，暂不比较。')
            if z['unit'].lower() in ('','?','未注明','未知','unknown','未提供'):
                warn('未确认单位。')
            raw=text(r['value'])
            z['qualifier']=raw[0] if raw[:1] in ('<','>','≤','≥') else ''
            if z['qualifier']:
                warn('仅给出界限，不作点估计比较。')
                raw=raw[1:].lstrip('=')
            z['value']=v=num(raw)
            if e=='ec50':
                require(v>0,'EC50 应为正值')
            if e=='inhibition' and v>100:
                warn('抑制率超过 100%，复核原始读数。')
            for k in ('sd','low','high'):
                if text(r.get(k)):
                    z[k]=num(r[k])
            require(z.get('sd',0)>=0, '标准差应非负')
            if 'low' in z or 'high' in z:
                require('low' in z and 'high' in z and z['low']<=v<=z['high'] and
                        (e!='ec50' or z['low']>0),'区间与点估计不符')
            if 'review_before_dose' in z and (z['qualifier'] or v>100):
                z['review_before_dose']=True
            rows.append(z)
        except (KeyError,TypeError,ValueError) as err:
            raise ValueError('%s 数据记录 %d，%s'%(path.name,i,err))
    return rows


def identify(entries, name):
    name=text(name)
    require(name, '缺少化合物编号')
    for item in entries:
        if name==item['key'] or name in item['aliases']:
            return item
    return None


def update(entries, changes, approvals):
    seen=set()
    for data in changes:
        code=text(data.get('compound'))
        key=text(data.get('key'))
        current=identify(entries,key or code)
        if key:
            require(current is not None and key==current['key'] and code==current['compound'],
                    '固定标识或原编号被改动，请填写新编号列')
        if current is None:
            current=dict(key=uuid.uuid4().hex,compound=code,label=code,aliases=[code],smiles='',canonical='',
                         revision=0,history=[],note='',reference='',warnings=[],stereo='')
            entries.append(current)
        require(current['key'] not in seen, '结构表重复登记 '+code)
        seen.add(current['key'])
        label=text(data.get('label')) or current['label']
        other=identify(entries,label)
        require(other in (None,current), '新编号已被其他样品或其历史编号占用 '+label)
        smi=text(data.get('smiles',current['smiles']))
        require(smi or not current['canonical'], '不能清空已确认结构 '+code)
        info=standard(smi) if smi else {'canonical':'','stereo':'','warnings':[]}
        changed=info['canonical']!=current['canonical']
        if changed and current['canonical']:
            require(current['key'] in approvals or flag(data.get('confirm')),
                    code+' 的结构发生改变。确认为同一样品的勘误才可勾选确认，或 --confirm-correction '+current['key']+'。新样品请另建编号。')
        new_note=text(data.get('note',current['note']))
        if changed and current['canonical'] and new_note==current['note']:
            new_note=''
        if changed or smi!=current['smiles'] or label!=current['label'] or new_note!=current['note']:
            current['history'].append(dict(label=label,smiles=smi,canonical=info['canonical'],
                revision=current['revision']+int(changed),note=new_note))
        if label not in current['aliases']:
            current['aliases'].append(label)
        current.update(info)
        current.update(label=label,smiles=smi,note=new_note,revision=current['revision']+int(changed))
    for data in changes:
        if 'reference' not in data:
            continue
        item=identify(entries,data['compound'])
        ref=text(data['reference'])
        target=identify(entries,ref) if ref else None
        require(not ref or (target and target is not item), '对照编号无效 '+ref)
        item['reference']=target['key'] if target else ''


def project(a):
    a.dose=text(a.dose)
    require(not a.dose or valid_dose(a.dose),'--dose 需要正浓度和单位，如 "10 mg/L"')
    base=None
    old=None
    if a.previous:
        p=a.previous/'project.json'
        old=read(p)
        require(old['schema']=='agro-sar-1' and digest(p)==read(a.previous/'receipt.json')['project_sha256'],
                '上次项目被改动，请用原件和编辑表')
        base=digest(p)
        for x in old['entries']:
            require(re.fullmatch('[a-f0-9]{32}',x['key']) is not None,'无效的样品标识')
            if x['canonical']:
                require(standard(x['smiles'])['canonical']==x['canonical'], '结构规范化结果有变化，请复核')
    doc=old or dict(schema='agro-sar-1',entries=[],measurements=[],evidence=[],lead='',mode='off',explain=False)
    doc['parent']=base
    es=doc['entries']
    if a.structures:
        update(es,records(a.structures,['compound','smiles']),a.confirm_correction)
    if a.edit:
        edit=read(a.edit)
        require(isinstance(edit,dict) and isinstance(edit.get('entries'),list) and
                all(isinstance(x,dict) for x in edit['entries']),'登记文件需要样品列表')
        require(base and edit.get('base')==base and edit.get('schema')=='agro-sar-edit-1','请从对应版本的项目继续编辑')
        require({x['key'] for x in edit['entries'] if x.get('key')}=={x['key'] for x in es},'编辑文件中原有记录不全')
        update(es,edit['entries'],a.confirm_correction)
        lead=identify(es,edit['lead']) if edit.get('lead') else None
        require(not edit.get('lead') or lead,'先导编号无效')
        doc.update(mode=edit['mode'],explain=flag(edit['explain']),lead=lead['key'] if lead else '')
    if a.replace_activity:
        require(a.activity,'需要替换用的新表')
        doc['measurements']=[]
    imported={z['batch'] for z in doc['measurements']}
    for path in a.activity:
        require(digest(path) not in imported,'本次或此前已导入同一份实验表')
        rows=activity(path,a.dose,a.demo)
        imported.add(rows[0]['batch'])
        for r in rows:
            item=identify(es,r['compound'])
            if not item:
                update(es,[dict(compound=r['compound'])],[])
                item=identify(es,r['compound'])
            r.update(key=item['key'],input_revision=item['revision'])
            doc['measurements'].append(r)
    if a.dose:
        for r in doc['measurements']:
            if r['endpoint']=='inhibition' and not r['dose']:
                r['dose']=a.dose
                r['warning']=r['warning'].replace('缺少初筛浓度，暂不比较。','').strip()
                r['review']=r.get('review_before_dose',True)
    if a.lead is not None:
        item=identify(es,a.lead) if a.lead else None
        require(not a.lead or item,'找不到指定的先导化合物')
        doc['lead']=item['key'] if item else ''
    require(not doc['lead'] or doc['lead'] in {e['key'] for e in es},'先导标识无效')
    if a.mode is not None:
        doc['mode']=a.mode
    if a.explain is not None:
        doc['explain']=a.explain
    for e in es:
        cached=doc.get('quantum_cache',{}).get(e['key'])
        if cached and (cached['revision']!=e['revision'] or cached['canonical']!=e['canonical']):
            del doc['quantum_cache'][e['key']]
    require(doc['mode'] in ('off','simple','medium','deep'),'未知层次')
    return doc
