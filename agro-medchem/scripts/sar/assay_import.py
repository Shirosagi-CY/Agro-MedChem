"""Read existing assay/EC50 outputs only. Never execute cells or read chart display values."""
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess

_DETAIL = ('化合物\t浓度\t浓度单位\t对象\t类型\t指标（单位）\t组号\tCK n\t处理 n\t'
           '抑制率 ± SD (%)\t复核提示\t抑制率均值 (%)\t样本 SD (百分点)').split('\t')
_EC = ['Toxic regression equation', '95% confidence interval', 'R²', '复核提示']
_NUM = r'[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][+-]?[0-9]+)?'


def _label(value):
    if (not isinstance(value, str) or not value or value != value.strip() or
            value[0] in '=+-@＝＋－＠' or re.search(r'[\x00-\x1f\x7f-\x9f\u200b-\u200f\u2028-\u202e\ufeff]', value)):
        raise ValueError('编号或条件为空、疑似公式或含额外空白')
    return value


def _number(n):
    if not re.fullmatch(_NUM, str(n)) or not math.isfinite(float(n)):
        raise ValueError('不是有限数值')
    return float(n)


def _mean_sd(text):
    parts = re.fullmatch(r'(' + _NUM + r')\s*±\s*(' + _NUM + r')', text)
    if not parts:
        raise ValueError('请使用“均值 ± SD”百分数点')
    return [_number(x) for x in parts.groups()]


def _tsv(path):
    # Legacy exports use literal tabs, not CSV quoting. Preserve IDs such as 0001.
    rows = [s.split('\t') for s in path.read_text('utf-8-sig').splitlines()]
    if len(rows) < 2:
        raise ValueError('没有测量数据')
    header = rows[0]
    common = {'demo': False, 'dose': '', 'condition': ''}
    if header[0] == '化合物名称' and len(header) > 1:
        if len(set(header[1:])) != len(header)-1:
            raise ValueError('真菌名称重复')
        for name in header[1:]:
            _label(name)
        kind = 'matrix'
        # The released matrices have no explicit demo flag. Mark matching examples conservatively.
        common['demo'] = header[1:] == ['真菌甲', '真菌乙'] and [r[0] for r in rows[1:]] == ['C1','C2','C3','C4']
    elif header == _DETAIL:
        kind = 'detail'
        common['demo'] = all(r[0].startswith('示例 ') for r in rows[1:])
    elif header[:2] == ['Fungi','Compound'] and header[3:] in (_EC,['Fit method']+_EC[1:]):
        m = re.fullmatch(r'EC50 \((.+)\)',header[2])
        if not m:
            raise ValueError('请核实 EC50 浓度单位')
        kind = 'ec50'
        common['unit'] = _label(m.group(1))
    else:
        raise ValueError('无法识别该技能抑制率或 EC50 结果 TSV 表头，请提供原始汇总表')
    note = 'TSV 为舍入结果，未携带完整的示例标记'
    compounds = set()
    ck_groups = {}
    out = []
    for i,row in enumerate(rows[1:],2):
        try:
            if len(row) != len(header):
                raise ValueError('列数与表头不一致')
            base = dict(common, origin='第 %d 行' % i)
            if kind == 'matrix':
                if row[0] in compounds:
                    raise ValueError('同一矩阵编号重复')
                compounds.add(_label(row[0]))
                for target, text in zip(header[1:],row[1:]):
                    if not text:
                        continue
                    avg,sd = _mean_sd(text)
                    out.append(dict(base,compound=row[0],target=target,value=avg,sd=sd,note=note))
            elif kind == 'detail':
                compound,amount,unit,target,method,metric,key,nck,n,display,msg,mean,sd = row
                if bool(amount) != bool(unit) or (amount and _number(amount) < 0):
                    raise ValueError('浓度与单位应成对，浓度不能为负')
                if nck not in ('2','3') or n not in ('2','3'):
                    raise ValueError('请核对重复数')
                if msg:
                    _label(msg)
                condition = ' / '.join(map(_label, (method,metric,key)))
                if ck_groups.setdefault(key.upper(), (target,condition,nck)) != (target,condition,nck):
                    raise ValueError('同一 CK 组的条件不一致')
                if any(abs(x-_number(y)) > .005001 for x,y in zip(_mean_sd(display),(mean,sd))):
                    raise ValueError('显示值与六位小数统计列不一致')
                out.append(dict(base,compound=compound,target=target,dose=(amount+' '+_label(unit)) if amount else '',
                                value=_number(mean),sd=_number(sd),condition=condition,note=note,
                                warning=msg,review=bool(msg and not re.fullmatch(r'(?:未填浓度|含负值)',msg))))
            else:
                target,compound,mean,equation,ci,r2,msg = row
                if msg:
                    _label(msg)
                if mean == 'n.a.':
                    raise ValueError('%s / %s 无有效 EC50，%s' % (target,compound,msg or '请核对原始拟合'))
                score = _number(r2)
                if not 0 <= score <= 1:
                    raise ValueError('R² 超出范围')
                if header[3]=='Fit method' and equation not in ('4PL (absolute 50%)','Prism (as supplied)'):
                    raise ValueError('未识别拟合方法')
                method='4PL (absolute 50%)' if equation=='4PL (absolute 50%)' else ''
                if score < .9 and 'R²' not in msg:
                    msg += ('。' if msg else '') + ('R² 低于 0.80，强烈建议补充实验数据或重新实验确认'
                                                if score < .8 else 'R² 低于 0.90，建议慎重使用')
                important = [s for s in msg.split('。') if s and not s.startswith('R² 低于') and s!='含负抑制率']
                data = dict(base,endpoint='ec50',target=target,compound=compound,value=_number(mean),
                            warning=msg,review=bool(important),note=note)
                data['condition']=method
                if '模拟数据' in msg.split('。'):
                    data['demo']=True
                if ci != 'n.a.':
                    pair = re.fullmatch(r'(' + _NUM + r')\s+-\s+(' + _NUM + r')', ci)
                    if not pair:
                        raise ValueError('95% 置信区间格式错误')
                    data['low'],data['high'] = map(_number,pair.groups())
                out.append(data)
        except ValueError as exc:
            raise ValueError('%s 第 %d 行，%s' % (path.name,i,exc)) from exc
    return out


# Invoke only our installed readers. Workbook contents and file names never form code.
# readData / loadEC reject formulas in measurement cells and recalculate from raw inputs.
_READER = r"""
import {pathToFileURL} from 'node:url';
const [assays,ec,file] = process.argv.slice(2);
try {
  const {readData,checked,open} = await import(pathToFileURL(assays).href);
  const {loadEC,prepare} = await import(pathToFileURL(ec).href);
  const {r2Warning} = await import(pathToFileURL(ec.replace(/ec50\.mjs$/,'ec50-fit.mjs')).href);
  const w = await open(file);
  const sheets=w.worksheets.items.map(s=>s.name);
  const detailed=sheets.includes('对照记录') || sheets.includes('处理记录');
  const diameter=sheets.includes('直径录入');
  if(diameter&&(!sheets.includes('论文结果')||!sheets.includes('拟合底稿')))
    throw Error('请先在工作台核对直径并选择拟合方法，再导入已拟合的结果表。');
  const isEC=diameter || sheets.includes('抑制率录入') || sheets.includes('Prism 数据') ||
    (sheets.length===1 && ['B7','B11'].some(a=>w.worksheets.getItemAt(0).getRange(a).values[0][0]==='真菌菌种'));
  let rows=[];
  if (isEC) {
    const d=await loadEC(file);
    if(diameter){
      const {checkDiameterReport}=await import(pathToFileURL(ec.replace(/ec50\.mjs$/,'diameter.mjs')).href);
      checkDiameterReport(w,d.diameter);
    }
    prepare({...d,unit:d.unit??'未注明',digits:4,capacity:Math.max(6,...d.groups.map(g=>g.rows.length))});
    for (const g of [...d.groups,...d.imported]) {
      const f=g.fit, pending=!f && (d.pending || !d.unit);
      const warning=f?f.warnings.join('。'):[pending?'请核对原始浓度单位':'',r2Warning(g.r)].filter(Boolean).join('。');
      rows.push({compound:g.compound,target:g.fungus,endpoint:'ec50',unit:d.unit??'未注明',
        value:f?f.ec50:10**g.x,low:f?f.lower:10**g.l,high:f?f.upper:10**g.u,
        demo:!!d.diameter?.demo,
        origin:diameter?'CK 与处理直径，逐次抑制率拟合':f?'抑制率录入，原始点拟合':'Prism 数据，对数换算',
        condition:f && d.method==='sigmoid'?'4PL (absolute 50%)':'',
        warning,review:!!pending || !!f?.warnings.some(s=>!s.includes('有负抑制率')&&!s.startsWith('R² 低于'))});
    }
  } else {
    if (detailed && sheets.some(s=>!['对照记录','处理记录','论文结果','填写说明'].includes(s)))
      throw Error('检测到额外工作表，请先核实数据范围');
    if (detailed && (!sheets.includes('对照记录') || !sheets.includes('处理记录')))
      throw Error('对照记录和处理记录不完整');
    const d=await readData(file,'analyze');
    if(d.groups) {
      for(const g of d.groups) for(const r of g.rows) rows.push({
        demo:!!d.demo,compound:r.key,target:g.name,value:100*r.rates.mean,sd:100*r.rates.sd,
        warning:[g.values.filter(Number.isFinite).length===1?'本区仅一次 CK':'',
          r.rates.values.some(v=>v<0)?'含负抑制率，原值已保留':''].filter(Boolean).join('。'),
        origin:'简表原始读数'});
    } else {
      for(const r of checked(d).results) rows.push({
        demo:d.mode==='demo',compound:r.compound,target:r.ck.target,value:100*r.rate,sd:100*r.rateSD,
        condition:[r.ck.type,r.ck.metric+'（'+(r.ck.unit==='计数比'?'%':r.ck.unit)+'）',r.ck.id].join(' / '),
        dose:r.dose==null?'':r.dose+' '+r.doseUnit,warning:r.negative?'含负抑制率，原值已保留':'',
        origin:'处理记录第 '+r.row+' 行'+(r.ck.unit==='计数比'?'，逐次计数比':'')});
    }
  }
  process.stdout.write(JSON.stringify(rows));
} catch (e) {console.error(e.message);process.exitCode=1;}
"""


def _xlsx(path):
    home = Path.home()/'.cache'/'codex-runtimes'/'codex-primary-runtime'/'dependencies'/'node'/'bin'
    binary = 'node.exe' if os.name == 'nt' else 'node'
    system = shutil.which(binary)
    bundled = str(home/binary) if (home/binary).is_file() else None
    portable = os.getenv('ASSAY_BACKEND') == 'portable'
    node = os.getenv('SAR_NODE') or ((system or bundled) if portable else (bundled or system))
    if not node:
        raise ValueError('请安装 Node.js 或设置 SAR_NODE 指向 node 可执行文件。也可直接使用原汇总 TSV。')
    helpers = Path(__file__).resolve().parents[1]/'assays'
    args = [node, '--input-type=module', '-', str(helpers/'assay.mjs'), str(helpers/'ec50.mjs'), str(path.resolve())]
    try:
        r = subprocess.run(args,input=_READER.encode('utf-8'),capture_output=True,timeout=150,check=False)
    except (OSError,subprocess.TimeoutExpired) as exc:
        raise ValueError('工作簿读取失败，请核对 SAR_NODE 与文件，或使用同批次 TSV') from exc
    if r.returncode:
        raise ValueError(path.name+' 读取失败，'+r.stderr.decode('utf-8','replace').strip()[-600:])
    return json.loads(r.stdout.decode('utf-8'))


def read(path):
    """Return flat per-compound records. Percentages are percentage points, no clipping."""
    path = Path(path)
    loader = {'.xlsx':_xlsx, '.tsv':_tsv}.get(path.suffix.lower())
    if not loader:
        raise ValueError('请给出技能产出的抑制率或 EC50 的 .xlsx 或 .tsv 文件')
    rows = loader(path)
    if not rows:
        raise ValueError('未找到有效测量结果')
    seen = set()
    for row in rows:
        row['source'] = path.name+' · '+row.pop('origin')
        label = row['source']+' '+_label(row['compound'])+' / '+_label(row['target'])
        row.setdefault('dose','')
        row.setdefault('condition','')
        row.setdefault('review',False)
        row.setdefault('demo',False)
        row.setdefault('endpoint','inhibition')
        warnings = [row.get('warning',''),row.pop('note','')]
        if re.fullmatch(r'真菌 \d+|未注明', row['target']):
            warnings.append('真菌名称为占位符，请核对')
            row['review'] = True
        if row['value'] is None:
            raise ValueError(label+' 无有效估计，'+(row['warning'] or '请核对原表'))
        row['value'] = v = _number(row['value'])
        if row['endpoint'] == 'ec50':
            row['direction'] = 'lower'
            if v <= 0:
                raise ValueError(label+' EC50 须为正，请核对未舍入原值')
            if row['unit'] == '未注明':
                row['review'] = True
            if row.get('low') is None or row.get('high') is None:
                row.pop('low',None)
                row.pop('high',None)
                warnings.append('缺少有效置信区间')
                row['review'] = True
            elif not 0 < _number(row['low']) <= v <= _number(row['high']):
                raise ValueError(label+' 置信限无效，请使用原工作簿复算')
        else:
            row.update(unit='%',direction='higher')
            if v > 100 or _number(row['sd']) < 0:
                raise ValueError(label+' 需核对抑制率或 SD')
            if not row['dose']:
                warnings.append('源表缺少浓度，请确认同一处理条件')
        row['warning'] = '。'.join(w for w in warnings if w)
        key = tuple(row[k] for k in ('target','compound','endpoint','condition','dose','unit'))
        if key in seen:
            raise ValueError(label+' 同一条件下有重复结果')
        seen.add(key)
    return rows
