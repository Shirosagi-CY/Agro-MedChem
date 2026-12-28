"""Match measurements by experiment and calculations by identity, revision and protocol."""
from collections import defaultdict
import itertools
import shutil
from chemistry import standard, pair, details
from registry import require, text, num, records, digest, identify, update, read, flag
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors


def import_evidence(doc,args):
    incoming=[]
    es=doc['entries']
    if args.pyd_results:
        from pyd import read_live
        incoming=read_live(args.pyd_results)
        for row in incoming:
            item=identify(es,row['compound'])
            if not item or not item['canonical']:
                update(es,[dict(compound=row['compound'],smiles=row['smiles'])],[])
    for file in args.calculations:
        required=['compound','smiles','method','metric','unit','protocol','value','status','source']
        for row in records(file,required):
            require(all(row.get(k) for k in required),'计算表缺少必要字段，请核对来源和方案')
            context=(row['source']+' '+row['protocol']).lower()
            if flag(row.get('demo')) or any(t in context for t in ('synthetic','模拟数据','合成数据','预演','演示数据')):
                row['status']='PREVIEW'
            row['file_sha256']=digest(file)
            incoming.append(row)
    for row in incoming:
        item=identify(es,row['compound'])
        require(item is not None,'请先登记计算样品 '+row['compound'])
        row.update(value=num(row['value']),key=item['key'],canonical=standard(row['smiles'])['canonical'])
        require(row['status'] in ('PASS','REVIEW','PREVIEW','FAIL'),'计算状态未识别')
        row['warning']=text(row.get('warning'))
        row['revision']=item['revision'] if row['canonical']==item['canonical'] else None
        if row not in doc['evidence']:
            doc['evidence'].append(row)


def descriptors(doc,args,out,notes):
    cache=doc.setdefault('quantum_cache',{})
    failures=doc.setdefault('quantum_errors',{})
    receipt=read(args.previous/'receipt.json')['files'] if args.previous else {}
    result={}
    for e in doc['entries']:
        key,s=e['key'],e['canonical']
        if not s or doc['mode'] not in ('medium','deep'):
            continue
        d=details(s)
        mol=Chem.MolFromSmiles(s)
        d['labute_asa']=rdMolDescriptors.CalcLabuteASA(mol)
        d['branch_C']=sum(a.GetAtomicNum()==6 and a.GetDegree()>=3 and
                          a.GetHybridization()==Chem.HybridizationType.SP3 for a in mol.GetAtoms())
        result[key]=d
        if doc['mode']!='deep':
            continue
        previous=cache.get(key,{})
        if previous.get('revision')==e['revision'] and previous.get('canonical')==s and not args.recompute:
            q=previous['values']
            # A re-rendered report can travel with the original, verified single-point evidence.
            src=args.previous/'xtb'/key
            if src.is_dir():
                dest=out/'xtb'/key
                dest.mkdir(parents=True)
                for name in ('result.json','input.xyz','preparation.json','xtb.log','xtbout.json'):
                    fp=src/name
                    require(not fp.is_symlink() and digest(fp)==receipt.get('xtb/'+key+'/'+name),
                            '上版 xTB 证据已改变，请复核或明确重新计算')
                    shutil.copyfile(fp,dest/name)
            else:
                notes.append(e['label']+' 使用项目中保留的 xTB 数值，原始日志见此前深入版。')
        elif args.mode!='deep':
            prior=failures.get(key,{})
            if prior.get('revision')==e['revision']:
                notes.append(e['label']+' 的 xTB 未通过，保留二维结果。'+prior['message'])
            else:
                notes.append(e['label']+' 尚未做本版 xTB。需在调用时明确指定 --mode deep。')
            continue
        else:
            import quantum
            cache.pop(key,None)
            failures.pop(key,None)
            try:
                q=quantum.calculate(s,out/'xtb'/key,args.xtb)
                cache[key]=dict(canonical=s,revision=e['revision'],values=q)
            except (ValueError,RuntimeError,OSError,OverflowError) as err:
                failures[key]=dict(revision=e['revision'],message=str(err))
                notes.append(e['label']+' 的 xTB 未通过，保留二维结果。'+str(err))
                continue
        d['xtb']=q
    return result


def delta(x):
    return ('%+.4g'%x) if x else '0'


def structure(a,b,kind,d):
    lines=[]
    if kind=='same':
        return ['两条记录属于同一规范结构，测值差异不能归因于取代基。']
    if kind=='uncertain':
        return ['立体信息不足，仅保留测值对照，不能解释构型效应。']
    if kind=='enantiomer':
        lines.append('对映体具有相同的二维连接和芳香体系。若测值不同，可检视手性环境中的结合姿势和暴露差异。')
    elif kind=='ez':
        lines.append('双键两侧基团的空间朝向改变，可能影响接触和构象可及性。相同的二维参数不能排除几何效应。')
    elif kind=='diastereomer':
        lines.append('多个基团的相对朝向可能同时变化，不能把差异归于单个手性位点。')
    if a not in d or b not in d:
        return lines
    x,y=d[a],d[b]
    tags=[('clogp','cLogP'),('tpsa','TPSA'),('mr','摩尔折射率'),('aromatic_rings','芳香环数'),
          ('aromatic_atoms','芳香原子数'),('branch_C','支化 sp³ 碳数'),('labute_asa','近似表面积')]
    dif=[n+' '+delta(y[k]-x[k])+(' Å²' if k in ('tpsa','labute_asa') else '') for k,n in tags if abs(x[k]-y[k])>1e-6]
    lines.append('相对前者，'+'，'.join(dif)+'。' if dif else '两者的 cLogP、TPSA、摩尔折射率、芳香环计数、碳支化和近似表面积均相同。')
    if dif:
        if x['aromatic_rings']==y['aromatic_rings'] and x['aromatic_atoms']==y['aromatic_atoms']:
            lines.append('芳香环及芳香原子计数未变，不能将测值差异解释为增加了芳香环。')
        if abs(y['labute_asa']-x['labute_asa'])>1e-6:
            lines.append('表面积和支化只能提示整体尺寸与拥挤程度，局部位阻还取决于结合取向。')
        if abs(y['clogp']-x['clogp'])>.05:
            lines.append('分配倾向改变也可能影响溶解性和实际暴露，不能单独归为结合变化。')
    if all('charge_min' in v for v in (x,y)):
        lines.append('重原子 Gasteiger 电荷范围从 [%.3f, %.3f] 到 [%.3f, %.3f] e，极值可能来自不同原子。'%(
            x['charge_min'],x['charge_max'],y['charge_min'],y['charge_max']))
    q,r=x.get('xtb'),y.get('xtb')
    if q and r:
        if kind=='enantiomer':
            lines.append('两份 xTB 输入分别生成构象。非手性气相下，镜像等构象的标量性质相同，独立构象的数值差不作活性解释。')
        elif any(q[k]!=r[k] for k in ('method','version','charge','uhf','phase','forcefield')):
            lines.append('xTB 方法、版本、预优化方案或电荷态不一致，不直接比较。')
        else:
            msg='气相 GFN2-xTB 能隙 %.3f → %.3f eV'%(q['gap_eV'],r['gap_eV'])
            if q['charge']==0:
                msg+='，偶极矩 %.3f → %.3f D'%(q['dipole_D'],r['dipole_D'])
            lines.append(msg+'。单构象电子性质可用于提出极性或电子分布假设，不能直接预测抑制率或 EC50。')
    return lines


def matched(rows,left,right,notes):
    by=defaultdict(lambda:defaultdict(list))
    for row in rows:
        if row['key'] in (left,right):
            g=tuple(row[k] for k in ('batch','demo','target','endpoint','dose','unit','condition','direction'))
            by[g][row['key']].append(row)
    results=[]
    for g,values in by.items():
        if left not in values or right not in values:
            continue
        if len(values[left])!=1 or len(values[right])!=1:
            notes.append(g[2]+' / '+g[3]+' 同一条件有重复汇总，请区分时点或批次。')
            continue
        a,b=values[left][0],values[right][0]
        if a['review'] or b['review']:
            continue
        u,v=a['value'],b['value']
        diff=v-u
        direction=((v>u)-(v<u))*(1 if a['direction']=='higher' else -1)
        unit=a['unit']
        ratio=None
        if a['endpoint']=='ec50':
            ratio=u/v
            message='EC50 %.5g → %.5g %s，前者与后者的浓度比为 %.3g'%(u,v,unit,ratio)
            if 'low' in a and 'low' in b and max(a['low'],b['low'])<=min(a['high'],b['high']):
                message+='，两区间有重叠'
            if 'low' not in a or 'low' not in b:
                message+='，区间资料不完整'
        else:
            name='抑制率' if a['endpoint']=='inhibition' else a['endpoint']
            message='%s %.5g → %.5g %s，变化 %s %s'%(name,u,v,unit,delta(diff),'个百分点' if unit=='%' else unit)
        message+={0:'，两点估计相等。',1:'，后者的点估计对应较强活性。',-1:'，前者的点估计对应较强活性。'}[direction]
        context=' · '.join(k for k in [a['target'],a['dose'],a['condition']] if k)
        results.append(dict(target=a['target'],context=context,endpoint=a['endpoint'],demo=a['demo'],message=message,
                            left=u,right=v,unit=unit,difference=diff,ratio=ratio,polarity=direction,
                            source_a=a['source'],source_b=b['source'],batch=a['batch']))
    return results


def explain(calc,a,b,observations,kind):
    grouped=defaultdict(lambda:defaultdict(list))
    for row in calc:
        if row['key'] in (a,b):
            grouped[tuple(row[k] for k in ('method','metric','unit','protocol'))][row['key']].append(row)
    lines=[]
    unpaired=defaultdict(list)
    for (method,metric,unit,protocol),vals in grouped.items():
        if len(vals[a])!=1 or len(vals[b])!=1:
            if metric not in unpaired[method]:
                unpaired[method].append(metric)
            continue
        x,y=vals[a][0],vals[b][0]
        msg='%s %s %.4g → %.4g %s'%(method,metric,x['value'],y['value'],unit)
        if any(q['status']!='PASS' for q in (x,y)):
            lines.append(msg+'，含待复核项，不作排序。')
            continue
        comparisons=[]
        for r in observations:
            if r['demo'] or kind in ('same','uncertain'):
                continue
            sign=r['polarity']
            if not sign or y['value']==x['value']:
                continue
            bigger=y['value']>x['value']
            label=r['context']+' '+('抑制率' if r['endpoint']=='inhibition' else r['endpoint'])
            if (method,metric) in (('Vina','score'),('MM/PBSA','total'),('MM/GBSA','total')):
                same=(not bigger)==(sign>0)
                comparisons.append(label+'与较低评分或端点估计的方向'+('相符' if same else '相反'))
            elif method=='MD' and metric in ('pose_RMSD','nHbond','occupancy','B173_O16','D91_O16'):
                comparisons.append(label+'中活性点估计较强的一方，该指标较'+('高' if bigger==(sign>0) else '低'))
        lines.append(msg+'。'+('。'.join(comparisons)+'。' if comparisons else ''))
    for method,metrics in unpaired.items():
        lines.append(method+' 的 '+'、'.join(metrics)+' 缺少同方案的唯一成对结果。')
    methods={k[0] for k in grouped}
    if 'DFT' in methods:
        lines.append('前线轨道和表面静电势描述电子性质，方向与活性无固定对应。'+
                     ('单一对映体的 DFT 与映射电荷不能充当另一构型的独立活性证据。' if kind=='enantiomer' else '比较时还需核对构象、相态及局部接触。'))
    if 'Vina' in methods:
        lines.append('对接评分只描述所选姿势。小分差、受体模型和姿势筛选均会影响排序，不换算为活性倍数。')
    if 'MD' in methods:
        lines.append('姿势 RMSD 描述相对参考姿势的偏移。氢键占有率只描述特定接触，两者均不能直接给出结合亲和力。')
    if methods & {'MM/PBSA','MM/GBSA'}:
        lines.append('端点估计受选窗、溶剂模型和统计漂移影响。保留冲突结果，不按活性挑选模型。')
    if not grouped:
        lines.append('没有匹配当前版本的计算数据。')
    elif not any(not r['demo'] for r in observations):
        lines.append('没有同条件的实测活性配对，不判断计算与实验的一致性。')
    return lines


def comparisons(doc,args,out):
    notes=[]
    es=doc['entries']
    desc=descriptors(doc,args,out,notes)
    index={e['key']:e for e in es}
    valid=[]
    if doc['explain']:
        for r in doc['evidence']:
            e=index[r['key']]
            if (e['canonical'] and e['canonical']==r['canonical'] and e['revision']==r['revision']
                    and r['status'] in ('PASS','REVIEW') and not e['warnings']):
                valid.append(dict(r,label=e['label']))
            else:
                notes.append(e['label']+' 的 '+r['method']+' '+r['metric']+' 未匹配当前结构版本、构型或计算状态，已隔离。')
    names=[e['label'] for e in es if not e['canonical']]
    for e in es:
        if e['revision']>1 and any(r['key']==e['key'] and r['input_revision']!=e['revision'] for r in doc['measurements']):
            notes.append(e['label']+' 已按同一样品勘误，保留更正前采集的实验记录。请核对原始编号和版本历史。')
    if names:
        notes.append('待补 SMILES 的编号为 '+'、'.join(names)+'。')
    if not doc['measurements']:
        notes.append('没有导入生物活性数据。')
    if any(m['demo'] for m in doc['measurements']):
        notes.append('含模拟记录，不能作为实测数据引用。')
    if any(m['review'] for m in doc['measurements']):
        notes.append('标为复核的记录不会进入数值比较。')
    pairs=[]
    if doc['mode']!='off' or doc['explain']:
        selected=[e['key'] for e in es if e['canonical']]
        refs=[(e['reference'] or doc['lead'],e['key']) for e in es if (e['reference'] or doc['lead']) and (e['reference'] or doc['lead'])!=e['key']]
        if not refs and len(selected)>25:
            notes.append('超过 25 个结构，请指定先导物或逐个填写对照编号，避免无关的全配对。')
        candidates=refs if refs or len(selected)>25 else itertools.combinations(selected,2)
        for a,b in candidates:
            if not (a in selected and b in selected):
                notes.append(index[a]['label']+' 与 '+index[b]['label']+' 缺少结构，未比较。')
                continue
            x,y=index[a],index[b]
            relation=pair(x['canonical'],y['canonical'])
            kind=relation['kind']
            obs=matched(doc['measurements'],a,b,notes)
            lines=[]
            rationale=[]
            if doc['mode']!='off':
                lines=[relation['summary']]+relation['warnings']
                if x['note'] or y['note']:
                    lines.append('样品备注为 '+(x['note'] or '未提供')+' → '+(y['note'] or '未提供')+'。')
                lines+=structure(a,b,kind,desc)
                for (target,demo),items in itertools.groupby(sorted(obs,key=lambda z:(z['target'],z['demo'])),key=lambda z:(z['target'],z['demo'])):
                    scores={z['polarity'] for z in items} - {0}
                    if len(scores)>1:
                        lines.append(target+' 的不同指标或条件呈反向变化，应分开讨论各终点及测量条件。')
                if not obs:
                    lines.append('缺少同批次、同条件且通过复核的成对数据，只描述结构。')
            if doc['explain']:
                rationale=explain(valid,a,b,obs,kind)
            pairs.append(dict(left=x['label'],right=y['label'],kind=kind,structure=lines,observations=obs,calculation=rationale))
    return dict(pairs=pairs,descriptors=desc,calculations=valid,notes=list(dict.fromkeys(notes)))
