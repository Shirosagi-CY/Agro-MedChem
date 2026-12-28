"""Offline Chinese P2.6.4 PDF / SVG / PNG / CSV. Sealed synthetic audit directories only."""
from pathlib import Path
from argparse import ArgumentParser
import sys,csv,shutil,html
import states,minimize,audit264 as audit,watch263 as watch
from mw import read,sha,require
from graphics264 import Page,ROUTE,NAMES,L,R,INK,TEAL,PALE,MUTED,RED,BLUE
import fitz

def read_csv(path):
    if not path.exists():
        return []
    with path.open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))


def load(root):
    m=minimize.verify_files(root)
    a=read(root/'audit.json')
    require(m['schema']==a['schema']==audit.SCHEMA and m['mode']==a['mode']=='SYNTHETIC'
            and a['source']==m['source'] and a['route']==m['route'] and
            all(m[k]==a[k]==v for k,v in watch.FLAGS.items()) and tuple(a['members'])==NAMES,
            'Expected a sealed zero-step audit')
    curves={}
    for name,data in a['members'].items():
        g=read(root/name/'handoff.json')
        rows=read_csv(root/name/'atoms.csv')
        e=g['endpoint']
        flags=g['stage_states']
        require(g==data['handoff'] and g['source']['batch']==a['source'] and
            g['source']['atom_map']==sha(root/name/'atoms.csv') and not any(g[k] for k in
            ('production_ready','permit_execution','may_prepare_production','real_checkpoint','real_coordinates'))
            and list(flags)==a['phases'] and bool(e)==all(v=='PASS' for v in flags.values()),
            'Inconsistent gate')
        require(len(rows)==42 and [int(r['member_row']) for r in rows]==list(range(1,43))
            and [int(r['reference_row']) for r in rows[27:29]]==([28,29] if name==NAMES[0] else [29,28])
            and all(r['parent_system']==rows[8]['system_row'] for r in rows[27:29]),'Report atom mapping mismatch')
        if e:
            require(e['member']==name and e['phase']==a['phases'][-1] and e['synthetic'] and not e['restartable']
                and e['check']=='TEST_PAIR_VERIFIED' and e['identity']['cip']['13']==name[0]
                and e['step']==data['stages'][e['phase']]['planned_last'] and
                e['archived_cpt_dump']==sha(root/name/'test-cpt-dump.txt.gz'),'Inconsistent pair')
        data['rows']=rows
        curves[name]=read_csv(root/name/'curves.csv')
    return a,curves


def issue(m):
    return next((v for v in m['handoff']['stage_states'].values() if v!='PASS'),'PASS')


def decision(m,k):
    return m['stages'].get(k,{}).get('decision',{})


def fmt(x,n=2):
    return '—' if x is None else ('%.*f'%(n,x))


def overview(p,records,extra):
    p.header('平衡预演验收与生产交接','简化模式 B    /    结果总览')
    p.rect(L,99,R-L,74,PALE)
    p.text(L+13,122,'合成时序仅用于验证判断逻辑。两个体系均未获生产许可。',13,TEAL,True)
    p.text(L+13,144,'本轮只做静态输入检查、时序回放及测试终点配对。未运行 Gaussian、最小化或动力学积分。',9.2)
    p.text(L+13,160,'两个配体分别保留全氢对接坐标。真实 RESP2(0.5) 电荷、结构与参数审批、真实 EM3 和平衡终点仍待补齐。',8.8)
    p.head(206,'按成员独立判定')
    rows=[]
    for a,_ in records:
        for n,m in a['members'].items():
            last=a['phases'][-1]
            d=decision(m,last)
            stats=d.get('pressure',{})
            neff=min((v['effective'] for v in stats.values()),default=None)
            e=m['handoff']['endpoint']
            hint=next((q['decision'].get('suggest_ps',0) for q in m['stages'].values() if q['status']!='PASS'),0)
            rows.append([ROUTE[a['route']],n,issue(m),fmt(d.get('metrics',{}).get('pressure_bar',{}).get('mean')),
                         fmt(neff),('建议 +%g ps'%hint if hint else '—'),('%g ps'%e['time_ps'] if e else '未生成')])
    p.table(219,['路线','成员','筛查','均压 / bar','有效块下限','待办','测试配对'],rows,[72,65,70,74,80,85,74],22)
    p.notes(351,['均压和有效块数取最后一段 NPT 的判定窗口。建议时长仅作提示，没有自动加时或更改结果。',
      'PASS 表示合成用例通过。EXTEND 表示需补足统计证据。FAILED、REVIEW 或中断均禁止交接。'])
    p.head(408,'对照测试' if extra else '如何读图')
    if extra:
        rows=[]
        for a,_ in extra:
            for n,m in a['members'].items():
                tags=[u for s in m['stages'].values() for u in s['outliers']]
                fail=[q for s in m['stages'].values() for q in s['decision']['reasons']]
                if fail:
                    event=next((s['decision'].get('first_issue') for s in m['stages'].values() if s['decision'].get('first_issue')),None)
                    trace=('%g ps   '%event['time_ps'] if event and 'time_ps' in event else '')+fail[0].split(' neighbors=')[0]
                elif tags:
                    t=tags[0]
                    trace='%g ps   %s  %.2f'%(t['time_ps'],t['metric'],t['raw'])
                else:
                    trace='已核对测试终点' if m['handoff']['endpoint'] else '未配对'
                rows.append([ROUTE[a['route']],a['source_case']+' / '+a['source'][:5],n,issue(m),trace])
        p.table(421,['路线','场景','成员','筛查','核验记录'],rows,[65,87,55,66,254],20)
        p.notes(580,['对照用例与主结果分别封存，不能借用其他批次的测试终点。场景及来源摘要见随附 data 目录。'])
    else:
        p.notes(438,['热力学和结构图使用相同横轴，左侧为 R-Pyd，右侧为 S-Pyd。同一行共享纵轴范围。',
          '判定窗口见各阶段的统计表。区间左开右闭，跨阶段不重复计数。',
          '曲线仅为可视化汇总。判断使用原始样本。空白表示无可用数据，不进行插值或补零。'],21)
    p.head(622,'从预演到正式生产还缺什么')
    p.notes(647,['01    补齐双相计算、拟合和电荷映射，重建并复核拓扑、编号、质子化及结构。确认真实 EM3 末帧。',
       '02    独立审核实际平衡日志、能量和轨迹，核对无约束终段的模拟步数、波动、接触与结构身份。',
       '03    交叉验证真实末帧、完整 CPT、拓扑和运行输入。与中途恢复点隔离，并保留积分器及耦合历史。'],21)
    p.line(L,718,R,718)
    p.notes(740,['归档  /  data 中保留绘图 CSV、分块数据、审计结果与逐原子映射。figures 中提供 SVG 和 300 dpi PNG。',
       '本报告不能用于比较对映体亲和力或真实平衡程度。合成序列的长度不构成实际模拟时长。'])


def matrix(p,a,serial):
    p.header('阶段设置与验收明细',serial+'   /   '+ROUTE[a['route']]+'   /   '+a['source_case'])
    cfg=a['protocol']
    t=a['thresholds']
    com=cfg['common']
    p.notes(102,['时间步长 %g fs    /    V-rescale   %g K    /    目标压力 %g bar    /    能量每 %g ps、结构每 %g ps 采样'%(
            1000*com['dt_ps'],com['temperature_K'],com['pressure_bar'],com['energy_ps'],com['trajectory_ps'])])
    sel={'heavy':'重原子','backbone':'骨架','ca':'Cα','none':'无'}
    rows=[]
    for k in a['phases']:
        q=cfg[k]
        def name(key):
            return sel[q[key]]+('  %g'%q[key+'_k'] if q[key]!='none' else '')
        rows.append([k,'%g'%q['duration_ps'],name('protein'),name('ligand'),q['pcoupl'] if k!='NVT' else '关闭',
                 '%g'%q['tau_p_ps'] if k!='NVT' else '—'])
    y=p.table(116,['阶段','时长 / ps','蛋白约束','配体约束','控压','τp / ps'],rows,[61,67,94,94,137,68])
    p.notes(y+16,['位置约束力常数单位为 kJ/(mol·nm²)。仅 NVT 生成初速度，后续继承前段状态。'])
    y+=43
    p.head(y,'窗口均值与半窗变化')
    rows=[]
    alerts=[]
    for n,m in a['members'].items():
        for k,flag in m['handoff']['stage_states'].items():
            d=decision(m,k)
            metrics=d.get('metrics',{})
            def val(field,key='mean',digits=2):
                return fmt(metrics.get(field,{}).get(key),digits)
            window='%g–%g'%(d['window_start_ps'],d['window_end_ps']) if metrics else '—'
            rows.append([n[0]+'  '+k,flag,window,val('T_Protein_LIG_K'),val('T_Water_and_ions_K'),
                val('density_kg_m3'),val('density_kg_m3','relative_pct',3),val('volume_nm3','relative_pct',3),
                val('ligand_A','mean',3),val('backbone_A','mean',3)])
            if d.get('reasons') or d.get('warnings'):
                where=d.get('first_issue',{}).get('time_ps')
                alerts.append(n+'   '+k+('   %g ps'%where if where is not None else '')+'    '+', '.join(d.get('reasons',[])+d.get('warnings',[])))
            for u in m['stages'].get(k,{}).get('outliers',[])[:1]:
                alerts.append('%s  %s   %g ps    %s    %.3f    %s'%(n,k,u['time_ps'],u['metric'],u['raw'],u['flag']))
    y=p.table(y+11,['成员','状态','窗口 / ps','T1 / K','T2 / K','ρ','Δρ %','ΔV %','配体 Å','骨架 Å'],rows,[53,65,74,54,54,58,48,48,50,50],18)
    y=p.notes(y+17,['T1 为蛋白与配体，T2 为水与离子。ρ 单位为 kg/m³。Δ 为前后半窗均值差的绝对值相对全窗均值。',
          '配体及骨架两列为 RMSD。缺失项以横线表示。事件明细留在 audit.json，原始样本与测试终点分开保存。'])
    p.head(y+9,'异常复核   /   '+a['outlier_policy'])
    p.notes(y+29,(alerts or ['没有触发警告或拦截。'])[:3])
    if a['route']=='simple':
        p.head(464,'短窗压力统计   /   为何均压达标仍可能需要延长')
        p.notes(486,['10 ps 块仅有 8 个，若连续块相关，有效块数还会减少。下表列出两种分块的有效块数和均值误差。'])
        rr=[]
        for n,m in a['members'].items():
            q=decision(m,'NPT').get('pressure',{})
            if q:
                ne=min(r['effective'] for r in q.values())
                rr.append([n,fmt(q['5']['effective']),fmt(q['10']['effective']),fmt(max(r['se'] for r in q.values()),3),
                    fmt(max(abs(r['lag1']) for r in q.values()),3),'不足' if ne<t['min_effective'] else '达到'])
        p.table(498,['成员','5 ps 有效块','10 ps 有效块','最大 SE / bar','最大 |lag1|','有效块要求'],rr or [['无完整样本']],[75,92,92,95,85,88])
        p.notes(578,['未达到统计要求的体系不生成测试终点。单次压力尖峰保留在原始数据里，不因其峰值单独拒绝。'])
    p.head(611,'本批次的筛查条件')
    p.notes(633,[
       '两组温度的均值偏差、半窗变化和组间差均 ≤ %g K。NVT 不以均压判定。'%t['temp_K'],
       ('NPT1 密度相对差 ≤ %g%%，其余 '%t['density1_pct'] if a['route']=='standard' else '')+'NPT 密度与体积相对差 ≤ %g%%。体积块内波动 ≤ %g%%。'%(t['density_pct'],t['oscillation_pct']),
       '末段均压容差为 max(%g bar, 2 SE)。两种块长均需有效块数 ≥ %g、|一阶相关| < %g，最大 SE ≤ %g bar。'%(t['pressure_floor_bar'],t['min_effective'],t['lag1_limit'],t['pressure_se_bar']),
       '势能半窗差超过合并标准误 3 倍且持续同向时建议延长。另查密度与体积趋势、压力振幅增长。',
       '配体持续 %g ps 超过 %g Å 提醒，超过 %g Å 复核。末段配体或骨架半窗变化超过 %g Å 复核。'%(t['hold_ps'],t['warn_A'],t['pause_A'],t['drift_A']),
       '保留全部原值。孤立温压尖峰只供敏感性比较。编号、手性、氢归属、时间缺口和检查点异常均拦截。',
       '单段 NPT 仅作快速初筛。短时间内无法排除慢漂移或稀有构象变化。' if a['route']=='simple' else '前两段 NPT 用于松弛。仅参考无位置约束的最后一段进行终点筛查。'],21)

def endpoint(p,a,serial):
    p.header('终点复核与交接清单',serial+'   /   '+ROUTE[a['route']]+'   /   '+a['source_case'])
    k=a['phases'][-1]
    p.head(109,'末段压力   /   '+k)
    rows=[]
    contacts=[]
    for n,m in a['members'].items():
        d=decision(m,k)
        for length,q in sorted(d.get('pressure',{}).items(),key=lambda x:float(x[0])):
            rows.append([n,length,q['blocks'],fmt(q['mean'],3),fmt(q['se'],3),fmt(q['effective']),fmt(q['lag1'],3),
                  fmt(d.get('pressure_tolerance_bar'))])
        c=d.get('contacts',{})
        for key in sorted(x[:-8] for x in c if x.endswith('_contact')):
            contacts.append([n,key,fmt(100*c[key+'_contact'],1),fmt(100*c[key+'_O16_hbond'],1)])
    p.table(121,['成员','块长 ps','块数','均值 bar','SE bar','有效块数','一阶相关','容差 bar'],rows or [['无末段统计']],[69,64,53,66,65,71,70,69])
    p.notes(238,['SE 由分块均值和估计有效块数计算。两种分块中取更大的 SE 作为压力判定依据。'])
    p.head(267,'判定窗内的接触与氢键占比')
    for i,n in enumerate(NAMES):
        subset=[x for x in contacts if x[0]==n]
        x=L+271*i
        p.rect(x,279,256,19,INK)
        for off,txt in [(7,n),(103,'接触 / %'),(175,'O16 氢键 / %')]:
            p.text(x+off,292,txt,8.5,'#FFFFFF',True)
        for j,row in enumerate(subset[:4]):
            y=298+j*18
            p.rect(x,y,256,18,PALE if j%2==0 else '#F4F7F9')
            for off,txt in zip((7,105,184),row[1:]):
                p.text(x+off,y+13,txt)
        if not subset:
            p.text(x+7,317,'无末段数据',9,MUTED)
    p.notes(386,['接触按最近重原子距离 ≤ 4 Å。对 O16 的氢键要求供受体距离 ≤ 3.5 Å、D–H···A 夹角 ≥ 150°。',
        '每个成员最多列出前四个残基。完整列表见 audit.json。合成几何只用于测试分析程序。'])
    p.head(431,'原子与电荷映射   /   全体系从 1 开始编号')
    rows=[]
    for n,m in a['members'].items():
        g=m['handoff']
        pair=g['endpoint']
        r,s=m['rows'][27:29]
        rows.append([n,m['atom_count'],m['hydrogens'],m['fit'],pair['identity']['cip']['13'] if pair else '未配对',
              r['system_row']+' / '+s['system_row'],r['parent_system'],r['reference_row']+' / '+s['reference_row']])
    p.table(444,['成员','原子数','溶质氢','拟合组','末帧 C13','H28 / H29','母碳 C9','R 参考行'],rows,[57,72,56,55,67,92,63,65])
    p.notes(521,['每个配体 42 个原子。R 参考行只指导电荷映射，S 保留自己的坐标和拓扑顺序。电荷列仍为预演占位。'])
    p.head(549,'测试终点配对   /   正式交接已阻止')
    for i,(n,m) in enumerate(a['members'].items()):
        g=m['handoff']
        e=g['endpoint']
        y=562+i*65
        p.rect(L,y,R-L,58,'#F2F6F9')
        seeds=a['seeds'][n]
        msg=('%s    %d 步    %g ps    C9 符号 %d    方向核对 %d 处'%(k,e['step'],e['time_ps'],e['identity']['c9_sign'],e['identity']['orientation_count'])
             if e else issue(m)+'    未生成测试终点')
        p.text(L+7,y+15,n+'     '+msg,9,TEAL if e else RED,True)
        p.text(L+7,y+32,'原始构象  '+m['pose_id']+'       gen / ld 种子  %d / %d      映射 SHA-256 前缀  '%(seeds['gen_seed'],seeds['ld_seed'])+g['source']['atom_map'][:16],8,MUTED)
        p.text(L+7,y+48,('最大回读差    坐标 %.2g nm     速度 %.2g nm/ps     盒矩阵 %.2g nm'%(
              e['max_dump_delta_x_nm'],e['max_dump_delta_v_nm_ps'],e['max_dump_delta_box_nm']) if e else '各阶段记录    '+'     '.join(q+' '+v for q,v in g['stage_states'].items())),8.4)
    p.notes(712,['带编号的测试 G96 由合成模型重建。测试速度取零步回读值乘以 1.003，仅用于检查速度数组。',
       '临时 CPT 只含测试状态，核对后只保留文本转储与摘要。无法用于续算。正式终点需要完整的真实检查点。',
       'handoff.json 记录文件摘要、来源、未满足条件与生产禁行标记。当前批次来源清单的 SHA-256 如下。'])
    p.text(L,767,a['source'],8.5,INK,True)


def generate(args):
    out=args.out.resolve()
    roots=[x.resolve() for x in args.audit+args.control]
    require(len(roots)==len(set(roots)),'Repeated audit directory')
    require(1<=len(args.audit)<=2 and len(args.control)<=3 and not out.exists() and not args.out.is_symlink()
            and all(out!=x and out not in x.parents and x not in out.parents for x in roots),'Use fresh output, 1-2 audits and up to 3 controls')
    records=[load(x) for x in roots]
    main=records[:len(args.audit)]
    ids=['%02d'%(i+1) for i in range(len(main))]+['C%d'%(i+1) for i in range(len(args.control))]
    out.mkdir(parents=True)
    (out/'figures').mkdir()
    sources={}
    for idx,root,(a,_) in zip(ids,roots,records):
        dst=out/'data'/idx
        sources[idx]={'audit':sha(root/'manifest.json'),'batch':a['source'],'route':a['route'],'case':a['source_case']}
        for src in root.rglob('*'):
            if src.suffix in ('.csv','.json') and src.name!='manifest.json':
                target=dst/src.relative_to(root)
                target.parent.mkdir(parents=True,exist_ok=True)
                shutil.copyfile(src,target)
    pdf=out/'P264-3ABV.pdf'
    p=Page(pdf,args)
    overview(p,main,records[len(main):])
    for idx,(a,c) in zip(ids,main):
        matrix(p,a,idx)
        p.charts(a,c,idx,True)
        p.charts(a,c,idx,False)
        endpoint(p,a,idx)
    p.c.save()
    sections=[]
    with fitz.open(str(pdf)) as doc:
        require(len(doc)==p.count,'Unexpected page count')
        for number,name in p.figures:
            page=doc[number-1]
            prefix=out/'figures'/name
            prefix.with_suffix('.svg').write_text(page.get_svg_image(text_as_path=True),encoding='utf8')
            page.get_pixmap(dpi=300).save(str(prefix.with_suffix('.png')))
            sections.append(f'<a href="figures/{name}.png"><img alt="{name}" src="figures/{name}.svg"></a>')
    links=''.join(f'<li>{k}　{ROUTE[s["route"]]} / {html.escape(s["case"])}　<a href="data/{k}/summary.csv">汇总表</a>　<a href="data/{k}/audit.json">完整验收</a></li>' for k,s in sources.items())
    (out/'index.html').write_text('<!doctype html><html lang="zh"><meta charset="utf-8"><title>3ABV 平衡预演</title>'
        '<style>body{margin:3% auto;width:94%;max-width:1240px;background:#edf4f5;font:16px/1.8 system-ui;color:#123047}a{color:#006e68}section{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,490px),1fr));gap:18px}img{width:100%}</style>'
        '<h1>3ABV　平衡预演</h1><b>合成数据 · 实际积分 0 步 · 禁止生产</b>　<a href="P264-3ABV.pdf">完整 PDF</a>　点击图表查看 300 dpi PNG。<ul>'+links+'</ul><section>'+''.join(sections)+'</section></html>',encoding='utf8')
    for idx,root in zip(ids,roots):
        minimize.verify_files(root)
        require(sources[idx]['audit']==sha(root/'manifest.json'),'Archive changed while rendering')
    minimize.publish(out,dict(schema='agro-264-report-1',mode='SYNTHETIC',inputs=sources,pages=p.count,**watch.FLAGS))
    print(pdf,p.count,'pages, synthetic only, production blocked')


if __name__=='__main__':
    cli=ArgumentParser(description=__doc__,allow_abbrev=False)
    cli.add_argument('--audit',type=Path,action='append',required=True)
    cli.add_argument('--control',type=Path,action='append',default=[])
    cli.add_argument('--out',type=Path,required=True)
    cli.add_argument('--font',type=Path)
    cli.add_argument('--font-bold',type=Path)
    try:
        generate(cli.parse_args())
    except Exception as exc:
        sys.exit('P2.6.4 REPORT REVIEW: '+str(exc))
