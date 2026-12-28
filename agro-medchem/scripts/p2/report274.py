"""Matched-axis production diagnostics for synthetic P2.7.4 archives."""
from pathlib import Path
import argparse,sys,math,csv,gzip
import numpy as np
import fitz
import finish274 as a
from graphics264 import Page,L,R,W,H,INK,TEAL,MUTED,BLUE,RED,PALE
from mw import require,save,table,sha
from reportlab.lib.colors import HexColor
N=a.NAMES
THERM=[
 ('蛋白与配体温度','K','T_Protein_LIG_K','temperature_K'),
 ('水和离子温度','K','T_Water_and_ions_K','temperature_K'),
 ('压力','bar','pressure_bar','pressure_bar'),('密度','kg/m³','density_kg_m3',None),
 ('体积','nm³','volume_nm3',None)]
STRUCT=[
 ('配体重原子 RMSD','Å','ligand_A',None),('含氢配体 RMSD','Å','all_H_A',None),
 ('相对对接姿势 RMSD','Å','dock_A',None),('配体质心位移','Å','com_A',None),
 ('口袋 RMSD','Å','pocket_A',None)]
KEYS=['BTRP173','CARG46','DTYR91']
OTHER=[('蛋白骨架 RMSD','Å','backbone_A',None),
 ('体系势能','kJ/mol','potential_kJ_mol',None)]+[
 (k+' 最近重原子距离','Å',k+'_min_A',None) for k in KEYS]
FIELDS=[v[2] for v in THERM+STRUCT+OTHER]
COLORS=(BLUE,'#B54915')
LIGHT=('#C5DFEE','#F7D6C4')


def statistics(root,doc,out,width):
    bins=[]
    stats=[]
    for name,s in doc['members'].items():
        if not s.get('relative_ps'):
            continue
        for kind in ('energy','frames'):
            values=list(a.cp.data(root/name,kind))
            labels=[k for k in FIELDS if k in values[0]]
            x=np.array([v['relative_ps'] for v in values])
            y=np.array([[v[k] for k in labels] for v in values])
            cuts=[0]+(1+np.flatnonzero(np.diff(np.ceil(x/width)))).tolist()+[len(x)]
            for i,j in zip(cuts,cuts[1:]):
                z=y[i:j]
                lo,hi,avg=z.min(0),z.max(0),z.mean(0)
                start=(math.ceil(x[i]/width)-1)*width
                for col,key in enumerate(labels):
                    bins.append(dict(member=name,stream=kind,metric=key,after_ps=start,through_ps=x[j-1],
                        center_ns=(start+x[j-1])/2000,count=j-i,mean=avg[col],minimum=lo[col],maximum=hi[col]))
            flags=[k for k in values[0] if k.endswith(('_contact','_O16_hbond'))]
            for k in labels+flags:
                z=np.array([r[k] for r in values])
                stats.append(dict(member=name,metric=k,count=len(z),mean=z.mean(),minimum=z.min(),maximum=z.max()))
    if bins:
        table(out/'plot.csv',bins)
        table(out/'statistics.csv',stats)
    return bins,{(v['member'],v['metric']):v for v in stats}


class Report(Page):
    def header(self,title,tag):
        if self.count:
            self.c.showPage()
        self.count+=1
        k='p'+str(self.count)
        self.c.bookmarkPage(k)
        self.c.addOutlineEntry(title,k)
        self.rect(L,30,4,11,TEAL)
        self.text(L+12,39,'3ABV   /   SDH    B · C · D       +       R-Pyd    &    S-Pyd',9,TEAL,True)
        self.text(R,39,tag,9,MUTED,True,'right')
        self.text(L,77,title,21,INK,True)
        self.line(L,795,R,795)
        self.text(L,813,'P2.7.4    /    合成数据预演     ·     实际积分 0 步     ·     仅用于分析流程测试',8.8,RED,True)
        self.text(R,813,'%02d'%self.count,9,INK,True,'right')

    def intro(self,d,stats):
        c=d['clock']
        self.header('生产模拟终点验收','简化模式 B    /    '+('四阶段平衡' if d['route']=='standard' else '两段平衡'))
        self.rect(L,98,R-L,70,PALE)
        self.text(L+12,121,'合成分析交接    '+('、'.join(d['accepted']) or '暂无符合条件的成员'),14,TEAL,True)
        self.text(L+12,143,'设计时长 %g ns    /    步长 %g fs    /    绝对步 %s – %s    /    正式分析未开放'%
                  (c['duration_ns'],1000*c['dt_ps'],format(c['initial_step'],','),format(c['target_step'],',')),9)
        self.head(198,'01    逐成员结论')
        rows=[]
        for n,s in d['members'].items():
            z=s.get('series',{})
            rows.append([n,s['source_state'],s['coverage'],s['quality'],'%g'%(s.get('relative_ps',0)/1000),
                format(z.get('energy',{}).get('count',0),','),format(z.get('frames',{}).get('count',0),','),
                '已配对' if s['terminal'] else '无'])
        self.table(211,['成员','上游状态','覆盖','质量','已记录 / ns','能量记录','结构帧','终点 CPT'],rows,[48,96,60,72,62,59,49,54],23)
        self.notes(300,['采样按生产相对时间计，起点只用作结构参考。能量间隔 %g ps，结构间隔 %g ps。'%tuple(
            c['intervals_steps'][k]*c['dt_ps'] for k in ('nstenergy','nstxout-compressed')),
            'FULL 表示合成记录覆盖全部目标步。NO_ALERT 表示未触发监控告警。两项均不能证明物理收敛。'])
        self.head(355,'02    末帧与测试检查点')
        rows=[]
        for n,s in d['members'].items():
            t=s['terminal'] or {}
            rows.append([n,s.get('part','—'),s.get('step','—'),t.get('time_ps','—'),
                         t.get('coordinates','—')[:13],t.get('velocities','—')[:13],len(s['events'])])
        self.table(369,['成员','段','观测步','累计 / ps','坐标摘要','速度摘要','事件数'],rows,[50,34,73,73,103,103,45],22)
        self.notes(454,['终点重建临时 v21 测试 CPT，复核坐标、速度、三斜盒、日志前缀和成员身份。表中仅列摘要前 13 位。',
            '原件摘要见各成员 terminal.json。预演检查点没有物理耦合历史，禁止用于续算。'])
        self.head(506,'03    全记录统计    /    合成序列均值')
        def value(n,k):
            x=stats.get((n,k))
            return '%.4f'%x['mean'] if x else '—'
        rows=[[n]+[value(n,k) for k in FIELDS[:5]+['ligand_A']] for n in N]
        self.table(520,['成员','蛋白组 / K','水组 / K','压力 / bar','密度 / kg/m³','体积 / nm³','配体 RMSD / Å'],
                   rows,[48,67,65,68,80,80,91],22)
        self.notes(606,['平均值使用有效区间的全部原始记录，未删除有限的尖峰或配体位移。配体 RMSD 以 26 个重原子计算。',
            '每名成员只有一条合成序列。对照批次用于测试，不能当作独立重复，也不能用于判断亲和力。'])
        self.head(666,'04    数据边界')
        self.notes(690,['上游批次    '+d['source'][:24]+'     /     '+d['case']+'     /     '+d['resources']['recommendation'],
            '资源方案只沿用原记录。没有实测 GPU 利用率、性能或物理模拟时间。',
            '真实交付仍需同批 RESP2(0.5)、正式拓扑、原生全体系轨迹、能量、日志和可恢复检查点。',
            '本次未运行 Gaussian、能量最小化或动力学。完整判定和逐帧索引随验收归档保存。'],19)

    def chart(self,doc,bins,width,items,title,tag,footer):
        self.header(title,tag)
        self.figures.append((self.count,tag))
        xmax=max(s.get('relative_ps',0) for s in doc['members'].values())/1000
        self.text(L,101,'色带为块内最小至最大值，深色线为块均值。每块 %g ps，按区间中点作图。'%width,8.7,MUTED)
        for j,n in enumerate(N):
            self.text(180+269*j,126,n,11,COLORS[j],True,'center')
        for i,(label,unit,key,ref) in enumerate(items):
            subset=[v for v in bins if v['metric']==key]
            if not subset:
                continue
            low=min(v['minimum'] for v in subset)
            high=max(v['maximum'] for v in subset)
            refs=[doc['targets'][n][ref] if ref else None for n in N]
            for value in refs:
                if value is not None:
                    low,high=min(low,value),max(high,value)
            span=high-low or max(.1,abs(low)*.01)
            raw=span/3.5
            base=10**math.floor(math.log10(raw))
            spacing=next(j*base for j in [1,2,2.5,5,10] if j*base>=raw)
            lo=math.floor(low/spacing)
            hi=math.ceil(high/spacing)
            if hi==lo:
                hi+=1
            top=157+i*121
            self.text(L,top-10,chr(65+i)+'    '+label+'  /  '+unit,8.6,INK,True)
            for j,n in enumerate(N):
                left=80+269*j
                data=[v for v in subset if v['member']==n]
                x=lambda v:left+203*v/xmax
                y=lambda v:top+76*(hi-v/spacing)/(hi-lo)
                self.y_ticks(left,[y(k*spacing) for k in range(lo,hi+1)])
                for k in range(lo,hi+1):
                    self.text(left-7,y(k*spacing)+2.4,'%.7g'%(k*spacing),7.1,MUTED,align='right',limit=38)
                for k in range(6):
                    t=xmax*k/5
                    self.text(x(t),top+87,'%g'%t,7.4,MUTED,align='center')
                self.line(left,top,left,top+76,MUTED,1)
                self.line(left,top+76,left+203,top+76,MUTED,1)
                if not data:
                    self.text(left+101,top+40,'无数据',8,MUTED,align='center')
                    continue
                def curve(field):
                    return [(x(v['center_ns']),H-y(v[field])) for v in data]
                c=self.c
                def path(points):
                    p=c.beginPath()
                    p.moveTo(*points[0])
                    for point in points[1:]:
                        p.lineTo(*point)
                    return p
                c.setFillColor(HexColor(LIGHT[j]))
                band=path(curve('minimum')+curve('maximum')[::-1])
                band.close()
                c.drawPath(band,fill=1,stroke=0)
                c.setStrokeColor(HexColor(COLORS[j]))
                c.setLineWidth(1)
                c.drawPath(path(curve('mean')))
                if len(data)==1:
                    self.line(x(data[0]['center_ns']),y(data[0]['minimum']),x(data[0]['center_ns']),y(data[0]['maximum']),COLORS[j])
                    c.setFillColor(HexColor(COLORS[j]))
                    c.circle(*curve('mean')[0],1.5,fill=1)
        self.text(W/2,752,'生产相对时间  /  ns',9,INK,True,'center')
        self.notes(773,[footer])


    def identity(self,root,doc,stats):
        self.header('原子身份与分析交接','编号    /    接触    /    交付范围')
        self.head(114,'01    逐氢映射    /    全局行号从 1 开始')
        rows=[]
        for n,s in doc['members'].items():
            if 'part' not in s:
                continue
            for r in a.w.csvrows(root/n/'atoms.csv')[27:29]:
                rows.append([n,s['identity']['cip']['13'],r['atom'],r['member_row'],r['system_row'],
                       r['dump_index'],r['parent_system'],r['reference_row']])
        self.table(130,['成员','C13','氢','配体行','全局行','零基索引','C9 母原子','R 参考行'],rows,
                   [56,40,46,64,64,68,73,73],22)
        self.notes(264,['全体系 114660 个原子。重放 7590 个有序溶质原子，检查 3812 个氢母原子和 1545 个局部取向。',
            '配体全局行 7549–7590。每帧检查 C13 构型和 C9 局部取向。H28、H29 保持各自的坐标和原编号。',
            'S 的 H35/H36、H38/H39 参考行也互换。当前电荷为 ZERO_PLACEHOLDER，禁止二次交换或当作真实电荷。'])
        self.head(347,'02    口袋关键残基    /    仅用于验证统计逻辑')
        rows=[]
        for n in N:
            for k in KEYS:
                item=stats.get((n,k+'_min_A'))
                if item:
                    rows.append([n,k,item['count'],'%.3f'%item['mean'],'%.1f'%(stats[n,k+'_contact']['mean']*100),
                        '%.1f'%(stats[n,k+'_O16_hbond']['mean']*100)])
        self.table(361,['成员','残基','有效帧','最近距离均值 / Å','接触 / %','O16 氢键 / %'],rows,[57,81,60,119,72,92],20)
        self.notes(525,['重原子最短距离 ≤ 4.0 Å 计为接触。蛋白 N 或 O 供体至配体 O16 ≤ 3.5 Å 且 D–H–A 夹角 ≥ 150° 计为氢键。',
            '百分比以该成员有效结构帧为分母，每残基每帧至多记一次。合成水探针不能用于评估水合层。'])
        self.head(590,'03    交接文件与使用限制')
        self.notes(616,['handoff.json    只允许完整且通过质量检查的成员进入合成分析测试。真实分析和续算始终关闭。',
            'index.csv.gz    记录绝对步、相对时间、来源段与逐帧坐标和盒的联合摘要。',
            'solute.npz    有序、未拟合、完整的合成溶质。通过 finish274.analyze 读取。坐标和盒单位均为 Å。',
            'system-map.csv.gz 与 atoms.csv    全体系编号、配体行、母原子和 R 参考行。',
            'original-pose.sdf 与 original-atoms.csv    两个成员各自的原始对接坐标和标签，独立保存。',
            '拟合和测量在派生坐标上完成。流程测试不改变原件，也不允许用合成数据启动模拟。'],23)


    def boundary(self,roots,records,data):
        baseline=records[0]
        if not baseline['accepted']:
            return
        for i,doc in enumerate(records[1:],1):
            for n,s in doc['members'].items():
                rec=s.get('recovery')
                if not (rec and n in baseline['accepted'] and s['synthetic_analysis'] and
                        s['task']==baseline['members'][n]['task']):
                    continue
                ref=roots[0]/n
                after=roots[i]/n
                c=doc['clock']
                t=(rec['checkpoint_step']-c['initial_step'])*c['dt_ps']
                stop=t+rec['rollback_ps']
                def rows(path):
                    with gzip.open(path/'index.csv.gz','rt',encoding='ascii') as f:
                        return list(csv.DictReader(f))
                one,two=rows(ref),rows(after)
                require(len(one)==len(two) and all(x['step']==y['step'] for x,y in zip(one,two)),'Clock mismatch')
                identical=sum(x['xyz_box_sha256']==y['xyz_box_sha256'] for x,y in zip(one,two))
                checks=[]
                for key in ('energy','frames','batches','windows'):
                    def raw(folder):
                        return gzip.decompress((folder/(key+'.csv.gz')).read_bytes())
                    checks.append([key,'相同' if raw(ref)==raw(after) else '不同，请复核'])
                for k in ('coordinates','velocities','box'):
                    checks.append([k,'相同' if s['terminal'][k]==baseline['members'][n]['terminal'][k] else '不同，请复核'])
                self.header('中断前后的逐帧对照',n+'   /   批次 00 与 %02d'%i)
                self.figures.append((self.count,'04-recovery'))
                seq=s['series']['frames']['segments']
                self.rect(L,99,R-L,64,PALE)
                self.text(L+12,122,'溶质坐标与盒逐帧一致    %s / %s'%(format(identical,','),format(len(one),',')),14,TEAL,True)
                self.text(L+12,145,'旧段保留 %d 帧，排除 %d 帧。恢复文件复现 %d 帧，新增 %d 帧。'%(
                    seq[0]['retained'],seq[0]['excluded_tail'],seq[1]['replayed_prefix'],seq[1]['retained']),9)
                self.head(195,'01    重启边界放大    /    生产相对时间')
                stride=c['intervals_steps']['nstxout-compressed']*c['dt_ps']
                pad=max(20*stride,rec['rollback_ps']*.8)
                lo=max(0,t-pad)
                hi=min(s['relative_ps'],stop+pad)
                X=lambda x:L+70+430*(x-lo)/(hi-lo)
                for label,y,x1,x2,color in [('保留旧段',235,lo,t,TEAL),('排除旧尾',255,t,stop,RED),('恢复新增',275,t,hi,BLUE)]:
                    self.text(L,y+3,label,9,color,True)
                    self.rect(X(x1),y-4,X(x2)-X(x1),8,color)
                self.text(X(t)-3,218,'CPT  %g ps'%t,8,TEAL,True,'right')
                self.text(X(stop)+3,218,'中断  %g ps'%stop,8,RED,True)
                values=[]
                for u,v,index in zip(a.cp.data(ref,'frames'),a.cp.data(after,'frames'),two):
                    if lo<=v['relative_ps']<=hi:
                        values.append(dict(step=v['step'],relative_ps=v['relative_ps'],part=index['part'],
                           uninterrupted_A=u['ligand_A'],effective_A=v['ligand_A']))
                table(data/'boundary.csv',values)
                self.text(L,312,'配体重原子 RMSD   /   Å',9,INK,True)
                high=max(.1,math.ceil(max(max(z['effective_A'],z['uninterrupted_A']) for z in values)*10)/10)
                Y=lambda v:438-105*v/high
                self.line(X(lo),Y(high),X(lo),Y(0),MUTED,1)
                self.line(X(lo),Y(0),X(hi),Y(0),MUTED,1)
                self.y_ticks(X(lo),[Y(j*high/3) for j in range(4)])
                for j in range(4):
                    y=Y(j*high/3)
                    self.text(X(lo)-7,y+3,'%.2f'%(j*high/3),8,MUTED,align='right')
                for j in range(6):
                    z=lo+(hi-lo)*j/5
                    self.text(X(z),453,'%g'%z,8,MUTED,align='center')
                for u,v in zip(values,values[1:]):
                    self.line(X(u['relative_ps']),Y(u['uninterrupted_A']),X(v['relative_ps']),Y(v['uninterrupted_A']),MUTED,1)
                for v in values:
                    self.c.setFillColor(HexColor(TEAL if v['part']=='2' else BLUE))
                    self.c.circle(X(v['relative_ps']),H-Y(v['effective_A']),1.8,fill=1,stroke=0)
                self.text(W/2,474,'生产相对时间  /  ps',9,INK,True,'center')
                self.notes(495,['灰线为未中断对照，绿色点表示旧段有效帧，蓝色点表示恢复新增帧。红色区间中的旧尾段不参与分析。'])
                self.head(534,'02    同任务记录与末态比较')
                self.table(549,['项目','比对结果','核对范围'],[r+[scope] for r,scope in zip(checks,
                    ['全部能量记录','全部结构指标','100 ps 分块','1 ns 滑窗','全体系坐标摘要','全体系速度摘要','终点盒矩阵'])],
                    [100,125,220],22)
                self.notes(749,['同一合成器按绝对步生成数据，允许逐值比较。真实 GPU 续算不能以逐位相同作为必要条件。',
                    '段号和日志随中断改变。只比较有效数据与状态，所有文件均保留各自的来源记录。'])
                return

    def controls(self,records,starts):
        self.header('中断恢复与覆盖范围','逐批诊断    /    %02d – %02d'%(starts,starts+len(records)-1))
        self.head(111,'01    独立批次    /    记录时长为生产相对时间')
        def describe(s):
            return s['source_state']+'   ·   %g'%(s.get('relative_ps',0)/1000)
        rows=[]
        joins=[]
        for k,d in enumerate(records,starts):
            tag='%02d'%k
            state=d['members']
            rows.append([tag,d['case'],d['route'],*[describe(state[n]) for n in N],len(d['accepted'])])
            for n,s in state.items():
                rec=s['recovery']
                if rec:
                    t=d['clock']
                    sec=s['series']['frames']['segments']
                    joins.append([tag,n,rec['choice'],'%g'%((rec['checkpoint_step']-t['initial_step'])*t['dt_ps']),
                         rec['rollback_ps'],sec[0]['excluded_tail'],sec[1]['replayed_prefix'],sec[1]['retained'],s['series']['frames']['count']])
        end=self.table(126,['批次','情景','平衡路线','R-Pyd  /  ns','S-Pyd  /  ns','交接数'],rows,[37,87,64,130,130,57],20)
        self.notes(end+18,['批次 00 为主批。交接数只统计获准做合成分析的成员。SAMPLED、INTERRUPTED 等未到终点。'])
        top=end+52
        self.head(top,'02    恢复段对账    /    旧尾段独立排除')
        if joins:
            end=self.table(top+12,['批次','成员','代次','CPT / ps','回退 / ps','排除帧','前缀帧','新增帧','有效帧'],joins,
                           [38,50,60,60,66,55,55,55,55],19)
        else:
            end=top+24
            self.text(L,end,'本页批次没有恢复段。',9,MUTED)
        self.notes(end+22,['旧段保留到所选 CPT。新文件自带的相同前缀只核对一次，不计入新增。有效帧为旧段保留帧与新增帧之和。',
            '同一步的值不一致、倒序或断档均阻断发布。原始证据保持不变。没有用旧尾部填补重算区间。',
            '各批的原始告警、能量与结构回退数量、摘要和质量状态详见 data/batches.json。'],17)


def run(args):
    roots=[args.audit]+args.control
    out=args.out
    require(not out.exists() and not out.is_symlink() and len({x.resolve() for x in roots})==len(roots)
            and all(x.resolve() not in out.resolve().parents for x in roots),'Use unique inputs and a fresh output')
    docs=[a.verify(r) for r in roots]
    hashes=[sha(r/'manifest.json') for r in roots]
    d=docs[0]
    width=args.bin_ps
    c=d['clock']
    require(width>0 and all(abs(width/(c['dt_ps']*c['intervals_steps'][k])-round(width/(c['dt_ps']*c['intervals_steps'][k])))<1e-7
                            for k in ('nstenergy','nstxout-compressed')),'Align bins to both grids')
    out.mkdir(parents=True)
    data=out/'data'
    data.mkdir()
    figures=out/'figures'
    figures.mkdir()
    save(data/'batches.json',[dict(id=i,sha256=h,archive=v) for i,(v,h) in enumerate(zip(docs,hashes))])
    table(data/'batches.csv',[dict(batch=i,case=v['case'],route=v['route'],member=n,source_state=s['source_state'],
        relative_ps=s.get('relative_ps',0),coverage=s['coverage'],quality=s['quality'],
        reason=s['reason'] or ('SAMPLE_END_BEFORE_TARGET' if s['source_state']=='SAMPLED' else ''),events=' | '.join(e['code'] for e in s['events']),allowed_test_only=s['synthetic_analysis'],
        source=v['source']) for i,v in enumerate(docs) for n,s in v['members'].items()])
    bins,stats=statistics(args.audit,d,data,width)
    pdf=out/'P274-3ABV.pdf'
    p=Report(pdf,args)
    p.c.setTitle('3ABV · R-Pyd / S-Pyd | 生产模拟终点与轨迹预演验收')
    p.c.setAuthor('agro-medchem    /    P2.7.4')
    p.intro(d,stats)
    if bins:
        for fields,title,tag,note in [
            (THERM,'温度、压力与盒状态','01-thermal','色带表示块内原始波动范围，不表示置信区间。温度和压力的判断使用原始记录。'),
            (STRUCT,'配体与口袋几何','02-ligand','按固定口袋主链拟合。除对接参照外均相对生产起点测量。含氢配体 RMSD 包括全部 42 个原子。'),
            (OTHER,'骨架、势能与关键残基','03-contacts','蛋白骨架独立拟合。最近距离取配体与残基重原子间的最小值。R 与 S 使用同一坐标范围。')]:
            p.chart(d,bins,width,fields,title,tag,note)
    p.identity(args.audit,d,stats)
    p.boundary(roots,docs,data)
    i=0
    while i<len(docs):
        j=i
        size=0
        while j<len(docs) and size<21:
            size+=1+sum(bool(s['recovery']) for s in docs[j]['members'].values())
            j+=1
        p.controls(docs[i:j],i)
        i=j
    p.c.save()
    sections=[]
    with fitz.open(str(pdf)) as book:
        require(len(book)==p.count,'Page count mismatch')
        for i,page in enumerate(book):
            name=dict(p.figures).get(i+1,'page-%02d'%(i+1))
            f=figures/name
            f.with_suffix('.svg').write_text(page.get_svg_image(text_as_path=True),encoding='utf8')
            page.get_pixmap(dpi=300).save(str(f.with_suffix('.png')))
            sections.append(f'<a href="figures/{name}.png"><img alt="第 {i+1} 页" src="figures/{name}.svg"></a>')
    links=''.join(f'<a href="data/{k}">{v}</a>' for k,v in [('plot.csv','绘图数据'),('boundary.csv','恢复边界'),('statistics.csv','原始统计'),
                  ('batches.csv','逐批结论'),('batches.json','完整记录')] if (data/k).exists())
    save(out/'index.html','<!doctype html><html lang="zh"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'
        '<title>3ABV 生产终点预演验收</title><style>body{max-width:1230px;margin:3% auto;padding:0 3%;background:#edf3f6;color:#123047;font:16px/1.6 system-ui}'
        'h1{margin-bottom:0}nav{display:flex;gap:22px;flex-wrap:wrap;margin:18px 0}a{color:#006e68}main{display:grid;gap:20px;grid-template-columns:repeat(auto-fit,minmax(min(100%,490px),1fr))}img{width:100%}</style>'
        '<h1>3ABV　生产模拟终点验收</h1>合成数据　·　实际积分 0 步　·　点击任意页面查看 300 dpi PNG'
        '<nav><a href="P274-3ABV.pdf">完整 PDF</a>'+links+'</nav><main>'+''.join(sections)+'</main></html>')
    require(all(a.w.r.src.sealed(r)==v and sha(r/'manifest.json')==h for r,v,h in zip(roots,docs,hashes)),
            'Changed audit during rendering')
    a.w.r.minimize.publish(out,dict(schema='agro-274-report-1',inputs=hashes,bin_ps=width,pages=p.count,**a.FLAGS))
    print(pdf,p.count,'pages, synthetic only')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    cli.add_argument('--audit',type=Path,required=True)
    cli.add_argument('--control',type=Path,action='append',default=[])
    cli.add_argument('--out',type=Path,required=True)
    cli.add_argument('--bin-ps',type=int,default=200)
    cli.add_argument('--font')
    cli.add_argument('--font-bold')
    try:
        run(cli.parse_args())
    except Exception as ex:
        sys.exit('Report P2.7.4 '+str(ex))
