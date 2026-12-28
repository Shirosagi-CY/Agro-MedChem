"""Project-scoped review of previously measured diameters followed by a separate fitting choice."""
import json
import math
from pathlib import Path
from PyQt5 import QtCore as C, QtWidgets as W, QtGui as G
from desktop import label, stack, bar, combo, table, when
from vault import check,external
import compound_ui
import runqueue as jobs


def number(x,n=3):
    if not isinstance(x,(float,int)) or not math.isfinite(x):
        return '—'
    return ('%.*f'%(n,x)).rstrip('0').rstrip('.') if n else str(round(x))


def fixed(x,n):
    if not isinstance(x,(int,float)) or not math.isfinite(x):
        return '—'
    return ('%.*f'%(n,x)) if abs(x)>=0.5*10**(-n) or x==0 else ('%.*g'%(n,x))


def pct(x):
    return '%.2f%%'%(100*x) if isinstance(x,(int,float)) else '—'


def readings(values,fn=number):
    return '  /  '.join(fn(x) for x in values if x is not None)


def export_template(w,p):
    from jobs import SCRIPTS
    path,_=W.QFileDialog.getSaveFileName(w,'保存直径录入空表','EC50-直径录入.xlsx','Excel (*.xlsx)')
    if not path:
        return
    source=SCRIPTS.parent/'assets'/'assays'/'ec50-diameter.xlsx'
    with p.access(True):
        with external(w.lab.root,path).open('xb') as f:
            f.write(source.read_bytes())


class Plot(W.QLabel):
    def __init__(self,onclick):
        super().__init__()
        self.onclick=onclick
        self.image=G.QPixmap()
        self.setAlignment(C.Qt.AlignCenter)
        self.setCursor(C.Qt.PointingHandCursor)
        self.setSizePolicy(W.QSizePolicy.Ignored,W.QSizePolicy.Ignored)
        self.setMinimumHeight(104)

    def resizeEvent(self,ev):
        super().resizeEvent(ev)
        self.scale()

    def scale(self):
        if not self.image.isNull():
            self.setPixmap(self.image.scaled(self.size(),C.Qt.KeepAspectRatio,C.Qt.SmoothTransformation))

    def load(self,data):
        check(self.image.loadFromData(data,'PNG'),'无法读取拟合图片')
        self.scale()

    def mousePressEvent(self,event):
        self.onclick()


class Analysis:
    def __init__(self,panel):
        self.panel=panel
        self.p,self.w,self.tabs=panel.p,panel.w,panel.tabs
        self.btn=self.w.button
        self.page=W.QWidget()
        self.index=self.tabs.addTab(self.page,'EC50 分析')
        self.row=None
        self.pending=None
        self.entries={}
        self.outputs={}
        self.data=None
        self.groups=[]
        self.plots={}
        self.seen=set()
        v=stack(self.page,12)
        self.books=combo([])
        self.books.setMinimumWidth(220)
        self.books.setMaximumWidth(340)
        self.books.setSizeAdjustPolicy(W.QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.books.activated.connect(lambda i:self.w.invoke(self.reset))
        self.review=self.btn('计算抑制率',self.start_review,True)
        bar(v,label('1   核对直径','brand'),self.books,self.btn('导入直径表',self.add),
            self.btn('空白模板',lambda:export_template(self.w,self.p)),self.review,None,self.btn('历史批次',self.history))
        self.status=label('每种真菌共用本区 CK，先核对逐次抑制率和均值。已有抑制率可从「资料与结果」直接拟合。','sub')
        v.addWidget(self.status)
        self.pair=combo([])
        self.pair.setMinimumWidth(206)
        self.pair.setMaximumWidth(350)
        self.pair.setSizeAdjustPolicy(W.QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.pair.activated.connect(lambda i:self.w.invoke(self.display))
        self.method=combo(['选择拟合方法','直线法','S 型 · 4PL'])
        self.all=W.QCheckBox('同时拟合全部组合')
        self.fit=self.btn('拟合并出图',self.start_fit,True)
        self.method.currentIndexChanged.connect(lambda _:self.controls())
        self.method.activated.connect(lambda *_:self.w.invoke(self.display))
        self.card=self.btn('查看结构',self.structure)
        bar(v,label('2   选择组合','brand'),self.pair,self.card,None,self.method,self.all,self.fit)
        split=W.QSplitter(C.Qt.Horizontal)
        split.setChildrenCollapsible(False)
        v.addWidget(split,1)
        a,b=W.QFrame(),W.QFrame()
        split.addWidget(a)
        split.addWidget(b)
        a.setObjectName('card')
        b.setObjectName('card')
        left=stack(a,12)
        self.title=label('各浓度的抑制率','h2')
        self.organism=label('','sub')
        compound_ui.bind(self.title,self.p,lambda *args:self.version())
        self.control=label('','sub')
        self.title.setStyleSheet('color:#0B706A;text-decoration:underline')
        self.title.setCursor(C.Qt.PointingHandCursor)
        bar(left,self.title,self.organism,None)
        left.addWidget(self.control)
        self.gridbox=W.QVBoxLayout()
        left.addLayout(self.gridbox,1)
        self.detail=label('点击一行可核对该浓度的全部重复。','sub')
        self.detail.setMinimumHeight(46)
        left.addWidget(self.detail)
        self.right=W.QStackedWidget()
        stack(b,8).addWidget(self.right)
        self.intro=W.QWidget()
        self.right.addWidget(self.intro)
        prompt=stack(self.intro,12)
        prompt.addWidget(label('从原始直径到拟合曲线','h2'))
        prompt.addWidget(label('下载空表，按真菌填写 CK。每行填写一个化合物在一个浓度下的全部直径。同一组可填 2 至 6 个重复。'))
        prompt.addWidget(label('核对抑制率后，再选择组合和拟合方法。单独选择一个组合即可生成它的曲线与参数。'))
        prompt.addWidget(label('可先在页首的「化合物」登记编号和 SMILES，后续将鼠标移到对应编号上即可查看结构。','sub'))
        prompt.addStretch()
        self.demo=self.btn('生成模拟示例',self.create_demo)
        prompt.addWidget(self.demo)
        outcome=W.QWidget()
        self.right.addWidget(outcome)
        r=stack(outcome,4)
        r.setSpacing(5)
        self.head=label('拟合结果','h2')
        compound_ui.bind(self.head,self.p,lambda *args:self.version())
        self.stats=label('','brand')
        self.stats.setWordWrap(True)
        self.eq=label('','sub')
        self.warn=label('','alert')
        self.image=Plot(lambda:self.w.invoke(self.large))
        for obj in (self.head,self.stats,self.eq,self.warn):
            r.addWidget(obj)
        r.addWidget(self.image,1)
        bar(r,self.btn('放大',self.large),None,self.btn('导出 PNG',lambda:self.export('png')),
            self.btn('导出 SVG',lambda:self.export('svg')),self.btn('整批导出',lambda:self.export('batch')))
        split.setSizes([490,510])
        self.reset()
        self.sync(panel.rows,first=True)
        self.tabs.currentChanged.connect(lambda i:self.w.invoke(self.enter) if i==self.index else None)

    def enter(self):
        self.refresh_files()
        self.sync(jobs.listing(self.p))

    def refresh_files(self,aid=None):
        old=aid or self.books.currentData()
        self.entries={f['id']:f for f in self.p.assets()}
        self.books.clear()
        for key,f in self.entries.items():
            if f['name'].lower().endswith('.xlsx'):
                txt=f['name']+'    ·    '+key[:6]
                self.books.addItem(txt,key)
                self.books.setItemData(self.books.count()-1,txt+'   '+(f['group'] or '原件'),C.Qt.ToolTipRole)
        if not self.books.count():
            self.books.addItem('请先导入工作簿',None)
        if old and self.books.findData(old)>=0:
            self.books.setCurrentIndex(self.books.findData(old))
        self.controls()

    def controls(self):
        ready=bool(not self.pending and self.groups and self.row and self.books.currentData()==self.row['files'][0])
        self.books.setEnabled(not self.pending)
        self.review.setEnabled(bool(self.books.currentData()) and not self.pending)
        self.pair.setEnabled(ready)
        self.method.setEnabled(ready)
        self.card.setEnabled(ready)
        self.all.setEnabled(ready)
        self.fit.setEnabled(ready and self.method.currentIndex()>0)
        self.demo.setEnabled(not self.pending)

    def reset(self):
        self.row=None
        self.groups=[]
        self.data=None
        self.outputs={}
        self.plots={}
        self.pair.clear()
        self.pair.addItem('等待直径核对')
        self.method.setCurrentIndex(0)
        self.all.setChecked(False)
        self.title.setStyleSheet('')
        self.title.setCursor(C.Qt.ArrowCursor)
        self.title.setText('各浓度的抑制率')
        self.organism.clear()
        self.control.setText('CK 及初始直径将随所选组合显示')
        self.detail.setText('点击一行可核对该浓度的全部重复。')
        self.status.setText('每种真菌共用本区 CK，先核对逐次抑制率和均值。已有抑制率可从「资料与结果」直接拟合。')
        self.grid=self.panel.replace(self.gridbox,table(['浓度','重复','均值','SD'],[]))
        self.right.setCurrentIndex(0)
        self.controls()

    def add(self):
        check(not self.pending,'请先等待当前任务完成')
        path,_=W.QFileDialog.getOpenFileName(self.w,'导入本课题的直径工作簿','','Excel (*.xlsx)')
        if path:
            aid=self.p.ingest([path])[0]
            self.refresh_files(aid)
            self.reset()

    def create_demo(self):
        self.submit('ec50.diameter_demo',[],{})

    def request(self,tool,options):
        aid=self.books.currentData()
        check(aid,'请选择工作簿')
        options['input']='inputs/'+jobs.layout(self.p.assets(),[aid])[aid]
        self.submit(tool,[aid],options)

    def start_review(self):
        self.reset()
        self.request('ec50.review',{})

    def start_fit(self):
        check(self.groups and self.method.currentIndex()>0,'核对抑制率后请选择拟合方法')
        check(self.row and self.books.currentData()==self.row['files'][0],'工作簿已更换，请重新核对')
        opts={'method':('linear','sigmoid')[self.method.currentIndex()-1],'plots':True}
        from compounds import current_version
        check(current_version(self.p)==self.version(),'化合物登记已更新。请先核对编号和结构，点击「计算抑制率」重新生成核对表，再提交拟合。')
        if not self.all.isChecked():
            opts['group']=self.current()['id']
        self.request('ec50.diameter_fit',opts)

    def submit(self,tool,files,params):
        check(not self.pending,'已有任务运行中')
        check(not self.panel.active,'请等待本轮对话结束')
        self.pending=jobs.submit(self.p,self.panel.cid,tool,files,params)
        self.status.setToolTip('')
        self.status.setText('正在排队或处理中   #'+self.pending[:8]+'    结果将自动显示在本页。')
        self.controls()
        self.panel.refresh(True)

    def sync(self,rows,first=False):
        relevant=[r for r in rows if r['tool'] in ('ec50.review','ec50.diameter_fit','ec50.diameter_demo')]
        self.recent=[r for r in relevant if r['state']=='done']
        if first:
            self.refresh_files()
        if self.pending:
            row=next((r for r in relevant if r['id']==self.pending),None)
            if not row or row['state'] in jobs.ACTIVE+('pending',):
                return
            self.pending=None
            self.controls()
            if row['state']!='done':
                self.status.setText('本次未完成。请打开「任务队列」核对原始读数和错误信息。')
                self.status.setToolTip(row['report'].get('message','')[-800:])
                self.right.setCurrentIndex(0)
                return
        elif self.recent and self.recent[0]['id'] not in self.seen and (first or self.tabs.currentIndex()!=self.index):
            row=self.recent[0]
        else:
            return
        self.seen.update(r['id'] for r in self.recent)
        try:
            self.show_row(row)
        except Exception as exc:
            self.reset()
            self.status.setText('查看本次结果失败，请从「资料与结果」核对。'+str(exc)[:90])

    def read(self,name):
        check(name in self.outputs,'归档中没有 '+name)
        typ,data=self.p.preview(self.outputs[name])
        return json.loads(data.decode('utf-8-sig'))

    def show_row(self,row):
        self.refresh_files(row['files'][0] if row['files'] else None)
        self.reset()
        self.outputs={self.entries[k]['name']:k for k in row['report']['outputs'] if k in self.entries}
        if row['tool']=='ec50.diameter_demo':
            self.refresh_files(self.outputs['diameter-demo.xlsx'])
            self.status.setText('已选择模拟示例。点击「计算抑制率」，无需另存或重新导入。')
            return
        fit=row['tool']=='ec50.diameter_fit'
        self.data=self.read('ec50.json' if fit else 'diameter-review.json')
        self.groups=self.data['groups']
        selected_id=self.groups[0]['id'] if self.groups else None
        if fit and len(self.groups)==1:
            prior=next((r for r in self.recent if r['tool']=='ec50.review' and r['files']==row['files'] and r['ts']<=row['ts'] and r.get('card_version')==row.get('card_version')),None)
            if prior:
                ref=next((k for k in prior['report']['outputs'] if self.entries[k]['name']=='diameter-review.json'),None)
                if ref:
                    checks=json.loads(self.p.preview(ref)[1].decode('utf-8-sig'))['groups']
                    chosen=self.groups[0]
                    if any(all(r[z]==chosen[z] for z in ('id','compound','fungus','rows')) for r in checks):
                        self.groups=[chosen if r['id']==selected_id else r for r in checks]
        check(self.groups,'没有可核对的组合')
        self.row=row
        self.pair.clear()
        for g in self.groups:
            self.pair.addItem(str(g['id'])+'   '+g['fungus']+'  /  '+g['compound'])
        if fit:
            self.pair.setCurrentIndex(next((i for i,g in enumerate(self.groups) if g['id']==selected_id),0))
            self.method.setCurrentIndex(1 if row['params']['method']=='linear' else 2)
            if 'figures.json' in self.outputs:
                meta=self.read('figures.json')
                self.plots={(v.get('fungus'),v.get('compound')):v['id'] for v in meta['figures'] if v['id'].endswith('-fit')}
        self.controls()
        self.display()

    def current(self):
        check(self.groups and self.pair.currentIndex()>=0,'请先选择已核对的组合')
        return self.groups[self.pair.currentIndex()]

    def version(self):
        return self.row.get('card_version',0) if self.row else None

    def structure(self):
        compound_ui.show_card(self.w,self.p,self.current()['compound'],self.version())

    def display(self):
        g=self.current()
        rows=g['rows']
        self.title.setStyleSheet('color:#0B706A;text-decoration:underline')
        self.title.setCursor(C.Qt.PointingHandCursor)
        self.title.setText(g['compound'])
        self.organism.setText(' · '+g['fungus']+'    各浓度的抑制率')
        self.control.setText('CK    '+readings(g['ck'])+'    均值 '+number(g['ckMean'])+
                             '    初始直径 '+number(g['initial']))
        unit=self.data['unit']
        self.grid=self.panel.replace(self.gridbox,table(['浓度 ('+unit+')','重复','均值','SD'],
            [(number(r['concentration'],8),str(sum(x is not None for x in r['rates'])),pct(r['mean']),pct(r['sd'])) for r in rows]))
        def changed():
            i=self.grid.currentRow()
            if i>=0:
                r=rows[i]
                self.detail.setText('直径    '+readings(r['diameters'])+'\n抑制率    '+readings(r['rates'],pct))
        self.grid.itemSelectionChanged.connect(changed)
        self.grid.selectRow(0)
        warnings=g.get('warnings') or []
        self.status.setText(('模拟示例    ' if self.data.get('demo') else '')+'批次 #'+self.row['id'][:8]+'    共 '+str(len(self.groups))+' 个组合    '+
             ('  '.join(warnings)[:80] if warnings else '点击浓度行核对重复，点击化合物编号查看已登记的结构。'))
        self.status.setToolTip('\n'.join(warnings))
        self.right.setCurrentIndex(0)
        self.figure=''
        if not g.get('fit') or self.method.currentIndex()!=(1 if self.row['params'].get('method')=='linear' else 2):
            return
        fit=g['fit']
        self.head.setText(g['compound']+'  ·  '+('直线法' if self.row['params']['method']=='linear' else 'S 型 4PL'))
        digits=self.row['params'].get('digits',3)
        self.stats.setText('EC50   '+fixed(fit.get('ec50'),digits)+' '+unit+'     R²   '+fixed(fit.get('r2'),4)+
           '\n95% 置信区间   '+fixed(fit.get('lower'),digits)+' 至 '+fixed(fit.get('upper'),digits)+' '+unit)
        self.eq.setText((fit.get('equation') or '')+'    X = log₁₀(浓度数值)，Y = 10 × 抑制率比例')
        self.eq.setVisible(bool(fit.get('equation')) and self.row['params']['method']=='linear')
        issues=fit.get('warnings') or []
        self.warn.setText('  '.join(issues)[:100])
        self.warn.setToolTip('\n'.join(issues))
        self.warn.setVisible(bool(issues))
        self.figure=self.plots.get((g['fungus'],g['compound']),'')
        if not self.figure and len(self.data['groups'])==1:
            curves=[k[:-4] for k in self.outputs if k.endswith('-fit.png')]
            if len(curves)==1:
                self.figure=curves[0]
        self.image.image=G.QPixmap()
        self.image.clear()
        if self.figure and self.figure+'.png' in self.outputs:
            self.image.load(self.p.preview(self.outputs[self.figure+'.png'])[1])
        else:
            self.image.setText('没有可用的曲线，请检查结果表的诊断信息。')
        self.right.setCurrentIndex(1)

    def large(self):
        check(not self.image.image.isNull(),'暂无可放大的曲线')
        d,lay=self.panel.dialog(self.head.text(),990,715)
        large=Plot(d.accept)
        large.image=self.image.image
        lay.addWidget(large,1)
        large.scale()
        d.exec_()

    def export(self,kind):
        name=self.figure+'.'+kind
        check(kind=='batch' or name in self.outputs,'暂无可导出的图片')
        folder=W.QFileDialog.getExistingDirectory(self.w,'导出明文副本，请选择本人专用目录')
        if folder:
            if kind=='batch':
                dest=self.p.export_group(self.outputs['ec50.json'],folder)
            else:
                dest=self.p.export(self.outputs[name],folder)
            self.w.notice('已导出至 '+str(dest))

    def history(self):
        check(not self.pending,'请先等待当前任务完成')
        check(self.recent,'暂无完成的直径任务')
        d,v=self.panel.dialog('本课题的直径核对与拟合结果',810,435)
        grid=table(['任务','编号','输入','提交时间'],[
           (row['title'],row['id'][:8],next(iter(row['paths'].values()),'模拟示例'),when(row['ts'])) for row in self.recent])
        v.addWidget(grid,1)
        bar(v,None,self.btn('打开批次',d.accept,True))
        grid.cellDoubleClicked.connect(lambda *_:d.accept())
        if d.exec_() and grid.currentRow()>=0:
            self.show_row(self.recent[grid.currentRow()])
