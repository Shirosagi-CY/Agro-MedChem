"""Student experiment sheets. Compute immutable copies and discard any stale response."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from copy import deepcopy
import math,tempfile
from PyQt5 import QtCore as C,QtWidgets as W,QtGui as G
from desktop import label,edit,stack,bar,combo,table,when
from datagrid import DataGrid,LIMITS,confirm_change
import compound_ui,compounds,runqueue as queue,labdata as db,labelbook,sheet_engine
from vault import uid,check,external

def pct(n):
    return '—' if n is None else '%.2f%%'%(100*n)
def num(n,places=3):
    return 'n.a.' if n is None else ('%.*f'%(places,n))
def plain(box,txt):
    for s in txt:box.addItem(s)
    box.setSizeAdjustPolicy(W.QComboBox.AdjustToMinimumContentsLengthWithIcon)
    return box

def choose(items,fn,title,parent):
    m=W.QMenu(parent)
    for key,name in items.items():m.addAction(name,lambda checked=False,k=key:fn(k))
    b=W.QPushButton(title)
    b.setMenu(m)
    return b

def empty(fungus=''):
    return dict(fungus=fungus,ck=[],initial='0',rows=[])

class Curve(W.QWidget):
    """Diagnostic thumbnail of the fitted JS model, not another fit."""
    def __init__(self):
        super().__init__()
        self.g=None
        self.setMinimumHeight(95)
        self.setSizePolicy(W.QSizePolicy.Expanding,W.QSizePolicy.Expanding)
    def paintEvent(self,event):
        p=G.QPainter(self)
        p.setRenderHint(G.QPainter.Antialiasing)
        p.fillRect(self.rect(),G.QColor('white'))
        p.setFont(G.QFont('Arial',9))
        if not self.g:return
        pts=[(math.log10(r['concentration']),100*y) for r in self.g['rows'] for y in r['rates'] if y is not None]
        if not pts:return
        a=min(x for x,y in pts)
        b=max(x for x,y in pts)
        dy=max(100,max(y for x,y in pts))
        lo=min(0,min(y for x,y in pts))
        w,h=self.width()-53,self.height()-46
        left,base=34,h+11
        def at(x,y):return C.QPointF(left+4+(x-a)*(w-8)/max(b-a,1e-9),base-(y-lo)*h/(dy-lo))
        p.setPen(G.QPen(G.QColor('black'),1.3))
        p.drawLine(left,11,left,base)
        p.drawLine(left,base,left+w,base)
        for y in (0,50,100):
            yy=round(at(a,y).y())
            p.drawText(0,yy-9,left-6,17,C.Qt.AlignRight|C.Qt.AlignVCenter,str(y))
            p.drawLine(left-4,yy,left,yy)
        for x in (a,(a+b)/2,b):
            xx=round(at(x,0).x())
            p.drawLine(xx,base,xx,base+4)
            p.drawText(xx-22,base+4,44,17,C.Qt.AlignCenter,'%.2g'%x)
        p.drawText(left,base+18,w,16,C.Qt.AlignCenter,'log10(C / '+self.unit+')')
        p.setClipRect(left-4,6,w+9,h+10)
        curve=self.g.get('fit',{}).get('curve',[])
        if curve:
            p.setPen(G.QPen(G.QColor('#265C9D'),2))
            p.save()
            p.setClipRect(left,11,w,h)
            p.drawPolyline(G.QPolygonF([at(x,y) for x,y in curve if abs(y)<1e9]))
            p.restore()
        p.setPen(G.QPen(G.QColor('white'),.6))
        p.setBrush(G.QColor('#C55532'))
        for x,y in pts:p.drawEllipse(at(x,y),2.8,2.8)

class Block(W.QWidget):
    def __init__(self,owner,info):
        super().__init__()
        self.editor=owner
        self.mode=m=owner.mode
        self.setObjectName('block')
        v=stack(self,3)
        v.setSpacing(6)
        self.fungus=plain(W.QComboBox(),[])
        self.fungus.setEditable(True)
        self.fungus.setInsertPolicy(W.QComboBox.NoInsert)
        self.fungus.setCompleter(None)
        self.fungus.setMinimumWidth(128)
        self.fungus.setMaximumWidth(215)
        self.fungus.lineEdit().setPlaceholderText('选择或输入真菌名称')
        self.fungus.lineEdit().setMaxLength(81)
        self.latin=labelbook.italic(label(''))
        self.abbr=labelbook.italic(label(''))
        self.latin.setWordWrap(False)
        self.latin.setMinimumWidth(0)
        self.latin.setSizePolicy(W.QSizePolicy.Preferred,W.QSizePolicy.Preferred)
        self.latin.setMaximumWidth(255)
        self.abbr.setMaximumWidth(95)
        self.initial=edit('0')
        self.initial.setMaximumWidth(70)
        self.initial.setText(str(info.get('initial') or '0'))
        self.initial.setVisible(m=='diameter')
        self.init_label=label('初始直径 (mm)')
        self.init_label.setVisible(m=='diameter')
        self.expand=owner.btn('＋ 重复',self.repeats)
        self.expand.setToolTip('显示第 4 到 6 次重复。粘贴相应数据时自动展开。')
        self.expand.setVisible(m!='screen')
        bar(v,'真菌',self.fungus,self.latin,self.abbr,None,self.init_label,self.initial,self.expand,
            owner.btn('登记标签',lambda:labelbook.manage(owner.w,owner.p,self.name())))
        self.options(info.get('fungus',''))
        self.ck=None
        self.last_ck=False
        if m!='rates':
            self.ck=DataGrid('ck3' if m=='screen' else 'ck6')
            self.ck.set_rows([info.get('ck',[])])
            self.ck.setMaximumWidth(364 if m=='screen' else 514)
            self.ck.setMinimumWidth(228 if m=='screen' else 350)
            self.ckMean=label('CK 均值    —','brand')
            self.ck.changed.connect(lambda:self.changed(True))
            self.ck.notice.connect(owner.message)
            bar(v,label('本区 CK','brand'),self.ck,self.ckMean,None)
        self.grid=DataGrid(m)
        self.grid.set_rows(info.get('rows',[]))
        self.grid.changed.connect(lambda:self.changed(False))
        self.grid.notice.connect(owner.message)
        self.grid.compound.connect(lambda code:owner.w.invoke(lambda:compound_ui.show_card(owner.w,owner.p,code)))
        compound_ui.bind(self.grid,owner.p)
        self.grid.selectionModel().currentChanged.connect(lambda *_:owner.details())
        v.addWidget(self.grid,1)
        self.initial.textEdited.connect(lambda *_:self.changed(False))
        self.fungus.currentTextChanged.connect(self.fungus_changed)
        self.wide=False
        if m!='screen':self.repeats(initial=True)

    def extra(self):
        return any(any(row[5:]) for row in self.grid.rows()) or bool(self.ck and any(self.ck.rows()[0][3:]))

    def repeats(self,initial=False):
        if self.mode=='screen':return
        if not initial and self.wide and self.extra():
            self.editor.message('第 4 至 6 列仍有读数，保留六列以便核对。')
            return
        self.wide=self.extra() if initial else not self.wide
        self.expand.setText('收起空列' if self.wide else '＋ 重复')
        for g,first in ((self.grid,5),(self.ck,3)):
            if g:
                for col in range(first,first+3):g.setColumnHidden(col,not self.wide)
                if not self.wide and g.currentIndex().column()>=first:g.setCurrentIndex(g.model().index(0,0))

    def options(self,name):
        self.fungus.blockSignals(True)
        self.fungus.clear()
        for f in self.editor.names['fungi']:
            self.fungus.addItem(f['name'])
            self.fungus.setItemData(self.fungus.count()-1,'  ·  '.join(x for x in (f['zh'],f['latin'],f['abbr']) if x),C.Qt.ToolTipRole)
        self.fungus.setCurrentIndex(self.fungus.findText(name))
        self.fungus.setEditText(name)
        self.fungus.blockSignals(False)
        self.show_names()

    def name(self):return self.fungus.currentText().strip()
    def show_names(self):
        f=next((s for s in self.editor.names['fungi'] if s['name']==self.name()),{})
        raw=f.get('latin','')
        self.latin.setText(raw[:27]+'…' if len(raw)>28 else raw)
        self.latin.setToolTip(f.get('latin',''))
        self.abbr.setText(f.get('abbr',''))
    def fungus_changed(self,*a):
        self.show_names()
        i=self.editor.blocks.indexOf(self)
        if i>=0:self.editor.blocks.setTabText(i,(self.name() or '未命名')[:17])
        self.changed(False)
    def changed(self,ck):
        if not self.wide and self.mode!='screen' and self.extra():self.repeats()
        self.last_ck=ck
        self.editor.modified()
    def data(self):
        return dict(fungus=self.name(),initial=self.initial.text().strip() if self.mode=='diameter' else '0',
                    ck=self.ck.rows()[0] if self.ck else [],rows=self.grid.rows())

class Editor:
    def __init__(self,panel):
        self.panel=panel
        self.w,self.p,self.tabs=panel.w,panel.p,panel.tabs
        self.page=W.QWidget()
        self.index=self.tabs.addTab(self.page,'实验数据')
        self.btn=self.w.button
        self.names=db.names(self.p)
        self.live=True
        self.loading=True
        self.epoch=0
        self.dirty=False
        self.pending=None
        self.future=None
        self.thread=ThreadPoolExecutor(max_workers=1)
        self.queued=None
        self.results=None
        self.fits={}
        self.mapped={}
        self.doc=None
        self.archive=False
        self.page.setStyleSheet('QPushButton{padding:6px 8px}QTabBar::tab{padding:7px 13px}QLineEdit,QComboBox{padding:5px}')
        body=stack(self.page,11)
        body.setSpacing(8)
        self.name=edit('实验名称')
        self.name.setMaxLength(95)
        self.name.setMinimumWidth(105)
        self.name.setMinimumHeight(32)
        self.name.setSizePolicy(W.QSizePolicy.Expanding,W.QSizePolicy.Fixed)
        self.name.setMaximumWidth(310)
        self.mode_title=label('','brand')
        self.saved=label('')
        self.saved.setWordWrap(False)
        self.saved.setStyleSheet('color:#587178;font-size:12px')
        self.saved.setMaximumWidth(106)
        self.demo=choose(db.MODES,lambda m:self.w.invoke(lambda:self.demo_data(m)),'模拟示例',self.page)
        self.create=choose(db.MODES,lambda m:self.w.invoke(lambda:self.new(m)),'新建',self.page)
        self.history_btn=self.btn('打开 / 历史',self.library)
        self.archive_btn=self.btn('分析并归档',self.publish,True)
        self.save_btn=self.btn('保存',self.manual)
        bar(body,self.mode_title,self.name,self.saved,None,self.create,self.demo,self.history_btn,self.btn('导入 Excel',self.import_file),
            self.save_btn,self.btn('导出原表',self.export),self.archive_btn)
        self.controls=W.QWidget()
        vv=stack(self.controls,0)
        self.unit=plain(W.QComboBox(),[])
        self.unit.setEditable(True)
        self.unit.setFixedWidth(93)
        self.unit.setToolTip('只更改单位标签，不自动换算数值。初筛中新导出的原表也保留单位。')
        self.unit.lineEdit().setMaxLength(24)
        self.display=combo(list(db.FORMATS.values()))
        self.display.setMinimumWidth(92)
        self.add_btn=self.btn('＋ 真菌',self.add_block)
        bar(vv,self.add_btn,self.btn('复制编号',self.copy_codes),self.btn('移除本区',self.remove_block),
            self.btn('撤销',lambda:self.undo(False)),self.btn('重做',lambda:self.undo(True)),
            self.btn('插行',lambda:self.block().grid.insert_row()),self.btn('删行',lambda:self.block().grid.delete_rows()),
            None,'单位',self.unit,'图签',self.display)
        body.addWidget(self.controls)
        self.split=W.QSplitter(C.Qt.Horizontal)
        body.addWidget(self.split,1)
        self.blocks=W.QTabWidget()
        self.blocks.setMinimumWidth(397)
        self.blocks.setUsesScrollButtons(True)
        self.blocks.currentChanged.connect(self.on_tab)
        self.split.addWidget(self.blocks)
        self.right=W.QFrame()
        self.right.setObjectName('card')
        self.right.setMinimumWidth(284)
        self.right.setMaximumWidth(428)
        self.split.addWidget(self.right)
        self.split.setCollapsible(0,False)
        self.split.setCollapsible(1,True)
        self.split.setSizes([895,305])
        right=stack(self.right,12)
        right.setSpacing(7)
        self.summary=label('','h2')
        self.toggle=self.btn('核对明细',self.review_table)
        bar(right,self.summary,None,self.toggle)
        self.pair=plain(W.QComboBox(),[])
        self.pair.setMinimumWidth(118)
        self.method=combo(['直线法','S 型 · 4PL'])
        self.method.setMinimumWidth(112)
        bar(right,self.pair,self.method)
        self.fitbox=W.QWidget()
        box=stack(self.fitbox,0)
        self.auto=W.QCheckBox('自动重拟合')
        self.fit_btn=self.btn('拟合',self.fit,True)
        self.all=W.QCheckBox('全部组合')
        bar(box,self.auto,self.all,None,self.fit_btn)
        right.addWidget(self.fitbox)
        self.head=label('','brand')
        self.head.setWordWrap(True)
        self.stats=label('')
        self.stats.setTextInteractionFlags(C.Qt.TextSelectableByMouse)
        self.curve=Curve()
        self.note=label('','sub')
        self.note.setMaximumHeight(65)
        self.note.setToolTipDuration(60000)
        right.addWidget(self.head)
        right.addWidget(self.stats)
        right.addWidget(self.curve,1)
        self.screen_detail=label('','sub')
        right.addWidget(self.screen_detail,1)
        right.addWidget(self.note)
        self.raw=label('','sub')
        self.raw.setMaximumHeight(45)
        self.status=label('','brand')
        self.status.setWordWrap(True)
        self.status.setMaximumHeight(44)
        self.status.setTextInteractionFlags(C.Qt.TextSelectableByMouse)
        body.addWidget(self.raw)
        body.addWidget(self.status)
        self.save_key=W.QShortcut(G.QKeySequence.Save,self.page)
        self.save_key.setContext(C.Qt.WidgetWithChildrenShortcut)
        self.save_key.activated.connect(lambda:self.w.invoke(self.manual))
        self.name.textEdited.connect(self.name.setToolTip)
        self.name.textEdited.connect(lambda *_:self.mark())
        self.unit.currentTextChanged.connect(self.modified)
        self.display.currentIndexChanged.connect(lambda *_:self.mark())
        self.pair.activated.connect(lambda *_:self.select_pair())
        self.method.currentIndexChanged.connect(lambda *_:self.selection())
        self.auto.toggled.connect(lambda _:self.render())
        self.all.toggled.connect(lambda _:self.render())
        self.delay=C.QTimer(self.page)
        self.delay.setSingleShot(True)
        self.delay.timeout.connect(lambda:self.w.invoke(self.review))
        self.saver=C.QTimer(self.page)
        self.saver.setSingleShot(True)
        self.saver.timeout.connect(lambda:self.w.invoke(self.flush))
        self.poll=C.QTimer(self.page)
        self.poll.timeout.connect(lambda:self.w.invoke(self.finish))
        self.tabs.currentChanged.connect(self.enter)
        self.loading=False
        first=next((r for r in db.history(self.p) if not r['rev']),None)
        if first:self.open(first['doc'])
        else:self.new('diameter')


    def block(self):return self.blocks.currentWidget()
    def pages(self):return [self.blocks.widget(i) for i in range(self.blocks.count())]
    def data(self):
        return dict(mode=self.mode,unit=self.unit.currentText().strip(),blocks=[b.data() for b in self.pages()],
                    demo=self.simulated,display=list(db.FORMATS)[self.display.currentIndex()],
                    name=self.name.text().strip(),origin=self.origin,method=self.method_id())
    def method_id(self):return 'sigmoid' if self.method.currentIndex()==1 else 'linear'
    def message(self,msg):
        self.status.setText(str(msg).split('\n')[0][:98])
        self.status.setToolTip(str(msg))
    def active(self):
        return self.live and self.w.project is self.p and self.p.session.active==self.p.guard
    def enter(self,i):
        if self.active() and not self.loading:
            self.w.invoke(self.flush)
    def flush(self):
        if self.dirty and self.active():
            self.saver.stop()
            db.save_draft(self.p,self.doc,self.data())
            self.saved.setText('已保存  '+C.QTime.currentTime().toString('HH:mm'))
            self.dirty=False
    def manual(self):
        W.QApplication.focusWidget() and W.QApplication.focusWidget().clearFocus()
        self.dirty=True
        self.flush()
        if self.input_errors() or (self.results or {}).get('errors'):
            self.message('已保留待更正的草稿。请核对标红的输入，当前不能分析并归档。')
            return
        self.message('草稿已保存在本课题，可从「打开 / 历史」继续编辑。')
    def mark(self):
        if self.loading or not self.active():return
        self.dirty=True
        self.saved.setText('正在保存…')
        self.saver.start(320)
    def dispose(self):
        if not self.live:return
        if self.active():self.flush()
        self.live=False
        self.delay.stop()
        self.poll.stop()
        self.saver.stop()
        self.queued=None
        self.thread.shutdown(wait=False)
    def undo(self,redo):
        b=self.block()
        g=b.ck if b.ck and b.last_ck else b.grid
        if redo:g.redo()
        else:g.undo()

    def rename_status(self):
        self.mode_title.setText(('模拟  ·  ' if self.simulated else '')+db.MODES[self.mode].replace('已有抑制率','百分数'))
    def new(self,mode):
        self.fill(dict(mode=mode,blocks=[empty()],demo=False,name='',unit='mm' if mode=='screen' else 'μM'))
        self.message('先选择或输入真菌名。可直接从 Excel 粘贴连续多行，右键可筛选和排序。')
    def fill(self,data,doc=None):
        self.flush()
        self.delay.stop()
        self.loading=True
        self.epoch+=1
        self.queued=None
        self.results=None
        self.mapped={}
        self.fits={}
        self.names=db.names(self.p)
        self.mode=data['mode']
        self.simulated=bool(data.get('demo'))
        self.origin=data.get('origin','')
        self.doc=doc or uid()
        self.saved.setText('已打开草稿' if doc else '未保存')
        self.name.setText(str(data.get('name','')))
        self.name.setCursorPosition(0)
        self.name.setToolTip(self.name.text())
        self.rename_status()
        self.unit.clear()
        self.unit.addItems(['mm','cm','%','OD','mg','g'] if self.mode=='screen' else ['μM','mg/L','μg/mL','mM','nM','mg/mL','ppm'])
        self.unit.setCurrentText(data.get('unit') or ('mm' if self.mode=='screen' else 'μM'))
        self.display.setCurrentIndex(list(db.FORMATS).index(data.get('display',self.names['mode'])))
        self.method.setCurrentIndex(1 if data.get('method')=='sigmoid' else 0)
        self.auto.setChecked(False)
        self.all.setChecked(False)
        screen=self.mode=='screen'
        self.summary.setText('抑制率核对' if screen else 'EC50 预览')
        for w in (self.method,self.fitbox,self.curve):w.setVisible(not screen)
        self.screen_detail.setVisible(screen)
        self.note.setText('')
        self.head.clear()
        self.stats.clear()
        self.pair.clear()
        self.screen_detail.clear()
        self.raw.clear()
        self.curve.g=None
        self.curve.update()
        while self.blocks.count():
            b=self.blocks.widget(0)
            self.blocks.removeTab(0)
            b.deleteLater()
        for d in data['blocks'] or [empty()]:self.add_one(d)
        self.blocks.setCurrentIndex(0)
        self.loading=False
        if not doc and (self.origin or self.simulated):self.mark()
        self.modified(save=False)

    def add_one(self,data):
        b=Block(self,data)
        i=self.blocks.addTab(b,(b.name() or '未命名')[:17])
        self.blocks.setCurrentIndex(i)
        return b
    def add_block(self):
        check(self.blocks.count()<50,'每份表最多 50 个区')
        self.add_one(empty()).fungus.setFocus()
        self.modified()
    def copy_codes(self):
        rows=self.block().grid.rows()
        check(any(r[0] for r in rows),'请先输入编号')
        check(self.blocks.count()<50,'每份表最多 50 个区')
        n=1 if self.mode=='screen' else 2
        d=empty()
        d['rows']=[r[:n] for r in rows]
        self.add_one(d).fungus.setFocus()
        self.modified()
        self.message('已新建真菌区，只复制编号和可用浓度。本区 CK 和处理读数需独立填写。')
    def remove_block(self):
        check(self.blocks.count()>1,'需保留至少一个真菌区，可新建另一份表。')
        b=self.block()
        if confirm_change(self.w,'移除本区','将从草稿移除当前真菌及所有读数。保留已归档版本。是否继续？','移除本区'):
            self.blocks.removeTab(self.blocks.indexOf(b))
            b.deleteLater()
            self.modified()
    def renamed(self):
        self.names=db.names(self.p)
        for b in self.pages():b.options(b.name())
        self.display.setCurrentIndex(list(db.FORMATS).index(self.names['mode']))
        self.render()
    def demo_data(self,mode):
        self.flush()
        self.start('demo',dict(mode=mode))
    def open(self,doc,rev=0):
        data,meta=db.load(self.p,doc,rev)
        if rev:
            data.update(name=meta['name']+' · V%d 副本'%rev,origin=doc+' / V'+str(rev))
        self.fill(data,None if rev else doc)
        self.message('已从历史版本复制，可安全修改。新分析将使用当前课题的结构与名称。' if rev else '已打开本课题的草稿。')
    def library(self):
        self.flush()
        records=db.history(self.p)
        check(records,'请先保存一份草稿或导入原表。')
        d,v=self.panel.dialog('本课题数据与历史版本',940,475)
        v.addWidget(label('打开草稿可继续编辑。已归档版本作为新草稿打开，不覆盖历史数据。','sub'))
        grid=table(['实验名称','数据类型','标记','表号','版本','更新时间'],[
            (x['name'],db.MODES[x['mode']],'模拟' if x['demo'] else '录入',x['doc'][:8],
            'V'+str(x['rev']) if x['rev'] else '草稿',when(x['ts'])) for x in records])
        grid.selectRow(0)
        grid.cellDoubleClicked.connect(lambda *_:d.accept())
        v.addWidget(grid,1)
        def compare():
            r=records[grid.currentRow()]
            prior=[a for a in records if a['doc']==r['doc'] and 0<a['rev']<(r['rev'] or math.inf)]
            check(prior,'没有更早的归档版本')
            prev=max(a['rev'] for a in prior)
            before=db.load(self.p,r['doc'],prev)[0]
            after=db.load(self.p,r['doc'],r['rev'])[0]
            self.diff_dialog(before,after,prev)
        bar(v,self.btn('与前一版本比较',compare),None,self.btn('取消',d.reject),self.btn('打开',d.accept,True))
        if d.exec_() and grid.currentRow()>=0:
            row=records[grid.currentRow()]
            self.open(row['doc'],row['rev'])
    def diff_dialog(self,before,after,prev):
        def cells(d):
            result={('全表',k):d.get(k,'') for k in ('name','unit','method','display')}
            for i,b in enumerate(d['blocks']):
                key='区 %02d'%(i+1)
                result[(key,'真菌')]=b['fungus']
                result[(key,'初始直径')]=b['initial']
                for j,v in enumerate(b['ck']):result[(key,'CK '+str(j+1))]=v
                for r,row in enumerate(b['rows']):
                    for j,v in enumerate(row):
                        result[(key,'%04d 行 / %s 列'%(r+1,chr(65+j)))]=v
            return result
        left,right=cells(before),cells(after)
        rows=[(i,k,str(left.get((i,k),'')),str(right.get((i,k),''))) for i,k in sorted(left.keys()|right.keys())
              if left.get((i,k),'')!=right.get((i,k),'')]
        d,v=self.panel.dialog('按原始位置对照 · %d 处变化'%len(rows),760,440)
        v.addWidget(label('按输入位置比较，行的插入、移动或删除会影响后续行的位置。最多显示 2000 项。','sub'))
        v.addWidget(table(['真菌区','位置','V%d'%prev,'所选版本'],rows[:2000],stretch=1))
        d.exec_()

    def import_file(self):
        path,_=W.QFileDialog.getOpenFileName(self.w,'打开初筛、直径或逐次抑制率模板','','Excel (*.xlsx)')
        if path:
            checked=external(self.p.session.lab.root,path)
            check(checked.stat().st_size<=16*1024*1024,'请输入 16 MB 内的普通 XLSX')
            self.import_asset(self.p.ingest([checked])[0])
    def import_asset(self,aid):
        self.flush()
        self.tabs.setCurrentIndex(self.index)
        content,name=sheet_engine.original(self.p,aid)
        self.start('read',{},dict(origin=aid,name=Path(name).stem),content)
    def export(self):
        check(self.ready(),'请核对全部真菌的数据，等待校验通过。')
        path,_=W.QFileDialog.getSaveFileName(self.w,'导出原始数据副本到个人目录','experiment-'+self.doc[:8]+'.xlsx','Excel (*.xlsx)')
        if path:
            dest=external(self.p.session.lab.root,path)
            check(dest.suffix.lower()=='.xlsx' and not dest.exists(),'请另选新文件名，不覆盖原件。')
            self.flush()
            self.start('save',self.data(),dict(dest=dest))
    def publish(self):
        W.QApplication.focusWidget() and W.QApplication.focusWidget().clearFocus()
        check(self.ready(),'请核对全部真菌的数据，等待校验通过。')
        check(not self.panel.active and not self.pending,'请先等待本次任务结束')
        if self.mode!='screen':
            check(self.current() is not None,'请选择一个组合')
            check(self.fitted() is not None,'请先预览拟合结果，再分析并归档。')
            if self.all.isChecked():check(all(self.fitted(g) for g in self.groups()),'请先对全部组合执行拟合')
        self.manual()
        self.start('save',self.data(),dict(names=db.names(self.p),cards=compounds.current_version(self.p),
            group=None if self.all.isChecked() or self.mode=='screen' else self.current()['id']))
    def submitted(self,result,extra,data):
        if 'dest' in extra:
            with self.p.access(True):
                with external(self.p.session.lab.root,extra['dest']).open('xb') as f:f.write(result['book'])
            self.message('已导出原表副本   '+extra['dest'].name)
            return
        with tempfile.TemporaryDirectory(prefix='am-version-') as tmp:
            original=Path(tmp)/'input.xlsx'
            original.write_bytes(result['book'])
            aid,rev=db.snapshot(self.p,self.doc,data,original,extra['names'],extra['cards'])
        if self.mode=='screen':tool,opts='assay.inhibition',{}
        else:
            tool='ec50.diameter_fit' if self.mode=='diameter' else 'ec50.fit'
            opts=dict(input='inputs/'+queue.layout(self.p.assets(),[aid])[aid],method=self.method_id(),plots=True)
            if extra['group'] is not None:opts['group']=extra['group']
        self.pending=queue.submit(self.p,self.panel.cid,tool,[aid],opts)
        self.saved.setText('已归档 V%d'%rev)
        self.message('输入已归档，结果正在生成   #'+self.pending[:8]+'    可在任务队列查看。')
        self.panel.refresh(True)
    def sync(self,rows):
        if not self.pending:return
        row=next((r for r in rows if r['id']==self.pending),None)
        if row and row['state'] not in queue.ACTIVE+('pending',):
            self.pending=None
            state='已完成，可在「资料与结果」查看' if row['state']=='done' else '未完成，请在「任务队列」复核'
            self.message('任务 #'+row['id'][:8]+'    '+state)
            self.controls_state()



    def ready(self):
        return bool(self.groups() and not self.results.get('errors'))
    def groups(self):return (self.results or {}).get('groups',[])
    def current(self):
        return next((g for g in self.groups() if g['id']==self.pair.currentData()),None)
    def controls_state(self):
        can=self.ready()
        self.fit_btn.setEnabled(can and self.current() is not None and not self.future)
        self.toggle.setEnabled(bool(self.groups()))
        complete=can and (self.mode=='screen' or bool(self.fitted()) and
              (not self.all.isChecked() or all(self.fitted(g) for g in self.groups())))
        self.archive_btn.setEnabled(bool(complete and not self.pending and not self.future))
    def modified(self,*_,save=True):
        if self.loading or not self.active():return
        self.epoch+=1
        if save:self.mark()
        self.results=None
        self.mapped={}
        for b in self.pages():
            b.grid.set_results([])
            b.grid.set_errors({})
            if b.ck:
                b.ck.set_errors({})
                b.ckMean.setText('CK 均值    —')
        self.raw.clear()
        self.head.setText('已修改，待核对' if self.dirty else '等待录入')
        self.stats.clear()
        self.note.clear()
        self.curve.g=None
        self.curve.update()
        self.screen_detail.clear()
        self.pair.setEnabled(False)
        self.controls_state()
        if not any(b.grid.rows() or (b.ck and any(b.ck.rows()[0])) for b in self.pages()):
            self.delay.stop()
            self.message('粘贴数据时只选输入列。空白表示缺测，实测为零请填 0。')
            return
        self.message('正在核对原始读数…')
        self.delay.start(215)
    def input_errors(self):
        return [dict(block=i,row=-1 if g.ck else r,col=c,message=message)
                for i,block in enumerate(self.pages()) for g in (block.ck,block.grid) if g
                for r,c,message in g.invalid_inputs()]
    def review(self):
        errors=self.input_errors()
        if errors:
            self.reviewed(dict(groups=[],errors=errors))
            return
        self.start('review',self.data())
    def start(self,kind,data,extra=None,book=None):
        if not self.active():return
        if self.future:
            if kind=='review':
                self.queued=True
                return
            check(not self.archive,'另一个操作正在写入或导入。')
            self.epoch+=1
            self.queued=None
        if kind in ('demo','read','save'):
            self.delay.stop()
            self.page.setEnabled(False)
            self.archive=True
            self.message('正在处理工作表…')
        if kind=='fit':self.message('正在拟合，请稍候…')
        self.task=(self.epoch,kind,data,extra)
        self.future=self.thread.submit(sheet_engine.action,kind,data,book)
        self.poll.start(55)
        self.controls_state()

    def finish(self):
        if not self.active() or not self.future or not self.future.done():return
        self.poll.stop()
        future=self.future
        self.future=None
        token,kind,data,extra=self.task
        self.task=None
        if self.archive:
            self.page.setEnabled(True)
            self.archive=False
        try:
            if token!=self.epoch:return
            response=future.result()
            if kind in ('demo','read'):
                for block in response['blocks']:
                    check(len(block['rows'])<=LIMITS[response['mode']],'单区行数超限，请拆分工作簿')
                check(0<len(response['blocks'])<=50,'需要 1 至 50 个真菌区')
                if kind=='demo':
                    response['name']='模拟数据 · '+db.MODES[response['mode']]
                else:response.update(extra)
                if response['mode']=='screen' and not response.get('unit'):
                    response['unit']='mm'
                    response.setdefault('warnings',[]).append('旧表没有记录读数单位，暂按 mm 显示。请在「单位」中核对或改选。')
                self.fill(response)
                self.message('已导入独立草稿，原始文件保持不变。')
                if response.get('warnings'):self.w.notice('\n'.join(response['warnings']))
            elif kind=='review':self.reviewed(response)
            elif kind=='fit':
                check(not response.get('errors'),(response.get('errors') or [{}])[0].get('message','请重新检查输入'))
                for g in response['groups']:
                    if g.get('fit'):
                        self.fits[self.signature(g,data['method'])]=g['fit']
                self.render()
                if self.fitted():self.message('拟合预览已更新。点击「分析并归档」可保存输入版本并生成正式表格与图。')
                elif not self.future:self.message('方法或选择已改变。请选择当前组合，再点击「拟合」。')
            else:self.submitted(response,extra,data)
        except Exception as e:
            self.message('请核对    '+str(e))
            if kind=='fit':self.note.setText(str(e)[:110])
            if not self.p.session.key:self.w.logout()
        finally:
            if self.active():
                self.controls_state()
                if self.queued and not self.future:
                    self.queued=None
                    self.delay.start(1)
    def fit(self):
        check(self.ready() and self.current(),'请先核对本表的所有真菌区')
        data=self.data()
        if not self.all.isChecked():data['group']=self.current()['id']
        self.start('fit',data)
    def signature(self,g,method=None):
        return (g['fungus'],g['compound'],method or self.method_id(),self.unit.currentText(),tuple(g.get('ck') or []),g.get('initial'),
                tuple((r.get('concentration'),tuple(r.get('rates',[])),tuple(r.get('diameters',[]))) for r in g['rows']))
    def fitted(self,g=None):
        g=g or self.current()
        return self.fits.get(self.signature(g)) if g else None
    def reviewed(self,result):
        self.results=result
        self.mapped={}
        for g in self.groups():
            for r in g['rows']:self.mapped[(r['block'],r['index'])]=(g,r)
        errors=result.get('errors',[])
        for i,b in enumerate(self.pages()):
            rows=b.grid.rows()
            vals=[]
            for j in range(len(rows)):
                g,r=self.mapped.get((i,j),(None,None))
                vals.append([pct(r['mean']),pct(r['sd'])] if r else None)
            b.grid.set_results(vals)
            local=[x for x in errors if x['block']==i]
            b.grid.set_errors({(x['row'],x['col']):x['message'] for x in local if x['row']>=0})
            self.blocks.tabBar().setTabTextColor(i,G.QColor('#A44228' if local else '#18574A'))
            self.blocks.setTabToolTip(i,'\n'.join(x['message'] for x in local) or b.name())
            if b.ck:
                b.ck.set_errors({(0,x['col']):x['message'] for x in local if x['row']==-1})
                g=next((g for g in self.groups() if g['block']==i),{})
                b.ckMean.setText('CK 均值    '+num(g.get('ckMean'),2))
        self.pair.setEnabled(True)
        self.on_tab()
        if errors:
            x=errors[0]
            def location(e):
                i=e.get('block',-1)
                j=e.get('row',-2)
                name=self.blocks.tabText(i) if 0<=i<self.blocks.count() else '全表'
                return name+('  ·  第 %d 行'%(j+1) if j>=0 else '  ·  CK' if j==-1 else '')+'    '+e['message']
            self.message('请核对 %d 项    '%len(errors)+'\n'.join(location(e) for e in errors[:50]))
        elif not self.future:
            self.message('已核对   %d 个真菌区    %d 个组合    ·    '%(len(self.pages()),len(self.groups()))+
                  ('每区只使用本区 CK。可查看核对明细或归档统计。' if self.mode=='screen' else
                   '同一编号使用同色。核对读数后选择拟合方法。' if self.mode=='diameter' else
                   '按百分数录入，50 和 50% 均表示 50%。'))
    def on_tab(self,*_):
        if self.loading or not self.active() or not self.block():return
        old=self.pair.currentText()
        self.pair.clear()
        for g in self.groups():
            if g['block']==self.blocks.currentIndex():
                self.pair.addItem(g['compound'],g['id'])
        if self.pair.findText(old)>=0:self.pair.setCurrentText(old)
        self.details()
        self.render()
    def details(self):
        if self.loading or not self.block():return
        grid=self.block().grid
        i=grid.source_row() if hasattr(grid,'source_row') else grid.currentIndex().row()
        g,r=self.mapped.get((self.blocks.currentIndex(),i),(None,None))
        if r:
            self.raw.setText('%s   ·   第 %d 行   /   %d 次    逐次抑制率    '%(g['compound'],i+1,r['n'])+
                 '   /   '.join(pct(v) for v in r['rates'] if v is not None))
            if self.pair.currentData()!=g['id']:
                self.pair.setCurrentIndex(self.pair.findData(g['id']))
                self.render()
        else:self.raw.setText('点击任意浓度行查看逐次结果。右键可排序、筛选和向下填充。')
    def select_pair(self):
        g=self.current()
        if g and g.get('rows'):
            grid=self.block().grid
            row=g['rows'][0]['index']
            index=grid._view.mapFromSource(grid._source.index(row,0))
            if index.isValid():
                grid.setCurrentIndex(index)
                grid.scrollTo(index)
            else:self.raw.setText('该编号已被表格筛选隐藏，按 Esc 可恢复。')
        self.render()
    def selection(self):
        if self.loading:return
        self.mark()
        self.render()
    def render(self):
        if self.loading or not self.active():return
        self.controls_state()
        g=self.current()
        self.curve.g=None
        self.curve.update()
        self.note.clear()
        self.stats.clear()
        self.screen_detail.clear()
        if not g:
            self.head.setText('暂未选中有效数据')
            return
        alias=self.names['compounds'].get(g['compound'])
        self.head.setText(g['fungus']+'   /   '+g['compound']+('   ·   '+alias if alias else ''))
        f=self.fitted(g)
        warn=list(g.get('warnings') or [])
        if self.mode=='screen':
            r=g['rows'][0]
            self.stats.setText('平均抑制率    %s\n样本 SD       %s\n有效读数       %d'%(pct(r['mean']),pct(r['sd']),r['n']))
            self.screen_detail.setText('本区 CK\n'+'   /   '.join(str(x) for x in g['ck'] if x is not None)+
                '\n\n处理读数\n'+'   /   '.join(str(v) for v in r['diameters'] if v is not None)+
                '\n\n逐次抑制率\n'+'   /   '.join(pct(v) for v in r['rates'] if v is not None))
        elif not self.ready():
            self.stats.setText('请先核对所有区域的输入。')
        elif f:
            self.stats.setText('EC50   '+num(f.get('ec50'))+' '+self.unit.currentText()+'     R²   '+num(f.get('r2'),4)+
               '\n95% CI    '+num(f.get('lower'))+' – '+num(f.get('upper'))+
               ('\n'+f['equation'] if self.method_id()=='linear' and f.get('equation') else ''))
            warn.extend(f.get('warnings',[]))
            self.curve.g=dict(g,fit=f)
            self.curve.unit=self.unit.currentText()
        else:
            self.stats.setText('共 %d 个浓度，%d 次读数\n'%(len(g['rows']),sum(r['n'] for r in g['rows']))+
                ('数据或方法已修改，请重新拟合。' if self.fits else '核对后点击「拟合」查看结果。'))
            self.curve.g=g
            self.curve.unit=self.unit.currentText()
        if self.mode!='screen' and self.ready():
            self.curve.update()
            if self.auto.isChecked() and not self.future and (not f or self.all.isChecked() and not all(self.fitted(a) for a in self.groups())):
                self.fit()
        self.note.setStyleSheet('color:#A04725' if warn else '')
        txt='   '.join(warn) if warn else ('单行 CK 有效读数不足 2 次时不标星。' if self.mode=='screen' else
            '纵轴为抑制率 (%)。'+('直线方程中 Y 为抑制率比例 × 10。' if self.method_id()=='linear' else 'S 型采用绝对抑制率 50% 交点。'))
        self.note.setText(txt[:85])
        self.note.setToolTip(txt)
    def review_table(self):
        if self.mode=='screen':
            groups=self.groups()
            code=list(dict.fromkeys(g['compound'] for g in groups))
            bykey={(g['block'],g['compound']):g['rows'][0] for g in groups}
            def cell(i,name):
                r=bykey.get((i,name))
                return pct(r['mean'])+' ± '+pct(r['sd']) if r else '—'
            headers=['编号']+[b.name() for b in self.pages()]
            rows=[[name]+[cell(i,name) for i in range(len(headers)-1)] for name in code]
        else:
            headers=['编号','真菌','浓度','逐次抑制率','均值','SD']
            rows=[(g['compound'],g['fungus'],str(r['concentration']),' / '.join(pct(x) for x in r['rates'] if x is not None),
                   pct(r['mean']),pct(r['sd'])) for g in self.groups() for r in g['rows']]
        d,v=self.panel.dialog('按原始输入核对结果',980,575)
        v.addWidget(label('同一编号按本区 CK 核对。横线表示缺测。' if self.mode!='rates' else '已有百分数原样进入核对。','brand'))
        grid=table(headers,rows,stretch=1 if self.mode=='screen' else 3)
        if self.mode=='screen':
            grid.horizontalHeader().setMinimumSectionSize(158)
            for col in range(1,len(headers)):grid.horizontalHeader().setSectionResizeMode(col,W.QHeaderView.Stretch)
        compound_ui.bind(grid,self.p)
        v.addWidget(grid,1)
        d.exec_()

