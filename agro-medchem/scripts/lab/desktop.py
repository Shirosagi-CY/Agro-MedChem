"""Native, offline lab console. Passwords are entered only in the desktop application."""
import argparse
from datetime import datetime
from pathlib import Path
import sys
import time
from PyQt5 import QtCore as C, QtWidgets as W, QtGui as G

from vault import Lab, IDLE, check
from jobs import TASKS, SCRIPTS

STYLE="""
QWidget{font-family:"Microsoft YaHei UI","Noto Sans CJK SC",Arial;font-size:14px;color:#193845}
QMainWindow,QDialog,QWidget#surface{background:#f2f6f5}
QFrame#card{background:white;border:1px solid #d6e2e0;border-radius:11px}
QLabel{background:transparent;padding:1px}
QLabel#h1{font-size:25px;font-weight:bold;color:#143642}
QLabel#h2{font-size:17px;font-weight:bold}
QLabel#sub{color:#587178;font-size:13px}
QLabel#brand{color:#0d7267;font-weight:bold;font-size:13px;letter-spacing:1px}
QLabel#alert{color:#934714;background:#fff4df;padding:8px;border-radius:5px}
QLineEdit,QPlainTextEdit,QComboBox,QSpinBox{border:1px solid #c5d5d5;border-radius:5px;background:white;padding:6px;selection-background-color:#126962}
QLineEdit:focus,QPlainTextEdit:focus,QComboBox:focus{border:1px solid #138677}
QPushButton{background:white;border:1px solid #bbd2cf;padding:7px 13px;color:#165e59;border-radius:6px}
QPushButton:hover{background:#e1f3ef}QPushButton:disabled{color:#94abaa;background:#eef2f1}
QPushButton#main{background:#0b675f;border-color:#0b675f;color:white;font-weight:bold}
QPushButton#main:hover{background:#07534c}QPushButton#main:disabled{background:#81a9a6}
QTabWidget::pane{background:white;border:1px solid #d9e6e6;border-radius:5px}
QTabBar::tab{background:#e4eeed;color:#27564f;padding:10px 16px}
QTabBar::tab:selected{background:#126962;color:white}
QTableWidget{background:white;alternate-background-color:#f5f9f9;gridline-color:#e9efee;border:1px solid #d9e4e4;border-radius:6px;selection-background-color:#d2eee7;selection-color:#103e3c}
QHeaderView::section{background:#e0eeeb;color:#22534e;border:0;padding:8px;text-align:left;font-weight:bold}
"""


def label(t,style=''):
    w=W.QLabel()
    w.setTextFormat(C.Qt.PlainText)
    w.setText(str(t))
    w.setObjectName(style)
    w.setWordWrap(style!='brand' or len(t)>60)
    return w


def edit(hint='',secret=False):
    w=W.QLineEdit()
    w.setPlaceholderText(hint)
    if secret:
        w.setEchoMode(W.QLineEdit.Password)
        w.setMaxLength(256)
    return w


def stack(box,pad=18):
    v=W.QVBoxLayout(box)
    v.setContentsMargins(pad,pad,pad,pad)
    v.setSpacing(11)
    return v


def bar(layout,*items):
    line=W.QHBoxLayout()
    line.setSpacing(9)
    wide=[w for w in items if isinstance(w,W.QLabel) and w.objectName()=='sub']
    for item in items:
        if item is None:
            if not wide:
                line.addStretch()
        elif item in wide:
            line.addWidget(item,1)
        elif isinstance(item,str):
            line.addWidget(label(item))
        else:
            line.addWidget(item)
    layout.addLayout(line)


def combo(items):
    w=W.QComboBox()
    w.addItems(items)
    return w


def when(ts):
    return datetime.fromtimestamp(ts).strftime('%Y-%m-%d %H:%M')


def table(cols,rows,multi=False,stretch=0):
    w=W.QTableWidget(len(rows),len(cols))
    w.setHorizontalHeaderLabels(cols)
    w.setEditTriggers(W.QAbstractItemView.NoEditTriggers)
    w.setSelectionBehavior(W.QAbstractItemView.SelectRows)
    w.setSelectionMode(W.QAbstractItemView.ExtendedSelection if multi else W.QAbstractItemView.SingleSelection)
    w.verticalHeader().hide()
    w.setAlternatingRowColors(True)
    w.setShowGrid(False)
    w.verticalHeader().setDefaultSectionSize(37)
    for i,row in enumerate(rows):
        for j,val in enumerate(row):
            item=W.QTableWidgetItem(str(val))
            item.setToolTip(G.QTextDocumentFragment.fromPlainText(str(val)).toHtml())
            w.setItem(i,j,item)
    h=w.horizontalHeader()
    h.setDefaultAlignment(C.Qt.AlignLeft | C.Qt.AlignVCenter)
    h.setMinimumSectionSize(92)
    h.setSectionResizeMode(W.QHeaderView.ResizeToContents)
    h.setSectionResizeMode(stretch,W.QHeaderView.Stretch)
    return w


class Task(C.QThread):
    completed=C.pyqtSignal(str)
    def __init__(self,fn,parent):
        super().__init__(parent)
        self.fn=fn

    def run(self):
        try:
            note=self.fn()
        except Exception as exc:
            note='任务未完成\n'+str(exc)
        self.fn=None
        self.completed.emit(note)


class Window(W.QMainWindow):
    def __init__(self,lab):
        super().__init__()
        self.lab=lab
        self.session=self.project=self.running=None
        self.setWindowTitle('课题工作台  ·  Agro MedChem')
        self.setMinimumSize(960,670)
        area=W.QApplication.primaryScreen().availableGeometry()
        self.resize(min(1380,max(960,area.width()-40)),min(872,max(670,area.height()-56)))
        self.timer=C.QTimer(self)
        self.timer.timeout.connect(self.idle)
        self.timer.start(4000)
        W.QApplication.instance().installEventFilter(self)
        self.login_page()

    def eventFilter(self,obj,event):
        if self.session and event.type() in (C.QEvent.KeyPress,C.QEvent.MouseButtonPress,C.QEvent.Wheel):
            if time.monotonic()-self.session.last<IDLE:
                self.session.last=time.monotonic()
        return False

    def idle(self):
        if self.session:
            try:
                with self.lab.db() as db:
                    current=self.session.last
                    self.session.verify(db)
                    self.session.last=current
            except ValueError:
                modal=W.QApplication.activeModalWidget()
                if modal:
                    modal.reject()
                self.logout()

    def invoke(self,fn):
        try:
            fn()
        except Exception as exc:
            if self.session and not self.session.key:
                self.logout()
            self.notice(str(exc) or '数据核验未通过，请检查工作库和输入内容。','请核对')

    def button(self,title,fn,main=False):
        b=W.QPushButton(title)
        if main:
            b.setObjectName('main')
        b.clicked.connect(lambda _:self.invoke(fn))
        return b

    def notice(self,text,title='课题工作台'):
        d=W.QMessageBox(self)
        d.setWindowTitle(title)
        d.setTextFormat(C.Qt.PlainText)
        d.setText(text)
        d.exec_()

    def reset_view(self):
        if getattr(self,'panel',None):
            self.panel.dispose()
            self.panel=None
        old=self.takeCentralWidget()
        if old:
            old.hide()
            for field in old.findChildren(W.QLineEdit):
                if field.echoMode()==W.QLineEdit.Password:
                    field.clear()
            old.deleteLater()
        surface=W.QWidget()
        surface.setObjectName('surface')
        self.setCentralWidget(surface)
        return stack(surface,25)

    def flush_sheets(self):
        if getattr(getattr(self,'panel',None),'sheets',None):
            self.panel.sheets.flush()

    def logout(self):
        if self.session:
            if self.session.key:
                try:self.flush_sheets()
                except Exception:pass
            self.session.logout()
        self.session=self.project=None
        for dialog in reversed(self.findChildren(W.QDialog)):
            if dialog.isVisible():
                dialog.reject()
                dialog.hide()
        self.login_page()

    def login_page(self):
        ready=self.lab.ready()
        v=self.reset_view()
        v.addStretch()
        box=W.QFrame()
        box.setObjectName('card')
        box.setFixedWidth(516)
        panel=stack(box,30)
        panel.addWidget(label('AGRO  /  MEDCHEM      实验室','brand'))
        panel.addWidget(label('登录课题工作台' if ready else '设置首位教师账号','h1'))
        panel.addWidget(label('登录后只在所选课题内工作。离开电脑前请退出账号。' if ready else
                              '请由教师在本机完成首次设置。登录后可邀请多名教师和学生，每个人自行设置密码。','sub'))
        if ready:
            which=combo(['账号登录','首次注册或重置密码'])
            panel.addWidget(which)
        user=edit('账号')
        code=edit('粘贴教师提供的一次性码',True)
        pwd=edit('密码，首次设置至少 12 个字符',True)
        again=edit('再次输入新密码',True)
        for w in (user,code,pwd,again):
            panel.addWidget(w)
        def login():
            if not ready or which.currentIndex()==1:
                check(pwd.text()==again.text(),'两次密码不一致')
            if not ready:
                self.lab.initialize(user.text(),pwd.text())
            self.session=self.lab.authenticate(user.text(),pwd.text(),code.text() if ready and which.currentIndex() else None)
            self.overview()
        submit=self.button('登录' if ready else '创建教师账号并登录',login,True)
        for field in (user,code,pwd,again):
            field.returnPressed.connect(submit.click)
        panel.addWidget(submit)
        code.hide()
        if ready:
            again.hide()
            def toggle(i):
                code.setVisible(bool(i))
                again.setVisible(bool(i))
                submit.setText('设置新密码并登录' if i else '登录')
                pwd.clear()
                again.clear()
                code.clear()
            which.currentIndexChanged.connect(toggle)
        panel.addWidget(label('本机工作库　'+str(self.lab.root),'sub'))
        v.addWidget(box,alignment=C.Qt.AlignHCenter)
        v.addStretch()

    def heading(self,v,title):
        s=self.session
        role='教师' if s.role=='teacher' else '学生'
        bar(v,label('AGRO  /  MEDCHEM      '+role+'   ·   '+s.login,'brand'),None,
            self.button('修改密码',self.change),self.button('退出账号',self.logout))
        v.addWidget(label(title,'h1'))

    def change(self):
        d=W.QDialog(self)
        d.setWindowTitle('修改密码')
        v=stack(d)
        old,new,confirm=edit('当前密码',True),edit('新密码，至少 12 个字符',True),edit('确认新密码',True)
        for w in (old,new,confirm):
            v.addWidget(w)
        def apply():
            check(new.text()==confirm.text(),'两次密码不一致')
            self.session.change(old.text(),new.text())
            d.accept()
            self.logout()
        v.addWidget(self.button('保存并重新登录',apply,True))
        d.setMinimumWidth(375)
        d.exec_()

    def overview(self,accounts=False):
        self.flush_sheets()
        session=self.session
        session.active=None
        self.project=None
        teacher=session.role=='teacher'
        projects=session.projects()
        v=self.reset_view()
        self.heading(v,'学生进展' if teacher else '我的课题')
        tabs=W.QTabWidget()
        v.addWidget(tabs,1)
        board=W.QWidget()
        tabs.addTab(board,'课题总览  ·  '+str(len(projects)))
        l=stack(board)
        info='教师可逐个查看学生实验记录和结果，不能修改。' if teacher else '每个课题独立保存资料、讨论和进度。双击打开，切换后不会沿用上一课题的内容。'
        l.addWidget(label(info,'sub'))
        grid=table(['学生','课题','当前阶段','进度','最近更新'],
                   [(r['login'],r['title'],r['stage'],str(r['progress'])+'%',when(r['updated'])) for r in projects],stretch=1)
        l.addWidget(grid,1)
        def open_project():
            check(grid.currentRow()>=0,'请先选择一个课题')
            self.project=session.select(projects[grid.currentRow()]['id'])
            self.room()
        grid.cellDoubleClicked.connect(lambda *_:self.invoke(open_project))
        def create():
            name,ok=W.QInputDialog.getText(self,'新建课题','课题名称')
            if ok:
                self.project=session.select(session.create(name))
                self.room()
        buttons=[self.button('刷新',self.overview),None]
        if not teacher:
            buttons.append(self.button('新建课题',create))
        bar(l,*buttons,self.button('查看课题' if teacher else '进入课题',open_project,True))
        if teacher:
            admin=W.QWidget()
            tabs.addTab(admin,'账号管理')
            self.accounts(stack(admin))
            if accounts:
                tabs.setCurrentWidget(admin)
        v.addWidget(label('账号闲置 15 分钟后自动退出。库外的原文件、已导出材料及对话请另行妥善保管。','sub'))

    def accounts(self,v):
        rows=self.session.accounts()
        v.addWidget(label('请分发独立的一次性码。邀请码有效 24 小时，学生重置码有效 15 分钟。建议至少设置两名教师。','sub'))
        def status(r):
            if r['active']:
                return '正常'
            if r['expires']<=time.time():
                return '码已过期'
            return ('待注册' if r['kind']=='invite' else '待重置')+' · '+when(r['expires'])+' 前有效'
        grid=table(['账号','角色','状态'],[(r['login'],'教师' if r['role']=='teacher' else '学生',status(r)) for r in rows],stretch=2)
        v.addWidget(grid,1)
        def issue(reset):
            if reset:
                check(grid.currentRow()>=0 and rows[grid.currentRow()]['role']=='student','请选中一名学生')
            d=W.QDialog(self)
            d.setMinimumWidth(450)
            d.setWindowTitle('找回学生账号' if reset else '签发邀请码')
            l=stack(d)
            name=edit('为新用户指定登录账号')
            role=combo(['学生','教师'])
            if reset:
                name.setText(rows[grid.currentRow()]['login'])
                name.setReadOnly(True)
                role.setEnabled(False)
            l.addWidget(label('重置后，旧密码、会话和原有重置码立即失效。请先当面确认学生身份。' if reset else
                              '重发尚未使用的邀请码时，请输入相同账号并选择原角色。教师可查看所有学生课题。','sub'))
            pwd=edit('输入当前教师的密码确认',True)
            for w in (name,role,pwd):
                l.addWidget(w)
            def create():
                code=self.session.issue(name.text(),('student','teacher')[role.currentIndex()],pwd.text(),reset)
                d.accept()
                self.overview(True)
                pop=W.QDialog(self)
                pop.setWindowTitle('请私下交给本人')
                panel=stack(pop)
                panel.addWidget(label(name.text()+'　·　'+('重置码，有效 15 分钟' if reset else '邀请码，有效 24 小时'),'h2'))
                field=edit()
                field.setText(code)
                field.setReadOnly(True)
                field.setMinimumWidth(650)
                panel.addWidget(field)
                panel.addWidget(label('本人在登录页选择“首次注册或重置密码”，填写账号、一次性码及自选密码。关闭后不再显示此码。','sub'))
                panel.addWidget(self.button('完成',pop.accept,True))
                pop.exec_()
                field.clear()
            l.addWidget(self.button('生成重置码' if reset else '生成邀请码',create,True))
            d.exec_()
        bar(v,self.button('刷新',lambda:self.overview(True)),None,
            self.button('重置学生密码',lambda:issue(True)),self.button('邀请学生或教师',lambda:issue(False),True))

    def room(self,tab=None):
        import compound_ui,labelbook
        from compounds import asset_version
        p=self.project
        teacher=self.session.role=='teacher'
        events=p.events()
        files=p.assets()
        v=self.reset_view()
        self.heading(v,p.profile['title'])
        bar(v,self.button('‹  课题总览',self.overview),label('学生  '+p.login+'    /    '+p.profile['stage']+
            '    /    '+str(p.profile['progress'])+'%    ·    '+p.id[:10]+('    ·    只读' if teacher else ''),'brand'),None,
            *([] if teacher else [self.button('名称管理',lambda:labelbook.manage(self,p))]),
            self.button('化合物',lambda:compound_ui.manage(self,p)),
            self.button('刷新',lambda:self.room(tabs.currentIndex())))
        tabs=W.QTabWidget()
        v.addWidget(tabs,1)
        log,library=W.QWidget(),W.QWidget()
        tabs.addTab(log,'实验与讨论  ·  '+str(len(events)))
        tabs.addTab(library,'资料与结果  ·  '+str(len(files)))
        journal=stack(log)
        if not teacher:
            stage=edit('课题阶段')
            stage.setText(p.profile['stage'])
            progress=W.QSpinBox()
            progress.setRange(0,100)
            progress.setValue(p.profile['progress'])
            progress.setSuffix(' %')
            def change_status():
                p.progress(stage.text(),progress.value())
                self.room(0)
            bar(journal,'当前阶段',stage,'进度',progress,self.button('更新进展',change_status),None)
        view=W.QPlainTextEdit()
        view.setReadOnly(True)
        view.setPlainText('\n\n'.join(when(e['ts'])+'    '+e['kind']+'\n'+e['text'] for e in events)
                          or '暂无记录。学生可在下方写实验情况，或切换到资料与结果页开始。')
        def event_version(cursor):
            line=cursor.blockNumber()
            for e in events:
                line-=3+e['text'].count('\n')
                if line<0:
                    return e.get('card_version',0)
            return 0
        compound_ui.bind(view,p,event_version)
        journal.addWidget(view,1)
        if not teacher:
            note=W.QPlainTextEdit()
            note.setMaximumHeight(104)
            note.setPlaceholderText('记录本课题的实验结果、讨论结论或下一步计划…')
            compound_ui.bind(note,p)
            journal.addWidget(note)
            kind=combo(['实验记录','讨论','计算','绘图','计划'])
            def write():
                p.record(kind.currentText(),note.toPlainText())
                self.room(0)
            bar(journal,kind,None,self.button('保存记录',write,True))
        lib=stack(library)
        grid=table(['文件名','归档批次 / 子目录','大小','入库时间'],
            [(f['name'],f['group'] or f['kind'],'%.1f KB'%(f['size']/1024),when(f['ts'])) for f in files],True)
        lib.addWidget(grid,1)
        def selected():
            return [files[x.row()]['id'] for x in grid.selectionModel().selectedRows()]
        def update_files():
            latest=p.assets()
            if len(latest)==len(files):
                return
            kept=set(selected())
            files[:]=latest
            grid.setRowCount(len(files))
            grid.clearSelection()
            for i,f in enumerate(files):
                for j,txt in enumerate([f['name'],f['group'] or f['kind'],'%.1f KB'%(f['size']/1024),when(f['ts'])]):
                    item=W.QTableWidgetItem(txt)
                    item.setToolTip(G.QTextDocumentFragment.fromPlainText(txt).toHtml())
                    grid.setItem(i,j,item)
                    if f['id'] in kept:
                        item.setSelected(True)
            tabs.setTabText(1,'资料与结果  ·  '+str(len(files)))
        def import_files():
            raw,_=W.QFileDialog.getOpenFileNames(self,'仅选择本课题的原始文件')
            if raw:
                p.ingest(raw)
                self.room(1)
        def folder(title):
            return W.QFileDialog.getExistingDirectory(self,title)
        def export():
            ids=selected()
            check(len(ids)==1,'请选择一份文件。整批导出请选择该批中的任一项。')
            d=folder('导出为明文文件，请选择本人专用目录')
            if d:
                self.notice('已导出至 '+str(p.export(ids[0],d)))
        def batch():
            ids=selected()
            check(len(ids)==1,'请选中结果批次中的一个文件')
            d=folder('将整批明文导出到新的独立子目录')
            if d:
                self.notice('已导出至 '+str(p.export_group(ids[0],d)))
        def preview():
            ids=selected()
            check(len(ids)==1,'请选择一个 Excel、文本或 PNG 文件')
            if next(f['name'] for f in files if f['id']==ids[0]).lower().endswith('.xlsx'):
                from workbook_view import open_book
                return open_book(self,p,ids[0])
            typ,payload=p.preview(ids[0])
            dialog=W.QDialog(self)
            dialog.setWindowTitle('仅预览当前课题的材料')
            dialog.resize(910,620)
            l=stack(dialog)
            if typ=='image':
                pix=G.QPixmap()
                check(pix.loadFromData(payload,'PNG'),'PNG 读取失败')
                canvas=label('')
                canvas.setPixmap(pix.scaled(850,530,C.Qt.KeepAspectRatio,C.Qt.SmoothTransformation))
                canvas.setAlignment(C.Qt.AlignCenter)
                l.addWidget(canvas)
            else:
                t=W.QPlainTextEdit()
                t.setReadOnly(True)
                t.setPlainText(payload.decode('utf-8-sig','replace'))
                compound_ui.bind(t,p,asset_version(p,ids[0]))
                l.addWidget(t)
            dialog.exec_()
        grid.cellDoubleClicked.connect(lambda *_:self.invoke(preview))
        def blank():
            from vault import external
            name,ok=W.QInputDialog.getItem(self,'获取空表','选择要填写的模板',['EC50 · 直径录入','抑制率','EC50 · 已有抑制率'],0,False)
            if not ok:
                return
            if name=='EC50 · 直径录入':
                from ec50panel import export_template
                return export_template(self,p)
            source=SCRIPTS.parent/'assets'/'assays'/('ec50.xlsx' if name.startswith('EC50') else 'antifungal.xlsx')
            path,_=W.QFileDialog.getSaveFileName(self,'将空白表格另存，填好后再导入',name+'-'+p.id[:10]+'.xlsx','Excel (*.xlsx)')
            if path:
                with p.access(True):
                    with external(self.lab.root,path).open('xb') as stream:
                        stream.write(source.read_bytes())
        actions=[self.button('获取空表',blank),self.button('导入原件',import_files,True)] if not teacher else []
        bar(lib,*actions,self.button('预览表格或图片',preview),
            None,self.button('导出所选',export),self.button('整批导出',batch))
        if not teacher:
            task=combo(TASKS)
            def run():
                ids=selected()
                check(ids,'请先选择输入文件')
                from runqueue import IDS
                self.panel.submit(IDS[task.currentIndex()],ids)
            def use_diameter():
                keys=selected()
                check(len(keys)==1 and next(f['name'] for f in files if f['id']==keys[0]).lower().endswith('.xlsx'),'请只选一份 Excel 直径表')
                page=self.panel.ec
                check(not page.pending,'请先等待本次直径分析结束')
                tabs.setCurrentIndex(page.index)
                page.refresh_files(keys[0])
                page.reset()
            def use_editor():
                keys=selected()
                check(len(keys)==1,'请选一份原始工作簿')
                self.panel.sheets.import_asset(keys[0])
            bar(lib,'本地任务',task,self.button('运行并归档',run,True),None,self.button('在实验数据中编辑',use_editor),self.button('在 EC50 分析中打开',use_diameter))
            lib.addWidget(label('抑制率和 EC50 请选择一份 Excel。结构分析可多选结构 CSV 和活性表。新结果均另存为独立批次。','sub'))
            def checkout():
                d=folder('选择明文工作副本的父目录，勿使用共享下载目录')
                if d:
                    dest=p.checkout(selected(),d)
                    self.notice('请在新对话中仅打开这个目录\n'+str(dest)+'\n输入及记录请勿修改，输出放在 results。完成后回收并妥善处理明文副本。')
                    self.room(1)
            def collect():
                d=folder('选择本课题此前创建的 Agro- 开头交接目录')
                if d:
                    ids=p.collect(d)
                    self.room(1)
                    self.notice('已核对交接并归档 %d 个文件。请自行保管或移除明文工作副本。'%len(ids))
            legacy=W.QWidget()
            extras=stack(legacy,0)
            bar(extras,self.button('创建独立交接目录',checkout),self.button('回收课题结果',collect),None)
            legacy.hide()
            bar(lib,self.button('兼容旧交接…',lambda:legacy.setVisible(legacy.isHidden())),
                label('日常工作请用课题助手，计算结果会自动归档。','sub'),None)
            lib.addWidget(legacy)
            from panel import Panel
            self.panel=Panel(self,tabs)
            from ec50panel import Analysis
            self.panel.ec=Analysis(self.panel)
            from sheets import Editor
            self.panel.sheets=Editor(self.panel)
            def refetch(index):
                if self.project is not p:
                    return
                if index==1:
                    update_files()
                if index==0:
                    new=p.events()
                    if len(new)!=len(events):
                        events[:]=new
                        view.setPlainText('\n\n'.join(when(e['ts'])+'    '+e['kind']+'\n'+e['text'] for e in events))
                        tabs.setTabText(0,'实验与讨论  ·  '+str(len(events)))
            tabs.currentChanged.connect(lambda i:self.invoke(lambda:refetch(i)))
        tabs.setCurrentIndex((0 if teacher else 2) if tab is None else tab)

    def launch(self,fn):
        check(not self.running,'已有任务在运行')
        previous=self.session
        self.statusBar().showMessage('正在本机处理，请等待归档完成…')
        self.centralWidget().setEnabled(False)
        worker=Task(fn,self)
        self.running=worker
        def complete(message):
            self.statusBar().clearMessage()
            self.centralWidget().setEnabled(True)
            if self.session is previous:
                self.invoke(lambda:self.room(1))
                if self.session is previous:
                    self.notice(message)
        worker.completed.connect(complete)
        worker.finished.connect(lambda:setattr(self,'running',None))
        worker.finished.connect(worker.deleteLater)
        worker.start()

    def closeEvent(self,event):
        if self.running:
            self.notice('请等待任务结束后再关闭。')
            event.ignore()
            return
        if getattr(self,"panel",None):
            self.panel.dispose()
        if self.session:
            self.session.logout()
        event.accept()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--home',type=Path,default=Path.home()/'AgroMedChem-Lab',help='Dedicated lab directory')
    opts=parser.parse_args()
    W.QApplication.setAttribute(C.Qt.AA_EnableHighDpiScaling,True)
    app=W.QApplication([])
    app.setStyle('Fusion')
    app.setStyleSheet(STYLE)
    try:
        db=Lab(opts.home)
        lock=C.QLockFile(str(db.root/'desktop.lock'))
        lock.setStaleLockTime(0)
        check(lock.tryLock(50),'该实验室工作台已启动，请回到原窗口或先退出原账号。')
        window=Window(db)
    except Exception as e:
        W.QMessageBox.warning(None,'无法打开工作库',str(e))
        return 1
    window.show()
    return app.exec_()


if __name__=='__main__':
    sys.exit(main())
