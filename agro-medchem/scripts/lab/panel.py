"""Student-only tabs. No model picker, provider settings or credential fields."""
from html import escape
import json
import queue
import threading
import time
from PyQt5 import QtCore as C, QtWidgets as W, QtGui as G
from desktop import label,stack,bar,combo,when,table,edit
from vault import check
import conversations as chat
import assistant
import compound_ui
import compounds
import runqueue as q


class Panel:
    def __init__(self,w,tabs):
        import host_agent
        self.w,self.p,self.tabs=w,w.project,tabs
        self.button=w.button
        self.tools=q.catalog()
        self.bus=queue.Queue()
        self.stop=threading.Event()
        self.stream=''
        self.grant=None
        self.active=False
        self.ids=[]
        self.revision=None
        self.count=200
        self.last=0
        pages=[W.QWidget() for _ in range(3)]
        for page,title in zip(pages,['课题助手','任务队列','课题记忆']):
            tabs.addTab(page,title)
        v=stack(pages[0],13)
        self.history=combo([])
        self.history.setMinimumWidth(275)
        self.history.setMaximumWidth(300)
        self.history.setSizeAdjustPolicy(W.QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.history.currentIndexChanged.connect(lambda _:w.invoke(self.switch))
        try:
            agent_name=host_agent.name()
        except host_agent.HostError:
            agent_name='Agent'
        self.agent=self.button(agent_name+'  ·  检测',self.probe)
        bar(v,label('当前对话','brand'),self.history,self.button('新建',self.new),
            self.button('搜索',self.find),None,self.agent,self.button('外部连接',self.pair))
        self.view=W.QTextBrowser()
        self.view.setOpenLinks(False)
        compound_ui.bind(self.view,self.p,lambda cursor:self.message_version(cursor))
        self.view.setStyleSheet('QTextBrowser{background:#f5f9f8;border:1px solid #dee9e7;border-radius:7px;padding:12px;font-size:15px}')
        v.addWidget(self.view,1)
        self.files=label('未附加资料','sub')
        self.share=W.QCheckBox('允许文本摘录')
        self.share.setToolTip('最多发送前 3 份所选文本，各约 4500 字。二进制工作簿由本地工具处理。')
        self.whole=W.QCheckBox('整批目录')
        self.whole.setToolTip('一并使用所选结果同批次的所有文件，保留相对路径。')
        bar(v,self.button('附加资料',self.attach),self.button('导入新文件',self.add),self.files,None,
            self.whole,self.share,self.button('选存对话',self.save))
        self.input=W.QPlainTextEdit()
        self.input.setFixedHeight(78)
        compound_ui.bind(self.input,self.p)
        self.input.setPlaceholderText('例如，选择一份 Excel 后输入“用 S 型曲线拟合 EC50，生成图表并标出需要复核的组”。Ctrl + Enter 发送')
        v.addWidget(self.input)
        self.status=label('对话、课题记忆及所选文件名会发往当前 Agent。请勿输入密码。','sub')
        self.send=self.button('发送',self.ask,True)
        self.cancel=self.button('停止',self.halt)
        self.cancel.hide()
        self.library=self.button('工具目录',self.choose)
        bar(v,self.library,self.button('最近结果',self.results),self.button('解读结果',self.interpret),self.status,None,self.cancel,self.send)
        self.key=W.QShortcut(G.QKeySequence('Ctrl+Return'),self.input)
        self.key.activated.connect(self.send.click)
        self.queue=stack(pages[1],14)
        bar(self.queue,label('在本库串行执行，退出账号后已确认的任务仍可继续。','sub'),None,
            self.button('查看结果',self.results_job),self.button('恢复中断',self.recover),self.button('重试',self.retry),
            self.button('取消任务',self.cancel_job),self.button('核对并确认',self.approve,True))
        self.taskbox=W.QVBoxLayout()
        self.queue.addLayout(self.taskbox,2)
        self.detail=W.QPlainTextEdit()
        self.detail.setReadOnly(True)
        self.queue.addWidget(self.detail,1)
        self.note=stack(pages[2],15)
        self.note.addWidget(label('每条记忆仅在本课题生效，会用于后续对话。请核实来源，推测请标为待验证假设。','sub'))
        self.notebox=W.QVBoxLayout()
        self.note.addLayout(self.notebox,1)
        self.memo=W.QPlainTextEdit()
        self.memo.setMaximumHeight(85)
        self.memo.setPlaceholderText('写入简短结论、来源或分析偏好。原始数据请保存在资料库中。')
        self.note.addWidget(self.memo)
        compound_ui.bind(self.memo,self.p)
        self.kind=combo(chat.TYPES)
        bar(self.note,self.kind,None,self.button('移除所选',self.remove),self.button('保存到本课题',self.remember,True))
        self.refresh_notes()
        self.reload()
        self.timer=C.QTimer(pages[0])
        self.timer.timeout.connect(self.tick)
        self.timer.start(240)

    def dispose(self):
        if hasattr(self,'sheets'):
            self.sheets.dispose()
        self.timer.stop()
        self.stop.set()
        if self.grant:
            self.grant.close()

    def dialog(self,title,width=800,height=460):
        d=W.QDialog(self.w)
        d.setWindowTitle(title)
        d.resize(width,height)
        return d,stack(d)

    def refresh_notes(self):
        self.notes=chat.notes(self.p)
        self.memtable=self.replace(self.notebox,table(['内容','分类','来源','写入时间'],[
            (x['text'],x['kind'],x['source'][:8] or '本人',when(x['ts'])) for x in self.notes]))
        compound_ui.bind(self.memtable,self.p,lambda row,col:self.notes[row].get('card_version',0) if col==0 else 0)
        self.memtable.cellDoubleClicked.connect(lambda i,j:self.w.invoke(lambda:self.w.notice(self.notes[i]['text'],'记忆详情')))

    def remember(self):
        chat.remember(self.p,self.kind.currentText(),self.memo.toPlainText())
        self.memo.clear()
        self.refresh_notes()

    def remove(self):
        i=self.memtable.currentRow()
        check(i>=0,'请选择一条记忆')
        if W.QMessageBox.question(self.w,'移除记忆','从本课题的后续对话中移除这条记忆？')==W.QMessageBox.Yes:
            chat.forget(self.p,self.notes[i]['id'])
            self.refresh_notes()

    @staticmethod
    def replace(layout,widget):
        if layout.count():
            old=layout.takeAt(0).widget()
            old.hide()
            old.deleteLater()
        layout.addWidget(widget)
        return widget

    def reload(self,cid=''):
        ls=chat.threads(self.p)
        if not ls:
            ls=[(chat.start(self.p),'新对话')]
        self.history.blockSignals(True)
        self.history.clear()
        for k,title in ls:
            self.history.addItem(title,k)
        self.history.setCurrentIndex(max(0,self.history.findData(cid)))
        self.history.blockSignals(False)
        self.cid=self.history.currentData()
        self.refresh(True)

    def switch(self):
        check(not self.active,'请先停止上一条回复')
        self.cid=self.history.currentData()
        self.count=200
        self.select([])
        self.input.clear()
        if self.grant:
            self.grant.close()
        self.refresh(True)

    def new(self):
        check(not self.active,'请先停止上一条回复')
        self.reload(chat.start(self.p))
        self.switch()

    def find(self):
        check(not self.active,'请先停止上一条回复')
        word,ok=W.QInputDialog.getText(self.w,'搜索本课题的对话','输入关键词')
        if not ok:
            return
        ls=chat.search(self.p,word)
        check(ls,'没有匹配的消息')
        d,v=self.dialog('本课题中的搜索结果')
        t=table(['消息摘录','对话'],[(x[2],x[0][:8]) for x in ls])
        v.addWidget(t)
        bar(v,None,self.button('打开对话',d.accept,True))
        if d.exec_() and t.currentRow()>=0:
            cid,mid,_=ls[t.currentRow()]
            self.reload(cid)
            self.switch()
            self.count=-1
            self.refresh(True)
            self.view.scrollToAnchor(mid)

    def select(self,ids):
        self.ids=list(ids)
        rows=[x['name'] for x in self.p.assets() if x['id'] in ids]
        self.files.setText(('已选 %d 份 · '%len(ids)+rows[0][:18]) if rows else '未附加资料')
        self.files.setToolTip('\n'.join(rows[:50]))
        self.whole.setChecked(False)
        self.share.setChecked(False)

    def add(self):
        names,_=W.QFileDialog.getOpenFileNames(self.w,'导入并附加到当前对话')
        if names:
            self.select(self.p.ingest(names))

    def attach(self,allow=None):
        items=[v for v in self.p.assets() if allow is None or v['id'] in allow]
        check(items,'暂无文件。请先导入原件或等待任务归档完成。')
        d,v=self.dialog('选择本课题的资料 · Ctrl 或 Shift 多选',900)
        search=edit('按文件名或批次筛选')
        v.addWidget(search)
        t=table(['文件名','归档批次及目录','时间'],[(f['name'],f['group'] or f['kind'],when(f['ts'])) for f in items],True)
        def match(text):
            for i,row in enumerate(items):
                t.setRowHidden(i,text.casefold() not in (row['name']+row['group']).casefold())
        search.textChanged.connect(match)
        v.addWidget(t,1)
        def ids():
            return [items[x.row()]['id'] for x in sorted(t.selectionModel().selectedRows(),key=lambda x:x.row())
                    if not t.isRowHidden(x.row())]
        def preview():
            check(len(ids())==1,'请选择一个 Excel、文本或 PNG 文件')
            aid=ids()[0]
            if next(f['name'] for f in items if f['id']==aid).lower().endswith('.xlsx'):
                from workbook_view import open_book
                return open_book(d,self.p,aid)
            typ,data=self.p.preview(aid)
            box,lay=self.dialog('结果预览',880,570)
            if typ=='image':
                img=G.QPixmap()
                check(img.loadFromData(data,'PNG'))
                out=label('')
                out.setPixmap(img.scaled(835,520,C.Qt.KeepAspectRatio,C.Qt.SmoothTransformation))
                out.setAlignment(C.Qt.AlignCenter)
            else:
                out=W.QPlainTextEdit()
                out.setReadOnly(True)
                out.setPlainText(data.decode('utf-8-sig','replace'))
                compound_ui.bind(out,self.p,compounds.asset_version(self.p,ids()[0]))
            lay.addWidget(out)
            box.exec_()
        t.cellDoubleClicked.connect(lambda *_:self.w.invoke(preview))
        bar(v,self.button('预览',preview),self.button('清空附件',lambda:(self.select([]),d.reject())),None,
            self.button('附加到对话',d.accept,True))
        if d.exec_():
            self.select(ids())
            self.tabs.setCurrentIndex(2)

    def save(self):
        rows=chat.turns(self.p,self.cid,-1)[::-1]
        check(rows,'暂无消息')
        d,v=self.dialog('仅选存一条消息')
        t=table(['消息','作者','时间'],[(m['text'],m['role'],when(m['ts'])) for m in rows])
        v.addWidget(t)
        kind=combo(chat.TYPES)
        kind.setCurrentIndex(2)
        def store(publish):
            i=t.currentRow()
            check(i>=0,'请选择一条消息')
            if publish:
                chat.publish(self.p,self.cid,rows[i]['id'])
            else:
                chat.remember(self.p,kind.currentText(),rows[i]['text'],rows[i]['id'])
                self.refresh_notes()
            d.accept()
        bar(v,kind,self.button('记入课题记忆',lambda:store(False)),None,self.button('存为教师可见讨论',lambda:store(True)))
        d.exec_()

    def message_version(self,cursor):
        # Each complete message uses two HTML paragraphs. Embedded newlines are <br>.
        index=cursor.blockNumber()//2
        if 0<=index<len(self.messages):
            return self.messages[index].get('card_version',0)
        return None

    def render(self):
        html=[]
        def line(role,ts,txt):
            color={'我':'#155d92','助手':'#057267','工作台':'#986324'}.get(role,'#425d69')
            return ('<p style="margin-top:5px;margin-bottom:4px;color:'+color+'"><b>'+escape(role)+'</b>'
                    ' &nbsp; <span style="font-size:12px;color:#678087">'+ts+'</span></p>'
                    '<p style="margin-top:0px;margin-bottom:14px;color:#183d49">'+escape(txt).replace('\n','<br>')+'</p>')
        for row in self.messages:
            names='、'.join(self.names.get(a,'') for a in row['files'][:3]) if row['role']=='我' else ''
            html.append('<a name="'+row['id']+'"></a>'+line(row['role'],when(row['ts']),
                 row['text']+('\n附件 · '+names if names else '')))
        if self.stream:
            html.append(line('助手','正在回复',self.stream))
        if not html:
            html=[line('从本课题开始','','先附加资料，再描述想得到的结果。也可以点击「工具目录」直接运行本地工具。'),
                  line('试一试','','• 生成一份空白 EC50 模板。\n• 用直线法拟合所选工作簿，导出曲线与结果表。\n• 检查选中的分子文件，先告诉我还缺哪些输入。')]
        self.view.setHtml(''.join(html))
        self.view.moveCursor(G.QTextCursor.End)

    def refresh(self,force=False):
        with self.p.access(True) as db:
            rev=tuple(db.execute('select count(*),max(rowid) from turns where pid=?',(self.p.id,)).fetchone())+tuple(
                db.execute('select count(*),max(beat),group_concat(state) from tasks where pid=?',(self.p.id,)).fetchone())
        if not force and rev==self.revision:
            return
        self.revision=rev
        self.messages=chat.turns(self.p,self.cid,self.count)
        self.names={a['id']:a['name'] for a in self.p.assets()}
        self.tabs.setTabText(1,'资料与结果  ·  '+str(len(self.names)))
        current=self.grid.currentRow() if hasattr(self,'grid') else -1
        old=self.rows[current]['id'] if current>=0 else None
        self.rows=q.listing(self.p)
        if hasattr(self,'ec'):
            self.ec.sync(self.rows)
        if hasattr(self,'sheets'):
            self.sheets.sync(self.rows)
        self.grid=self.replace(self.taskbox,table(['任务','编号','状态','授权','提交时间'],[
            (x['title'],x['id'][:8],q.LABELS[x['state']],'需确认' if x['state']=='pending' else '已处理',when(x['ts'])) for x in self.rows]))
        self.grid.itemSelectionChanged.connect(self.details)
        if self.rows:
            self.grid.selectRow(next((i for i,row in enumerate(self.rows) if row['id']==old),0))
        else:
            self.detail.setPlainText('暂无任务。可从「课题助手」或「资料与结果」发起。')
        self.render()
        n=sum(x['state']=='pending' for x in self.rows)
        self.tabs.setTabText(3,'任务队列'+('  ·  %s 待确认'%n if n else ''))

    def details(self):
        if self.grid.currentRow()>=0:
            self.detail.setPlainText(self.summary(self.current()))

    def summary(self,row):
        from labdata import describe
        extra=describe(row)
        return ((extra+'\n' if extra else '')+row['title']+'  /  '+row['tool']+'  ·  '+q.LABELS[row['state']]+'\n输入  '+
            ('、'.join(row['paths'].values()) or '无需附件')+'\n参数  '+json.dumps(row['params'],ensure_ascii=False)+
            '\n'+row['report'].get('message',''))

    def current(self):
        i=self.grid.currentRow()
        check(i>=0,'请先选择任务')
        return self.rows[i]

    def approve(self):
        row=self.current()
        check(row['state']=='pending','所选任务无需确认')
        d,v=self.dialog('批准本次执行 · '+self.p.profile['title'],740,390)
        v.addWidget(label('仅确认此处列出的输入、工具与参数。正式任务可能长时间占用 CPU、GPU 或商业软件许可。','alert'))
        txt=W.QPlainTextEdit()
        txt.setReadOnly(True)
        txt.setPlainText(self.summary(row))
        v.addWidget(txt)
        bar(v,None,self.button('返回',d.reject),self.button('确认执行一次',d.accept,True))
        if d.exec_():
            q.approve(self.p,row['id'])
            self.refresh(True)

    def recover(self):
        row=self.current()
        check(row['state']=='lost','仅意外中断且进程已停止的任务需要恢复。主动取消的任务会自动归档已有输出。')
        self.w.notice(q.recover(self.p,row['id']))
        self.refresh(True)

    def retry(self):
        q.retry(self.p,self.current()['id'])
        self.refresh(True)
        self.grid.selectRow(0)

    def cancel_job(self):
        row=self.current()
        if W.QMessageBox.question(self.w,'取消任务','停止所选任务？运行中的外部程序会被终止。')==W.QMessageBox.Yes:
            q.cancel(self.p,row['id'])
            self.refresh(True)

    def results_job(self):
        self.attach(set(self.current()['report'].get('outputs',[])))

    def interpret(self):
        check(not self.active,'请先等待回复')
        done=next((x for x in self.rows if x['cid']==self.cid and x['state']=='done'),None)
        check(done,'本对话还没有完成的结果。')
        items=[x for x in self.p.assets() if x['id'] in done['report']['outputs']
               and x['name'].lower().endswith(('.tsv','.csv','.txt','.md','.json','.log'))
               and x['size']<=16*1024*1024 and not x['name'].startswith('工作台日志-')]
        check(items,'没有可用的文本摘要。请用「最近结果」查看文件。')
        items.sort(key=lambda x:(not x['name'].endswith('.tsv'),x['name']))
        d,v=self.dialog('只发送当前结果的文本摘录',820,510)
        v.addWidget(label('请选择要提供给当前 Agent 的摘录。点击发送即授权本轮使用下面的文字。','alert'))
        choices=combo([f['name']+' · '+f['group'] for f in items])
        v.addWidget(choices)
        sample=W.QPlainTextEdit()
        sample.setReadOnly(True)
        compound_ui.bind(sample,self.p,done.get('card_version',0))
        v.addWidget(sample,1)
        def change():
            sample.setPlainText(assistant.excerpt(self.p,items[choices.currentIndex()]['id']))
        change()
        choices.currentIndexChanged.connect(lambda _:self.w.invoke(change))
        question=edit('可选，输入想核实的问题')
        v.addWidget(question)
        bar(v,None,self.button('取消',d.reject),self.button('发送并解读',d.accept,True))
        if d.exec_():
            self.select([items[choices.currentIndex()]['id']])
            self.share.setChecked(True)
            self.input.setPlainText('只解释此结果，标明文件、单位、结论和局限，不运行其他任务。'+question.text())
            self.ask(explain_only=True)

    def results(self):
        done=next((x for x in self.rows if x['cid']==self.cid and x['state']=='done'),None)
        check(done,'当前对话暂无完成任务。其他批次请从「附加资料」选择。')
        self.attach(set(done['report']['outputs']))


    def pair(self):
        from connector import Grant
        if self.grant and self.grant.alive():
            if W.QMessageBox.question(self.w,'外部连接','已授权一个外部会话。现在断开？')==W.QMessageBox.Yes:
                self.grant.close()
            return
        d,v=self.dialog('外部 Agent · 本课题一次性授权',690,335)
        v.addWidget(label('仅在移植或外部 Agent 调用时使用。工作台内对话无需配对。','brand'))
        v.addWidget(label('请先在独立的新会话请求 agro_connect，仅粘贴自己看到的配对码。授权最长 15 分钟，切换课题或退出即失效。外部会话的历史由对应 Agent 管理。','sub'))
        ids=assistant.scope(self.p,self.ids,self.whole.isChecked())
        v.addWidget(label('允许查看 %d 个文件名%s，及本连接任务产生的结果。全部任务须本机确认。'%(
            len(ids),'及文本摘录' if self.share.isChecked() else ''),'alert'))
        code=edit('在此粘贴临时配对码')
        v.addWidget(code)
        bar(v,None,self.button('取消',d.reject),self.button('授权此会话',d.accept,True))
        if d.exec_():
            grant=Grant(self.p,self.cid,self.ids,self.whole.isChecked(),self.share.isChecked())
            try:
                grant.pair(code.text())
            except Exception:
                grant.close()
                raise
            self.grant=grant
            self.status.setText('外部会话已授权，点击「外部连接」可立即断开。')

    def probe(self):
        import host_agent
        self.status.setText('正在检测当前 Agent…')
        def test():
            try:
                data=host_agent.probe()
                self.bus.put(('probe',str(data.get('version',''))+'  '+str(data['message'])))
            except Exception as e:
                self.bus.put(('probe',str(e)))
        threading.Thread(target=test,daemon=True).start()

    def choose(self):
        d,v=self.dialog('工具目录 · '+str(len(self.tools))+' 个入口',940,565)
        keyword=edit('搜索任务名、编号或关键字，例如 EC50、p13、RMSD、ESP')
        v.addWidget(keyword)
        box=W.QHBoxLayout()
        v.addLayout(box,1)
        names=W.QListWidget()
        names.setMinimumWidth(305)
        box.addWidget(names,3)
        right=W.QVBoxLayout()
        box.addLayout(right,4)
        helpbox=W.QPlainTextEdit()
        helpbox.setReadOnly(True)
        right.addWidget(helpbox,3)
        params=W.QPlainTextEdit()
        params.setPlainText('{}')
        from options_ui import SUPPORTED,ToolOptions
        def options():
            key=names.currentItem().data(C.Qt.UserRole)
            data=json.loads(params.toPlainText() or '{}')
            check(type(data)==dict,'请先核对参数框中的 JSON 对象')
            dialog=ToolOptions(self.w,key,data)
            if dialog.exec_():
                params.setPlainText(json.dumps(dialog.result_params,ensure_ascii=False,indent=2))
        from labdata import stage
        from labelbook import manage
        name_btn=self.button('计算名称…',lambda:manage(self.w,self.p,stage=stage(names.currentItem().data(C.Qt.UserRole))))
        name_btn.hide()
        opt=self.button('设置',options)
        opt.hide()
        bar(right,label('高级参数  ·  JSON 对象，快捷任务保留 {}','sub'),None,name_btn,opt)
        right.addWidget(params,1)
        selected=assistant.scope(self.p,self.ids,self.whole.isChecked())
        def changed():
            name_btn.hide()
            opt.hide()
            if not names.currentItem():
                helpbox.clear()
                return
            key=names.currentItem().data(C.Qt.UserRole)
            name_btn.setVisible(bool(stage(key)))
            if key in SUPPORTED:
                opt.setText(SUPPORTED[key]+'…')
                opt.show()
            helpbox.setPlainText(q.describe(key)+'\n\n本次材料\n'+('\n'.join(z['path'] for z in selected.values()) or '未附加材料'))
            params.setPlainText('{}')
        def fill(text):
            names.clear()
            for key in list(q.IDS)+[k for k in self.tools if k not in q.IDS]:
                data=self.tools[key]
                if text.casefold() not in (key+data['title']+data['description']).casefold():
                    continue
                item=W.QListWidgetItem(data['title']+'\n'+key+('  ·  须确认' if data['risk']=='compute' else ''))
                item.setData(C.Qt.UserRole,key)
                names.addItem(item)
            names.setCurrentRow(0)
        names.currentItemChanged.connect(lambda *_:self.w.invoke(changed))
        keyword.textChanged.connect(fill)
        fill('')
        def use(agent):
            check(names.currentItem(),'请选择工具')
            key=names.currentItem().data(C.Qt.UserRole)
            if agent:
                options=json.loads(params.toPlainText() or '{}')
                extra=('已指定参数 '+json.dumps(options,ensure_ascii=False)+'。') if options else ''
                self.input.setPlainText('使用 '+key+'（'+self.tools[key]['title']+'）。'+extra+self.input.toPlainText())
            else:
                self.submit(key,self.ids,json.loads(params.toPlainText()),self.whole.isChecked())
            d.accept()
        bar(v,label('先附加资料，再查右侧路径。可直接提交，也可继续在对话里描述要求。','sub'),None,
              self.button('填入对话',lambda:use(True)),self.button('提交本地任务',lambda:use(False),True))
        d.exec_()

    def submit(self,tool,ids,params=None,whole=False):
        check(not self.active,'请等待本轮对话结束')
        jid=q.submit(self.p,self.cid,tool,ids,params,whole)
        self.refresh(True)
        self.grid.selectRow(0)
        self.tabs.setCurrentIndex(3)
        return jid

    def halt(self):
        self.stop.set()
        self.status.setText('正在停止本次回复…')

    def ask(self,explain_only=False):
        check(not self.active,'请等待本轮回复')
        text=self.input.toPlainText().strip()
        check(text,'请输入本次要求')
        self.stream=''
        self.active=True
        self.stop.clear()
        self.send.setEnabled(False)
        self.history.setEnabled(False)
        self.cancel.show()
        self.input.clear()
        self.status.setText('当前 Agent 正在处理…')
        ids,whole,share=list(self.ids),self.whole.isChecked(),self.share.isChecked()
        self.share.setChecked(False)
        preferred=next((name for name in self.tools if text.startswith('使用 '+name+'（')),'')
        cid=self.cid
        def do():
            try:
                result=assistant.respond(self.p,cid,text,ids,whole,share,lambda s:self.bus.put(('token',s)),
                                         self.stop.is_set,preferred=preferred,explain_only=explain_only)
                self.bus.put(('end',result))
            except Exception as e:
                self.bus.put(('error',str(e)[:1100]))
        threading.Thread(target=do,daemon=True).start()

    def tick(self):
        if self.w.project is not self.p or self.p.session.active!=self.p.guard:
            self.dispose()
            return
        try:
            with chat.passive(self.p):
                self.pump()
        except Exception as e:
            self.dispose()
            if not self.p.session.key:
                self.w.logout()
            else:
                self.status.setText('刷新失败，请重新进入课题。'+str(e)[:100])

    def pump(self):
        painted=False
        while not self.bus.empty():
            kind,data=self.bus.get_nowait()
            if kind=='probe':
                self.status.setText(data[:110])
                continue
            if kind=='token':
                self.stream+=data
                painted=True
                continue
            self.stream=''
            self.active=False
            self.send.setEnabled(True)
            self.history.setEnabled(True)
            self.cancel.hide()
            self.reload(self.cid)
            if kind=='error':
                self.status.setText('已停止' if self.stop.is_set() else '请求未完成。可检查 Agent 或直接使用工具目录。')
                if not self.stop.is_set():
                    self.w.notice(data,'Agent 或工具未能完成请求')
            elif 'job' in data:
                self.status.setText('任务已提交。可在「任务队列」查看状态和确认请求。')
                if q.listing(self.p,data['job'])['state']=='pending':
                    self.grid.selectRow(0)
                    self.tabs.setCurrentIndex(3)
            else:
                self.status.setText('回复已保存到本课题。')
        if painted:
            self.render()
        if time.monotonic()-self.last>1.8:
            self.last=time.monotonic()
            self.refresh()
