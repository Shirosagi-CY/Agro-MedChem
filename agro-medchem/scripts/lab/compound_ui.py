"""Qt5 compound cards. No web requests, host Agent calls or persistent image files."""
import base64
from datetime import datetime
import re
from PyQt5 import QtCore as C, QtGui as G, QtWidgets as W

import compounds as data
from conversations import passive
from vault import check


def label(s,kind=''):
    out=W.QLabel()
    out.setTextFormat(C.Qt.PlainText)
    out.setObjectName(kind)
    out.setWordWrap(True)
    out.setText(str(s))
    return out


def button(s,fn,main=False):
    b=W.QPushButton(s)
    if main:
        b.setObjectName('main')
    b.clicked.connect(lambda checked=False:fn())
    return b


def _message(parent,title,text,question=False):
    msg=W.QMessageBox(parent)
    msg.setWindowTitle(title)
    msg.setTextFormat(C.Qt.PlainText)
    msg.setText(text)
    if question:
        msg.setStandardButtons(W.QMessageBox.Yes|W.QMessageBox.No)
        msg.setDefaultButton(W.QMessageBox.No)
    return msg.exec_()==W.QMessageBox.Yes


class Card(W.QFrame):
    def __init__(self,parent=None):
        super().__init__(parent)
        self.setObjectName('card')
        v=W.QVBoxLayout(self)
        v.setContentsMargins(16,12,16,12)
        v.setSpacing(6)
        self.title=label('分子结构','h2')
        self.photo=label('输入 SMILES 后预览','sub')
        self.photo.setAlignment(C.Qt.AlignCenter)
        self.photo.setMinimumHeight(145)
        self.weight=label('平均分子量  ·  —','brand')
        self.formula=label('分子式  ·  —','sub')
        for item in (self.title,self.photo,self.weight,self.formula):
            v.addWidget(item)

    def populate(self,item):
        if not item:
            self.title.setText('分子结构')
            self.photo.setText('输入 SMILES 后预览')
            self.weight.setText('平均分子量  ·  —')
            self.formula.setText('分子式  ·  —')
            return
        raw=base64.b64decode(item['png'].split(',',1)[1],validate=True)
        pix=G.QPixmap()
        check(pix.loadFromData(raw,'PNG'),'结构图不可读')
        self.photo.setPixmap(pix.scaled(260,148,C.Qt.KeepAspectRatio,C.Qt.SmoothTransformation))
        self.title.setText(item['code'])
        self.weight.setText('平均分子量   %.3f Da'%item['mw'])
        rev='    ·    版本 %d'%item['revision'] if 'revision' in item else ''
        self.formula.setText('分子式   '+item['formula']+rev)


def _valid(p):
    with passive(p),p.access():
        return True


def show_card(parent,p,code,version=None):
    """Open a non-modal card. Explicit action, safe to call from a button."""
    item=data.snapshot(p,version).get(code)
    check(item,'此编号在指定批次未登记结构')
    d=W.QDialog(parent)
    d.setAttribute(C.Qt.WA_DeleteOnClose)
    d.setWindowTitle('结构卡')
    layout=W.QVBoxLayout(d)
    card=Card(d)
    card.populate(item)
    layout.addWidget(card)
    def verify():
        try:
            _valid(p)
        except Exception:
            d.reject()
    timer=C.QTimer(d)
    timer.timeout.connect(verify)
    timer.start(700)
    d.resize(355,307)
    d.show()
    return d


def _token(text,i,codes):
    """Longest exact hit, including punctuation in labels such as (R)-5f or A1-Me."""
    if not (0<=i<=len(text)):
        return None
    if text.strip() in codes and text.strip():
        return text.strip()
    # Pure numeric IDs make sense as full cells; avoid binding unrelated measurements.
    left=max(0,i-97)
    sample=text[left:i+98]
    for code in sorted(codes,key=len,reverse=True):
        if code.isdigit() or code not in sample:
            continue
        for match in re.finditer(r'(?<![a-zA-Z0-9_+-])'+re.escape(code)+r'(?![a-zA-Z0-9_+-])',sample):
            if match.start()<=i-left<=match.end():
                return code
    return None


class _Hover(C.QObject):
    def __init__(self,widget,p,version):
        super().__init__(widget)
        self.widget,self.p,self.version=widget,p,version
        self.target=widget.viewport() if hasattr(widget,'viewport') else widget
        self.tip=None
        self.last=None
        self.delay=C.QTimer(self)
        self.delay.setSingleShot(True)
        self.delay.timeout.connect(self.inspect)
        self.guard=C.QTimer(self)
        self.guard.timeout.connect(self.verify)
        self.target.setMouseTracking(True)
        self.target.installEventFilter(self)

    def hide(self):
        self.delay.stop()
        self.guard.stop()
        if self.tip:
            try:
                self.tip.hide()
                self.tip.deleteLater()
            except RuntimeError:
                pass
            self.tip=None
        self.last=None

    def verify(self):
        try:
            if not self.widget.isVisible():
                self.hide()
                return
            _valid(self.p)
        except Exception:
            self.hide()

    def locate(self,point):
        widget=self.widget
        if isinstance(widget,W.QTableView) and not isinstance(widget,W.QTableWidget):
            index=widget.indexAt(point)
            if index.isValid() and index.column()==0:
                return data.snapshot(self.p,self.version).get(str(index.data() or '').strip())
            return None
        if isinstance(widget,W.QTableWidget):
            item=widget.itemAt(point)
            if not item:
                return None
            seq=self.version(item.row(),item.column()) if callable(self.version) else self.version
            if seq==0:
                return None
            cells=data.snapshot(self.p,seq)
            text=item.text().strip()
            if text in cells:
                return cells[text]
            # A cell with a single embedded identifier is unambiguous.
            hits=[]
            for code in cells:
                if code.isdigit() or code not in text:
                    continue
                if _token(text,text.index(code),cells)==code:
                    hits.append(code)
            return cells[hits[0]] if len(hits)==1 else None
        if isinstance(widget,W.QLabel):
            seq=self.version() if callable(self.version) else self.version
            cells=data.snapshot(self.p,seq)
            text=widget.text().strip()
            return cells.get(text) or cells.get(text.split('  ·  ',1)[0].strip())
        cursor=widget.cursorForPosition(point)
        seq=self.version(cursor) if callable(self.version) else self.version
        if seq==0:
            return None
        rect=widget.cursorRect(cursor)
        if abs(rect.center().x()-point.x())>18 or abs(rect.center().y()-point.y())>rect.height():
            return None
        block=cursor.block()
        line=block.text()
        pos=len(line.encode('utf-16-le')[:2*cursor.positionInBlock()].decode('utf-16-le','ignore'))
        cells=data.snapshot(self.p,seq)
        key=_token(line,pos,cells)
        return cells.get(key)

    def inspect(self):
        try:
            if not self.target.isVisible() or not self.target.rect().contains(self.pos):
                self.hide()
                return
            with passive(self.p):
                item=self.locate(self.pos)
            if not item:
                self.hide()
                return
            if not self.tip:
                self.tip=Card(self.widget)
                self.tip.setWindowFlags(C.Qt.ToolTip|C.Qt.FramelessWindowHint)
                self.tip.setAttribute(C.Qt.WA_ShowWithoutActivating)
                self.tip.setAttribute(C.Qt.WA_TransparentForMouseEvents)
                self.tip.setFixedWidth(316)
                self.tip.setStyleSheet('QFrame#card{background:white;border:1px solid #479788;border-radius:6px}')
            self.tip.populate(item)
            self.tip.adjustSize()
            pos=self.target.mapToGlobal(self.pos)
            area=W.QApplication.desktop().availableGeometry(self.target)
            x,y=pos.x()+17,pos.y()+18
            if x+self.tip.width()>area.right():
                x=pos.x()-self.tip.width()-17
            if y+self.tip.height()>area.bottom():
                y=pos.y()-self.tip.height()-18
            self.tip.move(max(area.left(),x),max(area.top(),y))
            self.tip.show()
            self.last=item['code']
            self.guard.start(700)
        except Exception:
            self.hide()

    def eventFilter(self,obj,event):
        kind=event.type()
        if kind in (C.QEvent.Leave,C.QEvent.Hide,C.QEvent.Wheel,C.QEvent.KeyPress,
                    C.QEvent.WindowDeactivate,C.QEvent.FocusOut,C.QEvent.Close):
            self.hide()
        elif kind==C.QEvent.MouseMove:
            if event.buttons()!=C.Qt.NoButton:
                self.hide()
            else:
                self.pos=event.pos()
                self.delay.start(145)
        elif kind==C.QEvent.MouseButtonRelease and event.button()==C.Qt.LeftButton:
            self.pos=event.pos()
            self.inspect()
        elif kind==C.QEvent.ToolTip and self.tip:
            return True
        return False


def bind(widget,p,version=None):
    """Attach once. Version may be a constant or callback taking a cursor / row and column."""
    prev=getattr(widget,'_compound_card',None)
    if prev:
        prev.hide()
        prev.target.removeEventFilter(prev)
        prev.deleteLater()
    obj=_Hover(widget,p,version)
    widget._compound_card=obj
    return obj


def _table(headers):
    t=W.QTableWidget(0,len(headers))
    t.setHorizontalHeaderLabels(headers)
    t.setEditTriggers(W.QAbstractItemView.NoEditTriggers)
    t.setSelectionMode(W.QAbstractItemView.SingleSelection)
    t.setSelectionBehavior(W.QAbstractItemView.SelectRows)
    t.verticalHeader().hide()
    t.verticalHeader().setDefaultSectionSize(36)
    t.setAlternatingRowColors(True)
    t.setShowGrid(False)
    t.horizontalHeader().setSectionResizeMode(W.QHeaderView.ResizeToContents)
    t.horizontalHeader().setSectionResizeMode(len(headers)-1,W.QHeaderView.Stretch)
    return t


def _rows(table,rows):
    table.setRowCount(0)
    for i,row in enumerate(rows):
        table.insertRow(i)
        for j,value in enumerate(row):
            table.setItem(i,j,W.QTableWidgetItem(str(value)))


class Manager(W.QDialog):
    def __init__(self,parent,p):
        super().__init__(parent)
        self.p=p
        self.readonly=p.session.role!='student'
        self.setWindowTitle('结构卡 · '+p.profile['title'])
        self.resize(920,577)
        v=W.QVBoxLayout(self)
        v.setContentsMargins(20,17,20,17)
        v.setSpacing(10)
        top=W.QHBoxLayout()
        top.addWidget(label('化合物结构卡','h1'))
        top.addStretch()
        self.count=label('','brand')
        self.count.setWordWrap(False)
        top.addWidget(self.count)
        v.addLayout(top)
        v.addWidget(label('仅关联本课题的精确编号。点击或悬停在编号上查看结构，按输入的全部组分计算平均分子量。','sub'))
        center=W.QHBoxLayout()
        center.setSpacing(16)
        left=W.QVBoxLayout()
        center.addLayout(left,1)
        self.grid=_table(['编号','平均分子量 / Da','版本','SMILES'])
        self.grid.itemSelectionChanged.connect(lambda:self.invoke(self.selected))
        left.addWidget(self.grid,1)
        bind(self.grid,p,lambda row,col:self.seq if col==0 else 0)
        if not self.readonly:
            more=W.QHBoxLayout()
            for title,fn in [('新增',self.clear),('粘贴多行',self.paste),('从课题导入',self.import_data),('批量改号',self.renumber)]:
                more.addWidget(self.btn(title,fn))
            more.addStretch()
            left.addLayout(more)
        right=W.QWidget()
        right.setFixedWidth(338)
        form=W.QVBoxLayout(right)
        form.setContentsMargins(0,0,0,0)
        form.setSpacing(8)
        self.image=Card(right)
        form.addWidget(self.image)
        self.code=W.QLineEdit()
        self.code.setPlaceholderText('编号，例如 A1')
        self.smiles=W.QLineEdit()
        self.smiles.setPlaceholderText('粘贴异构 SMILES')
        self.smiles.setReadOnly(self.readonly)
        form.addWidget(self.code)
        form.addWidget(self.smiles)
        if not self.readonly:
            line=W.QHBoxLayout()
            line.addWidget(self.btn('预览',self.preview))
            self.apply=self.btn('保存新结构',self.commit,True)
            line.addWidget(self.apply)
            self.drop=self.btn('停用',self.remove)
            line.addWidget(self.drop)
            form.addLayout(line)
        form.addStretch()
        center.addWidget(right)
        v.addLayout(center,1)
        footer=W.QHBoxLayout()
        footer.addWidget(self.btn('版本记录',self.history))
        self.status=label('','sub')
        footer.addWidget(self.status,1)
        footer.addWidget(self.btn('完成',self.accept))
        v.addLayout(footer)
        self.refresh()

    def btn(self,title,fn,main=False):
        b=button(title,lambda:self.invoke(fn),main)
        b.setAutoDefault(False)
        return b

    def invoke(self,fn):
        try:
            _valid(self.p)
            fn()
        except Exception as e:
            if not self.p.session.key or self.p.guard!=self.p.session.active:
                self.reject()
                return
            _message(self,'请核对',str(e)[:700])

    def refresh(self,key=''):
        self.seq=data.current_version(self.p)
        self.items=data.records(self.p,self.seq)
        self.grid.blockSignals(True)
        _rows(self.grid,[(r['code'],'%.3f'%r['mw'],r['revision'],r['smiles']) for r in self.items])
        self.grid.blockSignals(False)
        self.count.setText(('教师只读    ·    ' if self.readonly else '')+'已登记 %d 项    ·    批次 %d'%(len(self.items),self.seq))
        if self.items:
            self.grid.selectRow(next((i for i,r in enumerate(self.items) if r['key']==key),0))
        else:
            self.clear()

    def clear(self):
        self.grid.clearSelection()
        self.item=None
        self.image.populate(None)
        self.code.setReadOnly(self.readonly)
        self.code.clear()
        self.smiles.clear()
        self.status.setText('本课题没有登记项。' if self.readonly else '填写编号与 SMILES。多项可粘贴两列，或导入本课题的结构登记表。')
        if not self.readonly:
            self.code.setFocus()
            self.drop.setEnabled(False)
            self.apply.setText('保存新结构')

    def selected(self):
        index=self.grid.currentRow()
        if not self.grid.selectedItems() or index<0:
            return
        self.item=r=self.items[index]
        self.code.setReadOnly(True)
        self.code.setText(r['code'])
        self.smiles.setText(r['smiles'])
        self.smiles.setCursorPosition(0)
        self.image.populate(r)
        self.status.setText('来源 · '+r['source']+'     /     RDKit '+r['rdkit'])
        if not self.readonly:
            self.drop.setEnabled(True)
            self.apply.setText('更正结构')

    def preview(self):
        self.image.populate(dict(data.depict(self.smiles.text()),code=self.code.text().strip() or '预览'))
        self.status.setText('预览尚未写入，请核对立体化学和组分后再保存。')

    def commit(self):
        smiles=self.smiles.text().strip()
        if not self.item:
            row=data.save(self.p,self.code.text(),smiles)
        else:
            old=self.item
            self.preview()
            if not _message(self,'确认更正','更正 %s 的结构？\n\n原结构  %s\n新结构  %s\n\n此前的计算与归档不会改写，请另行复核。'%(old['code'],old['smiles'],smiles),True):
                return
            row=data.update(self.p,old['code'],smiles,old['revision'],old['key'])
        self.refresh(row['key'])
        self.status.setText('已核对编号与结构。')

    def remove(self):
        r=self.item
        check(r,'请选择结构')
        if _message(self,'停用编号','停用 %s？历史版本与原有归档仍保留。'%r['code'],True):
            data.remove(self.p,r['code'],r['revision'],r['key'])
            self.refresh()

    def bulk(self,title,hint,text=''):
        d=W.QDialog(self)
        d.setWindowTitle(title)
        d.resize(630,355)
        v=W.QVBoxLayout(d)
        v.addWidget(label(hint,'sub'))
        editor=W.QPlainTextEdit()
        editor.setPlainText(text)
        v.addWidget(editor,1)
        v.addWidget(button('继续核对',d.accept,True))
        return editor.toPlainText() if d.exec_() else None

    def review(self,pairs,source):
        d=W.QDialog(self)
        d.setWindowTitle('核对待登记结构')
        d.resize(685,375)
        v=W.QVBoxLayout(d)
        v.addWidget(label('本批 %d 条。已有相同结构会跳过。发现编号与结构冲突时整批不写入。'%len(pairs),'sub'))
        t=_table(['编号','SMILES'])
        _rows(t,pairs)
        v.addWidget(t,1)
        v.addWidget(button('确认登记本批',d.accept,True))
        if d.exec_():
            out=data.save_many(self.p,pairs,source)
            self.refresh()
            self.status.setText('新增 %d 条，跳过 %d 条相同登记。'%(len(out),len(pairs)-len(out)))

    def paste(self):
        text=self.bulk('粘贴编号与结构','每行两列，使用制表符或逗号分隔，可从表格复制。支持编号与 SMILES 表头。')
        if text is not None:
            self.review(data.parse(text),'多行粘贴')

    def import_data(self):
        assets=[f for f in self.p.assets() if f['name'].lower().endswith(('.csv','.tsv','.smi','.txt')) or
                f['name'].lower() in ('project.json','sar-selection.json')]
        check(assets,'请先在资料与结果中导入两列结构表，或使用本课题 SAR 结果中的 structures.csv。')
        d=W.QDialog(self)
        d.setWindowTitle('选择当前课题内的结构表')
        d.resize(760,395)
        v=W.QVBoxLayout(d)
        v.addWidget(label('若表格含有新编号 label 列，按新编号登记。未填写结构的 SAR 条目将跳过。','sub'))
        t=_table(['文件名','时间','所在批次'])
        _rows(t,[(r['name'],datetime.fromtimestamp(r['ts']).strftime('%Y-%m-%d %H:%M'),r['group'] or '原件') for r in assets])
        v.addWidget(t,1)
        v.addWidget(button('继续核对',d.accept,True))
        if d.exec_():
            check(t.currentRow()>=0,'请选择文件')
            aid=assets[t.currentRow()]['id']
            self.review(data.asset_pairs(self.p,aid),'课题资料 '+aid[:10])

    def renumber(self):
        check(self.items,'请先登记结构')
        text=self.bulk('修改展示编号','左列原编号，右列新编号。可一次交换两个编号。旧记录和已提交的任务仍沿用原版本。',
                       '\n'.join(r['code']+'\t'+r['code'] for r in self.items))
        if text is None:
            return
        pairs=data.parse(text)
        check(len(dict(pairs))==len(pairs),'原编号不能重复')
        summary='\n'.join(x+'  →  '+y for x,y in pairs if x!=y)
        check(summary,'没有改号内容')
        if _message(self,'核对编号变更',summary+'\n\n确认本批改号？后续实验请使用新编号。',True):
            data.rename(self.p,dict(pairs),self.seq)
            self.refresh()

    def history(self):
        d=W.QDialog(self)
        d.setWindowTitle('结构版本记录 · 本课题')
        d.resize(825,425)
        v=W.QVBoxLayout(d)
        v.addWidget(label('样品标识在改号和更正时保持不变。历史记录只供核对。','sub'))
        t=_table(['批次','编号','样品标识','版本','操作','SMILES'])
        rows=data.history(self.p)
        _rows(t,[(r['seq'],r['code'],r['key'][:8],r['revision'],r['action'],r['smiles']) for r in rows])
        v.addWidget(t,1)
        bind(t,self.p,lambda row,col:rows[row]['seq'] if col==1 else 0)
        v.addWidget(button('关闭',d.accept))
        d.exec_()


def manage(parent,p):
    """Modal register, with only read-only actions for authorized teachers."""
    d=Manager(parent,p)
    try:
        return d.exec_()
    finally:
        d.deleteLater()
