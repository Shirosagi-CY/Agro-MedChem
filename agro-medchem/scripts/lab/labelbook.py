"""Project-scoped, manually verified display labels. Raw chemical IDs never change."""
from PyQt5 import QtWidgets as W,QtGui as G,QtCore as C
from desktop import bar,label,edit,combo,stack
import labdata as db
from vault import check

def italic(w):
    w.setStyleSheet("font:italic 17px 'Times New Roman', 'Liberation Serif', serif;color:#145854;")
    return w

def item(t):
    a=W.QTableWidgetItem(t)
    a.setFlags(C.Qt.ItemIsSelectable|C.Qt.ItemIsEnabled)
    return a

class Names(W.QDialog):
    def __init__(self,w,p,seed='',stage=''):
        super().__init__(w)
        self.w,self.p=w,p
        self.data=db.names(p)
        self.setWindowTitle('课题标签与计算名称')
        self.resize(856,600)
        lay=stack(self)
        bar(lay,label('名称管理','h2'),None,label('仅当前课题    /    '+p.profile['title'][:35],'brand'))
        self.tabs=W.QTabWidget()
        lay.addWidget(self.tabs,1)
        paper=W.QWidget()
        self.tabs.addTab(paper,'真菌标签')
        a=stack(paper,13)
        self.fungi=[dict(f) for f in self.data['fungi']]
        self.fmt=combo(list(db.FORMATS.values()))
        self.fmt.setCurrentIndex(list(db.FORMATS).index(self.data['mode']))
        bar(a,'新表默认图签',self.fmt,label('拉丁名和缩写用 Times New Roman 斜体。请自行核对物种名。','sub'))
        self.grid=W.QTableWidget(0,3)
        self.grid.setHorizontalHeaderLabels(['中文名 / 录入名','拉丁名','缩写'])
        self.grid.horizontalHeader().setSectionResizeMode(W.QHeaderView.Stretch)
        self.grid.verticalHeader().setDefaultSectionSize(34)
        self.grid.setSelectionBehavior(W.QAbstractItemView.SelectRows)
        self.grid.setSelectionMode(W.QAbstractItemView.SingleSelection)
        self.grid.setAlternatingRowColors(True)
        a.addWidget(self.grid,1)
        self.zh=edit('中文名或表中的原名')
        self.latin=italic(edit('Genus species'))
        self.abbr=italic(edit('B.c'))
        self.abbr.setMaximumWidth(112)
        self.latin.textEdited.connect(self.suggest)
        self.zh.setMaxLength(60)
        self.abbr.setMaxLength(28)
        self.reset_form()
        bar(a,'中文名',self.zh,'拉丁名',self.latin,'缩写',self.abbr)
        self.grid.itemSelectionChanged.connect(self.selected)
        bar(a,w.button('新增',self.reset_form),w.button('批量粘贴',self.batch),w.button('从列表移除',self.remove),
            label('选中一行可更正名称。中文名与录入表精确匹配。','sub'),
            w.button('写入列表',self.store,True))
        self.mapping={}
        for key,title in [('', '通用名称')]+list(db.STAGES.items()):
            tab=W.QWidget()
            self.tabs.addTab(tab,title)
            v=stack(tab,16)
            sub=self.data['stages'].get(key,{}) if key else self.data
            prot=edit('例如  3ABV  ·  受体展示名')
            prot.setText(sub.get('protein',''))
            prot.setMaxLength(90)
            bar(v,'蛋白质名称',prot)
            v.addWidget(label('化合物编号和显示名称','brand'))
            v.addWidget(label('每行两列，从 Excel 粘贴，或用制表符分隔。左列为原编号，右列为新的展示名。','sub'))
            aliases=W.QPlainTextEdit()
            aliases.setPlaceholderText('A1\tLead\nA2\tAnalogue')
            aliases.setPlainText('\n'.join(k+'\t'+v for k,v in sub.get('compounds',{}).items()))
            v.addWidget(aliases,1)
            self.mapping[key]=(prot,aliases)
            v.addWidget(label(('仅覆盖当前计算类型。空白沿用通用名称。' if key else '通用名称用于新分析图签及各类计算任务。')+
              '提交后显示在任务详情及归档日志中。原文件、拓扑、原子序号和结构登记不变。','sub'))
        self.refresh()
        if seed:
            i=next((i for i,f in enumerate(self.fungi) if f['zh']==seed),None)
            if i is not None:self.grid.selectRow(i)
            else:self.zh.setText(seed)
        if stage:self.tabs.setCurrentIndex(list(db.STAGES).index(stage)+2)
        bar(lay,label('保存后对新任务生效。历史版本保留当时的名称。','sub'),
            w.button('取消',self.reject),w.button('保存到课题',self.apply,True))

    def merge(self,text):
        import csv,io
        check(len(text)<200000,'请分批粘贴')
        proposed=[dict(x) for x in self.fungi]
        for i,r in enumerate(csv.reader(io.StringIO(text),delimiter='\t',strict=True),1):
            if not any(s.strip() for s in r):continue
            check(len(r) in (2,3),'第 %d 行应为两列或三列'%i)
            if i==1 and '中文名' in r[0] and '拉丁' in r[1]:continue
            zh,latin=[db.field(s) for s in r[:2]]
            abbr=(r[2].strip() if len(r)==3 else '') or db.short_name(latin)
            check(abbr,'第 %d 行需有双名或指定缩写'%i)
            f=dict(zh=zh,name=zh,latin=latin,abbr=abbr)
            if f in proposed:continue
            check(not any(f[k].casefold()==s[k].casefold() for s in proposed for k in ('zh','abbr','latin')),
                  '第 %d 行中文名、拉丁名或缩写与已有记录重复，请核对。'%i)
            proposed.append(f)
        check(len(proposed)<=500,'真菌标签最多 500 个')
        check(len(proposed)>len(self.fungi),'没有需要新增的标签')
        self.fungi=proposed
        self.reset_form()
        self.refresh()
        self.grid.scrollToBottom()

    def batch(self):
        dlg=W.QDialog(self)
        dlg.setWindowTitle('从 Excel 批量粘贴标签')
        dlg.resize(650,365)
        v=stack(dlg)
        v.addWidget(label('每行依次填写中文名、拉丁名、缩写。可省略缩写列，由程序按双名首字母生成。','sub'))
        txt=W.QPlainTextEdit()
        txt.setPlaceholderText('中文名\t拉丁名\t缩写')
        v.addWidget(txt,1)
        def confirm():
            self.merge(txt.toPlainText())
            dlg.accept()
        bar(v,None,self.w.button('取消',dlg.reject),self.w.button('加入列表',confirm,True))
        dlg.exec_()

    def suggest(self,text):
        if not self.abbr.isModified() or self.abbr.text()==self.previous:
            s=db.short_name(text)
            self.abbr.setText(s)
            self.previous=s

    def selected(self):
        cells=self.grid.selectedItems()
        if not cells:return
        self.row=cells[0].row()
        f=self.fungi[self.row]
        self.zh.setText(f['zh'])
        self.latin.setText(f['latin'])
        self.abbr.setText(f['abbr'])
        self.previous=db.short_name(f['latin'])
        self.abbr.setModified(f['abbr']!=self.previous)

    def reset_form(self):
        self.grid.clearSelection()
        self.row=None
        self.previous=''
        self.zh.clear()
        self.latin.clear()
        self.abbr.clear()
        self.zh.setFocus()

    def refresh(self):
        self.grid.setRowCount(0)
        self.grid.setRowCount(len(self.fungi))
        for i,f in enumerate(self.fungi):
            for j,k in enumerate(('zh','latin','abbr')):
                a=item(f[k])
                if j:
                    font=G.QFont('Times New Roman',13)
                    font.setItalic(True)
                    a.setFont(font)
                self.grid.setItem(i,j,a)

    def remove(self):
        check(self.row is not None,'请先选择要移除的标签')
        self.fungi.pop(self.row)
        self.reset_form()
        self.refresh()

    def store(self):
        zh,latin,abbr=[e.text().strip() for e in (self.zh,self.latin,self.abbr)]
        check(zh,'请输入工作表对应的中文名或原名')
        abbr=abbr or db.short_name(latin)
        check(all(i==self.row or f['zh']!=zh for i,f in enumerate(self.fungi)),'已有同名记录，请选中原行修改')
        f=dict(name=zh,zh=zh,latin=latin,abbr=abbr)
        if self.row is None:self.fungi.append(f)
        else:self.fungi[self.row]=f
        self.reset_form()
        self.refresh()

    def apply(self):
        if any(x.isModified() for x in (self.zh,self.latin,self.abbr)) and any(x.text() for x in (self.zh,self.latin,self.abbr)):
            self.store()
        out=dict(mode=list(db.FORMATS)[self.fmt.currentIndex()],fungi=self.fungi,stages={})
        for key,(prot,box) in self.mapping.items():
            aliases={}
            for line in box.toPlainText().splitlines():
                if not line.strip():continue
                fields=line.split('\t') if '\t' in line else line.split(None,1)
                check(len(fields)==2 and all(x.strip() for x in fields),'请按两列填写原编号和显示名')
                check(fields[0].strip() not in aliases,'同一计算类型下编号重复')
                aliases[fields[0].strip()]=fields[1].strip()
            entry=dict(protein=prot.text(),compounds=aliases)
            if key:out['stages'][key]=entry
            else:out.update(entry)
        db.write_names(self.p,out)
        self.accept()

def manage(w,p,seed='',stage=''):
    d=Names(w,p,seed,stage)
    if d.exec_() and w.project is p and getattr(w,'panel',None):
        w.panel.sheets.renamed()
        return True
