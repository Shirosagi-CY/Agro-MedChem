"""Bounded, read-only preview of worksheet values in a single authorized XLSX.

Read cached OOXML values only. No workbook editor, recalculation, active content,
external references, clipboard or temporary plaintext file is involved.
"""
import io
import math
from pathlib import Path
import queue
import re
import threading
import time
import zipfile
import xml.etree.ElementTree as ET
from PyQt5 import QtCore as C, QtGui as G, QtWidgets as W

import compound_ui
import compounds
from conversations import passive
from vault import check, restore, unseal

MB=1024*1024
MAX_FILE=16*MB
MAX_SHEETS,MAX_ROWS,MAX_COLS=20,600,48
MAX_CELLS,MAX_TEXT=95000,3000000
CODE_HEADERS={'化合物编号','化合物','化合物名称','化合物代码','compound','compoundid',
              'compoundname','compoundcode','compoundno.','compoundno','编号'}
FORMATS={1:'0',2:'0.00',9:'0%',10:'0.00%'}


def _colname(n):
    name=''
    while n:
        n,d=divmod(n-1,26)
        name=chr(65+d)+name
    return name


def _coord(addr):
    m=re.fullmatch(r'([A-Z]{1,3})([1-9]\d{0,6})',addr)
    check(m,'无法识别工作簿中的单元格坐标')
    col=0
    for x in m[1]:
        col=col*26+ord(x)-64
    return int(m[2]),col


def _xml(z,name):
    raw=z.read(name)
    check(b'\x00' not in raw and not re.search(br'<!\s*(?:DOCTYPE|ENTITY)',raw,re.I),
          '不支持含外部实体或非 UTF-8 的工作簿内容')
    node=ET.fromstring(raw)
    for tag in node.iter():
        tag.tag=tag.tag.rsplit('}',1)[-1]
    return node


def _rich(element):
    if element is None:
        return ''
    return ''.join(t.text or '' for t in element.findall('t')+element.findall('./r/t'))[:1500]


def _color(tag):
    s=tag.get('rgb','') if tag is not None else ''
    return '#'+s[-6:] if re.fullmatch(r'(?:[0-9a-fA-F]{2})?[0-9a-fA-F]{6}',s) else None


def _styles(z):
    if 'xl/styles.xml' not in z.namelist():
        return {}
    styles=_xml(z,'xl/styles.xml')
    num=FORMATS.copy()
    for f in styles.findall('numFmts/numFmt'):
        num[int(f.get('numFmtId'))]=f.get('formatCode','')
    fills=[_color(f.find('patternFill/fgColor')) for f in styles.findall('fills/fill')]
    fonts=[(_color(f.find('color')),f.find('b') is not None) for f in styles.findall('fonts/font')]
    out={}
    for i,xf in enumerate(styles.findall('cellXfs/xf')):
        bg,fg=int(xf.get('fillId',0)),int(xf.get('fontId',0))
        color,bold=fonts[fg] if 0<=fg<len(fonts) else (None,False)
        out[i]=(num.get(int(xf.get('numFmtId',0)),''),fills[bg] if 0<=bg<len(fills) else None,color,bold)
    return out


def _display(cell,strings,fmt):
    kind=cell.get('t','n')
    token=cell.findtext('v')
    if kind=='inlineStr':
        return _rich(cell.find('is'))
    if token is None:
        return '未缓存' if cell.find('f') is not None else ''
    if kind=='s' and token:
        pos=int(token)
        check(0<=pos<len(strings),'工作簿的文本索引不完整')
        return strings[pos]
    if kind=='b':
        return {'1':'TRUE','0':'FALSE'}.get(token,token)
    if kind!='n' or not token:
        return token[:1500]
    value=float(token)
    check(math.isfinite(value),'工作簿含有无穷或非数值数')
    if re.fullmatch(r'0(?:\.0{1,9})?%?',fmt):
        digits=len(fmt.rstrip('%').partition('.')[2])
        suffix='%' if fmt.endswith('%') else ''
        return ('%.*f'%(digits,value*(100 if suffix else 1)))+suffix
    if re.fullmatch('0{2,12}',fmt) and value.is_integer():
        return str(int(value)).zfill(len(fmt))
    return token[:1500]


def _sheet(z,name,target,strings,styles,limits,check_active):
    root=_xml(z,target)
    widths={}
    for col in root.findall('cols/col'):
        first,last=int(col.get('min')),min(MAX_COLS,int(col.get('max')))
        for i in range(max(1,first),last+1):
            widths[i]=min(290,max(22,int(float(col.get('width',12))*8.1)))
    cells={}
    requested=set()
    active=set()
    nextonly={}
    nr=nc=1
    clipped=False
    formulas=False
    for row in root.iterfind('sheetData/row'):
        check_active()
        r=int(row.get('r'))
        if r>MAX_ROWS:
            clipped=True
            break
        line={}
        for cell in row.iterfind('c'):
            rr,col=_coord(cell.get('r',''))
            if col>MAX_COLS:
                clipped=True
                continue
            check(rr==r,'工作表行号不一致')
            style=styles.get(int(cell.get('s',0)),('',None,None,False))
            value=_display(cell,strings,style[0])
            form=cell.find('f') is not None
            formulas|=form
            if not value and not style[1]:
                continue
            limits[0]+=1
            limits[1]+=len(value)
            check(limits[0]<=MAX_CELLS and limits[1]<=MAX_TEXT,'预览内容过多，请导出后查看')
            cells[r,col]=(value,style[1],style[2],style[3],form)
            if value:
                line[col]=value
            nr=max(nr,r)
            nc=max(nc,col)
        # In a grouped EC50 input, the identity row is followed by a second
        # header for replicates. Never bind a numerical result or a fungus.
        names={col:re.sub(r'[\s_-]','',value.casefold()) for col,value in line.items()}
        cols={c for c,n in names.items() if n in CODE_HEADERS and
              (n!='编号' or any(k in names.values() for k in ('真菌','浓度','smiles','分子量','结构','对象')))}
        if cols:
            active=cols
            nextonly={c:r+1 for c in cols if '录入检查' in names.values() or
                      ('浓度单位' in names.values() and '真菌名称' in names.values())}
            continue
        if '源行' in names.values() and '原b列' in names.values():
            active={k for k,v in names.items() if v=='原b列'}
            nextonly={}
            continue
        if any(n in ('真菌名称','初始直径','浓度单位','ck') for n in names.values()):
            continue
        for c in active:
            if c in line and (c not in nextonly or nextonly[c]==r):
                requested.add((r,c))
    merges=[]
    for region in root.iterfind('mergeCells/mergeCell'):
        bits=region.get('ref','').split(':')
        if len(bits)!=2:
            continue
        r,c=_coord(bits[0])
        b,e=_coord(bits[1])
        if r==b and r<=nr and c<e and c<=nc and len(merges)<750:
            merges.append((r,c,min(e,MAX_COLS)-c+1))
            nc=max(nc,min(e,MAX_COLS))
    return dict(name=name,rows=nr,cols=nc,widths=widths,cells=cells,ids=requested,
                merges=merges,clipped=clipped,formulas=formulas)


def parse_xlsx(raw,cancelled=lambda:False):
    """Parse visible sheets and saved values without executing any content."""
    end=time.monotonic()+18
    def active():
        check(not cancelled() and time.monotonic()<=end,'工作簿预览已取消或超时')
    check(0<len(raw)<=MAX_FILE and raw.count(b'PK\x01\x02')<1600,'仅预览 16 MB 内的普通 XLSX')
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        entries=z.infolist()
        check(len(entries)<=1500 and len(set(z.namelist()))==len(entries) and
              sum(f.file_size for f in entries)<=48*MB and
              all(0<=f.file_size<=12*MB and not f.flag_bits&1 for f in entries),
              '工作簿超出预览限制、已加密或内容异常')
        for f in entries:
            active()
            part=f.filename.lower()
            check(part.endswith('/') or not (part.endswith('.bin') or part.startswith((
                   'xl/macrosheets/','xl/externallinks/','xl/embeddings/','xl/activex/',
                   'xl/connections.xml','xl/querytables/'))),'不预览包含宏、嵌入对象或外部数据源的文件')
            if part.endswith('.rels'):
                check(not any(x.get('TargetMode','').casefold()=='external'
                              for x in _xml(z,f.filename)),'不预览含外部链接的工作簿')
        types=z.read('[Content_Types].xml').lower()
        check(b'macroenabled' not in types and b'vbaproject' not in types,'不预览宏工作簿')
        book=_xml(z,'xl/workbook.xml')
        paths={r.get('Id'):r.get('Target','') for r in _xml(z,'xl/_rels/workbook.xml.rels')
               if r.get('Type','').endswith('/worksheet')}
        strings=[]
        if 'xl/sharedStrings.xml' in z.namelist():
            strings=[_rich(x) for x in _xml(z,'xl/sharedStrings.xml').findall('si')]
        styles=_styles(z)
        result=[]
        limits=[0,0]
        for s in book.findall('sheets/sheet'):
            active()
            if s.get('state','visible')!='visible':
                continue
            rid=next((v for k,v in s.attrib.items() if k.endswith('}id')),None)
            if rid not in paths:
                continue
            target=paths[rid]
            if target.startswith('/'):
                target=target[1:]
            else:
                target='xl/'+target
            check(re.fullmatch(r'xl/worksheets/[^/\\]+\.xml',target),'工作簿的工作表路径异常')
            check(len(result)<MAX_SHEETS,'可见工作表超过 20 页，请导出查看')
            result.append(_sheet(z,s.get('name','工作表')[:80],target,strings,styles,limits,active))
        check(result,'未找到可预览的工作表')
        return result


def read_book(p,aid,cancelled=lambda:False):
    """Authenticate asset and integrity, then read the decrypted stream only in memory."""
    with passive(p):
        with p.access() as db:
            row=db.execute('select meta,digest from assets where id=? and pid=?',(aid,p.id)).fetchone()
            check(row,'仅可预览当前课题文件')
            meta=unseal(p.key,row['meta'])
            check(Path(meta['name']).suffix.lower()=='.xlsx' and 0<meta['size']<=MAX_FILE,
                  '仅支持预览 16 MB 内的 XLSX 文件')
            path=p._path(aid)
            check(path.stat().st_size<=MAX_FILE+4096,'密文文件大小异常')
        with io.BytesIO() as output,path.open('rb') as stream:
            digest=restore(stream,output,p.key,aid.encode())
            check(digest==row['digest'] and output.tell()==meta['size'],'工作簿摘要不一致')
            sheets=parse_xlsx(output.getvalue(),cancelled)
        check(not cancelled(),'预览已取消')
        seq=compounds.asset_version(p,aid)
        if seq is None:
            seq=compounds.current_version(p)
        cards=compounds.snapshot(p,seq)
        with p.access():
            return meta['name'],sheets,seq,set(cards)


class Viewer(W.QDialog):
    def __init__(self,parent,p,aid):
        super().__init__(parent)
        self.p=p
        self.sheets=[]
        self.ready=False
        self.error=''
        self.seen=set()
        self.setWindowTitle('工作簿快览 · 只读')
        self.setWindowModality(C.Qt.WindowModal)
        self.resize(1100,682)
        v=W.QVBoxLayout(self)
        v.setContentsMargins(16,14,16,12)
        top=W.QHBoxLayout()
        self.title=compound_ui.label('正在核验工作簿…','h2')
        top.addWidget(self.title,1)
        top.addWidget(compound_ui.label('本地快览   /   只读','brand'))
        v.addLayout(top)
        self.note=compound_ui.label('正在读取所选课题的工作表。关闭窗口可取消。','sub')
        v.addWidget(self.note)
        self.tabs=W.QTabWidget()
        self.tabs.setTabPosition(W.QTabWidget.South)
        self.tabs.setDocumentMode(True)
        self.tabs.setUsesScrollButtons(True)
        self.tabs.currentChanged.connect(self.load_tab)
        v.addWidget(self.tabs,1)
        footer=W.QHBoxLayout()
        self.cell=compound_ui.label('','sub')
        footer.addWidget(self.cell,1)
        footer.addWidget(compound_ui.button('关闭',self.reject))
        v.addLayout(footer)
        stop=self.stop=threading.Event()
        channel=self.channel=queue.Queue()
        def work():
            try:
                bundle=read_book(p,aid,stop.is_set)
                if not stop.is_set():
                    channel.put((bundle,None))
            except Exception as exc:
                if not stop.is_set():
                    msg=str(exc) if isinstance(exc,ValueError) and isinstance(exc.args[0] if exc.args else '',str) else ''
                    channel.put((None,msg[:150] or '无法安全读取此工作簿，请确认它是完整、未加密的 XLSX。'))
        self.timer=C.QTimer(self)
        self.timer.timeout.connect(self.tick)
        self.timer.start(85)
        threading.Thread(target=work,daemon=True).start()

    def tick(self):
        try:
            if self.stop.is_set():
                return
            if not self.p.session.key or self.p.session.active!=self.p.guard:
                self.reject()
                return
            if not self.ready and not self.error:
                if self.channel.empty():
                    return
                compound_ui._valid(self.p)
                bundle,self.error=self.channel.get_nowait()
                self.error=self.error or ''
                self.timer.setInterval(900)
                if self.error:
                    self.title.setText('无法预览工作簿')
                    self.note.setText(self.error)
                    return
                name,self.sheets,self.seq,self.keys=bundle
                self.title.setText(name)
                self.tabs.blockSignals(True)
                for sheet in self.sheets:
                    tab=W.QTableWidget()
                    tab.setEditTriggers(W.QAbstractItemView.NoEditTriggers)
                    tab.setSelectionMode(W.QAbstractItemView.SingleSelection)
                    self.tabs.addTab(tab,sheet['name'].replace('&','&&'))
                self.tabs.blockSignals(False)
                self.ready=True
                self.load_tab(0)
            else:
                compound_ui._valid(self.p)
        except Exception:
            self.reject()

    def load_tab(self,index):
        if not self.ready or index<0 or self.stop.is_set():
            return
        try:
            compound_ui._valid(self.p)
            self.display(index)
        except Exception:
            self.reject()

    def display(self,index):
        table=self.tabs.widget(index)
        sheet=self.sheets[index]
        ids={pos for pos in sheet['ids'] if sheet['cells'][pos][0].strip() in self.keys}
        info='显示保存时的值，公式不重算。'
        if ids:
            info+=' 点击或悬停在带下划线的化合物编号上，可查看结构和平均分子量。'
        if sheet['clipped']:
            info+=' 仅显示前 %d 行、%d 列。'%(MAX_ROWS,MAX_COLS)
        self.note.setText(info)
        self.cell.setText('工作表 %d / %d    ·    %d 行，%d 列    ·    选中单元格可查看内容。'%
                          (index+1,len(self.sheets),sheet['rows'],sheet['cols']))
        if index in self.seen:
            return
        self.seen.add(index)
        table.setUpdatesEnabled(False)
        table.setRowCount(sheet['rows'])
        table.setColumnCount(sheet['cols'])
        table.setHorizontalHeaderLabels([_colname(i+1) for i in range(sheet['cols'])])
        table.horizontalHeader().setMinimumSectionSize(18)
        table.verticalHeader().setDefaultSectionSize(30)
        table.setStyleSheet('QTableWidget{background:white;gridline-color:#DFE9E8;} QHeaderView::section{padding:4px;}')
        for c in range(1,sheet['cols']+1):
            width=sheet['widths'].get(c,110)
            table.setColumnWidth(c-1,max(width,82) if width>28 else width)
        for r,c,n in sheet['merges']:
            if n>1:
                table.setSpan(r-1,c-1,1,n)
        occupied={r for r,c,n in sheet['merges']}
        # Templates use ordinary Excel overflow for titles/explanatory text.
        # span only adjacent empty cells; never conceal another value.
        for r in range(1,sheet['rows']+1):
            if r in occupied:
                continue
            filled=[c for c in range(1,sheet['cols']+1) if sheet['cells'].get((r,c),('',))[0]]
            for c,end in zip(filled,filled[1:]+[sheet['cols']+1]):
                if end-c>1 and len(sheet['cells'][r,c][0])>=9:
                    table.setSpan(r-1,c-1,1,end-c)
        for (r,c),(s,bg,fg,bold,formula) in sheet['cells'].items():
            item=W.QTableWidgetItem(s)
            if bg:
                item.setBackground(G.QColor(bg))
            if fg:
                item.setForeground(G.QColor(fg))
            if bold or (r,c) in ids:
                font=item.font()
                font.setBold(True)
                if (r,c) in ids:
                    item.setForeground(G.QColor('#00695C'))
                    font.setUnderline(True)
                item.setFont(font)
            if len(s)>0 and s.isascii() and re.fullmatch(r'[-+0-9.]+%?',s):
                item.setTextAlignment(int(C.Qt.AlignRight|C.Qt.AlignVCenter))
            table.setItem(r-1,c-1,item)
        for r in range(1,min(12,sheet['rows'])+1):
            nonempty=any(sheet['cells'].get((r,c),('',))[0] for c in range(1,sheet['cols']+1))
            if not nonempty:
                table.setRowHeight(r-1,15)
            elif r<=3:
                table.setRowHeight(r-1,36)
            else:
                table.resizeRowToContents(r-1)
                table.setRowHeight(r-1,max(28,min(table.rowHeight(r-1),48)))
        def changed(row,col,*_):
            value=sheet['cells'].get((row+1,col+1))
            if value:
                self.cell.setText(_colname(col+1)+str(row+1)+('    ·    公式缓存值   ' if value[-1] else '    ·    ')+value[0][:300])
        table.currentCellChanged.connect(changed)
        compound_ui.bind(table,self.p,lambda row,col:self.seq if (row+1,col+1) in ids else 0)
        table.setUpdatesEnabled(True)

    def done(self,result):
        self.stop.set()
        self.timer.stop()
        self.sheets=[]
        self.ready=False
        self.keys=set()
        self.tabs.blockSignals(True)
        for i in range(self.tabs.count()):
            self.tabs.widget(i).clear()
        self.tabs.clear()
        super().done(result)
        self.deleteLater()


def open_book(parent,p,aid):
    with p.access() as db:
        check(db.execute('select 1 from assets where id=? and pid=?',(aid,p.id)).fetchone(),
              '请选择本课题的工作簿')
    d=Viewer(parent,p,aid)
    d.show()
    return d
