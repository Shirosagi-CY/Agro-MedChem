"""Small form editors for validated, existing tool parameters. No task submission here."""
import re
import json
from PyQt5 import QtWidgets as W,QtGui as G,QtCore as C
from desktop import label,stack,bar,combo,edit,table
from vault import check

SUPPORTED={'p2.live_md.assemble':'平衡路线与控压','plots.draw':'柱图配色与版式'}


def color(value):
    text=value.strip()
    if re.fullmatch(r'#?[a-f0-9A-F]{6}',text):
        return '#'+text.lstrip('#').upper()
    rgb=re.fullmatch(r'(?:rgb\()?\s*(\d{1,3})[,， ]+\s*(\d{1,3})[,， ]+\s*(\d{1,3})\s*\)?',text,re.I)
    check(rgb and all(0<=int(n)<=255 for n in rgb.groups()),'请输入 6 位 HEX 或 0 至 255 的 RGB 参数')
    return '#%02X%02X%02X'%tuple(map(int,rgb.groups()))


class ToolOptions(W.QDialog):
    def __init__(self,window,key,data):
        super().__init__(window)
        self.original=dict(data)
        self.result_params=None
        self.button=window.button
        self.setWindowTitle(SUPPORTED[key])
        self.resize(765,516)
        v=stack(self)
        self.editor=self.md if key=='p2.live_md.assemble' else self.plots
        self.editor(v)
        bar(v,label('应用只会更新当前参数框。返回工具目录后，仍需核对材料并单独提交。','sub'),
            None,self.button('取消',self.reject),self.button('应用参数',self.apply,True))

    def md(self,v):
        v.addWidget(label('3ABV 简化 B  ·  选择平衡路线','h2'))
        v.addWidget(label('针对现有 R/S-Pyd 专用装配程序。两条路线都保留分阶段最小化和后续独立的生产阶段。','sub'))
        self.route=combo(['标准四阶段','简化两阶段'])
        self.route.setCurrentIndex(1 if self.original.get('route')=='short' else 0)
        self.pressure=combo(['自动匹配 GROMACS','Berendsen','C-rescale'])
        self.pressure.setCurrentIndex(['auto','Berendsen','C-rescale'].index(self.original.get('barostat','auto')))
        self.seed=W.QSpinBox()
        self.seed.setRange(1,2**31-101)
        seed=self.original.get('seed',20261225)
        check(type(seed) is int and self.seed.minimum()<=seed<=self.seed.maximum(),'随机种子不在可用范围')
        self.seed.setValue(seed)
        bar(v,'平衡路线',self.route,None,'早期控压',self.pressure,'初速种子',self.seed)
        self.steps=W.QVBoxLayout()
        v.addLayout(self.steps,1)
        self.explain=label('','sub')
        v.addWidget(self.explain)
        v.addWidget(label('固定项    V-rescale 300 K   ·   NPT 1 bar   ·   2 fs 步长   ·   生产 100 ns','brand'))
        self.route.currentIndexChanged.connect(self.routes)
        self.pressure.currentIndexChanged.connect(self.routes)
        self.routes()

    def routes(self):
        if self.steps.count():
            old=self.steps.takeAt(0).widget()
            old.hide()
            old.deleteLater()
        short=self.route.currentIndex()==1
        self.pressure.setEnabled(not short)
        barostat=['自动匹配','Berendsen','C-rescale'][self.pressure.currentIndex()]
        steps=[('重原子 1000','NVT','100 ps','重原子 1000','不控压')]
        if not short:
            steps.extend([('N、CA、C  250','NPT1','200 ps','重原子 500',barostat),
                          ('CA  100','NPT2','200 ps','重原子 100',barostat)])
        steps.append(('无','NPT' if short else 'NPT3','100 ps' if short else '500 ps','无','Parrinello–Rahman'))
        self.steps.addWidget(table(['蛋白位置约束','阶段','时长','配体位置约束','压力耦合'],steps))
        extra=('简化平衡共 200 ps。只有一段无约束 NPT，早期控压选项不适用。' if short else
               '标准平衡共 1000 ps。自动模式在 2022 之前选 Berendsen，2022 起选 C-rescale。')
        self.explain.setText(extra+'\n约束力常数单位为 kJ mol⁻¹ nm⁻²。只有首次 NVT 生成速度，后续读取上一阶段的末帧与检查点。')

    def plots(self,v):
        v.addWidget(label('柱状图与导出设置','h2'))
        v.addWidget(label('选择一个预设，或在下方输入 HEX、RGB。多个颜色用英文分号分隔。留空时沿用所选图型的默认配色。','sub'))
        bar(v,self.button('使用默认',lambda:self.paint.setText('')),
            self.button('青绿 / 陶红',lambda:self.paint.setText('#238B83;211,113,65')),
            self.button('蓝紫 / 砖红 / 草绿',lambda:self.paint.setText('#454B87;#B33422;#5B7314')),
            self.button('选取颜色…',self.picker),None)
        self.paint=edit('示例    #238B83;211,113,65')
        self.paint.setText(self.original.get('colors',''))
        v.addWidget(self.paint)
        self.swatch=W.QHBoxLayout()
        v.addLayout(self.swatch)
        self.paint.textChanged.connect(self.colors)
        self.colors()
        self.direction=combo(['横向和纵向','仅纵向','仅横向'])
        self.direction.setCurrentIndex(['both','vertical','horizontal'].index(self.original.get('direction','both')))
        self.err=combo(['标准差 SD','标准误 SEM'])
        self.err.setCurrentIndex(['sd','sem'].index(self.original.get('error','sd')))
        self.dpi=combo(['600 dpi','300 dpi'])
        self.dpi.setCurrentIndex([600,300].index(self.original.get('dpi',600)))
        bar(v,'方向',self.direction,None,'误差棒',self.err,None,'PNG',self.dpi)
        self.select=edit('留空展示全部，例 1-8 或 1,3-9')
        self.select.setText(str(self.original.get('show','')))
        self.group=edit('多图时指定图组编号')
        self.group.setText(str(self.original.get('group','')))
        bar(v,'图组',self.group,'展示序号',self.select)
        v.addWidget(label('这里设置首次导出。生成后还可用 preview.html 逐项选择、修改单根柱子的颜色，再下载 SVG 或 PNG。','sub'))
        v.addStretch()

    def picker(self):
        chosen=W.QColorDialog.getColor(G.QColor('#238B83'),self,'选择一种填充色')
        if chosen.isValid():
            self.paint.setText(chosen.name().upper())

    def colors(self):
        while self.swatch.count():
            item=self.swatch.takeAt(0)
            if item.widget():
                item.widget().hide()
                item.widget().deleteLater()
        try:
            values=self.values()
        except ValueError as e:
            self.swatch.addWidget(label(str(e),'alert'))
            return
        for code in (values or ['#89A6BB','#5B7314','#454B87'])[:8]:
            item=label(code if values else '','brand')
            item.setAlignment(C.Qt.AlignCenter)
            ink='#182e3a' if G.QColor(code).lightness()>154 else 'white'
            item.setStyleSheet('background:'+code+';color:'+ink+';border-radius:5px;padding:10px;')
            self.swatch.addWidget(item,1)

    def values(self):
        return [color(x) for x in self.paint.text().strip().split(';')] if self.paint.text().strip() else []

    def apply(self):
        data=dict(self.original)
        if hasattr(self,'route'):
            data.update(route=['standard','short'][self.route.currentIndex()],
                        barostat=['auto','Berendsen','C-rescale'][self.pressure.currentIndex()]
                                  if not self.route.currentIndex() else 'auto',seed=self.seed.value())
        else:
            data.update(direction=['both','vertical','horizontal'][self.direction.currentIndex()],
                        dpi=[600,300][self.dpi.currentIndex()],error=['sd','sem'][self.err.currentIndex()])
            for k,v in [('colors',';'.join(self.values())),('show',self.select.text().strip()),('group',self.group.text().strip())]:
                if v:
                    data[k]=v
                else:
                    data.pop(k,None)
        self.result_params=data
        self.accept()
