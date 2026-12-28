"""Native assay editor. One independent CK or treatment block per grid.

Source rows are always in entry order. Sorting and filtering never change the
saved order or the coordinates used by the statistical engine.
"""
from collections import deque
import csv
import io
import math
import re

from PyQt5 import QtCore as C, QtGui as G, QtWidgets as W

Qt = C.Qt
HEADERS = {
    'screen': ['编号'] + ['读数 %d' % i for i in range(1, 4)],
    'diameter': ['编号', '浓度'] + ['直径 %d' % i for i in range(1, 7)],
    'rates': ['编号', '浓度'] + ['抑制率 %d' % i for i in range(1, 7)],
    'ck3': ['CK %d' % i for i in range(1, 4)],
    'ck6': ['CK %d' % i for i in range(1, 7)]
}
# Single block bounds. The calculation engine additionally checks the whole
# workbook, including per-compound concentration counts and repeated headers.
LIMITS = {'screen': 9995, 'diameter': 200, 'rates': 2000, 'ck3': 1, 'ck6': 1}
NUMBER = re.compile(r'[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?')
RESERVED = {'ck', '编号', '化合物', '化合物名称', '化合物编号', '浓度', '真菌名称', '对照',
            '真菌', 'compound', 'compound id', 'concentration', 'fungus'}


def _string(value):
    return '' if value is None else str(value).strip()


def _clean(mode, col, raw):
    s = _string(raw)
    if not s:
        return ''
    if len(s) > 256 or any(ord(c) < 32 for c in s):
        raise ValueError('单格限 256 字，不能包含换行或制表符。')
    if s[0] in '=@' or (s[0] in '+-' and not NUMBER.fullmatch(s.rstrip('%％'))):
        raise ValueError('只接受原始值，不接受公式。')
    if col == 0 and not mode.startswith('ck'):
        if s.casefold() in RESERVED:
            raise ValueError('这里是化合物编号。请单独粘贴 CK 和数据，去掉表头。')
        return s
    if mode == 'rates' and col >= 2 and s.endswith(('%', '％')):
        s = s[:-1].strip()
    if not NUMBER.fullmatch(s) or not math.isfinite(float(s)):
        raise ValueError('这里需要数值。请检查起始列、单位和表头。')
    return s


def _clipboard(text):
    if not text or len(text) > 2097152:
        raise ValueError('剪贴板为空或超过 2 MB。')
    try:
        table = list(csv.reader(io.StringIO(text, newline=''), delimiter='\t', strict=True))
    except csv.Error:
        raise ValueError('请从 Excel 复制连续矩形区域，检查引号。')
    if not table or not any(table):
        raise ValueError('没有可粘贴的单元格。')
    width = max(len(row) for row in table)
    if any(row and len(row) != width for row in table):
        raise ValueError('各行列数不一致。请重新复制一个矩形区域。')
    return [row or [''] * width for row in table]


class _Model(C.QAbstractTableModel):
    def __init__(self, grid):
        super().__init__(grid)
        self.grid = grid

    def rowCount(self, parent=C.QModelIndex()):
        return 0 if parent.isValid() else len(self.grid._raw)

    def columnCount(self, parent=C.QModelIndex()):
        return 0 if parent.isValid() else len(self.grid.headers)

    def headerData(self, section, orientation, role=Qt.DisplayRole):
        if orientation == Qt.Vertical:
            return section+1 if role == Qt.DisplayRole else None
        g = self.grid
        if not 0 <= section < len(g.headers):
            return None
        if role == Qt.DisplayRole:
            return g.headers[section]
        if role == Qt.ToolTipRole:
            if section >= g.inputs:
                return '自动计算，不能直接修改。'
            if g.mode == 'rates' and section >= 2:
                return '百分数单位，48.5 与 48.5% 均表示 48.5%。'
            if not g.ck and section == 0:
                return '完整编号，保留前导零。Ctrl + 点击或按 F4 查看结构。'
            return '一个单元格填一个值，缺测留空，实测零值填 0。'

    def flags(self, index):
        if not index.isValid():
            return Qt.NoItemFlags
        base = Qt.ItemIsEnabled | Qt.ItemIsSelectable
        return base | Qt.ItemIsEditable if index.column() < self.grid.inputs else base

    def data(self, index, role=Qt.DisplayRole):
        if not index.isValid():
            return None
        g = self.grid
        r, c = index.row(), index.column()
        rec = g._raw[r]
        value = rec[c] if c < g.inputs else g._summary.get((r, c), '')
        if role == Qt.DisplayRole and g.mode == 'rates' and 2 <= c < g.inputs and value:
            # Render long decimal strings without truncating the stored or copied value.
            return ('%.4g'%float(value))+'%' if NUMBER.fullmatch(value) else value
        if role in (Qt.DisplayRole, Qt.EditRole):
            return value
        if role == Qt.TextAlignmentRole:
            return int(Qt.AlignVCenter | (Qt.AlignLeft if c == 0 and not g.ck else Qt.AlignRight))
        if role == Qt.ToolTipRole:
            tip = g._errors.get((r, c)) or value
            if not g.ck and c == 0 and value:
                tip += '\nCtrl + 点击或按 F4 查看结构'
            return G.QTextDocumentFragment.fromPlainText(tip).toHtml() if tip else None
        if role == Qt.BackgroundRole:
            if (r, c) in g._errors:
                return G.QColor('#ffdcd4')
            if g.ck:
                return G.QColor('#fff6dc')
            palette = g._groups.get(rec[0], 0) if rec[0] else 0
            if c >= g.inputs:
                return G.QColor(('#e3f2ec', '#e0edf4')[palette])
            return G.QColor(('#ffffff', '#eff5fb')[palette])
        if role == Qt.ForegroundRole:
            if (r, c) in g._errors:
                return G.QColor('#962f0d')
            if c >= g.inputs or (not g.ck and c == 0):
                return G.QColor('#09685d')
        if role == Qt.FontRole and not g.ck and c == 0:
            font = G.QFont(g.font())
            font.setBold(True)
            return font

    def setData(self, index, value, role=Qt.EditRole):
        if role != Qt.EditRole or not (self.flags(index) & Qt.ItemIsEditable):
            return False
        r, c = index.row(), index.column()
        try:
            val = _clean(self.grid.mode, c, value)
        except ValueError as exc:
            self.grid._notice(str(exc))
            return False
        self.grid._write({(r, c): val})
        return True


class _ViewOrder(C.QSortFilterProxyModel):
    def __init__(self, grid):
        super().__init__(grid)
        self.grid = grid
        self.query = ''

    def filterAcceptsRow(self, row, parent):
        return not self.query or self.query in self.grid._raw[row][0].casefold()

    def lessThan(self, left, right):
        a, b = left.data(Qt.EditRole), right.data(Qt.EditRole)
        if bool(a) != bool(b):
            return bool(a) if self.sortOrder() == Qt.AscendingOrder else bool(b)
        if not a:
            return False
        if left.column() == 0:
            def natural(s):
                return [(0, int(k)) if k.isdecimal() else (1, k.casefold())
                        for k in re.split('([0-9]+)', s)]
            return natural(a) < natural(b)
        def key(s):
            try:
                return (0, float(s.rstrip('%％')))
            except ValueError:
                return (1, s.casefold())
        return key(a) < key(b)


class _Delegate(W.QStyledItemDelegate):
    def setModelData(self, editor, model, index):
        # Qt closes the editor on focus loss even when setData returns False.
        # Keep the rejected text for correction in the private draft only.
        grid = self.parent()
        src = model.mapToSource(index)
        if not src.isValid() or src.column() >= grid.inputs:
            return
        try:
            _clean(grid.mode, src.column(), editor.text())
        except ValueError as exc:
            grid._write({(src.row(), src.column()): editor.text().strip()})
            grid._notice('输入待更正。'+str(exc))
            return
        super().setModelData(editor, model, index)

    def setEditorData(self, editor, index):
        # A queued preview may finish while another cell is being typed.
        if not editor.isModified():
            super().setEditorData(editor, index)

    def paint(self, painter, option, index):
        super().paint(painter, option, index)
        g = self.parent()
        if g.ck:
            return
        row = index.row()
        code = index.sibling(row, 0).data()
        boundary = code and (row == 0 or code != index.sibling(row-1, 0).data())
        if boundary:
            painter.save()
            painter.setPen(G.QPen(G.QColor('#77aaa3'), 2))
            painter.drawLine(option.rect.topLeft(), option.rect.topRight())
            painter.restore()

    def createEditor(self, parent, option, index):
        editor = W.QLineEdit(parent)
        editor.setFrame(False)
        editor.setStyleSheet('border:2px solid #137566;padding:1px 4px;border-radius:0')
        return editor

    def eventFilter(self, editor, event):
        if event.type() == C.QEvent.KeyPress:
            if event.matches(G.QKeySequence.Paste) and any(
                    c in W.QApplication.clipboard().text() for c in '\t\r\n'):
                self.closeEditor.emit(editor, W.QAbstractItemDelegate.RevertModelCache)
                self.parent().paste()
                return True
            if event.key() in (Qt.Key_Return, Qt.Key_Enter, Qt.Key_Tab, Qt.Key_Backtab):
                grid = self.parent()
                try:
                    _clean(grid.mode, grid.currentIndex().column(), editor.text())
                except ValueError as exc:
                    grid._notice(str(exc))
                    return True
                self.commitData.emit(editor)
                self.closeEditor.emit(editor, W.QAbstractItemDelegate.NoHint)
                grid._advance(event)
                return True
        return super().eventFilter(editor, event)


def confirm_change(parent,title,message,accept):
    """A local plain-text dialog. Keep cancel as the default, including Enter."""
    dlg=W.QDialog(parent)
    dlg.setWindowTitle(title)
    dlg.setMinimumWidth(450)
    v=W.QVBoxLayout(dlg)
    v.setContentsMargins(22,20,22,18)
    v.setSpacing(15)
    header=W.QLabel(title)
    header.setObjectName('h2')
    v.addWidget(header)
    text=W.QLabel()
    text.setTextFormat(Qt.PlainText)
    text.setWordWrap(True)
    text.setText(message)
    text.setMaximumWidth(520)
    v.addWidget(text)
    row=W.QHBoxLayout()
    row.addStretch()
    for caption,slot in (('取消',dlg.reject),(accept,dlg.accept)):
        button=W.QPushButton(caption)
        button.setAutoDefault(False)
        if caption=='取消':
            button.setDefault(True)
            button.setFocus()
        else:button.setObjectName('main')
        button.clicked.connect(slot)
        row.addWidget(button)
    v.addLayout(row)
    return dlg.exec_()==W.QDialog.Accepted


class DataGrid(W.QTableView):
    """One CK row or a rectangular body. Raw entries are always text.

    set_rows loads a fresh draft without changed. All edits, undo and redo send
    one changed notification. The owner supplies derived cells and diagnostics.
    """
    changed = C.pyqtSignal()
    compound = C.pyqtSignal(str)
    notice = C.pyqtSignal(str)

    def __init__(self, mode, parent=None):
        super().__init__(parent)
        if mode not in HEADERS:
            raise ValueError('未知数据表类型')
        self.mode = mode
        self.ck = mode.startswith('ck')
        self.inputs = len(HEADERS[mode])
        self.headers = HEADERS[mode]+([] if self.ck else ['平均抑制率', 'SD'])
        self.limit = LIMITS[mode]
        self._empty = ('',)*self.inputs
        self._raw = (self._empty,)*(1 if self.ck else 8)
        self._summary, self._errors, self._groups = {}, {}, {}
        self._past, self._future = deque(maxlen=100), deque(maxlen=100)
        self._source = _Model(self)
        self._view = _ViewOrder(self)
        self._view.setSourceModel(self._source)
        self.setModel(self._view)
        self.setItemDelegate(_Delegate(self))
        self.setEditTriggers(W.QAbstractItemView.DoubleClicked |
                             W.QAbstractItemView.EditKeyPressed |
                             W.QAbstractItemView.AnyKeyPressed)
        self.setSelectionBehavior(W.QAbstractItemView.SelectItems)
        self.setSelectionMode(W.QAbstractItemView.ContiguousSelection)
        self.setTabKeyNavigation(False)
        self.setHorizontalScrollMode(W.QAbstractItemView.ScrollPerPixel)
        self.setVerticalScrollMode(W.QAbstractItemView.ScrollPerPixel)
        self.setStyleSheet('QTableView{background:white;gridline-color:#d8e5e6;'
                           'border:1px solid #d3e3e0;selection-background-color:#b8ded8;'
                           'selection-color:#143f42}QHeaderView::section{padding:4px;}')
        self.verticalHeader().setDefaultSectionSize(31)
        self.verticalHeader().setMinimumWidth(34)
        self.verticalHeader().setSectionResizeMode(W.QHeaderView.Fixed)
        self.horizontalHeader().setMinimumSectionSize(46)
        self.horizontalHeader().setDefaultAlignment(Qt.AlignCenter)
        self.horizontalHeader().setContextMenuPolicy(Qt.CustomContextMenu)
        self.horizontalHeader().customContextMenuRequested.connect(self._header_menu)
        if self.ck:
            self.verticalHeader().hide()
            self.horizontalHeader().setSectionResizeMode(W.QHeaderView.Stretch)
            self.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
            self.setFixedHeight(self.horizontalHeader().sizeHint().height()+36)
        else:
            self.horizontalHeader().setMinimumSectionSize(67)
            for j in range(1, self.inputs):
                self.horizontalHeader().setSectionResizeMode(j, W.QHeaderView.Stretch)
            self.setColumnWidth(0, 96)
            self.setColumnWidth(self.inputs, 94)
            self.setColumnWidth(self.inputs+1, 73)
        self.setCurrentIndex(self.model().index(0, 0))

    def set_rows(self, rows):
        data = []
        for row in rows:
            if len(row) > self.inputs:
                raise ValueError('请只传入原始列。')
            values = tuple(_string(s) for s in row)
            data.append(values+self._empty[len(values):])
            if len(data) > self.limit:
                raise ValueError('本表最多 %d 行。' % self.limit)
        self._past.clear()
        self._future.clear()
        self._view.query = ''
        self.sort_by(-1)
        self._load(tuple(data) + (self._empty,)*max(0, (1 if self.ck else 8)-len(data)), reset=True)
        self.setCurrentIndex(self.model().index(0, 0))

    def rows(self):
        n = len(self._raw)
        if not self.ck:
            while n and not any(self._raw[n-1]):
                n -= 1
        return [list(r) for r in self._raw[:n]]

    def invalid_inputs(self):
        for r, row in enumerate(self._raw):
            for c, val in enumerate(row):
                if val:
                    try:
                        _clean(self.mode, c, val)
                    except ValueError as exc:
                        yield r, c, str(exc)

    def _refresh(self):
        self._source.dataChanged.emit(self._source.index(0, 0),
                                       self._source.index(len(self._raw)-1, len(self.headers)-1))

    def set_results(self, values):
        if self.ck:
            return
        self._summary = {(i, self.inputs+j): _string(s)
                         for i, row in enumerate(values or []) if row is not None
                         for j, s in enumerate(row[:2])}
        self._source.dataChanged.emit(self._source.index(0, self.inputs),
                                       self._source.index(len(self._raw)-1, self.inputs+1))

    def set_errors(self, errors):
        self._errors = {key: str(s) for key, s in (errors or {}).items() if s}
        self.viewport().update()

    def _load(self, data, reset=False):
        rebuild = reset or len(data) != len(self._raw)
        if rebuild:
            self._source.beginResetModel()
        self._raw = data
        self._groups = {}
        if not self.ck:
            for row in data:
                if row[0] and row[0] not in self._groups:
                    self._groups[row[0]] = len(self._groups) % 2
        self._errors.clear()
        self._summary.clear()
        if rebuild:
            self._source.endResetModel()
        else:
            self._refresh()
        if not self._original():
            self._regroup()
        if not reset:
            self.changed.emit()

    def _commit(self, rows):
        if rows == self._raw:
            return
        self._past.append(self._raw)
        self._future.clear()
        self._load(rows)

    def _write(self, changes):
        if not changes:
            return
        rows = list(self._raw)
        for (r, c), val in changes.items():
            while r >= len(rows):
                rows.append(self._empty)
            rec = rows[r]
            rows[r] = rec[:c]+(val,)+rec[c+1:]
        self._commit(tuple(rows))

    def undo(self):
        if self._past:
            self._future.append(self._raw)
            self._load(self._past.pop())

    def redo(self):
        if self._future:
            self._past.append(self._raw)
            self._load(self._future.pop())

    def _notice(self, message):
        self.notice.emit(message)
        if self.isVisible():
            pos = self.visualRect(self.currentIndex()).bottomLeft()
            W.QToolTip.showText(self.viewport().mapToGlobal(pos), message, self)

    def _confirm(self, message):
        return confirm_change(self,'核对粘贴范围',message,'继续粘贴')

    def _selection(self):
        ranges = self.selectionModel().selection()
        if len(ranges) == 1:
            s = ranges[0]
            return s.top(), s.left(), s.bottom(), s.right()
        if not ranges and self.currentIndex().isValid():
            cur = self.currentIndex()
            return cur.row(), cur.column(), cur.row(), cur.column()
        raise ValueError('请先选中一个单元格或一个连续的矩形区域。')

    def _src(self, view_row):
        if view_row < 0 or view_row >= self._view.rowCount():
            return -1
        return self._view.mapToSource(self._view.index(view_row, 0)).row()

    def source_row(self, view_row=None):
        """Resolve a displayed row (default: current cell) to the input row."""
        return self._src(self.currentIndex().row() if view_row is None else view_row)

    def _original(self):
        return self._view.sortColumn() == -1 and not self._view.query

    def _select(self, top, left, bottom, right):
        if not self.model().rowCount():
            return
        top = max(0, min(top, self.model().rowCount()-1))
        bottom = max(top, min(bottom, self.model().rowCount()-1))
        first, last = self.model().index(top, left), self.model().index(bottom, right)
        self.setCurrentIndex(first)
        self.selectionModel().select(C.QItemSelection(first, last), C.QItemSelectionModel.ClearAndSelect)

    def copy(self):
        try:
            a, b, z, d = self._selection()
            for r in range(a,z+1):
                for c in range(b,min(d+1,self.inputs)):
                    _clean(self.mode,c,self.model().index(r,c).data(Qt.EditRole))
        except ValueError as e:
            return self._notice(str(e))
        data = '\r\n'.join('\t'.join(self.model().index(r, c).data(Qt.EditRole) for c in range(b, d+1))
                           for r in range(a, z+1))
        W.QApplication.clipboard().setText(data)
        return True

    def paste(self):
        try:
            return self.paste_text(W.QApplication.clipboard().text())
        except ValueError as e:
            self._notice(str(e))
            return False

    def paste_text(self, text, confirm=True):
        matrix = _clipboard(text)
        h, w = len(matrix), len(matrix[0])
        a, b, z, d = self._selection()
        if self.ck and h > 1:
            raise ValueError('CK 只能粘贴一行，处理组请粘贴到下方数据区。')
        if b+w > self.inputs or d >= self.inputs:
            raise ValueError('请只粘贴原始数据，不能覆盖计算列或超出本区列数。')
        if (z, d) != (a, b) and (z-a+1, d-b+1) != (h, w):
            raise ValueError('选择与剪贴板大小不同。请单击粘贴起点，或选同等大小的矩形。')
        if h > 1 and not self._original():
            raise ValueError('请先恢复录入顺序并清除筛选，再粘贴多行数据。')
        if a+h > self.limit:
            raise ValueError('超过当前数据区的 %d 行上限。' % self.limit)
        changes = {}
        occupied = 0
        for i, raw in enumerate(matrix):
            r = a+i if self._original() else self._src(a)
            for j, field in enumerate(raw):
                c = b+j
                try:
                    value = _clean(self.mode, c, field)
                except ValueError as exc:
                    raise ValueError('粘贴区域第 %d 行，第 %d 列。%s' % (i+1, j+1, exc)) from exc
                old = self._raw[r][c] if r < len(self._raw) else ''
                if old != value:
                    changes[r, c] = value
                    occupied += bool(old)
        if not changes:
            return False
        suspects = []
        if not self.ck and b == 0 and w < self.inputs and all(NUMBER.fullmatch(row[0].strip()) for row in matrix):
            suspects.append('首列均为数字，将作为化合物编号保留。')
        if self.mode in ('diameter', 'rates') and b == 1 and w <= 6:
            suspects.append('粘贴将从浓度列开始。若仅粘贴读数，请改从第三列开始。')
        if self.mode in ('diameter','rates') and b>0 and h>1:
            ids=list(dict.fromkeys(self._raw[i][0] for i in range(a,min(a+h,len(self._raw))) if self._raw[i][0]))
            if len(ids)>1:
                suspects.append('这次读数会跨越 %d 个不同编号（%s），请核对起始行和重复列。'%(len(ids),'、'.join(ids[:4])))
        if occupied:
            suspects.append('将替换或清空 %d 个已有数值。' % occupied)
        if confirm and suspects and not self._confirm('\n'.join(suspects)+'\n继续粘贴 %d 行 × %d 列？' % (h, w)):
            return False
        self._write(changes)
        if self._original():
            self._select(a, b, a+h-1, b+w-1)
        return True

    def clear_cells(self):
        self._write({(self._src(i.row()), i.column()): '' for i in self.selectedIndexes()
                     if i.column() < self.inputs})

    def fill_down(self):
        try:
            a, b, z, d = self._selection()
        except ValueError as exc:
            return self._notice(str(exc))
        if z == a or d >= self.inputs:
            return self._notice('请选择至少两行原始输入，首行为填充值。')
        self._write({(self._src(i), j): self._raw[self._src(a)][j]
                     for i in range(a+1, z+1) for j in range(b, d+1)})

    def insert_row(self):
        if self.ck:
            return self._notice('每种真菌只有一行 CK。')
        if not self._original():
            return self._notice('请先恢复录入顺序并清除筛选。')
        current = self.currentIndex()
        at = current.row() if current.isValid() else len(self.rows())
        rows = self._raw[:at]+(self._empty,)+self._raw[at:]
        if len(rows) > self.limit and any(rows[-1]):
            return self._notice('已到当前表的行数上限。')
        self._commit(rows[:self.limit])
        self._select(at, 0, at, 0)


    def set_filter(self, text):
        self._view.query = '' if self.ck else _string(text).casefold()
        self._view.invalidateFilter()
        self._regroup()

    def _regroup(self):
        # Alternate by first occurrence in the current projection. Repeated
        # IDs elsewhere retain the same color even when sorted by a number.
        groups = {}
        for r in range(self._view.rowCount()):
            code = self._raw[self._src(r)][0]
            if code and code not in groups:
                groups[code] = len(groups) % 2
        self._groups = groups
        self.viewport().update()

    def sort_by(self, column, descending=False):
        if self.ck or column < -1 or column >= len(self.headers):
            return
        order = Qt.DescendingOrder if descending else Qt.AscendingOrder
        self._view.sort(column, order)
        if column >= 0:
            self.horizontalHeader().setSortIndicator(column, order)
        self.horizontalHeader().setSortIndicatorShown(column >= 0)
        self._regroup()

    def _ask_filter(self):
        value, ok = W.QInputDialog.getText(self, '按编号筛选', '编号中含有以下内容', text=self._view.query)
        if ok:
            self.set_filter(value)

    def _reset_order(self):
        self.set_filter('')
        self.sort_by(-1)

    def _menu_sort(self, menu, column):
        menu.addAction('按此列升序', lambda: self.sort_by(column))
        menu.addAction('按此列降序', lambda: self.sort_by(column, True))
        menu.addAction('按编号筛选…', self._ask_filter)
        menu.addAction('清除筛选并恢复录入顺序', self._reset_order).setEnabled(not self._original())

    def _header_menu(self, point):
        column = self.horizontalHeader().logicalIndexAt(point)
        if self.ck or column < 0:
            return
        menu = W.QMenu(self)
        self._menu_sort(menu, column)
        menu.exec_(self.horizontalHeader().mapToGlobal(point))
        menu.deleteLater()

    def _card(self, index):
        if index.isValid() and not self.ck:
            value = index.sibling(index.row(), 0).data()
            if value:
                self.compound.emit(value)

    def contextMenuEvent(self, event):
        index = self.indexAt(event.pos())
        if index.isValid() and not self.selectionModel().isSelected(index):
            self.setCurrentIndex(index)
        menu = W.QMenu(self)
        menu.addAction('复制\tCtrl+C', self.copy)
        menu.addAction('粘贴数值\tCtrl+V', self.paste)
        menu.addAction('清空输入\tDel', self.clear_cells)
        if not self.ck:
            menu.addAction('向下填充\tCtrl+D', self.fill_down)
            menu.addSeparator()
            menu.addAction('在上方插入一行', self.insert_row)
            menu.addAction('删除所选行', self.delete_rows)
            if index.isValid():
                menu.addAction('查看编号结构\tF4', lambda: self._card(index))
                menu.addSeparator()
                self._menu_sort(menu, index.column())
        menu.addSeparator()
        menu.addAction('撤销\tCtrl+Z', self.undo).setEnabled(bool(self._past))
        menu.addAction('恢复\tCtrl+Y', self.redo).setEnabled(bool(self._future))
        menu.exec_(event.globalPos())
        menu.deleteLater()

    def mousePressEvent(self, event):
        index = self.indexAt(event.pos())
        if (not self.ck and index.isValid() and event.button() == Qt.LeftButton
                and event.modifiers() & Qt.ControlModifier and index.column() == 0):
            self._card(index)
            return
        super().mousePressEvent(event)

    def _advance(self, event):
        cur = self.currentIndex()
        if not cur.isValid():
            return
        r, c = cur.row(), cur.column()
        step = -1 if (event.key() == Qt.Key_Backtab or event.modifiers() & Qt.ShiftModifier) else 1
        if event.key() in (Qt.Key_Return, Qt.Key_Enter) and not self.ck:
            r += step
            c = min(c, self.inputs-1)
        else:
            visible=[j for j in range(self.inputs) if not self.isColumnHidden(j)]
            if not visible:return
            following=[j for j in visible if (j-c)*step>0]
            if following:c=following[0] if step>0 else following[-1]
            else:r,c=r+step,visible[0] if step>0 else visible[-1]
        if r >= self.model().rowCount() and self._original() and not self.ck and r < self.limit:
            self._source.beginInsertRows(C.QModelIndex(), r, r)
            self._raw += (self._empty,)
            self._source.endInsertRows()
        if 0 <= r < self.model().rowCount():
            self.setCurrentIndex(self.model().index(r, c))
        else:
            self.focusNextPrevChild(step > 0)

    def keyPressEvent(self, event):
        key = event.key()
        ctrl = event.modifiers() & Qt.ControlModifier
        if event.matches(G.QKeySequence.Copy):
            self.copy()
        elif event.matches(G.QKeySequence.Paste):
            self.paste()
        elif event.matches(G.QKeySequence.Cut):
            if self.copy():
                self.clear_cells()
        elif event.matches(G.QKeySequence.Undo):
            self.undo()
        elif event.matches(G.QKeySequence.Redo) or (ctrl and key == Qt.Key_Y):
            self.redo()
        elif ctrl and key == Qt.Key_D:
            self.fill_down()
        elif ctrl and key == Qt.Key_F and not self.ck:
            self._ask_filter()
        elif key in (Qt.Key_Delete, Qt.Key_Backspace):
            self.clear_cells()
        elif key in (Qt.Key_Return, Qt.Key_Enter, Qt.Key_Tab, Qt.Key_Backtab):
            self._advance(event)
        elif key == Qt.Key_F4:
            self._card(self.currentIndex())
        elif key == Qt.Key_Escape and not self._original():
            self._reset_order()
        else:
            super().keyPressEvent(event)

    def delete_rows(self):
        if self.ck:
            return self._notice('不能删除 CK 行，可选中读数后清空。')
        picked = {self._src(i.row()) for i in self.selectedIndexes()}
        if not picked:
            return
        at = min(i.row() for i in self.selectedIndexes())
        kept = tuple(row for r, row in enumerate(self._raw) if r not in picked)
        self._commit(kept+(self._empty,)*max(0, 8-len(kept)))
        self._select(at, 0, at, 0)
