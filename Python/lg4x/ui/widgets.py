"""Small reusable controls."""
from PyQt5 import QtCore, QtGui, QtWidgets


def restyle(w):
    """Re-evaluate the stylesheet after a dynamic property changed."""
    w.style().unpolish(w)
    w.style().polish(w)
    w.update()


class NumberEdit(QtWidgets.QDoubleSpinBox):
    """A number field: no spin arrows, ignores the mouse wheel unless focused, reports only committed edits."""
    committed = QtCore.pyqtSignal(float)

    def __init__(self, decimals=2, lo=-1e9, hi=1e9, step=0.1, suffix='', width=78, parent=None):
        super().__init__(parent)
        self.setButtonSymbols(QtWidgets.QAbstractSpinBox.NoButtons)
        self.setDecimals(decimals)
        self.setRange(lo, hi)
        self.setSingleStep(step)
        self.setKeyboardTracking(False)
        self.setAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
        self.setFocusPolicy(QtCore.Qt.StrongFocus)
        if suffix:
            self.setSuffix(' ' + suffix)
        # wide enough for the largest sensible number in the current font, on any platform
        sample = '0000.' + '0' * decimals + ((' ' + suffix) if suffix else '')
        self.setFixedWidth(self.fontMetrics().horizontalAdvance(sample) + 26)
        self._quiet = False
        self.valueChanged.connect(lambda v: None if self._quiet else self.committed.emit(v))

    def show_value(self, v):
        """Set without reporting an edit."""
        self._quiet = True
        try:
            self.setValue(float(v))
        finally:
            self._quiet = False

    def wheelEvent(self, e):
        if self.hasFocus():
            super().wheelEvent(e)
        else:
            e.ignore()


class Combo(QtWidgets.QComboBox):
    """A drop-down list that changes only by a click or the keyboard, never by the mouse wheel.

    Scrolling over a closed list passes the wheel on, so the panel behind it scrolls instead of the
    choice changing by accident.  The open list still scrolls as usual."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setFocusPolicy(QtCore.Qt.StrongFocus)

    def wheelEvent(self, e):
        e.ignore()


class SpinBox(QtWidgets.QSpinBox):
    """A whole-number field that ignores the mouse wheel unless it has the keyboard focus."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setFocusPolicy(QtCore.Qt.StrongFocus)

    def wheelEvent(self, e):
        if self.hasFocus():
            super().wheelEvent(e)
        else:
            e.ignore()


class HoldButton(QtWidgets.QToolButton):
    """Checked = the value is held (not fitted)."""

    def __init__(self, what='value', parent=None):
        super().__init__(parent)
        self.setObjectName('hold')
        self.setCheckable(True)
        self.setText('Hold')
        self.setCursor(QtCore.Qt.PointingHandCursor)
        self.setToolTip(f'Hold this {what} at the typed number during the fit.\nUnticked: the fit adjusts it.')
        self.toggled.connect(lambda on: self.setText('Held' if on else 'Hold'))

    def show_state(self, held):
        self.blockSignals(True)
        self.setChecked(bool(held))
        self.setText('Held' if held else 'Hold')
        self.blockSignals(False)


class Section(QtWidgets.QFrame):
    """A numbered step of the workflow."""

    def __init__(self, number, title, parent=None):
        super().__init__(parent)
        self.setObjectName('section')
        outer = QtWidgets.QVBoxLayout(self)
        outer.setContentsMargins(14, 12, 14, 14)
        outer.setSpacing(9)
        head = QtWidgets.QHBoxLayout()
        head.setSpacing(9)
        self.num = QtWidgets.QLabel('' if number is None else str(number))
        self.num.setObjectName('stepNumber')
        self.num.setAlignment(QtCore.Qt.AlignCenter)
        self.num.setVisible(number is not None)        # sections outside the numbered workflow have no badge
        self.title = QtWidgets.QLabel(title)
        self.title.setObjectName('sectionTitle')
        head.addWidget(self.num)
        head.addWidget(self.title)
        head.addStretch(1)
        self.head = head
        outer.addLayout(head)
        self.body = QtWidgets.QVBoxLayout()
        self.body.setSpacing(8)
        outer.addLayout(self.body)

    def set_done(self, done):
        if self.num.property('done') != bool(done):
            self.num.setProperty('done', bool(done))
            restyle(self.num)


def compact(combo, chars=10):
    """Let a combo box shrink below its longest entry."""
    combo.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
    combo.setMinimumContentsLength(chars)
    combo.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Fixed)
    return combo


def muted(text='', wrap=True):
    lab = QtWidgets.QLabel(text)
    lab.setProperty('muted', True)
    lab.setWordWrap(wrap)
    if wrap:
        lab.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        lab.setMinimumWidth(60)
    lab.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
    return lab


def hline():
    f = QtWidgets.QFrame()
    f.setObjectName('hline')
    return f


def link_button(text, slot=None):
    b = QtWidgets.QPushButton(text)
    b.setObjectName('link')
    b.setCursor(QtCore.Qt.PointingHandCursor)
    b.setFlat(True)
    if slot:
        b.clicked.connect(slot)
    return b


class Swatch(QtWidgets.QWidget):
    def __init__(self, color='#888', parent=None):
        super().__init__(parent)
        self._c = QtGui.QColor(color)
        self.setFixedSize(12, 22)

    def set_color(self, color):
        self._c = QtGui.QColor(color)
        self.update()

    def paintEvent(self, e):
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        p.setPen(QtCore.Qt.NoPen)
        p.setBrush(self._c)
        p.drawRoundedRect(QtCore.QRectF(1, 1, 8, 20), 3, 3)
