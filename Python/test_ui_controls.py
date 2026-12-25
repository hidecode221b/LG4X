"""Headless checks of three interface details (LG4X 1.04):

1. Step 3 'Clear all peaks' deletes every peak in one step, and one undo brings them back.
2. A click anywhere on a row of the spectra list selects that spectrum (not only on its name).
3. The mouse wheel over a closed drop-down list (peak shape, background, ...) changes nothing.

Run:  python test_ui_controls.py   (uses Qt's offscreen platform; no display needed)"""
import os
import sys
import warnings

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from PyQt5 import QtCore, QtGui, QtTest, QtWidgets

app = QtWidgets.QApplication(sys.argv)
from lg4x.ui.mainwindow import MainWindow
from lg4x.ui.widgets import Combo

QtWidgets.QMessageBox.question = staticmethod(lambda *a, **k: QtWidgets.QMessageBox.Yes)
QtWidgets.QMessageBox.warning = staticmethod(lambda *a, **k: None)
QtWidgets.QMessageBox.information = staticmethod(lambda *a, **k: None)
ok_all = True


def check(name, cond, detail=''):
    global ok_all
    ok_all &= bool(cond)
    print(('  ok   ' if cond else '  FAIL ') + name + (f'  ({detail})' if detail else ''))


def settle():
    for _ in range(5):
        app.processEvents()
    app.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)    # really remove deleted peak cards


def wheel(widget, steps=-3):
    """Send a real wheel event to the widget, as the mouse would."""
    pos = QtCore.QPointF(widget.width() / 2, widget.height() / 2)
    ev = QtGui.QWheelEvent(pos, widget.mapToGlobal(pos.toPoint()), QtCore.QPoint(0, 0),
                           QtCore.QPoint(0, 120 * steps), QtCore.Qt.NoButton, QtCore.Qt.NoModifier,
                           QtCore.Qt.NoScrollPhase, False)
    app.sendEvent(widget, ev)
    settle()


def real_click(parent, pt):
    """Click like a real mouse: the event goes to the deepest widget under the pointer first."""
    target = parent.childAt(pt) or parent
    QtTest.QTest.mouseClick(target, QtCore.Qt.LeftButton, QtCore.Qt.NoModifier, target.mapFrom(parent, pt))


w = MainWindow(remember=False, screen=QtCore.QRect(0, 0, 1600, 1000))
w.show()
w.load_examples()
settle()

# ---------------------------------------------------------------- 1  clear all peaks
print('Clear all peaks')
w.list.setCurrentRow(0)
settle()
if not w.sp.spec.peaks:
    w.suggest_peaks()
    settle()
n = len(w.sp.spec.peaks)
btn = w.inspector.b_clear_peaks
check('button shown when there are peaks', n > 0 and btn.isVisible(), f'{n} peaks')
check('menu action enabled', w.a_clear_peaks.isEnabled())
btn.click()
settle()
check('all peaks deleted', len(w.sp.spec.peaks) == 0)
check('peak cards removed', len(w.inspector.cards) == 0)
check('button hidden with no peaks', not btn.isVisible())
check('menu action disabled', not w.a_clear_peaks.isEnabled())
check('background kept', w.sp.spec.background.kind != '')
w.undo()
settle()
check('one undo brings every peak back', len(w.sp.spec.peaks) == n, f'{len(w.sp.spec.peaks)} of {n}')

# ---------------------------------------------------------------- 2  click anywhere on a row
print('Spectra list')
vp = w.list.viewport()
for row in (2, 3, 1):
    rect = w.list.visualItemRect(w.list.item(row))
    for where, pt in (('right edge', QtCore.QPoint(rect.right() - 4, rect.center().y())),
                      ('second line', QtCore.QPoint(rect.left() + 30, rect.bottom() - 5)),
                      ('state label', QtCore.QPoint(rect.right() - 25, rect.top() + 10)),
                      ('name', QtCore.QPoint(rect.left() + 20, rect.top() + 12)),
                      ('gap between lines', QtCore.QPoint(rect.center().x(), rect.center().y()))):
        w.list.setCurrentRow(0)
        settle()
        real_click(vp, pt)
        settle()
        check(f'row {row}: click on {where} selects it', w.list.currentRow() == row and w.cur == row,
              f'current {w.list.currentRow()}')
row_w = w.list.itemWidget(w.list.item(1))
check('row text is not selectable (clicks pass through)',
      row_w.testAttribute(QtCore.Qt.WA_TransparentForMouseEvents))
check('tooltip kept on the list item', bool(w.list.item(1).toolTip()))

# ---------------------------------------------------------------- 3  no wheel on drop-down lists
print('Drop-down lists ignore the wheel')
w.list.setCurrentRow(0)
settle()
if not w.sp.spec.peaks:
    w.suggest_peaks()
    settle()
card = next(iter(w.inspector.cards.values()))
uid = next(iter(w.inspector.cards.keys()))
shape_before = w.sp.spec.peak(uid).shape
idx = card.shape.currentIndex()
wheel(card.shape, -3)
wheel(card.shape, +3)
check('peak shape unchanged by the wheel', card.shape.currentIndex() == idx and
      w.sp.spec.peak(uid).shape == shape_before, shape_before)
card.shape.setFocus()
settle()
wheel(card.shape, -3)
check('unchanged by the wheel even when focused', w.sp.spec.peak(uid).shape == shape_before)
bg_before = w.sp.spec.background.kind
wheel(w.inspector.bg, -3)
check('background type unchanged by the wheel', w.sp.spec.background.kind == bg_before, bg_before)
plain = [c for c in w.findChildren(QtWidgets.QComboBox) if not isinstance(c, Combo)]
check('every drop-down list in the window ignores the wheel', not plain,
      ', '.join(c.objectName() or type(c).__name__ for c in plain))
# the choice still changes by a click on an entry
target = (idx + 1) % card.shape.count()
card.shape.showPopup()
settle()
view = card.shape.view()
QtTest.QTest.mouseClick(view.viewport(), QtCore.Qt.LeftButton, QtCore.Qt.NoModifier,
                        view.visualRect(card.shape.model().index(target, 0)).center())
settle()
card = w.inspector.cards[uid]
check('a click on an entry still changes the shape', w.sp.spec.peak(uid).shape != shape_before,
      f'{shape_before} -> {w.sp.spec.peak(uid).shape}')

print('\nALL PASSED' if ok_all else '\nSOME CHECKS FAILED')
sys.exit(0 if ok_all else 1)
