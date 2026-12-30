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

# the exponential Gaussian on a peak card
w.set_peak_shape(uid, 'emg')
settle()
card = w.inspector.cards[uid]
check('exponential Gaussian offered and shows a tail length field',
      card.extra_lab.text() == 'Tail length' and card.extra.isVisibleTo(card) and w.sp.spec.peak(uid).shape == 'emg')
w.fit()
settle()
check('exponential Gaussian fits in the window', w.sp.result is not None and w.sp.result.fitted,
      f"tail {w.sp.spec.peak(uid).tail.value:.3f} eV")

# ---------------------------------------------------------------- 4  new peaks follow the first peak
print('New peaks follow the first peak')
w.list.setCurrentRow(0)
settle()
w.clear_peaks()
settle()
ins = w.inspector
check('option on by default, tick box shown and ticked', w.sp.spec.options.link_first and ins.c_first.isChecked()
      and ins.c_first.isVisibleTo(ins))
a = w.add_peak(284.8, 0)
b = w.add_peak(286.4, 0)
c = w.add_peak(288.8, 0)
settle()
s = w.sp.spec
check('first peak follows nothing', s.peak(a.uid).link_to is None)
check('later peaks: same FWHM (ratio 1) and their distance to the first',
      all(s.peak(u).link_to == a.uid and s.peak(u).link_width.value == 1.0 and s.peak(u).link_area is None for u in (b.uid, c.uid))
      and abs(s.peak(b.uid).link_shift.value - 1.6) < 1e-6 and abs(s.peak(c.uid).link_shift.value - 4.0) < 1e-6)
check('links are exact under the default rules', s.rule('split').mode == 'hold' and s.rule('wratio').mode == 'hold')
w.fit()
settle()
r = w.sp.result
fw = [p.fwhm for p in r.peaks]
check('fit: one common width, distances kept, first position and width fitted',
      max(fw) - min(fw) < 1e-6 and abs((r.peaks[1].center - r.peaks[0].center) - 1.6) < 1e-6 and
      abs((r.peaks[2].center - r.peaks[0].center) - 4.0) < 1e-6 and r.spec.peak(a.uid).fwhm.stderr is not None,
      f'FWHM {fw[0]:.3f} eV, positions {r.peaks[0].center:.2f}, {r.peaks[1].center:.2f}, {r.peaks[2].center:.2f}')
check('areas stay free', len({round(p.area) for p in r.peaks}) == 3)
w.remove_peak(a.uid)
settle()
s = w.sp.spec
check('deleting the first peak: the next one becomes first and the other follows it',
      s.peak(b.uid).link_to is None and s.peak(c.uid).link_to == b.uid and abs(s.peak(c.uid).link_shift.value - 2.4) < 1e-6)
w.undo()
settle()
ins.c_first.setChecked(False)
settle()
s = w.sp.spec
check('unticking removes these links and switches the option off', not s.options.link_first and
      all(p.link_to is None for p in s.peaks))
w.add_peak(290.0, 0)
settle()
check('with the option off a new peak is free', w.sp.spec.peaks[-1].link_to is None)
ins.c_first.setChecked(True)
settle()
check('ticking again links every free peak to the first', all(p.link_to == w.sp.spec.peaks[0].uid for p in w.sp.spec.peaks[1:]))
w.undo(); w.undo()
settle()
check('the tick box is one undo step', not w.sp.spec.options.link_first and not ins.c_first.isChecked())
# a doublet partner keeps its own link (area ratio, splitting) to its main line
w.list.setCurrentRow(2)
settle()
w.clear_peaks()
w.sp.spec.options.link_first = True
w.add_state('Ag metal', 368.2)
w.add_state('Ag oxide', 367.6)
settle()
s = w.sp.spec
m1, p1, m2, p2 = s.peaks
check('doublet: partners link to their own main line; the second main line follows the first',
      p1.link_to == m1.uid and p1.link_area is not None and p2.link_to == m2.uid and p2.link_area is not None
      and m2.link_to == m1.uid and m2.link_area is None, f'{len(s.peaks)} peaks')
# projects saved before 1.06 have no such option: it loads switched on, without touching their peaks
from lg4x.model import FitSpec
d = s.to_dict()
d['options'].pop('link_first')
for pk in d['peaks']:
    pk.update(link_to=None, link_shift=None, link_width=None, link_area=None)
old = FitSpec.from_dict(d)
check('older projects load with the option on and their peaks unchanged',
      old.options.link_first and all(p.link_to is None for p in old.peaks))

print('\nALL PASSED' if ok_all else '\nSOME CHECKS FAILED')
sys.exit(0 if ok_all else 1)
