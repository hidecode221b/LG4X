"""Headless checks of three interface details (LG4X 1.04):

1. Step 3 'Clear all peaks' deletes every peak in one step, and one undo brings them back.
2. A click anywhere on a row of the spectra list selects that spectrum (not only on its name).
3. The mouse wheel over a closed drop-down list (peak shape, background, ...) changes nothing.

Run:  python test_ui_controls.py   (uses Qt's offscreen platform; no display needed)"""
import os
import sys
import warnings

import numpy as np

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
# 'Add all partners' also gives partners to main lines that follow the first peak
w.clear_peaks()
a = w.add_peak(368.2, 0)
b = w.add_peak(367.6, 0)
w.add_all_partners()
settle()
s = w.sp.spec
check('Add all partners works on lines that follow the first peak', len(s.peaks) == 4 and
      sum(s.is_partner(p) for p in s.peaks) == 2 and s.peak(b.uid).link_to == a.uid, f'{len(s.peaks)} peaks')
w.fit()
settle()
fw = [p.fwhm for p in w.sp.result.peaks]
check('Ag 3d: all four widths are the first peak\'s', max(fw) - min(fw) < 1e-3, ', '.join(f'{v:.3f}' for v in fw))
# Cr 2p-like line (broader 2p1/2): partners get a fitted width ratio shared by all of them
from lg4x import library as _lib
from lg4x.model import Spectrum as _Sp, FitSpec as _FS
xs = np.round(np.arange(600.0, 570.0, -0.1), 3)
_pk = lambda c, h, f: h * np.exp(-4 * np.log(2) * ((xs - c) / f) ** 2)
ys = 2000 + _pk(576.6, 9000, 2.0) + _pk(585.9, 9000 * 0.5 * 2.0 / 2.6, 2.6) + _pk(574.4, 4000, 2.0) + \
    _pk(583.7, 4000 * 0.5 * 2.0 / 2.6, 2.6)          # 2p1/2 : 2p3/2 areas 1 : 2
w.spectra.append(_Sp('Cr 2p test', xs, np.random.default_rng(3).poisson(ys).astype(float), hv=1486.6,
                     spec=_FS(line='Cr 2p')))
w.cur = len(w.spectra) - 1
w.refresh()
settle()
w.sp.spec.options.link_first = True
check('Cr 2p: library keeps a separate 2p1/2 width', not _lib.partner_width_linked(_lib.line('Cr 2p')))
w.add_state('Cr2O3', 576.6)
w.add_state('Cr metal', 574.4)
settle()
s = w.sp.spec
parts = [p for p in s.peaks if s.is_partner(p)]
check('Cr 2p: both 2p1/2 partners get a fitted width ratio (0.8-2.0) to their main line',
      len(parts) == 2 and all(p.link_width is not None and p.link_width.mode == 'range' for p in parts))
w.fit()
settle()
r = w.sp.result
fw = {p.label: p.fwhm for p in r.peaks}
m = [v for k, v in fw.items() if '3/2' in k]
q = [v for k, v in fw.items() if '1/2' in k]
check('Cr 2p fit: one 2p3/2 width, one broader 2p1/2 width shared by both partners',
      len(m) == 2 and len(q) == 2 and max(m) - min(m) < 1e-3 and max(q) - min(q) < 1e-3 and q[0] > m[0] * 1.1 and abs(m[0] - 2.0) < 0.1 and abs(q[0] - 2.6) < 0.15,
      f'2p3/2 {m[0]:.2f} eV, 2p1/2 {q[0]:.2f} eV (truth 2.0 / 2.6)')
w.list.setCurrentRow(2)
settle()

# projects saved before 1.06 have no such option: it loads switched on, without touching their peaks
from lg4x.model import FitSpec
d = s.to_dict()
d['options'].pop('link_first')
for pk in d['peaks']:
    pk.update(link_to=None, link_shift=None, link_width=None, link_area=None)
old = FitSpec.from_dict(d)
check('older projects load with the option on and their peaks unchanged',
      old.options.link_first and all(p.link_to is None for p in old.peaks))

# ---------------------------------------------------------------- 5  photon energy asked once for KE imports
print('Kinetic-energy import asks for the photon energy once')
import tempfile, openpyxl
from lg4x.ui import dialogs
t = tempfile.mkdtemp()
fn = os.path.join(t, 'Cr_XPS_PE700eV.xlsx')
wb = openpyxl.Workbook()
first = True
for sheet, be0 in (('C1s', 284.8), ('O1s', 530.5)):
    ws = wb.active if first else wb.create_sheet(sheet)
    ws.title, first = sheet, False
    ws.cell(1, 8, 'Acquisition Parameters :'); ws.cell(3, 8, 'Parameter')
    ws.cell(4, 8, 'Total acquisition time'); ws.cell(4, 9, '2 mins 0.5 secs')
    ws.cell(15, 1, 'Kinetic Energy (E)'); ws.cell(16, 1, 'eV'); ws.cell(16, 3, 'Counts / s')
    ke = np.round(np.arange(696 - be0 - 12, 696 - be0 + 12.0001, 0.1), 3)        # hv 700, work function 4
    for i, k in enumerate(ke):
        ws.cell(17 + i, 1, float(k))
        ws.cell(17 + i, 3, float(5000 + 20000 * np.exp(-0.5 * ((696 - k - be0) / 0.6) ** 2)))
wb.save(fn)
asked = []
_exec = dialogs.PhotonEnergyDialog.exec_
dialogs.PhotonEnergyDialog.exec_ = lambda self: asked.append(self.values()) or 1
n0 = len(w.spectra)
w.open_files([fn])
settle()
dialogs.PhotonEnergyDialog.exec_ = _exec
new = w.spectra[n0:]
check('work function suggested as 4 eV (the default for kinetic-energy data)', len(asked) == 1 and asked[0][1] == 4.0)
check('asked once for both spectra, suggested 700 eV from the file name', len(asked) == 1 and asked[0][0] == 700.0, str(asked))
check('both shown in binding energy (BE = 700 − KE − 4), core levels recognised',
      all(s.hv == 700.0 and s.wf == 4.0 and s.is_be() and abs(s.xc()[0] - (700 - s.x[0] - 4)) < 1e-9 for s in new) and [s.spec.line for s in new] == ['C 1s', 'O 1s'])
w.cur = n0
w.list.setCurrentRow(n0)
settle()
w.sp.spec.options.link_first = False
w.add_peak(284.8, 0)
w.fit()
settle()
check('count rates are weighted with the counting time from the sheet',
      w.sp.result.stats['weighting'] == 'poisson' and abs(w.sp.result.stats['count_time'] - 120.5 / len(w.sp.x)) < 1e-9)

# ---------------------------------------------------------------- 6  Fermi edge: two polynomials; fit progress
print('Fermi edge with two polynomials; progress while fitting')
names = [sp.name for sp in w.spectra]
w.list.setCurrentRow(names.index('Example: Fermi edge'))
w.refresh()
settle()
ins = w.inspector
check('Fermi edge: occupied-side choice and the EX3ms button are shown', not ins.dos.isHidden() and
      not ins.b_two_poly.isHidden() and ins.dos.currentData() == 0)
ins.b_two_poly.click()
settle()
bg = w.sp.spec.background
check('"Two polynomials" sets a linear density slope and a linear polynomial baseline',
      bg.dos_degree == 1 and bg.use_spline() and bg.spline_kind == 'poly' and bg.spline_degree == 1 and
      ins.dos.currentData() == 1 and 'd1' in bg.variables() and ins.b_two_poly.isHidden(), ins.fermi_text.text())
ins.dos.setCurrentIndex(ins.dos.findData(2))
ins.dos.activated.emit(ins.dos.currentIndex())
settle()
check('occupied side: quadratic adds d2', w.sp.spec.background.dos_degree == 2 and 'd2' in w.sp.spec.background.variables())
seen = {}
_orig = w._progress_cb


def spy_cb(name, index=None):
    cb = _orig(name, index)

    def inner(stage, n, chi):
        seen.setdefault('bar', w.fit_bar.isVisible())
        seen.setdefault('stop', w.b_stop.isVisible())
        seen.setdefault('locked', not w.centralWidget().isEnabled())
        w._prog['last'] = 0.0                     # force a status update on every call in the test
        out = cb(stage, n, chi)
        seen['msg'] = w.statusBar().currentMessage()
        return out
    return inner


w._progress_cb = spy_cb
w.fit()
settle()
check('while fitting: progress bar, Stop button, rest of the window locked', seen.get('bar') and seen.get('stop') and
      seen.get('locked'), str({k: v for k, v in seen.items() if k != 'msg'}))
check('status bar shows the stage, evaluations, reduced χ² and time', 'Fitting Example: Fermi edge' in seen.get('msg', '')
      and 'evaluations' in seen.get('msg', '') and 'reduced χ²' in seen.get('msg', ''), seen.get('msg', ''))
check('after the fit: bar and Stop hidden, window unlocked, evaluations and time reported',
      not w.fit_bar.isVisible() and not w.b_stop.isVisible() and w.centralWidget().isEnabled() and
      'evaluations' in w.statusBar().currentMessage(), w.statusBar().currentMessage())
r_before = w.sp.result
spec_before = w.sp.spec.to_dict()
w.sp.spec.background.params.pop('gw', None)


def stop_cb(name, index=None):
    def inner(stage, n, chi):
        if n > 3:
            w.stop_fit()
        return w._stop_requested
    return inner


w._progress_cb = stop_cb
w.fit()
settle()
w._progress_cb = _orig
check('Stop ends the fit and keeps the previous result', w.sp.result is r_before and 'stopped' in
      w.statusBar().currentMessage() and w.centralWidget().isEnabled() and not w.fit_bar.isVisible(),
      w.statusBar().currentMessage())

# ---------------------------------------------------------------- 7  composition: factors at the photon energy
print('Composition with factors at the photon energy')
import copy
from lg4x.ui.dialogs import CompositionDialog
w.close_all()
w.load_examples()
settle()
for i in (0, 1):
    w.list.setCurrentRow(i)
    settle()
    w.sp.spec.options.link_first = False
    w.suggest_peaks()
    w.fit()
    settle()
two = w.spectra[:2]
dlg = CompositionDialog(two, w)
al = [q.rsf for q in dlg.rows()]
check('Al Kα spectra: Scofield factors unchanged', al == [q.rsf_al for q in dlg.rows()] and dlg.warn.isHidden())
for sp in two:
    sp.hv = 700.0
dlg = CompositionDialog(two, w)
new = [q.rsf for q in dlg.rows()]
check('700 eV: factors rescaled and explained, photon energy shown', new[0] > 5 * al[0] and new[1] > 5 * al[1] and
      dlg.table.item(0, 6).text() == '700 eV' and 'σ ratio' in dlg.table.item(0, 4).toolTip(), f'{al} -> {new}')
dlg.correct.setCurrentIndex(1)
check('choice "Al Kα values" restores them and is kept for the report', [q.rsf for q in dlg.rows()] == al and not w.rsf_correct)
dlg.correct.setCurrentIndex(0)
two[0].hv = 250.0
dlg.refresh()
check('below the threshold: "no factor" and the reason', dlg.table.item(0, 2).text() == 'no factor' and
      'cannot be excited' in dlg.warn.text(), dlg.warn.text())
two[0].hv = 650.0
dlg.refresh()
check('different photon energies: warning about the photon flux', 'photon flux' in dlg.warn.text())
two[0].hv = 700.0
dlg.refresh()
dlg.show()
settle()
if os.environ.get('LG4X_SHOT'):
    dlg.grab().save(os.environ['LG4X_SHOT'])
dlg.close()
from lg4x import quant, report
html = open(report.html_report(two, os.path.join(tempfile.mkdtemp(), 'r.html'), quant.quantify(two)), encoding='utf-8').read()
check('report: photon energy, both factors and the reference', 'Factor used' in html and '>700<' in html and 'Yeh' in html)

# ---------------------------------------------------------------- 8  polarisation and analyser angle
print('Angular correction settings')
from lg4x.crosssection import Geometry
from lg4x.ui import dialogs as dg
g = dg.GeometryDialog(w.geometry_beta, w)
check('off by default, fields locked, neutral angle', not g.on.isChecked() and not g.te.isEnabled() and
      abs(g.geometry_values().weight(2) - 1) < 1e-12)
g.on.setChecked(True)
check('fully polarised: only the polarisation angle counts', g.te.isEnabled() and not g.tk.isEnabled())
g.pol.setValue(50)
g.te.setValue(10)
g.tk.setValue(10)
check('impossible angles: explained and OK blocked', 'perpendicular' in g.preview.text() and
      not g.bb.button(QtWidgets.QDialogButtonBox.Ok).isEnabled())
g.pol.setValue(100)
g.te.setValue(30)
check('live preview of the angular factor', '2.25 for β = 2' in g.preview.text(), g.preview.text())
g.show()
settle()
if os.environ.get('LG4X_SHOT'):
    g.grab().save(os.environ['LG4X_SHOT'].replace('.png', '_geo.png'))
values = g.geometry_values()
_exec = dg.GeometryDialog.exec_
import lg4x.ui.actions_fit as af
af.GeometryDialog.exec_ = lambda self: self.on.setChecked(True) or self.te.setValue(30) or 1
dlg = CompositionDialog(two, w)
before = [q.rsf for q in dlg.rows()]
dlg.b_geo.click()
settle()
af.GeometryDialog.exec_ = _exec
check('set from Composition: factors change, setting shown and kept in the window', w.geometry_beta.enabled and
      abs(dlg.rows()[0].rsf / before[0] - 2.25) < 1e-9 and '30° to the analyser' in dlg.geo_text.text() and
      'angular' in dlg.table.item(0, 4).toolTip(), dlg.geo_text.text())
dlg.correct.setCurrentIndex(1)
check('Al Kα values as tabulated: no angular correction either', dlg.rows()[0].rsf == dlg.rows()[0].rsf_al and
      'not corrected' in dlg.geo_text.text() and not dlg.b_geo.isEnabled())
dlg.correct.setCurrentIndex(0)
dlg.show()
settle()
if os.environ.get('LG4X_SHOT'):
    dlg.grab().save(os.environ['LG4X_SHOT'])
dlg.close()
# remembered between sessions
store = {}


class FakeSettings:
    def value(self, k, d=None):
        return store.get(k, d)

    def setValue(self, k, v):
        store[k] = v


_s = w._settings
w._settings = FakeSettings
w.geometry_beta = Geometry(True, 0.9, 80.0, 45.0, 12.0)
w._save_geometry()
w.geometry_beta = Geometry()
w._load_geometry(FakeSettings())
w._settings = _s
check('the setting survives a restart', w.geometry_beta == Geometry(True, 0.9, 80.0, 45.0, 12.0))
w.geometry_beta = Geometry()

print('\nALL PASSED' if ok_all else '\nSOME CHECKS FAILED')
sys.exit(0 if ok_all else 1)
