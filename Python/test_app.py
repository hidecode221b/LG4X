"""Headless test of the LG4X guided interface (since 1.00): drives the real window through a whole analysis.
Run:  python test_app.py   (uses Qt's offscreen platform; no display needed)"""
import os
import sys
import tempfile
import warnings

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from PyQt5 import QtCore, QtWidgets

app = QtWidgets.QApplication(sys.argv)
from lg4x import library, project
from lg4x.ui import theme
from lg4x.ui.mainwindow import MainWindow
from lg4x.ui.dialogs import CalibrateDialog, CompositionDialog, LinkDialog

boxes = []
QtWidgets.QMessageBox.warning = staticmethod(lambda *a, **k: boxes.append(('warn', a[2])))
QtWidgets.QMessageBox.information = staticmethod(lambda *a, **k: boxes.append(('info', a[2])))
QtWidgets.QMessageBox.question = staticmethod(lambda *a, **k: QtWidgets.QMessageBox.Yes)
ok_all = True
SHOTS = os.environ.get('LG4X_SHOTS')


def check(name, cond, detail=''):
    global ok_all
    ok_all &= bool(cond)
    print(f"[{'PASS' if cond else 'FAIL'}] {name} {detail}")


def settle():
    app.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
    app.processEvents()
    app.processEvents()


def shot(name):
    settle()
    if SHOTS:
        w.grab().save(os.path.join(SHOTS, name + '.png'))


w = MainWindow(remember=False, screen=QtCore.QRect(0, 0, 1920, 1080))
w.resize(1480, 900)
w.show()
settle()
check('starts empty with a guide', w.sp is None and 'Open a spectrum' in w.guide_text.text())
shot('01_empty')

# ---- examples, recognition
w.load_examples()
settle()
check('examples load; core level and background chosen', len(w.spectra) == 8 and w.sp.spec.line == 'C 1s' and
      w.sp.spec.background.kind == 'active_shirley')
check('guide asks for peaks', 'double-click' in w.guide_text.text().lower())
shot('02_loaded')
check('new peaks follow the first peak by default (tick box on)', all(sp.spec.options.link_first for sp in w.spectra) and
      w.inspector.c_first.isChecked())
# The checks below compare fits of independent peaks with known answers, so they switch the default off;
# test_ui_controls.py checks the default itself.
for _sp in w.spectra:
    _sp.spec.options.link_first = False

# ---- add peaks by double-click on the plot, at the three maxima
y = w.sp.y
x = w.sp.xc()
for c in (284.8, 286.4, 288.8):
    i = int(np.argmin(abs(x - c)))
    w.plot.press(x[i], y[i], double=True)
settle()
check('double-click adds peaks at the clicked positions', len(w.sp.spec.peaks) == 3 and
      all(abs(p.center.value - c) < 0.05 for p, c in zip(w.sp.spec.peaks, (284.8, 286.4, 288.8))))
res = {p.uid: p for p in w._shown.peaks}
p0 = w.sp.spec.peaks[0]
i0 = int(np.argmin(abs(x - 284.8)))
check('new peak reaches the clicked height', abs((w.plot._bg_at(284.8) + res[p0.uid].height) - y[i0]) < 0.03 * y[i0],
      f'{w.plot._bg_at(284.8) + res[p0.uid].height:.0f} vs data {y[i0]:.0f}')
shot('03_peaks_added')

# ---- drag a peak top, drag a width handle, drag a range edge; one undo step each
n_undo = len(w._undo[w.sp.uid])
top = next(h for h in w.plot._handles if h[0] == 'top' and h[1] == p0.uid)
w.plot.press(top[2], top[3])
for k in range(1, 6):
    w.plot.move(top[2] - 0.06 * k, top[3] * (1 - 0.02 * k))
w.plot.release(top[2] - 0.3, top[3] * 0.9)
settle()
check('dragging the top moves the peak and changes its height', abs(w.sp.spec.peak(p0.uid).center.value - (top[2] - 0.3)) < 1e-6
      and len(w._undo[w.sp.uid]) == n_undo + 1, f'centre {w.sp.spec.peak(p0.uid).center.value:.2f}, one undo step')
w.select_peak(p0.uid)
side = [h for h in w.plot._handles if h[0] == 'side' and h[1] == p0.uid][0]
f_before = {p.uid: p for p in w._shown.peaks}[p0.uid].fwhm
h_before = {p.uid: p for p in w._shown.peaks}[p0.uid].height
w.plot.press(side[2], side[3])
w.plot.move(side[2] - 0.2, side[3])
w.plot.release(side[2] - 0.2, side[3])
settle()
pr = {p.uid: p for p in w._shown.peaks}[p0.uid]
check('dragging a side handle changes the width and keeps the height', abs(pr.fwhm - (f_before + 0.4)) < 0.05 and
      abs(pr.height - h_before) < 0.02 * h_before, f'FWHM {f_before:.2f} -> {pr.fwhm:.2f}')
edge = next(h for h in w.plot._handles if h[0] == 'range' and h[1] == 'hi')
w.plot.press(edge[2], 1000.0)
w.plot.move(294.0, 1000.0)
w.plot.release(294.0, 1000.0)
settle()
check('dragging a range edge sets the fit range', abs(w.sp.spec.x1 - 294.0) < 1e-6 and abs(w.inspector.x_hi.value() - 294.0) < 0.01)
w.undo(); w.undo(); w.undo()
settle()
check('undo restores the peak and the range', abs(w.sp.spec.peak(p0.uid).center.value - 284.8) < 0.05 and w.sp.spec.x1 is None)
w.redo(); w.undo()

# ---- fit, verdict, results
w.fit()
settle()
d = w._diag[w.sp.uid]
check('fit: verdict good, results table filled, step markers done', d[0] == 'good' and w.inspector.table.rowCount() == 3 and
      w.inspector.s_fit.num.property('done') is True, d[1][:50])
truth = w.sp.meta['truth']
check('fit: positions, widths and shares at the known answers',
      all(abs(p.center - t[1]) < 0.05 and abs(p.fwhm - t[3]) < 0.06 for p, t in zip(w.sp.result.peaks, truth)) and
      abs(w.sp.result.peaks[0].percent - 60) < 1.0, f'{w.sp.result.peaks[0].percent:.2f} % (60)')
w.set_peak_label(p0.uid, 'C–C')
settle()
check('naming a peak keeps the fit valid', w.sp.uid not in w._stale and w.sp.result.peaks[0].label == 'C–C')
app.processEvents(); shot('04_fitted')

# ---- the assistant: remove a peak, fit, ask whether another peak is justified
w.remove_peak(w.sp.spec.peaks[2].uid)
w.fit()
settle()
d = w._diag[w.sp.uid]
act = [n for n in d[2] if n.action == 'suggest_next']
check('under-modelled fit is flagged with where to look', d[0] != 'good' and len(act) == 1, act[0].text[:60] if act else '')
app.processEvents(); shot('05_undermodelled')
_exec = QtWidgets.QMessageBox.exec_
_clicked = QtWidgets.QMessageBox.clickedButton
QtWidgets.QMessageBox.exec_ = lambda self: 0
QtWidgets.QMessageBox.clickedButton = lambda self: self.buttons()[0]        # "Add the peak"
w.note_action(act[0])
QtWidgets.QMessageBox.exec_, QtWidgets.QMessageBox.clickedButton = _exec, _clicked
settle()
check('assistant adds the justified peak and the fit is good again', len(w.sp.spec.peaks) == 3 and
      w._diag[w.sp.uid][0] == 'good' and abs(w.sp.result.peaks[-1].center - 288.8) < 0.1)

# ---- second region, composition
w.list.setCurrentRow(1)
settle()
w.suggest_peaks()
w.fit()
settle()
check('O 1s: suggested, fitted, good', len(w.sp.spec.peaks) == 2 and w._diag[w.sp.uid][0] == 'good')
dlg = CompositionDialog(w.spectra, w)
rows = dlg.rows()
check('composition of the PET example: C 71.4 / O 28.6 at.%', len(rows) == 2 and abs(rows[0].percent - 71.43) < 0.8,
      f'C {rows[0].percent:.2f} ± {rows[0].percent_err:.2f}, O {rows[1].percent:.2f} ± {rows[1].percent_err:.2f}')
if SHOTS:
    pass

# ---- doublet: typical state with automatic partner, linked drag
w.list.setCurrentRow(2)
settle()
w.inspector._fill_states()
names = [a.text() for a in w.inspector.states_menu.actions()]
check('typical states offered for Ag 3d', any('Ag metal' in n and '368.2' in n for n in names), names[1] if len(names) > 1 else '')
w.add_state('Ag metal', 368.2)
settle()
pk = w.sp.spec.peaks
check('adding a state of a doublet line adds its partner, linked', len(pk) == 2 and pk[1].link_to == pk[0].uid and
      abs(pk[1].link_shift.value - 6.0) < 1e-9 and abs(pk[1].link_area.value - 2 / 3) < 1e-9 and pk[1].label.endswith('3/2'),
      f'{pk[0].label} / {pk[1].label}')
top = next(h for h in w.plot._handles if h[0] == 'top' and h[1] == pk[1].uid)
w.plot.press(top[2], top[3]); w.plot.move(top[2] + 0.2, top[3]); w.plot.release(top[2] + 0.2, top[3])
settle()
check('dragging the partner moves the pair', abs(w.sp.spec.peaks[0].center.value - (368.2 + 0.2)) < 1e-6)
w.fit()
settle()
r = w.sp.result
check('Ag 3d doublet fit: good, splitting 6.00 eV, ratio 0.667', w._diag[w.sp.uid][0] == 'good' and
      abs(r.peaks[1].center - r.peaks[0].center - 6.0) < 1e-6 and abs(r.peaks[1].area / r.peaks[0].area - 2 / 3) < 5e-3)
ld = LinkDialog(w.sp.spec, w.sp.spec.peaks[1].uid, w)
check('link dialog shows the current link', ld.values()[1] == 6.0 and abs(ld.values()[2] - 2 / 3) < 1e-3)
shot('07_doublet')

# ---- energy scale from a reference peak
cd = CalibrateDialog(w.sp, w._shown, w.sp.spec.peaks[0].uid, w)
check('calibration dialog proposes the nearest reference', abs(cd.val.value() - 368.2) < 1e-9 and abs(cd.delta()) < 0.05)
c_before = w.sp.result.peaks[0].center
w.set_shift(1.5)
settle()
check('a shift moves peaks, range and view together', abs(w.sp.spec.peaks[0].center.value - (c_before + 1.5)) < 1e-9 and
      abs(w.sp.xc()[0] - (w.sp.x[0] + 1.5)) < 1e-9)
w.fit()
settle()
check('fit on the shifted scale gives the shifted position', abs(w.sp.result.peaks[0].center - (c_before + 1.5)) < 0.01)
w.set_shift(0.0)
w.fit()

# ---- Fermi edge: no peaks needed
w.list.setCurrentRow(3)
settle()
check('Fermi edge example: background recognised, guide says to fit', w.sp.spec.background.kind == 'fermi' and
      'press fit' in w.guide_text.text().lower())
w.fit()
settle()
st = w.sp.result.stats
check('Fermi edge fitted without peaks', abs(st['ef']) < 0.01 and abs(st['gw'] - 0.30) < 0.03, f"E_F {st['ef']:+.4f}, gw {st['gw']:.3f}")
w.fit()
settle()
check('Fermi edge: temperature stays held on a second fit; 77 K can be set', abs(w.sp.result.stats['kt'] - 0.02585) < 1e-9 and
      w.inspector.temp.isVisible() and abs(w.inspector.temp.value() - 300.0) < 0.1)
w.set_temperature(77.0)
w.fit()
settle()
check('Fermi edge at 77 K: kT = 6.6 meV used', abs(w.sp.result.stats['kt'] - 77 * 8.617333e-5) < 1e-9)
w.undo(); w.undo()
shot('08_fermi')

# ---- errors are explained, not crashes
w.list.setCurrentRow(0)
settle()
n = len(boxes)
for p in list(w.sp.spec.peaks):
    w.remove_peak(p.uid)
w.set_background('shirley')
w.fit()
check('fitting with nothing to fit explains what to do', len(boxes) == n + 1 and 'add a peak' in boxes[-1][1].lower())
w.undo(); w.undo(); w.undo(); w.undo()


# ======================================================================================================
# version 1.01: limits, variable links, spline, NEXAFS, onsets, kinetic energy, survey tools, window
# ======================================================================================================
from lg4x.model import Rule
from lg4x.ui.dialogs import PeakLimitsDialog, RulesDialog, WindowSizeDialog


def row_of(name):
    return next(i for i, s in enumerate(w.spectra) if name in s.name)


# ---- limits: Hold button, general rule, limit of one peak
w.list.setCurrentRow(0)
settle()
pk0, pk1 = w.sp.spec.peaks[0], w.sp.spec.peaks[1]
w.set_peak_hold(pk0.uid, 'fwhm', True)
check('Hold makes a local limit; releasing returns to the general rule', w.sp.spec.peak(pk0.uid).fwhm.mode == 'hold')
w.set_peak_hold(pk0.uid, 'fwhm', False)
check('... released', w.sp.spec.peak(pk0.uid).fwhm.mode == 'auto')
rd = RulesDialog(w.sp.spec, w)
check('rules dialog starts from the current rules', rd.rules() == w.sp.spec.rules)
rd.rows['center'].load('delta', None, None, 0.05, False)
rd.rows['fwhm'].load('range', 0.9, 1.5, None, False)
rules = rd.rules()
check('rules dialog returns what was chosen', rules['center'] == Rule('delta', delta=0.05) and rules['fwhm'] == Rule('range', 0.9, 1.5))
c_before = w.sp.spec.peak(pk1.uid).center.value
w.set_peak_value(pk1.uid, 'center', c_before + 0.4)          # start 0.4 eV off; the rule allows only 0.05
w.edit(lambda s: setattr(s, 'rules', rules))
settle()
check('general limits are shown in step 3 and on the cards', 'position ±0.05 eV' in w.inspector.rules_text.text() and
      'width 0.9–1.5 eV' in w.inspector.cards[pk1.uid].limitinfo.text(), w.inspector.rules_text.text())
w.fit()
settle()
r = w.sp.result
check('fit respects "position ±0.05 eV": the displaced peak stops at the limit and the verdict says so',
      abs(r.spec.peak(pk1.uid).center.value - (c_before + 0.35)) < 1e-6 and
      any('reached the limit set for it' in n.text for n in w._diag[w.sp.uid][2]), f'{r.spec.peak(pk1.uid).center.value:.3f}')
pl = PeakLimitsDialog(w.sp.spec, pk1.uid, w)
check('peak limits dialog offers the general rule first', pl.rows['center'].mode.itemData(0) == 'auto' and
      '±0.05' in pl.rows['center'].mode.itemText(0))
w.edit(lambda s: s.peak(pk1.uid).center.set_mode('free'))    # this peak gets its own limit: free
w.fit()
settle()
check('a local "free" overrides the rule: the peak returns to its place', abs(w.sp.result.spec.peak(pk1.uid).center.value - c_before) < 0.02 and
      w._diag[w.sp.uid][0] == 'good')
for _ in range(5):
    w.undo()
settle()

# ---- a doublet whose splitting may vary
w.list.setCurrentRow(2)
settle()
partner = w.sp.spec.peaks[1]
w.edit(lambda s: s.peak(partner.uid).link_shift.set_mode('delta', delta=0.3))
w.fit()
settle()
link = w.sp.result.spec.peak(partner.uid).link_shift
txt = w.inspector.cards[partner.uid].linkinfo.text()
check('splitting allowed ±0.3 eV is fitted and reported with its error', abs(link.value - 6.0) < 0.01 and link.stderr is not None and
      'fitted' in txt and '±' in txt, txt)
w.undo(); w.undo()
shot('10_limits_link')

# ---- spline baseline
w.list.setCurrentRow(0)
settle()
w.set_spline(True)
settle()
nodes = w.sp.spec.background.nodes
handles = [h for h in w.plot._handles if h[0] == 'node']
check('spline on: points placed automatically and drawn as handles', len(nodes) >= 4 and len(handles) == len(nodes) and
      w.inspector.c_spline.isChecked() and w.inspector.b_node.isVisible())
n0 = len(nodes)
h = handles[1]
w.plot.press(h[2], h[3]); w.plot.move(h[2] + 0.5, h[3] + 30); w.plot.release(h[2] + 0.5, h[3] + 30)
settle()
check('dragging a spline point moves it and bends the baseline', abs(w.sp.spec.background.nodes[1].x - (h[2] + 0.5)) < 1e-6 and
      abs(w.sp.spec.background.nodes[1].h - 30) < 1.0, f'h = {w.sp.spec.background.nodes[1].h:.1f}')
w.set_tool('spline')
w.plot.press(293.3, 400.0)
settle()
check('spline tool: a click adds a point', len(w.sp.spec.background.nodes) == n0 + 1)
i_new = next(i for i, n in enumerate(w.sp.spec.background.nodes) if abs(n.x - 293.3) < 1e-6)
hh = next(h for h in w.plot._handles if h[0] == 'node' and h[1] == i_new)
w.plot.press(hh[2], hh[3], double=True)
settle()
check('double-click removes a point', len(w.sp.spec.background.nodes) == n0)
w.set_tool('select')
w.fit()
settle()
check('fit with a spline baseline: good, and the verdict explains the held baseline', w._diag[w.sp.uid][0] == 'good' and
      w.sp.result.stats['spline_nodes'] == n0 and any('spline' in n.text for n in w._diag[w.sp.uid][2]))
shot('11_spline')
for _ in range(6):
    w.undo()

# ---- NEXAFS: photon-energy axis, edge step, resonances
w.list.setCurrentRow(row_of('NEXAFS'))
settle()
ins = w.inspector
check('NEXAFS example: photon-energy axis, step background, its controls shown', w.sp.shown_axis() == 'PE' and
      w.sp.spec.background.kind == 'arctan' and ins.step_pos.isVisible() and not ins.shift.isVisible() and
      not ins.line.isVisible() and 'Photon energy' in w.plot.ax.get_xlabel() and w.plot.ax.get_xlim()[0] < w.plot.ax.get_xlim()[1])
w.set_background('erf')
for c in (285.2, 288.6):
    i = int(np.argmin(abs(w.sp.xc() - c)))
    w.plot.press(w.sp.xc()[i], w.sp.y[i], double=True)
w.fit()
settle()
pr = w.sp.result.params
check('NEXAFS fit: step position and width, resonance positions, verdict good', abs(pr['pos'][0] - 290.5) < 0.06 and
      abs(pr['wid'][0] - 0.8) < 0.08 and abs(w.sp.result.peaks[0].center - 285.2) < 0.02 and w._diag[w.sp.uid][0] == 'good',
      f"step {pr['pos'][0]:.2f} eV, width {pr['wid'][0]:.2f}")
w.set_bg_value('pos', 290.0)
w.set_bg_hold('pos', True)
w.fit()
settle()
check('step position can be typed and held', abs(w.sp.result.params['pos'][0] - 290.0) < 1e-9 and ins.pos_hold.isChecked())
shot('12_nexafs')

# ---- valence band maximum by two-line crossing
w.list.setCurrentRow(row_of('valence'))
settle()
check('valence band example: two-line crossing recommended and evaluated at once', w.sp.spec.background.kind == 'vbm' and
      w.sp.result is not None and abs(w.sp.result.stats['onset'] - 2.30) < 0.1 and not ins.s_peaks.isVisible() and
      ins.onset_text.isVisible(), f"{w.sp.result.stats['onset']:.3f} ± {w.sp.result.stats['onset_err']:.3f} eV")
wins = [h for h in w.plot._handles if h[0] == 'win']
check('four draggable window edges', sorted(h[1] for h in wins) == ['base_a', 'base_b', 'edge_a', 'edge_b'])
eb = next(h for h in wins if h[1] == 'edge_b')
w.plot.press(eb[2], 500.0); w.plot.move(4.2, 500.0); w.plot.release(4.2, 500.0)
settle()
check('dragging a window edge re-evaluates the crossing and keeps the windows', abs(w.sp.spec.background.params['edge_b'].value - 4.2) < 1e-6
      and abs(w.sp.result.stats['onset'] - 2.30) < 3 * w.sp.result.stats['onset_err'] and w._diag[w.sp.uid][0] == 'good' and 'Valence band maximum' in w._diag[w.sp.uid][1],
      w._diag[w.sp.uid][1])
shot('13_vbm')
w.set_background('cutoff')
settle()
check('cutoff uses the same analysis; with hv the work function is reported', 'work_function' in w.sp.result.stats)
w.undo()

# ---- kinetic-energy data with a photon energy
w.list.setCurrentRow(row_of('kinetic'))
settle()
check('kinetic-energy example: stays in kinetic energy and asks for the photon energy', not w.sp.is_be() and
      'photon energy' in w.guide_text.text().lower() and ins.hv.isVisible() and ins.wf.isVisible())
w.set_photon_energy(650.0)
settle()
check('with hv = 650 eV: shown as binding energy, core level recognised', w.sp.is_be() and w.sp.spec.line == 'C 1s' and
      abs(max(w.sp.xc()) - 296.0) < 1e-9 and 'Binding energy' in w.plot.ax.get_xlabel())
w.suggest_peaks()
w.fit()
settle()
check('fit in binding energy: C-C at 284.8 eV, good', abs(w.sp.result.peaks[0].center - 284.8) < 0.05 and w._diag[w.sp.uid][0] == 'good')
w.set_photon_energy(651.0)
settle()
check('changing hv moves the peaks with the scale', abs(w.sp.spec.peaks[0].center.value - 285.8) < 0.05)
w.undo()
settle()
check('undo restores the photon energy', w.sp.hv == 650.0 and abs(w.sp.spec.peaks[0].center.value - 284.8) < 0.05)
shot('14_kinetic')

# ---- survey tools
w.list.setCurrentRow(row_of('survey'))
settle()
st = w._survey[w.sp.uid]
names = {n for _, _, n in st['labels']}
check('survey example: section shown, peaks identified, shift estimated', ins.s_survey.isVisible() and
      {'C 1s', 'O 1s', 'Ti 2p'} <= names and abs(st['shift'] - 3.5) <= 0.5 and 'Ti 2p' in ins.survey_text.text(),
      f"{sorted(names)}, shift {st['shift']:+.2f}")
w.set_markers('Ti o')
settle()
check('marking elements draws their lines', len(w.plot.markers) >= 6 and any('Ti 2p' in t for _, t in w.plot.markers) and
      any(t.startswith('O ') for _, t in w.plot.markers))
w.set_survey_labels(False)
settle()
check('labels can be hidden', not w.plot.labels)
w.set_survey_labels(True)
w.identify_survey()
shot('15_survey')
w.list.setCurrentRow(0)
settle()
check('narrow scans have no survey section', not ins.s_survey.isVisible())

# ---- window size, layout, text size
w.set_window_size(1180, 720)
check('window size preset', (w.width(), w.height()) == (1180, 720))
w.set_window_size(50000, 50000)
area = w._available()
check('window never exceeds the screen', w.width() <= area.width() and w.height() <= area.height(), f'{w.width()} × {w.height()}')
small = MainWindow(remember=False, screen=QtCore.QRect(0, 0, 1280, 720))
small.show()
small.load_examples()
small.suggest_peaks()
small.fit()
settle()
check('on a 1280 × 720 screen the whole window fits, with a fitted spectrum', small.width() <= 1280 and small.height() <= 720 and
      small.minimumSizeHint().width() <= 1280, f'{small.width()} × {small.height()}, minimum {small.minimumSizeHint().width()}')
if SHOTS:
    small.grab().save(os.path.join(SHOTS, '17_small_screen.png'))
small.close()
w.set_window_size(1480, 900)
w.set_plot_share(50)
settle()
s50 = w.splitter.sizes()
w.set_plot_share(70)
settle()
s70 = w.splitter.sizes()
check('plot : panel ratio changes the divider', s70[1] > s50[1] and s70[2] < s50[2] and s70[2] >= w.inspector.minimumWidth(), f'{s50} -> {s70}')
old_inspector, f0 = w.inspector, app.font().pointSizeF()
w.set_text_scale(1.3)
settle()
check('text size 130 %: application font, plot text and a rebuilt step panel', abs(app.font().pointSizeF() - 1.3 * f0) < 0.01 and
      w.plot.scale == 1.3 and w.inspector is not old_inspector and len(w.inspector.cards) == len(w.sp.spec.peaks))
shot('16_text130')
w.set_text_scale(1.0)
w.a_list.trigger()
settle()
check('the spectra list can be hidden', not w.left_panel.isVisible())
w.reset_layout()
settle()
check('reset layout', w.left_panel.isVisible() and (w.width(), w.height()) == (1480, 900))
wd = WindowSizeDialog(w.width(), w.height(), area, w)
check('custom window size dialog', wd.size() == (1480, 900))
ins = w.inspector


# ======================================================================================================
# version 1.02: steady plot, cursor read-out, curve types, background settings, Auger, presets, record, clear all
# ======================================================================================================
import json
from lg4x.model import P
from lg4x.ui.dialogs import BackgroundDialog

# ---- the plot keeps its size whatever the hint says; the pointer position is shown beside the pointer
w.list.setCurrentRow(0)
settle()
h0, hint_h = w.plot.height(), w.hint.height()
for text in ('', 'short', 'A long hint that needs more than one line. ' * 6):
    w._hover(text)
    settle()
check('hint line has a fixed height: the plot does not resize when the pointer moves', w.plot.height() == h0 and
      w.hint.height() == hint_h, f'plot height {w.plot.height()} px')
w.plot.move(286.25, 1234.5)
settle()
ro = w.plot.readout
px, py = w.plot._px(286.25, 1234.5)
ratio = getattr(w.plot.canvas, 'device_pixel_ratio', None) or 1.0
wx, wy = px / ratio, w.plot.canvas.height() - py / ratio
check('pointer position shown beside the pointer on the plot', ro.isVisible() and 'BE 286.25 eV' in ro.text() and
      '1234.5' in ro.text() and abs(ro.x() - wx) < 3 * ro.width() and abs(ro.y() - wy) < 3 * ro.height() and
      w.plot.height() == h0, f'box at ({ro.x()}, {ro.y()}), pointer at ({wx:.0f}, {wy:.0f})')
xr, yr = w.plot.ax.get_xlim(), w.plot.ax.get_ylim()
w.plot.move(xr[1] + 0.02 * (xr[0] - xr[1]), yr[0] + 0.02 * (yr[1] - yr[0]))     # bottom-right corner of the plot
settle()
bb = w.plot.ax.bbox
check('near the right and bottom edges the box moves to the other side and stays inside the plot',
      ro.x() + ro.width() <= bb.x1 / ratio + 1 and ro.y() + ro.height() <= w.plot.canvas.height() - bb.y0 / ratio + 1)
QtWidgets.QApplication.sendEvent(w.plot.canvas, QtCore.QEvent(QtCore.QEvent.Leave))
check('the box disappears when the pointer leaves the plot', not ro.isVisible())

# ---- B-spline and polynomial baseline curves
ins = w.inspector
w.set_spline(True)
w.set_curve_kind('bspline')
w.set_curve_degree(2)
settle()
bgm = w.sp.spec.background
check('B-spline curve: chosen with its degree, points shown, degree field visible', bgm.spline_kind == 'bspline' and
      bgm.spline_degree == 2 and ins.degree.isVisible() and ins.b_node.isVisible() and
      len([h for h in w.plot._handles if h[0] == 'node']) == len(bgm.nodes))
w.fit()
settle()
check('fit with a B-spline baseline of degree 2', w.sp.result.stats['curve'] == 'bspline' and w.sp.result.stats['curve_degree'] == 2 and
      w._diag[w.sp.uid][0] == 'good')
w.set_curve_kind('poly')
w.set_curve_degree(3)
settle()
check('polynomial curve: no points on the plot, point buttons hidden', not ins.b_node.isVisible() and ins.degree.isVisible() and
      not [h for h in w.plot._handles if h[0] == 'node'] and 'coefficients' in ins.c_spline_fit.text())
w.fit()
settle()
check('fit with a polynomial of degree 3: coefficients c0..c3', all(f'c{j}' in w.sp.result.params for j in range(4)) and
      w._diag[w.sp.uid][0] == 'good')
for _ in range(7):
    w.undo()
settle()

# ---- background settings: the narrow-Shirley control variables
w.set_background('narrow_shirley')
settle()
bd = BackgroundDialog(w.sp, w._shown.params, w)
check('background settings list the narrow-Shirley variables', list(bd.rows) == ['s', 'Tw', 'sd', 'B', 'C', 'Cp', 'D', 'offset'] and
      bd.multi is not None and bd.avg.value() == 5)
bd.rows['Tw'][0].setText('3.0'); bd.rows['Tw'][1].setChecked(True)             # width: typed and held
bd.rows['sd'][2].setText('1.5'); bd.rows['sd'][3].setText('2.5')              # decay: limits
bd.rows['B'][1].setChecked(True); bd.rows['B'][0].setText('0')                 # Tougaard part held at zero
bd.avg.setValue(8)
params, avg, multi = bd.values()
check('dialog returns typed values, holds and limits; untouched variables stay automatic', params['Tw'] == P(3.0, vary=False) and
      params['sd'].min == 1.5 and params['sd'].max == 2.5 and params['sd'].vary and params['s'] is None and avg == 8 and multi is True)
w.apply_background_settings(params, avg, multi)
w.fit()
settle()
pr = w.sp.result.params
check('fit obeys them: width held at 3.0, decay within 1.5 to 2.5, Tougaard part 0, 8 end points',
      abs(pr['Tw'][0] - 3.0) < 1e-12 and not pr['Tw'][2] and 1.5 - 1e-9 <= pr['sd'][0] <= 2.5 + 1e-9 and pr['B'][0] == 0.0 and
      w.sp.result.spec.background.avg == 8, f"Tw {pr['Tw'][0]}, sd {pr['sd'][0]:.3f}")
bd2 = BackgroundDialog(w.sp, w._shown.params, w)
check('reopened dialog shows the settings; "All automatic" clears them', bd2.rows['Tw'][1].isChecked() and bd2.rows['sd'][2].text() == '1.5')
bd2._automatic()
check('... cleared', all(v is None for v in bd2.values()[0].values()))
if SHOTS:
    bd.show(); settle(); bd.grab().save(os.path.join(SHOTS, '20_background_settings.png')); bd.close()
for _ in range(3):
    w.undo()
settle()

# ---- Auger lines: marked by hand, and reported when they lie outside the scan
w.list.setCurrentRow(row_of('survey'))
settle()
w.set_markers('O Ti C N')
settle()
marks = [t for _, t in w.plot.markers]
check('marking elements includes their Auger lines', 'O KLL (Auger)' in marks and 'Ti LMM (Auger)' in marks and
      'N KLL (Auger)' in marks and 'C 1s' in marks, str([m for m in marks if 'Auger' in m]))
st = w._survey[w.sp.uid]
check('C KLL lies beyond the scan and the panel says so', 'C KLL (Auger)' not in marks and
      any(n == 'C KLL' for n, _ in st['outside']) and 'Beyond this scan' in w.inspector.survey_text.text() and
      'C KLL' in w.inspector.survey_text.text())
shot('21_auger_marks')
w.set_markers('')

# ---- model presets carry the general and the per-peak limits
tmp2 = tempfile.mkdtemp()
w.list.setCurrentRow(0)
settle()
w.edit(lambda s: s.rules.__setitem__('center', Rule('delta', delta=0.4)))
w.edit(lambda s: s.peaks[1].fwhm.set_mode('range', 0.9, 1.6))
w.set_spline(True)
preset = os.path.join(tmp2, 'c1s.lg4xmodel')
project.save_model(preset, w.sp)
src_spec = w.sp.spec.to_dict()
for _ in range(3):
    w.undo()
w.list.setCurrentRow(row_of('kinetic'))
settle()
if w.sp.hv is None:
    w.set_photon_energy(650.0)
w.set_shift(0.25)
w.apply_preset(preset, with_scale=False)
settle()
got = w.sp.spec
check('preset applied to another spectrum: peaks, general limit, peak limit, baseline curve', len(got.peaks) == 3 and
      got.rules['center'] == Rule('delta', delta=0.4) and got.peaks[1].fwhm.mode == 'range' and got.peaks[1].fwhm.max == 1.6 and
      got.background.spline and len(got.background.nodes) >= 2, f'{len(got.peaks)} peaks')
check('the spectrum keeps its own energy shift; one undo step restores its old model', abs(got.shift - 0.25) < 1e-12)
w.fit()
settle()
check('fit with the preset', w.sp.result is not None and len(w.sp.result.peaks) == 3)
n_box = len(boxes)
w.list.setCurrentRow(row_of('NEXAFS'))
settle()
w.apply_preset(preset, with_scale=False)
check('a preset from a binding-energy scale is refused on a photon-energy spectrum, with the reason', len(boxes) == n_box + 1 and
      'energy scale' in boxes[-1][1])

# ---- fit record: complete, and sufficient to rebuild the fits outside LG4X
import reproduce_fit
from lg4x import record as rec_mod
rec_path = os.path.join(tmp2, 'fit_record.json')
with open(rec_path, 'w', encoding='utf-8') as f:
    f.write(rec_mod.records_json(w.spectra))
doc = json.load(open(rec_path, encoding='utf-8'))
check('fit record exported for every fitted region', len(doc['records']) == len([s for s in w.spectra if s.result is not None and s.result.fitted])
      and all('variables' in r and 'model' in r and 'data' in r for r in doc['records']), f"{len(doc['records'])} regions")
check('reproduce_fit.py rebuilds every exported fit with numpy and scipy alone', reproduce_fit.main(rec_path) == 0)
spec_from_record, _ = project.load_model(rec_path)
check('a fit record can also be applied as a preset', len(spec_from_record.peaks) == len(doc['records'][0]['model']['peaks']))


# ======================================================================================================
# version 1.03: background defaults, labels at any zoom, scroll and trackpad, presets with the energy scale
# ======================================================================================================
from PyQt5 import QtGui
from lg4x.model import Background as Bg

# ---- defaults shown in the background settings; Tougaard constants
w.list.setCurrentRow(0)
settle()
w.set_background('narrow_shirley')
settle()
bd = BackgroundDialog(w.sp, w._shown.params, w)
ph = {n: bd.rows[n][0].placeholderText() for n in bd.rows}
check('settings show the defaults: width 20, decay 5, B 2866, C 1643, C′ 1, D 1', (ph['Tw'], ph['sd'], ph['B'], ph['C'], ph['Cp'], ph['D']) ==
      ('20', '5', '2866', '1643', '1', '1') and w._shown.params['Tw'][0] == 20.0 and w._shown.params['sd'][0] == 5.0, str(ph))
check('Tougaard constants are set, not fitted: Hold ticked and locked, no limits', bd.rows['C'][1].isChecked() and
      not bd.rows['C'][1].isEnabled() and not bd.rows['D'][2].isEnabled() and bd.rows['Tw'][1].isEnabled())
bd.rows['C'][0].setText('551'); bd.rows['Cp'][0].setText('-1'); bd.rows['D'][0].setText('436')
params, avg, multi = bd.values()
check('typed constants come back held', params['C'] == P(551.0, vary=False) and params['Cp'].value == -1.0 and params['B'] is None)
w.set_background('tougaard')
settle()
bt = BackgroundDialog(w.sp, w._shown.params if w._shown is not None else {}, w)
check('Tougaard (universal) has the settings B, C, C′, D', list(bt.rows) == ['B', 'C', 'Cp', 'D'] and bt.rows['B'][0].placeholderText() == '2866')
if SHOTS:
    bt.show(); settle(); bt.grab().save(os.path.join(SHOTS, '22_tougaard_settings.png')); bt.close()
bt.rows['B'][0].setText('2866'); bt.rows['B'][1].setChecked(True)
w.apply_background_settings(*bt.values())
w.fit()
settle()
check('Tougaard with B held at 2866 is used as typed', w.sp.result.params['B'][0] == 2866.0 and not w.sp.result.stats['tougaard_B_matched'])
for _ in range(4):
    w.undo()
settle()

# ---- every peak has its name on the plot, and the names stay in view when zoomed
pv = w.plot
names = {a.get_text(): (a, x, y) for a, x, y, _ in pv._floating}
labels_wanted = [p.label for p in w._shown.peaks]
check('every peak is named on the plot', len(names) == len(labels_wanted) == 3 and set(names) == set(labels_wanted), str(sorted(names)))
main = max(w._shown.peaks, key=lambda p: p.height)
ann, x_main, y_top = names[main.label][0], names[main.label][1], names[main.label][2]
pv._view = ((287.5, 283.0), (0.0, 0.4 * y_top))             # zoom in: the top of the main peak is far above the view
pv.redraw()
settle()
ann = next(a for a, x_, y_, _ in pv._floating if a.get_text() == main.label)
check('zoomed below a peak top: its name hangs from the upper edge instead of vanishing', ann.get_visible() and
      abs(ann.xy[1] - 0.4 * y_top) < 1e-9 and ann.get_va() == 'top', f'name at y = {ann.xy[1]:.0f}, top edge {0.4 * y_top:.0f}')
other = next(a for a, x_, y_, _ in pv._floating if a.get_text() != main.label and not (283.0 <= x_ <= 287.5))
check('a peak outside the zoomed energy range has no name floating around', not other.get_visible())
pv.zoom_at(285.0, 1.0, 0.2 * y_top, 8.0)                    # zoom out in intensity: back to its place above the top
ann = next(a for a, x_, y_, _ in pv._floating if a.get_text() == main.label)
check('zoomed out again: the name returns above the peak top', ann.get_visible() and abs(ann.xy[1] - y_top) < 1e-9 and ann.get_va() == 'bottom')
shot('23_names_zoomed')
w.a_names.trigger()
check('names can be switched off (the selected peak keeps its name)', not w.plot.show_names and len(w.plot._floating) == (1 if w.selected else 0))
w.a_names.trigger()
pv.fit_view()
settle()

# ---- wheel and trackpad
def lims():
    (a, b), (c, d) = pv.ax.get_xlim(), pv.ax.get_ylim()
    return abs(b - a), abs(d - c)
x_mid, y_mid = 286.0, 2000.0
w0 = lims()
pv.scroll(x_mid, y_mid, 0.0, 1.0)
w1 = lims()
check('scroll zooms the energy axis only (default)', w1[0] < 0.9 * w0[0] and abs(w1[1] - w0[1]) < 1e-9)
pv.scroll(x_mid, y_mid, 0.0, 1.0, shift=True)
w2 = lims()
check('Shift + scroll zooms the intensity axis only', abs(w2[0] - w1[0]) < 1e-9 and w2[1] < 0.9 * w1[1])
pv.scroll(x_mid, y_mid, 1.0, 0.0, shift=True)                # macOS reports Shift + scroll as a sideways scroll
w2b = lims()
check('... also when the system reports it as a sideways scroll (macOS)', abs(w2b[0] - w2[0]) < 1e-9 and w2b[1] < 0.9 * w2[1])
pv.scroll(x_mid, y_mid, 0.0, -1.0, ctrl=True)
w3 = lims()
check('Ctrl/Cmd + scroll zooms both axes', w3[0] > 1.1 * w2b[0] and w3[1] > 1.1 * w2b[1])
x_before = pv.ax.get_xlim()
pv.scroll(x_mid, y_mid, 1.0, 0.1)
x_after = pv.ax.get_xlim()
check('a sideways swipe moves along the energy axis without zooming', abs(abs(x_after[1] - x_after[0]) - abs(x_before[1] - x_before[0])) < 1e-9
      and abs(x_after[0] - x_before[0]) > 1e-6)
w.set_scroll_axis('y')
w4 = lims()
pv.scroll(x_mid, y_mid, 0.0, 1.0)
w5 = lims()
check('View setting "Intensity axis": a plain scroll now zooms intensity', w.plot.scroll_axis == 'y' and abs(w5[0] - w4[0]) < 1e-9 and w5[1] < 0.9 * w4[1])
w.set_scroll_axis('both')
pv.fit_view()
settle()
w6 = lims()
pos = QtCore.QPointF(pv.canvas.width() / 2, pv.canvas.height() / 2)
ev = QtGui.QWheelEvent(pos, pv.canvas.mapToGlobal(pos.toPoint()), QtCore.QPoint(0, 0), QtCore.QPoint(0, 120), QtCore.Qt.NoButton,
                       QtCore.Qt.NoModifier, QtCore.Qt.NoScrollPhase, False)
QtWidgets.QApplication.sendEvent(pv.canvas, ev)
w7 = lims()
check('a real wheel event on the canvas is handled ("Both axes")', w7[0] < 0.9 * w6[0] and w7[1] < 0.9 * w6[1], f'{w6} -> {w7}')
try:
    pinch = QtGui.QNativeGestureEvent(QtCore.Qt.ZoomNativeGesture, pos, pos, pos, 0.25, 0, 0)
    QtWidgets.QApplication.sendEvent(pv.canvas, pinch)
    w8 = lims()
    check('a pinch gesture zooms both axes', w8[0] < 0.9 * w7[0] and w8[1] < 0.9 * w7[1])
except Exception as exc:                                     # the event cannot be built on every platform
    print(f'[SKIP] pinch gesture could not be simulated here ({type(exc).__name__})')
w.set_scroll_axis('x')
pv.fit_view()
settle()

# ---- presets carry the energy scale (photon energy, work function, shift)
i_ke = row_of('kinetic')
w.list.setCurrentRow(i_ke)
settle()
w.set_photon_energy(650.0)
w.set_work_function(0.3)
w.set_shift(0.25)
if not w.sp.spec.peaks:
    w.suggest_peaks()
w.fit()                                                     # the result now belongs to this energy scale
settle()
beam = os.path.join(tmp2, 'beamline.lg4xmodel')
project.save_model(beam, w.sp)
saved = json.load(open(beam, encoding='utf-8'))
check('preset stores the energy scale', saved['scale'] == {'measured_axis': 'KE', 'photon_energy': 650.0, 'work_function': 0.3, 'shift': 0.25})
centre_ref = w.sp.spec.peaks[0].center.value
fresh = [e for e in project.examples() if 'kinetic' in e.name][0]          # the same data as it comes from the beamline
fresh.name = 'next sample (kinetic)'
w.spectra.append(fresh)
w.cur, w.selected = len(w.spectra) - 1, None
w.refresh(reset_view=True)
settle()
check('a new kinetic-energy spectrum has no photon energy yet', w.sp is fresh and w.sp.hv is None and not w.sp.is_be())
n_box = len(boxes)
w.apply_preset(beam, with_scale=False)
check('"model only" on it is refused, and the message points to the energy scale', len(boxes) == n_box + 1 and
      'together with its energy scale' in boxes[-1][1] and not w.sp.spec.peaks)
w.apply_preset(beam, with_scale=True)
settle()
check('"model and energy scale": photon energy, work function and shift are applied with the model',
      w.sp.hv == 650.0 and w.sp.wf == 0.3 and abs(w.sp.spec.shift - 0.25) < 1e-12 and w.sp.is_be() and
      len(w.sp.spec.peaks) == 3 and abs(w.sp.spec.peaks[0].center.value - centre_ref) < 1e-9 and
      abs(w.inspector.hv.value() - 650.0) < 1e-9 and 'energy scale' in w.statusBar().currentMessage())
w.fit()
settle()
check('fit on the applied scale', w.sp.result is not None and abs(w.sp.result.peaks[0].center - centre_ref) < 0.05)
w.undo(); w.undo()
settle()
check('one undo step takes model and energy scale back', w.sp.hv is None and not w.sp.is_be() and not w.sp.spec.peaks)
asked = []
w._ask_scale = lambda scale: (asked.append(project.describe_scale(scale)), True)[1]
w.apply_preset(beam)
settle()
check('without a stated choice the program asks, naming the scale', asked == ['hν = 650 eV, work function 0.3 eV, shift +0.25 eV'] and w.sp.hv == 650.0)
n_box = len(boxes)
w.list.setCurrentRow(0)
settle()
w.apply_preset(beam, with_scale=True)
check('a kinetic-energy scale is not put on a file measured in binding energy', len(boxes) == n_box + 1 and 'Measured in' in boxes[-1][1])
old_preset = os.path.join(tmp2, 'v12.lg4xmodel')
json.dump({'app': 'LG4X', 'kind': 'model', 'version': '1.2.0', 'shown_axis': 'BE', 'model': w.sp.spec.to_dict()}, open(old_preset, 'w'))
spec_old, scale_old = project.load_model(old_preset)
check('presets saved by version 1.02 still load (no stored photon energy)', scale_old['photon_energy'] is None and len(spec_old.peaks) == len(w.sp.spec.peaks))

# ---- report, CSV, project round trip
tmp = tempfile.mkdtemp()
from lg4x import report, quant
fitted = [s for s in w.spectra if s.result is not None and s.result.fitted]
path = report.html_report(w.spectra, os.path.join(tmp, 'r.html'), quant.quantify(fitted[:2]))
html = open(path, encoding='utf-8').read()
check('HTML report: figures, tables, composition, methods', html.count('data:image/png;base64') == len(fitted) and
      'Composition' in html and 'Methods' in html and 'Scofield' in html, f'{len(html) // 1024} kB')
check('HTML report: fit record of every region, definitions, embedded machine-readable record',
      html.count('<h3>Fit record</h3>') == len(fitted) and '<h2>Definitions</h2>' in html and 'Lower limit' in html and
      'id="lg4x-fit-records"' in html and 'p1_center' in html)
report.export_peaks_csv(fitted, os.path.join(tmp, 'p.csv'))
report.export_curves_csv(fitted[0], os.path.join(tmp, 'c.csv'))
check('CSV export', len(open(os.path.join(tmp, 'p.csv')).read().splitlines()) > 5 and
      'background' in open(os.path.join(tmp, 'c.csv')).readline())
proj = os.path.join(tmp, 'a.lg4x')
project.save_project(proj, w.spectra, w.cur)
before = [(s.name, len(s.spec.peaks), round(s.result.peaks[0].center, 4) if s.result and s.result.peaks else None) for s in w.spectra]
w2 = MainWindow(remember=False)
w2.open_files([proj])
after = [(s.name, len(s.spec.peaks), round(s.result.peaks[0].center, 4) if s.result and s.result.peaks else None) for s in w2.spectra]
check('project save and reopen restores spectra, models and fits', before == after and w2._project == proj,
      str([(b, a) for b, a in zip(before, after) if b != a][:2]))
w2.close()

# ---- composition of everything fitted (doublet selector, bars)
dlg = CompositionDialog(w.spectra[:3], w)
rows = dlg.rows()
check('composition dialog: three regions, doublet counted with both lines', len(rows) == 3 and rows[2].both and
      dlg.table.cellWidget(2, 5) is not None and dlg.table.cellWidget(0, 5) is None and abs(sum(q.percent for q in rows) - 100) < 1e-6)
if SHOTS:
    dlg.show(); settle(); dlg.grab().save(os.path.join(SHOTS, '06_composition.png'))
dlg.close()

# ---- clear all
n_before = len(w.spectra)
w.close_all()
settle()
check('Clear all removes every spectrum and returns to the start screen', n_before > 0 and w.spectra == [] and w.sp is None and
      w.list.count() == 0 and 'Open a spectrum' in w.guide_text.text() and not w.b_clear_all.isVisible())
w.load_examples()
settle()

# ---- themes
w.a_dark.trigger()
shot('09_dark')
check('dark theme applies', w.theme_name == 'dark' and w.plot.theme == 'dark')
w.a_dark.trigger()
print('message boxes:', len(boxes))
print('\nALL PASSED' if ok_all else '\nSOME TESTS FAILED')
