"""The inspector: the workflow steps on the right-hand side.

    1  Energy scale          axis type, photon energy, shift
       Survey scan           (wide scans only) identify peaks, mark elements
    2  Range and background  core level, fit range, background and its options
    3  Peaks                 peak cards, suggestions, limits
    4  Fit                   the Fit button and the verdict
    5  Results               table, copy, composition, report

The inspector only displays the model and reports what the user did.  Every change goes through the
controller ``ctl`` (the main window); ``load`` then shows the new state.
"""
from __future__ import annotations

import numpy as np
from PyQt5 import QtCore, QtWidgets

from .. import library
from ..engine import limits
from ..model import (AXES, BACKGROUND_GROUPS, BACKGROUNDS, CURVES, DOS_DEGREES, ONSET_KINDS, STEP_KINDS, VARIABLES, P,
                     default_rules)
from ..report import pm
from .peakcard import PeakCard
from .widgets import Combo, SpinBox, HoldButton, NumberEdit, Section, compact, link_button, muted, restyle

ACTION_TEXT = {'suggest_next': 'Test whether another peak is justified', 'remove_peak': 'Remove this peak',
               'select_peak': 'Show this peak', 'use_active': 'Switch to the fitted Shirley background'}
KB = 8.617333e-5
NO_LOCAL = P(0.0)        # a value without a local limit, to put a general rule into words


def _row(*widgets, stretch=True):
    lay = QtWidgets.QHBoxLayout()
    lay.setSpacing(6)
    for w in widgets:
        lay.addWidget(w)
    if stretch:
        lay.addStretch(1)
    return lay


class Inspector(QtWidgets.QScrollArea):
    def __init__(self, ctl, parent=None):
        super().__init__(parent)
        self.ctl = ctl
        self._loading = False
        self.setObjectName('inspectorScroll')
        self.setWidgetResizable(True)
        self.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)
        host = QtWidgets.QWidget()
        host.setObjectName('inspector')
        self.setWidget(host)
        self.lay = QtWidgets.QVBoxLayout(host)
        self.lay.setContentsMargins(4, 4, 10, 10)
        self.lay.setSpacing(10)
        self.cards = {}
        self._build_scale()
        self._build_survey()
        self._build_range()
        self._build_peaks()
        self._build_fit()
        self._build_results()
        self.lay.addStretch(1)

    def needed_width(self):
        """Width that shows every section without clipping, in the current font."""
        secs = (self.s_scale, self.s_survey, self.s_range, self.s_peaks, self.s_fit, self.s_res)
        m = self.lay.contentsMargins()
        return max(s.minimumSizeHint().width() for s in secs) + m.left() + m.right() + 16

    # ================================================================== 1  energy scale
    def _build_scale(self):
        ctl = self.ctl
        s = self.s_scale = Section(1, 'Energy scale')
        self.axis = compact(Combo(), 12)
        for key, name in AXES.items():
            self.axis.addItem(name, key)
        self.axis.setToolTip('What the energy column of the file contains.')
        self.axis.activated.connect(lambda i: ctl.set_axis(self.axis.itemData(i)))
        s.body.addLayout(_row(muted('Measured in', False), self.axis))
        self.hv = NumberEdit(2, 0, 100000, 1.0, 'eV')
        self.hv.setSpecialValueText('not set')
        self.hv.setToolTip('Photon energy of the source or beamline. With it, kinetic-energy data are shown and\n'
                           'fitted in binding energy:  BE = hν − KE − work function.')
        self.hv.committed.connect(ctl.set_photon_energy)
        self.hv_lab = muted('Photon energy', False)
        self.wf = NumberEdit(2, -50, 50, 0.1, 'eV')
        self.wf.setToolTip('Analyser work function: BE = hν − KE − work function.\n'
                           '4 eV unless the file gives one; set 0 if the kinetic energies already include it.')
        self.wf.committed.connect(ctl.set_work_function)
        self.wf_lab = muted('Work function', False)
        s.body.addLayout(_row(self.hv_lab, self.hv, self.wf_lab, self.wf))
        self.shift = NumberEdit(3, -100, 100, 0.05, 'eV')
        self.shift.setToolTip('Added to the binding energies to correct for charging.\n'
                              'Peak positions and the fit range move with it.')
        self.shift.committed.connect(ctl.set_shift)
        self.cal_btn = QtWidgets.QPushButton('Set from a reference peak…')
        self.cal_btn.setToolTip('Choose a fitted peak and the binding energy it should have (e.g. C–C at 284.8 eV).')
        self.cal_btn.clicked.connect(ctl.calibrate_dialog)
        self.shift_lab = muted('Shift', False)
        s.body.addLayout(_row(self.shift_lab, self.shift, self.cal_btn))
        self.scale_note = muted('')
        s.body.addWidget(self.scale_note)
        self.lay.addWidget(s)

    def _load_scale(self, sp):
        spec = sp.spec
        self.axis.setCurrentIndex(max(self.axis.findData(sp.axis), 0))
        for w in (self.hv_lab, self.hv):
            w.setVisible(sp.axis in ('BE', 'KE'))
        for w in (self.wf_lab, self.wf):
            w.setVisible(sp.axis == 'KE')
        self.hv.show_value(sp.hv or 0.0)
        self.wf.show_value(sp.wf)
        self.shift.show_value(spec.shift)
        for w in (self.shift_lab, self.shift, self.cal_btn):
            w.setVisible(sp.axis != 'PE')
        if sp.axis == 'KE' and sp.hv is None:
            note = 'Enter the photon energy to work in binding energy. Until then the spectrum stays in kinetic energy.'
        elif sp.axis == 'KE':
            note = f'Shown as binding energy: BE = {sp.hv:g} − KE' + (f' − {sp.wf:g}' if sp.wf else '') + ' eV.'
        elif sp.axis == 'PE':
            note = 'Absorption spectrum on a photon-energy scale.'
        elif abs(spec.shift) < 1e-9:
            note = 'Leave the shift at 0 if the sample did not charge.'
        else:
            note = ''
        if abs(spec.shift) > 1e-9 and sp.axis != 'PE':
            note = (note + ' ' if note else '') + (f'All energies are shown {abs(spec.shift):.3f} eV '
                                                   f'{"higher" if spec.shift > 0 else "lower"} than measured.')
        self.scale_note.setText(note)
        self.s_scale.set_done(abs(spec.shift) > 1e-9 or (sp.axis == 'KE' and sp.hv is not None))

    # ================================================================== survey scan
    def _build_survey(self):
        ctl = self.ctl
        s = self.s_survey = Section(None, 'Survey scan')
        s.body.addWidget(muted('A wide scan shows which elements are present. Identify its peaks here, then fit the '
                               'narrow scans of those elements.'))
        self.b_ident = QtWidgets.QPushButton('Identify peaks')
        self.b_ident.setToolTip('Finds the peaks and labels each with the most likely core level or Auger line.')
        self.b_ident.clicked.connect(ctl.identify_survey)
        self.c_labels = QtWidgets.QCheckBox('Show labels')
        self.c_labels.toggled.connect(ctl.set_survey_labels)
        s.body.addLayout(_row(self.b_ident, self.c_labels))
        self.survey_text = muted('')
        s.body.addWidget(self.survey_text)
        self.marks = QtWidgets.QLineEdit()
        self.marks.setPlaceholderText('e.g. Ti O C')
        self.marks.setToolTip('Type element symbols to mark all their core levels and Auger lines at the tabulated\n'
                              'energies (moved by the estimated shift), like a periodic-table overlay.\n'
                              'Auger lines need the photon energy (step 1).')
        self.marks.editingFinished.connect(lambda: ctl.set_markers(self.marks.text()))
        row = _row(muted('Mark elements', False), stretch=False)
        row.addWidget(self.marks, 1)
        s.body.addLayout(row)
        self.b_copy_survey = link_button('Copy the list', ctl.copy_survey)
        s.body.addWidget(self.b_copy_survey)
        self.lay.addWidget(s)

    def _load_survey(self, survey):
        self.s_survey.setVisible(survey is not None)
        if survey is None:
            return
        labels, shift = survey['labels'], survey['shift']
        self.c_labels.blockSignals(True)
        self.c_labels.setChecked(survey['show'])
        self.c_labels.blockSignals(False)
        if not self.marks.hasFocus():
            self.marks.setText(survey['marks'])
        if labels is None:
            self.survey_text.setText('Not identified yet.')
        elif not labels:
            self.survey_text.setText('No peak could be matched to a common core level.')
        else:
            core = [f'{n} ({b:.0f} eV)' for b, _, n in labels if 'Auger' not in n]
            auger = [f'{n.replace(" (Auger)", "")} ({b:.0f} eV)' for b, _, n in labels if 'Auger' in n]
            txt = 'Core levels: ' + ', '.join(core) + '.'
            if auger:
                txt += ' Auger: ' + ', '.join(auger) + '.'
            if abs(shift) >= 0.5:
                txt += f' The peaks fit best if the whole scale is shifted by {shift:+.1f} eV (charging).'
            if survey.get('outside'):
                txt += ' Beyond this scan: ' + ', '.join(f'{n} (near {b:.0f} eV)' for n, b in survey['outside']) + '.'
            if not survey.get('hv'):
                txt += ' Enter the photon energy in step 1 to include Auger lines.'
            txt += ' Suggestions to check with narrow scans, not identifications.'
            self.survey_text.setText(txt)
        self.b_copy_survey.setVisible(bool(labels))

    # ================================================================== 2  range and background
    def _build_range(self):
        ctl = self.ctl
        s = self.s_range = Section(2, 'Range and background')
        s.head.addWidget(link_button('Use whole spectrum', ctl.whole_range))
        g = QtWidgets.QGridLayout()
        g.setHorizontalSpacing(8)
        g.setVerticalSpacing(7)
        self.line = compact(Combo(), 10)
        self.line.setEditable(True)
        self.line.setInsertPolicy(QtWidgets.QComboBox.NoInsert)
        self.line.lineEdit().setPlaceholderText('e.g. C 1s — type to search')
        self.line.setToolTip('Which core level this region shows. Used for typical chemical states,\n'
                             'spin-orbit partners and composition. LG4X suggests the likely ones.')
        comp = QtWidgets.QCompleter(sorted(library.LINES.keys()), self.line)
        comp.setCaseSensitivity(QtCore.Qt.CaseInsensitive)
        comp.setFilterMode(QtCore.Qt.MatchContains)
        self.line.setCompleter(comp)
        self.line.activated.connect(lambda i: ctl.set_line(self.line.itemText(i)))
        self.line.lineEdit().editingFinished.connect(lambda: ctl.set_line(self.line.currentText().strip()))
        self.line_lab = muted('Core level', False)
        g.addWidget(self.line_lab, 0, 0)
        g.addWidget(self.line, 0, 1, 1, 4)
        self.x_hi = NumberEdit(2, -100, 100000, 0.5, 'eV')
        self.x_lo = NumberEdit(2, -100, 100000, 0.5, 'eV')
        for w in (self.x_hi, self.x_lo):
            w.setToolTip('Fit range. You can also drag the two coloured edges in the plot.')
        self.x_hi.committed.connect(lambda v: ctl.set_range(self.x_lo.value(), v))
        self.x_lo.committed.connect(lambda v: ctl.set_range(v, self.x_hi.value()))
        g.addWidget(muted('Fit from', False), 1, 0)
        g.addWidget(self.x_hi, 1, 1)
        g.addWidget(muted('to', False), 1, 2)
        g.addWidget(self.x_lo, 1, 3)
        self.bg = compact(Combo(), 14)
        for n, (group, keys) in enumerate(BACKGROUND_GROUPS):
            if n:
                self.bg.insertSeparator(self.bg.count())
            for key in keys:
                self.bg.addItem(BACKGROUNDS[key][0], key)
        self.bg.activated.connect(lambda i: ctl.set_background(self.bg.itemData(i)) if self.bg.itemData(i) else None)
        g.addWidget(muted('Background', False), 2, 0)
        g.addWidget(self.bg, 2, 1, 1, 4)
        g.setColumnStretch(4, 1)
        s.body.addLayout(g)
        self.bg_text = muted('')
        s.body.addWidget(self.bg_text)
        self.rec_text = muted('')
        self.rec_use = link_button('Use it', ctl.use_recommended_background)
        rec = QtWidgets.QHBoxLayout()
        rec.addWidget(self.rec_text, 1)
        rec.addWidget(self.rec_use, 0, QtCore.Qt.AlignTop)
        s.body.addLayout(rec)
        self._build_background_options(s)
        self.b_bg = QtWidgets.QPushButton('Background settings…')
        self.b_bg.setToolTip('Start values, holds and limits of the background variables\n'
                             '(for example the narrow-Shirley step, width and decay), and end-point averaging.')
        self.b_bg.clicked.connect(ctl.background_dialog)
        s.body.addLayout(_row(self.b_bg))
        self._build_spline(s)
        self.lay.addWidget(s)

    def _build_background_options(self, s):
        """Controls that belong to one kind of background; ``_load_range`` shows the ones that apply."""
        ctl = self.ctl
        self.extr = QtWidgets.QCheckBox('Add a Tougaard part (scattered electrons)')
        self.extr.setToolTip('Fits an extra inelastic-scattering term under the Shirley step.\n'
                             'Useful when the baseline keeps rising far beyond the peaks.')
        self.extr.toggled.connect(ctl.set_extrinsic)
        s.body.addWidget(self.extr)
        # Fermi edge
        self.temp_lab = muted('Sample temperature', False)
        self.temp = NumberEdit(1, 1, 3000, 10, 'K')
        self.temp.setToolTip('Sets the thermal width of the Fermi edge, kT. Held at this value by default, so the\n'
                             'fit returns the instrument resolution. Release it only if the resolution is known.')
        self.temp_hold = HoldButton('temperature')
        self.temp.committed.connect(ctl.set_temperature)
        self.temp_hold.toggled.connect(ctl.set_temperature_hold)
        s.body.addLayout(_row(self.temp_lab, self.temp, self.temp_hold))
        self.dos_lab = muted('Occupied side', False)
        self.dos = compact(Combo(), 16)
        for k, name in DOS_DEGREES.items():
            self.dos.addItem(name, k)
        self.dos.setToolTip('Slope of the valence-band density of states below the Fermi level, as a polynomial\n'
                            '1 + d1 s + d2 s² + d3 s³ (s = depth below E_F, eV) that multiplies the Fermi–Dirac\n'
                            'step before the resolution broadening. It acts only where states are occupied.\n'
                            'The slope on the empty side (higher-order light, scattered light) is the baseline:\n'
                            'add a baseline curve → Polynomial.')
        self.dos.activated.connect(lambda i: ctl.set_dos_degree(self.dos.itemData(i)))
        s.body.addLayout(_row(self.dos_lab, self.dos))
        self.b_two_poly = link_button('Two polynomials (as in EX3ms)', ctl.fermi_two_polynomials)
        self.b_two_poly.setToolTip('Linear slope × Fermi–Dirac step on the occupied side, plus a linear polynomial\n'
                                   'baseline for the empty side, fitted together. Raise either degree afterwards.')
        self.fermi_text = muted('')
        s.body.addLayout(_row(self.b_two_poly))
        s.body.addWidget(self.fermi_text)
        # absorption-edge step (NEXAFS)
        self.side_lab = muted('Step rises towards', False)
        self.side = compact(Combo(), 10)
        self.side.addItem('higher energy', 1)
        self.side.addItem('lower energy', -1)
        self.side.activated.connect(lambda i: ctl.set_side(self.side.itemData(i)))
        s.body.addLayout(_row(self.side_lab, self.side))
        self.pos_lab, self.wid_lab = muted('Step position', False), muted('Step width', False)
        self.step_pos = NumberEdit(2, -100, 100000, 0.1, 'eV')
        self.step_pos.setToolTip('Energy of the absorption edge (ionisation potential). Hold it if you know it.')
        self.step_wid = NumberEdit(2, 0.01, 100, 0.05, 'eV')
        self.step_wid.setToolTip('Width of the step. For the error function, the edge slope has FWHM 1.665 × this width.')
        self.pos_hold, self.wid_hold = HoldButton('position'), HoldButton('width')
        self.step_pos.committed.connect(lambda v: ctl.set_bg_value('pos', v))
        self.step_wid.committed.connect(lambda v: ctl.set_bg_value('wid', v))
        self.pos_hold.toggled.connect(lambda on: ctl.set_bg_hold('pos', on))
        self.wid_hold.toggled.connect(lambda on: ctl.set_bg_hold('wid', on))
        s.body.addLayout(_row(self.pos_lab, self.step_pos, self.pos_hold))
        s.body.addLayout(_row(self.wid_lab, self.step_wid, self.wid_hold))
        # valence-band maximum / cutoff
        self.onset_text = muted('Two straight lines are fitted: one to the leading edge (green window) and one to '
                                'the baseline (grey window). Drag the dashed window edges in the plot so that the '
                                'green window covers only the straight part of the edge.')
        s.body.addWidget(self.onset_text)
        self.b_windows = QtWidgets.QPushButton('Suggest windows')
        self.b_windows.clicked.connect(ctl.suggest_windows)
        s.body.addLayout(_row(self.b_windows))

    def _build_spline(self, s):
        ctl = self.ctl
        self.c_spline = QtWidgets.QCheckBox('Add a baseline curve')
        self.c_spline.setToolTip('A smooth curve added to the background, for baselines that the standard shapes\n'
                                 'cannot follow: Auger overlap, loss structure, secondary electrons.')
        self.c_spline.toggled.connect(ctl.set_spline)
        s.body.addWidget(self.c_spline)
        self.curve = compact(Combo(), 14)
        for key, (name, tip) in CURVES.items():
            self.curve.addItem(name, key)
            self.curve.setItemData(self.curve.count() - 1, tip, QtCore.Qt.ToolTipRole)
        self.curve.activated.connect(lambda i: ctl.set_curve_kind(self.curve.itemData(i)))
        self.degree_lab = muted('degree', False)
        self.degree = SpinBox()
        self.degree.setRange(1, 3)
        self.degree.setToolTip('Polynomial degree of the curve: 1 = straight pieces, 2 = quadratic, 3 = cubic.')
        self.degree.valueChanged.connect(lambda v: None if self._loading else ctl.set_curve_degree(v))
        s.body.addLayout(_row(self.curve, self.degree_lab, self.degree))
        self.b_node = QtWidgets.QPushButton('Add point')
        self.b_node.setToolTip('Then click in the plot where only background shows. Double-click a point to remove it.')
        self.b_node.clicked.connect(lambda: ctl.set_tool('spline'))
        self.b_auto = QtWidgets.QPushButton('Place automatically')
        self.b_auto.clicked.connect(ctl.spline_auto)
        self.b_clear = QtWidgets.QPushButton('Clear')
        self.b_clear.clicked.connect(ctl.spline_clear)
        s.body.addLayout(_row(self.b_node, self.b_auto, self.b_clear))
        self.c_spline_fit = QtWidgets.QCheckBox('Fit the heights of the points')
        self.c_spline_fit.setToolTip('On: the fit adjusts the height of each point.\n'
                                     'Off: the curve stays where you dragged the points.')
        self.c_spline_fit.toggled.connect(ctl.set_spline_fit)
        s.body.addWidget(self.c_spline_fit)
        self.spline_text = muted('')
        s.body.addWidget(self.spline_text)

    def _load_range(self, sp, result, recommendation):
        spec, bg = sp.spec, sp.spec.background
        kind = bg.kind
        x = sp.xc()
        lo, hi = float(min(x[0], x[-1])), float(max(x[0], x[-1]))
        narrow_be = sp.is_be() and hi - lo <= 80 and kind not in ONSET_KINDS
        for w in (self.line_lab, self.line):
            w.setVisible(sp.is_be() and kind not in ONSET_KINDS)
        self.line.blockSignals(True)
        self.line.clear()
        cands = [c.name for c in library.candidates(lo, hi, peak_at=float(x[int(np.argmax(sp.y))]))] if narrow_be else []
        if spec.line and spec.line not in cands:
            cands.insert(0, spec.line)
        self.line.addItems(cands)
        self.line.setCurrentText(spec.line)
        self.line.blockSignals(False)
        x0 = lo if spec.x0 is None else min(spec.x0, spec.x1 if spec.x1 is not None else hi)
        x1 = hi if spec.x1 is None else max(spec.x1, spec.x0 if spec.x0 is not None else lo)
        first, second = (x1, x0) if sp.is_be() else (x0, x1)       # in the order the axis is drawn
        self.x_hi.show_value(first)
        self.x_lo.show_value(second)
        self.bg.setCurrentIndex(max(self.bg.findData(kind), 0))
        self.bg_text.setText(BACKGROUNDS[kind][1])
        show_rec = bool(recommendation and recommendation[0] != kind and kind not in ONSET_KINDS)
        self.rec_text.setVisible(show_rec)
        self.rec_use.setVisible(show_rec)
        if show_rec:
            self.rec_text.setText(f'Suggested for this range: {BACKGROUNDS[recommendation[0]][0]}. {recommendation[1]}')
        # options of the chosen background
        self.extr.blockSignals(True)
        self.extr.setVisible(kind in ('active_shirley', 'narrow_shirley'))
        self.extr.setChecked(bg.use_extrinsic())
        self.extr.blockSignals(False)
        kt = bg.params.get('kt')
        for w in (self.temp_lab, self.temp, self.temp_hold, self.dos_lab, self.dos, self.b_two_poly, self.fermi_text):
            w.setVisible(kind == 'fermi')
        if kind == 'fermi':
            self.dos.setCurrentIndex(max(self.dos.findData(bg.dos_order()), 0))
            poly = bg.use_spline() and bg.spline_kind == 'poly'
            self.fermi_text.setText(
                'Model: baseline + [' + ('occupied-side polynomial × ' if bg.dos_order() else '') +
                'Fermi–Dirac step] broadened by the resolution. Baseline: ' +
                (f'polynomial of degree {bg.spline_degree} (empty side, continues under the edge).' if poly else
                 'constant. For a sloping empty side, add a baseline curve → Polynomial.'))
            self.b_two_poly.setVisible(not (bg.dos_order() and poly))
        self.temp.show_value((kt.value if kt is not None else 0.02585) / KB)
        self.temp_hold.show_state(kt is None or not kt.vary)
        step = kind in STEP_KINDS
        for w in (self.side_lab, self.side, self.pos_lab, self.step_pos, self.pos_hold, self.wid_lab, self.step_wid,
                  self.wid_hold):
            w.setVisible(step)
        if step:
            self.side.setCurrentIndex(0 if bg.side >= 0 else 1)
            shown = result.params if result is not None else {}
            for name, field, hold in (('pos', self.step_pos, self.pos_hold), ('wid', self.step_wid, self.wid_hold)):
                p = bg.params.get(name)
                value = p.value if p is not None else (shown[name][0] if name in shown else 0.0)
                field.show_value(value)
                hold.show_state(p is not None and not p.vary)
        for w in (self.onset_text, self.b_windows):
            w.setVisible(kind in ONSET_KINDS)
        self._load_spline(bg, kind)
        self.s_range.set_done(bool(spec.line) or spec.x0 is not None)

    def _load_spline(self, bg, kind):
        allowed = kind not in ONSET_KINDS
        self.c_spline.setVisible(allowed)
        on = allowed and bg.spline
        for w, state in ((self.c_spline, bg.spline), (self.c_spline_fit, bg.spline_fit)):
            w.blockSignals(True)
            w.setChecked(state)
            w.blockSignals(False)
        poly = bg.spline_kind == 'poly'
        for w in (self.curve, self.c_spline_fit, self.spline_text):
            w.setVisible(on)
        for w in (self.b_node, self.b_auto, self.b_clear):
            w.setVisible(on and not poly)
        for w in (self.degree_lab, self.degree):
            w.setVisible(on and bg.spline_kind != 'natural')
        self.curve.setCurrentIndex(max(self.curve.findData(bg.spline_kind), 0))
        self.degree.setValue(int(bg.spline_degree))
        self.c_spline_fit.setText('Fit the coefficients' if poly else 'Fit the heights of the points')
        if on and poly:
            self.spline_text.setText(f'{CURVES["poly"][1]} Its coefficients can be typed and held under Background '
                                     'settings.')
        elif on:
            n = len(bg.nodes)
            self.spline_text.setText(
                f'{n} point{"s" if n != 1 else ""}. ' + ('Add at least two points. ' if n < 2 else '') +
                CURVES[bg.spline_kind][1] + ' Keep the points where only background shows; a point under a peak lets '
                'the background swallow it. Drag a point to move it; double-click removes it.')
        self.b_bg.setVisible(allowed)

    # ================================================================== 3  peaks
    def _build_peaks(self):
        ctl = self.ctl
        s = self.s_peaks = Section(3, 'Peaks')
        self.b_clear_peaks = link_button('Clear all peaks', ctl.clear_peaks)
        self.b_clear_peaks.setToolTip('Delete every peak of this spectrum and start the model again.\n'
                                      'The background and the limits for all peaks stay. Ctrl+Z brings the peaks back.')
        s.head.addWidget(self.b_clear_peaks)
        s.head.addSpacing(14)
        s.head.addWidget(link_button('Limits for all peaks…', ctl.rules_dialog))
        self.b_add = QtWidgets.QPushButton('Add peak')
        self.b_add.setToolTip('Then click a peak top in the plot. Double-clicking the plot does the same.')
        self.b_add.clicked.connect(lambda: ctl.set_tool('add'))
        self.b_sug = QtWidgets.QPushButton('Suggest peaks')
        self.b_sug.setToolTip('Finds maxima and shoulders in the data and places start peaks there.')
        self.b_sug.clicked.connect(ctl.suggest_peaks)
        self.b_states = QtWidgets.QPushButton('Typical states')
        self.b_states.setToolTip('Typical binding energies of chemical states for this core level.\n'
                                 'Starting points to refine, not assignments.')
        self.states_menu = QtWidgets.QMenu(self.b_states)
        self.b_states.setMenu(self.states_menu)
        self.states_menu.aboutToShow.connect(self._fill_states)
        s.body.addLayout(_row(self.b_add, self.b_sug, self.b_states))
        self.c_first = QtWidgets.QCheckBox('New peaks follow the first peak: same width, fixed distance')
        self.c_first.setToolTip('Every peak added after the first one takes its FWHM (ratio 1) and keeps its present\n'
                                'distance from it. The first peak\'s position and width are fitted, so all peaks\n'
                                'move and broaden together; areas stay free. Doublet partners keep their own link.\n'
                                'Untick to fit each peak\'s width and position on its own.')
        self.c_first.toggled.connect(ctl.set_link_first)
        s.body.addWidget(self.c_first)
        self.rules_text = muted('')
        s.body.addWidget(self.rules_text)
        self.peaks_hint = muted('')
        s.body.addWidget(self.peaks_hint)
        self.partner_text = muted('')
        self.partner_btn = link_button('Add partners', ctl.add_all_partners)
        prow = QtWidgets.QHBoxLayout()
        prow.addWidget(self.partner_text, 1)
        prow.addWidget(self.partner_btn, 0, QtCore.Qt.AlignTop)
        s.body.addLayout(prow)
        self.cards_lay = QtWidgets.QVBoxLayout()
        self.cards_lay.setSpacing(7)
        s.body.addLayout(self.cards_lay)
        self.lay.addWidget(s)

    def _fill_states(self):
        m = self.states_menu
        m.clear()
        sp = self.ctl.sp
        name = sp.spec.line if sp else ''
        st = library.states(name)
        if not st:
            a = m.addAction('No typical states stored for this core level' if name else 'Choose the core level first (step 2)')
            a.setEnabled(False)
            return
        ln = library.line(name)
        head = m.addAction(f'{ln.strong() if ln and ln.doublet else name}: typical positions (to refine)')
        head.setEnabled(False)
        for label, be, note in st:
            a = m.addAction(f'{label}    {be:.1f} eV' + (f'    — {note}' if note else ''))
            a.triggered.connect(lambda _=False, l=label, b=be: self.ctl.add_state(l, b))

    def _load_peaks(self, sp, result, fitted, selected):
        spec = sp.spec
        kind = spec.background.kind
        self.s_peaks.setVisible(kind not in ONSET_KINDS)
        self.b_states.setVisible(sp.is_be())
        self._cards(spec.peaks, result, spec, fitted, selected)
        general = []
        defaults = default_rules()
        for key, rule in spec.rules.items():
            if rule != defaults[key]:
                name, unit = VARIABLES[key]
                words = limits.describe(NO_LOCAL, rule, unit.replace('×', '')) or 'free'
                general.append(f'{name.split(" (")[0].lower()} {words}')
        self.rules_text.setText('Limits for all peaks: ' + ', '.join(general) + '.')
        self.rules_text.setVisible(bool(general))
        no_peaks_needed = kind == 'fermi'
        if not spec.peaks:
            self.peaks_hint.setText('A Fermi edge needs no peaks: go straight to Fit.' if no_peaks_needed else
                                    'Double-click a peak top in the plot, or let LG4X suggest start peaks. '
                                    'Then drag the round handle to move a peak and the square handles to change its width.')
        self.peaks_hint.setVisible(not spec.peaks)
        self.c_first.blockSignals(True)
        self.c_first.setChecked(bool(spec.options.link_first))
        self.c_first.blockSignals(False)
        self.b_clear_peaks.setVisible(bool(spec.peaks))
        ln = library.line(spec.line)
        alone = [p for p in spec.peaks if p.role == 'peak' and p.link_to is None and
                 not any(q.link_to == p.uid for q in spec.peaks)]
        show = bool(ln and ln.doublet and alone and sp.is_be())
        self.partner_text.setVisible(show)
        self.partner_btn.setVisible(show)
        if show:
            self.partner_text.setText(f'{ln.name} is a spin-orbit doublet: every state has a second line '
                                      f'{ln.splitting:g} eV higher with {ln.ratio:.2g}× the area.')
        self.s_peaks.set_done(bool(spec.peaks) or no_peaks_needed)

    def _cards(self, peaks, result, spec, fitted, selected):
        uids = [p.uid for p in peaks]
        if uids != list(self.cards.keys()):
            for c in self.cards.values():
                self.cards_lay.removeWidget(c)
                c.deleteLater()
            self.cards = {}
            for i, p in enumerate(peaks):
                c = PeakCard(self.ctl, p, i)
                self.cards[p.uid] = c
                self.cards_lay.addWidget(c)
        res = {p.uid: p for p in result.peaks} if result is not None else {}
        for i, p in enumerate(peaks):
            self.cards[p.uid].load(p, i, res.get(p.uid), fitted, p.uid == selected, spec)

    # ================================================================== 4  fit
    def _build_fit(self):
        s = self.s_fit = Section(4, 'Fit')
        self.b_fit = QtWidgets.QPushButton('Fit')
        self.b_fit.setObjectName('primary')
        self.b_fit.setToolTip('Adjust every value that is not held to match the data (Ctrl+Return)')
        self.b_fit.clicked.connect(self.ctl.fit)
        self.b_set = QtWidgets.QToolButton()
        self.b_set.setObjectName('more')
        self.b_set.setText('Settings')
        self.b_set.setPopupMode(QtWidgets.QToolButton.InstantPopup)
        self.set_menu = QtWidgets.QMenu(self.b_set)
        self.b_set.setMenu(self.set_menu)
        self.set_menu.aboutToShow.connect(self._fill_settings)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(self.b_fit, 1)
        row.addWidget(self.b_set)
        s.body.addLayout(row)
        self.verdict = QtWidgets.QFrame()
        self.verdict.setObjectName('verdict')
        self.v_lay = QtWidgets.QVBoxLayout(self.verdict)
        self.v_lay.setContentsMargins(11, 9, 10, 10)
        self.v_lay.setSpacing(5)
        s.body.addWidget(self.verdict)
        self.lay.addWidget(s)

    def _fill_settings(self):
        m, ctl = self.set_menu, self.ctl
        m.clear()
        if ctl.sp is None:
            return
        o = ctl.sp.spec.options

        def choices(title, option, items):
            head = m.addAction(title)
            head.setEnabled(False)
            group = QtWidgets.QActionGroup(m)
            for key, text in items:
                a = m.addAction(text)
                a.setCheckable(True)
                a.setChecked(getattr(o, option) == key)
                group.addAction(a)
                a.triggered.connect(lambda _=False, k=key: ctl.set_option(option, k))

        def toggle(text, option):
            a = m.addAction(text)
            a.setCheckable(True)
            a.setChecked(getattr(o, option))
            a.triggered.connect(lambda on: ctl.set_option(option, on))

        choices('Weighting of the data points', 'weighting',
                (('auto', 'Automatic (counting statistics if the data are raw counts)'),
                 ('poisson', 'Counting statistics (1/√counts)'), ('none', 'None')))
        m.addSeparator()
        toggle('All Gaussian–Lorentzian peaks share one fitted mix', 'share_shape')
        toggle('Show the 95 % uncertainty band', 'band')
        toggle('Hold a value that ends on its limit, and refit', 'fix_at_bound')
        m.addSeparator()
        choices('Method', 'method', (('leastsq', 'Levenberg–Marquardt (default)'), ('least_squares', 'Trust region'),
                                     ('nelder', 'Nelder–Mead (slow, no error bars)')))

    def show_verdict(self, grade, head, notes, stale=False):
        while self.v_lay.count():
            w = self.v_lay.takeAt(0).widget()
            if w is not None:
                w.deleteLater()
        self.verdict.setProperty('grade', '' if stale else (grade or ''))
        restyle(self.verdict)
        h = QtWidgets.QLabel(head)
        h.setWordWrap(True)
        f = h.font()
        f.setBold(True)
        h.setFont(f)
        self.v_lay.addWidget(h)
        for n in notes:
            lab = QtWidgets.QLabel(('' if n.level == 'info' else '• ') + n.text)
            lab.setWordWrap(True)
            lab.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
            if n.level == 'info':
                lab.setProperty('muted', True)
            self.v_lay.addWidget(lab)
            if n.action and n.action in ACTION_TEXT and not stale:
                self.v_lay.addWidget(link_button(ACTION_TEXT[n.action], lambda _=False, nn=n: self.ctl.note_action(nn)))

    def _load_fit(self, sp, result, fitted, stale, diag):
        onset = sp.spec.background.kind in ONSET_KINDS
        self.b_fit.setText('Fit again' if (fitted and stale) else 'Fit')
        self.s_fit.set_done(fitted and not stale)
        if diag is not None and (fitted or onset):
            grade, head, notes = diag
            if stale and not onset:
                self.show_verdict(grade, 'You changed the model since the last fit. Fit again to update the verdict.', [], True)
            else:
                self.show_verdict(grade, head, notes)
        else:
            self.show_verdict('', 'Not fitted yet. The dashed curve shows your starting model.' if result is not None
                              else 'Not fitted yet.', [], True)

    # ================================================================== 5  results
    def _build_results(self):
        ctl = self.ctl
        s = self.s_res = Section(5, 'Results')
        self.table = QtWidgets.QTableWidget(0, 5)
        self.table.setHorizontalHeaderLabels(['Peak', 'Position', 'Width', 'Area', 'Share %'])
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self.table.setShowGrid(False)
        self.table.setVerticalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)
        self.table.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)
        hh = self.table.horizontalHeader()
        hh.setSectionResizeMode(0, QtWidgets.QHeaderView.Stretch)
        for c in range(1, 5):
            hh.setSectionResizeMode(c, QtWidgets.QHeaderView.ResizeToContents)
        hh.setDefaultAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
        self.table.horizontalHeaderItem(0).setTextAlignment(QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter)
        f = self.table.font()
        f.setPointSizeF(f.pointSizeF() * 0.93)
        self.table.setFont(f)
        self.table.itemSelectionChanged.connect(self._table_pick)
        s.body.addWidget(self.table)
        self.res_note = muted('')
        s.body.addWidget(self.res_note)
        self.b_copy = QtWidgets.QPushButton('Copy table')
        self.b_copy.clicked.connect(ctl.copy_table)
        self.b_comp = QtWidgets.QPushButton('Composition…')
        self.b_comp.setToolTip('Atomic percent from all fitted regions')
        self.b_comp.clicked.connect(ctl.composition_dialog)
        self.b_rep = QtWidgets.QPushButton('Save report…')
        self.b_rep.clicked.connect(ctl.save_report)
        s.body.addLayout(_row(self.b_copy, self.b_comp, self.b_rep))
        self.lay.addWidget(s)

    def _table_pick(self):
        rows = self.table.selectionModel().selectedRows()
        if rows and not self._loading:
            it = self.table.item(rows[0].row(), 0)
            if it is not None:
                self.ctl.select_peak(it.data(QtCore.Qt.UserRole))

    def _load_results(self, result, fitted, stale):
        t = self.table
        peaks = result.peaks if (result is not None and fitted and not stale) else []
        t.setRowCount(len(peaks))
        for r, p in enumerate(peaks):
            vals = [p.label, pm(p.center, p.center_err), pm(p.fwhm, p.fwhm_err), pm(p.area, p.area_err),
                    pm(p.percent, p.percent_err, maxdig=2) if np.isfinite(p.percent) else 'feature']
            for c, v in enumerate(vals):
                it = QtWidgets.QTableWidgetItem(v)
                it.setData(QtCore.Qt.UserRole, p.uid)
                if c:
                    it.setTextAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
                t.setItem(r, c, it)
        t.resizeRowsToContents()
        if peaks:                    # never clip a column: the panel widens if the numbers need it
            fm = t.fontMetrics()
            name_w = max(fm.horizontalAdvance(p.label) for p in peaks) + 18
            t.setMinimumWidth(min(name_w, 150) + sum(t.columnWidth(c) for c in range(1, 5)) + 6)
        h = t.horizontalHeader().height() + sum(t.rowHeight(r) for r in range(t.rowCount())) + 6
        t.setFixedHeight(max(h, t.horizontalHeader().height() + 30))
        t.setVisible(bool(peaks))
        ok = bool(result is not None and fitted and not stale)
        for b in (self.b_copy, self.b_rep):
            b.setEnabled(ok)
        if not fitted:
            self.res_note.setText('Values with error bars appear here after a fit.')
        elif stale:
            self.res_note.setText('The model changed since the last fit; fit again to see results.')
        elif not peaks:
            self.res_note.setText('See the verdict above for the fitted values.')
        else:
            self.res_note.setText('Position and width in eV. Errors are ± one standard deviation from the fit. '
                                  'Share is the part of the total peak area.')
        self.s_res.set_done(ok)

    # ================================================================== refresh
    def load(self, sp, result, fitted, stale, selected, recommendation=None, diag=None, survey=None):
        """Show everything for this spectrum.

        result: the current preview or fit (may be None); survey: the survey state of a wide scan, or None."""
        self._loading = True
        try:
            for s in (self.s_scale, self.s_range, self.s_peaks, self.s_fit, self.s_res):
                s.setEnabled(sp is not None)
            if sp is None:
                self.s_survey.setVisible(False)
                self.s_peaks.setVisible(True)
                self._cards([], None, None, False, None)
                self.show_verdict('', 'Open a spectrum to begin.', [], True)
                self.table.setRowCount(0)
                self.res_note.setText('')
                return
            self._load_scale(sp)
            self._load_survey(survey)
            self._load_range(sp, result, recommendation)
            self._load_peaks(sp, result, fitted and not stale, selected)
            self._load_fit(sp, result, fitted, stale, diag)
            self._load_results(result, fitted, stale)
        finally:
            self._loading = False

    def live(self, sp, result, selected):
        """Cheap update while dragging: the numbers on the cards and the range fields only."""
        self._loading = True
        try:
            res = {p.uid: p for p in result.peaks} if result is not None else {}
            for i, p in enumerate(sp.spec.peaks):
                if p.uid in self.cards:
                    self.cards[p.uid].load(p, i, res.get(p.uid), False, p.uid == selected, sp.spec)
            if result is not None:
                a, b = float(np.min(result.x)), float(np.max(result.x))
                first, second = (b, a) if sp.is_be() else (a, b)
                self.x_hi.show_value(first)
                self.x_lo.show_value(second)
        finally:
            self._loading = False
