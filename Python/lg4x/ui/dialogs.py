"""Dialogs: peak links, limits (general and per peak), energy calibration, composition, window size."""
from __future__ import annotations

import numpy as np
from PyQt5 import QtCore, QtGui, QtWidgets

from .. import library, plotting, quant
from ..engine import limits
from ..model import (BACKGROUNDS, BG_CONSTANTS, BG_DEFAULTS, BG_VARIABLES, LINK_FIELDS, VARIABLES, P, Rule,
                     default_rules)
from ..report import pm
from .widgets import NumberEdit, compact, muted


def note(text):
    """A wrapped explanatory paragraph for a dialog.

    Unlike ``widgets.muted`` (made for the scrolling step panel) it reports its wrapped height to the
    layout, so a dialog is sized for its text and its rows are not squeezed."""
    lab = QtWidgets.QLabel(text)
    lab.setProperty('muted', True)
    lab.setWordWrap(True)
    lab.setMinimumWidth(520)
    lab.setSizePolicy(QtWidgets.QSizePolicy.Preferred, QtWidgets.QSizePolicy.MinimumExpanding)
    return lab


# --------------------------------------------------------------------------
# limits
# --------------------------------------------------------------------------
P_AUTO = P(0.0)          # a value without a local limit, to describe what the general rule gives
MODE_TEXT = {'free': 'Free', 'hold': 'Hold', 'range': 'Between', 'delta': 'Within ±'}


class LimitRow:
    """One row of a limits table: a mode menu and the fields that mode needs.

    Used for a general rule (modes free / hold / range / deviation) and for a single value of one peak,
    where the first choice is to follow the general rule."""

    def __init__(self, grid, row, title, unit, auto_text=None, present=None):
        self.unit = unit
        self.auto = auto_text is not None
        self.name = QtWidgets.QLabel(title)
        grid.addWidget(self.name, row, 0)
        if present is not None:
            grid.addWidget(muted(present, False), row, 1)
        self.mode = compact(QtWidgets.QComboBox(), 14)
        if self.auto:
            self.mode.addItem(f'General rule ({auto_text})', 'auto')
        for key in ('free', 'hold', 'range', 'delta'):
            self.mode.addItem(MODE_TEXT[key], key)
        self.lo, self.hi, self.dev = self._field(), self._field(), self._field()
        self.to = muted('and', False)
        self.rel = QtWidgets.QComboBox()
        self.rel.addItem(unit or 'absolute', False)
        self.rel.addItem('%', True)
        box = QtWidgets.QHBoxLayout()
        box.setSpacing(6)
        for w in (self.lo, self.to, self.hi, self.dev, self.rel):
            box.addWidget(w)
        self.unit_lab = muted(unit, False)
        box.addWidget(self.unit_lab)
        box.addStretch(1)
        grid.addWidget(self.mode, row, 2)
        grid.addLayout(box, row, 3)
        self.mode.currentIndexChanged.connect(self._show)
        self._show()

    def _field(self):
        e = QtWidgets.QLineEdit()
        e.setValidator(QtGui.QDoubleValidator())
        e.setAlignment(QtCore.Qt.AlignRight)
        e.setFixedWidth(e.fontMetrics().horizontalAdvance('0000.000') + 22)
        e.setMinimumHeight(e.fontMetrics().height() + 14)
        e.setPlaceholderText('none')
        return e

    def _show(self):
        m = self.mode.currentData()
        for w in (self.lo, self.to, self.hi):
            w.setVisible(m == 'range')
        self.unit_lab.setVisible(m == 'range' and bool(self.unit))
        for w in (self.dev, self.rel):
            w.setVisible(m == 'delta')

    @staticmethod
    def _num(edit):
        try:
            return float(edit.text().replace(',', '.'))
        except ValueError:
            return None

    def load(self, mode, lo, hi, delta, relative):
        self.mode.setCurrentIndex(max(self.mode.findData(mode), 0))
        self.lo.setText('' if lo is None else f'{lo:g}')
        self.hi.setText('' if hi is None else f'{hi:g}')
        self.dev.setText('' if delta is None else f'{(100 * delta if relative else delta):g}')
        self.rel.setCurrentIndex(1 if relative else 0)
        self._show()

    def value(self):
        """(mode, lo, hi, delta, relative).  An incomplete range or deviation falls back to free / the rule."""
        m = self.mode.currentData()
        lo, hi, dev, rel = self._num(self.lo), self._num(self.hi), self._num(self.dev), bool(self.rel.currentData())
        if m == 'range' and lo is None and hi is None:
            m = 'auto' if self.auto else 'free'
        if m == 'delta' and (dev is None or dev <= 0):
            m = 'auto' if self.auto else 'free'
        if m == 'delta' and rel:
            dev = dev / 100.0
        return (m, lo if m == 'range' else None, hi if m == 'range' else None, abs(dev) if m == 'delta' else None,
                rel if m == 'delta' else False)


LIMIT_HELP = ('Free: only physical limits apply.  Hold: not fitted.  Between: kept inside two values.  '
              'Within ±: kept that close to the value it has when you press Fit (an amount, or a percentage of it).')


class RulesDialog(QtWidgets.QDialog):
    """General limits for all peaks of the region (FitSpec.rules)."""

    def __init__(self, spec, parent=None):
        super().__init__(parent)
        self.setWindowTitle('Limits for all peaks')
        lay = QtWidgets.QVBoxLayout(self)
        lay.setSpacing(10)
        lay.addWidget(note('These limits apply to every peak in this region. A peak can have its own limit '
                            '(··· on the peak card → Limits), which then takes precedence.'))
        grid = QtWidgets.QGridLayout()
        grid.setHorizontalSpacing(12)
        grid.setVerticalSpacing(7)
        self.rows = {}
        r = 0
        for title, keys in (('Peak values', ('center', 'fwhm', 'area', 'mix', 'lfwhm', 'asym')),
                            ('Links between peaks (spin-orbit doublets, fixed separations)', ('split', 'ratio', 'wratio'))):
            head = QtWidgets.QLabel(title)
            f = head.font()
            f.setBold(True)
            head.setFont(f)
            grid.addWidget(head, r, 0, 1, 4)
            r += 1
            for k in keys:
                name, unit = VARIABLES[k]
                self.rows[k] = LimitRow(grid, r, name, unit if unit != '×' else '')
                rule = spec.rule(k)
                self.rows[k].load(rule.mode, rule.lo, rule.hi, rule.delta, rule.relative)
                r += 1
        grid.setColumnStretch(3, 1)
        lay.addLayout(grid)
        lay.addWidget(note(LIMIT_HELP))
        lay.addWidget(note('Links are exact (Hold) unless you relax them here: a splitting can differ slightly between '
                            'chemical environments, so "Within ± 0.2 eV" is a reasonable choice for it.'))
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel |
                                        QtWidgets.QDialogButtonBox.RestoreDefaults)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        bb.button(QtWidgets.QDialogButtonBox.RestoreDefaults).clicked.connect(self._defaults)
        lay.addWidget(bb)

    def _defaults(self):
        for k, rule in default_rules().items():
            self.rows[k].load(rule.mode, rule.lo, rule.hi, rule.delta, rule.relative)

    def rules(self):
        out = {}
        for k, row in self.rows.items():
            mode, lo, hi, delta, rel = row.value()
            out[k] = Rule(mode, lo, hi, delta, rel)
        return out


class PeakLimitsDialog(QtWidgets.QDialog):
    """Limits of one peak; each value can follow the general rule or have its own limit."""

    def __init__(self, spec, uid, parent=None):
        super().__init__(parent)
        pk = spec.peak(uid)
        self.setWindowTitle(f'Limits for {pk.name(spec.index(uid))}')
        lay = QtWidgets.QVBoxLayout(self)
        lay.setSpacing(10)
        lay.addWidget(note('Choose "General rule" to follow the limits set for all peaks, or give this value its own.'))
        grid = QtWidgets.QGridLayout()
        grid.setHorizontalSpacing(12)
        grid.setVerticalSpacing(7)
        for c, t in enumerate(('Value', 'Now', 'Limit', '')):
            grid.addWidget(muted(t, False), 0, c)
        self.rows = {}
        fields = [(f, f) for f in pk.fields()]
        fields += [(f, key) for f, key in LINK_FIELDS.items() if pk.link_to and getattr(pk, f) is not None]
        for r, (fld, key) in enumerate(fields, 1):
            p = getattr(pk, fld)
            name, unit = VARIABLES[key]
            rule = spec.rule(key)
            auto = limits.describe(P_AUTO, rule, unit if unit != '×' else '') or 'free'
            row = LimitRow(grid, r, name, unit if unit != '×' else '', auto_text=auto,
                           present=f'{p.value:.4g}' + (f' {unit}' if unit else ''))
            row.load(p.mode, p.min, p.max, p.delta, p.relative)
            self.rows[fld] = row
        grid.setColumnStretch(3, 1)
        lay.addLayout(grid)
        lay.addWidget(note(LIMIT_HELP))
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)

    def values(self):
        """{peak field: (mode, lo, hi, delta, relative)}"""
        return {fld: row.value() for fld, row in self.rows.items()}


class BackgroundDialog(QtWidgets.QDialog):
    """Control variables of the chosen background: start value, hold and limits of each one, plus the
    settings that are not fitted (end-point averaging, multi-start)."""

    def __init__(self, sp, shown, parent=None):
        super().__init__(parent)
        bg = sp.spec.background
        self.setWindowTitle(f'Background settings: {BACKGROUNDS[bg.kind][0]}')
        self.names = bg.variables()
        lay = QtWidgets.QVBoxLayout(self)
        lay.setSpacing(10)
        if self.names:
            if bg.kind == 'tougaard':
                intro = ('This background is computed from the data before the fit. Type a value to replace the '
                         'default shown in grey; tick Hold on B to use the typed B exactly.')
            else:
                intro = ('Each variable of the background starts from the value shown in grey (or an automatic one) '
                         'and is fitted. Type a start value to override it, tick Hold to keep it fixed, or give '
                         'limits it must stay within. Empty fields mean "default" and "no limit".')
            lay.addWidget(note(intro))
            grid = QtWidgets.QGridLayout()
            grid.setHorizontalSpacing(12)
            grid.setVerticalSpacing(7)
            for c, t in enumerate(('Variable', 'Now', 'Start value', 'Hold', 'Lower limit', 'Upper limit')):
                grid.addWidget(muted(t, False), 0, c)
            self.rows = {}
            for r, name in enumerate(self.names, 1):
                label, unit = BG_VARIABLES[name]
                user = bg.params.get(name)
                now = shown.get(name)
                grid.addWidget(QtWidgets.QLabel(f'{label}' + (f' ({unit})' if unit else '')), r, 0)
                grid.addWidget(muted(pm(now[0], now[1]) if now else '—', False), r, 1)
                constant = name in BG_CONSTANTS                   # set by the user, never fitted
                default = BG_DEFAULTS.get(name)
                start = self._field('auto' if default is None else f'{default:g}')
                lo, hi = self._field('none'), self._field('none')
                hold = QtWidgets.QCheckBox()
                held_by_default = constant or name == 'kt'         # the thermal width is held unless released
                if user is not None:
                    start.setText(f'{user.value:.6g}')
                    lo.setText('' if user.min is None else f'{user.min:g}')
                    hi.setText('' if user.max is None else f'{user.max:g}')
                hold.setChecked((not user.vary) if user is not None else held_by_default)
                if constant:
                    hold.setEnabled(False)
                    hold.setToolTip('A constant of the Tougaard cross-section: it is set here and not fitted.')
                    for w in (lo, hi):
                        w.setEnabled(False)
                        w.setPlaceholderText('')
                elif name == 'B' and bg.kind == 'tougaard':
                    hold.setToolTip('Unticked: B is chosen so that the background meets the high binding-energy end of '
                                    'the range.\nTicked: the typed value is used as it is.')
                    for w in (lo, hi):
                        w.setEnabled(False)
                        w.setPlaceholderText('')
                for c, w in enumerate((start, hold, lo, hi), 2):
                    grid.addWidget(w, r, c)
                grid.setRowMinimumHeight(r, start.minimumHeight() + 2)          # rows keep the height of their fields
                self.rows[name] = (start, hold, lo, hi, now[0] if now else None, held_by_default)
            grid.setColumnStretch(6, 1)
            lay.addLayout(grid)
        else:
            lay.addWidget(note('This background is computed from the data before the fit and has no fitted variables.'))
        form = QtWidgets.QFormLayout()
        self.avg = QtWidgets.QSpinBox()
        self.avg.setRange(1, 100)
        self.avg.setValue(int(bg.avg))
        self.avg.setToolTip('The intensity at each end of the fit range is the mean of this many points.\n'
                            'More points make the end levels less noisy; too many reach into a peak.')
        form.addRow('Points averaged at each end of the range', self.avg)
        self.multi = None
        if bg.kind == 'narrow_shirley':
            self.multi = QtWidgets.QCheckBox('Try several starting values and keep the best fit')
            self.multi.setChecked(sp.spec.options.multistart)
            self.multi.setToolTip('The narrow-Shirley step and the Tougaard part can stand in for each other, which gives '
                                  'the fit more than one solution.\nThis restarts it from several width / decay pairs.')
            form.addRow(self.multi)
        lay.addLayout(form)
        if bg.kind == 'narrow_shirley':
            lay.addWidget(note('Narrow-Shirley: the step is flat up to the width beyond a peak and then fades as a Gaussian '
                                'of the given decay. Width + 2 × decay should fit inside the range beyond the peaks; if it '
                                'does not, hold the width and decay at values from a wider scan of the same material.'))
        if any(n in self.names for n in BG_CONSTANTS):
            text = ('Tougaard cross-section: K(T) = B · T / ((C + C′T²)² + D·T²). The universal form is B = 2866, C = 1643, '
                    'C′ = 1 with D = 0; D = 1 changes it by less than 0.02 %. Three-parameter forms use C′ = −1 with B, C '
                    'and D of the material (polymers: 434, 551, 436).')
            if bg.kind == 'tougaard':
                text += (' Unless B is held, it is chosen so that the background meets the high binding-energy end of '
                         'the fit range; the typed B is then only a label for the start.')
            lay.addWidget(note(text))
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel |
                                        QtWidgets.QDialogButtonBox.RestoreDefaults)
        bb.button(QtWidgets.QDialogButtonBox.RestoreDefaults).setText('All automatic')
        bb.button(QtWidgets.QDialogButtonBox.RestoreDefaults).clicked.connect(self._automatic)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)

    def _field(self, placeholder):
        e = QtWidgets.QLineEdit()
        e.setValidator(QtGui.QDoubleValidator())
        e.setAlignment(QtCore.Qt.AlignRight)
        e.setFixedWidth(e.fontMetrics().horizontalAdvance('00000.0000') + 22)
        e.setMinimumHeight(e.fontMetrics().height() + 14)  # text + padding; a grid may not squeeze it
        e.setPlaceholderText(placeholder)
        return e

    def _automatic(self):
        for start, hold, lo, hi, _, held_by_default in getattr(self, 'rows', {}).values():
            for w in (start, lo, hi):
                w.clear()
            hold.setChecked(held_by_default)

    def values(self):
        """(params, avg, multistart): params maps a variable to its P, or to None for fully automatic."""
        def num(edit):
            try:
                return float(edit.text().replace(',', '.'))
            except ValueError:
                return None
        params = {}
        for name, (start, hold, lo, hi, now, held_by_default) in getattr(self, 'rows', {}).items():
            v, a, b, held = num(start), num(lo), num(hi), hold.isChecked()
            if v is None and a is None and b is None and held == held_by_default:
                params[name] = None
                continue
            if v is None:                           # held or limited without a typed value: keep the present one
                v = now if now is not None else BG_DEFAULTS.get(name, 0.02585 if name == 'kt' else 0.0)
            params[name] = P(float(v), vary=not held, min=a, max=b)
        return params, self.avg.value(), (self.multi.isChecked() if self.multi is not None else None)


class WindowSizeDialog(QtWidgets.QDialog):
    def __init__(self, width, height, available, parent=None):
        super().__init__(parent)
        self.setWindowTitle('Window size')
        lay = QtWidgets.QVBoxLayout(self)
        lay.addWidget(note(f'This screen offers {available.width()} × {available.height()} pixels.'))
        form = QtWidgets.QFormLayout()
        self.w = QtWidgets.QSpinBox()
        self.h = QtWidgets.QSpinBox()
        for box, v, hi in ((self.w, width, available.width()), (self.h, height, available.height())):
            box.setRange(800 if box is self.w else 560, max(hi, 800))
            box.setSingleStep(20)
            box.setValue(v)
            box.setSuffix(' px')
        form.addRow('Width', self.w)
        form.addRow('Height', self.h)
        lay.addLayout(form)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)

    def size(self):
        return self.w.value(), self.h.value()


# --------------------------------------------------------------------------
# links, calibration, composition
# --------------------------------------------------------------------------
class LinkDialog(QtWidgets.QDialog):
    def __init__(self, spec, uid, parent=None):
        super().__init__(parent)
        self.setWindowTitle('Link peak')
        pk = spec.peak(uid)
        ln = library.line(spec.line)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setSpacing(10)
        lay.addWidget(note(f'Make {pk.name(spec.index(uid))} follow another peak. A linked value is exact by '
                            'default, which makes the fit more stable. To let a link move a little (for example a '
                            'splitting within ±0.2 eV), set that under Limits.'))
        form = QtWidgets.QGridLayout()
        self.ref = QtWidgets.QComboBox()
        for i, p in enumerate(spec.peaks):
            if p.uid != uid:
                self.ref.addItem(p.name(i), p.uid)
        if pk.link_to:
            self.ref.setCurrentIndex(max(self.ref.findData(pk.link_to), 0))
        form.addWidget(QtWidgets.QLabel('Follow'), 0, 0)
        form.addWidget(self.ref, 0, 1, 1, 2)
        ref0 = spec.peak(self.ref.currentData()) if self.ref.count() else None
        d_shift = pk.link_shift.value if pk.link_shift is not None else (
            ln.splitting if (ln and ln.doublet) else (pk.center.value - ref0.center.value if ref0 else 0.0))
        d_area = pk.link_area.value if pk.link_area is not None else (ln.ratio if (ln and ln.doublet) else 1.0)
        self.c_shift = QtWidgets.QCheckBox('Separation')
        self.c_shift.setChecked(pk.link_shift is not None or pk.link_to is None)
        self.v_shift = NumberEdit(3, -100, 100, 0.1, 'eV', width=96)
        self.v_shift.show_value(d_shift)
        self.c_area = QtWidgets.QCheckBox('Area ratio')
        self.c_area.setChecked(pk.link_area is not None or (pk.link_to is None and bool(ln and ln.doublet)))
        self.v_area = NumberEdit(4, 0, 1000, 0.05, '×', width=96)
        self.v_area.show_value(d_area)
        self.c_width = QtWidgets.QCheckBox('Width ratio')
        self.c_width.setChecked(pk.link_width is not None or
                                (pk.link_to is None and (ln is None or library.partner_width_linked(ln))))
        self.v_width = NumberEdit(3, 0.01, 100, 0.05, '×', width=96)
        self.v_width.show_value(pk.link_width.value if pk.link_width is not None else 1.0)
        for r, (c, v, tip) in enumerate(((self.c_shift, self.v_shift, 'Position = reference + this value'),
                                         (self.c_area, self.v_area, 'Area = reference area × this value'),
                                         (self.c_width, self.v_width, 'Width = reference width × this value (1 = same width)')), 1):
            form.addWidget(c, r, 0)
            form.addWidget(v, r, 1)
            form.addWidget(muted(tip, False), r, 2)
        lay.addLayout(form)
        if ln and ln.doublet:
            lay.addWidget(note(f'{ln.name}: spin-orbit splitting {ln.splitting:g} eV, statistical area ratio '
                                f'{ln.ratio:.3g} ({ln.weak()} : {ln.strong()}). In some metals the weaker line is '
                                'broader; untick the width link if the fit shows it.'))
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        bb.button(QtWidgets.QDialogButtonBox.Ok).setEnabled(self.ref.count() > 0)
        lay.addWidget(bb)

    def values(self):
        """(reference uid, separation, area ratio, width ratio); None for a link that is switched off."""
        return (self.ref.currentData(), self.v_shift.value() if self.c_shift.isChecked() else None,
                self.v_area.value() if self.c_area.isChecked() else None,
                self.v_width.value() if self.c_width.isChecked() else None)


class CalibrateDialog(QtWidgets.QDialog):
    def __init__(self, sp, result, selected, parent=None):
        super().__init__(parent)
        self.setWindowTitle('Set the energy scale from a reference peak')
        lay = QtWidgets.QVBoxLayout(self)
        lay.setSpacing(10)
        lay.addWidget(note('Insulating samples charge, which moves every peak by the same amount. Choose a peak whose '
                            'true binding energy you know; LG4X shifts the whole scale so that it sits there.'))
        form = QtWidgets.QFormLayout()
        self.peak = QtWidgets.QComboBox()
        for p in result.peaks:
            self.peak.addItem(f'{p.label}  (now at {p.center:.2f} eV)', p.center)
        if selected:
            for i, p in enumerate(result.peaks):
                if p.uid == selected:
                    self.peak.setCurrentIndex(i)
        self.ref = QtWidgets.QComboBox()
        for name, be in library.REFERENCES:
            self.ref.addItem(f'{name}: {be:.1f} eV', be)
        self.ref.addItem('Other value', None)
        self.val = NumberEdit(3, -50, 20000, 0.1, 'eV', width=110)
        self.val.show_value(library.REFERENCES[0][1])
        self.ref.currentIndexChanged.connect(lambda i: self.val.show_value(self.ref.itemData(i)) if self.ref.itemData(i) is not None else None)
        centre = self.peak.currentData() or 0.0
        best = int(np.argmin([abs(centre - be) for _, be in library.REFERENCES]))
        self.ref.setCurrentIndex(best)
        self.val.show_value(library.REFERENCES[best][1])
        form.addRow('This peak', self.peak)
        form.addRow('is', self.ref)
        form.addRow('Binding energy', self.val)
        lay.addLayout(form)
        self.out = muted('')
        lay.addWidget(self.out)
        lay.addWidget(note('Adventitious carbon is convenient but its position varies between samples by several tenths '
                            'of an eV or more. Prefer a reference with known chemistry in the sample itself, and state '
                            'which one you used.'))
        for w in (self.peak, self.ref):
            w.currentIndexChanged.connect(self._update)
        self.val.valueChanged.connect(self._update)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        bb.button(QtWidgets.QDialogButtonBox.Ok).setText('Apply shift')
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)
        self._update()

    def delta(self):
        return float(self.val.value() - (self.peak.currentData() or 0.0))

    def _update(self, *_):
        self.out.setText(f'The scale will move by {self.delta():+.3f} eV.')


class BarStrip(QtWidgets.QWidget):
    """Composition at a glance: one horizontal bar per region."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.rows = []
        self.setMinimumHeight(30)

    def set_rows(self, rows):
        self.rows = rows
        self.setFixedHeight(max(30, 26 * len(rows) + 6))
        self.update()

    def paintEvent(self, e):
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        fm = p.fontMetrics()
        pal = self.palette()
        lab_w = max([fm.horizontalAdvance(q.line) for q in self.rows] + [40]) + 12
        val_w = fm.horizontalAdvance('100.0 %') + 10
        full = max(self.width() - lab_w - val_w, 40)
        for i, q in enumerate(self.rows):
            y = 4 + 26 * i
            p.setPen(pal.color(QtGui.QPalette.Text))
            p.drawText(QtCore.QRectF(0, y, lab_w - 8, 20), QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter, q.line)
            p.setPen(QtCore.Qt.NoPen)
            p.setBrush(pal.color(QtGui.QPalette.Window))
            p.drawRoundedRect(QtCore.QRectF(lab_w, y + 3, full, 14), 3, 3)
            p.setBrush(QtGui.QColor(plotting.peak_color(i)))
            p.drawRoundedRect(QtCore.QRectF(lab_w, y + 3, max(full * q.percent / 100.0, 2), 14), 3, 3)
            p.setPen(pal.color(QtGui.QPalette.Text))
            p.drawText(QtCore.QRectF(lab_w + full + 8, y, val_w, 20), QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter,
                       f'{q.percent:.1f} %')


class CompositionDialog(QtWidgets.QDialog):
    COLS = ['Region', 'Core level', 'Atomic %', 'Peak area', 'Sensitivity factor', 'Lines counted']

    def __init__(self, spectra, parent=None):
        super().__init__(parent)
        self.setWindowTitle('Composition')
        self.spectra = [s for s in spectra if s.result is not None and s.result.fitted and s.result.stats.get('area_total')]
        self.include = {s.uid: bool(library.line(s.spec.line)) for s in self.spectra}
        self.lines, self.both, self.rsf = {}, {}, {}
        self._busy = True
        lay = QtWidgets.QVBoxLayout(self)
        lay.setSpacing(10)
        lay.addWidget(note('Atomic percent from the fitted peak areas of each region, divided by the sensitivity factor '
                            'of its core level (Scofield, Al Kα, C 1s = 1). Tick the regions that belong to the same sample.'))
        self.table = QtWidgets.QTableWidget(len(self.spectra), len(self.COLS))
        self.table.setHorizontalHeaderLabels(self.COLS)
        self.table.verticalHeader().setVisible(False)
        self.table.setShowGrid(False)
        self.table.setSelectionMode(QtWidgets.QAbstractItemView.NoSelection)
        hh = self.table.horizontalHeader()
        hh.setDefaultAlignment(QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter)
        for c in range(len(self.COLS)):
            hh.setSectionResizeMode(c, QtWidgets.QHeaderView.Stretch if c == 5 else QtWidgets.QHeaderView.ResizeToContents)
        self.table.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)
        rowh = self.fontMetrics().height() + 18
        self.table.verticalHeader().setDefaultSectionSize(rowh)
        self.table.setMinimumHeight(hh.sizeHint().height() + rowh * max(len(self.spectra), 1) + 8)
        lay.addWidget(self.table, 1)
        self.bars = BarStrip()
        lay.addWidget(self.bars)
        row = QtWidgets.QHBoxLayout()
        self.exp = NumberEdit(2, -2, 2, 0.1, '')
        self.exp.show_value(0.0)
        self.exp.setToolTip('Divides each area by (kinetic energy)^n to account for analyser transmission and\n'
                            'electron escape depth. 0 = no correction. Ask your instrument scientist which value\n'
                            'suits your spectrometer; it needs the photon energy of each spectrum.')
        self.exp.committed.connect(lambda v: self.refresh())
        row.addWidget(muted('Kinetic-energy exponent n (advanced, 0 = off)', False))
        row.addWidget(self.exp)
        row.addStretch(1)
        b = QtWidgets.QPushButton('Copy table')
        b.clicked.connect(self.copy)
        row.addWidget(b)
        c = QtWidgets.QPushButton('Close')
        c.clicked.connect(self.accept)
        row.addWidget(c)
        lay.addLayout(row)
        self.note = muted('Error bars come from the fits only. Sensitivity factors and the missing transmission correction '
                          'typically add 10–20 %, so treat small differences with care.')
        lay.addWidget(self.note)
        self._build()
        self._busy = False
        self.refresh()
        need = sum(self.table.columnWidth(c) for c in range(5)) + 190
        self.resize(max(760, need), self.sizeHint().height())

    def _build(self):
        t = self.table
        for r, sp in enumerate(self.spectra):
            it = QtWidgets.QTableWidgetItem(sp.name.replace('Example: ', '') if sp.meta.get('demo') else sp.name)
            it.setFlags(QtCore.Qt.ItemIsUserCheckable | QtCore.Qt.ItemIsEnabled)
            it.setCheckState(QtCore.Qt.Checked if self.include[sp.uid] else QtCore.Qt.Unchecked)
            it.setData(QtCore.Qt.UserRole, sp.uid)
            t.setItem(r, 0, it)
            cb = compact(QtWidgets.QComboBox(), 7)
            cb.setEditable(True)
            x = sp.xc()
            names = [c.name for c in library.candidates(float(min(x)), float(max(x)), peak_at=float(x[int(np.argmax(sp.y))]))]
            if sp.spec.line and sp.spec.line not in names:
                names.insert(0, sp.spec.line)
            cb.addItems(names)
            cb.setCurrentText(sp.spec.line)
            cb.currentTextChanged.connect(lambda txt, u=sp.uid: self._set_line(u, txt))
            t.setCellWidget(r, 1, cb)
        t.itemChanged.connect(self._item)

    def _set_line(self, uid, txt):
        if library.line(txt.strip()):
            self.lines[uid] = txt.strip()
            self.rsf.pop(uid, None)
            self.both.pop(uid, None)
            self.refresh()

    def _set_both(self, uid, both):
        self.both[uid] = both
        self.rsf.pop(uid, None)
        self.refresh()

    def _item(self, it):
        if self._busy:
            return
        uid = self.table.item(it.row(), 0).data(QtCore.Qt.UserRole)
        if it.column() == 0:
            self.include[uid] = it.checkState() == QtCore.Qt.Checked
            self.refresh()
        elif it.column() == 4:
            try:
                self.rsf[uid] = float(it.text())
            except ValueError:
                self.rsf.pop(uid, None)
            self.refresh()

    def rows(self):
        use = [s for s in self.spectra if self.include.get(s.uid)]
        return quant.quantify(use, self.lines, self.both, self.rsf, self.exp.value())

    def refresh(self):
        self._busy = True
        rows_list = self.rows()
        rows = {q.uid: q for q in rows_list}
        t = self.table
        for r, sp in enumerate(self.spectra):
            q = rows.get(sp.uid)
            ln = library.line(self.lines.get(sp.uid, sp.spec.line))
            if ln is not None and ln.doublet and q is not None:           # the choice only exists for doublets
                wb = t.cellWidget(r, 5)
                if wb is None:
                    wb = compact(QtWidgets.QComboBox(), 12)
                    wb.currentIndexChanged.connect(lambda i, u=sp.uid: None if self._busy else self._set_both(u, i == 0))
                    t.setCellWidget(r, 5, wb)
                wb.blockSignals(True)
                wb.clear()
                wb.addItems([f'{ln.strong()} + {ln.j_weak}', f'{ln.strong()} only'])
                wb.setCurrentIndex(0 if q.both else 1)
                wb.blockSignals(False)
            else:
                if t.cellWidget(r, 5) is not None:
                    t.removeCellWidget(r, 5)
                it = QtWidgets.QTableWidgetItem('single line' if (ln is not None and q is not None) else '')
                it.setFlags(QtCore.Qt.ItemIsEnabled)
                t.setItem(r, 5, it)
            pct = (pm(q.percent, q.percent_err, maxdig=2) + (f'   ({q.note})' if 'counted in two' in q.note else '')) if q \
                else ('choose a core level' if ln is None else 'not included')
            vals = {2: pct, 3: pm(sp.result.stats['area_total'], sp.result.stats.get('area_total_err')),
                    4: f'{q.rsf:.4g}' if q else ('' if ln is None else f'{ln.rsf:.4g}')}
            for c, v in vals.items():
                it = QtWidgets.QTableWidgetItem(v)
                if c != 4:
                    it.setFlags(QtCore.Qt.ItemIsEnabled)
                else:
                    it.setToolTip('Double-click to type your own sensitivity factor')
                if c == 2 and q:
                    f = it.font()
                    f.setBold(True)
                    it.setFont(f)
                t.setItem(r, c, it)
        self.bars.set_rows(rows_list)
        self._busy = False

    def copy(self):
        lines = ['Region\tCore level\tAtomic %\tAtomic % error\tPeak area\tSensitivity factor']
        for q in self.rows():
            err = '' if q.percent_err is None else f'{q.percent_err:.3f}'
            lines.append(f'{q.spectrum}\t{q.line}\t{q.percent:.3f}\t{err}\t{q.area:.6g}\t{q.rsf:.4g}')
        QtWidgets.QApplication.clipboard().setText('\n'.join(lines))
