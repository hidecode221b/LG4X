"""The card of one peak in step 3: name, shape, position, width, limits and links."""
from __future__ import annotations

import numpy as np
from PyQt5 import QtCore, QtWidgets

from .. import library, plotting
from ..engine import limits
from ..model import SHAPES, VARIABLES
from ..report import pm
from .widgets import Combo, SpinBox, HoldButton, NumberEdit, Swatch, compact, muted, restyle

# the shape-specific value shown as a third field: shape -> (peak field, label, unit, decimals)
EXTRA = {'voigt': ('lfwhm', 'Lorentzian width', 'eV', 2), 'doniach': ('asym', 'Asymmetry', '', 3),
         'emg': ('tail', 'Tail length', 'eV', 2)}


class PeakCard(QtWidgets.QFrame):
    """Shows one peak and reports edits to the controller ``ctl`` (the main window)."""

    def __init__(self, ctl, peak, index, parent=None):
        super().__init__(parent)
        self.ctl, self.uid = ctl, peak.uid
        self._extra_field = 'lfwhm'
        self.setObjectName('card')
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(9, 7, 9, 8)
        lay.setSpacing(5)
        lay.addLayout(self._build_header(index))
        lay.addLayout(self._build_fields())
        self.info = muted('')            # area and share
        self.limitinfo = muted('')       # limits in force
        self.linkinfo = muted('')        # what this peak follows
        for w in (self.info, self.limitinfo, self.linkinfo):
            lay.addWidget(w)

    # ------------------------------------------------------------------ construction
    def _build_header(self, index):
        ctl = self.ctl
        top = QtWidgets.QHBoxLayout()
        top.setSpacing(6)
        self.swatch = Swatch()
        self.label = QtWidgets.QLineEdit()
        self.label.setObjectName('peakLabel')
        self.label.setPlaceholderText(f'Peak {index + 1}')
        self.label.setToolTip('Name of this peak, e.g. C–O. Used in the plot, the results and the report.')
        self.label.editingFinished.connect(lambda: ctl.set_peak_label(self.uid, self.label.text().strip()))
        self.shape = compact(Combo(), 12)
        for key, (name, tip) in SHAPES.items():
            self.shape.addItem(name, key)
            self.shape.setItemData(self.shape.count() - 1, tip, QtCore.Qt.ToolTipRole)
        self.shape.setToolTip('Peak shape')
        self.shape.activated.connect(lambda i: ctl.set_peak_shape(self.uid, self.shape.itemData(i)))
        self.more = QtWidgets.QToolButton()
        self.more.setObjectName('more')
        self.more.setText('···')
        self.more.setToolTip('More: limits, doublet partner, links, delete')
        self.more.setPopupMode(QtWidgets.QToolButton.InstantPopup)
        self.menu = QtWidgets.QMenu(self.more)
        self.more.setMenu(self.menu)
        self.menu.aboutToShow.connect(self._fill_menu)
        top.addWidget(self.swatch)
        top.addWidget(self.label, 3)
        top.addWidget(self.shape, 4)
        top.addWidget(self.more)
        return top

    def _build_fields(self):
        ctl = self.ctl
        grid = QtWidgets.QGridLayout()
        grid.setHorizontalSpacing(5)
        grid.setVerticalSpacing(2)
        self.pos = NumberEdit(2, -50, 20000, 0.1, 'eV')
        self.pos.setToolTip('Energy of the peak maximum')
        self.pos_hold = HoldButton('position')
        self.wid = NumberEdit(2, 0.05, 100, 0.05, 'eV')
        self.wid.setToolTip('Full width at half maximum (FWHM)')
        self.wid_hold = HoldButton('width')
        self.extra_lab = muted('', False)
        self.extra = NumberEdit(3, 0, 100, 0.05, 'eV')
        self.extra_hold = HoldButton('value')
        # labels above the fields: three compact groups side by side
        groups = ((muted('Position', False), self.pos, self.pos_hold),
                  (muted('Width (FWHM)', False), self.wid, self.wid_hold),
                  (self.extra_lab, self.extra, self.extra_hold))
        for col, (lab, field, hold) in enumerate(groups):
            grid.addWidget(lab, 0, 3 * col, 1, 2)
            grid.addWidget(field, 1, 3 * col)
            grid.addWidget(hold, 1, 3 * col + 1)
            grid.setColumnMinimumWidth(3 * col + 2, 8)
        grid.setColumnStretch(9, 1)
        self.pos.committed.connect(lambda v: ctl.set_peak_value(self.uid, 'center', v))
        self.wid.committed.connect(lambda v: ctl.set_peak_value(self.uid, 'fwhm', v))
        self.pos_hold.toggled.connect(lambda on: ctl.set_peak_hold(self.uid, 'center', on))
        self.wid_hold.toggled.connect(lambda on: ctl.set_peak_hold(self.uid, 'fwhm', on))
        self.extra.committed.connect(lambda v: ctl.set_peak_value(self.uid, self._extra_field, v))
        self.extra_hold.toggled.connect(lambda on: ctl.set_peak_hold(self.uid, self._extra_field, on))
        return grid

    def mousePressEvent(self, e):
        self.ctl.select_peak(self.uid)
        super().mousePressEvent(e)

    def _fill_menu(self):
        m, ctl, uid = self.menu, self.ctl, self.uid
        m.clear()
        spec = ctl.sp.spec
        pk = spec.peak(uid)
        ln = library.line(spec.line)
        m.addAction('Limits for this peak…').triggered.connect(lambda: ctl.peak_limits_dialog(uid))
        m.addSeparator()
        if ln is not None and ln.doublet:
            a = m.addAction(f'Add spin-orbit partner ({ln.weak()}, +{ln.splitting:g} eV, area ×{ln.ratio:.3g})')
            a.triggered.connect(lambda: ctl.add_partner(uid))
            a.setEnabled(pk.link_to is None)
        m.addAction('Link to another peak…').triggered.connect(lambda: ctl.link_dialog(uid))
        a = m.addAction('Remove link')
        a.setEnabled(pk.link_to is not None)
        a.triggered.connect(lambda: ctl.unlink(uid))
        m.addSeparator()
        a = m.addAction('Background feature (leave out of percentages)')
        a.setCheckable(True)
        a.setChecked(pk.role == 'feature')
        a.triggered.connect(lambda on: ctl.set_peak_role(uid, 'feature' if on else 'peak'))
        a = m.addAction('Hold area')
        a.setCheckable(True)
        a.setChecked(self._held(pk.area, spec.rule('area')))
        a.triggered.connect(lambda on: ctl.set_peak_hold(uid, 'area', on))
        if pk.shape == 'gl':
            a = m.addAction('Hold the Gaussian–Lorentzian mix of this peak')
            a.setCheckable(True)
            a.setChecked(self._held(pk.mix, spec.rule('mix')))
            a.triggered.connect(lambda on: ctl.set_peak_hold(uid, 'mix', on))
        m.addSeparator()
        m.addAction('Duplicate').triggered.connect(lambda: ctl.duplicate_peak(uid))
        m.addAction('Delete').triggered.connect(lambda: ctl.remove_peak(uid))

    # ------------------------------------------------------------------ display
    @staticmethod
    def _held(p, rule):
        return limits.effective(p, rule)[0] == 'hold'

    def load(self, peak, index, pres, fitted, selected, spec):
        """Show the peak.  ``pres`` is its PeakResult from the current preview or fit (or None)."""
        self.swatch.set_color(plotting.peak_color(peak.color))
        if not self.label.hasFocus():
            self.label.setText(peak.label)
        self.label.setPlaceholderText(f'Peak {index + 1}')
        self.shape.setCurrentIndex(max(self.shape.findData(peak.shape), 0))
        linked = peak.link_to is not None and spec.peak(peak.link_to) is not None
        self.pos.show_value(pres.center if pres else peak.center.value)
        show_fit_width = pres is not None and np.isfinite(pres.fwhm) and peak.shape != 'voigt'
        self.wid.show_value(pres.fwhm if show_fit_width else peak.fwhm.value)
        self.wid.setToolTip('Gaussian width (FWHM): instrument and disorder broadening' if peak.shape == 'voigt'
                            else 'Full width at half maximum (FWHM)')
        self.pos_hold.show_state(self._held(peak.center, spec.rule('center')))
        self.wid_hold.show_state(self._held(peak.fwhm, spec.rule('fwhm')))
        follows_pos = linked and peak.link_shift is not None       # these two follow the reference peak
        follows_wid = linked and peak.link_width is not None
        self.pos.setEnabled(not follows_pos)
        self.pos_hold.setVisible(not follows_pos)
        self.wid.setEnabled(not follows_wid)
        self.wid_hold.setVisible(not follows_wid)
        self._load_extra(peak, spec)
        self._load_info(peak, pres, fitted)
        self._load_limits(peak, spec, follows_pos, follows_wid)
        self._load_link(peak, spec, linked, fitted)
        if self.property('selected') != bool(selected):
            self.setProperty('selected', bool(selected))
            restyle(self)

    def _load_extra(self, peak, spec):
        extra = EXTRA.get(peak.shape)
        for w in (self.extra_lab, self.extra, self.extra_hold):
            w.setVisible(extra is not None)
        if extra is None:
            return
        fld, label, unit, decimals = extra
        p = getattr(peak, fld)
        self._extra_field = fld
        self.extra_lab.setText(label)
        self.extra.setDecimals(decimals)
        self.extra.setSuffix((' ' + unit) if unit else '')
        self.extra.show_value(p.value)
        self.extra_hold.show_state(self._held(p, spec.rule(fld)))

    def _load_info(self, peak, pres, fitted):
        if pres is None:
            self.info.setText('')
            return
        area = pm(pres.area, pres.area_err if fitted else None)
        if peak.role == 'feature':
            txt = f'Area {area}  ·  background feature'
        else:
            txt = f'Area {area}  ·  {pm(pres.percent, pres.percent_err if fitted else None, maxdig=2)} %'
        if peak.shape == 'voigt' and np.isfinite(pres.fwhm):
            txt += f'  ·  total width {pres.fwhm:.2f} eV'
        self.info.setText(txt)

    def _load_limits(self, peak, spec, follows_pos, follows_wid):
        """One line naming the limits in force (other than the Hold buttons, which show themselves)."""
        bits = []
        for fld in peak.fields():
            if (fld == 'center' and follows_pos) or (fld == 'fwhm' and follows_wid):
                continue
            p = getattr(peak, fld)
            name, unit = VARIABLES[fld]
            words = limits.describe(p, spec.rule(fld), unit)
            if words and not (words == 'held' and fld in ('center', 'fwhm', self._extra_field)):
                bits.append(f'{name.split(" (")[0].lower()} {words}')
        self.limitinfo.setText('Limits: ' + ', '.join(bits))
        self.limitinfo.setVisible(bool(bits))

    def _load_link(self, peak, spec, linked, fitted):
        self.linkinfo.setVisible(linked)
        if not linked:
            return
        ref = spec.peak(peak.link_to)
        bits = []
        for fld, key, fmt in (('link_shift', 'split', '{:+.4g} eV'), ('link_area', 'ratio', 'area ×{:.3g}'),
                              ('link_width', 'wratio', 'width ×{:.3g}')):
            p = getattr(peak, fld)
            if p is None:
                continue
            lim = limits.describe(p, spec.rule(key), VARIABLES[key][1].replace('×', ''))
            if lim == 'held':
                text = 'same width' if (fld == 'link_width' and abs(p.value - 1) < 1e-9) else fmt.format(p.value)
            else:                                       # a link that is fitted: show its error and its limit
                text = fmt.format(p.value)
                if fitted and p.stderr:
                    text += f' ± {p.stderr:.2g}'
                text += f' (fitted, {lim})' if lim else ' (fitted)'
            bits.append(text)
        self.linkinfo.setText(f'Follows {ref.name(spec.index(ref.uid))}: ' + ', '.join(bits))
