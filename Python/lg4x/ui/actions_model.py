"""Actions that edit the model of the current spectrum: steps 1 to 3 and the survey tools.

``ModelActions`` is mixed into the main window.  Every method changes ``self.sp.spec`` through
``self.edit(fn)``, which records an undo step, marks the last fit as outdated and refreshes the
display.  Methods starting with ``_`` are connected to plot gestures.
"""
from __future__ import annotations

import copy

import numpy as np
from PyQt5 import QtWidgets

from .. import assist, engine, library, project
from ..engine import limits, onset
from ..model import LINK_FIELDS, ONSET_KINDS, Background, P, Peak, SplineNode, new_uid
from .dialogs import BackgroundDialog, CalibrateDialog, LinkDialog, PeakLimitsDialog, RulesDialog

# background parameters that are energies and therefore move with the energy scale
ENERGY_PARAMS = ('ef', 'pos') + onset.WINDOWS


def transform_spec(spec, a, b):
    """Move every energy in a model to a new scale x -> a x + b (a is +1 or -1).

    Used when the displayed energy scale changes: a charging shift, a new photon energy, or kinetic
    energies being turned into binding energies (a = -1)."""
    def move(v):
        return None if v is None else a * v + b

    for pk in spec.peaks:
        c = pk.center
        c.value = move(c.value)
        lo, hi = move(c.min), move(c.max)
        c.min, c.max = (hi, lo) if a < 0 else (lo, hi)
        if a < 0 and pk.link_shift is not None:            # a separation changes sign when the axis is mirrored
            s = pk.link_shift
            s.value = -s.value
            s.min, s.max = (None if s.max is None else -s.max), (None if s.min is None else -s.min)
    spec.x0, spec.x1 = move(spec.x0), move(spec.x1)
    bg = spec.background
    for name in ENERGY_PARAMS:
        if name in bg.params:
            bg.params[name].value = move(bg.params[name].value)
    for node in bg.nodes:
        node.x = move(node.x)
    if a < 0:
        bg.side = -bg.side


class ModelActions:
    # ================================================================== step 1: energy scale
    def _change_scale(self, change):
        """Run ``change(spectrum)``, which alters how the energy axis is displayed, and move the model,
        the view and the caches with it.  One undo step."""
        sp = self.sp
        if sp is None:
            return
        old = sp.xc().copy()
        self._push_undo()
        self._gesture = True                               # the edit below belongs to the same undo step
        change(sp)
        new = sp.xc()
        a = 1.0 if (new[-1] - new[0]) * (old[-1] - old[0]) > 0 else -1.0
        b = float(new[0] - a * old[0])
        self.plot.transform_view(a, b)
        for cache in (self._survey, self._rec):
            cache.pop(sp.uid, None)
        if sp.is_be() and not sp.spec.line:                # e.g. kinetic energies just became binding energies
            sp.spec.line = project.recognise_line(sp)
        self.edit(lambda s: transform_spec(s, a, b))

    def set_shift(self, value):
        if self.sp is not None and abs(float(value) - self.sp.spec.shift) > 1e-12:
            self._change_scale(lambda sp: setattr(sp.spec, 'shift', float(value)))

    def set_photon_energy(self, value):
        """Photon energy in eV; 0 means unknown.  Kinetic-energy data switch to binding energy with it."""
        sp = self.sp
        hv = float(value) if value and value > 0 else None
        if sp is not None and hv != sp.hv:
            self._change_scale(lambda s: setattr(s, 'hv', hv))
            if sp.axis == 'KE':
                self.plot.fit_view()
                self.statusBar().showMessage('Shown in binding energy.' if hv else 'Shown in kinetic energy.', 6000)

    def set_work_function(self, value):
        if self.sp is not None and abs(float(value) - self.sp.wf) > 1e-12:
            self._change_scale(lambda s: setattr(s, 'wf', float(value)))

    def set_axis(self, kind):
        """Declare what the energy column of the file contains: 'BE', 'KE' or 'PE'."""
        sp = self.sp
        if sp is None or kind == sp.axis:
            return

        def change(s):
            s.axis = kind
            if not s.is_be():
                s.spec.line = ''
        self._change_scale(change)
        if not sp.spec.peaks and sp.result is None:        # nothing built yet: start from the suitable background
            rec = assist.recommend_background(sp)
            sp.spec.background = Background(rec[0])
        self.plot.fit_view()
        self.refresh()

    def calibrate_dialog(self):
        sp, res = self.sp, self._shown
        if sp is None or res is None or not res.peaks:
            QtWidgets.QMessageBox.information(self, 'Energy scale', 'Add (and ideally fit) the reference peak first; then '
                                                                   'choose it here and say where it should be.')
            return
        dlg = CalibrateDialog(sp, res, self.selected, self)
        if dlg.exec_():
            # on a kinetic-energy scale a positive shift lowers the displayed energies
            self.set_shift(sp.spec.shift + (dlg.delta() if sp.shown_axis() != 'KE' else -dlg.delta()))

    # ================================================================== survey scans
    def _survey_state(self, sp):
        """Labels, estimated shift and display options of a survey scan (identified on first use)."""
        if sp.uid not in self._survey:
            state = {'labels': None, 'shift': 0.0, 'show': True, 'marks': '', 'outside': [], 'hv': sp.hv}
            try:
                state['labels'], state['shift'] = assist.identify_survey(sp)
                state['outside'] = assist.auger_outside(sp, state['labels'], state['shift'])
            except Exception:
                state['labels'] = []
            self._survey[sp.uid] = state
        return self._survey[sp.uid]

    def identify_survey(self):
        sp = self.sp
        if sp is None:
            return
        old = self._survey.pop(sp.uid, None)
        state = self._survey_state(sp)
        if old:
            state['marks'] = old['marks']
        state['show'] = True
        self.refresh()
        n = len(state['labels'] or [])
        self.statusBar().showMessage(f'{n} peak{"s" if n != 1 else ""} labelled.' if n else
                                     'No peak could be matched to a common core level.', 6000)

    def set_survey_labels(self, on):
        if self.sp is not None:
            self._survey_state(self.sp)['show'] = bool(on)
            self.refresh()

    def set_markers(self, text):
        """Mark all core levels of the typed elements (e.g. 'Ti O C') on the plot."""
        if self.sp is None:
            return
        sp = self.sp
        state = self._survey_state(sp)
        if text.strip() == state['marks']:
            return
        state['marks'] = text.strip()
        self.refresh()
        # say once what could not be drawn
        known = {ln.element.lower(): ln.element for ln in library.LINES.values()}
        tokens = state['marks'].replace(',', ' ').split()
        unknown = [t for t in tokens if t.lower() not in known]
        elements = [known[t.lower()] for t in tokens if t.lower() in known]
        x = sp.xc()
        beyond = [f'{el} {t} at {pos:.0f} eV' for el, t, pos in assist.auger_positions(sp, elements, state['shift'])
                  if not float(min(x)) <= pos <= float(max(x))]
        if unknown:
            self.statusBar().showMessage('Not an element symbol: ' + ', '.join(unknown), 8000)
        elif beyond:
            self.statusBar().showMessage('Outside this scan: ' + ', '.join(beyond), 8000)
        elif elements and not sp.hv:
            self.statusBar().showMessage('Enter the photon energy in step 1 to mark Auger lines.', 8000)
        else:
            self.statusBar().clearMessage()

    def _markers(self, sp):
        """[(energy, name)] of the core levels and Auger lines of the marked elements inside the spectrum.

        Auger lines (named '… (Auger)') appear at hv - kinetic energy and therefore need the photon energy."""
        state = self._survey.get(sp.uid)
        if not state or not state['marks']:
            return []
        x = sp.xc()
        lo, hi = float(min(x)), float(max(x))
        known = {ln.element.lower(): ln.element for ln in library.LINES.values()}
        out = []
        for token in state['marks'].replace(',', ' ').split():
            el = known.get(token.lower())
            if el is None:
                continue
            out += [(ln.be + state['shift'], ln.strong()) for ln in library.lines_of(el)
                    if lo <= ln.be + state['shift'] <= hi]
            out += [(pos, f'{el} {t} (Auger)') for _, t, pos in assist.auger_positions(sp, [el], state['shift'])
                    if lo <= pos <= hi]
        return out

    def copy_survey(self):
        state = self._survey.get(self.sp.uid) if self.sp else None
        if not state or not state['labels']:
            return
        rows = ['Energy (eV)\tAssignment'] + [f'{b:.1f}\t{n}' for b, _, n in state['labels']]
        rows.append(f'Estimated overall shift (eV)\t{state["shift"]:+.2f}')
        QtWidgets.QApplication.clipboard().setText('\n'.join(rows))
        self.statusBar().showMessage('List copied.', 5000)

    # ================================================================== step 2: range and background
    def set_line(self, name):
        sp = self.sp
        if sp is None or name == sp.spec.line:
            return
        if name and library.line(name) is None:
            self.statusBar().showMessage(f'"{name}" is not a known core level; try for example "Ti 2p".', 6000)
            self.refresh()
            return
        self.edit(lambda s: setattr(s, 'line', name))

    def set_range(self, a, b):
        sp = self.sp
        x = sp.xc()
        lo, hi = float(min(x[0], x[-1])), float(max(x[0], x[-1]))
        a, b = float(np.clip(min(a, b), lo, hi)), float(np.clip(max(a, b), lo, hi))
        if b - a < 8 * abs(x[1] - x[0]):
            self.refresh()
            return
        self._rec.pop(sp.uid, None)
        self.edit(lambda s: (setattr(s, 'x0', a), setattr(s, 'x1', b)))

    def _range_moved(self, a, b, live):
        if not live:
            self._rec.pop(self.sp.uid, None)
        self.edit(lambda s: (setattr(s, 'x0', float(a)), setattr(s, 'x1', float(b))), live)

    def whole_range(self):
        self._rec.pop(self.sp.uid, None)
        self.edit(lambda s: (setattr(s, 'x0', None), setattr(s, 'x1', None)))
        self.plot.fit_view()

    def set_background(self, kind):
        """Choose a background.  Its parameters start afresh; the spline baseline is kept."""
        if kind == self.sp.spec.background.kind:
            return

        def fn(s):
            old = s.background
            s.background = Background(kind, avg=old.avg, spline=old.spline, spline_fit=old.spline_fit, nodes=old.nodes)
        self.edit(fn)

    def use_recommended_background(self):
        rec = self._rec.get(self.sp.uid)
        if rec:
            self.set_background(rec[0])

    def set_extrinsic(self, on):
        def fn(s):
            s.background.extrinsic = bool(on)
            s.background.params.pop('B', None)
        self.edit(fn)

    # ---- values of a background (Fermi temperature, step position and width)
    def set_bg_value(self, name, value):
        def fn(s):
            old = s.background.params.get(name)
            s.background.params[name] = P(float(value), vary=old.vary if old is not None else True)
        self.edit(fn)

    def set_bg_hold(self, name, held):
        shown = self._shown.params if self._shown is not None else {}

        def fn(s):
            old = s.background.params.get(name)
            value = old.value if old is not None else (shown[name][0] if name in shown else 0.0)
            s.background.params[name] = P(value, vary=not held)
        self.edit(fn)

    def set_temperature(self, kelvin):
        def fn(s):
            old = s.background.params.get('kt')
            s.background.params['kt'] = P(float(kelvin) * engine.KB, vary=bool(old.vary) if old is not None else False)
        self.edit(fn)

    def set_temperature_hold(self, held):
        def fn(s):
            old = s.background.params.get('kt')
            s.background.params['kt'] = P(old.value if old is not None else 0.02585, vary=not held)
        self.edit(fn)

    def set_side(self, side):
        self.edit(lambda s: setattr(s.background, 'side', int(side)))

    # ---- spline baseline
    def set_spline(self, on):
        sp = self.sp

        def fn(s):
            s.background.spline = bool(on)
            if on and len(s.background.nodes) < 2:
                s.background.nodes = [SplineNode(v) for v in assist.suggest_spline_nodes(sp, s)]
        self.edit(fn)
        if on:
            self.statusBar().showMessage('Spline points placed. Drag them to where only background shows.', 8000)

    def spline_auto(self):
        sp = self.sp
        self.edit(lambda s: setattr(s.background, 'nodes', [SplineNode(v) for v in assist.suggest_spline_nodes(sp, s)]))

    def spline_clear(self):
        self.edit(lambda s: setattr(s.background, 'nodes', []))

    def set_spline_fit(self, on):
        self.edit(lambda s: setattr(s.background, 'spline_fit', bool(on)))

    def set_curve_kind(self, kind):
        """Type of the added baseline curve: 'natural', 'bspline' or 'poly'."""
        sp = self.sp
        if kind == sp.spec.background.spline_kind:
            return

        def fn(s):
            bg = s.background
            bg.spline_kind = kind
            if kind != 'poly' and len(bg.nodes) < 2:
                bg.nodes = [SplineNode(v) for v in assist.suggest_spline_nodes(sp, s)]
            for node in bg.nodes:                    # heights mean different things for the two splines
                node.h = 0.0
        self.edit(fn)

    def set_dos_degree(self, degree):
        """Fermi edge: degree (0-3) of the density-of-states polynomial that multiplies the Fermi-Dirac step."""
        degree = int(min(max(int(degree), 0), 3))
        if self.sp is None or degree == self.sp.spec.background.dos_degree:
            return

        def fn(s):
            s.background.dos_degree = degree
            for k in range(degree + 1, 4):            # coefficients beyond the degree are dropped
                s.background.params.pop(f'd{k}', None)
        self.edit(fn)

    def fermi_two_polynomials(self):
        """The EX3ms Fermi-edge model in one step: a linear density slope on the occupied side times the
        Fermi-Dirac step, plus a linear polynomial baseline for the empty side (both degrees can be raised)."""
        def fn(s):
            bg = s.background
            bg.dos_degree = max(bg.dos_degree, 1)
            if not (bg.spline and bg.spline_kind == 'poly'):
                bg.spline_degree = 1                    # a new polynomial baseline starts linear
            bg.spline, bg.spline_kind, bg.spline_fit = True, 'poly', True
        self.edit(fn)
        self.statusBar().showMessage('Two polynomials: occupied-side slope × Fermi–Dirac step, plus a polynomial '
                                     'baseline for the empty side. Press Fit.', 8000)

    def set_curve_degree(self, degree):
        if int(degree) != self.sp.spec.background.spline_degree:
            self.edit(lambda s: setattr(s.background, 'spline_degree', int(degree)))

    def background_dialog(self):
        """Start values, holds and limits of the background variables; end-point averaging; multi-start."""
        sp = self.sp
        if sp is None:
            return
        shown = self._shown.params if self._shown is not None else {}
        dlg = BackgroundDialog(sp, shown, self)
        if dlg.exec_():
            self.apply_background_settings(*dlg.values())

    def apply_background_settings(self, params, avg, multistart=None):
        """params: variable name -> P, or None to make that variable automatic again."""
        sp = self.sp

        def fn(s):
            for name, p in params.items():
                if p is None:
                    s.background.params.pop(name, None)
                else:
                    s.background.params[name] = p
            s.background.avg = int(avg)
            if multistart is not None:
                s.options.multistart = bool(multistart)
        self._rec.pop(sp.uid, None)
        self.edit(fn)

    def _node_added(self, x):
        def fn(s):
            s.background.spline = True
            s.background.nodes.append(SplineNode(float(x)))
            s.background.nodes.sort(key=lambda n: n.x)
        self.edit(fn)

    def _node_moved(self, index, x, y, live):
        """A spline point was dragged to (x, y): move it, and raise or lower the curve there."""
        level = self.plot._bg_at(self.sp.spec.background.nodes[index].x) if self._shown is not None else y

        def fn(s):
            nodes = s.background.nodes
            if 0 <= index < len(nodes):
                nodes[index].h += float(y - level)
                nodes[index].x = float(x)
        self.edit(fn, live)

    def _node_removed(self, index):
        def fn(s):
            if 0 <= index < len(s.background.nodes):
                del s.background.nodes[index]
        self.edit(fn)

    # ---- valence-band maximum / cutoff windows
    def suggest_windows(self):
        def fn(s):
            for name in onset.WINDOWS:
                s.background.params.pop(name, None)
        self.edit(fn)

    def _window_moved(self, name, x, live):
        shown = self._shown.extra.get('onset') if self._shown is not None else None

        def fn(s):
            params = s.background.params
            if shown and not all(k in params for k in onset.WINDOWS):      # windows were suggested: make them the user's
                (ea, eb), (ba, bb) = shown['windows']['edge'], shown['windows']['base']
                for k, v in zip(onset.WINDOWS, (ea, eb, ba, bb)):
                    params[k] = P(float(v), vary=False)
            if name in params:
                params[name].value = float(x)
        self.edit(fn, live)

    # ================================================================== step 3: peaks
    def set_tool(self, tool):
        self.plot.set_tool(tool)
        if tool in self.tools:
            self.tools[tool].setChecked(True)
        else:                                              # a temporary tool (spline points): no toolbar button
            for a in self.tools.values():
                a.setChecked(False)
        self.hint.setText(self._tool_hint())

    def select_peak(self, uid):
        if uid == self.selected:
            return
        self.selected = uid
        sp = self.sp
        if sp is None:
            return
        self.plot.show(sp, self._shown, uid, labels=self.plot.labels, markers=self.plot.markers)
        fitted, stale = sp.result is not None, sp.uid in self._stale
        self.inspector._loading = True
        try:
            self.inspector._cards(sp.spec.peaks, self._shown, sp.spec, fitted and not stale, uid)
        finally:
            self.inspector._loading = False
        if uid and uid in self.inspector.cards:
            self.inspector.ensureWidgetVisible(self.inspector.cards[uid])
        self._enable()

    def _default_fwhm(self, spec):
        w = [p.fwhm.value for p in spec.peaks if p.role == 'peak']
        return float(np.median(w)) if w else 1.2

    def _next_color(self, spec):
        used = {p.color for p in spec.peaks}
        return next(i for i in range(len(spec.peaks) + 1) if i not in used)

    def _height_at(self, x):
        """Height of the data above the current background at x."""
        sp, r = self.sp, self._shown
        xa, y = sp.xc(), np.asarray(sp.y, float)
        o = np.argsort(xa)
        yv = float(np.interp(x, xa[o], y[o]))
        if r is not None:
            ro = np.argsort(r.x)
            base = float(np.interp(x, r.x[ro], r.background[ro]))
        else:
            base = float(np.min(y))
        return yv - base

    def add_peak(self, x, height, label='', select=True):
        sp = self.sp
        if sp is None or sp.spec.background.kind in ONSET_KINDS:
            return None
        span = float(np.max(sp.y) - np.min(sp.y)) or 1.0
        if height <= 0.02 * span:
            height = max(self._height_at(x), 0.1 * span)
        xr = self._fit_x(sp)
        fw = min(self._default_fwhm(sp.spec), max(0.25 * abs(xr[-1] - xr[0]), 0.3)) if len(xr) else 1.2
        pk = Peak(label=label, center=P(float(x)), fwhm=P(fw), color=self._next_color(sp.spec))
        pk.area.value = engine.area_for_height(pk, float(height), xr if len(xr) else sp.xc(), sp.is_be())
        self.selected = pk.uid if select else self.selected

        def fn(s):
            s.peaks.append(pk)
            if s.options.link_first:
                s.follow_first(pk)
        self.edit(fn)
        if self.plot.tool == 'add':
            self.set_tool('select')
        return pk

    def suggest_peaks(self):
        sp = self.sp
        if sp.spec.peaks:
            ok = QtWidgets.QMessageBox.question(self, 'Suggest peaks', f'Replace the {len(sp.spec.peaks)} existing '
                                                'peak(s) with suggested ones?') == QtWidgets.QMessageBox.Yes
            if not ok:
                return
        try:
            found = assist.suggest_peaks(sp)
        except Exception as e:
            return self._warn('Suggest peaks', f'{type(e).__name__}: {e}')
        if not found:
            self.statusBar().showMessage('No peak stands clearly above the noise in this range.', 8000)
            return
        for i, p in enumerate(found):
            p.color = i
        self.selected = None

        def fn(s):
            s.peaks = found
            if s.options.link_first:
                s.link_all_to_first()
        self.edit(fn)
        self.statusBar().showMessage(f'{len(found)} start peak(s) placed. Check them, then press Fit.', 8000)

    def add_state(self, label, be):
        """Add a typical chemical state as a start peak (with its partner for a doublet line)."""
        ln = library.line(self.sp.spec.line)
        doublet = ln is not None and ln.doublet
        pk = self.add_peak(be, self._height_at(be), label=f'{label} {ln.level}{ln.j_strong}' if doublet else label)
        if pk is not None and doublet:
            self.add_partner(pk.uid, label=f'{label} {ln.level}{ln.j_weak}')

    def add_partner(self, uid, label=None):
        """Add the weaker spin-orbit line of a peak, linked to it by the splitting and area ratio of the line."""
        sp = self.sp
        ln = library.line(sp.spec.line)
        pk = sp.spec.peak(uid)
        if ln is None or not ln.doublet or pk is None:
            return

        def fn(s):
            main = s.peak(uid)
            if not main.label:
                main.label = ln.strong()
            name = label
            if name is None:
                name = main.label.replace(ln.j_strong, ln.j_weak) if ln.j_strong in main.label else ln.weak()
            new = Peak(label=name, shape=main.shape, center=P(main.center.value + ln.splitting),
                       fwhm=P(main.fwhm.value), area=P(main.area.value * ln.ratio), mix=main.mix.copy(),
                       lfwhm=main.lfwhm.copy(), asym=main.asym.copy(), tail=main.tail.copy(), link_to=uid, link_area=ln.ratio,
                       link_shift=ln.splitting,
                       link_width=s.partner_width(library.partner_width_linked(ln), s.options.link_first),
                       color=self._next_color(s))
            s.peaks.insert(s.index(uid) + 1, new)
        self.edit(fn)

    def add_all_partners(self):
        sp = self.sp
        # every main line without a partner yet, also those that follow the first peak
        alone = [p.uid for p in sp.spec.peaks if p.role == 'peak' and not sp.spec.is_partner(p) and
                 not any(q.link_to == p.uid and sp.spec.is_partner(q) for q in sp.spec.peaks)]
        if not alone:
            return
        self._push_undo()
        try:
            for uid in alone:
                self._gesture = True             # one undo step for the whole group
                self.add_partner(uid)
        finally:
            self._gesture = False
        self.refresh()

    def link_dialog(self, uid):
        sp = self.sp
        if len(sp.spec.peaks) < 2:
            QtWidgets.QMessageBox.information(self, 'Link peak', 'Add a second peak first; a link needs a peak to follow.')
            return
        dlg = LinkDialog(sp.spec, uid, self)
        if not dlg.exec_():
            return
        ref, shift, area, width = dlg.values()

        def fn(s):
            pk = s.peak(uid)
            pk.link_to = ref
            for fld, value in (('link_shift', shift), ('link_area', area), ('link_width', width)):
                old = getattr(pk, fld)
                if value is None:
                    setattr(pk, fld, None)
                elif old is None:
                    setattr(pk, fld, P(value))
                else:
                    old.value = value            # keep the limit already set for this link
            if shift is None and area is None and width is None:
                pk.unlink()
        self.edit(fn)

    def unlink(self, uid):
        self.edit(lambda s: s.peak(uid).unlink())

    def remove_peak(self, uid):
        if uid is None or self.sp is None:
            return

        def fn(s):
            was_anchor = s.anchor() is not None and s.anchor().uid == uid
            followers = [p for p in s.peaks if p.link_to == uid and s.follows_first_pattern(p)]
            s.peaks = [p for p in s.peaks if p.uid != uid]
            for p in s.peaks:
                if p.link_to == uid:
                    p.unlink()
            if was_anchor and s.options.link_first:      # the next peak becomes the first; the others follow it
                for p in followers:
                    s.follow_first(p)
        if self.selected == uid:
            self.selected = None
        self.edit(fn)

    def clear_peaks(self):
        """Delete every peak of the current spectrum in one step (one Ctrl+Z brings them all back).

        The background, the range and the limits for all peaks stay, so a new set of trial peaks
        starts from the same settings."""
        sp = self.sp
        if sp is None or not sp.spec.peaks:
            return
        self.selected = None

        def fn(s):
            s.peaks = []
        self.edit(fn)
        self.statusBar().showMessage('All peaks deleted. Ctrl+Z brings them back.', 5000)

    def duplicate_peak(self, uid):
        def fn(s):
            src = s.peak(uid)
            new = copy.deepcopy(src)
            new.uid, new.color, new.label = new_uid(), self._next_color(s), ''
            new.center.value += 0.8 * src.fwhm.value
            new.area.value *= 0.5
            if new.link_shift is not None and new.link_to is not None and s.follows_first_pattern(new):
                new.link_shift.value += 0.8 * src.fwhm.value       # the copy sits beside the original
            s.peaks.insert(s.index(uid) + 1, new)
            if s.options.link_first:
                s.follow_first(new)
        self.edit(fn)

    def set_link_first(self, on):
        """Step 3 tick box: new peaks follow the first peak.  Switching it on links the free peaks now;
        switching it off removes those links (doublet partners and links set by hand with other values stay)."""
        sp = self.sp
        if sp is None or sp.spec.options.link_first == bool(on):
            return

        def fn(s):
            s.options.link_first = bool(on)
            n = s.link_all_to_first() if on else s.unlink_from_first()
            if n:
                self.statusBar().showMessage(
                    f'{n} peak(s) now follow the first peak (same width, fixed distance).' if on else
                    f'{n} peak(s) no longer follow the first peak.', 6000)
        self.edit(fn)

    def set_peak_label(self, uid, text):
        """Rename a peak.  A name does not change the model, so the fit stays valid."""
        sp = self.sp
        pk = sp.spec.peak(uid) if sp else None
        if pk is None or pk.label == text:
            return
        stale_before = sp.uid in self._stale
        self._push_undo()
        pk.label = text
        if sp.result is not None and sp.result.spec.peak(uid) is not None:
            sp.result.spec.peak(uid).label = text
            for p in sp.result.peaks:
                if p.uid == uid:
                    p.label = pk.name(sp.spec.index(uid))
        if not stale_before:
            self._stale.discard(sp.uid)
        self._diag.pop(sp.uid, None)
        self.refresh()

    def set_peak_shape(self, uid, shape):
        pk = self.sp.spec.peak(uid)
        if pk is not None and pk.shape != shape:
            self.edit(lambda s: setattr(s.peak(uid), 'shape', shape))

    def set_peak_role(self, uid, role):
        self.edit(lambda s: setattr(s.peak(uid), 'role', role))

    def set_peak_value(self, uid, field, value):
        self.edit(lambda s: setattr(getattr(s.peak(uid), field), 'value', float(value)))

    # ---- limits
    def set_peak_hold(self, uid, field, held):
        """The Hold button of a value.  Releasing it returns the value to the general rule, or frees it
        when the general rule itself is 'hold'."""
        def fn(s):
            p = getattr(s.peak(uid), field)
            if held:
                p.set_mode('hold')
            else:
                p.set_mode('free' if s.rule(field).mode == 'hold' else 'auto')
        self.edit(fn)

    def rules_dialog(self):
        """General limits for all peaks of this region."""
        sp = self.sp
        if sp is None:
            return
        dlg = RulesDialog(sp.spec, self)
        if dlg.exec_():
            rules = dlg.rules()
            self.edit(lambda s: setattr(s, 'rules', rules))

    def peak_limits_dialog(self, uid):
        """Limits of one peak (each value: follow the general rule, or its own limit)."""
        sp = self.sp
        dlg = PeakLimitsDialog(sp.spec, uid, self)
        if not dlg.exec_():
            return
        values = dlg.values()

        def fn(s):
            pk = s.peak(uid)
            for fld, (mode, lo, hi, delta, relative) in values.items():
                getattr(pk, fld).set_mode(mode, lo, hi, delta, relative)
        self.edit(fn)

    # ---- plot gestures on peaks
    def _peak_moved(self, uid, centre, height, live):
        sp = self.sp
        xr = self._fit_x(sp)

        def fn(s):
            pk = s.peak(uid)
            if pk is None:
                return
            ref = s.peak(pk.link_to) if pk.link_to else None
            if ref is not None and pk.link_shift is not None:
                ref.center.value = centre - pk.link_shift.value        # dragging a partner moves the pair
            pk.center.value = centre
            area = engine.area_for_height(pk, max(height, 1e-9), xr, sp.is_be())
            if ref is not None and pk.link_area is not None and pk.link_area.value:
                ref.area.value = area / pk.link_area.value
            pk.area.value = area
        self.edit(fn, live)

    def _peak_width(self, uid, fwhm, live):
        shown = {p.uid: p for p in self._shown.peaks} if self._shown is not None else {}
        sp = self.sp

        def fn(s):
            pk = s.peak(uid)
            if pk is None:
                return
            now = shown[uid].fwhm if uid in shown and np.isfinite(shown[uid].fwhm) and shown[uid].fwhm > 0 else pk.fwhm.value
            factor = fwhm / now
            ref = s.peak(pk.link_to) if (pk.link_to and pk.link_width is not None) else None
            target = ref if ref is not None else pk             # a width that follows a reference: change the reference
            height = shown[uid].height if uid in shown else None
            target.fwhm.value = float(np.clip(target.fwhm.value * factor, 0.05, 100))
            if target.shape == 'voigt':
                target.lfwhm.value = float(np.clip(target.lfwhm.value * factor, 0.0, 100))
            if target.shape == 'emg':                           # keep the shape: the tail scales with the width
                target.tail.value = float(np.clip(target.tail.value * factor, 0.02, 100))
            if height is not None and pk.link_area is None:     # keep the height while changing the width
                if ref is not None:
                    pk.fwhm.value *= factor
                pk.area.value = engine.area_for_height(pk, height, self._fit_x(sp), sp.is_be())
        self.edit(fn, live)
