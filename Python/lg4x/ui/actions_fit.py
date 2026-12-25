"""Fitting, the assistant's suggestions and the results: steps 4 and 5.

``FitActions`` is mixed into the main window.
"""
from __future__ import annotations

import numpy as np
from PyQt5 import QtCore, QtWidgets

from .. import assist, engine
from ..model import ONSET_KINDS, STEP_KINDS
from .dialogs import CompositionDialog


class FitActions:
    def set_option(self, name, value):
        self.edit(lambda s: setattr(s.options, name, value))

    def _run_fit(self, sp):
        """Fit one spectrum and store the result, the fitted model and the verdict."""
        r = engine.run(sp)
        sp.result, sp.spec = r, r.spec.copy()      # the result keeps its own copy of the fitted model
        self._stale.discard(sp.uid)
        self._diag[sp.uid] = assist.diagnose(r, sp)
        return r

    def fit(self):
        sp = self.sp
        if sp is None:
            return
        if sp.spec.background.kind in ONSET_KINDS:         # a two-line crossing is evaluated on every change
            self.refresh()
            QtCore.QTimer.singleShot(0, self.show_verdict)
            return
        self._push_undo()
        self._gesture = False
        self._busy(True)
        try:
            self._run_fit(sp)
        except engine.FitError as e:
            self._busy(False)
            self._undo[sp.uid].pop()
            self._warn('Cannot fit yet', str(e))
            return
        except Exception as e:
            self._busy(False)
            self._undo[sp.uid].pop()
            self._warn('The fit failed', f'{type(e).__name__}: {e}')
            return
        self._busy(False)
        self.refresh()
        d = self._diag[sp.uid]
        self.statusBar().showMessage(d[1], 8000)
        QtCore.QTimer.singleShot(0, self.show_verdict)

    def show_verdict(self):
        """Scroll the inspector so the verdict and the results are in view."""
        ins = self.inspector
        ins.ensureWidgetVisible(ins.s_res, 0, 0)
        ins.ensureWidgetVisible(ins.s_fit, 0, 8)

    def fit_all(self):
        done, failed = 0, []
        self._busy(True)
        try:
            for s in self.spectra:
                if not s.spec.peaks and s.spec.background.kind not in ('fermi',) + ONSET_KINDS + STEP_KINDS:
                    continue
                try:
                    self._undo.setdefault(s.uid, []).append(self._snapshot(s))
                    self._run_fit(s)
                    done += 1
                except Exception as e:
                    failed.append(f'{s.name}: {e}')
        finally:
            self._busy(False)
        self.refresh()
        self.statusBar().showMessage(f'Fitted {done} spectr{"um" if done == 1 else "a"}.' +
                                     (f' {len(failed)} could not be fitted.' if failed else ''), 8000)

    def apply_model(self):
        """Copy this region's model to the other spectra of the same core level, and fit them."""
        src = self.sp
        targets = [s for s in self.spectra if s is not src and s.spec.line == src.spec.line and s.is_be() == src.is_be()]
        if not targets:
            QtWidgets.QMessageBox.information(self, 'Apply model', 'No other spectrum has the core level '
                                              f'{src.spec.line or "(none assigned)"}.')
            return
        self._busy(True)
        n = 0
        try:
            for s in targets:
                self._undo.setdefault(s.uid, []).append(self._snapshot(s))
                new = src.spec.copy()
                x = s.xc()
                lo, hi = float(min(x)), float(max(x))
                new.shift = s.spec.shift
                new.x0 = None if new.x0 is None else float(np.clip(new.x0, lo, hi))
                new.x1 = None if new.x1 is None else float(np.clip(new.x1, lo, hi))
                s.spec = new
                try:
                    self._run_fit(s)
                    n += 1
                except Exception:
                    s.result = None
        finally:
            self._busy(False)
        self.refresh()
        self.statusBar().showMessage(f'Model applied to {n} spectr{"um" if n == 1 else "a"}.', 8000)

    def note_action(self, note):
        sp = self.sp
        if note.action == 'suggest_next':
            self._busy(True)
            try:
                sug = assist.suggest_next_peak(sp, sp.result)
            finally:
                self._busy(False)
            if sug is None:
                QtWidgets.QMessageBox.information(self, 'Another peak?', 'The residual has no significant positive '
                                                  'structure, so another peak is not justified. Look at the peak shapes '
                                                  'or the background instead.')
                return
            box = QtWidgets.QMessageBox(self)
            box.setWindowTitle('Another peak?')
            box.setText(sug['verdict'])
            box.setInformativeText('BIC compares the two fits and charges a penalty for the extra peak, so a peak is '
                                   'only recommended when the data clearly need it.')
            add = box.addButton('Add the peak', QtWidgets.QMessageBox.AcceptRole)
            box.addButton('Leave as is', QtWidgets.QMessageBox.RejectRole)
            box.setDefaultButton(add if sug['accept'] else box.buttons()[-1])
            box.exec_()
            if box.clickedButton() is add:
                self._push_undo()
                r = sug['result']
                r.spec.peaks[-1].color = self._next_color(sp.spec)
                sp.result, sp.spec = r, r.spec.copy()
                self._stale.discard(sp.uid)
                self._diag[sp.uid] = assist.diagnose(r, sp)
                self.selected = r.spec.peaks[-1].uid
                self.refresh()
        elif note.action == 'remove_peak':
            self.remove_peak(note.data.get('uid'))
        elif note.action == 'select_peak':
            self.select_peak(note.data.get('uid'))
        elif note.action == 'use_active':
            self.set_background('active_shirley')

    # ================================================================== step 5: results
    def copy_table(self):
        r = self.sp.result if self.sp else None
        if r is None:
            return
        lines = ['Peak\tPosition (eV)\tPosition error\tFWHM (eV)\tFWHM error\tArea\tArea error\tShare (%)\tShare error']
        for p in r.peaks:
            f = lambda v: '' if v is None or not np.isfinite(v) else f'{v:.6g}'
            lines.append('\t'.join([p.label, f(p.center), f(p.center_err), f(p.fwhm), f(p.fwhm_err), f(p.area),
                                    f(p.area_err), f(p.percent), f(p.percent_err)]))
        QtWidgets.QApplication.clipboard().setText('\n'.join(lines))
        self.statusBar().showMessage('Table copied; paste it into a spreadsheet.', 5000)

    def composition_dialog(self):
        CompositionDialog(self.spectra, self).exec_()
