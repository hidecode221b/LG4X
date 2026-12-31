"""Fitting, the assistant's suggestions and the results: steps 4 and 5.

``FitActions`` is mixed into the main window.
"""
from __future__ import annotations

import time

import numpy as np
from PyQt5 import QtCore, QtWidgets

from .. import assist, engine
from ..model import ONSET_KINDS, STEP_KINDS, FitSpec
from .dialogs import CompositionDialog, GeometryDialog


class FitActions:
    def set_option(self, name, value):
        self.edit(lambda s: setattr(s.options, name, value))

    # ------------------------------------------------------------------ progress while fitting
    def _progress_begin(self, total=0):
        """Show the progress bar and Stop button; lock the rest of the window until the fit ends.

        total = number of spectra (a bar that fills up), or 0 for one fit (a moving bar)."""
        self._stop_requested = False
        self._prog = {'t0': time.perf_counter(), 'last': 0.0, 'total': int(total), 'done': 0}
        self.fit_bar.setRange(0, int(total))
        self.fit_bar.setValue(0)
        self.fit_bar.show()
        self.b_stop.setEnabled(True)
        self.b_stop.show()
        for w in (self.centralWidget(), self.menuBar(), self.toolbar):
            w.setEnabled(False)
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.BusyCursor)
        QtWidgets.QApplication.processEvents()

    def _progress_end(self):
        QtWidgets.QApplication.restoreOverrideCursor()
        for w in (self.centralWidget(), self.menuBar(), self.toolbar):
            w.setEnabled(True)
        self.fit_bar.hide()
        self.b_stop.hide()

    def stop_fit(self):
        self._stop_requested = True
        self.b_stop.setEnabled(False)
        self.statusBar().showMessage('Stopping…')

    def _progress_cb(self, name, index=None):
        """Callback for engine.run: status-bar text with stage, evaluations, reduced chi2 and time, at most
        ten updates a second; also keeps the window responsive (Stop button).  Returns True to stop."""
        def cb(stage, evaluations, redchi):
            now = time.perf_counter()
            pg = self._prog
            if now - pg['last'] >= 0.1:
                pg['last'] = now
                head = f'[{index + 1}/{pg["total"]}] ' if pg['total'] and index is not None else ''
                self.statusBar().showMessage(
                    f'{head}Fitting {name}: {stage} · {evaluations} evaluations · reduced χ² {redchi:.4g} · '
                    f'{now - pg["t0"]:.1f} s')
                QtWidgets.QApplication.processEvents()
            return bool(getattr(self, '_stop_requested', False))
        return cb

    def _progress_step(self, done):
        if self._prog['total']:
            self.fit_bar.setValue(done)
            QtWidgets.QApplication.processEvents()

    def _run_fit(self, sp, progress=None):
        """Fit one spectrum and store the result, the fitted model and the verdict."""
        r = engine.run(sp, progress=progress)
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
        self._progress_begin()
        try:
            self._run_fit(sp, self._progress_cb(sp.name))
        except engine.FitStopped as e:
            self._progress_end()
            self._undo[sp.uid].pop()
            self.statusBar().showMessage(str(e), 8000)
            return
        except engine.FitError as e:
            self._progress_end()
            self._undo[sp.uid].pop()
            self._warn('Cannot fit yet', str(e))
            return
        except Exception as e:
            self._progress_end()
            self._undo[sp.uid].pop()
            self._warn('The fit failed', f'{type(e).__name__}: {e}')
            return
        self._progress_end()
        self.refresh()
        d = self._diag[sp.uid]
        st = sp.result.stats
        n = sum(1 for p in sp.result.params.values() if p[2]) if isinstance(sp.result.params, dict) else 0
        info = (f'  ·  {st.get("evaluations", 0)} evaluations' + (f', {n} fitted values' if n else '') +
                f', {st.get("fit_seconds", 0):.1f} s')
        self.statusBar().showMessage(d[1] + info, 12000)
        QtCore.QTimer.singleShot(0, self.show_verdict)

    def show_verdict(self):
        """Scroll the inspector so the verdict and the results are in view."""
        ins = self.inspector
        ins.ensureWidgetVisible(ins.s_res, 0, 0)
        ins.ensureWidgetVisible(ins.s_fit, 0, 8)

    def fit_all(self):
        done, failed, stopped = 0, [], False
        todo = [s for s in self.spectra
                if s.spec.peaks or s.spec.background.kind in ('fermi',) + ONSET_KINDS + STEP_KINDS]
        self._progress_begin(len(todo))
        try:
            for i, s in enumerate(todo):
                self._undo.setdefault(s.uid, []).append(self._snapshot(s))
                try:
                    self._run_fit(s, self._progress_cb(s.name, i))
                    done += 1
                except engine.FitStopped:
                    self._undo[s.uid].pop()
                    stopped = True
                    break
                except Exception as e:
                    failed.append(f'{s.name}: {e}')
                self._progress_step(i + 1)
        finally:
            self._progress_end()
        self.refresh()
        self.statusBar().showMessage(f'Fitted {done} spectr{"um" if done == 1 else "a"}' +
                                     (' (stopped).' if stopped else '.') +
                                     (f' {len(failed)} could not be fitted.' if failed else ''), 8000)

    def apply_model(self):
        """Copy this region's model to the other spectra of the same core level, and fit them."""
        src = self.sp
        targets = [s for s in self.spectra if s is not src and s.spec.line == src.spec.line and s.is_be() == src.is_be()]
        if not targets:
            QtWidgets.QMessageBox.information(self, 'Apply model', 'No other spectrum has the core level '
                                              f'{src.spec.line or "(none assigned)"}.')
            return
        self._progress_begin(len(targets))
        n = 0
        try:
            for i, s in enumerate(targets):
                self._undo.setdefault(s.uid, []).append(self._snapshot(s))
                new = src.spec.copy()
                x = s.xc()
                lo, hi = float(min(x)), float(max(x))
                new.shift = s.spec.shift
                new.x0 = None if new.x0 is None else float(np.clip(new.x0, lo, hi))
                new.x1 = None if new.x1 is None else float(np.clip(new.x1, lo, hi))
                s.spec = new
                try:
                    self._run_fit(s, self._progress_cb(s.name, i))
                    n += 1
                except engine.FitStopped:                   # put this spectrum back as it was
                    snap = self._undo[s.uid].pop()
                    s.spec, s.result = FitSpec.from_dict(snap[0]), snap[1]
                    break
                except Exception:
                    s.result = None
                self._progress_step(i + 1)
        finally:
            self._progress_end()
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

    def geometry_dialog(self):
        """Light polarisation and analyser angle, used by Composition and the report; remembered between sessions."""
        dlg = GeometryDialog(self.geometry_beta, self)
        if dlg.exec_():
            self.geometry_beta = dlg.geometry_values()
            self._save_geometry()

    def composition_dialog(self):
        CompositionDialog(self.spectra, self).exec_()
