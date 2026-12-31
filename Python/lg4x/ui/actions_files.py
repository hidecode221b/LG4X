"""File actions and the spectra list: open, save, import, export.

``FileActions`` is mixed into the main window.
"""
from __future__ import annotations

import os

from PyQt5 import QtCore, QtGui, QtWidgets

from .. import library, project, quant, record, report


class FileActions:
    def dragEnterEvent(self, e):
        if e.mimeData().hasUrls():
            e.acceptProposedAction()

    def dropEvent(self, e):
        self.open_files([u.toLocalFile() for u in e.mimeData().urls() if u.isLocalFile()])

    def open_dialog(self):
        start = os.path.dirname(self._project) if self._project else QtCore.QDir.homePath()
        paths, _ = QtWidgets.QFileDialog.getOpenFileNames(self, 'Open spectra or a project', start, project.IMPORT_FILTER)
        if paths:
            self.open_files(paths)

    def open_files(self, paths):
        new, failed = [], []
        self._busy(True)
        try:
            for p in paths:
                try:
                    if p.lower().endswith('.lg4x'):
                        sps, cur = project.load_project(p)
                        self.spectra, self.cur, self._project = [], -1, p
                        self._reset_caches()
                        new += sps
                    else:
                        new += project.load_file(p)
                except project.ImportError_ as e:
                    failed.append(str(e))
                except Exception as e:
                    failed.append(f'{os.path.basename(p)}: {type(e).__name__}: {e}')
        finally:
            self._busy(False)
        if new:
            self._ask_photon_energy(new)
            first = len(self.spectra)
            self.spectra += new
            narrow = [i for i, s in enumerate(new) if s.spec.line]
            self.cur = first + (narrow[0] if narrow else 0)
            self.selected = None
            self.refresh(reset_view=True)
            self.statusBar().showMessage(f'Opened {len(new)} spectr{"um" if len(new) == 1 else "a"}.', 6000)
        if failed:
            self._warn('Some files could not be opened', '\n'.join(failed))

    def _ask_photon_energy(self, new):
        """Kinetic-energy XPS/UPS spectra opened without a photon energy (an Avantage Excel export has none):
        ask once for all of them.  The suggestion is a photon energy found in the file or folder names, else the
        last value entered."""
        ke = [s for s in new if s.axis == 'KE' and s.hv is None and str(s.meta.get('technique', 'XPS')) in ('XPS', 'UPS')]
        if not ke:
            return
        from .dialogs import PhotonEnergyDialog
        st = self._settings()
        hint = next((s.meta['hv_hint'] for s in ke if s.meta.get('hv_hint')), None)
        try:
            last_hv = float(st.value('import/hv', 0)) if st else 0.0
        except (TypeError, ValueError):
            last_hv = 0.0
        last_wf = ke[0].wf                         # the file's work function, else DEFAULT_WF (4 eV)
        src = ''
        if hint:
            src = next((str(s.meta.get('Description') or '') for s in ke if s.meta.get('hv_hint')), '') or 'the file name'
            src = f'the folder name "{src}"' if src != 'the file name' else src
        dlg = PhotonEnergyDialog([s.name for s in ke], hint or last_hv, last_wf, src, self)
        if not dlg.exec_():
            return
        hv, wf = dlg.values()
        if hv <= 0:
            return
        for s in ke:
            s.hv, s.wf = hv, wf
            project.prepare(s)                    # now in binding energy: recognise the core level, choose a background
        if st is not None:
            st.setValue('import/hv', hv)

    def load_examples(self):
        first = len(self.spectra)
        self.spectra += project.examples()
        self.cur = first
        self.selected = None
        self.refresh(reset_view=True)

    def save_project(self, ask=False):
        if not self.spectra:
            return
        path = self._project
        if ask or not path:
            path, _ = QtWidgets.QFileDialog.getSaveFileName(self, 'Save project', path or 'analysis.lg4x', 'LG4X project (*.lg4x)')
            if not path:
                return
            if not path.lower().endswith('.lg4x'):
                path += '.lg4x'
        try:
            project.save_project(path, self.spectra, self.cur)
        except OSError as e:
            return self._warn('Could not save', str(e))
        self._project = path
        self._enable()
        self.statusBar().showMessage(f'Saved {path}', 6000)

    def import_preset(self):
        if self.sp is None:
            return
        path, _ = QtWidgets.QFileDialog.getOpenFileName(self, 'Import a classic LG4X preset', '', 'Preset (*.dat)')
        if not path:
            return
        try:
            spec, notes = project.import_classic_preset(path)
        except Exception as e:
            return self._warn('Could not read the preset', str(e))
        line = self.sp.spec.line

        def apply(s):
            s.x0, s.x1, s.shift, s.background, s.peaks = spec.x0, spec.x1, spec.shift, spec.background, spec.peaks
            s.rules, s.line = spec.rules, line
        self.edit(apply)
        if notes:
            QtWidgets.QMessageBox.information(self, 'Preset imported', '\n\n'.join(notes))

    # ---- model presets
    def save_preset(self):
        """Save the model of the current spectrum as a preset: range, background, peaks, links, all limits,
        and the energy scale (photon energy, work function, shift)."""
        sp = self.sp
        if sp is None:
            return
        name = ''.join(c if c.isalnum() else '_' for c in (sp.spec.line or sp.name)) + '.lg4xmodel'
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, 'Save model preset', name, project.MODEL_FILTER)
        if not path:
            return
        if not path.lower().endswith('.lg4xmodel'):
            path += '.lg4xmodel'
        try:
            project.save_model(path, sp)
        except OSError as e:
            return self._warn('Could not save the preset', str(e))
        self.statusBar().showMessage(f'Preset saved: {path}', 8000)

    def load_preset(self):
        if self.sp is None:
            return
        path, _ = QtWidgets.QFileDialog.getOpenFileName(self, 'Apply a model preset', '', project.MODEL_FILTER)
        if path:
            self.apply_preset(path)

    def _ask_scale(self, scale):
        """Ask whether a preset's energy scale should be applied too.  True, False, or None for cancel."""
        box = QtWidgets.QMessageBox(self)
        box.setWindowTitle('Apply a model preset')
        box.setText('This preset was made with the energy scale\n' + project.describe_scale(scale) + '.')
        box.setInformativeText('Apply that energy scale to this spectrum as well? Choose "Model only" to keep the '
                               'photon energy, work function and shift this spectrum has now.')
        both = box.addButton('Model and energy scale', QtWidgets.QMessageBox.AcceptRole)
        only = box.addButton('Model only', QtWidgets.QMessageBox.NoRole)
        box.addButton(QtWidgets.QMessageBox.Cancel)
        box.setDefaultButton(both)
        box.exec_()
        clicked = box.clickedButton()
        return True if clicked is both else (False if clicked is only else None)

    def apply_preset(self, path, with_scale=None):
        """Replace the model of the current spectrum by a preset.

        with_scale=True also applies the preset's energy scale (photon energy, work function, shift), which
        is what a beamline series needs; False keeps the scale of this spectrum, including its shift (the
        energies of a model are on the corrected scale).  None asks, when the two scales differ.
        The fit range is cut to the data.  One undo step."""
        sp = self.sp
        try:
            spec, scale = project.load_model(path)
        except Exception as e:
            return self._warn('Could not read the preset', str(e))
        names = {'BE': 'binding', 'KE': 'kinetic', 'PE': 'photon'}
        hv = scale['photon_energy'] if scale['photon_energy'] is not None else sp.hv
        wf = scale['work_function'] if scale['work_function'] is not None else sp.wf
        same = hv == sp.hv and abs(wf - sp.wf) < 1e-12 and abs(scale['shift'] - sp.spec.shift) < 1e-12
        if with_scale is None:
            with_scale = False if same else self._ask_scale(scale)
            if with_scale is None:
                return
        if with_scale and scale['measured_axis'] not in (None, sp.axis):
            return self._warn('Preset not applied', f'The energy scale of this preset is for data measured in '
                              f'{names[scale["measured_axis"]]} energy, but this file is in {names[sp.axis]} energy '
                              '(step 1, "Measured in").')
        shown_after = ('BE' if (sp.axis == 'KE' and hv is not None) else sp.axis) if with_scale else sp.shown_axis()
        if scale['shown_axis'] != shown_after:
            hint = ('Apply it together with its energy scale, or set the energy scale in step 1 first.'
                    if not with_scale else 'Set what the file contains in step 1 first.')
            return self._warn('Preset not applied', f'The preset was made on a {names.get(scale["shown_axis"])}-energy '
                              f'scale, but this spectrum is shown in {names[shown_after]} energy. ' + hint)
        self._push_undo()                          # the snapshot includes photon energy and work function
        self._gesture = True                       # the changes below belong to this undo step
        line = sp.spec.line
        if with_scale:
            sp.hv, sp.wf = hv, wf                  # the model keeps its own shift
        else:
            spec.shift = sp.spec.shift
        sp.spec = spec
        x = sp.xc()
        lo, hi = float(min(x)), float(max(x))
        spec.x0 = None if spec.x0 is None else float(min(max(spec.x0, lo), hi))
        spec.x1 = None if spec.x1 is None else float(min(max(spec.x1, lo), hi))
        if not spec.line:
            spec.line = line
        outside = [p.name(i) for i, p in enumerate(spec.peaks) if not lo <= p.center.value <= hi]
        for cache in (self._rec, self._survey, self._diag):
            cache.pop(sp.uid, None)
        self.selected = None
        self.edit(lambda s: None)
        self.plot.fit_view()
        msg = f'Preset applied: {len(spec.peaks)} peak(s)' + (', with its energy scale (' + project.describe_scale(scale) + ')'
                                                               if with_scale else '') + '. Check the start positions, then press Fit.'
        if outside:
            msg = 'Preset applied, but these peaks lie outside this spectrum: ' + ', '.join(outside) + '.'
        self.statusBar().showMessage(msg, 10000)

    def export_record(self):
        """Save the complete records of all fitted spectra as JSON (see lg4x/record.py, reproduce_fit.py)."""
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, 'Export fit record', 'fit_record.json', 'JSON (*.json)')
        if not path:
            return
        if not path.lower().endswith('.json'):
            path += '.json'
        try:
            with open(path, 'w', encoding='utf-8') as f:
                f.write(record.records_json(self.spectra))
        except OSError as e:
            return self._warn('Could not export', str(e))
        self.statusBar().showMessage(f'Fit record saved: {path}', 8000)

    def close_all(self):
        """Remove every spectrum, to start with a new set of samples."""
        if not self.spectra:
            return
        n = len(self.spectra)
        unsaved = any(s.result is not None or s.spec.peaks for s in self.spectra)
        text = f'Remove all {n} spectra from the list?' + (' Fits that are not saved in a project will be lost.'
                                                           if unsaved else '')
        if QtWidgets.QMessageBox.question(self, 'Close all spectra', text) != QtWidgets.QMessageBox.Yes:
            return
        self.spectra, self.cur, self.selected, self._project = [], -1, None, None
        self._reset_caches()
        self._gesture = False
        self.refresh(reset_view=True)
        self.plot.hide_readout()
        self.statusBar().showMessage('All spectra closed.', 5000)

    def save_report(self):
        fitted = [s for s in self.spectra if s.result is not None and s.result.fitted]
        if not fitted:
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, 'Save report', 'xps_report.html', 'Web page (*.html)')
        if not path:
            return
        if not path.lower().endswith(('.html', '.htm')):
            path += '.html'
        rows = quant.quantify(fitted, correct=self.rsf_correct, geometry=self.geometry_beta) if len([s for s in fitted if library.line(s.spec.line)]) > 1 else None
        self._busy(True)
        try:
            report.html_report(self.spectra, path, rows)
        except OSError as e:
            self._busy(False)
            return self._warn('Could not save the report', str(e))
        self._busy(False)
        self.statusBar().showMessage(f'Report saved: {path}', 8000)
        QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(path))

    def export_csv(self):
        folder = QtWidgets.QFileDialog.getExistingDirectory(self, 'Choose a folder for the CSV files')
        if not folder:
            return
        fitted = [s for s in self.spectra if s.result is not None and s.result.fitted]
        try:
            report.export_peaks_csv(fitted, os.path.join(folder, 'peaks.csv'))
            with open(os.path.join(folder, 'fit_record.json'), 'w', encoding='utf-8') as f:
                f.write(record.records_json(self.spectra))
            for i, s in enumerate(fitted):
                safe = ''.join(c if c.isalnum() else '_' for c in s.name)
                report.export_curves_csv(s, os.path.join(folder, f'curves_{i + 1}_{safe}.csv'))
        except OSError as e:
            return self._warn('Could not export', str(e))
        self.statusBar().showMessage(f'Exported peaks.csv, fit_record.json and {len(fitted)} curve file(s) to {folder}', 8000)

    def save_figure(self):
        if self.sp is None:
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, 'Save the plot', 'spectrum.png', 'Image (*.png *.svg *.pdf)')
        if path:
            sp = self.sp
            keep = sp.result
            sp.result = self._shown
            try:
                report.figure(sp, 'light').savefig(path)
            finally:
                sp.result = keep

    # ================================================================== the spectra list
    def _row_changed(self, row):
        if row != self.cur and 0 <= row < len(self.spectra):
            self.cur = row
            self.selected = None
            self._gesture = False
            self.refresh(reset_view=True)
            self.inspector.verticalScrollBar().setValue(0)

    def _list_menu(self, pos):
        it = self.list.itemAt(pos)
        if it is None:
            return
        row = self.list.row(it)
        m = QtWidgets.QMenu(self)
        m.addAction('Rename…').triggered.connect(lambda: self._rename(row))
        m.addAction('Remove from the list').triggered.connect(lambda: self._remove_spectrum(row))
        m.exec_(self.list.mapToGlobal(pos))

    def _rename(self, row):
        s = self.spectra[row]
        text, ok = QtWidgets.QInputDialog.getText(self, 'Rename', 'Name', text=s.name)
        if ok and text.strip():
            s.name = text.strip()
            self.refresh()

    def _remove_spectrum(self, row):
        s = self.spectra.pop(row)
        for d in (self._undo, self._redo, self._rec, self._diag, self._survey):
            d.pop(s.uid, None)
        self._stale.discard(s.uid)
        self.cur = min(self.cur if row > self.cur else max(self.cur - (1 if row < self.cur else 0), 0), len(self.spectra) - 1)
        self.selected = None
        self.refresh(reset_view=True)
