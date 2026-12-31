"""Window, layout and appearance: everything under the View and Help menus.

``ViewActions`` is mixed into the main window.  Choices are remembered between sessions with
QSettings (unless the window was created with ``remember=False``, as the tests do).
"""
from __future__ import annotations

import json
from dataclasses import asdict

from PyQt5 import QtCore, QtWidgets

from .. import __version__
from ..crosssection import Geometry
from . import theme
from .dialogs import WindowSizeDialog

WINDOW_SIZES = (('Small  (1180 × 720)', 1180, 720), ('Medium  (1480 × 900)', 1480, 900), ('Large  (1760 × 1040)', 1760, 1040))
PLOT_SHARES = (50, 60, 70)                     # percent of the width (after the spectra list) given to the plot
TEXT_SCALES = (85, 100, 115, 130, 150)         # percent of the platform's default text size


class ViewActions:
    # ================================================================== settings
    def _settings(self):
        return QtCore.QSettings('LG4X', 'LG4X') if self.remember else None

    def _load_settings(self):
        """Theme and text size, read before the window is built."""
        s = self._settings()
        if s is None:
            return
        self.theme_name = str(s.value('theme', self.theme_name))
        try:
            self.text_scale = min(max(float(s.value('text_scale', 1.0)), 0.7), 2.0)
        except (TypeError, ValueError):
            self.text_scale = 1.0
        self._load_geometry(s)
        axis = str(s.value('scroll_axis', 'x'))
        self.scroll_axis = axis if axis in ('x', 'y', 'both') else 'x'
        self.show_names = str(s.value('show_names', 'true')).lower() != 'false'

    def _restore_layout(self):
        """Window size and panel widths, applied after the window is built."""
        s = self._settings()
        size = s.value('size') if s is not None else None
        if size is not None and isinstance(size, QtCore.QSize) and size.isValid():
            self.set_window_size(size.width(), size.height(), announce=False)
        else:
            self.set_window_size(1480, 900, announce=False)
        if s is not None and s.value('splitter') is not None:
            self.splitter.restoreState(s.value('splitter'))
        else:
            self.set_plot_share(62, announce=False)
        if s is not None and str(s.value('show_list', 'true')).lower() == 'false':
            self.a_list.setChecked(False)
            self.left_panel.setVisible(False)
        if s is not None and str(s.value('maximized', 'false')).lower() == 'true':
            self.setWindowState(self.windowState() | QtCore.Qt.WindowMaximized)

    def _load_geometry(self, s):
        try:
            d = json.loads(str(s.value('beta_geometry', '') or '{}'))
            self.geometry_beta = Geometry(bool(d.get('enabled', False)),
                                          *(float(d[k]) for k in ('polarisation', 'theta_e', 'theta_k', 'acceptance')))
        except (KeyError, TypeError, ValueError):
            pass                                            # nothing stored yet: keep the default (off)

    def _save_geometry(self):
        s = self._settings()
        if s is not None:
            s.setValue('beta_geometry', json.dumps(asdict(self.geometry_beta)))

    def _save_settings(self):
        s = self._settings()
        if s is None:
            return
        s.setValue('theme', self.theme_name)
        s.setValue('text_scale', self.text_scale)
        s.setValue('scroll_axis', self.scroll_axis)
        s.setValue('show_names', self.show_names)
        s.setValue('maximized', self.isMaximized())
        if not self.isMaximized():
            s.setValue('size', self.size())
        s.setValue('splitter', self.splitter.saveState())
        s.setValue('show_list', self.left_panel.isVisible())

    # ================================================================== window size
    def _available(self):
        """The part of the screen a window may use (without task bar, dock or menu bar)."""
        if self.screen_override is not None:               # tests supply a screen size
            return self.screen_override
        screen = self.screen() if hasattr(self, 'screen') else None
        screen = screen or QtWidgets.QApplication.primaryScreen()
        return screen.availableGeometry() if screen is not None else QtCore.QRect(0, 0, 1920, 1080)

    def set_window_size(self, width, height, announce=True):
        """Resize the window, never larger than the screen, and keep it on the screen."""
        area = self._available()
        frame = self.frameGeometry().height() - self.geometry().height()       # title bar
        w = int(min(width, area.width()))
        h = int(min(height, area.height() - max(frame, 0)))
        if self.isMaximized() or self.isFullScreen():
            self.showNormal()
        self.resize(w, h)
        x = min(max(self.x(), area.left()), max(area.right() - w, area.left()))
        y = min(max(self.y(), area.top()), max(area.bottom() - h - max(frame, 0), area.top()))
        self.move(x, y)
        if announce:
            clipped = w < width or h < height
            self.statusBar().showMessage(f'Window {w} × {h}' + (' (limited by this screen)' if clipped else ''), 5000)

    def window_size_dialog(self):
        dlg = WindowSizeDialog(self.width(), self.height(), self._available(), self)
        if dlg.exec_():
            self.set_window_size(*dlg.size())

    def fill_screen(self):
        self.showMaximized()

    # ================================================================== layout
    def set_plot_share(self, percent, announce=True):
        """Give the plot this share of the width that the plot and the step panel have together."""
        sizes = self.splitter.sizes()
        left = sizes[0] if self.left_panel.isVisible() else 0
        rest = max(sum(sizes) - left, 600) if sum(sizes) > 0 else max(self.width() - left - 30, 600)
        panel = max(int(rest * (100 - percent) / 100), self.inspector.minimumWidth())
        self.splitter.setSizes([left, max(rest - panel, 300), panel])
        if announce:
            self.statusBar().showMessage(f'Plot {percent} % : panel {100 - percent} %. You can also drag the divider.', 5000)

    def toggle_list(self, show):
        self.left_panel.setVisible(bool(show))

    def reset_layout(self):
        self.a_list.setChecked(True)
        self.left_panel.setVisible(True)
        if abs(self.text_scale - 1.0) > 1e-9:
            self.set_text_scale(1.0)
        self.set_window_size(1480, 900, announce=False)
        self.splitter.setSizes([self.left_panel.sizeHint().width(), 10, 10])
        self.set_plot_share(62, announce=False)
        self.statusBar().showMessage('Layout reset.', 5000)

    # ================================================================== appearance
    def set_text_scale(self, scale):
        """Text size as a factor of the platform default.  Rebuilds the step panel, whose field widths
        depend on the font."""
        self.text_scale = float(scale)
        for a, pct in self.text_actions:
            a.setChecked(abs(pct / 100 - self.text_scale) < 1e-9)
        theme.apply(QtWidgets.QApplication.instance(), self.theme_name, self.text_scale)
        self.plot.set_scale(self.text_scale)
        self._rebuild_inspector()
        self.left_panel.setMinimumWidth(int(self._left_width()))
        self.refresh()

    def set_scroll_axis(self, axis):
        """What a plain wheel or trackpad scroll zooms: 'x' (energy), 'y' (intensity) or 'both'."""
        self.scroll_axis = self.plot.scroll_axis = axis
        words = {'x': 'the energy axis', 'y': 'the intensity axis', 'both': 'both axes'}[axis]
        self.statusBar().showMessage(f'Scrolling now zooms {words}. Shift + scroll: intensity; Ctrl/Cmd + scroll: both.', 8000)

    def toggle_names(self, show):
        self.show_names = self.plot.show_names = bool(show)
        self.plot.redraw()

    def toggle_theme(self, dark):
        self.theme_name = 'dark' if dark else 'light'
        theme.apply(QtWidgets.QApplication.instance(), self.theme_name, self.text_scale)
        self.plot.set_theme(self.theme_name)
        self.refresh()

    # ================================================================== other windows
    def open_classic(self):
        try:
            import main as classic
            self._classic = classic.PrettyWidget()
        except Exception as e:
            self._warn('Classic interface', f'Could not start it: {type(e).__name__}: {e}')

    def show_help(self):
        QtWidgets.QMessageBox.information(self, 'Mouse and keyboard', (
            '<b>In the plot</b><br>'
            'Double-click: add a peak there<br>'
            'Drag a round handle: move a peak, change its height<br>'
            'Drag a square handle: change its width<br>'
            'Drag a coloured edge: change the fit range<br>'
            'Drag a diamond: move a spline point · double-click removes it<br>'
            'Drag a dashed edge: change a window (valence band maximum, cutoff)<br>'
            'Click a peak: select it<br><br>'
            '<b>Wheel and trackpad</b><br>'
            'Scroll: zoom (energy axis by default; change it under View → Scroll and trackpad zoom)<br>'
            'Shift + scroll: zoom the intensity axis · Ctrl or Cmd + scroll: zoom both axes<br>'
            'Swipe sideways: move along the energy axis<br>'
            'Drop-down lists (peak shape, background, …) ignore the wheel: click to change them<br>'
            'Pinch (macOS trackpad): zoom both axes · two-finger double tap: whole range<br><br>'
            '<b>Keys</b><br>'
            'Ctrl+Return: fit · Delete: remove the selected peak · Ctrl+Shift+Delete: clear all peaks<br>'
            'Ctrl+Z / Ctrl+Shift+Z: undo / redo<br>'
            'S select · A add peak · Z zoom · H pan · F fit view<br><br>'
            '<b>Window</b><br>'
            'View menu: window size, plot and panel widths, text size. Drag the dividers between the three areas.'))

    def about(self):
        QtWidgets.QMessageBox.about(self, 'About LG4X', (
            f'<b>LG4X {__version__}</b><br>XPS curve fitting built on lmfit.<br><br>'
            'Original program and classic interface: Hideki Nakajima, Synchrotron Light Research Institute, Thailand.<br><br>'
            'Typical chemical-state energies and spin-orbit splittings in the program are handbook values meant as '
            'starting points for a fit; check a reference before reporting an assignment.'))
