"""Main window of LG4X: the controller between the plot, the step panel and the engine.

The window is assembled from four groups of actions (mixins), each in its own module:

    actions_files   open, save, import, export, the spectra list
    actions_model   edit the model: energy scale, range, background, peaks, limits, survey tools
    actions_fit     fit, the assistant's suggestions, results, composition
    actions_view    window size, layout, text size, theme, help

This module holds what they share: construction of the window, the current state, ``edit`` (the one
way a model is changed), ``refresh`` (the one place the display is updated) and undo.

State
    spectra, cur     the open spectra and the index of the current one
    selected         uid of the selected peak
    _stale           uids of spectra whose model changed since their last fit
    _shown           the result currently drawn (a fit, or a preview of the edited model)
    _undo, _redo     per spectrum: lists of snapshots
    _rec, _diag,     per spectrum caches: recommended background, verdict of the last fit,
    _survey          survey labels
"""
from __future__ import annotations

import os

from PyQt5 import QtCore, QtGui, QtWidgets

from .. import __version__, assist, engine
from ..crosssection import Geometry
from ..model import ONSET_KINDS, STEP_KINDS, FitSpec
from . import guide, theme
from .actions_files import FileActions
from .actions_fit import FitActions
from .actions_model import ModelActions
from .actions_view import PLOT_SHARES, TEXT_SCALES, WINDOW_SIZES, ViewActions
from .panels import Inspector
from .plotview import PlotView
from .widgets import link_button, muted, restyle

# backgrounds that can be fitted without any peak
NO_PEAKS_NEEDED = ('fermi',) + ONSET_KINDS + STEP_KINDS


class SpectrumRow(QtWidgets.QWidget):
    """Two-line entry of the spectra list: name and fit state, then core level and file."""

    def __init__(self, parent=None):
        super().__init__(parent)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(8, 5, 8, 5)
        lay.setSpacing(1)
        top = QtWidgets.QHBoxLayout()
        top.setSpacing(6)
        self.name = QtWidgets.QLabel()
        f = self.name.font()
        f.setBold(True)
        self.name.setFont(f)
        self.name.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        self.state = QtWidgets.QLabel()
        self.state.setObjectName('state')
        top.addWidget(self.name, 1)
        top.addWidget(self.state, 0)
        self.sub = muted('', False)
        self.sub.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        lay.addLayout(top)
        lay.addWidget(self.sub)
        # the row only shows text: every click, anywhere on it, goes to the list and selects the spectrum
        self.setAttribute(QtCore.Qt.WA_TransparentForMouseEvents, True)
        for lab in (self.name, self.state, self.sub):
            lab.setTextInteractionFlags(QtCore.Qt.NoTextInteraction)
            lab.setAttribute(QtCore.Qt.WA_TransparentForMouseEvents, True)

    def load(self, sp, state, grade):
        src = os.path.basename(sp.source) if sp.source else ('example' if sp.meta.get('demo') else '')
        self.name.setText(sp.name.replace('Example: ', '') if sp.meta.get('demo') else sp.name)
        self.sub.setText('  ·  '.join(t for t in (sp.spec.line, src) if t) or ' ')
        self.state.setText(state)
        if self.state.property('grade') != grade:
            self.state.setProperty('grade', grade)
            restyle(self.state)
        self.tip = f'{sp.name}\n{sp.source}' if sp.source else sp.name


class MainWindow(QtWidgets.QMainWindow, FileActions, ModelActions, FitActions, ViewActions):
    def __init__(self, theme_name='light', remember=True, screen=None):
        super().__init__()
        self.remember = remember                 # keep window settings between sessions
        self.screen_override = screen            # a QRect to use instead of the real screen (tests)
        self.theme_name, self.text_scale = theme_name, 1.0
        self.scroll_axis, self.show_names = 'x', True       # plot: what a scroll zooms; names above the peaks
        self.spectra, self.cur = [], -1
        self.selected = None
        self._shown = None
        self._gesture = False                    # a drag is in progress (one undo step per drag)
        self._project = None
        self._classic = None
        self.rsf_correct = True                  # composition: sensitivity factors rescaled to the photon energy
        self.geometry_beta = Geometry()          # light polarisation and analyser angle (angular correction)
        self._reset_caches()
        self._load_settings()
        theme.apply(QtWidgets.QApplication.instance(), self.theme_name, self.text_scale)
        self.setAcceptDrops(True)
        self._build()
        self._build_actions()
        self._restore_layout()
        self.refresh()

    def _reset_caches(self):
        self._stale, self._undo, self._redo = set(), {}, {}
        self._rec, self._diag, self._survey = {}, {}, {}

    # ================================================================== construction
    def _left_width(self):
        return self.fontMetrics().horizontalAdvance('0') * 22 + 30

    def _build(self):
        self.splitter = QtWidgets.QSplitter(QtCore.Qt.Horizontal)
        self.splitter.setChildrenCollapsible(False)
        self.splitter.setHandleWidth(10)
        holder = QtWidgets.QWidget()
        holder.setObjectName('panel')
        root = QtWidgets.QHBoxLayout(holder)
        root.setContentsMargins(10, 10, 0, 6)
        root.addWidget(self.splitter)
        self.setCentralWidget(holder)

        self.left_panel = self._build_left()
        self.splitter.addWidget(self.left_panel)
        self.splitter.addWidget(self._build_plot())
        self.inspector = Inspector(self)
        self.splitter.addWidget(self.inspector)
        self.splitter.setStretchFactor(0, 0)
        self.splitter.setStretchFactor(1, 1)
        self.splitter.setStretchFactor(2, 0)

    def _build_left(self):
        """Spectra list, open buttons and the guide box."""
        left = QtWidgets.QVBoxLayout()
        left.setContentsMargins(0, 0, 0, 0)
        left.setSpacing(8)
        head = QtWidgets.QLabel('Spectra')
        head.setObjectName('sectionTitle')
        self.b_clear_all = link_button('Clear all', self.close_all)
        self.b_clear_all.setToolTip('Remove every spectrum from the list, to start a new set of samples')
        top = QtWidgets.QHBoxLayout()
        top.addWidget(head, 1)
        top.addWidget(self.b_clear_all)
        left.addLayout(top)
        self.list = QtWidgets.QListWidget()
        self.list.setVerticalScrollMode(QtWidgets.QAbstractItemView.ScrollPerPixel)
        self.list.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)
        self.list.viewport().setCursor(QtCore.Qt.PointingHandCursor)     # the whole row is a click target
        self.list.currentRowChanged.connect(self._row_changed)
        self.list.setContextMenuPolicy(QtCore.Qt.CustomContextMenu)
        self.list.customContextMenuRequested.connect(self._list_menu)
        left.addWidget(self.list, 1)
        row = QtWidgets.QHBoxLayout()
        b_open = QtWidgets.QPushButton('Open…')
        b_open.clicked.connect(self.open_dialog)
        b_examples = QtWidgets.QPushButton('Examples')
        b_examples.setToolTip('Practice spectra with known answers')
        b_examples.clicked.connect(self.load_examples)
        row.addWidget(b_open)
        row.addWidget(b_examples)
        left.addLayout(row)
        self.guide = QtWidgets.QFrame()
        self.guide.setObjectName('guide')
        gl = QtWidgets.QVBoxLayout(self.guide)
        gl.setContentsMargins(12, 10, 12, 11)
        gl.setSpacing(4)
        guide_head = QtWidgets.QLabel('What to do next')
        f = guide_head.font()
        f.setBold(True)
        guide_head.setFont(f)
        self.guide_text = QtWidgets.QLabel()
        self.guide_text.setWordWrap(True)
        gl.addWidget(guide_head)
        gl.addWidget(self.guide_text)
        left.addWidget(self.guide)
        panel = QtWidgets.QWidget()
        panel.setLayout(left)
        panel.setMinimumWidth(int(self._left_width()))
        return panel

    def _build_plot(self):
        """The plot in its frame, with the hint line below, and its gestures connected."""
        mid = QtWidgets.QVBoxLayout()
        mid.setContentsMargins(0, 0, 0, 0)
        mid.setSpacing(4)
        frame = QtWidgets.QFrame()
        frame.setObjectName('section')
        fl = QtWidgets.QVBoxLayout(frame)
        fl.setContentsMargins(6, 6, 6, 6)
        self.plot = PlotView()
        self.plot.scale = self.text_scale
        self.plot.scroll_axis, self.plot.show_names = self.scroll_axis, self.show_names
        fl.addWidget(self.plot)
        mid.addWidget(frame, 1)
        self.hint = muted('')                    # wraps; fixed at two lines so the plot never resizes with it
        self.hint.setAlignment(QtCore.Qt.AlignLeft | QtCore.Qt.AlignTop)
        self.hint.setFixedHeight(2 * self.hint.fontMetrics().lineSpacing() + 4)
        mid.addWidget(self.hint)
        p = self.plot
        p.peakAdded.connect(self.add_peak)
        p.peakMoved.connect(self._peak_moved)
        p.peakWidth.connect(self._peak_width)
        p.rangeMoved.connect(self._range_moved)
        p.peakPicked.connect(lambda uid: self.select_peak(uid or None))
        p.nodeAdded.connect(self._node_added)
        p.nodeMoved.connect(self._node_moved)
        p.nodeRemoved.connect(self._node_removed)
        p.windowMoved.connect(self._window_moved)
        p.hover.connect(self._hover)
        p.cursor.connect(self._cursor)
        panel = QtWidgets.QWidget()
        panel.setLayout(mid)
        panel.setMinimumWidth(320)
        return panel

    def _rebuild_inspector(self):
        """Replace the step panel (its field widths are computed from the font when it is built)."""
        old = self.inspector
        sizes = self.splitter.sizes()
        self.inspector = Inspector(self)
        self.splitter.replaceWidget(2, self.inspector)
        old.deleteLater()
        self.splitter.setSizes(sizes)

    def _action(self, text, slot, key=None, tip=None, checkable=False):
        a = QtWidgets.QAction(text, self)
        if key:
            a.setShortcut(QtGui.QKeySequence(key))
        if tip:
            a.setToolTip(tip + (f' ({QtGui.QKeySequence(key).toString(QtGui.QKeySequence.NativeText)})' if key else ''))
        a.setCheckable(checkable)
        a.triggered.connect(slot)
        return a

    def _build_actions(self):
        act = self._action
        self.a_open = act('Open…', self.open_dialog, 'Ctrl+O', 'Open spectra or a project')
        self.a_save = act('Save project', self.save_project, 'Ctrl+S', 'Save all spectra and models')
        self.a_saveas = act('Save project as…', lambda: self.save_project(True), 'Ctrl+Shift+S')
        self.a_examples = act('Load examples', self.load_examples)
        self.a_preset = act('Import a classic LG4X preset…', self.import_preset)
        self.a_model_save = act('Save this model as a preset…', self.save_preset, tip='Range, background, peaks, links '
                                'and all limits of the current spectrum, to use again on other data')
        self.a_model_load = act('Apply a model preset…', self.load_preset)
        self.a_record = act('Export fit record (JSON)…', self.export_record, tip='Every variable with value, error, '
                            'start, status and limits, for reproducing the fit in another program')
        self.a_close_all = act('Close all spectra', self.close_all)
        self.a_report = act('Save report…', self.save_report, 'Ctrl+R')
        self.a_csv = act('Export curves and peak table (CSV)…', self.export_csv)
        self.a_png = act('Save the plot as an image…', self.save_figure)
        self.a_quit = act('Quit', self.close, 'Ctrl+Q')
        self.a_undo = act('Undo', self.undo, 'Ctrl+Z', 'Undo the last change')
        self.a_redo = act('Redo', self.redo, 'Ctrl+Shift+Z', 'Redo')
        self.a_del = act('Delete selected peak', lambda: self.remove_peak(self.selected) if self.selected else None, 'Delete')
        self.a_clear_peaks = act('Clear all peaks', self.clear_peaks, 'Ctrl+Shift+Delete',
                                 'Delete every peak of this spectrum (Ctrl+Z brings them back)')
        self.a_fit = act('Fit', self.fit, 'Ctrl+Return', 'Fit the model to the data')
        self.a_fitall = act('Fit all spectra', self.fit_all)
        self.a_apply = act('Apply this model to the other regions of the same core level', self.apply_model)
        self.a_rules = act('Limits for all peaks…', self.rules_dialog)
        self.a_comp = act('Composition…', self.composition_dialog)
        self.a_geo = act('Light polarisation and analyser angle…', self.geometry_dialog, None,
                         'Angular (β) correction of the sensitivity factors')
        self.a_ident = act('Identify the peaks of a survey scan', self.identify_survey)
        self.a_about = act('About LG4X', self.about)
        self.a_keys = act('Mouse, keyboard and window', self.show_help, 'F1')
        self.tools = {}
        group = QtWidgets.QActionGroup(self)
        for key, text, tip, shortcut in (('select', 'Select', 'Drag peaks and range edges; double-click adds a peak', 'S'),
                                         ('add', 'Add peak', 'Click a peak top to add a peak', 'A'),
                                         ('zoom', 'Zoom', 'Drag a box to zoom in', 'Z'),
                                         ('pan', 'Pan', 'Drag to move the view', 'H')):
            a = act(text, lambda _=False, k=key: self.set_tool(k), shortcut, tip, True)
            group.addAction(a)
            self.tools[key] = a
        self.tools['select'].setChecked(True)
        self.a_view = act('Fit view', lambda: self.plot.fit_view(), 'F', 'Show the whole fit range again')
        self._build_menus()
        self._build_toolbar()
        self.cursor_label = self.plot.readout                    # energy and intensity: beside the pointer on the plot
        # fit progress: a bar and a Stop button at the right of the status bar, shown only while fitting
        self.fit_bar = QtWidgets.QProgressBar()
        self.fit_bar.setTextVisible(False)
        self.fit_bar.setFixedWidth(160)
        self.fit_bar.setFixedHeight(max(self.fontMetrics().height() - 2, 10))
        self.fit_bar.hide()
        self.b_stop = QtWidgets.QPushButton('Stop')
        self.b_stop.setToolTip('Stop the fit; the model stays as it was before pressing Fit (Esc).')
        self.b_stop.setShortcut(QtGui.QKeySequence(QtCore.Qt.Key_Escape))
        self.b_stop.clicked.connect(self.stop_fit)
        self.b_stop.hide()
        self.statusBar().addPermanentWidget(self.fit_bar)
        self.statusBar().addPermanentWidget(self.b_stop)
        self.statusBar().showMessage(f'LG4X {__version__}')

    def _build_menus(self):
        def fill(menu, actions):
            for a in actions:
                menu.addSeparator() if a is None else menu.addAction(a)

        mb = self.menuBar()
        fill(mb.addMenu('File'), (self.a_open, self.a_examples, self.a_close_all, None, self.a_save, self.a_saveas, None,
                                  self.a_model_save, self.a_model_load, self.a_preset, None, self.a_report,
                                  self.a_record, self.a_csv, self.a_png, None, self.a_quit))
        fill(mb.addMenu('Edit'), (self.a_undo, self.a_redo, None, self.a_del, self.a_clear_peaks))
        fill(mb.addMenu('Fit'), (self.a_fit, self.a_fitall, self.a_apply, None, self.a_rules, None, self.a_ident,
                                 self.a_comp, self.a_geo))
        view = mb.addMenu('View')
        fill(view, (*self.tools.values(), self.a_view, None))
        self._build_view_menu(view)
        fill(mb.addMenu('Help'), (self.a_keys, self.a_about))

    def _build_view_menu(self, view):
        """Window size, plot and panel widths, text size, theme."""
        act = self._action
        size = view.addMenu('Window size')
        for text, w, h in WINDOW_SIZES:
            size.addAction(act(text, lambda _=False, w=w, h=h: self.set_window_size(w, h)))
        size.addSeparator()
        size.addAction(act('Fill the screen', self.fill_screen))
        size.addAction(act('Custom…', self.window_size_dialog))
        share = view.addMenu('Plot and panel widths')
        for pct in PLOT_SHARES:
            share.addAction(act(f'Plot {pct} %  :  panel {100 - pct} %', lambda _=False, p=pct: self.set_plot_share(p)))
        text = view.addMenu('Text size')
        group = QtWidgets.QActionGroup(self)
        self.text_actions = []
        for pct in TEXT_SCALES:
            a = act(f'{pct} %', lambda _=False, p=pct: self.set_text_scale(p / 100), checkable=True)
            a.setChecked(abs(pct / 100 - self.text_scale) < 1e-9)
            group.addAction(a)
            text.addAction(a)
            self.text_actions.append((a, pct))
        scroll = view.addMenu('Scroll and trackpad zoom')
        group = QtWidgets.QActionGroup(self)
        for key, label in (('x', 'Energy axis'), ('y', 'Intensity axis'), ('both', 'Both axes')):
            a = act(label, lambda _=False, k=key: self.set_scroll_axis(k), checkable=True)
            a.setChecked(key == self.scroll_axis)
            group.addAction(a)
            scroll.addAction(a)
        self.a_names = act('Peak names on the plot', self.toggle_names, checkable=True)
        self.a_names.setChecked(self.show_names)
        view.addAction(self.a_names)
        self.a_list = act('Show the spectra list', self.toggle_list, checkable=True)
        self.a_list.setChecked(True)
        self.a_dark = act('Dark theme', self.toggle_theme, checkable=True)
        self.a_dark.setChecked(self.theme_name == 'dark')
        self.a_reset = act('Reset layout', self.reset_layout)
        self.a_classic = act('Open the classic table interface', self.open_classic)
        for a in (self.a_list, self.a_dark, self.a_reset, None, self.a_classic):
            view.addSeparator() if a is None else view.addAction(a)

    def _build_toolbar(self):
        tb = self.toolbar = self.addToolBar('Main')
        tb.setMovable(False)
        tb.setToolButtonStyle(QtCore.Qt.ToolButtonTextOnly)
        for a in (self.a_open, self.a_save, None, self.a_undo, self.a_redo, None, *self.tools.values(), self.a_view):
            tb.addSeparator() if a is None else tb.addAction(a)
        spacer = QtWidgets.QWidget()
        spacer.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Preferred)
        tb.addWidget(spacer)
        tb.addAction(self.a_comp)
        tb.addAction(self.a_report)
        self.tb_fit = QtWidgets.QPushButton('Fit')
        self.tb_fit.setObjectName('primary')
        self.tb_fit.setToolTip('Fit the model to the data (Ctrl+Return)')
        self.tb_fit.setMinimumWidth(96)
        self.tb_fit.clicked.connect(self.fit)
        pad = QtWidgets.QWidget()
        pad.setFixedWidth(6)
        tb.addWidget(pad)
        tb.addWidget(self.tb_fit)

    # ================================================================== state
    @property
    def sp(self):
        """The current spectrum, or None."""
        return self.spectra[self.cur] if 0 <= self.cur < len(self.spectra) else None

    def _fit_x(self, sp):
        """Energies inside the fit range."""
        x = sp.xc()
        lo = min(x[0], x[-1]) if sp.spec.x0 is None else sp.spec.x0
        hi = max(x[0], x[-1]) if sp.spec.x1 is None else sp.spec.x1
        return x[(x >= min(lo, hi)) & (x <= max(lo, hi))]

    def _preview(self):
        """(result, message): the model at its start values, or None and why it cannot be drawn."""
        try:
            return engine.run(self.sp, fit=False), ''
        except engine.FitError as e:
            return None, str(e)
        except Exception as e:                       # never let a preview take the window down
            return None, f'{type(e).__name__}: {e}'

    # ---- undo
    def _snapshot(self, sp):
        return (sp.spec.to_dict(), sp.result, sp.uid in self._stale, (sp.axis, sp.hv, sp.wf))

    def _push_undo(self):
        sp = self.sp
        if sp is None:
            return
        self._undo.setdefault(sp.uid, []).append(self._snapshot(sp))
        del self._undo[sp.uid][:-100]
        self._redo[sp.uid] = []

    def _restore(self, src, dst):
        sp = self.sp
        if sp is None or not src.get(sp.uid):
            return
        dst.setdefault(sp.uid, []).append(self._snapshot(sp))
        d, res, stale, (sp.axis, sp.hv, sp.wf) = src[sp.uid].pop()
        sp.spec, sp.result = FitSpec.from_dict(d), res
        self._stale.add(sp.uid) if stale else self._stale.discard(sp.uid)
        for cache in (self._diag, self._rec, self._survey):
            cache.pop(sp.uid, None)
        self._gesture = False
        self.refresh()

    def undo(self):
        self._restore(self._undo, self._redo)

    def redo(self):
        self._restore(self._redo, self._undo)

    # ---- the one way to change a model
    def edit(self, fn, live=False):
        """Apply ``fn(spec)`` to the model of the current spectrum.

        ``live`` marks a drag in progress: the whole drag is one undo step, and until it ends only the
        plot and the numbers on the peak cards are refreshed."""
        sp = self.sp
        if sp is None:
            return
        if not self._gesture:
            self._push_undo()
        self._gesture = bool(live)
        fn(sp.spec)
        if sp.result is not None:
            self._stale.add(sp.uid)
        if live:
            res, _ = self._preview()
            self._shown = res
            self.plot.show(sp, res, self.selected, labels=None, markers=self.plot.markers)
            self.inspector.live(sp, res, self.selected)
            if res is not None and 'onset' in res.extra:           # the crossing point follows the drag
                self.statusBar().showMessage(f"Crossing at {res.stats['onset']:.3f} ± {res.stats['onset_err']:.3f} eV")
        else:
            self.refresh()

    # ---- the one place the display is updated
    def refresh(self, reset_view=False):
        sp = self.sp
        if sp is None:
            self._shown = None
            self.plot.show(None, None)
            self.inspector.load(None, None, False, False, None)
            self._sync_list()
            self.guide_text.setText(guide.next_step(self))
            self._enable()
            return
        kind = sp.spec.background.kind
        msg = ''
        if kind in ONSET_KINDS:                        # a two-line crossing is instant: always up to date
            res, msg = self._onset(sp)
        elif sp.result is not None and sp.uid not in self._stale:
            res = sp.result
        elif not sp.spec.peaks and kind not in NO_PEAKS_NEEDED and not sp.spec.background.use_spline():
            res = None                                 # nothing to model yet: show the data alone
        else:
            res, msg = self._preview()
        fitted, stale = sp.result is not None, sp.uid in self._stale
        self._shown = res
        if self.selected and sp.spec.peak(self.selected) is None:
            self.selected = None
        survey = self._survey_state(sp) if assist.is_survey(sp) else None
        labels = survey['labels'] if (survey and survey['show'] and res is None) else None
        self.plot.show_band = sp.spec.options.band
        self.plot.show(sp, res, self.selected, reset_view, labels, self._markers(sp))
        if sp.uid not in self._rec:
            try:
                self._rec[sp.uid] = assist.recommend_background(sp)
            except Exception:
                self._rec[sp.uid] = None
        if fitted and sp.uid not in self._diag:
            self._diag[sp.uid] = assist.diagnose(sp.result, sp)
        self.inspector.load(sp, res, fitted, stale, self.selected, self._rec.get(sp.uid), self._diag.get(sp.uid), survey)
        self._sync_list()
        self.guide_text.setText(guide.next_step(self, msg))
        self.hint.setText(self._tool_hint())
        self._enable()
        self._fit_inspector()

    def _fit_inspector(self):
        """Make the step panel wide enough for its contents in the current font, but never more than 45 %
        of the screen: on a small display it scrolls sideways instead of pushing the window off-screen."""
        need = self.inspector.needed_width()
        limit = int(0.45 * self._available().width())
        self.inspector.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarAsNeeded if need > limit else
                                                    QtCore.Qt.ScrollBarAlwaysOff)
        self.inspector.setMinimumWidth(max(min(need, limit), 320))

    def _onset(self, sp):
        """Evaluate a valence-band maximum or cutoff and store it as the spectrum's result."""
        try:
            res = engine.run(sp)
        except engine.FitError as e:
            sp.result = None
            self._diag.pop(sp.uid, None)
            return None, str(e)
        sp.result = res
        self._stale.discard(sp.uid)
        self._diag[sp.uid] = assist.diagnose(res, sp)
        return res, ''

    def _enable(self):
        sp = self.sp
        on = sp is not None
        for a in (self.a_save, self.a_saveas, self.a_fit, self.a_fitall, self.a_png, self.a_preset, self.a_rules,
                  self.a_model_save, self.a_model_load, self.a_close_all, *self.tools.values(), self.a_view):
            a.setEnabled(on)
        self.b_clear_all.setVisible(on)
        fitted_any = any(s.result is not None and s.result.fitted for s in self.spectra)
        for a in (self.a_report, self.a_csv, self.a_comp, self.a_record):
            a.setEnabled(fitted_any)
        self.a_undo.setEnabled(on and bool(self._undo.get(sp.uid)))
        self.a_redo.setEnabled(on and bool(self._redo.get(sp.uid)))
        self.a_del.setEnabled(on and self.selected is not None)
        self.a_clear_peaks.setEnabled(on and bool(self.sp.spec.peaks))
        self.a_apply.setEnabled(on and bool(sp.spec.peaks))
        self.a_ident.setEnabled(on and assist.is_survey(sp))
        self.inspector.b_comp.setEnabled(fitted_any)
        self.tb_fit.setEnabled(on)
        self.tb_fit.setText('Fit again' if (on and sp.result is not None and sp.uid in self._stale) else 'Fit')
        name = os.path.basename(self._project) if self._project else 'untitled'
        self.setWindowTitle(f'LG4X {__version__} — {name}' if self.spectra else f'LG4X {__version__}')

    # ---- spectra list
    def _state_text(self, s):
        """(text, grade) for the spectra list."""
        if s.result is None:
            return '', ''
        if s.uid in self._stale:
            return 'edited', ''
        d = self._diag.get(s.uid)
        g = d[0] if d else ''
        return {'good': 'good', 'fair': 'fair', 'poor': 'poor'}.get(g, 'fitted'), g

    def _sync_list(self):
        self.list.blockSignals(True)
        while self.list.count() > len(self.spectra):
            self.list.takeItem(self.list.count() - 1)
        while self.list.count() < len(self.spectra):
            it = QtWidgets.QListWidgetItem()
            self.list.addItem(it)
            self.list.setItemWidget(it, SpectrumRow())
        for i, s in enumerate(self.spectra):
            it = self.list.item(i)
            w = self.list.itemWidget(it)
            w.load(s, *self._state_text(s))
            it.setSizeHint(QtCore.QSize(10, w.sizeHint().height()))
            it.setToolTip(w.tip)
        if self.list.currentRow() != self.cur:
            self.list.setCurrentRow(self.cur)
        self.list.blockSignals(False)

    # ---- small helpers
    def _hover(self, text):
        self.hint.setText(text or self._tool_hint())

    def _cursor(self, x, y):
        """The plot shows the energy and intensity beside the pointer itself (PlotView.show_readout)."""

    def _tool_hint(self):
        if self.sp is None:
            return ''
        if self.sp.spec.background.kind in ONSET_KINDS and self.plot.tool == 'select':
            return guide.TOOL_HINTS['onset']
        return guide.TOOL_HINTS.get(self.plot.tool, '')

    def _busy(self, on):
        if on:
            QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
        else:
            QtWidgets.QApplication.restoreOverrideCursor()

    def _warn(self, title, text):
        QtWidgets.QMessageBox.warning(self, title, text)

    def closeEvent(self, e):
        self._save_settings()
        e.accept()
