"""The spectrum as the workspace.

Things that can be dragged ("handles"), by kind:

    top     round marker on a peak maximum      move the peak, change its height
    side    square marker at half height        change the width
    range   coloured vertical line              change the fit range
    node    diamond on the background           move a point of the spline baseline
    win     edge of an onset window             change the edge / baseline window (VBM, cutoff)

Tools: 'select' (drag handles; double-click adds a peak, or removes the spline point under the
pointer), 'add' (one click adds a peak), 'spline' (click adds a spline point), 'zoom', 'pan'.

Wheel and trackpad (handled in ``eventFilter``, see ``scroll``):
    scroll up / down            zoom the axis chosen in ``scroll_axis`` ('x' energy, 'y' intensity, 'both')
    Shift + scroll              zoom the intensity axis
    Ctrl or Cmd + scroll        zoom both axes
    swipe sideways              move along the energy axis
    pinch (macOS trackpad)      zoom both axes;  two-finger double tap: back to the automatic view

Names of peaks, survey labels and element markers are "floating": ``_place_labels`` keeps them inside
the visible area whenever the view changes, so they do not vanish when a peak top is zoomed out of view.

The view only reports gestures through signals; the main window changes the model and hands back a
new result to draw.  ``press`` / ``move`` / ``release`` take data coordinates, so tests can drive the
plot without a mouse.
"""
from __future__ import annotations

import numpy as np
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
from PyQt5 import QtCore, QtWidgets

from .. import plotting
from ..model import ONSET_KINDS

GRAB = 11          # pixels within which a handle is picked
HINTS = {'top': 'Drag to move the peak or change its height',
         'side': 'Drag to change the width',
         'range': 'Drag to change the fit range',
         'node': 'Drag to move this spline point; double-click removes it',
         'win': 'Drag to change this window'}
CURSORS = {'top': QtCore.Qt.SizeAllCursor, 'side': QtCore.Qt.SizeHorCursor, 'range': QtCore.Qt.SizeHorCursor,
           'node': QtCore.Qt.SizeAllCursor, 'win': QtCore.Qt.SizeHorCursor}


class PlotView(QtWidgets.QWidget):
    peakAdded = QtCore.pyqtSignal(float, float)               # x, height above background
    peakMoved = QtCore.pyqtSignal(str, float, float, bool)    # uid, centre, height, live
    peakWidth = QtCore.pyqtSignal(str, float, bool)           # uid, fwhm, live
    rangeMoved = QtCore.pyqtSignal(float, float, bool)        # x0, x1, live
    peakPicked = QtCore.pyqtSignal(str)                       # uid or ''
    nodeAdded = QtCore.pyqtSignal(float)                      # x
    nodeMoved = QtCore.pyqtSignal(int, float, float, bool)    # index, x, y on the plot, live
    nodeRemoved = QtCore.pyqtSignal(int)                      # index
    windowMoved = QtCore.pyqtSignal(str, float, bool)         # edge_a | edge_b | base_a | base_b, x, live
    hover = QtCore.pyqtSignal(str)                            # hint text
    cursor = QtCore.pyqtSignal(float, float)                  # energy and intensity under the pointer

    def __init__(self, parent=None):
        super().__init__(parent)
        self.theme = 'light'
        self.scale = 1.0                  # text size factor
        self.spectrum = None
        self.result = None
        self.selected = None
        self.tool = 'select'
        self.show_band = True
        self.labels = []                  # survey labels: (x, y, text)
        self.markers = []                 # element line markers: (x, text)
        self.show_names = True            # write each peak's name above it
        self.scroll_axis = 'x'            # what a plain scroll zooms: 'x', 'y' or 'both'
        self._floating = []               # (annotation, x, y or None, height in pixels): kept in view
        self._drag = None
        self._view = None                 # (xlim, ylim) chosen by the user, or None for automatic
        self._handles = []                # (kind, id, x, y)
        self._box = None
        self.fig = Figure(facecolor=plotting.THEMES[self.theme]['panel'])
        self.canvas = FigureCanvasQTAgg(self.fig)
        gs = self.fig.add_gridspec(2, 1, height_ratios=[1, 5.2], hspace=0.035)
        self.axr = self.fig.add_subplot(gs[0])
        self.ax = self.fig.add_subplot(gs[1], sharex=self.axr)
        self._margins()
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.canvas)
        self.canvas.setFocusPolicy(QtCore.Qt.ClickFocus)
        connect = self.canvas.mpl_connect
        connect('button_press_event', self._on_press)
        connect('motion_notify_event', self._on_move)
        connect('button_release_event', self._on_release)
        self.canvas.installEventFilter(self)          # wheel, trackpad swipe and pinch
        # energy and intensity under the pointer, shown beside it (it floats: the plot never changes size)
        self.readout = QtWidgets.QLabel(self.canvas)
        self.readout.setAttribute(QtCore.Qt.WA_TransparentForMouseEvents, True)
        self.readout.setTextFormat(QtCore.Qt.PlainText)
        self.readout.hide()
        self._style_readout()
        self.redraw()

    # ------------------------------------------------------------------ layout and state
    def _margins(self, w=None, h=None):
        """Margins in pixels (scaled with the text), so labels have room at any window size."""
        w, h = max(w or self.width(), 240), max(h or self.height(), 200)
        s = self.scale
        self.fig.subplots_adjust(left=(48 + 26 * s) / w, right=1 - 16 / w, bottom=(22 + 28 * s) / h, top=1 - 12 / h,
                                 hspace=0.035)

    def resizeEvent(self, e):
        super().resizeEvent(e)
        self._margins(e.size().width(), e.size().height())
        self.canvas.draw_idle()

    def set_theme(self, name):
        self.theme = name
        self.fig.set_facecolor(plotting.THEMES[name]['panel'])
        self._style_readout()
        self.redraw()

    # ------------------------------------------------------------------ pointer readout
    READOUT_OFFSET = (16, 14)                         # pixels right of and below the pointer

    def _style_readout(self):
        t = plotting.THEMES[self.theme]
        self.readout.setStyleSheet(f'QLabel {{ background: {t["panel"]}; color: {t["ink"]}; border: 1px solid {t["line"]};'
                                   f' border-radius: 4px; padding: 2px 6px; }}')

    def readout_text(self, x, y):
        sp = self.spectrum
        axis = {'BE': 'BE', 'KE': 'KE', 'PE': 'h\u03bd'}.get(sp.shown_axis() if sp is not None else 'BE', '')
        return f'{axis} {x:.2f} eV\n{y:.6g}'

    def show_readout(self, x, y):
        """Put the energy and intensity at (x, y) in a small box beside that point of the plot.  It moves to the
        other side of the pointer near the right or bottom edge, so it stays inside the plot."""
        if x is None or y is None or self.spectrum is None:
            return self.hide_readout()
        self.readout.setText(self.readout_text(x, y))
        self.readout.adjustSize()
        ratio = getattr(self.canvas, 'device_pixel_ratio', None) or getattr(self.canvas, '_dpi_ratio', 1.0)
        px, py = self._px(x, y)
        wx, wy = px / ratio, self.canvas.height() - py / ratio            # widget pixels, origin top-left
        dx, dy = self.READOUT_OFFSET
        w, h = self.readout.width(), self.readout.height()
        bb = self.ax.bbox
        right, bottom = bb.x1 / ratio, self.canvas.height() - bb.y0 / ratio
        left_x = wx + dx if wx + dx + w <= right else wx - dx - w
        top_y = wy + dy if wy + dy + h <= bottom else wy - dy - h
        self.readout.move(int(round(left_x)), int(round(top_y)))
        self.readout.show()
        self.readout.raise_()

    def hide_readout(self):
        self.readout.hide()

    def set_scale(self, scale):
        self.scale = float(scale)
        self._margins()
        self.redraw()

    def set_tool(self, tool):
        self.tool = tool
        self.canvas.setCursor({'add': QtCore.Qt.CrossCursor, 'spline': QtCore.Qt.CrossCursor, 'zoom': QtCore.Qt.CrossCursor,
                               'pan': QtCore.Qt.OpenHandCursor}.get(tool, QtCore.Qt.ArrowCursor))

    def show(self, spectrum, result, selected=None, reset_view=False, labels=None, markers=None):
        """Draw this spectrum with a preview or fit result (or None for data only)."""
        if reset_view or spectrum is not self.spectrum:
            self._view = None
        if spectrum is not self.spectrum:
            self.hide_readout()
        self.spectrum, self.result, self.selected = spectrum, result, selected
        self.labels, self.markers = labels or [], markers or []
        self.redraw()

    def fit_view(self):
        self._view = None
        self.redraw()

    def transform_view(self, a, b):
        """Keep the user's zoom on the same data when the energy scale changes (x -> a x + b)."""
        if self._view is not None:
            (x0, x1), y = self._view
            self._view = ((a * x0 + b, a * x1 + b), y)

    # ------------------------------------------------------------------ drawing
    def _bg_at(self, xv):
        """Background level at energy xv (the lowest data value when nothing is modelled yet)."""
        r = self.result
        if r is None:
            return float(np.min(self.spectrum.y)) if self.spectrum is not None else 0.0
        o = np.argsort(r.x)
        return float(np.interp(xv, r.x[o], r.background[o]))

    def _data_at(self, xv):
        x, y = self.spectrum.xc(), np.asarray(self.spectrum.y, float)
        o = np.argsort(x)
        return float(np.interp(xv, x[o], y[o]))

    def _range(self):
        """(lo, hi, x0, x1): limits of the data and of the fit range."""
        sp, r = self.spectrum, self.result
        x = sp.xc()
        lo, hi = float(min(x[0], x[-1])), float(max(x[0], x[-1]))
        if r is not None:
            return lo, hi, float(np.min(r.x)), float(np.max(r.x))
        x0 = lo if sp.spec.x0 is None else sp.spec.x0
        x1 = hi if sp.spec.x1 is None else sp.spec.x1
        return lo, hi, min(x0, x1), max(x0, x1)

    def redraw(self):
        t = plotting.THEMES[self.theme]
        self._handles = []
        self._floating = []
        if self.spectrum is None:
            self._draw_empty(t)
            return
        sp, r, s = self.spectrum, self.result, self.scale
        plotting.draw(self.ax, self.axr, sp, r, self.theme, selected=self.selected, show_band=self.show_band, scale=s)
        lo, hi, x0, x1 = self._range()
        for a, b in ((lo, x0), (x1, hi)):                 # shade what is outside the fit range
            if b - a > 1e-9:
                self.ax.axvspan(a, b, color=t['window'], alpha=0.75, lw=0, zorder=6)
        for xe in (x0, x1):
            self.ax.axvline(xe, color=t['accent'], lw=1.4, zorder=7)
            self._handles.append(('range', 'lo' if xe == x0 else 'hi', xe, None))
        if r is not None and 'onset' in r.extra:
            self._draw_windows(r, t)
        elif r is not None:
            self._draw_peak_handles(r, t)
        self._draw_nodes(t)
        self._draw_labels(t)
        if self._view is not None:
            self.ax.set_xlim(*self._view[0])
            self.ax.set_ylim(*self._view[1])
        elif r is not None and (x1 - x0) < 0.98 * (hi - lo):
            pad = 0.06 * (x1 - x0)                        # automatic view: the fit range with a little margin
            a, b = max(lo, x0 - pad), min(hi, x1 + pad)
            self.ax.set_xlim((b, a) if sp.is_be() else (a, b))
        self._place_labels()
        self.canvas.draw_idle()

    def _draw_empty(self, t):
        for a in (self.ax, self.axr):
            a.cla()
            plotting.style_axes(a, t)
            a.set_xticks([])
            a.set_yticks([])
        self.axr.set_visible(False)
        self.ax.text(0.5, 0.55, 'Open a spectrum to begin', transform=self.ax.transAxes, ha='center', va='center',
                     fontsize=15 * self.scale, color=t['muted'])
        self.ax.text(0.5, 0.46, 'File → Open, drop a file here, or load the examples', transform=self.ax.transAxes,
                     ha='center', va='center', fontsize=10 * self.scale, color=t['faint'])
        self.canvas.draw_idle()

    def _draw_peak_handles(self, r, t):
        for p in r.peaks:
            b = self._bg_at(p.center)
            pk = r.spec.peak(p.uid)
            col = plotting.peak_color(pk.color if pk else 0)
            sel = p.uid == self.selected
            self.ax.plot([p.center], [b + p.height], 'o', ms=9 if sel else 7, mfc=col, mec=t['panel'], mew=1.6, zorder=9)
            self._handles.append(('top', p.uid, p.center, b + p.height))
            if np.isfinite(p.fwhm) and (sel or len(r.peaks) <= 4):
                for sgn in (-1, 1):
                    xs = p.center + sgn * p.fwhm / 2
                    ys = self._bg_at(xs) + p.height / 2
                    self.ax.plot([xs], [ys], 's', ms=6 if sel else 5, mfc=t['panel'], mec=col, mew=1.5, zorder=9)
                    self._handles.append(('side', p.uid, xs, ys))
            if sel or self.show_names:
                ann = self.ax.annotate(p.label, (p.center, b + p.height), xytext=(0, 9), textcoords='offset points',
                                       ha='center', va='bottom', fontsize=(9 if sel else 8.5) * self.scale, zorder=10,
                                       color=t['ink'] if sel else t['muted'], fontweight='bold' if sel else 'normal',
                                       annotation_clip=False)
                self._floating.append((ann, p.center, b + p.height, 14 * self.scale + 9))

    def _draw_nodes(self, t):
        """Points of the spline baseline, drawn on the background curve."""
        bg = self.spectrum.spec.background
        if not bg.spline or bg.kind in ONSET_KINDS or bg.spline_kind == 'poly':      # a polynomial has no points
            return
        for i, node in enumerate(bg.nodes):
            y = self._bg_at(node.x) if self.result is not None else self._data_at(node.x)
            self.ax.plot([node.x], [y], 'D', ms=7.5, mfc=t['panel'], mec=t['warn'], mew=1.8, zorder=9)
            self._handles.append(('node', i, node.x, y))

    def _draw_windows(self, r, t):
        """The four draggable edges of the two onset windows."""
        w = r.extra['onset']['windows']
        for group, col in (('edge', t['good']), ('base', t['muted'])):
            for name, xv in zip((f'{group}_a', f'{group}_b'), w[group]):
                self.ax.axvline(xv, color=col, lw=1.3, ls='--', zorder=7)
                self._handles.append(('win', name, xv, None))

    def _draw_labels(self, t):
        if self.labels:                               # survey scan: likely core levels above the peaks
            ylo, yhi = self.ax.get_ylim()
            top = max((ly for _, ly, _ in self.labels), default=yhi)
            self.ax.set_ylim(ylo, max(yhi, top + 0.30 * (yhi - ylo)))
            for lx, ly, text in self.labels:
                auger = 'Auger' in text
                shown = text.replace(' (Auger)', '')
                ann = self.ax.annotate(shown, (lx, ly), xytext=(0, 10), textcoords='offset points', rotation=90,
                                       ha='center', va='bottom', fontsize=8.5 * self.scale, zorder=10,
                                       color=t['muted'] if auger else t['accent'],
                                       style='italic' if auger else 'normal', annotation_clip=False)
                self._floating.append((ann, lx, ly, 6.2 * self.scale * len(shown) + 12))
        if self.markers:                              # tabulated lines of elements the user asked for
            ylo, yhi = self.ax.get_ylim()
            for mx, text in self.markers:
                auger = 'Auger' in text              # Auger lines: dashed tick, italic label
                self.ax.axvline(mx, ymin=0.0, ymax=0.06, color=t['warn'], lw=1.4, zorder=8, ls='--' if auger else '-')
                # anchored to the bottom edge of the plot (axes fraction), so it stays there at any zoom
                ann = self.ax.annotate(text.replace(' (Auger)', ''), (mx, 0.075), xycoords=('data', 'axes fraction'),
                                       rotation=90, ha='center', va='bottom', fontsize=8 * self.scale, color=t['warn'],
                                       zorder=10, style='italic' if auger else 'normal', annotation_clip=False)
                self._floating.append((ann, mx, None, 0.0))

    def _place_labels(self):
        """Keep the floating labels inside the visible area.

        A label is shown when its energy is in view.  It normally sits just above its peak top; when the
        top is above the visible area, or too close to its upper edge for the text to fit, the label
        hangs from the upper edge instead.  A peak whose top is below the view has no label."""
        xa, xb = sorted(self.ax.get_xlim())
        ya, yb = sorted(self.ax.get_ylim())
        per_px = (yb - ya) / max(self.ax.bbox.height, 1.0)          # data units per pixel
        for ann, x, y, height_px in self._floating:
            if not (xa <= x <= xb) or (y is not None and y < ya):
                ann.set_visible(False)
                continue
            ann.set_visible(True)
            if y is None:                                 # element markers: fixed at the bottom edge
                continue
            if y + height_px * per_px > yb:               # no room above the peak top: hang from the top edge
                ann.xy = (x, min(y, yb))
                ann.set_position((0, -4))
                ann.set_va('top')
            else:
                ann.xy = (x, y)
                ann.set_position((0, 9 if ann.get_rotation() == 0 else 10))
                ann.set_va('bottom')

    # ------------------------------------------------------------------ geometry
    def _px(self, x, y):
        return self.ax.transData.transform((x, y))

    def _nearest(self, x, y):
        """(kind, id) of the handle under the pointer, or None.  Point handles win ties with lines."""
        if x is None or y is None:
            return None
        px, py = self._px(x, y)
        best, bd = None, GRAB
        for kind, hid, hx, hy in self._handles:
            if hy is None:
                d = abs(self._px(hx, y)[0] - px) + 3
            else:
                qx, qy = self._px(hx, hy)
                d = float(np.hypot(qx - px, qy - py))
            if d < bd:
                best, bd = (kind, hid), d
        return best

    def _peak_under(self, x, y):
        """uid of the peak whose filled area contains the point, if any."""
        r = self.result
        if r is None or x is None or not r.components:
            return None
        o = np.argsort(r.x)
        bg = float(np.interp(x, r.x[o], r.background[o]))
        best, bh = None, 0.0
        for p in r.peaks:
            c = float(np.interp(x, r.x[o], r.components[p.uid][o]))
            if bg <= y <= bg + c and c > bh:
                best, bh = p.uid, c
        return best

    def _peak(self, uid):
        return next((q for q in self.result.peaks if q.uid == uid), None) if self.result else None

    # ------------------------------------------------------------------ gestures (data coordinates)
    def press(self, x, y, double=False):
        if self.spectrum is None or x is None:
            return
        h = self._nearest(x, y)
        onset = self.spectrum.spec.background.kind in ONSET_KINDS
        if double and h is not None and h[0] == 'node':
            self.nodeRemoved.emit(int(h[1]))
            return
        if self.tool == 'spline' and h is None:
            self.nodeAdded.emit(float(x))
            return
        if not onset and (self.tool == 'add' or (double and self.tool == 'select' and h is None)):
            self.peakAdded.emit(float(x), float(y - self._bg_at(x)))
            return
        if self.tool == 'zoom':
            self._drag = ('zoom', x, y)
            return
        if self.tool == 'pan':
            self._drag = ('pan', x, y, self.ax.get_xlim(), self.ax.get_ylim(), self._px(x, y))
            return
        if h is None:
            self.peakPicked.emit(self._peak_under(x, y) or '')
            return
        if h[0] in ('top', 'side'):
            self.peakPicked.emit(h[1])
        self._drag = h

    def move(self, x, y):
        if self.spectrum is None or x is None:
            return
        d = self._drag
        self.cursor.emit(float(x), float(y))
        self.show_readout(float(x), float(y))
        if d is None:
            if self.tool in ('select', 'spline'):
                h = self._nearest(x, y)
                default = QtCore.Qt.CrossCursor if self.tool == 'spline' else QtCore.Qt.ArrowCursor
                self.canvas.setCursor(CURSORS.get(h[0], default) if h else default)
                self.hover.emit(HINTS.get(h[0], '') if h else '')
            return
        self._apply_drag(d, x, y, True)

    def release(self, x, y):
        d, self._drag = self._drag, None
        if d is None or self.spectrum is None:
            return
        if d[0] == 'zoom':
            if self._box is not None:
                self._box.remove()
                self._box = None
            if x is not None and abs(self._px(x, y)[0] - self._px(d[1], d[2])[0]) > 6:
                xs, ys = sorted((d[1], x)), sorted((d[2], y))
                self._view = ((xs[1], xs[0]) if self.spectrum.is_be() else (xs[0], xs[1]), (ys[0], ys[1]))
            self.redraw()
        elif x is not None and d[0] != 'pan':
            self._apply_drag(d, x, y, False)

    def _apply_drag(self, d, x, y, live):
        kind = d[0]
        if kind == 'top':
            self.peakMoved.emit(d[1], float(x), float(max(y - self._bg_at(x), 0.0)), live)
        elif kind == 'side':
            p = self._peak(d[1])
            if p is not None:
                self.peakWidth.emit(d[1], float(max(2 * abs(x - p.center), 0.05)), live)
        elif kind == 'range':
            self._range_to(d[1], x, live)
        elif kind == 'node':
            lo, hi, x0, x1 = self._range()
            self.nodeMoved.emit(int(d[1]), float(np.clip(x, x0, x1)), float(y), live)
        elif kind == 'win':
            lo, hi, x0, x1 = self._range()
            self.windowMoved.emit(d[1], float(np.clip(x, x0, x1)), live)
        elif kind == 'zoom' and live:
            if self._box is not None:
                self._box.remove()
            self._box = Rectangle((min(d[1], x), min(d[2], y)), abs(x - d[1]), abs(y - d[2]), fill=False,
                                  ec=plotting.THEMES[self.theme]['accent'], lw=1.2, ls='--', zorder=20)
            self.ax.add_patch(self._box)
            self.canvas.draw_idle()
        elif kind == 'pan' and live:
            px, py = self._px(x, y)
            (xa, xb), (ya, yb), (px0, py0) = d[3], d[4], d[5]
            box = self.ax.bbox
            ddx = (px - px0) / box.width * (xb - xa)
            ddy = (py - py0) / box.height * (yb - ya)
            self.ax.set_xlim(xa - ddx, xb - ddx)
            self.ax.set_ylim(ya - ddy, yb - ddy)
            self._view = (self.ax.get_xlim(), self.ax.get_ylim())
            self._drag = ('pan', x, y, self.ax.get_xlim(), self.ax.get_ylim(), (px, py))
            self._place_labels()
            self.canvas.draw_idle()

    def _range_to(self, which, x, live):
        lo, hi, x0, x1 = self._range()
        xa = self.spectrum.xc()
        x = float(np.clip(x, lo, hi))
        step = abs(xa[1] - xa[0]) if len(xa) > 1 else 0.1
        if which == 'lo':
            x0 = min(x, x1 - 8 * step)
        else:
            x1 = max(x, x0 + 8 * step)
        self.rangeMoved.emit(x0, x1, live)

    def zoom_at(self, x, factor, y=None, factor_y=1.0):
        """Scale the view around the point (x, y): the energy axis by ``factor``, the intensity axis by
        ``factor_y`` (a factor below 1 zooms in)."""
        (a, b) = self.ax.get_xlim()
        self.ax.set_xlim(x + (a - x) * factor, x + (b - x) * factor)
        if y is not None and factor_y != 1.0:
            (c, d) = self.ax.get_ylim()
            self.ax.set_ylim(y + (c - y) * factor_y, y + (d - y) * factor_y)
        self._view = (self.ax.get_xlim(), self.ax.get_ylim())
        self._place_labels()
        self.canvas.draw_idle()

    def pan_pixels(self, dx_px):
        """Move the view sideways by a distance on the screen (positive: the spectrum moves right)."""
        (a, b) = self.ax.get_xlim()
        d = dx_px * (b - a) / max(self.ax.bbox.width, 1.0)
        self.ax.set_xlim(a - d, b - d)
        self._view = (self.ax.get_xlim(), self.ax.get_ylim())
        self._place_labels()
        self.canvas.draw_idle()

    def scroll(self, x, y, dx_steps, dy_steps, shift=False, ctrl=False):
        """One wheel or trackpad scroll at the data point (x, y); steps are wheel notches (fractions for
        a trackpad), positive = away from the user / to the right.

            Shift            zoom the intensity axis      (macOS reports Shift + scroll as sideways)
            Ctrl or Cmd      zoom both axes
            mostly sideways  move along the energy axis
            otherwise        zoom the axis chosen in ``scroll_axis``"""
        if self.spectrum is None or x is None:
            return
        if shift:
            axis, steps = 'y', dy_steps if abs(dy_steps) >= abs(dx_steps) else dx_steps
        elif ctrl:
            axis, steps = 'both', dy_steps
        elif abs(dx_steps) > abs(dy_steps):
            self.pan_pixels(40.0 * dx_steps)
            return
        else:
            axis, steps = self.scroll_axis, dy_steps
        if not steps:
            return
        f = 0.85 ** float(np.clip(steps, -4, 4))
        self.zoom_at(x, f if axis in ('x', 'both') else 1.0, y, f if axis in ('y', 'both') else 1.0)

    def _data_at_widget_pos(self, pos):
        """Data coordinates under a position of the canvas widget, or (None, None) outside the plot."""
        ratio = getattr(self.canvas, 'device_pixel_ratio', None) or getattr(self.canvas, '_dpi_ratio', 1.0)
        px, py = pos.x() * ratio, (self.canvas.height() - pos.y()) * ratio
        if not self.ax.bbox.contains(px, py):
            return None, None
        x, y = self.ax.transData.inverted().transform((px, py))
        return float(x), float(y)

    def eventFilter(self, obj, event):
        """Wheel, trackpad swipe and pinch on the canvas (matplotlib would only pass on vertical wheel steps)."""
        if obj is self.canvas and self.spectrum is not None:
            kind = event.type()
            if kind == QtCore.QEvent.Leave:
                self.hide_readout()
            if kind == QtCore.QEvent.Wheel:
                pos = event.position() if hasattr(event, 'position') else event.pos()
                x, y = self._data_at_widget_pos(pos)
                mods = event.modifiers()
                delta = event.angleDelta()
                self.scroll(x, y, delta.x() / 120.0, delta.y() / 120.0, bool(mods & QtCore.Qt.ShiftModifier),
                            bool(mods & (QtCore.Qt.ControlModifier | QtCore.Qt.MetaModifier)))
                return True
            if kind == QtCore.QEvent.NativeGesture:
                gesture = event.gestureType()
                if gesture == QtCore.Qt.ZoomNativeGesture:            # pinch: both axes
                    x, y = self._data_at_widget_pos(event.pos())
                    if x is not None:
                        f = 1.0 / max(1.0 + float(event.value()), 0.2)
                        self.zoom_at(x, f, y, f)
                    return True
                if gesture == QtCore.Qt.SmartZoomNativeGesture:       # two-finger double tap
                    self.fit_view()
                    return True
        return super().eventFilter(obj, event)

    # ------------------------------------------------------------------ matplotlib events
    def _xy(self, e):
        if e.inaxes is self.ax:
            return e.xdata, e.ydata
        if e.x is None:
            return None, None
        x, y = self.ax.transData.inverted().transform((e.x, e.y))     # dragging outside the axes still works
        return float(x), float(y)

    def _on_press(self, e):
        if e.button == 1 and e.inaxes is self.ax:
            self.press(e.xdata, e.ydata, double=bool(e.dblclick))

    def _on_move(self, e):
        if self._drag is None and e.inaxes is not self.ax:
            self.hide_readout()
            return
        x, y = self._xy(e)
        self.move(x, y)

    def _on_release(self, e):
        if e.button == 1:
            x, y = self._xy(e)
            self.release(x, y)

