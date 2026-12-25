"""Shared look of LG4X: colour tokens and the routine that draws a spectrum with its fit.

The same routine draws the interactive plot and the figures in the report, so they match.
"""
from __future__ import annotations

import numpy as np

# peak colours: distinguishable with common colour-vision deficiencies, readable on light and dark
PEAK_COLORS = ['#1F77B4', '#E69F00', '#1B9E77', '#CC5A8A', '#7B61C9', '#D55E00', '#3FA7D6', '#8A8F3C']

THEMES = {
    'light': dict(window='#EEF1F4', panel='#FFFFFF', plot='#FFFFFF', ink='#18222D', muted='#5B6877', faint='#8D99A6',
                  line='#D5DBE2', grid='#E7EBEF', accent='#0B6E7C', accent_ink='#FFFFFF', accent_soft='#DCEEF0',
                  good='#2B7A4B', warn='#9A6200', bad='#B0382C', good_soft='#E3F1E8', warn_soft='#FBF0D9',
                  bad_soft='#F8E2DF', data='#3A4654', fit='#10161D', band='#C9CED4', select='#0B6E7C'),
    'dark': dict(window='#14181D', panel='#1D2229', plot='#191D23', ink='#E7EBF0', muted='#A3AEBB', faint='#77828F',
                 line='#333B45', grid='#272D35', accent='#45B8C8', accent_ink='#0D1317', accent_soft='#1F3A40',
                 good='#6CC08B', warn='#E2B04A', bad='#EC7C6F', good_soft='#1F3327', warn_soft='#3A3019',
                 bad_soft='#3D2320', data='#C4CCD6', fit='#F4F6F8', band='#3A424D', select='#45B8C8'),
}


def peak_color(i):
    return PEAK_COLORS[i % len(PEAK_COLORS)]


def style_axes(ax, t, small=False, scale=1.0):
    ax.set_facecolor(t['plot'])
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    for side in ('left', 'bottom'):
        ax.spines[side].set_color(t['line'])
    ax.tick_params(colors=t['muted'], labelsize=(8 if small else 9) * scale, length=3)
    ax.grid(True, color=t['grid'], lw=0.6)
    ax.set_axisbelow(True)


def draw(ax, axr, spectrum, result, theme='light', selected=None, show_band=True, full=True, labels=True, scale=1.0):
    """Draw data, fit, background and peaks on ``ax`` and the residual on ``axr``.

    result may be None (data only), a preview or a fit.  ``scale`` multiplies all text sizes.
    Returns the y-limits that keep the measured spectrum in view."""
    t = THEMES[theme]
    ax.cla()
    axr.cla()
    style_axes(ax, t, scale=scale)
    style_axes(axr, t, small=True, scale=scale)
    x, y = spectrum.xc(), np.asarray(spectrum.y, float)
    dx_, dy_ = (x, y) if (full or result is None) else (result.x, result.y)
    if len(dx_) > 700:                       # dense data (survey scans) read better as a line
        ax.plot(dx_, dy_, '-', lw=1.0, color=t['data'], zorder=3, label='data')
    else:
        ax.plot(dx_, dy_, '.', ms=3.2, color=t['data'], alpha=0.85, zorder=3, label='data')
    axr.set_visible(result is not None)
    lo, hi = float(np.min(y)), float(np.max(y))
    if result is not None and 'onset' in result.extra:
        _draw_onset(ax, result, t, scale)
        _draw_residual(axr, result, t, scale)
    elif result is not None:
        rx, bgc = result.x, result.background
        if result.band is not None and show_band:
            ax.fill_between(rx, result.fit - result.band, result.fit + result.band, color=t['band'], lw=0, zorder=1,
                            label='95 % band')
        order = {p.uid: i for i, p in enumerate(result.spec.peaks)}
        for uid, comp in result.components.items():
            pk = result.spec.peak(uid)
            i = order.get(uid, 0)
            col = peak_color(pk.color if pk is not None else i)
            sel = uid == selected
            feature = pk is not None and pk.role == 'feature'
            ax.fill_between(rx, bgc, bgc + comp, color=col, alpha=0.16 if feature else (0.42 if sel else 0.28),
                            lw=0, zorder=2, hatch='///' if feature else None, edgecolor=col if feature else None)
            ax.plot(rx, bgc + comp, color=col, lw=2.0 if sel else 1.1, zorder=4,
                    label=(pk.name(i) if pk is not None else None) if labels else None)
        if result.bg_extrinsic is not None:
            ax.plot(rx, result.bg_extrinsic, color=t['faint'], lw=1.0, ls=':', zorder=4, label='Tougaard part')
        ax.plot(rx, bgc, color=t['muted'], lw=1.1, ls='--', zorder=4, label='background')
        ax.plot(rx, result.fit, color=t['fit'], lw=1.5, zorder=5, label='fit' if result.fitted else 'model (not fitted)',
                alpha=1.0 if result.fitted else 0.75, ls='-' if result.fitted else (0, (5, 2)))
        lo = min(lo, float(np.min(bgc)))
        hi = max(hi, float(np.max(result.fit)))
        _draw_residual(axr, result, t, scale)
    span = hi - lo if hi > lo else (abs(hi) or 1.0)
    ylim = (lo - 0.05 * span, hi + 0.10 * span)
    ax.set_ylim(*ylim)
    if spectrum.is_be():                     # binding energy is drawn increasing to the left
        ax.set_xlim(max(x[0], x[-1]), min(x[0], x[-1]))
    else:
        ax.set_xlim(min(x[0], x[-1]), max(x[0], x[-1]))
    ax.set_xlabel(spectrum.axis_label(), color=t['muted'], fontsize=10 * scale)
    ax.set_ylabel('Intensity' + (f' ({spectrum.unit})' if spectrum.unit else ''), color=t['muted'], fontsize=10 * scale)
    axr.tick_params(labelbottom=False)
    return ylim


def _draw_residual(axr, result, t, scale):
    res = result.residual * (result.weights if result.weights is not None else 1.0)
    axr.axhline(0, color=t['line'], lw=1)
    if result.weights is not None:
        for v in (-2, 2):
            axr.axhline(v, color=t['grid'], lw=1, ls='--')
    axr.plot(result.x, res, '.', ms=2.6, color=t['good'] if result.fitted else t['faint'])
    ok = res[np.isfinite(res)]
    m = float(np.max(np.abs(ok))) if len(ok) else 1.0
    axr.set_ylim(-1.2 * max(m, 1e-9), 1.2 * max(m, 1e-9))
    axr.set_ylabel('residual / σ' if result.weights is not None else 'residual', fontsize=8 * scale, color=t['muted'])


def _draw_onset(ax, result, t, scale):
    """Valence-band maximum / cutoff: the two fitted lines, their windows and the crossing point."""
    o = result.extra['onset']
    for name, col in (('base', t['muted']), ('edge', t['good'])):
        a, b = o['windows'][name]
        ax.axvspan(a, b, color=col, alpha=0.10, lw=0, zorder=1)
        xs, ys = o[name]
        ax.plot(xs, ys, color=col, lw=1.6, zorder=5, label='edge line' if name == 'edge' else 'baseline line')
    ax.plot([o['x']], [o['y']], 'o', ms=9, mfc=t['panel'], mec=t['bad'], mew=2.2, zorder=8)
    ax.annotate(f"{o['x']:.2f} eV", (o['x'], o['y']), xytext=(0, 12), textcoords='offset points', ha='center',
                fontsize=9.5 * scale, color=t['ink'], zorder=9, fontweight='bold')
