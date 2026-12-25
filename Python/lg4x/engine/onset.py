"""Valence-band maximum and secondary-electron cutoff by two-line crossing.

A straight line is fitted to the leading edge and another to the baseline; the onset is where they
cross.  With y = b x + a for each line,

    x* = (a_base - a_edge) / (b_edge - b_base)

and its 1-sigma error follows from the covariance matrices of the two line fits (they use different
data points, so they are independent).

The two windows are stored in ``spec.background.params`` as edge_a, edge_b, base_a, base_b.  When
they are missing, ``suggest_windows`` proposes them from the shape of the data.
"""
from __future__ import annotations

import numpy as np
from scipy.signal import savgol_filter

import xpspy as xp
from ..model import FitResult, P
from .context import FitContext, FitError
from .shapes import looks_like_counts

WINDOWS = ('edge_a', 'edge_b', 'base_a', 'base_b')


def _odd(n, lo=5):
    n = max(int(round(n)), lo)
    return n if n % 2 else n + 1


def suggest_windows(x, y):
    """(edge_a, edge_b, base_a, base_b): the steepest part of the first rise above the baseline, and
    the flat baseline before it."""
    order = np.argsort(x)
    xs, ys = np.asarray(x, float)[order], np.asarray(y, float)[order]
    n = len(xs)
    k = max(4, n // 10)
    if np.mean(ys[:k]) > np.mean(ys[-k:]):               # put the baseline at index 0
        xs, ys = xs[::-1], ys[::-1]
    sm = savgol_filter(ys, min(_odd(n / 15), _odd(n / 3)), 2) if n > 12 else ys
    base = float(np.median(ys[:k]))
    noise = float(np.std(np.diff(ys[:k])) / np.sqrt(2)) + 1e-12
    top = float(np.max(sm))
    rise = top - base
    above = np.where(sm > base + max(4 * noise, 0.03 * rise))[0]
    i_on = int(above[0]) if len(above) else n // 2
    # the first maximum after the onset limits the edge (a valence band has structure behind it); a
    # maximum counts only when the signal then falls by a clear fraction of its height, so that noise
    # on the rising edge does not end the search early
    i_top, best = i_on, sm[i_on]
    for i in range(i_on, n):
        if sm[i] > best:
            i_top, best = i, sm[i]
        elif best - sm[i] > max(0.12 * (best - base), 6 * noise):
            break
    level = sm[i_top] - base
    lo_i = next((i for i in range(i_on, i_top + 1) if sm[i] > base + 0.30 * level), i_on)
    hi_i = next((i for i in range(lo_i, i_top + 1) if sm[i] > base + 0.80 * level), i_top)
    if hi_i - lo_i < 3:
        lo_i, hi_i = max(i_on, 0), min(max(i_top, i_on + 4), n - 1)
    b_hi = max(i_on - max(2, (hi_i - lo_i) // 2), 4)
    b_lo = max(0, b_hi - max(k, 3 * (hi_i - lo_i)))
    return float(xs[lo_i]), float(xs[hi_i]), float(xs[b_lo]), float(xs[b_hi])


def _line(x, y, x_ref, weights):
    """Weighted straight-line fit in x - x_ref: (slope, intercept), covariance, residual."""
    if len(x) < 4:
        raise FitError('Each of the two windows needs at least 4 data points. Widen the window.')
    coef, cov = np.polyfit(x - x_ref, y, 1, w=weights, cov=True)
    return coef, cov, y - np.polyval(coef, x - x_ref)


def run(ctx: FitContext) -> FitResult:
    x, y, bg = ctx.x, ctx.y, ctx.spec.background
    stored = [bg.params.get(k) for k in WINDOWS]
    if all(p is not None for p in stored):
        ea, eb, ba, bb = (p.value for p in stored)
    else:
        ea, eb, ba, bb = suggest_windows(x, y)
    ea, eb, ba, bb = min(ea, eb), max(ea, eb), min(ba, bb), max(ba, bb)
    edge, base = (x >= ea) & (x <= eb), (x >= ba) & (x <= bb)
    counts = looks_like_counts(y)
    w = 1.0 / np.sqrt(np.clip(y, 1.0, None)) if counts else np.ones_like(y)
    x_ref = 0.5 * (ea + eb)
    (b1, a1), c1, r1 = _line(x[edge], y[edge], x_ref, w[edge])
    (b0, a0), c0, r0 = _line(x[base], y[base], x_ref, w[base])
    if abs(b1 - b0) < 1e-12 * max(abs(b1), abs(b0), 1e-300) or b1 == b0:
        raise FitError('The two lines are parallel, so they do not cross. Move the edge window onto the steep part.')
    d = b1 - b0
    cross = (a0 - a1) / d
    # d x*/d(b1, a1, b0, a0)
    J = np.array([-(a0 - a1) / d ** 2, -1.0 / d, (a0 - a1) / d ** 2, 1.0 / d])
    C = np.zeros((4, 4))
    C[:2, :2], C[2:, 2:] = c1, c0
    err = float(np.sqrt(max(J @ C @ J, 0.0)))
    onset = float(cross + x_ref)
    y_cross = float(a0 + b0 * cross)

    line_edge = np.polyval([b1, a1], x - x_ref)
    line_base = np.polyval([b0, a0], x - x_ref)
    used = edge | base
    fit = np.where(edge, line_edge, np.where(base, line_base, np.nan))
    resid = np.where(used, y - fit, np.nan)
    wres = (resid * w)[used]
    A, sA, zA = xp.abbe_test(wres)
    # is the edge straight in its window?  Judged by whether its residuals are random (Abbe criterion)
    # and, for counts, no larger than counting noise; R^2 would mostly measure the noise level
    edge_w = r1 * w[edge]
    edge_z = xp.abbe_test(edge_w[np.argsort(x[edge])])[2]
    edge_redchi = float(np.sum(edge_w ** 2) / max(int(edge.sum()) - 2, 1))
    ss_res = float(np.sum(r1 ** 2))
    ss_tot = float(np.sum((y[edge] - np.mean(y[edge])) ** 2))
    nvar, ndata = 4, int(used.sum())
    chisqr = float(np.sum(wres ** 2))
    stats = ctx.stats
    stats.update(dict(
        ndata=ndata, nvarys=nvar, chisqr=chisqr, redchi=chisqr / max(ndata - nvar, 1), aic=float('nan'), bic=float('nan'),
        rfactor=xp.r_factor(y[used], fit[used]), abbe=A, abbe_sigma=sA, abbe_z=zA, covariance=True, method='two lines',
        nfev=2, noise=float(np.std(np.concatenate([r1, r0]))), span=ctx.span, dx=ctx.dx, band_max=None, misfit=0.0,
        background=bg.kind, extrinsic=False, area_total=0.0, area_total_err=None, at_bound=[],
        weighting='poisson' if counts else 'none', bg_params=[], onset=onset, onset_err=err, onset_y=y_cross,
        edge_slope=float(b1), base_slope=float(b0), edge_r2=1.0 - ss_res / ss_tot if ss_tot > 0 else float('nan'),
        edge_points=int(edge.sum()), base_points=int(base.sum()), edge_abbe_z=float(edge_z),
        edge_redchi=edge_redchi))
    sp = ctx.spectrum
    if bg.kind == 'cutoff' and sp.hv is not None and sp.is_be():
        stats['work_function'] = float(sp.hv - onset)            # hv - BE(cutoff), bias not included
    for name, value in zip(WINDOWS, (ea, eb, ba, bb)):
        bg.params[name] = P(float(value), vary=False)
    # the lines are drawn a little beyond their windows, through the crossing point
    lo, hi = min(ba, ea, onset), max(bb, eb, onset)
    xs = np.array([lo, hi])
    extra = {'onset': {'x': onset, 'y': y_cross, 'err': err, 'edge': (xs, np.polyval([b1, a1], xs - x_ref)),
                       'base': (xs, np.polyval([b0, a0], xs - x_ref)),
                       'windows': {'edge': (ea, eb), 'base': (ba, bb)}}}
    params = {'onset': (onset, err, True, ''), 'edge_slope': (float(b1), float(np.sqrt(c1[0, 0])), True, ''),
              'base_slope': (float(b0), float(np.sqrt(c0[0, 0])), True, '')}
    return FitResult(fitted=True, x=x, y=y, fit=fit, background=line_base, components={}, residual=resid,
                     weights=w if counts else None, band=None, peaks=[], params=params, stats=stats,
                     spec=ctx.spec, extra=extra)
