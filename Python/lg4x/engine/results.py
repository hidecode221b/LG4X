"""From an lmfit result to a FitResult: curves, peak values with errors, statistics."""
from __future__ import annotations

import math

import numpy as np

import xpspy as xp
from ..model import FitResult, PeakResult, P
from . import peaks as peak_params
from .context import FitContext
from .fitting import at_bound
from .shapes import KB

BG_PARAM_NAMES = ('offset', 'k', 's', 'Tw', 'sd', 'B', 'y_a', 'y_b', 'amp', 'ef', 'kt', 'gw', 'pos', 'wid',
                  'c0', 'c1', 'c2', 'c3', 'd1', 'd2', 'd3')


def collect(ctx: FitContext, out, bg_static, weights) -> FitResult:
    """Build the FitResult of a fit or preview."""
    spec, x, y, fit = ctx.spec, ctx.x, ctx.y, ctx.fit
    peaks, models, P_ = spec.peaks, ctx.peak_models, out.params
    comps = {pk.uid: models[i].eval(params=P_, x=x) for i, pk in enumerate(peaks)}
    peak_total = sum(comps.values()) if comps else np.zeros(len(x))
    background = bg_static + (out.best_fit - peak_total)        # everything that is not a peak
    fit_total = out.best_fit + bg_static
    resid = y - fit_total
    bg_extrinsic = None
    if 'tougaard' in ctx.state and 'B' in P_:
        bg_extrinsic = P_['offset'].value + P_['B'].value * ctx.state['tougaard']

    have_cov = fit and out.covar is not None and bool(out.var_names) and bool(np.all(np.isfinite(out.covar)))
    values, errors = _derived(ctx, out, have_cov)
    n = len(peaks)

    def at(k, i):
        e = errors[k * n + i]
        return float(values[k * n + i]), (float(e) if np.isfinite(e) else None)

    index = {pk.uid: i for i, pk in enumerate(peaks)}
    dropped = ctx.stats.get('links_dropped', [])
    results = []
    for i, pk in enumerate(peaks):
        centre = P_[peak_params.prefix(i) + 'center']
        (fw, fwe), (hh, hhe), (aa, aae), (pc, pce) = at(0, i), at(1, i), at(2, i), at(3, i)
        results.append(PeakResult(pk.uid, pk.name(i), pk.shape, pk.role, centre.value,
                                  centre.stderr if (fit and centre.stderr) else None,
                                  fw, fwe, hh, hhe, aa, aae, pc, pce, _link_text(ctx, i, index, dropped, P_)))

    band = None
    if have_cov and spec.options.band:
        try:
            band = out.eval_uncertainty(sigma=2, x=x)
        except Exception:
            band = None

    stats = ctx.stats
    weighted = resid * weights if weights is not None else resid
    A, sA, zA = xp.abbe_test(weighted)
    stats.update(dict(
        ndata=int(out.ndata), nvarys=int(out.nvarys), chisqr=float(out.chisqr), redchi=float(out.redchi),
        aic=float(out.aic), bic=float(out.bic), rfactor=xp.r_factor(y, fit_total), abbe=A, abbe_sigma=sA, abbe_z=zA,
        covariance=bool(have_cov), method=str(out.method), nfev=int(out.nfev), noise=float(np.std(resid)),
        span=ctx.span, dx=ctx.dx, band_max=float(np.max(band)) if band is not None else None,
        misfit=float(np.sqrt(np.mean(resid ** 2)) / max(np.max(fit_total - background), 1e-12)),
        background=spec.background.kind, extrinsic=bool(stats.get('extrinsic', False)),
        area_total=float(values[-1]), area_total_err=float(errors[-1]) if (n and np.isfinite(errors[-1])) else None,
        at_bound=[nm for nm in out.var_names if at_bound(P_[nm], ctx.pars[nm].value)] if fit else []))
    _background_stats(ctx, P_, comps)

    correlations = []
    if have_cov:
        names = out.var_names
        for a in range(len(names)):
            for b in range(a + 1, len(names)):
                d = out.covar[a, a] * out.covar[b, b]
                r = out.covar[a, b] / math.sqrt(d) if d > 0 else 0.0
                if abs(r) >= 0.9:
                    correlations.append((names[a], names[b], float(r)))
        correlations.sort(key=lambda t: -abs(t[2]))

    _write_back(ctx, P_)
    # engine name -> (value, error, fitted?, expression, lower bound, upper bound, start value): enough to
    # repeat the fit elsewhere
    def _finite(v):
        return float(v) if (v is not None and np.isfinite(v)) else None
    start = ctx.stats.pop('start_values', {})
    params = {nm: (float(p.value), float(p.stderr) if p.stderr else None, bool(p.vary), p.expr or '',
                   _finite(p.min), _finite(p.max), start.get(nm, _finite(p.init_value)))
              for nm, p in P_.items()}
    kernel = stats.get('tougaard_kernel')
    if kernel:                                   # constants of the Tougaard cross-section: set, not fitted
        for nm, v in kernel.items():
            params[nm] = (float(v), None, False, '', None, None, float(v))
    if 'tougaard_B' in stats and 'B' not in params:                 # static Tougaard: B is matched or held
        params['B'] = (float(stats['tougaard_B']), None, False, '', None, None, None)
    return FitResult(fitted=fit, x=x, y=y, fit=fit_total, background=background, bg_extrinsic=bg_extrinsic,
                     components=comps, residual=resid, weights=weights, band=band, peaks=results, params=params,
                     stats=stats, correlations=correlations, report=out.fit_report(min_correl=0.5) if fit else '',
                     spec=spec, success=bool(out.success), message=str(getattr(out, 'message', '')))


# --------------------------------------------------------------------------
def _derived(ctx, out, have_cov):
    """FWHM, height, area and share of every peak, then the total area of the photoemission peaks.

    Returned as one vector [fwhm..., height..., area..., share..., total] with its 1-sigma errors,
    propagated from the covariance matrix C of the fitted parameters as sqrt(diag(J C J^T)); J is a
    central-difference Jacobian with steps of 1e-3 sigma per parameter."""
    models, peaks, x = ctx.peak_models, ctx.spec.peaks, ctx.x
    fine = np.linspace(np.min(x), np.max(x), max(4001, 10 * len(x)))
    counted = [i for i, pk in enumerate(peaks) if pk.role == 'peak']

    def f(params):
        fw, h, a = [], [], []
        for m in models:
            c = m.eval(params=params, x=fine)
            fw.append(xp.numeric_fwhm(fine, c))
            h.append(np.max(c))
            a.append(xp.area(fine, c))
        a = np.array(a)
        total = a[counted].sum() if counted else 0.0
        share = np.array([100 * a[i] / total if (i in counted and total > 0) else np.nan for i in range(len(a))])
        return np.concatenate([fw, h, a, share, [total]])

    P_ = out.params
    v0 = f(P_) if peaks else np.zeros(1)
    err = np.full_like(v0, np.nan)
    if not (peaks and have_cov):
        return v0, err
    pp = P_.copy()
    J = np.zeros((len(v0), len(out.var_names)))
    for j, name in enumerate(out.var_names):
        val = P_[name].value
        s = math.sqrt(max(out.covar[j, j], 0.0))
        h = 1e-3 * s if s > 0 else 1e-7 * (abs(val) + 1e-7)
        pp[name].value = val + h
        pp.update_constraints()
        up, hp = f(pp), pp[name].value - val
        pp[name].value = val - h
        pp.update_constraints()
        dn, hm = f(pp), val - pp[name].value
        pp[name].value = val
        pp.update_constraints()
        if hp + hm > 0:
            J[:, j] = (up - dn) / (hp + hm)
    with np.errstate(invalid='ignore'):
        err = np.sqrt(np.clip(np.diag(J @ out.covar @ J.T), 0, None))
    return v0, err


def _link_text(ctx, i, index, dropped, P_):
    pk = ctx.spec.peaks[i]
    if not pk.link_to or pk.link_to not in index or pk.name(i) in dropped:
        return ''
    pre, j = peak_params.prefix(i), index[pk.link_to]
    bits = []
    if pk.link_shift is not None:
        bits.append(f"{P_[pre + 'split'].value:+.3g} eV")
    if pk.link_area is not None:
        bits.append(f"area ×{P_[pre + 'aratio'].value:.3g}")
    if pk.link_width is not None:
        bits.append(f"width ×{P_[pre + 'wratio'].value:.3g}")
    return f'{ctx.spec.peaks[j].name(j)}: ' + ', '.join(bits)


def _background_stats(ctx, P_, comps):
    stats, kind = ctx.stats, ctx.spec.background.kind
    if kind == 'fermi':
        gw = P_['gw'].value
        w1090, dfwhm = xp.edge_widths(P_['kt'].value, gw)
        stats.update(ef=P_['ef'].value, ef_err=P_['ef'].stderr, kt=P_['kt'].value, gw=gw, gw_err=P_['gw'].stderr,
                     edge_1090=w1090, edge_dfwhm=dfwhm, temperature=P_['kt'].value / KB)
    if kind in ('arctan', 'erf'):
        stats.update(step_pos=P_['pos'].value, step_pos_err=P_['pos'].stderr, step_wid=P_['wid'].value,
                     step_height=P_['amp'].value)
    if ctx.groups:                                   # area of the peak-generated background relative to its peaks
        peaks = ctx.spec.peaks
        intrinsic = np.zeros(len(ctx.x))
        linked = []
        for composite, idx in ctx.groups:
            intrinsic += composite.eval(params=P_, x=ctx.x) - sum(comps[peaks[i].uid] for i in idx)
            linked += idx
        area = sum(xp.area(ctx.x, comps[peaks[i].uid]) for i in linked)
        stats['intrinsic_ratio'] = 100 * xp.area(ctx.x, intrinsic) / area if area > 0 else None


def _write_back(ctx, P_):
    """Fitted values into ``ctx.spec``: peaks, links, background parameters, spline heights."""
    peak_params.write_back(ctx, P_)
    bg = ctx.spec.background
    names = [nm for nm in BG_PARAM_NAMES if nm in P_]
    ctx.stats['bg_params'] = names
    if not ctx.fit:
        return
    for nm in names:
        old = bg.params.get(nm)
        vary = (nm != 'kt') if old is None else old.vary        # the thermal width stays held unless released
        bg.params[nm] = P(float(P_[nm].value), vary, min=None if old is None else old.min,
                          max=None if old is None else old.max,
                          stderr=float(P_[nm].stderr) if P_[nm].stderr else None)
    for k, node in enumerate(ctx.state.get('spline_nodes', [])):
        node.h = float(P_[f'sp{k}'].value)
        node.stderr = float(P_[f'sp{k}'].stderr) if P_[f'sp{k}'].stderr else None
