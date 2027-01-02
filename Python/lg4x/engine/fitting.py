"""The least-squares fit and what is done when the first attempt is not trustworthy.

Steps after the first fit (each recorded in ``ctx.stats``):
  1. narrow-Shirley: restart from several (Tw, sigma_d) pairs and keep the lowest chi-square, because
     the narrow-Shirley step and the Tougaard part can stand in for each other;
  2. a value stopped on a bound: retry with least_squares, which handles bounds natively (leastsq can
     get trapped on a bound), and keep the better fit;
  3. still on a bound: fix it there and refit, so the errors of the other values are valid;
  4. no error estimate: hold values that have no influence on the fit range and refit.
"""
from __future__ import annotations

import time

import numpy as np

from .context import FitContext, FitError


class FitStopped(FitError):
    """The user stopped the fit."""


def _fit(ctx, model, y_fit, pars, kws, stage):
    """model.fit with progress reporting: ``ctx.progress(stage, evaluations, reduced chi2)`` after each
    evaluation of the model; a True answer stops the fit (``FitStopped``).  Counts evaluations and time in
    ``ctx.stats`` ('evaluations', 'fit_seconds')."""
    if ctx.progress is None or not ctx.fit:
        out = model.fit(y_fit, pars, **kws)
    else:
        nvary = max(sum(1 for p in pars.values() if p.vary and not p.expr), 1)
        base = ctx.stats.get('evaluations', 0)

        stopped = []                                  # filled only when the callback asks to stop

        def iter_cb(params, it, resid, *args, **kw):
            n = len(resid)
            redchi = float(np.sum(np.square(resid))) / max(n - nvary, 1)
            if ctx.progress(stage, base + int(it), redchi):
                stopped.append(True)
            return bool(stopped)
        out = model.fit(y_fit, pars, iter_cb=iter_cb, **kws)
        if stopped:                                   # lmfit also sets 'aborted' at its evaluation limit
            raise FitStopped('The fit was stopped. The model is as it was before pressing Fit.')
    ctx.stats['evaluations'] = ctx.stats.get('evaluations', 0) + int(getattr(out, 'nfev', 0) or 0)
    return out


def at_bound(par, start=None):
    """'min' / 'max' if a fitted parameter ended on that bound, else None.

    "On the bound" means closer to it than a small fraction of its own uncertainty or of the distance
    it started from."""
    for side in ('min', 'max'):
        b = getattr(par, side)
        if not np.isfinite(b):
            continue
        tol = 1e-6 * (abs(b) + 1.0)
        if par.stderr:
            tol = max(tol, 1e-3 * par.stderr)
        if start is not None and np.isfinite(start):
            tol = max(tol, 1e-4 * abs(start - b))
        if abs(par.value - b) <= tol:
            return side
    return None


def run_fit(ctx: FitContext, model, y_fit, weights):
    """Fit ``model`` to ``y_fit``; returns the lmfit result (a preview evaluates the start values)."""
    pars, opt = ctx.pars, ctx.spec.options
    kws = dict(x=ctx.x, weights=weights, method=opt.method if ctx.fit else 'leastsq')
    if not ctx.fit:
        for p in pars.values():
            if not p.expr:
                p.vary = False
    elif not any(p.vary and not p.expr for p in pars.values()):
        raise FitError('Every value is held. Release at least one (untick Hold, or relax its limit) before fitting.')
    t0 = time.perf_counter()
    try:
        out = _fit(ctx, model, y_fit, pars, kws, 'fitting')
    except FitError:
        raise
    except Exception as e:
        raise FitError(f'The fit could not run ({type(e).__name__}: {e}). Check the peak links and start values.')
    if not ctx.fit:
        return out
    out = _multistart(ctx, model, y_fit, kws, out)
    if opt.fix_at_bound:
        out = _leave_bounds(ctx, model, y_fit, kws, out)
    out = _drop_dead(ctx, model, y_fit, kws, out)
    ctx.stats['fit_seconds'] = time.perf_counter() - t0
    return out


def _multistart(ctx, model, y_fit, kws, out):
    pars = ctx.pars
    if not (ctx.spec.background.kind == 'narrow_shirley' and ctx.spec.options.multistart and 'Tw' in pars
            and pars['Tw'].vary and pars['sd'].vary):
        return out
    span, best, improved = ctx.span, out, False
    starts = ((span / 12, span / 12), (span / 6, span / 10), (span / 25, span / 25), (span / 3, span / 6))
    for k, (tw0, sd0) in enumerate(starts, 1):
        p = pars.copy()
        p['Tw'].value, p['sd'].value = tw0, max(sd0, p['sd'].min * 1.2)
        try:
            o = _fit(ctx, model, y_fit, p, kws, f'other start values {k}/{len(starts)}')
        except FitStopped:
            raise
        except Exception:
            continue
        if np.isfinite(o.chisqr) and o.chisqr < best.chisqr * (1 - 1e-6):
            best, improved = o, True
    if improved:
        ctx.stats['steps'].append('multistart')
    return best


def _leave_bounds(ctx, model, y_fit, kws, out):
    pars = ctx.pars
    stuck = [n for n in out.var_names if at_bound(out.params[n], pars[n].value)]
    if stuck and kws['method'] == 'leastsq':
        try:
            alt = _fit(ctx, model, y_fit, pars, dict(kws, method='least_squares'), 'value on a limit: second method')
            if np.isfinite(alt.chisqr) and alt.chisqr < out.chisqr * (1 - 1e-9):
                out = alt
                ctx.stats['steps'].append('least_squares')
        except FitStopped:
            raise
        except Exception:
            pass
    fixed = []
    for _ in range(3):
        hit = [(n, at_bound(out.params[n], pars[n].value)) for n in out.var_names]
        hit = [(n, side) for n, side in hit if side]
        if not hit or len(hit) >= len(out.var_names):
            break
        p = out.params.copy()
        for n, side in hit:
            p[n].set(value=getattr(p[n], side), vary=False)
        out = _fit(ctx, model, y_fit, p, kws, 'holding values on their limits')
        fixed += [n for n, _ in hit]
    if fixed:
        ctx.stats['fixed_at_bound'] = fixed
    return out


def _drop_dead(ctx, model, y_fit, kws, out):
    if out.covar is not None or not out.var_names:
        return out
    base, dead = out.best_fit, []
    scale = max(np.max(np.abs(base)), 1e-12)
    for n in out.var_names:
        p = out.params.copy()
        v = p[n].value
        p[n].set(value=v + 1e-3 * (abs(v) + 1e-3))
        p.update_constraints()
        if np.max(np.abs(model.eval(p, x=ctx.x) - base)) < 1e-9 * scale:
            dead.append(n)
    if dead and len(dead) < len(out.var_names):
        p = out.params.copy()
        for n in dead:
            p[n].vary = False
        out = _fit(ctx, model, y_fit, p, kws, 'holding values without influence')
        ctx.stats['no_influence'] = dead
    return out
