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

import numpy as np

from .context import FitContext, FitError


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
    try:
        out = model.fit(y_fit, pars, **kws)
    except Exception as e:
        raise FitError(f'The fit could not run ({type(e).__name__}: {e}). Check the peak links and start values.')
    if not ctx.fit:
        return out
    out = _multistart(ctx, model, y_fit, kws, out)
    if opt.fix_at_bound:
        out = _leave_bounds(ctx, model, y_fit, kws, out)
    return _drop_dead(ctx, model, y_fit, kws, out)


def _multistart(ctx, model, y_fit, kws, out):
    pars = ctx.pars
    if not (ctx.spec.background.kind == 'narrow_shirley' and ctx.spec.options.multistart and 'Tw' in pars
            and pars['Tw'].vary and pars['sd'].vary):
        return out
    span, best, improved = ctx.span, out, False
    for tw0, sd0 in ((span / 12, span / 12), (span / 6, span / 10), (span / 25, span / 25), (span / 3, span / 6)):
        p = pars.copy()
        p['Tw'].value, p['sd'].value = tw0, max(sd0, p['sd'].min * 1.2)
        try:
            o = model.fit(y_fit, p, **kws)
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
            alt = model.fit(y_fit, pars, **dict(kws, method='least_squares'))
            if np.isfinite(alt.chisqr) and alt.chisqr < out.chisqr * (1 - 1e-9):
                out = alt
                ctx.stats['steps'].append('least_squares')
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
        out = model.fit(y_fit, p, **kws)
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
        out = model.fit(y_fit, p, **kws)
        ctx.stats['no_influence'] = dead
    return out
