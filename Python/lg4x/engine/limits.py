"""From limits to bounds.

A variable's limit comes from its own setting when it has one (``P.local``), otherwise from the
general rule of its kind (``FitSpec.rules``).  ``bounds`` combines that with what is physically
possible for the variable (its natural bounds) and returns what the fit needs.
"""
from __future__ import annotations

from typing import Optional, Tuple

from ..model import P, Rule


def effective(p: P, rule: Rule):
    """(mode, lo, hi, delta, relative) that applies to p: its local setting, or the general rule."""
    if p.local:
        return p.mode, p.min, p.max, p.delta, p.relative
    return rule.mode, rule.lo, rule.hi, rule.delta, rule.relative


def bounds(p: P, rule: Rule, natural: Tuple[Optional[float], Optional[float]] = (None, None)):
    """(vary, lo, hi) for the fit, in the units of ``p.value``.

    'range' and 'delta' limits are intersected with the natural bounds; an empty intersection falls
    back to the natural bounds.  lo / hi are None where there is no limit."""
    mode, lo, hi, delta, relative = effective(p, rule)
    nlo, nhi = natural
    if mode == 'hold':
        return False, nlo, nhi
    if mode == 'delta' and delta is not None:
        d = abs(delta) * (abs(p.value) if relative else 1.0)
        lo, hi = p.value - d, p.value + d
    elif mode != 'range':
        lo = hi = None
    if lo is not None and hi is not None and lo > hi:
        lo, hi = hi, lo
    lo = nlo if lo is None else (lo if nlo is None else max(lo, nlo))
    hi = nhi if hi is None else (hi if nhi is None else min(hi, nhi))
    if lo is not None and hi is not None and lo >= hi:
        lo, hi = nlo, nhi
    return True, lo, hi


def inside(value, lo, hi):
    """Move a start value off its bounds: least squares cannot leave a bound it starts on."""
    if lo is not None and hi is not None:
        eps = 1e-3 * (hi - lo)
    else:
        eps = 1e-3 * (abs(value) + 1e-3)
    if lo is not None and value <= lo:
        value = lo + eps
    if hi is not None and value >= hi:
        value = hi - eps
    return value


def describe(p: P, rule: Rule, unit=''):
    """Words for the limit that applies to p, e.g. '±0.30 eV' or '0.8–1.6 eV'; '' when free."""
    mode, lo, hi, delta, relative = effective(p, rule)
    u = f' {unit}' if unit else ''
    if mode == 'hold':
        return 'held'
    if mode == 'delta' and delta is not None:
        return f'±{100 * delta:g} %' if relative else f'±{delta:g}{u}'
    if mode == 'range' and (lo is not None or hi is not None):
        if lo is not None and hi is not None:
            return f'{lo:g}–{hi:g}{u}'
        return f'≥ {lo:g}{u}' if lo is not None else f'≤ {hi:g}{u}'
    return ''
