"""Peak parameters and the links between peaks.

Engine parameter names: peak i (1-based) has the prefix ``p{i}_`` and the lmfit parameters
amplitude, center, sigma and, depending on the shape, fraction or gamma.  A linked peak also has
``p{i}_split``, ``p{i}_aratio`` and ``p{i}_wratio`` for the links it uses.
"""
from __future__ import annotations

import numpy as np

from . import limits
from .context import FitContext
from .shapes import EXTRA_PARAM, WIDTH_FACTOR, area_per_amplitude, peak_model

# Peak field of a link -> (rule key, engine parameter suffix, natural bounds)
LINKS = {'link_shift': ('split', 'split', (None, None)),
         'link_area': ('ratio', 'aratio', (1e-9, None)),
         'link_width': ('wratio', 'wratio', (0.02, 50.0))}


def prefix(i):
    return f'p{i + 1}_'


def _apply(ctx: FitContext, name, p, rule_key, natural, scale=1.0):
    """Give the engine parameter ``name`` the value and bounds of ``p`` (p is in user units = scale x engine units)."""
    vary, lo, hi = limits.bounds(p, ctx.spec.rule(rule_key), natural)
    vary = vary and ctx.fit
    value = limits.inside(p.value, lo, hi) if vary else p.value
    ctx.pars[name].set(value=value / scale, vary=vary, min=-np.inf if lo is None else lo / scale,
                       max=np.inf if hi is None else hi / scale)


def add_peaks(ctx: FitContext):
    """Create the lmfit model and parameters of every peak, with its limits."""
    x, spec = ctx.x, ctx.spec
    xmin, xmax = float(np.min(x)), float(np.max(x))
    for i, pk in enumerate(spec.peaks):
        pre = prefix(i)
        model = peak_model(pk.shape, pre, ctx.be_axis)
        ctx.peak_models.append(model)
        ctx.pars.update(model.make_params())
        apa = area_per_amplitude(pk, x, ctx.be_axis)
        ctx.area_per_amp.append(apa)

        _apply(ctx, pre + 'center', pk.center, 'center', (xmin, xmax))
        _apply(ctx, pre + 'sigma', pk.fwhm, 'fwhm', (max(ctx.dx, 0.02), max(ctx.span, 2 * pk.fwhm.value)),
               WIDTH_FACTOR[pk.shape])
        area = pk.area
        if area.value <= 0:                      # an area of zero cannot grow from its bound
            area = area.copy()
            area.value = 1e-3 * max(np.max(np.abs(ctx.y - ctx.y_noloss)), 1.0) * max(pk.fwhm.value, ctx.dx)
        _apply(ctx, pre + 'amplitude', area, 'area', (0.0, None), apa)
        if pk.shape == 'gl':
            _apply(ctx, pre + 'fraction', pk.mix, 'mix', (0.0, 1.0))
        elif pk.shape == 'voigt':
            ctx.pars[pre + 'gamma'].set(expr='')             # lmfit ties gamma to sigma by default
            _apply(ctx, pre + 'gamma', pk.lfwhm, 'lfwhm', (0.0, ctx.span), 2.0)
        elif pk.shape == 'doniach':
            _apply(ctx, pre + 'gamma', pk.asym, 'asym', (0.0, 0.6))
        elif pk.shape == 'emg':
            # the user's variable is the tail length tau in eV; lmfit's gamma (1/eV) follows it
            ctx.pars.add(pre + 'tau', value=pk.tail.value)
            _apply(ctx, pre + 'tau', pk.tail, 'tail', (0.02, max(ctx.span, 2 * pk.tail.value)))
            ctx.pars[pre + 'gamma'].set(expr=f'1 / {pre}tau')


def share_mix(ctx: FitContext):
    """One Gaussian-Lorentzian mix for all 'gl' peaks whose mix is fitted (option share_shape)."""
    if not ctx.spec.options.share_shape:
        return
    free = [i for i, pk in enumerate(ctx.spec.peaks) if pk.shape == 'gl' and ctx.pars[prefix(i) + 'fraction'].vary]
    for i in free[1:]:
        ctx.pars[prefix(i) + 'fraction'].set(expr=prefix(free[0]) + 'fraction')
    ctx.stats['shared_mix'] = len(free) > 1


def add_links(ctx: FitContext):
    """Tie linked peaks to their reference peak.

        centre = reference centre + split
        area   = aratio x reference area
        FWHM   = wratio x reference FWHM

    split, aratio and wratio are parameters of their own, so a link can be exact (held, the default
    rule) or vary within a range or a deviation.  Links to a missing peak, to itself or in a circle
    are dropped and listed in ``stats['links_dropped']``."""
    peaks, pars = ctx.spec.peaks, ctx.pars
    index = {pk.uid: i for i, pk in enumerate(peaks)}
    dropped = []
    for i, pk in enumerate(peaks):
        if not pk.link_to:
            continue
        j = index.get(pk.link_to)
        walk, seen = j, {i}
        while walk is not None and walk not in seen:          # follow the chain to detect circles
            seen.add(walk)
            walk = index.get(peaks[walk].link_to) if peaks[walk].link_to else None
        if j is None or j == i or walk is not None:
            dropped.append(pk.name(i))
            continue
        pre, ref = prefix(i), prefix(j)
        for fld, (rule_key, suffix, natural) in LINKS.items():
            p = getattr(pk, fld)
            if p is None:
                continue
            pars.add(pre + suffix, value=p.value)
            _apply(ctx, pre + suffix, p, rule_key, natural)
        if pk.link_shift is not None:
            pars[pre + 'center'].set(expr=f'{ref}center + {pre}split')
        if pk.link_area is not None:
            f = ctx.area_per_amp[j] / ctx.area_per_amp[i]
            pars[pre + 'amplitude'].set(expr=f'{pre}aratio * {f!r} * {ref}amplitude')
        if pk.link_width is not None:
            f = WIDTH_FACTOR[peaks[j].shape] / WIDTH_FACTOR[pk.shape]
            pars[pre + 'sigma'].set(expr=f'{pre}wratio * {f!r} * {ref}sigma')
            if pk.shape == 'voigt' and peaks[j].shape == 'voigt':
                pars[pre + 'gamma'].set(expr=f'{pre}wratio * {ref}gamma')
            if pk.shape == 'emg' and peaks[j].shape == 'emg':
                pars[pre + 'tau'].set(expr=f'{pre}wratio * {ref}tau')
    if ctx.spec.options.link_first:
        _share_partner_width_ratio(ctx, index, dropped)
    if dropped:
        ctx.stats['links_dropped'] = dropped


def _share_partner_width_ratio(ctx, index, dropped):
    """With 'new peaks follow the first peak': doublet partners whose width ratio is fitted (2p of the 3d
    metals) all use the ratio of the first such partner, so there is one 2p1/2 width per fit, tied to the first
    peak like every other width."""
    pars, first = ctx.pars, None
    for i, pk in enumerate(ctx.spec.peaks):
        if pk.link_to is None or pk.link_area is None or pk.link_width is None or pk.name(i) in dropped:
            continue
        name = prefix(i) + 'wratio'
        if name not in pars or not pars[name].vary or pars[name].expr:
            continue
        if first is None:
            first = name
        else:
            pars[name].set(expr=first)


def write_back(ctx: FitContext, params):
    """Copy fitted values (and their errors) into the peaks of ``ctx.spec``."""
    for i, pk in enumerate(ctx.spec.peaks):
        pre = prefix(i)

        def back(p, name, scale=1.0):
            par = params[pre + name]
            p.value = float(par.value * scale)
            p.stderr = float(par.stderr * scale) if (ctx.fit and par.stderr) else None
        back(pk.center, 'center')
        back(pk.fwhm, 'sigma', WIDTH_FACTOR[pk.shape])
        back(pk.area, 'amplitude', ctx.area_per_amp[i])
        if pk.shape in EXTRA_PARAM:
            name, fld, scale = EXTRA_PARAM[pk.shape]
            back(getattr(pk, fld), name, scale)
        for fld, (_, suffix, _) in LINKS.items():
            p = getattr(pk, fld)
            if p is not None and pre + suffix in params:
                back(p, suffix)
