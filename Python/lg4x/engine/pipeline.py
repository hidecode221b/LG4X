"""``run``: one fit (or preview) from start to finish."""
from __future__ import annotations

import numpy as np

from ..model import ONSET_KINDS, FitResult, FitSpec, Spectrum
from . import backgrounds, fitting, onset, peaks, results
from .context import FitContext, FitError
from .shapes import looks_like_counts


def run(spectrum: Spectrum, spec: FitSpec = None, fit: bool = True, progress=None) -> FitResult:
    """Fit ``spec`` (default: ``spectrum.spec``) to the spectrum.

    ``fit=False`` returns a preview: the model at its start values, without errors.
    ``progress(stage, evaluations, reduced_chi2)`` is called during the fit (every model evaluation); if it
    returns True the fit stops and ``FitStopped`` is raised.
    Raises ``FitError`` with a message for the user when the model cannot be fitted as it stands."""
    ctx = FitContext.create(spectrum, spec or spectrum.spec, fit)
    ctx.progress = progress
    kind = ctx.spec.background.kind
    if kind in ONSET_KINDS:
        return onset.run(ctx)                       # two-line crossing: no peaks, no least-squares model
    if kind not in backgrounds.REGISTRY:
        raise FitError(f'Unknown background "{kind}".')
    background = backgrounds.REGISTRY[kind]

    bg_static = background.static(ctx)              # 1. what is subtracted before the fit
    peaks.add_peaks(ctx)                            # 2. peaks with their limits
    peaks.share_mix(ctx)
    peaks.add_links(ctx)
    model = background.compose(ctx)                 # 3. peaks + fitted background terms
    model = backgrounds.add_spline(ctx, model)      # 4. optional spline baseline
    if model is None:
        raise FitError('Nothing to fit: add a peak, or choose a background that is fitted (e.g. a straight line).')

    ctx.stats['start_values'] = {n: float(p.value) for n, p in ctx.pars.items() if np.isfinite(p.value)}
    weights = _weights(ctx)                         # 5. fit
    out = fitting.run_fit(ctx, model, ctx.y - bg_static, weights)
    return results.collect(ctx, out, bg_static, weights)      # 6. curves, values, errors


def _weights(ctx: FitContext):
    """1 / (standard deviation) of each point from counting statistics, or None (no weighting).

    Raw counts: sigma = sqrt(y).  Count rates (e.g. Avantage 'Counts / s') with a known counting time per point
    t = dwell x scans (``spectrum.meta['count_time']``): counts = y t, so sigma = sqrt(y t) / t.
    Option 'auto' weights when the data are raw counts or the counting time is known."""
    choice = ctx.spec.options.weighting
    t = _count_time(ctx.spectrum)
    if choice == 'auto':
        choice = 'poisson' if (t or looks_like_counts(ctx.y)) else 'none'
    ctx.stats['weighting'] = choice
    if choice != 'poisson':
        return None
    if t:
        ctx.stats['count_time'] = t
        return t / np.sqrt(np.clip(ctx.y * t, 1.0, None))
    return 1.0 / np.sqrt(np.clip(ctx.y, 1.0, None))


def _count_time(spectrum):
    """Counting time per point in seconds (dwell x scans) when the intensities are count rates, else None."""
    try:
        t = float(spectrum.meta.get('count_time') or 0)
    except (TypeError, ValueError):
        return None
    return t if t > 0 else None
