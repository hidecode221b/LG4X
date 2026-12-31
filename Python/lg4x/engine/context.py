"""What the steps of a fit share."""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, List, Optional

import numpy as np
from lmfit import Parameters

import xpspy as xp
from ..model import FitSpec, Spectrum
from .limits import inside


class FitError(Exception):
    """A problem the user can fix; the message says how."""


@dataclass
class FitContext:
    """The data in the fit range and the state built up while a model is assembled.

    Filled in by ``pipeline.run`` and passed to every step, so no step needs a long argument list."""
    spectrum: Spectrum
    spec: FitSpec                      # a private copy; fitted values are written back into it
    fit: bool                          # False = preview (nothing is optimised)
    x: np.ndarray = None               # displayed, corrected energies inside the fit range
    y: np.ndarray = None
    be_axis: bool = True
    loss_first: bool = True            # is index 0 the inelastic-loss (high binding energy) side?
    span: float = 0.0                  # width of the range, eV
    dx: float = 0.0                    # mean step, eV
    y_loss: float = 0.0                # mean intensity at the loss-side end of the range
    y_noloss: float = 0.0
    shirley: np.ndarray = None         # static Shirley background of the range (also used for start values)
    shirley_k: float = 0.0
    pars: Parameters = field(default_factory=Parameters)
    peak_models: List = field(default_factory=list)       # lmfit model of each peak, in spec.peaks order
    area_per_amp: List[float] = field(default_factory=list)
    stats: dict = field(default_factory=lambda: {'steps': []})
    state: dict = field(default_factory=dict)             # arrays that model closures read (e.g. Tougaard basis)
    groups: list = field(default_factory=list)            # (composite model, peak indices) of peak-generated backgrounds
    baseline_names: List[str] = field(default_factory=list)   # parameters a fitted spline makes redundant
    progress: Optional[Callable] = None   # progress(stage, evaluations, reduced chi2) -> True to stop the fit

    # ------------------------------------------------------------------ construction
    @staticmethod
    def create(spectrum: Spectrum, spec: FitSpec, fit: bool) -> 'FitContext':
        spec = spec.copy()
        xall, yall = spectrum.xc(), np.asarray(spectrum.y, float)
        lo = min(xall[0], xall[-1]) if spec.x0 is None else spec.x0
        hi = max(xall[0], xall[-1]) if spec.x1 is None else spec.x1
        x, y = xp.fit_range(xall, yall, lo, hi)
        if len(x) < 8:
            raise FitError('The fit range contains fewer than 8 data points. Widen the range.')
        be = spectrum.is_be()
        ctx = FitContext(spectrum, spec, fit, x=x, y=y, be_axis=be)
        # on a kinetic- or photon-energy axis the "loss side" is the low-energy end
        ctx.loss_first = xp.loss_side_first(x, 'be' if be else 'ke')
        ctx.span = float(abs(x[-1] - x[0]))
        ctx.dx = ctx.span / (len(x) - 1)
        avg = spec.background.avg
        ctx.y_loss, ctx.y_noloss = xp.endpoint_means(y, avg, ctx.loss_first)
        ctx.shirley, info = xp.shirley_calculate(x, y, 1e-6, 50, avg, ctx.loss_first, return_info=True)
        ctx.shirley_k = info.get('k', 0.0)
        return ctx

    # ------------------------------------------------------------------ helpers for background classes
    def bg_param(self, name, default, lo: Optional[float] = None, hi: Optional[float] = None, baseline=False,
                 default_vary=True):
        """Add a background parameter.

        A value or hold stored by the user (``spec.background.params[name]``) takes precedence over the
        automatic start value.  ``baseline=True`` marks a parameter that only sets the level or slope of
        the baseline; such parameters are held when a fitted spline baseline is present, because the
        spline already has that freedom."""
        user = self.spec.background.params.get(name)
        given = user is not None and user.value is not None and np.isfinite(user.value)
        value = user.value if given else default
        vary = (default_vary if user is None else user.vary) and self.fit
        if user is not None:                                   # the user's own limits, inside the physical ones
            if user.min is not None:
                lo = user.min if lo is None else max(lo, user.min)
            if user.max is not None:
                hi = user.max if hi is None else min(hi, user.max)
            if lo is not None and hi is not None and lo >= hi:
                lo, hi = min(lo, hi), max(lo, hi) + 1e-12
        if vary:
            value = inside(value, lo, hi)
        self.pars.add(name, value=value, vary=vary, min=-np.inf if lo is None else lo, max=np.inf if hi is None else hi)
        if baseline:
            self.baseline_names.append(name)
        return self.pars[name]

    def alias(self, model_param, name):
        """Make a prefixed lmfit model parameter follow the plain background parameter ``name``."""
        self.pars.add(model_param, expr=name)
