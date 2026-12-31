"""GUI-free fitting engine of LG4X.

    from lg4x import engine
    result = engine.run(spectrum)                 # fit with spectrum.spec
    result = engine.run(spectrum, fit=False)      # preview: the model at its start values

Modules, in the order a fit passes through them
    context      FitContext: the data in the fit range and everything the steps share
    shapes       peak shapes and conversions between height, area and amplitude
    limits       general rules + local settings -> bounds for the fit
    peaks        peak parameters and the links between peaks
    backgrounds  one class per background, in ``backgrounds.REGISTRY``; the spline baseline
    fitting      the least-squares fit and its recovery steps
    results      curves, peak values with errors, statistics, values written back
    onset        valence-band maximum / cutoff by two-line crossing (no peak fit)
    pipeline     ``run``: calls the steps above

To add a background, write a class in ``backgrounds`` (see its docstring) and add its name and
description to ``lg4x.model.BACKGROUNDS``.  ARCHITECTURE.md has the full guide.
"""
from .context import FitError
from .fitting import FitStopped
from .pipeline import run
from .shapes import (KB, S2F, WIDTH_FACTOR, area_for_height, area_per_amplitude, looks_like_counts, peak_model,
                     unit_curve)

_area_per_amplitude = area_per_amplitude          # name used by older code

__all__ = ['run', 'FitError', 'FitStopped', 'KB', 'S2F', 'WIDTH_FACTOR', 'area_for_height', 'area_per_amplitude',
           'looks_like_counts', 'peak_model', 'unit_curve']
