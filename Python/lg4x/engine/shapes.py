"""Peak shapes.

Every shape is an lmfit model with the parameters amplitude, center and sigma (plus one
shape-specific parameter).  The interface works in FWHM and area, so this module also converts:

    FWHM      = WIDTH_FACTOR[shape] * sigma
    area      = area_per_amplitude(...) * amplitude      (1 for the normalised lmfit shapes)

Where each shape comes from (checked against lmfit itself by ``test_shapes.py``):

    gl        lmfit PseudoVoigtModel      sum (1 - fraction) G + fraction L, both with FWHM = 2 sigma
    gauss     lmfit GaussianModel
    lorentz   lmfit LorentzianModel
    voigt     lmfit VoigtModel            gamma untied from sigma (lmfit ties gamma = sigma by default)
    doniach   lmfit.lineshapes.doniach    mirrored on a binding-energy axis, so the tail points to
                                          high binding energy (lmfit's own tail points to lower x)
    emg       lmfit.lineshapes.expgaussian  (ExponentialGaussianModel), evaluated in an overflow-free
                                          form; mirrored on a kinetic-energy axis, so the tail always
                                          points to the loss side (lmfit's own tail points to higher x)
"""
from __future__ import annotations

import numpy as np
from lmfit import Model
from scipy.special import erfc, erfcx
from lmfit.models import GaussianModel, LorentzianModel, PseudoVoigtModel, VoigtModel

import xpspy as xp

S2F = 2.3548200450309493          # Gaussian FWHM / sigma
KB = 8.617333e-5                  # Boltzmann constant, eV / K

# FWHM = WIDTH_FACTOR * sigma for the width parameter the engine fits.  For 'voigt' this is the
# Gaussian part; its Lorentzian width is the separate variable lfwhm (= 2 * gamma).
# For 'emg' it is the FWHM of the Gaussian before the exponential tail is added; the tail length is
# the separate variable tail (= 1 / gamma, in eV).
WIDTH_FACTOR = {'gl': 2.0, 'gauss': S2F, 'lorentz': 2.0, 'voigt': S2F, 'doniach': 2.0, 'emg': S2F}

# shape -> (engine parameter of the shape-specific variable, Peak field, scale: field = scale * parameter)
# For 'emg' the engine fits tau (= 1 / gamma, the tail length in eV) and ties lmfit's gamma to it.
EXTRA_PARAM = {'gl': ('fraction', 'mix', 1.0), 'voigt': ('gamma', 'lfwhm', 2.0), 'doniach': ('gamma', 'asym', 1.0),
               'emg': ('tau', 'tail', 1.0)}


def _doniach_factory(q):
    def doniach(x, amplitude=1.0, center=0.0, sigma=1.0, gamma=0.0):
        """Doniach-Sunjic line; the tail points to the loss side (q = -1 on a binding-energy axis)."""
        sigma = max(abs(sigma), 1e-9)
        arg = q * (np.asarray(x, float) - center) / sigma
        gm1 = 1.0 - gamma
        return amplitude / sigma ** gm1 * np.cos(np.pi * gamma / 2 + gm1 * np.arctan(arg)) / (1 + arg ** 2) ** (gm1 / 2)
    return doniach


def _emg_factory(q):
    def expgaussian(x, amplitude=1.0, center=0.0, sigma=1.0, gamma=1.0):
        """Exponentially modified Gaussian, the function of lmfit's ExponentialGaussianModel:

            f(x) = A γ/2 · exp(γ (μ − x + γ σ²/2)) · erfc((μ + γ σ² − x) / (√2 σ))

        with the tail on the side q·(x − μ) > 0.  Written as A γ/2 · exp(−(x − μ)²/(2σ²)) · erfcx(z) where
        z > 0, which is the same number but cannot overflow (lmfit's form gives inf · 0 = nan far from the
        peak when γ is large)."""
        sigma = max(abs(sigma), 1e-9)
        d = -q * (np.asarray(x, float) - center)                # = μ − x on lmfit's own axis
        z = (d + gamma * sigma ** 2) / (np.sqrt(2.0) * sigma)
        pos = z > 0
        out = np.empty_like(d)
        out[pos] = np.exp(-d[pos] ** 2 / (2 * sigma ** 2)) * erfcx(z[pos])
        dn, zn = d[~pos], z[~pos]
        out[~pos] = np.exp(gamma * (dn + gamma * sigma ** 2 / 2)) * erfc(zn)
        return amplitude * gamma / 2 * out
    return expgaussian


def peak_model(shape, prefix, be_axis=True):
    """The lmfit model of one peak."""
    if shape == 'gl':
        return PseudoVoigtModel(prefix=prefix)
    if shape == 'gauss':
        return GaussianModel(prefix=prefix)
    if shape == 'lorentz':
        return LorentzianModel(prefix=prefix)
    if shape == 'voigt':
        return VoigtModel(prefix=prefix)
    if shape == 'doniach':
        return Model(_doniach_factory(-1.0 if be_axis else 1.0), prefix=prefix)
    if shape == 'emg':
        return Model(_emg_factory(1.0 if be_axis else -1.0), prefix=prefix)
    raise ValueError(f'Unknown peak shape "{shape}".')


def unit_curve(peak, x, be_axis=True):
    """The peak's curve for amplitude 1 (used to convert between height, area and amplitude)."""
    m = peak_model(peak.shape, 'u_', be_axis)
    p = m.make_params()
    p['u_amplitude'].set(value=1.0)
    p['u_center'].set(value=peak.center.value)
    p['u_sigma'].set(value=max(peak.fwhm.value, 1e-6) / WIDTH_FACTOR[peak.shape])
    if peak.shape == 'gl':
        p['u_fraction'].set(value=min(max(peak.mix.value, 0.0), 1.0))
    elif peak.shape == 'voigt':
        p['u_gamma'].set(expr='')
        p['u_gamma'].set(value=max(peak.lfwhm.value, 0.0) / 2.0)
    elif peak.shape == 'doniach':
        p['u_gamma'].set(value=peak.asym.value)
    elif peak.shape == 'emg':
        p['u_gamma'].set(value=1.0 / max(peak.tail.value, 1e-3))
    return m.eval(p, x=np.asarray(x, float))


def area_per_amplitude(peak, x, be_axis=True):
    """Area of the peak for amplitude 1.  The symmetric lmfit shapes are normalised (1); Doniach is not."""
    if peak.shape != 'doniach':
        return 1.0
    a = xp.area(x, unit_curve(peak, x, be_axis))
    return a if a > 0 else 1.0


def area_for_height(peak, height, x, be_axis=True):
    """Area that gives the peak this height (used when a peak is placed or dragged in the plot)."""
    u = unit_curve(peak, x, be_axis)
    hmax = float(np.max(u)) if len(u) else 0.0
    amp = height / hmax if hmax > 0 else 0.0
    return amp * area_per_amplitude(peak, x, be_axis)


def looks_like_counts(y):
    """Raw counts: non-negative, (almost) all integers, and large enough for Gaussian statistics."""
    y = np.asarray(y, float)
    if len(y) == 0 or np.min(y) < 0 or np.max(y) < 20:
        return False
    return np.mean(np.abs(y - np.round(y)) < 1e-6) > 0.95
