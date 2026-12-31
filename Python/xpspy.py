"""
xpspy.py -- background algorithms and analysis helpers for LG4X.

Energy-axis convention
----------------------
All background routines take a ``loss_first`` flag telling them on which side
of the array the *inelastic-loss* side (high binding energy = low kinetic
energy) lies:

    loss_first=True   -> index 0 is the high-BE / low-KE side
                         (BE stored descending, or KE stored ascending;
                         this is LG4X's long-standing convention)
    loss_first=False  -> index -1 is the high-BE / low-KE side
                         (e.g. BE stored ascending)

Background steps always rise towards the loss side.  ``loss_side_first()``
derives the flag from the axis-type setting chosen in the GUI.

Background types implemented
----------------------------
Static (computed from the data, then subtracted before the peak fit):
    shirley_calculate         iterative Shirley (Proctor-Sherwood)
    tougaard_calculate        Tougaard, universal / 3-parameter kernel

Active (optimised together with the peaks; see main.py):
    shirley_peak_basis        k * integral of the fitted peak sum
    tougaard_peak_basis       B * K (x) fitted peak sum
    ns_peak_basis             narrow-Shirley: s_NS * S_NS(T) (x) linked peaks
                              (flat like Shirley up to Tw, Gaussian decay sigma_d)
    data_integral_basis       k * integral of (data - background)
                              (peak-independent Shirley, and the single
                              and double integrals used by slope Shirley)

References
----------
D. A. Shirley, Phys. Rev. B 5 (1972) 4709.
A. Proctor, P. M. A. Sherwood, Anal. Chem. 54 (1982) 13.
S. Tougaard, Surf. Interface Anal. 25 (1997) 137; Solid State Commun. 61 (1987) 547.
A. Herrera-Gomez et al., Surf. Interface Anal. 46 (2014) 897 (active approach,
slope background, SVSC).
A. Herrera-Gomez et al., J. Phys. Chem. C 129 (2025) 22624 (narrow-Shirley).
"""

import numpy as np

try:
    from scipy.signal import fftconvolve
except ImportError:  # scipy ships with lmfit, but stay safe
    fftconvolve = None


# --------------------------------------------------------------------------
# range selection
# --------------------------------------------------------------------------
def fit_range(x, y, xmin, xmax):
    """Return the part of (x, y) with min(xmin,xmax) <= x <= max(xmin,xmax).

    Keeps the original point order.  Works for ascending and descending axes.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    lo, hi = min(xmin, xmax), max(xmin, xmax)
    mask = (x >= lo) & (x <= hi)
    if mask.sum() < 3:          # nothing sensible selected -> full range
        return [x.copy(), y.copy()]
    return [x[mask].copy(), y[mask].copy()]


def loss_side_first(x, axis_mode='auto'):
    """Decide whether index 0 is the inelastic-loss (high-BE / low-KE) side.

    axis_mode: 'auto' -> descending = BE, ascending = KE (LG4X convention)
               'be'   -> x is binding energy (any order)
               'ke'   -> x is kinetic / photon energy (any order)
    """
    x = np.asarray(x, dtype=float)
    descending = x[0] > x[-1]
    if axis_mode == 'be':
        return descending          # high BE at index 0 if descending
    if axis_mode == 'ke':
        return not descending      # low KE at index 0 if ascending
    return True                    # auto: both stored orders put loss at 0


# --------------------------------------------------------------------------
# small numerical helpers
# --------------------------------------------------------------------------
def _orient(x, y, loss_first):
    """Return copies ordered so that index 0 is the loss side."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if loss_first:
        return x.copy(), y.copy()
    return x[::-1].copy(), y[::-1].copy()


def _unorient(a, loss_first):
    return a if loss_first else a[::-1].copy()


def cumint_from_noloss(x, f, loss_first=True):
    """Cumulative trapezoid integral of f, starting at the no-loss end.

    Returns A with A = 0 at the low-BE / high-KE end, growing towards the
    loss side:  A(E) = integral_{E_noloss}^{E} f dE'  (|dE| used, so the
    result does not depend on whether the axis is BE or KE).
    """
    xo, fo = _orient(x, f, loss_first)
    seg = 0.5 * (fo[1:] + fo[:-1]) * np.abs(np.diff(xo))
    A = np.zeros_like(fo)
    A[:-1] = np.cumsum(seg[::-1])[::-1]
    return _unorient(A, loss_first)


def endpoint_means(y, n_avg=1, loss_first=True):
    """Mean intensity of n_avg points at the loss end and at the no-loss end."""
    y = np.asarray(y, dtype=float)
    n = int(max(1, min(int(n_avg), len(y) // 4 if len(y) >= 8 else 1)))
    a, b = y[:n].mean(), y[-n:].mean()
    return (a, b) if loss_first else (b, a)   # (y_loss, y_noloss)


# --------------------------------------------------------------------------
# Shirley
# --------------------------------------------------------------------------
def shirley_calculate(x, y, tol=1e-5, maxit=10, n_avg=1, loss_first=True,
                      return_info=False):
    """Iterative Shirley background (Proctor-Sherwood algorithm).

        B(E) = y_r + (y_l - y_r) * A(E) / A_total
        A(E) = integral from the no-loss end to E of (y - B)

    The end-point intensities y_l (loss side) and y_r are averages over
    ``n_avg`` points at the ends of the *selected range* (the original code
    used the single lowest point on either side of the maximum, which is
    biased by noise and can move the end points inside the range).

    tol is relative to the step height |y_l - y_r|.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    info = {'iterations': 0, 'converged': True, 'k': 0.0}
    if len(x) < 3 or not np.any(y):
        bg = np.zeros_like(y)
        return (bg, info) if return_info else bg

    y_l, y_r = endpoint_means(y, n_avg, loss_first)
    step = y_l - y_r
    B = np.full_like(y, y_r)
    if step == 0:
        return (B, info) if return_info else B

    maxit = int(max(1, maxit))
    scale = max(abs(step), 1e-12)
    for it in range(1, maxit + 1):
        A = cumint_from_noloss(x, y - B, loss_first)
        A_tot = A[0] if loss_first else A[-1]
        if A_tot == 0:
            break
        B_new = y_r + step * A / A_tot
        delta = np.max(np.abs(B_new - B)) / scale
        B = B_new
        info['iterations'] = it
        if delta < tol:
            break
    else:
        info['converged'] = False

    A = cumint_from_noloss(x, y - B, loss_first)
    A_tot = A[0] if loss_first else A[-1]
    info['k'] = step / A_tot if A_tot != 0 else 0.0
    info['y_loss'], info['y_noloss'] = y_l, y_r
    return (B, info) if return_info else B


# --------------------------------------------------------------------------
# Tougaard
# --------------------------------------------------------------------------
def tougaard_kernel(T, C=1643.0, Cp=1.0, D=0.0):
    """Tougaard inelastic cross-section shape (without B).

        K(T) = T / ((C + C' T^2)^2 + D T^2)        for T > 0

    Universal (two-parameter) cross-section : C=1643 eV^2, C'=1, D=0
    Three-parameter (e.g. polymers)        : C'=-1 gives T/((C - T^2)^2 + D T^2)
                                             (C=551 eV^2, D=436 eV^2 for polymers)
    """
    T = np.asarray(T, dtype=float)
    den = (C + Cp * T ** 2) ** 2 + D * T ** 2
    with np.errstate(divide='ignore', invalid='ignore'):
        K = np.where(T > 0, T / den, 0.0)
    return np.nan_to_num(K)


def loss_convolve(x, f, kernel, loss_first=True):
    """S(E) = integral_0^inf f(E + T) K(T) dT  (energy-loss convolution).

    f(E+T) is the intensity T eV towards the no-loss side (lower BE / higher
    KE) of E, so the result accumulates towards the loss side.  ``kernel`` is
    a callable K(T) for T >= 0.  The T = 0 point gets half weight, so a step
    kernel K = 1 reproduces the trapezoid Shirley integral exactly.
    Uses FFT convolution on uniform grids and a chunked sum otherwise.
    """
    xo, fo = _orient(x, f, loss_first)
    n = len(xo)
    if n < 2:
        return np.zeros_like(fo)
    dxs = np.abs(np.diff(xo))
    uniform = np.allclose(dxs, dxs.mean(), rtol=1e-4, atol=0)
    if uniform:
        dx = dxs.mean()
        kern = np.asarray(kernel(np.arange(n) * dx), dtype=float).copy()
        kern[0] *= 0.5
        g = fo[::-1]
        if fftconvolve is not None and n > 64:
            conv = fftconvolve(g, kern)[:n]
        else:
            conv = np.convolve(g, kern)[:n]
        S = conv[::-1] * dx
    else:
        e = np.concatenate([[0.0], np.cumsum(dxs)])      # distance from loss end
        w = np.zeros(n)                                  # trapezoid weights
        w[:-1] += 0.5 * dxs
        w[1:] += 0.5 * dxs
        S = np.zeros(n)
        chunk = 512
        for s0 in range(0, n, chunk):
            rows = np.arange(s0, min(n, s0 + chunk))
            T = e[None, :] - e[rows, None]               # > 0 towards the no-loss side
            K = np.where(T > 0, kernel(np.clip(T, 0, None)), 0.0)
            S[rows] = (K * (fo * w)[None, :]).sum(1)
        # T = 0 term: half of the interval on the no-loss side
        k0 = float(np.asarray(kernel(np.zeros(1)))[0])
        S[:-1] += k0 * fo[:-1] * 0.5 * dxs
    return _unorient(S, loss_first)


def tougaard_convolve(x, f, C=1643.0, Cp=1.0, D=0.0, loss_first=True):
    """Tougaard convolution  integral K(T) f(E+T) dT  without the B factor."""
    return loss_convolve(x, f, lambda T: tougaard_kernel(T, C, Cp, D), loss_first)


# --------------------------------------------------------------------------
# narrow-Shirley (Herrera-Gomez et al., J. Phys. Chem. C 129 (2025) 22624)
# --------------------------------------------------------------------------
def ns_kernel(T, Tw, sigma_d):
    """Narrow-Shirley response S_NS(T)/s_NS  (eq 5 of the paper):

        0                               T < 0
        1                               0 <= T <= Tw
        exp(-((T - Tw)/sigma_d)^2)      T > Tw

    Tw -> infinity gives the ordinary Shirley (SVSC) step.
    """
    T = np.asarray(T, dtype=float)
    sd = max(abs(float(sigma_d)), 1e-12)
    out = np.where(T > Tw, np.exp(-((T - Tw) / sd) ** 2), 1.0)
    return np.where(T < 0, 0.0, out)


def ns_peak_basis(x, peaks, Tw, sigma_d, loss_first=True):
    """B_NS(E)/s_NS = integral_0^inf P(E + T) S_NS(T) dT   (eq 4).

    ``peaks`` is the (fitted) intensity of the peak(s) the NS background is
    associated with, without their background."""
    if not np.isfinite(Tw):
        return cumint_from_noloss(x, peaks, loss_first)
    return loss_convolve(x, peaks, lambda T: ns_kernel(T, Tw, sigma_d), loss_first)


def tougaard_calculate(x, y, tb=2866.0, tc=1643.0, tcd=1.0, td=0.0, maxit=None,
                       n_avg=1, loss_first=True, fix_b=False):
    """Static Tougaard background.

        BG(E) = y_r + B * integral K(E - E') (y(E') - y_r) dE'

    Because BG is linear in B, B is solved in closed form so that the
    background meets the averaged loss-side end point (the original code
    found the same B with a damped iteration, O(n^2) per step).  With
    fix_b=True the supplied B is used as is.

    Returns [background, B]  (same signature as before; ``maxit`` is kept
    only for backward compatibility and ignored).
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if len(x) < 3 or not np.any(y):
        return [np.zeros_like(y), tb]
    y_l, y_r = endpoint_means(y, n_avg, loss_first)
    S = tougaard_convolve(x, y - y_r, tc, tcd, td, loss_first)
    S_loss = S[0] if loss_first else S[-1]
    if not fix_b and S_loss != 0:
        tb = (y_l - y_r) / S_loss
    return [y_r + tb * S, tb]


# --------------------------------------------------------------------------
# bases for active backgrounds
# --------------------------------------------------------------------------
def shirley_peak_basis(x, peaks, loss_first=True):
    """Integral of the (fitted) peak sum from the no-loss end: k * this = BG."""
    return cumint_from_noloss(x, peaks, loss_first)


def tougaard_peak_basis(x, peaks, C=1643.0, Cp=1.0, D=0.0, loss_first=True):
    """Tougaard convolution of the (fitted) peak sum: B * this = BG.

    Note: in the active approach the kernel is applied to the peak model
    (primary spectrum estimate), so B is not the same number as the B
    of the static method, which convolves the measured spectrum.
    """
    return tougaard_convolve(x, peaks, C, Cp, D, loss_first)


def data_integral_basis(x, y, bg, loss_first=True, order=1):
    """Single (order=1) or double (order=2) integral of (y - bg).

    order=1: peak-independent Shirley basis.
    order=2: 'slope' basis (Herrera-Gomez), describing the linear-like rise
             of the background on the loss side of strong peaks.
    """
    A = cumint_from_noloss(x, np.asarray(y, float) - np.asarray(bg, float), loss_first)
    if order >= 2:
        A = cumint_from_noloss(x, A, loss_first)
    return A


# --------------------------------------------------------------------------
# peak descriptors used for error propagation
# --------------------------------------------------------------------------
def numeric_fwhm(x, f):
    """FWHM of a single-peaked curve by linear interpolation of the half-maximum
    crossings.  Returns nan when a crossing lies outside the range."""
    x = np.asarray(x, dtype=float)
    f = np.asarray(f, dtype=float)
    if x[0] > x[-1]:
        x, f = x[::-1], f[::-1]
    i = int(np.argmax(f))
    h = f[i] / 2.0
    if not np.isfinite(h) or h <= 0:
        return np.nan
    left = np.where(f[:i] < h)[0]
    right = np.where(f[i:] < h)[0]
    if len(left) == 0 or len(right) == 0:
        return np.nan
    a = left[-1]
    xl = x[a] + (h - f[a]) * (x[a + 1] - x[a]) / (f[a + 1] - f[a])
    b = i + right[0]
    xr = x[b - 1] + (h - f[b - 1]) * (x[b] - x[b - 1]) / (f[b] - f[b - 1])
    return xr - xl


def area(x, f):
    """Absolute trapezoid area (independent of axis direction)."""
    x = np.asarray(x, dtype=float)
    f = np.asarray(f, dtype=float)
    return float(np.sum(0.5 * (f[1:] + f[:-1]) * np.abs(np.diff(x))))


def r_factor(y, fit):
    """Normalised residual sum of squares, sum((y-fit)^2)/sum(y^2)."""
    y = np.asarray(y, float)
    den = np.sum(y ** 2)
    return float(np.sum((y - fit) ** 2) / den) if den > 0 else np.nan


def abbe_criterion(residual):
    """Abbe criterion of the residual (~1 for uncorrelated noise, -> 0 for
    systematic misfit)."""
    r = np.asarray(residual, float)
    den = 2.0 * np.sum((r - r.mean()) ** 2)
    return float(np.sum(np.diff(r) ** 2) / den) if den > 0 else np.nan


# --------------------------------------------------------------------------
# Fermi-Dirac edge
# --------------------------------------------------------------------------
def fermi_dirac(x, amplitude, center, kt, q=1.0, dos=()):
    """amplitude * D(s) / (exp(q (x - center) / kt) + 1), written with tanh (no overflow).

    q = +1: the plateau (occupied states) is on the low-x side (kinetic energy);
    q = -1: the plateau is on the high-x side (binding energy: occupied states
            at positive BE, below the Fermi level).

    D(s) = 1 + dos[0] s + dos[1] s^2 + dos[2] s^3 is the density of occupied states near the edge, with
    s = -q (x - center) the depth below the Fermi level in eV (positive on the occupied side, on either
    axis).  dos = () gives a flat density (the plain Fermi-Dirac step).
    """
    kt = max(abs(kt), 1e-9)
    x = np.asarray(x, float)
    f = amplitude * 0.5 * (1.0 - np.tanh(q * (x - center) / (2.0 * kt)))
    if len(dos) and any(dos):
        s = -q * (x - center)
        f = f * (1.0 + sum(c * s ** (k + 1) for k, c in enumerate(dos)))
    return f


def fermi_q(be_axis, side=1.0):
    """q for fermi_dirac.  side = +1: occupied states on the positive-BE (low-KE)
    side of E_F, the physical density of occupied states; side = -1: mirrored."""
    occupied_high_x = (be_axis and side > 0) or (not be_axis and side < 0)
    return -1.0 if occupied_high_x else 1.0


def fermi_guess(x, y, q):
    """Start values (amplitude, center, kt) for a Fermi edge."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    order = np.argsort(x)
    xs, ys = x[order], y[order]
    lo, hi = np.percentile(ys, 5), np.percentile(ys, 95)
    half = 0.5 * (lo + hi)
    # occupied side is low x for q = +1, high x for q = -1: look for the first crossing from there
    seq = range(len(xs)) if q > 0 else range(len(xs) - 1, -1, -1)
    center = xs[len(xs) // 2]
    for i in seq:
        if ys[i] < half:
            center = xs[i]
            break
    dx = np.median(np.abs(np.diff(xs))) if len(xs) > 1 else 0.01
    return hi - lo, center, max(0.03, 2 * dx)


_GH_U = np.linspace(-6.0, 6.0, 1201)                  # Gaussian nodes in units of sigma
_GH_W = np.exp(-0.5 * _GH_U ** 2)
_GH_W /= _GH_W.sum()


def fermi_dirac_conv(x, amplitude, center, kt, q=1.0, gw=0.0, dos=()):
    """Fermi-Dirac edge (times the density polynomial ``dos``, see fermi_dirac) convolved with a Gaussian of
    FWHM ``gw`` (eV), e.g. the instrumental resolution.  gw <= 0 returns the unbroadened function.

    The analytic edge is integrated against the Gaussian on nodes spaced
    sigma/100 over +-6 sigma, so the result is exact up to the range ends and
    varies smoothly with gw (needed for fitting and error propagation).
    """
    x = np.asarray(x, float)
    if gw is None or gw <= 1e-9:
        return fermi_dirac(x, amplitude, center, kt, q, dos)
    sigma = gw / 2.3548200450309493
    t = sigma * _GH_U
    out = np.empty_like(x)
    chunk = max(1, 2_000_000 // len(t))
    for s in range(0, len(x), chunk):
        xs = x[s:s + chunk]
        out[s:s + chunk] = fermi_dirac(xs[:, None] - t[None, :], amplitude, center, kt, q, dos) @ _GH_W
    return out


def edge_widths(kt, gw=0.0):
    """Widths of a (Gaussian-broadened) Fermi edge, from the edge itself:

        w1090 : energy between the 10 % and 90 % points of the step
        dfwhm : FWHM of the derivative -dI/dE

    Bare edge: w1090 = 2 ln 9 kT = 4.394 kT, dfwhm = 4 ln(1+sqrt2) kT = 3.525 kT.
    Gaussian step (kT -> 0): w1090 = 2.563 sigma = 1.088 gw, dfwhm = gw.
    """
    s = gw / 2.3548200450309493 if gw and gw > 0 else 0.0
    # for kT << sigma the edge is a Gaussian step; flooring kT at sigma/50 changes the widths by
    # < 0.1 % and keeps the derivative smooth (the convolution nodes are sigma/100 apart)
    kt = max(abs(kt), s / 50.0, 1e-9)
    half = 12 * kt + 6 * s
    e = np.linspace(-half, half, 8001)
    f = fermi_dirac_conv(e, 1.0, 0.0, kt, 1.0, gw)          # falls from 1 to 0 with increasing e
    up = f[::-1]                                             # rising, on the reversed axis
    eu = -e[::-1]
    x10 = np.interp(0.1, up, eu)
    x90 = np.interp(0.9, up, eu)
    d = -np.gradient(f, e)
    return float(abs(x90 - x10)), float(numeric_fwhm(e, d))


def abbe_test(residual):
    """Abbe criterion A with its expected spread for uncorrelated noise.

    Returns (A, sigma_A, z): for random residuals A = 1 +- sigma_A with
    sigma_A^2 = (N-2)/((N-1)(N+1)); z = (A-1)/sigma_A.  z < -2 indicates
    systematic structure (misfit) in the residual; z > +2 alternating residuals."""
    r = np.asarray(residual, float)
    r = r[np.isfinite(r)]
    n = len(r)
    a = abbe_criterion(r)
    if n < 4 or not np.isfinite(a):
        return a, np.nan, np.nan
    sa = np.sqrt((n - 2) / ((n - 1) * (n + 1)))
    return a, sa, (a - 1) / sa


# --------------------------------------------------------------------------
# arctan / erf steps with orientation
# --------------------------------------------------------------------------
def step_edge(x, amplitude, center, sigma, form='arctan', side=1.0):
    """lmfit's step shapes with an orientation:

        arctan: amplitude * (1/2 + arctan(t)/pi)
        erf   : amplitude * (1 + erf(t)) / 2          t = side * (x - center) / sigma

    side = +1 rises towards higher energy (identical to lmfit StepModel),
    side = -1 rises towards lower energy.  For erf, sigma is not a Gaussian
    standard deviation: the derivative is a Gaussian of std sigma/sqrt(2),
    FWHM = 2 sqrt(ln 2) sigma = 1.665 sigma.
    """
    from scipy.special import erf
    t = (1.0 if side >= 0 else -1.0) * (np.asarray(x, float) - center) / max(abs(sigma), 1e-12)
    if form == 'erf':
        return amplitude * 0.5 * (1.0 + erf(t))
    return amplitude * (0.5 + np.arctan(t) / np.pi)


def step_guess(x, y, side=1.0):
    """Start values (amplitude, center, sigma) for a step rising towards the side given."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    o = np.argsort(x)
    xs, ys = x[o], y[o]
    n = max(1, len(xs) // 10)
    lo, hi = ys[:n].mean(), ys[-n:].mean()            # low-x end, high-x end
    amp = (hi - lo) if side >= 0 else (lo - hi)
    mid = 0.5 * (lo + hi)
    k = int(np.argmin(np.abs(ys - mid)))
    return amp, xs[k], max(abs(xs[-1] - xs[0]) / 20.0, 1e-6)
