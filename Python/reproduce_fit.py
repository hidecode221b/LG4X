"""Rebuild LG4X fit curves from a saved fit record, without LG4X or lmfit.

    python reproduce_fit.py fit_record.json

For every region in the record this script recomputes the peaks, the background and the total fit
from the saved variables and the formulas printed in the report, and compares the result with the
fit curve stored in the record.  It needs only numpy and scipy, and is meant both as a check and as
a worked example for anyone who wants to reproduce an LG4X result in another program.

The record is written by LG4X with File -> Export -> Fit record (JSON); it holds the data in the
fit range, so nothing else is needed.

Limits of this script: the energy grid must be uniform (as instrument data are), and valence-band /
cutoff records (two straight lines) are reported, not recomputed.
"""
from __future__ import annotations

import json
import sys

import numpy as np
from scipy.interpolate import BSpline, CubicSpline
from scipy.special import erf, erfc, erfcx, wofz

S2F = 2.3548200450309493


# --------------------------------------------------------------------------
# peak shapes (amplitude A, center mu, sigma s, plus one shape value)
# --------------------------------------------------------------------------
def gaussian(x, A, mu, s):
    return A / (s * np.sqrt(2 * np.pi)) * np.exp(-(x - mu) ** 2 / (2 * s ** 2))


def lorentzian(x, A, mu, s):
    return A / np.pi * s / ((x - mu) ** 2 + s ** 2)


def pseudo_voigt(x, A, mu, s, fraction):
    return (1 - fraction) * gaussian(x, A, mu, s / np.sqrt(2 * np.log(2))) + fraction * lorentzian(x, A, mu, s)


def voigt(x, A, mu, s, gamma):
    z = (x - mu + 1j * gamma) / (s * np.sqrt(2))
    return A * wofz(z).real / (s * np.sqrt(2 * np.pi))


def doniach(x, A, mu, s, gamma, q):
    t = q * (x - mu) / s
    return A / s ** (1 - gamma) * np.cos(np.pi * gamma / 2 + (1 - gamma) * np.arctan(t)) / (1 + t ** 2) ** ((1 - gamma) / 2)


def exp_gaussian(x, A, mu, s, gamma, q):
    """Exponentially modified Gaussian (lmfit's expgaussian); tail on the side q (x - mu) > 0."""
    d = -q * (x - mu)
    z = (d + gamma * s ** 2) / (np.sqrt(2) * s)
    with np.errstate(over='ignore', invalid='ignore'):
        safe = np.exp(-d ** 2 / (2 * s ** 2)) * erfcx(np.maximum(z, 0))
        plain = np.exp(gamma * (d + gamma * s ** 2 / 2)) * erfc(z)
    return A * gamma / 2 * np.where(z > 0, safe, plain)


def peak_curve(shape, x, v, i, be_axis):
    """Curve of peak i (1-based) from the variables v (engine name -> value)."""
    A, mu, s = v[f'p{i}_amplitude'], v[f'p{i}_center'], v[f'p{i}_sigma']
    if shape == 'gl':
        return pseudo_voigt(x, A, mu, s, v[f'p{i}_fraction'])
    if shape == 'gauss':
        return gaussian(x, A, mu, s)
    if shape == 'lorentz':
        return lorentzian(x, A, mu, s)
    if shape == 'voigt':
        return voigt(x, A, mu, s, v[f'p{i}_gamma'])
    if shape == 'doniach':
        return doniach(x, A, mu, s, v[f'p{i}_gamma'], -1.0 if be_axis else 1.0)
    if shape == 'emg':
        return exp_gaussian(x, A, mu, s, v[f'p{i}_gamma'], 1.0 if be_axis else -1.0)
    raise ValueError(f'unknown peak shape {shape}')


# --------------------------------------------------------------------------
# integrals towards the loss side
# --------------------------------------------------------------------------
def _from_noloss(x, be_axis):
    """Indices that order the points from the no-loss end (low binding energy / high kinetic energy)."""
    order = np.argsort(x)
    return order if be_axis else order[::-1]


def cumulative(x, f, be_axis):
    """Trapezoid integral of f from the no-loss end of the range to each point."""
    o = _from_noloss(x, be_axis)
    seg = 0.5 * (f[o][1:] + f[o][:-1]) * np.abs(np.diff(x[o]))
    out = np.zeros(len(x))
    out[o] = np.concatenate([[0.0], np.cumsum(seg)])
    return out


def loss_convolve(x, f, kernel, be_axis):
    """S(E) = sum over points at distance T >= 0 towards the no-loss side of f * K(T) * dE; T = 0 has half weight."""
    o = _from_noloss(x, be_axis)
    fo = f[o]
    dx = float(np.mean(np.abs(np.diff(x[o]))))
    k = np.asarray(kernel(np.arange(len(x)) * dx), float)
    k[0] *= 0.5
    S = np.array([np.dot(fo[:i + 1][::-1], k[:i + 1]) for i in range(len(x))]) * dx
    out = np.zeros(len(x))
    out[o] = S
    return out


def tougaard_kernel(T, C=1643.0, Cp=1.0, D=0.0):
    T = np.asarray(T, float)
    return np.where(T > 0, T / ((C + Cp * T ** 2) ** 2 + D * T ** 2), 0.0)


def end_means(x, y, n, be_axis):
    """(y_l, y_r): mean of n points at the loss end and at the no-loss end of the range."""
    n = int(max(1, min(n, len(y) // 4 if len(y) >= 8 else 1)))
    o = _from_noloss(x, be_axis)
    return float(np.mean(y[o][-n:])), float(np.mean(y[o][:n]))


def static_shirley(x, y, n_avg, be_axis, tol=1e-6, maxit=50):
    y_l, y_r = end_means(x, y, n_avg, be_axis)
    B = np.full(len(y), y_r)
    if y_l == y_r:
        return B
    loss_end = _from_noloss(x, be_axis)[-1]
    for _ in range(maxit):
        A = cumulative(x, y - B, be_axis)
        new = y_r + (y_l - y_r) * A / A[loss_end]
        done = np.max(np.abs(new - B)) / abs(y_l - y_r) < tol
        B = new
        if done:
            break
    return B


def kernel_of(fit):
    """The Tougaard kernel with the constants stored in the record."""
    k = fit.get('tougaard_kernel', {})
    return lambda T: tougaard_kernel(T, k.get('C', 1643.0), k.get('Cp', 1.0), k.get('D', 0.0))


def static_tougaard(x, y, n_avg, be_axis, fit):
    """B from the record when it was held; otherwise matched to the loss-side end of the range."""
    y_l, y_r = end_means(x, y, n_avg, be_axis)
    S = loss_convolve(x, y - y_r, kernel_of(fit), be_axis)
    k = fit.get('tougaard_kernel', {})
    if k.get('B_matched', True):
        B = (y_l - y_r) / S[_from_noloss(x, be_axis)[-1]]
    else:
        B = k['B']
    return y_r + B * S


# --------------------------------------------------------------------------
# added baseline curve
# --------------------------------------------------------------------------
def baseline_curve(curve, x, v):
    if curve['kind'] == 'poly':
        lo, hi = curve['range']
        u = (2 * x - (lo + hi)) / (hi - lo)
        return sum(v[f'c{j}'] * u ** j for j in range(curve['degree'] + 1))
    nodes = np.array(curve['nodes'], float)
    values = np.array([v[f'sp{k}'] for k in range(len(nodes))])
    xc = np.clip(x, nodes[0], nodes[-1])
    if curve['kind'] == 'bspline':
        return BSpline(np.array(curve['knots'], float), values, curve['degree'], extrapolate=False)(xc)
    if len(nodes) == 2:
        return np.interp(xc, nodes, values)
    return CubicSpline(nodes, values, bc_type='natural')(xc)


# --------------------------------------------------------------------------
# one record
# --------------------------------------------------------------------------
def rebuild(record):
    """(fit, background, peaks) recomputed from the record's variables; peaks is a list of curves."""
    x = np.array(record['data']['energy'], float)
    y = np.array(record['data']['intensity'], float)
    be_axis = record['spectrum']['shown_axis'] == 'BE'
    v = {row['name']: row['value'] for row in record['variables']}
    fit, model = record['fit'], record['model']
    kind, n_avg = fit['background'], fit['end_average_points']
    shapes = [p['shape'] for p in model['peaks']]
    peaks = [peak_curve(s, x, v, i + 1, be_axis) for i, s in enumerate(shapes)]
    total = np.sum(peaks, axis=0) if peaks else np.zeros(len(x))
    generating = [pk for pk, m in zip(peaks, model['peaks']) if m['role'] == 'peak']
    P = np.sum(generating, axis=0) if generating else np.zeros(len(x))

    if kind == 'shirley':
        bg = static_shirley(x, y, n_avg, be_axis)
    elif kind == 'tougaard':
        bg = static_tougaard(x, y, n_avg, be_axis, fit)
    elif kind == 'active_shirley':
        bg = v['offset'] + (v['k'] * cumulative(x, P, be_axis) if 'k' in v else 0.0)
    elif kind == 'narrow_shirley':
        bg = np.full(len(x), v['offset'])
        if 's' in v:
            Tw, sd = v['Tw'], v['sd']
            bg = bg + v['s'] * loss_convolve(x, P, lambda T: np.where(T > Tw, np.exp(-((T - Tw) / sd) ** 2), 1.0), be_axis)
    elif kind == 'linear':
        bg = v['y_a'] + (v['y_b'] - v['y_a']) * (x - x[0]) / (x[-1] - x[0])
    elif kind == 'none':
        bg = np.full(len(x), v['offset'])
    elif kind in ('arctan', 'erf'):
        t = (1.0 if model['background']['side'] >= 0 else -1.0) * (x - v['pos']) / v['wid']
        step = 0.5 * (1 + erf(t)) if kind == 'erf' else 0.5 + np.arctan(t) / np.pi
        bg = v['offset'] + v['amp'] * step
    elif kind == 'fermi':
        q, gw = record['fermi_edge']['q'], v['gw']
        dos = [v.get(f'd{k}', 0.0) for k in (1, 2, 3)]           # density polynomial of the occupied side

        def edge(e):
            s_ = -q * (e - v['ef'])                                # depth below the Fermi level, eV
            d = 1 + dos[0] * s_ + dos[1] * s_ ** 2 + dos[2] * s_ ** 3
            return v['amp'] * d * 0.5 * (1 - np.tanh(q * (e - v['ef']) / (2 * v['kt'])))
        if gw > 1e-9:
            s = gw / S2F
            t = np.linspace(-6 * s, 6 * s, 1201)
            w = np.exp(-0.5 * (t / s) ** 2)
            bg = v['offset'] + (edge(x[:, None] - t[None, :]) * w).sum(1) / w.sum()
        else:
            bg = v['offset'] + edge(x)
    else:
        raise ValueError(f'this script does not recompute background "{kind}"')
    if fit.get('tougaard_part') and 'B' in v:
        y_r = end_means(x, y, n_avg, be_axis)[1]
        bg = bg + v['B'] * loss_convolve(x, y - y_r, kernel_of(fit), be_axis)
    if 'baseline_curve' in record:
        bg = bg + baseline_curve(record['baseline_curve'], x, v)
    return total + bg, bg, peaks


def compare(record):
    """Largest difference between the rebuilt and the stored fit, relative to the peak-to-peak data range."""
    fit, _, _ = rebuild(record)
    stored = np.array(record['data']['fit'], float)
    y = np.array(record['data']['intensity'], float)
    return float(np.max(np.abs(fit - stored)) / max(np.ptp(y), 1e-300))


def main(path):
    with open(path, encoding='utf-8') as f:
        doc = json.load(f)
    worst = 0.0
    for rec in doc['records']:
        name = rec['spectrum']['name']
        if 'onset' in rec:
            o = rec['onset']
            print(f"{name}: two-line crossing at {o['value']:.4f} ± {o['error']:.4f} eV "
                  f"(edge window {o['edge_window']}, baseline window {o['baseline_window']})")
            continue
        d = compare(rec)
        worst = max(worst, d)
        print(f"{name}: rebuilt fit differs from the stored fit by at most {d:.2e} of the data range "
              f"({len(rec['variables'])} variables, background: {rec['fit']['background_name']})")
    print('Reproduced.' if worst < 1e-6 else 'Differences above 1e-6: see above.')
    return 0 if worst < 1e-6 else 1


if __name__ == '__main__':
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(2)
    sys.exit(main(sys.argv[1]))
