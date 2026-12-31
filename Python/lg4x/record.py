"""The complete record of a fit: everything another program needs to reproduce it.

    fit_record(spectrum)   -> dict (JSON-serialisable): data scale, range, every variable with value,
                              error, start value, status and limits, links, baseline curve, statistics,
                              and the fitted model in the form LG4X reads back as a preset
    variable_rows(spectrum) -> the variables as rows for a table
    definitions(spectra)    -> [(title, text)]: the formulas of the peak shapes and backgrounds used

The formulas in ``definitions`` are the ones the engine evaluates (``engine/shapes.py``,
``engine/backgrounds.py``, ``xpspy.py``).  Keep them in step with the code.
"""
from __future__ import annotations

import json

import lmfit
import numpy as np

from . import __version__, assist
from .engine import peaks as peak_params
from .model import BACKGROUNDS, BG_VARIABLES, CURVES, ONSET_KINDS, SHAPES

# unit of each engine parameter of a peak
_PEAK_UNITS = {'center': 'eV', 'sigma': 'eV', 'amplitude': 'intensity × eV', 'fraction': '', 'split': 'eV', 'tau': 'eV',
               'aratio': '', 'wratio': ''}


def _clean(v):
    """Numbers as plain floats, NaN and infinities as None, so the record is valid JSON."""
    if isinstance(v, dict):
        return {k: _clean(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_clean(x) for x in v]
    if isinstance(v, (np.floating, float)):
        return float(v) if np.isfinite(v) else None
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, np.bool_):
        return bool(v)
    if isinstance(v, np.ndarray):
        return _clean(v.tolist())
    return v


def _unit(name, spec):
    if name in BG_VARIABLES:
        return BG_VARIABLES[name][1]
    if name.startswith('sp'):
        return 'intensity'
    part = name.split('_', 1)[-1]
    if part == 'gamma':
        i = int(name[1:name.index('_')]) - 1
        shape = spec.peaks[i].shape if 0 <= i < len(spec.peaks) else ''
        return {'voigt': 'eV', 'emg': '1/eV'}.get(shape, '')
    return _PEAK_UNITS.get(part, '')


def variable_rows(sp):
    """Every variable of the fit, in the order peaks, links, background, baseline curve.

    Each row is a dict: name (engine name), meaning, unit, value, error, start, status
    ('fitted', 'held' or 'tied'), expression (for tied values), min, max."""
    r = sp.result
    spec = r.spec
    rows = []
    for name, rec in r.params.items():
        if name.startswith('bg') and '_' in name:          # the model functions' own copies of plain names
            continue
        value, err, vary, expr = rec[:4]
        lo, hi, start = (rec[4], rec[5], rec[6]) if len(rec) >= 7 else (None, None, None)
        words = assist.describe_param(name, spec)[0]
        status = 'tied' if expr else ('fitted' if vary else 'held')
        if name == 'B' and r.stats.get('tougaard_B_matched'):
            status, expr = 'matched', 'chosen so that the background meets the mean of the end points on the loss side'
        rows.append({'name': name, 'meaning': words[0].upper() + words[1:], 'unit': _unit(name, spec), 'value': value,
                     'error': err if status in ('fitted', 'tied') else None, 'start': start, 'status': status,
                     'expression': expr, 'min': lo, 'max': hi})
    rows.sort(key=lambda row: (0 if row['name'].startswith('p') and '_' in row['name'] else
                               (2 if row['name'].startswith(('sp', 'c')) and row['name'][-1].isdigit() else 1)))
    return rows


def fit_record(sp, data=True):
    """The record of one fitted spectrum as a plain dict (see the module docstring).

    ``data=True`` includes the data in the fit range with the fit and background curves, which makes the
    record self-contained (``reproduce_fit.py`` needs nothing else)."""
    r = sp.result
    spec, st, bg = r.spec, r.stats, r.spec.background
    x = sp.xc()
    if sp.axis == 'KE' and sp.hv is not None:
        scale = f'binding energy = {sp.hv:g} − kinetic energy − {sp.wf:g} + {spec.shift:g} eV'
    elif sp.axis == 'KE':
        scale = f'kinetic energy = measured − {spec.shift:g} eV'
    else:
        scale = f'{"binding" if sp.axis == "BE" else "photon"} energy = measured + {spec.shift:g} eV'
    record = {
        'program': 'LG4X', 'version': __version__, 'lmfit': lmfit.__version__,
        'spectrum': {'name': sp.name, 'source': sp.source, 'measured_axis': sp.axis, 'shown_axis': sp.shown_axis(),
                     'photon_energy': sp.hv, 'work_function': sp.wf, 'shift': spec.shift, 'scale': scale,
                     'intensity_unit': sp.unit, 'points': int(len(x)), 'core_level': spec.line},
        'fit': {'range': [float(np.min(r.x)), float(np.max(r.x))], 'points': int(len(r.x)),
                'energy_step': st.get('dx'), 'background': bg.kind, 'background_name': BACKGROUNDS[bg.kind][0],
                'tougaard_part': bool(st.get('extrinsic')), 'end_average_points': int(bg.avg),
                'loss_side': 'high binding energy' if sp.is_be() else 'low energy',
                'weighting': st.get('weighting'), 'count_time_s': st.get('count_time'), 'method': st.get('method'),
                'shared_gl_mix': bool(st.get('shared_mix')), 'recovery_steps': st.get('steps', []),
                'held_on_limit': st.get('fixed_at_bound', []), 'held_baseline': st.get('baseline_held', [])},
        'variables': variable_rows(sp) if bg.kind not in ONSET_KINDS else [],
        'peaks': [{'label': p.label, 'shape': p.shape, 'role': p.role, 'position': p.center, 'position_error': p.center_err,
                   'fwhm': p.fwhm, 'fwhm_error': p.fwhm_err, 'height': p.height, 'height_error': p.height_err,
                   'area': p.area, 'area_error': p.area_err, 'share_percent': p.percent,
                   'share_percent_error': p.percent_err, 'linked_to': p.linked} for p in r.peaks],
        'statistics': {k: st.get(k) for k in ('ndata', 'nvarys', 'chisqr', 'redchi', 'aic', 'bic', 'rfactor', 'abbe',
                                              'abbe_sigma', 'abbe_z', 'area_total', 'area_total_err')},
        'model': spec.to_dict(),
    }
    if data:
        record['data'] = {'energy': r.x, 'intensity': r.y, 'fit': r.fit, 'background': r.background}
    if bg.kind == 'shirley':
        record['fit']['static_shirley'] = {'relative_tolerance': 1e-6, 'max_iterations': 50}
    if st.get('tougaard_kernel'):
        record['fit']['tougaard_kernel'] = dict(st['tougaard_kernel'])        # C, Cp (= C'), D
        if bg.kind == 'tougaard':
            record['fit']['tougaard_kernel'].update(B=st.get('tougaard_B'), B_matched=bool(st.get('tougaard_B_matched')))
    if st.get('curve'):
        curve = {'kind': st['curve'], 'name': CURVES[st['curve']][0], 'fitted': bool(bg.spline_fit)}
        for key in ('curve_degree', 'curve_knots', 'curve_range', 'curve_nodes'):
            if key in st:
                curve[key.replace('curve_', '')] = st[key]
        if st['curve'] != 'poly':
            curve['points'] = [{'energy': n.x, 'value': n.h, 'error': n.stderr} for n in sorted(bg.nodes, key=lambda n: n.x)]
        record['baseline_curve'] = curve
    if bg.kind in ONSET_KINDS:
        o = r.extra['onset']
        record['onset'] = {'value': st['onset'], 'error': st['onset_err'], 'edge_window': list(o['windows']['edge']),
                           'baseline_window': list(o['windows']['base']), 'edge_slope': st['edge_slope'],
                           'baseline_slope': st['base_slope'], 'work_function': st.get('work_function')}
    if bg.kind == 'fermi':
        record['fermi_edge'] = {k: st.get(k) for k in ('ef', 'ef_err', 'kt', 'temperature', 'gw', 'gw_err', 'edge_1090',
                                                        'edge_dfwhm')}
        record['fermi_edge']['dos_degree'] = bg.dos_order()
        record['fermi_edge']['q'] = -1.0 if (sp.is_be() and bg.side > 0) or (not sp.is_be() and bg.side < 0) else 1.0
    return _clean(record)


def records_json(spectra, data=True):
    """JSON text with the records of all fitted spectra."""
    fitted = [s for s in spectra if s.result is not None and s.result.fitted]
    return json.dumps({'program': 'LG4X', 'version': __version__, 'records': [fit_record(s, data) for s in fitted]},
                      indent=1 if data else None, ensure_ascii=False)


# --------------------------------------------------------------------------
# formulas
# --------------------------------------------------------------------------
_SHAPE_TEXT = {
    'gl': ('Gaussian–Lorentzian (pseudo-Voigt sum)',
           'f(E) = (1 − α) · A / (σg √(2π)) · exp(−(E − μ)² / (2 σg²))  +  α · (A / π) · σ / ((E − μ)² + σ²),   '
           'σg = σ / √(2 ln 2).   μ = center, σ = sigma, A = amplitude (the area), α = fraction (Lorentzian share).   '
           'FWHM = 2 σ.'),
    'gauss': ('Gaussian', 'f(E) = A / (σ √(2π)) · exp(−(E − μ)² / (2 σ²)).   A = amplitude (the area).   FWHM = 2 √(2 ln 2) σ = 2.3548 σ.'),
    'lorentz': ('Lorentzian', 'f(E) = (A / π) · σ / ((E − μ)² + σ²).   A = amplitude (the area).   FWHM = 2 σ.'),
    'voigt': ('Voigt', 'f(E) = A · Re[w(z)] / (σ √(2π)),   z = (E − μ + i γ) / (σ √2),   w = Faddeeva function.   '
                       'σ = Gaussian standard deviation (Gaussian FWHM = 2.3548 σ), γ = gamma = Lorentzian half width '
                       '(Lorentzian FWHM = 2 γ), A = amplitude (the area).'),
    'doniach': ('Doniach–Šunjić',
                'f(E) = A / σ^(1 − γ) · cos(π γ / 2 + (1 − γ) · arctan(t)) / (1 + t²)^((1 − γ) / 2),   t = q (E − μ) / σ,   '
                'q = −1 on a binding-energy axis (tail towards high binding energy) and +1 on a kinetic-energy axis.   '
                'γ = gamma (asymmetry).   The shape has no finite area: the reported area is the numerical integral '
                'over the fit range.'),
    'emg': ('Exponentially modified Gaussian (lmfit ExponentialGaussianModel)',
            'f(E) = A γ/2 · exp(γ (μ − t + γ σ²/2)) · erfc((μ + γ σ² − t) / (√2 σ)),   t = μ + q (E − μ),   '
            'q = +1 on a binding-energy axis (tail towards high binding energy) and −1 on a kinetic-energy axis.   '
            'γ = gamma = 1 / tau, tau = tail length (eV).   A = amplitude (the area; the curve is normalised).   '
            'μ = center is the centre of the Gaussian, not the peak top.   Gaussian FWHM = 2.3548 σ; the FWHM of the '
            'whole peak is reported separately (numerical).   Evaluated as A γ/2 · exp(−(E − μ)² / (2 σ²)) · '
            'erfcx(z), z = (μ + γ σ² − t) / (√2 σ), where z > 0 (same value, no overflow).'),
}
_BG_TEXT = {
    'active_shirley': 'BG(E) = offset + k · ∫ P(E′) dE′ from the low binding-energy end of the fit range to E, where P is '
                      'the sum of the fitted peaks that are not marked as background features. The integral is the '
                      'cumulative trapezoid sum on the data grid.',
    'narrow_shirley': 'BG(E) = offset + s · ∫₀^∞ P(E − T) S(T) dT on a binding-energy axis (P at T eV lower binding energy), '
                      'with S(T) = 1 for 0 ≤ T ≤ Tw and S(T) = exp(−((T − Tw) / sd)²) for T > Tw. P is the sum of the fitted '
                      'peaks that are not marked as background features. The integral is a discrete convolution on the data '
                      'grid with step ΔE, in which the T = 0 point has half weight (Herrera-Gomez et al., J. Phys. Chem. C '
                      '129 (2025) 22624, eqs 4–5).',
    'shirley': 'Iterative Shirley (Proctor–Sherwood), computed once on the data and subtracted before the fit: '
               'B(E) = y_r + (y_l − y_r) · A(E) / A_total, A(E) = ∫ (y − B) dE′ from the low binding-energy end to E '
               '(trapezoid), iterated from B = y_r until the largest change is below 10⁻⁶ of |y_l − y_r| (at most 50 '
               'iterations). y_l and y_r are the mean intensities of the end-average points at the high and low '
               'binding-energy ends of the fit range.',
    'tougaard': 'Static Tougaard, computed once on the data and subtracted before the fit: BG(E) = y_r + B · ∫₀^∞ K(T) '
                '(y(E − T) − y_r) dT with K(T) = T / ((C + C′ T²)² + D T²); B, C, C′ (variable Cp) and D are listed in the '
                'fit record. When B has the status "matched" it was chosen so that BG equals y_l at the high '
                'binding-energy end; when "held" the listed value was used as it is. Discrete convolution on the data '
                'grid, T = 0 with half weight.',
    'linear': 'BG(E) = y_a + (y_b − y_a) · (E − E_a) / (E_b − E_a), where E_a and E_b are the first and last energy of the '
              'fit range in the order of the data file.',
    'none': 'BG(E) = offset.',
    'fermi': 'I(E) = baseline(E) + [amp · (1 + d1 s + d2 s² + d3 s³) / (exp(q (E − ef) / kt) + 1)] ⊗ Gaussian of FWHM gw, '
             'with q = −1 when the occupied states are on the high-energy side of the axis (binding energy) and +1 '
             'otherwise, and s = −q (E − ef) the depth below the Fermi level in eV. The polynomial in the bracket '
             '(degree fermi_edge.dos_degree, missing d = 0) is the slope of the occupied density of states; baseline(E) '
             'is offset, or the added polynomial baseline curve (the slope on the empty side, which continues under '
             'the edge). gw = 0 means no convolution.',
    'arctan': 'BG(E) = offset + amp · (1/2 + arctan(t) / π),   t = side · (E − pos) / wid,   side = +1 rising towards higher '
              'energy.',
    'erf': 'BG(E) = offset + amp · (1 + erf(t)) / 2,   t = side · (E − pos) / wid,   side = +1 rising towards higher energy.',
}
_TOUGAARD_PART = ('Tougaard part added under a peak-generated background: + B · ∫₀^∞ K(T) (y(E − T) − y_r) dT, with '
                  'K(T) = T / ((C + C′ T²)² + D T²) (C, C′ = Cp and D as listed in the fit record) and y_r the mean of the '
                  'end-average points at the low binding-energy end; y is the measured spectrum.')
_CURVE_TEXT = {
    'natural': 'Added baseline curve: natural cubic spline through the points (energy, value); beyond the outermost '
               'points it keeps the value of the end point. The values are the variables sp0, sp1, … in order of energy.',
    'bspline': 'Added baseline curve: clamped B-spline, curve(E) = Σ sp_j · N_j(E), with the control values sp0, sp1, … '
               'and the basis functions N_j of the stated degree on the stated knot vector (end knots repeated degree + 1 '
               'times; each interior knot is the mean of "degree" consecutive inner point energies). Beyond the outermost '
               'points it keeps the end value.',
    'poly': 'Added baseline curve: polynomial Σ c_j u^j with u = (2E − (E_min + E_max)) / (E_max − E_min), E_min and E_max '
            'being the limits of the fit range.',
}
_GENERAL = [
    ('Total model', 'fit(E) = sum of the peaks + background (+ added baseline curve). Backgrounds "subtracted first" are '
                    'computed on the data and removed before the least-squares fit of the rest.'),
    ('Engine variable names', 'p{i}_center, p{i}_sigma, p{i}_amplitude and p{i}_fraction or p{i}_gamma belong to peak i in '
                              'the order of the peak table. Widths are fitted as sigma; the tables also give the FWHM.'),
    ('Links', 'A linked peak follows its reference peak r:  center = center_r + split,  amplitude = aratio × amplitude_r '
              '(for Doniach–Šunjić peaks the ratio refers to the areas over the fit range),  FWHM = wratio × FWHM_r. '
              'The expression column of the variable table gives the exact relation that was used.'),
    ('Limits', 'A fitted variable stays between its lower and upper limit. "Held on limit" lists variables that reached a '
               'limit and were then held there while the others were refitted.'),
    ('Weights and errors', 'With counting-statistics weighting, χ² = Σ ((y − fit) / √max(y, 1))²; for count rates with a '
                           'counting time t per point (count_time_s = dwell × scans), χ² = Σ ((y − fit) t / √max(y t, 1))²; '
                           'without weighting, χ² = Σ (y − fit)². '
                           'Errors are one standard deviation from the covariance matrix (scaled by reduced χ², as lmfit '
                           'does). Errors of FWHM, height, area and share are propagated as √diag(J C Jᵀ).'),
]


def definitions(spectra):
    """[(title, text)] for the shapes, backgrounds and curves that occur in the fitted spectra."""
    fitted = [s for s in spectra if s.result is not None and s.result.fitted]
    shapes, kinds, curves, tougaard = [], [], [], False
    for s in fitted:
        for p in s.result.spec.peaks:
            if p.shape not in shapes:
                shapes.append(p.shape)
        k = s.result.spec.background.kind
        if k not in kinds:
            kinds.append(k)
        c = s.result.stats.get('curve')
        if c and c not in curves:
            curves.append(c)
        tougaard = tougaard or bool(s.result.stats.get('extrinsic'))
    out = list(_GENERAL[:2])
    out += [(f'Peak shape: {_SHAPE_TEXT[k][0]}', _SHAPE_TEXT[k][1]) for k in shapes]
    out += [(f'Background: {BACKGROUNDS[k][0]}', _BG_TEXT[k]) for k in kinds if k in _BG_TEXT]
    if tougaard:
        out.append(('Background: Tougaard part', _TOUGAARD_PART))
    if any(k in ONSET_KINDS for k in kinds):
        out.append(('Two-line crossing', 'Each line y = b (E − E_ref) + a is a weighted least-squares fit to the data inside '
                                         'its window (weights 1/√y for counts). Crossing: E* = E_ref + (a_base − a_edge) / '
                                         '(b_edge − b_base); its error is propagated from the covariance matrices of the '
                                         'two fits.'))
    out += [(f'Baseline curve: {CURVES[c][0]}', _CURVE_TEXT[c]) for c in curves]
    out += _GENERAL[2:]
    return out
