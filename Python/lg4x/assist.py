"""Guidance for people who are new to peak fitting.

    suggest_peaks          start peaks from the shape of the data
    recommend_background   which background suits this range, and why
    diagnose               a verdict on a fit in plain language, with things to try
    suggest_next_peak      test whether one more peak is justified (trial fit, compared by BIC)

Nothing here changes a fit by itself: every suggestion is offered to the user, who decides.
"""
from __future__ import annotations

import re

import numpy as np
from scipy.optimize import nnls
from scipy.signal import find_peaks, savgol_filter

import xpspy as xp
from . import engine, library
from .model import BG_VARIABLES, ONSET_KINDS, STEP_KINDS, FitResult, FitSpec, Note, P, Peak, Spectrum

S2F = engine.S2F


def _odd(n, lo=5):
    n = max(int(round(n)), lo)
    return n if n % 2 else n + 1


def _range(spectrum, spec):
    xall, yall = spectrum.xc(), np.asarray(spectrum.y, float)
    lo = min(xall[0], xall[-1]) if spec.x0 is None else spec.x0
    hi = max(xall[0], xall[-1]) if spec.x1 is None else spec.x1
    return xp.fit_range(xall, yall, lo, hi)


# --------------------------------------------------------------------------
# peak suggestion
# --------------------------------------------------------------------------
def suggest_peaks(spectrum: Spectrum, spec: FitSpec = None, max_peaks=6):
    """Start peaks found from maxima and shoulders of the background-subtracted data.

    For a spin-orbit doublet line (spec.line, e.g. 'Ti 2p') the peaks are organised into pairs: two
    detected peaks one splitting apart with a plausible area ratio become a main line and its linked
    partner, and every other peak gets the partner it must have, even where that is hidden under a
    stronger peak.

    Shoulders are located from minima of the smoothed second derivative; widths from the distance
    between its zero crossings (2 sigma for a Gaussian); heights from a non-negative least-squares
    decomposition, so overlapping peaks do not double-count intensity."""
    spec = spec or spectrum.spec
    x, y = _range(spectrum, spec)
    if len(x) < 15:
        return []
    be = spectrum.is_be()
    lf = xp.loss_side_first(x, 'be' if be else 'ke')
    dx = abs(x[-1] - x[0]) / (len(x) - 1)
    net = y - xp.shirley_calculate(x, y, 1e-6, 50, 5, lf)
    w1 = min(_odd(0.5 / dx), _odd(len(x) / 4))
    w2 = min(_odd(0.8 / dx, 7), _odd(len(x) / 3, 7))
    sm = savgol_filter(net, w1, 3)
    d2 = savgol_filter(net, w2, 3, deriv=2, delta=dx)
    noise = 1.4826 * np.median(np.abs((net - sm) - np.median(net - sm))) * 1.3 + 1e-12
    top = float(np.max(sm))
    if top < 6 * noise:
        return []
    n2 = 1.4826 * np.median(np.abs(d2 - np.median(d2))) + 1e-12
    idx, _ = find_peaks(-d2, prominence=3 * n2)
    cands = []
    for i in idx:
        if sm[i] < max(5 * noise, 0.04 * top):
            continue
        a = i
        while a > 0 and d2[a] < 0:
            a -= 1
        b = i
        while b < len(d2) - 1 and d2[b] < 0:
            b += 1
        sigma = 0.5 * abs(x[b] - x[a])
        fwhm = float(np.clip(S2F * sigma, max(0.5, 4 * dx), 4.0))
        cands.append([float(x[i]), fwhm, float(sm[i])])
    if not cands:                                    # a single smooth peak
        i = int(np.argmax(sm))
        cands = [[float(x[i]), float(np.clip(xp.numeric_fwhm(x, sm) if np.isfinite(xp.numeric_fwhm(x, sm)) else 1.2,
                                              0.5, 4.0)), top]]
    cands.sort(key=lambda c: -c[2])
    kept = []
    for c in cands:
        if all(abs(c[0] - k[0]) > 0.45 * min(c[1], k[1]) for k in kept):
            kept.append(c)
    kept = kept[:max_peaks]
    ln = library.line(spec.line) if spec.line else None
    if ln is not None and ln.doublet and be:
        return _pair_doublets(kept, ln, x, sm, be)
    peaks = [Peak(center=P(c[0]), fwhm=P(c[1])) for c in kept]
    units = np.array([engine.unit_curve(pk, x, be) for pk in peaks]).T
    amp, _ = nnls(units, np.clip(sm, 0, None))
    out = []
    for pk, a in zip(peaks, amp):
        if a <= 0:
            continue
        pk.area.value = float(a * engine._area_per_amplitude(pk, x, be))
        out.append(pk)
    out.sort(key=lambda p: p.center.value)
    return out


def _pair_doublets(cands, ln, x, sm, be):
    """Turn detected candidates [centre, fwhm, height] of a doublet line into main peaks with linked partners."""
    lo, hi = float(np.min(x)), float(np.max(x))
    tol = max(0.12 * ln.splitting, 0.35)
    cands = sorted(cands, key=lambda c: c[0])
    used, mains = set(), []
    for i, c in enumerate(cands):
        if i in used:
            continue
        partner = None
        for j in range(i + 1, len(cands)):
            d = cands[j]
            if j in used or abs(d[0] - (c[0] + ln.splitting)) > tol:
                continue
            ratio = (d[2] * d[1]) / max(c[2] * c[1], 1e-12)            # height x width ~ area
            if 0.4 * ln.ratio <= ratio <= 2.5 * ln.ratio:
                partner = j
                break
        if partner is not None:
            used.add(partner)
        mains.append(c)
    peaks, units = [], []
    for c in mains:
        main = Peak(center=P(c[0]), fwhm=P(c[1]))
        has_partner = c[0] + ln.splitting <= hi + 0.25 * c[1]
        u = engine.unit_curve(main, x, be)
        part = None
        if has_partner:
            part = Peak(center=P(c[0] + ln.splitting), fwhm=P(c[1]), link_to=main.uid, link_area=ln.ratio,
                        link_shift=ln.splitting, link_width=1.0 if library.partner_width_linked(ln) else None)
            u = u + ln.ratio * engine.unit_curve(part, x, be)
        peaks.append((main, part))
        units.append(u)
    amp, _ = nnls(np.array(units).T, np.clip(sm, 0, None))
    out = []
    for (main, part), a in zip(peaks, amp):
        if a <= 0:
            continue
        main.area.value = float(a)
        out.append(main)
        if part is not None:
            part.area.value = float(a * ln.ratio)
            out.append(part)
    return out


# --------------------------------------------------------------------------
# background recommendation
# --------------------------------------------------------------------------
def recommend_background(spectrum: Spectrum, spec: FitSpec = None):
    """(kind, reason) for the range of this spectrum."""
    spec = spec or spectrum.spec
    x, y = _range(spectrum, spec)
    be = spectrum.is_be()
    if spectrum.shown_axis() == 'PE':
        return 'arctan', ('This is a photon-energy (absorption) spectrum: an edge step under the resonances is the '
                          'usual background. Use the error-function step if the edge is broadened by the instrument.')
    lf = xp.loss_side_first(x, 'be' if be else 'ke')
    span = abs(x[-1] - x[0])
    dx = span / max(len(x) - 1, 1)
    y_l, y_r = xp.endpoint_means(y, 5, lf)
    n = max(4, len(y) // 20)
    noise = 0.5 * (np.std(np.diff(y[:n])) + np.std(np.diff(y[-n:]))) / np.sqrt(2) + 1e-12
    height = float(np.max(y) - max(y_l, y_r))
    step = y_l - y_r
    lo, hi = min(x[0], x[-1]), max(x[0], x[-1])
    if be and lo < 0.3 < hi and span < 8 and height < 0.25 * abs(step) and step > 8 * noise:
        return 'fermi', 'The range crosses 0 eV and shows a step without a peak on top: this looks like a Fermi edge.'
    if be and lo < 1.0 and hi <= 40 and not spec.peaks:
        return 'vbm', ('The range reaches the Fermi level (0 eV): this looks like a valence band. Its maximum is found '
                       'where a line through the leading edge crosses the baseline.')
    if height < 5 * noise:
        return 'linear', 'No clear peak stands above the baseline here, so a straight line is the safest choice.'
    if step < max(4 * noise / np.sqrt(5), 0.015 * height):
        if abs(step) > 0.05 * height:
            return 'linear', ('The baseline is higher on the low binding-energy side, which a Shirley step cannot '
                              'describe; a straight line can.')
        return 'linear', 'The baseline is level on both sides of the peaks (no step), so a straight line is enough.'
    # how much spectrum lies beyond the last peak on the loss (high binding-energy) side?
    net = savgol_filter(y - min(y_l, y_r), min(_odd(0.6 / dx), _odd(len(y) / 4)), 2)
    strong = np.where(net - (y_l - min(y_l, y_r)) * 0 > 0.25 * np.max(net))[0]
    xo = x if lf else x[::-1]
    so = strong if lf else (len(x) - 1 - strong)
    tail = abs(xo[int(np.min(so))] - xo[0]) if len(so) else 0.0
    if tail > 20:
        return 'narrow_shirley', (f'The range runs {tail:.0f} eV beyond the peaks. An ordinary Shirley step keeps rising '
                                  'and overshoots that far out; narrow-Shirley fades out and adds a Tougaard part for '
                                  'the scattered electrons.')
    return 'active_shirley', (f'The baseline is {100 * step / max(height, 1e-12):.0f} % of the peak height higher on the '
                              'high binding-energy side: the typical Shirley step. Fitting it with the peaks puts its '
                              'uncertainty into the error bars.')


# --------------------------------------------------------------------------
# diagnosis
# --------------------------------------------------------------------------
_PARAM_WORDS = {'center': 'position', 'sigma': 'width', 'amplitude': 'area', 'fraction': 'Gaussian–Lorentzian mix',
                'gamma': 'shape parameter', 'split': 'separation', 'aratio': 'area ratio', 'wratio': 'width ratio',
                'fwhm': 'FWHM', 'height': 'height', 'tau': 'tail length'}
_BG_WORDS = {name: words[0].lower() for name, words in BG_VARIABLES.items()}      # names used in sentences


def describe_param(name, spec: FitSpec):
    """Engine parameter name -> words, plus the peak uid when it belongs to a peak."""
    m = re.match(r'^p(\d+)_(\w+)$', name)
    if m:
        i = int(m.group(1)) - 1
        if 0 <= i < len(spec.peaks):
            pk = spec.peaks[i]
            return f'{_PARAM_WORDS.get(m.group(2), m.group(2))} of {pk.name(i)}', pk.uid, m.group(2)
    m = re.match(r'^sp(\d+)$', name)
    if m:
        return f'height of spline point {int(m.group(1)) + 1}', None, 'spline'
    return _BG_WORDS.get(name, name), None, name


def diagnose(result: FitResult, spectrum: Spectrum):
    """(grade, headline, notes): grade is 'good', 'fair' or 'poor'."""
    st, spec = result.stats, result.spec
    if spec.background.kind in ONSET_KINDS:
        return _diagnose_onset(result, spectrum)
    notes = []
    z = st.get('abbe_z', 0.0)
    poisson = st.get('weighting') == 'poisson'
    rc = st.get('redchi', 1.0)
    if not np.isfinite(z):
        z = 0.0
    misfit = st.get('misfit', 0.0)
    clean = z > -2.5 and (not poisson or rc < 1.6)
    if clean:
        grade, head = 'good', 'Good fit: what is left over looks like random noise.'
    elif misfit < 0.012:
        grade, head = 'good', (f'Good fit: the leftover differences are {100 * misfit:.1f} % of the peak height. They are '
                               'not purely random, which is normal for data with this little noise.')
    elif misfit < 0.035 or z > -6:
        grade, head = 'fair', (f'Close, but the leftover signal shows structure ({100 * misfit:.1f} % of the peak height).')
    else:
        grade, head = 'poor', 'The model does not describe the data yet.'
    if poisson:
        notes.append(Note('info', f'Reduced χ² = {rc:.2f} (1 means the fit is as good as the counting noise allows).'))
    else:
        notes.append(Note('info', 'These data are not raw counts, so the fit is judged by the shape of the residual '
                                  '(Abbe criterion), not by reduced χ².'))
    notes.append(Note('info', f"Abbe criterion {st.get('abbe', float('nan')):.2f} "
                              f"(random noise gives 1 ± {st.get('abbe_sigma', float('nan')):.2f})."))

    # where is the misfit?
    if grade != 'good' and result.residual is not None and len(result.x) > 20:
        w = result.residual * (result.weights if result.weights is not None else 1.0)
        dx = st.get('dx', 0.1)
        sm = savgol_filter(w, min(_odd(0.8 / dx), _odd(len(w) / 4)), 2)
        i = int(np.argmax(np.abs(sm)))
        sign = 'above' if sm[i] > 0 else 'below'
        edge = min(i, len(sm) - 1 - i) < max(3, 0.04 * len(sm))
        if edge:
            notes.append(Note('warn', f'The largest difference is at the end of the fit range ({result.x[i]:.1f} eV), '
                                      f'where the data lie {sign} the fit. The baseline there is not described well: '
                                      'move the range edge, or try a different background.'))
        else:
            act = 'suggest_next' if sm[i] > 0 and spec.background.kind != 'fermi' else ''
            tail = ' Test whether another peak is justified there.' if act else \
                ' The model is too high there: a peak may be too wide, or the background may not suit this spectrum.'
            notes.append(Note('warn', f'The data lie {sign} the fit near {result.x[i]:.1f} eV.' + tail, act,
                              {'x': float(result.x[i])}))

    if result.fitted and not st.get('covariance'):
        notes.append(Note('bad', 'Error bars could not be calculated. This usually means two values can replace '
                                 'each other, or one has no effect. Hold one of them (tick its lock) and fit again.'))

    for name in st.get('fixed_at_bound', []):
        words, uid, kind = describe_param(name, spec)
        if kind == 'fraction':
            pure = 'Gaussian' if result.params[name][0] < 0.5 else 'Lorentzian'
            notes.append(Note('info', f'The peak shape came out purely {pure}, the limit of the Gaussian–Lorentzian mix.'))
        elif kind == 'amplitude':
            notes.append(Note('warn', f'The {words} went to zero, so this peak is not supported by the data. '
                                      'Remove it, or move it to where the data need it.', 'remove_peak', {'uid': uid}))
        elif kind == 'B':
            notes.append(Note('info', 'The Tougaard part went to zero and was switched off for this fit: the Shirley '
                                      'part alone describes the background.'))
        elif kind == 'center' and min(abs(result.params[name][0] - np.min(result.x)),
                                      abs(result.params[name][0] - np.max(result.x))) < 2 * st.get('dx', 0.1):
            notes.append(Note('warn', f'The {words} ran to the edge of the fit range and was held there. '
                                      'Widen the range or remove the peak.', 'select_peak', {'uid': uid}))
        else:
            notes.append(Note('warn', f'The {words} reached the limit set for it and was held there; its error bar is '
                                      'not included. If the data keep pushing against a limit, the limit or the model '
                                      'may need another look.', 'select_peak' if uid else '', {'uid': uid}))
    for name in st.get('no_influence', []):
        words, uid, _ = describe_param(name, spec)
        notes.append(Note('warn', f'The {words} has no effect on this range and was held.',
                          'select_peak' if uid else '', {'uid': uid}))
    if st.get('links_dropped'):
        notes.append(Note('warn', 'Ignored a link that points to a missing peak or back to itself: '
                          + ', '.join(st['links_dropped']) + '.'))

    # peak sanity checks
    dx = st.get('dx', 0.1)
    real = [p for p in result.peaks if p.role == 'peak']
    for p in real:
        if np.isfinite(p.fwhm) and p.fwhm > 3.5:
            notes.append(Note('warn', f'{p.label} is {p.fwhm:.1f} eV wide, broader than a single chemical state usually '
                                      'is. It may be covering two components, or belong to the background.',
                              'select_peak', {'uid': p.uid}))
        elif np.isfinite(p.fwhm) and p.fwhm < max(0.3, 3 * dx):
            notes.append(Note('warn', f'{p.label} is only {p.fwhm:.2f} eV wide, narrower than instruments normally '
                                      'resolve. It may be fitting noise.', 'select_peak', {'uid': p.uid}))
        if p.area_err and p.area > 0 and p.area_err / p.area > 0.5:
            notes.append(Note('warn', f'The area of {p.label} is uncertain by {100 * p.area_err / p.area:.0f} %: the '
                                      'data barely determine this peak.', 'select_peak', {'uid': p.uid}))
    for a in range(len(real)):
        for b in range(a + 1, len(real)):
            pa, pb = real[a], real[b]
            ska, skb = spec.peak(pa.uid), spec.peak(pb.uid)
            if ska is None or skb is None or ska.link_to == pb.uid or skb.link_to == pa.uid:
                continue
            if abs(pa.center - pb.center) < 0.3 * np.nanmean([pa.fwhm, pb.fwhm]):
                notes.append(Note('warn', f'{pa.label} and {pb.label} are only {abs(pa.center - pb.center):.2f} eV apart, '
                                          'much less than their width. The data cannot tell them apart; use one peak, '
                                          'or fix their separation.', 'select_peak', {'uid': pb.uid}))
    is_spline = lambda nm: re.match(r'^sp\d+$', nm) is not None
    spline_pairs = [c for c in result.correlations if abs(c[2]) >= 0.97 and (is_spline(c[0]) or is_spline(c[1]))]
    if spline_pairs:
        others = {nm for a, b, _ in spline_pairs for nm in (a, b) if not is_spline(nm)}
        if others & {'k', 's', 'B'}:
            notes.append(Note('warn', 'The fitted spline baseline and the fitted background step can stand in for each '
                                      'other, so the peak areas are less certain than without the spline (their error '
                                      'bars show it). To avoid this, shape the spline by hand (untick "Fit the heights '
                                      'of the points"), or use "Shirley, subtracted first" under the spline.'))
        else:
            notes.append(Note('warn', 'Neighbouring spline points trade off against each other: there are more points '
                                      'than the baseline needs. Remove one or two.'))
    for na, nb, r in [c for c in result.correlations if not (is_spline(c[0]) or is_spline(c[1]))][:3]:
        if abs(r) >= 0.97:
            wa, wb = describe_param(na, spec)[0], describe_param(nb, spec)[0]
            notes.append(Note('warn', f'The {wa} and the {wb} trade off almost perfectly (correlation {r:+.2f}). '
                                      'Their individual error bars are large; holding one makes the other meaningful.'))
    if st.get('band_max') and st.get('noise') and st['band_max'] > 3 * st['noise'] and grade != 'poor':
        notes.append(Note('warn', 'The grey uncertainty band is much wider than the noise: the model has more freedom '
                                  'than the data can pin down. Hold or link some values.'))
    bgk = spec.background.kind
    if st.get('spline_nodes'):
        for node in spec.background.nodes:
            for p in real:
                if np.isfinite(p.fwhm) and abs(node.x - p.center) < 0.6 * p.fwhm:
                    notes.append(Note('warn', f'A spline point at {node.x:.1f} eV sits under {p.label}. There the '
                                              'background can swallow part of the peak; move the point to a place '
                                              'that shows background only.', 'select_peak', {'uid': p.uid}))
                    break
        if st.get('baseline_held'):
            notes.append(Note('info', 'With a fitted spline baseline, the level of the base background is held; the '
                                      'spline carries it.'))
    if bgk in STEP_KINDS and 'step_pos' in st:
        notes.append(Note('info', f"Edge step at {st['step_pos']:.2f} eV, width {st['step_wid']:.2f} eV, height "
                                  f"{st['step_height']:.4g}."))
    if bgk == 'narrow_shirley' and 'Tw' in result.params:
        if result.params['Tw'][0] + 2 * result.params['sd'][0] > st.get('span', 1e9):
            notes.append(Note('warn', 'The narrow-Shirley step has not faded out inside this range, so its width and '
                                      'decay are guesses. Use a wider range, or the ordinary fitted Shirley.'))
    if result.fitted and bgk in ('shirley', 'tougaard'):
        notes.append(Note('info', 'The background was subtracted before fitting, so the error bars do not include its '
                                  'uncertainty (areas are typically 1.5–2× less certain than shown). "Shirley, fitted '
                                  'with the peaks" includes it.', 'use_active'))
    if bgk == 'fermi' and 'ef' in st:
        notes.append(Note('info', f"Fermi level {st['ef']:+.3f} eV; edge 10–90 % width {st['edge_1090']:.3f} eV; "
                                  f"resolution (Gaussian FWHM) {st['gw']:.3f} eV at kT = {st['kt']:.4f} eV "
                                  f"({st['temperature']:.0f} K)."))
    if st.get('intrinsic_ratio') is not None and bgk == 'narrow_shirley':
        notes.append(Note('info', f"Narrow-Shirley background area is {st['intrinsic_ratio']:.0f} % of the peak area."))
    return grade, head, notes


# --------------------------------------------------------------------------
# is one more peak justified?
# --------------------------------------------------------------------------
def _diagnose_onset(result: FitResult, spectrum: Spectrum):
    """Verdict for a valence-band maximum or cutoff found by two-line crossing."""
    st, kind = result.stats, result.spec.background.kind
    what = 'Valence band maximum' if kind == 'vbm' else 'Cutoff'
    r2, n_edge = st.get('edge_r2', float('nan')), st.get('edge_points', 0)
    err = st.get('onset_err', float('nan'))
    value = f"{st['onset']:.3f} ± {err:.3f} eV" if np.isfinite(err) else f"{st['onset']:.3f} eV"
    z = st.get('edge_abbe_z', 0.0)
    z = z if np.isfinite(z) else 0.0
    noisy = st.get('weighting') == 'poisson' and st.get('edge_redchi', 1.0) > 2.5
    if z > -2.5 and not noisy and n_edge >= 6:
        grade, head = 'good', f'{what} at {value}: the edge is straight within the noise.'
    elif z > -5 and n_edge >= 4:
        grade, head = 'fair', f'{what} at {value}, but the edge is not quite straight in its window.'
    else:
        grade, head = 'poor', f'{what} at {value}: the edge window does not follow a straight line.'
    notes = [Note('info', f"Edge line: {n_edge} points, R² = {r2:.3f}. Baseline: {st.get('base_points', 0)} points.")]
    if 'work_function' in st:
        notes.append(Note('info', f"Work function hν − cutoff = {st['work_function']:.3f} ± {err:.3f} eV "
                                  f"(hν = {spectrum.hv:g} eV; subtract any sample bias)."))
    elif kind == 'cutoff':
        notes.append(Note('info', 'Enter the photon energy in step 1 to get the work function (hν − cutoff).'))
    if n_edge < 6:
        notes.append(Note('warn', 'The edge window holds few points, so the slope is uncertain. Widen it along the '
                                  'straight part of the edge.'))
    if grade != 'good':
        notes.append(Note('warn', 'Drag the two green edges of the edge window so that it covers only the straight, '
                                  'steepest part of the rise; curved parts at its foot and top bias the crossing.'))
    notes.append(Note('info', 'The value depends on which part of the edge you call straight. Report the windows '
                              'with the result.'))
    return grade, head, notes


def suggest_spline_nodes(spectrum: Spectrum, spec: FitSpec = None, n=5):
    """Energies for the points of a spline baseline: spread over the fit range, each moved to the lowest
    smoothed intensity near it, so that points sit between peaks rather than under them."""
    spec = spec or spectrum.spec
    x, y = _range(spectrum, spec)
    order = np.argsort(x)
    xs, ys = x[order], y[order]
    if len(xs) < 2 * n:
        return [float(v) for v in np.linspace(xs[0], xs[-1], max(2, min(n, len(xs))))]
    dx = abs(xs[-1] - xs[0]) / (len(xs) - 1)
    sm = savgol_filter(ys, min(_odd(0.8 / dx), _odd(len(ys) / 4)), 2)
    edges = np.linspace(0, len(xs) - 1, n + 1).astype(int)
    out = [float(xs[0])]
    for a, b in zip(edges[1:-2], edges[2:-1]):
        seg = slice(int((a + edges[max(0, list(edges).index(a) - 1)]) / 2), int((b + a) / 2) + 1)
        i = seg.start + int(np.argmin(sm[seg])) if seg.stop > seg.start else a
        out.append(float(xs[i]))
    out.append(float(xs[-1]))
    return sorted(set(round(v, 4) for v in out))


def suggest_next_peak(spectrum: Spectrum, result: FitResult):
    """Propose a peak at the largest positive residual and test it with a trial fit.

    Returns None when the residual has no significant positive structure, else a dict with the
    proposed peak, the trial result and the change in BIC (negative = the larger model is better;
    below about -10 is strong evidence)."""
    if result is None or not result.fitted or len(result.x) < 20:
        return None
    w = result.weights if result.weights is not None else np.full(len(result.x), 1.0 / max(result.stats.get('noise', 1.0), 1e-12))
    wres = result.residual * w
    dx = result.stats.get('dx', 0.1)
    sm = savgol_filter(wres, min(_odd(0.8 / dx), _odd(len(wres) / 4)), 2)
    i = int(np.argmax(sm))
    if sm[i] <= 0:
        return None
    a = i
    while a > 0 and sm[a] > 0.3 * sm[i]:
        a -= 1
    b = i
    while b < len(sm) - 1 and sm[b] > 0.3 * sm[i]:
        b += 1
    signif = float(np.sum(wres[a:b + 1]) / np.sqrt(max(b - a + 1, 1)))
    if signif < 4.0:
        return None
    be = spectrum.is_be()
    widths = [p.fwhm for p in result.peaks if p.role == 'peak' and np.isfinite(p.fwhm)]
    fwhm = float(np.median(widths)) if widths else float(np.clip(abs(result.x[b] - result.x[a]), 0.6, 3.0))
    pk = Peak(center=P(float(result.x[i])), fwhm=P(fwhm), color=len(result.spec.peaks))
    usm = savgol_filter(result.residual, min(_odd(0.8 / dx), _odd(len(wres) / 4)), 2)
    pk.area.value = engine.area_for_height(pk, max(float(usm[i]), 1e-9), result.x, be)
    trial = result.spec.copy()
    trial.peaks.append(pk)
    try:
        r2 = engine.run(spectrum, trial)
    except engine.FitError:
        return None
    dbic = r2.stats['bic'] - result.stats['bic']
    lost = any(n.endswith('_amplitude') for n in r2.stats.get('fixed_at_bound', []))
    new = r2.peaks[-1]
    crowd = [p for p in r2.peaks[:-1] if p.role == 'peak' and abs(p.center - new.center) < 0.5 * np.nanmean([p.fwhm, new.fwhm])]
    if crowd and not lost:
        return {'peak': pk, 'result': r2, 'dbic': float(dbic), 'significance': signif, 'accept': False,
                'verdict': (f'No: the best extra peak would sit at {new.center:.1f} eV, on top of {crowd[0].label}. That '
                            'points to the peak shape (try an asymmetric shape or a different Gaussian–Lorentzian mix) '
                            'or the background, not to a missing chemical state.')}
    if dbic < -10 and not lost:
        verdict = (f'Yes: a peak near {r2.peaks[-1].center:.1f} eV improves the fit far more than an extra peak costs '
                   f'(ΔBIC = {dbic:.0f}; below −10 is strong evidence).')
    elif dbic < -2 and not lost:
        verdict = (f'Possibly: a peak near {r2.peaks[-1].center:.1f} eV helps a little (ΔBIC = {dbic:.0f}). Add it only '
                   'if chemistry gives a reason for it.')
    else:
        verdict = (f'No: a peak near {result.x[i]:.1f} eV does not improve the fit enough to justify it '
                   f'(ΔBIC = {dbic:+.0f}). The misfit is more likely a peak shape or background issue.')
    return {'peak': pk, 'result': r2, 'dbic': float(dbic), 'significance': signif, 'verdict': verdict,
            'accept': bool(dbic < -10 and not lost)}


# --------------------------------------------------------------------------
# survey scans
# --------------------------------------------------------------------------
def is_survey(spectrum: Spectrum):
    x = spectrum.xc()
    return bool(spectrum.is_be() and abs(x[-1] - x[0]) > 150 and not (spectrum.hv and spectrum.hv < 200))


def identify_survey(spectrum: Spectrum, max_labels=16):
    """Likely origin of the peaks in a survey scan.

    Returns (labels, shift): labels = [(binding energy, height, 'Ti 2p'), ...] and the overall charging
    shift in eV that makes the strongest peaks consistent with tabulated energies.

    How it decides, the way an analyst would:
      1. peaks are found above a rolling baseline, strongest first;
      2. one overall shift (-2 .. +8 eV) is chosen so that as many strong peaks as possible coincide with
         principal lines of common elements;
      3. each peak is explained, in this order, by another line of an element already found, by an Auger
         line of such an element, or by the principal line of a new common element; otherwise it stays
         unlabelled.
    These are suggestions to check against narrow scans, not identifications."""
    x, y = spectrum.xc(), np.asarray(spectrum.y, float)
    o = np.argsort(x)
    x, y = x[o], y[o]
    dx = abs(x[-1] - x[0]) / max(len(x) - 1, 1)
    if len(y) < 30:
        return [], 0.0
    sm = savgol_filter(y, min(_odd(1.5 / dx, 5), _odd(len(y) / 10, 5)), 2)
    noise = 1.4826 * np.median(np.abs((y - sm) - np.median(y - sm))) + 1e-12
    idx, prop = find_peaks(sm, prominence=max(6 * noise, 0.012 * (np.max(sm) - np.min(sm))), width=max(0.8 / dx, 1))
    if not len(idx):
        return [], 0.0
    order = np.argsort(-prop['prominences'])[:max_labels]
    found = [(float(x[idx[k]]), float(sm[idx[k]]), float(prop['prominences'][k])) for k in order]
    hv = spectrum.hv

    def positions(ln):
        pos = [st[1] for st in library.states(ln.name)] or [ln.be]
        return pos + ([p + ln.splitting for p in pos] if ln.doublet else [])

    def principal(elements_set):
        return [(ln, p) for ln in library.LINES.values() if ln.element in elements_set
                and ln.level == library.principal_level(ln.element) and (hv is None or ln.be < hv - 20)
                for p in positions(ln)]

    everyday = principal(library.EVERYDAY)                     # elements met in most laboratories
    others = principal(library.COMMON - library.EVERYDAY)

    def score(shift):
        tot = 0.0
        for rank, (be, h, prom) in enumerate(found[:8]):
            d = min(abs((be - shift) - p) for _, p in everyday)
            if d <= 1.2:
                tot += (8 - rank) * (1.0 - d / 2.4)
        return tot - 0.15 * abs(shift)

    shifts = np.arange(-2.0, 8.01, 0.25)
    shift = float(shifts[int(np.argmax([score(sv) for sv in shifts]))])

    def new_element(c, rank):
        cand = [(abs(c - p), ln) for ln, p in everyday if abs(c - p) <= 2.0]
        if not cand and rank < 5:                              # rarer elements only for strong peaks
            cand = [(abs(c - p), ln) for ln, p in others if abs(c - p) <= 1.2]
        return min(cand, key=lambda t: t[0])[1] if cand else None

    def introduce(c, be, prom, rank, strong):
        """The principal line of a new element for this peak, unless it is too weak or a loss feature."""
        # a weak peak 10-40 eV above a strong assigned one is its energy-loss (plasmon) structure
        if any(10.0 <= be - b2 <= 40.0 and prom < 0.15 * p2 for b2, p2 in strong):
            return None
        if prom < 0.04 * found[0][2]:
            return None
        return new_element(c, rank)

    elements = []

    def explain(c):
        """A line, or an Auger group, of an element already found that accounts for a peak at c."""
        name, best = None, 1e9
        for el in elements:
            for ln in library.lines_of(el):
                for p in positions(ln):
                    d = c - p
                    if -1.5 <= d <= 6.0 and abs(d) < best:
                        best, name = abs(d), ln.name
        if name is None and hv:
            for el in elements:
                for t, ke in library.AUGER.get(el, []):
                    pos = hv - ke
                    hi = pos + (48.0 if t == 'KLL' else 18.0)   # Auger groups extend to lower kinetic energy
                    if pos - 10.0 <= c <= hi:
                        return f'{el} {t} (Auger)'
        return name

    seed = []
    for rank, (be, h, prom) in enumerate(found[:8]):           # the strongest peaks define the elements
        if explain(be - shift) is not None:
            continue
        ln = introduce(be - shift, be, prom, rank, seed)
        if ln is not None:
            seed.append((be, prom))
            if ln.element not in elements:
                elements.append(ln.element)

    labels, named, strong = [], set(), []
    for rank, (be, h, prom) in enumerate(found):
        c = be - shift
        name = explain(c)
        if name is None:
            ln = introduce(c, be, prom, rank, strong)            # the principal line of a new element
            if ln is not None:
                name = ln.name
                if ln.element not in elements:
                    elements.append(ln.element)
        if name is not None and 'Auger' not in name:
            strong.append((be, prom))
        if name is not None and name not in named:             # a second peak of the same line needs no label
            named.add(name)
            labels.append((be, h, name))

    # Auger groups of the elements found are broad and often too weak for the general peak search:
    # look for each one where it must be
    lo_x, hi_x = float(x[0]), float(x[-1])
    floor = max(3 * noise, 0.003 * (np.max(sm) - np.min(sm)))
    for el, t, pos in auger_positions(spectrum, elements, shift):
        name = f'{el} {t} (Auger)'
        if name in named or not (lo_x <= pos <= hi_x):
            continue
        win = np.where((x >= pos - 12.0) & (x <= pos + (30.0 if t == 'KLL' else 15.0)))[0]
        if len(win) < 5:
            continue
        i = int(win[np.argmax(sm[win])])
        rise = sm[i] - max(np.min(sm[win[0]:i + 1]), np.min(sm[i:win[-1] + 1]))      # height above the lower shoulder
        if win[0] < i < win[-1] and rise > floor:
            named.add(name)
            labels.append((float(x[i]), float(sm[i]), name))
    return sorted(labels, key=lambda t: t[0]), shift


def auger_positions(spectrum: Spectrum, elements, shift=0.0):
    """[(element, transition, binding energy)] where the Auger lines of these elements appear on the
    binding-energy scale of this spectrum:  hv - kinetic energy + shift.  Empty without a photon energy."""
    if not spectrum.hv:
        return []
    # an Auger electron cannot leave with more kinetic energy than the photon delivers to the core hole
    return [(el, t, spectrum.hv - ke + shift) for el in elements for t, ke in library.AUGER.get(el, [])
            if ke < spectrum.hv]


def auger_outside(spectrum: Spectrum, labels, shift=0.0):
    """Auger lines of the identified elements that lie outside the scan, as [(name, binding energy)]:
    with Al K-alpha, for example, C KLL falls near 1220 eV, beyond a 0-1200 eV survey."""
    x = spectrum.xc()
    lo, hi = float(min(x)), float(max(x))
    elements = sorted({n.split()[0] for _, _, n in labels})
    return [(f'{el} {t}', pos) for el, t, pos in auger_positions(spectrum, elements, shift) if not (lo <= pos <= hi)]
