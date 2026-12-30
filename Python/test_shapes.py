"""Validation of the LG4X peak shapes against lmfit and against independent formulas.

    python test_shapes.py

For every shape the curve that the LG4X engine fits is compared with
  (a) lmfit's own model or line-shape function with the same parameters, and
  (b) an independent numpy/scipy formula (the one in reproduce_fit.py, written from the published
      definitions, not from lmfit),
on a binding-energy and on a kinetic-energy axis.  It then checks the properties the interface relies
on: area = amplitude for the normalised shapes, FWHM = WIDTH_FACTOR * sigma where that is exact, the
side of the tail, overflow safety of the exponential Gaussian, and that a fit recovers known values.
"""
import os
import sys
import warnings

warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lmfit import lineshapes as LS
from lmfit.models import (DoniachModel, ExponentialGaussianModel, GaussianModel, LorentzianModel,
                          PseudoVoigtModel, VoigtModel)

import reproduce_fit as RF
from lg4x import engine
from lg4x.engine.shapes import EXTRA_PARAM, WIDTH_FACTOR, peak_model
from lg4x.model import Background, FitSpec, P, Peak, Spectrum

ok_all = True
rows = []


def check(name, cond, detail=''):
    global ok_all
    ok_all &= bool(cond)
    print(('  ok   ' if cond else '  FAIL ') + name + (f'  ({detail})' if detail else ''))


def rel(a, b):
    """Largest difference relative to the peak maximum."""
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), 1e-300))


def lg4x_curve(shape, x, A, mu, s, extra, be):
    m = peak_model(shape, 'p1_', be)
    p = m.make_params()
    p['p1_amplitude'].set(value=A)
    p['p1_center'].set(value=mu)
    p['p1_sigma'].set(value=s)
    if shape == 'gl':
        p['p1_fraction'].set(value=extra)
    elif shape == 'voigt':
        p['p1_gamma'].set(expr='', value=extra)
    elif shape in ('doniach', 'emg'):
        p['p1_gamma'].set(value=extra)
    return m.eval(p, x=x)


def numeric_fwhm(x, y):
    """FWHM by linear interpolation at half maximum (x increasing)."""
    i = int(np.argmax(y))
    h = y[i] / 2
    l = np.where(y[:i] < h)[0][-1]
    r = i + np.where(y[i:] < h)[0][0]
    xl = x[l] + (h - y[l]) * (x[l + 1] - x[l]) / (y[l + 1] - y[l])
    xr = x[r - 1] + (h - y[r - 1]) * (x[r] - x[r - 1]) / (y[r] - y[r - 1])
    return xr - xl


A, MU, S = 1000.0, 285.0, 0.6
# shape -> (shape value, lmfit function on lmfit's own axis, independent formula, tail side of lmfit's own curve)
CASES = {
    'gl': (0.3, lambda x, q: PseudoVoigtModel().eval(x=x, amplitude=A, center=MU, sigma=S, fraction=0.3),
           lambda x, be: RF.pseudo_voigt(x, A, MU, S, 0.3)),
    'gauss': (None, lambda x, q: GaussianModel().eval(x=x, amplitude=A, center=MU, sigma=S),
              lambda x, be: RF.gaussian(x, A, MU, S)),
    'lorentz': (None, lambda x, q: LorentzianModel().eval(x=x, amplitude=A, center=MU, sigma=S),
                lambda x, be: RF.lorentzian(x, A, MU, S)),
    'voigt': (0.25, lambda x, q: VoigtModel().eval(x=x, amplitude=A, center=MU, sigma=S, gamma=0.25),
              lambda x, be: RF.voigt(x, A, MU, S, 0.25)),
    # lmfit's Doniach tails towards lower x: LG4X mirrors it on a BE axis (q = -1)
    'doniach': (0.12, lambda x, q: DoniachModel().eval(x=(x if q > 0 else 2 * MU - x), amplitude=A, center=MU,
                                                        sigma=S, gamma=0.12),
                lambda x, be: RF.doniach(x, A, MU, S, 0.12, -1.0 if be else 1.0)),
    # lmfit's exponential Gaussian tails towards higher x: LG4X mirrors it on a KE axis (q = -1)
    'emg': (1.6, lambda x, q: ExponentialGaussianModel().eval(x=(x if q > 0 else 2 * MU - x), amplitude=A,
                                                              center=MU, sigma=S, gamma=1.6),
            lambda x, be: RF.exp_gaussian(x, A, MU, S, 1.6, 1.0 if be else -1.0)),
}
MIRROR_Q = {'doniach': lambda be: 1.0 if not be else -1.0, 'emg': lambda be: 1.0 if be else -1.0}

print('1. Same curve as lmfit and as the independent formula')
x = np.linspace(MU - 15, MU + 15, 6001)
for shape, (extra, lm, indep) in CASES.items():
    for be in (True, False):
        y = lg4x_curve(shape, x, A, MU, S, extra, be)
        q = MIRROR_Q.get(shape, lambda b: 1.0)(be)
        d_lm, d_in = rel(y, lm(x, q)), rel(y, indep(x, be))
        check(f'{shape:8s} {"BE" if be else "KE"} axis: = lmfit (max dev {d_lm:.1e}), = formula ({d_in:.1e})',
              d_lm < 1e-12 and d_in < 1e-12)

print('2. Area, width and tail')
xw = np.linspace(MU - 400, MU + 400, 400001)
for shape, (extra, _, _) in CASES.items():
    y = lg4x_curve(shape, xw, A, MU, S, extra, True)
    area = float(np.trapezoid(y, xw))
    fw = numeric_fwhm(xw, y)
    top = float(xw[np.argmax(y)])
    wf = WIDTH_FACTOR[shape] * S
    hi, lo = y[xw > MU + 3].sum(), y[xw < MU - 3].sum()
    tail = 'high BE' if hi > 1.5 * lo else ('low BE' if lo > 1.5 * hi else 'none')
    rows.append((shape, area / A, fw, wf, top - MU, tail))
    if shape in ('gl', 'gauss', 'voigt', 'emg'):
        check(f'{shape:8s} area = amplitude', abs(area / A - 1) < 2e-3, f'{area / A:.5f}')
    if shape == 'lorentz':
        check('lorentz  area = amplitude (tails beyond ±400 eV hold 0.1 %)', abs(area / A - 1) < 2e-3, f'{area / A:.5f}')
    if shape in ('gl', 'gauss', 'lorentz'):
        check(f'{shape:8s} FWHM = {WIDTH_FACTOR[shape]:.4f} sigma', abs(fw - wf) < 2e-3, f'{fw:.4f} vs {wf:.4f}')
    if shape in ('doniach', 'emg'):
        check(f'{shape:8s} tail on the high binding-energy side', tail == 'high BE')
    if shape in ('gl', 'gauss', 'lorentz', 'voigt'):
        check(f'{shape:8s} symmetric, top at the position', tail == 'none' and abs(top - MU) < 2e-3)
# Voigt: Gaussian part FWHM = 2.3548 sigma; total FWHM from Olivero & Longbothum (0.02 % accuracy)
fg, fl = WIDTH_FACTOR['voigt'] * S, 2 * 0.25
olivero = 0.5346 * fl + np.sqrt(0.2166 * fl ** 2 + fg ** 2)
check('voigt    total FWHM = Olivero–Longbothum formula', abs(rows[3][2] - olivero) / olivero < 3e-4,
      f'{rows[3][2]:.4f} vs {olivero:.4f}')
# Doniach: FWHM = 2 sigma only without asymmetry
yd = lg4x_curve('doniach', xw, A, MU, S, 0.0, True)
check('doniach  FWHM = 2 sigma when gamma = 0 (a Lorentzian)', abs(numeric_fwhm(xw, yd) - 2 * S) < 2e-3)
# EMG: the limits gamma -> infinity (Gaussian) and the mean = mu + 1/gamma
ye = lg4x_curve('emg', xw, A, MU, S, 200.0, True)
check('emg      tail length -> 0 gives the Gaussian', rel(ye, RF.gaussian(xw, A, MU, S)) < 1e-2)
ye = lg4x_curve('emg', xw, A, MU, S, 1.6, True)
check('emg      mean = position + tail length', abs(np.trapezoid(xw * ye, xw) / A - (MU + 1 / 1.6)) < 1e-4)

print('3. The exponential Gaussian cannot overflow')
xs = np.linspace(200, 1200, 20001)                     # a survey-wide range with a steep tail
with np.errstate(all='ignore'):
    raw = LS.expgaussian(xs, amplitude=A, center=900.0, sigma=0.5, gamma=20.0)
safe = lg4x_curve('emg', xs, A, 900.0, 0.5, 20.0, True)
ok = np.isfinite(raw)
check('lmfit form gives nan far from the peak here; LG4X form stays finite',
      (not ok.all()) and np.isfinite(safe).all(), f'{(~ok).sum()} nan points in the lmfit form')
check('where lmfit is finite the two agree', rel(safe[ok], raw[ok]) < 1e-12, f'{rel(safe[ok], raw[ok]):.1e}')

print('4. A fit recovers known values')
rng = np.random.default_rng(11)
for be in (True, False):
    xb = np.round(np.linspace(295, 279, 321), 3)
    truth = RF.exp_gaussian(xb, 30000.0, 284.6, 0.45, 1 / 0.7, 1.0)
    xa = xb if be else np.round(650.0 - 4.3 - xb, 3)       # the same spectrum on a kinetic-energy axis
    y = rng.poisson(truth + 300.0).astype(float)
    sp = Spectrum('C 1s', xa, y, axis='BE' if be else 'KE', hv=None if be else 650.0, wf=None if be else 4.3,
                  spec=FitSpec(background=Background('linear'),
                               peaks=[Peak(shape='emg', center=P(284.9), fwhm=P(1.3), area=P(20000), tail=P(0.3))]))
    r = engine.run(sp)
    pk, fit = r.peaks[0], r.spec.peaks[0]
    ok_c = abs(fit.center.value - 284.6) < 3 * fit.center.stderr
    ok_w = abs(fit.fwhm.value - 0.45 * WIDTH_FACTOR['emg']) < 3 * fit.fwhm.stderr
    ok_t = abs(fit.tail.value - 0.7) < 3 * fit.tail.stderr
    ok_a = abs(pk.area - 30000) < 3 * pk.area_err
    check(f'emg fit on a {"BE" if be else "KE (hv 650 eV)"} axis: position, Gaussian FWHM, tail, area within 3 sigma',
          ok_c and ok_w and ok_t and ok_a,
          f'{fit.center.value:.3f}±{fit.center.stderr:.3f}, {fit.fwhm.value:.3f}±{fit.fwhm.stderr:.3f}, '
          f'tail {fit.tail.value:.3f}±{fit.tail.stderr:.3f}, area {pk.area:.0f}±{pk.area_err:.0f}, χ²r {r.stats["redchi"]:.2f}')
    check(f'emg reported FWHM is the whole peak (wider than the Gaussian part)', pk.fwhm > fit.fwhm.value)

print('5. Report and independent reproduction')
from lg4x import record as REC
sp.result = r
rec = REC.fit_record(sp)
rows_v = {v['name']: v for v in rec['variables']}
check('fit record lists tau (eV) and lmfit gamma tied to it', rows_v['p1_tau']['unit'] == 'eV' and
      rows_v['p1_gamma']['status'] == 'tied' and '1 / p1_tau' in rows_v['p1_gamma']['expression'])
import json
dev = RF.compare(json.loads(json.dumps(rec, default=float)))
check('reproduce_fit.py rebuilds the emg fit without lmfit', dev < 1e-6, f'{dev:.1e}')

print('\nShape     area/amp   FWHM (numeric)   WIDTH_FACTOR·σ   top − position   tail')
for shape, a, fw, wf, dt, tail in rows:
    print(f'{shape:8s}  {a:8.4f}   {fw:10.4f} eV    {wf:10.4f} eV    {dt:+8.3f} eV     {tail}')
print('(σ = 0.6 eV; gl α = 0.3; voigt γ = 0.25 eV; doniach γ = 0.12; emg γ = 1.6 /eV = tail 0.625 eV; '
      'Doniach area over ±400 eV only: it has no finite area)')
print('\nALL PASSED' if ok_all else '\nSOME CHECKS FAILED')
sys.exit(0 if ok_all else 1)
