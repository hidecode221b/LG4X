"""Self-test of the LG4X background algorithms against synthetic spectra with
known backgrounds.  Run:  python test_backgrounds.py   (no GUI needed)"""
import time
import numpy as np
import xpspy as xp

ok_all = True
def check(name, cond, detail=''):
    global ok_all
    ok_all &= bool(cond)
    print(f"[{'PASS' if cond else 'FAIL'}] {name} {detail}")

x = np.linspace(300, 270, 301)                     # BE, descending
F = 1000 * np.exp(-0.5 * ((x - 285) / 1.0) ** 2)

# ---- Shirley: exact Shirley background on a clean peak
A = xp.cumint_from_noloss(x, F, True)
bg_true = 50 + 100 * A / A[0]
y = F + bg_true
b = xp.shirley_calculate(x, y, 1e-8, 50)
check('Shirley exact (BE descending)', np.abs(b - bg_true).max() < 1e-6, f'max err {np.abs(b-bg_true).max():.2e}')
b2 = xp.shirley_calculate(x[::-1], y[::-1], 1e-8, 50, loss_first=False)[::-1]
check('Shirley exact (BE ascending, axis=BE)', np.abs(b2 - bg_true).max() < 1e-6)
xke = 1486.6 - x
b3 = xp.shirley_calculate(xke, y, 1e-8, 50, loss_first=xp.loss_side_first(xke, 'ke'))
check('Shirley exact (KE ascending)', np.abs(b3 - bg_true).max() < 1e-6)

# ---- Shirley with Poisson noise: end-point averaging
rng = np.random.default_rng(1)
errs1, errs5 = [], []
for _ in range(50):
    yn = rng.poisson(y).astype(float)
    errs1.append(np.abs(xp.shirley_calculate(x, yn, 1e-6, 50, n_avg=1) - bg_true).max())
    errs5.append(np.abs(xp.shirley_calculate(x, yn, 1e-6, 50, n_avg=10) - bg_true).max())
check('Shirley noisy, 10-pt end averaging beats 1-pt', np.mean(errs5) < np.mean(errs1),
      f'mean max err: 1pt {np.mean(errs1):.1f}, 10pt {np.mean(errs5):.1f} counts (step 100)')

# ---- Narrow-Shirley (paper eq 4-5)
Tw, sd = 4.0, 3.0
ns = xp.ns_peak_basis(x, F, Tw, sd)
# brute force: B(E) = int_0^inf P(E+T) S(T) dT on a 50x finer grid (BE: E+T in KE = E-T in BE)
xf = np.linspace(300, 270, 15001); Ff = 1000 * np.exp(-0.5 * ((xf - 285) / 1.0) ** 2)
bf = []
for E in x:
    T = E - xf                       # loss distance from E towards lower BE
    m = T >= 0
    bf.append(np.trapezoid(Ff[m] * xp.ns_kernel(T[m], Tw, sd), -xf[m]) if hasattr(np, 'trapezoid') else np.trapz(Ff[m] * xp.ns_kernel(T[m], Tw, sd), -xf[m]))
bf = np.array(bf)
check('NS = brute-force eq 4', np.abs(ns - bf).max() / bf.max() < 2e-3, f'rel err {np.abs(ns - bf).max() / bf.max():.1e}')
check('NS -> Shirley for Tw -> inf', np.abs(xp.ns_peak_basis(x, F, 1e9, sd) - A).max() / A.max() < 1e-9)
near = x <= 285 + Tw - 3.5        # whole peak (±3.5 sigma) lies within Tw of these points
check('NS identical to Shirley near the peak (within Tw)', np.abs(ns[near] - A[near]).max() / A.max() < 1e-3,
      f'max rel diff {np.abs(ns[near] - A[near]).max() / A.max():.1e}')
far = np.interp(285 + Tw + 4 * sd, x[::-1], ns[::-1]) / ns.max()
check('NS decays to ~0 beyond Tw + 4 sigma_d', far < 1e-3, f'{far:.1e} of max')
xr = x + np.r_[0, rng.uniform(-1e-3, 1e-3, len(x) - 2), 0]
ns_n = xp.ns_peak_basis(xr, 1000 * np.exp(-0.5 * ((xr - 285) / 1.0) ** 2), Tw, sd)
check('NS non-uniform grid ~ uniform', np.abs(ns_n - ns).max() / ns.max() < 5e-3, f'{np.abs(ns_n - ns).max() / ns.max():.1e}')
nk = xp.ns_peak_basis(xke, F, Tw, sd, loss_first=xp.loss_side_first(xke, 'ke'))
check('NS on KE axis identical', np.abs(nk - ns).max() < 1e-9)

# ---- Tougaard: self-consistent spectrum J = F + B K J
C, B = 1643.0, 2866.0
dx = 0.1
T = x[:, None] - x[None, :]
K = np.where(T > 0, T / (C + T ** 2) ** 2, 0) * dx
J = np.linalg.solve(np.eye(len(x)) - B * K, F)
yt = J + 20
t = time.time()
bt, Bf = xp.tougaard_calculate(x, yt, 100.0, C, 1.0, 0.0)
check('Tougaard universal: B recovered from wrong start', abs(Bf - B) / B < 1e-6, f'B={Bf:.2f} ({(time.time()-t)*1e3:.1f} ms)')
check('Tougaard universal: background exact', np.abs(bt - (J - F + 20)).max() < 1e-6)
bk, Bk = xp.tougaard_calculate(xke, yt, 100.0, C, 1.0, 0.0, loss_first=xp.loss_side_first(xke, 'ke'))
check('Tougaard on KE axis gives same B', abs(Bk - B) / B < 1e-6)
# non-uniform grid path vs uniform path
S_u = xp.tougaard_convolve(x, F, C, 1, 0)
xr = x + np.r_[0, rng.uniform(-1e-3, 1e-3, len(x) - 2), 0]
S_n = xp.tougaard_convolve(xr, F, C, 1, 0)
check('Tougaard non-uniform grid ~ uniform', np.abs(S_n - S_u).max() / S_u.max() < 0.02,
      f'rel diff {np.abs(S_n - S_u).max() / S_u.max():.3%}')
# three-parameter kernel
C3, D3 = 551.0, 436.0
K3 = np.where(T > 0, T / ((C3 - T ** 2) ** 2 + D3 * T ** 2), 0) * dx
J3 = np.linalg.solve(np.eye(len(x)) - 300 * K3, F)
bt3, B3 = xp.tougaard_calculate(x, J3, 1.0, C3, -1.0, D3)
check("Tougaard 3-parameter (C'=-1)", abs(B3 - 300) / 300 < 1e-6, f'B={B3:.3f}')

# speed on a large region
xl = np.linspace(400, 200, 4001)
yl = 1000 * np.exp(-0.5 * ((xl - 300) / 1.5) ** 2) + 100
t = time.time(); xp.tougaard_calculate(xl, yl); tt = time.time() - t
t = time.time(); xp.shirley_calculate(xl, yl, 1e-6, 50, 5); ts = time.time() - t
check('Speed, 4001 points', tt < 1 and ts < 1, f'Tougaard {tt*1e3:.0f} ms, Shirley {ts*1e3:.0f} ms')

# ---- descriptors
g = 10 * np.exp(-0.5 * ((x - 285) / 0.7) ** 2)
check('numeric FWHM of Gaussian', abs(xp.numeric_fwhm(x, g) - 2.35482 * 0.7) < 2e-3,
      f'{xp.numeric_fwhm(x, g):.4f} vs {2.35482*0.7:.4f}')
check('area of Gaussian', abs(xp.area(x, g) - 10 * 0.7 * np.sqrt(2 * np.pi)) < 1e-6)


# ---- Fermi-Dirac (x) Gaussian
from scipy.special import erfc
xb = np.linspace(1.5, -1.0, 251)
sg = 0.3 / 2.35482
st = xp.fermi_dirac_conv(xb, 1000, 0.05, 1e-6, -1.0, 0.3)
check('FD (x) Gaussian: kT -> 0 equals erfc step', np.abs(st - 1000 * 0.5 * erfc(-(xb - 0.05) / (np.sqrt(2) * sg))).max() < 2,
      '(max err < 0.2 % of amplitude)')
check('FD (x) Gaussian: gw = 0 is the plain FD', np.array_equal(xp.fermi_dirac_conv(xb, 1, 0, 0.1, -1, 0), xp.fermi_dirac(xb, 1, 0, 0.1, -1)))
check('FD side: plateau at positive BE by default', xp.fermi_dirac(1.0, 1, 0, 0.05, xp.fermi_q(True, 1)) > 0.99 and
      xp.fermi_dirac(1.0, 1, 0, 0.05, xp.fermi_q(False, 1)) < 0.01)

w1, d1 = xp.edge_widths(0.02585, 0)
check('edge width, bare FD: 10-90 % = 4.394 kT, dI/dE FWHM = 3.525 kT', abs(w1 / 0.02585 - 4.3944) < 2e-3 and abs(d1 / 0.02585 - 3.5255) < 2e-3)
w2, d2 = xp.edge_widths(1e-6, 0.3)
check('edge width, Gaussian step: 10-90 % = 1.088 gw, dI/dE FWHM = gw', abs(w2 / 0.3 - 1.0883) < 3e-3 and abs(d2 / 0.3 - 1) < 3e-3)
rng2 = np.random.default_rng(7)
ab = np.array([xp.abbe_test(rng2.normal(size=300))[0] for _ in range(2000)])
check('Abbe on white noise: 1 +- predicted sigma', abs(ab.mean() - 1) < 0.01 and abs(ab.std() / xp.abbe_test(np.ones(300) + rng2.normal(size=300))[1] - 1) < 0.1,
      f'mean {ab.mean():.3f}, std {ab.std():.4f}')
check('Abbe on a smooth misfit << 1', xp.abbe_test(np.sin(np.linspace(0, 3, 300)) + 0.05 * rng2.normal(size=300))[2] < -10)

from lmfit.models import StepModel
es = np.linspace(280, 300, 401)
for form in ('arctan', 'erf'):
    sm = StepModel(form=form)
    ref = sm.eval(sm.make_params(amplitude=500, center=290, sigma=0.8), x=es)
    check(f'{form} step: side +1 identical to lmfit StepModel', np.abs(xp.step_edge(es, 500, 290, 0.8, form, 1) - ref).max() < 1e-9)
    check(f'{form} step: side -1 rises towards lower energy', xp.step_edge(280, 1, 290, 0.8, form, -1) > 0.95 and xp.step_edge(300, 1, 290, 0.8, form, -1) < 0.05)

print('\nALL PASSED' if ok_all else '\nSOME TESTS FAILED')
