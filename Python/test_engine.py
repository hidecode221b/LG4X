"""Self-test of the LG4X engine (since 1.00) against synthetic spectra with known answers.
Run:  python test_engine.py   (no GUI needed)"""
import numpy as np
import xpspy as xp
from lg4x import engine
from lg4x.model import Background, FitSpec, P, Peak, Spectrum

ok_all = True


def check(name, cond, detail=''):
    global ok_all
    ok_all &= bool(cond)
    print(f"[{'PASS' if cond else 'FAIL'}] {name} {detail}")


def within(v, e, truth, k=4.0):
    return e is not None and abs(v - truth) < k * e


rng = np.random.default_rng(0)
S = engine.S2F

# ---- 1. two Gaussian peaks on a Shirley background, raw counts
x = np.round(np.linspace(295, 278, 341), 3)
s = 1.2 / S
F = 3000 * np.exp(-0.5 * ((x - 284.8) / s) ** 2) + 1000 * np.exp(-0.5 * ((x - 286.4) / s) ** 2)
A = xp.cumint_from_noloss(x, F, True)
truth_bg = 200 + 150 * A / A[0]
y = rng.poisson(F + truth_bg).astype(float)
spec = FitSpec(background=Background('active_shirley'),
               peaks=[Peak(label='C-C', shape='gauss', center=P(285.0), fwhm=P(1.5), area=P(2000)),
                      Peak(label='C-O', shape='gauss', center=P(286.2), fwhm=P(1.5), area=P(500))])
sp = Spectrum('C 1s', x, y, spec=spec)
r = engine.run(sp)
p1, p2 = r.peaks
check('active Shirley: weighting detected as Poisson, reduced chi-square ~ 1', r.stats['weighting'] == 'poisson' and 0.8 < r.stats['redchi'] < 1.25,
      f"redchi {r.stats['redchi']:.2f}")
check('centres within 4 sigma of truth', within(p1.center, p1.center_err, 284.8) and within(p2.center, p2.center_err, 286.4),
      f'{p1.center:.3f}±{p1.center_err:.3f}, {p2.center:.3f}±{p2.center_err:.3f}')
check('FWHM within 4 sigma of 1.2', within(p1.fwhm, p1.fwhm_err, 1.2) and within(p2.fwhm, p2.fwhm_err, 1.2),
      f'{p1.fwhm:.3f}±{p1.fwhm_err:.3f}, {p2.fwhm:.3f}±{p2.fwhm_err:.3f}')
check('area % within 4 sigma of 75 / 25', within(p1.percent, p1.percent_err, 75.0) and within(p2.percent, p2.percent_err, 25.0),
      f'{p1.percent:.2f}±{p1.percent_err:.2f}')
check('Abbe criterion consistent with noise', abs(r.stats['abbe_z']) < 3, f"A {r.stats['abbe']:.3f}, z {r.stats['abbe_z']:+.1f}")
check('fitted values written back to the specification', abs(r.spec.peaks[0].center.value - p1.center) < 1e-9 and
      abs(r.spec.peaks[0].fwhm.value - p1.fwhm) < 2e-3 and r.spec.peaks[0].fwhm.stderr is not None)

# ---- 2. preview does not optimise
pv = engine.run(sp, fit=False)
check('preview keeps the start values and gives no errors', not pv.fitted and abs(pv.peaks[0].center - 285.0) < 1e-12 and
      pv.peaks[0].center_err is None and pv.band is None)

# ---- 3. static Shirley and linear give the same peaks within errors on this spectrum's net signal
r_s = engine.run(sp, FitSpec(background=Background('shirley'), peaks=[pk for pk in spec.copy().peaks]))
check('static Shirley: area % close to 75', abs(r_s.peaks[0].percent - 75) < 1.5, f'{r_s.peaks[0].percent:.2f}')

# ---- 4. spin-orbit doublet links (shift, area ratio, width), different shapes
xd = np.round(np.linspace(380, 362, 361), 3)
g = lambda c, a, f: a / (f / S * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((xd - c) / (f / S)) ** 2)
yd = rng.poisson(g(368.2, 6000, 0.9) + g(374.2, 4000, 0.9) + 150).astype(float)
a = Peak(label='Ag 3d5/2', shape='gauss', center=P(368.0), fwhm=P(1.2), area=P(3000))
b = Peak(label='Ag 3d3/2', shape='gl', mix=P(0.0, vary=False), link_to=a.uid, link_area=2 / 3, link_shift=6.0, link_width=1.0,
         center=P(374.0), fwhm=P(1.2), area=P(2000))
rd = engine.run(Spectrum('Ag 3d', xd, yd, spec=FitSpec(background=Background('none'), peaks=[a, b])))
q1, q2 = rd.peaks
check('doublet: shift exactly 6 eV, area ratio 2/3, equal FWHM across shapes',
      abs(q2.center - q1.center - 6.0) < 1e-9 and abs(q2.area / q1.area - 2 / 3) < 2e-3 and abs(q2.fwhm / q1.fwhm - 1) < 2e-3,
      f'ratio {q2.area / q1.area:.4f}, widths {q1.fwhm:.3f}/{q2.fwhm:.3f}')
check('doublet: linked peak has propagated errors', q2.center_err is not None and q2.area_err is not None)
check('doublet: centre and FWHM recovered', within(q1.center, q1.center_err, 368.2) and within(q1.fwhm, q1.fwhm_err, 0.9),
      f'{q1.center:.3f}±{q1.center_err:.3f}, FWHM {q1.fwhm:.3f}±{q1.fwhm_err:.3f}')
c1 = Peak(link_to='nope', link_shift=1.0)
c2 = Peak(center=P(370.0))
c2.link_to, c2.link_shift = c1.uid, 1.0
c1.link_to = c2.uid
rc = engine.run(Spectrum('x', xd, yd, spec=FitSpec(background=Background('none'), peaks=[c1, c2])), fit=False)
check('circular links are refused, not crashed', len(rc.stats.get('links_dropped', [])) >= 1)

# ---- 5. narrow-Shirley + extrinsic Tougaard on a wide range
xw = np.round(np.linspace(340, 280, 301), 3)
P1 = 3000 / (0.6 * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((xw - 290) / 0.6) ** 2)
G2 = 600 / (5 * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((xw - 312) / 5) ** 2)
Fint = P1 + 0.02 * xp.ns_peak_basis(xw, P1, 8.0, 6.0) + G2
T = xw[:, None] - xw[None, :]
K = np.where(T > 0, T / (1643 + T ** 2) ** 2, 0) * 0.2
J = np.linalg.solve(np.eye(len(xw)) - 2000 * K, Fint)
yw = np.random.default_rng(3).poisson(J + 100).astype(float)
ns = FitSpec(background=Background('narrow_shirley'),
             peaks=[Peak(label='main', shape='gauss', center=P(290.2), fwhm=P(1.9), area=P(2000)),
                    Peak(label='intrinsic', shape='gauss', role='feature', center=P(310), fwhm=P(9), area=P(300))])
rn = engine.run(Spectrum('wide', xw, yw, spec=ns))
pp = rn.params
check('narrow-Shirley: s, Tw, sigma_d, B recovered', abs(pp['s'][0] - 0.02) < 0.004 and abs(pp['Tw'][0] - 8) < 3 and
      abs(pp['sd'][0] - 6) < 4 and abs(pp['B'][0] - 2000) < 200,
      f"s {pp['s'][0]:.4f}, Tw {pp['Tw'][0]:.1f}, sd {pp['sd'][0]:.1f}, B {pp['B'][0]:.0f}")
check('narrow-Shirley: photopeak area within 4 sigma of 3000', within(rn.peaks[0].area, rn.peaks[0].area_err, 3000),
      f'{rn.peaks[0].area:.0f}±{rn.peaks[0].area_err:.0f}')
check('feature peaks are excluded from area %', abs(rn.peaks[0].percent - 100.0) < 1e-9 and np.isnan(rn.peaks[1].percent))
check('extrinsic part returned separately', rn.bg_extrinsic is not None and rn.stats['intrinsic_ratio'] > 5)

# ---- 6. Fermi edge with Gaussian broadening, no peaks
be = np.round(np.linspace(1.5, -1.0, 251), 4)
yf = np.random.default_rng(4).poisson(xp.fermi_dirac_conv(be, 1000, 0.0, 0.02585, -1.0, 0.35) + 50).astype(float)
rf = engine.run(Spectrum('edge', be, yf, spec=FitSpec(background=Background('fermi'))))
st = rf.stats
check('Fermi edge: E_F ~ 0 and gw ~ 0.35 with kT held at 300 K', abs(st['ef']) < 0.01 and abs(st['gw'] - 0.35) < 0.03 and
      abs(st['kt'] - 0.02585) < 1e-9, f"E_F {st['ef']:+.4f}, gw {st['gw']:.3f}, 10-90 % {st['edge_1090']:.3f} eV")

# ---- 7. straight-line background on a sloping baseline
xl = np.round(np.linspace(110, 95, 301), 3)
yl = np.random.default_rng(5).poisson(2000 * np.exp(-0.5 * ((xl - 102) / 0.7) ** 2) + 400 + 20 * (xl - 95)).astype(float)
rl = engine.run(Spectrum('Si 2p', xl, yl, spec=FitSpec(background=Background('linear'),
                peaks=[Peak(shape='gauss', center=P(101.5), fwhm=P(2.0), area=P(2000))])))
check('linear background: end values and peak recovered', abs(rl.params['y_a'][0] - 700) < 15 and abs(rl.params['y_b'][0] - 400) < 15
      and within(rl.peaks[0].center, rl.peaks[0].center_err, 102.0), f"ends {rl.params['y_a'][0]:.0f}/{rl.params['y_b'][0]:.0f}")

# ---- 8. Doniach tail points to high binding energy; height <-> area conversion
pk = Peak(shape='doniach', center=P(84.0), fwhm=P(0.8), asym=P(0.15))
xx = np.linspace(90, 80, 1001)
u = engine.unit_curve(pk, xx, True)
check('Doniach tail on the high binding-energy side', u[xx > 86].mean() > 3 * u[xx < 82].mean())
for shp in ('gl', 'gauss', 'lorentz', 'voigt', 'doniach', 'emg'):
    q = Peak(shape=shp, center=P(84.0), fwhm=P(1.0))
    q.area.value = engine.area_for_height(q, 500.0, xx, True)
    rr = engine.run(Spectrum('h', xx, np.zeros_like(xx), spec=FitSpec(background=Background('none'), peaks=[q])), fit=False)
    check(f'{shp}: area_for_height gives the requested height', abs(rr.peaks[0].height - 500) < 1.0, f'{rr.peaks[0].height:.1f}')

# ---- 9. errors are messages, not crashes
for bad, what in ((FitSpec(background=Background('shirley')), 'nothing to fit'),
                  (FitSpec(x0=285.0, x1=285.1, peaks=[Peak()]), 'too few points'),
                  (FitSpec(background=Background('shirley'), peaks=[Peak(center=P(285, vary=False), fwhm=P(1, vary=False),
                                                                        area=P(100, vary=False), mix=P(0.3, vary=False))]),
                   'everything held')):
    try:
        engine.run(sp, bad)
        check(f'clear message: {what}', False)
    except engine.FitError as e:
        check(f'clear message: {what}', len(str(e)) > 20, str(e)[:60])

# ---- 10. built-in examples: suggestion, fit, verdict, quantification against the known answers
from lg4x import assist, project, quant
ex = project.examples()
check('examples: lines recognised, backgrounds recommended',
      [e.spec.line for e in ex[:4]] == ['C 1s', 'O 1s', 'Ag 3d', ''] and [e.spec.background.kind for e in ex[:4]] ==
      ['active_shirley', 'active_shirley', 'active_shirley', 'fermi'], str([(e.spec.line, e.spec.background.kind) for e in ex]))
for e, npk in zip(ex[:3], (3, 2, 2)):
    e.spec.peaks = assist.suggest_peaks(e)
    e.result = engine.run(e)
    e.spec = e.result.spec
    truth = e.meta['truth']
    grade = assist.diagnose(e.result, e)[0]
    okpos = len(e.result.peaks) == npk and all(abs(p.center - t[1]) < 0.05 and abs(p.fwhm - t[3]) < 0.06
                                               for p, t in zip(e.result.peaks, truth))
    check(f'{e.name}: {npk} peaks suggested, positions and widths recovered, verdict good', okpos and grade == 'good',
          ', '.join(f'{p.center:.2f}/{p.fwhm:.2f}' for p in e.result.peaks) + f' -> {grade}')
check('shared Gaussian-Lorentzian mix recovered (truth 0.25)', abs(ex[0].result.params['p1_fraction'][0] - 0.25) < 0.05 and
      ex[0].result.params['p2_fraction'][3] == 'p1_fraction', f"{ex[0].result.params['p1_fraction'][0]:.3f}")
rows = quant.quantify(ex[:2])
check('quantification of PET: C 71.4 / O 28.6 at.%', abs(rows[0].percent - 71.43) < 0.6 and rows[0].percent_err is not None,
      f'C {rows[0].percent:.2f} ± {rows[0].percent_err:.2f}, O {rows[1].percent:.2f} ± {rows[1].percent_err:.2f}')
under = ex[0].spec.copy()
under.peaks = under.peaks[:2]
r2 = engine.run(ex[0], under)
sug = assist.suggest_next_peak(ex[0], r2)
check('assistant: missing third peak found and justified by BIC', sug is not None and sug['accept'] and
      abs(sug['result'].peaks[-1].center - 288.8) < 0.1, sug['verdict'][:70] if sug else 'none')
again = assist.suggest_next_peak(ex[0], ex[0].result)
check('assistant: no extra peak proposed for the complete model', again is None or not again['accept'])
ex[3].result = engine.run(ex[3])
check('Fermi example: E_F and resolution', abs(ex[3].result.stats['ef']) < 0.01 and abs(ex[3].result.stats['gw'] - 0.30) < 0.03)

# ---- 11. doublet-aware suggestion: two Ti 2p states, the 2p1/2 lines broader and partly hidden
from lmfit.lineshapes import pvoigt
from lg4x import library
xt = np.round(np.linspace(472, 452, 401), 3)
def dbl(c, a, w):
    return pvoigt(xt, a, c, w / 2, 0.2) + pvoigt(xt, a * 0.5, c + 5.7, 1.6 * w / 2, 0.2)
Ft = dbl(454.0, 3000, 1.0) + dbl(458.7, 6000, 1.1)
At = xp.cumint_from_noloss(xt, Ft, True)
st = Spectrum('Ti 2p', xt, np.random.default_rng(8).poisson(Ft + 300 + 0.06 * Ft.max() * At / At[0]).astype(float))
project.prepare(st)
st.spec.peaks = assist.suggest_peaks(st)
mains = [p for p in st.spec.peaks if p.link_to is None]
parts = [p for p in st.spec.peaks if p.link_to]
check('doublet line recognised and pairs built', st.spec.line == 'Ti 2p' and len(mains) == 2 and len(parts) == 2 and
      all(abs(p.link_shift.value - 5.7) < 1e-9 and abs(p.link_area.value - 0.5) < 1e-9 for p in parts),
      str([(round(p.center.value, 1), 'partner' if p.link_to else 'main') for p in st.spec.peaks]))
check('2p1/2 width left free for a 3d transition metal, linked for Ag 3d',
      all(p.link_width is None for p in parts) and library.partner_width_linked(library.line('Ag 3d')))
rt = engine.run(st)
gt = assist.diagnose(rt, st)[0]
check('doublet model fits: states at 454.0 and 458.7, broader partners', gt == 'good' and
      abs(rt.peaks[0].center - 454.0) < 0.05 and abs(rt.peaks[2].center - 458.7) < 0.05 and
      rt.peaks[1].fwhm > 1.3 * rt.peaks[0].fwhm, f'{gt}; widths {rt.peaks[0].fwhm:.2f}/{rt.peaks[1].fwhm:.2f}')

# ---- 12. survey labelling: charged TiO2-like sample (C, O, Ti with Auger groups), +3.5 eV shift
xs = np.arange(1200.0, -0.5, -1.0)
def pkk(c, h, w=3.0):
    return h * np.exp(-0.5 * ((xs - (c + 3.5)) / (w / 2.355)) ** 2)
ys = (800 + 6 * (xs / 100) ** 2 + pkk(284.8, 2500) + pkk(530.0, 14000) + pkk(458.7, 9000) + pkk(464.4, 4500)
      + pkk(565.0, 2500, 5) + pkk(37.5, 1500, 4) + pkk(62.0, 600, 4) + pkk(1486.6 - 503, 3000, 14) + pkk(1486.6 - 418, 2500, 14)
      + pkk(458.7 + 25, 500, 10))
sv = Spectrum('survey', xs, np.random.default_rng(9).poisson(ys).astype(float), hv=1486.6)
labels, shift = assist.identify_survey(sv)
names = {n for _, _, n in labels}
check('survey: overall shift found', assist.is_survey(sv) and abs(shift - 3.5) <= 0.5, f'{shift:+.2f} eV (true +3.5)')
check('survey: C, O, Ti lines and both Auger groups labelled', {'C 1s', 'O 1s', 'Ti 2p', 'Ti 2s', 'Ti 3p', 'O KLL (Auger)',
      'Ti LMM (Auger)'} <= names, str(sorted(names)))
check('survey: no element invented for the loss feature or weak peaks',
      {n.split()[0] for n in names} == {'C', 'O', 'Ti'}, str(sorted({n.split()[0] for n in names})))

# ======================================================================================================
# version 1.01: limits, variable links, spline baseline, NEXAFS steps, onsets, kinetic-energy data
# ======================================================================================================
from lg4x.model import Rule, SplineNode
from lg4x.engine import limits


def two_peaks(c1=285.0, c2=286.2, w=1.5):
    return [Peak(label='a', shape='gauss', center=P(c1), fwhm=P(w), area=P(2000)),
            Peak(label='b', shape='gauss', center=P(c2), fwhm=P(w), area=P(500))]


# ---- 13. limits: general rule and local setting, range and deviation
check('limits.bounds: local beats rule; delta and relative delta; natural bounds intersect',
      limits.bounds(P(1.0), Rule('range', 0.5, 2.0), (0.1, 1.5)) == (True, 0.5, 1.5) and
      limits.bounds(P(285.0), Rule('delta', delta=0.3)) == (True, 284.7, 285.3) and
      limits.bounds(P(200.0), Rule('delta', delta=0.1, relative=True)) == (True, 180.0, 220.0) and
      limits.bounds(P(1.0, vary=False), Rule('free'))[0] is False and
      limits.bounds(P(1.0, min=0.9, max=1.1), Rule('hold')) == (True, 0.9, 1.1))
sl = FitSpec(background=Background('active_shirley'), peaks=two_peaks(285.3, 286.2))
sl.rules['center'] = Rule('delta', delta=0.2)             # true centres 284.8 / 286.4: peak a cannot get there
rlim = engine.run(Spectrum('C 1s', x, y, spec=sl))
check('general rule "position ±0.2 eV" is enforced', abs(rlim.peaks[0].center - 285.1) < 1e-6 and
      abs(rlim.peaks[1].center - 286.4) < 0.01 and 'p1_center' in rlim.stats.get('fixed_at_bound', []),
      f'{rlim.peaks[0].center:.3f} (limit 285.1), {rlim.peaks[1].center:.3f}')
sl2 = FitSpec(background=Background('active_shirley'), peaks=two_peaks(285.3, 286.2))
sl2.rules['center'] = Rule('delta', delta=0.2)
sl2.peaks[0].center.set_mode('free')                      # local setting overrides the rule
sl2.peaks[1].fwhm.set_mode('range', 1.3, 1.6)             # true width 1.2 lies outside
r2l = engine.run(Spectrum('C 1s', x, y, spec=sl2))
check('local "free" overrides the rule; local range holds the width at 1.3', abs(r2l.peaks[0].center - 284.8) < 0.02 and
      abs(r2l.peaks[1].fwhm - 1.3) < 2e-3, f'{r2l.peaks[0].center:.3f}, width {r2l.peaks[1].fwhm:.3f}')
sl3 = FitSpec(background=Background('active_shirley'), peaks=two_peaks())
sl3.rules['fwhm'] = Rule('range', 1.0, 1.4)
sl3.rules['area'] = Rule('delta', delta=3.0, relative=True)
r3l = engine.run(Spectrum('C 1s', x, y, spec=sl3))
check('limits that contain the answer do not change it', abs(r3l.peaks[0].percent - p1.percent) < 0.05 and
      not r3l.stats.get('fixed_at_bound'), f'{r3l.peaks[0].percent:.2f} vs {p1.percent:.2f}')

# ---- 14. doublet links that may vary: true splitting 6.2 eV, nominal 6.0 eV
yd2 = np.random.default_rng(12).poisson(g(368.2, 6000, 0.9) + g(374.4, 4000, 0.9) + 150).astype(float)
def doublet(split_limit=None):
    a_ = Peak(label='5/2', shape='gauss', center=P(368.0), fwhm=P(1.2), area=P(3000))
    b_ = Peak(label='3/2', shape='gauss', link_to=a_.uid, link_area=2 / 3, link_shift=6.0, link_width=1.0,
              center=P(374.0), fwhm=P(1.2), area=P(2000))
    if split_limit:
        b_.link_shift.set_mode(*split_limit)
    return FitSpec(background=Background('none'), peaks=[a_, b_])
r_held = engine.run(Spectrum('Ag', xd, yd2, spec=doublet()))
r_free = engine.run(Spectrum('Ag', xd, yd2, spec=doublet(('delta', None, None, 0.4))))
r_tight = engine.run(Spectrum('Ag', xd, yd2, spec=doublet(('range', 5.9, 6.1))))
split = r_free.params['p2_split']
check('link held by default: splitting exactly 6.0, fit visibly worse', abs(r_held.params['p2_split'][0] - 6.0) < 1e-12 and
      r_held.stats['redchi'] > 3 * r_free.stats['redchi'], f"redchi {r_held.stats['redchi']:.1f} vs {r_free.stats['redchi']:.2f}")
check('link allowed ±0.4 eV: splitting 6.2 found with an error', abs(split[0] - 6.2) < 4 * split[1] and split[1] < 0.02 and
      abs(r_free.spec.peaks[1].link_shift.value - split[0]) < 1e-12, f'{split[0]:.4f} ± {split[1]:.4f}')
check('link range 5.9–6.1: splitting stops at 6.1', abs(r_tight.params['p2_split'][0] - 6.1) < 1e-6)
gen = doublet()
gen.rules['split'] = Rule('delta', delta=0.4)
gen.rules['ratio'] = Rule('delta', delta=0.2, relative=True)
r_gen = engine.run(Spectrum('Ag', xd, yd2, spec=gen))
check('general rules for links: splitting and area ratio both fitted', abs(r_gen.params['p2_split'][0] - 6.2) < 0.02 and
      r_gen.params['p2_aratio'][2] and abs(r_gen.params['p2_aratio'][0] - 2 / 3) < 0.03,
      f"split {r_gen.params['p2_split'][0]:.3f}, ratio {r_gen.params['p2_aratio'][0]:.3f}")

# ---- 15. spline baseline: a broad Auger-like hump under two peaks
xa = np.round(np.linspace(300, 270, 301), 3)
Fa = 3000 * np.exp(-0.5 * ((xa - 284.8) / 0.55) ** 2) + 1200 * np.exp(-0.5 * ((xa - 287.0) / 0.55) ** 2)
hump = 400 * np.exp(-0.5 * ((xa - 291.0) / 6.0) ** 2) + 300 + 6 * (xa - 270)
ya = np.random.default_rng(21).poisson(Fa + hump).astype(float)
pk_a = lambda: [Peak(shape='gauss', center=P(284.9), fwhm=P(1.4), area=P(3000)),
                Peak(shape='gauss', center=P(286.9), fwhm=P(1.4), area=P(1000))]
plain = engine.run(Spectrum('s', xa, ya, spec=FitSpec(background=Background('linear'), peaks=pk_a())))
bgs = Background('linear', spline=True, nodes=[SplineNode(v) for v in (300.0, 295.0, 291.0, 281.0, 275.0, 270.0)])
spl = engine.run(Spectrum('s', xa, ya, spec=FitSpec(background=bgs, peaks=pk_a())))
true_a = [3000 * 0.55 * np.sqrt(2 * np.pi), 1200 * 0.55 * np.sqrt(2 * np.pi)]
check('spline baseline: reduced chi-square near 1 where a straight line fails', spl.stats['redchi'] < 1.3 < 3 < plain.stats['redchi'],
      f"{spl.stats['redchi']:.2f} vs {plain.stats['redchi']:.1f}")
check('spline baseline: peak areas recovered within 4 sigma', all(within(p.area, p.area_err, t) for p, t in zip(spl.peaks, true_a)),
      ', '.join(f'{p.area:.0f}±{p.area_err:.0f} ({t:.0f})' for p, t in zip(spl.peaks, true_a)))
check('spline baseline: base level held, heights written back with errors', set(spl.stats['baseline_held']) == {'y_a', 'y_b'} and
      spl.stats['spline_nodes'] == 6 and all(n.stderr is not None for n in spl.spec.background.nodes))
manual = Background('linear', spline=True, spline_fit=False, nodes=[SplineNode(300.0, 0.0), SplineNode(291.0, 150.0), SplineNode(270.0, 0.0)])
rm = engine.run(Spectrum('s', xa, ya, spec=FitSpec(background=manual, peaks=pk_a())))
check('spline placed by hand: heights not fitted, base level fitted', abs(rm.params['sp1'][0] - 150.0) < 1e-12 and not rm.params['sp1'][2]
      and rm.params['y_a'][2])
from lg4x.engine.backgrounds import spline_basis
Bm = spline_basis(np.linspace(0, 10, 101), [2.0, 5.0, 8.0])
check('spline basis: passes through the nodes, constant beyond them', np.allclose(Bm[[20, 50, 80]], np.eye(3), atol=1e-12) and
      np.allclose(Bm[0], Bm[20]) and np.allclose(Bm[-1], Bm[80]) and np.allclose(Bm.sum(1), 1.0))

# ---- 16. NEXAFS: error-function and arctangent steps under two resonances, photon-energy axis
xn = np.round(np.linspace(280, 310, 301), 3)
res = 1.0 * np.exp(-0.5 * ((xn - 285.2) / 0.35) ** 2) + 0.6 * np.exp(-0.5 * ((xn - 288.6) / 0.6) ** 2)
for form in ('erf', 'arctan'):
    yn = res + xp.step_edge(xn, 0.5, 290.5, 0.8, form, 1) + 0.05 + np.random.default_rng(31).normal(0, 0.004, len(xn))
    spn = Spectrum('NEXAFS', xn, yn, axis='PE', spec=FitSpec(background=Background(form), peaks=[
        Peak(shape='gauss', center=P(285.0), fwhm=P(1.0), area=P(1.0)), Peak(shape='gauss', center=P(288.8), fwhm=P(1.2), area=P(1.0))]))
    rn = engine.run(spn)
    pr = rn.params
    check(f'{form} step: position, width and height recovered under the resonances',
          abs(pr['pos'][0] - 290.5) < 0.05 and abs(pr['wid'][0] - 0.8) < 0.06 and abs(pr['amp'][0] - 0.5) < 0.01 and
          abs(rn.peaks[0].center - 285.2) < 0.01 and assist.diagnose(rn, spn)[0] == 'good',
          f"pos {pr['pos'][0]:.3f}, wid {pr['wid'][0]:.3f}, amp {pr['amp'][0]:.3f}")
check('photon-energy spectrum: step background recommended, not shown as binding energy',
      assist.recommend_background(spn)[0] == 'arctan' and not spn.is_be() and spn.shown_axis() == 'PE')
down = Spectrum('d', xn, xp.step_edge(xn, 0.5, 290.5, 0.8, 'erf', -1) + 0.05 + np.random.default_rng(3).normal(0, 0.004, len(xn)),
                axis='PE', spec=FitSpec(background=Background('erf', side=-1)))
rdn = engine.run(down)
check('step with side = -1 (rises towards lower energy), no peaks', abs(rdn.params['pos'][0] - 290.5) < 0.05 and rdn.params['amp'][0] > 0.45)

# ---- 17. valence-band maximum and cutoff by two-line crossing
xv = np.round(np.linspace(8, -2, 201), 3)
yv_true = 20 + np.clip(xv - 2.30, 0, None) * 400.0                      # flat baseline, linear edge from 2.30 eV
yv = np.random.default_rng(41).poisson(yv_true + 200 * np.clip(xv - 5.0, 0, None) ** 0 * 0).astype(float)
spv = Spectrum('VB', xv, yv, spec=FitSpec(background=Background('vbm')))
rv = engine.run(spv)
st = rv.stats
check('VBM: windows suggested, crossing at 2.30 eV within 4 sigma', within(st['onset'], st['onset_err'], 2.30) and st['onset_err'] < 0.06,
      f"{st['onset']:.4f} ± {st['onset_err']:.4f}; edge {rv.extra['onset']['windows']['edge']}, base {rv.extra['onset']['windows']['base']}")
check('VBM: verdict and windows written back', assist.diagnose(rv, spv)[0] == 'good' and
      all(k in rv.spec.background.params for k in ('edge_a', 'edge_b', 'base_a', 'base_b')))
mc = []
for seed in range(60):
    yy = np.random.default_rng(100 + seed).poisson(yv_true).astype(float)
    rr = engine.run(Spectrum('VB', xv, yy, spec=FitSpec(background=Background('vbm'))))
    mc.append((rr.stats['onset'], rr.stats['onset_err']))
mc = np.array(mc)
check('VBM: reported error matches the scatter of 60 noise realisations', 0.6 < mc[:, 0].std(ddof=1) / mc[:, 1].mean() < 1.5,
      f'scatter {mc[:, 0].std(ddof=1):.4f}, reported {mc[:, 1].mean():.4f}')
user = FitSpec(background=Background('vbm', params={'edge_a': P(3.0), 'edge_b': P(5.0), 'base_a': P(-1.5), 'base_b': P(1.5)}))
ru = engine.run(Spectrum('VB', xv, yv, spec=user))
check('VBM: user windows are used', ru.extra['onset']['windows'] == {'edge': (3.0, 5.0), 'base': (-1.5, 1.5)} and
      abs(ru.stats['onset'] - 2.30) < 0.05)
xc_ = np.round(np.linspace(18.0, 15.0, 151), 3)                         # He I cutoff at BE 16.90 eV -> work function 4.32 eV
yc = np.random.default_rng(43).poisson(30 + np.clip(16.90 - xc_, 0, None) * 5000.0).astype(float)
rc_ = engine.run(Spectrum('SECO', xc_, yc, hv=21.22, spec=FitSpec(background=Background('cutoff'))))
check('cutoff: crossing at 16.90 eV and work function hv - cutoff = 4.32 eV', abs(rc_.stats['onset'] - 16.90) < 0.01 and
      abs(rc_.stats['work_function'] - 4.32) < 0.01, f"{rc_.stats['onset']:.4f}, WF {rc_.stats['work_function']:.4f}")
try:
    engine.run(Spectrum('VB', xv, yv, spec=FitSpec(background=Background('vbm', params={
        'edge_a': P(3.0), 'edge_b': P(3.01), 'base_a': P(-1.5), 'base_b': P(1.5)}))))
    check('onset: too narrow a window is explained', False)
except engine.FitError as e:
    check('onset: too narrow a window is explained', 'at least 4' in str(e))

# ---- 18. kinetic-energy data with a photon energy (synchrotron)
ke = 650.0 - x - 4.3                                   # the C 1s example measured in kinetic energy, hv 650 eV, wf 4.3
sk = Spectrum('C 1s KE', ke, y, axis='KE', spec=FitSpec(background=Background('active_shirley'), peaks=two_peaks(650 - 285.0 - 4.3, 650 - 286.2 - 4.3)))
rk = engine.run(sk)
check('kinetic-energy axis without photon energy: fitted in kinetic energy', not sk.is_be() and
      abs(rk.peaks[0].center - (650 - 284.8 - 4.3)) < 0.01 and abs(rk.peaks[0].percent - p1.percent) < 0.1,
      f'{rk.peaks[0].center:.3f} eV KE')
sk.hv, sk.wf = 650.0, 4.3
sk.spec.peaks = two_peaks()
rb = engine.run(sk)
check('with hv and work function: shown and fitted in binding energy, same result', sk.is_be() and
      abs(sk.xc()[0] - x[0]) < 1e-9 and abs(rb.peaks[0].center - p1.center) < 1e-3 and abs(rb.peaks[0].percent - p1.percent) < 1e-3,
      f'{rb.peaks[0].center:.3f} eV BE')

# ---- 19. models survive a round trip, and version 1.00 project data still load
full = doublet(('delta', None, None, 0.4))
full.rules['fwhm'] = Rule('range', 0.5, 2.0)
full.background = Background('active_shirley', spline=True, nodes=[SplineNode(380.0, 1.0), SplineNode(362.0, -2.0)])
back = FitSpec.from_dict(full.to_dict())
check('specification round trip keeps rules, link limits and spline points', back.to_dict() == full.to_dict() and
      back.peaks[1].link_shift.mode == 'delta' and back.rules['fwhm'].mode == 'range' and back.background.nodes[1].h == -2.0)
old = {'x0': None, 'x1': None, 'shift': 0.0, 'line': 'Ag 3d', 'background': {'kind': 'none', 'avg': 5, 'extrinsic': None, 'params': {}, 'side': 1},
       'peaks': [{'uid': 'aaaa', 'center': {'value': 368.2, 'vary': True, 'min': None, 'max': None, 'stderr': None}},
                 {'uid': 'bbbb', 'link_to': 'aaaa', 'link_shift': 6.0, 'link_area': 0.667, 'link_width': None}],
       'options': {'method': 'leastsq', 'weighting': 'auto', 'multistart': True, 'share_shape': True, 'fix_at_bound': True, 'band': True}}
v10 = FitSpec.from_dict(old)
check('version 1.00 project data load: numeric links become exact links', v10.peaks[1].link_shift.value == 6.0 and
      v10.peaks[1].link_shift.mode == 'auto' and v10.rule('split').mode == 'hold' and v10.peaks[1].link_width is None)

# ======================================================================================================
# version 1.02: B-spline and polynomial curves, limits on background variables, full parameter record, Auger
# ======================================================================================================
from lg4x.engine.backgrounds import bspline_basis, bspline_knots, poly_basis
xg = np.linspace(0, 10, 201)
for deg in (1, 2, 3):
    Bb = bspline_basis(xg, [0.0, 2.0, 5.0, 8.0, 10.0], deg)
    check(f'B-spline basis degree {deg}: partition of unity, clamped at the ends, non-negative',
          np.allclose(Bb.sum(1), 1.0) and abs(Bb[0, 0] - 1) < 1e-12 and abs(Bb[-1, -1] - 1) < 1e-12 and Bb.min() > -1e-12)
kn, kk = bspline_knots([0.0, 5.0, 10.0], 3)
check('B-spline: degree is lowered when there are too few points', kk == 2 and len(kn) == 3 + kk + 1)
Pb = poly_basis(xg, 3)
check('polynomial basis: powers of u on [-1, 1]', Pb.shape == (201, 4) and np.allclose(Pb[:, 1], np.linspace(-1, 1, 201)) and
      np.allclose(Pb[:, 3], np.linspace(-1, 1, 201) ** 3))
for kind_, deg in (('bspline', 3), ('bspline', 2), ('poly', 3)):
    bgc = Background('linear', spline=True, spline_kind=kind_, spline_degree=deg,
                     nodes=[SplineNode(v) for v in (300.0, 295.0, 291.0, 286.0, 281.0, 275.0, 270.0)])
    rcv = engine.run(Spectrum('s', xa, ya, spec=FitSpec(background=bgc, peaks=pk_a())))
    okc = rcv.stats['redchi'] < 1.4 and all(within(p.area, p.area_err, t_, 5) for p, t_ in zip(rcv.peaks, true_a))
    check(f'{kind_} degree {deg} baseline: humped background described, peak areas recovered', okc and rcv.stats['curve'] == kind_,
          f"redchi {rcv.stats['redchi']:.2f}; " + ', '.join(f'{p.area:.0f}±{p.area_err:.0f}' for p in rcv.peaks))
check('polynomial: coefficients c0..c3 fitted and written back, no points needed', all(f'c{j}' in rcv.params for j in range(4)) and
      'c2' in rcv.spec.background.params and Background('linear', spline=True, spline_kind='poly').use_spline() and
      not Background('linear', spline=True, spline_kind='bspline').use_spline())
p1deg = engine.run(Spectrum('s', xa, ya, spec=FitSpec(background=Background('linear', spline=True, spline_kind='poly', spline_degree=1), peaks=pk_a())))
check('polynomial degree 1 has two coefficients and cannot follow the hump', 'c2' not in p1deg.params and p1deg.stats['redchi'] > 3)

# ---- limits on background variables (the narrow-Shirley control variables)
ns2 = FitSpec(background=Background('narrow_shirley', params={'Tw': P(8.0, vary=False), 'sd': P(5.0, min=5.5, max=7.0)}),
              peaks=[Peak(label='main', shape='gauss', center=P(290.2), fwhm=P(1.9), area=P(2000)),
                     Peak(label='intrinsic', shape='gauss', role='feature', center=P(310), fwhm=P(9), area=P(300))])
rn2 = engine.run(Spectrum('wide', xw, yw, spec=ns2))
check('narrow-Shirley: width held at the typed value, decay kept inside its limits',
      abs(rn2.params['Tw'][0] - 8.0) < 1e-12 and not rn2.params['Tw'][2] and 5.5 - 1e-9 <= rn2.params['sd'][0] <= 7.0 + 1e-9 and
      rn2.spec.background.params['sd'].min == 5.5, f"Tw {rn2.params['Tw'][0]}, sd {rn2.params['sd'][0]:.2f}")
check('background variables listed per kind', Background('narrow_shirley').variables() == ['s', 'Tw', 'sd', 'B', 'C', 'Cp', 'D', 'offset'] and
      Background('active_shirley').variables() == ['k', 'offset'] and Background('tougaard').variables() == ['B', 'C', 'Cp', 'D'] and
      Background('linear', spline=True, spline_kind='poly', spline_degree=2).variables() == ['y_a', 'y_b', 'c0', 'c1', 'c2'])

# ---- every variable is recorded with value, error, status, expression, bounds and start value
rec = r_free.params
check('parameter record: start value, bounds, expression', len(rec['p1_center']) == 7 and abs(rec['p1_center'][6] - 368.0) < 1e-9 and
      rec['p2_split'][4] is not None and abs(rec['p2_split'][4] - 5.6) < 1e-9 and abs(rec['p2_split'][5] - 6.4) < 1e-9 and
      'p1_center' in rec['p2_center'][3] and rec['p1_amplitude'][4] == 0.0 and rec['p1_amplitude'][5] is None,
      f"split bounds {rec['p2_split'][4]}..{rec['p2_split'][5]}, expr {rec['p2_center'][3]}")

# ---- Auger lines: where they must be, and which fall outside the scan
labels2, shift2 = assist.identify_survey(sv)
pos = dict(((el, t_), be_) for el, t_, be_ in assist.auger_positions(sv, ['C', 'N', 'O'], shift2))
check('Auger positions from hv: O KLL in the scan, C KLL beyond 1200 eV', abs(pos[('O', 'KLL')] - (1486.6 - 503 + shift2)) < 1e-9 and
      pos[('C', 'KLL')] > 1200 and ('C KLL', pos[('C', 'KLL')]) in assist.auger_outside(sv, labels2, shift2),
      f"C KLL at {pos[('C', 'KLL')]:.0f} eV, O KLL at {pos[('O', 'KLL')]:.0f} eV")
xs2 = np.arange(1300.0, -0.5, -1.0)                           # a scan that reaches the weak, broad C KLL group
def pk2(c, h, w=3.0):
    return h * np.exp(-0.5 * ((xs2 - c) / (w / 2.355)) ** 2)
ys2 = 800 + 6 * (xs2 / 100) ** 2 + pk2(284.8, 6000) + pk2(532.0, 9000) + pk2(1486.6 - 503, 2500, 14) + pk2(1486.6 - 263, 160, 22)
sv2 = Spectrum('survey', xs2, np.random.default_rng(19).poisson(ys2).astype(float), hv=1486.6)
names2 = {n for _, _, n in assist.identify_survey(sv2)[0]}
check('weak, broad C KLL group is found by the targeted Auger search', {'C 1s', 'O 1s', 'O KLL (Auger)', 'C KLL (Auger)'} <= names2,
      str(sorted(names2)))
check('no photon energy: no Auger positions', assist.auger_positions(Spectrum('s', xs2, ys2), ['C']) == [])

# ---- the fit record lets an independent program rebuild the fit (reproduce_fit.py uses numpy and scipy only)
import json as _json
import reproduce_fit
from lg4x import record as fit_record_module


def rebuilt_error(spectrum, spec):
    s2 = Spectrum(spectrum.name, spectrum.x, spectrum.y, axis=spectrum.axis, hv=spectrum.hv, wf=spectrum.wf, spec=spec)
    s2.result = engine.run(s2)
    rec = _json.loads(_json.dumps(fit_record_module.fit_record(s2)))        # through JSON, as a file would be
    return reproduce_fit.compare(rec), rec


cases = {
    'Gaussian-Lorentzian peaks, fitted Shirley': (ex[0], ex[0].spec.copy()),
    'static Shirley': (sp, FitSpec(background=Background('shirley'), peaks=two_peaks())),
    'static Tougaard': (Spectrum('wide', xw, yw), FitSpec(background=Background('tougaard'), peaks=[Peak(shape='gauss', center=P(290.2), fwhm=P(1.9), area=P(2000))])),
    'static Tougaard, B held, three-parameter kernel': (Spectrum('wide', xw, yw), FitSpec(background=Background('tougaard', params={
        'B': P(1500.0, vary=False), 'C': P(551.0, vary=False), 'Cp': P(-1.0, vary=False), 'D': P(436.0, vary=False)}),
        peaks=[Peak(shape='gauss', center=P(290.2), fwhm=P(1.9), area=P(2000))])),
    'narrow-Shirley + Tougaard part, feature peak': (Spectrum('wide', xw, yw), ns.copy()),
    'doublet with a fitted splitting, constant baseline': (Spectrum('Ag', xd, yd2), doublet(('delta', None, None, 0.4))),
    'straight line + natural spline': (Spectrum('s', xa, ya), FitSpec(background=bgs, peaks=pk_a())),
    'straight line + B-spline degree 3': (Spectrum('s', xa, ya), FitSpec(background=Background('linear', spline=True, spline_kind='bspline', nodes=[SplineNode(v) for v in (300.0, 295.0, 291.0, 286.0, 281.0, 275.0, 270.0)]), peaks=pk_a())),
    'fitted Shirley + polynomial degree 3': (Spectrum('s', xa, ya), FitSpec(background=Background('active_shirley', spline=True, spline_kind='poly'), peaks=pk_a())),
    'error-function step, photon-energy axis': (spn, spn.spec.copy()),
    'Fermi edge with Gaussian broadening': (ex[3], ex[3].spec.copy()),
    'Voigt, Lorentzian and Doniach peaks, kinetic-energy axis': (Spectrum('ke', ke, y, axis='KE'), FitSpec(background=Background('active_shirley'), peaks=[
        Peak(shape='voigt', center=P(650 - 284.8 - 4.3), fwhm=P(1.0), lfwhm=P(0.3), area=P(2500)),
        Peak(shape='doniach', center=P(650 - 286.4 - 4.3), fwhm=P(1.0), asym=P(0.05), area=P(800)),
        Peak(shape='lorentz', role='feature', center=P(650 - 290.0 - 4.3), fwhm=P(2.0), area=P(50))])),
}
for label, (spectrum, spec_) in cases.items():
    d, rec_ = rebuilt_error(spectrum, spec_)
    tol = 2e-5 if 'Fermi' in label else 1e-9          # the Fermi convolution is a numerical integral in both programs
    check(f'reproduced outside LG4X: {label}', d < tol, f'max difference {d:.1e} of the data range')
vars_ = {row['name']: row for row in rec_['variables']}
check('record: every variable has meaning, unit, value, start, status; tied ones their expression',
      all(k in vars_['p1_center'] for k in ('meaning', 'unit', 'value', 'error', 'start', 'status', 'expression', 'min', 'max')) and
      vars_['p1_center']['status'] == 'fitted' and vars_['p1_sigma']['unit'] == 'eV' and 'model' in rec_ and 'statistics' in rec_)
defs = dict(fit_record_module.definitions([ex[0]]))
check('definitions cover the shapes and backgrounds used', any('pseudo-Voigt' in k for k in defs) and
      any('Shirley, fitted' in k for k in defs) and 'Links' in defs and 'Weights and errors' in defs)

# ======================================================================================================
# version 1.03: defaults and settings of the narrow-Shirley and Tougaard backgrounds
# ======================================================================================================
from lg4x.model import BG_DEFAULTS, TOUGAARD_DEFAULTS
check('defaults: narrow-Shirley width 20 eV and decay 5 eV; Tougaard B 2866, C 1643, C\' 1, D 1',
      BG_DEFAULTS == {'B': 2866.0, 'C': 1643.0, 'Cp': 1.0, 'D': 1.0, 'Tw': 20.0, 'sd': 5.0} and
      Background('tougaard').tougaard_constants() == (1643.0, 1.0, 1.0))
start_ns = engine.run(Spectrum('wide', xw, yw, spec=ns.copy()), fit=False).params
check('a narrow-Shirley model starts from those values', start_ns['Tw'][0] == 20.0 and start_ns['sd'][0] == 5.0 and
      start_ns['B'][0] == 2866.0 and (start_ns['C'][0], start_ns['Cp'][0], start_ns['D'][0]) == (1643.0, 1.0, 1.0))
tg_auto = engine.run(Spectrum('wide', xw, yw, spec=FitSpec(background=Background('tougaard'), peaks=[Peak(shape='gauss', center=P(290.2), fwhm=P(1.9), area=P(2000))])))
tg_held = engine.run(Spectrum('wide', xw, yw, spec=FitSpec(background=Background('tougaard', params={'B': P(2866.0, vary=False)}),
                                                              peaks=[Peak(shape='gauss', center=P(290.2), fwhm=P(1.9), area=P(2000))])))
i_loss = int(np.argmax(xw))
check('Tougaard (universal): B matched to the end of the range by default, exactly 2866 when held',
      tg_auto.stats['tougaard_B_matched'] and abs(tg_auto.background[i_loss] - np.mean(yw[np.argsort(xw)][-5:])) < 1e-6 and
      not tg_held.stats['tougaard_B_matched'] and tg_held.params['B'][0] == 2866.0,
      f"matched B = {tg_auto.params['B'][0]:.1f}; held B = {tg_held.params['B'][0]:.0f}")
tg3 = engine.run(Spectrum('wide', xw, yw, spec=FitSpec(background=Background('tougaard', params={'C': P(551.0, vary=False), 'Cp': P(-1.0, vary=False), 'D': P(436.0, vary=False)}),
                                                         peaks=[Peak(shape='gauss', center=P(290.2), fwhm=P(1.9), area=P(2000))])))
check('Tougaard constants set by the user are used and recorded', tg3.stats['tougaard_kernel'] == {'C': 551.0, 'Cp': -1.0, 'D': 436.0} and
      np.max(np.abs(tg3.background - tg_auto.background)) > 1.0 and tg3.params['Cp'][0] == -1.0)
d0 = xp.tougaard_kernel(np.array([5.0, 20.0, 60.0]), 1643.0, 1.0, 0.0)
d1 = xp.tougaard_kernel(np.array([5.0, 20.0, 60.0]), 1643.0, 1.0, 1.0)
check('D = 1 instead of 0 changes the universal kernel by less than 0.02 %', np.max(np.abs(d1 / d0 - 1)) < 2e-4, f'{np.max(np.abs(d1 / d0 - 1)):.1e}')

# ---- Fermi edge with two polynomials (EX3ms model): occupied-side density slope x FD, plus a baseline polynomial
import json as _json
import reproduce_fit as _RF
from lg4x import record as _record
_rng = np.random.default_rng(5)
_x = np.round(np.linspace(1.0, -0.6, 321), 4)
_truth = xp.fermi_dirac_conv(_x, 3000, 0.0, 0.02585, -1.0, 0.30, (0.35,)) + 250 - 120 * _x
_y = _rng.poisson(_truth).astype(float)


def _fermi_fit(dos, poly, x=_x, axis='BE', hv=21.22):
    bg = Background('fermi', params={'kt': P(0.02585, vary=False)}, dos_degree=dos, spline=poly, spline_kind='poly',
                    spline_degree=1)
    sp = Spectrum('Au EF', x, _y, axis=axis, hv=hv, wf=0.0, spec=FitSpec(background=bg))
    r = engine.run(sp)
    sp.result = r
    return sp, r


_, r_flat = _fermi_fit(0, False)
sp2, r_two = _fermi_fit(1, True)
st1, st2 = r_flat.stats, r_two.stats
check('Fermi edge, sloping DOS and baseline: the flat model is biased (E_F, resolution, χ²)',
      abs(st1['ef']) > 0.02 and st1['redchi'] > 2, f"E_F {1000 * st1['ef']:+.1f} meV, gw {st1['gw']:.3f}, χ²r {st1['redchi']:.2f}")
check('two-polynomial model recovers E_F, resolution and slope (truth 0 meV, 0.300 eV, 0.35/eV)',
      abs(st2['ef']) < 3 * st2['ef_err'] + 1e-3 and abs(st2['gw'] - 0.30) < 3 * st2['gw_err'] + 2e-3 and
      abs(r_two.spec.background.params['d1'].value - 0.35) < 0.05 and st2['redchi'] < 1.3,
      f"E_F {1000 * st2['ef']:+.1f} ± {1000 * st2['ef_err']:.1f} meV, gw {st2['gw']:.3f} ± {st2['gw_err']:.3f} eV, "
      f"d1 {r_two.spec.background.params['d1'].value:.3f}, χ²r {st2['redchi']:.2f}")
rec = _json.loads(_json.dumps(_record.fit_record(sp2), default=float))
check('fit record names the density degree; reproduce_fit.py rebuilds the two-polynomial edge',
      rec['fermi_edge']['dos_degree'] == 1 and _RF.compare(rec) < 1e-6, f"{_RF.compare(rec):.1e}")
# the same edge on a kinetic-energy axis: the density slope keeps its meaning (depth below E_F)
_ke = np.round(21.22 - _x, 4)
_, r_ke = _fermi_fit(1, True, x=_ke, axis='KE', hv=None)
check('kinetic-energy axis: same E_F (as KE), resolution and density slope',
      abs(r_ke.stats['ef'] - 21.22) < 0.005 and abs(r_ke.stats['gw'] - st2['gw']) < 0.01 and
      abs(r_ke.spec.background.params['d1'].value - r_two.spec.background.params['d1'].value) < 0.02,
      f"E_F {r_ke.stats['ef']:.3f} eV KE, d1 {r_ke.spec.background.params['d1'].value:.3f}")
# progress reports and stopping
calls = []
_sp3 = Spectrum('Au EF', _x, _y, hv=21.22, spec=FitSpec(background=Background('fermi', dos_degree=2)))
engine.run(_sp3, progress=lambda stage, n, chi: calls.append((stage, n, chi)) and False)
check('progress is reported during the fit (stage, evaluations, reduced χ²)',
      len(calls) > 10 and calls[-1][1] > calls[0][1] and all(np.isfinite(c[2]) for c in calls), f'{len(calls)} reports')
try:
    engine.run(_sp3, progress=lambda stage, n, chi: n > 5)
    check('a True answer from progress stops the fit', False)
except engine.FitStopped:
    check('a True answer from progress stops the fit', True)

# ---- sensitivity factors at the photon energy (EX3ms: RSF x sigma(hv) / sigma(1486.6))
from lg4x import crosssection as _cs
from lg4x import report as _report
check('every library level has a cross-section table that covers Al Kα',
      all(_cs.sigma(n, _cs.AL_KA) for n in library.LINES), f'{len(library.LINES)} levels')
_c1s = library.line('C 1s')
check('tabulated values and linear interpolation (C 1s: 295 eV 0.9132, 300 eV 0.8591 Mb)',
      _cs.sigma('C 1s', 295) == 0.9132 and abs(_cs.sigma('C 1s', 297.5) - (0.9132 + 0.8591) / 2) < 1e-12)
check('Al Kα and unknown photon energy leave the factor unchanged; the unknown one says so',
      _cs.factor(_c1s, 1486.6) == (1.0, '') and _cs.factor(_c1s, 1486.7)[0] == 1.0 and
      _cs.factor(_c1s, None)[0] == 1.0 and 'unknown' in _cs.factor(_c1s, None)[1])
check('no factor below the threshold or beyond the tables; a warning just above the threshold',
      _cs.factor(_c1s, 250)[0] is None and _cs.factor(_c1s, 290)[0] is None and _cs.factor(_c1s, 2984)[0] is None and
      'threshold' in _cs.factor(library.line('O 1s'), 560)[1] and not _cs.factor(library.line('O 1s'), 700)[1])
_ratio = [_cs.sigma(n, 1486.6) / _cs.sigma('C 1s', 1486.6) / ln.rsf for n, ln in library.LINES.items()]
check('at Al Kα the tables agree with the Scofield factors (median ratio)', abs(np.median(_ratio) - 1) < 0.05,
      f'{np.median(_ratio):.3f}')
# a sample of known composition, areas made with the cross-sections at 700 eV
import copy as _copy
_c, _o = _copy.deepcopy(ex[0]), _copy.deepcopy(ex[1])
_c.hv = _o.hv = 700.0
_f = [_cs.factor(library.line(n), 700.0)[0] for n in ('C 1s', 'O 1s')]
_c.result.stats['area_total'] = 10 * library.line('C 1s').rsf * _f[0]
_o.result.stats['area_total'] = 4 * library.line('O 1s').rsf * _f[1]
_new, _old = quant.quantify([_c, _o]), quant.quantify([_c, _o], correct=False)
check('composition at 700 eV: corrected factors return C 10 : O 4, Al Kα factors do not',
      abs(_new[0].percent - 1000 / 14) < 1e-9 and abs(_old[0].percent - 1000 / 14) > 1,
      f'C {_new[0].percent:.2f} % corrected, {_old[0].percent:.2f} % uncorrected')
_c.hv = 250.0
_rows = quant.quantify([_c, _o])
check('a level without a factor is left out, not counted as 0 %', np.isnan(_rows[0].percent) and _rows[1].percent == 100
      and 'cannot be excited' in _rows[0].warning)
check('own factors win; different photon energies are flagged', quant.quantify([_c, _o], rsf={_c.uid: 2.0})[0].rsf == 2.0
      and quant.mixed_energies(quant.quantify([_c, _o], rsf={_c.uid: 2.0})) and not quant.mixed_energies(_new))
check('the methods text cites the cross-sections only when they were used',
      'Yeh' in _report.methods_text([_c, _o], _new) and 'Yeh' not in _report.methods_text([_c, _o], _old))

# ---- angular distribution (beta) correction
import math as _m
_G = _cs.Geometry


def _ex3ms(b, P_, th):                          # EX3ms: 1 + P beta (3 cos^2 theta - 1)/2, P = 1 or -0.5
    return 1 + P_ * b * 0.5 * (3 * _m.cos(_m.radians(th)) ** 2 - 1)


check('angular factor equals the EX3ms formula for polarised (P = 1) and unpolarised (P = -0.5) light',
      all(abs(_G(True, 1, t).weight(b) - _ex3ms(b, 1, t)) < 1e-12 and
          abs(_G(True, 0, 20, t).weight(b) - _ex3ms(b, -0.5, t)) < 1e-12 for t in (0, 30, 45, 54.7, 75, 90) for b in (-1, 0.5, 1.4, 2)))
_t = np.linspace(0, np.pi, 20001)
_w = np.array([_G(True, 1, _m.degrees(v)).weight(1.4) for v in _t])
check('averaged over all directions the factor is 1; it is 1 at the magic angle',
      abs(np.trapezoid(_w * np.sin(_t), _t) / 2 - 1) < 1e-6 and abs(_G(True, 1, _cs.MAGIC).weight(2) - 1) < 1e-12)
# partly polarised light = mixture of polarisation along x (share (1+P)/2) and y ((1-P)/2), beam along z
_n = np.array([0.6, 0.3, _m.sqrt(1 - 0.45)])
_ang = [_m.degrees(_m.acos(c)) for c in _n]
_mix = 0.85 * _G(True, 1, _ang[0]).weight(1.7) + 0.15 * _G(True, 1, _ang[1]).weight(1.7)
check('partly polarised light equals the mixture of two perpendicular polarisations',
      abs(_G(True, 0.7, _ang[0], _ang[2]).weight(1.7) - _mix) < 1e-12)
_rng2 = np.random.default_rng(1)
_c0 = _m.cos(_m.radians(20))
_cz = _rng2.uniform(_c0, 1, 400000)
_ph = _rng2.uniform(0, 2 * np.pi, 400000)
_ct = np.cos(np.radians(70)) * _cz + np.sin(np.radians(70)) * np.sqrt(1 - _cz ** 2) * np.cos(_ph)
check('acceptance cone: formula equals a Monte-Carlo average over the cone (70°, ±20°)',
      abs(_G(True, 1, 70, acceptance=20).weight(2) - np.mean(1 + 2 * (1.5 * _ct ** 2 - 0.5))) < 3e-3)
check('beta: 2 for s levels, interpolated for others (Au 4f 115 eV 0.3631, 120 eV 0.4862)',
      _cs.beta('C 1s', 700) == 2 and abs(_cs.beta('Au 4f', 117.5) - (0.3631 + 0.4862) / 2) < 1e-9)
check('impossible angle pairs are refused', _G(True, 0.5, 10, 10).problem() and not _G(True, 0.5, 45, 90).problem()
      and not _G(True, 1, 10, 10).problem())
_c.hv = 700.0
_off, _on = quant.quantify([_c, _o], geometry=_G()), quant.quantify([_c, _o], geometry=_G(True, 1, 30))
check('switched off nothing changes; C 1s and O 1s (both s levels) keep their ratio when it is on',
      [q.rsf for q in _off] == [q.rsf for q in _new] and abs(_on[0].percent - _new[0].percent) < 1e-9 and
      abs(_on[0].rsf / _new[0].rsf - _ex3ms(2, 1, 30)) < 1e-12)
_cr = quant.quantify([_c, _o], lines={_o.uid: 'Cr 2p'}, geometry=_G(True, 1, 30))
check('an s and a p level are corrected differently', _cr[1].beta < 1.9 and _cr[1].angular < _cr[0].angular,
      f'C 1s {_cr[0].angular:.2f}, Cr 2p {_cr[1].angular:.2f} (β {_cr[1].beta:.2f})')
_90 = quant.quantify([_c, _o], lines={_o.uid: 'Cr 2p'}, geometry=_G(True, 1, 90))
check('polarisation at 90°: s levels are left out with the reason, p levels stay', np.isnan(_90[0].percent) and
      'almost no electrons' in _90[0].warning and _90[1].percent == 100)
check('... with an acceptance cone they are counted, with a warning', 'weak in this direction' in
      quant.quantify([_c, _o], geometry=_G(True, 1, 90, acceptance=20))[0].warning)
check('the methods text states the geometry', '30° to the analyser' in _report.methods_text([_c, _o], _on) and
      'without correction for the photoelectron angular' in _report.methods_text([_c, _o], _off))

print('\nALL PASSED' if ok_all else '\nSOME TESTS FAILED')
