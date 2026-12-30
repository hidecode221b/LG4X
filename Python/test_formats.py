"""Checks the instrument-file readers against example files with known content.
Run:  python test_formats.py [folder with the example files]   (default: ./examples)"""
import os
import sys
import numpy as np
import xps_formats as xf

folder = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'examples')
ok_all = True
n_checks = 0
n_missing = 0


def check(name, cond, detail=''):
    global ok_all, n_checks
    ok_all &= bool(cond)
    n_checks += 1
    print(f"[{'PASS' if cond else 'FAIL'}] {name} {detail}")


def path(fn):
    """Full path of an example file, or None. Subfolders are searched, and 'PTFE_1.spe' also matches 'PTFE.1.spe'."""
    want = fn.lower().replace('_', '.')
    for root, _, files in os.walk(folder):
        for f in sorted(files):
            if f.lower().replace('_', '.') == want:
                return os.path.join(root, f)
    return None


for _fn in ('PTFE_synthetic_prodigy.xy', 'PTFE_1.spe', 'PET.SPE', 'C1s.VGD', 'wide.VGD'):
    if path(_fn) is None:
        n_missing += 1
        print(f'[MISSING] {_fn}: its checks are skipped')


def peak(s):
    x, _ = s.binding_energy()
    return x[np.argmax(s.y)]


if path('PTFE_synthetic_prodigy.xy'):
    sp = xf.read_any(path('PTFE_synthetic_prodigy.xy'))
    names = [s.name for s in sp]
    check('Prodigy: regions/cycles split', names == ['C1s_c0', 'UPS HeI', 'C1s_c1'], str(names))
    c0 = sp[0]
    check('Prodigy: 2 scans averaged', c0.meta['scans_averaged'] == 2 and abs(c0.y[0] - (166.95 + 204.05) / 2) < 1e-6)
    check('Prodigy: KE -> BE with hv 1486.61, WF 4.5', abs(peak(c0) - 291.25) < 1e-6, f'C1s max at {peak(c0):.2f} eV')
    check('Prodigy: per-region hv/WF (UPS HeI 21.2182, 4.3)', sp[1].hv == 21.2182 and sp[1].wf == 4.3)
if path('PTFE_1.spe'):
    sp = xf.read_any(path('PTFE_1.spe'))
    d = {s.name: s for s in sp}
    check('PHI PC/f4: 3 regions', list(d) == ['Su1s', 'C1s', 'O1s'], str(list(d)))
    check('PHI: survey F 1s at 688.5 eV', abs(peak(d['Su1s']) - 688.5) < 0.01)
    check('PHI: PTFE C 1s (CF2) at 291.25 eV', abs(peak(d['C1s']) - 291.25) < 0.01)
    check('PHI: BE axis 298 -> 278, 81 pts', d['C1s'].x[0] == 298 and d['C1s'].x[-1] == 278 and len(d['C1s'].x) == 81)
if path('PET.SPE'):
    sp = xf.read_any(path('PET.SPE'))
    c = sp[0]
    from scipy.signal import find_peaks
    pk, _ = find_peaks(c.y, prominence=0.05 * c.y.max())
    pos = np.sort(c.x[pk])
    check('PHI UNIX/f8 (big-endian): PET C 1s three components', len(pos) == 3, str(pos))
    check('PHI: PET C 1s spacings ~1.6 and ~2.4 eV', abs(pos[1] - pos[0] - 1.55) < 0.2 and abs(pos[2] - pos[1] - 2.5) < 0.2,
          f'{pos[1]-pos[0]:.2f}, {pos[2]-pos[1]:.2f} (spectrum charged by about -1.7 eV)')
for fn, n, rng in (('C1s.VGD', 351, (305, 270)), ('wide.VGD', 1001, (1000, 0))):
    if path(fn):
        try:
            s = xf.read_any(path(fn))[0]
        except xf.FormatError as e:
            check(f'VGD {fn}', False, str(e))
            continue
        x, axis = s.binding_energy()
        check(f'VGD {fn}: {n} pts, hv {s.hv}, BE {x[0]:g} -> {x[-1]:g}',
              len(x) == n and axis == 'BE' and abs(x[0] - rng[0]) < 1e-9 and abs(x[-1] - rng[1]) < 1e-9)
        if fn == 'wide.VGD':
            check('VGD survey: secondary-electron tail at high BE, ~0 above Fermi level',
                  s.y[0] > 2 * np.median(s.y) and s.y[-1] < 0.01 * s.y[0])
if path('PTFE_1.spe'):
    import tempfile, shutil
    t = tempfile.mkdtemp()
    shutil.copy(path('PTFE_1.spe'), t)
    files, _ = xf.convert_file(os.path.join(t, os.path.basename(path('PTFE_1.spe'))))
    a = np.loadtxt(files[1], skiprows=1)
    head = open(files[1]).readline().strip()
    check('conversion writes LG4X text files', len(files) == 3 and head == 'BE/eV\tPE: 1486.6 eV' and a.shape == (81, 2), head)
if n_checks == 0:
    print('\nNOTHING TESTED: no example files found in', folder)
elif not ok_all:
    print('\nSOME TESTS FAILED')
elif n_missing:
    print(f'\n{n_checks} CHECKS PASSED, but {n_missing} example file(s) missing')
else:
    print(f'\nALL PASSED ({n_checks} checks)')
sys.exit(0 if ok_all and n_checks and not n_missing else 1)
