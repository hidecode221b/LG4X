"""Files in and out: instrument and text import, built-in examples, project files, classic presets."""
from __future__ import annotations

import ast
import json
import os
import re

import numpy as np

import xps_formats as xf
import xpspy as xp
from . import __version__, assist, engine, library
from .model import DEFAULT_WF, Background, FitSpec, P, Peak, Spectrum

IMPORT_FILTER = ('Spectra (*.vms *.VMS *.npl *.spe *.SPE *.xy *.XY *.vgd *.VGD *.xls *.XLS *.xlsx *.XLSX '
                 '*.csv *.CSV *.txt *.TXT *.dat);;'
                 'LG4X project (*.lg4x);;All files (*)')


MODEL_FILTER = 'LG4X model preset (*.lg4xmodel);;Fit record (*.json);;All files (*)'


class ImportError_(Exception):
    pass


# --------------------------------------------------------------------------
# import
# --------------------------------------------------------------------------
def recognise_line(sp: Spectrum) -> str:
    """The most likely core level of a narrow binding-energy scan ('' if it cannot be told).

    A level named in the spectrum's name wins; otherwise the ranking of ``library.candidates``."""
    x = sp.xc()
    lo, hi = float(min(x[0], x[-1])), float(max(x[0], x[-1]))
    if not sp.is_be() or hi - lo > 80 or (sp.hv and sp.hv < 200) or sp.meta.get('technique', 'XPS') != 'XPS':
        return ''
    cands = library.candidates(lo, hi, peak_at=float(x[int(np.argmax(sp.y))]))
    name = re.sub(r'[^A-Za-z0-9]', '', sp.name).lower()
    for ln in library.LINES.values():
        if ln.name.replace(' ', '').lower() in name and lo - 6 <= ln.be <= hi + 1:
            return ln.name
    return cands[0].name if cands else ''


def prepare(sp: Spectrum) -> Spectrum:
    """First-time set-up of an imported spectrum: recognise the core level, recommend a background."""
    sp.spec.line = recognise_line(sp)
    try:
        sp.spec.background.kind = assist.recommend_background(sp)[0]
    except Exception:
        sp.spec.background.kind = 'active_shirley'
    return sp


def _text_file(path):
    with open(path, 'r', encoding='utf-8', errors='replace') as f:
        lines = f.read().splitlines()
    head = lines[0] if lines else ''
    rows = []
    for ln in lines:
        parts = re.split(r'[,\t; ]+', ln.strip())
        try:
            rows.append((float(parts[0]), float(parts[1])))
        except (ValueError, IndexError):
            continue
    if len(rows) < 5:
        raise ImportError_('no two-column numeric data found')
    a = np.array(rows)
    if re.search(r'\bKE\b|kinetic', head, re.I):
        axis = 'KE'
    elif re.search(r'photon|\bPE/eV|\bhv\b|NEXAFS|XAS', head, re.I) and not re.search(r'PE:\s', head):
        axis = 'PE'
    else:
        axis = 'BE'
    m = re.search(r'PE:\s*([-+0-9.eE]+)\s*eV', head)
    return [Spectrum(os.path.splitext(os.path.basename(path))[0], a[:, 0], a[:, 1], axis=axis,
                     hv=float(m.group(1)) if m else None)]


def _vamas(path):
    import vamas
    v = vamas.VAMAS(path)
    out = []
    for b in v.blocks:
        if v.header.scan_mode != 'REGULAR':
            continue
        n = int(b.num_ordinate_values / b.num_corresponding_variables)
        if hasattr(b, 'binding_axis') and b.technique in ('XPS', 'UPS'):
            x, axis = np.array(b.binding_axis[:n], float), 'BE'
        else:
            x, axis = np.array(b.axis[:n], float), 'KE'
        name = (b.species.strip() + ' ' + b.transition.strip()).strip() or b.name.strip()
        out.append(Spectrum(name or 'block', x, np.array(b.data[0][:n], float), axis=axis, hv=b.source_energy,
                            meta={'technique': b.technique}))
    if not out:
        raise ImportError_('no regular-scan blocks found')
    return out


def load_file(path):
    """Read any supported file into a list of prepared spectra."""
    ext = os.path.splitext(path)[1].lower()
    base = os.path.splitext(os.path.basename(path))[0]
    try:
        if ext in ('.vms', '.npl'):
            sps = _vamas(path)
        elif ext in ('.csv', '.txt', '.dat') or (ext == '.xy' and not xf.is_prodigy_xy(path)):
            sps = _text_file(path)
        else:
            sps = []
            for s in xf.read_any(path):
                x, axis = s.binding_energy()
                sps.append(Spectrum(s.name, x, s.y, axis=axis, hv=s.hv,
                                    wf=DEFAULT_WF if (axis == 'KE' and s.wf is None) else float(s.wf or 0.0),
                                    unit=str(s.meta.get('unit', '')).replace('energy ', ''),
                                    meta={k: (v if isinstance(v, (int, float)) else str(v))
                                          for k, v in s.meta.items()}))
    except (xf.FormatError, ImportError_) as e:
        raise ImportError_(f'{os.path.basename(path)}: {e}')
    except Exception as e:
        raise ImportError_(f'{os.path.basename(path)}: could not be read ({type(e).__name__}: {e})')
    for s in sps:
        s.source = path
        prepare(s)
    return sps


# --------------------------------------------------------------------------
# built-in examples (synthetic, with known answers in meta['truth'])
# --------------------------------------------------------------------------
EXAMPLE_MIX = 0.25


def _gauss(x, c, area, fwhm):
    """Gaussian-Lorentzian (pseudo-Voigt) peak with EXAMPLE_MIX Lorentzian share."""
    from lmfit.lineshapes import pvoigt
    return pvoigt(x, area, c, fwhm / 2.0, EXAMPLE_MIX)


def _with_shirley(x, F, base, step_frac):
    A = xp.cumint_from_noloss(x, F, True)
    return F + base + step_frac * np.max(F) * A / A[0]


def examples():
    """Four synthetic spectra a newcomer can practise on.  PET C 1s and O 1s share one 'sample', so
    quantification should return C : O = 10 : 4 (71.4 : 28.6 at.%)."""
    rng = np.random.default_rng(2026)
    out = []
    x = np.round(np.linspace(296, 280, 321), 3)
    comps = [('C–C / C–H', 284.8, 7200, 1.10), ('C–O', 286.4, 2400, 1.20), ('O–C=O', 288.8, 2400, 1.00)]
    F = sum(_gauss(x, c, a, f) for _, c, a, f in comps)
    out.append(Spectrum('Example: PET C 1s', x, rng.poisson(_with_shirley(x, F, 220, 0.045)).astype(float), hv=1486.6,
                        unit='counts', meta={'demo': True, 'truth': comps, 'sample': 'PET'}))
    x = np.round(np.linspace(540, 526, 281), 3)
    comps = [('C=O', 531.6, 7032, 1.40), ('C–O', 533.2, 7032, 1.40)]
    F = sum(_gauss(x, c, a, f) for _, c, a, f in comps)
    out.append(Spectrum('Example: PET O 1s', x, rng.poisson(_with_shirley(x, F, 420, 0.03)).astype(float), hv=1486.6,
                        unit='counts', meta={'demo': True, 'truth': comps, 'sample': 'PET'}))
    x = np.round(np.linspace(380, 362, 361), 3)
    comps = [('Ag 3d5/2', 368.2, 9000, 0.85), ('Ag 3d3/2', 374.2, 6000, 0.85)]
    F = sum(_gauss(x, c, a, f) for _, c, a, f in comps)
    out.append(Spectrum('Example: Ag 3d (doublet)', x, rng.poisson(_with_shirley(x, F, 300, 0.03)).astype(float),
                        hv=1486.6, unit='counts', meta={'demo': True, 'truth': comps}))
    x = np.round(np.linspace(1.2, -0.8, 201), 4)
    out.append(Spectrum('Example: Fermi edge', x,
                        rng.poisson(xp.fermi_dirac_conv(x, 900, 0.0, 0.02585, -1.0, 0.30) + 40).astype(float), hv=21.22,
                        unit='counts', meta={'demo': True, 'truth': {'ef': 0.0, 'gw': 0.30}}))
    out += _more_examples(rng)
    return [prepare(s) for s in out]


def _more_examples(rng):
    """Practice spectra for the other kinds of analysis: NEXAFS, valence band, kinetic-energy data, survey."""
    out = []
    # NEXAFS: two resonances on an error-function edge step, photon-energy axis
    x = np.round(np.linspace(280, 310, 301), 3)
    y = (1.0 * np.exp(-0.5 * ((x - 285.2) / 0.35) ** 2) + 0.6 * np.exp(-0.5 * ((x - 288.6) / 0.6) ** 2)
         + xp.step_edge(x, 0.5, 290.5, 0.8, 'erf', 1) + 0.05 + rng.normal(0, 0.004, len(x)))
    out.append(Spectrum('Example: NEXAFS C K-edge', x, y, axis='PE', unit='normalised',
                        meta={'demo': True, 'truth': {'pos': 290.5, 'wid': 0.8, 'peaks': (285.2, 288.6)}}))
    # valence band: flat baseline, linear leading edge from 2.30 eV, structure behind it
    x = np.round(np.linspace(10, -2, 241), 3)
    edge = np.clip(x - 2.30, 0, None) * 400.0
    y = 20 + np.where(x < 4.6, edge, 920 + 180 * np.sin((x - 4.6) * 1.3))
    out.append(Spectrum('Example: valence band', x, rng.poisson(np.clip(y, 1, None)).astype(float), hv=1486.6,
                        unit='counts', meta={'demo': True, 'truth': {'vbm': 2.30}, 'technique': 'VB'}))
    # the PET C 1s region as a synchrotron would record it: kinetic energy, photon energy to be typed in
    x = np.round(np.linspace(296, 280, 321), 3)
    comps = [('C–C / C–H', 284.8, 7200, 1.10), ('C–O', 286.4, 2400, 1.20), ('O–C=O', 288.8, 2400, 1.00)]
    F = sum(_gauss(x, c, a, f) for _, c, a, f in comps)
    out.append(Spectrum('Example: C 1s in kinetic energy (hν 650 eV)', 650.0 - DEFAULT_WF - x,     # KE = hν − φ − BE
                        rng.poisson(_with_shirley(x, F, 220, 0.045)).astype(float), axis='KE', unit='counts',
                        meta={'demo': True, 'truth': comps, 'hv': 650.0}))
    # survey of a charged TiO2-like sample: C, O, Ti with Auger groups, everything shifted by +3.5 eV
    x = np.arange(1200.0, -0.5, -1.0)

    def pk(c, h, w=3.0):
        return h * np.exp(-0.5 * ((x - (c + 3.5)) / (w / 2.355)) ** 2)
    y = (800 + 6 * (x / 100) ** 2 + pk(284.8, 2500) + pk(530.0, 14000) + pk(458.7, 9000) + pk(464.4, 4500)
         + pk(565.0, 2500, 5) + pk(37.5, 1500, 4) + pk(62.0, 600, 4) + pk(1486.6 - 503, 3000, 14)
         + pk(1486.6 - 418, 2500, 14) + pk(458.7 + 25, 500, 10))
    out.append(Spectrum('Example: survey (charged oxide)', x, rng.poisson(y).astype(float), hv=1486.6, unit='counts',
                        meta={'demo': True, 'truth': {'elements': ('C', 'O', 'Ti'), 'shift': 3.5}}))
    return out


# --------------------------------------------------------------------------
# project files
# --------------------------------------------------------------------------
def save_project(path, spectra, current=0):
    doc = {'app': 'LG4X', 'version': __version__, 'current': int(current), 'spectra': []}
    for s in spectra:
        doc['spectra'].append({'name': s.name, 'x': [float(v) for v in s.x], 'y': [float(v) for v in s.y],
                               'axis': s.axis, 'hv': s.hv, 'wf': s.wf, 'source': s.source, 'unit': s.unit,
                               'meta': json.loads(json.dumps(s.meta, default=str)), 'spec': s.spec.to_dict(),
                               'fitted': bool(s.result is not None and s.result.fitted)})
    with open(path, 'w', encoding='utf-8') as f:
        json.dump(doc, f, indent=1)


def load_project(path):
    """(spectra, current index).  Fits are re-run for spectra that were fitted when saved."""
    with open(path, 'r', encoding='utf-8') as f:
        doc = json.load(f)
    if doc.get('app') != 'LG4X' or 'spectra' not in doc:
        raise ImportError_(f'{os.path.basename(path)} is not an LG4X project file.')
    spectra = []
    for d in doc['spectra']:
        s = Spectrum(d['name'], np.array(d['x'], float), np.array(d['y'], float), axis=d.get('axis', 'BE'),
                     hv=d.get('hv'), wf=d.get('wf', 0.0), source=d.get('source', ''), unit=d.get('unit', ''),
                     meta=d.get('meta', {}),
                     spec=FitSpec.from_dict(d['spec']))
        if d.get('fitted'):
            try:
                s.result = engine.run(s)
                s.spec = s.result.spec.copy()
            except engine.FitError:
                s.result = None
        spectra.append(s)
    return spectra, int(doc.get('current', 0))


# --------------------------------------------------------------------------
# model presets (.lg4xmodel)
# --------------------------------------------------------------------------
def save_model(path, sp):
    """Save the model of a spectrum as a preset.

    Stored: fit range, background and its settings, baseline curve, peaks with their values, links and
    limits, the general limits, the fit options, and the energy scale the model was made on (what the
    energy column contains, photon energy, work function, shift)."""
    doc = {'app': 'LG4X', 'kind': 'model', 'version': __version__, 'made_from': sp.name, 'shown_axis': sp.shown_axis(),
           'scale': {'measured_axis': sp.axis, 'photon_energy': sp.hv, 'work_function': sp.wf, 'shift': sp.spec.shift},
           'model': sp.spec.to_dict()}
    with open(path, 'w', encoding='utf-8') as f:
        json.dump(doc, f, indent=1)


def load_model(path):
    """(FitSpec, scale) from a model preset or from a fit record.

    scale = {'shown_axis', 'measured_axis', 'photon_energy', 'work_function', 'shift'}; entries that the
    file does not hold (presets of version 1.02) are None, except the shift, which is the model's own."""
    with open(path, 'r', encoding='utf-8') as f:
        doc = json.load(f)
    if doc.get('app') == 'LG4X' and 'model' in doc:
        spec = FitSpec.from_dict(doc['model'])
        stored = doc.get('scale', {})
        shown = doc.get('shown_axis', 'BE')
    elif isinstance(doc.get('records'), list) and doc['records']:        # a fit record also holds the model
        rec = doc['records'][0]
        spec = FitSpec.from_dict(rec['model'])
        stored = rec['spectrum']
        shown = stored.get('shown_axis', 'BE')
    else:
        raise ImportError_(f'{os.path.basename(path)} is not an LG4X model preset.')
    return spec, {'shown_axis': shown, 'measured_axis': stored.get('measured_axis'),
                  'photon_energy': stored.get('photon_energy'), 'work_function': stored.get('work_function'),
                  'shift': spec.shift}


def describe_scale(scale):
    """The energy scale of a preset in words, e.g. 'hν = 650 eV, work function 4.3 eV, shift +0.25 eV'."""
    bits = []
    if scale.get('photon_energy') is not None:
        bits.append(f"hν = {scale['photon_energy']:g} eV")
    if scale.get('work_function'):
        bits.append(f"work function {scale['work_function']:g} eV")
    bits.append(f"shift {scale.get('shift') or 0.0:+g} eV")
    return ', '.join(bits)


# --------------------------------------------------------------------------
# classic LG4X presets (.dat)
# --------------------------------------------------------------------------
_CLASSIC_SHAPE = {0: 'gauss', 1: 'lorentz', 2: 'voigt', 3: 'gl', 4: 'emg', 9: 'doniach'}
_CLASSIC_BG = {0: 'shirley', 1: 'tougaard', 2: 'linear', 3: 'fermi', 7: 'active_shirley', 9: 'active_shirley',
               10: 'narrow_shirley', 11: 'active_shirley'}


def import_classic_preset(path):
    """(FitSpec, notes) from a preset saved by the classic table interface.

    Carries over the range, energy shift, background type, peaks (position, width, area, shape, holds,
    position and width bounds) and the reference links.  Things with no equivalent are listed in notes."""
    with open(path, 'r', encoding='utf-8') as f:
        pre = ast.literal_eval(f.read())
    if not isinstance(pre, (list, tuple)) or len(pre) < 3:
        raise ImportError_('not a classic LG4X preset')
    idx, bgrows, rows = pre[0], pre[1], [list(r) for r in pre[2]]
    opts = pre[3] if len(pre) > 3 and isinstance(pre[3], dict) else {}
    fmt = opts.get('pk_format', 1)
    notes = []
    if rows:
        if fmt < 2:
            rows = [[''] * len(rows[0])] + rows
        elif fmt == 2 and len(rows) > 1:
            rows[0], rows[1] = rows[1], rows[0]
    spec = FitSpec()
    spec.background = Background(_CLASSIC_BG.get(int(idx) if str(idx) != '' else 0, 'linear'))
    if spec.background.kind in ('active_shirley', 'narrow_shirley'):
        # same default as the classic interface, which ticks this option
        spec.background.extrinsic = bool(opts.get('extrinsic', True))
    if int(idx or 0) not in _CLASSIC_BG:
        notes.append('The preset used a step or cutoff background that the new interface does not offer; '
                     'a straight line was chosen instead.')

    def num(v):
        try:
            return float(v)
        except (TypeError, ValueError):
            return None

    if bgrows:
        r0 = bgrows[0]
        if len(r0) > 3 and r0[0] == 2 and num(r0[1]) is not None:
            spec.x0 = num(r0[1])
        if len(r0) > 3 and r0[2] == 2 and num(r0[3]) is not None:
            spec.x1 = num(r0[3])
        if len(bgrows) > 9 and num(bgrows[9][1]) is not None:
            spec.shift = num(bgrows[9][1])
    npk = len(rows[0]) // 2 if rows else 0

    def cell(r, i):
        return rows[r][2 * i + 1] if r < len(rows) and 2 * i + 1 < len(rows[r]) else ''

    def held(r, i):
        return r < len(rows) and 2 * i < len(rows[r]) and rows[r][2 * i] == 2

    peaks = []
    for i in range(npk):
        m = int(num(cell(1, i)) or 0)
        shape = _CLASSIC_SHAPE.get(m)
        if shape is None:
            shape = 'gl'
            notes.append(f'Peak {i + 1}: its line shape has no equivalent here; a Gaussian–Lorentzian was used.')
        c = engine.WIDTH_FACTOR[shape]
        sig = num(cell(3, i)) or 0.5
        pk = Peak(label=str(cell(0, i) or ''), shape=shape, color=i,
                  center=P(num(cell(2, i)) or 0.0, not held(2, i)),
                  fwhm=P(sig * c, not held(3, i)),
                  area=P(num(cell(5, i)) or 0.0, not held(5, i)))
        if shape == 'voigt' and num(cell(4, i)) is not None:
            pk.lfwhm = P(2 * num(cell(4, i)), not held(4, i))
        if shape == 'doniach' and num(cell(4, i)) is not None:
            pk.asym = P(num(cell(4, i)), not held(4, i))
        if shape == 'emg' and (num(cell(4, i)) or 0) > 0:
            pk.tail = P(1.0 / num(cell(4, i)), not held(4, i))          # classic: lmfit gamma (1/eV)
        if shape == 'gl' and num(cell(6, i)) is not None:
            pk.mix = P(num(cell(6, i)), not held(6, i))
        if held(13, i) and num(cell(13, i)) is not None:
            pk.center.min = num(cell(13, i))
        if held(14, i) and num(cell(14, i)) is not None:
            pk.center.max = num(cell(14, i))
        if held(15, i) and num(cell(15, i)) is not None:
            pk.fwhm.min = num(cell(15, i)) * c
        if held(16, i) and num(cell(16, i)) is not None:
            pk.fwhm.max = num(cell(16, i)) * c
        for p in (pk.center, pk.fwhm):                # limits only act when the value is marked as local
            if p.min is not None or p.max is not None:
                p.local = True
        if len(rows) > 29 and 2 * i < len(rows[29]) and rows[29][2 * i] == 0:
            pk.role = 'feature'
        peaks.append(pk)
    for i, pk in enumerate(peaks):                    # reference rows: amp_ref 9, ratio 10, ctr_ref 11, ctr_diff 12
        refs = {}
        for what, rref, rval in (('area', 9, 10), ('shift', 11, 12), ('width', 27, 28)):
            j = int(num(cell(rref, i)) or 0)
            v = num(cell(rval, i))
            if 0 < j <= npk and j != i + 1 and (v is not None or what == 'width'):
                refs[what] = (j - 1, 1.0 if v is None else v)
        if refs:
            targets = {j for j, _ in refs.values()}
            j = next(iter(targets))
            if len(targets) > 1:
                notes.append(f'Peak {i + 1} referred to several peaks; only the link to peak {j + 1} was kept.')
            pk.link_to = peaks[j].uid
            for what, (jj, v) in refs.items():
                if jj == j:
                    setattr(pk, 'link_' + what, P(v))
    spec.peaks = peaks
    if opts.get('constraints', '').strip():
        notes.append('The preset had free-form constraints; these are not carried over. Use peak links instead.')
    return spec, notes
