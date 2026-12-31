"""What LG4X knows about core levels.

  * lines and sensitivity factors: from elementdata.py (X-ray Data Booklet binding energies,
    Scofield cross-sections for Al K-alpha relative to C 1s = 1; crosssection.py rescales them to other
    photon energies)
  * spin-orbit splittings and typical chemical-state binding energies: commonly quoted handbook
    values, compiled for convenience.  They are STARTING POINTS for a fit, typically good to a
    few tenths of an eV, and depend on charge referencing; they are not assignments.  Check a
    reference such as the NIST XPS database or the handbooks before reporting a chemical state.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from typing import List, Optional

from elementdata import ElementData

# statistical area ratio (weaker / stronger line) and the j labels, by orbital letter
DOUBLET = {'p': (0.5, '1/2', '3/2'), 'd': (2.0 / 3.0, '3/2', '5/2'), 'f': (0.75, '5/2', '7/2')}

# spin-orbit splitting in eV (weaker line at higher binding energy)
SPLITTING = {
    'Mg 2p': 0.28, 'Al 2p': 0.41, 'Si 2p': 0.61, 'P 2p': 0.86, 'S 2p': 1.18, 'Cl 2p': 1.60, 'K 2p': 2.77,
    'Ca 2p': 3.55, 'Sc 2p': 4.9, 'Ti 2p': 5.7, 'V 2p': 7.6, 'Cr 2p': 9.3, 'Mn 2p': 11.7, 'Fe 2p': 13.1,
    'Co 2p': 15.0, 'Ni 2p': 17.3, 'Cu 2p': 19.8, 'Zn 2p': 23.1, 'Ga 2p': 26.9,
    'Ge 3d': 0.58, 'As 3d': 0.69, 'Se 3d': 0.86, 'Br 3d': 1.05, 'Sr 3d': 1.76, 'Y 3d': 2.05, 'Zr 3d': 2.4,
    'Nb 3d': 2.75, 'Mo 3d': 3.15, 'Ru 3d': 4.17, 'Rh 3d': 4.74, 'Pd 3d': 5.26, 'Ag 3d': 6.0, 'Cd 3d': 6.74,
    'In 3d': 7.54, 'Sn 3d': 8.41, 'Sb 3d': 9.34, 'Te 3d': 10.39, 'I 3d': 11.5, 'Cs 3d': 13.9, 'Ba 3d': 15.3,
    'La 3d': 16.8,
    'Hf 4f': 1.68, 'Ta 4f': 1.91, 'W 4f': 2.18, 'Re 4f': 2.43, 'Os 4f': 2.72, 'Ir 4f': 2.98, 'Pt 4f': 3.33,
    'Au 4f': 3.67, 'Hg 4f': 4.05, 'Tl 4f': 4.42, 'Pb 4f': 4.86, 'Bi 4f': 5.31,
}

# typical chemical states: line -> [(label, binding energy of the stronger component, note)]
STATES = {
    'C 1s': [('C–C / C–H', 284.8, 'adventitious and aliphatic carbon; common charge reference'),
             ('C–O', 286.3, 'alcohol, ether'), ('C=O', 287.8, 'carbonyl'), ('O–C=O', 288.9, 'ester, carboxyl'),
             ('Carbonate', 289.8, ''), ('π–π* shake-up', 291.0, 'aromatic and graphitic carbon; a loss feature'),
             ('CF₂', 292.2, 'fluoropolymers'), ('CF₃', 293.5, '')],
    'O 1s': [('Lattice oxide', 530.0, 'metal oxides'), ('Hydroxide / C=O', 531.6, 'also defects and carbonates'),
             ('C–O / SiO₂', 532.8, ''), ('Adsorbed water', 533.6, '')],
    'N 1s': [('Nitride', 397.0, ''), ('Pyridinic / imine', 398.6, ''), ('Amine / amide / pyrrolic', 399.9, ''),
             ('Quaternary / protonated', 401.5, ''), ('Nitrate', 407.0, '')],
    'F 1s': [('Metal fluoride', 684.8, ''), ('C–F (organic)', 688.8, '')],
    'Na 1s': [('Na⁺', 1071.5, '')],
    'Al 2p': [('Al metal', 72.7, ''), ('Al oxide', 74.5, '')],
    'Si 2p': [('Si (elemental)', 99.4, ''), ('Si nitride', 101.8, ''), ('Siloxane / silicone', 102.2, ''),
              ('SiO₂', 103.5, '')],
    'P 2p': [('Phosphide', 129.3, ''), ('Phosphate', 133.3, '')],
    'S 2p': [('Sulfide', 161.6, ''), ('Thiol / thiophene / S–S', 163.7, ''), ('Sulfite', 166.5, ''),
             ('Sulfate', 168.8, '')],
    'Cl 2p': [('Chloride', 198.5, ''), ('C–Cl (organic)', 200.3, '')],
    'K 2p': [('K⁺', 293.0, 'overlaps the C 1s region')],
    'Ca 2p': [('Ca²⁺', 347.2, '')],
    'Ti 2p': [('Ti metal', 454.0, 'asymmetric'), ('TiN', 455.0, ''), ('Ti³⁺', 457.2, ''), ('TiO₂', 458.7, '')],
    'Cr 2p': [('Cr metal', 574.3, 'asymmetric'), ('Cr₂O₃', 576.6, 'multiplet-split'), ('Cr⁶⁺', 579.5, '')],
    'Fe 2p': [('Fe metal', 706.8, 'asymmetric'), ('Fe²⁺ oxide', 709.6, 'multiplet-split; satellite'),
              ('Fe³⁺ oxide', 711.0, 'multiplet-split; satellite')],
    'Co 2p': [('Co metal', 778.2, 'asymmetric'), ('Co oxide', 780.0, 'satellites')],
    'Ni 2p': [('Ni metal', 852.6, 'asymmetric'), ('NiO', 853.8, 'multiplet-split; satellites'),
              ('Ni(OH)₂', 855.8, 'satellites')],
    'Cu 2p': [('Cu metal / Cu⁺', 932.6, 'not separable by binding energy'), ('Cu²⁺', 933.8, 'shake-up 940–945 eV')],
    'Zn 2p': [('Zn / ZnO', 1021.8, 'metal and oxide overlap')],
    'Mo 3d': [('Mo metal', 228.0, 'asymmetric'), ('Mo⁴⁺ (MoO₂, MoS₂)', 229.3, ''), ('Mo⁶⁺ (MoO₃)', 232.6, '')],
    'Ag 3d': [('Ag metal', 368.2, 'asymmetric; common reference')],
    'In 3d': [('In metal', 443.8, ''), ('In₂O₃', 444.4, '')],
    'Sn 3d': [('Sn metal', 485.0, ''), ('SnO₂', 486.7, '')],
    'W 4f': [('W metal', 31.3, 'asymmetric'), ('WS₂', 32.6, ''), ('WO₃', 35.8, '')],
    'Pt 4f': [('Pt metal', 71.1, 'asymmetric'), ('PtO', 72.4, ''), ('PtO₂', 74.5, '')],
    'Au 4f': [('Au metal', 84.0, 'asymmetric; common reference'), ('Au³⁺', 86.0, '')],
}

# calibration references offered in the energy-scale step
REFERENCES = [('C–C / C–H (adventitious carbon)', 284.8), ('Au 4f7/2 (metal)', 84.0), ('Ag 3d5/2 (metal)', 368.2),
              ('Cu 2p3/2 (metal)', 932.6), ('Fermi edge', 0.0)]


@dataclass
class Line:
    element: str
    level: str                 # e.g. '1s', '2p'
    be: float                  # binding energy of the stronger component
    rsf: float                 # sensitivity factor of the whole level (both components for a doublet)
    rsf_main: float            # sensitivity factor of the stronger component alone
    splitting: Optional[float] = None
    ratio: Optional[float] = None
    j_weak: str = ''
    j_strong: str = ''

    @property
    def name(self):
        return f'{self.element} {self.level}'

    @property
    def doublet(self):
        return self.splitting is not None

    def strong(self):
        return f'{self.name}{self.j_strong}' if self.doublet else self.name

    def weak(self):
        return f'{self.name}{self.j_weak}'


def _build():
    lines = {}
    for el in ElementData().xps:
        sym = el.get('symbol')
        a = el.get('alka')
        if not isinstance(a, dict) or sym in ('Refresh', 'Clear'):
            continue
        levels = {}
        for t, be, rsf in zip(a['trans'], a['be'], a['rsf']):
            m = re.match(r'^(\d[spdf])(\d/\d)?$', t)
            if not m or rsf <= 0.001 or be > 1450 or be < 10:
                continue
            levels.setdefault(m.group(1), []).append((m.group(2) or '', float(be), float(rsf)))
        for lev, comps in levels.items():
            name = f'{sym} {lev}'
            letter = lev[-1]
            if letter == 's' or len(comps) < 2:
                j, be, rsf = comps[0]
                lines[name] = Line(sym, lev, be, rsf, rsf)
                continue
            ratio, jw, js = DOUBLET[letter]
            strong = next((c for c in comps if c[0] == js), max(comps, key=lambda c: c[2]))
            weak = next((c for c in comps if c[0] == jw), min(comps, key=lambda c: c[2]))
            split = SPLITTING.get(name, round(abs(weak[1] - strong[1]), 2))
            lines[name] = Line(sym, lev, strong[1], strong[2] + weak[2], strong[2],
                               splitting=split if split > 0 else None, ratio=ratio, j_weak=jw, j_strong=js)
    # the library's state energies are better starting positions than the elemental values
    for name, st in STATES.items():
        if name in lines:
            lines[name].be = st[0][1]
    return lines


LINES = _build()


# kinetic energies of the main Auger lines, by element: {'Ti': [('LMM', 418.0), ...]}
AUGER = {el['symbol']: [(t, float(k)) for t, k, r in zip(el['aes']['trans'], el['aes']['ke'], el['aes']['rsf']) if r > 0.01]
         for el in ElementData().xps if isinstance(el.get('aes'), dict)}
_TRANSITION_3D = {'Sc', 'Ti', 'V', 'Cr', 'Mn', 'Fe', 'Co', 'Ni', 'Cu', 'Zn'}


def partner_width_linked(ln: Line):
    """Should the weaker doublet line share the width of the stronger one by default?

    Not for the 2p levels of the 3d transition metals: their 2p1/2 line is broader than 2p3/2
    (Coster-Kronig decay of the 2p1/2 hole), so its width is fitted separately."""
    return not (ln.level == '2p' and ln.element in _TRANSITION_3D)


def lines_of(element):
    return [ln for ln in LINES.values() if ln.element == element]


def line(name) -> Optional[Line]:
    return LINES.get(name)


def states(name):
    return STATES.get(name, [])


COMMON = {'C', 'O', 'N', 'F', 'Na', 'Mg', 'Al', 'Si', 'P', 'S', 'Cl', 'K', 'Ca', 'Ti', 'V', 'Cr', 'Mn', 'Fe',
          'Co', 'Ni', 'Cu', 'Zn', 'Ga', 'Ge', 'As', 'Se', 'Br', 'Sr', 'Zr', 'Nb', 'Mo', 'Ru', 'Pd', 'Ag', 'Cd',
          'In', 'Sn', 'I', 'Ba', 'La', 'Ce', 'Hf', 'Ta', 'W', 'Ir', 'Pt', 'Au', 'Pb', 'Bi', 'Li', 'B'}
# elements met in most laboratories: used first when labelling a survey scan
EVERYDAY = {'C', 'O', 'N', 'F', 'Na', 'Mg', 'Al', 'Si', 'P', 'S', 'Cl', 'K', 'Ca', 'Ti', 'Cr', 'Mn', 'Fe', 'Co', 'Ni',
            'Cu', 'Zn', 'Mo', 'Ag', 'In', 'Sn', 'W', 'Pt', 'Au', 'Pb'}
_ORDER = [el['symbol'] for el in ElementData().xps if el.get('symbol') not in ('Refresh', 'Clear')]


def principal_level(element):
    """The level normally used for analysis of this element with Al K-alpha."""
    z = _ORDER.index(element) + 1 if element in _ORDER else 0
    if z <= 12:
        return '1s'
    if z <= 30:
        return '2p'
    if z <= 64:
        return '3d'
    if z <= 71:
        return '4d'
    return '4f'


def candidates(lo, hi, peak_at=None, limit=6) -> List[Line]:
    """Core levels that could explain a narrow scan from lo to hi (binding energy), most likely first.

    A line qualifies if its tabulated position lies in the range, allowing chemical shifts of a few eV
    towards higher binding energy.  Ranking favours, in this order: a known chemical state at the
    tallest peak, common elements, the element's principal analytical line, and closeness in energy."""
    lo, hi = min(lo, hi), max(lo, hi)
    ref = peak_at if peak_at is not None else 0.5 * (lo + hi)
    out = []
    for ln in LINES.values():
        if not (lo - 6.0 <= ln.be <= hi + 1.0):
            continue
        d = ref - ln.be                               # chemical shifts are mostly positive
        score = min(abs(d) if d >= 0 else 2.5 * abs(d), 12.0)
        if peak_at is not None:
            pos = [st[1] for st in STATES.get(ln.name, [])]
            if ln.doublet:
                pos += [p + ln.splitting for p in pos]
            if any(abs(peak_at - p) <= 1.2 for p in pos):
                score -= 6.0
        if ln.element in COMMON:
            score -= 5.0
        if ln.level == principal_level(ln.element):
            score -= 4.0
        score -= 0.3 * min(ln.rsf, 5.0)
        out.append((score, ln))
    out.sort(key=lambda t: t[0])
    return [ln for _, ln in out[:limit]]


def search(text) -> List[Line]:
    """Lines matching a typed name such as 'ti', 'Ti 2p' or '2p'."""
    t = text.strip().lower().replace(' ', '')
    if not t:
        return []
    hits = [ln for n, ln in LINES.items() if n.lower().replace(' ', '').startswith(t)]
    hits += [ln for n, ln in LINES.items() if t in n.lower().replace(' ', '') and ln not in hits]
    return sorted(hits, key=lambda ln: (ln.element.lower() != t[:len(ln.element)].lower(), -ln.rsf))[:40]
