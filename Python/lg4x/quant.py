"""Atomic-percent quantification across fitted regions.

    N_i = A_i / (S_i * KE_i**n)        atomic % = 100 * N_i / sum(N)

A_i is the summed area of the photoemission peaks of region i (peaks marked as background features
are left out), S_i the relative sensitivity factor (Scofield cross-section for Al K-alpha, C 1s = 1)
and n an optional exponent for the energy dependence of analyser transmission and electron escape
depth (0 = no correction).  Errors are the fit errors of the areas, propagated; they do not include
the uncertainty of the sensitivity factors, which is usually larger (10-20 %).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import List, Optional

import numpy as np

from . import library


@dataclass
class QuantRow:
    spectrum: str
    uid: str
    line: str
    both: bool                       # both spin-orbit components are in the fitted area
    area: float
    area_err: Optional[float]
    rsf: float
    ke: Optional[float]
    amount: float = 0.0
    percent: float = 0.0
    percent_err: Optional[float] = None
    note: str = ''


def covers_both(sp, ln):
    """Does the fit include both spin-orbit components of this line?"""
    if not ln or not ln.doublet or sp.result is None:
        return True
    centres = sorted(p.center for p in sp.result.peaks if p.role == 'peak')
    if len(centres) < 2:
        return False
    tol = max(0.3 * ln.splitting, 0.4)
    return any(abs((b - a) - ln.splitting) < tol for i, a in enumerate(centres) for b in centres[i + 1:])


def quantify(spectra, lines=None, both=None, rsf=None, exponent=0.0) -> List[QuantRow]:
    """Rows for every fitted spectrum with an assigned line.

    lines / both / rsf: optional dicts keyed by spectrum uid to override the assigned line, whether both
    doublet components are counted, and the sensitivity factor."""
    lines, both, rsf = lines or {}, both or {}, rsf or {}
    rows = []
    for sp in spectra:
        r = sp.result
        if r is None or not r.fitted or not r.stats.get('area_total'):
            continue
        name = lines.get(sp.uid, sp.spec.line)
        ln = library.line(name)
        if ln is None:
            continue
        b = both.get(sp.uid, covers_both(sp, ln))
        s = rsf.get(sp.uid, ln.rsf if (b or not ln.doublet) else ln.rsf_main)
        centres = [p.center for p in r.peaks if p.role == 'peak']
        ke = (sp.hv - float(np.mean(centres))) if (sp.hv and centres) else None
        note = ''
        if ln.doublet:
            note = f'both components ({ln.name})' if b else f'{ln.strong()} only'
        rows.append(QuantRow(sp.name, sp.uid, name, b, r.stats['area_total'], r.stats.get('area_total_err'), s, ke,
                             note=note))
    if not rows:
        return rows
    for q in rows:
        corr = (q.ke ** exponent) if (exponent and q.ke and q.ke > 0) else 1.0
        q.amount = q.area / (q.rsf * corr) if q.rsf > 0 else 0.0
    seen = {}
    for q in rows:
        el = q.line.split()[0]
        if el in seen:
            q.note = (q.note + '; ' if q.note else '') + f'{el} is counted in two regions: untick one'
        seen[el] = True
    tot = sum(q.amount for q in rows)
    if tot <= 0:
        return rows
    sig = [(q.amount * q.area_err / q.area) if (q.area_err and q.area > 0) else None for q in rows]
    for i, q in enumerate(rows):
        q.percent = 100 * q.amount / tot
        if all(s is not None for s in sig):
            var = ((tot - q.amount) / tot ** 2) ** 2 * sig[i] ** 2
            var += sum((q.amount / tot ** 2) ** 2 * sig[j] ** 2 for j in range(len(rows)) if j != i)
            q.percent_err = 100 * float(np.sqrt(var))
    return rows
