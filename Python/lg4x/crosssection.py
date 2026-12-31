"""Sensitivity factors at any photon energy.

Scofield factors hold for Al K-alpha.  At another photon energy they are rescaled with the photoionization
cross-section sigma of the same subshell, as in EX3ms:

    RSF(hv) = RSF(Al K-alpha) x sigma(hv) / sigma(1486.6 eV)

sigma: Yeh and Lindau's atomic calculation (data/cross_sections.txt), linear between the tabulated energies.
The factors are deliberately not renormalised to C 1s = 1 at the new energy: composition only depends on their
ratios, and C 1s cannot be excited below 285 eV.

Angular distribution (optional, ``Geometry``).  Photoelectrons leave each subshell with the distribution

    W = 1 + beta [ P P2(cos theta_E) - (1 - P)/2 P2(cos theta_k) ],      P2(c) = (3 c^2 - 1)/2

P: degree of linear polarisation; theta_E: angle between the polarisation vector (electric field) and the
direction to the analyser; theta_k: angle between the light beam and that direction (only the unpolarised part
uses it).  P = 1 and P = 0 are the two cases of EX3ms (its P = 1 and -0.5).  W is averaged over the acceptance
cone of the analyser, which multiplies P2 by cos(d)(1 + cos(d))/2 for a half-angle d.  The orientation of the
sample does not enter.  The sensitivity factor is multiplied by W.
"""
from __future__ import annotations

import math
import os
from dataclasses import dataclass
from functools import lru_cache
from typing import Optional

import numpy as np

AL_KA = 1486.6
SAME = 1.0                 # eV: a photon energy this close to Al K-alpha needs no correction
NEAR_THRESHOLD = 50.0      # eV above the first tabulated energy / the binding energy: treat with care


@lru_cache(maxsize=1)
def _tables():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'cross_sections.txt')
    out = {}
    with open(path, encoding='utf-8') as f:
        for row in f:
            if row.startswith('#') or '\t' not in row:
                continue
            name, points = row.rstrip('\n').split('\t')
            a = np.array([p.split(':') for p in points.split()], float)
            out[name] = (a[:, 0], a[:, 1], a[:, 2])
    return out


def sigma(line: str, hv: float) -> Optional[float]:
    """Cross-section (Mb) of a level such as 'C 1s'; None outside the tabulated energies or for an unknown level."""
    t = _tables().get(line)
    if t is None or not t[0][0] <= hv <= t[0][-1]:
        return None
    return float(np.interp(hv, t[0], t[1]))


def beta(line: str, hv: float) -> Optional[float]:
    """Asymmetry parameter of a level (2 for s levels); None where there is no cross-section either."""
    t = _tables().get(line)
    if t is None or not t[0][0] <= hv <= t[0][-1]:
        return None
    return float(np.interp(hv, t[0], t[2]))


MAGIC = math.degrees(math.acos(math.sqrt(1 / 3)))      # 54.74 degrees: P2 = 0, no correction
NO_EMISSION = 0.02         # W below this: the level cannot be quantified in this geometry
WEAK_EMISSION = 0.3        # W below this: ruled by acceptance, residual polarisation and elastic scattering
LAB_LINES = (1253.6, AL_KA)


def _p2(degrees):
    return 1.5 * math.cos(math.radians(degrees)) ** 2 - 0.5


@dataclass
class Geometry:
    """Light polarisation and analyser direction for the angular (beta) correction; angles in degrees."""
    enabled: bool = False
    polarisation: float = 1.0        # degree of linear polarisation, 0 to 1
    theta_e: float = MAGIC           # polarisation vector to analyser
    theta_k: float = MAGIC           # light beam to analyser
    acceptance: float = 0.0          # half-angle of the acceptance cone

    def problem(self):
        """Why these values cannot be a real geometry ('' if they can): polarisation is perpendicular to the beam."""
        if 0 < self.polarisation < 1:
            c = math.cos(math.radians(self.theta_e)) ** 2 + math.cos(math.radians(self.theta_k)) ** 2
            if c > 1 + 1e-3:
                return 'The polarisation is perpendicular to the light beam, so these two angles cannot occur together.'
        return ''

    def weight(self, b):
        """W for the asymmetry parameter ``b``: 1 = as many electrons as the average over all directions."""
        d = math.cos(math.radians(self.acceptance))
        p = self.polarisation
        return 1 + b * (p * _p2(self.theta_e) - (1 - p) / 2 * _p2(self.theta_k)) * d * (1 + d) / 2

    def describe(self):
        bits = []
        if self.polarisation > 0:
            bits.append(f'{100 * self.polarisation:.4g} % linear polarisation at {self.theta_e:.4g}° to the analyser')
        if self.polarisation < 1:
            bits.append(('unpolarised light' if self.polarisation == 0 else 'unpolarised part') +
                        f' with the beam at {self.theta_k:.4g}° to the analyser')
        if self.acceptance > 0:
            bits.append(f'acceptance ±{self.acceptance:.4g}°')
        return ', '.join(bits)


def angular(ln, hv, geo: Optional[Geometry]):
    """(beta, W, note) of a level.  beta is None when no correction is made; W is None when the level gives
    almost no electrons in this direction."""
    if geo is None or not geo.enabled:
        return None, 1.0, ''
    b = beta(ln.name, hv) if hv else None
    if b is None:
        return None, 1.0, '' if not hv else f'no angular correction for {ln.name} at {hv:g} eV'
    w = geo.weight(b)
    if w < NO_EMISSION:
        return b, None, f'{ln.name} (β = {b:.2f}) gives almost no electrons in this direction, so it cannot be quantified'
    if w < WEAK_EMISSION:
        return b, w, (f'{ln.name} is weak in this direction (angular factor {w:.2g}); acceptance, incomplete '
                      'polarisation and elastic scattering then decide the result: check it with a known sample')
    if geo.polarisation > 0.5 and any(abs(hv - e) <= 1 for e in LAB_LINES):
        return b, w, f'{hv:g} eV is a laboratory source, but polarised light is set for the angular correction'
    return b, w, ''


def factor(ln, hv: Optional[float]):
    """(sigma(hv) / sigma(Al K-alpha), note) for a library line.

    The factor is None when the level cannot be quantified at this photon energy.  It is 1, with a note, when
    the photon energy is unknown."""
    if not hv:
        return 1.0, 'photon energy unknown: Al Kα factor used'
    if abs(hv - AL_KA) <= SAME:
        return 1.0, ''
    if hv <= ln.be:
        return None, f'{ln.name} cannot be excited at {hv:g} eV'
    t = _tables().get(ln.name)
    s, ref = sigma(ln.name, hv), sigma(ln.name, AL_KA)
    if t is None or not s or not ref:
        lim = f' (tabulated {t[0][0]:g}–{t[0][-1]:g} eV)' if t is not None else ''
        return None, f'no {ln.name} cross-section at {hv:g} eV{lim}'
    near = hv - max(ln.be, t[0][0]) < NEAR_THRESHOLD
    return s / ref, 'close to the threshold: cross-section uncertain' if near else ''
