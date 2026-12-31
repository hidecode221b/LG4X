"""Data model of LG4X: plain dataclasses, no GUI and no lmfit objects.

Everything a fit needs is in a ``FitSpec``; everything it produces is in a ``FitResult``.
Both convert to and from plain dicts (project files, undo).

Limits on fitted values
-----------------------
Every adjustable number is a ``P``.  How far the fit may move it is decided in two levels:

  * a general ``Rule`` per kind of variable, stored in ``FitSpec.rules`` (e.g. "all positions
    may move by +-0.5 eV", "all doublet splittings are held");
  * a local setting on the ``P`` itself, used when ``P.local`` is true.

Both levels offer the same four modes:

    free    limited only by what is physically possible
    hold    not fitted
    range   kept between two absolute values
    delta   kept within +- a deviation from the value at the start of the fit
            (an absolute amount, or a fraction of the value when ``relative`` is set)

``lg4x.engine.limits`` turns the two levels into bounds for the fit.
"""
from __future__ import annotations

import copy
import uuid
from dataclasses import asdict, dataclass, field
from typing import Dict, List, Optional

import numpy as np

MODES = ('free', 'hold', 'range', 'delta')


# --------------------------------------------------------------------------
# adjustable numbers and their limits
# --------------------------------------------------------------------------
@dataclass
class P:
    """One adjustable number with an optional local limit.

    ``P(1.2)`` follows the general rule of its kind.  Giving ``vary=False``, ``min``/``max`` or
    ``delta`` makes the limit local (``local`` is then set automatically)."""
    value: float = 0.0
    vary: bool = True                    # False = held (local)
    min: Optional[float] = None          # local range
    max: Optional[float] = None
    stderr: Optional[float] = None       # filled in after a fit
    delta: Optional[float] = None        # local deviation: value +- delta at the start of the fit
    relative: bool = False               # delta is a fraction of the value
    local: Optional[bool] = None         # None = decide from the fields above

    def __post_init__(self):
        if self.local is None:
            self.local = (not self.vary) or self.min is not None or self.max is not None or self.delta is not None

    @property
    def mode(self):
        """'auto' (follow the general rule), 'free', 'hold', 'range' or 'delta'."""
        if not self.local:
            return 'auto'
        if not self.vary:
            return 'hold'
        if self.delta is not None:
            return 'delta'
        if self.min is not None or self.max is not None:
            return 'range'
        return 'free'

    def set_mode(self, mode, lo=None, hi=None, delta=None, relative=False):
        """Set the local limit; mode 'auto' removes it."""
        self.local = mode != 'auto'
        self.vary = mode != 'hold'
        self.min, self.max = (lo, hi) if mode == 'range' else (None, None)
        self.delta = delta if mode == 'delta' else None
        self.relative = bool(relative) if mode == 'delta' else False
        return self

    def copy(self):
        return copy.copy(self)


@dataclass
class Rule:
    """General limit for one kind of variable (same modes as a local limit, without 'auto')."""
    mode: str = 'free'
    lo: Optional[float] = None
    hi: Optional[float] = None
    delta: Optional[float] = None
    relative: bool = False


# kinds of variables that have a general rule: key -> (name, unit)
VARIABLES = {
    'center': ('Position', 'eV'),
    'fwhm': ('Width (FWHM)', 'eV'),
    'area': ('Area', ''),
    'mix': ('Gaussian–Lorentzian mix', ''),
    'lfwhm': ('Lorentzian width', 'eV'),
    'asym': ('Asymmetry', ''),
    'tail': ('Tail length', 'eV'),
    'split': ('Separation from the linked peak', 'eV'),
    'ratio': ('Area ratio to the linked peak', '×'),
    'wratio': ('Width ratio to the linked peak', '×'),
}
PEAK_FIELDS = ('center', 'fwhm', 'area', 'mix', 'lfwhm', 'asym', 'tail')
LINK_FIELDS = {'link_shift': 'split', 'link_area': 'ratio', 'link_width': 'wratio'}     # Peak field -> rule key


def default_rules() -> Dict[str, Rule]:
    """Peak variables are free; links are exact unless the user lets them vary."""
    rules = {k: Rule('free') for k in PEAK_FIELDS}
    rules.update({k: Rule('hold') for k in LINK_FIELDS.values()})
    return rules


# --------------------------------------------------------------------------
# peaks
# --------------------------------------------------------------------------
# peak shapes offered to the user: key -> (name, one-line description)
SHAPES = {
    'gl': ('Gaussian–Lorentzian', 'Symmetric peak; the usual choice for insulators, polymers and oxides'),
    'voigt': ('Voigt', 'Gaussian (instrument) convolved with Lorentzian (lifetime) widths'),
    'gauss': ('Gaussian', 'Pure Gaussian; broad features and disordered materials'),
    'lorentz': ('Lorentzian', 'Pure Lorentzian; long tails'),
    'doniach': ('Asymmetric (Doniach–Šunjić)', 'Tail towards high binding energy; metals and graphitic carbon'),
    'emg': ('Asymmetric (exponential Gaussian)', 'Gaussian with an exponential tail towards high binding energy '
            '(lmfit ExponentialGaussianModel). Width = the Gaussian part; position = the Gaussian centre, '
            'slightly below the peak top. Finite area, unlike Doniach–Šunjić'),
}
# the shape-specific variable of each shape (shown on the peak card), if any
SHAPE_EXTRA = {'voigt': 'lfwhm', 'doniach': 'asym', 'gl': 'mix', 'emg': 'tail'}


def new_uid():
    return uuid.uuid4().hex[:8]


def _as_p(v):
    """Links may be given as plain numbers; store them as P so they can carry limits."""
    if v is None or isinstance(v, P):
        return v
    if isinstance(v, dict):
        return P(**v)
    return P(float(v))


@dataclass
class Peak:
    uid: str = field(default_factory=new_uid)
    label: str = ''
    shape: str = 'gl'
    center: P = field(default_factory=lambda: P(285.0))
    fwhm: P = field(default_factory=lambda: P(1.2))
    area: P = field(default_factory=lambda: P(1000.0))
    mix: P = field(default_factory=lambda: P(0.3))                  # gl: Lorentzian fraction 0..1
    lfwhm: P = field(default_factory=lambda: P(0.3))               # voigt: Lorentzian FWHM
    asym: P = field(default_factory=lambda: P(0.05))               # doniach: asymmetry
    tail: P = field(default_factory=lambda: P(0.5))                # emg: exponential tail length (eV) = 1/gamma
    # links to a reference peak (spin-orbit partner, chemical shift, common width); each is a P, so a
    # link can be exact (the default rule), or vary within a range or a deviation
    link_to: Optional[str] = None
    link_area: Optional[P] = None          # area   = link_area  x reference area
    link_shift: Optional[P] = None         # centre = reference centre + link_shift
    link_width: Optional[P] = None         # FWHM   = link_width x reference FWHM
    role: str = 'peak'                     # 'peak' (photoemission line) or 'feature' (loss / background structure)
    color: int = 0

    def __post_init__(self):
        self.link_area, self.link_shift, self.link_width = (_as_p(self.link_area), _as_p(self.link_shift),
                                                            _as_p(self.link_width))

    def name(self, index=None):
        return self.label or (f'Peak {index + 1}' if index is not None else 'Peak')

    def unlink(self):
        self.link_to = self.link_area = self.link_shift = self.link_width = None

    def fields(self):
        """Names of the variables this peak's shape uses."""
        extra = SHAPE_EXTRA.get(self.shape)
        return ('center', 'fwhm', 'area') + ((extra,) if extra else ())


# --------------------------------------------------------------------------
# backgrounds
# --------------------------------------------------------------------------
# backgrounds offered to the user: key -> (name, when to use it)
BACKGROUNDS = {
    'active_shirley': ('Shirley, fitted with the peaks',
                       'Recommended for most core levels. The step under each peak is optimised together with the '
                       'peaks, so the error bars include the background.'),
    'shirley': ('Shirley, subtracted first',
                'The classic iterative Shirley. Simple and widely reported, but its own noise is not in the error bars.'),
    'narrow_shirley': ('Narrow-Shirley + Tougaard (wide ranges)',
                       'For ranges that run 20 eV or more beyond the peaks: a Shirley step that fades out away from '
                       'the peak, on top of a Tougaard inelastic background.'),
    'tougaard': ('Tougaard (universal)',
                 'Inelastic-scattering background from the measured spectrum; needs a wide range on the high '
                 'binding-energy side.'),
    'linear': ('Straight line',
               'For peaks on a flat or evenly sloping baseline with no step, and for weak peaks on a strong slope.'),
    'none': ('Constant', 'A flat baseline only.'),
    'fermi': ('Fermi edge', 'Fits a Fermi–Dirac step (valence band edge of a metal) instead of peaks.'),
    'vbm': ('Valence band maximum (two-line crossing)',
            'Finds where a straight line through the leading edge meets a straight line through the baseline.'),
    'cutoff': ('Secondary-electron cutoff (two-line crossing)',
               'Finds where a straight line through the cutoff edge meets the baseline; gives the work function '
               'when the photon energy is known.'),
    'arctan': ('Arctangent step (NEXAFS)',
               'Absorption-edge step with long tails, under the resonance peaks of a NEXAFS spectrum.'),
    'erf': ('Error-function step (NEXAFS)',
            'Absorption-edge step broadened by the instrument (Gaussian), under the resonance peaks of a NEXAFS '
            'spectrum.'),
}
# order and grouping in the background menu
BACKGROUND_GROUPS = [('Core levels', ['active_shirley', 'shirley', 'narrow_shirley', 'tougaard', 'linear', 'none']),
                     ('Edges', ['fermi', 'vbm', 'cutoff']),
                     ('NEXAFS', ['arctan', 'erf'])]
ONSET_KINDS = ('vbm', 'cutoff')          # analysed by two-line crossing, not by a peak fit
STEP_KINDS = ('arctan', 'erf')

# variables of the backgrounds: engine name -> (name for the user, unit)
BG_VARIABLES = {
    'offset': ('Baseline level', ''), 'k': ('Shirley step', '1/eV'), 'B': ('Tougaard B', 'eV²'),
    's': ('Narrow-Shirley step', '1/eV'), 'Tw': ('Narrow-Shirley width', 'eV'), 'sd': ('Narrow-Shirley decay', 'eV'),
    'y_a': ('Line start', ''), 'y_b': ('Line end', ''),
    'amp': ('Step height', ''), 'ef': ('Fermi level', 'eV'), 'kt': ('Thermal width kT', 'eV'),
    'gw': ('Resolution (Gaussian FWHM)', 'eV'), 'pos': ('Step position', 'eV'), 'wid': ('Step width', 'eV'),
    'C': ('Tougaard C', 'eV²'), 'Cp': ('Tougaard C′', ''), 'D': ('Tougaard D', 'eV²'),
    'c0': ('Polynomial coefficient 0', ''), 'c1': ('Polynomial coefficient 1', ''),
    'c2': ('Polynomial coefficient 2', ''), 'c3': ('Polynomial coefficient 3', ''),
    'd1': ('Occupied-side slope d1', '1/eV'), 'd2': ('Occupied-side curvature d2', '1/eV²'),
    'd3': ('Occupied-side cubic term d3', '1/eV³'),
}
# Fermi edge: degree of the density-of-states polynomial that multiplies the Fermi-Dirac step
DOS_DEGREES = {0: 'Flat (Fermi–Dirac step only)', 1: 'Linear', 2: 'Quadratic', 3: 'Cubic'}
# which of them each background uses, in the order they are shown (the Tougaard ones only when the
# background is Tougaard or has its Tougaard part switched on)
BG_KIND_VARIABLES = {
    'active_shirley': ('k', 'B', 'C', 'Cp', 'D', 'offset'),
    'narrow_shirley': ('s', 'Tw', 'sd', 'B', 'C', 'Cp', 'D', 'offset'),
    'shirley': (), 'tougaard': ('B', 'C', 'Cp', 'D'), 'linear': ('y_a', 'y_b'), 'none': ('offset',),
    'fermi': ('amp', 'ef', 'kt', 'gw', 'offset'), 'arctan': ('amp', 'pos', 'wid', 'offset'),
    'erf': ('amp', 'pos', 'wid', 'offset'), 'vbm': (), 'cutoff': (),
}

# Start values and constants that apply unless the user sets others in "Background settings".
#   Tougaard cross-section:  K(T) = B T / ((C + C' T^2)^2 + D T^2)
#   universal: B = 2866 eV^2, C = 1643 eV^2, C' = 1, D = 0 (D = 1 changes K by less than 0.02 %);
#   three-parameter forms use C' = -1 with material-specific B, C and D.
TOUGAARD_VARIABLES = ('B', 'C', 'Cp', 'D')
TOUGAARD_DEFAULTS = {'B': 2866.0, 'C': 1643.0, 'Cp': 1.0, 'D': 1.0}
BG_CONSTANTS = ('C', 'Cp', 'D')                   # set by the user, never fitted
NS_DEFAULTS = {'Tw': 20.0, 'sd': 5.0}             # narrow-Shirley width and decay, eV
BG_DEFAULTS = dict(TOUGAARD_DEFAULTS, **NS_DEFAULTS)

# the optional smooth curve added to a background: key -> (name, description)
CURVES = {
    'natural': ('Spline through the points',
                'A natural cubic spline that passes through every point.'),
    'bspline': ('B-spline (control points)',
                'A smooth B-spline of degree 1 to 3 that is pulled towards the points without passing through them; '
                'gentler than the spline through the points.'),
    'poly': ('Polynomial',
             'A polynomial of degree 1 to 3 over the fit range; needs no points.'),
}


@dataclass
class SplineNode:
    """A point of the spline baseline: energy and height above (or below) the base background."""
    x: float
    h: float = 0.0
    stderr: Optional[float] = None


@dataclass
class Background:
    kind: str = 'active_shirley'
    avg: int = 5                            # points averaged at each end
    extrinsic: Optional[bool] = None        # add a fitted Tougaard term (None = default of the kind)
    params: Dict[str, P] = field(default_factory=dict)   # optional start values / holds, by engine name
    side: int = 1                           # Fermi edge and steps: +1 = rises towards higher energy (see engine)
    # optional smooth curve added to any background (Auger overlap, loss structure, ...)
    spline: bool = False
    spline_fit: bool = True                 # fit the heights / coefficients (False: keep them as set)
    nodes: List[SplineNode] = field(default_factory=list)
    spline_kind: str = 'natural'            # key of CURVES
    spline_degree: int = 3                  # B-spline and polynomial: 1, 2 or 3
    dos_degree: int = 0                     # Fermi edge: polynomial (0-3) of the occupied side, times the FD step

    def use_extrinsic(self):
        if self.extrinsic is not None:
            return self.extrinsic
        return self.kind == 'narrow_shirley'

    def use_spline(self):
        """Is the added curve active?  A polynomial needs no points; the splines need at least two."""
        if not self.spline or self.kind in ONSET_KINDS:
            return False
        return self.spline_kind == 'poly' or len(self.nodes) >= 2

    def dos_order(self):
        return int(min(max(int(self.dos_degree or 0), 0), 3))

    def use_extrinsic_kind(self):
        return self.kind in ('active_shirley', 'narrow_shirley') and self.use_extrinsic()

    def tougaard_constants(self):
        """(C, C', D) of the Tougaard cross-section: the user's values, else the defaults."""
        return tuple(self.params[n].value if n in self.params else TOUGAARD_DEFAULTS[n] for n in BG_CONSTANTS)

    def variables(self):
        """Engine names of the variables this background has, in display order."""
        tougaard = self.kind == 'tougaard' or self.use_extrinsic_kind()
        names = [n for n in BG_KIND_VARIABLES.get(self.kind, ()) if tougaard or n not in TOUGAARD_VARIABLES]
        if self.kind == 'fermi':
            names += [f'd{k}' for k in range(1, self.dos_order() + 1)]
        if self.use_spline() and self.spline_kind == 'poly':
            names += [f'c{j}' for j in range(min(max(int(self.spline_degree), 1), 3) + 1)]
        return names


@dataclass
class Options:
    method: str = 'leastsq'                 # leastsq | least_squares | nelder
    weighting: str = 'auto'                 # auto | poisson | none
    multistart: bool = True
    share_shape: bool = True                # Gaussian-Lorentzian peaks share one fitted mix
    link_first: bool = True                 # new peaks follow the first peak: same FWHM, fixed distance
    fix_at_bound: bool = True
    band: bool = True


@dataclass
class FitSpec:
    x0: Optional[float] = None              # fit range on the displayed scale (None = whole spectrum)
    x1: Optional[float] = None
    shift: float = 0.0                      # energy-scale correction: BE_corrected = BE_measured + shift
    line: str = ''                          # assigned core level, e.g. 'C 1s' (for the library and quantification)
    background: Background = field(default_factory=Background)
    peaks: List[Peak] = field(default_factory=list)
    options: Options = field(default_factory=Options)
    rules: Dict[str, Rule] = field(default_factory=default_rules)

    # ---- helpers
    def peak(self, uid):
        for p in self.peaks:
            if p.uid == uid:
                return p
        return None

    def index(self, uid):
        for i, p in enumerate(self.peaks):
            if p.uid == uid:
                return i
        return -1

    # ---- "new peaks follow the first peak" (options.link_first)
    def anchor(self):
        """The first peak of the model that follows no other peak: the one new peaks are linked to."""
        for p in self.peaks:
            if p.role == 'peak' and p.link_to is None:
                return p
        return None

    @staticmethod
    def follows_first_pattern(pk):
        """A link made by link_first: same width and a fixed distance, no area ratio (a doublet partner has one)."""
        return pk.link_to is not None and pk.link_area is None and pk.link_shift is not None and pk.link_width is not None

    def follow_first(self, pk):
        """Link ``pk`` to the first peak: FWHM ratio 1 and the present distance, both exact under the default
        link rules.  Only a free photoemission peak is linked; returns True when a link was made."""
        a = self.anchor()
        if a is None or a is pk or pk.role != 'peak' or pk.link_to is not None:
            return False
        pk.link_to = a.uid
        pk.link_shift = P(round(pk.center.value - a.center.value, 4))
        pk.link_width = P(1.0)
        pk.link_area = None
        return True

    @staticmethod
    def is_partner(pk):
        """A doublet partner: linked to its main line with an area ratio."""
        return pk.link_to is not None and pk.link_area is not None

    @staticmethod
    def partner_width(fixed_ratio, link_first):
        """Width link of a new doublet partner.  ``fixed_ratio``: the line keeps one width for both components
        (ratio 1, exact).  Otherwise (2p of the 3d metals, broader 2p1/2) the width is free when peaks are
        independent; when new peaks follow the first peak it becomes a fitted ratio 0.8-2.0 to the main line,
        shared by all partners in the fit, so every width still depends on the first peak."""
        if fixed_ratio:
            return P(1.0)
        return P(1.0, min=0.8, max=2.0) if link_first else None

    def link_all_to_first(self):
        """Link every free peak to the first peak (used when the option is switched on); doublet partners
        without a width link get the shared, fitted width ratio to their main line."""
        n = sum(self.follow_first(p) for p in list(self.peaks))
        for p in self.peaks:
            if self.is_partner(p) and p.link_width is None:
                p.link_width = self.partner_width(False, True)
                n += 1
        return n

    def unlink_from_first(self):
        """Remove the links that ``follow_first`` makes (doublet partners and other links stay)."""
        a = self.anchor()
        n = 0
        for p in self.peaks:
            if a is not None and p.link_to == a.uid and self.follows_first_pattern(p):
                p.unlink()
                n += 1
        return n

    def rule(self, key) -> Rule:
        return self.rules.get(key) or default_rules()[key]

    def copy(self):
        return copy.deepcopy(self)

    def to_dict(self):
        return asdict(self)

    @staticmethod
    def from_dict(d):
        """Rebuild from ``to_dict`` output; also reads project files of version 1.00 (links stored as numbers,
        no rules, no spline)."""
        d = copy.deepcopy(d)
        bg = dict(d.get('background', {}))
        bg['params'] = {k: P(**v) for k, v in bg.get('params', {}).items()}
        bg['nodes'] = [SplineNode(**n) for n in bg.get('nodes', [])]
        peaks = []
        for pk in d.get('peaks', []):
            for k in PEAK_FIELDS:
                if isinstance(pk.get(k), dict):
                    pk[k] = P(**pk[k])
            peaks.append(Peak(**pk))                    # links: dict or number -> P in Peak.__post_init__
        rules = default_rules()
        rules.update({k: Rule(**v) for k, v in d.get('rules', {}).items()})
        return FitSpec(x0=d.get('x0'), x1=d.get('x1'), shift=d.get('shift', 0.0), line=d.get('line', ''),
                       background=Background(**bg), peaks=peaks, options=Options(**d.get('options', {})), rules=rules)


# --------------------------------------------------------------------------
# results
# --------------------------------------------------------------------------
@dataclass
class PeakResult:
    uid: str
    label: str
    shape: str
    role: str
    center: float
    center_err: Optional[float]
    fwhm: float
    fwhm_err: Optional[float]
    height: float
    height_err: Optional[float]
    area: float
    area_err: Optional[float]
    percent: float
    percent_err: Optional[float]
    linked: str = ''


@dataclass
class Note:
    level: str            # 'good' | 'info' | 'warn' | 'bad'
    text: str
    action: str = ''      # optional action id the interface can offer
    data: dict = field(default_factory=dict)


@dataclass
class FitResult:
    fitted: bool                                  # False for a preview (no optimisation)
    x: np.ndarray = None
    y: np.ndarray = None
    fit: np.ndarray = None
    background: np.ndarray = None
    bg_extrinsic: Optional[np.ndarray] = None     # Tougaard part of an active background
    components: Dict[str, np.ndarray] = field(default_factory=dict)   # uid -> curve (without background)
    residual: np.ndarray = None
    weights: Optional[np.ndarray] = None
    band: Optional[np.ndarray] = None             # 2-sigma half-width of the fit curve
    peaks: List[PeakResult] = field(default_factory=list)
    params: Dict[str, tuple] = field(default_factory=dict)     # engine name -> (value, stderr, vary, expr)
    stats: dict = field(default_factory=dict)
    notes: List[Note] = field(default_factory=list)
    correlations: List[tuple] = field(default_factory=list)   # (name a, name b, r)
    report: str = ''
    spec: Optional[FitSpec] = None                # the specification with fitted values written back
    success: bool = True
    message: str = ''
    extra: dict = field(default_factory=dict)     # analysis-specific drawing data (e.g. the two lines of an onset)


# --------------------------------------------------------------------------
# spectra
# --------------------------------------------------------------------------
AXES = {'BE': 'Binding energy', 'KE': 'Kinetic energy', 'PE': 'Photon energy'}


DEFAULT_WF = 4.0        # eV: analyser work function assumed for kinetic-energy data whose file gives none


@dataclass
class Spectrum:
    """A measured spectrum.

    ``x`` is always the measured axis, of type ``axis`` ('BE', 'KE' or 'PE').  Kinetic-energy data are
    shown and fitted in binding energy as soon as the photon energy ``hv`` is known:

        BE = hv - KE - wf          (wf: analyser work function; default DEFAULT_WF = 4 eV, 0 when the file
                                    says the kinetic energies already include it)

    ``xc()`` returns the displayed, corrected axis; all fitting uses it."""
    name: str
    x: np.ndarray
    y: np.ndarray
    axis: str = 'BE'
    hv: Optional[float] = None
    source: str = ''
    unit: str = ''
    meta: dict = field(default_factory=dict)
    spec: FitSpec = field(default_factory=FitSpec)
    result: Optional[FitResult] = None
    uid: str = field(default_factory=new_uid)
    wf: float = 4.0                     # = DEFAULT_WF; only used for kinetic-energy data

    def shown_axis(self):
        """Axis type of the displayed scale: KE data with a photon energy are shown as BE."""
        return 'BE' if (self.axis == 'KE' and self.hv is not None) else self.axis

    def is_be(self):
        return self.shown_axis() == 'BE'

    def xc(self):
        """Energy axis on the displayed, corrected scale."""
        x = np.asarray(self.x, float)
        if self.axis == 'KE' and self.hv is not None:
            return self.hv - x - self.wf + self.spec.shift
        if self.axis == 'KE':
            return x - self.spec.shift          # a charging shift lowers kinetic energies
        return x + self.spec.shift

    def axis_label(self):
        return AXES[self.shown_axis()] + ' (eV)'
