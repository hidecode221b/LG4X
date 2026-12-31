"""Backgrounds.

Each background is a small class with two methods:

    static(ctx)   -> array subtracted from the data before the fit (zeros if nothing is subtracted)
    compose(ctx)  -> the lmfit model of everything that is fitted: the peaks plus this background's
                     own terms.  It adds its parameters with ``ctx.bg_param`` and may return None when
                     there is nothing to fit.

``REGISTRY`` maps the key used in ``FitSpec.background.kind`` to an instance.  To add a background:
write a class here, register it, and add its name and description to ``lg4x.model.BACKGROUNDS``.

Background parameters have plain names (offset, k, B, ...).  A model function's own prefixed
parameter is tied to the plain one with ``ctx.alias``, so user settings, results and reports all use
the plain names.

The spline baseline (``add_spline``) is not a background of its own: it is a smooth correction that
can be added to any of them.
"""
from __future__ import annotations

import inspect

import numpy as np
from lmfit import Model
from lmfit.model import CompositeModel
from scipy.interpolate import BSpline, CubicSpline

import xpspy as xp
from ..model import NS_DEFAULTS, TOUGAARD_DEFAULTS
from .context import FitContext



# --------------------------------------------------------------------------
# small model functions
# --------------------------------------------------------------------------
def _const(x, c=0.0):
    return np.full(len(x), float(c))


def _carrier(x, k=0.0):
    """Carries one background parameter into the operator of a CompositeModel."""
    return np.full(len(x), float(k))


def _carrier3(x, s=0.0, Tw=5.0, sd=5.0):
    """Carries the three narrow-Shirley parameters into the operator of a CompositeModel."""
    out = np.zeros(max(len(x), 3))
    out[0], out[1], out[2] = s, Tw, sd
    return out[:len(x)] if len(x) >= 3 else out


def _sum(models):
    total = None
    for m in models:
        total = m if total is None else total + m
    return total


def _plus(a, b):
    if a is None:
        return b
    return a if b is None else a + b


def _offset(ctx: FitContext, default):
    """A constant baseline level, as the parameter 'offset'."""
    ctx.bg_param('offset', default, baseline=True)
    ctx.alias('bgo_c', 'offset')
    return Model(_const, prefix='bgo_')


# --------------------------------------------------------------------------
# base class
# --------------------------------------------------------------------------
class BackgroundModel:
    key = ''

    def static(self, ctx: FitContext):
        return np.zeros_like(ctx.y)

    def compose(self, ctx: FitContext):
        return _sum(ctx.peak_models)


# --------------------------------------------------------------------------
# subtracted before the fit
# --------------------------------------------------------------------------
class Shirley(BackgroundModel):
    """Iterative Shirley (Proctor-Sherwood), subtracted before the fit."""
    key = 'shirley'

    def static(self, ctx):
        return ctx.shirley


def _note_kernel(ctx):
    """Record the Tougaard constants in use (for the report and for reproduction elsewhere)."""
    C, Cp, D = ctx.spec.background.tougaard_constants()
    ctx.stats['tougaard_kernel'] = {'C': C, 'Cp': Cp, 'D': D}
    return C, Cp, D


class Tougaard(BackgroundModel):
    """Static Tougaard:  BG(E) = y_r + B x (kernel K convolved with y - y_r),  K(T) = T / ((C + C' T^2)^2 + D T^2).

    By default B is solved so that the background meets the loss-side end of the range.  When the user
    holds B (Background settings), the held value is used as it is."""
    key = 'tougaard'

    def static(self, ctx):
        bg = ctx.spec.background
        C, Cp, D = _note_kernel(ctx)
        user = bg.params.get('B')
        held = user is not None and not user.vary
        B0 = user.value if user is not None else TOUGAARD_DEFAULTS['B']
        curve, B = xp.tougaard_calculate(ctx.x, ctx.y, B0, C, Cp, D, n_avg=bg.avg, loss_first=ctx.loss_first, fix_b=held)
        ctx.stats.update(tougaard_B=float(B), tougaard_B_matched=not held)
        return curve


# --------------------------------------------------------------------------
# simple fitted baselines
# --------------------------------------------------------------------------
class Constant(BackgroundModel):
    key = 'none'

    def compose(self, ctx):
        return _plus(_sum(ctx.peak_models), _offset(ctx, min(ctx.y_loss, ctx.y_noloss)))


class Linear(BackgroundModel):
    """A straight line given by its values y_a, y_b at the two ends of the range (well conditioned,
    unlike slope and intercept at energies of hundreds of eV)."""
    key = 'linear'

    def compose(self, ctx):
        xa, xb = float(ctx.x[0]), float(ctx.x[-1])

        def line(x, y_a=0.0, y_b=0.0):
            return y_a + (y_b - y_a) * (np.asarray(x, float) - xa) / (xb - xa)
        ya0, yb0 = (ctx.y_loss, ctx.y_noloss) if ctx.loss_first else (ctx.y_noloss, ctx.y_loss)
        ctx.bg_param('y_a', ya0, baseline=True)
        ctx.bg_param('y_b', yb0, baseline=True)
        ctx.alias('bgl_y_a', 'y_a')
        ctx.alias('bgl_y_b', 'y_b')
        return _plus(_sum(ctx.peak_models), Model(line, prefix='bgl_'))


# --------------------------------------------------------------------------
# generated by the fitted peaks ("active")
# --------------------------------------------------------------------------
class _PeakGenerated(BackgroundModel):
    """Common part of the backgrounds computed from the fitted peaks.

    Peaks with role 'peak' generate the background; 'feature' peaks do not.  An optional Tougaard term
    computed from the measured spectrum (the extrinsic part) is fitted underneath."""

    def _carrier_and_operator(self, ctx, k0):
        raise NotImplementedError

    def compose(self, ctx):
        bg = ctx.spec.background
        peaks = ctx.spec.peaks
        linked = [i for i, pk in enumerate(peaks) if pk.role == 'peak']
        unlinked = [i for i in range(len(peaks)) if i not in linked]
        extrinsic = bg.use_extrinsic()
        k0 = ctx.shirley_k * (0.5 if extrinsic else 1.0)      # split the step between the two parts
        model = _offset(ctx, ctx.y_noloss)
        if linked:
            carrier, operator = self._carrier_and_operator(ctx, k0)
            composite = CompositeModel(_sum([ctx.peak_models[i] for i in linked]), carrier, operator)
            ctx.groups.append((composite, linked))
            model = model + composite
        model = _plus(model, _sum([ctx.peak_models[i] for i in unlinked]))
        if extrinsic:
            model = model + self._extrinsic(ctx)
        ctx.stats['extrinsic'] = bool(extrinsic)
        return model

    @staticmethod
    def _extrinsic(ctx):
        """B x (Tougaard kernel convolved with the measured spectrum above its no-loss level)."""
        C, Cp, D = _note_kernel(ctx)
        ctx.state['tougaard'] = xp.tougaard_convolve(ctx.x, ctx.y - ctx.y_noloss, C, Cp, D, ctx.loss_first)

        def tougaard(x, B=0.0):
            return B * ctx.state['tougaard']
        ctx.bg_param('B', TOUGAARD_DEFAULTS['B'], lo=0.0)
        ctx.alias('bgt_B', 'B')
        return Model(tougaard, prefix='bgt_')


class ActiveShirley(_PeakGenerated):
    """offset + k x (integral of the linked peaks from the no-loss end)."""
    key = 'active_shirley'

    def _carrier_and_operator(self, ctx, k0):
        x, lf = ctx.x, ctx.loss_first
        ctx.bg_param('k', k0)
        ctx.alias('bgk_k', 'k')
        return Model(_carrier, prefix='bgk_'), lambda p, kv: p + kv[0] * xp.shirley_peak_basis(x, p, lf)


class NarrowShirley(_PeakGenerated):
    """Herrera-Gomez et al., J. Phys. Chem. C 129 (2025) 22624: a Shirley step that is flat up to Tw
    beyond the peak and then decays as a Gaussian of width sd."""
    key = 'narrow_shirley'

    def _carrier_and_operator(self, ctx, k0):
        x, lf, span, dx = ctx.x, ctx.loss_first, ctx.span, ctx.dx
        ctx.bg_param('s', k0, lo=0.0)
        ctx.bg_param('Tw', NS_DEFAULTS['Tw'], lo=0.0, hi=max(10 * span, 2 * NS_DEFAULTS['Tw']))
        # a decay much narrower than a peak would turn the "background" into a copy of the peak
        ctx.bg_param('sd', NS_DEFAULTS['sd'], lo=max(5 * dx, 1.0), hi=max(10 * span, 2 * NS_DEFAULTS['sd']))
        for name in ('s', 'Tw', 'sd'):
            ctx.alias('bgk_' + name, name)
        return (Model(_carrier3, prefix='bgk_'),
                lambda p, kv: p + kv[0] * xp.ns_peak_basis(x, p, kv[1], kv[2], lf))


# --------------------------------------------------------------------------
# edges and steps
# --------------------------------------------------------------------------
def _fermi_factory(q, order):
    """lmfit model function of the Fermi edge with a density polynomial of the given order (0-3).

    Separate signatures per order, so lmfit only creates the parameters that are used."""
    if order == 0:
        def fermi(x, amp=1.0, ef=0.0, kt=0.02585, gw=0.0):
            return xp.fermi_dirac_conv(x, amp, ef, kt, q, gw)
    elif order == 1:
        def fermi(x, amp=1.0, ef=0.0, kt=0.02585, gw=0.0, d1=0.0):
            return xp.fermi_dirac_conv(x, amp, ef, kt, q, gw, (d1,))
    elif order == 2:
        def fermi(x, amp=1.0, ef=0.0, kt=0.02585, gw=0.0, d1=0.0, d2=0.0):
            return xp.fermi_dirac_conv(x, amp, ef, kt, q, gw, (d1, d2))
    else:
        def fermi(x, amp=1.0, ef=0.0, kt=0.02585, gw=0.0, d1=0.0, d2=0.0, d3=0.0):
            return xp.fermi_dirac_conv(x, amp, ef, kt, q, gw, (d1, d2, d3))
    return fermi


class FermiEdge(BackgroundModel):
    """Fermi edge: two polynomials, as in EX3ms.

        I(E) = G(gw) * [ amp (1 + d1 s + d2 s^2 + d3 s^3) FD(E; ef, kT) ]  +  baseline(E)

    G(gw): Gaussian of FWHM gw (resolution), applied by numerical convolution to the whole bracket.
    FD: Fermi-Dirac occupation; s = depth below the Fermi level in eV (positive on the occupied side).
    The bracket's polynomial (``Background.dos_degree``, 0-3) is the slope of the valence-band density of
    states; it only acts where states are occupied.  The baseline is the constant ``offset`` or, with
    "Add a baseline curve -> Polynomial", a polynomial over the whole range: the slope on the empty side
    (higher-order light, scattered light, detector background) that continues under the occupied side.

    kT is held at the sample temperature by default, so the Gaussian width gw gives the resolution."""
    key = 'fermi'

    def compose(self, ctx):
        bg = ctx.spec.background
        q = xp.fermi_q(ctx.be_axis, bg.side)
        amp0, ef0, _ = xp.fermi_guess(ctx.x, ctx.y, q)
        gw_user = bg.params.get('gw')
        use_gw = gw_user is None or gw_user.vary or (gw_user.value or 0) > 0

        order = bg.dos_order()
        fermi = _fermi_factory(q, order)
        ctx.bg_param('amp', amp0, lo=0.0)
        ctx.bg_param('ef', ef0)
        ctx.bg_param('kt', 0.02585, lo=1e-4, default_vary=False)
        if use_gw:
            start = gw_user.value if (gw_user is not None and gw_user.value > 0) else max(5 * ctx.dx, 0.05)
            ctx.pars.add('gw', value=start, vary=bool(ctx.fit and (gw_user is None or gw_user.vary)), min=0.0)
        else:
            ctx.pars.add('gw', value=0.0, vary=False, min=0.0)
        dos = [f'd{k}' for k in range(1, order + 1)]
        for name in dos:
            ctx.bg_param(name, 0.0, lo=-50.0, hi=50.0)
        for name in ('amp', 'ef', 'kt', 'gw', *dos):
            ctx.alias('bgf_' + name, name)
        ctx.stats['dos_degree'] = order
        model = Model(fermi, prefix='bgf_') + _offset(ctx, min(ctx.y_loss, ctx.y_noloss))
        return _plus(_sum(ctx.peak_models), model)


class Step(BackgroundModel):
    """Absorption-edge step under NEXAFS resonances, on a constant baseline.

        arctan:  amp x (1/2 + arctan(t)/pi)        t = side x (E - pos) / wid
        erf:     amp x (1 + erf(t)) / 2

    side = +1 rises towards higher energy.  For erf, wid is not a Gaussian sigma: the edge derivative is
    a Gaussian of FWHM 1.665 wid; for arctan it is a Lorentzian of half-width wid."""

    def __init__(self, form):
        self.key = self.form = form

    def compose(self, ctx):
        side = -1.0 if ctx.spec.background.side < 0 else 1.0
        form = self.form
        amp0, pos0, wid0 = xp.step_guess(ctx.x, ctx.y, side)

        def step(x, amp=1.0, pos=0.0, wid=1.0):
            return xp.step_edge(x, amp, pos, wid, form, side)
        ctx.bg_param('amp', max(amp0, 1e-9), lo=0.0)
        ctx.bg_param('pos', pos0, lo=float(np.min(ctx.x)), hi=float(np.max(ctx.x)))
        ctx.bg_param('wid', min(wid0, 1.0), lo=max(ctx.dx / 5, 1e-3), hi=ctx.span)
        for name in ('amp', 'pos', 'wid'):
            ctx.alias('bgs_' + name, name)
        model = Model(step, prefix='bgs_') + _offset(ctx, min(ctx.y_loss, ctx.y_noloss))
        return _plus(_sum(ctx.peak_models), model)


REGISTRY = {b.key: b for b in (ActiveShirley(), Shirley(), NarrowShirley(), Tougaard(), Linear(), Constant(),
                               FermiEdge(), Step('arctan'), Step('erf'))}


# --------------------------------------------------------------------------
# added baseline curve (optional, on top of any background)
# --------------------------------------------------------------------------
def spline_basis(x, node_x):
    """Matrix B with curve(x) = B @ heights, for a natural cubic spline through the nodes.

    Beyond the outermost nodes the curve keeps the value of the end node.  Two nodes give a straight
    line between them."""
    x = np.asarray(x, float)
    node_x = np.asarray(node_x, float)
    xc = np.clip(x, node_x[0], node_x[-1])
    B = np.zeros((len(x), len(node_x)))
    for k in range(len(node_x)):
        unit = np.zeros(len(node_x))
        unit[k] = 1.0
        if len(node_x) == 2:
            B[:, k] = np.interp(xc, node_x, unit)
        else:
            B[:, k] = CubicSpline(node_x, unit, bc_type='natural')(xc)
    return B


def bspline_knots(node_x, degree):
    """Clamped knot vector for a B-spline with one control point per node.

    The end knots are repeated degree + 1 times; each interior knot is the mean of ``degree``
    consecutive inner node energies (de Boor's averaging), so the control points sit near their
    nodes.  The degree is lowered when there are too few nodes for it.  Returns (knots, degree)."""
    node_x = np.asarray(node_x, float)
    n = len(node_x)
    k = int(max(1, min(degree, n - 1)))
    inner = [float(np.mean(node_x[j:j + k])) for j in range(1, n - k)]
    return np.concatenate([[node_x[0]] * (k + 1), inner, [node_x[-1]] * (k + 1)]), k


def bspline_basis(x, node_x, degree):
    """Matrix B with curve(x) = B @ control values, for a clamped B-spline (see ``bspline_knots``).

    The curve starts and ends on the first and last control value and stays inside the range of the
    control values; beyond the outermost nodes it keeps the end value."""
    node_x = np.asarray(node_x, float)
    knots, k = bspline_knots(node_x, degree)
    xc = np.clip(np.asarray(x, float), node_x[0], node_x[-1])
    return BSpline(knots, np.eye(len(node_x)), k, extrapolate=False)(xc)


def poly_basis(x, degree):
    """Matrix B with curve(x) = B @ (c0 .. c_degree) = sum of c_j u^j, where u runs from -1 to +1 over
    the fit range:  u = (2 x - (x_min + x_max)) / (x_max - x_min)."""
    x = np.asarray(x, float)
    lo, hi = float(np.min(x)), float(np.max(x))
    u = (2 * x - (lo + hi)) / (hi - lo)
    return np.stack([u ** j for j in range(int(degree) + 1)], axis=1)


def spline_nodes(ctx: FitContext):
    """The nodes inside the fit range, sorted by energy (needs at least two, at distinct energies)."""
    lo, hi = float(np.min(ctx.x)), float(np.max(ctx.x))
    nodes = sorted((n for n in ctx.spec.background.nodes if lo - 1e-9 <= n.x <= hi + 1e-9), key=lambda n: n.x)
    out = []
    for n in nodes:
        if not out or n.x - out[-1].x > 1e-6:
            out.append(n)
    return out


def add_spline(ctx: FitContext, model):
    """Add the optional baseline curve to ``model``.

    Three kinds (``Background.spline_kind``), each linear in its parameters:
        natural   natural cubic spline through the nodes; parameters sp0, sp1, ... = heights at the nodes
        bspline   clamped B-spline of degree 1-3; parameters sp0, sp1, ... = control values
        poly      polynomial of degree 1-3 over the fit range; parameters c0 .. c_degree

    The parameters are fitted unless ``spline_fit`` is off.  When they are fitted, parameters that only
    set the level or slope of the base background are held: the curve already has that freedom, and
    fitting both would leave them undetermined."""
    bg = ctx.spec.background
    if not bg.use_spline():
        return model
    degree = int(min(max(bg.spline_degree, 1), 3))
    fit_curve = bool(bg.spline_fit and ctx.fit)
    if bg.spline_kind == 'poly':
        names = [f'c{j}' for j in range(degree + 1)]
        B = poly_basis(ctx.x, degree)
        for name in names:
            ctx.bg_param(name, 0.0, default_vary=True)
            if not fit_curve:
                ctx.pars[name].vary = False
        ctx.stats.update(curve='poly', curve_degree=degree, curve_range=(float(np.min(ctx.x)), float(np.max(ctx.x))))
    else:
        nodes = spline_nodes(ctx)
        if len(nodes) < 2:
            return model
        names = [f'sp{k}' for k in range(len(nodes))]
        xs = [n.x for n in nodes]
        if bg.spline_kind == 'bspline':
            B = bspline_basis(ctx.x, xs, degree)
            knots, k = bspline_knots(xs, degree)
            ctx.stats.update(curve='bspline', curve_degree=k, curve_knots=[float(v) for v in knots])
        else:
            B = spline_basis(ctx.x, xs)
            ctx.stats.update(curve='natural')
        ctx.state['spline_nodes'] = nodes
        ctx.stats['spline_nodes'] = len(nodes)
        ctx.stats['curve_nodes'] = [float(v) for v in xs]
        for name, node in zip(names, nodes):
            ctx.pars.add(name, value=float(node.h), vary=fit_curve)

    def curve(x, **values):
        return B @ np.array([values[n] for n in names])
    # lmfit reads the parameters from the signature; their number varies, so spell it out
    curve.__signature__ = inspect.Signature(
        [inspect.Parameter('x', inspect.Parameter.POSITIONAL_OR_KEYWORD)] +
        [inspect.Parameter(n, inspect.Parameter.POSITIONAL_OR_KEYWORD, default=0.0) for n in names])
    for name in names:
        ctx.alias('bgsp_' + name, name)
    if fit_curve:
        held = [n for n in ctx.baseline_names if ctx.pars[n].vary]
        for n in held:
            ctx.pars[n].vary = False
        if held:
            ctx.stats['baseline_held'] = held
    return _plus(model, Model(curve, prefix='bgsp_'))
