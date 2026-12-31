"""Reports: a one-file HTML report, a methods paragraph for a paper, and CSV export."""
from __future__ import annotations

import base64
import csv
import datetime
import html
import io
import math

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from . import __version__, assist, plotting, record
from .engine import limits
from .model import BACKGROUNDS, ONSET_KINDS, SHAPES
from .quant import MIXED_NOTE, mixed_energies


DOS_WORD = {1: 'linear polynomial', 2: 'quadratic polynomial', 3: 'cubic polynomial'}


def pm(value, err, unit='', maxdig=3):
    """'value ± error' rounded to the precision of the error, with at most ``maxdig`` decimals.

    An error smaller than the last shown digit is written as '< 0.001' rather than as false precision."""
    if value is None or not np.isfinite(value):
        return '—'
    u = f' {unit}' if unit else ''
    if err is None or not np.isfinite(err) or err <= 0:
        mag = abs(value)
        dig = min(2 if mag >= 10 else (3 if mag >= 1 else 4), max(maxdig, 2))
        return f'{value:.{dig}f}{u}' if mag < 1e5 else f'{value:.4g}{u}'
    dig = min(max(0, 1 - int(math.floor(math.log10(err)))), maxdig)
    if round(err, dig) == 0:
        return f'{value:.{dig}f} ± <{10 ** -dig:.{dig}f}{u}'
    return f'{value:.{dig}f} ± {err:.{dig}f}{u}'


def figure(spectrum, theme='light', size=(7.2, 4.4), dpi=150):
    fig = Figure(figsize=size, dpi=dpi, facecolor=plotting.THEMES[theme]['panel'])
    FigureCanvasAgg(fig)
    gs = fig.add_gridspec(2, 1, height_ratios=[1, 5], hspace=0.04, left=0.11, right=0.98, top=0.97, bottom=0.12)
    axr = fig.add_subplot(gs[0])
    ax = fig.add_subplot(gs[1], sharex=axr)
    plotting.draw(ax, axr, spectrum, spectrum.result, theme)
    r = spectrum.result
    if r is not None:
        ax.set_xlim(max(r.x[0], r.x[-1]), min(r.x[0], r.x[-1])) if spectrum.is_be() else ax.set_xlim(min(r.x), max(r.x))
        leg = ax.legend(loc='best', fontsize=8, frameon=False, labelcolor=plotting.THEMES[theme]['muted'])
    return fig


def figure_png(spectrum, theme='light', **kw):
    buf = io.BytesIO()
    figure(spectrum, theme, **kw).savefig(buf, format='png')
    return buf.getvalue()


# --------------------------------------------------------------------------
def describe_fit(sp):
    """One sentence on how this region was modelled."""
    r, spec = sp.result, sp.result.spec
    lo, hi = float(np.min(r.x)), float(np.max(r.x))
    real = [p for p in spec.peaks if p.role == 'peak']
    feats = [p for p in spec.peaks if p.role == 'feature']
    shapes = sorted({SHAPES[p.shape][0] for p in real})
    txt = f'{sp.spec.line or sp.name} ({lo:.1f}–{hi:.1f} eV) was modelled with '
    if spec.background.kind in ONSET_KINDS:
        st, w = r.stats, r.extra['onset']['windows']
        what = 'valence band maximum' if spec.background.kind == 'vbm' else 'secondary-electron cutoff'
        return (f'The {what} of {sp.name} was taken as the crossing point of two straight lines fitted to the leading '
                f'edge ({w["edge"][0]:.2f}–{w["edge"][1]:.2f} eV) and to the baseline ({w["base"][0]:.2f}–'
                f'{w["base"][1]:.2f} eV): {pm(st["onset"], st["onset_err"], "eV")}.')
    if spec.background.kind == 'fermi' and not spec.peaks:
        st = r.stats
        deg = spec.background.dos_order()
        poly = r.stats.get('curve') == 'poly'
        if deg or poly:
            txt += (f'a Fermi–Dirac step multiplied by a {DOS_WORD[deg]} for the density of occupied states'
                    if deg else 'a Fermi–Dirac step')
            txt += (f', on a polynomial baseline of degree {r.stats.get("curve_degree")} for the empty side'
                    if poly else ', on a constant baseline')
            txt += ', all convolved with a Gaussian (two-polynomial model, as in EX3ms); '
            return (txt + f'the thermal width was {"fitted" if r.params["kt"][2] else "held"} at kT = {st["kt"]:.4f} eV '
                    f'({st["temperature"]:.0f} K) and the Gaussian width (FWHM {st["gw"]:.3f} eV) gives the energy '
                    'resolution.')
        return (txt + f'a Fermi–Dirac step convolved with a Gaussian, with the thermal width '
                f'{"fitted" if r.params["kt"][2] else "held"} at kT = {st["kt"]:.4f} eV ({st["temperature"]:.0f} K); '
                f'the Gaussian width (FWHM {st["gw"]:.3f} eV) gives the energy resolution.')
    if real:
        txt += f'{len(real)} {" / ".join(shapes)} peak{"s" if len(real) != 1 else ""}'
        gl = [p for p in real if p.shape == 'gl']
        if gl and r.stats.get('shared_mix'):
            txt += f' with one fitted Lorentzian fraction shared by all peaks ({100 * gl[0].mix.value:.0f} %)'
        elif gl and all(not p.mix.vary for p in gl) and len({round(p.mix.value, 3) for p in gl}) == 1:
            txt += f' ({100 * gl[0].mix.value:.0f} % Lorentzian)'
    else:
        txt += 'no peaks'
    if feats:
        txt += f' plus {len(feats)} broad feature{"s" if len(feats) != 1 else ""} for background structure'
    bg = {'active_shirley': 'a Shirley background optimised together with the peaks (active approach)',
          'shirley': 'an iterative Shirley background subtracted before fitting',
          'narrow_shirley': 'a narrow-Shirley background optimised together with the peaks',
          'tougaard': 'a Tougaard background (universal cross-section) subtracted before fitting',
          'linear': 'a linear background fitted with the peaks', 'none': 'a constant baseline',
          'fermi': 'a Fermi–Dirac step convolved with a Gaussian',
          'arctan': 'an arctangent edge step fitted with the peaks',
          'erf': 'an error-function edge step fitted with the peaks'}[spec.background.kind]
    txt += f' on {bg}'
    if r.stats.get('spline_nodes'):
        txt += (f', with a cubic-spline baseline through {r.stats["spline_nodes"]} points '
                + ('fitted with the peaks' if spec.background.spline_fit else 'placed by hand'))
    if r.stats.get('extrinsic'):
        txt += ' and a fitted Tougaard term (universal cross-section) for inelastically scattered electrons'
    links = []
    for i, p in enumerate(spec.peaks):
        if p.link_to and spec.peak(p.link_to) is not None:
            bits = []
            if p.link_shift is not None:
                bits.append(_link_words('separation', p.link_shift, spec.rule('split'), 'eV'))
            if p.link_area is not None:
                bits.append(_link_words('area ratio', p.link_area, spec.rule('ratio')))
            if p.link_width is not None:
                bits.append(_link_words('width ratio', p.link_width, spec.rule('wratio')))
            if bits:
                links.append(f'{p.name(i)} to {spec.peak(p.link_to).name(spec.index(p.link_to))} ({", ".join(bits)})')
    if links:
        txt += '; constraints: ' + '; '.join(links)
    return txt + '.'


def _link_words(what, p, rule, unit=''):
    """'separation 5.70 eV' for an exact link, 'separation 5.72 eV (fitted within ±0.2 eV)' for a free one."""
    u = f' {unit}' if unit else ''
    lim = limits.describe(p, rule, unit)
    if lim == 'held':
        return f'{what} {p.value:.4g}{u}'
    return f'{what} {p.value:.4g}{u} (fitted' + (f' within {lim})' if lim else ')')


def methods_text(spectra, quant_rows=None, exponent=0.0):
    """A paragraph describing the analysis, ready to adapt for a paper."""
    fitted = [s for s in spectra if s.result is not None and s.result.fitted]
    if not fitted:
        return 'No fitted spectra yet.'
    out = [f'Peak fitting was done with LG4X {__version__}, which uses non-linear least squares (lmfit).']
    out += [describe_fit(s) for s in fitted]
    if any(s.result.stats.get('weighting') == 'poisson' for s in fitted):
        out.append('Data points were weighted by counting statistics (1/√counts).')
    shifts = {round(s.spec.shift, 3) for s in fitted}
    if shifts != {0.0}:
        if len(shifts) == 1:
            out.append(f'The binding-energy scale was shifted by {shifts.pop():+.2f} eV for charge correction.')
        else:
            out.append('The binding-energy scales were shifted for charge correction (' +
                       ', '.join(f'{s.spec.line or s.name}: {s.spec.shift:+.2f} eV' for s in fitted) + ').')
    out.append('Uncertainties are one standard deviation from the covariance matrix of the fit, propagated to peak '
               'widths, areas and percentages including the correlations between parameters'
               + ('' if all(s.result.spec.background.kind not in ('shirley', 'tougaard') for s in fitted)
                  else '; for backgrounds subtracted before fitting they do not include the background uncertainty')
               + '.')
    if quant_rows:
        scaled = any(q.scale != 1.0 for q in quant_rows)
        geometry = next((q.geometry for q in quant_rows if q.geometry), '')
        out.append('Atomic percentages were calculated from the summed peak areas divided by Scofield relative '
                   'sensitivity factors (Al Kα, C 1s = 1)'
                   + (', rescaled to the photon energy of each region with the ratio σ(hν)/σ(1486.6 eV) of the '
                      'Yeh–Lindau subshell photoionization cross-sections (At. Data Nucl. Data Tables 32, 1, 1985)'
                      if scaled else '')
                   + (', multiplied by the photoelectron angular distribution 1 + β P₂(cos θ) with Yeh–Lindau asymmetry '
                      f'parameters ({geometry})' if geometry else
                      ', without correction for the photoelectron angular distribution' if scaled else '')
                   + (f', with a kinetic-energy correction KE^{exponent:g}' if exponent else
                      ', without correction for analyser transmission or electron escape depth')
                   + '; their uncertainties reflect the fit only.')
        if mixed_energies(quant_rows):
            out.append(MIXED_NOTE)
    return ' '.join(out)


def peak_rows(sp):
    return [dict(spectrum=sp.name, line=sp.spec.line, peak=p.label, shape=SHAPES[p.shape][0], role=p.role,
                 position=p.center, position_err=p.center_err, fwhm=p.fwhm, fwhm_err=p.fwhm_err, height=p.height,
                 height_err=p.height_err, area=p.area, area_err=p.area_err, percent=p.percent, percent_err=p.percent_err,
                 linked=p.linked) for p in sp.result.peaks]


def export_peaks_csv(spectra, path):
    rows = [r for s in spectra if s.result is not None and s.result.fitted for r in peak_rows(s)]
    with open(path, 'w', newline='', encoding='utf-8') as f:
        if rows:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)


def export_curves_csv(sp, path):
    r = sp.result
    shown, measured = sp.xc(), np.asarray(sp.x, float)
    order = np.argsort(shown)
    cols = {'energy': r.x, 'energy_measured': np.interp(r.x, shown[order], measured[order]), 'data': r.y,
            'fit': r.fit, 'background': r.background, 'residual': r.residual}
    if r.bg_extrinsic is not None:
        cols['background_tougaard'] = r.bg_extrinsic
    if r.band is not None:
        cols['fit_2sigma'] = r.band
    for i, p in enumerate(r.spec.peaks):
        cols[p.name(i)] = r.components[p.uid]
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(list(cols.keys()))
        for k in range(len(r.x)):
            w.writerow([f'{float(v[k]):.6g}' for v in cols.values()])


# --------------------------------------------------------------------------
_CSS = """
:root { --ink:#18222D; --muted:#5B6877; --line:#D5DBE2; --accent:#0B6E7C; --soft:#EEF1F4;
        --good:#2B7A4B; --warn:#9A6200; --bad:#B0382C; }
* { box-sizing:border-box; }
body { font:15px/1.5 -apple-system, "Segoe UI", "Helvetica Neue", Arial, sans-serif; color:var(--ink);
       margin:0; background:#fff; }
main { max-width:860px; margin:0 auto; padding:40px 28px 64px; }
h1 { font-size:26px; line-height:1.2; margin:0 0 4px; letter-spacing:-0.01em; }
h2 { font-size:19px; margin:44px 0 10px; padding-top:18px; border-top:2px solid var(--ink); }
h3 { font-size:15px; margin:22px 0 6px; }
p { margin:6px 0 12px; max-width:70ch; }
.meta { color:var(--muted); font-size:13px; }
img { width:100%; height:auto; border:1px solid var(--line); border-radius:4px; margin:6px 0 10px; }
table { border-collapse:collapse; width:100%; font-size:13.5px; font-variant-numeric:tabular-nums; margin:6px 0 14px; }
th { text-align:left; font-weight:600; color:var(--muted); border-bottom:1px solid var(--ink); padding:6px 10px 6px 0; }
td { border-bottom:1px solid var(--line); padding:6px 10px 6px 0; vertical-align:top; }
td.n, th.n { text-align:right; }
.verdict { padding:9px 12px; border-left:4px solid var(--muted); background:var(--soft); margin:8px 0 12px; }
.verdict.good { border-color:var(--good); } .verdict.fair { border-color:var(--warn); } .verdict.poor { border-color:var(--bad); }
ul { padding-left:20px; margin:6px 0 12px; } li { margin:3px 0; max-width:70ch; }
.methods { background:var(--soft); padding:14px 16px; border-radius:4px; }
.sw { display:inline-block; width:10px; height:10px; border-radius:2px; margin-right:6px; }
table.rec th { border-bottom:1px solid var(--line); width:15em; font-weight:400; }
table.vars { font-size:12.5px; } table.vars td, table.vars th { padding:4px 8px 4px 0; }
code { font-family:ui-monospace, "SF Mono", Menlo, Consolas, monospace; font-size:0.94em; }
dt { font-weight:600; margin-top:12px; } dd { margin:2px 0 0; max-width:82ch; font-size:13.5px; }
footer { margin-top:48px; color:var(--muted); font-size:12.5px; border-top:1px solid var(--line); padding-top:12px; }
@media print { main { padding:0; } h2 { break-after:avoid; } img, table { break-inside:avoid; } }
"""


def _num(v, digits=6):
    return '' if v is None else f'{v:.{digits}g}'


def _record_html(sp):
    """The "Fit record" of one region: the settings and every variable, as tables."""
    e = html.escape
    rec = record.fit_record(sp, data=False)
    s, f = rec['spectrum'], rec['fit']
    facts = [('Energy scale', s['scale']), ('Fit range', f'{f["range"][0]:g} to {f["range"][1]:g} eV, {f["points"]} points, '
                                                          f'step {f["energy_step"]:.4g} eV'),
             ('Background', f['background_name'] + (' + Tougaard part' if f['tougaard_part'] else '')),
             ('End points', f'mean of {f["end_average_points"]} points at each end of the range; loss side: {f["loss_side"]}'),
             ('Weighting', ('counting statistics, 1/√max(y, 1)' if not f.get('count_time_s') else
                            f'counting statistics from count rates, t/√max(y t, 1) with t = {f["count_time_s"]:.4g} s per '
                            'point (dwell × scans)') if f['weighting'] == 'poisson' else 'none'),
             ('Method', f'{f["method"]} (lmfit {rec["lmfit"]})')]
    if 'baseline_curve' in rec:
        c = rec['baseline_curve']
        text = c['name'] + (f', degree {c["degree"]}' if 'degree' in c else '') + (', fitted' if c['fitted'] else ', as placed')
        if 'knots' in c:
            text += '; knots: ' + ', '.join(f'{k:g}' for k in c['knots'])
        if 'nodes' in c:
            text += '; point energies: ' + ', '.join(f'{k:g}' for k in c['nodes']) + ' eV'
        if 'range' in c:
            text += f'; u = −1 at {c["range"][0]:g} eV, +1 at {c["range"][1]:g} eV'
        facts.append(('Baseline curve', text))
    if f['held_on_limit']:
        facts.append(('Held on limit', ', '.join(f['held_on_limit'])))
    if f['held_baseline']:
        facts.append(('Held because of the baseline curve', ', '.join(f['held_baseline'])))
    if 'onset' in rec:
        o = rec['onset']
        facts += [('Edge window', f'{o["edge_window"][0]:g} to {o["edge_window"][1]:g} eV, slope {o["edge_slope"]:.6g}'),
                  ('Baseline window', f'{o["baseline_window"][0]:g} to {o["baseline_window"][1]:g} eV, slope '
                                      f'{o["baseline_slope"]:.6g}'),
                  ('Crossing point', pm(o['value'], o['error'], 'eV'))]
    out = ['<h3>Fit record</h3><table class="rec">'] + [f'<tr><th>{e(k)}</th><td>{e(str(v))}</td></tr>' for k, v in facts]
    out.append('</table>')
    if rec['variables']:
        out.append('<table class="vars"><tr><th>Variable</th><th>Meaning</th><th class="n">Value</th><th class="n">Error</th>'
                   '<th class="n">Start</th><th>Status</th><th class="n">Lower limit</th><th class="n">Upper limit</th></tr>')
        for v in rec['variables']:
            status = v['status'] + (f': = {v["expression"]}' if v['expression'] else '')
            unit = f' ({v["unit"]})' if v['unit'] else ''
            out.append(f'<tr><td><code>{e(v["name"])}</code></td><td>{e(v["meaning"] + unit)}</td>'
                       f'<td class="n">{_num(v["value"], 9)}</td><td class="n">{_num(v["error"], 3)}</td>'
                       f'<td class="n">{_num(v["start"])}</td><td>{e(status)}</td>'
                       f'<td class="n">{_num(v["min"])}</td><td class="n">{_num(v["max"])}</td></tr>')
        out.append('</table><p class="meta">Values are given to 9 significant digits so that the curves can be rebuilt '
                   'exactly. Widths are the fitted sigma; the peak table above gives the FWHM.</p>')
    return ''.join(out)


def html_report(spectra, path, quant_rows=None, exponent=0.0, title='XPS fit report'):
    e = html.escape
    fitted = [s for s in spectra if s.result is not None and s.result.fitted]
    parts = [f'<!doctype html><html lang="en"><head><meta charset="utf-8"><title>{e(title)}</title>'
             f'<meta name="viewport" content="width=device-width, initial-scale=1"><style>{_CSS}</style></head><body><main>',
             f'<h1>{e(title)}</h1><p class="meta">LG4X {__version__} · '
             f'{datetime.datetime.now().strftime("%d %B %Y, %H:%M")} · {len(fitted)} fitted region'
             f'{"s" if len(fitted) != 1 else ""}</p>']
    if quant_rows:
        parts.append('<h2>Composition</h2><table><tr><th>Region</th><th>Line</th><th class="n">hν (eV)</th><th class="n">Peak area</th>'
                     '<th class="n">Al Kα factor</th><th class="n">Factor used</th><th class="n">Atomic %</th><th>Counted</th></tr>')
        for q in quant_rows:
            parts.append(f'<tr><td>{e(q.spectrum)}</td><td>{e(q.line)}</td><td class="n">{f"{q.hv:g}" if q.hv else "–"}</td>'
                         f'<td class="n">{pm(q.area, q.area_err)}</td><td class="n">{q.rsf_al:.3g}</td>'
                         f'<td class="n">{f"{q.rsf:.3g}" if q.rsf > 0 else "–"}</td><td class="n"><b>'
                         f'{pm(q.percent, q.percent_err, maxdig=2) if q.rsf > 0 else "not counted"}</b></td>'
                         f'<td>{e("; ".join(t for t in (q.note, "own factor" if q.own else "", f"β = {q.beta:.2f}, angular factor {q.angular:.2f}" if q.beta is not None and q.angular else "",
                                                 q.warning) if t))}</td></tr>')
        parts.append('</table><p class="meta">Uncertainties come from the fit only; sensitivity factors typically add '
                     '10–20 %.</p>')
    for sp in fitted:
        r = sp.result
        grade, head, notes = assist.diagnose(r, sp)
        png = base64.b64encode(figure_png(sp)).decode()
        parts.append(f'<h2>{e(sp.name)}</h2><p class="meta">{e(sp.spec.line or "line not assigned")}'
                     f'{" · " + e(sp.source) if sp.source else ""}'
                     f'{f" · energy shift {sp.spec.shift:+.3f} eV" if sp.spec.shift else ""}</p>'
                     f'<img alt="Fit of {e(sp.name)}" src="data:image/png;base64,{png}">'
                     f'<div class="verdict {grade}"><b>{e(head)}</b></div>')
        if r.peaks:
            parts.append('<table><tr><th>Peak</th><th class="n">Position (eV)</th><th class="n">FWHM (eV)</th>'
                         '<th class="n">Area</th><th class="n">Share (%)</th><th>Linked to</th></tr>')
            for i, p in enumerate(r.peaks):
                col = plotting.peak_color(r.spec.peaks[i].color)
                share = pm(p.percent, p.percent_err, maxdig=2) if np.isfinite(p.percent) else 'background feature'
                parts.append(f'<tr><td><span class="sw" style="background:{col}"></span>{e(p.label)}</td>'
                             f'<td class="n">{pm(p.center, p.center_err)}</td><td class="n">{pm(p.fwhm, p.fwhm_err)}</td>'
                             f'<td class="n">{pm(p.area, p.area_err)}</td><td class="n">{share}</td><td>{e(p.linked)}</td></tr>')
            parts.append('</table>')
        st = r.stats
        bgname = BACKGROUNDS[r.spec.background.kind][0]
        bgvals = ', '.join(f'{assist._BG_WORDS.get(n, n)} {pm(r.params[n][0], r.params[n][1])}'
                           for n in st.get('bg_params', []) if n in r.params)
        parts.append(f'<p class="meta">Background: {e(bgname)}{" (" + e(bgvals) + ")" if bgvals else ""}. '
                     f'{st["ndata"]} points, {st["nvarys"]} fitted values, reduced χ² {st["redchi"]:.3g}, '
                     f'Abbe {st["abbe"]:.2f}, weighting: {"counting statistics" if st["weighting"] == "poisson" else "none"}.</p>')
        shown = [n for n in notes if n.level in ('warn', 'bad')]
        if shown:
            parts.append('<h3>Things to check</h3><ul>' + ''.join(f'<li>{e(n.text)}</li>' for n in shown) + '</ul>')
        parts.append(_record_html(sp))
    parts.append(f'<h2>Methods</h2><p class="methods">{e(methods_text(spectra, quant_rows, exponent))}</p>')
    parts.append('<h2>Definitions</h2><p class="meta">The formulas behind the variables listed under "Fit record". With '
                 'them, the variables and the data, another program can rebuild every curve; <code>reproduce_fit.py</code> '
                 'in the LG4X folder does so with numpy and scipy alone.</p><dl>')
    parts += [f'<dt>{e(title)}</dt><dd>{e(text)}</dd>' for title, text in record.definitions(spectra)]
    parts.append('</dl>')
    # the same records, machine-readable, for other programs (and for reproduce_fit.py after saving them to a file)
    parts.append('<script type="application/json" id="lg4x-fit-records">'
                 + record.records_json(spectra, data=True).replace('</', '<\\/') + '</script>')
    parts.append('<footer>Generated by LG4X. Positions of chemical states suggested by the program are typical '
                 'literature values and starting points for a fit, not assignments.</footer></main></body></html>')
    with open(path, 'w', encoding='utf-8') as f:
        f.write(''.join(parts))
    return path
