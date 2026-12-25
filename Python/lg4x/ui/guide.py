"""The "What to do next" text: one sentence or two that name the next sensible action."""
from __future__ import annotations

from .. import assist, library
from ..model import ONSET_KINDS, STEP_KINDS


def next_step(win, message=''):
    """Text for the guide box, from the state of the main window ``win``.

    ``message`` is the reason a preview could not be drawn, if any."""
    sp = win.sp
    if sp is None:
        return 'Open a spectrum (VAMAS, PHI, SPECS, Thermo, CSV or text), or load the examples to try things out.'
    spec, kind = sp.spec, sp.spec.background.kind
    if sp.axis == 'KE' and sp.hv is None:
        return ('These data are in kinetic energy. Enter the photon energy in step 1 to work in binding energy '
                '(BE = hν − KE − work function); core levels, typical states and survey labels need it.')
    if kind in ONSET_KINDS:
        what = 'valence band maximum' if kind == 'vbm' else 'cutoff'
        return (f'The {what} is where the two lines cross. Drag the dashed edges so that the green window covers '
                'the straight part of the edge and the grey window the flat baseline. The value updates as you drag.')
    if not spec.peaks and assist.is_survey(sp):
        state = win._survey.get(sp.uid) or {}
        names = sorted({n.split()[0] for _, _, n in (state.get('labels') or [])})
        txt = 'This is a survey scan: use it to see which elements are present, then fit their narrow scans.'
        if names:
            txt += f' The peaks look like {", ".join(names)}'
            sh = state.get('shift', 0.0)
            txt += f' if the whole scale is shifted by about {sh:+.1f} eV (charging).' if abs(sh) >= 1.0 else '.'
            txt += ' Labels in grey italics are Auger lines. These are suggestions to check, not identifications.'
        return txt
    if not spec.peaks and kind in STEP_KINDS:
        return ('Mark the resonances: double-click each peak top in the plot. The edge step under them is fitted '
                'together with the peaks; hold its position in step 2 if you know the ionisation energy.')
    if not spec.peaks and kind != 'fermi':
        return ('Mark the peaks: double-click each peak top in the plot, or press Suggest peaks in step 3. '
                'Drag the two coloured edges if the fit should cover less than the whole spectrum.')
    if message:
        return message
    if sp.result is None or sp.uid in win._stale:
        ln = library.line(spec.line)
        alone = any(p.role == 'peak' and p.link_to is None and not any(q.link_to == p.uid for q in spec.peaks)
                    for p in spec.peaks)
        if ln is not None and ln.doublet and alone and sp.is_be():
            return (f'{ln.name} peaks come in pairs. Press Add partners in step 3 so each peak gets its second line, '
                    'then press Fit.')
        return ('The dashed curve is your starting model. If it roughly follows the data, press Fit; '
                'if not, drag the peaks closer first.')
    grade = win._diag.get(sp.uid, ('',))[0]
    others = any(s.result is None for s in win.spectra)
    if grade == 'good' and not spec.peaks:
        return ('This fit is good. The verdict in step 4 lists the fitted values. Save a report'
                + (', or continue with the next region.' if others else '.'))
    if grade == 'good':
        return ('This fit is good. Name the peaks (click a name in step 3), then save a report'
                + (' or continue with the next region.' if others else '.')
                + (' With several regions fitted, Composition gives atomic percent.' if len(win.spectra) > 1 else ''))
    return 'Read the verdict in step 4. It says where the model and data disagree and what to try.'


TOOL_HINTS = {
    'select': 'Drag round handles to move peaks, square handles for their width, coloured edges for the range. '
              'Double-click adds a peak. Scroll zooms (Shift: intensity).',
    'onset': 'Drag a dashed edge to change a window: green = leading edge, grey = baseline.',
    'add': 'Click a peak top to add a peak there.',
    'spline': 'Click where only background shows to add a spline point. Press S when done.',
    'zoom': 'Drag a box to zoom in. F shows the whole range again.',
    'pan': 'Drag to move the view.',
}
