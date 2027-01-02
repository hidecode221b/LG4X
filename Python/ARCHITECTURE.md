# LG4X architecture

A guide for whoever continues this code. It explains how the parts fit together, the conventions they follow, and how to make the most likely kinds of change. Read the first two sections before editing anything.

## The three layers

```
ui/            PyQt5 interface: shows a model, reports what the user did
   │  calls
assist, quant, report, record, project, library      helpers around a fit
   │  call
engine/        turns a FitSpec into a FitResult (lmfit + xpspy)
   │  uses
model.py       plain dataclasses: Spectrum, FitSpec, Peak, P, Rule, Background, FitResult
```

Rules that keep this manageable:

- **`model.py` has no dependencies** on lmfit or Qt. Everything else passes these dataclasses around.
- **`engine/` has no GUI code** and can be used from a script or a notebook.
- **The interface never fits or computes physics itself.** It edits a `FitSpec` and asks the engine.
- **Nothing below `ui/` imports from `ui/`.**

`main.py` (the classic table interface) is separate: it has its own copy of the fitting logic and only shares `xpspy.py`, `xps_formats.py` and `vamas*.py`. A fix in `lg4x/engine` does not reach it.

## One fit, start to finish

```python
from lg4x import engine, project, assist
sp = project.load_file('PET.SPE')[0]        # Spectrum; sp.spec is its FitSpec
sp.spec.peaks = assist.suggest_peaks(sp)
result = engine.run(sp)                      # FitResult
```

`engine.run` (in `engine/pipeline.py`) is six lines of orchestration. Each step lives in its own module:

| Step | Module | What it does |
|---|---|---|
| 0 | `context.py` | `FitContext.create`: cut the fit range, find the loss side, compute the static Shirley for start values. The context is passed to every later step. |
| 1 | `backgrounds.py` | `background.static(ctx)`: what is subtracted before the fit (Shirley, Tougaard), else zeros. |
| 2 | `peaks.py` | `add_peaks`: one lmfit model per peak, with bounds from `limits.py`. `share_mix`, `add_links`. |
| 3 | `backgrounds.py` | `background.compose(ctx)`: the full lmfit model, peaks plus fitted background terms. |
| 4 | `backgrounds.py` | `add_spline`: optional baseline curve on top of any background (spline through points, B-spline, or polynomial). For the Fermi edge this polynomial is the empty-side baseline; the occupied-side density polynomial (`Background.dos_degree`, parameters d1–d3) sits inside `FermiEdge`, multiplying the Fermi–Dirac step before the Gaussian convolution (`xpspy.fermi_dirac_conv(..., dos=)`). |
| 5 | `fitting.py` | `run_fit`: least squares, then the recovery steps (multi-start, leaving bounds, dead parameters). Every `model.fit` goes through `_fit`, which reports `ctx.progress(stage, evaluations, reduced χ²)` through lmfit's `iter_cb` and raises `FitStopped` when the callback answers True; `engine.run(sp, progress=...)` sets it, the window shows it in the status bar (`FitActions._progress_cb`). |
| 6 | `results.py` | `collect`: curves, peak values with propagated errors, statistics; fitted values written back into the spec. |

Valence-band maximum and cutoff (`engine/onset.py`) bypass steps 1–6: they are two straight-line fits, not a peak model.

`fit=False` runs the same path without optimising. The interface uses it for the dashed preview while the user drags.

## The data model in brief

- **`P`**: one adjustable number (`value`, `stderr`) with an optional local limit.
- **`Rule`**: the general limit for one kind of variable; `FitSpec.rules` maps kind → Rule.
- **Limit modes** (both levels): `free`, `hold`, `range` (lo, hi), `delta` (± deviation from the start value, absolute or relative). A `P` whose `local` flag is false follows the rule. `engine/limits.py` is the only place that turns this into bounds.
- **`Peak`**: `center`, `fwhm`, `area` and a shape-specific value, all `P`. Links (`link_shift`, `link_area`, `link_width`) are `P` too, so a splitting can be exact or vary.
- **New peaks follow the first peak** when `Options.link_first` is on (the default): `FitSpec.anchor()` is the first free photoemission peak, `FitSpec.follow_first(pk)` links a new peak to it (width ratio 1, present distance, no area ratio), `link_all_to_first` / `unlink_from_first` serve the step 3 tick box. Every UI action that creates peaks calls `follow_first` inside its `edit`; the engine needs nothing new, as these are ordinary links.
- **`Background`**: `kind` (key into `engine.backgrounds.REGISTRY`), user values in `params` (start value, hold, limits per variable; `Background.variables()` lists the names), and the added baseline curve (`spline`, `spline_kind`, `spline_degree`, `spline_fit`, `nodes`).
- **`Spectrum`**: `x` is always the measured axis; `axis` says what it is (`BE`, `KE`, `PE`). `xc()` returns the displayed, corrected scale that everything else uses. Kinetic-energy data with a photon energy are displayed as binding energy.
- **`FitResult`**: curves, `peaks` (list of `PeakResult`), `params` (engine name → value, error, fitted?, expression, lower limit, upper limit, start value), `stats`, and `spec` (the model with fitted values written back).

Units the user sees are position, FWHM and area. The engine fits lmfit's `center`, `sigma`, `amplitude`; `engine/shapes.py` holds the conversion factors.

### Engine parameter names

| Name | Meaning |
|---|---|
| `p{i}_center`, `p{i}_sigma`, `p{i}_amplitude` | peak i (1-based) |
| `p{i}_fraction` / `p{i}_gamma` | Gaussian–Lorentzian mix / Voigt Lorentzian half-width, Doniach asymmetry, or exponential-Gaussian rate (tied to `1 / p{i}_tau`) |
| `p{i}_tau` | exponential-Gaussian tail length in eV (the fitted variable; field `tail` of `Peak`) |
| `p{i}_split`, `p{i}_aratio`, `p{i}_wratio` | links of peak i to its reference peak |
| `offset`, `k`, `B` | baseline level, Shirley step, Tougaard B |
| `C`, `Cp`, `D` | constants of the Tougaard cross-section (set by the user, never fitted) |
| `s`, `Tw`, `sd` | narrow-Shirley step, width, decay |
| `y_a`, `y_b` | straight line: values at the two ends of the range |
| `amp`, `ef`, `kt`, `gw` | Fermi edge |
| `amp`, `pos`, `wid` | arctangent / error-function step |
| `sp0`, `sp1`, … | spline: heights at the points; B-spline: control values |
| `c0` … `c3` | polynomial baseline: coefficients of u^j, u from −1 to +1 over the fit range |

`assist.describe_param` turns these into words for the verdict.

## How the interface is organised

```
ui/mainwindow.py      MainWindow: construction, state, edit(), refresh(), undo
ui/actions_files.py   FileActions   open, save, import, export, spectra list
ui/actions_model.py   ModelActions  energy scale, range, background, spline, peaks, limits, survey
ui/actions_fit.py     FitActions    fit, the assistant's suggestions, results, composition
ui/actions_view.py    ViewActions   window size, layout, text size, theme, settings
ui/panels.py          Inspector     the numbered steps on the right
ui/peakcard.py        PeakCard      one peak in step 3
ui/plotview.py        PlotView      the plot and its draggable handles
ui/dialogs.py         limits, background settings, links, calibration, composition, window size
ui/guide.py           the "What to do next" text
ui/widgets.py, theme.py   small controls (NumberEdit, Combo and SpinBox ignore an accidental mouse wheel); stylesheet from the colour tokens in plotting.py
```

`MainWindow` inherits the four `…Actions` mixins. Two methods carry almost all the logic flow:

- **`edit(fn, live=False)`** is the only way a model is changed. It records an undo step, applies `fn(spec)`, marks the last fit as outdated and calls `refresh`. With `live=True` (a drag in progress) the whole drag is one undo step and only the plot and card numbers update.
- **`refresh()`** is the only place the display is updated. It decides what to draw (a valid fit, a preview, or data only), then loads the plot, the inspector, the list and the guide.

The plot and the inspector never change the model. They emit signals or call controller methods, and are redrawn from the model afterwards. This is why undo, the "edited" state and the guide stay consistent.

Gestures in `PlotView` are plain methods taking data coordinates (`press`, `move`, `release`), so `test_app.py` drives the real window without a mouse.

## Recipes

### Add a background

1. In `engine/backgrounds.py`, write a class with `key`, optionally `static(ctx)`, and `compose(ctx)`. Add parameters with `ctx.bg_param(name, start, lo, hi, baseline=...)` and tie the model function's prefixed parameter to it with `ctx.alias`. Register it in `REGISTRY`.
2. In `model.py`, add its name and description to `BACKGROUNDS`, its key to a group in `BACKGROUND_GROUPS`, its variables to `BG_KIND_VARIABLES`, and any new variable to `BG_VARIABLES` (name and unit). The background settings dialog and the verdict wording are built from these.
3. If it has new parameters, add their names to `BG_PARAM_NAMES` in `engine/results.py` (so they are written back).
4. Add a phrase for it in `report.describe_fit`.
5. If it needs controls, add them in `Inspector._build_background_options` and show them in `_load_range`.
6. Add a check with a synthetic spectrum of known answer to `test_engine.py`.

`Step` (arctangent / error function) is a short, complete example.

### Keep the fit record true

`record.py` writes everything needed to rebuild a fit elsewhere (`fit_record`), and the formulas (`definitions`). `reproduce_fit.py` is an independent implementation with numpy and scipy only; `test_engine.py` rebuilds eleven kinds of model with it and requires agreement to 1e-9 of the data range. When you add or change a shape, a background or a curve:

1. add its formula to `_SHAPE_TEXT`, `_BG_TEXT` or `_CURVE_TEXT` in `record.py`;
2. implement it in `reproduce_fit.py` from that text alone;
3. add a case to the `cases` dict in `test_engine.py`.

If step 2 needs information that is not in the record, add it to `fit_record` (and to `stats` in the engine if necessary).

### Add a peak shape

1. `engine/shapes.py`: return its lmfit model in `peak_model`, add its `WIDTH_FACTOR`, and its extra parameter to `EXTRA_PARAM` if it has one. If its area is not its amplitude, handle it in `area_per_amplitude`.
2. `model.py`: add it to `SHAPES`, and to `SHAPE_EXTRA` if it has an extra value (plus a `P` field on `Peak` and an entry in `VARIABLES` and `PEAK_FIELDS` if the value is new).
3. `engine/peaks.py`: set the extra parameter in `add_peaks`.
4. `ui/peakcard.py`: add it to `EXTRA` if the extra value should have a field on the card.
5. Extend the `area_for_height` loop in `test_engine.py`, and add the shape to `CASES` in `test_shapes.py` with lmfit's own function and an independent formula (also add that formula to `reproduce_fit.py` and the text to `_SHAPE_TEXT` in `record.py`).

### Add a kind of limit

All limit logic is in `engine/limits.py` (`effective`, `bounds`, `describe`) and the two dialogs in `ui/dialogs.py` (`LimitRow`). Add the mode to `MODES` in `model.py`, handle it in those three functions and in `LimitRow`.

### Add a file format

Write a reader in `xps_formats.py` that returns its `Spectrum` objects and hook it into `read_any`; `project.load_file` then picks it up. Add an example file check to `test_formats.py`.

### Add something to the verdict

`assist.diagnose` builds a list of `Note(level, text, action, data)`. To offer a one-click remedy, give the note an `action` id, add its link text to `ACTION_TEXT` in `ui/panels.py` and handle it in `FitActions.note_action`.

### Add a control to a step

Build the widget in the matching `_build_…` method of `Inspector`, set its state in the matching `_load_…` method, and connect it to a new method of `ModelActions` that calls `self.edit(...)`. Do not change the model from the widget.

## Conventions

- **Words for the user**: position, width (FWHM), area, share, limit, hold, link. Not sigma, amplitude, constraint, vary.
- **Energies**: all model energies are on the displayed scale (`Spectrum.xc()`). When that scale changes (shift, photon energy, axis type), `actions_model.transform_spec` moves every energy in the model.
- **Errors** are one standard deviation from the covariance matrix; derived quantities are propagated with J C Jᵀ in `engine/results._derived`.
- **A user-fixable problem** raises `engine.FitError` with a message that says what to do. Anything else is a bug.
- **Dialogs** use `dialogs.note()` for wrapped explanations (it reports its wrapped height, so rows are not squeezed) and derive field heights from the font, because size hints are not yet styled when a widget is created.
- **Defaults live in `model.py`** (`TOUGAARD_DEFAULTS`, `NS_DEFAULTS`, collected in `BG_DEFAULTS`). The engine and the background settings dialog both read them; change a default there and nowhere else.
- **Labels on the plot float.** `PlotView._place_labels` positions peak names, survey labels and element markers for the current view; call it after any change of the axis limits.
- **Wheel, swipe and pinch** are handled in `PlotView.eventFilter` and `PlotView.scroll` (data coordinates, testable), not through matplotlib's scroll event, which drops sideways scrolls and pinches.
- **No pixel constants for text.** Field widths come from font metrics (`NumberEdit`), the step panel sizes itself from its contents (`MainWindow._fit_inspector`), plot margins are in pixels scaled with the text size.
- **Every feature has a check** against a known answer in `test_engine.py` (physics) or `test_app.py` (interface). Run all seven test files before and after a change. Use `Combo()` and `SpinBox()` from `widgets.py`, never a bare `QComboBox`/`QSpinBox`, so no setting changes when the user scrolls the panel.

## Tests

| Command | Checks | Needs |
|---|---|---|
| `python test_backgrounds.py` | `xpspy` algorithms against synthetic spectra | – |
| `python test_formats.py <folder>` | file readers against example files; the Avantage Excel reader on a generated .xlsx (and a real .xls when present) | example files, xlrd, openpyxl |
| `python test_engine.py` | engine, limits, links, baseline curves, steps, onsets, assistant, independent reproduction, sensitivity factors and angular correction | – |
| `python test_app.py` | the real window through whole analyses (offscreen) | PyQt5 |
| `python test_shapes.py` | every peak shape against lmfit and an independent formula; area, FWHM, tail side, overflow, fit recovery, reproduction | – |
| `python test_ui_controls.py` | clear all peaks + undo, list-row clicks, wheel on drop-down lists, new peaks following the first peak, photon-energy dialog, Fermi-edge controls, fit progress and Stop, Composition and polarisation settings (offscreen) | PyQt5 |
| `python test_classic.py` | classic interface: digits of table values, presets, leftover links and limits (offscreen) | PyQt5 |

`LG4X_SHOTS=<folder> python test_app.py` also saves screenshots of each stage. `python tools/make_docs.py` regenerates everything in `docs/` (example report, fit record, screenshots); run it after a change that shows in the report or the window, instead of editing those files.

## Known gaps

- The classic interface and the new engine are separate code paths (see above). Making `main.py` call `lg4x.engine` would remove the duplication.
- Free-form constraint expressions and the Abbe fit method exist only in the classic interface.
- Narrow-Shirley width and decay errors are underestimated by about 1.4× (strongly anticorrelated); see the notes in the README.
- Typical chemical-state energies and splittings in `library.py` were compiled from memory of standard handbooks and have not been checked against a database.
- Survey identification (`assist.identify_survey`) is rule-based and was tuned on three real surveys; treat changes to its thresholds with care and re-run the survey checks.
- The automated tests run offscreen on Linux only. Fonts, high-DPI scaling and native menus on Windows and macOS are not covered by them.
- Avantage `.avg` and Kratos files are not supported (no example files were available).

## Sensitivity factors

`crosssection.factor(line, hv)` returns σ(hν)/σ(1486.6 eV) and a warning text; the factor is `None` when the level cannot be quantified there. `quant.quantify(..., correct=True)` multiplies the Al Kα factor of `library.Line` by it, and keeps `rsf_al`, `scale` and `warning` in each `QuantRow` for the dialog and the report. `crosssection.Geometry` (window attribute `geometry_beta`, edited in `GeometryDialog`, stored with QSettings) adds the angular factor: `crosssection.angular(line, hv, geometry)` returns β, W and a warning, and `quantify(..., geometry=)` multiplies by W. The table `lg4x/data/cross_sections.txt` (energy:σ:β) is generated from the EX3ms WebCross folder with `python tools/build_cross_sections.py <folder>`; run it again after adding levels to `elementdata.py`.
