# LG4X 1.13

XPS, UPS and NEXAFS curve fitting built on lmfit, with a guided interface in which the spectrum is the workspace. The table-based interface of earlier versions is still included as the classic interface.

```
pip install -r requirements.txt
python lg4x_app.py            # the guided interface
python main.py                # the classic table interface
```

![A fitted C 1s region](docs/screens/fitted.png)

## What the guided interface does

- **Direct manipulation.** Double-click a peak top to add a peak. Drag its round handle to move it, its square handles to change the width, and the coloured edges to set the fit range. The energy and intensity under the pointer are shown beside it. Every change can be undone.
- **Numbered steps.** Energy scale, range and background, peaks, fit, results. A "What to do next" box always names the next action.
- **Peaks that depend on each other.** By default new peaks take the first peak's width and keep their distance from it; a tick box in step 3 switches this off. Spin-orbit partners are added with the right splitting and area ratio. Every value and link can be free, held, or limited.
- **Six peak shapes**, all checked against lmfit, two of them asymmetric.
- **A verdict in plain language** after every fit, with where the model and data disagree and what to try. "Test whether another peak is justified" runs a trial fit and decides by BIC. While a fit runs, the status bar shows its progress and a Stop button.
- **Edges.** Fermi edge with resolution and a sloping density of states, valence band maximum and cutoff by two-line crossing, NEXAFS steps.
- **Composition at any photon energy.** Sensitivity factors are rescaled to the photon energy used and, if set up, corrected for the light polarisation.
- **Reports that can be reproduced.** A one-file HTML report with a methods paragraph, every variable and its limits ([example](docs/example_report.html)); `reproduce_fit.py` rebuilds the fits without LG4X.

| | |
|---|---|
| ![Limits for all peaks](docs/screens/limits.png) | ![Baseline curve](docs/screens/spline.png) |
| ![Fermi edge with two polynomials](docs/screens/fermi.png) | ![NEXAFS](docs/screens/nexafs.png) |
| ![Survey scan](docs/screens/survey.png) | ![Verdict for an incomplete model](docs/screens/verdict.png) |
| ![Composition](docs/screens/composition.png) | ![Light polarisation and analyser angle](docs/screens/polarisation.png) |

## Files it reads

Open by dialog or by dragging files into the window. Presets of the classic interface can be imported too.

| Format | Notes |
|---|---|
| Thermo Avantage Excel export `.xls`, `.xlsx` | One spectrum per sheet. Needs the photon energy, which LG4X asks for once |
| Thermo Avantage `.vgd` | Photon energy and work function come from the file |
| VAMAS `.vms`, `.npl` | All regular-scan blocks |
| PHI MultiPak `.spe` | PC and UNIX files |
| SPECS Prodigy `.xy` | Regions and cycles; scans are averaged |
| Text `.txt`, `.csv`, `.dat`, `.xy` | Two columns; a header with `KE/eV` marks kinetic energy |
| LG4X project `.lg4x` | Spectra with models and results |

Kinetic energies are converted as **BE = hν − KE − work function**. The work function is 4 eV unless the file gives one, and can be changed in step 1. Calibrate it with a reference such as Au 4f or the Fermi edge.

## Peak shapes

| LG4X shape | lmfit source | Variables (card → lmfit) | Notes |
|---|---|---|---|
| Gaussian–Lorentzian | `PseudoVoigtModel` | FWHM → σ = FWHM/2; mix → `fraction` | The **sum** (1 − α)·G + α·L, both with the same FWHM, area-normalised (amplitude = area). Not the product form GL(m) of some other programs, which has much weaker wings at the same mix. |
| Gaussian | `GaussianModel` | FWHM → σ = FWHM/2.3548 | |
| Lorentzian | `LorentzianModel` | FWHM → σ = FWHM/2 | |
| Voigt | `VoigtModel` | FWHM (Gaussian part) → σ = FWHM/2.3548; Lorentzian width → γ = width/2 | lmfit ties γ = σ by default; LG4X frees it. The whole-peak FWHM in the results follows Olivero–Longbothum. |
| Doniach–Šunjić | `lmfit.lineshapes.doniach` | width → σ = width/2; asymmetry → γ | Mirrored on a binding-energy axis (lmfit's tail points to lower x). The width field is 2σ, which equals the FWHM only when γ = 0; the results give the true FWHM. No finite area: the area is integrated over the fit range. |
| Exponential Gaussian | `lmfit.lineshapes.expgaussian` (`ExponentialGaussianModel`) | FWHM (Gaussian part) → σ = FWHM/2.3548; tail length τ → γ = 1/τ | Evaluated in an overflow-free form (same values as lmfit to 10⁻¹³; lmfit's own form returns nan far from a steep peak). Mirrored on a kinetic-energy axis, so the tail is always on the loss side. Area = amplitude. |

## Fermi edge

I(E) = baseline(E) + Gaussian(gw) ⊗ [ amp · (1 + d1 s + d2 s² + d3 s³) · FD(E; E_F, kT) ],   s = depth below E_F in eV

- **Occupied side** (step 2): the polynomial in the bracket is the slope of the density of states, flat to cubic.
- **Empty side**: *Add a baseline curve → Polynomial* gives the slope from higher-order or scattered light, which continues under the edge.
- *Two polynomials (as in EX3ms)* sets both to linear in one click.
- kT is held at the sample temperature by default, so gw is the energy resolution.

## Composition and sensitivity factors

Atomic % = (A / S) / Σ(A / S), with S = RSF(Al Kα) × σ(hν)/σ(1486.6 eV) × W

| Factor | Source | Default |
|---|---|---|
| RSF(Al Kα) | Scofield, C 1s = 1 | always |
| σ(hν)/σ(1486.6 eV) | Yeh–Lindau cross-sections, up to 1500 eV | on |
| W, angular distribution (β) | Yeh–Lindau β, light polarisation, analyser angle | off |
| KE^n, transmission and escape depth | exponent n typed in the Composition window | off (n = 0) |

W = 1 + β [ P · P₂(cos θ_E) − (1 − P)/2 · P₂(cos θ_k) ]. P is the degree of linear polarisation, θ_E the angle from the polarisation vector to the analyser, and θ_k the angle from the light beam to the analyser. **The angles are measured from the analyser, not from the sample surface.** Set them under *Fit → Light polarisation and analyser angle…*. The release notes for 1.11 and 1.12 give the details and limits.

## Things to know

- "Within ±" limits are measured from the value at the moment Fit is pressed, so fitting repeatedly can walk a value further than the limit in total.
- Reproduction outside LG4X is exact for uniform energy grids (as instruments record them). The record holds the fitted values to full precision; the tables in the report show 9 significant digits.
- A B-spline does not pass through its points: they are control values that pull the curve.
- The strict universal Tougaard cross-section has D = 0. The default D = 1 follows the classic LG4X defaults and changes the kernel by less than 0.02 %. Three-parameter cross-sections need C′ = −1.
- With the default narrow-Shirley width of 20 eV, the step does not fade inside a range shorter than that and the model then equals an ordinary fitted Shirley; the verdict says so. The width and decay are fitted (several starts) unless held.
- Pinch zoom is handled through Qt's native gesture events, which exist on macOS; it could only be simulated in the tests, not tried on a trackpad.
- A fitted spline baseline and a fitted Shirley step can stand in for each other. The peak areas then have larger (honest) error bars and the verdict says so; shaping the spline by hand or using "Shirley, subtracted first" avoids it.
- The crossing point of a valence band maximum or cutoff depends on which part of the edge is taken as straight. Report the windows with the value.
- Typical chemical-state energies and splittings are handbook values compiled for convenience. They are starting points for a fit, not assignments.
- Survey labels are suggestions. Verify them with narrow scans.
- Composition errors come from the fits only. Sensitivity factors and the missing transmission correction typically add 10–20 %, and more when the regions have very different kinetic energies, as with soft X-rays.
- Regions measured at different photon energies can only be compared after normalising to the photon flux (I0).
- With polarised light near 90° to the analyser, s levels (C 1s, O 1s) give almost no signal in the atomic model. Calibrate s levels against p, d or f levels with a sample of known composition.
- "New peaks follow the first peak" holds each distance at its starting value and uses one width. If the components have different widths, or the start positions are slightly off, the fit is visibly worse: untick the box, or give *Separation from the linked peak* a range.
- With count rates (Avantage) the counts are estimated from the counting time per point, so the weights are approximate.
- Free-form constraint expressions and the Abbe fit method remain in the classic interface only.
- The automated tests run on Linux without a display (Python 3.13, PyQt5 5.15.11, lmfit 1.3.4, numpy 2.5, scipy 1.18, matplotlib 3.11). They do not replace a look at the window on Windows and macOS.

## Code layout

`ARCHITECTURE.md` explains how the parts work together and how to extend them.

| Path | Role |
|---|---|
| `lg4x_app.py` | Starts the guided interface |
| `lg4x/model.py` | Data model: spectrum, peaks, limits, background, fit specification, result |
| `lg4x/engine/` | GUI-free fitting engine, one module per step of a fit (lmfit + `xpspy`) |
| `lg4x/library.py` | Core-level lines, sensitivity factors, splittings, typical chemical states |
| `lg4x/assist.py` | Peak suggestion, background recommendation, verdicts, next-peak test, survey identification |
| `lg4x/crosssection.py`, `lg4x/data/cross_sections.txt` | Sensitivity factors at the photon energy; Yeh–Lindau cross-section table |
| `lg4x/quant.py`, `lg4x/report.py`, `lg4x/project.py` | Composition, reports and CSV, file import, projects, presets and examples |
| `lg4x/record.py` | The complete record of a fit and the formulas, for reproduction elsewhere |
| `tools/` | `make_docs.py` regenerates `docs/`; `build_cross_sections.py` builds the cross-section table |
| `reproduce_fit.py` | Standalone check: rebuilds fits from a record with numpy and scipy only |
| `lg4x/ui/` | The PyQt5 interface (main window, action groups, step panel, plot, dialogs) |
| `main.py` | The classic table interface (its own copy of the fitting code) |
| `xpspy.py`, `xps_formats.py`, `vamas*.py` | Background algorithms and file readers shared by both |

The engine can be used without the interface:

```python
from lg4x import assist, engine, project
from lg4x.model import Rule

sp = project.load_file('PET.SPE')[0]              # a Spectrum, core level recognised
sp.spec.peaks = assist.suggest_peaks(sp)
sp.spec.rules['center'] = Rule('delta', delta=0.5)   # every position may move by ± 0.5 eV
result = engine.run(sp)                            # FitResult: curves, peaks with errors, statistics
for p in result.peaks:
    print(p.label, p.center, p.center_err, p.fwhm, p.percent)
```

## Tests

All run without a display:

| Command | Checks |
|---|---|
| `python test_backgrounds.py` | Background and edge algorithms against synthetic spectra |
| `python test_formats.py <folder>` | File readers against example files, including Avantage Excel exports |
| `python test_engine.py` | Engine and assistant against known answers: limits, links, baseline curves, steps, onsets, kinetic energy, survey; independent reproduction of the fits; sensitivity factors and the angular correction against EX3ms's formulas |
| `python test_app.py` | The real window, driven through whole analyses |
| `python test_shapes.py` | Every peak shape against lmfit's own model and an independent formula; area, FWHM, tail side, fit recovery |
| `python test_ui_controls.py` | Peaks that follow the first peak, doublets, photon-energy dialog, Fermi-edge controls, fit progress and Stop, Composition and polarisation settings, list clicks, mouse wheel on menus |
| `python test_classic.py` | Classic interface: digits of table values, presets, leftover links and limits |

## Release notes

Versions are numbered 1.00, 1.01, 1.02, …; each release adds 0.01. Files and fit records store this number in their `version` field. Older files that say 1.2.0 or 1.3.0 are versions 1.02 and 1.03. Files of every version load.

| Version | Main change |
|---|---|
| 1.13 | Corrections: limits in classic presets; fits no longer stopped by mistake |
| 1.12 | Angular (β) correction; light polarisation and analyser angle |
| 1.11 | Sensitivity factors at the photon energy (Yeh–Lindau cross-sections) |
| 1.10 | Fermi edge with two polynomials; progress bar and Stop |
| 1.09 | Pointer readout on the plot; work function 4 eV by default |
| 1.08 | Doublets follow the first peak |
| 1.07 | Avantage Excel import; photon energy asked once; weights for count rates |
| 1.06 | New peaks follow the first peak |
| 1.05 | Exponential Gaussian; peak shapes checked against lmfit |
| 1.04 | Clear all peaks; clickable list rows; wheel-safe menus |
| 1.03 | Background defaults; peak names at any zoom; trackpad; presets with the energy scale |
| 1.02 | Auger lines, B-spline and polynomial baselines, model presets, reproducible fit record |
| 1.01 | Limits, variable doublet links, baseline curve, two-line crossing, NEXAFS, kinetic energy, survey |
| 1.00 | The guided interface |

### 1.13

- **Classic presets keep their limits.** Position and width limits of an imported classic preset were read but not applied, and the setting for the added Tougaard background was lost. Both are now used. The error was in the guided interface since 1.04.
- **Fits are no longer stopped by mistake.** When one of the starting values reached the maximum number of evaluations, the complete fit was discarded with the message "The fit was stopped". Now only this starting value is stopped. The error came with the Stop button in 1.10.
- `test_formats.py` searches subfolders and lists missing example files.

Copies of 1.12 downloaded before 2 January 2027, 16:14 (UTC+7) do not have these corrections. The example report and the screenshots were made with 1.12.

### 1.12

- **Angular (β) correction of the sensitivity factors.** *Fit → Light polarisation and analyser angle…*, or *Polarisation and angle…* in the Composition window. Off by default; the setting is remembered between sessions and used by Composition and the report. Each factor is multiplied by

  W = 1 + β [ P · P₂(cos θ_E) − (1 − P)/2 · P₂(cos θ_k) ],   P₂(c) = (3c² − 1)/2

  | Setting | Meaning |
  |---|---|
  | Linear polarisation P | 100 % for a planar undulator on axis; 0 % for a laboratory source, helium lamp or circular light |
  | Angle between polarisation and analyser θ_E | from the polarisation vector (electric field) to the analyser direction |
  | Angle between light beam and analyser θ_k | only used for the unpolarised part |
  | Analyser acceptance | half-angle of the lens cone; the factor is averaged over it |

  P = 100 % and 0 % are EX3ms's P = 1 and −0.5. β comes from the same Yeh–Lindau tables as the cross-sections (2 for every s level).
- **The angles are measured from the analyser, not from the sample surface.** For an analyser along the surface normal and a polarisation tilted by α from the surface plane, θ_E = 90° − α. At 54.7° there is no correction.
- **Near θ_E = 90°** (s-polarised light, normal emission) s levels such as C 1s and O 1s send almost no electrons to the analyser in this model. What is measured then depends on the acceptance, incomplete polarisation and elastic scattering (not modelled). LG4X leaves a level out when W < 0.02 and warns when W < 0.3; check such results with a sample of known composition.

### 1.11

- **Sensitivity factors at the photon energy (as in EX3ms).** The Scofield factors hold for Al Kα. In *Composition* and in the report each one is now multiplied by the cross-section ratio of its level:

  RSF(hν) = RSF(Al Kα) × σ(hν) / σ(1486.6 eV)

  σ are the Yeh–Lindau subshell cross-sections (Elettra WebCrossSections, taken from the EX3ms database) for all 462 levels LG4X knows, interpolated linearly up to 1500 eV. The photon energy is the one in step 1 of each spectrum. Example at 700 eV: C 1s 1.00 → 8.17, O 1s 2.93 → 20.6, Cr 2p 11.67 → 84.2. The factors are not rescaled to C 1s = 1, because composition depends only on their ratios. The Al Kα values can be chosen instead at the top of the dialog, and a factor can still be typed by hand.
- A level that has no cross-section at its photon energy (below or just at its threshold, or above 1500 eV) is left out with the reason. A factor within 50 eV of the threshold is marked as uncertain, and regions measured at different photon energies bring up a reminder to normalise to the photon flux.
- Not included: analyser transmission and escape depth, for which the kinetic-energy exponent is available. (The angular distribution was added in 1.12.)

### 1.10

- **Fermi edge with two polynomials (as in EX3ms).** The edge is now fitted as

  I(E) = baseline(E) + Gaussian(gw) ⊗ [ amp · (1 + d1 s + d2 s² + d3 s³) · FD(E; E_F, kT) ],   s = depth below E_F (eV)

  The polynomial inside the bracket is the slope of the valence-band density of states: it multiplies the Fermi–Dirac step, so it acts only where states are occupied, and it is broadened by the resolution together with the step. The baseline is a constant or, with *Add a baseline curve → Polynomial*, a polynomial over the whole range: the slope on the empty side (higher-order light, scattered light, detector background) that continues under the edge. Step 2 shows **Occupied side**: flat / linear / quadratic / cubic, and a **Two polynomials (as in EX3ms)** link that sets both to linear in one click. The coefficients d1–d3 can be typed, held or limited under *Background settings*; the report, fit record and `reproduce_fit.py` include them. On a synthetic Au edge with a 35 %/eV density slope and a sloping background, the flat model put E_F 38 meV too high and the resolution at 0.357 eV (truth 0.300, reduced χ² 5.6); the two-polynomial model gave E_F −2 ± 1 meV, 0.302 ± 0.004 eV and χ² 1.01.
- **Fit progress in the status bar.** While a fit runs, a progress bar and a **Stop** button (or Esc) appear at the right of the status bar, and the message shows the spectrum, the current stage (first fit, other start values, value on a limit, …), the number of model evaluations, the running reduced χ² and the time. The rest of the window is locked until the fit ends. *Fit all* and *Apply model to similar spectra* fill the bar spectrum by spectrum. Stop restores the model as it was before Fit. After the fit the status bar adds the number of evaluations, fitted values and seconds to the verdict.

### 1.09

- **Pointer readout on the plot.** The energy and intensity under the pointer are shown in a small box right beside it (e.g. "BE 286.40 eV / 2306"), instead of at the far right of the status bar. The box moves to the other side of the pointer near the right or bottom edge, so it stays inside the plot; it disappears when the pointer leaves the plot, and never changes the plot's size.
- **Work function 4 eV by default** for kinetic-energy data whose file gives none (Avantage Excel exports, two-column KE text files): BE = hν − KE − 4 eV once the photon energy is entered. The photon-energy dialog suggests 4 eV; step 1 still lets you change it per spectrum, and a work function stored in the file (VAMAS, .vgd) is used as before. Projects saved earlier keep the work function they were saved with.

### 1.08

Fixes for doublets when new peaks follow the first peak:

- **Add all partners** now adds the partner of every main line, including lines that follow the first peak (before, it added nothing once peaks were linked).
- **Doublets whose second line is broader** (2p of the 3d metals, e.g. Cr 2p, Fe 2p: Coster–Kronig broadening of 2p1/2) used to leave each partner's width free, so it did not depend on the first peak. With the option on, each partner now gets a fitted width ratio (0.8–2.0) to its main line, shared by all partners in the fit: one 2p3/2 width (the first peak's) and one 2p1/2 width for all chemical states. The same happens to existing partners when the box is ticked, and to suggested peaks. Doublets with equal widths (e.g. Ag 3d, Au 4f) already followed the first peak through their main line and are unchanged.

### 1.07

- **Thermo Avantage Excel exports (.xls, .xlsx)**, as written by the Avantage data system at BL3.2Ua: *File → Open* or drag the workbook in. Each sheet with a "Kinetic Energy (E)" or "Binding Energy (E)" column becomes one spectrum, named after the sheet (e.g. wide, C1s, Cr2p, O1s); sheets such as "Titles" are skipped. Pass energy, scans, lens mode and the original .VGD path are kept with the spectrum. Reading .xls needs `xlrd`, .xlsx needs `openpyxl` (both in requirements.txt).
- **Photon energy asked once.** The export does not contain the photon energy, so after opening kinetic-energy spectra without one, LG4X asks for a single photon energy and work function for all of them and shows them in binding energy straight away. It suggests a value written in the folder or file name (BL3.2Ua folders such as `XPS_G2_PE700eV`) or else the last value entered; check it against the logbook. Both stay editable in step 1 of each spectrum.
- **Counting-statistics weighting for count rates.** Avantage writes counts per second. The counting time per point (dwell × scans = total acquisition time / number of steps, e.g. 0.5 s for 5 scans of 0.1 s) is read from the sheet, and the fit weights each point by σ = √(y t)/t, so reduced χ² and the verdict mean the same as for raw counts. The intensities are shown as exported. Avantage .vgd files get the same weighting from their DwellTime and Scans. The report and fit record give the counting time used.

### 1.06

- **New peaks follow the first peak (default).** With the tick box in step 3 on (it is on for every new spectrum), each peak added after the first, by double-click, *Add peak*, *Suggest peaks*, *Typical states* or *Duplicate*, is linked to the first peak with the same FWHM (width ratio 1) and its present distance. Both links are exact under the default link rules. The first peak's position and width are fitted, so all peaks move and broaden together, and every area stays free. Doublet partners keep their own link (splitting and area ratio) to their main line. Deleting the first peak makes the next one first, and the others follow it. Unticking removes these links; ticking links every free peak at once; both are one undo step.
- Because each distance is held at its starting value, a start position that is a little off shows up as a misfit. In the PET examples the C 1s fit goes from reduced χ² 0.9 to 4.1 and the O 1s from 1.0 to 2.1 when the suggested starts are used. To let the distances adjust, set *Limits for all peaks → Separation from the linked peak* to a range (e.g. ± 0.3 eV), or untick the box. Projects saved before 1.06 load with the option on, but their peaks are not relinked.

### 1.05

- **Exponentially modified Gaussian** ("Asymmetric (exponential Gaussian)" in the peak-shape list): lmfit's `ExponentialGaussianModel`, a Gaussian with an exponential tail towards high binding energy. The peak card shows the Gaussian FWHM and the **tail length** τ in eV (lmfit's γ = 1/τ). Unlike Doniach–Šunjić its area is finite, so the area and composition do not depend on the fit range. The position is the centre of the Gaussian, which lies below the peak top by an amount that grows with the tail; the results list the FWHM of the whole peak. Linked peaks (doublets) share the tail length scaled with the width ratio. Classic presets with an ExponentialGaussian peak now import as this shape.
- **Line shapes checked against lmfit.** `test_shapes.py` compares every shape with lmfit's own model and with an independent formula, on binding- and kinetic-energy axes (see *Peak shapes* above).

### 1.04

- **Clear all peaks.** Step 3 has a "Clear all peaks" link (also *Edit → Clear all peaks*, Ctrl+Shift+Delete) that deletes every peak of the spectrum at once, to start a new trial model. The background, range and limits for all peaks stay; one Ctrl+Z brings all the peaks back.
- **Whole row of the spectra list is clickable.** A click anywhere on an entry (name, second line, fit state or the empty space) selects the spectrum.
- **Drop-down lists ignore the mouse wheel.** Peak shape, background type, axis and every other drop-down list change only by a click (or the keyboard), so scrolling the panel no longer changes a peak shape by accident. Whole-number fields (such as the curve degree) react to the wheel only while they have the keyboard focus, like the number fields.

### 1.03

- **Background defaults and Tougaard settings.** Narrow-Shirley starts from width 20 eV and decay 5 eV. The Tougaard cross-section K(T) = B·T / ((C + C′T²)² + D·T²) is a setting everywhere it is used, starting from B = 2866, C = 1643, C′ = 1, D = 1, for the Tougaard part under a fitted background and for the "Tougaard (universal)" background. For the latter, B is matched to the high binding-energy end of the range unless it is held.
- **Peak names on the plot.** Every peak carries its name, and names stay visible at any zoom: when a peak top is above the view, its name hangs from the upper edge. *View → Peak names on the plot* switches them off.
- **Wheel and trackpad.** Scroll zooms the energy axis (or the intensity axis, or both: *View → Scroll and trackpad zoom*). Shift + scroll zooms the intensity axis, Ctrl or Cmd + scroll both. A sideways swipe moves along the energy axis; a pinch on a macOS trackpad zooms both axes.
- **Presets with the energy scale.** A model preset now stores photon energy, work function and shift. Applying it offers "Model and energy scale" or "Model only", so a beamline series can be set up from one preset.

### 1.02

- **Reproducible fit record.** The report now has, for every region, a "Fit record": energy scale, range, weighting, and every variable with value, error, start value, status (fitted, held, or tied with its expression) and limits, followed by the exact formulas of the shapes and backgrounds used. The same record is embedded in the report as JSON and can be exported (*File → Export fit record*). `reproduce_fit.py` rebuilds the fit curves from it with numpy and scipy alone.
- **Model presets.** *File → Save this model as a preset* stores range, background and its settings, baseline curve, peaks, links, and all general and per-peak limits; *Apply a model preset* puts them on another spectrum, which keeps its own energy shift. A fit record can be applied the same way.
- **Baseline curve types.** Besides the spline through points: a B-spline with control points (degree 1 to 3), which is gentler, and a polynomial (degree 1 to 3), which needs no points.
- **Background settings.** A dialog in step 2 lists the variables of the chosen background (for narrow-Shirley: step, width, decay, Tougaard part, baseline level) with start value, hold and limits, plus the number of end points averaged and multi-start.
- **Auger lines.** *Mark elements* draws Auger lines as well as core levels; identification looks for each Auger group of the elements found where it must be, and says which ones fall outside the scan (with Al Kα, C KLL lies near 1220 eV binding energy).
- **Steady plot, pointer read-out.** The hint line under the plot has a fixed height, so the plot no longer resizes as the pointer moves; energy and intensity under the pointer are shown in the status bar.
- **Clear all.** *File → Close all spectra*, or "Clear all" above the list.

### 1.01

- **Limits on every value, general and per peak.** Position, width, area and the shape values can each be free, held, kept between two values, or kept within ± a deviation from the present value (an amount or a percentage). "Limits for all peaks" sets the general rule; a peak can override it (··· on the peak card → Limits).
- **Doublet links that may vary.** Splitting, area ratio and width ratio are exact by default and can be given the same kinds of limit, for example a splitting within ± 0.2 eV. The fitted value is shown with its error.
- **Baseline curve on any background.** Points are placed and dragged on the plot; their heights are fitted or kept as placed. For Auger overlap, loss structure and secondary electrons.
- **Valence band maximum and cutoff by two-line crossing.** One line through the leading edge, one through the baseline; the crossing point is reported with its error, and for a cutoff with known photon energy the work function. The two windows are dragged on the plot.
- **NEXAFS.** Photon-energy axis, arctangent and error-function edge steps under the resonances; step position and width can be typed and held.
- **Kinetic-energy data.** Enter the photon energy (and work function) in step 1 and the spectrum is shown and fitted in binding energy.
- **Survey scans.** "Identify peaks" labels core levels and Auger groups and estimates the overall charging shift; "Mark elements" overlays all lines of chosen elements.
- **Window and layout.** View menu: window size (presets, custom, fill the screen), plot and panel widths (also by dragging the dividers), text size 85–150 %, dark theme. Settings are remembered. The window never exceeds the screen.
- **Examples** for each kind of analysis (press Examples).

---

The notes below describe the classic interface and the formulation shared by both. Its manual is the [main readme](../README.md) of the repository.

# Classic interface: revision 0.10

- **Values keep their digits.** Tables show six significant digits instead of two decimals. Before, a fitted area of 0.0042 was written back as 0.00, and a ratio of 0.6667 in a preset was loaded as 0.67.
- **Held values stay as typed.** Before, a held width of 0.4255 became 0.43 after the first fit, so the next fit used another value.
- **No leftovers from the previous model.** *New*, the built-in examples and presets of older versions now clear links and limits that they do not contain.
- **Photon energy is kept.** Presets with empty `hn`, `wf` or range cells no longer erase the present ones, so the periodic table stays at the right energy.

`python test_classic.py` checks these points. Presets saved with revision 0.09 contain the numbers that the tables showed then. Repeated fits can differ slightly from 0.09, because the start values are no longer rounded.

# Classic interface: revision 0.09 notes

Run with `python main.py` (Windows, macOS, Linux). Install dependencies with `pip install -r requirements.txt`.
`python test_backgrounds.py` checks the background algorithms against synthetic spectra with known answers.

## Bugs fixed

The program did not start on current installations. matplotlib ≥ 3.6 renamed the `seaborn-pastel` style. On macOS and Linux, the periodic table also crashed on Python ≥ 3.10 because `QRect` received floats; Windows escaped only because its scale factor is 1.

In Voigt and skewed-Voigt peaks, the **gamma value in the table was silently ignored**. lmfit ties gamma to sigma by default, and the old code only set its value. Now a gamma value in the table is used and fitted independently (bounded ≥ 0). An empty gamma cell keeps lmfit's tie (gamma = sigma). Old presets with Voigt peaks can give different results for this reason.

Other fixes:
- File I/O uses explicit UTF-8, so VAMAS files with non-ASCII comments no longer fail on Windows.
- Unknown VAMAS axis labels no longer crash the export.
- Bad constraints show a message instead of crashing the program.

## Backgrounds (checked against synthetic spectra)

| Method | Type | What it does |
|---|---|---|
| Shirley | static | Iterative Proctor–Sherwood. End points are now the mean of `avg` points at the ends of the selected range. The old code used single minimum points, which shifted with noise (e.g. 115/30 instead of 150/50). Vectorised: about 100× faster. |
| Tougaard | static | K(T) = B·T/((C + C′T²)² + D·T²). Universal: C=1643, C′=1, **D=0**; the old default D=1 added a small bias. Polymers: C=551, C′=−1, D=436. B is solved in closed form (about 2 ms instead of about 10 s for 1200 points). |
| Active Shirley | active | BG = offset + k·∫(fitted peaks). k is optimised with the peaks. |
| Active Tougaard | active | BG = offset + B·K⊗(fitted peaks). B is optimised with the peaks, with C, C′, D taken from the Tougaard row. |
| Peak-independent Shirley | active | BG = offset + k·∫(data − BG), refined self-consistently while k is fitted with the peaks. |
| Slope Shirley | active | Peak-independent Shirley plus a slope term k_slope·∬(data − BG) (Herrera-Gómez). |
| Narrow-Shirley (NS) | active | Herrera-Gómez et al., *J. Phys. Chem. C* 129 (2025) 22624, eqs 4–5. See below. |

Active parameters are in the row "Active BG (k\|B\|sNS, k_slope, offset, Tw, σd)". Leave the cells empty for automatic start values; a checkbox holds the value. The **Options** tab sets the energy-axis convention. Choose "Binding energy" if your BE data is stored ascending.

*Peak-independent* Shirley has no single standard definition. The table above gives the definition used here.

### Narrow-Shirley, as in the paper

B_NS(E) = s_NS ∫₀^∞ P(E+T)·S(T) dT, where S = 1 for 0 ≤ T ≤ T_w and exp(−((T−T_w)/σ_d)²) for T > T_w.

- **Fitted parameters:** s_NS, T_w and σ_d are fitted together with the peaks. Hold any of them with the checkboxes in the "Active BG" row. Fitted values go back into the table, with errors in the tooltips.
- **Which peaks generate it:** row `bg_link` in the peak table. Tick the photopeaks; untick Gaussians that model other intrinsic-background features (paper Tables 1–6). A value in `bg_link` gives that peak its own s_NS (as for Ni 3p vs 3s, Table 5). T_w and σ_d are always shared.
- **Extrinsic part:** a Tougaard term B·∫K(T)(J(E+T) − baseline)dT of the measured spectrum, with B fitted (Options → "Extrinsic background", on by default; it also applies to the other active Shirley types). Fix B in the Constraints tab, e.g. `bgt_B = 3000`.
- **Plot and export:** the plot shows Tougaard (extrinsic) and narrow-Shirley (intrinsic) separately, as in the paper's Fig. 1c, and the CSV has `bg_intrinsic` / `bg_extrinsic` columns. The Results tab reports the NS area / linked-peak area ± error (the quantity in the paper's Fig. 9).
- **Multi-start:** NS and the extrinsic Tougaard can trade off, so χ² has several minima. By default the fit restarts from four (T_w, σ_d) pairs and keeps the lowest χ² (Options → Multi-start). A warning appears when T_w + 2σ_d exceeds the fit range (the paper recommends NS for ranges > ~15 eV).

**Validation** (synthetic 60 eV spectrum: photopeak + NS (s=0.02, T_w=8, σ_d=6) + broad intrinsic Gaussian + self-consistent extrinsic Tougaard (B=2000) + Poisson noise; 30 noise realisations):
- 29/30 runs land on the true minimum, and the parameter means are unbiased.
- Reported errors match the real scatter for s_NS, B and the peak areas (ratio 0.96–1.25). For T_w and σ_d they are ~1.4× too small, because these two are strongly anti-correlated and nonlinear.
- Per-peak s_NS with shared T_w, σ_d recovers the true s ratio (0.389 vs 0.40).
- `test_backgrounds.py` checks the NS integral against brute-force eq 4 (2×10⁻⁴), confirms that it equals Shirley near the peak and for T_w → ∞, and that it decays to ~0 beyond T_w + 4σ_d.

## Peak-width constraints

Two new rows in the peak table, `wid_ref` and `wid_ratio`, set FWHM(peak) = ratio × FWHM(reference):
- **Same model:** sigma is scaled by the ratio, and so is the Lorentzian gamma for Voigt peaks.
- **Gaussian, Lorentzian, pseudo-Voigt and Voigt in any combination:** the peaks are tied exactly through the FWHM formulas.
- **Other shapes:** sigma ratio only, flagged "(σ-ratio only)" in the results.

For anything else, use the **Constraints** tab with lmfit expressions:
```
g2_sigma = g1_sigma                    # tie
g2_center = g1_center + dE             # use own variable…
dE ~ 1.2 [0.8, 1.6]                    # …defined as free, with bounds
g3_amplitude = 0                       # fix
so_ratio = g2_amplitude/g1_amplitude   # derived quantity, reported ± error
```

## Uncertainties (Results tab, export)

The Results tab and export show value ± 1σ for each peak's center, FWHM, height, area (within the range) and area %. The errors come from lmfit's covariance matrix. FWHM, height, area and % are propagated with all correlations (J·C·Jᵀ), so constraints and correlated peaks are handled correctly.

The Results tab also shows:
- Fit statistics: χ², reduced χ², R-factor, Abbe criterion (about 1 means random residuals; much less than 1 means systematic misfit), AIC and BIC.
- Correlations with |r| ≥ 0.8.
- Warnings, e.g. for a parameter at a bound or a singular covariance.

The plot shows a 2σ confidence band, and normalised residuals when Poisson weights are on. Exports are `_fit.txt` (report), `_fit.csv` (curves, BG, residual, band) and `_fit_peaks.csv` (peak table with errors).

**Monte Carlo check** (40 noise realisations, Poisson weights). With an active background, the reported errors match the real scatter (ratios 0.82–1.09). With a static background, area errors are **underestimated by about 1.6–1.8×**, because noise in the subtracted background is ignored. Use active backgrounds when the error bars matter. For raw count data, tick "Poisson weighting" in Options.

## Instrument file import

Use *Importing data → Import instrument file (spe, xy, vgd, vms)*. Several files can be selected at once. Each region (and each cycle) becomes one spectrum in the file list. Each spectrum is written as a two-column text file next to the source file, or to a temporary folder if that folder is read-only, with the energy converted to binding energy (BE = hν − KE − WF) and the photon energy in the header.

| Format | Notes |
|---|---|
| SPECS Prodigy `.xy` | Regions, cycles and curves become separate spectra. Separate scans are averaged. Excitation energy and effective work function are read per region. Plain two-column `.xy` files are read too. |
| PHI MultiPak `.spe` | SPECTRUM files from PC (little-endian, float32) and UNIX (big-endian, float64) systems. Intensities in c/s. Profile/line-scan/map files are rejected with a message. |
| Thermo Avantage `.vgd` | Single spectra (needs `pip install olefile`). Photon energy, work function and energy scale are read from the file's property set. |
| VAMAS `.vms` | As before. |

`python test_formats.py <folder>` checks the readers against your example files. The checks cover peak positions (PTFE CF₂ 291.25 eV, survey F 1s 688.5 eV, PET C 1s component spacings), point counts, energy axes and scan averaging.

Limits:
- **Unknown cases:** the readers were built from these example files. A `.vgd` holding several spectra (e.g. a depth profile), or an `.spe` with other data types, is reported as unsupported rather than guessed.
- **Avantage energy scale:** `EnergyScale = 0` is taken as kinetic energy. The survey's secondary-electron tail and Fermi edge confirm this for the examples, but no file with the other value was available.
- **Intensity units:** PHI files store c/s and Avantage does not state its unit. Poisson weighting assumes raw counts.
- **Not yet supported:** Avantage `.avg` and Kratos files. Send examples to add them.

## Energy-scale (charge) correction

The last row of the background table is **BE shift (ΔE, ref peak, ref BE)**. BE(corrected) = BE(measured) + ΔE; on kinetic-energy axes the shift is subtracted instead. The plot, the fit and all reported positions use the corrected scale. The exported CSV also contains `x_measured`.

- **Manual ΔE:** type the shift. Peak centres, centre bounds, the fit range and model-background centres in the tables move with it, so they stay on the same features.
- **From a reference peak:** tick the checkbox and enter the peak number and its reference BE (e.g. 284.8 eV for adventitious C 1s). After each fit, ΔE is set so that this peak sits at the reference BE, and the fit is repeated once on the corrected scale.
  - **Results text:** ΔE is reported with its error (the error of the reference peak's centre).
  - **Results table:** the column *Center − ref + ref BE* gives every peak's position relative to the reference. Its error includes the correlation with the reference peak.
- **Other regions:** untick the checkbox to keep ΔE fixed, then load other regions of the same sample (e.g. O 1s after C 1s). The same correction is applied to them.

Example (PET, PHI file, charged by about −1.5 eV): with C–C as the reference at 284.8 eV, ΔE = +1.4976 ± 0.0023 eV, and C–O and O–C=O move to 286.33 and 288.76 eV.

Absolute energies typed into the Constraints tab (e.g. `g2_center = 286.5`) are not shifted automatically.

## Fermi-Dirac edge

The FD row now reads `FD (amp, ctr, kt, side, gw)`. The fitted function is amp / (exp(±(E − E_F)/kT) + 1), on top of the polynomial background.
- **side = +1 (default):** the plateau of occupied states is on the positive binding-energy side of E_F, the physical density of occupied states. On kinetic-energy axes that is the low-KE side, the same as before.
- **side = −1:** mirrored, the previous behaviour on binding-energy axes.

The axis type follows Options → Energy axis (auto: descending = BE). Empty amp/ctr/kt cells get automatic start values from the edge.

**Instrumental broadening (`gw`):** the last cell of the FD row is the **FWHM** (eV, not σ; σ = gw/2.3548) of a Gaussian convolved with the edge. Its checkbox holds it. Empty, or 0 with the checkbox ticked, means no convolution. 0 with the checkbox unticked means "fit gw": it starts from an automatic value, because the fit cannot move away from exactly 0. The Results tab has a Fermi-Dirac line with E_F, kT (with T in K), the 10–90 % edge width, gw as FWHM and σ, and whether the convolution was on. The convolution integrates the analytic edge against the Gaussian, so it is exact up to the ends of the range and smooth in `gw`. It agrees with the exact erfc solution in the kT → 0 limit to within 0.2 %.

kT and `gw` both broaden the edge and are almost interchangeable (correlation ≈ −0.99 on a 300 K test edge). Hold one of them, normally kT at k_B·T (0.02585 eV at 300 K), and fit the other.

Test (300 K edge, gw = 0.35 eV, Poisson noise):

| Fit | Result |
|---|---|
| kT held at k_B·T | gw = 0.353 ± 0.006 eV |
| Both free | gw = 0.25 ± 0.06 eV, kT = 0.065 ± 0.014 eV |
| No convolution | kT = 0.091 eV (absorbs the broadening) |

Typed start values are now always kept for model backgrounds (FD, arctan, erf, cutoff). Before, one empty cell replaced all of them with automatic guesses, including held ones.

Test (synthetic edge, E_F = 0.05 eV, kT = 0.10 eV, Poisson noise): the BE and KE axes give E_F = 0.0512 ± 0.0024 eV and kT = 0.1028 ± 0.0021 eV, with amplitude +1000.7 (true 1000). With side = −1, the same edge needs a negative amplitude and a large offset.

Parameters that have no influence on the fit range (e.g. the obligatory peak left outside a Fermi-edge window) are now held automatically when they would otherwise prevent all uncertainties from being estimated.

## Background-only fits

All peaks can be removed: Fit and Evaluate then fit the background model alone, e.g. a Fermi edge with the FD background, or a step with arctan/erf. Adding a peak no longer resets the background type to Shirley.

## Arctan and erf steps: side

The arctan and erf rows now read `(amp, ctr, sig, side)`:

| Background | Function |
|---|---|
| arctan | amp·(½ + arctan(side·(E − ctr)/sig)/π) |
| erf | amp·(1 + erf(side·(E − ctr)/sig))/2 |

- **side = +1 (default):** the step rises towards higher energy (as plotted, on any axis). This is identical to lmfit's StepModel used before, so existing fits and the C K edge preset are unchanged.
- **side = −1:** the step rises towards lower energy, so a falling edge is fitted with a positive amplitude.

`sig` is now kept positive (side sets the direction; in lmfit a negative sigma silently flipped the step). For erf, `sig` is not a Gaussian σ: the edge derivative is a Gaussian of standard deviation sig/√2, i.e. FWHM = 1.665·sig.

## Total Fermi-edge width

The Results tab reports the total width of the fitted edge, thermal plus Gaussian. It is computed numerically from the fitted model, with errors from the kT–gw covariance, in two forms:
- **10–90 % rise width:** bare edge 4.394 kT; pure Gaussian step 1.088 gw.
- **FWHM of −dI/dE:** bare edge 3.525 kT; pure Gaussian step gw.

kT and gw are strongly anti-correlated, so the total width is determined much better than either part.

Test (300 K edge, gw = 0.35 eV, true 10–90 % width 0.399 eV): the 10–90 % width is 0.402 ± 0.006 eV with kT held, 0.402 ± 0.006 eV with kT and gw both free (each part then ±20 %), and 0.401 ± 0.006 eV without convolution.

## Abbe criterion (all fit models)

A = Σ(r_{i+1} − r_i)² / (2 Σ(r_i − r̄)²) is computed for every fit and evaluation, for any background type, with or without peaks. It is shown in the Results tab and the status bar.
- **Weighted residuals:** with Poisson weighting on, A uses the normalised residuals.
- **Expected spread:** for uncorrelated noise, A = 1 ± σ_A, with σ_A² = (N−2)/((N−1)(N+1)) ≈ 1/N. The Results give z = (A − 1)/σ_A and a verdict:
  - |z| < 2: consistent with random noise
  - z < −2: systematic structure in the residual (the model misses a feature)
  - z > +2: alternating residuals (e.g. smoothed or interpolated data).

Example (synthetic C 1s with a Shirley-type background, Poisson weights): Shirley-family backgrounds give A = 0.92–1.03 (consistent with noise). Tougaard, polynomial and step-type backgrounds give −12σ to −18σ.

### Abbe criterion as a fit method

Options → Fit method → *Abbe criterion (maximise A)*. The fit first finds the least-squares solution, then maximises A of the (weighted) residual with Nelder-Mead.
- **Offsets:** A does not see a constant offset, so offset parameters (polynomial c0, active-background offset) are held during that step and then set by least squares.
- **No error bars:** covariance uncertainties are not defined for this objective and are shown as n/a.
- **Results:** they report A and χ² for both the least-squares start and the Abbe result.

Monte Carlo (30 noise realisations of a two-peak C 1s spectrum, Active Shirley, Poisson weights):

| Objective | Result |
|---|---|
| maximise A (implemented) | Same means and scatter as least squares (scatter ratio 1.00 for area %, FWHM, centre and area), so it reproduces least squares, without error bars |
| drive A to 1 (tested, rejected) | 14–46 % more scatter and a larger bias (small-peak area +20 vs +6 counts). When noise gives A > 1, the only way to reach 1 is to add smooth misfit to the model; when A < 1, a smooth model cannot raise it |

For counting noise, least squares is the maximum-likelihood estimator. A is best used as a diagnostic (reported with its significance after every fit) and for comparing models.

## Zoom is kept

Fit and Evaluate keep the current zoom/pan of the plot when the spectrum is the same. If ΔE changes, the zoom window moves with the data. The toolbar's *Home* returns to the automatic view. Loading another spectrum shows its full range.

## Other changes in this revision

**Y range after a fit.** The y axis is scaled to the measured spectrum, the same view as right after loading, plus a margin; the extra margin at the top leaves room for the legend. It is no longer stretched by the 2σ band, which can be much larger when the model is poorly determined. Zoom out with the toolbar's zoom tool (right-drag) or pan to see more. *Home* returns to this view.

**Peak labels.** A new `label` row (first row of the peak table) names each peak, e.g. "C-C" or "Sr 3d5/2". The label is used in the plot legend, the Results table and the exported `_peaks.csv` (column `label`). Empty = peak_n.

**Parameters on a bound and the 2σ band.** A parameter that ends on its bound (e.g. extrinsic B = 0, or a peak area = 0) gets a meaningless, huge linearised error. That error inflates correlated errors and the confidence band. The fit now handles this in three steps:
1. If `leastsq` stopped on a bound, it retries from the start values with `least_squares`, whose trust-region method handles bounds natively, and keeps the better fit. `leastsq` can trap parameters on bounds.
2. Parameters that are still on a bound are fixed there and refitted. This is reported in Results and can be switched off in Options → Bounds.
3. A warning appears when the 2σ band is more than 3× the residual noise, listing the worst-determined parameters.

With the extrinsic Tougaard on, the automatic start values now split the background half/half between the intrinsic and extrinsic parts. Before, the background was counted twice, which pushed peaks onto their zero bound on the first fit.

**Plot.** Legend entries are short (`NS BG`, `Shirley BG`, `Tougaard BG`, `2σ`, `res/σ`), and the legend can be **dragged with the mouse** when the pan/zoom tool is off. The 2σ confidence band is light grey, so it isn't confused with peak fills.

Peak amplitudes are now bounded ≥ 0, unless you set `amp_min` yourself. Before this, intrinsic-background Gaussians could take negative areas.

## Compatibility

Background indices 0–6 are unchanged. The BE-shift row is new; presets without it keep the current ΔE. Old `.dat` presets and the built-in C1s / C K edge presets have no label row; one is inserted automatically on load. New presets are saved with `pk_format: 3` (label in the first row); presets saved with the label in the second row (`pk_format: 2`) are converted on load. Index 10 is now the paper's narrow-Shirley; the previous windowed version is gone, and its 'Narrow window' row is removed. New presets also store the constraints text and the options.
