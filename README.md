# LG4X: lmfit GUI for XPS

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.3901523-blue)](https://doi.org/10.5281/zenodo.3901523)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

**LG4X** is a graphical interface for curve fitting of [XPS](https://en.wikipedia.org/wiki/X-ray_photoelectron_spectroscopy), UPS and NEXAFS spectra. It is built on [lmfit](https://lmfit.github.io/lmfit-py/), the non-linear least-squares package for Python, and needs no programming.

This repository contains two interfaces:

| | Guided interface | Classic interface |
|---|---|---|
| Start with | `python lg4x_app.py` | `python main.py` |
| Revision | 1.13 | 0.10 |
| How it works | Work on the spectrum itself, step by step | All parameters, limits and links in tables |
| Choose it for | First fits, composition, reports | Free-form constraint expressions, existing presets |
| Manual | [Python/README.md](Python/README.md) | **This page** |

Both are installed in the same way. Presets saved in the classic interface can be imported in the guided one.

![Classic interface with a fitted C 1s spectrum of PET](Images/classic_c1s_fit.png)

*The classic interface: C 1s of PET (`Example/PET_C1s.csv`) fitted with three Gaussian peaks on a Shirley background.*

**Contents:** [Installation](#installation) · [First fit](#first-fit-in-five-minutes) · [Window](#the-window) · [Import](#importing-data) · [Presets](#fitting-presets) · [Backgrounds](#backgrounds) · [Peaks](#peaks) · [Constraints](#constraints-tab) · [Results and export](#results-and-export) · [More examples](#more-examples) · [Troubleshooting](#troubleshooting) · [Files](#files-in-this-repository) · [Citing](#citing) · [References](#references)

## Installation

1. Download this repository (*Code → Download ZIP*) and unzip it, or use `git clone https://github.com/hidecode221b/LG4X.git`.
2. Install [Miniconda](https://docs.conda.io/en/latest/miniconda.html) and open *Anaconda Prompt* (Windows) or a terminal (macOS, Linux).
3. Create an environment named `lg4x` and install the packages. Replace the path with the place where you unzipped the files.

```
conda create -n lg4x python=3.12
conda activate lg4x
cd path/to/LG4X-master/Python
python -m pip install -r requirements.txt
```

4. Start the classic interface:

```
python main.py
```

The next time, only `conda activate lg4x`, the `cd` line and `python main.py` are needed.

<details>
<summary>Without Miniconda</summary>

With Python 3 from [python.org](https://www.python.org/) or [Homebrew](https://brew.sh/), use a virtual environment in the `Python` folder:

```
python -m venv .venv
.venv\Scripts\activate            (Windows)
source .venv/bin/activate         (macOS, Linux)
python -m pip install -r requirements.txt
python main.py
```

On macOS and Linux, the first command may be `python3`.
</details>

The required packages are PyQt5, lmfit, numpy, scipy, pandas and matplotlib, plus olefile, xlrd and openpyxl for instrument files. The minimum versions are in [requirements.txt](Python/requirements.txt).

## First fit in five minutes

This example reproduces the figure above.

1. **Import.** *Importing data → Import csv*, then choose `Example/PET_C1s.csv`.
2. **Set the range.** In the first row of the background table, type `290.5` and `282`, and tick the box in front of each number. Leave the background at *Shirley BG*.
3. **Start with one peak.** *Fitting preset → New* places one Gaussian on the highest point.
4. **Add two peaks** by pressing *add peak* twice, then type the start values:

   | Row | peak_1 | peak_2 | peak_3 |
   |---|---|---|---|
   | `label` | C-C | C-O | O-C=O |
   | `center` | 284.6 | 286.2 | 288.6 |
   | `sigma` | 0.5 | 0.5 | 0.5 |
   | `amp` | 4000 | 1200 | 1200 |
   | `wid_ref` | | 1 | |

   `wid_ref = 1` gives peak 2 the same width as peak 1.
5. **Check** the start values with *Evaluate*, which draws the curves without fitting.
6. **Fit** with *Fit*. The tables are updated, and the numbers with their errors are in the *Results* tab.
7. **Save.** *Export* writes the results. *Fitting preset → Save* keeps the whole setup for the next spectrum.

Result to compare with:

| Peak | Center (eV) | FWHM (eV) | Area % |
|---|---|---|---|
| C-C | 284.606 ± 0.002 | 1.012 ± 0.004 | 62.3 ± 0.2 |
| C-O | 286.140 ± 0.006 | 1.012 ± 0.004 | 20.2 ± 0.1 |
| O-C=O | 288.565 ± 0.004 | 0.810 ± 0.010 | 17.5 ± 0.2 |

The errors are statistical only. The choice of background and peak shape usually changes the areas by more than this.

## The window

| Part | Purpose |
|---|---|
| **Importing data** | Open spectra |
| **File list** | Switch between imported spectra, or clear the list |
| **Fitting preset** | New, load, append or save a setup, built-in examples, periodic table |
| **Background menu** (*Shirley BG* at start) | Type of background |
| **Evaluate** | Draw the model with the values in the tables, without fitting |
| **Fit** | Optimise the parameters |
| **Export** | Save results, curves and peak table |
| **Background table** (top right) | Range, photon energy, background parameters, energy shift |
| **add peak / rem peak** | Add or remove the last peak |
| **Peaks** tab | Start values, limits and links of every peak |
| **Constraints** tab | Free-form rules between parameters |
| **Results** tab | Values ± 1σ, fit statistics and warnings |
| **Options** tab | Energy axis, fit method, weighting, error handling |

**The tick boxes.** A tick in front of a *value* holds it at that value. A tick in front of a *limit* (`_min`, `_max`) or a *range* value switches it on. Empty cells are ignored.

Most row names have a tooltip: hold the pointer over the name to see it.

![Options tab](Images/classic_options.png)

## Importing data

| Menu entry | Reads |
|---|---|
| Import csv | `.csv`, comma separated |
| Import txt | `.txt`, tab or space separated |
| Import vms | VAMAS `.vms`, `.npl` |
| Import instrument file | PHI MultiPak `.spe`, SPECS Prodigy `.xy`, Thermo Avantage `.vgd`, VAMAS; several files at once |
| Open directory | All `.csv` and `.txt` files in a folder |

**Text files** have the energy in the first column and the intensity in the second. The first row is the header and is not read as data. If the header contains the photon energy, for example `PE: 600 eV`, it is entered in the table.

**VAMAS and instrument files** are converted to one tab-separated text file per spectrum, written next to the original file. LG4X can therefore also serve as a converter for other programs. XPS and UPS data are converted to binding energy.

**Energy axis.** Descending energies are taken as binding energy, ascending energies as kinetic or photon energy. If your binding energies are stored in ascending order, choose *Binding energy* in the *Options* tab. Otherwise the Shirley and Tougaard backgrounds rise on the wrong side.

Energy and intensity can also be calibrated beforehand in Excel with [EX3ms](https://github.com/hidecode221b/xps-excel-macro). Charge correction inside LG4X is described under [BE shift](#charge-correction).

**Start folder.** File dialogs open in your home folder at first. To change this, edit the line `self.filePath = QtCore.QDir.homePath()` in `main.py`, for example to `self.filePath = '/Users/me/xps_data'`.

## Fitting presets

| Entry | Effect |
|---|---|
| New | One Gaussian on the highest point of the spectrum |
| Load | Replace the present setup with a saved one |
| Append | Add the peaks of a saved setup to the present ones |
| Save | Save all tables, constraints and options as `_pars.dat` |
| C1s | Example: four C 1s peaks at fixed positions and widths |
| C K edge | Example: NEXAFS carbon K edge, nine peaks on an arctan step |
| Periodic Table | Mark the lines of chosen elements in the plot |

[Preset/Presets.zip](Preset/Presets.zip) contains more than 900 ready-made presets, one per element and core level (for example `Ag3d_par.dat`), based on standard binding energies. Adjust the amplitudes to your intensity scale.

A preset is a plain text file holding one list:

> [*background type*, [*background table*], [*peak table*], {*constraints and options*}]

Presets of older versions have no fourth part and can still be loaded.

### Periodic table

Click an element to mark its core levels (red) and Auger lines (green). *Refresh* draws the marks again after another spectrum is loaded, and *Clear* removes them. The positions follow the photon energy `hn` and work function `wf` in the first row of the background table:

> BE = hn − wf − KE

| Survey of ITO at 600 eV with O, In and C marked | Periodic table |
|---|---|
| ![Survey scan with element marks](Images/classic_survey.png) | ![Periodic table window](Images/classic_periodic_table.png) |

## Backgrounds

| Background | Kind | Row and parameters |
|---|---|---|
| Shirley | static | `cv` convergence, `it` maximum iterations, `avg` points averaged at each end |
| Tougaard | static | `B`, `C`, `C'`, `D`. Universal curve: 1643, 1, 0. Polymers: 551, −1, 436. `B` is calculated |
| Polynomial | model | `bg_c0` to `bg_c3`, third order |
| Fermi-Dirac | model | `amp`, `ctr` (E<sub>F</sub>), `kt`, `side`, `gw` (Gaussian FWHM) |
| Arctan, Erf | model | `amp`, `ctr`, `sig`, `side`, for NEXAFS edge steps |
| VBM/Cutoff | model | `ctr` and `d1` to `d4`: fourth-order polynomial that starts at the edge `ctr` |
| Active Shirley, Active Tougaard | active | Generated by the fitted peaks |
| Slope Shirley, Peak-independent Shirley | active | Generated from the data |
| Narrow-Shirley (NS) | active | After Herrera-Gómez *et al.* (2025) |

- **Static** backgrounds are calculated from the data and subtracted before the fit. Their uncertainty is not included in the errors.
- **Model** backgrounds are fitted together with the peaks.
- **Active** backgrounds are also fitted together with the peaks, so the errors include them. Their parameters are in the row *Active BG*; empty cells get automatic start values.

**The polynomial is added to every background.** It is off at the start, because its four values are 0 and held. Untick a coefficient to fit it.

The equations, tests and validity limits of all backgrounds are in the [revision 0.09 notes](Python/README.md#classic-interface-revision-009-notes).

### Charge correction

The last row, *BE shift*, moves the energy scale: BE(corrected) = BE(measured) + ΔE.

- **Known shift:** type ΔE.
- **From a reference peak:** tick the box, then enter the peak number and its reference energy, for example peak `1` and `284.8`. ΔE is calculated after each fit and reported with its error.
- **Other regions of the same sample:** untick the box to keep ΔE, then load the next spectrum.

## Peaks

| Model | lmfit name | Parameters besides `amp`, `center`, `sigma` |
|---|---|---|
| g | [Gaussian](https://lmfit.github.io/lmfit-py/builtin_models.html#gaussianmodel) | |
| l | [Lorentzian](https://lmfit.github.io/lmfit-py/builtin_models.html#lorentzianmodel) | |
| v | [Voigt](https://lmfit.github.io/lmfit-py/builtin_models.html#voigtmodel) | `gamma`: Lorentzian width; empty = same as `sigma` |
| p | [PseudoVoigt](https://lmfit.github.io/lmfit-py/builtin_models.html#pseudovoigtmodel) | `frac`: Lorentzian fraction, 0 to 1 |
| e | [ExponentialGaussian](https://lmfit.github.io/lmfit-py/builtin_models.html#exponentialgaussianmodel) | `gamma`: decay rate |
| s | [SkewedGaussian](https://lmfit.github.io/lmfit-py/builtin_models.html#skewedgaussianmodel) | `gamma`: skewness |
| a | [SkewedVoigt](https://lmfit.github.io/lmfit-py/builtin_models.html#skewedvoigtmodel) | `gamma`, `skew` |
| b | [BreitWigner](https://lmfit.github.io/lmfit-py/builtin_models.html#breitwignermodel) | `q` |
| n | [Lognormal](https://lmfit.github.io/lmfit-py/builtin_models.html#lognormalmodel) | |
| d | [Doniach](https://lmfit.github.io/lmfit-py/builtin_models.html#doniachmodel) | `gamma`: asymmetry |

- **`amp` is the peak area** for the Gaussian, Lorentzian, Voigt and pseudo-Voigt shapes, not the height.
- **`sigma` is not the FWHM.** FWHM = 2.355 × `sigma` for a Gaussian and 2 × `sigma` for a Lorentzian or pseudo-Voigt. The *Results* tab gives the FWHM directly.

### Linking peaks

| Rows | Rule |
|---|---|
| `amp_ref`, `ratio` | area = `ratio` × area of the reference peak |
| `ctr_ref`, `ctr_diff` | center = center of the reference peak + `ctr_diff` |
| `wid_ref`, `wid_ratio` | FWHM = `wid_ratio` × FWHM of the reference peak (empty = 1) |
| `bg_link` | ticked: this peak generates the active background |

**Example, spin-orbit doublet.** The area ratio of a doublet follows the degeneracy 2*j* + 1. For Ag 3*d* it is 6 : 4 for *j* = 5/2 and 3/2. Take 3*d*<sub>5/2</sub> as peak 1, and set for peak 2: `amp_ref` = 1, `ratio` = 0.667, `ctr_ref` = 1, `ctr_diff` = 6.0, `wid_ref` = 1.

![Simulated Ag 3d doublet](Images/classic_simulation.png)

*Simulation without data: with "File list" selected, Evaluate draws the model over the range in the background table with `pt` points.*

Atomic ratios need the peak areas divided by sensitivity factors. The classic interface reports areas only; composition is available in the [guided interface](Python/README.md).

## Constraints tab

Rules that do not fit into the table are written here, one per line. A parameter name is the model letter, the peak number and the lmfit name, such as `g1_sigma` or `v2_gamma`. *Refresh names* lists all of them, and a double-click inserts one.

| Line | Meaning |
|---|---|
| `g2_sigma = g1_sigma` | tie two parameters |
| `g3_amplitude = 0` | hold at a value |
| `g1_sigma ~ 0.6 [0.3, 1.0]` | free, with start value and limits |
| `dE ~ 1.5 [1.2, 1.8]` | new variable of your own |
| `g2_center = g1_center + dE` | use it in an expression |
| `ratio_CO = g2_amplitude / g1_amplitude` | derived quantity, reported with its error |

![Constraints tab](Images/classic_constraints.png)

## Results and export

![Results tab](Images/classic_results.png)

The *Results* tab lists center, FWHM, height, area and area % as value ± 1σ, followed by all parameters, strong correlations and warnings. Read the warnings before using the numbers.

The **Abbe criterion** tells whether the residual looks like noise: about 1 is random, and a much smaller value means that the model misses a feature. In the C 1s example it is 0.71 (−3.8σ), so some structure remains.

*Export* asks for one name and writes three files:

| File | Content |
|---|---|
| `name_fit.txt` | Results, peak table, all table settings, lmfit report |
| `name_fit.csv` | Energy, data, fit, background, residual, 2σ band and every peak |
| `name_fit_peaks.csv` | Peak table with errors |

For raw counts, tick *Poisson weighting* in the *Options* tab.

## More examples

### Fermi edge

![Fermi edge of gold](Images/classic_fermi_edge.png)

*Gold, `Example/170109_1712_Ef.csv`, plot zoomed with the toolbar.*

1. Import the file and press *rem peak*, because no peak is needed.
2. Choose *Fermi-Dirac BG*. Set the range to 1 and −1 and tick both boxes.
3. In the polynomial row, untick the first box to fit the constant offset.
4. In the FD row, type `0.02585` for `kt` (300 K) and tick it. Type `0` for `gw` and leave it unticked, so that the broadening is fitted.
5. Press *Fit*. Result: E<sub>F</sub> = 0.047 ± 0.004 eV and `gw` = 0.277 ± 0.013 eV, assuming that the sample was at 300 K.

### NEXAFS carbon K edge

![Carbon K edge](Images/classic_nexafs.png)

*Diamond-like carbon, `Example/CK.csv`: import the file, choose the preset* C K edge, *then* Fit.

### Example data

The files in [Example](Example) are described in its [readme](Example/readme.md). More VAMAS spectra are available from [Spectroscopy Hub](https://spectroscopyhub.com/measurements).

## Troubleshooting

| Problem | What to do |
|---|---|
| `ModuleNotFoundError` at start | The environment is not active, or the packages are missing. Run `conda activate lg4x`, then `python -m pip install -r requirements.txt` |
| `can't open file 'main.py'` | Change to the `Python` folder first |
| The background rises on the wrong side | Set *Options → Energy axis* |
| *Fit* does nothing | Select a spectrum in the file list. Without data only *Evaluate* works |
| The fit ignores a start value | Look for a tick that holds it, or a link to another peak |
| A peak ends at zero area or on a limit | Read the warning in *Results*. Improve the start values or remove the peak |
| Voigt fits differ from those of older versions | `gamma` was ignored before revision 0.09. Empty the `gamma` cell to tie it to `sigma` as before |

## Files in this repository

| Path | Content |
|---|---|
| `Python/main.py` | Classic interface |
| `Python/xpspy.py` | Shirley, Tougaard and other background routines |
| `Python/vamas.py`, `vamas_export.py` | VAMAS import and conversion |
| `Python/xps_formats.py` | PHI, SPECS and Avantage import |
| `Python/periodictable.py`, `periodictableui.py`, `elements.py`, `elementdata.py` | Periodic table, line energies and sensitivity factors |
| `Python/lg4x_app.py`, `Python/lg4x/` | Guided interface |
| `Example/`, `Preset/`, `Images/` | Sample spectra, preset files, figures |

All files of the classic interface must stay in the same folder.

## History

- **2020:** first release of LG4X by Hideki Nakajima, Synchrotron Light Research Institute (SLRI), Thailand.
- **LG4X-V2:** [extended version](https://github.com/Julian-Hochhaus/LG4X-V2) by [Julian Hochhaus](https://github.com/Julian-Hochhaus/).
- **KherveFitting (LG4X-V3):** [advanced version](https://github.com/KherveFitting/KherveFitting/) by [Gwilherm Kerherve](https://www.linkedin.com/in/gwilherm-kerherve-3588b978/), with [installers](https://khervefitting.sourceforge.io/).
- **Revision 0.09 and the guided interface:** developed with the help of large language models (Claude Fable 5.1 and Opus 5.5). Revision 0.09 corrects errors of the classic interface and adds active backgrounds, constraints, error estimates, instrument files and charge correction. Revision 0.10 keeps all digits in tables and presets. See the [notes](Python/README.md#classic-interface-revision-010).

**Videos** (recorded with earlier versions): [Introduction of LG4X](https://youtu.be/cDXXXBfWU1w) · [Installation in Miniconda](https://youtu.be/cEbo6ZHlK-U)

## Citing

If LG4X is useful for your work, please cite [https://doi.org/10.5281/zenodo.3901523](https://doi.org/10.5281/zenodo.3901523). The metadata are in [CITATION.cff](CITATION.cff).

## References

**Databases**

- Binding energies: [X-ray Data Booklet](http://xdb.lbl.gov/).
- Photoionisation cross-sections at 1254 and 1487 eV: J. H. Scofield, *J. Electron Spectrosc. Relat. Phenom.* 8, 129–137 (1976), [doi:10.1016/0368-2048(76)80015-1](https://doi.org/10.1016/0368-2048(76)80015-1). See also the [cross-section tables](https://a-x-s.org/research/cross-sections/).
- Auger sensitivity factors (electron beam of 1, 3, 5 and 10 keV): S. Mroczkowski and D. Lichtman, *J. Vac. Sci. Technol. A* 3, 1860 (1985), [doi:10.1116/1.572933](https://doi.org/10.1116/1.572933). [Calculated yields (PDF)](http://www.materialinterface.com/wp-content/uploads/2014/11/Calculated-AES-yields-Matl-Interface.pdf).

**Methods**

- Shirley background: D. A. Shirley, *Phys. Rev. B* 5, 4709 (1972), [doi:10.1103/PhysRevB.5.4709](https://doi.org/10.1103/PhysRevB.5.4709).
- Tougaard background: [doi:10.1002/sia.740110902](https://doi.org/10.1002/sia.740110902).
- Narrow-Shirley background: A. Herrera-Gómez *et al.*, *J. Phys. Chem. C* 129, 22624 (2025).
- VAMAS format: [doi:10.1002/sia.740130202](https://doi.org/10.1002/sia.740130202).
- Binding energy referencing and XPS practice: G. Greczynski and L. Hultman, *Prog. Mater. Sci.* 107, 100591 (2020), [doi:10.1016/j.pmatsci.2019.100591](https://doi.org/10.1016/j.pmatsci.2019.100591).

**Code taken or adapted from**

- Background and VAMAS routines: [Kane O'Donnell](https://github.com/kaneod/physics/tree/master/python) and [James Mudd](https://warwick.ac.uk/fac/sci/physics/research/condensedmatt/surface/people/james_mudd/igor/).
- Periodic table: [clusterid](https://github.com/BrendanSweeny/clusterid) by Brendan Sweeny.
- First interface concept: [Songhuiming](http://songhuiming.github.io/pages/2016/05/31/read-in-csv-and-plot-with-matplotlib-in-pyqt4/) and [Stack Overflow](https://stackoverflow.com/questions/47964897/how-to-graph-from-a-csv-file-using-matpotlib-and-pyqt5).

## License

MIT. Parts taken from other authors keep their own licences; see [LICENSE](LICENSE).
