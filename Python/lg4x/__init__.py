"""LG4X -- XPS curve fitting with a guided, direct-manipulation interface.

Package layout (see ARCHITECTURE.md for how the parts work together)
    model     data model: spectrum, peaks, limits, background, fit specification, result
    engine    GUI-free fitting engine (a package: one module per step of a fit)
    library   core-level lines, spin-orbit splittings, typical chemical states
    assist    peak suggestion, background recommendation, verdicts, survey identification
    quant     atomic-percent quantification across regions
    report    HTML report, methods paragraph, CSV export
    project   file import, project save/load, built-in example spectra
    plotting  colours and the routine that draws a spectrum (screen and report)
    ui        the PyQt5 interface
"""
__version__ = '1.3.0'
