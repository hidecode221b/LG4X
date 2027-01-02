"""Regenerate docs/: the example report, the example fit record and the screenshots, from the program itself.

    python tools/make_docs.py

Run it after every change that shows in the report or in the window.  Uses Qt's offscreen platform; the
analysis screenshots come from test_app.py (LG4X_SHOTS), the dialogs from this script."""
import os
import shutil
import subprocess
import sys
import tempfile

os.environ['QT_QPA_PLATFORM'] = 'offscreen'
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
DOCS = os.path.join(ROOT, 'docs')
SCREENS = os.path.join(DOCS, 'screens')
FROM_TESTS = {'04_fitted': 'fitted', '05_undermodelled': 'verdict', '06_composition': 'composition', '07_doublet': 'doublet',
              '09_dark': 'dark', '11_spline': 'spline', '12_nexafs': 'nexafs', '13_vbm': 'vbm', '14_kinetic': 'kinetic',
              '15_survey': 'survey', '20_background_settings': 'background_settings', '21_auger_marks': 'auger_marks',
              '22_tougaard_settings': 'tougaard_settings', '23_names_zoomed': 'peak_names'}


def screenshots_from_tests():
    tmp = tempfile.mkdtemp()
    subprocess.run([sys.executable, os.path.join(ROOT, 'test_app.py')], env=dict(os.environ, LG4X_SHOTS=tmp),
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    for src, dst in FROM_TESTS.items():
        shutil.copy(os.path.join(tmp, src + '.png'), os.path.join(SCREENS, dst + '.png'))


def main():
    screenshots_from_tests()
    from PyQt5 import QtCore, QtWidgets
    app = QtWidgets.QApplication([])
    from lg4x import __version__, engine, assist, project, quant, record, report
    from lg4x.crosssection import Geometry
    from lg4x.ui.dialogs import GeometryDialog, RulesDialog
    from lg4x.ui.mainwindow import MainWindow

    # ---- report and record: the PET components have different widths, so their peaks are fitted independently
    examples = project.examples()
    sps = examples[:4] + [e for e in examples if e.name == 'Example: valence band']
    for sp in sps:
        sp.spec.options.link_first = False
        if sp.spec.background.kind not in ('fermi', 'vbm'):
            sp.spec.peaks = assist.suggest_peaks(sp)
        sp.result = engine.run(sp)
        sp.spec = sp.result.spec.copy()
    for sp, names in zip(sps, (('C–C / C–H', 'C–O', 'O–C=O'), ('C=O', 'C–O'), ('Ag 3d5/2', 'Ag 3d3/2'))):
        for pk, res, name in zip(sp.spec.peaks, sp.result.peaks, names):
            pk.label = res.label = name
        for pk, name in zip(sp.result.spec.peaks, names):
            pk.label = name
    report.html_report(sps, os.path.join(DOCS, 'example_report.html'), quant.quantify(sps[:2]), title='LG4X example report')
    with open(os.path.join(DOCS, 'example_fit_record.json'), 'w', encoding='utf-8') as f:
        f.write(record.records_json(sps))

    # ---- window and dialogs
    w = MainWindow(remember=False, screen=QtCore.QRect(0, 0, 1600, 1000))
    w.resize(1480, 900)
    w.show()

    def settle():
        for _ in range(10):
            app.processEvents()
        app.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)

    def shot(widget, name):
        widget.show()
        settle()
        widget.grab().save(os.path.join(SCREENS, name + '.png'))
    w.load_examples()
    settle()
    for x in (284.8, 286.4, 288.8):
        w.add_peak(x, 0)
    settle()
    shot(RulesDialog(w.sp.spec, w), 'limits')
    w.list.setCurrentRow([s.name for s in w.spectra].index('Example: Fermi edge'))
    w.refresh()
    w.fermi_two_polynomials()
    w.fit()
    settle()
    w.inspector.verticalScrollBar().setValue(0)
    shot(w, 'fermi')
    shot(GeometryDialog(Geometry(True, 1.0, 30.0), w), 'polarisation')
    print(f'docs/ regenerated for LG4X {__version__}')


if __name__ == '__main__':
    main()
