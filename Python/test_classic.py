"""Checks of the classic interface (main.py), run without a visible window: python test_classic.py"""
import os
import sys
import tempfile

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
import numpy as np
from PyQt5 import QtCore, QtWidgets

app = QtWidgets.QApplication([])
import main as m

w = m.PrettyWidget()
errors = []
QtWidgets.QMessageBox.warning = staticmethod(lambda *a: errors.append(a[2]))
tmp = tempfile.mkdtemp()


def check(name, ok):
    print(('ok    ' if ok else 'FAIL  ') + name)
    if not ok:
        check.failed += 1


check.failed = 0


def put(row, peak, text, hold=None):
    w._set(w.fitp1, row, 2 * peak - 1, text)
    if hold is not None:
        w.fitp1.item(row, 2 * peak - 2).setCheckState(QtCore.Qt.Checked if hold else QtCore.Qt.Unchecked)


def ref(row, peak, index=None):
    c = w.fitp1.cellWidget(row, 2 * peak - 1)
    if index is not None:
        c.setCurrentIndex(index)
    return c.currentIndex()


def cell(row, peak):
    return w._txt(w.fitp1, row, 2 * peak - 1)


def preset(index, path=None):
    QtWidgets.QFileDialog.getOpenFileName = staticmethod(lambda *a, **k: (path, ''))
    QtWidgets.QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (path, ''))
    w.comboBox_pres.setCurrentIndex(index)


def load(x, y, name):
    p = os.path.join(tmp, name)
    np.savetxt(p, np.c_[x, y], delimiter=',', header='BE/eV,I', comments='')
    w.list_file.append(p)
    w.comboBox_file.clear()
    w.comboBox_file.addItems(w.list_file)
    w.comboBox_file.setCurrentIndex(w.comboBox_file.findText(p))


# a doublet with a small intensity scale: area 0.0042 and ratio 2/3
x = np.linspace(380, 362, 361)
g = lambda a, c, s: a / (s * np.sqrt(2 * np.pi)) * np.exp(-(x - c) ** 2 / 2 / s ** 2)
load(x, g(0.0042, 368.3, 0.4255) + g(0.0028, 374.3, 0.4255), 'small.csv')
preset(1)
w.add_col()
for p, c, a in ((1, '368.2', '0.004'), (2, '374.2', '0.003')):
    put(m.P_CENTER, p, c, False)
    put(m.P_SIGMA, p, '0.4255', True)
    put(m.P_AMP, p, a, False)
ref(m.P_AMPREF, 2, 1)
put(m.P_RATIO, 2, '0.6666667')
ref(m.P_CTRREF, 2, 1)
put(m.P_CTRDIFF, 2, '6.005')
ref(m.P_WIDREF, 2, 1)
w._set(w.fitp1, m.P_BOUND0 + 2, 3, '0.1234')                            # sig_min of peak 2
w.fitp1.item(m.P_BOUND0 + 2, 2).setCheckState(QtCore.Qt.Checked)
w.fit()
check('small fitted area is not cut to 0.00', abs(float(cell(m.P_AMP, 1)) / 0.0042 - 1) < 0.01)
check('held sigma keeps the typed text', cell(m.P_SIGMA, 1) == '0.4255')

path = os.path.join(tmp, 'a_pars.dat')
preset(4, path)
preset(1)
check('New clears links and limits', ref(m.P_WIDREF, 1) == 0 and cell(m.P_BOUND0 + 2, 1) == '')
preset(2, path)
check('ratio survives save and load', cell(m.P_RATIO, 2) == '0.6666667')
check('difference survives save and load', cell(m.P_CTRDIFF, 2) == '6.005')
check('links and limits are loaded', ref(m.P_WIDREF, 2) == 1 and cell(m.P_BOUND0 + 2, 2) == '0.1234')

preset(5)
check('built-in C1s preset has no leftover links', not any(ref(r, 2) for r in m.REF_ROWS))
check('built-in C1s preset has no leftover limits',
      cell(m.P_BOUND0 + 2, 2) == '' and not w._checked(w.fitp1, m.P_BOUND0 + 2, 2))

# preset of an older version: 26 peak rows, no label, wid_ref or bg_link; hn and wf empty
old = [0, [[0, '', 0, ''] + [''] * 6, ['cv', 1e-06, 'it', 10.0] + [''] * 6],
       [['', 0, '', 0], [2, 368.3, 2, 374], [2, .85, 2, .85], [2, .85, 2, .85], [0, 3000., 0, 2000.], [2, .5, 2, .5],
        [2, 0., 2, 0.], [2, 0., 2, 0.], ['', 0, '', 1], ['', '', '', .666666666666667], ['', 0, '', 1],
        ['', '', '', 5.69999999999999]] + [[0, '', 0, '']] * 14]
path = os.path.join(tmp, 'old.dat')
open(path, 'w').write(str(old))
ref(m.P_WIDREF, 2, 1)
w._set(w.fitp0, m.R_RANGE, 7, '600')
preset(2, path)
check('old preset: no leftover width link', ref(m.P_WIDREF, 2) == 0)
check('old preset: ratio is exact', abs(float(cell(m.P_RATIO, 2)) - 2 / 3) < 1e-9)
check('old preset: photon energy is kept', w._num(w.fitp0, m.R_RANGE, 7) == 600)
check('old preset: peaks generate the active background', w._checked(w.fitp1, m.P_BGLINK, 2))
preset(3, path)
check('Append shifts the references', w.fitp1.columnCount() == 8 and ref(m.P_AMPREF, 4) == 3 and ref(m.P_WIDREF, 4) == 0)
check('no error messages', not errors)
print(f'{check.failed} failed')
sys.exit(1 if check.failed else 0)
