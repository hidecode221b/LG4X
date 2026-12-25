"""LG4X 1.0 -- start the guided interface:   python lg4x_app.py [files ...]

The classic table interface is still available:   python main.py
"""
import os
import sys
import warnings

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings('ignore', category=RuntimeWarning)       # numerical noise from trial steps of the fit

from PyQt5 import QtCore, QtGui, QtWidgets


def main(argv=None):
    argv = sys.argv if argv is None else argv
    for attr in ('AA_EnableHighDpiScaling', 'AA_UseHighDpiPixmaps'):
        if hasattr(QtCore.Qt, attr):
            QtWidgets.QApplication.setAttribute(getattr(QtCore.Qt, attr), True)
    # fractional display scaling (125 %, 150 % on Windows and Linux) without blurry rounding
    policy = getattr(QtCore.Qt, 'HighDpiScaleFactorRoundingPolicy', None)
    if policy is not None and hasattr(QtGui.QGuiApplication, 'setHighDpiScaleFactorRoundingPolicy'):
        QtGui.QGuiApplication.setHighDpiScaleFactorRoundingPolicy(policy.PassThrough)
    app = QtWidgets.QApplication(argv)
    app.setApplicationName('LG4X')
    from lg4x.ui.mainwindow import MainWindow
    win = MainWindow()                 # applies the saved theme, text size and window layout
    win.show()
    files = [a for a in argv[1:] if os.path.exists(a)]
    if files:
        win.open_files(files)
    return app.exec_()


if __name__ == '__main__':
    sys.exit(main())
