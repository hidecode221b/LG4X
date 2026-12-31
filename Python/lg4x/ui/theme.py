"""Qt stylesheet built from the colour tokens in lg4x.plotting."""
from PyQt5 import QtGui, QtWidgets

from ..plotting import THEMES


def qss(name='light', base_pt=10.0):
    """Stylesheet for a theme; ``base_pt`` is the application font size the relative sizes are built on."""
    t = THEMES[name]
    title_pt, small_pt = base_pt * 1.22, base_pt * 0.9
    return f"""
* {{ color: {t['ink']}; }}
QMainWindow, QDialog {{ background: {t['window']}; }}
QWidget#panel, QWidget#inspector, QScrollArea#inspectorScroll > QWidget > QWidget {{ background: {t['window']}; }}
QScrollArea {{ border: none; background: {t['window']}; }}
QToolBar {{ background: {t['panel']}; border: none; border-bottom: 1px solid {t['line']}; padding: 5px 8px; spacing: 4px; }}
QToolBar QToolButton {{ padding: 5px 11px; border-radius: 5px; border: 1px solid transparent; color: {t['ink']}; }}
QToolBar QToolButton:hover {{ background: {t['window']}; }}
QToolBar QToolButton:checked {{ background: {t['accent_soft']}; border-color: {t['accent']}; color: {t['ink']}; }}
QToolBar QToolButton:disabled {{ color: {t['faint']}; }}
QToolBar QPushButton#primary {{ padding: 6px 16px; }}
QToolBar::separator {{ background: {t['line']}; width: 1px; margin: 4px 6px; }}
QMenuBar {{ background: {t['panel']}; border-bottom: 1px solid {t['line']}; }}
QMenuBar::item {{ padding: 5px 10px; background: transparent; }}
QMenuBar::item:selected {{ background: {t['window']}; }}
QMenu {{ background: {t['panel']}; border: 1px solid {t['line']}; padding: 4px; }}
QMenu::item {{ padding: 6px 22px 6px 14px; border-radius: 4px; }}
QMenu::item:selected {{ background: {t['accent_soft']}; color: {t['ink']}; }}
QMenu::item:disabled {{ color: {t['faint']}; }}
QMenu::separator {{ height: 1px; background: {t['line']}; margin: 4px 6px; }}
QStatusBar {{ background: {t['panel']}; border-top: 1px solid {t['line']}; color: {t['muted']}; }}
QLabel#muted, QLabel[muted="true"] {{ color: {t['muted']}; }}
QLabel#sectionTitle {{ font-weight: 600; font-size: {title_pt:.1f}pt; }}
QLabel#stepNumber {{ background: {t['ink']}; color: {t['panel']}; border-radius: 10px; font-weight: 600;
                     min-width: 20px; max-width: 20px; min-height: 20px; max-height: 20px; }}
QLabel#stepNumber[done="true"] {{ background: {t['good']}; }}
QLabel#state {{ color: {t['muted']}; font-size: {small_pt:.1f}pt; }}
QLabel#state[grade="good"] {{ color: {t['good']}; font-weight: 600; }}
QLabel#state[grade="fair"] {{ color: {t['warn']}; font-weight: 600; }}
QLabel#state[grade="poor"] {{ color: {t['bad']}; font-weight: 600; }}
QFrame#section {{ background: {t['panel']}; border: 1px solid {t['line']}; border-radius: 8px; }}
QFrame#card {{ background: {t['panel']}; border: 1px solid {t['line']}; border-radius: 6px; }}
QFrame#card[selected="true"] {{ border: 2px solid {t['select']}; }}
QFrame#verdict {{ background: {t['window']}; border: none; border-left: 4px solid {t['muted']}; border-radius: 3px; }}
QFrame#verdict[grade="good"] {{ background: {t['good_soft']}; border-left-color: {t['good']}; }}
QFrame#verdict[grade="fair"] {{ background: {t['warn_soft']}; border-left-color: {t['warn']}; }}
QFrame#verdict[grade="poor"] {{ background: {t['bad_soft']}; border-left-color: {t['bad']}; }}
QFrame#guide {{ background: {t['accent_soft']}; border: none; border-radius: 6px; }}
QFrame#hline {{ background: {t['line']}; max-height: 1px; min-height: 1px; border: none; }}
QPushButton {{ background: {t['panel']}; border: 1px solid {t['line']}; border-radius: 5px; padding: 6px 12px; }}
QPushButton:hover {{ border-color: {t['muted']}; }}
QPushButton:pressed {{ background: {t['window']}; }}
QPushButton:disabled {{ color: {t['faint']}; border-color: {t['grid']}; }}
QPushButton#primary {{ background: {t['accent']}; color: {t['accent_ink']}; border: 1px solid {t['accent']};
                       font-weight: 600; padding: 9px 14px; }}
QPushButton#primary:hover {{ background: {t['ink']}; border-color: {t['ink']}; color: {t['panel']}; }}
QPushButton#primary:disabled {{ background: {t['line']}; border-color: {t['line']}; color: {t['faint']}; }}
QPushButton#link {{ border: none; background: transparent; color: {t['accent']}; padding: 2px 0; text-align: left; }}
QPushButton#link:hover {{ color: {t['ink']}; }}
QToolButton#hold {{ border: 1px solid {t['line']}; border-radius: 4px; padding: 3px 7px; color: {t['muted']};
                    background: {t['panel']}; }}
QToolButton#hold:checked {{ background: {t['ink']}; color: {t['panel']}; border-color: {t['ink']}; }}
QToolButton#more {{ border: 1px solid transparent; border-radius: 4px; padding: 2px 8px; color: {t['muted']};
                    background: transparent; font-weight: 600; }}
QToolButton#more:hover {{ border-color: {t['line']}; }}
QToolButton#more::menu-indicator {{ image: none; }}
QLineEdit, QDoubleSpinBox, QSpinBox, QComboBox {{ background: {t['panel']}; border: 1px solid {t['line']};
    border-radius: 4px; padding: 4px 6px; selection-background-color: {t['accent']}; selection-color: {t['accent_ink']}; }}
QLineEdit:focus, QDoubleSpinBox:focus, QSpinBox:focus, QComboBox:focus {{ border: 1px solid {t['accent']}; }}
QLineEdit:disabled, QDoubleSpinBox:disabled, QSpinBox:disabled, QComboBox:disabled {{ color: {t['faint']}; background: {t['window']}; }}
QLineEdit#peakLabel {{ border: 1px solid transparent; font-weight: 600; padding: 3px 4px; background: transparent; }}
QLineEdit#peakLabel:hover {{ border-color: {t['line']}; }}
QLineEdit#peakLabel:focus {{ border-color: {t['accent']}; background: {t['panel']}; }}
QComboBox::drop-down {{ border: none; width: 18px; }}
QComboBox QAbstractItemView {{ background: {t['panel']}; border: 1px solid {t['line']}; selection-background-color: {t['accent_soft']};
    selection-color: {t['ink']}; outline: none; }}
QListWidget {{ background: {t['panel']}; border: 1px solid {t['line']}; border-radius: 8px; outline: none; padding: 4px; }}
QListWidget::item {{ border-radius: 5px; padding: 2px; }}
QListWidget::item:selected {{ background: {t['accent_soft']}; color: {t['ink']}; }}
QListWidget::item:hover:!selected {{ background: {t['window']}; }}
QTableWidget {{ background: {t['panel']}; border: 1px solid {t['line']}; border-radius: 4px; gridline-color: {t['grid']};
    selection-background-color: {t['accent_soft']}; selection-color: {t['ink']}; }}
QHeaderView::section {{ background: {t['panel']}; border: none; border-bottom: 1px solid {t['ink']}; padding: 5px 6px;
    color: {t['muted']}; font-weight: 600; }}
QTableCornerButton::section {{ background: {t['panel']}; border: none; }}
QCheckBox {{ spacing: 6px; }}
QScrollBar:vertical {{ background: transparent; width: 10px; margin: 2px; }}
QScrollBar::handle:vertical {{ background: {t['line']}; border-radius: 4px; min-height: 30px; }}
QScrollBar::handle:vertical:hover {{ background: {t['faint']}; }}
QScrollBar::add-line, QScrollBar::sub-line {{ height: 0; width: 0; }}
QScrollBar:horizontal {{ background: transparent; height: 10px; margin: 2px; }}
QScrollBar::handle:horizontal {{ background: {t['line']}; border-radius: 4px; min-width: 30px; }}
QSplitter::handle {{ background: {t['window']}; }}
QToolTip {{ background: {t['ink']}; color: {t['panel']}; border: none; padding: 5px 7px; }}
"""


_BASE_POINT_SIZE = None      # the platform's own font size, read once


def apply(app, name='light', scale=1.0):
    """Apply theme and text size to the whole application.

    ``scale`` multiplies the platform's default font size, so 1.0 looks native on every system."""
    global _BASE_POINT_SIZE
    app.setStyle(QtWidgets.QStyleFactory.create('Fusion'))
    font = app.font()
    if _BASE_POINT_SIZE is None:
        _BASE_POINT_SIZE = font.pointSizeF() if font.pointSizeF() > 0 else 10.0
    font.setPointSizeF(_BASE_POINT_SIZE * scale)
    app.setFont(font)
    t = THEMES[name]
    pal = QtGui.QPalette()
    for role, key in ((QtGui.QPalette.Window, 'window'), (QtGui.QPalette.Base, 'panel'), (QtGui.QPalette.Text, 'ink'),
                      (QtGui.QPalette.WindowText, 'ink'), (QtGui.QPalette.Button, 'panel'), (QtGui.QPalette.ButtonText, 'ink'),
                      (QtGui.QPalette.Highlight, 'accent'), (QtGui.QPalette.HighlightedText, 'accent_ink'),
                      (QtGui.QPalette.ToolTipBase, 'ink'), (QtGui.QPalette.ToolTipText, 'panel'),
                      (QtGui.QPalette.PlaceholderText, 'faint')):
        pal.setColor(role, QtGui.QColor(t[key]))
    pal.setColor(QtGui.QPalette.Disabled, QtGui.QPalette.Text, QtGui.QColor(t['faint']))
    pal.setColor(QtGui.QPalette.Disabled, QtGui.QPalette.ButtonText, QtGui.QColor(t['faint']))
    app.setPalette(pal)
    app.setStyleSheet(qss(name, _BASE_POINT_SIZE * scale))
