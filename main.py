#!/usr/bin/env python3
"""
UbPred — Ubiquitination Site Predictor

Launch the PyQt6 desktop application.
"""

import os
import sys

# Ensure PyQt6 can locate its own Qt plugins even when another Qt
# (e.g. conda's Qt5) shadows the plugin path.
import PyQt6
_qt6_plugins = os.path.join(os.path.dirname(PyQt6.__file__), "Qt6", "plugins")
if os.path.isdir(_qt6_plugins):
    os.environ["QT_PLUGIN_PATH"] = _qt6_plugins

from PyQt6.QtWidgets import QApplication
from main_window import MainWindow


def main():
    app = QApplication(sys.argv)
    app.setApplicationName("UbPred — Ubiquitination Site Predictor")
    app.setStyle("Fusion")

    window = MainWindow()
    window.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
