"""
PyQt6 main window for the Ubiquitination Site Predictor.
"""

import csv
import os
from typing import List, Optional

from PyQt6.QtWidgets import (
    QMainWindow, QWidget, QVBoxLayout, QHBoxLayout, QSplitter,
    QTextEdit, QLabel, QPushButton, QLineEdit, QComboBox,
    QTableWidget, QTableWidgetItem, QHeaderView, QTabWidget,
    QGroupBox, QFormLayout, QMessageBox, QFileDialog, QApplication,
    QSizePolicy, QStatusBar,
)
from PyQt6.QtCore import Qt, QThread, pyqtSignal
from PyQt6 import QtGui

from matplotlib.backends.backend_qt import NavigationToolbar2QT as NavigationToolbar

from sequence_fetcher import SequenceFetcher, FetchError
from predictor import UbiquitinationPredictor, UbSite
from protein_stats import ProteinStats
from visualization import (
    ProteinMapCanvas, ScoreBarChart, SubscoreRadarCanvas,
)


class FetchWorker(QThread):
    """Background thread for network requests."""
    finished = pyqtSignal(str, str)   # protein_name, sequence
    error = pyqtSignal(str)

    def __init__(self, source: str, code: str):
        super().__init__()
        self.source = source
        self.code = code

    def run(self):
        try:
            if self.source == "pdb":
                name, seq = SequenceFetcher.fetch_from_pdb(self.code)
            else:
                name, seq = SequenceFetcher.fetch_from_uniprot(self.code)
            self.finished.emit(name, seq)
        except FetchError as exc:
            self.error.emit(str(exc))
        except Exception as exc:
            self.error.emit(f"Unexpected error: {exc}")


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("UbPred — Ubiquitination Site Predictor")
        self.resize(1200, 820)

        self.predictor = UbiquitinationPredictor()
        self.current_sites: List[UbSite] = []
        self.current_sequence: str = ""
        self.current_name: str = ""
        self._worker: Optional[FetchWorker] = None
        self._selected_sites: List[UbSite] = []

        self._build_ui()
        self._connect_signals()

    # ------------------------------------------------------------------
    # UI construction
    # ------------------------------------------------------------------

    def _build_ui(self):
        central = QWidget()
        self.setCentralWidget(central)
        root_layout = QVBoxLayout(central)
        root_layout.setContentsMargins(8, 8, 8, 8)

        # --- Input section ---
        input_group = QGroupBox("Sequence Input")
        input_layout = QVBoxLayout(input_group)

        # Row 1: source selector + code entry + fetch
        row1 = QHBoxLayout()
        row1.addWidget(QLabel("Source:"))
        self.source_combo = QComboBox()
        self.source_combo.addItems(["Manual", "PDB", "UniProt", "Auto-detect"])
        self.source_combo.setCurrentIndex(0)
        row1.addWidget(self.source_combo)

        row1.addWidget(QLabel("Code:"))
        self.code_edit = QLineEdit()
        self.code_edit.setPlaceholderText("e.g. 1UBQ or P0CG48")
        self.code_edit.setFixedWidth(180)
        row1.addWidget(self.code_edit)

        self.fetch_btn = QPushButton("Fetch")
        row1.addWidget(self.fetch_btn)
        row1.addStretch()

        self.load_fasta_btn = QPushButton("Load FASTA...")
        row1.addWidget(self.load_fasta_btn)
        input_layout.addLayout(row1)

        # Row 2: sequence text area
        self.seq_edit = QTextEdit()
        self.seq_edit.setPlaceholderText(
            "Paste amino acid sequence here (single-letter code).\n"
            "FASTA format with >header is also accepted."
        )
        self.seq_edit.setFont(QtGui.QFont("Courier New", 10))
        self.seq_edit.setMaximumHeight(120)
        input_layout.addWidget(self.seq_edit)

        # Row 3: action buttons
        row3 = QHBoxLayout()
        self.predict_btn = QPushButton("Predict Ubiquitination Sites")
        self.predict_btn.setStyleSheet(
            "QPushButton { background-color: #1565c0; color: white; "
            "font-weight: bold; padding: 6px 16px; border-radius: 4px; }"
            "QPushButton:hover { background-color: #0d47a1; }"
        )
        row3.addWidget(self.predict_btn)

        self.clear_btn = QPushButton("Clear")
        row3.addWidget(self.clear_btn)
        row3.addStretch()

        self.export_csv_btn = QPushButton("Export CSV")
        self.export_csv_btn.setEnabled(False)
        row3.addWidget(self.export_csv_btn)

        self.export_pdf_btn = QPushButton("Export PDF")
        self.export_pdf_btn.setEnabled(False)
        row3.addWidget(self.export_pdf_btn)

        input_layout.addLayout(row3)
        root_layout.addWidget(input_group)

        # --- Results section (splitter: tabs | stats) ---
        splitter = QSplitter(Qt.Orientation.Horizontal)

        # Left: tabbed results
        self.tabs = QTabWidget()

        # Tab 1: results table
        self.table = QTableWidget()
        self.table.setColumnCount(8)
        self.table.setHorizontalHeaderLabels([
            "Position", "Window (±7)", "Composition", "Disorder",
            "Charge", "Hydrophobicity", "Score", "Confidence",
        ])
        self.table.setSelectionBehavior(
            QTableWidget.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(
            QTableWidget.SelectionMode.ExtendedSelection)
        self.table.setEditTriggers(
            QTableWidget.EditTrigger.NoEditTriggers)
        self.table.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeMode.ResizeToContents)
        self.table.setAlternatingRowColors(True)
        self.tabs.addTab(self.table, "Results Table")

        # Tab 2: protein map
        map_widget = QWidget()
        map_layout = QVBoxLayout(map_widget)
        map_layout.setContentsMargins(0, 0, 0, 0)
        self.protein_map = ProteinMapCanvas(width=10, height=2.5)
        self.map_toolbar = NavigationToolbar(self.protein_map, map_widget)
        map_layout.addWidget(self.map_toolbar)
        map_layout.addWidget(self.protein_map)
        self.tabs.addTab(map_widget, "Protein Map")

        # Tab 3: score bar chart
        score_widget = QWidget()
        score_layout = QVBoxLayout(score_widget)
        score_layout.setContentsMargins(0, 0, 0, 0)
        self.score_chart = ScoreBarChart(width=10, height=3)
        self.score_toolbar = NavigationToolbar(self.score_chart, score_widget)
        score_layout.addWidget(self.score_toolbar)
        score_layout.addWidget(self.score_chart)
        self.tabs.addTab(score_widget, "Score Distribution")

        # Tab 4: subscore radar for selected site
        radar_widget = QWidget()
        radar_layout = QVBoxLayout(radar_widget)
        radar_layout.setContentsMargins(0, 0, 0, 0)
        self.radar_chart = SubscoreRadarCanvas(width=5, height=5)
        radar_layout.addWidget(self.radar_chart)
        radar_layout.addWidget(
            QLabel("Select one or more rows in the Results Table (Ctrl/Shift+click)."))
        self.tabs.addTab(radar_widget, "Site Detail")

        splitter.addWidget(self.tabs)

        # Right: statistics panel
        stats_group = QGroupBox("Protein Statistics")
        stats_group.setMinimumWidth(280)
        stats_layout = QFormLayout(stats_group)
        stats_layout.setLabelAlignment(Qt.AlignmentFlag.AlignRight)
        stats_layout.setFieldGrowthPolicy(
            QFormLayout.FieldGrowthPolicy.ExpandingFieldsGrow)

        self._stat_labels = {}
        stat_fields = [
            ("name",        "Protein Name"),
            ("length",      "Sequence Length"),
            ("mw",          "Molecular Weight"),
            ("lysines",     "Total Lysines (K)"),
            ("ub_high",     "Predicted Ub (High)"),
            ("ub_med",      "Predicted Ub (Medium)"),
            ("ub_total",    "Total Predicted Ub"),
            ("per100",      "Sites / 100 residues"),
            ("k_util",      "Lysine Utilisation"),
            ("pi",          "Isoelectric Point (pI)"),
            ("gravy",       "GRAVY Score"),
            ("instab",      "Instability Index"),
            ("aromatic",    "Aromaticity"),
        ]
        for key, label_text in stat_fields:
            lbl = QLabel("—")
            lbl.setWordWrap(True)
            lbl.setMinimumWidth(120)
            lbl.setTextInteractionFlags(
                Qt.TextInteractionFlag.TextSelectableByMouse)
            self._stat_labels[key] = lbl
            stats_layout.addRow(f"{label_text}:", lbl)

        splitter.addWidget(stats_group)
        splitter.setStretchFactor(0, 3)
        splitter.setStretchFactor(1, 1)

        root_layout.addWidget(splitter, stretch=1)

        # Status bar
        self.statusBar().showMessage("Ready")

    # ------------------------------------------------------------------
    # Signals
    # ------------------------------------------------------------------

    def _connect_signals(self):
        self.fetch_btn.clicked.connect(self._on_fetch)
        self.code_edit.returnPressed.connect(self._on_fetch)
        self.predict_btn.clicked.connect(self._on_predict)
        self.clear_btn.clicked.connect(self._on_clear)
        self.load_fasta_btn.clicked.connect(self._on_load_fasta)
        self.export_csv_btn.clicked.connect(self._on_export_csv)
        self.export_pdf_btn.clicked.connect(self._on_export_pdf)
        self.table.itemSelectionChanged.connect(self._on_table_select)
        self.source_combo.currentTextChanged.connect(self._on_source_changed)

    # ------------------------------------------------------------------
    # Slots
    # ------------------------------------------------------------------

    def _on_source_changed(self, text: str):
        manual = text == "Manual"
        self.code_edit.setEnabled(not manual)
        self.fetch_btn.setEnabled(not manual)

    def _on_fetch(self):
        code = self.code_edit.text().strip()
        if not code:
            QMessageBox.warning(self, "Input Error", "Enter a protein code.")
            return

        source_text = self.source_combo.currentText()
        if source_text == "Auto-detect":
            detected = SequenceFetcher.detect_source(code)
            if detected == "unknown":
                QMessageBox.warning(
                    self, "Detection Failed",
                    f"Cannot determine if '{code}' is PDB or UniProt.\n"
                    "Please select the source manually.")
                return
            source = detected
        elif source_text == "PDB":
            source = "pdb"
        elif source_text == "UniProt":
            source = "uniprot"
        else:
            return

        self.fetch_btn.setEnabled(False)
        self.statusBar().showMessage(f"Fetching from {source.upper()}...")

        self._worker = FetchWorker(source, code)
        self._worker.finished.connect(self._on_fetch_done)
        self._worker.error.connect(self._on_fetch_error)
        self._worker.start()

    def _on_fetch_done(self, name: str, seq: str):
        self.fetch_btn.setEnabled(True)
        self.current_name = name
        self.seq_edit.setPlainText(seq)
        self.statusBar().showMessage(
            f"Fetched: {name} ({len(seq)} residues)")

    def _on_fetch_error(self, msg: str):
        self.fetch_btn.setEnabled(True)
        self.statusBar().showMessage("Fetch failed")
        QMessageBox.critical(self, "Fetch Error", msg)

    def _on_predict(self):
        raw = self.seq_edit.toPlainText().strip()
        if not raw:
            QMessageBox.warning(self, "Input Error",
                                "Enter or fetch a protein sequence first.")
            return

        try:
            seq = SequenceFetcher.validate_sequence(raw)
        except ValueError as exc:
            QMessageBox.warning(self, "Validation Error", str(exc))
            return

        self.current_sequence = seq
        self.statusBar().showMessage("Predicting...")
        QApplication.processEvents()

        # Run prediction
        sites = self.predictor.predict(seq)
        self.current_sites = sites

        if not sites:
            QMessageBox.information(
                self, "No Lysines",
                "The sequence contains no lysine (K) residues.\n"
                "Ubiquitination requires lysine.")

        # Update all views
        self._populate_table(sites)
        self._update_charts(seq, sites)
        self._update_stats(seq, sites)

        self.export_csv_btn.setEnabled(True)
        self.export_pdf_btn.setEnabled(True)

        n_high = sum(1 for s in sites if s.confidence == "High")
        n_med  = sum(1 for s in sites if s.confidence == "Medium")
        self.statusBar().showMessage(
            f"Done — {len(sites)} lysines scored, "
            f"{n_high} high + {n_med} medium confidence sites")

    def _on_clear(self):
        self.seq_edit.clear()
        self.code_edit.clear()
        self.table.setRowCount(0)
        self.current_sites = []
        self.current_sequence = ""
        self.current_name = ""
        self.protein_map._clear()
        self.protein_map.draw()
        self.score_chart.ax.clear()
        self.score_chart.draw()
        self.radar_chart.draw_radars([])
        self._selected_sites = []
        for lbl in self._stat_labels.values():
            lbl.setText("—")
        self.export_csv_btn.setEnabled(False)
        self.export_pdf_btn.setEnabled(False)
        self.statusBar().showMessage("Cleared")

    def _on_load_fasta(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Open FASTA file", "",
            "FASTA files (*.fasta *.fa *.faa *.txt);;All files (*)")
        if not path:
            return
        try:
            with open(path, "r") as f:
                text = f.read()
            self.seq_edit.setPlainText(text)
            self.statusBar().showMessage(f"Loaded: {os.path.basename(path)}")
        except Exception as exc:
            QMessageBox.critical(self, "File Error", str(exc))

    def _on_export_csv(self):
        if not self.current_sites:
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export CSV", "ubiquitination_results.csv",
            "CSV files (*.csv)")
        if not path:
            return
        try:
            with open(path, "w", newline="") as f:
                writer = csv.writer(f)
                writer.writerow([
                    "Position", "Window", "Composition", "Disorder",
                    "Charge", "Hydrophobicity", "Composite Score", "Confidence",
                ])
                for s in self.current_sites:
                    writer.writerow([
                        s.position, s.window_sequence,
                        s.composition_score, s.disorder_score,
                        s.charge_score, s.hydrophobicity_score,
                        s.composite_score, s.confidence,
                    ])
            self.statusBar().showMessage(f"Exported CSV: {path}")
        except Exception as exc:
            QMessageBox.critical(self, "Export Error", str(exc))

    def _on_export_pdf(self):
        if not self.current_sites:
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export PDF", "ubiquitination_report.pdf",
            "PDF files (*.pdf)")
        if not path:
            return
        try:
            from matplotlib.backends.backend_pdf import PdfPages
            from matplotlib.figure import Figure

            with PdfPages(path) as pdf:
                # Page 1: Protein map
                pdf.savefig(self.protein_map.fig, bbox_inches="tight")
                # Page 2: Score distribution
                pdf.savefig(self.score_chart.fig, bbox_inches="tight")

                # Page 3: Protein Statistics summary
                fig_stats = Figure(figsize=(8, 6), dpi=100)
                ax = fig_stats.add_subplot(111)
                ax.axis("off")
                title = self.current_name or "Manual input"
                ax.set_title(f"Protein Statistics — {title}", fontsize=13,
                             fontweight="bold", pad=20)
                stat_lines = []
                for key, lbl in self._stat_labels.items():
                    # Find the row label text from the form layout
                    row_label = {
                        "name": "Protein Name", "length": "Sequence Length",
                        "mw": "Molecular Weight", "lysines": "Total Lysines (K)",
                        "ub_high": "Predicted Ub (High)",
                        "ub_med": "Predicted Ub (Medium)",
                        "ub_total": "Total Predicted Ub",
                        "per100": "Sites / 100 residues",
                        "k_util": "Lysine Utilisation",
                        "pi": "Isoelectric Point (pI)",
                        "gravy": "GRAVY Score",
                        "instab": "Instability Index",
                        "aromatic": "Aromaticity",
                    }.get(key, key)
                    stat_lines.append(f"{row_label}:   {lbl.text()}")

                text = "\n".join(stat_lines)
                ax.text(0.05, 0.90, text, transform=ax.transAxes,
                        fontsize=11, verticalalignment="top",
                        fontfamily="monospace",
                        bbox=dict(boxstyle="round,pad=0.5",
                                  facecolor="#eef2f7", edgecolor="#90a4ae"))
                fig_stats.tight_layout()
                pdf.savefig(fig_stats, bbox_inches="tight")

                # Pages 4+: Radar charts for selected sites
                selected = getattr(self, '_selected_sites', [])
                if selected:
                    import numpy as np
                    radar_labels = ["Composition", "Disorder",
                                    "Charge", "Hydrophobicity"]
                    angles = np.linspace(0, 2 * np.pi, len(radar_labels),
                                         endpoint=False).tolist()
                    angles += angles[:1]

                    # Up to 4 radars per page
                    for page_start in range(0, len(selected), 4):
                        page_sites = selected[page_start:page_start + 4]
                        n = len(page_sites)
                        cols = min(n, 2)
                        rows = (n + 1) // 2
                        fig_r = Figure(figsize=(5 * cols, 5 * rows), dpi=100)
                        for idx, site in enumerate(page_sites):
                            ax_r = fig_r.add_subplot(
                                rows, cols, idx + 1, polar=True)
                            values = [
                                site.composition_score, site.disorder_score,
                                site.charge_score, site.hydrophobicity_score,
                            ]
                            values += values[:1]
                            ax_r.plot(angles, values, 'o-', linewidth=1.5,
                                      color="#1565c0")
                            ax_r.fill(angles, values, alpha=0.25,
                                      color="#1565c0")
                            ax_r.set_thetagrids(
                                [a * 180 / np.pi for a in angles[:-1]],
                                radar_labels, fontsize=8)
                            ax_r.set_ylim(0, 1.0)
                            ax_r.set_title(
                                f"K{site.position} — {site.confidence} "
                                f"(score {site.composite_score:.3f})",
                                fontsize=9, pad=15)
                        fig_r.tight_layout()
                        pdf.savefig(fig_r, bbox_inches="tight")

            self.statusBar().showMessage(f"Exported PDF: {path}")
        except Exception as exc:
            QMessageBox.critical(self, "Export Error", str(exc))

    def _on_table_select(self):
        rows = self.table.selectionModel().selectedRows()
        if not rows:
            return
        selected_sites = []
        for idx in rows:
            r = idx.row()
            if r < len(self.current_sites):
                selected_sites.append(self.current_sites[r])
        # Sort by position for consistent display
        selected_sites.sort(key=lambda s: s.position)
        self._selected_sites = selected_sites
        self.protein_map.highlight_sites([s.position for s in selected_sites])
        self.radar_chart.draw_radars(selected_sites)

    # ------------------------------------------------------------------
    # Data population helpers
    # ------------------------------------------------------------------

    def _populate_table(self, sites: List[UbSite]):
        self.table.setRowCount(len(sites))
        for i, s in enumerate(sites):
            self.table.setItem(i, 0, self._num_item(s.position))
            self.table.setItem(i, 1, QTableWidgetItem(s.window_sequence))
            self.table.setItem(i, 2, self._num_item(s.composition_score))
            self.table.setItem(i, 3, self._num_item(s.disorder_score))
            self.table.setItem(i, 4, self._num_item(s.charge_score))
            self.table.setItem(i, 5, self._num_item(s.hydrophobicity_score))
            self.table.setItem(i, 6, self._score_item(s.composite_score, s.confidence))
            self.table.setItem(i, 7, self._conf_item(s.confidence))

    @staticmethod
    def _num_item(val) -> QTableWidgetItem:
        item = QTableWidgetItem(str(val))
        item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
        return item

    @staticmethod
    def _score_item(score: float, conf: str) -> QTableWidgetItem:
        item = QTableWidgetItem(f"{score:.4f}")
        item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
        if conf == "High":
            item.setBackground(QtGui.QColor("#c8e6c9"))   # light pastel green
        elif conf == "Medium":
            item.setBackground(QtGui.QColor("#e1d5e7"))   # light pastel purple
        return item

    @staticmethod
    def _conf_item(conf: str) -> QTableWidgetItem:
        item = QTableWidgetItem(conf)
        item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
        if conf == "High":
            item.setForeground(QtGui.QColor("#3a6b4a"))   # dark pastel green
            item.setFont(QtGui.QFont("", -1, QtGui.QFont.Weight.Bold))
        elif conf == "Medium":
            item.setForeground(QtGui.QColor("#5e3f7a"))   # dark pastel purple
        else:
            item.setForeground(QtGui.QColor("#757575"))
        return item

    def _update_charts(self, seq: str, sites: List[UbSite]):
        self.protein_map.draw_map(len(seq), sites)
        self.score_chart.draw_chart(sites)
        self.radar_chart.draw_radars([])
        self._selected_sites = []

    def _update_stats(self, seq: str, sites: List[UbSite]):
        stats = ProteinStats(seq)
        n_high = sum(1 for s in sites if s.confidence == "High")
        n_med  = sum(1 for s in sites if s.confidence == "Medium")
        n_total = n_high + n_med

        self._stat_labels["name"].setText(self.current_name or "Manual input")
        self._stat_labels["length"].setText(f"{stats.length} residues")
        self._stat_labels["mw"].setText(f"{stats.molecular_weight():,.1f} Da")
        self._stat_labels["lysines"].setText(str(stats.lysine_count()))
        self._stat_labels["ub_high"].setText(str(n_high))
        self._stat_labels["ub_med"].setText(str(n_med))
        self._stat_labels["ub_total"].setText(
            f"{n_total} (High + Medium)")
        self._stat_labels["per100"].setText(
            f"{stats.sites_per_100_residues(n_total):.2f}")
        util = stats.lysine_utilization(n_total)
        self._stat_labels["k_util"].setText(f"{util * 100:.1f}%")
        self._stat_labels["pi"].setText(str(stats.isoelectric_point()))
        self._stat_labels["gravy"].setText(f"{stats.gravy_score():.3f}")
        ii = stats.instability_index()
        stable = "stable" if ii < 40 else "unstable"
        self._stat_labels["instab"].setText(f"{ii:.2f} ({stable})")
        self._stat_labels["aromatic"].setText(f"{stats.aromaticity() * 100:.1f}%")
