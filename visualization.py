"""
Matplotlib canvas widgets embedded in PyQt6 for protein visualisation.
"""

from typing import List, Dict, Optional

from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle, FancyBboxPatch
import matplotlib.ticker as ticker

from predictor import UbSite


CONF_COLORS = {
    "High":   "#5a8a6a",   # dark pastel green
    "Medium": "#7e5f9a",   # dark pastel purple
    "Low":    "#9e9e9e",   # gray
}


class ProteinMapCanvas(FigureCanvas):
    """Linear protein bar with markers at predicted ubiquitination sites."""

    def __init__(self, parent=None, width=10, height=2.5):
        self.fig = Figure(figsize=(width, height), dpi=100)
        super().__init__(self.fig)
        self.setParent(parent)
        self.ax = self.fig.add_subplot(111)
        self._clear()

    def _clear(self):
        self.ax.clear()
        self.ax.set_yticks([])
        self.ax.set_xlabel("")
        self.fig.tight_layout()

    def draw_map(self, seq_length: int, sites: List[UbSite]):
        self.ax.clear()
        if seq_length == 0:
            self._clear()
            self.draw()
            return

        bar_y = 0.5
        bar_h = 0.3

        # Protein backbone bar
        self.ax.add_patch(FancyBboxPatch(
            (0, bar_y - bar_h / 2), seq_length, bar_h,
            boxstyle="round,pad=0.01",
            facecolor="#e0e0e0", edgecolor="#757575", linewidth=1.0,
        ))

        # Markers for each predicted site
        for site in sites:
            col = CONF_COLORS.get(site.confidence, "#9e9e9e")
            self.ax.plot(
                site.position, bar_y, marker="v", markersize=9,
                color=col, markeredgecolor="black", markeredgewidth=0.5,
                zorder=5,
            )
            # Thin vertical line from marker to bar
            self.ax.vlines(site.position, bar_y - bar_h / 2, bar_y + bar_h / 2 + 0.05,
                           colors=col, linewidths=0.8, zorder=4)

        # Axis formatting
        self.ax.set_xlim(-seq_length * 0.02, seq_length * 1.04)
        self.ax.set_ylim(0, 1.0)
        self.ax.set_yticks([])
        self.ax.set_xlabel("Residue position")
        self.ax.set_title("Protein Map — Predicted Ubiquitination Sites", fontsize=10)

        # Legend
        from matplotlib.lines import Line2D
        handles = [
            Line2D([0], [0], marker="v", color=CONF_COLORS["High"],
                   linestyle="", markersize=8, label="High"),
            Line2D([0], [0], marker="v", color=CONF_COLORS["Medium"],
                   linestyle="", markersize=8, label="Medium"),
            Line2D([0], [0], marker="v", color=CONF_COLORS["Low"],
                   linestyle="", markersize=8, label="Low"),
        ]
        self.ax.legend(handles=handles, loc="upper right", fontsize=8,
                       framealpha=0.9, title="Confidence")

        self.fig.tight_layout()
        self.draw()

    def highlight_sites(self, positions: List[int]):
        """Add highlight rings around one or more site markers."""
        # Remove previous highlights
        for child in list(self.ax.get_children()):
            if getattr(child, '_is_highlight', False):
                child.remove()
        # Draw a ring for each selected position
        bar_y = 0.5
        for pos in positions:
            line, = self.ax.plot(
                pos, bar_y, 'o', markersize=16,
                markerfacecolor='none', markeredgecolor='#1565c0',
                markeredgewidth=2.5, zorder=10,
            )
            line._is_highlight = True
        self.draw()


class ScoreBarChart(FigureCanvas):
    """Bar chart showing composite score for each lysine position."""

    def __init__(self, parent=None, width=10, height=3):
        self.fig = Figure(figsize=(width, height), dpi=100)
        super().__init__(self.fig)
        self.setParent(parent)
        self.ax = self.fig.add_subplot(111)

    def draw_chart(self, sites: List[UbSite]):
        self.ax.clear()
        if not sites:
            self.ax.text(0.5, 0.5, "No lysine residues", ha="center", va="center",
                         transform=self.ax.transAxes, fontsize=12, color="#757575")
            self.fig.tight_layout()
            self.draw()
            return

        positions = [s.position for s in sites]
        scores = [s.composite_score for s in sites]
        colors = [CONF_COLORS.get(s.confidence, "#9e9e9e") for s in sites]

        self.ax.bar(range(len(positions)), scores, color=colors, edgecolor="black",
                    linewidth=0.4)
        self.ax.set_xticks(range(len(positions)))
        self.ax.set_xticklabels([f"K{p}" for p in positions], rotation=45,
                                ha="right", fontsize=7)
        self.ax.set_ylabel("Composite Score")
        self.ax.set_ylim(0, 1.05)
        self.ax.set_title("Ubiquitination Score per Lysine", fontsize=10)

        # Threshold lines
        self.ax.axhline(0.60, color="#5a8a6a", linestyle="--", linewidth=0.8,
                        label="High threshold")
        self.ax.axhline(0.40, color="#7e5f9a", linestyle="--", linewidth=0.8,
                        label="Medium threshold")
        self.ax.legend(fontsize=7, loc="upper right")

        self.fig.tight_layout()
        self.draw()


class CompositionChart(FigureCanvas):
    """Amino acid composition bar chart."""

    AA_ORDER = list("ACDEFGHIKLMNPQRSTVWY")

    def __init__(self, parent=None, width=10, height=3):
        self.fig = Figure(figsize=(width, height), dpi=100)
        super().__init__(self.fig)
        self.setParent(parent)
        self.ax = self.fig.add_subplot(111)

    def draw_chart(self, composition: Dict[str, int]):
        self.ax.clear()
        counts = [composition.get(aa, 0) for aa in self.AA_ORDER]
        total = sum(counts)
        if total == 0:
            self.fig.tight_layout()
            self.draw()
            return

        # Color lysine differently
        bar_colors = ["#1565c0" if aa == 'K' else "#42a5f5" for aa in self.AA_ORDER]

        self.ax.bar(self.AA_ORDER, counts, color=bar_colors, edgecolor="black",
                    linewidth=0.3)
        self.ax.set_xlabel("Amino Acid")
        self.ax.set_ylabel("Count")
        self.ax.set_title("Amino Acid Composition", fontsize=10)

        # Percentage labels on top
        for i, (aa, cnt) in enumerate(zip(self.AA_ORDER, counts)):
            if cnt > 0:
                pct = cnt / total * 100
                self.ax.text(i, cnt + max(counts) * 0.01, f"{pct:.1f}%",
                             ha="center", va="bottom", fontsize=6, rotation=45)

        self.fig.tight_layout()
        self.draw()


class SubscoreRadarCanvas(FigureCanvas):
    """Radar / spider chart showing the 4 subscores for selected sites."""

    LABELS = ["Composition", "Disorder", "Charge", "Hydrophobicity"]

    def __init__(self, parent=None, width=4, height=4):
        self.fig = Figure(figsize=(width, height), dpi=100)
        super().__init__(self.fig)
        self.setParent(parent)

    def draw_radars(self, sites: List[UbSite]):
        """Draw radar charts for one or more selected sites."""
        self.fig.clear()
        if not sites:
            ax = self.fig.add_subplot(111)
            ax.axis("off")
            ax.text(0.5, 0.5, "Select rows in the Results Table\n"
                    "to see score breakdowns.",
                    ha="center", va="center", fontsize=11, color="#757575")
            self.fig.tight_layout()
            self.draw()
            return

        import numpy as np
        angles = np.linspace(0, 2 * np.pi, len(self.LABELS),
                             endpoint=False).tolist()
        angles += angles[:1]

        n = len(sites)
        cols = min(n, 3)
        rows = (n + cols - 1) // cols

        for idx, site in enumerate(sites):
            ax = self.fig.add_subplot(rows, cols, idx + 1, polar=True)
            values = [
                site.composition_score, site.disorder_score,
                site.charge_score, site.hydrophobicity_score,
            ]
            values += values[:1]
            ax.plot(angles, values, 'o-', linewidth=1.5, color="#1565c0")
            ax.fill(angles, values, alpha=0.25, color="#1565c0")
            ax.set_thetagrids(
                [a * 180 / np.pi for a in angles[:-1]],
                self.LABELS, fontsize=7,
            )
            ax.set_ylim(0, 1.0)
            conf_col = CONF_COLORS.get(site.confidence, "#9e9e9e")
            ax.set_title(
                f"K{site.position} — {site.confidence} "
                f"({site.composite_score:.3f})",
                fontsize=8, pad=12, color=conf_col, fontweight="bold",
            )

        self.fig.tight_layout()
        self.draw()
