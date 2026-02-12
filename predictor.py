"""
Ubiquitination site prediction engine.

Scores every lysine (K) residue for ubiquitination likelihood using
sequence-based features in a +/-7 residue window:
  - Amino acid composition enrichment/depletion
  - Local disorder tendency
  - Local charge distribution
  - Local hydrophobicity
"""

import math
from dataclasses import dataclass
from typing import List

from constants import (
    UB_ENRICHMENT, POSITION_WEIGHTS, KD_HYDROPATHY,
    DISORDER_PROMOTING, ORDER_PROMOTING,
)


@dataclass
class UbSite:
    """A single predicted ubiquitination site."""
    position: int                # 1-based position of K
    window_sequence: str         # flanking +/-7 residues
    composition_score: float
    disorder_score: float
    charge_score: float
    hydrophobicity_score: float
    composite_score: float
    confidence: str              # "High" / "Medium" / "Low"


class UbiquitinationPredictor:
    """Predicts ubiquitination sites on lysine (K) residues."""

    HALF_WINDOW = 7

    # Subscore weights
    W_COMPOSITION = 0.40
    W_DISORDER    = 0.25
    W_CHARGE      = 0.20
    W_HYDROPHOB   = 0.15

    # Confidence thresholds
    THRESHOLD_HIGH   = 0.60
    THRESHOLD_MEDIUM = 0.40

    def predict(self, sequence: str) -> List[UbSite]:
        """Return a UbSite for every K residue in *sequence*."""
        sequence = sequence.upper()
        sites: List[UbSite] = []
        for idx in range(len(sequence)):
            if sequence[idx] != 'K':
                continue
            win = self._extract_window(sequence, idx)
            comp  = self._score_composition(sequence, idx)
            dis   = self._score_disorder(sequence, idx)
            chg   = self._score_charge(sequence, idx)
            hydro = self._score_hydrophobicity(sequence, idx)
            composite = self._composite(comp, dis, chg, hydro)
            sites.append(UbSite(
                position=idx + 1,
                window_sequence=win,
                composition_score=round(comp, 4),
                disorder_score=round(dis, 4),
                charge_score=round(chg, 4),
                hydrophobicity_score=round(hydro, 4),
                composite_score=round(composite, 4),
                confidence=self._classify(composite),
            ))
        return sites

    # ------------------------------------------------------------------
    # Internal helpers
    # ------------------------------------------------------------------

    def _extract_window(self, seq: str, center: int) -> str:
        lo = max(0, center - self.HALF_WINDOW)
        hi = min(len(seq), center + self.HALF_WINDOW + 1)
        return seq[lo:hi]

    def _score_composition(self, seq: str, center: int) -> float:
        """Weighted sum of enrichment values in the window, sigmoid-mapped."""
        raw = 0.0
        for offset, pw in POSITION_WEIGHTS.items():
            j = center + offset
            if 0 <= j < len(seq):
                raw += UB_ENRICHMENT.get(seq[j], 0.0) * pw
        # Sigmoid normalisation: raw typically in [-1.5, +1.5]
        return 1.0 / (1.0 + math.exp(-3.0 * raw))

    def _score_disorder(self, seq: str, center: int) -> float:
        """Ratio of disorder-promoting residues in the window."""
        lo = max(0, center - self.HALF_WINDOW)
        hi = min(len(seq), center + self.HALF_WINDOW + 1)
        window = seq[lo:hi]
        n_dis = sum(1 for aa in window if aa in DISORDER_PROMOTING)
        n_ord = sum(1 for aa in window if aa in ORDER_PROMOTING)
        return n_dis / (n_dis + n_ord + 1)

    def _score_charge(self, seq: str, center: int) -> float:
        """Ratio of acidic to basic residues in the window."""
        lo = max(0, center - self.HALF_WINDOW)
        hi = min(len(seq), center + self.HALF_WINDOW + 1)
        window = seq[lo:hi]
        n_neg = sum(1 for aa in window if aa in ('D', 'E'))
        n_pos = sum(1 for aa in window if aa in ('K', 'R', 'H'))
        return n_neg / (n_neg + n_pos + 1)

    def _score_hydrophobicity(self, seq: str, center: int) -> float:
        """Inverted average Kyte-Doolittle hydropathy (hydrophilic = high)."""
        lo = max(0, center - self.HALF_WINDOW)
        hi = min(len(seq), center + self.HALF_WINDOW + 1)
        window = seq[lo:hi]
        if not window:
            return 0.5
        avg_kd = sum(KD_HYDROPATHY.get(aa, 0.0) for aa in window) / len(window)
        # KD range: -4.5 (hydrophilic) to +4.5 (hydrophobic)
        score = 1.0 - (avg_kd + 4.5) / 9.0
        return max(0.0, min(1.0, score))

    def _composite(self, comp: float, dis: float,
                   chg: float, hydro: float) -> float:
        raw = (self.W_COMPOSITION * comp
               + self.W_DISORDER * dis
               + self.W_CHARGE * chg
               + self.W_HYDROPHOB * hydro)
        return max(0.0, min(1.0, raw))

    def _classify(self, score: float) -> str:
        if score >= self.THRESHOLD_HIGH:
            return "High"
        if score >= self.THRESHOLD_MEDIUM:
            return "Medium"
        return "Low"
