"""
Protein physicochemical statistics.
"""

from typing import Dict
from constants import AA_MW, WATER_MW, KD_HYDROPATHY, PK_NTERM, PK_CTERM, PK_SIDE, DIWV


class ProteinStats:
    """Computes physicochemical statistics for a protein sequence."""

    def __init__(self, sequence: str):
        self.sequence = sequence.upper()
        self.length = len(self.sequence)

    def molecular_weight(self) -> float:
        """Sum of residue weights plus one water molecule (Da)."""
        return sum(AA_MW.get(aa, 110.0) for aa in self.sequence) + WATER_MW

    def amino_acid_composition(self) -> Dict[str, int]:
        """Count of each amino acid in the sequence."""
        counts: Dict[str, int] = {}
        for aa in self.sequence:
            counts[aa] = counts.get(aa, 0) + 1
        return counts

    def amino_acid_percent(self) -> Dict[str, float]:
        """Percentage of each amino acid."""
        counts = self.amino_acid_composition()
        if self.length == 0:
            return {}
        return {aa: (n / self.length) * 100 for aa, n in counts.items()}

    def lysine_count(self) -> int:
        return self.sequence.count('K')

    def gravy_score(self) -> float:
        """Grand Average of Hydropathicity (GRAVY)."""
        if self.length == 0:
            return 0.0
        return sum(KD_HYDROPATHY.get(aa, 0.0) for aa in self.sequence) / self.length

    def isoelectric_point(self) -> float:
        """Estimate pI using charge-at-pH bisection method."""
        if self.length == 0:
            return 0.0

        aa_counts: Dict[str, int] = {}
        for aa in self.sequence:
            if aa in PK_SIDE:
                aa_counts[aa] = aa_counts.get(aa, 0) + 1

        def _charge_at_ph(ph: float) -> float:
            # Positive charges: N-terminus, K, R, H
            charge = 1.0 / (1.0 + 10.0 ** (ph - PK_NTERM))  # N-term
            for aa in ('K', 'R', 'H'):
                n = aa_counts.get(aa, 0)
                if n > 0:
                    charge += n / (1.0 + 10.0 ** (ph - PK_SIDE[aa]))
            # Negative charges: C-terminus, D, E, C, Y
            charge -= 1.0 / (1.0 + 10.0 ** (PK_CTERM - ph))  # C-term
            for aa in ('D', 'E', 'C', 'Y'):
                n = aa_counts.get(aa, 0)
                if n > 0:
                    charge -= n / (1.0 + 10.0 ** (PK_SIDE[aa] - ph))
            return charge

        # Bisection between pH 0 and 14
        lo, hi = 0.0, 14.0
        for _ in range(200):
            mid = (lo + hi) / 2.0
            if _charge_at_ph(mid) > 0:
                lo = mid
            else:
                hi = mid
        return round((lo + hi) / 2.0, 2)

    def instability_index(self) -> float:
        """Guruprasad instability index. Values > 40 suggest instability."""
        if self.length < 2:
            return 0.0
        total = 0.0
        for i in range(self.length - 1):
            pair = self.sequence[i] + self.sequence[i + 1]
            total += DIWV.get(pair, 0.0)
        return round((10.0 / self.length) * total, 2)

    def sites_per_100_residues(self, n_sites: int) -> float:
        if self.length == 0:
            return 0.0
        return round((n_sites / self.length) * 100.0, 2)

    def lysine_utilization(self, n_sites: int) -> float:
        """Fraction of lysines predicted as Ub sites."""
        k = self.lysine_count()
        if k == 0:
            return 0.0
        return round(n_sites / k, 4)

    def aromaticity(self) -> float:
        """Fraction of aromatic residues (F, W, Y)."""
        if self.length == 0:
            return 0.0
        n = sum(1 for aa in self.sequence if aa in ('F', 'W', 'Y'))
        return round(n / self.length, 4)
