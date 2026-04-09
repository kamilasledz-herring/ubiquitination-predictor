# Processing Pipeline

## Overview

The application predicts ubiquitination sites on lysine (K) residues using a
sequence-based scoring approach.  The pipeline has three stages: **input
acquisition**, **feature scoring**, and **output / visualisation**.

```
 +-----------------+     +-------------------+     +------------------+
 |  1. Input       | --> |  2. Prediction    | --> |  3. Output       |
 |  Acquisition    |     |  Engine           |     |  & Visualisation |
 +-----------------+     +-------------------+     +------------------+
  - Manual paste          - Window extraction      - Results table
  - FASTA file            - 4 subscores            - Protein map
  - PDB fetch (REST)      - Weighted composite     - Score bar chart
  - UniProt fetch (REST)  - Confidence class.      - Radar chart
                                                   - Statistics panel
                                                   - CSV / PDF export
```

---

## Stage 1 — Input Acquisition

| Method | Description |
|--------|-------------|
| **Manual** | User pastes a raw amino-acid sequence or FASTA text. |
| **Load FASTA** | Reads a local `.fasta` / `.fa` / `.faa` / `.txt` file. |
| **PDB fetch** | Queries the RCSB REST API (`data.rcsb.org`) by 4-character PDB ID. |
| **UniProt fetch** | Queries the UniProt REST API (`rest.uniprot.org`) by accession. |
| **Auto-detect** | Regex heuristic guesses whether the code is PDB or UniProt. |

**Validation** — non-standard characters are stripped; only the 20 standard
amino acids (`ACDEFGHIKLMNPQRSTVWY`) are kept.

---

## Stage 2 — Prediction Engine

For every lysine (K) in the sequence, a **sliding window of +/- 7 residues**
(15 residues total, or shorter at termini) is extracted.  Four independent
subscores are computed on this window and combined into a single composite
score.

### 2.1 Subscores

| # | Subscore | Method | Range | Key parameters |
|---|----------|--------|-------|----------------|
| 1 | **Composition** | Weighted sum of amino-acid enrichment values (`UB_ENRICHMENT`) at each window position, mapped through a sigmoid | 0 – 1 | Enrichment weights from Radivojac et al. 2010; position weights decay from 1.0 (adjacent to K) to 0.5 (edge); sigmoid steepness factor = 3.0 |
| 2 | **Disorder** | Ratio of disorder-promoting residues to total classified residues in the window | 0 – 1 | Disorder-promoting set `{A,Q,S,G,P,E,K,R,D}` and order-promoting set `{W,F,Y,I,L,M,V,C,N}` from Dunker et al. |
| 3 | **Charge** | Ratio of acidic (D, E) to total charged (D, E, K, R, H) residues in the window | 0 – 1 | Fixed residue sets; +1 smoothing in denominator |
| 4 | **Hydrophobicity** | Inverted mean Kyte-Doolittle hydropathy in the window (hydrophilic = high score) | 0 – 1 | Standard KD scale (range -4.5 to +4.5); linearly mapped and clamped |

### 2.2 Composite Score

The four subscores are combined as a weighted sum:

```
composite = 0.40 * composition
           + 0.25 * disorder
           + 0.20 * charge
           + 0.15 * hydrophobicity
```

The result is clamped to [0, 1].

### 2.3 Confidence Classification

| Confidence | Composite score threshold |
|------------|--------------------------|
| **High** | >= 0.60 |
| **Medium** | >= 0.40 |
| **Low** | < 0.40 |

---

## Stage 3 — Output & Visualisation

| Output | Description |
|--------|-------------|
| **Results Table** | All lysines with their 4 subscores, composite score, and confidence. Rows colour-coded (green = High, purple = Medium). |
| **Protein Map** | Linear bar with triangular markers at each predicted site; colour indicates confidence. Supports highlight on selection. |
| **Score Distribution** | Bar chart of composite scores for all lysines with dashed threshold lines at 0.60 and 0.40. |
| **Site Detail (Radar)** | Polar/spider chart showing the 4 subscores for one or more selected sites. |
| **Statistics Panel** | Physicochemical properties: molecular weight, pI, GRAVY, instability index, aromaticity, lysine utilisation, sites per 100 residues. |
| **CSV Export** | Tabular dump of all scored lysines. |
| **PDF Export** | Multi-page report: protein map, score distribution, statistics summary, and radar charts for selected sites. |

---

## Parameter Impact Analysis

### Window size (`HALF_WINDOW = 7`)

The window determines how much flanking sequence context is considered.
A larger window captures more distal effects but dilutes the signal from
residues closest to the target lysine.  The position-weight decay
(1.0 at +/-1 down to 0.5 at +/-7) mitigates this.

### Subscore weights

| Weight | Value | Effect of increase | Effect of decrease |
|--------|-------|--------------------|--------------------|
| `W_COMPOSITION` | 0.40 | Stronger reliance on residue enrichment literature data; more conservative predictions | Predictions shift toward structural/physicochemical features |
| `W_DISORDER` | 0.25 | Favours sites in disordered, surface-exposed regions | Reduces bias toward disordered loops |
| `W_CHARGE` | 0.20 | Increases importance of local acidic microenvironment | Charge neighbourhood becomes less influential |
| `W_HYDROPHOB` | 0.15 | Penalises buried hydrophobic regions more strongly | Hydrophobic burial has less effect |

### Confidence thresholds

| Threshold | Value | Effect of raising | Effect of lowering |
|-----------|-------|-------------------|--------------------|
| `THRESHOLD_HIGH` | 0.60 | Fewer High predictions (higher specificity) | More High predictions (higher sensitivity) |
| `THRESHOLD_MEDIUM` | 0.40 | Fewer Medium predictions (more classified as Low) | More Medium predictions |

### Sigmoid steepness (composition score)

The composition subscore maps the raw weighted sum through
`1 / (1 + exp(-3.0 * raw))`.  The factor **3.0** controls the sigmoid
steepness:

- **Higher value** — sharper separation between enriched and depleted windows,
  pushing scores toward 0 or 1.
- **Lower value** — softer curve, more scores cluster near 0.5.
