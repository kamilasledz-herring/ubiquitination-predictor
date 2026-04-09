# Ubiquitination Site Predictor — Summary Report

## 1. Goal

The aim of this project is to build a desktop application that predicts
ubiquitination sites on protein sequences.  Ubiquitination is a
post-translational modification in which ubiquitin is covalently attached to
lysine (K) residues; it plays a central role in protein degradation, signalling,
and DNA repair.  Experimental identification of ubiquitination sites is
resource-intensive, so computational prediction provides a practical
first-pass screening tool.

The application accepts protein sequences (pasted, loaded from FASTA files,
or fetched from PDB/UniProt) and produces a per-lysine confidence score with
interactive visualisations and export capabilities.

---

## 2. Methodology

### 2.1 Theoretical basis

The prediction methodology draws on two key references:

- **Radivojac et al. (2010)** — provided the amino-acid enrichment and
  depletion weights around experimentally verified ubiquitination sites.  These
  weights form the backbone of the **composition subscore**.
- **Dunker et al.** — defined disorder-promoting and order-promoting residue
  sets used for the **disorder subscore**.  Ubiquitination sites are
  preferentially located in intrinsically disordered regions, making local
  disorder a strong predictive feature.

### 2.2 Feature extraction

For every lysine in the input sequence, a window of +/- 7 residues is
extracted and four independent features are computed:

1. **Composition score** — position-weighted enrichment sum (sigmoid-normalised).
2. **Disorder score** — ratio of disorder-promoting to classified residues.
3. **Charge score** — ratio of acidic to total charged residues.
4. **Hydrophobicity score** — inverted mean Kyte-Doolittle hydropathy.

### 2.3 Scoring

The four features are combined into a composite score:

```
composite = 0.40 * composition + 0.25 * disorder + 0.20 * charge + 0.15 * hydrophobicity
```

Sites are classified as **High** (>= 0.60), **Medium** (>= 0.40), or
**Low** (< 0.40) confidence.

### 2.4 Additional physicochemical analysis

Beyond per-site scoring, the application computes global protein statistics:

| Statistic | Method / Source |
|-----------|----------------|
| Molecular weight | Sum of residue weights (Da) |
| Isoelectric point (pI) | Charge-at-pH bisection (pKa tables) |
| GRAVY | Mean Kyte-Doolittle hydropathy |
| Instability index | Guruprasad, Reddy & Pandit (1990) dipeptide weights |
| Aromaticity | Fraction of F, W, Y residues |
| Lysine utilisation | Fraction of lysines classified as High or Medium |
| Sites per 100 residues | Density normalisation |

---

## 3. Results

### 3.1 Application outputs

For any submitted protein the application produces:

- **Results table** — every lysine with its four subscores, composite score, and
  confidence label; colour-coded rows for quick scanning.
- **Protein map** — linear backbone with triangular markers at predicted sites,
  coloured by confidence (green = High, purple = Medium, grey = Low).
- **Score distribution chart** — bar chart of composite scores with dashed
  threshold lines, showing the overall scoring landscape.
- **Radar chart** — per-site spider plot of the four subscores, available for
  any selection of rows in the table.
- **Statistics panel** — global physicochemical properties of the protein.

### 3.2 Export formats

| Format | Contents |
|--------|----------|
| **CSV** | Tabular data for all scored lysines (suitable for downstream analysis). |
| **PDF** | Multi-page report including the protein map, score distribution, statistics summary, and radar charts for selected sites. |

### 3.3 Interpretation guidelines

| Confidence | Meaning |
|------------|---------|
| **High** | Strong sequence-level signal for ubiquitination; prioritise for experimental validation. |
| **Medium** | Moderate signal; may be context-dependent or require additional evidence. |
| **Low** | Weak signal; ubiquitination unlikely based on local sequence features alone. |

**Important caveat:** This is a sequence-based predictor.  It does not account
for three-dimensional structure, solvent accessibility, or interaction partners.
High-confidence predictions should be validated experimentally (e.g. via
mass spectrometry or mutagenesis).

---

## 4. Technical Stack

| Component | Technology |
|-----------|------------|
| Language | Python 3 |
| GUI framework | PyQt6 |
| Visualisation | Matplotlib (embedded in Qt) |
| Data sources | RCSB PDB REST API, UniProt REST API |
| Dependencies | See `requirements.txt` |

---

## 5. References

1. Radivojac, P. et al. (2010). Identification, analysis, and prediction of
   protein ubiquitination sites. *Proteins*, 78(2), 365-380.
2. Dunker, A. K. et al. Intrinsically disordered protein. *Journal of
   Molecular Graphics and Modelling*, 19(1), 26-59.
3. Kyte, J. & Doolittle, R. F. (1982). A simple method for displaying the
   hydropathic character of a protein. *Journal of Molecular Biology*,
   157(1), 105-132.
4. Guruprasad, K., Reddy, B. V. B. & Pandit, M. W. (1990). Correlation
   between stability of a protein and its dipeptide composition. *Protein
   Engineering*, 4(2), 155-161.
