# Robust gene panels: next direction

## Question

Can a small gene panel be chosen so that it works for **every** patient, not just on average?

The current QUBO rewards genes that separate cancer from normal cells across all training cells pooled together.
A panel can score well on average and still fail on one patient whose cancer cells look different.
A robust panel should keep the worst patient's accuracy high.

## Motivation

- On held-out patients, the 2-gene melanoma panel (PLP1, TMSB4X) scores 0.975 ± 0.037. Nine of ten patient splits
  score above 0.98; the split containing patient 53 scores 0.867, and only 56% of patient 53's cancer cells are caught.
- Patient 53's cancer cells are AXL-high and MITF-low, the dedifferentiated state described by Tirosh et al. (2016).
- Selection that pools all patients cannot find genes for this state: across all cells, AXL is a normal-side gene.

## Exploration (Dec 11, 2026)

Melanoma (GSE72056). Steps 1–3 use the training half of a 50/50 cell split (`h.split` default).

### 1. CPLEX as an exact solver

`docplex` + `cplex` (community edition) solve the QUBO with "exactly k genes" as a hard constraint, so no λ is needed.
On the 16-gene stability-selection pool, CPLEX matches brute force at α = 0 and α = 0.5: S100B, TMSB4X.

### 2. A 50-gene pool

Stability selection with 25 genes per side, solved by CPLEX at α = 0.5:

| k | Panel |
|---|---|
| 2 | S100B, TMSB4X |
| 6 | SERPINE2, PLP1, PRAME, TMSB4X, B2M, CD37 |

AXL and MITF are not in the 50-gene pool.

### 3. Where the key genes rank

Wilcoxon AUC over all 19,448 detected genes (near 1: higher in cancer; near 0: higher in normal cells):

| Gene | AUC | Rank (cancer side) |
|---|---|---|
| S100B | 0.971 | 1 |
| PRAME | 0.948 | 7 |
| MITF | 0.908 | 37 |
| AXL | 0.321 | 18,850 |

### 4. Which cells express AXL

| Group | Cells | Mean AXL | Fraction AXL > 3 |
|---|---|---|---|
| CAF | 56 | 4.09 | 0.71 |
| Macrophage | 119 | 2.77 | 0.45 |
| Cancer | 1,257 | 0.84 | 0.07 |
| T cells | 2,040 | 1.26 | 0.05 |

AXL is mainly a stromal and immune gene; only a minority of cancer cells express it.

### 5. Patient 53's AXL-high cancer cells

On a UMAP of all cells, patient 53's cancer cells are bright for AXL and dark for MITF.
Genes most specific to them, compared with other patients' cancer cells:

| Pattern | Genes |
|---|---|
| Shared with support cells (CAFs, macrophages) | AXL, TGFBI |
| High only in these cancer cells | NGFR, CDKN2A, S100A16 |
| Raised together, likely neighbors on chromosome 1 | NRAS, CSDE1, SIKE1, BCAS2 |

NGFR marks a stem-like, drug-tolerant melanoma state in other studies. The co-raised chromosome 1 genes suggest a
copy-number gain in this tumor (not verified).

### 6. Is the state specific to patient 53?

Fraction of each patient's cancer cells with AXL > 3 and MITF < 1:

| Patient | Cancer cells | Fraction |
|---|---|---|
| 53 | 16 | 0.50 |
| 75 | 3 | 0.33 |
| 79 | 468 | 0.04 (18 cells) |
| 81 | 133 | 0.02 |
| 11 others | | 0.00 |

The state appears in several patients but dominates only patient 53. In patient 79 it is a small slice of a large
tumor and barely affects accuracy.

### 7. Transfer test: learn from patient 53, test on patient 79

Patient 79 held out completely; all other patients used for training.

| Panel | Patient 79 rare cells caught (of 18) | Patient 79 balanced accuracy |
|---|---|---|
| PLP1, TMSB4X | 94% | 0.991 |
| PLP1, TMSB4X, NGFR | 100% | 0.990 |

NGFR adds one rare cell without hurting accuracy. Patient 79's AXL-high cells are already easy for the base panel,
unlike patient 53's (56%). The AXL state alone does not explain the failure; patient 53 has something more.

### Caveats

- Small cell counts (patient 53 has 16 cancer cells).
- NGFR was found by looking at patient 53, so it must not be tested on patient 53.
- Steps 1–3 used one 50/50 split; final numbers should use the 80/20 and patient splits.
- Gene positions and the copy-number idea need checking.

## Proposed method

**Per-patient relevance.** Compute relevance rᵢ⁽ᵖ⁾ for each gene i within each training patient p (patients with
enough cells of both classes).

**Objectives to compare:**

1. **Mean QUBO (current):** pooled relevance, redundancy penalty.
2. **Averaged per-patient QUBO:** replace rᵢ with the mean of rᵢ⁽ᵖ⁾ over patients. Still a QUBO.
3. **Worst-case panel (max–min):** maximize t subject to Σᵢ rᵢ⁽ᵖ⁾ xᵢ ≥ t for every patient p, Σ xᵢ = k, minus the
   redundancy term. This is a mixed-integer program that CPLEX solves directly. As a QUBO it needs slack variables
   (extra qubits) for each patient constraint, which makes a natural classical vs quantum comparison.
4. **Soft worst-case:** penalize patients whose panel relevance falls below a threshold; stays closer to a QUBO.

**Evaluation:** leave-one-patient-out. Report the mean and the **worst patient's** balanced accuracy, plus recall on
rare AXL-high, MITF-low cells. Compare with top-k, lasso and the current QUBO, for k = 2 to 10.

## Questions for discussion

- Is the worst case the right target, or a soft version (for example, the average of the worst 20% of patients)?
- How should patients with very few cancer cells (patient 53 has 16) enter the objective?
- How many slack qubits does the max–min QUBO need, and is it a good QAOA benchmark?
- Should the AXL-high state be a third class, instead of part of "cancer"?
