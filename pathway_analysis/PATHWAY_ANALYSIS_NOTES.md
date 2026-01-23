# Pathway Risk Analysis Methodology (Unlabeled Setting, Combined Option A+B)

**Revision date:** January 23, 2026  
**Scope:** Pathway-level ranking of ligands using Boltz‑2 outputs when **no experimental pIC50 ground truth** is available.

---

## Table of Contents

1. [Executive Summary](#executive-summary)
2. [Design Requirements](#design-requirements)
3. [Inputs and Definitions](#inputs-and-definitions)
4. [Potency Conversion](#potency-conversion)
5. [Combined Option B + Option A](#combined-option-b--option-a)
6. [Pathway Potency Score](#pathway-potency-score)
7. [Risk Penalty](#risk-penalty)
8. [Risk-Adjusted Utility Score](#risk-adjusted-utility-score)
9. [Edge Cases and Defaults](#edge-cases-and-defaults)
10. [Optional: Confidence Weighting](#optional-confidence-weighting)
11. [Parameter Guidance](#parameter-guidance)
12. [Produced Files and Data Structure](#produced-files-and-data-structure)
13. [Reference Implementation Pseudocode](#reference-implementation-pseudocode)
14. [Interpretation Thresholds](#interpretation-thresholds)
15. [Key Caveat](#key-caveat)

---

## Executive Summary

Boltz‑2 provides two affinity-related outputs for protein–ligand pairs:

| Output | Description |
|--------|-------------|
| `affinity_pred_value` | Quantitative affinity as **log10(IC50) in µM**, for ranking potency among actives. [^1] |
| `affinity_probability_binary` | Binder probability in $[0,1]$, for hit discovery / binder triage. [^1] |

Because these come from **different training objectives**, `affinity_probability_binary` should be treated as a **reliability/triage signal**, not as a calibrated "standard error" on the regression prediction.

**Goal:** Identify ligands that produce a **multi-target weak pathway effect**, using **average on-target potency** and ensuring **average on-target selectivity exceeds off-target**.

---

## Design Requirements

### A) Multi-target weak effect (averaging)

We intentionally model the pathway effect using averages across multiple proteins rather than requiring one strong target.

### B) Selectivity criterion

For a pathway to be considered favorable:

$$\overline{A}_{on} > \overline{A}_{off}$$

where $A$ is pIC50-like potency on a 0–12 scale.

---

## Inputs and Definitions

For each ligand–target edge (protein–ligand pair), Boltz‑2 produces:

- $A_{\log_{10}(\mu M)} := \texttt{affinity\_pred\_value}$ — predicted log10(IC50) in µM. [^1]
- $P := \texttt{affinity\_probability\_binary}$ — binder-vs-decoy probability in $[0,1]$. [^1]

We assume each pathway provides:
- a set of **on-target proteins** (therapeutic targets),
- a set of **off-target proteins** (safety targets).

---

## Potency Conversion

Boltz‑2's affinity is reported as log10(IC50) in **micromolar**, so we convert to molar pIC50 via:

$$\widehat{pIC50} = -A_{\log_{10}(\mu M)} + 6$$

This is consistent with:
- $IC50[\mu M] = 10^{A}$
- $IC50[M] = IC50[\mu M]\cdot10^{-6}$
- $pIC50 = -\log_{10}(IC50[M]) = -A + 6$ [^1]

**Scale intuition:**

| $A$ | $\widehat{pIC50}$ | IC50 |
|-----|-------------------|------|
| 0   | 6                 | ≈ 1 µM |
| -3  | 9                 | ≈ 1 nM |

---

## Combined Option B + Option A

Because the probability head is a binder/decoy classifier, we use it to (B) compute an **expected potency per edge**, and (A) compute **probability-weighted pathway means**.

### Option B: Expected-potency mixture per target edge

Define a baseline potency $pIC50_{null}$ representing a "neutral/non-binder-like" level. Default: $pIC50_{null}=6$ (≈ 1 µM baseline).

For each target edge:

$$\widehat{pIC50}^{(exp)} = P\cdot \widehat{pIC50} + (1-P)\cdot pIC50_{null}$$

**Interpretation:**
- If $P\approx1$, we trust the potency regression output.
- If $P\approx0$, we collapse toward a neutral baseline instead of trusting a potency estimate that may be unreliable for non-binders.

> **Note:** This is **not** a statistically calibrated expected value; it is a conservative unlabeled heuristic. [^1]

### Option A: Probability-weighted averaging across targets

Define a weight function:

$$w(P) = \max(P,\epsilon)^{\gamma}$$

with:
- $\epsilon$ small (e.g., $10^{-6}$) to avoid divide-by-zero,
- $\gamma\ge 1$ controlling how aggressively low-probability edges are downweighted.

Compute weighted means for a pathway:

$$A_{on}=\frac{\sum_{i\in on} w(P_i)\,\widehat{pIC50}^{(exp)}_i}{\sum_{i\in on} w(P_i)},\quad
A_{off}=\frac{\sum_{j\in off} w(P_j)\,\widehat{pIC50}^{(exp)}_j}{\sum_{j\in off} w(P_j)}$$

---

## Pathway Potency Score

Use the balanced potency score on a 0–12 scale:

$$\text{Score} = 0.5 \times \left(A_{on} + (12 - A_{off})\right)$$

- High $A_{on}$ improves efficacy.
- Low $A_{off}$ improves safety via $12-A_{off}$.

**Selectivity condition:** $A_{on} > A_{off}$ equivalently, Score $>6$ indicates average on-target potency exceeds average off-target potency.

---

## Risk Penalty

### Why rename?

Without ground truth, `affinity_probability_binary` is not a calibrated regression error estimate; it is a classifier output for binder triage. So we treat probability-based penalties as **risk** (chance of failure modes), not statistical "error bars." [^1]

### Risk components

- **On-target failure risk:** average probability of *not* binding to on-targets

$$R_{on} = \mathrm{mean}_{i\in on}(1 - P_i)$$

- **Off-target hit risk:** average probability of binding to off-targets

$$R_{off} = \mathrm{mean}_{j\in off}(P_j)$$

- **Total risk (symmetric):**

$$R = 0.5 \times (R_{on} + R_{off})$$

---

## Risk-Adjusted Utility Score

Instead of calling it "LB (Lower Bound)", we define a **Risk-Adjusted Score**:

$$\text{RA\_Score} = \text{Score} - \alpha \cdot R$$

### Default scaling $\alpha$

A natural default is $\alpha = 12$, mapping risk $[0,1]$ to the same magnitude as the potency score scale $[0,12]$.

### Interpretation

- **RA\_Score > 0:** net utility remains positive after probability-based risk penalty.
- **Score > 6:** average selectivity favors on-targets.
- A ligand is most attractive when it has **high Score** and **low R** (therefore high RA\_Score).

> RA\_Score is a *policy-based utility ranking*, not a statistical lower bound. [^1]

---

## Edge Cases and Defaults

### A) No on-targets (per pathway)

Pathway metrics are set to `NaN` (therapeutic benefit undefined).

### B) No off-targets (per pathway)

Treat as **neutral/unknown safety**, not perfect safety. Use neutral priors:

- $A_{off} := 6.0$ (neutral potency baseline)
- $R_{off} := 0.5$ (midpoint uncertainty for binder risk)

Rationale: empty off-target lists should not automatically imply "safe"; they imply "unknown."

---

## Optional: Confidence Weighting

Boltz output includes confidence metrics for predicted complexes and interfaces. [^1] In an unlabeled setting, adding confidence gating/weighting often reduces spurious edges.

### Confidence-weighted weights (if available)

If you have a confidence score $C\in[0,1]$ (e.g., `confidence_score` or `iptm`), use:

$$w'(P,C) = w(P)\cdot g(C)$$

with $g(C)$ increasing in $C$ (e.g., $g(C)=C$).

---

## Parameter Guidance

Since you cannot tune to experimental correlation, use **sensitivity analysis** and **ranking stability**.

### Suggested defaults

| Parameter | Default | Description |
|-----------|---------|-------------|
| $pIC50_{null}$ | 6.0 | Neutral midpoint baseline |
| $\gamma$ | 1 | Moderate downweighting |
| $\alpha$ | 12 | Scale alignment |

### Sensitivity sweep (recommended)

Evaluate rankings under small grids:
- $pIC50_{null} \in \{5.0, 6.0\}$
- $\gamma \in \{0, 1, 2\}$ ($\gamma=0$ disables Option A weighting)
- $\alpha \in \{6, 12, 18\}$

---

## Produced Files and Data Structure

### A) `pathway_risk_scores.csv`

Wide-format table:
- Each row: ligand
- Columns grouped per pathway (e.g., `Wnt_Score`, `Wnt_RA_Score`, `Wnt_Risk`, `Wnt_A_on`, `Wnt_A_off`)

### B) `pathway_ra_summary.csv`

A reduced table focusing on RA_Score per pathway (primary ranking metric).

### C) Optional: `pathway_sensitivity_summary.csv`

Stores RA_Score under different $(pIC50_{null}, \gamma, \alpha)$ settings.

---

## Reference Implementation Pseudocode

```python
# Inputs per edge: affinity_pred_value (A_log10_uM), affinity_probability_binary (P)
pIC50_pred = -A_log10_uM + 6

# Option B: expected potency mixture
pIC50_exp = P * pIC50_pred + (1 - P) * pIC50_null

# Option A: weights
w = max(P, eps) ** gamma

# Aggregate within each pathway:
A_on  = sum(w_on  * pIC50_exp_on)  / sum(w_on)
A_off = sum(w_off * pIC50_exp_off) / sum(w_off)

Score = 0.5 * (A_on + (12 - A_off))

R_on  = mean(1 - P_on)
R_off = mean(P_off)
Risk  = 0.5 * (R_on + R_off)

RA_Score = Score - alpha * Risk
```

This uses binder probability as a reliability/risk control signal. [^1]

---

## Interpretation Thresholds

| Metric | Threshold | Interpretation |
|--------|-----------|----------------|
| Score | > 6 | Average selectivity favors on-targets ($A_{on} > A_{off}$) |
| RA_Score | > 0 | Risk-adjusted utility remains positive |
| RA_Score | < 0 | Risk penalty outweighs potency — ligand fails basic utility threshold |
| Risk | Low | High Score with high Risk indicates uncertainty |

---

## Negative RA_Score: Meaning and Handling

### What does a negative RA_Score mean?

A negative RA_Score indicates that the **risk penalty outweighs the raw potency score**, resulting in net negative utility:

$$\text{RA\_Score} = \text{Score} - \alpha \cdot R$$

A negative value typically arises from:

1. **High Risk + Low Score**: The ligand has:
   - Low on-target potency (low $A_{on}$)
   - High off-target potency (high $A_{off}$)
   - High probability of missing on-targets ($R_{on} = \text{mean}(1-P_{on})$)
   - High probability of hitting off-targets ($R_{off} = \text{mean}(P_{off})$)

2. **Interpretation**:
   - **RA_Score > 0**: Net utility remains positive after risk penalty — ligand is potentially attractive
   - **RA_Score < 0**: Risk-adjusted utility is negative — the ligand fails the basic utility threshold regardless of statistical significance

### Why negative scores are excluded from statistical testing

In [`analyze_lch_vs_rand.py`](pathway_analysis/analyze_lch_vs_rand.py), negative RA_Score values are labeled as `Status: 'negative_score'` and excluded from t-test comparisons against random controls because:

1. **Already failed**: A negative score already indicates the ligand performs worse than neutral on its own merits
2. **No additional insight**: Comparing it to a random distribution doesn't provide meaningful statistical insight
3. **Quality filter**: Ligands with negative RA_Score are automatically flagged as "failed" rather than being subjected to statistical testing

This is a **quality filter** — ligands with negative RA_Score are automatically flagged as noteworthy "failed" states in the analysis output.

---

## Key Caveat

Because `affinity_probability_binary` is a binder-vs-decoy classifier output and not a calibrated regression uncertainty estimate, **do not interpret RA_Score as a statistical lower bound on potency** without calibration.

RA_Score is a **heuristic ranking objective** that combines:
- predicted potency (from the regression head), and
- binder-likelihood risk control (from the classification head). [^1]

---

## References

[^1]: [Boltz Output Formats and Interpretation](https://deepwiki.com/jwohlwend/boltz/2.4-output-formats-and-interpretation)


## Pipeline Structure

```text
LCH71_boltz_result.csv (Raw Data)
└── calculate_pathway_risk.py
    ├── pathway_risk_scores.csv (Full Metrics)
    │   └── analyze_lch_vs_rand.py
    │       └── individual_lch_vs_rand_pathways.csv (Statistical Results)
    └── pathway_lb_summary.csv (LB Summary)
```
