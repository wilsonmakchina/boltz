**Analysis completed:** January 21, 2026

## Scoring edge cases

- **No on-targets (per pathway)**: pathway metrics are set to `NaN` because there is no defined therapeutic benefit.
- **No off-targets (per pathway)**: treated as **neutral/unknown safety**, not perfect safety.
    - We set `A_off = 6.0` (midpoint on the ~0–12 pIC50 scale) and `E_off = 0.5` (midpoint on the 0–1 risk scale).
    - Rationale: an empty off-target list would otherwise give “free safety points” via the `(12 - A_off)` term.
# Pathway Risk Analysis Methodology

This document details the mathematical framework used to evaluate ligand performance across biological pathways and determine statistical significance compared to random controls.

## 1. Pathway Risk Metrics (`calculate_pathway_risk.py`)

The analysis integrates predicted **Affinity** ($A$, in $\log_{10}(\mu M)$) and **Binding Probability** ($P$, binary confidence) to derive a risk-adjusted score.

### A. Potency Conversion
Predicted affinities are converted to molar pIC50 values:
$$pIC50 = -A_{\log_{10}(\mu M)} + 6$$
*   *Baseline ($1\mu M$):* $A = 0 \implies pIC50 = 6$
*   *High Potency ($1nM$):* $A = -3 \implies pIC50 = 9$

### B. Pathway Scoring
For a given pathway, we calculate the mean pIC50 for On-Targets ($A_{on}$) and Off-Targets ($A_{off}$). The **Score** balances efficacy and safety on a 0–12 scale:
$$\text{Score} = 0.5 \times (A_{on} + (12 - A_{off}))$$

### C. Risk Calculation (Total Error)
Risk represents the probability of a "failure" state:
*   **On-Target Risk ($E_{on}$):** Probability of failing to bind ($1 - P_{on}$).
*   **Off-Target Risk ($E_{off}$):** Probability of binding to a safety target ($P_{off}$).
$$\text{Total Error} = 0.5 \times (E_{on} + E_{off})$$

### D. Risk-Adjusted Lower Bound (LB)
The **LB** penalizes the potency score by the total risk. We use a scaling factor $\alpha = 12$ to align the 0–1 risk scale with the 0–12 potency scale:
$$LB = \text{Score} - (12 \times \text{Total Error})$$
*   **Interpretation:** A negative LB indicates that the statistical risk of failure outweighs the predicted potency.

### E. Metric Definitions Summary

| Metric | Range | Description |
| :--- | :--- | :--- |
| **Score** | 0 to 12 | Balanced potency score: $0.5 \times (A_{on} + (12 - A_{off}))$. Score > 6 implies on-target affinity exceeds off-target affinity. |
| **Total Error** | 0 to 1 | Average risk of failure (missing on-targets or hitting off-targets). Lower is better. |
| **LB (Lower Bound)** | $\le 12$ | Risk-adjusted score: $\text{Score} - (12 \times \text{Total Error})$. Primary ranking metric. |
| **Confidence** | 0 to 1 | Probability of success: $1 - \text{Total Error}$. |

### F. Interpretation Thresholds
*   **LB > 0:** The predicted potency outweighs the statistical risk of failure.
*   **Score > 6:** The ligand is selective for On-Targets (On-target pIC50 > Off-target pIC50).
*   **Score < 6:** The ligand has a "Safety Deficit" (Off-target binding is stronger than On-target binding). Even if LB is positive, the compound may lack the necessary therapeutic window.

---

## 2. Statistical Comparison vs. Random (`analyze_lch_vs_rand.py`)

To determine if an LCH ligand is a true lead, we compare its LB score against a distribution of $n=5$ random controls using a modified one-sample t-test.

### A. The T-Statistic
To compare a single observation ($x$) against a sample distribution with mean $\mu$ and standard deviation $\sigma$:
$$t = \frac{x - \mu}{\sigma \sqrt{1 + \frac{1}{n}}}$$
*   The factor $\sqrt{1 + 1/n}$ accounts for the variance of the single point plus the variance of the sample mean estimate.
*   **Degrees of Freedom ($df$):** $n - 1 = 4$.

### B. Classification Logic
We use a significance threshold of $p < 0.05$:

1.  **Better:** $P(T > t) < 0.05$ (One-tailed upper). The ligand significantly outperforms random controls.
2.  **Worse:** $P(T < t) < 0.05$ (One-tailed lower). The ligand significantly underperforms random controls.
3.  **Neutral:** $p \ge 0.05$. Performance is within the expected range of random variation.
4.  **Negative LB:** $LB < 0$. The compound is considered non-viable regardless of its relation to the random control.

---

## 3. Produced Files and Data Structure

The analysis pipeline generates several files to facilitate different levels of review:

### A. `pathway_risk_scores.csv`
*   **Produced by:** `calculate_pathway_risk.py`
*   **Description:** The primary output of the risk calculation. It contains a wide-format table where each row is a ligand and columns are grouped by pathway (e.g., `Wnt_Score`, `Wnt_Confidence`, `Wnt_LB`, `Wnt_Total_Error`).
*   **Use Case:** Comprehensive data for all metrics across all pathways.

### B. `pathway_lb_summary.csv`
*   **Produced by:** `calculate_pathway_risk.py`
*   **Description:** A simplified version of the risk scores focusing exclusively on the **Lower Bound (LB)** metric.
*   **Use Case:** Quick comparison of "net benefit" across ligands and pathways.

### C. `individual_lch_vs_rand_pathways.csv`
*   **Produced by:** `analyze_lch_vs_rand.py`
*   **Description:** The primary statistical output. It evaluates each LCH ligand individually against the random control distribution.
*   **Use Case:** Determining if a specific chemical (e.g., LCH126) is a statistical outlier (better or worse) compared to the random baseline for a specific pathway.

---

## 4. Mathematical Verification
*   **Score Range:** If $A_{on}=12$ (extremely potent) and $A_{off}=0$ (no off-target binding), $\text{Score} = 0.5(12 + 12) = 12$.
*   **LB Penalty:** If $\text{Total Error} = 1.0$ (certain failure), $LB = \text{Score} - 12$. Even a perfect potency score of 12 results in $LB = 0$.
*   **T-Test:** Using $n=5$ provides a conservative estimate. The $\sqrt{1.2} \approx 1.095$ multiplier in the denominator correctly widens the confidence interval for single-point comparisons.

---

## 5. Pipeline Structure

```text
LCH71_boltz_result.csv (Raw Data)
└── calculate_pathway_risk.py
    ├── pathway_risk_scores.csv (Full Metrics)
    │   └── analyze_lch_vs_rand.py
    │       └── individual_lch_vs_rand_pathways.csv (Statistical Results)
    └── pathway_lb_summary.csv (LB Summary)
```
