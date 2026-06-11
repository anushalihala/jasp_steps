# MoCA Analysis — Processing Steps, Equations & JASP Setup

Part 1 documents the exact
processing each "experiment" (test family) applies, with equations, so the
numbers are fully reproducible by hand or in any package. Part 2 shows how to
reproduce the same analyses in **JASP** (steps verified against current JASP
docs — links at the end).

Design recap (2 × 2 × 2):

| Factor | Type | Levels |
|---|---|---|
| Group | between | EXPERIMENTAL (n=40) vs CONTROL (n=40) |
| PD subtype | between | TD vs PIGD (20 / cell) |
| Time | within | MoCA PRE vs MoCA POST |

---

# Part 1 — Exact processing steps & equations

## 0. Shared preprocessing (applies to every experiment)

1. **Load** `MOCA.csv` → columns `id, group, pd_type, moca_pre, moca_post`.
2. **Normalise labels:** strip whitespace, upper-case `group` and `pd_type`.
3. **Change score** computed per patient:

   ```
   change = moca_post − moca_pre        (per patient)
   ```

4. **Cells** built by crossing group × subtype: Exp-TD, Exp-PIGD, Control-TD,
   Control-PIGD (20 each).

### Descriptives
For each cell and each group marginal, report mean and **sample** SD
(`ddof = 1`, i.e. divide by *n − 1*):

```
x̄ = (1/n) · Σ xᵢ

s  = sqrt(  Σ(xᵢ − x̄)² / (n − 1)  )
```

### Assumption checks (run *before* every test, decide which test to use)

- **Normality — Shapiro–Wilk** on the relevant distribution (the *differences*
  for paired tests; each *group* for independent tests). Needs n ≥ 3.
  Normal if p(Shapiro–Wilk) ≥ 0.05.
- **Equal variance — Levene's test** (independent tests only).
  Equal variances if p(Levene) ≥ 0.05.

### Test-selection logic (this is what makes the chosen test "automatic")

| Situation | Paired family | Independent family |
|---|---|---|
| Normality holds (+ equal var) | Paired *t*-test | Student *t*-test |
| Normality holds, unequal var | — | **Welch** *t*-test |
| Normality fails | **Wilcoxon** signed-rank | **Mann–Whitney U** |

α = 0.05 throughout.

### Effect sizes

- **Paired — Cohen's dz:**

  ```
  dz = d̄ / s_d           where d = post − pre
  ```

- **Independent — Cohen's d** (pooled SD):

  ```
  d = (x̄_a − x̄_b) / s_pooled

  s_pooled = sqrt(  [ (n₁−1)·s_a² + (n₂−1)·s_b² ] / (n₁ + n₂ − 2)  )
  ```

- **Magnitude labels:** |d| < 0.2 negligible · < 0.5 small · < 0.8 medium · ≥ 0.8 large.
- *(When a non-parametric test is used, JASP reports the **rank-biserial
  correlation** as the effect size instead — interpret like Pearson's r.)*

---

## Experiment A — Paired: did each group change over time? (PRE vs POST)

**Run on:** Experimental (all), Control (all), and each of the 4 cells → 6 tests.

**Equations**

- Differences d = post − pre, n = number of pairs.
- If normal — **paired *t*:**

  ```
  t = d̄ / (s_d / √n)        df = n − 1
  ```

- If non-normal — **Wilcoxon signed-rank:** rank the |d| values (drop zeros),
  W⁺ = sum of ranks of positive diffs, W⁻ = sum of ranks of negative diffs;
  test statistic W = min(W⁺, W⁻) (no df).

**Effect size:** dz. **Reported means:** POST vs PRE.

---

## Experiment B — Independent: treatment effect (Exp vs Control on `change`) — *primary*

**Run on:** all, TD only, PIGD only → 3 tests.

**Equations** (a = Exp change, b = Control change)

- If normal + equal var — **Student *t*:**

  ```
  t = (x̄_a − x̄_b) / ( s_pooled · √(1/n₁ + 1/n₂) )        df = n₁ + n₂ − 2
  ```

- If normal, unequal var — **Welch *t*:**

  ```
  t = (x̄_a − x̄_b) / √( s_a²/n₁ + s_b²/n₂ )

            ( s_a²/n₁ + s_b²/n₂ )²
  df = ─────────────────────────────────────────────
       (s_a²/n₁)²/(n₁−1) + (s_b²/n₂)²/(n₂−1)
  ```

- If non-normal — **Mann–Whitney U:**

  ```
  U₁ = R₁ − n₁(n₁+1)/2        U = min(U₁, U₂)      R₁ = rank sum of group 1
  ```

**Effect size:** Cohen's d.

---

## Experiment C — Independent: baseline equivalence (Exp vs Control on PRE)

Identical machinery to **B**, but the outcome is `moca_pre` instead of `change`.
Run on: all, TD only, PIGD only → 3 tests. Purpose: confirm groups started
comparable (a significant result here is *unwanted*).

---

## Experiment D — Independent: subtype effect (TD vs PIGD on `change`)

Identical machinery to **B**, grouping by **subtype** instead of group.
Run within Experimental, within Control, and overall → 3 tests.

---

## Multiple-comparison correction (applied across all 15 tests)

**Holm step-down.** Sort the 15 p-values ascending; for the value at rank *k*
(k = 1 … m, m = 15):

```
p_holm(k) = min( 1,  max over j ≤ k of [ (m − j + 1) · p(j) ] )
```

i.e. multiply the smallest p by m, the next by m−1, …, enforce monotonic
non-decreasing, cap at 1. Use p_holm for any confirmatory claim.

**Tally:** 6 (A) + 3 (B) + 3 (C) + 3 (D) = **15 tests**.

---

# Part 2 — Reproducing this in JASP

JASP works on **wide-format** data, and `MOCA.csv` is already wide (one row per
patient, PRE and POST in separate columns) — so no reshaping is needed.

## Step 0 — Load & prepare

1. **File → Open → Computer →** select `MOCA.csv`. JASP auto-detects
   `MOCA PRE` / `MOCA POST` as **scale**, `GROUP` / `PD TYPE` as **nominal**
   (click a column header to fix the type if needed).
2. **Create the change score.** Scroll to the empty column after the last one,
   click the **`+`** header → name it `change`, choose **R** (or the formula
   builder), enter:

   ```
   MOCA_POST - MOCA_PRE
   ```

   (JASP exposes columns with spaces as the names shown in the editor; use the
   variable picker to insert them.) Set the new column to **scale**.

## How JASP handles "subsets" (TD only, Exp only, etc.)

JASP's classical t-tests have no built-in "split by" — you restrict the rows
with a **data filter**, then the active analyses recompute on the filtered set.

- Click the **funnel / filter** icon at the top-left of the data view.
- Drag a variable in and build a condition, e.g. `GROUP == "EXPERIMENTAL"`, or
  combine: `GROUP == "EXPERIMENTAL" and PD_TYPE == "TD"`. Click **Apply**.
- Clear the filter to return to all 80 rows.

> Tip: run each test, then change the filter and re-read the (auto-updated)
> output, recording results before moving to the next subset.

---

## Experiment A — Paired Samples T-Test (PRE vs POST)

1. **T-Tests → Paired Samples T-Test.**
2. In **Variables**, add the pair **`MOCA PRE` , `MOCA POST`** (order matters:
   put PRE first, POST second, so the difference is POST − PRE).
3. **Tests:** tick **Student** and **Wilcoxon signed-rank** (so you can apply
   the same parametric/non-parametric rule the script uses).
4. **Assumption Checks:** tick **Normality** (Shapiro–Wilk).
   - If Shapiro–Wilk **p ≥ .05** → report the **Student** row.
   - If **p < .05** → report the **Wilcoxon** row.
5. **Additional Statistics:** tick **Effect size** (Cohen's d for t; JASP
   shows **rank-biserial** for Wilcoxon), **Location parameter**, **Descriptives**.
6. Repeat under each filter to cover all **6** paired tests:

   | Test | Filter |
   |---|---|
   | Experimental (all) | `GROUP == "EXPERIMENTAL"` |
   | Control (all) | `GROUP == "CONTROL"` |
   | Exp-TD | `GROUP == "EXPERIMENTAL" and PD_TYPE == "TD"` |
   | Exp-PIGD | `GROUP == "EXPERIMENTAL" and PD_TYPE == "PIGD"` |
   | Control-TD | `GROUP == "CONTROL" and PD_TYPE == "TD"` |
   | Control-PIGD | `GROUP == "CONTROL" and PD_TYPE == "PIGD"` |

---

## Experiment B — Independent Samples T-Test (treatment effect on `change`)

1. **T-Tests → Independent Samples T-Test.**
2. **Variables (dependent):** `change`.   **Grouping Variable:** `GROUP`.
3. **Tests:** tick **Student**, **Welch**, **Mann-Whitney**.
4. **Assumption Checks:** tick **Normality** (Shapiro–Wilk) and
   **Equality of variances** (Levene's).
   - Normal both groups + Levene p ≥ .05 → **Student**.
   - Normal both groups + Levene p < .05 → **Welch**.
   - Either group non-normal → **Mann-Whitney**.
5. **Additional Statistics:** **Effect size** (Cohen's d), **Location parameter**,
   **Confidence interval**, **Descriptives**.
6. Cover the **3** tests with filters:

   | Test | Filter |
   |---|---|
   | All | *(none)* |
   | TD only | `PD_TYPE == "TD"` |
   | PIGD only | `PD_TYPE == "PIGD"` |

---

## Experiment C — Independent Samples T-Test (baseline on PRE)

Same as **B**, but set **dependent = `MOCA PRE`** (grouping still `GROUP`),
same Student/Welch/Mann-Whitney + Levene logic, same 3 filters → **3** tests.

## Experiment D — Independent Samples T-Test (subtype on `change`)

Same as **B**, but **Grouping Variable = `PD TYPE`**, dependent = `change`:

| Test | Filter |
|---|---|
| Experimental | `GROUP == "EXPERIMENTAL"` |
| Control | `GROUP == "CONTROL"` |
| All | *(none)* |

→ **3** tests.

---

## Holm correction in JASP

JASP's **classical t-test** module does **not** Holm-correct across separate
analyses — it only reports per-test (uncorrected) p-values. Two options to match
`MOCA_ANALYSIS.md`:

- **Manual:** collect all 15 p-values and apply the Holm formula above (a quick
  spreadsheet or the `p.adjust(p, "holm")` one-liner in JASP's R column editor).
- **Built-in (preferred, confirmatory):** run the mixed ANOVA below — its
  **post-hoc** tab offers **Holm** correction directly.

---

## Recommended confirmatory analysis — 2 × 2 × 2 Mixed ANOVA

This models all three factors and their interactions in one test (the t-tests
can't test interactions like group × time).

1. **ANOVA → Repeated Measures ANOVA.**
2. **Repeated Measures Factors:** create a factor **`Time`** with 2 levels,
   rename them `pre` / `post`.
3. **Repeated Measures Cells:** assign **`MOCA PRE` → pre**, **`MOCA POST` → post**.
4. **Between Subject Factors:** add **`GROUP`** and **`PD TYPE`**.
   (JASP auto-adds every interaction of these with `Time`.)
5. **Assumption Checks:** **Homogeneity tests** (Levene); sphericity is trivial
   with only 2 within-levels.
6. **Additional Options:** **Effect size → η² / partial η²**; **Descriptives**.
7. **Post Hoc Tests:** move factors across, set **Correction → Holm**.
8. Read the **`Time`** (did scores change), **`Time × GROUP`** (treatment effect
   — the key interaction), and **`Time × GROUP × PD TYPE`** (does subtype
   moderate the effect) rows.

---

## Sources (JASP docs)

- [Paired t-test & Wilcoxon signed-ranks — help4jasp (Sheffield)](https://sheffield.pressbooks.pub/help4jasp/chapter/paired-t-test-and-wilcoxon-signed-ranks/)
- [Running & interpreting a Paired Samples t-test in JASP (UTC)](https://utc.pressbooks.pub/step-by-step-JASP-guides/chapter/running-and-interpreting-a-paired-samples-t-test-in-jasp/)
- [Independent t-test & Mann-Whitney U — help4jasp (Sheffield)](https://sheffield.pressbooks.pub/help4jasp/chapter/independent-t-test/)
- [How to conduct a classical independent-sample t-test in JASP (jasp-stats.org)](https://jasp-stats.org/2018/04/18/how-to-conduct-a-classical-independent-sample-t-test-in-jasp-and-interpret-the-results/)
- [T-Tests chapter — JASP Verification Project](https://jasp-stats.github.io/jasp-verification-project/t-tests.html)
- [Statistical Analysis in JASP — A Guide for Students (2025 PDF)](https://jasp-stats.org/wp-content/uploads/2025/07/Statistical-Analysis-in-JASP-A-guide-for-students-2025.pdf)
- [Mixed / Repeated-Measures ANOVA setup discussion (cogsci forum)](https://forum.cogsci.nl/discussion/10032/how-to-perform-a-2x2x2-mixed-anova-analysis)
