# xsdmMle Code Audit Guide & Success Metrics

This document translates the review of **xsdmMle** (sections **2, 3, 4**) into an actionable checklist for a GitHub Copilot agent (or a manual audit).  
Use it to verify which issues have been fixed after your recent code push. Each item includes a recommended verification method and a scoring weight for calculating a **success metric** (0–100%).

---

## Success Metric Formula

- **Potential Bugs (Section 2)** – 50% of total score (each bug equally weighted)  
- **Code Quality & Maintainability (Section 3)** – 40% of total score  
- **Data Organization (Section 4)** – 10% of total score  

For each sub‑item:  
- **2 points** = fully fixed (or explicitly justified as not applicable)  
- **1 point** = partially improved, but residual risk remains  
- **0 points** = not addressed / still present  

**Total score** = (sum of points / max possible points) × 100%  
Target: ≥ 90% for production readiness.

---

## 2. Potential Bugs (weight: 50%)

| # | Issue | Verification (how Copilot / you can check) | Status (0/1/2) |
|---|-------|---------------------------------------------|----------------|
| 2.1 | `R/expit.R` – numerically unstable formula. | Check that the function uses the branch `ifelse(x >= 0, 1/(1+exp(-x)), exp(x)/(1+exp(x)))` and **no longer** has the line `out[x > 100] <- 1`. | ☐ |
| 2.2 | `src/like_ltsg.cpp` – missing dimension validation `q * r == ncol_env_m`. | Look for a `stop()` condition after line ~86 that compares `q * r` with `env_m.ncol()`. | ☐ |
| 2.3 | `src/like_ltsg.cpp` – column‑major assumption undocumented. | Verify that a comment (e.g., `// env_m is column‑major: time varies fastest`) is present before the reshape loop (line ~93). Also check the R wrapper for a matching assertion. | ☐ |
| 2.4 | `R/logit.R` – exported unnecessarily. | Confirm that `logit` is **not** listed in `NAMESPACE` (no `@export` in Roxygen header) or that it has been renamed to `.logit` / made internal. | ☐ |
| 2.5 | `R/like_neg_ltsgr_r.R` – exported with `:::` in example. | Check that either the function is properly exported (has `@export`) and the example no longer uses `:::`, **or** it is marked `@keywords internal` and the example is removed. | ☐ |

**Subtotal (max 10 points):** ___ / 10 → ___%

---

## 3. Code Quality & Maintainability (weight: 40%)

| # | Issue | Verification (how Copilot / you can check) | Status (0/1/2) |
|---|-------|---------------------------------------------|----------------|
| 3.1 | Dead code in `loglik_math.R` & `loglik_bio.R` (commented blocks, “# remove” comments). | Search for `# remove` and large `/* ... */` or `#`‑commented code blocks. They should be deleted (git history preserves them). | ☐ |
| 3.2 | `loglik_math.R` line 184 – `ifelse` for scalar branching. | Look for the final return statement; it should use `if (!negative) res else -res`, not `ifelse()`. | ☐ |
| 3.3 | `log_prob_detect.R` line 58 – unsafe thread reset. | Verify that the function saves the old thread setting with `old <- RcppParallel::defaultNumThreads()` and restores it with `on.exit()`. | ☐ |
| 3.4 | `math_to_bio.R` line 28 – fragile regex for `mu`. | The pattern should be anchored: e.g., `^mu[0-9]+$` instead of just `"mu"`. Check that `grep()` uses `pattern = "^mu[0-9]+$"`. | ☐ |
| 3.5 | `interpret_parameters.R` – uses `=` instead of `<-` for assignment. | Inconsistent style – either change to `<-` or accept as is (low severity). For 2 points, entire file should follow package convention. | ☐ |
| 3.6 | Typo in dataset name `example_1_occurrence_vector`. | Check if the dataset has been renamed to `example_1_occurrence_vector` (double ‘c’) and all documentation/examples updated. Backward‑compatible alias may exist. | ☐ |
| 3.7 | `loglik_bio.R` line 140 – boolean comparison `== TRUE`. | Should be `if (return_prob)` without `== TRUE`. | ☐ |
| 3.8 | `log_prob_detect.R` – duplicate `@param o_mat`. | Roxygen header should contain only **one** `@param o_mat`. Run `devtools::document()` and check for warnings. | ☐ |
| 3.9 | Stale file `R/loglik.math.old.R`. | File must be deleted from the repository. | ☐ |
| 3.10 | DESCRIPTION – excessive hard imports. | Move heavy packages (`terra`, `pomp`, `furrr`, etc.) to `Suggests:` with graceful fallback using `requireNamespace()`. Verify that `Imports:` contains only essential packages. | ☐ |

**Subtotal (max 20 points):** ___ / 20 → ___%

---

## 4. Data Organisation (weight: 10%)

| # | Issue | Verification (how Copilot / you can check) | Status (0/1/2) |
|---|-------|---------------------------------------------|----------------|
| 4.1 | Fragmented example datasets (many `example1_*` objects). | Check that a single list object (e.g., `example1`) exists with fields `$env`, `$occ`, `$true_params`, etc. The top‑level namespace should no longer be cluttered with many separate datasets. | ☐ |
| 4.2 | Environmental array dimension inconsistency. | Look for a shared validation helper (e.g., `check_env_array()`) that enforces `n_loc × n_time × p` and throws an informative error. The documentation should be consistent across all functions that accept `env_data`. | ☐ |

**Subtotal (max 4 points):** ___ / 4 → ___%

---

## Overall Success Score

| Section | Points Earned | Max Points | Weighted Contribution |
|---------|---------------|------------|------------------------|
| 2. Potential Bugs | ___ | 10 | (___/10) × 50 = ___ |
| 3. Code Quality | ___ | 20 | (___/20) × 40 = ___ |
| 4. Data Organisation | ___ | 4  | (___/4)  × 10 = ___ |
| **TOTAL** | **___ / 34** | **34** | **___ / 100** |

**Final score:** ___%  

- **≥ 90%** – Ready for release / next review.  
- **70–89%** – Good progress, but some medium‑priority issues remain.  
- **< 70%** – Major issues still open; re‑audit after another fix cycle.

---

## Instructions for GitHub Copilot Agent

1. **Clone the latest repository** and checkout the branch where changes were pushed.  
2. **Run the verification steps** listed in the “Verification” column for each item.  
   - Use `grep`, `rg`, or direct file inspection.  
   - For R‑specific checks, run `devtools::check()` and `R CMD check`.  
3. **Fill the Status column** (0/1/2) based on what you find.  
4. **Calculate the final score** using the formula above.  
5. **Output a summary** listing which items are still incomplete, along with line numbers and suggested fixes.

This guide can be reused after every major code push to track progress toward a production‑ready, maintainable xsdmMle package.
