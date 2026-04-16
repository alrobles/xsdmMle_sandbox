# xsdmMle Compliance Audit Report

**Repository:** `alrobles/xsdmMle` | **Audited:** April 9, 2026  
**Scoring guide:** `copilot/compliance_scoring.md`

---

## Section 2: Potential Bugs (weight: 50%, max 10 pts)

### 2.1 — `R/expit.R`: Numerically unstable formula — ✅ SCORE: 2/2

The function now uses the correct numerically stable branching (lines 17–20):

```r
idx_pos <- x >= 0
idx_neg <- x < 0
out[idx_pos] <- 1 / (1 + exp(-x[idx_pos]))
out[idx_neg] <- exp(x[idx_neg]) / (1 + exp(x[idx_neg]))
```

The dangerous line `out[x > 100] <- 1` is absent. **Fully fixed.**

---

### 2.2 — `src/like_ltsg.cpp`: Missing dimension validation — ✅ SCORE: 2/2

The required `stop()` guard is present at lines 91–92:

```cpp
if (q * r != ncol_env_m)
  stop("q * r must equal env_m.ncol().");
```

**Fully fixed.**

---

### 2.3 — `src/like_ltsg.cpp`: Column-major assumption undocumented — ⚠️ SCORE: 1/2

The C++ comment is present (lines 88–89):

```cpp
// Assumes env_m is column-major with time varying fastest:
// column j corresponds to (location, time) via idx = j*q + i
```

However, the R wrapper `R/like_ltsg.R` contains only a documentation stub with no runtime assertion matching the column-major layout requirement.

**Partially fixed.** C++ comment present; R wrapper still lacks assertion.

**Suggested fix:** Add an assertion in `R/like_ltsg.R` (or via the calling functions) that `q * r == ncol(env_m)` and document the column-major convention.

---

### 2.4 — `R/logit.R`: Exported unnecessarily — ❌ SCORE: 0/2

`logit` is still exported. The Roxygen header (`R/logit.R` line 7) contains `#' @export`, and `NAMESPACE` line 20 has `export(logit)`. The function has not been renamed to `.logit` or marked internal.

**Not fixed.**

**Suggested fix:** Remove `#' @export` from `R/logit.R`, add `#' @keywords internal`, rename to `.logit` if appropriate, then regenerate `NAMESPACE`.

---

### 2.5 — `R/like_neg_ltsgr_r.R`: Exported with `:::` in example — ⚠️ SCORE: 1/2

The function is not listed in `NAMESPACE` (no `@export`), which is good. However the example at lines 32–34 still uses the triple-colon operator and the file is missing `@keywords internal`:

```r
#' if (requireNamespace("xsdmMle", quietly = TRUE)) {
#'   xsdmMle:::like_neg_ltsgr_r(example_1_env_array, mu, sigltil, sigrtil, o_mat)
#' }
```

**Partially fixed.** Not exported, but `:::` usage remains and `@keywords internal` is absent.

**Suggested fix:** Add `#' @keywords internal` and remove the `@examples` block entirely.

---

**Section 2 Subtotal: 6 / 10 → 60%**

---

## Section 3: Code Quality & Maintainability (weight: 40%, max 20 pts)

### 3.1 — Dead code in `loglik_math.R` & `loglik_bio.R` — ⚠️ SCORE: 1/2

No `# remove` comments were found. However, `R/loglik_math.R` lines 163–171 contain a dead `ifelse` call whose return value is immediately discarded:

```r
ifelse(!negative, res, -res)   # ← DEAD CODE: return value discarded
if(!negative) {
  res
} else {
  -res
}
```

**Partially fixed.** No commented blocks remain, but an orphaned dead expression persists on line 166.

**Suggested fix:** Delete line 166 (`ifelse(!negative, res, -res)`).

---

### 3.2 — `loglik_math.R`: `ifelse` for scalar branching — ⚠️ SCORE: 1/2

Directly related to 3.1. The actual return value comes from the correct `if/else` block (lines 167–171), so behavior is now correct. However the dead `ifelse(!negative, res, -res)` on line 166 still exists.

**Partially fixed.** Behavior correct; dead `ifelse` call remains.

---

### 3.3 — `log_prob_detect.R`: Unsafe thread reset — ⚠️ SCORE: 1/2

The file attempts save-and-restore, but the sequence is wrong:

```r
RcppParallel::setThreadOptions(numThreads = num_threads)  # line 45: already changed!
h <- like_neg_ltsgr_cpp(...)                              # lines 47–53
logpdetect <- log(pd) - log1pexp(ctil + h)               # line 57
old <- RcppParallel::defaultNumThreads()                  # line 59: captures CURRENT (already changed) value
on.exit(RcppParallel::setThreadOptions(numThreads = old), add = TRUE)
RcppParallel::setThreadOptions(numThreads = num_threads)  # line 61: redundant
```

`old` is captured **after** the first `setThreadOptions` call, so it stores `num_threads` rather than the caller's original thread count. The `on.exit` restores to `num_threads`—which is not a real restoration.

**Partially fixed.** Pattern is attempted but the critical capture happens too late.

**Suggested fix:**

```r
log_prob_detect <- function(..., num_threads = RcppParallel::defaultNumThreads()) {
  old <- RcppParallel::defaultNumThreads()  # capture BEFORE changing
  on.exit(RcppParallel::setThreadOptions(numThreads = old), add = TRUE)
  RcppParallel::setThreadOptions(numThreads = num_threads)
  ...
}
```

---

### 3.4 — `math_to_bio.R`: Fragile regex for `mu` — ❌ SCORE: 0/2

Line 28 in `R/math_to_bio.R` uses an unanchored pattern:

```r
mu = param_vector[grep("mu", names(param_vector))] |> as.numeric(),
```

The pattern `"mu"` matches any parameter name containing the substring "mu" — including hypothetical names like `"sigltilmu"` or `"o_mu_par"`.

**Not fixed.**

**Suggested fix:** Change to `grep("^mu[0-9]+$", names(param_vector))`.

---

### 3.5 — `interpret_parameters.R`: Uses `=` instead of `<-` — ❌ SCORE: 0/2

The entire file uses `=` for assignment, inconsistent with R package convention (`<-`). Examples:

```r
interpret_parameters = function(param_list, plot_indices, plot_lims, ...)  # line 50
p = length(param_list$mu)                                                   # line 62
len=500                                                                      # line 104
```

**Not fixed.**

**Suggested fix:** Replace all `=` assignment operators in the file body with `<-`. (Default argument `=` in function signatures is correct and should remain.)

---

### 3.6 — Typo in dataset name `example_1_occurence_vector` — ❌ SCORE: 0/2

The dataset is named `example_1_occurence_vector` (missing the second `r` in "occurrence"). The misspelling propagates across:

- `R/example_1_occurence_vector.R` — file name and internal string (lines 2–5)
- `data/example_1_occurence_vector.rda`
- `R/loglik_math.R` line 96, `R/loglik_bio.R` line 43, `R/loglik_math_old.R` line 20, `R/profile_likelihood.R`, `R/start_parms.R`

No backward-compatible alias exists.

**Not fixed.**

**Suggested fix:** Rename the `.rda` and `.R` files and all usages to `example_1_occurrence_vector`. Provide a deprecated alias for backward compatibility.

---

### 3.7 — `loglik_bio.R` line 144: Boolean comparison `== TRUE` — ❌ SCORE: 0/2

```r
if (return_prob == TRUE) {    # R/loglik_bio.R, line 144
  res <- exp(res)
}
```

`== TRUE` is redundant for a logical argument and breaks when `return_prob` is `NA`.

**Not fixed.**

**Suggested fix:** Change to `if (return_prob) {`.

---

### 3.8 — `log_prob_detect.R`: Duplicate `@param o_mat` — ❌ SCORE: 0/2

The Roxygen header in `R/log_prob_detect.R` contains two `@param o_mat` entries:

```r
#' @param o_mat An orthogonal matrix, dimensions \code{p} by \code{p}.  # line 15
...
#' @param o_mat An orthogonal matrix, dimensions \code{p} by \code{p}.  # line 19 — DUPLICATE
```

Running `devtools::document()` emits a warning about this duplicate.

**Not fixed.**

**Suggested fix:** Remove the duplicate entry (line 19).

---

### 3.9 — Stale file `R/loglik_math_old.R` — ❌ SCORE: 0/2

`R/loglik_math_old.R` still exists, is exported (`NAMESPACE` line 23: `export(loglik_math_old)`), and has full Roxygen documentation. This function is superseded by the refactored `loglik_math`.

Note: The compliance guide refers to `R/loglik.math.old.R` (dot-separated); the actual file uses underscores — the same logical artifact.

**Not fixed.**

**Suggested fix:** Delete `R/loglik_math_old.R`, remove `export(loglik_math_old)` from `NAMESPACE`, and delete `man/loglik_math_old.Rd`. The test file `tests/testthat/test-comparing_loglik_math_old.R` already guards against this with `skip_if(!has_loglik_math_old(), ...)`.

---

### 3.10 — DESCRIPTION: Excessive hard imports — ❌ SCORE: 0/2

The following heavy packages are in `Imports:` (required at package load):

```
furrr, future, future.callr   # heavy parallelism frameworks
pomp                           # large model-fitting package
terra                          # large spatial package
```

**Not fixed.**

**Suggested fix:** Move `terra`, `pomp`, `furrr`, `future`, and `future.callr` to `Suggests:`. Add `requireNamespace()` guards in the functions that use them.

---

**Section 3 Subtotal: 3 / 20 → 15%**

---

## Section 4: Data Organization (weight: 10%, max 4 pts)

### 4.1 — Fragmented example datasets — ❌ SCORE: 0/2

The `data/` directory contains 10+ separate top-level datasets prefixed with `example_1_`:

```
example_1_bio01.rda, example_1_bio12.rda, example_1_env_array.rda,
example_1_occurence_vector.rda, example_1_occurrence_df.rda,
example_1_optim_param_list.rda, example_1_optim_param_vector.rda,
example_1_optim_param_vector_equivalent.rda,
example_1_param_list_example.rda, example_1_true_parameters_vector.rda
```

No consolidated list object (e.g. `example1`) with sub-fields like `$env`, `$occ`, `$true_params` exists.

**Not fixed.**

**Suggested fix:** Create a single named list:

```r
example1 <- list(
  env        = example_1_env_array,
  occ        = example_1_occurence_vector,
  true_params = example_1_true_parameters_vector,
  ...
)
```

Export it as a dataset, update all documentation and examples accordingly, and deprecate the individual objects.

---

### 4.2 — Environmental array dimension inconsistency — ❌ SCORE: 0/2

No shared validation helper (e.g. `check_env_array()`) exists in the package. Each function that accepts `env_dat` independently calls `checkmate::assert_array(env_dat, min.d = 3)` without enforcing the specific `n_loc × n_time × p` structure or providing an informative error. A search across the entire repository for `check_env_array` returns zero matches.

**Not fixed.**

**Suggested fix:**

```r
check_env_array <- function(env_dat, name = "env_dat") {
  checkmate::assert_array(env_dat, d = 3, any.missing = FALSE, .var.name = name)
  invisible(env_dat)
}
```

Then replace ad-hoc `checkmate::assert_array(env_dat, min.d = 3)` calls in `loglik_math.R`, `loglik_bio.R`, and `log_prob_detect.R` with `check_env_array(env_dat)`.

---

**Section 4 Subtotal: 0 / 4 → 0%**

---

## Overall Success Score

| Section | Points Earned | Max Points | Weighted Contribution |
|---------|---------------|------------|------------------------|
| 2. Potential Bugs | **6** | 10 | (6/10) × 50 = **30.0** |
| 3. Code Quality | **3** | 20 | (3/20) × 40 = **6.0** |
| 4. Data Organisation | **0** | 4 | (0/4) × 10 = **0.0** |
| **TOTAL** | **9 / 34** | 34 | **36.0 / 100** |

**Final Score: 36% — ❌ Major issues still open (threshold for production readiness: ≥ 90%)**

---

## Summary of Incomplete Items

### Critical (0 pts) — 10 items

| # | File(s) | Issue | Fix |
|---|---------|-------|-----|
| 2.4 | `R/logit.R` line 7; `NAMESPACE` line 20 | `logit` still exported | Remove `@export`; add `@keywords internal` |
| 3.4 | `R/math_to_bio.R` line 28 | `grep("mu", ...)` unanchored | Change to `grep("^mu[0-9]+$", ...)` |
| 3.5 | `R/interpret_parameters.R` lines 50, 62, 104… | `=` used for assignment | Replace with `<-` throughout |
| 3.6 | `R/example_1_occurence_vector.R`; `data/*.rda`; multiple callers | `occurence` typo | Rename to `occurrence` everywhere; add alias |
| 3.7 | `R/loglik_bio.R` line 144 | `if (return_prob == TRUE)` | Change to `if (return_prob)` |
| 3.8 | `R/log_prob_detect.R` lines 15, 19 | Duplicate `@param o_mat` | Remove one entry |
| 3.9 | `R/loglik_math_old.R`; `NAMESPACE` line 23 | Stale file still present and exported | Delete file; remove export |
| 3.10 | `DESCRIPTION` lines 25–33 | `terra`, `pomp`, `furrr`, `future`, `future.callr` in `Imports:` | Move to `Suggests:` |
| 4.1 | `data/` directory | 10+ fragmented `example_1_*` datasets | Consolidate into one list object |
| 4.2 | (missing) | No `check_env_array()` helper | Create shared validation function |

### Partial (1 pt) — 4 items

| # | File(s) | Residual Risk | Fix |
|---|---------|---------------|-----|
| 2.3 | `R/like_ltsg.R` | R wrapper lacks assertion for column-major / `q*r == ncol(env_m)` | Add runtime assertion in R wrapper |
| 2.5 | `R/like_neg_ltsgr_r.R` line 33 | `:::` in example; `@keywords internal` missing | Add tag, remove example |
| 3.1/3.2 | `R/loglik_math.R` line 166 | Dead `ifelse(!negative, res, -res)` call | Delete that line |
| 3.3 | `R/log_prob_detect.R` lines 45, 59–61 | `old` captured after `setThreadOptions` | Move `old <-` before line 45 |
