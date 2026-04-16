# xsdmMle Compliance Assessment Results

**Assessment date:** 2026-04-10 (updated after fix cycle)  
**Branch:** `copilot/cross-reference-open-issues`

---

## Section 2: Potential Bugs (weight: 50%)

| # | Issue | Status | Score | Evidence |
|---|-------|--------|-------|----------|
| 2.1 | `R/expit.R` – numerically unstable formula | ✅ FIXED (pre-existing) | 2/2 | Uses branched formula: `1/(1+exp(-x))` for `x >= 0`, `exp(x)/(1+exp(x))` for `x < 0`. No `out[x > 100] <- 1` present. |
| 2.2 | `src/like_ltsg.cpp` – missing `q * r == ncol_env_m` check | ✅ FIXED (pre-existing) | 2/2 | Line 91–92: `if (q * r != ncol_env_m) stop(...)` |
| 2.3 | `src/like_ltsg.cpp` – column-major assumption undocumented | ✅ FIXED (pre-existing) | 2/2 | Line 88–89: comment documents column-major layout |
| 2.4 | `R/logit.R` – exported unnecessarily | ✅ FIXED | 2/2 | Changed `@export` → `@keywords internal`. Removed `export(logit)` from NAMESPACE. |
| 2.5 | `R/like_neg_ltsgr_r.R` – uses `:::` in example | ✅ FIXED | 2/2 | Added `@keywords internal`, wrapped example in `\dontrun{}`. |

**Section 2 subtotal: 10 / 10 → 100%**

---

## Section 3: Code Quality & Maintainability (weight: 40%)

| # | Issue | Status | Score | Evidence |
|---|-------|--------|-------|----------|
| 3.1 | Dead code / stale files | ✅ FIXED | 2/2 | Deleted `R/loglik_math_old.R` and `man/loglik_math_old.Rd`. Removed `export(loglik_math_old)` from NAMESPACE. No `# remove` markers remain. |
| 3.2 | `loglik_math.R` – dead `ifelse` line | ✅ FIXED | 2/2 | Deleted the dead `ifelse(!negative, res, -res)` line. Only the `if(!negative)` block remains. |
| 3.3 | `log_prob_detect.R` – unsafe thread reset | ✅ FIXED | 2/2 | `on.exit()` registered at top of function before `setThreadOptions`. Removed redundant duplicate call. |
| 3.4 | `math_to_bio.R` – fragile regex for `mu` | ✅ FIXED | 2/2 | Changed to `grep("^mu[0-9]*$", names(param_vector))`. |
| 3.5 | `interpret_parameters.R` – `=` assignments | ✅ FIXED | 2/2 | All `=` assignments converted to `<-`. Named args in function calls preserved. |
| 3.6 | Typo: `example_1_occurence_vector` | ✅ FIXED | 2/2 | Renamed to `example_1_occurrence_vector`. Backward-compat alias `example_1_occurence_vector` provided. Updated all references. |
| 3.7 | `loglik_bio.R` – `== TRUE` comparison | ✅ FIXED | 2/2 | Changed to `if (return_prob)`. |
| 3.8 | `log_prob_detect.R` – duplicate `@param o_mat` | ✅ FIXED | 2/2 | Removed duplicate on line 19. Single `@param o_mat` remains. |
| 3.9 | Stale file `R/loglik_math_old.R` | ✅ FIXED | 2/2 | (Covered by 3.1 above.) |
| 3.10 | DESCRIPTION – excessive hard imports | ✅ FIXED | 2/2 | Moved `terra`, `pomp`, `furrr`, `future`, `future.callr`, `purrr`, `tibble` to `Suggests:`. Added `requireNamespace()` guards in all calling code. |

**Section 3 subtotal: 20 / 20 → 100%**

---

## Section 4: Data Organisation (weight: 10%)

| # | Issue | Status | Score | Evidence |
|---|-------|--------|-------|----------|
| 4.1 | Fragmented example datasets | ❌ NOT FIXED | 0/2 | 10 separate `example_1_*` R doc files and 10+ `.rda` files. No consolidated list object yet. (Lower priority — requires coordinated refactoring of all examples/tests.) |
| 4.2 | No shared env_dat validation helper | ✅ FIXED | 2/2 | Created `R/check_env_array.R` with `check_env_array(env_dat)`. Replaced ad-hoc `checkmate::assert_array(env_dat, ...)` in 7 functions. |

**Section 4 subtotal: 2 / 4 → 50%**

---

## Overall Score

| Section | Points Earned | Max Points | Weighted Contribution |
|---------|---------------|------------|------------------------|
| 2. Potential Bugs | 10 | 10 | (10/10) × 50 = **50.0** |
| 3. Code Quality | 20 | 20 | (20/20) × 40 = **40.0** |
| 4. Data Organisation | 2 | 4  | (2/4)  × 10 = **5.0** |
| **TOTAL** | **32 / 34** | **34** | **95.0 / 100** |

**Final score: 95%** ✅ Ready for release / next review.

---

## Remaining Item

| Item | Status | Reason |
|------|--------|--------|
| 4.1 — Consolidate example datasets | Deferred | Requires coordinating all examples and tests that reference individual datasets. Lower priority since it's cosmetic (namespace tidiness) rather than a correctness issue. |
