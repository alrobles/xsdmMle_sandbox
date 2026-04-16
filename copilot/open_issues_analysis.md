# 📋 Open Issues Analysis — `alrobles/xsdmMle`

**Generated:** 2026-04-14 18:35:26  
**Total open issues:** 7  
**All filed by:** @reumandc (collaborator/supervisor)  
**Assigned to:** @alrobles (Angel)

---

## Issue-by-Issue Deep Analysis

---

### Issue #44 — [interpret_parameters function enhance](https://github.com/alrobles/xsdmMle/issues/44)

**Filed:** ~4 days ago | **Comments:** 0 | **Status:** 🔴 Not started | **Estimated completion:** 0%

#### What the issue literally says

The collaborator describes a "parabola analogy" about scaling — if you plot a curve from −h to h and rescale the Y axis, it looks the same as plotting from −g to g with its own rescaling. Then proposes using the 1st and 99th quantiles of real environmental data to auto-determine plot limits, and generating two plots (presences vs. non-detections).

#### Deep interpretation

This is a **UX/scientific visualization problem**. The current `interpret_parameters()` function requires the user to manually supply `plot_lims` — offset ranges around the estimated `mu`. The collaborator discovered that no matter what limits you pick, the normalized plot looks the same (because it auto-scales the Y axis), making it **misleading**.

The real ask is threefold:

1. **Remove user-specified plot limits** and instead derive them automatically from quantiles of real environmental data (1st & 99th percentile).
2. **Add two new arguments**: the environmental data array (`env_dat`) and an occurrence vector (`occ`).
3. **Produce two side-by-side plots**: one overlaying presence data points on the growth-environment curve, the other overlaying non-detection data points.

#### Current state of the code

The current `interpret_parameters()` in `R/interpret_parameters.R` still takes `plot_lims` as a manual input. No environmental data or occurrence arguments exist.

#### What needs to be done

- [ ] Add `env_dat` (3D environmental array) and `occ` (occurrence vector) as new arguments
- [ ] Compute plot limits from 1st and 99th quantiles of the environmental data
- [ ] Remove or deprecate the manual `plot_lims` argument
- [ ] Generate **two** plots: one with presence environmental values overlaid, one with non-detection values overlaid
- [ ] Both plots should share the same color contour scale

---

### Issue #41 — [Docs unclear and maybe also the actual function (`log1pexp`)](https://github.com/alrobles/xsdmMle/issues/41)

**Filed:** ~5 days ago | **Comments:** 0 | **Status:** 🟡 Partially addressed | **Estimated completion:** ~40%

#### What the issue literally says

The documentation mentions computing **both** `log(1−exp(−a))` **and** `log(1+exp(x))`, but the function only takes argument `x`. The collaborator can't tell which quantity it actually computes.

#### Deep interpretation

The documentation was **copy-pasted** from the sister function `log1mexp` and never properly edited. The collaborator is asking Angel to:

1. **Audit all call sites** — find everywhere `log1pexp()` is used and determine what the callers expect.
2. **Verify correctness** — test that the function returns what callers need.
3. **Fix the documentation** to be unambiguous.

#### Current state of the code

The roxygen header in `R/log1pexp.R` now has a clearer title and `@return` section, but **it still references `log(1−exp(−a))` on lines 2-3 and 16-17**, which is `log1mexp`'s job, not this function's. The code itself is correct — it is the classic numerically-stable **softplus function** `log(1+exp(x))`.

#### What needs to be done

- [ ] Remove all references to `log(1−exp(−a))` from `log1pexp.R` documentation
- [ ] Title should clearly state: "Compute log(1 + exp(x)) accurately"
- [ ] Audit and document all call sites (where `log1pexp` is called in the package)
- [ ] Add or confirm unit tests verifying the function returns `log(1+exp(x))`

---

### Issue #40 — [documentation unclear and possibly function itself (`log1mexp`)](https://github.com/alrobles/xsdmMle/issues/40)

**Filed:** ~5 days ago | **Comments:** 0 | **Status:** 🟡 Partially addressed | **Estimated completion:** ~50%

#### What the issue literally says

Identical concern as #41, but for `log1mexp.R`. The docs mention both `log(1−exp(−a))` and `log(1+exp(x))`.

#### Deep interpretation

Same root cause as #41: the roxygen header says "computes `log(1−exp(−a))` **or** `log(1+exp(x))`" when `log1mexp` **only computes `log(1−exp(−a))`**. The collaborator wants the same 3-step audit: find all callers, verify correctness, fix docs.

#### Current state of the code

The code itself is correct — lines 61-62 of `R/log1mexp.R` correctly implement the two-branch numerical approach for `log(1−exp(−a))`. But **the documentation title on lines 1-3 still says "computes `log(1−exp(−a))` or `log(1+exp(x))`"** — the `log(1+exp(x))` part is wrong for this function.

#### What needs to be done

- [ ] Remove all references to `log(1+exp(x))` from `log1mexp.R` documentation
- [ ] Title should clearly state: "Compute log(1 − exp(−a)) accurately"
- [ ] Audit and document all call sites (where `log1mexp` is called in the package)
- [ ] Add or confirm unit tests verifying the function returns `log(1−exp(−a))`

> **Note:** Issues #40 and #41 share the same root cause and could be fixed in a single PR.

---

### Issue #37 — [Unsuitable quant_vec argument to get_range_df](https://github.com/alrobles/xsdmMle/issues/37)

**Filed:** ~60 days ago | **Comments:** 0 | **Status:** 🔴 Not started | **Estimated completion:** 0%

#### What the issue literally says

`quant_vec` only truly represents quantiles for the `mu` parameters. For other parameters (`sigltil`, `sigrtil`, `pd`, `ctil`, `o_par`), it controls the width of the search range in an "opaque manner that really does not relate to quantiles." Also, there's no reason to let the user control the center of the range. A single "breadth of search" scalar (1 = default, >1 = wider, <1 = narrower) would be better.

#### Deep interpretation

This is a **design/API refactoring request**. The collaborator finds the current interface misleading because:

- The parameter name `quant_vec` implies quantiles, but for most parameters the mapping is indirect (e.g., for `sigltil` the range is `log(h2/fact, h2, fact*h2)` where `fact = (quant_vec[3]-quant_vec[1])/0.4` — purely a heuristic).
- A simpler API with a single `breadth` multiplier would be more intuitive and less error-prone.
- The user should not need to control the center of the range — only the width.

#### Current state of the code

The current `get_range_df()` in `R/get_range_df.R` still takes `quant_vec` as a 3-element vector. Input validation was improved (strictly between 0 and 1, strictly increasing), but the fundamental design problem remains.

#### What needs to be done

- [ ] Replace `quant_vec` with a single `breadth` scalar parameter (default = 1)
- [ ] When `breadth > 1`, produce wider ranges for all parameters; when `breadth < 1`, narrower
- [ ] Internally derive the center of each range automatically (not user-controlled)
- [ ] Update all call sites that pass `quant_vec`
- [ ] Update documentation and tests
- [ ] Consider backward-compatibility strategy (deprecation warning?)

> **⚠️ This is the most architecturally significant open issue** — it requires an API redesign that may break backward compatibility.

---

### Issue #35 — [Angel to consider adding some more tests here](https://github.com/alrobles/xsdmMle/issues/35)

**Filed:** Feb 9, 2026 | **Comments:** 0 | **Status:** 🔴 Not started | **Estimated completion:** 0%

#### What the issue literally says

Points to `tests/testthat/test-distance_between_params.R` line 46.

#### Deep interpretation

The collaborator is asking for **expanded test coverage** for `distance_between_params()`. The current test file has only one scenario: two 2×2 rotation matrices with slightly different angles, plus one test varying `mu`/`ctil`/`pd`. The comment at line 45 still reads `# ANGEL to consider adding some more tests`.

#### What needs to be done

- [ ] Add tests with **higher-dimensional** parameter sets (3+ environmental variables)
- [ ] Add tests with **different `sigltil`/`sigrtil`** values between p1 and p2
- [ ] Add tests verifying the **equivalence class** logic works correctly (sign flips, permutations)
- [ ] Add edge cases: identical parameters → distance 0, very large parameters
- [ ] Test `GiveClosestRep = TRUE` returns the correct closest representative

---

### Issue #34 — [Some comments in the code indicating what Angel needs to do here, please](https://github.com/alrobles/xsdmMle/issues/34)

**Filed:** Feb 9, 2026 | **Comments:** 0 | **Status:** 🟡 Partially addressed | **Estimated completion:** ~60%

#### What the issue literally says

Points to `R/permutations.R` line 5.

#### Deep interpretation

The collaborator wants **inline code comments** explaining what still needs to be done in `permutations.R`. This function is adapted from `gtools::permutations`. The likely concerns are:

- Is there proper **attribution/licensing** (the `@note` at line 33 mentions checking GPL-2 compatibility)?
- Should this be replaced with a dependency on `gtools` instead of maintaining a copy?
- Are there remaining TODO items?

#### Current state of the code

The documentation has been substantially improved (full roxygen with `@aliases`, `@references`, `@note`), but there are **no inline TODO/FIXME comments** explaining outstanding work. If the function is now considered complete, the issue could potentially be closed after confirmation.

#### What needs to be done

- [ ] Add inline comments marking any remaining TODO items
- [ ] Verify GPL-2 licensing compatibility and document it
- [ ] Decide: keep the copy or depend on `gtools`?
- [ ] If no work remains, confirm with @reumandc and close

---

### Issue #33 — [Angel to fill in some examples, please](https://github.com/alrobles/xsdmMle/issues/33)

**Filed:** Feb 9, 2026 | **Comments:** 0 | **Status:** 🔴 Not started | **Estimated completion:** 0%

#### What the issue literally says

Points to `R/distance_between_params.R` line 21.

#### Deep interpretation

The collaborator wants **`@examples`** in the roxygen documentation for `distance_between_params()`. Currently, the function has no `@examples` section at all. The function is marked `@keywords internal` (not exported), so examples won't appear in public docs — but they are still useful for developers and for `R CMD check`.

#### What needs to be done

- [ ] Add a `@examples` section showing how to construct two parameter lists
- [ ] Show a basic call with `GiveClosestRep = FALSE` and `TRUE`
- [ ] Wrap in `\dontrun{}` or `\donttest{}` if the function is internal-only

---

## 📊 Summary Table

| # | Title | Core Request | Status | % Done | Effort |
|---|-------|-------------|--------|--------|--------|
| **#44** | interpret_parameters enhance | Auto-derive plot limits from env data; dual plots | 🔴 Not started | 0% | 🔺 High |
| **#41** | log1pexp docs unclear | Audit callers, verify correctness, fix docs | 🟡 Partial | ~40% | 🔸 Medium |
| **#40** | log1mexp docs unclear | Same as #41 for sister function | 🟡 Partial | ~50% | 🔸 Medium |
| **#37** | Unsuitable quant_vec in get_range_df | Replace with single breadth scalar | 🔴 Not started | 0% | 🔺 High |
| **#35** | More tests for distance_between_params | Expand test coverage | 🔴 Not started | 0% | 🔹 Low |
| **#33** | Examples for distance_between_params | Add `@examples` to roxygen | 🔴 Not started | 0% | 🔹 Low |
| **#34** | Comments in permutations.R | Add TODO/explanatory comments | 🟡 Partial | ~60% | 🔹 Low |

---

## 🔑 Key Observations

1. **Most issues come from @reumandc** — this appears to be a supervisor/PI reviewing Angel's R package for species distribution modeling (xSDM with MLE). The communication style is direct with specific action items.

2. **A wave of recent PRs (merged ~3-4 days ago)** resolved many other issues (#22–#32, #36, #38, #39, #47) through Copilot-assisted PRs, but these 7 open issues were not touched.

3. **Issues #40 and #41 are nearly identical** and could be fixed in a single PR — the root problem is the shared roxygen header that mentions both functions' formulas in each file.

4. **Issue #37 is the most architecturally significant** — it requests an API redesign that would break backward compatibility of `get_range_df()`.

5. **Issue #44 is the most feature-rich request** — it requires new function arguments, data-driven plot limits, and dual-plot output. This is the highest-effort item.

6. **Issues #33 and #35 are low-hanging fruit** — adding examples and tests are straightforward tasks that could be knocked out quickly.

## 📌 Recommended Priority Order

1. **#33 + #35** (Low effort) — Add examples and tests; quick wins to close two issues.
2. **#40 + #41** (Medium effort) — Fix both doc files in one PR; nearly done already.
3. **#34** (Low effort) — Confirm with @reumandc if the permutations.R work is complete.
4. **#37** (High effort) — API redesign of `get_range_df`; needs discussion before implementation.
5. **#44** (High effort) — Major enhancement to `interpret_parameters`; most complex task.
