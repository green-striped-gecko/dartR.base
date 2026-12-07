# Review: gl.bayescan (dartR.popgen)

Covers the new wrapper `gl.bayescan` (`R/gl.bayescan.r`) and the
quadrature helpers it calls (`R/utils.bayescan.r`, copied unchanged from
`scripts/bayescan_fns.R` of the bayescan_ms project, MIT, written by Luis
Mijangos).

- Family mode: analysis
- Origin: new — contributed by Luis Mijangos (helpers); wrapper drafted in
  the review session at his request, modelled on `gl.run.bayescan`
- Date: 2026-12-07
- Reviewer: Claude (claude-opus-5-5), dartr-function-review v3.1.0
- Package commit: 5b57f46 (origin/dev) plus the two new files, uncommitted,
  on branch `add-gl.bayescan` (worktree `~/dartR.popgen/.worktrees/
  add-gl.bayescan`). The branch starts from `origin/dev` instead of a
  synced `dev_luis` (GIT2): `dev_luis` is 55 commits behind `origin/dev`
  and the main checkout has uncommitted changes.
- Datasets: platypus.gl (81 individuals, 1,000 loci, 3 populations; 641
  polymorphic); testset.gs (input check); allele counts simulated under the
  BayeScan model (5,000 loci, 2, 3, 10 and 30 populations, 40 to 1,000
  gene copies per population). Reference: BayeScan 2.3 (built from the
  `v2.3` tag, commit a87af07) run through `gl.run.bayescan` with its default
  chain on platypus.gl.
- Baseline: tests/testthat/test-gl.bayescan.R (5 tests, 27 expectations,
  snapshot captured pre-review on `platypus.gl[, 1:300]`; all pass)

**Standards: Needs work** — the wrapper follows the house anatomy
(FS2–FS10, DOC1, DOC7, VRB5, DAT6, PLT1–PLT3); the helper file breaks the
`utils.*` naming and the 80-column width, and the example takes 19 s.
**Spec: Needs work** — results agree with BayeScan 2.3 (mean difference in
posterior probability 0.003, max 0.012), but the beta fit takes 11.5 min
with 10 populations and does not finish with 30, and scoring uses 1.4 to
3.4 GB of memory.

## Findings

**F1 [HIGH, confidence: high] — the beta fit does not scale with the number
of populations (principle: the function must run at the scale it is offered
for; no catalogue rule covers performance)**
`R/utils.bayescan.r:175` — `bayescan_fit_beta()` maximises the marginal
likelihood with `optim()`'s default Nelder-Mead, which uses no gradient.
The number of evaluations grows with the number of populations, and each
evaluation costs more with more populations. Measured on 5,000 simulated
loci with 40 gene copies per population: 2 populations 4.2 s; 10
populations 693 s (converged); 30 populations 5.1 s per evaluation, so
Nelder-Mead's cap of 500 evaluations means at least 42 min and possibly no
convergence (the run was stopped by a 15-min timeout). The default
`n.fit = 20000` makes each evaluation about four times as long.
Failure scenario: a user with 10 populations and 20,000 polymorphic SNPs
waits about 45 min; with 30 populations, hours, and may get the "did not
converge" warning.
Proposed change: give the objective its analytic gradient (digamma terms
from the same quadrature nodes) and use a quasi-Newton optimiser (BFGS).
Develop and test it in `bayescan_ms/scripts/bayescan_fns.R` first, then
copy the file.

**F2 [MEDIUM, confidence: high] — scoring needs 1.4 to 3.4 GB of memory
(principle: memory use; DAT6 covers only file-backed densification)**
`R/utils.bayescan.r:84-131` — `bayescan_marginals()` processes 5,000 loci
per chunk and builds index matrices of size loci x 33 x 64 x 4 for each
population. Peak R memory measured with `gc()` for 5,000 loci: 1,432 MB
(3 populations, 82 gene copies), 1,911 MB (3 populations, 1,000 copies),
2,232 MB (30 populations, 82 copies), 3,415 MB (30 populations, 1,000
copies).
Failure scenario: on an 8 GB laptop with other objects loaded, a run on
many populations stops with "cannot allocate vector".
Proposed change: call the helpers with `chunk = 1000`. Measured: 682 MB
(3 populations) and 2,108 MB (30 populations, 1,000 copies), with the same
run time (2.9 s and 22.7 s). The remaining memory in the 30-population case
is the lgamma tables for all populations at once; reducing that is
deferred.

**F3 [MEDIUM, confidence: high] — the example is too slow for CRAN (DOC3)**
`R/gl.bayescan.r` (`@examples`) — `gl.bayescan(platypus.gl)` takes 19.2 s.
R CMD check reports examples over 5 s, and CRAN limits total check time.
Failure scenario: the CRAN submission gets a NOTE or is asked to shorten
the example.
Proposed change: run the example on `platypus.gl[, 1:100]` (2.5 s).

**F4 [MEDIUM, confidence: medium] — `fst.pop` reports point estimates with
no uncertainty (DOC5, proposed rule)**
`R/gl.bayescan.r` (`fst.pop`, `@return`) — beta is a single best value.
With two populations, the data determine the total differentiation between
them much better than how it splits between the two: on 5,000 simulated
loci with true beta (-3.5, -2.0), the estimate was off by 0.94 in one
population, while posterior probabilities of selection still agreed with
the corrected BayeScan sampler on the bayescan_ms benchmark (mean
difference 0.004). `gl.run.bayescan` reports 95% intervals, so users of
that function are used to reading them.
Failure scenario: a user compares per-population Fst from a two-population
run and reads a difference that the data do not support.
Proposed change: state in `@details` and `@return` that `fst.pop` holds
point estimates, and that with two populations their split between the
populations is poorly determined.

**F5 [LOW, confidence: high] — helper names do not follow `utils.*` (FS1)**
`R/utils.bayescan.r` — the nine helpers are named `gauss_hermite`,
`gauss_legendre01`, `bayescan_marginals`, `bayescan_posterior`, etc., and
two of them (`read_bayescan_input`, `write_bayescan_input`) are not used in
the package.
Failure scenario: a later file in dartR.popgen that defines a function with
one of these generic names (e.g. `gauss_hermite`) silently replaces it in
the namespace; the unused I/O functions ship without tests.
Proposed change: rename them `utils.bayescan.*` and drop the two I/O
functions. The file then differs from `bayescan_ms/scripts/bayescan_fns.R`
unless the same change is made there.

**F6 [LOW, confidence: high] — helper file exceeds 80 columns (STY1)**
`R/utils.bayescan.r` — 40 lines are wider than 80 characters, and several
lines hold more than one statement separated by `;`.
Failure scenario: diffs and reviews of the numerical core are harder to
read; no runtime effect.
Proposed change: reformat to 80 columns, one statement per line, no code
change. Same note on the bayescan_ms copy as F5.

**F7 [LOW, confidence: high] — the "loci not tested" warning is hidden at
verbose 1 (VRB4, proposed rule)**
`R/gl.bayescan.r` (monomorphic loci) — the message that loci get NA prints
only at `verbose >= 2`, as in `gl.run.bayescan`.
Failure scenario: a user running at `verbose = 1` gets NA rows without
being told why.
Proposed change: print it at `verbose >= 1`.

**F8 [INFO, confidence: high] — the helper tests are not in the package
(TST3, proposed rule)**
`tests/testthat/` — the 32 tests of the helpers (quadrature rules,
brute-force integral, q-value ties, beta recovery) live only in
`bayescan_ms/tests/test-bayescan-fns.R`.
Failure scenario: a later edit of `utils.bayescan.r` in the package breaks
the integrals and no package test fails.
Proposed change: port them to `tests/testthat/test-utils.bayescan.R`
(remove the `source()` line; `skip_on_cran()` on the slow ones).

**F9 [LOW, confidence: high] — addendum, found while applying change 1:
the lgamma tables lose precision for very large theta (principle:
numerical accuracy)**
`R/utils.bayescan.r` (`utils.bayescan.tables`) — the terms
lgamma(c + x) - lgamma(x) cancel catastrophically when x = theta * f exceeds
about 1e11, i.e. beta below about -25. At x = 3e12, c = 10 the difference
is 287.9531 against the exact 287.9603; on the synthetic benchmark the
objective is 52,143 at beta = (-25, -25) (accurate, rising as beta falls)
but -509,076 at (-30, -30). An unbounded BFGS stepped there on its first
iteration and returned beta = (-21.0, -34.2).
Failure scenario: without a bound on beta, the fit returns a value that is
rounding error. With the bound applied in change 1 (beta in [-20, 20], Fst
from 2e-9 to 1 - 2e-9) the tables stay accurate; no real dataset needs
beta below -20.
Proposed change (not applied, awaiting approval): compute the differences
as sums, sum over k < c of log(x + k) (and of 1 / (x + k) for the gradient),
which is exact for any theta and would allow the bound to be removed.

**F10 [MEDIUM, confidence: high] — addendum (suggested by the dartRverse
session, re-measured here): the lookup tables are laid out for index
gathering, which dominates scoring time (principle: scale)**
`R/utils.bayescan.r` (`utils.bayescan.tables`, `utils.bayescan.gather`) —
the tables are indexed [count, alpha, p, population], so each chunk builds
index matrices of loci x 33 x 64 rows to gather its values. Storing one
matrix per population, (alpha x p) rows by (count + 1) columns, makes a
locus's values one contiguous column, so a chunk is a column subset; the
second table (f = 1 - p) is the first with p reversed, because the
Gauss-Legendre nodes are symmetric to 5.6e-16. Profile on a file-backed
object (300 diploids x 50,000 SNPs, 5 populations, 5% missing): counting
0.1 s, beta fit 75 s, scoring 43 s; every locus is a distinct count
pattern, so de-duplication saves nothing. The peer's benchmark
(`utils.bayescan.marginals` against the column layout, chunk 1,000), re-run
here: 5 populations x 60 diploids, 5,000 loci, 3.04 s to 0.57 s; 30
populations x 500 diploids, 2,000 loci, 12.16 s to 3.97 s; largest
difference in logM0/logM1 1.5e-11 (relative 1e-15).
Failure scenario: a 50,000-SNP run takes about 2 minutes, of which the
gather is the largest part; millions of SNPs take hours.
Proposed change: adopt the column layout in the marginals, the objective
and the digamma tables of the fit; make it in bayescan_ms first, re-run its
tests and the comparison with BayeScan 2.3, then copy. Results change by
rounding only (about 1e-11), so the baseline snapshot should still pass at
its 1e-5 tolerance.

**F11 [LOW, confidence: high] — addendum (raised by the dartRverse session,
tested here): non-diploid objects fail with an opaque error (DAT1)**
`R/gl.bayescan.r` (allele counting) — n is computed as 2 x calls, and
`utils.check.datatype(accept = "SNP")` does not check ploidy. A genlight of
ploidy 4 (genotypes 0-4) passes the checks and stops with "subscript out of
bounds"; one whose values happen to stay at 0-2 would get the wrong n
without an error.
Failure scenario: a user with polyploid SNP data gets an error that does
not say what is wrong.
Proposed change: `if (any(ploidy(x) != 2)) stop(error(...))` with the
check of the other inputs.

**F12 [MEDIUM, confidence: high] — addendum (from the F_ST-constraint tests
of bayescan_ms findings §1, requested by Luis): a design that cannot
produce an outlier returns "no outliers" without saying so (spec:
interpretation of the result)**
`R/gl.bayescan.r` (classification) — the Fst of a biallelic locus is
bounded by its allele frequency (Alcala and Rosenberg 2017), and with few
gene copies even a fixed difference is weak evidence against drift. The
posterior of the best possible locus bounds the smallest q-value any data
set can reach: with two populations of 7 and 8 diploids, population Fst
0.05 and prior odds 100 it is 0.137, so no locus can be called at
q <= 0.05 (bayescan_ms `outputs/fst_ceiling/min_q_two_pops.csv`). The
function then reports zero outliers, which a user reads as evidence of no
selection.
Failure scenario: a two-population study with a few animals per
population, run at prior.odds = 100, reports no outliers, and the user
concludes that no locus is under selection.
Proposed change: a helper, `utils.bayescan.ceiling()`, scores the patterns
in which every population is fixed for one allele or the other (all
two-group splits up to 12 populations, ordered splits above) at the
largest sample size of each population and the fitted beta; the function
returns its posterior and q-value floor as `design`, reports them at
verbose 3, and warns at verbose >= 1 when the floor is above q.threshold.

## Proposed changes

1. Analytic gradient and BFGS for the beta fit, developed in bayescan_ms
   and copied (F1). **Consequence: numerical output changes slightly for
   every dataset — beta reaches the same optimum to the optimiser's
   tolerance, so probabilities shift in about the fourth decimal, and the
   baseline snapshot values are re-captured.**
2. Call the helpers with `chunk = 1000` (F2). No change in results
   (loci are only processed in smaller groups).
3. Example on `platypus.gl[, 1:100]` (F3). Docs only.
4. Document that `fst.pop` holds point estimates, poorly determined with
   two populations (F4). Docs only.
5. Rename the helpers `utils.bayescan.*` and drop the two unused I/O
   functions, in the package and in bayescan_ms (F5).
6. Reformat `utils.bayescan.r` to 80 columns, in the package and in
   bayescan_ms (F6).
7. Print the "loci not tested" warning at `verbose >= 1` (F7).
8. Port the 32 helper tests to `tests/testthat/test-utils.bayescan.R`
   (F8).
9. (Addendum) Compute the lgamma and digamma differences as sums of logs
   and reciprocals, so that they are exact for any theta (F9). No change in
   results for beta within [-20, 20].
10. (Addendum) Column layout of the lookup tables in the marginals, the
    objective and the fit, in bayescan_ms first (F10). Results change by
    rounding only (about 1e-11).
11. (Addendum) Stop with a clear message on non-diploid objects (F11).
12. (Addendum) Report the smallest q-value the sample sizes allow, and warn
    when it is above q.threshold (F12). Adds the list element `design`.

## Coverage

- Standards walk: FS, DOC, VRB, DAT, DEP, PLT, STY, API — run on both files.
- Spec, numerical: `gl.bayescan` against BayeScan 2.3 (default chain,
  8 threads) on platypus.gl, 641 loci — run. Posterior probability: mean
  absolute difference 0.0034, median 0.0030, max 0.0121, correlation
  0.983; locus Fst correlation 0.997; alpha correlation 0.997; population
  Fst 0.0915 / 0.1138 / 0.0700 against BayeScan's means 0.0916 / 0.1137 /
  0.0702, inside its 95% intervals. Time 14.8 s against 88.5 s.
- Spec, helper mathematics: brute-force integral, quadrature rules, q-value
  ties, beta recovery — run in bayescan_ms (32 tests pass), not yet in the
  package (F8).
- Spec, behaviour against roxygen: monomorphic loci NA, SNP only, at least
  two populations, deterministic results — run (baseline tests).
- File-backed object (DAT6): identical results to the gen-backed object —
  run.
- `verbose = 0` silent (VRB5): `capture.output()` empty, no plot — run.
- Random number stream: `.Random.seed` unchanged after a call — run.
- Scaling with populations: 2 and 10 populations timed, 30 populations
  timed per evaluation only (stopped at 15 min) — partial.
- Large real dataset (more than 10^4 loci and many populations): SKIPPED —
  no packaged dataset of that size; simulated counts used instead.
- R CMD check: SKIPPED — Phase C step.
- dartR Google Group / GitHub issues: not applicable (new function).
- Caller grep (API3): not applicable (new function).

## Approval

| Change | Decision | By | Note |
|---|---|---|---|
| 1 | approved | Luis | consequence approved: results shift slightly, baseline re-captured |
| 2 | approved | Luis | |
| 3 | approved | Luis | approved as part of "house formatting (3, 4, 6, 7)" |
| 4 | approved | Luis | approved as part of "house formatting (3, 4, 6, 7)" |
| 5 | approved | Luis | |
| 6 | approved | Luis | approved as part of "house formatting (3, 4, 6, 7)" |
| 7 | approved | Luis | approved as part of "house formatting (3, 4, 6, 7)" |
| 8 | approved | Luis | |
| 9 | approved | Luis | addendum |
| 10 | approved | Luis | addendum, suggested by the dartRverse session |
| 11 | approved | Luis | addendum, raised by the dartRverse session |
| 12 | approved | Luis | addendum: "yes, add the design check as F12" |
| n.cores (parallel chunks) | deferred | Luis | re-profile after 9-11 first; now 20 s for 50,000 SNPs |

## Outcome

Applied on branch `add-gl.bayescan` (dartR.popgen) and in bayescan_ms;
`R/utils.bayescan.r` and `bayescan_ms/scripts/bayescan_fns.R` are
byte-identical (`cmp`).

1. Applied, with L-BFGS-B (BFGS with bounds) instead of unbounded BFGS,
   beta kept within [-20, 20] because of F9. The analytic gradient matches
   central differences to a relative 6e-8 (new test). Fit times on 5,000
   simulated loci: 2 populations 4.2 s to 2.3 s; 10 populations 693 s to
   40.6 s; 30 populations not finished in 15 min to 115.7 s, converged;
   largest beta error at 10 populations 0.133 to 0.077. platypus.gl (641
   loci): 14.8 s to 3.3 s. The new beta has a lower objective than the old
   one (11077.107431 against 11077.107486 on the baseline fixture).
   Snapshot: 8 expectations of the baseline test changed, all by at most
   0.0017 (beta) and 0.0013 (probabilities, q-values); scoring at the old
   beta reproduces the old values to 1e-6, so every diff comes from the new
   beta. Values re-captured as approved. Agreement with BayeScan 2.3 on
   platypus.gl unchanged: mean difference 0.0034, max 0.0122, correlation
   0.983.
2. Applied as the helpers' default `chunk = 1000L`. Peak memory for 5,000
   loci in 3 populations 1,432 MB to 682 MB. Posterior at a fixed beta,
   new against old code: largest difference 9e-16; objective value
   difference 7e-12; the gradient is identical for chunks of 64 and 1,000
   loci (new test).
3. Applied: example on `platypus.gl[, 1:100]`, 1.1 s at `verbose = 3`.
4. Applied: `@details` and `@return` state that `fst.pop` holds point
   estimates, poorly determined in their split with two populations.
5. Applied in both copies: helpers renamed `utils.bayescan.*`; the BayeScan
   file reader and writer moved to `bayescan_ms/scripts/bayescan_io.R`,
   which stays out of the package.
6. Applied in both copies: no line over 80 columns, one statement per
   line.
7. Applied: the "loci not tested" warning prints at `verbose >= 1`.
8. Applied: `tests/testthat/test-utils.bayescan.R`, 7 tests (41
   expectations, 2 tests skipped on CRAN), including the gradient, bound and
   table tests added in both copies. bayescan_ms: 45 tests pass;
   `scripts/simulate_synth.R` still reproduces the benchmark input byte for
   byte.
9. Applied: the tables are running sums of log(x + k) (and 1 / (x + k)
   for the gradient), exact for any theta. Objective at beta = (-30, -30)
   on the benchmark: 52,407.20 (previously -509,076.34); at (-25, -25)
   52,142.20 (previously 52,142.77, already 0.57 off). The bound on beta is
   widened to [-50, 50], kept only so that theta stays finite. New test of
   the tables against lgamma differences and at theta = 3e12.
10. Applied in the marginals, the objective and the fit: one matrix per
    population, nodes x (count + 1), the second allele read from reversed
    rows (the Gauss-Legendre rule is now symmetrised to the last bit).
    Against the previous version: posterior at a fixed beta within 3e-14,
    objective identical, same fitted beta. File-backed object, 300
    diploids x 50,000 SNPs, 5 populations: beta fit 75.3 s to 11.6 s,
    scoring 42.6 s to 7.8 s, whole function 113.0 s to 19.7 s. Peak memory
    for 5,000 loci of 1,000 gene copies: 3 populations 682 MB to 286 MB,
    30 populations 2,108 MB to 990 MB. platypus.gl: 3.3 s to 0.7 s;
    agreement with BayeScan 2.3 unchanged (mean 0.0034, max 0.0122). The
    baseline snapshot passes without re-capture.
11. Applied: non-diploid objects stop with "gl.bayescan needs diploid SNP
    data"; test added (a ploidy-4 object).
12. Applied: `utils.bayescan.ceiling()` in both copies of the helper file;
    `gl.bayescan()` returns `design` (max.prob, min.q), reports it at
    verbose 3 and warns when min.q > q.threshold; Details, Return and
    References (Alcala and Rosenberg 2017) updated; NEWS sentence added.
    Tests: the ceiling equals the largest posterior over every possible
    count pattern for 2 populations (14 + 16 copies, prior odds 10 and
    100) and for 3 populations of unequal size and beta; the ordered
    splits equal the exhaustive search for equal populations. platypus.gl
    loci 1-300 (3 populations of 17-41 animals): min.q 8.5e-10, no
    warning, all other baseline values unchanged. The two Severn
    populations cut to 4 animals each: min.q 0.53 at prior odds 10 (0.92
    at 100), warning printed; no warning at q.threshold 0.6.

Baseline after changes: tests/testthat/test-gl.bayescan.R, 33 expectations
pass (27 of the baseline, the ploidy check, and the design check: the
`design` element added to the names, its value on the fixture, and the
warning test). `devtools::document()`: `man/gl.bayescan.Rd` added, `export(gl.bayescan)`
and `importFrom(stats,optim)` in NAMESPACE; `man/gl.outflank.Rd` and
`man/gl.run.bayescan.Rd` gain the new function in their "selection" family
links. NEWS entry under 1.3.1.

`devtools::check(cran = TRUE)` with NOT_CRAN=false (2 m 48 s): 0 errors, 1
warning, 2 notes, none from the new files. The warning is "package 'ade4',
'ggplot2', 'dplyr' was built under R version 4.4.3" (local library); the
notes are the worktree's `.git` file (a worktree keeps `.git` as a file,
which the build does not exclude) and "unable to verify current time".
Examples OK (`gl.bayescan` 0.66 s), tests OK. Re-run after changes 9-11
(2 m 59 s): the same warning and notes, examples OK (`gl.bayescan`
0.15 s), tests OK. Re-run after change 12 (3 m 2 s): the same warning and
notes, Rd checks OK, examples OK (`gl.bayescan` 0.15 s), tests OK.

## Machine block

```json
{
  "function": "gl.bayescan",
  "package": "dartR.popgen",
  "family": "analysis",
  "origin": "new",
  "skill_version": "3.1.0",
  "commit": "5b57f46",
  "verdict_standards": "needs_work",
  "verdict_spec": "needs_work",
  "findings": [
    {"id": "F1", "severity": "HIGH", "confidence": "high", "rule": "principle: scale", "status": "approved", "change": 1},
    {"id": "F2", "severity": "MEDIUM", "confidence": "high", "rule": "principle: memory", "status": "approved", "change": 2},
    {"id": "F3", "severity": "MEDIUM", "confidence": "high", "rule": "DOC3", "status": "approved", "change": 3},
    {"id": "F4", "severity": "MEDIUM", "confidence": "medium", "rule": "DOC5", "status": "approved", "change": 4},
    {"id": "F5", "severity": "LOW", "confidence": "high", "rule": "FS1", "status": "approved", "change": 5},
    {"id": "F6", "severity": "LOW", "confidence": "high", "rule": "STY1", "status": "approved", "change": 6},
    {"id": "F7", "severity": "LOW", "confidence": "high", "rule": "VRB4", "status": "approved", "change": 7},
    {"id": "F8", "severity": "INFO", "confidence": "high", "rule": "TST3", "status": "approved", "change": 8},
    {"id": "F9", "severity": "LOW", "confidence": "high", "rule": "principle: numerical accuracy", "status": "approved", "change": 9},
    {"id": "F10", "severity": "MEDIUM", "confidence": "high", "rule": "principle: scale", "status": "approved", "change": 10},
    {"id": "F11", "severity": "LOW", "confidence": "high", "rule": "DAT1", "status": "approved", "change": 11},
    {"id": "F12", "severity": "MEDIUM", "confidence": "high", "rule": "spec: interpretation of the result", "status": "approved", "change": 12}
  ],
  "coverage_skipped": ["large real dataset: none packaged", "R CMD check: Phase C", "30-population fit: stopped at 15 min"],
  "status": "pr-open",
  "pr": 140
}
```
