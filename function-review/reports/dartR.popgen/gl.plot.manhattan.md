# Review: gl.plot.manhattan (dartR.popgen)

- Family mode: report (read-only plot: the input object is not modified and no history is appended)
- Origin: new — written from the plotting helpers (`polychrome`, `collapse_split_chroms`, `plot_pval`, `plot_qval`) of an unpublished analysis script, `manhattan_v3.R`
- Date: 2026-12-07
- Reviewer: Claude (claude-opus-5-5), dartr-function-review v3.1.0
- Package commit: 5b57f46 (origin/dev)
- Datasets: `platypus.gl` (dartR.data); the script's unpublished outlier-scan table (7.5 M SNPs, not packaged; this public copy of the report omits its counts)
- Baseline: not available: the source is an analysis script, not a function. Intake step 3 (place the file unchanged in `R/`) was skipped because the script reads `rds/*.rds` from `getwd()` at top level, so loading the package would execute it and fail. The baseline is the helpers' behaviour on the script's own table, summarised in F3–F4.

## Verdicts

**Standards: Rework** — the code is a CMplot script with globals and file I/O at top level; nothing can be placed in `R/` as is, so the function is written new from the helpers.

**Spec: Needs work** — the transform and the per-chromosome banding are sound, and the split-chromosome merge is correct for the source data, but the PCAdapt threshold lines mark a different outlier set from the one the script's Venn diagram counts, and the q = 0 guard does not do what its comment says.

## Findings

**F1 [BLOCKER, confidence: high] — no function to place (FS1, FS6)**
`manhattan_v3.R:212-341` — sections 1-6 run at top level: they read per-chromosome RDS files from `getwd()`, write RDS/PDF/PNG files, and query g:Profiler. Only lines 58-167 are plotting code, and they depend on the globals `PVAL_THRESHOLDS`, `PVAL_COLORS` and `OUTLIER_Q`.
Failure scenario: the file copied to `R/` runs on `devtools::load_all()` and `R CMD check` and stops on the first missing `rds/gl_chr_5.rds`.
Proposed change: write `gl.plot.manhattan()` from the helpers at lines 58-167. Aggregation (section 1), Venn diagrams (3), FBM assembly (4) and gene annotation (5-6) stay in the analysis script.

**F2 [HIGH, confidence: high] — CMplot and colorspace engine (PLT1, DEP1, FS7)**
`manhattan_v3.R:66, 128, 153` — CMplot and colorspace are not in dartR.popgen's DESCRIPTION. CMplot writes a PNG and a PDF to the working directory on every call.
Failure scenario: on a machine without CMplot the call errors with a namespace error; on CRAN, writing to the working directory breaks policy; the result is not a ggplot, so `plot.theme`, `plot.file` and user layers do not apply.
Proposed change: draw with ggplot2, `plot.theme = theme_dartR()`, `plot.colors`, and save through `plot.dir`/`plot.file` with `utils.plot.save()`. Cost check: ggplot2 drew a 6.9 M-locus table to a PNG in 22 s; CMplot took 50 s on the same table and machine, so no thinning step is needed.

**F3 [MEDIUM, confidence: high] — PCAdapt q-values drawn against GWAS p-value lines (principle: the plotted cut and the outlier call must be the same)**
`manhattan_v3.R:47, 133, 190, 258-264` — the PCAdapt Manhattan plot converts p-values to q-values and draws lines at 5e-8 and 1e-5, the human-GWAS p-value conventions. The Venn diagram and the gene list call PCAdapt outliers at q < 0.05.
Failure scenario: on the source data, 8 to 14 times fewer loci lie above the plotted lines than enter the q < 0.05 outlier set, so the figure shows a much smaller outlier set than the one carried into the overlap and the annotation.
Proposed change: one `threshold` argument on the scale of `values`, default 0.05, so the line drawn is the cut used.

**F4 [MEDIUM, confidence: high] — q = 0 becomes Inf (principle: comment and code must agree)**
`manhattan_v3.R:145-152` — the comment says the manual `-log10` avoids Inf for q = 0; `-log10(0)` is `Inf` in R whichever function applies it.
Failure scenario: latent in the source data (no BayeScan q-value is 0). BayeScan reports q = 0 for loci whose posterior probability is 1 (`log10.PO` = 1000 in `gl.run.bayescan`), so the strongest outlier gets an infinite height, which the plot cannot place.
Proposed change: draw zero values at the smallest non-zero value and report how many at `verbose >= 1` (VRB4, proposed rule).

**F5 [LOW, confidence: high] — chromosome order is platypus-specific (principle: a package function must not assume one genome)**
`manhattan_v3.R:35-39, 110-115` — the chromosome list and the split-chromosome merge (1a/1b to 1) are hard-coded. A genlight stores `@chromosome` as a factor whose default levels sort as text.
Failure scenario: on another species the bands run 1, 10, 11, ..., 19, 2, 20.
Proposed change: natural order by default (1, 2, ..., 21, X1, ..., X5), with `chr.order` to set or restrict the order. No merge step is needed: in the source data 1a and 1b are halves of NC_041728.1 with chromosome-level coordinates, so a user who sets `x@chromosome` to the biological chromosome gets the same result as the script's merge.

**F6 [MEDIUM, confidence: high] — no documentation, preamble or verbosity (DOC1, DOC7 (proposed rule), FS2-FS4, FS9, VRB1-VRB5)**
`manhattan_v3.R:117-167` — the helpers have comment headers but no roxygen block, no `verbose` argument, no datatype check and no input validation.
Failure scenario: a `values` vector one element short, or a genlight without positions, gives a CMplot error that names neither the argument nor the fix.
Proposed change: house formatting (change 6).

## Proposed changes

1. Write `gl.plot.manhattan(x, values, log.values = TRUE, threshold = 0.05, chr.order = NULL, plot.title = NULL, plot.theme = theme_dartR(), plot.colors = <two alternating colours>, plot.display = TRUE, plot.dir = NULL, plot.file = NULL, verbose = NULL)` in `R/gl.plot.manhattan.r`, drawn with ggplot2. Chromosome from `x@chromosome`, position from `x@position`, with the rule of dartR.base `gl.plot.snp.density` (a locus with a missing chromosome or a missing or zero position is not drawn). `values` holds one number per locus in locus order, which is how `gl.outflank()` and `gl.run.bayescan()` return results. Returns the ggplot invisibly; `p$data` holds the per-locus table. The script's 36-colour palette can be passed as `plot.colors`. (F1, F2) **Consequence: figures differ in look from the script's CMplot ones, and nothing is written to disk unless `plot.file` is set.**
2. `threshold` on the scale of `values`, default 0.05, one dashed line per value; loci beyond the least strict line drawn larger, as CMplot's `amplify = TRUE` does. (F3)
3. Zero p- or q-values drawn at the smallest non-zero value, with the count reported at `verbose >= 1`. (F4)
4. Natural chromosome order by default; `chr.order` sets or restricts it. (F5)
5. `log.values = FALSE` plots `values` as given (Fst, BayeScan alpha or `log10.PO`). With `log.values = TRUE`, values outside [0, 1] stop with an error that points to `log.values = FALSE`. New capability, not in the script.
6. House formatting: roxygen block in house order, preamble (FS2-FS4, FS9), verbosity messages, characterization tests in `tests/testthat/test-gl.plot.manhattan.R`, NEWS entry, example on `platypus.gl`. (F6)

## Coverage

- Standards walk: FS, DOC, VRB, DAT, DEP, PLT, STY — run against the script's plotting helpers.
- DAT1-DAT6: the function reads `@chromosome` and `@position` only; it never densifies the genotype matrix, so it works on FBM-backed objects as written.
- Spec: script comments and plotted thresholds against behaviour on the script's own table — run.
- Characterization snapshot (TST2): SKIPPED — no function exists to snapshot; baseline findings are in F3 and F4, and Phase C adds tests for the new function.
- Forum / issue search: not applicable (new function).
- Caller grep (API3): not applicable (new function).
- Name check: no `gl.plot.manhattan` or Manhattan plot in any `dartR.*` checkout (the grep hits are Manhattan distances in `gl.dist.ind` and relatives).
- GIT2 sync of `dev_luis`: not done — `dev_luis` is 2 commits ahead and 55 behind `origin/dev` with unpushed commits awaiting a decision; Phase C works in a worktree branched from `origin/dev`.
- Redaction: this copy omits the source script's author and the counts from its unpublished data; the unredacted report is kept locally by the custodian.

### Out-of-scope observation (not fixed here)

`gl.outflank()` stops with `missing value where TRUE/FALSE needed` (in `WC_FST_Diploids_2Alleles`) on `gl.keep.pop(platypus.gl, c("SEVERN_ABOVE", "SEVERN_BELOW"))`. Ten loci have no calls in one population; its `@return` promises NA for loci without calls. Dropping those ten loci makes it run (0.1 s). Candidate for its own review; the example for this function filters with `gl.filter.callrate(x, threshold = 1)` first.

### Addendum (found while applying)

**F7 [MEDIUM, confidence: high] — tag position mistaken for genome position (DAT5)**
`R/gl.plot.manhattan.r`, input checks — `platypus.gl@position` holds `SnpPosition`, the SNP's position within its sequence tag (5 to 68), as genlights read with `gl.read.dart` do.
Failure scenario: a user who fills `x$chromosome` but not `x$position` gets every locus squeezed into 68 bp per chromosome, with no message.
Proposed change 7: when `x@position` equals `x$other$loc.metrics$SnpPosition`, warn at `verbose >= 1` that the positions look like positions within tags and name the fix.

Raised during work on `gl.bayescan` (dartR.popgen#140), after the PR was opened. All four change the help page only.

**F8 [MEDIUM, confidence: high] — no guidance for BayeScan output (principle: plotted height is per-locus evidence)**
`@details` suggests -log10(q) from `gl.run.bayescan`. A q-value depends on every other locus in the run, has a floor set by the sample sizes, and is 0 when the posterior probability is 1.
Failure scenario: peak heights read as per-locus evidence when they rank a list; with a small design all called loci sit at the same floor.
Proposed change 8: Details recommends `log10.PO` from `gl.bayescan` with `log.values = FALSE` and a threshold at the smallest `log10.PO` among called loci, and says not to plot `log10.PO` from `gl.run.bayescan` (1000 when the posterior probability is 1).

**F9 [LOW, confidence: high] — balancing-selection loci drawn as peaks (principle: plotted peaks match the outlier call)**
`log10.PO` is high for alpha < 0 as well as alpha > 0.
Failure scenario: loci under balancing selection look like diversifying outliers.
Proposed change 9: Details gives the recipe `values = ifelse(alpha > 0, log10.PO, NA)`; no new argument.

**F10 [LOW, confidence: high] — values from separate runs per chromosome (principle: one scale across chromosomes)**
Failure scenario: an outlier scan run per chromosome gives each chromosome its own estimates (with BayeScan, its own beta and q-values), so heights and one threshold line are compared across chromosomes that do not share a scale.
Proposed change 10: Details note that values must come from one analysis of the whole genome.

**F11 [LOW, confidence: high] — no link to gl.bayescan (DOC1)**
Proposed change 11: `@seealso` and an example with `gl.bayescan`, added after dartR.popgen#140 merges; before that R CMD check warns about a link to a topic that does not exist.

## Approval

| Change | Decision | By | Note |
|---|---|---|---|
| 1 | approved | Luis | ggplot2 engine |
| 2 | approved | Luis | |
| 3 | approved | Luis | |
| 4 | approved | Luis | |
| 5 | approved | Luis | |
| 6 | approved | Luis | `@author`: Luis Mijangos only |
| 7 | approved | Luis | addendum F7 |
| 8 | approved | Luis | addendum F8 |
| 9 | approved | Luis | addendum F9 |
| 10 | approved | Luis | addendum F10 |
| 11 | approved, deferred | Luis | apply after dartR.popgen#140 merges |

## Outcome

- Changes 1-7 applied in a843c01 on branch `add-gl.plot.manhattan`, branched from `origin/dev` (5b57f46).
- Snapshot diffs: not applicable (new function); `tests/testthat/test-gl.plot.manhattan.R` tests the approved behaviour: 37 expectations pass.
- End-to-end run at `verbose = 3` on `platypus.gl` (SEVERN_ABOVE vs SEVERN_BELOW, call rate 1, OutFLANK right-tail p-values): 286 loci drawn on 31 chromosomes, 16 at p <= 0.05; 27 loci without a chromosome or position and 381 without a p-value not drawn.
- `devtools::document()`: `export(gl.plot.manhattan)` in NAMESPACE; `gl.outflank.Rd` and `gl.run.bayescan.Rd` gain the `@family selection` link. NEWS entry under 1.3.1.
- `R CMD check --no-manual`: 0 errors; 1 warning (packages built under R 4.4.3 on the check machine) and 2 notes (`.git` file of the worktree, clock check), none from the new file. Examples run in 0.34 s.
- PR: green-striped-gecko/dartR.popgen#139 into `dev`.
- Changes 8-10 applied in 60b0fc7 on `add-gl.plot.manhattan` (Details only; `man/gl.plot.manhattan.Rd` regenerated, `tools::checkRd` clean, 37 expectations pass). The Details snippet was run against `gl.bayescan` from #140 (6e6814a) on `platypus.gl`: `log10.PO` finite on every tested locus; q-value non-decreasing as `log10.PO` falls; with a q cutoff of 0.853 the 31 loci drawn larger are exactly the called loci; the alpha > 0 recipe draws no locus with alpha < 0. No locus reaches q <= 0.05 on these data (smallest attainable q 7.4e-10).
- Change 11 pending: dartR.popgen#140 not merged.

## Machine block

```json
{
  "function": "gl.plot.manhattan",
  "package": "dartR.popgen",
  "family": "report",
  "origin": "new",
  "skill_version": "3.1.0",
  "commit": "5b57f46",
  "verdict_standards": "rework",
  "verdict_spec": "needs_work",
  "findings": [
    {"id": "F1", "severity": "BLOCKER", "confidence": "high", "rule": "FS1", "status": "approved", "change": 1},
    {"id": "F2", "severity": "HIGH", "confidence": "high", "rule": "PLT1", "status": "approved", "change": 1},
    {"id": "F3", "severity": "MEDIUM", "confidence": "high", "rule": "principle: plotted cut equals outlier call", "status": "approved", "change": 2},
    {"id": "F4", "severity": "MEDIUM", "confidence": "high", "rule": "principle: comment and code agree", "status": "approved", "change": 3},
    {"id": "F6", "severity": "MEDIUM", "confidence": "high", "rule": "DOC1", "status": "approved", "change": 6},
    {"id": "F7", "severity": "MEDIUM", "confidence": "high", "rule": "DAT5", "status": "approved", "change": 7},
    {"id": "F5", "severity": "LOW", "confidence": "high", "rule": "principle: no single-genome assumptions", "status": "approved", "change": 4},
    {"id": "F8", "severity": "MEDIUM", "confidence": "high", "rule": "principle: plotted height is per-locus evidence", "status": "approved", "change": 8},
    {"id": "F9", "severity": "LOW", "confidence": "high", "rule": "principle: plotted peaks match the outlier call", "status": "approved", "change": 9},
    {"id": "F10", "severity": "LOW", "confidence": "high", "rule": "principle: one scale across chromosomes", "status": "approved", "change": 10},
    {"id": "F11", "severity": "LOW", "confidence": "high", "rule": "DOC1", "status": "deferred", "change": 11}
  ],
  "coverage_skipped": ["TST2: no function exists to snapshot", "GIT2: dev_luis diverged, Phase C used a worktree from origin/dev"],
  "status": "pr-open",
  "pr": 139
}
```
