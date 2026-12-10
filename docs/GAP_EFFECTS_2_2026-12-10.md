# Gap list of 2026-12-10: what is left of the 1,201 effects, the refusals and the algorithm controls

Internal working file (not user text). State: origin/main 1.12.2 (1,159 implemented, 1 partial, 37 not implemented, 4 not planned of the 1,201 rows of RSiena 1.6.6). RSiena 1.6.14 installed (CRAN source 1.6.6 read for the R code).

## 1. The 37 not implemented rows, the 4 not planned rows and the partial row: nothing left that RSiena can validate

Every not-implemented row is one that siena07 itself cannot evaluate (error, C++ exception or R abort) or reports as not implemented / not meaningful. There is no reference to match, so they stay refused (the rule: do not invent behaviour). Spot check on fresh data with RSiena 1.6.14 (dev/saom_gap2_spot.R): `inPop_ego` two-mode: C++ exception; `sameXOutAct` two-mode: "An irrecoverable exception occurred. R is aborting now"; `inRateInv` two-mode: "inDegree: The number 12 is not in the range [0,12) of nodes acting as receivers of ties" and a C++ exception. The earlier session checked the others (docs/MISSING_EFFECTS_2026-12.md, 1.6.14).

| Group | Rows | RSiena name(s) | Effort | Value | Status |
|---|---:|---|---|---|---|
| Two-mode, siena07 aborts / exception | 9 | inPop_ego; sameXOutAct, diffXOutAct (constant, changing covariate, behavior) | - | - | not done: no reference (siena07 fails) |
| Two-mode rate | 2 | inRateInv, inRateLog | - | - | not done: siena07 errors |
| avGroupEgoX / totGroupEgoX, constant covariate two-mode and continuous | 4 | RSiena: "not meaningful" / statistic always 0 | - | - | not done: not meaningful in RSiena |
| homXOutAct2, behavior | 2 | RSiena: "not implemented" for a behavior | - | - | not done |
| Continuous behavior, siena07 exception (outXMore, inPopX, outPopX, inActX, outActX, sameXInPop, diffXInPop, homXOutAct2, 9 x Dist2) | 17 | | - | - | not done: C++ exception |
| RateX with a continuous variable | 1 | RateX | - | - | not done: error "No individual covariate" |
| susceptAvCovar / infectCovar with a behavior covariate | 2 | | - | - | not done: RSiena has no such effect |
| minXAlt / maxXAlt | 2 | placeholder rows of the table | - | - | not done: not offered by siena07 |
| egoX_gmm / simX_gmm of a changing covariate (directed, non-directed) | 4 (not planned) | | - | - | not done: RSiena reads the covariate beyond its last wave, its own targets differ between runs (30.45 and 24.53 in two runs, an R error in a third) |
| unspInt (partial) | 1 | includeInteraction | M | low | not done: interact() covers the effects of RSiena's three groups for network effects; the remaining part is behavior interactions, which are available as beheff() interactions (test_nwsaom_behint); closing the row needs a per-effect check of what RSiena accepts, no new statistic |

Conclusion: the count stays 1,159 of 1,201. The 37 rows cannot be closed by implementation.

## 2. GMoM refusals

- avGroupEgoX / totGroupEgoX with a continuous behavior: RSiena's statistic is always 0 (not meaningful): nothing to implement.
- GMoM with a changing covariate: RSiena's target is not reproducible (above).
- Two two-mode networks in one multinet model: multinet carries one two-mode member (the other is a one-mode network on the actors). Feasibility: the second two-mode network needs its own event node set (RSiena: `sienaNodeSet`), so the multinet graph would need two event modes and `crprod_gmm` terms between them; the cross-network terms of the plugin (codes 720 + v) index both networks by the same node number. Effort: large (plugin graph layout, multinet parsing, estimators), value low; validation possible with RSiena (two bipartite dependent variables with different node sets in one `sienaDataCreate`). Not started.

## 3. sienaAlgorithmCreate arguments (RSiena 1.6.14, 39 elements of the algorithm object)

| RSiena argument | nwsaom | Status |
|---|---|---|
| projname, silent, fn, FRANname, checktime, noAggregation, sf2.byIteration, lessMem, localML | - | no counterpart (R objects, files, R memory) |
| useStdInits | default start values; `theta0()`, `rate0()`, `nwsaom refit` for others | covered |
| n3, firstg, seed | `k3()`, `firstg()`, `seed()` | covered |
| nsub, n2start, reduceg, truncation, doubleAveraging, diagonalize, standardizeVar | `rmoptions()` (new) | done, validated against RSiena 1.6.14 |
| diagonalize = 1 (diagg) | - | not done: a different update (division by the standard deviation) |
| dolby | always TRUE | not offered: also changes phase 1 length (max(50, .)) and phase 3 |
| findiff | automatic fallback only | not offered: forced finite differences also change phase 3 |
| maxlike, gmm | `ml`, `gmm()` | covered |
| cond, condvarno, condname | conditional on the first network by default, `unconditional` | covered; conditioning on another variable not offered |
| MaxDegree, Offset, modelType, behModelType | `maxdegree()`, `offset()`, `symtype()`, `behmodeltype()` | covered |
| simOnly | `nwsaom simulate` | covered |
| mult | `mloptions(mult())` | covered (ML) |
| prML, maximumPermutationLength, minimumPermutationLength, initialPermutationLength | - | ML proposal controls, not options (RSiena's defaults only) |
| returnDeps, returnChains, returnDataFrame | `estat simulate`, `estat gof` | no counterpart as options |
| maxrat (not an argument; fixed 1.0 in the model object) | - | n/a |
| nsub-related `n2start` for useCluster | - | n/a |

## 4. Large items, feasibility notes (not started)

- **Settings model** (12 `setting*` effects): already implemented (inventory: 12 of 12 IMPLEMENTED, option `settings`, test_nwsaom_settings). The note docs/SETTINGS_MODEL_DESIGN.md still says "not implemented" in its title; stale, to be corrected by the owner's next docs pass (not touched here).
- **"Constant statistic" cases** (an effect whose statistic never changes, e.g. avGroupEgoX with a constant covariate): RSiena reports them as not meaningful; for an effect that is merely dead in the data the finite-difference fallback of nwsaom fixes it at 0 as RSiena does (test_nwsaom_findiff). Nothing to add.
- **ML / Bayes beyond what exists** (from the help of `ml`: one directed network with at most one behavior, one non-directed network of the forcing model, one two-mode network (no behavior), `nwsaom multinet, ml` with two directed networks and one behavior; missing ties and behavior values for directed and two-mode networks; `groups()` for a directed network without behavior; not for composition change). Open: non-directed models other than forcing, a two-mode network with a behavior, composition change, `groups()` with a behavior or a two-mode network, non-directed or two-mode members of multinet. Effort: each is a new chain move set in `native/saom_ml.c` / `saom_bayes.c` (L, weeks). Validation needs RSiena's `maxlike = TRUE` for the same design; RSiena supports ML only for part of these designs (I did not test which), so some of them cannot be validated.
