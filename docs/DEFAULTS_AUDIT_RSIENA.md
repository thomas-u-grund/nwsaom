# Defaults of nwsaom against RSiena 1.6.14 (audit of 2026-12-06)

Source: `sienaModelCreate()` (= `sienaAlgorithmCreate()`), `sienaDataCreate()`, `sienaDependent()`, `getEffects()`.

## Same as RSiena
| RSiena default | nwsaom |
|---|---|
| n3 = 1000 | `k3` 1000 |
| nsub = 4, n2start = 2.52 (p+7), gain halving (reduceg 0.5), firstg 0.2, truncation 5, diagonalize 0.2, standardizeVar | the Robbins-Monro core of the MoM estimator (header of `SaomRMCore`) |
| dolby = TRUE | `SaomDolbyCoef` (not with finite differences) |
| phase 1 length max(50, 7 + 3p) | `k0` |
| cond = NA: conditional with one dependent variable, unconditional with several | same (behaviour or second network: unconditional) |
| convergence: t-ratios below 0.1, overall below 0.25 | same |
| allowOnly = TRUE | since 1.11 (`noallowonly` restores the old numbers): network, non-directed, two-mode, multinet, every behavior, groups. Not with composition change, ML, Bayes |
| constraints between dependent networks (higher, disjoint, atLeastOne) | since 1.11 (`noconstraints`) |
| covariate centring, similarity means, missing-data imputation | checked in the existing RSiena tests |

## Not implemented or different (open)
| RSiena | nwsaom |
|---|---|
| `MaxDegree` | `maxdegree(#)` since 1.11, directed one-mode, MoM only (not multinet, not non-directed) |
| `Offset` | `offset(#)` for the non-directed model type 3 (the confirmation of the alter), the only place where siena07 applies it (RSiena documents it for the settings model as well, but there it has no effect: refused) |
| `behModelType = 2` (boundary-absorbing behaviour model) | `behmodeltype(#...)`, Method of Moments, native, one or several behaviors (not ml, gmm, groups, multinet) |
| `useStdInits = TRUE` | not offered (nwsaom always uses RSiena's closed-form starting values, which is the default `FALSE`) |
| effect parameters with defaults (gwesp 0.69, `threshold`, `outTrunc`...): RSiena fills the default when the effect is included without `parameter` | `gwesp`, `gwespfb/bf/bb/rr`, `gwdspff/fb` (0.69), `outtrunc`, `outmore`, `outthreshold`, `outinv`, `outsqinv` (1), `avdeg` (2) can be written without the value (or as `name(default)`); the `ownx()`, behavior-shape and other `:#` families already had defaults. All getEffects()$parm values: dev/saom_parm_defaults_R.out |
| `modelType` 7-11 (double-step, contemporaneous evaluation models) for directed networks | not implemented (2-6 for non-directed networks only) |
| `simOnly`, `localML`, `maximumPermutationLength` and the other ML chain settings | `mloptions()` has n1, nsub, nstart2, n3, mult, gain, seed only |
| allowOnly with composition change, ML, Bayes | not applied (both directions are simulated) |
