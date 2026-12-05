# RSiena settings model: design note (not implemented)

Source read: RSiena 1.6.14 (R/sienaDataCreate.r `createSettings`, R/effects.r lines 520-590, src/model/settings/*, NetworkVariable.cpp,
DependentVariable.cpp, StatisticCalculator::calcDifferences, effects/SettingSizeEffect.cpp, PrimaryLayer.cpp). Reference run: dev/saom_settings.R.

## What the model is
`createSettings(data, "net")` marks a one-mode network as settings model with two settings, universal (only creations, "up") and primary
(both directions). The network step of an ego:
1. Step type s is drawn with probability rate_s / (rate_u + rate_p); the total ego rate is rate_u + rate_p (basic rate 0 in this model);
   there is one rate parameter per setting and period (R effect rows "universal setting rate net (period k)", "primary setting rate ...").
2. Universal: one alter j is drawn uniformly among the permitted alters (j != ego), the ego then chooses between "no change" and "flip
   (ego,j)" by the multinomial logit on the two-element set {ego, j}. If the tie exists, the step is void (up only).
   `universalOffset` (sienaAlgorithmCreate, default 0 in this setup) is added to creation contributions in steps 0 and >= 2.
3. Primary: the alter set is the primary setting of the ego, the undirected distance-1 or distance-2 neighbours of the current network
   (PrimaryLayer; nwsaom's prim_set() already computes it). The ego chooses among these alters only (no "no change" element in the set), so the
   step flips one tie of the primary setting; with fewer than two permitted alters the step is void.
4. Evaluation contributions use the normal effects; the 12 setting effects use the ego's current primary-setting size (alter independent).
Estimation targets: two distance statistics per period replace the basic-rate distance (calcDifferences: each differing dyad counts for
the universal setting and, when it lies in the primary setting of the start network, also for the primary setting; truncated to int),
scores for the setting rates are 1/rate_s at a step of type s minus tau * (non-settings rate). Unconditional estimation only.

## The 12 effects (all SettingSizeEffect)
settingSizeAct (+Sqrt, Log, Inv), settingOppAct (+Sqrt, Log), settingOppActD (+Sqrt, Log), settingLogCreationAct, settingLogCreationActD.
Contribution: f(size) or f(size - outdegree) of the primary setting, applied to every alter (sign reversed on withdrawals); creation
variants only for creations in step type 1. Statistic: egoStatistic of the primary setting size at the observed network.

## Why it was not done in this pass
It touches every layer: plugin simulation (new step type inside simulate_period, rates per setting, scores, distances), the Mata
Robbins-Monro (two rate rows per period, two target distances, no basic-rate update), the ado layer (syntax, effect names, dialog), help,
manual, tests, and the Linux/Windows plugin rebuilds. It is a new model family (as the gap list says) and RSiena itself is awkward
as a reference:
- RSiena 1.6.14 `getEffects()` stops with an error on a settings data object (describeTheSetting(): `1:seq_len(dtsn)` with a vector);
  siena07 itself works once that display function is patched in memory (dev/saom_settings.R does this).
- With the setting effects the observed statistics are often constant or collinear (RSiena reports "linear combination of effects"
  for primary + reciprocity on the s50 data), so most effects cannot be estimated and validated on small data.
- Reference run (s50 waves 1-2, outdegree + reciprocity, three seeds, n3 = 500, diagonalize 0.5): universal rate 2.33, primary rate
  4.63, density -1.27, reciprocity 1.64 (seed values 2.29/2.42/2.27, 4.56/4.68/4.64, -1.27/-1.29/-1.26, 1.63/1.66/1.61).
  A native implementation should reproduce these within Monte Carlo error; that is the acceptance test.
Suggested order: (1) plugin step type with the two rates and distances, network-only, no effects beyond the existing ones, test against
the reference above; (2) the 12 effects; (3) estat gof / simulate; (4) help, manual (chapter 11 and 1 say "settings model (12 effects)"), inventory.
