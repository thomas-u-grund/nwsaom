# The 94 effects of the RSiena 1.6.6 effects table that nwsaom did not cover (state of origin/main 1.11.3, 2026-12-09)

Internal working file (not user text). Source: `docs/SAOM_EFFECTS_INVENTORY.csv` of `origin/main` (1,201 rows, 1,107 implemented, 2 partial, 29 not implemented, 63 not planned). RSiena effect names are the `effectName` templates of `getEffects()`; the interaction context is the inventory's; the last column is the status before -> after the branch `gap-effects` (RSiena 1.6.6 table; checks against RSiena 1.6.14).

After the branch: **1,145 implemented, 2 partial, 52 not implemented, 2 not planned** (of 1,201 rows of RSiena 1.6.6).

## Summary by theme and difficulty

| Theme | Rows | What the native plugin needs | Outcome |
|---|---:|---|---|
| A. Network effects of a continuous dependent variable (section N) | 60 | nothing new: the covariate machinery of a discrete behavior (`netbeh`) already reads the live continuous behavior | 36 implemented (statistics equal siena07 on two data sets, two fits agree); 17 refused because siena07 itself throws a C++ exception / aborts; 7 refused because the statistic is not reproduced or not meaningful |
| B. Effects siena07 cannot evaluate or does not offer (other than A) | 18 | nothing can be matched: there is no reference | stay refused (documented) |
| C. GMoM statistics (section V) | 12 | a GMoM estimator for non-directed / two-mode / second-network / continuous cases, or a rule for statistics that RSiena reads past the last wave | open: see "left over" |
| D. Other | 4 | see below | `sameWXClosure` (two-mode + behavior) and `contUnspInt` implemented; `unspInt` (behavior part) and `wiener` open |


## A1. Continuous dependent variable, implemented (36; model type: network, covariate = the continuous dependent variable; default parameters, evaluation function)

Syntax: `nwsaom continuous, effects(netbeh:<lowercase shortName>)`. Difficulty: easy (name mapping, no plugin change).

| RSiena shortName | RSiena effect name | Variable type | Interaction context | Roles | Status before -> after |
|---|---|---|---|---|---|
| `altSqX` | <v1> squared alter | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `altLThresholdX` | <v1> left thr. (#) alter | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `altRThresholdX` | <v1> right thr. (#) alter | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `egoSqX` | <v1> squared ego | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `egoLThresholdX` | <v1> left thr. (#) ego | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `egoRThresholdX` | <v1> right thr. (#) ego | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `degAbsDiffX` | abs. (outdegree - <v1>) | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `degPosDiffX` | pos. (outdegree - <v1>) | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `degNegDiffX` | neg. (<v1> - outdegree) | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `diffX` | <v1> difference | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `absDiffX` | <v1> abs. difference | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `diffSqX` | <v1> diff. squared | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `egoDiffX` | <v1> ego * difference | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `altHigherEgoX` | sign(alt - ego) <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `higher` | higher <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `egoPlusAltSqX` | <v1> sq. ego and alt | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `simRecipX` | <v1> similarity x reciprocity | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `simXTransTrip` | transitive triplets <v1> similarity | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `sameX` | same <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `unequalX` | unequal <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `sameXRecip` | same <v1> x reciprocity | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `sameXOutAct` | outd. act.^(1/#) to same <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `diffXOutAct` | outd. act.^(1/#) to dif. <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `crossXOutAct` | outd. act.^(1/#) to same-diff <v1> | one-mode network | continuous variable | eval | NOT PLANNED -> **IMPLEMENTED** |
| `homXOutAct` | outd. act. to hom. <v1> (#) | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `altXOutAct` | outd. act. weight alt. <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `sameXReciAct` | rec.deg. act. to same <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `diffXReciAct` | rec.deg. act. to dif. <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `transTripX` | trans. triplets intermed. <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `homXTransTrip` | transitive triplets homog. <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `jumpXTransTrip` | transitive triplets jumping <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `homXTransRecTrip` | trans. rec. triads hom. <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `sameXCycle4` | 4 cycles (#) same <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `sameInXCycle4` | 4 cycles (#) same in-<v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `egoXaltX` | <v1> ego x <v1> alter | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |
| `egoXaltXRecip` | <v1> ego x <v1> alter x recipr. | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **IMPLEMENTED** |

## A2. Continuous dependent variable, refused: siena07 stops (C++ exception; `homXOutAct2` aborts R)

Nothing to compare with. Difficulty: not implementable as a match.

| RSiena shortName | RSiena effect name | Variable type | Interaction context | Roles | Status before -> after |
|---|---|---|---|---|---|
| `outXMore` | outd. to pos. <v1> more(#) | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |
| `inPopX` | ind. pop.^(1/#) weighted <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |
| `outPopX` | outd. pop.^(1/#) weighted <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |
| `inActX` | ind. act.^(1/#) weighted <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |
| `outActX` | outd. act.^(1/#) weighted <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |
| `sameXInPop` | ind. pop.(#) from same <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |
| `diffXInPop` | ind. pop.(#) from dif. <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |
| `homXOutAct2` | outd. act. to hom. <v1> (#) | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |
| `altDist2` | <v1> alter at dist 2 (#) | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |
| `totDist2` | <v1> tot alter at dist 2 (#) | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |
| `simDist2` | <v1> similarity at dist 2 | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |
| `simEgoDist2` | <v1> ego-alter dist 2 similarity | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |
| `sameEgoDist2` | <v1> ego-alter dist 2 same (#) | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |
| `altInDist2` | <v1> in-alter dist 2 | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |
| `totInDist2` | <v1> tot in-alter dist 2 | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |
| `simEgoInDist2` | <v1> ego-in-alter dist 2 similarity | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |
| `sameEgoInDist2` | <v1> ego-in-alter dist 2 same (#) | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |

## A3. Continuous dependent variable, refused: statistic not reproduced or not meaningful

`sameXTransTrip`, `diffXTransTrip`, `sameXTransRecTrip`, `diffXTransRecTrip`: siena07 counts 362/214 equal/different triplets on z rounded to halves where the exact comparison gives 174/402 (their sum, 576, agrees); no rounding or centring rule found. `IndTies`: -29.67 against -28.38 although equal for a discrete behavior. `avGroupEgoX`, `totGroupEgoX`: RSiena's statistic is always 0. Difficulty: needs reading of RSiena's C++ (covariate-effect value() for a continuous variable).

| RSiena shortName | RSiena effect name | Variable type | Interaction context | Roles | Status before -> after |
|---|---|---|---|---|---|
| `sameXTransTrip` | transitive triplets same <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |
| `diffXTransTrip` | transitive triplets diff. <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |
| `sameXTransRecTrip` | trans. rec. triads same <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |
| `diffXTransRecTrip` | trans. rec. triads diff. <v1> | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |
| `IndTies` | <v1> of indirect ties | one-mode network | continuous variable | eval | NOT PLANNED -> **NOT IMPLEMENTED** |
| `avGroupEgoX` | <v1> group-av. ego | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |
| `totGroupEgoX` | <v1> group-tot. ego | one-mode network | continuous variable | eval, endow, creation | NOT PLANNED -> **NOT IMPLEMENTED** |

## B. Effects siena07 cannot evaluate or does not offer (not continuous)

Difficulty: none possible (no reference). The group includes `RateX` of a continuous variable (siena07: "No individual covariate named z").

| RSiena shortName | RSiena effect name | Variable type | Interaction context | Roles | Status before -> after |
|---|---|---|---|---|---|
| `inPop_ego` | <dep>: indegree - popularity | two-mode network | - | eval, endow, creation | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `sameXOutAct` | outd. act.^(1/#) to same <v1> | two-mode network | constant covariate | eval, endow, creation | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `diffXOutAct` | outd. act.^(1/#) to dif. <v1> | two-mode network | constant covariate | eval, endow, creation | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `avGroupEgoX` | <v1> group-av. ego | two-mode network | constant covariate | eval, endow, creation | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `totGroupEgoX` | <v1> group-tot. ego | two-mode network | constant covariate | eval, endow, creation | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `sameXOutAct` | outd. act.^(1/#) to same <v1> | two-mode network | changing covariate | eval, endow, creation | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `diffXOutAct` | outd. act.^(1/#) to dif. <v1> | two-mode network | changing covariate | eval, endow, creation | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `homXOutAct2` | <dep>: outd. act. to hom. <v1> (#) | one-mode network | a behavior variable | eval, endow, creation | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `sameXOutAct` | outd. act.^(1/#) to same <v1> | two-mode network | a behavior variable | eval, endow, creation | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `diffXOutAct` | outd. act.^(1/#) to dif. <v1> | two-mode network | a behavior variable | eval, endow, creation | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `homXOutAct2` | outd. act. to hom. <v1> (#) | non-directed network | a behavior variable | eval, endow, creation | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `susceptAvCovar` | susceptibility to av. exp. by <v2> effect on rate <dep> | rate (behavior) | another network + a behavior variable | rate | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `infectCovar` | infection by <v2> effect on rate <dep> | rate (behavior) | another network + a behavior variable | rate | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `inRateInv` | effect 1/indegree on rate <dep> | rate (two-mode network) | - | rate | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `inRateLog` | effect ln(indegree+1) on rate <dep> | rate (two-mode network) | - | rate | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `RateX` | effect <v1> on rate | rate (one-mode network) | continuous variable | rate | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `minXAlt` | beh: alter's (<v2>) <v1> minimum | non-directed network | ?yyyyyy + ?zzzzzz | eval, endow, creation | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `maxXAlt` | beh: alter's (<v2>) <v1> maximum | non-directed network | ?yyyyyy + ?zzzzzz | eval, endow, creation | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |

## C. GMoM statistics (model type: gmm)

Difficulty: hard. Existing GMoM: directed one-mode (statistics of the end network, constant covariate, behavior, second network in multinet). Missing cases need (i) one-mode changing covariate: RSiena reads the covariate past its last wave (no reproducible target), (ii) non-directed + behavior / changing covariate: the non-directed GMoM path and the behavior estimator are separate code paths in `_nwsaom_gmm.ado`, (iii) `from/to/crprod` with a non-directed second network and `to_gmm` two-mode: multinet has no non-directed or two-mode GMoM, (iv) continuous: no GMoM in the SDE estimator.

| RSiena shortName | RSiena effect name | Variable type | Interaction context | Roles | Status before -> after |
|---|---|---|---|---|---|
| `egoX_gmm` | <v1> ego | gmm (one-mode network) | changing covariate | gmm | NOT PLANNED -> **NOT PLANNED** |
| `simX_gmm` | <v1> similarity | gmm (one-mode network) | changing covariate | gmm | NOT PLANNED -> **NOT PLANNED** |
| `to_gmm` | <dep>: <v1> to agreement | gmm (two-mode network) | another network | gmm | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `egoX_gmm` | <v1> ego | gmm (one-mode network) | continuous variable | gmm | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `simX_gmm` | <v1> similarity | gmm (one-mode network) | continuous variable | gmm | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `egoX_gmm` | <v1> ego | gmm (non-directed network) | changing covariate | gmm | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `simX_gmm` | <v1> similarity | gmm (non-directed network) | changing covariate | gmm | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `egoX_gmm` | <v1> ego | gmm (non-directed network) | a behavior variable | gmm | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `simX_gmm` | <v1> similarity | gmm (non-directed network) | a behavior variable | gmm | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `from_gmm` | <dep>: from <v1> agreement | gmm (non-directed network) | another network | gmm | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `to_gmm` | <dep>: <v1> to agreement | gmm (non-directed network) | another network | gmm | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |
| `crprod_gmm` | <dep>: <v1> | gmm (non-directed network) | another network | gmm | NOT IMPLEMENTED -> **NOT IMPLEMENTED** |

## D. Other

| RSiena shortName | RSiena effect name | Variable type | Interaction context | Roles | Status before -> after |
|---|---|---|---|---|---|
| `unspInt` | <dep>: unspecified interaction effect | one-mode network | - | eval, endow, creation | PARTIAL -> **PARTIAL** |
| `sameWXClosure` | mixed <v1> closure same <v2> | two-mode network | another network + a behavior variable | eval, endow, creation | NOT IMPLEMENTED -> **IMPLEMENTED** |
| `wiener` | wiener (<v1>.<v1>) | continuous behavior | continuous variable | eval | PARTIAL -> **PARTIAL** |
| `contUnspInt` | behavior <dep>: unspecified interaction | continuous behavior | - | eval | NOT PLANNED -> **IMPLEMENTED** |

## Left over and why (for the owner)

1. **`wiener` (partial, fixed at 1).** The one-period SDE with a free Wiener parameter: RSiena's `wiener` effect is `include = FALSE, fix = TRUE, initialValue = 1` and the scale parameter is estimated per period; what RSiena does when `wiener` is switched on (identification with one period, whether the scale parameter is then fixed) needs a reading of RSiena's C++ and a design decision on the syntax (`zeffects(wiener)`?).
2. **`unspInt` (partial).** Interactions of network effects work (`interact()`); interactions between behavior effects and the endowment/creation roles are not available. A design question on syntax and roles, no new RSiena evidence gathered.
3. **GMoM rows (12).** One-mode changing covariate (2 rows, not planned: RSiena's own targets differ between runs). Non-directed: `egoX_gmm`/`simX_gmm` with a changing covariate or a behavior (4 rows; in RSiena an `includeGMoMStatistics` with a behavior covariate in a non-directed network gave no GMoM effect in a quick probe, so the reference itself must be clarified first), `from_gmm`/`to_gmm`/`crprod_gmm` (3 rows: `nwsaom multinet` has no non-directed member). Two-mode `to_gmm` (1). Continuous (2). All need a GMoM variant of the respective estimator: design decision (is GMoM wanted beyond the directed one-mode case at all?).
4. **Continuous, not reproduced (7 rows)**: `sameXTransTrip`, `diffXTransTrip`, `sameXTransRecTrip`, `diffXTransRecTrip`, `IndTies` are now IMPLEMENTED (second round, RSiena source read: int truncation of the centred difference, mean of wave means, ego not counted in IndTies; targets equal siena07). `avGroupEgoX`, `totGroupEgoX` stay refused (RSiena returns 0).
5. **Refused because siena07 cannot evaluate them (35 rows incl. the 17 of section A)**: nothing to match; nwsaom refuses with a message. Owner decision only if a deliberate deviation from "match RSiena" is wanted (for example offering `inPop_ego` in a two-mode network with the natural definition).
6. **`contUnspInt`, `sameWXClosure` (two-mode + behavior), 36 continuous effects:** done on this branch.

## Branch notes

- Branch `gap-effects` (worktree of origin/main 7a0780c). New plugin code (protocol 411, interaction of continuous effects) exists only for macOS; push triggers the CI that builds Linux and Windows. The last commit holds the rebuilt macOS plugin and the Mata libraries (Stata 17) and can be dropped and rebuilt on the release side.
- Counts quoted publicly (website: 1,107 of 1,201, RSiena 1.6.6) become 1,145 of 1,201 once this is released. The `docs/` copy of the inventory is regenerated with `update_inventory.py`; `manual/gen_*.tex` with `manual/build_effects.py`.
- Collision with `nwsaom-history`: yes. A dry merge (`git merge-tree`) reports conflicts in CHANGELOG.md, docs/DECISIONS.md, the inventory files (`rows.json`, `update_inventory.py`, the generated `.md`/`.csv`, `manual/gen_*.tex`), `native/saom_sim.c`, `unw_saom.do` and the binaries `lib/*.mlib` and the plugin; `nwsaom.sthlp` merges. The text conflicts are small; the binaries must be rebuilt after the merge (Stata 17, `make macos`), and the inventory regenerated with `update_inventory.py` (both branches add UPDATES entries).
