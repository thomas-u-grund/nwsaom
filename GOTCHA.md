# Gotchas of nwsaom

Known, already diagnosed pitfalls. Entries copied from the nwcommands notes at the time of the split; some mention the core package.

## Merged line: plugin protocol 151 (groups 144 + structural codes 150)

Groups need plugin >= 144 (`ver < 151` check in `SaomNetCtxInit`) and the structural codes >= 150; the merged plugin reports 151. Groups together with structural codes need plugin >= 450 (the sampler used the group alternatives and ignored the free-alternative lists of the codes; symptom: unconditional rates 30-40 percent too low and fixed dyads still chosen, no error); `SaomStructGroups()` (called in `_nwsaom_groups build`) rewrites the store of the codes from the waves of `waves()` to the virtual waves of the glued chain, `SaomStructGroupBegin()` cuts it to one group for the estat commands. `estat gof/simulate` read the observed graph through `SaomStructObsDense(<graph name prefix>...)` with the group prefix `__nwsaom_gofg_G`.

## groups() with a two-mode network: group variable on every node, plugin lists, stale externals (2026-12-12, protocol 480)

The group variable of a two-mode fit has a value for EVERY node (actors and events); `SaomGroupsId()` is a node vector, `e(groupn)` / `e(groupn_events)` are cut from it by `__nwsaom_tm_isactor` (`SaomGroupsTmSizes()`). In the plugin the alternatives of an ego with groups are `gfr_off/gfr_j` (the other nodes of the group); they must also drop the structural (fixed) dyads, and they can only be built after the structural dyads of the BATCHSETUP are known (they come in a frame after the attribute columns): building them earlier silently gave actor-actor alternatives (rates 1.5 instead of 3.5, density -5.8 instead of -2.2, no error). In the chains of `saom_bayes.c` the two-mode ego list `B->egos` holds the actors of ALL groups: with groups use `bego()` / `pact` (`B_TMEGO`), and leave the events (no free alternative) out of `pact`. The two-mode Method-of-Moments branch of `nwsaom.ado` passed `J(0, 0, 0)` as presence matrix: with groups it has to pass `__nwsaom_presentmat`. Observed statistics of ONE group are not `stat(glued graph)`: cut them out as `stat(end wave) - stat(end wave with the ties of the group's block removed)` (valid for tie-count statistics; the isolate statistics outiso, antiiniso start at the number of isolated actors of the emptied block). `capture mata: mata drop A B` stops at the first name that does not exist and drops nothing else: drop externals one per line (a stale `__nwsaom_tm_isactor` made a later one-mode groups fit think it was two-mode). Single-group `nwsaom ml` on a two-mode network can give an inflated rate in one period (existing, see DECISIONS 131).

## Which constants are per group in RSiena (and here)

`averageInDegree`/`averageOutDegree` (recomputed by `NetworkLongitudinalData::calculateProperties()` from the group's own networks over all its waves), `structmean` and `balmean` (from the group's data object) are PER GROUP in `siena07`; the group-level attributes set in `sienaGroupCreate()` serve the report only. A term whose constant comes from the data must therefore get one value per group: `td.decay` through `SaomGroupsRegister()` (kind 2, `p1` per period) or, for a term with a dummy attribute column (`ownx()`), a per-period `attrpd`. The Mata twin of the observed statistic is evaluated on the whole glued graph, so a statistic that contains the number of actors (`inStructEq`) needs the group size in Mata (`stat_saom_nat`) as in the plugin (`g->grpn`), or the targets and the simulated statistics disagree and phase 2 diverges.

## Group postestimation works by subsetting the saved model in place

After a fit with `groups()` the externals `__nwsaom_group*` are removed at the end of the call; `SaomGroupsKeep()` first copies them to `__nwsaom_gk_*`. `estat gof/simulate/importance` run per group through `nwsaom_gof_groupbegin` (builds `__nwsaom_gofg_G<q>`, calls `SaomModelSubsetBegin`) and must always end with `SaomModelSubsetEnd` or the saved model stays cut to one group. The wrappers call `nwsaom_estat <sub>, grp(#)` (cross-file ado programs get evicted; reach them through the dispatcher). Covariates with missing values are imputed by the overall mean in the group fit but by the group mean in a single-group fit, so only structural effects agree exactly with the group fitted alone.

## Mata libraries must be built with the OLDEST supported Stata (Stata 17), never a newer one

The 2026-10-25 releases (core 3.5.0, nwsaom 1.0.7, nwergm 1.2.0, nwdynam 1.1.0, nwrem 1.0.5) shipped `.mlib` files built with Stata 18.
A Stata 17 user got `nwwebuse florentine` -> `<istmt>: 3499 nws_create() not found`, even from a clean install: Stata 17 lists the
library (`mata mlib query`, `mata describe using lnwcommands` work) but silently ignores its contents. The only trace is
`mata which nws_create()`: "(nws_create() in lnwcommands, compiled by Stata 18.0, is too new to be run by this version of Stata and so
was ignored)". The reverse is fine: Stata 18 reads libraries built by Stata 17. So build with the oldest supported Stata (currently 17).
`lib/build.do` of every package stops when `c(stata_version)` is higher than 17 (`NW_ALLOW_NEWER_STATA=1` overrides, for libraries that
are never released). The only reliable check of a release candidate is to run a
command in Stata 17 against the built library. The core has `_nwlibcheck.ado` (called by `unw_defs` and the commands that do not call it) which turns the
failure into a readable message with exit 3499. An OLD library in the user's PLUS folder (for example from a Sep 2026 install) shadows
the new one and gives r(3021) or other class errors; the message tells the user to `ado uninstall nwcommands` first.

## `nwsaom`'s native backend can leave state that crashes a later, unrelated `nwsaom` call (not reproducible since 1.10.2)

Found while building the SAOM chapter's own convergence-workflow example: in one continuous Stata
session, fitting a multi-wave structural model (`nwsaom, waves(...) outdegree reciprocity transtrip
nodematch(...)`), then running `estat gof` on it, then attempting an unrelated co-evolution fit
(`nwsaom, wave1(...) wave2(...) ... behavior(...) linear avsim`) crashes the co-evolution call with
`variable vbeh not found` / `st_store(): invalid Stata variable name` — a raw Mata-level error, not
the clean, documented `SAOM estimation diverged during phase 2...` message the identical
co-evolution command produces when run in a fresh Stata process, or even in the same process
without that specific `estat gof` call first.

Bisected across roughly a dozen isolated repro attempts (see the SAOM chapter's own build session
for the trail): the trigger needs *both* a preceding `estat gof` call on a multi-wave/structural
fit *and* a distinct-shaped `nwsaom` call afterward — plain repeated `nwsaom` calls alone (even
five or six in a row, even using `theta0()` restarts) never reproduce it; nor does `estat gof` on a
plain two-effect model followed by co-evolution. Confirmed the corruption isn't one-directional
either: running the co-evolution call (even one that only reaches the clean divergence path) before
a later plain multi-wave `nwsaom` call can *also* poison that later call instead (`variable a1 not
found`). `nwsaom.ado` documents a deliberate "one persistent Mata object per wave" convention
(around its own line ~1490) for performance, backed by a compiled `native/saom_sim.c` plugin; the
most likely mechanism is that this persistent per-wave object isn't fully invalidated/rebuilt when
the *shape* of the fit changes (network-only vs. co-evolution) between calls, especially after a
call that takes a non-standard exit path like `estat gof`'s own simulation or a divergence.

**Status (GitHub issue 12 of nwcommands, closed 3 December 2026): not reproducible any more.** No release
names a fix for it. The repro above, run with nwcommands 3.43.2 and nwsaom 1.10.2 (Stata 17), ends with a
converged co-evolution fit and no Mata error, so the crash was probably removed by one of the changes in the
native plugin or in the handling of the persistent per-wave Mata objects between the release that found it and
1.10.2; which change is not known. The mechanism described above was never confirmed. If it appears again,
reopen the issue with the exact command sequence, the Stata version and the versions of both packages.

**Workaround used while it was open** (no longer needed for the repro above, still harmless): run the co-evolution
fit before any `estat gof` call or in its own Stata process. The SAOM chapter's do-file keeps the command order
it was written with for this reason.

**If it comes back**: start from `dev/`'s SAOM cross-check scripts (`dev/dynam_unit*_crosscheck.*` show the pattern
for isolating a native-backend discrepancy) and make the minimal repro above (`waves()` fit with `transtrip`
+ `nodematch()`, then `estat gof`, then any `behavior()` fit) a permanent regression test before touching
`native/saom_sim.c`.

## `nwsaom` co-evolution: rates were never estimated; cross statistics must be lagged (fixed 2026-09-30)

With `behavior()` there are two dependent variables, so RSiena uses UNCONDITIONAL Method of
Moments: every period's network rate and behavior rate is an ordinary MoM parameter, estimated
with the others in phases 1-3. The rate statistics are DISTANCES from the period's starting
observation: differing dyads (network), sum of |z_end - z_start| (behavior). `nwsaom` instead kept
both rates at their closed-form starting values (the conditional shortcut that is fine for a
network-only fit) and only reported t-ratios on the number of toggles, which is not the distance.
On s50 the behavior parameters ran away (linear shape -40, SE 274). The help text even claimed
this was RSiena's default for 2+ dependent variables; it is not. Now `SaomEstimateRMCoevMulti()`
estimates `(thetaNet, thetaBeh, net rates, behavior rates)` jointly, rate score =
ministeps/rate - active actors; `SaomEstimateRMCoev()` is a one-period wrapper.

Three further RSiena mismatches surfaced while matching RSiena's per-period targets
(`ans$targets2`) on s50, each invisible without that comparison:
- Statistics linking the two variables are LAGGED: a behavior-dependent network effect uses the
  START-of-period behavior, a network-dependent behavior effect (avAlt, avSim) the START-of-period
  network, for targets and simulated statistics alike. We used end-of-period values.
- avAlt is CENTERED in RSiena (statistic and ministep change): `(z_i - zbar) * avg_j (z_j - zbar)`.
  The uncentered version is a different model, not a reparametrization.
- There was no selection effect on the co-evolving behavior: `simcov()` reads a fixed covariate.
  New `behsim` = RSiena's simX(behavior), centered by the behavior's similarity mean, reading the
  CURRENT simulated behavior (the simulators keep `td.attr` in step: `SaomBehSimSync()`).

After the fix nwsaom matches RSiena on s50 within a fraction of an SE for every parameter, 3 and 2
waves (`cscripts/test_nwsaom_coev_rsiena.do`). **Lesson:** compare per-period TARGET statistics
with RSiena before comparing estimates; a target that differs pins the bug to a definition, not to
the optimizer.

Network-only fits had the same flaw in a milder form; fixed 2026-10-01, see "`nwsaom` network-only
rates" below.

## The saom_sim plugin: a stale installed copy in PLUS used to win over the repo's own (fixed 2026-09-30)

`SaomNativePluginPath()` used to try `findfile("saom_sim_macos.plugin")` first, which finds a `net
install`ed copy in PLUS before the checkout's `lib/plugins/<os>/` one. Running from a checkout then
silently exercised an OLD binary. Two real consequences on 2026-09-30: the baseline
`test_nwsaom_native.do` run hung in `saom_test_native_cycle4_equiv`, and the new co-evolution
estimator, which needs plugin protocol >= 3 (`__saom_native_version`, checked by
`SaomNativePluginVersion()`), fell back to the pure-Mata simulator: the s50 three-wave model took
over 10 minutes (two waves: 1,038 s) instead of 5 s. The lookup now prefers the plugin next to the
`nwsaom.ado` being run and only then `findfile()`; after a real net install there is no
`lib/plugins/` next to `nwsaom.ado`, so nothing changes there. The unix/windows binaries are rebuilt
by CI, not locally: until then they report an older protocol and co-evolution runs (correctly, but
slowly) in Mata on those platforms. Other plugins (`ergm_mcmc`, `nwgraph`, `dynam_sim`) still use
the old findfile-first order.

Timing, s50 three-wave model (`outdegree reciprocity transtrip behsim` / `linear quadratic
avalt`), native path: 5.0 s (phase 1 0.07 s, phase 2 3.2 s, phase 3 1.6 s; 6,014 simulated periods
at 0.7 ms each, almost all of it the C ministep loop; a plugin call itself costs about 0.01 ms).
The lagged behavior statistics were computed in Mata at first (0.5 ms per period, 3 s per fit) and
now come from the plugin (`__saom_native_statbehlag%d`).

## `nwsaom` multiplex: rates fixed, crprod not lagged (fixed 2026-10-01)

`SaomEstimateRMCoevNetNet()` held both rates at their closed-form starting values, like the
network+behavior estimator before 2026-09-30, and evaluated `crprod` (a tie of network 1 where
network 2 has one) with the other network's END state. RSiena estimates both rates by unconditional
MoM and lags the cross-network statistic: its targets on a two-network s50 example are
`sum(x1(t2) * x2(t1))` (43) and `sum(x2(t2) * x1(t1))` (66). Now the estimator runs on
`SaomRMCore()` with `(theta1, theta2, rate1, rate2)`; the NN branch of `native/saom_sim.c` returns
per-network ministep counts, end-vs-start distances and lagged crprod statistics (protocol 5). On
that example (`cscripts/test_nwsaom_multiplex.do`) every parameter agrees with RSiena within 0.06
SE. The 6-actor toy networks the ado-level test used before cannot identify the model.

## Plugin programs defined inside nwsaom are not the ones a do-file defines (found 2026-10-01)

`program saomnativesim, plugin using("other.plugin")` typed in a do-file does NOT make nwsaom use
`other.plugin`: the plugin program nwsaom's own Mata code defines (via `stata("capture program
saomnativesim, plugin using(...)")` while the ado-file runs) is a separate definition, and a
`plugin call saomnativesim` from the do-file afterwards even reports "unrecognized command". Two
"old vs new plugin" comparisons and a pinned-baseline benchmark silently ran the checkout plugin
before this was noticed (a static call counter in a profiling build showed calls=1). To choose a
plugin file for testing or benchmarking, set the Mata external `__nwsaom_saom_plugin` to its path;
`SaomNativePluginPath()` returns it when set. Likewise, a diagnostic `plugin call` (e.g. a
profiling dump) must be issued from inside the same Mata code path, not from the do-file.

## nwsaom threads: results must not depend on the number of cores (2026-10-01)

The batch entry points (`BATCHSETUP|`/`BATCHRUN|`/`BATCHCLEAN|` in `native/saom_sim.c`) keep the
periods' starting data resident in the plugin between calls (static `batch_state`; freed by
`SaomBatchCleanup()`), and run K replicates x P periods on worker threads. Unit (k, pd) seeds its
own RNG from (seed, k, pd), and per-replicate sums over periods are formed after the join in a
fixed order, so `cores(1)` and the default give bit-identical results (checked on six benchmark
models). Worker threads call only `simulate_period()`, which touches no Stata API and no mutable
statics (`saom_behsim_range` is set before the threads start). Keep it that way: any new term
that caches state in a static breaks thread safety. Outputs come back through a frame
(`__saom_batch_out`), not a Stata matrix: Stata/BE matrices are limited to 800 rows, below k3 =
1000. For small networks, phase-2 steps run single-threaded (waking threads costs more than a
50-actor simulation); that choice does not affect results. The new random streams changed results
for a given seed relative to 2332434: the 6-model RSiena validation moved from max |diff|/SE 0.19
to 0.17 (mean 0.06 both). Only the macOS plugin is rebuilt locally; the Windows build uses Win32
threads (`#if defined(_WIN32)`), untested here until CI builds it.

## `nwsaom` network-only rates: fixed during estimation, refined afterwards (fixed 2026-10-01)

`SaomEstimateRM()`/`SaomEstimateRMMulti()` held the rate at RSiena's closed-form STARTING value
(`n*(0.2 + 2*distance)/(n*(n-1)+1)`) throughout phases 1-3 and only replaced the REPORTED rate
afterwards by a conditional-simulation estimate. The effects were thus estimated from simulations
with about 14% too few ministeps, 0.3-0.6 SE off RSiena (reciprocity too small, gwesp too large),
stable across seeds. Now both, and the multiplex estimator, call `SaomRMCore()` with the rates as
ordinary MoM parameters (statistic: dyads in which the simulated end network differs from the
period's start; score: ministeps/rate - active actors), RSiena's `cond = FALSE`. Validation (six
models on s50, five seeds each; reference numbers in `cscripts/test_nwsaom_rsiena.do`): every
parameter within 0.06 SE of RSiena's unconditional estimates. Things found on the way:

- **RSiena's DEFAULT for a single network is conditional estimation, and its conditional and
  unconditional estimates differ by up to 0.3 SE** (outdegree more negative, reciprocity larger
  under `cond = TRUE`; seed-to-seed SD about 0.005). Matching RSiena "default output" and matching
  RSiena "unconditional" are not the same target; nwsaom matches the latter.
- **Simulation seeds were passed to the plugin as `strofreal(seed)`, i.e. `%9.0g`, four
  significant digits.** With K=1 batch calls in phase 2 the simulated distances came out biased
  (mean deviation -1.2 instead of +0.35 over 5000 calls at fixed parameters, 7 SE), which pushed
  the estimated rate up by 0.1 (rate t-ratio +0.13 on average). All seed arguments now use
  `%12.0f`. nwergm had the same bug (`unw_ergm.do`, the MCMC seed, and theta, term parameters and
  observed statistics sent with the default `%9.0g`); fixed the same way on 2026-10-01 (seed
  `%12.0f`, reals `%25.17g`).
- **Starting values matter more once the rate moves.** RSiena starts outdegree at a data-derived
  value (`getNetworkStartingVals()`, now `SaomOutdegreeStart()`) and ends phase 1 with a partial
  quasi-Newton step (`phase1.2`); nwsaom did neither. From outdegree = 0 the network explodes in
  phase 1 and the Jacobian is useless; outdegree + isolatenet on the isoiso data diverged. Both are
  in now (network-only; co-evolution unchanged).
- **Network endowment/creation statistics were not RSiena's.** The statistic was the effect's
  statistic on the lost-/gained-ties network, which for reciprocity counts dyads lost/gained in
  BOTH directions (14/10 on s50) instead of RSiena's lost ties reciprocated at the start (-35) and
  gained ties reciprocated at the end (27); the endowment sign was also flipped (its phase-1
  derivative came out negative - the "persistently negative outdegreeendow diagonal" of unit 169).
  With a fixed rate the fits "converged" anyway; with the rate estimated they diverged.
  `outdegreeendow`+`outdegreecreation` cannot be estimated with the rate at all (lost + gained ties
  = the rate's distance statistic, RSiena: singular covariance) and are now refused.
- The non-positive-derivative safeguard now FIXES the parameter (no updates, SE 0), as RSiena
  does; a decoupled but still-updated parameter drifted and, with the rates estimated, dragged a
  rate to 70+ (glacially slow simulations).
- `cscripts/test_nwsaom_multiplex.do` did `cd` to the main checkout and so tested that checkout's
  Mata code from any worktree; it now runs from the repository root like the other cscripts.
- The ado smoke tests ran on 6-actor toy networks that cannot identify a model once the rate is
  estimated (RSiena stops with thetaBound on them under both estimators); they now use glasgow.


## `nwsaom, symmetric`: BAGREE rule, symmetric scores, ratecov actor draw (fixed 2026-10-01)

Checked against RSiena's pairwise model types on symmetrized s50 (joint = modelType 6, force = 4,
agree = 5). Three things were off in the B-family branch of `native/saom_sim.c`: (1) BAGREE used
`sigma(-u_alter)` for the alter; RSiena's `calculateSymmetricTieFlipProbabilities()` computes
`1/(1+exp(u))` for u > 0 and `exp(u)/(1+exp(u))` otherwise, i.e. `sigma(-|u|)` - reproduced as is
(density -2.44 before, RSiena -1.08, now -1.08); (2) the ministep scores used only the initiating
actor's change statistic, so BJOINT standard errors were twice RSiena's; the scores are now RSiena's
(`accumulateSymmetricModelScores()`); (3) with `ratecov()` the acting actor was drawn uniformly,
so the covariate only rescaled the rate - with the rate estimated the two raced off together.
Effects and SEs now agree with RSiena within 0.01 SE. The rate is per actor in nwsaom and per pair
in RSiena (ratio about 27-29 on these data, depending on the rule - not a clean constant; not
chased).

## `nwsaom` e(tratio) was not on RSiena's scale (changed 2026-10-01)

`e(tratio)`, `e(rate_tratio(s))` and the co-evolution/multiplex t-ratios were mean / (sd/sqrt(k3)),
i.e. about 31.6 times RSiena's convergence t-ratio (mean / sd) with k3(1000). Compared with
RSiena's 0.1 threshold (a book example did) they flagged every converged fit. All of them are now on
RSiena's scale (`e(tratio)` = the effect columns of `e(tconv)`), and every fit prints the whole
`e(tconv)` table plus `e(tconv_max)` below the coefficients.

## `nwsaom` conditional estimation is the default for network-only models (2026-10-01)

RSiena's `initializeFRAN()`: `cconditional <- !maxlike && (number of dependent variables == 1)`,
and not with composition change. nwsaom follows that: network-only fits are conditional unless
`unconditional` is given; co-evolution and multiplex fits are always unconditional; `present()`
that restricts an actor switches a network-only fit to unconditional. Conditional mode simulates
each period at rate 1 until the distance from the start reaches the observed distance
(`EpochSimulation::runEpoch()`: checked after every step, so at least one step; missing dyads not
counted; symmetric networks in steps of two); the rate is the mean phase-3 time and its reported
"SE" the SD of those times (`terminateFRAN()`). Details that matter for matching RSiena:
- The distance must exclude missing dyads and count symmetric changes twice in the plugin's
  conditional mode too (protocol 6); protocol 5 counted every toggle.
- RSiena's conditional and unconditional estimates differ by up to 0.3 SE on s50; each nwsaom mode
  matches its RSiena counterpart within 0.07 SE (`cscripts/test_nwsaom_rsiena.do`).
- For the symmetric (pairwise) model types RSiena's conditional rate is per pair: nwsaom's
  per-actor rate divided by n - 1. RSiena's UNCONDITIONAL pairwise rates are on yet another scale
  (about 1.8 times its conditional ones on s50); not chased.
- `outdegreeendow`+`outdegreecreation` stays refused: lost + gained ties is the distance that
  conditional estimation holds fixed, and RSiena's covariance is singular under both estimators.
  `linearendow`+`linearcreation` (co-evolution) is refused for the same reason (behavior distance).

## nwsaom: everything runs in the plugin (protocol 11, 2026-10-01)

Formerly Mata-only, now native (and threaded), certified against the Mata simulator at fixed
parameters (test_nwsaom_native.do) and against RSiena (5 seeds, cond/uncond, within 0.1 SE):
network endowment/creation (gating + RSiena's endowment/creation statistics computed in C),
structural() fixed dyads (excluded from the actor's alternatives), three-way interact()
(TERMCODE_INTERACT3), behavior endowment/creation (gating + statistics as Mata), the threaded batch
path for ratecov() (statistic and score per covariate in C) and non-directed models, estat gof for
co-evolution (before always Mata) and for endowment/creation/structural/ratecov/present/non-directed
fits (before, network gof simulated the plain model). Limits MAXTERMS 256, MAXATTR 128, MAXBEHTERMS 64.
Timings on glasgow (seed 1, before -> after): reciprocity endowment/creation 58.6 -> 0.21 s;
structural() 42.1 -> 0.17 s; three-way interaction 227 -> 0.29 s; co-evolution with quadratic
endowment/creation 118 -> 0.45 s; ratecov() two covariates 3.5 -> 0.27 s; joint + ratecov() 3.3 ->
0.21 s. Mata remains only as the fallback (no plugin for the platform, an older plugin, more than 256
effects); e(engine) shows which ran.
estat mems now simulates the fitted model the same way. Open: the multiplex command offers only
outdegree/reciprocity/crprod (all native already, not threaded). Pre-existing, found while porting (C reproduces
Mata): the behavior endowment/creation STATISTIC was the linear one for every term - fixed, see
"behavior endowment/creation splits" below.

## nwsaom two-way interactions had the wrong sign on tie withdrawals (fixed 2026-10-01)

RSiena's interaction contribution is the product of the components' contributions for creating the
tie (NetworkInteractionEffect::calculateContribution()), negated once when the tie exists
(NetworkVariable::calculateTieFlipContributions()). nwsaom multiplied the components' SIGNED
changes, so for two components a withdrawal got +c_A*c_B instead of -c_A*c_B (Mata
change_saom_interact() and the plugin's saom_eval_change(); three-way products happened to have the
right sign). On glasgow, `samex(smoke1) interact(samex#reciprocity)` then stopped in phase 3
(r(505)) while RSiena estimates it (interaction 0.07, SE 0.53), and `egox#reciprocity` was off.
Fixed in both; the plugin's interaction runs natively from protocol 10 only (older plugins: Mata).
Validated: sameX x recip and egoX x recip, 5 seeds, cond/uncond, all within 0.05 SE of RSiena.

## nwsaom covariate effects take varlists; simx() centred (changed 2026-10-01)

`samex()/nodematch()`, `egox()/nodeocov()`, `altx()/nodeicov()`, `nodecov()`, `simx()/simcov()` and
`ratecov()` took ONE variable each, which made realistic models (homophily on several attributes,
ego/alter/similarity on several covariates) impossible. Each now takes a varlist: one term and one
coefficient per variable, named `<effect>_<variable>` with the option's spelling (`samex_smoke1`);
single-variable names are unchanged. Order in e(b)/theta0(): effect types in their fixed order,
variables as listed. `ratecov(varlist)`: one coefficient per variable (w_i = exp(sum b_k x_ik)),
`ratecovcoef(numlist)`, e(ratecoefs)/e(ratecoefs_se)/... matrices (scalars e(ratecoef) etc. kept for
one variable); plugin protocol 9 passes K covariates (K = 1 is the old layout).
`interact()` resolves components by coefficient name (`samex_smoke1#transtrip`); the instance index
is stored in the interaction's td.levels, so SaomNativeSetup() finds the right term when an effect
type occurs several times (before, the first instance by type name). An effect type that occurs
several times must be named by variable (error otherwise).
`simx()` is now centred by the similarity mean over all ordered pairs, as RSiena's simX
(`rangeAndSimilarity()`); this changes the outdegree coefficient of simx models (simx's own
coefficient is unchanged). The plugin gets x/range and the mean (protocol 9; older plugins: Mata).
Plugin limits raised: MAXTERMS 32, MAXATTR 24 (larger models fall back to Mata).
Validated against RSiena (5 seeds, cond/uncond) - see nwsaom_remarks "Covariate effects for
several variables": all within 0.07 SE. (Covariates are now centred by default, see "covariates are
centred" below.)

## nwsaom conditional estimation could run forever; e(engine) (changed 2026-10-01)

A conditional simulation runs until the simulated distance reaches the observed one. When the
Robbins-Monro estimates diverge (e.g. `interact(samex#transtrip)` on glasgow, an interaction RSiena
itself rejects - "must be at least one ego or both dyadic effects"), that distance may never be
reached and the native plugin (or Mata) looped indefinitely at 100% of one core. This looked like
a silent fallback to Mata, but the model ran natively. Now, as RSiena ("Unlikely to terminate this
epoch: more than 1000000 steps"), a period is abandoned after 10^6 ministeps and nwsaom stops
with a clear error (r(498)) - within 2 seconds for that model.
To make the simulator visible: e(engine) is "native" or "mata", e(engine_why) gives the reason, and
a note follows the output when it is Mata. `antiiso` and `isolatepop` had no termcode and ran in
Mata; they are now native (protocol 9). cscripts/test_nwsaom_engine.do asserts e(engine)=="native"
for one model per effect family and path.

## nwsaom: undirected / tie-symmetric waves are a non-directed relation; default model type forcing (changed 2026-10-01)

nwsaom refused networks declared undirected ("store the data as directed ... and use symmetric").
RSiena treats a symmetric one-mode dependent network as non-directed automatically, and its default
model type for it is 2, AFORCE (`initializeFRAN()`: `z$modelType[(z$modelType == 1) & symms] <- 2`),
a unilateral-initiative type nwsaom did not have (it had only the pairwise B types 4-6, default
joint = 6). Now:
- undirected waves, or directed waves that are all tie-symmetric, are modeled as non-directed
  without `symmetric` (tie-symmetric directed waves stay directed with `reciprocity`, `waves()`,
  `behavior()` or endowment/creation effects, with a note); undirected waves mixed with asymmetric
  directed ones, and `symmetric` with asymmetric directed waves, are errors;
- `symtype()` adds `forcing` (modelType 2, AFORCE, the new default also for `symmetric`) and
  `confirmation` (3, AAGREE), and accepts RSiena's modelType numbers; `e(modeltype)` is returned.
  Both follow `NetworkVariable::makeChange()`: the directed multinomial choice, then the tie changes
  in both directions; AAGREE: a new tie only if the alter confirms, probability sigma(alter's utility),
  scores as `addAlterAgreementScores()` (RSiena's confirmation step for the no-change option, which
  changes nothing, is left out). Rate: per-actor, RSiena's. Plugin protocol 8 (native only, as the
  B types).
- Validated (glasgow 1-2 symmetrized, declared undirected; density; density + sameX(smoke1);
  cond/uncond; 5 seeds): all within 0.06 RSiena SE. RSiena's default run equals modelType 2.
- Plain `symmetric` without `symtype()` now gives forcing, not joint: results of earlier
  `symmetric` fits change unless `symtype(joint)` is added.

## Symmetric nwsaom models report the rate on RSiena's scale (changed 2026-10-01)

`e(rate)` of a `symmetric` fit used to be the per-actor rate rho (about 14.7 on glasgow waves 1-2
symmetrized). RSiena's pairwise model types give each actor the basic rate lambda and pairs the rate
lambda^2 (total rate (sum lambda_i)^2 - sum lambda_i^2, `DependentVariable::calculateRates()`), so
lambda^2 = rho/(n-1). `e(rate)` is now RSiena's: unconditional lambda = sqrt(rho/(n-1)) (0.55; SE by
the delta method), conditional the mean time at basic rate 1, nwsaom's time/(n-1) (0.30; RSiena's
`terminateFRAN()` reports the time, which is on the lambda^2 scale). `e(rate_actor)` keeps rho,
`rate0()` takes RSiena's scale, `estat gof` simulates with `e(rate_actor)` and the pairwise ministep
(`e(symtype)`). With `ratecov()` the alter is now drawn by the covariate as in RSiena (it was
uniform), with RSiena's total rate (plugin protocol 7). Validated for joint/force/agree, conditional
and unconditional, 5 seeds: all within 0.1 RSiena SE except one conditional ratecov coefficient
(0.13). RSiena's own default start for these rates is on the per-actor scale (5.6) and its
unconditional estimation then often fails; the references start the rate at 0.5.

## nwsaom covariates are centred by default; RSiena's effect names (changed 2026-10-01)

RSiena's `coCovar()` is `centered = TRUE` by default: the values are stored minus their mean
(missing values imputed by the mean), so egoX, altX, egoPlusAltX and RateX use centred values (sameX
is unaffected, simX has its own similarity mean). nwsaom used the raw values, so with an uncentred
covariate the outdegree coefficient (and the rate) differed from RSiena's although the covariate
coefficients agreed. nwsaom now centres egox/altx/nodecov/ratecov covariates (`SaomCovPrep()`),
`nocenter` keeps the raw values; `e(covmeans)` and `e(centered)` are returned and the means are
listed under the table, with RSiena's effect names for the covariate, interaction and behavior
effects (`e(rsiena_labels)`, all coefficients in e(b) order). Results of earlier fits with an
uncentred egox/altx/nodecov/ratecov variable change in outdegree (and rate/ratecov intercepts);
the coefficient names are unchanged. Validated with raw variables (glasgow, realistic model with
gwesp, transrectrip, inPopSqrt, outAct, sameX, egoX/altX/simX of alcohol1; cond/uncond, 5 seeds):
all coefficients including outdegree within 0.07 RSiena SE; RateX of two raw covariates within 0.03.

## nwsaom behavior endowment/creation splits were not RSiena's (fixed 2026-10-01)

`SaomBehaviorPatchEndowCreation()` gave every split the linear statistic (sum of decreases or
increases). RSiena (`StatisticCalculator::calculateBehaviorStatistics()`): with c = current -
overall mean and d = initial - current (0 if missing), endowment = sum over actors with d_i > 0 of
the effect's egoEndowmentStatistic, creation = -endowment(-d). linear: -d_i; quadratic:
c_i^2 - (c_i + d_i)^2; avAlt: (c_i sum_j c_j - (c_i + d_i) sum_j (c_j + d_j)) / outdeg_i; avSim:
(sum_j |c_j - c_i| - sum_j |c_j + d_j - c_i - d_i|) / n_i over non-missing alters, all on the
period's starting network. Mata and the plugin (protocol 12) now compute these. Co-evolution phase 1
also follows RSiena's rule for a non-positive derivative (repeat with more runs, then fix the
parameter): RSiena fixes avSim endowment/creation (not estimable), and so does nwsaom now. Validated
(glasgow alcohol co-evolution, 5 seeds): linear + quadratic endow/creation + avAlt within 0.03 SE;
linear + quadratic + avAlt endow/creation within 0.02 SE; avSim endow/creation fixed by both, the
rest within 0.07 SE.

## nwsaom interact(): RSiena's rule and RSiena's interaction statistic (changed 2026-10-01)

interact() accepted only "dyadic" effects, with its own list. It now follows RSiena
(`R/sienaeffects.r`): each effect is ego, dyadic or other (interactionType); two effects need an ego
effect or two dyadic ones, three effects two ego effects or only ego and dyadic ones; RSiena's
messages. Interactions RSiena accepts but its C++ cannot compute (no tieStatistic: isolateNet and
outIso unless every other effect is egoX/outdegree, and the anti-isolate effects, whose statistic
RSiena gives to the first actor) are refused. The statistic is RSiena's
`NetworkInteractionEffect::egoStatistic()`: with all effects but one C++ ego effects (egoX,
density) the product of their values and the other's egoStatistic, otherwise the sum over ties of
the product of tie statistics. Two tie statistics were wrong (only their sum over all ties was
right, so the main effects were unaffected): transtrip used in-shared partners (RSiena: two-paths
ego -> h -> alter), cycle3 all reverse two-paths (RSiena: a third). Checked against RSiena on 581
combinations: same accept/reject decision and message, and for the 119 computable ones the same
statistic (exact). New in interactions: indegpopularity, outpopularity, outactivity, inactivity,
outiso, isolatenet, isolatepop (plugin protocol 12). Note: RSiena 1.6.6 gives inActSqrt and
outPopSqrt the internal parameter 0, with which their STATISTIC uses the period's starting degrees
(outPopSqrt then without the square root) while the ministep uses current degrees; nwsaom uses the
documented statistic, which is RSiena's with `setEffect(..., parameter = 1)`.

## A stale installed plugin in PLUS shadows the repo's freshly built native plugin

`findfile()` finds `saom_sim_macos.plugin` (and the other native plugins) in the user's
`~/Library/Application Support/Stata/ado/plus/s/` ahead of `lib/plugins/<platform>/`. After
`make macos-saom_sim` a Stata test can keep running the OLD binary. Don't overwrite the user's
installed copy; copy the new plugin into a scratch dir and `adopath ++ <that dir>` at the top of the
test do-file. `lib/plugins/unix` and `lib/plugins/windows` are built by CI and are stale locally
until it runs.

## `SaomNativePluginVersion()` is a plugin CALL: never call it between a batch setup and the batch runs

The version probe runs `plugin call saomnativesim` in the single-call mode, which re-initialises state that lives in
the plugin process (before 2026-10-22 it reset the process-wide `saom_behsim_range` to 1, silently corrupting every
`behsim` statistic of a batch model set up earlier - the symptom was a co-evolution fit with `behsim` whose
outdegree and behsim estimates ran away with standard errors of 1e6 while everything else looked normal). The result
is now cached per plugin path (external Mata scalars `__saom_ver_path/_val`) and the single-call parser only sets
the range when the model has behsim. Read the version once in a context's init (`C.perok`, `C.use_batch`, ...) and
keep it in the context.

## RSiena composition change: what "exactly as RSiena" means

See DECISIONS 42 in `the development notes`. The three non-obvious rules, each found by comparing fixed-parameter simulations with
`siena07` (dev/saom_rsiena_tc_scen.R): an inactive actor stays among the alters of an active ego (ties made to it are real until the
end of the period); `setLeaversBack` runs only for periods that have join/leave events; a joiner only switches ON its start-network ties.

## A copy of the repo with its own `lib/plugins/` shadows a scratch `adopath` plugin

`SaomNativePluginPath()` finds `lib/plugins/<platform>/` next to the loaded code before it looks at the adopath, so `adopath ++ scratch`
only works for copies that have no plugin of their own. When testing a rebuilt plugin in a development copy, copy it to that copy's
`lib/plugins/macos/` too (symptom: the `TRACE ctx: ver ...` line of `NWSAOM_TRACE 4` still shows the old protocol).

## Size limits (Stata editions, native engine) and the silent Mata fallback

See `the development notes` (not tracked) and the "Size limits" section of `nwsaom_remarks.sthlp`. In short: Stata/BE matrices are 800 x 800 and a frame has at most 2,048 variables;
a dyadic covariate takes n covariate arrays in the plugin (limit 1,023); a model that exceeds a native limit runs in Mata without an error - check `e(engine)`. Fit time (plain model, k3 200): n = 1,000
10 s, 2,000 67 s, 4,000 520 s.

## A new native behavior term code must be added in TWO places in `native/saom_sim.c`

`saom_beh_stat_term()` / `saom_beh_change_term()` handle the term in the simulation, but the
LAGGED behavior statistic (end behavior on the starting network) is computed by a separate switch in
`beh_stats_on_edges()`. A code missing there gets a silent 0: the native fit then shows the new
coefficient as omitted or diverges (rc 498) while the Mata engine is fine (seen 2026-10-22 with the
`beheff()` terms, protocol 35). If native and Mata disagree for a new behavior term, check that switch first.

## Big text blobs do not go through `plugin call ..., "string"`; and a scratch run uses the plugin NEXT TO the first nwsaom.ado on the adopath

1. A BATCHSETUP argument string of about 46,000 characters (a 50 x 50 dyadic matrix as text) fails with `too many options` (rc 3598). Bulk numbers
   go in frame columns that the plugin reads after the last other column (protocol 48: `dy<k>_<j>`), the argument string carries only counts.
2. `SaomNativePluginPath()` looks for `lib/plugins/<os>/` next to the `nwsaom.ado` that `findfile` finds first. A scratch directory that has its
   own `nwsaom.ado` plus an old `lib/plugins` copy silently runs the OLD plugin (symptom: `wire-protocol argument string ran out of fields` for
   a term code the new plugin knows). Copy the rebuilt plugin into that `lib/plugins/macos/` too, or set the Mata external `__nwsaom_saom_plugin`.

## A `stata -e` run that just stops (no error, no r() code) is a plugin crash: read the macOS crash report

A segmentation fault in the plugin ends the Stata process without any message in the log. `~/Library/Logs/DiagnosticReports/StataBE-<date>.ips` has the
crashing thread with the function names (the plugin is not stripped): parse it with `json.loads(text.split("\n", 1)[1])`, take the thread with
`"triggered": true` and print its `frames[*].symbol` (seen 2026-10-23: `xt_value` called through `saom_stat_term`, a dangling pointer to a freed graph).

## A Mata `external` declaration CREATES the external

`external real scalar x` at the top of a function creates `x` (missing) if it does not exist, so a following `findexternal("x") == NULL` test is never true. To test for an optional
external use `pointer(real scalar) scalar p; p = findexternal("x")` without a declaration. (2026-10-23: `SaomBatchSlotTag()` declared `__saom_bslot`, returned "." and every
batch setup sent `BATCHSETUP.|...`, which the plugin sent to its legacy parser: the whole co-evolution suite hung at 100% CPU.) A struct used in a function must be defined EARLIER in the file.

## Do not name a new option `<existing>0` / `<existing>2`: Stata's `syntax` routes the SHORTER name to the first declared option

With `NETX0(string)` declared before `NETX(string)` in nwsaom's `syntax`, the existing option `netx(homxtransrectrip:xa)` was parsed as `netx0` (the error showed "netx0(): ... is not an effect",
two tests failed). Exact matches do not take precedence over abbreviations of an option declared earlier. Pick names that are not prefixes of each other (`ownx` for the own-network effects).

## nwsaom.ado: the `nwsaom` program is capped at ~141 KB of code ("system limit exceeded - see manual (error occurred while loading nwsaom.ado)")

UPDATE (the cause): Stata refuses to load ONE ado program larger than about 141,000 bytes of code (comments and blank lines are not counted; the same program with 6 extra trivial lines failed). The earlier text below describes the symptom; the fix is to keep `program nwsaom` under the cap by moving blocks into SEPARATE ado files / programs: the native-only network options (netx ownx dyadx tvdyadcov tvdyadcovrecip tvdyadx) now live in `_nwsaom_nx.ado`, `nwsaom_multiplex.ado`, `nwsaom_multinet.ado`, `_nwsaom_postengine.ado`, `_nwsaom_rsnotes.ado`, `_nwsaom_tconvtable.ado` are their own files. Rules learnt: (1) a program that another ado-file calls MUST have its own file (programs defined inside nwsaom.ado are evicted without a trace when Stata's 1000 KB adosize fills up); (2) Mata functions defined in an ado-file are private to that file - helpers shared between ado-files go in unw_saom.do; (3) subprograms receive the caller's locals only through options (tv covariate variable lists travel in the globals NWSAOM_TVV_<stem>), results come back in r(efflist). Check the size with: python: sum(len(l) for code lines of `program nwsaom` ...) - keep it below ~140,000.

(Old symptom notes:)

Adding a nested `if ... { ... }` / `else mata: ...` (about 10 lines) inside the big `behavior` block of `nwsaom.ado` (the `foreach __e of local netbeh` loop, ~line 3080) made the ado fail to LOAD with r(1000) once the Mata library was loaded - while the same file loaded fine in an empty Stata. It is not the file size (comments stripped: still failing) but the nesting/compile complexity of that block. Fix used: no new nested braces there; put the decision in a Mata helper (`SaomNbSim`) and call it with one `mata: st_local(...)` line. If `nwsaom` suddenly reports r(1000) at load after an edit of that region, move logic into Mata instead of adding Stata control flow. (A Mata function that uses a class must be placed AFTER the class definition in unw_saom.do, or `do unw_saom.do` fails with r(3000).)

## Copying a rebuilt plugin over a loaded one kills Stata with no message (macOS)

Symptom: `cp new.plugin scratch/lib/plugins/macos/saom_sim_macos.plugin` over an existing copy, then the next
Stata run simply ends in the middle of a command - no error, no `end of do-file` in the log. The crash report
in `~/Library/Logs/DiagnosticReports/StataBE-*.ips` says `SIGKILL (Code Signature Invalid)`.
Cause: macOS caches the code signature of the file; overwriting it in place leaves a stale signature.
Fix: `rm` the old file first, then `cp` (or `cp` to a new name and `mv`). Applies to every scratch directory used for testing.
This is a deliberate
divergence, decided 2026-10-01: the RSiena default looks like a bug (introduced in 1.6.1, commit
1155e31, which moved only outPop/inAct to default 1 and left outPop.c, outPopSqrt, outPopMore,
outPopSqrtMore, outPopThreshold, inAct.c, inActSqrt at 0) and was reported as
https://github.com/stocnet/rsiena/issues/151. Do NOT "fix" nwsaom to match RSiena's default; when
validating against RSiena, set parameter = 1 for these effects. Revisit if the issue is resolved.

## Never store a Mata object under a Stata `tempname` in nwsaom code

`nwsaom.ado` keeps each effect's term data in Mata variables named with Stata `tempname`s
(`__td_*`), referenced by pointer from `__nwsaom_last_M`. Stata reissues a tempname string once
the program that created it returns, so any later program that does
`tempname x` + `mata: \`x' = ...` (or `mata drop \`x'`) can overwrite or delete the fitted model's
term data. Symptom: the NEXT command that reads the model fails, e.g. a second `estat gof` with
`SaomNativeSetup(): 3261 non class/struct found where class/struct required`, or
`[6,6] found where scalar required` in a change function. Found 2026-10-01 in `estat gof`'s
violin-plot routine (`__gv_summ`, `__gv_stack`); fixed by using fixed names (`__nwsaom_gv_*`).
Rule: in any code that runs after an nwsaom fit, name Mata objects explicitly with a `__nwsaom_`
prefix; `tempname` is fine only for Stata matrices and scalars.

## `nwsaom multinet` with a two-mode member: embedding, RSiena index quirks, and a test-script trap

A two-mode network is embedded in the graph on ALL its nodes with the actors first (`SaomMNAddWave()`), the one-mode network gets isolated event nodes, and
structural dyads (plugin protocol 90) keep each member to its own dyads. Constants of the cross terms (average in/out degree, number of receivers) are
RSiena's own for each network (`SaomMNDeg()`), not `ties / n`. Three things cost time and are not obvious:
- Several RSiena effects index the OTHER network (or the own one) with the node number of an EVENT (divInAltIntn, JoutMix, gwespFBMix of a two-mode dependent
  network; outOutActIntn, outOutAvIntn of a one-mode network that depends on a two-mode one). siena07 reads the actor with the same number (outside the network
  when there are more events than actors). Copied (graph field `off`), and refused in the ado when events > actors.
- RSiena's `toU` takes the first step i -> q in the DEPENDENT network and q -> j in the other network, the reverse of its effect description. Found by brute force
  against siena07 targets; the other dyadic-covariate effects (sharedToU, avAltU.2M.tie) follow their description.
- `cscript` clears global macros: a do-file run by `cscript` cannot be parameterised with `global` lines written before it; read OS environment variables with
  `local x : environment NAME` after `cscript`. (The dev/saom_rsiena_mn*.do harnesses do this.)
Also: a network whose model has exactly one parameter used to start from a missing theta0 in `multinet` (the placeholder `(.)` has one column); fixed.
## `nwsaom multinet` with a behavior: state shared between the BATCHSETUP slots of the plugin

Three things looked like model bugs and were plugin / wire-format state (found while adding covariate effects of the behavior to multinet):

- The covariate arrays of the behavior covariate effects (effFrom, avXAlt, behx ..., from the `BATCHSETUP` trailer) are global staging arrays, and every `BATCHSETUP` call used to
  free the previous ones. Multinet sets up one slot per network, so the second slot freed the arrays that slot 0 (the behavior) points into. With one covariate the freed memory happened to be
  reallocated with identical values, with two covariates the fit diverged (thetaBound, rc 498). The old arrays are now kept until `BATCHCLEAN`.
- `MNOBS` (the observed statistics of the networks) did not set the thread-local similarity scale (`saom_tl_behscale`) of the terms that use the dependent behavior as covariate, so all
  similarity-type observed statistics (simdist2, simrecipx, ... and the 4000+ cross-network terms) were off while the simulated ones were right. Any new thread-local that a term reads
  has to be set in `simulate_period_mn()` AND in `mn_obs()`.
- `__nwsaom_mn_post()` receives "no starting values" as the 1 x 1 missing `(.)`. A model with exactly ONE coefficient in a network (or in the behavior) has `cols((.)) == nparam()`, so the missing
  value was taken as the starting value and the fit ended with "estimates post: matrix has missing values" (rc 504), e.g. `eff2(outdegree)` for a non-directed second network. The test is now
  `& !missing(theta)`.
## `nwsaom.ado` is at Stata's program-size limit; helper programs return values through `r()`, not `c_local`

`nwsaom.ado` stops loading with `system limit exceeded - see manual (error occurred while loading nwsaom.ado)` once the
program grows past about 207-213 KB; deleting comment lines does not help (it is the compiled program that counts), and
the failure shows up on the first `nwsaom` call, not at build time. Put new Stata-side code into a helper file
(`_nwsaom_rates.ado` is the pattern: one dispatcher program plus sub-programs, called as `_nwsaom_rates <sub>, ...`).
A `c_local` inside a sub-program lands in the *dispatcher*, not in `nwsaom` - the sub-programs are `rclass`, the dispatcher
does `return add`, and `nwsaom` reads `r(...)` right after the call.

## A two-mode fit left `__nwsaom_coev_struct` behind and corrupted the next co-evolution fit (fixed)

The structural-dyad mask of a two-mode fit lives in the Mata external `__nwsaom_coev_struct`. It was only set (never
cleared) by `nwsaom.ado`, so the next *co-evolution* fit of a different network applied the old mask (`SaomCfgStruct()`)
to its own, smaller node set: heap corruption inside `simulate_period()` and a Stata crash (exit code 133, no message).
Reproduce with a two-mode `waves()` fit followed by any `behavior()` fit in the same session. `SaomClearStruct()` now
clears both masks when a fit has no structural dyads. Any other "set only when the option is given" Mata external is the
same trap: clear it at the start of the fit.

## RSiena: `includeEffects(..., parameter =)` does nothing; the internal parameter of a rate effect needs `setEffect()`

`includeEffects(e, totExposure, ..., parameter = 3)` only warns ("argument 'parameter' has no effect"); the observed statistic
then equals the unthresholded one. Use `setEffect(e, totExposure, name = ..., type = "rate", interaction1 = ..., parameter = 3,
include = TRUE)` when validating the thresholds of the diffusion rate effects.

## Mata functions and programs defined inside an .ado file are private to that file

`mata: nwergm_estat_bridge_from_netobj(...)` called from a *different* .ado file fails with "not found" (3499): functions
(and `program`s) defined in an .ado are namespaced `file.name` and only callable from programs of the same file. Anything two
helper files need (observed-network bridge, summary functions) belongs in `unw_ergm.do` (the Mata library), as
`ergm_bridge_obs()`. Likewise `estat gof` plots call `_nwergm_gofplot`, a file of its own.

## Stata `syntax` flag options that start with "no" lose the prefix

`syntax [, NOMPLECHECK]` creates the local `mplecheck`, not `nomplecheck`; testing `"`nomplecheck'" == ""` is then always true.
Use a string option (`mplecheck(on|off)`) or a name that does not start with "no".

## The RSiena reference is version 1.6.14 now (1.6.6 numbers can silently differ)

The installed RSiena was updated from 1.6.6 to 1.6.14 (2026-10-22). Reference numbers written into the cscripts before that date
came from 1.6.6; the effect statistics (targets) of everything checked equal in both versions, with these exceptions that were
changed in the code and tests:
- `toU` (cross1(tou:matrix)): RSiena 1.6.12 swapped the two networks in `WeightedMixedTwoPathFunction`. 1.6.6 took the first step in
  the dependent network (the reverse of the name); 1.6.14 takes it in the other network. nwsaom follows 1.6.14 (plugin protocol 130);
  a plugin older than 130 would silently compute the 1.6.6 value, hence the version gate in `SaomMNRun`.
- `outPop.c`, `outPopSqrt`, `inAct.c`, `inActSqrt` and the `*More`/`Threshold` forms: the DEFAULT internal parameter became 1
  (end-of-period degrees; a value below 1 is an error for the `*More`/`Threshold` forms). Up to 1.6.6 the default 0 gave the
  START-of-period degrees in the target (outPopSqrt then did not even take the square root).
- `sienaRI` is `interpret_size` (class `siena_sizes`, a list with one object per dependent variable) and needs a sienaFit; the old
  call `sienaRI(data, theta = , effects = )` is gone. To get the importance at a given theta run siena07 with `nsub = 0` and
  `initialValue = theta`.
- A dev R script that writes data files (`saom_rsiena_r1614_dyadx.R`) is deterministic (`set.seed`), rerunning it rewrites the same CSVs.

## estat timetest vs RSiena: sienaTimeTest holds the rates fixed, score.Test does not

`sienaTimeTest()` leaves the basic rate parameters out of the test (rates known). A fixed-time-dummy model tested with `score.Test()` estimates them.
For an effect whose statistic is strongly correlated with its rate (outdegree of a nearly random network, e.g. the second network of the multinet benchmark)
the two differ a lot: net2 outdegree, Glasgow + random net2, 3 waves, seeds 1-3: sienaTimeTest 0.29/0.28/0.33, fixed-dummy score.Test 1.16/1.26/1.10,
nwsaom 1.23/1.30/1.12 (default, rates estimated) and 0.29/0.23/0.20 with `estat timetest, fixrates`. Other effects agree within noise either way.
Trap when building the RSiena reference: `includeTimeDummy()` only marks the BASE effect row (timeDummy column); `siena07` creates the dummy rows itself
(and regenerates them, so a fix set on them is lost). Setting fix/test on the marked base row tests the base effect = 0 (gave 3.14), not the dummy.
Build the fixed-dummy model by hand: a varCovar `cbind(0,1)` + `includeEffects(egoX, interaction1="dm")` (density) or
`includeInteraction(e, "<short>", "egoX", character=TRUE, interaction1=c(<eff cov>, "dm"), interaction2=c("",""), name=<dv>)`, then fix=TRUE, test=TRUE.

## One ado program cannot be larger than about 133 KB of code: "system limit exceeded - see manual" at load (2026-10-24)

After the nwsaom branches were merged, `nwsaom.ado` (208 KB on disk) failed to load with `system limit exceeded - see manual (error occurred while loading nwsaom.ado)` and nearly every test failed. The limit counts CODE, not comments: stripping all comment lines and even all indentation did not help, but each of the branches alone (up to 132.5 KB of non-comment, non-blank code, measured as the sum of the stripped line lengths) loaded and the merge (134.3 KB) did not; adding 3 KB to a loading file made it fail, 20 short lines did not. Remedy used: the internal local macros that no other file uses were renamed `__nwsaom_x` -> `__ns_x` (about 5 KB). Headroom is a few KB: **put all new Stata-side code of nwsaom into helper ado files** (`nwsaom_*.ado`, `_nwsaom_*.ado`; the main program only dispatches with a few lines, as for `meta`, `bayes`, `describe`). Measure with: sum of `len(stripped line)+1` over lines that are neither blank nor start with `//`, `*` or `/*`. nwergm.ado is at about 107 KB by the same measure.

Measured again on 2026-11-11 (1.5.15, long messages turned into SMCL paragraphs, which adds `{p 0 0 2}`...`{p_end}` to about 80 messages of `program nwsaom`): 131,846 bytes (1.5.14) loaded, 133,117 failed with "system limit exceeded", 132,643 loaded. The release renamed two more internal locals (`__nwsaom_efflist` -> `__ns_efflist`, `__nwsaom_nwaves` -> `__ns_nwaves`; `_nwsaom_nx.ado` has its own locals of the same old names) and is at 132,289. The cap is therefore between 132.6 and 133.1 KB by this measure: the headroom is now about 300 bytes.

## The .dlg files are generated; Stata rejects a long PROGRAM (r(1001)) (found 2026-10-25)

`nwsaom*.dlg` are written by `dlg/gen_dialogs.py` from `dlg/nwsaom_dialog_spec.py`; never edit them by hand (the checker fails if a
`.dlg` differs from what the generator writes). Stata's dialog engine silently refuses (`db name` returns r(1001); a missing dialog
looks the same) a `PROGRAM command` of a few hundred lines, so the generator splits the option code into sub-programs
(`put /program opt_partN` inside `beginoptions`). A dialog can be tested in batch: `capture db nwsaom_multinet` and display `_rc`
(0 = loads; run `NWCORE=... dlg/db_load_check.sh`). A dialog window cannot be opened in batch mode, so its looks must be checked by hand.

## A behavior rate effect that "hangs": runaway rate, not an infinite loop (2026-10-25)

`nwsaom ..., behavior(...) behrate(avexposure)` or `behrate(avtinexposuredist2)` seemed to run for 30+ minutes on the dialog smoke-test model. `sample` shows the
main thread inside `simulate_period` (plugin): the rate-effect coefficient and the behavior rate drift upwards in phase 2, the total rate explodes, and one period
needs 10^7+ ministeps. Not a Mata loop and not specific to the token (any behrate effect on data it does not fit). RSiena stops such fits with "thetaBound
should be set higher" because its phase-2 check covers every free parameter, the rates included (rate beh period 2 = 50.07 was the offender, seeds 1 and 2).
The coev estimator checked only the first `p` (non-rate) parameters. Now: all free parameters, and the plugin abandons a period of more than
max(1000000, 500 n) ministeps (scalar `__saom_native_stepcap`, `SaomStepCapCheck()`). Trap while debugging: `pgrep -n StataBE` can pick another session's
Stata; match on the do-file name. A Mata `exit()` inside a function that switched frames must restore the frame first (the check runs after `st_framecurrent(origframe)`).
Consequence: a coev fit whose behavior rate really exceeds 50 (as in the smoke-test data, rate 120 before) now stops with r(498), as it does in RSiena.

## `mata mlib index` does not persist: a library installed by net install can be missing from a session's Mata library list

Stata builds its list of Mata libraries (.mlib) once, early in a session; `mata mlib index` rebuilds it for the running session only
and nothing is saved. A library that `net install` put into PLUS/l/ can be absent from the list (`mata mlib query` shows `lnwcommands`
but not `lnwsaom1/lnwsaom2`). The first Mata call then stops with r(3499) "<function>() not found", and a Mata block that mentions a class of
the library stops the whole ado file with r(3000) "class ... undefined (error occurred while loading ...)". Running `mata mlib index`
by hand "fixes" it for that session only, which hid the bug in every manual test.
- Every entry program starts with `_nwsaom_libcheck` (which runs `mata mlib index` once when a library function is not visible); do not
  call Mata before it.
- A **file-scope** `mata:` block in an .ado file is compiled when the file is auto-loaded, i.e. before any program of the file runs:
  `_nwsaom_libcheck` is therefore also called at file scope (`capture quietly ...`, as in nwsaom_multinet.ado) in front of such a block.
- Reproduce: `SMOKE_STALE=1 tools/smoke_fresh_install.sh <core> <models>` in the core repo builds exactly this state (the session's Mata
  index is made while only the core library is visible). Without `SMOKE_STALE` a plain new session usually finds all libraries,
  which is why a simple "install, restart, run" test passes.

## The fallback warning is printed from Mata (SaomSetEngine), once per fit, and `quietly` removes it

A fit that cannot use the plugin runs on the slow Mata simulator. `SaomSetEngine()` (unw_saom.do) prints one warning line before the
long computation, but only when the engine was not already `mata`: each command resets `__nwsaom_engine = ""` first, so a command that
calls `SaomSetEngine()` twice warns once. Because it is Mata `printf`, `quietly` suppresses it (so does a log with output off); check `e(engine)` then.
- The test `cscripts/test_nwsaom_fallbackwarn.do` makes the no-plugin case from a copy of the ado-files without `lib/plugins` and takes every other
  copy of the plugin off the adopath first (a plugin dir on the adopath, as `run_tests.sh <plugin_dir>` adds it, would otherwise be found by `findfile`).
  It cannot reload `unw_saom.do` in the same session (class `SaomGraph() already exists`), so the Mata code of the first part is reused.
- `nwsaom ml` and `nwsaom bayes` have no Mata engine and stop with an error when the plugin is missing; they never warn.
- The manual is labelled by the minor series (`\manualseries`), the examples by `\pkgversion`; a patch release changes only the latter (`manual/README.md`).

## Mata's `&` and `|` do not short-circuit: a function call in a condition runs every time (found 2026-10-27, X2 speed)

`useint = (C.hasratecov & cols(SaomSRTypes()) > 0 & want_score & SaomNativePluginVersion() >= 72)` in `SaomNetSimMany()` looked free for models without
a rate covariate, but Mata evaluates every operand, so `SaomNativePluginVersion()` ran once per Robbins-Monro iteration. Although its result is cached, it first
calls `SaomNativeAvailable()` and `SaomNativePluginPath()`, which do `findfile("nwsaom.ado")`, `fileexists()` and `st_global()`: about 200 microseconds per call, two thirds of the whole
fit time of a small model (X2 of the article's extra benchmark: 0.77 s -> 0.26 s). It grows with the length of the adopath, which is why the benchmark machine showed it worst.
- Rule: in the hot callbacks of `SaomRMCore()` (`SaomNetSimManyCB`, `SaomBatchRun`, ...) never put a function that touches the file system, the adopath, frames or `stata()` in a
  `&`/`|` condition; use nested `if` (which does short-circuit), and hoist `st_global()` reads out of the loops.
- How it was found: counters in a profiling build of the plugin (`clang ... -DSAOM_PROFILE`; `BATCHCLEAN|` appends them to the file named by the environment variable `SAOM_PROF_OUT`)
  showed the time between two `BATCHRUN` calls ("glue") at 50 % of the fit; `timer on/off` calls inside the Mata source then located it (a `stata("timer on 11")` costs about 1 microsecond).


## Joint estimation of groups (`groups()`): how it works, and the RSiena facts it rests on (2026-10-27)

- `groups(var)` is NOT run as several separate fits and NOT as one big network with a rate dummy. nwsaom.ado (hook before the missing-data block) calls `_nwsaom_groups build`, which
  replaces the wave graphs `__nwsaom_last_G1..` by a chain of sum(nW_h - 1) + 1 "virtual waves" (`SaomGroupsWave()`, unw_saom.do): at virtual wave k the block of group h is at its wave
  min(max(k-s_h,1),nW_h); groups that are finished or not yet started are carried unchanged, so they cancel in every statistic's deviation. Period m of group h is one period of the chain;
  the presence matrix (`SaomGroupsPresent()`) makes only group h's actors act in its periods; the plugin (protocol 142: an extra attribute column and trailing BATCHSETUP tokens)
  restricts the alternatives of an actor to its own group. The estimator then is the ordinary multi-wave one, so per-period rates, summed statistics and the derivative matrix are RSiena's.
- Behavior, missing masks, composition change and changing covariates go through the same chain: the helper makes the virtual-wave versions (`behvars` creates tempvars with the carried
  behavior values, `SaomGroupsCarry()` the masks, `SaomGroupsTvExpand()` repeats the tvcov variables of the start wave of each period).
- RSiena keeps several constants PER GROUP, not pooled (the `copyGroupAttributes()` calls that would pool them are commented out in sienaGroupCreate): the similarity mean of a covariate
  (own range, own pairs; for a changing covariate pooled over the group's periods), the balance mean (`calcBalmean()` of the group's own data), the mean (`overallMean`), similarity mean
  and variance of a dependent behavior. The overall mean of actor covariates and the ranges ARE overall. `SaomGroupsRegister()` registers the terms that carry such a constant
  (simcov, balance*, behegox/behaltx/behegoplusalt, behsim); `SaomGroupsSync()` sets them per period for the targets in Mata and `BATCHSETUP` gets a per-period table (the plugin copies
  the model per period, `Mpd`). The quadratic shape statistic uses the centred values (since 1.5.7 always, see the next section).
- A dyadic covariate is centred by the mean of its off-diagonal cells within each group (`SaomDyadPrep()`).
- RSiena 1.6.14 stops with `INTEGER() can only be applied to a 'integer', not a 'list'` (initializeFRAN) for a group object whose groups have different numbers of waves, with or without
  covariates; `gwaves()` is validated against the equivalent object made of two-wave groups (uncentred covariates, no group constants in the model). Also in 1.6.14 the "GroupTest" of
  `sienaTimeTest()` tests each PERIOD (the `sienaGroupEffects` branch is never taken), `estat timetest` reports that test as "Test of each period" and the group version as "Test of each group".
- `present()` follows RSiena's `activeStart`: an actor acts in the period that STARTS at a wave where it is present (`R/sienaDataCreate.r` makes `activeStart[j, ceiling(start):trunc(end)]`; the join/leave events at the
  integer time of a wave have time 0 and are dropped in `unpackCompositionChange()`: `events[events$time > 1e-10, ]`). So a leaver present up to wave m still acts in the period that starts at m. Until 2026-10-27 nwsaom
  required presence at BOTH waves of a period (leavers switched off one period too early; symptom: the rate of that period 15% too high). Absent actors must carry the ties/behavior of the nearest present wave
  (RSiena option 1 does this itself for missing entries). `SaomGroupsPresent()` builds the start-of-period columns only.
- Network effects with the dependent behavior as covariate: RSiena's `tieStatistic()` returns 0 for a tie whose covariate value is MISSING at the start of the period (`CovariateDependentNetworkEffect::missing()`
  reads the missing flag of wave `period`), while the ministep contribution uses the imputed value minus the overall mean. nwsaom summed the imputed values in the statistic (a small error in one group, a clear
  one in groups: behaltx -0.069 vs 0.00). The flags come as `__nwsaom_bsm` (Mata) and frame columns `ms<pd>` (plugin, protocol 143). Mind the work directory when validating by hand: data from an earlier run
  (other feature) silently gave a 'difference' of this size once.
- The state is the Mata externals `__nwsaom_groupmode`, `_groupid`, `_groupw`, `_groupbal`, `_grouppres`, `_gcreg`, `_gcval`, `_gbeh`; `SaomRatesReset()` removes them at the start and the end of every
  `nwsaom` call. A caller that builds its own BATCHSETUP frame must not run while they exist.
- The `else if hasmiss` branch that builds an all-ones presence matrix would overwrite the group presence matrix: it is skipped in group mode (symptom: rates around 0.6 instead of 4).
- Conditional estimation is switched off by `present()` (composition change); in group mode only a user `present()` does it (`SaomGroupsHasPres()`), the "absent" actors are otherwise other groups.
- Mata cannot assign a class instance to a global with `mata: x = f()`; create the instance first (`x = SaomGraph()`) and fill it. An eclass program cannot `return` r() values: the e() part lives
  in `_nwsaom_groupspost.ado`. `gettoken sub 0 : 0` keeps the comma: use `parse(" ,")`. `a..b` ranges inside a Mata function that returns a rowvector: use `(1::k)'`.
- SIZE: `nwsaom.ado` was over the program limit with the group code (132.1 KB of code passes, 134.4 KB failed with "system limit exceeded"). The checks of `symmetric`/`symtype()` moved to
  `_nwsaom_symcheck.ado`; the current code is 132.1 KB, i.e. at most a few hundred bytes below the largest size known to load. Put new Stata-side code into helper ado files.
- Reference: `dev/saom_rsiena_groups.R` (features base, balsim, unequal, tvcov, comp, miss, ratecov, inter, dyad, coev, coevsim, coevrate, coevcomp, coevmiss, score; `RSIENA_TT=1` for the
  time test); the test is `cscripts/test_nwsaom_groups.do`.

## Structural zeros and ones (codes 10 and 11): how it works, and the traps (2026-10-27)

- Where the code lives: `unw_saom_struct.do` (Mata; included by the last line of `unw_saom.do`, so the library build and the `do unw_saom.do` tests both get it), `_nwsaom_structural.ado` (gates and the missing-data carry), `_nwsaom_chkbin.ado` (accepts 1/10/11, returns `r(nstruct)`), `native/saom_struct.c` (included by `saom_sim.c`; plugin command `STRUCTSET|`, protocol 150). Hooks in the shared files: `nwsaom.ado` (3 places: the chkbin call, `SaomStructFix` after the bridge, `_nwsaom_structural build`), `unw_saom.do` (`SaomRatesReset`, `SaomNetCtxInit`), `saom_sim.c` (model_t fields, `simulate_period`).
- The state is the Mata external `__nwsaom_sset` (rows wave, i, j, v; v = 0 for code 10, 1 for 11); the wave graphs carry the VALUE (11 is a tie). `SaomRatesReset()` removes it at the start and the end of every `nwsaom` call and keeps a copy `__nwsaom_last_sset` for the gates of the postestimation commands (`SaomStructLastOn()`); `SaomStructRestoreLast()` puts it back for a hand-built context (the tests).
- The plugin gets the sets AFTER `BATCHSETUP` through `STRUCTSET|` (a separate frame, no change of the BATCHSETUP trailer): per period a copy of the model (`Mpd[pd]`, the array that groups use) with the union of the fixed dyads of the trailer (the two-mode structure), of every period and of the period, plus the end-of-period values. Only the batch path knows it; a fit that cannot use the batch path stops with a message.
- Eligibility: an ego acts iff it has a free alternative among the ACTIVE actors (RSiena `NetworkVariable::canMakeChange()`, `lactiveStructuralTieCount`); the plain model draws the acting ego among the eligible egos and the total rate is `rate * (number eligible)`. The old two-mode embedding (events drawn and 'staying') is equal in distribution; it is unchanged without codes.
- RSiena facts (1.6.14 C++ read, then confirmed with data): the OBSERVED distance excludes the dyads structural at either end and the missing ones (`sienaDataCreate`), but the SIMULATED distance of the conditional estimation (`NetworkVariable::makeChange()`) counts every change of a dyad that is not missing, also of a dyad that is structural at the end of the period only. The plugin does the same, nothing special is coded for it. At the end of the period the dyads structural at the end take their end value, and a structural dyad that is missing keeps its structural value (RSiena subtracts the missing ties, then replaces).
- Traps found: `selectindex()` of a 1 x 1 argument returns a ROW (1 x 0 or 1 x 1): use `SaomStructSel()`. A Mata statement block must not be written `{ a; b }` on one line. `fopen(, "w")` fails when the file exists (`unlink` first). A test of a missing-data fit that builds its own context must pass the per-period missing masks, else the distances are wrong. In a two-mode test context pass `st_matrix("__nwsaom_tm_structmat")` as the structural argument. R: a covariate must be a named object (`cvc <- coCovar(...)`), else `includeEffects(..., interaction1 = )` finds nothing and RateX is silently absent. A 2-wave subset of a 3-wave data set with missing values is NOT the same period for RSiena (the first wave's NA becomes 0): compare the 3-wave totals.
- Validation recipe: `dev/saom_rsiena_structural.R <dir> <variant> targets|sim|est [seeds] [n3]` (variants v1 v2 v3 v3s v3m v4 v5 v6 v6s tm1 tm3 m0, `MODEL=endow|ratecov`); the deterministic comparison is exact, the simulation comparison uses the convergence t-ratios of fixed-parameter simulations (the standard error of a t-ratio grows with its size: sqrt((1 + t^2/2)/K)).
- Update (2026-10-28): symmetric relations, several behaviors, rate covariates with a behavior, the postestimation commands (single-call plugin command `STRUCTSET1|` consumed by the next single simulation call; period given by the external `__nwsaom_sf_pd`, set by the estat ados) and nwsaom multinet (member s keeps its sets under the waves `100 * (s - 1) + w` of the raw store; plugin command `STRUCTSETS<slot>|`; `model_nsr` ignores the structure when `sflag` is set, so a two-mode member cannot carry codes) are validated against RSiena. Traps found: theta0()/par follow the INTERNAL term order of nwsaom (outdegree, indegpopularity, transties ...), not the option order; a context built by hand needs the right symtype (a harness with symtype 0 simulated a directed network and looked like a 2.7 times too large rate); `estat simulate` matrices are limited by matsize (nsim * periods <= 800 in BE); `sienaRI` is not in RSiena 1.6.14 (no reference for estat importance: the test compares with the older mask route); R's `print01Report` columns kept/created/dissolved and the Jaccard index INCLUDE the structural entries, only the Distance leaves them out. `structural(matname)` is converted to the per-wave lists (`SaomStructFromMask`): the legacy block in nwsaom.ado is skipped for a one-mode data set (two-mode keeps its internal mask).

## Dialog: OK does nothing, no message (parentheses in an `if` condition)

The dialog engine cannot evaluate parentheses inside an `if` condition of a PROGRAM; it aborts the whole program silently, so OK builds no command and shows no error (nwsaom 1.0.3 to 1.3.2, the interact() block). `a & b | c` works (`&` binds tighter than `|`). Never emit parentheses in generated conditions. `check_dialogs.py` cannot see this (it only loads the dialogs); `python3 dlg/cmd_assembly_test.py --nwcore <core>` runs every PROGRAM command in the engine and does. Note: a PROGRAM name `sub1` collides with the `SUBMIT sub1` of the header include.

## test_nwsaom_fallbackwarn gives r(111) in the runner (explained 2026-10-30)

`cscripts/run_tests.sh` starts Stata with the owner's real PLUS folder, which holds a plugin copy: the test's loop that removes every reachable plugin from the adopath then stops with `".../ado/plus/s" not found in adopath`, r(111). The test passes with an empty scratch PLUS (`sysdir set PLUS <empty dir>`, plus `adopath ++` of the core `lib`, the package `lib` and `lib/plugins/macos`). Not a package error.

## `nwinstall, buildmata(nwsaom)` compiles the source files listed in the core (2026-11-03)

The user-side rebuild of lnwsaom1.mlib and lnwsaom2.mlib lives in the core (`nwinstall_buildmata.ado`, table `nwinstall_buildmata_tab`): it lists the source files of this package, the library names and the `mata mlib add` patterns copied from `lib/build.do`. If this package gets a new Mata source file (as nwsaom did with `unw_saom_struct.do`, included by `unw_saom.do`) or another library, the table must change, or the rebuild fails with "file ... not found" (r(601)) or leaves functions out. The sources fetched are those on `main`.

## The quadratic shape statistic is that of the centred values (1.5.7, 2026-11-09)

RSiena's `QuadraticShapeEffect::egoStatistic()` squares `currentValues`, but `StatisticCalculator` has already centred them at the overall
mean (`currentState[i] - overallMean()`), so the statistic is sum((z - c)^2). Up to 1.5.6 nwsaom summed the raw z^2, read off egoStatistic()
alone. The raw statistic equals the centred one + 2c * linear + constant: the estimates, standard errors and the maximum convergence ratio
are invariant to that, but the per-statistic Dolby correction (since 1.5.3) and the t-ratio of the quadratic are not; the correlation of the
quadratic statistic with its score was 0.02 instead of RSiena's 0.9, and co-evolution fits converged less often than RSiena. Check for this
class of bug: for an effect whose statistic only depends on ego's own value (or on alters for an ego without in-ties), stat(z + d e_i) - stat(z)
must equal the change statistic. The audit of all behavior effects (2026-11-09) found only quadratic; totSim, avSimPopAlt, totSimPopAlt,
avAltPop, totAltPop and quad_cc fail it in RSiena's own source too, and nwsaom copies RSiena there.

## Help file option text "wraps strangely": a new `{synopt:}` inserted inside another entry (2026-11-12)

Looks like the Viewer size bug (see the help Viewer size-limit entry), but it is a content error and shows in `type ..., smcl` too. A multi-line `{synopt:}` entry runs until its `{p_end}`; a new option added "after the line of the previous option" lands in the middle of that entry when the entry spans several lines, and the Viewer then mixes the two texts. Found in `nwsaom.sthlp` (`uncentered()` inside `nocenter`) and the core's `nwkatz.sthlp` (`force` inside the `geodesic_options` entry). Insert a new option after the `{p_end}` of the previous entry, never after its first line. Check all help files with:

```
python3 - *.sthlp <<'PY'
import sys
for f in sys.argv[1:]:
    o=None
    for i,l in enumerate(open(f,encoding='utf-8',errors='replace'),1):
        if l.startswith(('{synopt:','{p2col:')):
            if o: print(f"{f}:{o}: entry not closed before line {i}")
            o=i
        elif l.startswith('{') and not l.startswith(('{opt','{cmd','{it','{bf','{help','{c ')): o=None
        if o and ('{p_end}' in l or not l.strip()): o=None
PY
```

## Help files that render as one block, print markup literally or lose text (2026-11-12)

Symptoms: from some point on a help file runs together, `{p_end}`, `{pstd}` or `{synopt:` appear as text, titles and examples merge into one paragraph, or words are missing from long option texts (Viewer only). The causes found, each confirmed by rendering variants in Stata 17:
- **A paragraph directive right after an open paragraph.** `{pstd}` (or `{phang}`, `{p ...}`) on the line directly after a paragraph without `{p_end}` or a blank line: from there on Stata no longer ends paragraphs at blank lines, so the rest of the file is one block. End the paragraph with `{p_end}` (only when it is a paragraph: after raw text a `{p_end}` is printed literally). 11 core files and nwergm were affected.
- **A directive argument over a line break** (`{it:Sociological Methods` / `& Research}`, a long `{bf:...}` sentence): printed literally. Close it at the end of the line and reopen it on the next.
- **`{help a}/{help b}`**: the second link is printed literally (also with `{c 47}`); write `{help a} / {help b}`.
- **`{opt name(}`** with an unbalanced parenthesis and `{opt:x}` are printed literally; use `{cmd:name(}` and `{opt x}`.
- **Source lines over 255 characters**: the interactive Viewer drops text in them (characters missing near column 250), `type` and `translate` do not. Keep help source lines below 256 characters; SMCL joins the lines of a paragraph, so breaking at a space outside braces changes nothing (do not break right after `.`, `:`, `?`, where SMCL then puts two spaces).
- **Tab-indented lines** (old-style stored-results tables, "See also" lines) and text after a blank line without `{pstd}` are raw lines: they do not wrap. Use `{synoptset W tabbed}`, `{p2col 5 W W+4 2: Scalars}{p_end}` and `{synopt:{cmd:e(x)}}...{p_end}` as Stata's own help files do.
- An option name wider than its `{synoptset}` column moves the text to the next line (normal for very long names; widen the column up to about 28).

`python3 tools/check_help_smcl.py <dir>` checks all of these statically (it found nothing in 171 files after the 3.20.1 cleanup); run it before every release, for the model packages too. To see the console rendering: `set linesize 80` and `type file.sthlp, smcl` in a batch run; a line starting with `> ` is a line that did not wrap. The earlier explanation "the Viewer has a size limit" (entry above) was not the cause: nwsaom.sthlp renders at 92 KB.

## "options too long" from a plugin call; non-directed fits simulated as directed (2026-11-12)

- Stata limits the options of `plugin call` to about 4,000 characters. Anything that grows with the network (structural dyads of a two-mode embedding: about n^2 pairs) must travel in variables of the frame, not in the argument string. BATCHSETUP did this since protocol 20; the single (non-batch) call `SaomSimulateIntervalNative()` / `SaomSimulateIntervalCoevNative()` (estat simulate, nwsaom simulate) sent every pair in the string and failed with r(3598) beyond about 30 nodes. Since protocol 155 more than 40 pairs go in the variables `st_i st_j` after `present` (trailer count -N), read by `legacy_call()` in `native/saom_sim.c`. Same pairs in the same order, so the results are identical.
- The simulation after a non-directed fit needs `e(symtype)` and the per-actor rate(s): `e(rate)`/`e(rates)` are on RSiena's scale, which differs for the pairwise types (joint, force, agree: lambda = sqrt(rho/(n-1)) unconditional, time/(n-1) conditional). Only the network-only `wave1()`/`wave2()` branch of nwsaom.ado posted them; the `waves()` and co-evolution branches now call `_nwsaom_sympost` (e(rates_actor) from `SaomFit.rates_actor` / `SaomCoevMultiFit.ratesNetActor`, e(rate_actor) from `SaomCoevFit.rateNetActor`). estat gof/simulate/mems and `nwsaom_gof_groupbegin` read e(rates_actor) when it exists; `SaomGofSimCoev()` passes the model type to the co-evolution single call (it always sent 0 before).

## `select()` on a 1 x 1 matrix: r(3200) in models with one parameter (2026-11-12)

`select(X, mask)` decides from the shape of the mask whether it selects rows or columns; with a 1 x 1 matrix and a 1 x 1 mask both readings fit, and a double `select(select(S, !fixed'), !fixed)` that drops everything leaves a shape the outer call rejects (conformability error, r(3200)). It hit every model with one parameter that is fixed: `nwsaom simulate` with one effect (it fits with `fix(_all)`), or `outdegree` with `fix(outdegree)`. The convergence ratio over the free parameters now uses index vectors (`SaomTconvMaxFree()` in unw_saom.do). Use index vectors, not `select()`, for square submatrices.

## The Mata model of the last fit and `e()` can disagree: `e(fitid)` (2026-11-12)

`estat`, `nwsaom bayes` and the other postestimation code read the Mata externals of the LAST `nwsaom` call (`__nwsaom_last_G#`, `__nwsaom_last_M`, ...), not `e()`. After `estimates restore` of an earlier fit, or after an `nwsaom` call that stopped with an error after it had begun to rebuild them (the wave graphs are replaced at the "build one SaomGraph per wave" block), they belong to another model: estat simulated it silently, or crashed in the plugin with r(3301) and left the user in frame `__saom_native`. Now `_nwsaom_epost` posts `e(fitid)` (clock time in ms + a counter; no random numbers, so the RNG stream of the fit is unchanged) and keeps it in `__nwsaom_fitid`; `nwsaom` sets `__nwsaom_fitid = .` (`SaomFitIdInvalidate()`) right before it replaces the graphs, and `nwsaom_estat` refuses with r(498) when `SaomFitIdIs(e(fitid))` fails. Option checks that do not need the model must therefore run BEFORE that line (`_nwsaom_symcheck`, `_nwsaom_prevalid`), or a typo makes the user refit. Checks that need the model (`theta0()`/`fix()` counts, unknown dyadic matrices, transtriads on a directed relation) are late: afterwards estat refuses until the next fit. A transactional snapshot of all externals was considered and not done (pointer arrays such as `__nwsaom_last_Gwaves` and classes with pointer members make a generic copy fragile). `nwsaom_estat` also runs the subcommand under `capture noisily` and returns the user to the original frame after an error.

## Composition change in the simulations after a fit: who may act, who may be chosen (2026-11-12)

`SaomGofSimNet()`/`SaomGofSimCoev()` read the actors active in the simulated period from `__nwsaom_last_present`; `SaomSimPresSet(pd)` sets it from `__nwsaom_last_presmat` (n x periods, the activity at the START of each period = the activeStart rule of the fit; `__nwsaom_compstart` with `joinat()`/`leaveat()`), set for every path by `SaomLastPresSet()` in `nwsaom.ado`. Up to 1.5.19 only network-only `wave1()`/`wave2()` fits stored it, so `waves()`, co-evolution and `groups()` fits simulated absent actors as present. Joins/leaves INSIDE a period are not simulated by the postestimation (start-of-period activity for the whole period). A test of "the absent actor stays isolated" is WRONG for directed and unilateral (forcing/confirmation) models: as RSiena, an inactive actor stays among the alters of an active ego, so it can RECEIVE ties (protocol 26); it sends none. Only the pairwise types (joint/force/agree) draw alters among the active actors only. Also: `nwtomata` returns a MISSING diagonal, so `x :!= 0` counts the diagonal; the xt tests use `_diag(M, 0)` first (`xt_rowcol`, `xt_outdeg`).

## Plugin protocol 156: rate covariates in the data for the single simulation call (2026-11-12)

`SaomSimulateIntervalNative()` put the K x n values of `ratecov()` into the option string of the plugin call; 16 covariates x 100 actors exceeded Stata's limit ("too many options", r(3598)) in `estat simulate`/`gof`. With plugin >= 156 and n*K > 200 the values go into K variables `rc1..rcK` after the structural-dyad variables and the wire field is `-K` (`legacy_call()` in `native/saom_sim.c` reads them from the data); small cases keep the string (unchanged numbers). `_SaomFrameLayoutOK()` has a 6th argument for the number of these variables.

## `nwsaom.ado` size (2026-11-12, after the postestimation fixes)

The fixes needed new Stata code in `program nwsaom`; it went into helper files (`_nwsaom_replay`, `_nwsaom_epost`, `_nwsaom_prevalid`, `_nwsaom_genstub`) and Mata (`SaomLastPresSet`, `SaomDepName`), and the locals `__nwsaom_tm`, `__nwsaom_center`, `__nwsaom_coev`, `__nwsaom_tm_na/_ne`, `__nwsaom_tmmode`, `__nwsaom_tvnames`, `__nwsaom_p`, ... of `nwsaom.ado` were renamed `__ns_*` (only in `nwsaom.ado`; `_nwsaom_nx.ado` keeps its own). Measure (non-blank, non-comment stripped lines + 1): 131,934 bytes (1.5.19: 132,589; the cap lies between 132.6 and 133.1 KB). `e(cmdline)` is the source of the options as typed for `_nwsaom_epost` (with `groups()` nwsaom replaces `missbeh`/`behavior` by temporary variables).

## `build_masked_graph()` must set every `graph_t` field (2026-11-13)

`graph_t` gm in `simulate_period()` is a stack variable filled field by field by `build_masked_graph()` (not by `graph_init()`). When `grpn` (protocol 142) and `nS`/`nR`/`off` (protocol 90) were added to `graph_t`, only `graph_init()` set them, so with a non-empty missing-dyad mask the end-of-period statistics on gm read a garbage `grpn` pointer: `balance` (and its endow/creation split; also inStructEq and nonPCompress read grpn) crashed Stata 17/18 BE on macOS with EXC_BAD_ACCESS in `saom_stat_term` (batch workers); Stata 19 MP happened to have a NULL there. Now copied from g (results unchanged where it did not crash). When a field is added to `graph_t`, set it in `graph_init()`, `build_masked_graph()` and the hand-built graphs of the multiplex path (g1/g2/g1s/g2s). A crash with no `r()` in the log is only visible because the test runner reports a signal exit as CRASH.

## Network terms that read a LATER behavior (several behaviors, plugin protocol 157, 2026-11-13)

The network terms with the dependent behavior as covariate (behsim, behegox/altx/egoplusalt, the 1000+ `netbeh` codes) read live attribute slots that `simulate_period()` keeps for behavior 0 only (`attrs[nattr]` raw, `attrs[nattr+1]` centred), and two of their constants are GLOBAL for behavior 0: `saom_behsim_range` (behsim divides by it) and `saom_tl_behscale` (the similarity netbeh codes multiply by it). For behavior b >= 1 the term code arrives as code + 100000 s (s = 4 (b - 1) + kind + 1, `dynb_decode()`) and the term reads slot nattr + 1 + s, which holds behavior b raw (kind 0), raw x range0/range_b (kind 1, simX), centred by b's overall mean (kind 2) or centred x range0/range_b (kind 3, the similarity netbeh codes): the pre-scaling makes the behavior-0 constants come out right, so no term code changed. On the Mata side the behavior is `td.dynb` (missing = the first): `SaomBehSimSync()` skips those terms, `SaomBehSimSyncMB()` points them at the start values of their behavior for the targets, `_saom_dynsel()` picks the slot in `SaomNativeSetup()`. Two traps: (1) a NEW netbeh code that reads the similarity scale must be added to the kind-3 list of `_saom_dynsel()`; (2) every other simulation entry point (single call, CONTRIBK, ML, Bayes) needs the same slots before it accepts such a term.


## Postestimation with several behaviors; the test runner's PLUS (2026-11-13)

`estat gof/simulate/importance` after a fit with several behaviors rebuild the fit's context with `SaomMBLastCtx()` (it calls `SaomMBInit()` on the externals `__ns_mbGw`, `__ns_mbBw`, `__ns_mbMb`, ... that the fit leaves behind) and simulate one period at a time with BATCHRUN and a trailing period (protocol 158, `SaomMBSimFinal()`); `estat importance` uses CONTRIBB with a behavior index and CONTRIBK with the slots of the later behaviors (protocol 159). Anything new in `SaomMBInit()` must therefore work twice: at the fit and from the externals afterwards (read options from externals that the fit sets, as `__ns_mbsym`, `__nwsaom_last_presmat`, `__nwsaom_last_fntype`). The Mata functions of `estat gof` live in the mata block of `nwsaom_estat.ado` (private to that file), so the several-behaviors gof (`nwsaom_estat_gofmb`, `saom_gof_simloopmb()`) sits there too.

`cscripts/run_tests.sh` gives every test an empty PLUS and PERSONAL and puts `$NWCORE/lib`, `$NWCORE/lib/plugins/macos` and the repository's `lib` on the adopath. Before, it used the real PLUS: `test_nwsaom_fallbackwarn` stopped with r(111) (it walks the adopath to hide every plugin copy and met the PLUS letter folder) and a test that did not `do unw_core.do` found the core library only through the real PLUS. A test must load the core Mata (`quietly do "$NWCORE/unw_core.do"`) and `unw_saom.do` itself.

## Several behaviors with present(), structural codes, network endow/creation, symmetric (2026-11-13)

`SaomMBInit()` reads these from what the fit leaves behind, so postestimation rebuilds the same context: `present()` from `__nwsaom_last_presmat` (n x periods; not with `joinat()`/`leaveat()` or groups), the symmetric type from `__ns_mbsym` (set in `nwsaom.ado` just before the fit; `_nwsaom_symcheck` codes: joint 1, force 2, agree 3, forcing 4, confirmation 5), the network endowment/creation types from `__nwsaom_last_fntype`. Trap found: `SaomBatchSetupMB()` has 17 arguments with `symtype` the 17th; a test of `args() >= 18` sent symtype 0 to the plugin, which then simulated a DIRECTED network against the symmetric targets. Nothing failed: the fit converged with a network rate about twice RSiena's (4.8 against 2.4) and plausible effects. Compare the rates, not only the effects, when a model type is new. The pairwise types (1-3) report the network rate on RSiena's scale (`SaomEstimateRMCoevMB()` converts as the network-only path; `SaomMBSimFinal()` converts back). `ratecov()` and `missnet()`/`missbeh()` with several behaviors stay refused (they need rate coefficients in the MB parameter vector and per-behavior missing masks and imputation).

## Fixed parameters and the convergence criteria (fixed 1.5.16)

RSiena judges convergence over the estimated parameters only (phase3.r: `max(abs(tstat)[!z$fixed])`, `tconv.max` over `!z$fixed`; `z$fixed` includes the parameters fixed in phase 1 for a non-positive derivative). `e(tconv_max)` already did this (`rmfixed`/`coevfixed` in `SaomRMCore()` and the co-evolution estimator), but the "not met for ..." line of `_nwsaom_tconvtable` and the largest |t| of `nwsaom refit, maxruns()` looked at every column of `e(tconv)`. Both now skip the fixed columns, which `_nwsaom_tconvfixed` finds as the coefficients with variance 0 in `e(V)` (fix() and the phase-1 fixed ones). `e(tconv)` keeps the t-ratios of the fixed parameters, as RSiena's `tconv` does. A rate column that phase 1 fixes is not detected this way (rates are not in `e(V)`).

## Graph options that reach helper programs (plots)

- A Stata `global` cannot hold text with quoted strings (`global g title("a b")` and the compound-quote form both stop with "invalid syntax", r(198)): the graph options of `estat gof` (`title("...")` and so on) are handed to `nwsaom_estat_gofviolin` through the Mata string `__nwsaom_gofopts` (`mata: __nwsaom_gofopts = st_local("options")`, read back with `st_local()`); `nwsaom_estat` drops it after every call.
- Saving, exporting and the black default titles come from the core's `_nw_gfinish` (verbs `version`, `check`, `title`, `save`; core 3.29.0 or later; no copy in this package). The released violin plots of `estat gof` keep their plain title: `_nw_gfinish title ..., noblack size(small)` returns exactly the old `title("..", size(small))`, and `cscripts/test_nwsaom_plots.do` compares the exported default PNGs byte for byte with the released version (reference made after `cscript` with `cscripts/nwsaom_plots_defaults.do`; environment variable `NWSAOM_PLOT_REF`). Never drop `noblack` there: new plots (timetest, meta, convergence) may use the helper's black default, released ones may not change. The plot-time check (`capture _nw_gfinish version`, r(199) with a message) sits in every plot command; `estat gof` always needs the helper, the other three only when a plot option is given.
- A program defined inside `nwsaom_estat.ado` is not found by `nwsaom meta` when `nwsaom_estat.ado` has not been loaded yet: helper programs live in a file of their own name.
- With several graphs `saving()` and `export()` insert the graph name before the extension (`gof.gph` gives `gof_gof_outdegree.gph`); after `groups()` the name is always added (the graph names contain `_g<group>`), because one call per group makes one graph each and the files would collide. An `export(`export')` option must not be wrapped in extra quotes when it is passed on (`export("file.png, width(7)")` is one string, not a file and options).

## GMoM (`gmm()`): the statistics are native terms with a zero contribution, added to the model only for the duration of the fit

`SaomEstimateRMGMM()` adds the gmm statistics as `nat_gmm_<name>` terms (plugin codes 700-704, functions of the period's START and END network, no contribution to the objective function, score 0) to the model `M`, runs `SaomRMCoreGMM()` with parameter vector (effects, zeros for the gmm terms, rates) and removes the terms again (`SaomGmmTrim()`), so `estat` after the fit sees the ordinary model. The observed values come from the plugin's `NETSTAT` with the start network of the period (`__saom_sg`, `__saom_curpd`, set by `SaomTVSync()`; `SaomModelHasTV()` must return 1 for the codes 700-719). The Stata side lives in `_nwsaom_gmm.ado` (the `nwsaom` program is at its size limit, see above). RSiena sets n1 = 100 + 7 pp for gmm (robmon.r); with the usual 7 + 3 pp the phase-1 matrices are so noisy that a fit sometimes ends at a wrong point (rates 2.8 instead of 6). A statistic that is a linear combination of the others (the three reciprocity statistics with `reciprocity`) makes the covariance of the statistics singular, also in RSiena (`solve(sigmagmm)`).
## Settings model: ado size cap and plugin flag
nwsaom.ado sits at the code-size cap; new Stata-side code for the settings model lives in `_nwsaom_settings.ado` (option checks) and Mata. The settings flag reaches the plugin through the Mata external `__nwsaom_settings` and the plugin command `SETTINGS|1` (protocol 163); the setting rates travel in the ratesNet/ratesBeh wire slots, the setting distances and step counts in the netdist/behdist/stepsNet/stepsBeh columns. RSiena 1.6.14 never changes with settingLogCreationAct (step type read once), so its estimates are 0; nwsaom applies it to primary-setting creations.

## Mata: an empty range `a..b` with b < a is a DESCENDING range, not empty
In the GMoM code a column index such as `(pNet0+1)..C.pNet` is `(pNet0+1, pNet0)` when no network gmm term was added; the fit then failed with a conformability error (r(503)) or "only n moment conditions vary" (r(498)). Guard every range that can be empty with `if (b >= a)`.

## GMoM with a behavior goes through the several-behaviors estimator
`nwsaom ..., behavior(...) gmm(...)` forces `__ns_mb` (nwsaom.ado) so that the fit runs in `SaomEstimateRMGMMB()` on `SaomMBInit()`/`SaomMBSimManyCB()`, also with one behavior; the old single-behavior estimator has no GMoM. The observed values of the extra terms are overwritten in `C.target` after `SaomMBInit()` (end network / end behavior), the plugin returns the behavior statistics of the gmm terms on the END network (`statBehLag` is overwritten for codes >= 10000).

## GMoM with a second network: terms 720 + v, and the Mata empty-range trap again
`nwsaom multinet, gmm()` adds `nat_gmx_<name>` terms (plugin codes 720 + v, v = 0 crprod, 3 from, 6 to; `SaomMNAddCrossGmm()`, `SaomEstimateMN()` with the optional `gmmitems`) to the model of the chosen network for the duration of the fit; the plugin evaluates the ordinary cross-network statistic with the OTHER network's END graph (`saom_tl_xgend`, set where the end-of-period statistics are computed in MNRUN and MNOBS) and returns 0 in the ministeps. The gmm parameter positions are `(p1o+1)..p1` for network 1 and `(p1+p2o+1)..(p1+p2)` for network 2: both are DESCENDING ranges when there is no term, which silently makes `SaomRMCoreGMMg()` treat ordinary parameters as gmm parameters (symptom: "parameters 7" in the phase 1 trace, a singular phase-3 Jacobian). Guard with `if (gm > 0)`.

## RSiena's egoX_gmm / simX_gmm of a CHANGING covariate cannot be reproduced
`CovariateDependentNetworkEffect::value()` reads `lpChangingCovariate->value(i, period + lSimulatedOffset)` with offset 1 for the gmm statistics, but R hands the C++ code a covariate matrix with waves - 1 columns (`dim(d$vCovars[[1]])` is 30 x 2 for three waves), so the last period reads past the end of the array. The targets then depend on memory content (the same data gave 23.4 and 26.95 in two runs of RSiena 1.6.14, and egoX_gmm alone differs from egoX_gmm together with simX_gmm). Nothing to compare with: `gmm()` refuses `tvcov()`.

## RSiena's `Offset` has no effect in the settings model; `nwsaom.ado` options go through `_nwsaom_offset.ado` (2026-12-06)

`sienaAlgorithmCreate(Offset = c(net = v))` is documented for symmetric networks with modelType 3 and for the universal setting of the settings model. In RSiena 1.6.14 only the first works: for a settings fit the simulated statistics are identical for offsets 0, 50 and -50 (`dev/saom_offset.R`), although `NetworkVariable.cpp` has the line `contribution += pData->universalOffset()`. `nwsaom` therefore implements `offset(#)` for `symtype(confirmation)` only (the log-odds of the alter's confirmation, plugin protocol 290) and refuses it with `settings`. `nwsaom.ado` was at its size limit again: the algorithm options `noallowonly`, `maxdegree()`, `offset()`, `behmodeltype()` are checked and put into the globals NWSAOM_NOALLOWONLY / NWSAOM_MAXDEG / NWSAOM_OFFSET / NWSAOM_BEHABS by `_nwsaom_offset.ado`; the Mata side sends them to the plugin with `SaomOffsetSend()` right after every batch setup (and for single-call simulations: OFFSET1|, BEHABS1|), `nwsaom_estat.ado` sets the globals from `e(offset)` / `e(behabs)`. A new batch-setup site must call `SaomOffsetSend(0)` too, or the option is silently ignored there (the multi-behavior setup `SaomBatchSetupMB` was missed at first).

## ML/Bayes with missing data and two-mode networks (plugin protocol 350)
The chain of `ml` / `nwsaom bayes` carries the imputed start values of missing entries (`bmisp_t` in `native/saom_bayes.c`, sent with `MISSSET|` from `SaomChainMiss`); a diagonal behavior ministep is not an option ministep (`bmkey` versus `bkey`). A two-mode network is the one-mode encoding with structural dyads: `SaomChainPrepare` must set `cfg.structpairs` (global `NWSAOM_MLTM`), otherwise the chain silently runs with all nodes as egos and alternatives (the exact test then fails). RSiena density for the missing prior is ties / (n*n - nmiss), reproduced on purpose.

## GMoM with missing data, composition change, groups and non-directed networks (`gmm()`)
`SaomEstimateRMGMM()` takes the presence matrix, the missing-dyad masks and the model type like `SaomEstimateRMMulti()` and hands them to `SaomNetCtxInit()`; nothing new in the plugin: the GMoM terms (700-704, 710/711) are evaluated on the masked END graph (`gm`, dyads missing at either end of the period removed) and the raw START graph `g0`, which is what RSiena does (`calculateNetworkGMMStatistics()` uses the current network less missings, `pData()->pNetwork(period)` for the start). Groups run through the virtual-wave chain, so the blocks of the other groups are carried unchanged: they add constants to `persistrecip`, `egox` and `simx` (targets then differ from RSiena's by the constant, the estimates do not). In `nwsaom.ado` the `gmm` branch must stand BEFORE the `symmetric | hasnetgate | hrc` branch of the multi-wave chain: before 2026-12 an auto-detected symmetric network with `gmm()` silently fitted the plain Method of Moments. The behavior estimator (`SaomEstimateRMGMMB`, `SaomMBInit`) has no missing-data masks, hence `gmm()` + `behavior()` + `missnet()`/`missbeh()` is refused; it does support composition change and groups through the externals of `SaomMBInit`. A non-directed fit converts the pairwise rate back to RSiena's scale after the fit (`rho -> sqrt(rho / (n_present - 1))`, as `SaomEstimateRMMulti`).

## Two-mode member of `nwsaom multinet` with a behavior: structural setup, padded events, and the Mata `external` trap (2026-12-06)

(1) The estimator with a behavior (`SaomEstimateMNB()`) is a separate function from the network-only one (`SaomEstimateMN()`): the structural dyads of a two-mode member (`cfg.structpairs`, `nfree`) have to be set up in both. Without them the fit runs, the observed statistics are right, but the events act and choose among the actors, so all rates come out too small by nActors / nNodes (here 0.7) and the coefficients differ from RSiena. Compare the rates with RSiena first when a new multinet variant looks "almost right". (2) The events carry the overall mean of the actors' behavior in every wave (`SaomMNPadBeh()`), so mean, range and every centred statistic are those of the actors; the similarity constant is taken over the actors only (`SaomMNSimMean()`). The target printed for `linear` is the uncentred sum over all nodes (only the difference to the simulated statistic enters). (3) In Mata a function that declares `external real scalar x` CREATES the external when it does not exist; testing `findexternal("x") == NULL` afterwards is then useless and later code that tests the external's existence (here `__nwsaom_mn_nA` meaning "a two-mode member is present") dereferences NULL (r(3010)). Use `pointer scalar p = findexternal(...)` for such probes. (4) The plugin lets only the first nAct nodes change the behavior (protocol 410); an event picked for a behavior ministep is a no-op that is counted as a step, as in the network ministeps.

## ml and bayes with groups() and a behavior: per-period behavior constants (2026-12-11)

The plugin chain of `ml`/`bayes` (native/saom_bayes.c, shared with saom_ml.c) used `B->M->behOverallMean`, `behSimMean` and `behVariance` of the first model for every period. With `groups()` these are per group (RSiena keeps them in each group's data object) and live in the per-period model copies `Mpd[pd]` (BATCHSETUP trailer of `SaomGroupsBehConstants()`); network terms already read `Mpd` through `B->Mp[net]`, the behavior code did not. Now `beval_beh` and `bset_period` read `B->Mp[0]`, and every `bstate_t` carries the period's overall mean (`bom`) for the centred behavior. Without groups `Mpd` does not exist (or is an unchanged copy), so existing fits are bit-identical (checked: Glasgow ml and bayes with a behavior, old and new plugin). Validation that catches the old behaviour: `dev/saom_groups_exact_beh.R` (two groups with different behavior means, exact score by enumeration; the old plugin would use one mean). RSiena facts: `sienaGroupCreate()` pools the behavior RANGE over the groups (so nwsaom's overall min/max is right) but keeps mean/similarity/variance per group; `initializeFRAN`/`sienaBayes` refuse composition change with maximum likelihood ("Not possible to use maximum likelihood estimation with composition change"), also in groups. The hierarchical analysis (`nwsaom bayes, hierarchical`) is a separate sampler (native/saom_bayesh.c, network only) and still refuses a behavior. Non-directed networks: `ml`/`bayes` after `groups()` work for the forcing model; note the ML rate parameter of a non-directed network is about 2.5 times smaller than RSiena's `maxlike` rate also in ONE group (35 actors: 1.77 and 1.53 against 4.7 and 4.0), the effects agree.

## One plugin protocol for four feature branches: 430 (2026-12-11)

Four branches that were developed side by side each raised `SAOM_NATIVE_VERSION` on their own: groups() with ml/bayes and a behavior (417), the behavior of the events of a two-mode network (430, `present` 2 marks the events) and multinet with missing ties and composition change (also 430, a different feature). The merged source has ONE number, 430, and its history comment in `native/saom_sim.c` names all of them. A plugin of the merged source has all three features; an older plugin has none of them. The gates in the Mata/Stata code must therefore agree: `_nwsaom_groupsml.ado` (ml/bayes with groups() and a behavior) needs `>= 417`, the behavior of the events (`SaomNativePluginVersion() < 430` in `unw_saom.do`) and the multinet missing-tie/composition-change code (`ver < 430`) need 430. Do not hand-edit one of them without the others, and when the next feature is added use the next free number above 430. The Linux and Windows plugins are built by CI after a push that touches `native/`; until then a macOS-only test of the merged source is all that exists.

The behavior of the events is refused by `ml`, `nwsaom bayes`, `estat gof` and `estat simulate` with a message of its own (`e(behevents)` is 1 after such a fit; the older generic "two-mode with a behavior" refusal of ml/bayes covered it by accident only).

## Covariate effects of later behaviors: tokens in the effect list, 16 slots, term codes 8000 / 8100 (plugin protocol 431)
The behavior covariate slots (`__saom_behcov` in Mata, `saom_behcov_pp` / `saom_tl_cov` / `bcov` in `native/saom_sim.c`) are ONE table shared by all behaviors; a behavior's term only names its slot (`effcov<s>`, `avxalt<s>` ..., `bs<family>_<s>`). So covariate effects of behaviors 2, 3, ... need no per-behavior covariate arrays: `_nwsaom_mbparse` returns the tokens of the effect lists (`from:var`, `avxalt:var`, `family:var`; `r(c<b>)`; for behavior 1 they are appended to `behfrom` / `behavxalt` ... / `behx` in `nwsaom.ado`), `nwsaom.ado` puts the covariates of the later behaviors AFTER those of the first in the slot table (so behavior 1 keeps its slots and results), and `_nwsaom_mbcov` turns the tokens into `effcov<s>` ... for `SaomMBAddTerms()`; `SaomBehCovRename(..., pre)` names the coefficients `beh_<name>_from_<var>`.
The table had 8 slots; protocol 431 has 16 (`SAOM_NBCOV`). Term codes: `effFrom` 125..132 for the slots 0..7 and 8000..8007 for 8..15; the four avXAlt variants 133 + 8 v + s for s < 8 and 8100 + 8 v + (s - 8) above; `bs<f>_<s>` was already 16 wide (300 + 16 f + s - 1). In Mata the slots 9..16 of effFrom / avXAlt and the `bs` slots above 8 are `bn_<code>_<slot>` terms (native only, no Mata functions `stat_saom_effcov9` ...); the labels for these come from `_sb_label()`. The dyadic covariate slots of `behw()` (`saom_bdy`, 8) are NOT widened.
The setup string of `SaomBatchSetupMB()` was sent in one piece ("too many options" with about ten covariates over several behaviors); it goes through `SaomSendTail()` now. `nwsaom.ado` was over the program-size limit again after this change; `behshape()` / `behnet2()` parsing moved to `_nwsaom_behshn.ado`. A plugin older than 431 is refused for covariate effects of later behaviors and for more than eight covariates (`_nwsaom_mbcov, check`), not silently run in Mata.

## groups() with changing dyadic covariates: matrices per virtual period, centring per group (no plugin change)
`tvdyadcov()`, `tvdyadcovrecip()`, `tvdyadx()` with `groups()`: the model is registered on the chain of VIRTUAL periods, so `SaomRegDycTV()` calls `SaomDycTVPrepG()`, which maps virtual period pd to (group g, period i) and takes the matrix `stem<k>`, k = `wl[g,i]` (the START wave of the period in its group, as `SaomGroupsTvExpand()` does for tvcov); `_nwsaom_nx.ado` therefore must not check `stem1..stem(virtual periods - 1)` (it skips the check when `SaomGroupsMode()`, Mata reports a missing matrix with r(111)). Two things that are easy to get wrong: (1) RSiena centres the varDyadCovar of EACH group's data object by that group's own mean (non-missing off-diagonal cells of the group's period matrices), not by the overall mean; the observed statistic then equals siena07's target exactly (a pooled or overall mean does not); (2) the cells between two groups are cut to 0 in every virtual-period matrix, otherwise the W effects (WWX, XWX, ...) see paths through other groups. `SaomModelSubsetBegin()` cuts `edgecovpd` to the group's actors and periods (like the history memory); `edgecovpd` of the single-group fit has `levels` empty, so the history test (`levels[1]` 760..763) is the only thing that tells the two apart. A test of the observed statistic needs the target matrix: `NWSAOM_TRACE 5` writes `__nwsaom_tr_target` only in the gmm() path, hence the dummy `gmm(egox:zz)` in `cscripts/test_nwsaom_groups_tvdyad.do`; its columns follow the coefficient order of `e(b)`. Mind that `nwcommands_main` (the released core checkout) can have a Mata library with a different hash than the one the package libraries were built against: run the suite with the develop checkout when `run_tests.sh` says "the core Mata library changed".
## ml and bayes with the codes 10/11: the chain reads the sets from the fit, and the two-mode inference must not see them (plugin protocol 490, 2026-12-12)
`nwsaom ml` / `nwsaom bayes` do not rebuild the structural sets: `SaomStructMLCheck()` (unw_saom_struct.do) restores the sets of the last fit (`__nwsaom_last_sset`, `SaomStructRestoreLast()`), checks RSiena's impossible changes and zero-change periods, `SaomChainPrepare()` sends them with `SaomStructSend()` and the ado calls `SaomStructReset()` afterwards (also after an error). In the plugin the sets live in the per-period copies `batch_cur->Mpd[pd]` (STRUCTSET), never in the base model `M`: `bctx_open()` infers a two-mode network from the base `M->nstruct` and so is not confused by user codes. A fit with codes is NOT a two-mode fit; if a future change puts user dyads into the base model the inference breaks.
The chain draws egos per variable: with frozen actors (no free alternative) the network ministeps use `B->eact[pd]` (`B->pel`), behavior ministeps all n actors, so `bmove_diag()` draws the variable BEFORE the ego when `B->pel` is set (the random stream of every fit without frozen actors is unchanged: ego first, then variable, as before).
RSiena's ML rate score is `-n + count/rho` with n = ALL actors (`DependentVariable::calculateMaximumLikelihoodRateScores`), also those with rate 0; with frozen actors its rates come out much too low (4.0 against 6.2 of the method of moments on the `frozen` data of dev/saom_ml_struct.R). nwsaom uses the actors that can act (exact score checked by enumeration, dev/saom_ml_exact_struct.R). Do not "fix" this to match RSiena's rates.
## multinet with a two-mode member: missing masks, presence gate, plugin override (2026-12-12)
- The missing-tie masks of a two-mode member are actors x events; `SaomMNAddMiss()` permutes them to the actors-first node order of the embedding and `SaomMNImputeMiss()` pads the masks of one-mode members with zeros up to the n of the combined graph (else r(3301) subscript invalid).
- The plugin ignored the presence of nodes for members with structural dyads (a two-mode member is one); `haspres` in `simulate_period_mn()` no longer tests `nstruct` (protocol 460). Composition change with a two-mode member on an older plugin gives wrong results silently, so `SaomMNTwoModePres()` checks the version.
- Leaving times inside a period together with a two-mode member differ from RSiena (period rates of the two-mode member up to about 8 percent lower in the second period, cause not found); refused. Joining inside a period and whole-wave presence agree.
- Testing a locally built plugin: set the Mata external `__nwsaom_saom_plugin` to the FULL file name including `.plugin`; the adopath copy is not used because lib/plugins is searched first. Never cp over a loaded plugin (rm first).
## `estat gof` / `estat simulate` after `nwsaom multinet` with a two-mode member (2026-12-12)

(1) The two-mode member lives in a graph on ALL nodes (actors first, then events; GOTCHA above); the simulations of `estat` must set the structural dyads of BOTH members exactly as the estimators do (`SaomMNStructTM()` in unw_saom.do, used by `SaomMNSetupBatch()` and, in nwsaom_estat.ado, `SaomMNSetupBatchB()`), otherwise the events act and the actors choose among all nodes and every tie count is wrong. (2) The matrices of the statistics must be cut to the member itself (`SaomMNMember()`: actors x events for the two-mode member, actors x actors for the one-mode member): with the full n x n matrix the one-mode member would count the events as isolated actors and the degree distribution would be wrong. The behavior in memory is padded with the actors' mean for the events (`SaomMNPadBeh()`): cut it to the first nA values as well. (3) RSiena trap when comparing with `sienaGOF`: `sparseMatrixExtraction0()` does `diag(x) <- 0` on the OBSERVED matrix also when it is rectangular (bipartite), so ties (i, i) of the actor-by-event matrix are missing from the observed degree distributions (not from the simulated ones). A comparison on data with such ties looks like a swapped outdegree/indegree or a wrong p-value (observed 3 1 7 8 7 4 instead of 2 2 5 10 6 5 here); the reference data of the test (dev/saom_gof_mn2m_B*.csv) have no (i, i) ties. nwsaom counts all observed ties (single two-mode fits too, unchanged). (4) `RSiena`'s TriadCensus fails on a bipartite network (`mat + t(mat)` non-conformable), so no triad statistic exists for the two-mode member. (5) Mata functions defined in nwsaom_estat.ado are private to that file: a do-file checking them must define its own copies.
## The behavior of the events in `nwsaom multinet`: the actors carry the events' mean, the plugin flag is global (plugin protocol 500)
(1) With a two-mode member the multinet behavior vector has one row per node, actors first. For a behavior of the events the ACTORS are padded with the overall mean of the events (`SaomMNPadBeh()`, the mirror image of the padding of the events for a behavior of the actors), so mean, range and every centred statistic are those of the events; `SaomMNBwActors()` returns the EVENT rows then (used for the similarity constant and `SaomNbSim()`). The flag is the Mata external `__nwsaom_mn_evb` (set in `nwsaom_multinet.ado`, dropped at the start of every call; `findexternal()` probes only, see the external trap above) and the plugin command `MNEVB|0/1` sent by `SaomMNConstraintSend()` before every run (a static `mn_evb` in `simulate_period_mn()`; an old plugin has no such command and the fit is refused by the version check). (2) The behavior ministep picks a node uniformly among all `n` nodes and a node of the wrong kind is a counted no-op, so the rate of the behavior is a rate PER EVENT (as for a behavior of the actors); starting rate: `SaomBehaviorRateStart()` of the events only (the padded actors dilute it). (3) The behavior variables of the events are not read by `SaomMNEventData()` (that one demands missing values for every actor): `SaomMNEvFill()` makes the padded variables, `SaomMNEventValues()` reads them back in the order of the events of the graph. `_nwsaom_automiss` would otherwise count the actors' missing values as missing behavior values. (4) Missing ties of a one-mode network next to a two-mode member crashed in `SaomMNImputeMiss()` (r(3301)): the mask has the size of the one-mode network (actors), the graph has the events too; the mask is padded. Missing ties of the two-mode network itself are still refused (`_nwsaom_nomiss`, r(416)); RSiena has them.

## Integration gap-int2 (seven gap branches merged, one plugin protocol 500)

- Each gap branch had its own protocol number (450 groups + codes, 460 multinet two-mode composition change, 480 groups + two-mode, 490 ml/bayes + codes, 500 events behavior). The merged `SAOM_NATIVE_VERSION` is 500 and every feature keeps its own minimum in the Mata/ado gates (`SaomStructOn() & ver < 450` with groups, `_nwsaom_groups.ado` 480, `SaomMNTwoModePres()` 460, the ml chain 490, `SaomMNEvb()` 500): an older plugin refuses exactly the combinations it cannot run. The comment of `SAOM_NATIVE_VERSION` lists the numbers in the order they were merged, not sorted.
- Groups with a two-mode network and the structural lists of protocol 450 meet in `simulate_period()`: the free-alternative lists `fr_off` of the model TRAILER (two-mode mask) cover all groups; only the lists that `sf_csr_build()` made with the group lists (`M->sflag`) are group-limited. The 450 branch must therefore test `M->sflag`; without it two-mode groups drew their events from the other groups (estimates 0.5 too high).
- A `git merge` of docs with "keep both" silently dropped the closing lines of an `if` block in `unw_saom.do` (two neighbouring gates); the symptom was `'(' found where nothing expected` at the next function, in a Mata build log that is 30,000 lines long. After a merge of `unw_saom.do` check the brace balance per function before building.
- `test_nwsaom_multinet` is slow, not stuck, under Stata 18: line 71 is a loop of about 40 `nwsaom multinet` fits; it takes about 5 minutes in Stata 17 and 7 in Stata 18 (the main thread is in Stata's own interpreter, re-reading the ado files). No output is printed inside the loop.
- A behavior of the events of a two-mode multinet member with missing ties of the two-mode network stops with r(416) (not validated; the missing-tie support of the two-mode member and the events behavior were built independently).
- Groups together with a two-mode network and the codes 10/11 runs (the estimates stay close to those without the codes) but was not compared with RSiena.
