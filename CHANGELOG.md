# Changelog

All notable changes to nwsaom are documented here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the
project uses [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added
- **`groups()` together with changing dyadic covariates** (`tvdyadcov()`, `tvdyadcovrecip()`, `tvdyadx()`), for the Method of Moments, `ml` and `nwsaom bayes`, as RSiena's `varDyadCovar` in every group's data object. The matrices `stem1`, `stem2`, ... cover all actors; a period of a group takes the matrix of its start wave, cut down to the cells within the group, and `tvdyadcov()` / `tvdyadcovrecip()` centre each group by the mean of its own matrices. The observed statistics equal siena07's targets. `estat gof`, `estat simulate` and `estat importance` run per group after such a fit.
- **`groups()` together with structural zeros and ones** (the codes 10 and 11 in the wave networks), for the Method of Moments, conditional and unconditional, also with `gwaves()`, `history`, endowment/creation and the other options that work with the codes. Every group carries its own sets in each of its waves; a code between two groups is ignored (those dyads are no alternatives); an actor with no free alternative in its group does not act. The targets and the observed distances of the periods equal RSiena's `siena07` on a group object and the estimates agree within the Monte Carlo error. `estat gof`, `estat simulate`, `nwsaom simulate` and `estat importance` run per group with the sets of the group. `ml` and `nwsaom bayes` with the codes (with or without `groups()`) and the deprecated `structural(matname)` with `groups()` stop with r(198) as before. Needs the current native plugin (the free alternatives of an actor with structural dyads are those of its own group).
- **`ml` and `nwsaom bayes` with structural zeros and ones (the codes 10 and 11 in the wave networks).** Directed one-mode network, with or without one co-evolving behavior, no missing network data. In the chain of ministeps the dyads that are structural at the start of a period are not alternatives, an actor with no free alternative cannot act (rate 0, the rate density and the rate score count the actors that can act), a dyad that is structural at the end only is free during the period, as RSiena's `maxlike`. As RSiena the estimators stop with r(198) when a structural zero at the start of a period is a tie at its end (or a structural one is no tie) and when a period has no change. Needs the compiled plugin of this release (plugin protocol 490); fits without codes are unchanged (identical to the last digit). On 50 actors with structural blocks (two classes with cross-class dyads coded 10 and 24 dyads coded 11, also with sets that change from wave to wave) the estimates agree with `siena07(maxlike = TRUE)` of RSiena 1.6.14 within the seed variation (three seeds each; outdegree -3.02 and -3.03, reciprocity 2.50 and 2.48, transitive triplets 0.63 and 0.65), and the mean score of the chain of a four-actor model with structural dyads and a frozen actor equals the exact score from enumeration. Test `test_nwsaom_ml_struct.do`.

### Changed
- With actors that cannot act (every dyad structural) the rates of `ml` differ from RSiena's: its rate score counts all actors and its rate estimates are biased downwards (50 actors, four frozen: RSiena 4.0 and 3.2, method of moments 6.2 and 4.1, `ml` 5.8 and 4.4); the effects agree.
- Two-mode and non-directed networks, missing network data and the deprecated `structural()` with `ml` or `nwsaom bayes` stop with a message that says what is covered (`ml` and `nwsaom bayes` were refused with any code).
- **`groups()` with a two-mode network.** Several groups of a two-mode (bipartite) network are estimated jointly, as RSiena's `sienaGroupCreate()` of bipartite data sets: every group has its own actors and its own events (the numbers may differ), the wave networks are the stacked bipartite networks, and the group variable has a value for every node, events as well as actors. Method of Moments (conditional and unconditional), `ml` and `nwsaom bayes` work after such a fit; `e(groupn_events)` gives the events per group, the centred degree effects `inpopc` and `outactc` use the averages of each group. Checked against RSiena 1.6.14: the observed statistics equal siena07's targets and the estimates and rates agree. Not available with groups and a two-mode network (r(198)): `ratecov()`, `behavior()`, `present()`/`joinat()`/`leaveat()`, `missnet()`, `dyadcov()`, `netx()`, `ownx()`, `avdeg()` and the `estat` commands that need the per-group model.

### Fixed
- A two-mode fit followed by a one-mode fit in the same session could leave the mark of the two-mode network behind (one `mata drop` list stopped at the first name that did not exist).
- **`nwsaom multinet`: missing tie values in a two-mode or non-directed member** (Method of Moments). The statistics equal siena07's targets and the estimates agree with RSiena 1.6.14 within seed noise (two-mode with directed, two-mode with non-directed, directed with non-directed). The missing masks of a two-mode member are permuted to the actors-first order of the combined node set; masks of one-mode members next to a two-mode member are padded with the isolated events.
- **`nwsaom multinet`: composition change (`present()`, `joinat()`, `leaveat()`) with a two-mode member**, also next to a non-directed member (Method of Moments). Needs the native plugin of the new protocol (460; with an older plugin the fit stops with a message that asks for the update).
- Test `cscripts/test_nwsaom_mn2mode.do` (in the quick list).

### Changed
- Refusals inside `nwsaom multinet` say exactly what remains: a leaving time inside a period (`leaveat()` not a whole wave number) with a two-mode member; a composition change given for the event nodes of a two-mode network (RSiena stops there too); structural codes 10/11 in a two-mode or non-directed member, together with missing ties, or with `behavior()`.
- **`estat gof` and `estat simulate` after `nwsaom multinet` with a two-mode network**, with or without a behavior of the actors (RSiena's `sienaGOF` with `OutdegreeDistribution` / `IndegreeDistribution` / `BehaviorDistribution`, and `siena07` simulation). The two-mode network is judged on its outdegree (events per actor) and indegree (actors per event) distributions, the one-mode network on its actors (outdegree, indegree, geodesic), the behavior on the actors. A geodesic row of the two-mode network is marked n/a (no `r(p_net#_geodesic)`); a triad census is not offered after `nwsaom multinet`. `generate()` saves the two-mode network as a two-mode network. The goodness-of-fit p-values, the simulated tie counts and the simulated behavior means agree with RSiena 1.6.14 within Monte Carlo error. No change of the native plugin.

### Changed
- `estat importance` after `nwsaom multinet` with a two-mode network stops with a message that says why: RSiena's own importance function (`sienaRI`) does not support two-mode networks.
- **`nwsaom multinet`: a behavior of the events of a two-mode network** (RSiena `sienaDependent(type = "behavior", nodeSet = <events>)` next to a one-mode network and a two-mode network), Method of Moments. Recognised from the data: the `behavior()` variables have values for the event nodes only. Behavior effects `linear` and `quadratic` (`beheff1()` / `beheff2()`); network effects of the behavior on the two-mode network `behaltx` and `netbeh:altsqx` (RSiena's `altX`, `altSqX`); the one-mode network has no effect of it. The events change their behavior with a rate per event; the actors carry the events' mean as a placeholder. Refused with r(198), with a message: `behegox`, `behsim`, `behegoplusalt`, the behavior as covariate of a cross-network effect, `missbeh()` and missing values of the events, `behint()`, `beheff12()` / `beheff21()`, `ml`, `nwsaom bayes`, `estat gof` / `simulate`. RSiena 1.6.14 (`dev/saom_rsiena_mn2m_evbeh.R`, 30 actors, 12 events, 3 waves): observed statistics equal the siena07 targets (two-mode outdegree 203, altX 33.1667, altSqX 300.3056, one-mode outdegree 241, quadratic shape 31.3333) and the estimates of three seeds agree with three siena07 seeds (two-mode density 0.17 / 0.17, altX 0.16 / 0.16, altSqX -0.11 / -0.10, linear -0.33 / -0.33, quadratic 0.27 / 0.27). Needs the native plugin of protocol 500 (Linux and Windows plugins come from the CI rebuild) and rebuilt Mata libraries. Test `test_nwsaom_mn_evbeh` (quick list).
- **`nwsaom multinet`: missing ties of the one-mode network next to a two-mode network.** It stopped with r(3301) (a subscript error in the imputation); the missing ties of the one-mode network are now imputed and left out of the statistics as without a two-mode network (RSiena 1.6.14, `MISS=2` of `dev/saom_rsiena_mn2m_evbeh.R`: target 237, estimates agree). Missing ties of the two-mode network stay refused (r(416)).

### Changed
- `nwsaom_ml` and `nwsaom bayes` after `nwsaom multinet` with a behavior of the events say so (they said that two-mode networks are not implemented).

## [1.15.0] - 2026-12-12

### Added
- **Covariate effects on every behavior of a model with several behaviors.** The covariate effects of the behavior (`behfrom()`, `behavxalt()`, `behavsamexalt()`, `behtotxalt()`, `behtotsamexalt()`, `behx()`; RSiena's effFrom, avXAlt, avSameXAlt, totXAlt, totSameXAlt and the behavior-by-covariate families) can be given in the effect list of any behavior, as tokens `from:var`, `avxalt:var`, `avsamexalt:var`, `totxalt:var`, `totsamexalt:var` and `family:var`: `behavior(a1 a2 a3 : linear avalt from:sex | s1 s2 s3 : linear avalt from:sex avxalt:age)`. Coefficients `beh_<name>_from_sex` and so on. In the list of the first behavior a token is the same as the option (`behfrom(sex)` and `from:sex` give identical fits); the options keep working as before. Constant covariates and `tvcov()` stems; a covariate used by several behaviors is one covariate. Estimates agree with RSiena 1.6.14 (effFrom on both behaviors, avXAlt, a model with twelve covariate effects).
- **Sixteen covariate slots instead of eight** for the behavior covariate effects (`behfrom()`, `behx()`, the other covariate options and the effect-list tokens together). The native plugin needs the current build for covariate effects of the later behaviors and for more than eight covariates; with an older plugin `nwsaom` stops with a message.

### Changed
- A `behavior()` model with several behaviors and many covariates sends its setup to the plugin in pieces (it stopped with "too many options" when the covariates made the setup string long).
- The parsing of `behshape()` and `behnet2()` moved to its own ado file (`nwsaom.ado` is at Stata's program-size limit); the results are unchanged.

## [1.14.0] - 2026-12-11

### Added
- **`gmm()` with a changing covariate (`tvcov()`).** The generalized method of moments takes the statistics of a covariate of `tvcov()` (`egox:name`, `simx:name`; RSiena's `egoX_gmm`, `simX_gmm` of a `varCovar`), also with `groups()`, a non-directed network, a behavior and composition change, and a covariate of `tvcov()` can be an effect of the model in the same fit. RSiena evaluates the statistic with the covariate of the next period; for the last period (of each group) it reads past the end of the covariate's data (its own targets differ between runs), where nwsaom takes the covariate of the period itself. Test `test_nwsaom_gmm_tv`.
- **`ml` and `nwsaom bayes` with `groups()` and a co-evolving behavior.** One likelihood over all groups with the behavior ministeps and the behavior rates of every period of every group, as RSiena's `siena07(maxlike = TRUE)` on a group object; the constants RSiena keeps per group (mean of the behavior, its variance, the similarity mean) are those of the group of the period. Needs the new native plugin (older plugins stop with a message). The mean score of the chain agrees with the exact score by enumeration for two groups with different behavior means, and the estimates agree with RSiena 1.6.14's `maxlike` on three groups. Composition change with `groups()` and `ml`/`bayes` stops with RSiena's message "Not possible to use maximum likelihood estimation with composition change".
- **`ml` and `nwsaom bayes` after `groups()` with a non-directed network of the forcing model** (checked against RSiena's `maxlike`; the effects agree).
- **Missing ties in a two-mode network.** `nwsaom` treats missing cells (Stata missing values in the matrix, or a 0/1 actors-by-events `missnet()` matrix per wave) of a two-mode network as RSiena does, for the Method of Moments, `ml` and `nwsaom bayes`. The prior density of the start values follows RSiena 1.6.14.
- **A behavior of the second node set (the events) of a two-mode network** (RSiena `sienaDependent(type = "behavior", nodeSet = ...)`), recognised from the data (values for the events, missing for every actor). Effects: `linear`, `quadratic`, `behshape()`, `behx()` with endowment/creation, and `behaltx` / `netbeh(altsqx)` for the network; the effects tied to the network direction are refused with r(198). Not with `ml`, `nwsaom bayes`, rate covariates, several behaviors, `estat gof`/`simulate` or `nwsaom multinet` (still refused). Needs the new native plugin.
- **`nwsaom multinet`: missing tie values.** Ties with a missing value in the waves of either network are imputed for the simulation and left out of the statistics, as RSiena does (Method of Moments); with `ml` and `nwsaom bayes` the missing values are part of the augmented data. Also with a co-evolving behavior (missing behavior values under `ml` and `nwsaom bayes` after `nwsaom multinet` with a behavior).
- **`nwsaom multinet`: composition change** with `present()`, `joinat()` and `leaveat()` (Method of Moments, also with a behavior); `ml` and `nwsaom bayes` after such a fit stop with r(198), as RSiena does not offer composition change with maximum likelihood.

### Changed
- **Refusals say what is and is not done.** The messages that said "not yet available" or "not yet supported" (estat after several behaviors, groups(), nwsaom continuous, multinet, structural zeros and ones, the settings model, tvcov(); ml, bayes and the hierarchical analysis; structural(), joinat()/leaveat(), the rate effects, tvcov() with interact()) now state what is implemented and what is not. Where RSiena itself refuses a combination (maximum likelihood and Bayesian estimation with composition change, single group or several) the message says so. The help files and the manual use the same wording.
- `ml` and `nwsaom bayes` say that several co-evolving behaviors are not available (they stopped with "the coefficient vector does not match the model"). The behavior rates of `nwsaom bayes` after `groups()` carry RSiena's period numbers in the table.

## [1.13.1] - 2026-12-11

### Changed
- **Clearer refusals.** `groups()` with a two-mode network says that two-mode networks are not available with `groups()` (it said "combinable with: structural"). A behavior given for the event nodes only in `nwsaom multinet` with a two-mode network stops with r(198) (it was read as an all-missing behavior of the actors). `estat convergence` after `nwsaom multinet` stops with r(198) and a message (it said "last nwsaom estimates not found", r(301)).
- **Documentation corrected.** The help files, the manual and the website state what `ml`, `nwsaom bayes`, `groups()`, `nwsaom multinet`, `estat` and `gmm()` do and refuse, as measured: `ml` and `nwsaom bayes` work with `groups()` for a directed network without a behavior (also with missing ties) and stop with a behavior or composition change; missing data are covered for a directed network, not for a non-directed, a two-mode or a `multinet` fit; the structural codes are refused with `groups()`, `ml` and `nwsaom bayes`; `estat` after `multinet`, after a two-mode fit and after `tvcov()`; outdated "only one group" and "not yet" wording removed. New test `test_nwsaom_limits` asserts the refusals.

## [1.13.0] - 2026-12-10

### Added
- **`rmoptions()`: the algorithm controls of RSiena's `sienaAlgorithmCreate()` for the Method of Moments** (also in `nwsaom multinet`): `nsub(#)`, `n2start(#)`, `reduceg(#)`, `truncation(#)`, `doubleaveraging(#)`, `diagonalize(#)` and `standardizevar(#)`, with RSiena's names, meaning and defaults (for example `rmoptions(nsub(3) n2start(100) reduceg(0.4))`). Without the option nothing changes (the numbers are identical for the same seed). Not with `ml` or `gmm()`; `diagonalize(1)` is not offered. Defaults are RSiena's. The manual lists every `sienaAlgorithmCreate()` argument with its counterpart.

## [1.12.2] - 2026-12-10

### Fixed
- **The Linux plugin did not load on Ubuntu 22.04** (and other systems with a C library older than 2.38): it was built against a newer C library than those systems have, so every fit fell back to the slow Mata engine (or stopped for effects without a Mata implementation). The Linux plugin is now built on Ubuntu 22.04 and the build checks that it needs no C library newer than 2.34; it loads on glibc 2.34 or newer.
- **A plugin that exists but cannot be loaded is no longer reported as "plugin too old for this model".** The warning and `e(engine_why)` now quote the system's own load error (for example the missing C library version), say that the model runs in the slow Mata fallback meanwhile, and point to `nwinstall, buildplugin(nwsaom)` (needs a C compiler: gcc and make on Linux) and the installation page https://nwcommands.org/nwsaom/install/. The message for a missing plugin file gives the same advice. "Plugin too old" stays for a true version mismatch.

## [1.12.1] - 2026-12-09

### Fixed
- **A fresh `net install nwsaom` lacked the helper file `_nwsaom_history.ado`** (1.12.0 only): every `nwsaom` call stopped with "command _nwsaom_history is unrecognized". The file is now in the package; the release checks compare the package file list with the files of the repository. No other change.

## [1.12.0] - 2026-12-09

Summary: 1,159 of the 1,201 effects of RSiena 1.6.6 are implemented. New: the generalized method of moments beyond the directed one-mode case, many more effects of a continuous behavior (network effects, interactions, the Wiener parameter), a cross-network effect with a two-mode network, and relational-history effects (`history`, `historygwesp()`). Needs the native plugin of this release (the Linux and Windows plugins are built by the CI after the push) and the rebuilt Mata libraries.

### Results that change (read before you re-run old analyses)
- **Unconditional estimation with structural codes 10/11** where actors cannot act in a period (whole rows of 10): the rate estimates and the convergence were wrong before (see Fixed); results of such fits change. No change for fits without structural codes or with conditional estimation.
- **`estat gof`, `estat simulate` and `estat mems` after a fit with a changing covariate** (`tvcov()`, `tvdyadcov()`, `tvdyadx()`, ...) now use each period's own covariate values (see Fixed); their output changes for such fits. Estimates themselves are unchanged.
- No default of an estimation option changed otherwise; all other results of earlier analyses are reproduced.

### Added
- **Relational history: `history`, `historydecay(#)`, `historystatic` (nwsaom only).** A creation effect for re-forming a tie that existed before: for an absent tie i->j its value is exp(-lambda x age) if the tie was present earlier (age = time since it was last present, in periods; lambda = `historydecay()`, default 0) and 0 otherwise. The memory starts from the observed waves (a tie last observed at wave L and absent at the start wave m is taken to have ended midway, age (m - L) - 0.5) and is updated in the simulation when a ministep dissolves a tie, which then starts at age 0.5 like an observed ending (this keeps the fit with lambda > 0 stable: on s50 with lambda 1 the dynamic version converges, history 6.0, SE 1.0). The target is the creation statistic with the start-of-period memory. `historystatic` freezes the memory at the start of the period; it is RSiena's X(creation) of that memory matrix as a changing dyadic covariate, and on s50 (three waves) the targets are identical (history 14 at lambda 0, 8.4914 at lambda 1) and the estimates agree with siena07 1.6.14 within 0.05 SE (conditional and unconditional, three seeds each; `dev/saom_history.R`, `dev/saom_history.do`). Network-only, one directed one-mode network, Method of Moments, at least three waves; other settings are refused with a message. The dynamic version with lambda > 0 is estimated unconditionally. Native plugin protocol 411 (term codes 760 / 761; the Linux and Windows plugins come from the CI rebuild); the effect has no Mata implementation. Test `cscripts/test_nwsaom_history.do` (quick list); design and validation in `docs/HISTORY_EFFECTS.md`.
- **`historygwesp(#alpha)` (nwsaom only): relational history through third parties ("my ex's friends").** A creation effect for i->j that weighs the 2-paths i -> h -> j whose first leg is a former tie of i (its memory value, as for `history`) and whose second leg is a current tie h->j, with GWESP discounting exp(alpha) (1 - (1 - exp(-alpha))^w), w = sum_h M_ih x_hj. The history effects now read one memory network M in the plugin and share `historydecay()` and `historystatic` (protocol 412, codes 762 / 763). With `historystatic` and a large alpha it is RSiena's WXX(creation) of the memory matrix: on s50 the targets are identical (13 at lambda 0, 7.8849 at lambda 1) and the estimates agree with siena07 1.6.14 (1.778 vs 1.809 and 2.944 vs 2.956, means of three seeds; SE 0.46 / 0.73); a hand-computed toy panel and dynamic checks are in `cscripts/test_nwsaom_history.do` (`dev/saom_historygwesp.R`, `dev/saom_historygwesp.do`).
- **`historybuild(#tau)` and `historysimweight(#w)` for the history effects (nwsaom only).** `historybuild()` weighs the memory of a tie by the duration d of its last episode, (1 - exp(-d/tau)) exp(-lambda x age) (observed runs of waves k..L: d = L - k + 1, a missing value ends a run; simulated episodes: creation to dissolution, a tie present at the period start continues its observed duration; default 0 = no weight). `historysimweight(w)` makes the dynamic memory the mixture w x live memory + (1 - w) x start-of-period memory (frozen as with `historystatic`; default 1 = the dynamic version, 0 = `historystatic` to the digit; a fixed sensitivity setting, not estimated; protocol 414). With the defaults every earlier result is unchanged to the digit. On s50 the dynamic version with lambda 1 converges with tau 0.5 (history 7.0, SE 1.3) and tau 2 (15.6, SE 3-4). Plugin protocol 413 (a new encoding of the period-start memory matrix: the history effects need this plugin).
- **History effects with structural codes 10/11 and with `groups()`.** `history`, `historygwesp()` and their settings now work with the codes 10/11 in the wave networks (and the deprecated `structural(matname)`, converted to them): the memory counts a structural one as a tie and a structural zero as no tie, the dyads fixed in a period are not alternatives, and the target uses the end network with the start-structural dyads at their start value (RSiena's replaceNetwork). On s50 with changing classrooms (cross-class dyads 10, a few 11s) the `historystatic` targets equal RSiena's X(creation) of the memory matrix (8 and 4.8522) and the estimates agree with siena07 1.6.14 within 0.03 SE (conditional and unconditional, lambda 0 and 1, three seeds; `dev/saom_history_codes.R`, `dev/saom_history_codes.do`). With `groups()` each group's memory is built from its own waves only (no memory across the joins of the chain of virtual waves); the period-start matrices equal those of separate fits of the groups exactly, the targets equal RSiena's `sienaGroupCreate()` ones (9 and 5.4588) and the estimates agree within 0.04 SE (`dev/saom_history_groups.R`, `dev/saom_history_groups.do`); `estat simulate`/`gof` work per group. `groups()` together with structural codes stays refused (not implemented in nwsaom at all). No plugin change.
- **`nwsaom continuous, zeffects(wiener)`**: RSiena's `wiener` effect (`getEffects(onePeriodSde = TRUE)`): for two waves the Wiener parameter of the noise is estimated and the scale parameter is fixed at 1. Without it the Wiener parameter is 1 and the scale parameter is estimated, as in RSiena. Estimates and targets agree with siena07. Needs the native plugin of this release (protocol 416).
- **`nwsaom continuous, gmm(egox:behavior simx:behavior)`**: RSiena's generalized method of moments with egoX_gmm and simX_gmm of the continuous behavior as the covariate. Observed statistics 44.9325 and 28.1366 equal the siena07 targets (`dev/saom_gmm_cont.R`, `cscripts/test_nwsaom_contnet.do`); estimates agree with five siena07 seeds within siena07's own Monte Carlo spread (RSiena converges poorly with these statistics). Not with `theta0()` or `fix()`.
- **GMoM beyond the directed one-mode case.** `nwsaom multinet ..., sym1 [sym2], gmm(crprod from to)` (a non-directed first network, the second one directed or non-directed), `gmm(net1:to)` / `gmm(net2:from)` with a two-mode network and a one-mode network on its actors (RSiena's crprod_gmm, from_gmm, to_gmm), and `nwsaom, symmetric behavior(...) gmm(egox:behavior simx:behavior)` (egoX_gmm and simX_gmm of a non-directed network with the dependent behavior as the covariate). The observed statistics equal the siena07 targets (67/66/85 and 98/176/122, 253, 41.78/6.38); estimates agree with five siena07 seeds (`dev/saom_gmm_mnsym.R`, `dev/saom_gmm_symbeh.R`, `cscripts/test_nwsaom_gmm_symmn.do`). The GMoM statistics of a changing covariate stay refused for a non-directed network as for a directed one: RSiena reads the covariate beyond its last wave and its own targets change from run to run.
- **`nwsaom continuous`: five more network effects of the continuous behavior, `netbeh:samextranstrip`, `diffxtranstrip`, `samextransrectrip`, `diffxtransrectrip` and `indties`** (plugin protocol 415 for the interactions below; the same protocol carries the quirks). RSiena truncates the difference of two centred covariate values to an integer in the same/different triplet effects, so values less than 1 apart count as equal, and the centre is its mean of the wave means (a difference of exactly 1 can fall just below 1); `indties` does not count the actor itself with a continuous variable. Observed statistics equal the siena07 targets on the test data and on the data rounded to halves (`dev/saom_continuous_net.R`, `cscripts/test_nwsaom_contnet.do`). `avgroupegox` and `totgroupegox` stay refused: RSiena returns 0 for a continuous variable.
- **`nwsaom continuous`: 36 more network effects of the continuous behavior** (`effects(netbeh:absdiffx netbeh:egosqx ...)`, RSiena's effects of "a continuous dependent variable" of the network: squared, threshold, difference, higher/lower, same/different with reciprocity, activity, triads and four-cycles, ego-times-alter and similarity effects; the names of `netbeh()` for a discrete behavior). The covariate is the behavior at the start of the period, centred by its overall mean, and it evolves during the simulation. Effects that `siena07` cannot evaluate with a continuous variable (`outxmore`, `inpopx`, `outpopx`, `inactx`, `outactx`, `samexinpop`, `diffxinpop` and the distance-two effects) and effects whose statistic is not reproduced (`samextranstrip`, `diffxtranstrip`, `samextransrectrip`, `diffxtransrectrip`, `indties`, `avgroupegox`, `totgroupegox`) are refused with an error message. No new plugin code. The observed statistics equal the targets of RSiena 1.6.14 on the test data and on the data rounded to halves, and two estimations agree with RSiena within Monte Carlo error (`dev/saom_continuous_net.R`, `cscripts/test_nwsaom_contnet.do`).
- **`nwsaom multinet`: `cross1(samewxclosure:behavior)` with a two-mode network** (RSiena's sameWXClosure of a two-mode network with the behavior of the actors as the covariate). Observed statistic and estimates agree with RSiena 1.6.14 (`dev/saom_rsiena_mn2m_beh.R`, `cscripts/test_nwsaom_mnnodesets.do`). No new plugin code. The other cross-network effects with the behavior as covariate stay refused together with a two-mode member.
- **`nwsaom continuous`: interactions of the effects of the behavior** (`zeffects(avalt indeg avalt#indeg)`, RSiena's `contUnspInt` made with `includeInteraction()`); the coefficient is `cont_avalt_x_indeg`. Observed statistic and estimates agree with RSiena 1.6.14 (`dev/saom_continuous_int.R`, `cscripts/test_nwsaom_continuous.do`). New plugin code (protocol 415): the Linux and Windows plugins come from the CI after the push.

### Fixed

- **Unconditional estimation with structural codes 10/11 did not converge when actors could not act in a period** (whole rows of 10, e.g. pupils not in the grade at a wave, or every alter fixed). The plugin gives such actors rate 0 (as RSiena's canMakeChange()), but the rate score's compensator counted every active actor, so the score's mean was not 0 and the rate derivative was biased: the rates moved away from the observed distances (on a FIS grade: max. convergence ratio 8.3, rate t-ratios down to -5.9). The compensator now counts the actors that can act in the period (network-only, one or several behaviors). The observed targets were already right. On a synthetic case (`dev/saom_struct_uncond.R`, test `cscripts/test_nwsaom_structural_uncond.do`, quick list) nwsaom now agrees with siena07 1.6.14 (rates 4.34 / 3.12 against 4.36 / 3.14, effects within 0.1 SE; before: rate 1 3.2-3.8, max. ratio 0.56-1.22). Conditional estimation was not affected. No plugin change.

- `estat gof`, `estat simulate` and `estat mems` after a fit with a changing covariate (`tvcov()`, `tvdyadcov()`, `tvdyadx()`, ...) simulated every period with the covariate values of the last period (the single plugin call reads the current values only). Each period now uses its own values.

## [1.11.3] - 2026-12-08

### Fixed
- Help files: source lines longer than 200 characters are broken (the help Viewer cuts text from about column 245, so options tables and paragraphs ran together); the text is unchanged. No change to the code.

## [1.11.2] - 2026-12-08

### Changed

- Rebuilt for nwcommands 3.52.0; requires core 3.52.0 or later.

### Fixed

- `ml`, `nwsaom bayes` (also `hierarchical`), the multinet `estat` subcommands, `estat mems`, `estat timetest` and the fit of several groups stopped with r(509) ("matrix operators that return matrices not allowed in this context") when the calling do-file had set `version 15` or older. They now run under any version.

## [1.11.1] - 2026-12-06

### Fixed
- **`nwinstall, buildplugin(nwsaom)` and `net get nwsaom` now copy all source files of the plugin.** The file `native/saom_bayesh.c` (the hierarchical Bayesian analysis of several groups) was missing from the package file list, so building the plugin on your own computer stopped with "file not found". The package file list is now checked by the release tools. (The list of source files that `nwinstall, buildplugin` fetches is part of the core package and is corrected in a core patch release; until then build from a clone of the repository with `make` in `native/`.)

## [1.11.0] - 2026-12-06

Summary: closes gaps to RSiena 1.6.14. New: maximum likelihood and Bayes with missing data, two-mode networks and several groups; a two-mode network with a behavior of the actors in `nwsaom multinet`; the generalized method of moments with missing data, composition change, groups and non-directed networks; behavior interactions, `maxdegree()`, `offset()`, `behmodeltype()`, the settings model, continuous behavior, and more `estat` after multinet fits. **Defaults change in three places that now follow RSiena (see "Results that change").** Needs the native plugin of this release; the Linux and Windows plugins are built by the CI after the push.

### Results that change
- **Periods that change in one direction only (`allowOnly`).** As in RSiena, a period in which the observed network only gains ties (or only loses ties), or a behavior only increases (decreases), is now simulated in that direction only. This holds for every co-evolving behavior, for each group of `groups()`, for `nwsaom multinet` and, with composition change (actors joining or leaving), for the direction read from the whole matrix difference. Before, both directions were simulated: results of data with such a period differ (the density estimate of a creation-only period was meaningless), and a note now names the periods. The density and the linear shape effect are not identified then (RSiena leaves them out): hold them fixed with `fix()`. **Old results: add `noallowonly`.**
- **Constraints between two networks (`nwsaom multinet`).** When every tie of the second network is also a tie of the first in all waves (`higher`), the two never overlap (`disjoint`), or one of the two ties is always present (`atLeastOne`), the simulations keep that state, as RSiena does. Before, the constraint was ignored. **Old results: add `noconstraints`.**
- **`gmm()` with a symmetric network.** A network detected as symmetric together with `gmm()` used to be fitted by the ordinary Method of Moments without a message; it now runs the generalized method of moments (only `egox:var` and `simx:var` are available there, as in RSiena).

### Added
- **Missing data, two-mode networks and non-directed model types with `ml` and `nwsaom bayes`.** (1) Missing tie and behavior values are allowed for a directed or two-mode network (with or without one behavior): the chain contains the start values of the missing entries (drawn from RSiena's prior: density of the observed start wave, observed behavior frequencies) and Metropolis-Hastings steps that insert or delete ministeps of entries missing at the end and of entries missing at the start, with their proposal ratios (plugin protocol 350: `MISSSET|`). Exact enumeration on 3 actors (`dev/saom_ml_exact_miss.R`, `dev/saom_ml_exact_missbeh.R`): the mean complete-data score of the chain equals the observed-data score; RSiena 1.6.14 maxlike on 50 actors with 98 missing ties per wave (`dev/saom_ml_miss.R`): outdegree -2.518, reciprocity 1.968, transitive triplets 0.697 against nwsaom -2.52, 2.05, 0.66. (2) A two-mode network (actors act, the events are the alternatives; no behavior) with `ml` and `nwsaom bayes`; exact scores and chain length by enumeration (`dev/saom_ml_exact_twomode.R`, `dev/saom_bayes_exact_twomode.R`). (3) RSiena's maxlike evaluates only the forcing model for non-directed networks (its confirmation chain is the forcing chain, the pairwise types break down, the double-step types are refused), so the other types stay refused, now with this reason. Still refused: missing data with a non-directed network or `nwsaom multinet`. Tests `cscripts/test_nwsaom_mlmiss.do`, `cscripts/test_nwsaom_mltwomode.do`.
- **Maximum likelihood and Bayes with `groups()`, and the hierarchical Bayesian analysis of several groups.** After a fit with `groups()` (directed network, no behavior) `ml` / `nwsaom_ml` and `nwsaom bayes` run one chain over all groups: the ministeps of a period use only the actors of its group (rate score `cnt/rho - n_group`), one rate per period of each group, named as RSiena's periods. Exact enumeration on groups of 3 and 4 actors (`dev/saom_groups_exact.R`): mean chain length 24.51 against exact 24.554, ML score 3.180 -0.665 0.041 -0.129 against 3.2051 -0.6582 0.0367 -0.139. Five groups of 10 actors against RSiena 1.6.14 maxlike (`dev/saom_groups_bayes.R`): outdegree -3.4 to -3.6 vs -3.35 to -3.6, reciprocity 3.9 to 4.0 vs 3.6 to 4.2, transTrip 0.6 to 0.7 vs 0.5 to 0.7. `nwsaom bayes, hierarchical random(effects)` is multiSiena's `multi_siena` (basic rates of the periods of a group and the random effects ~ N(mu, Sigma) over groups, inverse Wishart prior of Sigma, flat or normal mu; options `priormu()`, `priorsigma()`, `priordf()`, `priorkappa()`, `reductionfactor()`, `nsampvarying()`, `nsampconst()`); same five groups with outdegree and reciprocity random: effects -3.63, 3.95, 0.67 against multi_siena -3.76, 4.05, 0.68, between-group sd 1.07 / 1.19 against 1.10 / 1.19. Not covered: a co-evolving behavior with groups under ML / Bayes (error), robust (t / MCD) prior covariance of the rates of multi_siena (ordinary covariance used), unequal wave counts in the hierarchical model (error, as in multi_siena). Native plugin protocols 380 (CHAINGRP) and 381 (BAYESHRUN; Linux and Windows plugins need the CI rebuild). Test `cscripts/test_nwsaom_groupsml.do`; helpers `_nwsaom_groupsml.ado`, `_nwsaom_bayesh.ado`.
- **Several node sets: a two-mode network, a one-mode network and a co-evolving behavior in `nwsaom multinet`.** RSiena's `sienaNodeSet` data with a one-mode network on the actors (node set A), a bipartite network from the actors to a second node set (events, organisations; node set E) and a behavior of the actors can now be estimated jointly by the Method of Moments: `nwsaom multinet, net1(...) net2(...) behavior(...)` with one two-mode member (before, a two-mode member and `behavior()` were refused). The behavior is a variable of the actors (the values of the event rows are ignored); the events never change a behavior value and do not enter its mean, range or similarity constant. Behavior effects of the two-mode network: `outdeg`, `outisolate`, `popalt`, `totpopalt` (RSiena `outdeg`, `outIsolate`, `popAlt`, `totPopAlt` with the bipartite network as interaction variable) in `beheff1()` / `beheff2()`; effect of the behavior on the two-mode network: `behegox` in `eff1()` / `eff2()`; the one-mode network keeps all its behavior effects. Refused: `missbeh()`, `behint()`, `beheff12()` / `beheff21()`, the behavior as covariate of a cross-network effect, `behsim` / `behaltx` / `behegoplusalt` / `netbeh:` on the two-mode network, `ml`, `nwsaom bayes`, and `estat gof` / `simulate` / `importance` (as for any two-mode member). RSiena 1.6.14 (`dev/saom_rsiena_mn2m_beh.R`, 30 actors, 12 events, 3 waves): all observed statistics equal the targets (outdegree 203, inPopSqrt 611.2921, outAct 817, egoX 0.5556 of the bipartite network; 241, -4.2222 of the one-mode network; behavior outdeg -9, popAlt -14.2056, totPopAlt -42, outIsolate 3.4444, quadratic 58.1852, avAlt -7.6975), and the estimates of three seeds agree within Monte Carlo error (bipartite density 0.18-0.27 against 0.20-0.23, one-mode density -0.03 against -0.03, behavior outdeg -0.31 to -0.33 against -0.32, rates 0.98 / 1.46, 1.71 / 1.65, 1.0 / 0.57 against 0.99 / 1.46, 1.71 / 1.65, 1.0 / 0.57). RSiena has no network effects for a behavior of the events (only shape and group effects), so a behavior of the second node set is not offered. Needs the native plugin of this release (protocol 410; Linux and Windows binaries come from the CI rebuild) and rebuilt Mata libraries. Test `cscripts/test_nwsaom_mnnodesets.do` (quick list).
- **`estat importance` after a settings-model fit.** RSiena's `sienaRI` runs on a settings fit and treats it as the ordinary model (the choice of an actor among all alters, the setting rates do not enter); `estat importance` does the same with the fitted coefficients: sigma 0.4361 (density) and 0.2125 (reciprocity), R_H 0.057 against RSiena's 0.4361, 0.2125, 0.0579 (`dev/saom_settings_ri.R`, `cscripts/test_nwsaom_settings.do`). No new plugin code.
- **`behmodeltype(#...)`** (RSiena's `behModelType = 2`, the boundary-absorbing behavior model of `BehaviorVariable::calculateProbabilities()`): one value per co-evolving behavior (single behavior or several); at the end of the range the impossible direction counts as a second no-change option. Native (plugin protocol 291: `BEHABS|`, `BEHABS1|`); RSiena 1.6.14 (`dev/saom_behabs.R`): behavior quadratic shape -0.149 (type 1) and -0.312 (type 2), behavior rate 0.667 and 0.733; `estat gof` / `estat simulate` use it; `e(behabs)`. Not with `ml`, `gmm()`, `groups()`, `nwsaom bayes`, `nwsaom multinet`. Test `cscripts/test_nwsaom_behabs.do`.
- **`offset(#)`** (RSiena's `Offset` of `sienaAlgorithmCreate`): a fixed value added to the log-odds that the alter confirms a new tie in a non-directed relation of model type 3 (`symmetric symtype(confirmation)`). Native (plugin protocol 290: `OFFSET|`, `OFFSET1|`); RSiena 1.6.14 (`dev/saom_offset.R`): outdegree 0.347 / 0.168 / 0.684 and rate 3.37 / 2.48 / 6.09 for offsets 0 / 1.5 / -1.5, nwsaom 0.351 / 0.168 / 0.685 and 3.39 / 2.48 / 6.07; `estat gof` / `estat simulate` use it; `e(offset)`. Refused with `settings` (RSiena documents the offset there, but `siena07` ignores it: simulated statistics are identical for offsets 0, 50 and -50), `ml`, `gmm()` and `groups()`. Test `cscripts/test_nwsaom_offset.do`.
- **Default parameters as in RSiena.** `gwesp`, `gwespfb`, `gwespbf`, `gwespbb`, `gwesprr`, `gwdspff`, `gwdspfb` (decay 0.69, RSiena parameter 69), `outtrunc`, `outmore`, `outthreshold`, `outinv`, `outsqinv` (1) and `avdeg` (2) can be given without a value, or as `name(default)`; the value is RSiena's `getEffects()$parm`. Existing calls with a value are unchanged. The observed statistics equal RSiena 1.6.14's targets (`dev/saom_defparm.R`, `cscripts/test_nwsaom_defparm.do`). Helper `_nwsaom_defparm.ado`.
- **`maxdegree(#)`** (RSiena's `MaxDegree` of `sienaAlgorithmCreate`): a tie can be created only while the actor's outdegree is below the limit; directed one-mode, Method of Moments. Native (plugin protocol 170); estimates equal RSiena 1.6.14 (`dev/saom_maxdeg.R`, `cscripts/test_nwsaom_maxdeg.do`).
- **Interactions of behavior effects** in `nwsaom` (RSiena's `includeInteraction` on behavior effects): `beheff(quadratic#avalt)`, two or three of `linear`, `quadratic`, `avalt`, `avsim`; coefficient `beh_quadratic_x_avalt`. Native (plugin protocol 169); estimates equal RSiena 1.6.14 on s50 with alcohol (`dev/saom_behint.R`, `cscripts/test_nwsaom_behint.do`).
- **Maximum likelihood and Bayes with two networks and a co-evolving behavior.** `nwsaom multinet ... behavior()` followed by `nwsaom_ml` / `nwsaom multinet, ml` or `nwsaom bayes`: the chain has the ministeps of both networks and of the behavior (behavior effects driven by either network and interactions included). RSiena 1.6.14 maxlike on 30 actors (`dev/saom_ml_mnbeh.R`): net outdegree/reciprocity -2.461/2.879 vs nwsaom -2.452/2.883, second network -1.041/0.698 vs -1.037/0.684, linear/quadratic/avAlt .188/-.236/.348 vs .197/-.248/.408. Draws of the behavior rates are in `brate#`; the plugin is unchanged (protocol 200). Test `cscripts/test_nwsaom_mlmnbeh.do`.
- **Maximum likelihood (`ml`, `nwsaom multinet, ml`) and Bayes (`nwsaom bayes`) for two co-evolving networks and for a non-directed network (forcing model).** The chain of ministeps runs over both networks (cross-network effects, the constraints `higher`, `disjoint`, `atLeastOne` and `allowOnly` in the moves); the ML score and the mean chain length agree with exact enumeration on a three-actor example (R: `dev/saom_ml_exact_mn.R`, `dev/saom_bayes_exact_mn.R`; RSiena maxlike on `dev/saom_ml_mn.R`: on the two-network s50 example RSiena and nwsaom both give a cross-network `crprod` of about 1.8 under maximum likelihood against 0.34 under the Method of Moments (`dev/saom_mom_mn.R`), so that gap belongs to the data and not to the chain). A non-directed network of the forcing model (the default) is sampled with symmetric tie changes. Refused with a clear error: two-mode networks, the other non-directed model types, missing data, composition change. Plugin protocol 200.
- **`estat gof` after a two-mode fit**: outdegree (events per actor) and indegree (actors per event) distributions, Mahalanobis test as sienaGOF (RSiena p 0.60 / 0.69 on the test data, nwsaom 0.64 / 0.15, all fit). Geodesic and triad are refused.
- **`estat gof` after `nwsaom multinet`** (two one-mode networks, no behavior): outdegree, indegree and geodesic distributions of both networks, Mahalanobis test as sienaGOF; `r(p_net1_outdegree)` etc. Needs the native plugin of this release (protocol 162: MNKEEP, MNFIN). `estat simulate` after multinet too (ties, mutual dyads, `generate()`); `estat importance` after multinet too (plugin protocol 163, CONTRIBX; sigma equals RSiena's `sienaRI`).
- **`estat` after fits that had none.** (1) After `nwsaom multinet` WITH a co-evolving behavior: `estat gof` (outdegree, indegree, geodesic of both networks and `behavior`, the distribution of the behavior; `r(p_behavior)`), `estat simulate` (ties and mutual dyads of both networks, the mean of the behavior beside the observed mean, `r(beh)`, `generate()` also saves the behavior as variables `stub_beh_run_pperiod`) and `estat importance` (the behavior effects as a third block, also those driven by the second network, by both networks and interactions; `r(ri_beh)`, `r(importance_beh)`, `r(sigma_beh)`; not with endowment/creation effects or missing behavior values). Checked against RSiena 1.6.14 at fixed parameters (`dev/saom_estat_mnbeh.R`): simulated ties and mutual dyads of both networks within 1.5, mean behavior 2.879 / 2.886 against 2.880 / 2.865, sigma of all effects of both networks and the behavior equals `sienaRI` to four digits. (2) After the settings model (`settings`): `estat gof` (all statistics) and `estat simulate` with the universal and primary setting rates of every period; RSiena 1.6.14 simulating the same model: ties 116.5, mutual 35.3, transitive triples 68.0 against 116.7, 35.4, 68.1 (`dev/saom_sim_settings.R`); `estat importance` after a settings fit is described in the next entry. (3) After `nwsaom continuous`: `estat simulate` (ties, mutual dyads, mean and standard deviation of the continuous behavior, `generate()` saves the networks and the behavior) and `estat gof` of the network (outdegree, indegree, geodesic; RSiena has no statistic for the continuous behavior itself); RSiena 1.6.14: ties 167.5 / 213.4, mutual 16.2 / 27.8, mean z 0.452 / 0.632 against 166.9 / 213.5, 15.5 / 27.9, 0.456 / 0.641 (`dev/saom_estat_cont.R`). Not available: `estat gof` with geodesic or triad after a two-mode fit (RSiena has no such statistic for a bipartite network: its triad census and the geodesic example need a square matrix), `estat` after multinet with a two-mode member other than score and timetest. Needs the native plugin of this release (protocol 230: SETTINGS1, MNFINB, CONTRIBM; Linux and Windows binaries need the CI rebuild). Test `cscripts/test_nwsaom_estatx.do`.
- **Generalized method of moments (`gmm(statlist)`, RSiena's `siena07(gmm = TRUE)` with `includeGMoMStatistics()`).** Extra statistics enter the moment conditions without a parameter: `newrecip`, `realrecip`, `persistrecip`, `realtrans`, `agreetrans` (functions of the start and end network of a period). Weight matrix, row-normalised derivative matrix and sandwich covariance as in RSiena (R/phase1.r, phase3.r), unconditional estimation, no Dolby correction. Directed one-mode network, `waves()`; not with behaviors, groups, ML, missing data, composition change. Needs the native plugin of this release (protocol 163, term codes 700-704). The observed statistics equal RSiena's targets exactly; on the first three waves of RSiena's s50 (30 actors) the estimates and standard errors agree with RSiena 1.6.14 within Monte Carlo error (`dev/saom_gmm.R`, `cscripts/test_nwsaom_gmm.do`). The GMoM statistics of RSiena that involve a behavior or a second network (`avAlt_gmm`, `avSim_gmm`, `totAlt_gmm`, `maxAlt_gmm`, `minAlt_gmm`, `egoX_gmm`, `simX_gmm`, `crprod_gmm`, `from_gmm`, `to_gmm`) are not implemented.
- **More GMoM statistics: covariates and a co-evolving behavior (`gmm()`).** `egox:varname` and `simx:varname` are RSiena's `egoX_gmm` and `simX_gmm` of a constant covariate (the statistics of the ordinary `egoX` and `simX` effects on the end network, centred as the covariate effects; no new plugin code). With `behavior()` the statistics `egox:behavior` and `simx:behavior` (the same with the end values of the dependent behavior) and `avalt`, `avsim`, `totalt`, `maxalt`, `minalt` (RSiena's `avAlt_gmm`, `avSim_gmm`, `totAlt_gmm`, `maxAlt_gmm`, `minAlt_gmm`: the behavior effect's statistic on the end network and end behavior, no contribution to the objective function) can be used; the model is then estimated by the estimator of several co-evolving behaviors (also with one behavior). Needs the native plugin of protocol 170 (network terms 710 / 711, behavior terms 10000 + the code of the effect; Linux and Windows plugins come from CI). The observed statistics equal RSiena's targets exactly (egoX_gmm 49.0267, simX_gmm 20.7457, avAlt_gmm 44.9137, avSim_gmm 9.1813, totAlt_gmm 125.6236, maxAlt_gmm 55.395, minAlt_gmm 35.4084 on s50 with the drinking behavior) and the estimates agree with RSiena 1.6.14 within Monte Carlo error (`dev/saom_gmm_cov.R`, `dev/saom_gmm_beh.R`, `cscripts/test_nwsaom_gmm.do`, `cscripts/test_nwsaom_gmm_beh.do`). Not yet: changing and continuous covariates, non-directed and two-mode networks, `egox:`/`simx:` of the second and later behaviors.
- **GMoM statistics of the second and later behaviors (`gmm(avalt:2 avsim:2 totalt:2 maxalt:2 minalt:2)`).** The behavior statistics take the number of the behavior after a colon (`avalt` alone is behavior 1). The observed statistics equal RSiena's targets (avAlt_gmm 29.7442, avSim_gmm 6.8326, totAlt_gmm 76.1408, maxAlt_gmm 34.6072, minAlt_gmm 15.1472 of smoking on s50 with drinking as the first behavior) and the estimates agree with RSiena 1.6.14 within Monte Carlo error (`dev/saom_gmm_beh2.R`, `cscripts/test_nwsaom_gmm_beh.do`, section 5). No new plugin code (the behavior terms of any behavior are 10000 + the code of the effect).
- **GMoM statistics of a second network (`nwsaom multinet, gmm(crprod from to)`).** RSiena's `crprod_gmm`, `from_gmm` and `to_gmm` of two co-evolving directed networks: functions of the end state of both networks, no parameter; `net2:name` puts a statistic on the second network. The multinet estimator runs the GMoM algorithm of `gmm()` (unconditional, unchanged without the option). Needs the native plugin of protocol 320 (term codes 720 + v; Linux and Windows plugins come from CI). The observed statistics equal RSiena's targets exactly (59, 54, 56 on the first 30 actors of s50 and the second network of `dev/saom_gmm_mn.R`) and the estimates agree with RSiena 1.6.14 within Monte Carlo error (`dev/saom_gmm_mn.R`, `cscripts/test_nwsaom_gmm_mn.do`). A changing covariate has no counterpart: RSiena's `egoX_gmm` reads the covariate of period + 1, which is past the end of the covariate's data in the last period.
- **`gmm()` with missing network data, composition change, groups and non-directed networks.** The generalized method of moments (RSiena's `siena07(gmm = TRUE)`) now runs with `missnet()` (statistics on the end network without the dyads missing at either end of the period, the start network as simulated, as RSiena), with `present()`, `joinat()` and `leaveat()`, with `groups()` (the statistics of a period also contain the unchanged blocks of the other groups, which cancel in the moment conditions), and with a non-directed relation (`symmetric`; cross-checked against RSiena 1.6.14 for `symtype(forcing)` and `symtype(confirmation)`, the other model types run but are not cross-checked: RSiena stops on the test data for modelType 4): there RSiena offers only `egoX_gmm` and `simX_gmm` of a constant covariate (`egox:varname`, `simx:varname`); the other statistics are refused. A co-evolving behavior can be combined with composition change and groups; with `missnet()`/`missbeh()` it is refused. A non-directed fit with `gmm()` used to run the ordinary Method of Moments without a message when the waves were detected as symmetric; it now runs the GMoM. No new plugin code (the macOS and CI plugins of this release suffice). The observed statistics equal RSiena's targets exactly and the estimates agree with RSiena 1.6.14 within Monte Carlo error (`dev/saom_gmm_miss.R`, `saom_gmm_comp.R`, `saom_gmm_groups.R`, `saom_gmm_sym.R`, `saom_gmm_compbeh.R`, `saom_gmm_groupsbeh.R`; test `cscripts/test_nwsaom_gmm_data.do`).
- **`nwsaom continuous`: a continuous behavior variable (RSiena's `sienaDependent(type = "continuous")`, the stochastic-differential-equation model of Niezink and Snijders).** One directed network and one continuous behavior; effects of the behavior: feedback and intercept (always), avAlt, maxAlt, minAlt, indeg, indeg root, outdeg, outdeg root, isolateOut, recipDeg root, outInBalance, nonRecipDeg root; the behavior is a covariate of the network (`behsim behegox behaltx behegoplusalt`). The simulation is in the plugin (protocol 165: exact Bergstrom steps between the network ministeps, scores of feedback, intercept effects and scale parameter), the estimation is unconditional Method of Moments with RSiena's analytic derivative for the three SDE parameters. Checked against RSiena 1.6.14 (`dev/saom_continuous.R`, five seeds): rates 1.41 and 2.03, outdegree, reciprocity, behsim, feedback -1.68, intercept 1.25, avAlt 2.2, scale parameters 0.2275 and 0.2386, and the standard errors. Not yet: missing values of the behavior, covariate effects of actors on the behavior (`effFrom`), a one-period SDE with a free Wiener parameter, groups, several continuous behaviors and postestimation commands.
- **RSiena's settings model** (`nwsaom ..., settings`, network only, unconditional, two waves or more): universal and primary setting steps with one universal and one primary rate per period (no basic rate), setting distances as targets, and the twelve setting-size effects as `ownx(settingsizeact settingsizeactsqrt settingsizeactlog settingsizeactinv settingoppact settingoppactsqrt settingoppactlog settinglogcreationact settingoppactd settingoppactsqrtd settingoppactlogd settinglogcreationactd)`. Matches RSiena 1.6.14 (s50 waves 1-2: rates 2.2/4.6 against 2.33/4.63, density -1.27, reciprocity 1.6; simulated deviations of all effect statistics equal RSiena's at fixed parameters). `estat gof` and `estat simulate` after a settings fit are described below. Test `cscripts/test_nwsaom_settings.do`. Native plugin protocol 163 (Linux and Windows binaries need the CI rebuild).
- **Constraints between two networks (`nwsaom multinet`): `higher`, `disjoint`, `atLeastOne`, detected from the data as RSiena does.** When every tie of the second network is also a tie of the first in all waves (or the two never overlap, or one of the two ties is always present), the simulations keep that state, and a note says so. **Default results change for such data** (before, the constraint was ignored); `noconstraints` restores the old numbers. Checked against RSiena 1.6.14 (friends higher than best friends: density and reciprocity of both networks within Monte Carlo error). Needs the native plugin of this release (protocol 161).
- **`estat gof, auxiliary(program)`: your own auxiliary statistic** (RSiena's `sienaGOF(auxiliaryFunction = )`). The program gets the name of a network and returns a row vector in `r(stat)`; it is evaluated on the observed and every simulated network and tested like the built-in statistics (`r(p_auxiliary)`, `r(mhd_auxiliary)`).

### Changed
- **Periods that change in one direction only follow RSiena (`allowOnly`).** When the observed network of a period only gains ties (or only loses ties), or a behavior only increases (decreases), the simulations of that period now allow only that direction, as RSiena does by default. **Default results change for such data**: before, both directions were simulated and, for example, the density estimate of a creation-only period was meaningless. A note names the periods. The density and the linear shape effect are not identified then (RSiena leaves them out): hold them fixed with `fix()`. New option `noallowonly` restores the earlier numbers. Directed one-mode networks, Method of Moments, also in the `estat` simulations; `nwsaom multinet` applies the rule to both networks (not with `sym1`/`sym2`; option `noallowonly` there too). Non-directed (all five model types) and two-mode networks follow the rule too. Maximum likelihood and Bayes apply the rule to one network (with or without a behavior): the chain moves that would delete (create) a tie, or decrease (increase) the behavior, are not allowed in such a period (exact expected chain length on a four-actor example `dev/saom_bayes_exact_ao.R` 28.834 against 28.864 from the chain; RSiena maxlike `dev/saom_ml_allowonly.R`, test `cscripts/test_nwsaom_mlallowonly.do`); composition change is unchanged. Needs the native plugin of this release (protocol 160 and 161). No existing test of the suite changed its numbers. It applies to every co-evolving behavior, to multinet and to each group of `groups()` (RSiena references `dev/saom_allowonly_mb.R`, `dev/saom_allowonly_groups.R`); with composition change (actors joining or leaving) the direction is read from the whole matrix difference, as in RSiena (`dev/saom_allowonly_comp.R`).

## [1.10.2] - 2026-12-01

Help files only. No command and no result changes.

### Fixed

- The examples in the help files run on their own: each help file's examples work from top to bottom in a new session,
  loading or creating the data they use.
  In `nwsaom meta`, the outline with your own waves is no longer shown as commands to type.
- The help files end with the same sections in the same order: stored results, references, how to compile the plugin and
  rebuild the Mata library, manual, version, author and see also. Shorter help files point to the main one.

## [1.10.1] - 2026-11-30

### Naming

- `estat simulate` and `nwsaom simulate` take `name()` as another spelling of `generate()` for the names of the
  simulated networks. As before, existing networks are only overwritten with `replace`.


## [1.10.0] - 2026-11-30

### Results that change (read before you re-run old analyses)
- Only data with missing ties fitted without `missnet()` give different estimates: see the first point below. Complete data are not affected.

### Fixed
- The `nwsaom` estimation of earlier versions (checked with 1.9.3) read missing tie values of the wave networks as **ties**, without a message, unless they were also marked with `missnet()`. Check results that were obtained in this way. Missing tie values are now treated as missing (imputed for the simulation, left out of the statistics, as RSiena treats NA), and a note gives their number. **Estimates change for data with missing ties fitted without `missnet()`**; complete data, and data with all gaps marked by `missnet()`, are not affected. Setting the missing ties to 1 (`nwrecode`) reproduces the former fit (checked with a Method of Moments fit of two waves); this is not a sensible way to treat missing data.
- Missing values of a `behavior()` variable without `missbeh()` led to a failed estimation with a message about identification. They are now treated as `missbeh()` treats them, with a note. `nwsaom multinet`, which refused them, does the same.
- `nwsaom multinet` and `nwsaom multiplex` read missing ties as no tie; they now stop with a message.
- `nwsaom describe` counted missing ties as no tie; density and the change statistics now leave the missing pairs out, and the number of missing ties per wave is reported (also in `r(missing)`).

## [1.9.3] - 2026-11-29

### Changed
- Standard errors, as RSiena: a parameter whose diagonal element of the phase-3 derivative matrix is negative now gets 1 there and 0 in its row and column (RSiena's `CalculateDerivative3()`); before, the computed value was used, which gave very large standard errors. A note names the parameter and says that its standard error does not measure the precision of the estimate (the data may not identify the effect). Estimates are unchanged; standard errors change only in these cases.
- `ownx(primcompress)`: with a parameter of 10 or more (the default 10 is RSiena's) a note explains that the effect acts only for actors whose primary setting exceeds their outdegree by more than the parameter, and suggests a smaller value if estimation diverges. The help file says the same. The default and the estimates are unchanged.

## [1.9.2] - 2026-11-22

### Changed
- Rebuilt for nwcommands 3.36.0; requires core 3.36.0 or later. No other change.

## [1.9.1] - 2026-11-20

### Changed
- The dialog assembly test `dlg/cmd_assembly_test.py` covers the plot options of `estat gof`, `estat timetest`, `estat convergence` and `nwsaom meta` (`plot`, `name()`, `saving()`, `export()`).

Tested on macOS with Stata 17 BE: the dialog assembly test (20 cases), `test_nwsaom_plots` and `test_nwsaom_ado`; on Linux (Ubuntu 22.04) and Windows 11 (both StataNow 19.5 MP): `test_nwsaom_plots` passes. There is no code change. Stata 18 on the Mac: not run.

## [1.9.0] - 2026-11-20

### Added
- `estat timetest, plot` draws RSiena's `plot.sienaTimeTest`: one panel per tested effect with the parameter value in each period (the estimate of the fit and the estimate plus the one-step deviation) and its 90, 95 and 97.5 percent intervals.
- `nwsaom meta, plot` draws RSiena's `plot.sienaMeta`: for every effect the estimates of the groups against their standard errors with the lines estimate = +-1.96 standard errors.
- `estat convergence` lists the t-ratios for convergence of the last method-of-moments fit and the overall maximum convergence ratio (RSiena prints them in its table); `plot` draws them with the limit of 0.1. RSiena has no such plot: an extension.
- `saving()`, `export()` and graph options for the violin plots of `estat gof` (one file per graph, the graph name is part of the file name with several graphs and after `groups()`), for `estat timetest, plot`, `estat convergence, plot` and `nwsaom meta, plot`. The options of the plots without the plot option are an error (r(198)).
- The plot options use the shared graph helper of the core and need nwcommands 3.29.0 or later (`Requires nwcommands (core), version 3.29.0 or later`); an older core stops at plot time with a message and r(199), commands without plot options keep working. The default pictures of `estat gof` are unchanged (identical PNG files).
- Test `cscripts/test_nwsaom_plots.do` (with a comparison of the default `estat gof` pictures against the released version, `cscripts/nwsaom_plots_defaults.do`).

Tested on macOS with Stata 17 BE (the plot test and the ado test, against core 3.29.0); on Linux and on Windows with StataNow 19.5 MP (the plot tests and the package tests of this version). Stata 18 on the Mac was not run for this version. The package has no native change; the plugin is the one of 1.8.1.

## [1.8.1] - 2026-11-18

### Fixed
- The rate table of a replayed fit (`nwsaom` without arguments, `nwsaom, ci`) uses the labels of the table printed after the fit: `network_rate`, `behavior_rate` (one behavior) or `rate_<behavior>` (several), each row followed by `se`. Before, the replay said `rate`, `rate_beh` and `se_beh`, and listed the standard errors after the rates. The numbers are unchanged.
- `estat score`: the rate rows of the one-step table are named `network_rate1`, `network_rate2`, ... and `behavior_rate1`, ... (`rate_<behavior>1`, ... for several behaviors) instead of `rate1` to `rate4`; other layouts (several groups) keep the numbering.

Tested on macOS with Stata 17 BE (the quick tests). Windows and Linux: not tested for this version; the package has no native or Mata change since 1.7.1.

## [1.8.0] - 2026-11-17

### Changed
- Coefficient tables show the coefficient names in full by default: the confidence intervals are left out, as with `noci`, at a `linesize` below 100 (where names of up to 32 characters do not fit next to them); before, long names were cut (e.g. `nodematch_o~e`). The new option `ci`, or `level(#)` given explicitly, shows the intervals as before. The display options of Stata's estimation commands (`noci`, `nopvalues`, `cformat()`, `pformat()`, `sformat()` and the others of `ereturn display`) are accepted in fits, the replay (`nwsaom` alone, `estimates replay`), `nwsaom multinet`, `nwsaom multiplex`, `nwsaom_ml` (also through `ml`) and `nwsaom refit` (where they replace those of the stored command line). Tables whose names all fit, and all output outside the coefficient tables, are unchanged.
- No more cut labels in the model tables: the rate tables (`matlist`, new helper `_nwsaom_matlist`) and the tables of `estat score` print effect and rate names in full (e.g. `behavior_rate`, `indegpopularity`) instead of cutting them to 12 characters (`behavior_r~e`); the columns are widened to the longest name, and with names of up to 12 characters the output is unchanged. The label in the corner of the coefficient tables is now `SAOM` in all tables of `nwsaom` (also `nwsaom multinet` and `nwsaom multiplex`): the waves are named in the header above, and Stata cut the former label (`glasgow1_to_glasgow2`) to the width of the name column (`glasgow1_t~3`). `e(depvar)` is `SAOM` accordingly.
- The corner label of the coefficient tables reads `SAOM` and `e(depvar)` is `SAOM` (Stata cuts a long label to the width of the name column). The coefficient tables of `nwsaom`, `nwsaom ml`, `nwsaom multinet`, `nwsaom multiplex` and `nwsaom refit`, also on replay and after `estimates replay`, follow the rules above; `ci` together with `noci` stops with r(198). The other custom tables (`estat importance`, `estat timetest`, `estat gof`, `estat simulate`, `nwsaom meta`, `nwsaom bayes`) still cut long effect names to 12 or 20 characters.

### Fixed
- **`nwsaom multiplex` with `theta01()`/`theta02()`** (the deprecated own estimator) stopped in phase 1 with Mata error 3301 (subscript invalid) when a start vector did not have one value per effect of its network (for example `crprod` with `theta02(-1 0 0)`: network B has two effects without `crprodb`). Such a vector is now refused with r(198) and a message that names the number of effects (three with `crprod`/`crprodb`, two without). Fits with a vector of the right length are unchanged.

Tested on macOS with Stata 17 BE, Stata 18 BE and StataNow 19.5 MP (the full test suite). Windows and Linux: not tested for this version; the package has no native or Mata change since 1.7.1.

## [1.7.1] - 2026-11-13

### Changed
- Rebuilt for nwcommands 3.24.0; requires core 3.24.0 or later. No other change.

Tested on macOS with Stata 17 BE, Stata 18 BE and StataNow 19.5 MP (the full test suite), on Windows 11 with StataNow 19.5 MP and on Linux (Ubuntu 22.04) with StataNow 19.5 MP.

## [1.7.0] - 2026-11-13

### Added
- **Selection effects of every behavior in a model with several behaviors.** `behsim`, `behegox`, `behaltx`, `behegoplusalt` and the `netbeh()` effects, written `netbeh:`*effect*, can be given in the effect list of any behavior of `behavior(a1 a2 a3 : ... | s1 s2 s3 : ... behsim netbeh:higher)`; that behavior is then the covariate (RSiena's simX, egoX, ... with that behavior as `interaction1`). The coefficients of behaviors 2, 3, ... end in `_`*name* (`behsim_s`, `bv_higher_s`, `natb_simrecipx_s`). Observed statistics equal siena07's targets and the estimates agree with RSiena 1.6.14 on s50 (alcohol and smoking). Native plugin only; not with `groups()`.
- **`estat gof`, `estat simulate`, `estat importance`, `estat timetest` and `estat score` after a fit with several behaviors** (they stopped with an error). `estat gof` tests one behavior distribution per behavior, `behavior_`*name* (RSiena's `sienaGOF()` with `BehaviorDistribution` and `varName`); `estat simulate` reports one mean per behavior (`behmean_`*name*), `generate()` saves the behaviors as variables *stub*`_`*s*`_p`*period*`_`*name*, and `ratesbeh()` takes one rate per behavior and period; `estat importance` gives one table per behavior (RSiena's `sienaRI()`). Compared with RSiena 1.6.14 on s50 (alcohol and smoking): the importance sigmas are equal, the gof p-values, the simulated means, the time test and the score test agree within simulation error. Native plugin only; not with `groups()`. `estat mems` stays network-only, as after one behavior.
- **Several behaviors together with `present()`, structural zeros and ones, the network's `endow()`/`creation()` effects and a non-directed network (`symmetric`; cross-checked against RSiena 1.6.14 for `symtype(forcing)` and `symtype(confirmation)`, the other model types run but are not cross-checked: RSiena stops on the test data for modelType 4).** These combinations were refused. The observed statistics and rate targets equal siena07's, and the estimates agree with RSiena 1.6.14 within simulation error on s50 with alcohol and smoking (composition change with joiners and leavers; structural zeros between two groups of actors; reciprocity split into endowment and creation; the symmetrised network with the forcing model). `estat gof` and `estat simulate` work after these fits. Native plugin only. `ratecov()` and `missnet()`/`missbeh()` are still refused with several behaviors.
- **String covariates in effects that compare categories.** `samex()`/`nodematch()`, `groups()` and the other effects that only ask whether two actors share a value (the `same*`, `hom*`, `jump*` and `unequalx` effects, also as `effect:variable` in `behx()`, `endow()`, `creation()` and `multinet`) take a string variable. It is encoded for the fit (levels in alphabetical order) and put back afterwards; the estimates are those of the encoded variable. Uses `_nwstrcat` of nwcommands 3.20.1; with an older nwcommands the error says to update or to `encode` first. New test `test_nwsaom_strcov`.

### Fixed
- Help: the `fix()` entry said "not with nwsaom multinet", while the multinet section (and the code) take `fix()`; it now says that `fix()` works with `nwsaom multinet`.
- **A string variable in an effect that uses values as numbers stops with r(109).** `egox()`, `altx()`, `nodecov()`, `simx()`, `ratecov()`, `behavior()` and the other numeric effects read a string variable as missing and fitted without it, without a message. The error names the variable and the effect.
- **Fixed effects are no longer judged by the convergence criterion.** After a fit with `fix()`, the line on the convergence t-ratios could say "not met for indegpopularity (0.319)" although `indegpopularity` was fixed, and `nwsaom refit, maxruns()` counted that t-ratio too. As in RSiena (phase3.r: the largest |t| over the estimated parameters only), a parameter held fixed, by `fix()` or because its phase-1 derivative was not positive, is no longer reported as "not met"; `detail` still lists its t-ratio and names the fixed parameters, and `e(tconv)` keeps it. `e(tconv_max)` already left the fixed parameters out, as RSiena's `tconv.max` does. Estimates are unchanged. New test `test_nwsaom_fixconv`.
- **A model with several behaviors after a fit with several behaviors and `behfrom()`** stopped with a Mata error, r(3301) in `SaomBehCovFillDyn()`: the behavior covariates of the earlier fit were not cleared completely.
- **`behsim` given as an option with several behaviors** was ignored without a message; it is the `behsim` of the first behavior, as `behsim` in the effect list of that behavior (same estimates).
- **`ml`** refuses the options it does not cover (`present()`, `joinat()`, `leaveat()`, `missnet()`, `missbeh()`, `structural()`, endowment/creation effects, non-directed models, rate covariates, two-mode data, several behaviors) before the method-of-moments fit it starts from; before, the whole fit ran and was printed before the refusal.

### Changed
- Rebuilt for nwcommands 3.23.0; requires core 3.23.0 or later.

Tested on macOS with Stata 17 BE, Stata 18 BE and StataNow 19.5 MP (the full test suite), on Windows 11 with StataNow 19.5 MP and on Linux (Ubuntu 22.04) with StataNow 19.5 MP.

## [1.6.0] - 2026-11-13

### Results that change (read before you re-run old analyses)
- **Composition change in the simulations after a fit.** `estat simulate`, `estat gof` and `estat mems` after a fit with `present()` or `joinat()`/`leaveat()` with `waves()` (any number of waves), with a co-evolving behavior, or with `groups()` let only the actors that are active at the start of a period act in it, as the fit does. Before, these paths simulated every actor as present (only network-only fits with `wave1()`/`wave2()` used the presence, and only that of the first period). Joining and leaving inside a period (`joinat()`/`leaveat()` at fractional times) is not simulated: the actors active at the start of the period stay active to its end. As in RSiena, an active actor may still create a tie to an inactive one (directed and unilateral non-directed models).
- **`estat simulate, generate()` after a two-mode fit with `actormode(1)`** saves the networks in the layout of the observed waves (the actors in mode 1), so they can be fitted with the same call; before, the actors were put in mode 2.

### Added
- **Replay.** `nwsaom` typed without options, or with display options only (`level()`, `detail`), redisplays the results of the last fit, and `estimates replay` works.
- **`replace` option of `generate()`** in `estat simulate` and `nwsaom simulate`: networks (and, after a co-evolution fit, variables) of the generated names that already exist are overwritten. Without `replace` the command stops before anything is simulated, r(483) for a network, r(110) for a variable.
- `e(present)`, `e(joinat)`, `e(leaveat)`, `e(missnet)`, `e(missbeh)` (the options as given), `e(actormode)` (two-mode fits) and `e(fitid)`.

### Fixed
- **Stata could crash** (it closed without an error message) when a model with the `balance` effect, its endowment or creation split (`endow(balance)`, `creation(balance)`), `instructeq` or `nonpcompress` was fitted with `missnet()` marking at least one tie as missing. The crash depended on memory contents and did not happen on every system; when it did not crash, the estimates were correct and do not change.
- **`estat` after `estimates restore` of an earlier fit, or after an `nwsaom` call that stopped with an error once it had begun to set up its model**, simulated the model of the later call (or stopped with a Mata error, r(3301), and left the user in the data frame `__saom_native`). The `estat` commands and `nwsaom bayes` now check that the model kept in memory belongs to the estimates in `e()` and stop with a message otherwise (r(498)). The checks of `symmetric`/`symtype()`, `cores()`, `gwaves()`, `present()` and `missnet()` now run before the model of the last fit is replaced, so a call refused by them leaves the last fit usable. After an error inside `estat` the user is returned to the original frame.
- **`estat importance`** stops after a fit with `present()` on every path (it ran after fits with `waves()`) and after `missnet()`/`missbeh()`/`joinat()`/`leaveat()`, as the help says; `nwsaom bayes` and `ml` refuse the missing-data options, and `present()` together with a behavior, as their messages say.
- **`estat simulate` and `estat gof` after `ratecov()` with many covariates** (for example 16 covariates and 100 actors) stopped with "too many options" r(3598); the covariate values are now passed to the plugin in the data.
- **Two waves with long names** (together more than 32 characters with `_to_`): the results table failed with "invalid name" r(3598) after the results were posted; the equation name is now shortened to 32 characters.
- **`estat simulate, generate()`** with a stub that makes names longer than 32 characters stopped half-way and left a broken network behind; the stub is now checked before anything is created.
- **`estat simulate` after `groups()`**: `rates()` is checked against the periods of each group (it was compared with the number of periods of the whole fit, so `rates()` after `gwaves()` was refused), and `ratesbeh()` is accepted (one behavior rate per period of all groups).
- **`estat simulate` with `nsim()` times the number of periods above `c(max_matdim)`** (800 in Stata/BE) stops with a message before simulating (it failed with r(915) after the simulations).
- **`nwsaom simulate`** checks `nsim()`, `seed()` and the names of `generate()` before its set-up fit, so these errors leave `e()` unchanged.
- **`estat mems` with a `macro()` that fails** left its temporary network behind and changed the current network.
- `e(tvcov)` began with a blank.
- **`nwsaom describe`** accepts undirected waves mixed with tie-symmetric directed waves, as `nwsaom` does.
- **`estat` after `nwsaom multiplex`** stops with the same message and code (r(321)) on both paths; before, r(301) with a misleading message, or Stata's generic r(321) after `theta01()`/`theta02()`.
- Help: the columns of `r(periods)` and `r(waves)` of `nwsaom describe` (including `persistence`); `nwsaom simulate` replaces `e()` by its set-up fit.

### Changed
- Rebuilt for nwcommands 3.22.0; requires core 3.22.0 or later.

The Mata libraries are rebuilt (with Stata 17) and the plugin is updated (the single simulation call reads the rate covariates from the data).

Tested on macOS with Stata 17 BE, Stata 18 BE and StataNow 19.5 MP (the full test suite) and on Windows 11 with StataNow 19.5 MP. Linux: plugins built by CI, not tested in Stata.

## [1.5.19] - 2026-11-12

### Results that change
- **`rates()` of `estat simulate` and `nwsaom simulate` after non-directed fits of the pairwise types (joint, force, agree) is on the scale of `e(rates)` and `e(rate)`, RSiena's scale**, and is converted to the per-actor rates of the simulation as the fit does it. Before, the values were taken as per-actor rates, so giving the fit's own rates simulated at a different rate. `rates()` given as the fit's `e(rates)` now gives the same simulations as no `rates()` (same seed). Other model types are unchanged.

### Fixed
- **`nwsaom simulate` and fits that fix every parameter of a model with one parameter** (for example two-mode `nwsaom simulate ... outdegree theta(-1)`, or a fit with only `outdegree` and `fix(outdegree)`) no longer stop with a conformability error, r(3200). `e(tconv_max)` is 0 when every parameter is fixed.

The Mata libraries are rebuilt (with Stata 17).

## [1.5.18] - 2026-11-12

### Results that change
- **Non-directed fits with `waves()` or with a behavior are simulated as non-directed models after the fit.** They now store `e(symtype)` and `e(modeltype)` and the per-actor rates (`e(rates_actor)`, one per period, or `e(rate_actor)` for a co-evolution fit with `wave1()`/`wave2()`), and `estat gof`, `estat simulate` and `estat mems` simulate them with the fit's model type at these rates, so the simulated networks are symmetric. Before, these fits were simulated with directed ministeps, and the goodness-of-fit tests and simulations were not those of the fitted model. The estimates do not change; non-directed network-only fits with `wave1()`/`wave2()` give the same results as before.

### Fixed
- **`estat simulate` and `nwsaom simulate` work after a two-mode fit of any size.** Beyond small networks (for example 24 actors and 10 events) they stopped with "options too long", r(3598). Results for networks that worked before are unchanged (same seed, same numbers).

The Mata libraries are rebuilt (with Stata 17) and the plugin is updated.

## [1.5.17] - 2026-11-12

### Fixed
- **`estat mems` after a non-directed fit with `wave1()`/`wave2()`** (`symmetric` or undirected waves) simulates the fitted model: the model type of the fit (`e(symtype)`) at the per-actor rate `e(rate_actor)`, as `estat gof` and `estat simulate` do, and `macro()` receives undirected networks. Before, it simulated directed ministeps, so the simulated networks were not symmetric and the results were not those of the non-directed model. After a two-mode fit `estat mems` now stops with a message (as `estat gof`).
- **`nwsaom bayes`** names its real prior options in the note under the table and in `e(priors)`: `priormeaneta()`, `priorsigeta()`, `ratepriormean()`, `ratepriorsd()`, `gibbsrates`/`priorrate()`.
- **`nwsaom simulate`** accepts `generate()` abbreviated to `gen()`, as `estat simulate` does.
- **`nwsaom multiplex`**: `detail` lists the convergence t-ratios also without `theta01()`/`theta02()`, and the cross effects are named `net1_x_crprod` and `net2_x_crprod` with and without `theta01()`/`theta02()` (with them they were `net1_crprod` and `net2_crprod`).
- **`estat gof` after a fit with `groups()` and a behavior** tests `behavior` by default, as after a fit without groups.
- **`nwsaom meta, rates`** combines the rate of fits with `wave1()`/`wave2()` (the scalar `e(rate)` with `e(rate_se)`) as `rate_period1`; before, these fits silently added no rate rows.

## [1.5.16] - 2026-11-12

### Fixed
- **Help files checked against the code.** Abbreviations (`unconditional`, `detail`, `actormode()`), `nwsaom simulate, generate()` (must be typed in full) and `nsim()` (default 100); stored results completed for `nwsaom`, `nwsaom multinet`, `nwsaom bayes` and `estat` after `groups()`. The help of `estat` says which commands stop after `tvcov()`, several behaviors or `groups()`; `estat mems` is described as it runs (two waves via `wave1()`/`wave2()` or `waves()`; after an undirected fit it simulates directed ministeps). One "Network types" section and the common section order.
- **Help file layout.** Stored results are a proper table that wraps at the window width; the options of `nwsaom refit` have one row each; very long source lines, which lost words in the help Viewer, are broken up.
- **Messages printed by the Mata library wrap at word boundaries** (for example the error of `groups()` about ties between groups), like the notes and warnings of 1.5.15. The wording is unchanged.
- Console Stata on macOS finds the macOS plugin.
- **Help files describe the current behaviour only**: references to earlier versions and development notes are removed; deprecated commands that still work (`nwsaom multiplex`, `structural()`) are described by what they do. The help file showed the option `uncentered()` inside the text of `nocenter`.

Results do not change. The Mata libraries are rebuilt (with Stata 17); the core requirement is unchanged.

## [1.5.15] - 2026-11-11

### Fixed
- **Long notes, warnings and messages wrap at word boundaries instead of being cut in the middle of a word.** Stata breaks a displayed line that is longer than the line size at exactly that column (for example "Note: Jaccard < 0.3 in period 1->2; few ties stay, the data say little about chang" / "> e."); these messages are now SMCL paragraphs, which wrap between words. The wording is unchanged; tables are not affected. Messages printed by the Mata library (for example the error of `groups()` about ties between groups) are not yet changed. Results do not change. Tested in `cscripts/test_nwsaom_msgwrap.do` at line size 80.

## [1.5.14] - 2026-11-10

### Fixed
- **The hint to type `nwsaom refit` also follows the convergence table printed with `detail`.** After a fit that had not converged, the hint was printed only without `detail`. Results are unchanged.

## [1.5.13] - 2026-11-10

### Added
- **`nwsaom refit` after `nwsaom multinet`.** `nwsaom multinet` stores the command as typed in `e(cmdline)`, and `nwsaom refit` reruns it with `theta0()` set to all coefficients of `e(b)` (both networks and the behavior, in that order). `k3()`, `seed()` and `firstg()` given to `refit` replace those of the stored command; `cores()` is not an option of `multinet`. The result is the same as typing the estimates into `theta0()` (tested in `cscripts/test_nwsaom_refit.do`).
- When a `multinet` fit has not converged (overall ratio 0.25 or above), the output says to type `nwsaom refit`.

## [1.5.12] - 2026-11-10

### Added
- **`nwsaom refit`** runs the last fit again, starting from its estimates (RSiena's `prevAns`), without typing the estimates into `theta0()`. It reruns the stored command with `theta0()` and `behtheta0()` set to `e(b)`, `rate0()` to the rates of an unconditional network-only fit and `ratecovcoef()` to `e(ratecoefs)`; `k3()`, `seed()`, `cores()` and `firstg()` given to it replace those of the stored command. `maxruns(#)` repeats the refit until both convergence criteria are met (every |t| below 0.1, overall ratio below 0.25), at most # times; `nodisplay` shows one line per run. `e(refit_runs)` and `e(refit_converged)` report what happened. The result is the same as typing the estimates into `theta0()` with full precision (tested in `cscripts/test_nwsaom_refit.do`). Not available after `nwsaom multinet` or `nwsaom multiplex`.
- `e(cmdline)`: the command as typed.

### Changed
- When a fit has not converged, the note below the table says to type `nwsaom refit`.
- The parameters whose convergence t-ratio is too large are listed on lines of their own, broken between parameters (a long list was cut inside a name at 80 columns).
- `estat gof`: the header is on two lines and the names of the violin plots are broken between names, so that no line is cut inside a word at 80 columns; the note below the table says what "rejected" means ("P < 0.05 ...; the model does not reproduce this statistic").

### Documentation
- Help file (section "Refitting from the last estimates"), remarks and manual (Chapter 9) describe `nwsaom refit`.
- Manual (Chapters 10, 11 and 15): the note that joint estimates of several groups with missing behavior values and `behegox`/`behaltx` differ from RSiena is removed. The difference was fixed in 1.2.0 (a tie does not count in these statistics when its covariate value was missing at the start of the period, as in RSiena), and a new check with ten seeds on three groups with 20 missing values agrees with RSiena 1.6.14 within 0.04 standard errors.

## [1.5.11] - 2026-11-09

### Changed
- **Output tables: the top and bottom rules meet the column bar**, as in Stata's own tables (`{c TT}` and `{c BT}`), in `nwsaom describe`, `nwsaom meta`, `nwsaom bayes`, `estat score`, `estat timetest`, `estat simulate`, `estat gof`, `estat importance` and `estat mems`, and in the combined table of `estat gof` after a fit of several groups. The coefficient and rate tables already did.
- Display only: no estimate, test or stored result changes; in a text log the rules look as before.

## [1.5.10] - 2026-11-09

### Changed
- **Output tables, second pass of the Stata conventions of 1.5.8.** `nwsaom describe` starts with a header block (number of actors and waves, as `label = value`), its column headers are capitalised (Ties, Density, Avg. degree, Kept, Created, Dissolved; Mean, Std. dev., Missing; Up, Down, Same), and all its tables have one width. `nwsaom meta` starts with a header block (number of fits), and its four tables have one width of 78 characters (the first was 79) with `N` for the number of groups. Within `estat score` and `estat timetest` all tables have one width, and `estat simulate` uses the 12-character first column of every other table.
- Display only: no estimate, test or stored result changes.

### Documentation
- The listings of the manual show the new layout; four older coefficient tables in the manual now show the 12-character first column.

## [1.5.9] - 2026-11-09

### Changed
- The Windows plugin is compiled with optimisation (`/O2`), like those of the core and nwergm: fits on Windows take about half the time (the first example of the manual 2.0 s instead of 3.4 s, a Bayesian run 191 s instead of 436 s on the test PC). The results are the same numbers as with the previous Windows plugin; the macOS and Linux plugins are unchanged. The full test suite passes on Windows.
- Affiliation in `nwsaom.pkg`: RWTH Aachen University.

### Documentation
- The replication files of the Stata Journal article are in `replication/` (the benchmark comparison is also reported with every fit, converged or not).
- Manual and README: the Windows plugin passes the full test suite; macOS and Windows agree in every digit Stata displays.

## [1.5.8] - 2026-11-09

### Changed
- **Output tables follow Stata's conventions.** Every table of nwsaom is laid out like those of Stata's own commands: plain full-width rules above and below, a 12-character first column with a capitalised header (Effect, Statistic, Wave, Period, ...), names longer than 12 characters abbreviated as Stata does, `df` and `Prob > chi2` in tests. This covers `estat score`, `estat timetest`, `estat importance`, `estat gof` (also with groups), `estat simulate`, `estat mems`, `nwsaom describe`, `nwsaom meta` and `nwsaom bayes`. The rate tables after a fit have top and bottom rules (also after maximum likelihood and `nwsaom multinet`), and the header of a fit is set off by blank lines instead of rules.
- Titles no longer name RSiena functions (for example "Score-type test of fixed effects" instead of "... (as RSiena score.Test)"); the tests state their null hypothesis. `nwsaom bayes` labels its columns Mean, Std. dev. and the credible interval. Lines wider than 80 characters were wrapped.
- Display only: no estimate, test or stored result changes.

### Documentation
- The manual's listings show the new layout.

## [1.5.7] - 2026-11-09

### Fixed
- **The statistic of the quadratic shape effect is that of the centred behavior values, as in RSiena.** RSiena's statistic is the sum of (z - mean)^2, where mean is the overall mean of the observed behavior: its `StatisticCalculator` centres the values before `QuadraticShapeEffect` squares them. nwsaom summed the raw z^2 (except in models with several groups). The two differ by 2 * mean times the linear shape statistic plus a constant. Estimates, standard errors and the overall maximum convergence ratio do not depend on that, but since 1.5.3 Phase 2 applies RSiena's Dolby correction to each statistic separately, and that correction does: the raw statistic was almost uncorrelated with its score function (correlation 0.02 against 0.90 in RSiena on the article's 50-actor co-evolution model), so the correction did little for it and co-evolution fits with a quadratic effect converged less often than in RSiena. With the centred statistic, nwsaom and RSiena converge alike (7 of 7 seeds for that model in both). The convergence t-ratio of the quadratic effect, and `estat timetest` for it, now use the centred statistic directly; `estat timetest` converted it before.
- An audit of all behavior effects found no other statistic that disagrees with its ministep change contribution, apart from effects where RSiena itself has that form (totSim, avSimPopAlt, totSimPopAlt, avAltPop, totAltPop, quad_cc), which nwsaom keeps as in RSiena. New test: `test_nwsaom_quadcentre`.
- The plugin (protocol 154) computes the centred statistic. With an older plugin, a model with the quadratic effect runs in Mata (`nwsaom multinet` stops with a message), so that the observed and simulated statistics are always computed the same way.

### Documentation
- The help file and the manual describe the quadratic statistic correctly.
- The manual's output listings of co-evolution models were rerun with this version (chapters 3, 6, 8, 14 and 15); several fits that missed a convergence criterion with 1.5.5 now meet it. Network-only listings are unchanged.

## [1.5.6] - 2026-11-09

### Fixed
- **Starting values of co-evolution and multi-network models, as in RSiena.** Without `theta0()`, the outdegree effect of a co-evolution model started at 0 instead of RSiena's value computed from the data. A change of 1 October 2026 meant to do this, and the help text describes it, but a merge before version 1.0.0 restored the older condition that limited it to network-only models, so no release had it. `nwsaom multinet` started every effect at 0; each one-mode network's outdegree effect and the behavior's linear shape effect now start at RSiena's values (`getEffects()`), which agree with RSiena's to four digits on the article's models. A model with a two-mode network keeps 0.
- Why it matters since 1.5.3: Phase 1 estimates the coefficients of the Dolby correction of Phase 2. From a start at 0, the simulated networks are far too dense, and the coefficients came out far from those at the estimates. Phase 2 then ended farther from the solution: in the article's benchmark, fewer co-evolution and multi-network fits met the convergence criterion than in RSiena (for example 1 of 7 seeds for the 200-actor co-evolution model, against 4 of 7 for RSiena). With the new starting values, nwsaom and RSiena converge alike. Network-only models are unchanged, to the last digit.

### Documentation
- The manual (PDF) is still that of 1.5.5. Its listings of co-evolution and multi-network models come from 1.5.5; with 1.5.6 their estimates differ within simulation error.

## [1.5.5] - 2026-11-08

### Fixed
- Co-evolution with several behaviors: in the rate table of the output, the rows of standard errors of the behavior rates were labelled with the names of the rates (for example `rate_alcohol` twice), so that they looked like a second set of rates. Each rate row is now followed by its `se` row, as in the other models. `e(rates_beh_se)` is unchanged.

### Documentation
- The manual's output listings were rerun with this version, and the text that quotes them was updated; fits that miss a convergence criterion now show it, with the advice to restart. Algorithm and estimates are unchanged from 1.5.4.

## [1.5.4] - 2026-11-08

### Changed
- **Phase 1 with finite differences, as in RSiena.** When the score-function estimate of the derivative matrix still has a non-positive diagonal element for a free parameter after Phase 1 has been doubled up to at least 200 simulations, Phase 1 is run again with finite differences at the same length (RSiena's `CalculateDerivative` and `FiniteDifferences`): each simulation at the current values is repeated with each free parameter increased by a small step (0.1, or a tenth of a rate), with the same random numbers, and the step is enlarged, restarting Phase 1 at most four times, when it changes a statistic in fewer than 5 of the first 10 simulations. Only a parameter whose derivative is still not positive is then kept at its starting value. Before, the co-evolution estimator ran one longer score-function Phase 1 (at least 400 simulations) instead, and the network estimators none. The output says when this happens. Fits that do not need it are unchanged, to the last digit.
- The check that doubles Phase 1 ignores parameters fixed with `fix()`, and in co-evolution models includes the rate parameters, as in RSiena.

## [1.5.3] - 2026-11-08

The estimation algorithm now follows RSiena's defaults in every respect that a comparison with the source of RSiena 1.6.14 found to differ. The model, the statistics and the estimates are the same; the steps of the Robbins-Monro algorithm that lead to them are now RSiena's.

### Results that change (read before you re-run old analyses)
Estimates and standard errors of the method of moments change within simulation error: the same seed gives a different, equally valid path to the same estimates. On the four examples of the article, five seeds each, the largest difference between the means of `nwsaom` and RSiena is 0.073 of RSiena's standard error (1.5.2: 0.077). `nwsaom multinet` and `nwsaom multiplex` now run 1,000 Phase 3 simulations by default instead of 200, so their standard errors and convergence statistics are more precise and their fits take longer. Maximum likelihood and the Bayesian estimator are unchanged. Fits take longer, because Phase 2 now computes the scores and repeats oscillating subphases, as RSiena does: on three models of the article's benchmark, 10 percent (2 parameters), 17 percent (3) and 29 percent (10) on one thread.

### Changed
- **Noise reduction in Phase 2 (RSiena's `dolby = TRUE`, its default).** Each simulated statistic is corrected by its regression on its own score, with the coefficients estimated from the Phase 1 simulations. The correction has expectation zero, so it removes noise from the Robbins-Monro steps without changing what is estimated. Phase 2 now computes the scores of each simulation, as RSiena does.
- **A Phase 2 subphase whose steps oscillate is run again** (RSiena's `proc2subphase`): when, after at least 50 iterations, the autocorrelation of a free parameter's deviations falls below -0.8, the subphase ends and starts again from the current values with the same gain, at most four times.
- **Phase 1 grows with the model.** The default number of Phase 1 simulations is RSiena's max(50, 7 + 3p), with p the number of estimated parameters; it was 50 for every model. `k0()` still sets it.
- **Rates stay positive as in RSiena:** a step that would take a rate below zero sets it to half of its running average. Before, any step that more than halved a rate was cut back.
- Parameters fixed with `fix()`, or kept at their starting values because their derivative is not positive, no longer enter the autocorrelation criterion that ends a subphase, nor the truncation of large steps, as in RSiena.
- `nwsaom multinet` and `nwsaom multiplex`: defaults `k0()` as above and `k3(1000)`, as in RSiena (before 30 and 200).

## [1.5.2] - 2026-11-08

Faster estimation and goodness of fit. The computations are the same as in 1.5.1: compiled from the same source on the same machine, the new plugin gives every estimate, standard error and goodness-of-fit result of 1.5.1 to the last digit. The macOS plugin of the release is built on a newer build machine (see Build), whose compiler changes the last digits: relative differences below 1e-11, far below anything displayed.

### Changed
- **Faster fits with closure effects.** The compiled plugin computes the two-path counts of the ego with all other actors in one pass, and the kernel of the geometrically weighted effects from a table, instead of one count and one `exp()`/`pow()` per alternative. Affected: `gwesp()` and its variants, `gwdspff()`/`gwdspfb()`, `transrectrip`, `transmedtrip`, `transties`, `balance`; the degree and covariate effects without a fast path before (`outpopularity`, `inactivity`, `inpop`, `outactsqrt`, `outtrunc()` ..., `absdiffx()`, `egoxaltx()`, `diffx()` ..., `dyadcov()`) skip the per-alternative dispatch. Fits are 2 to 3.5 times faster with these effects (RSiena benchmark of the article: R1 3.2 to 1.3 seconds, R4 with 200 actors 56 to 16 seconds), with the same numbers.
- Less overhead per Robbins-Monro step: the number of threads was looked up with `findexternal()` on every call of the plugin, which slows down with the number of Mata globals (about 0.4 ms per step after a fit with 200 actors, a tenth of such a fit); it is now read from a Stata scalar.
- **Faster `estat gof`.** The geodesic distribution is computed with matrix products instead of a breadth-first search in interpreted Mata (the same counts), and the simulation loop runs in one Mata function instead of an ado-file loop (the same simulations). `estat gof` after a fit with 200 actors takes a quarter of the time, with the same results.

### Build
- The macOS plugin is built on the `macos-15` runners of GitHub Actions (the `macos-14` runners were retired). Its compiler gives results that differ from those of the 1.5.1 plugin in the last digits (relative differences below 1e-11; the displayed results of the article and of the test suite are unchanged).

### Changed (documentation)
- Tested with Stata 17, 18 and 19 (StataNow 19.5): the quick test suite and the examples of the article give the same results in all three. README, manual and website say so.
- The manual describes the series 1.5 (`uncentered()`, `groups()` with `netbeh()`, large joint models, `nwsaom meta` with `fix()`, `nwinstall, buildmata()`).

### Fixed
- The help file listed `uncentered(varlist)` twice.

## [1.5.1] - 2026-11-04

### Fixed
- **A model that names no variable of the data leaves the data in memory alone.** Fitting a network whose nodes have other names than the rows of the data (one class of a stacked data set, say) used to extend the data by the nodes of that network and re-sort them, so that a later fit of the whole stacked network ran on rows with missing attributes. The rows are now aligned to the network only when the command names a variable (an attribute, a behavior, a group variable, ...).

## [1.5.0] - 2026-11-03

### Added
- `uncentered(varlist)`: keep the raw values of single covariates of `egox()`, `altx()`, `samex()` and `nodecov()` (RSiena's `coCovar(..., centered = FALSE)`); `nocenter` still applies to all covariates.
- `groups()` can be combined with `netbeh()`, the network effects of the dependent behavior as the covariate (for example `netbeh(egoxaltx)`, RSiena's egoXaltX of the behavior). The behavior is centered by the mean of its own group, as RSiena does for the data objects of a joint model. Checked against `siena07` on five classes of the Dutch school data (Baerveldt; Snijders's multi-group example), largest difference of an estimate in units of its standard error 0.08.
- Documentation of `nwinstall, buildmata(nwsaom)` (nwcommands 3.14 and later): a Mata library that does not load in the user's Stata (built by a newer Stata, r(3499)) is rebuilt from the source in this repository with the Stata that runs. README and help file describe it. No change of the Mata library, the plugin or the estimators.

### Changed
- The option checks of `structural()`, `joinat()`/`leaveat()`, `missnet()` and `missbeh()` moved from `nwsaom.ado` to the new helper `_nwsaom_precheck.ado`. Stata refuses to load an ado program above a fixed size, and `nwsaom.ado` had no room left for new options. Behavior and messages are unchanged.

### Fixed
- Joint models with `groups()` and many actors (about 800 or more) and a per-actor behavior covariate such as `behfrom()` stopped with "too many options": the model description handed to the compiled plugin exceeded Stata's limit for the options of a plugin call (about 4,000 characters). It is now handed over in pieces. This needs the plugin of this release; with an older plugin only these long descriptions fail, as before.
- Joint models were slow to start: the observed statistic of `behfrom()` effects was a Mata loop of one call per actor (about 20 ms per call, once per group). It is now one vector product. A 15-group, 810-actor model started after about 4.5 minutes before and starts after about 3 seconds now; the whole fit takes about 2 minutes on a laptop.
- `nwsaom meta`: an effect that a group fitted with `fix()` has a standard error of 0 and is no longer counted as an estimate. Before, such a group raised the number of groups `n` of that effect and the degrees of freedom of its tests, although it did not enter the weights; siena08 leaves it out (NA), and now so does `nwsaom meta`. Estimates and heterogeneity statistics of the other effects are unchanged.

## [1.4.3] - 2026-11-03

Patch release: layout of one table. Works with nwcommands 3.6.0 and later. No change to the compiled plugin, the Mata libraries or any number.

### Changed
- `estat simulate` and `nwsaom simulate` print one table with a single header row (`statistic | Sim Obs`), a block per period and one line per statistic (ties, mutual dyads, transitive triples, mean behavior), and the explanation of Sim and Obs as a note below the table, as the other Stata-style tables of the package. `r(sim)`, `r(obs)` and `r(nsim)` are unchanged. The manual and the help show the new layout.

## [1.4.2] - 2026-10-31

Patch release. Works with nwcommands 3.6.0 and later; the build routine `nwinstall, buildplugin(nwsaom)` needs nwcommands 3.13.0. The compiled plugin is unchanged.

### Added
- The C source of the native plugin (`native/*.c`, the `Makefile`, StataCorp's plugin interface files and a build note `saom_native_readme.txt`) is listed in `nwsaom.pkg` as ancillary files: `net get nwsaom, from(...)` copies it; `net install` still installs the compiled plugins only.
- If the shipped plugin does not work on a computer, `nwinstall, buildplugin(nwsaom)` (nwcommands 3.13.0 or later) fetches the source, compiles it there and installs the plugin (macOS and Linux). The help file, the manual and the article say so.

### Changed
- `estat score`, `estat timetest`, `estat importance`, `estat gof` (also the combined test over groups) and `estat simulate` / `nwsaom simulate` print Stata-style tables (label column, `|` separator, rules, `Prob>chi2`, `Std. err.`). The numbers and the `r()` results are unchanged. The manual, the tutorials and the article show the new layout.
- `nwsaom meta` prints Stata-style tables (label column, `|` separator, rules; `Mean`, `Std. err.`, `P>|t|`, `P>Q`); the maximum-likelihood and Fisher results are separate tables. The numbers and `r()` results are unchanged. The manual, help file and tutorials show the new layout.

## [1.4.1] - 2026-10-31

Patch release: names and layout. Works with nwcommands 3.6.0 and later. No change to the compiled plugin or the Mata libraries.

### Added
- `waves()` (and `nwsaom describe, waves()`) takes a netlist of nwcommands: patterns such as `glasgow*`, `w1-w3` and `_all` expand in the order in which the networks were created. The help and the manual call the argument `netlist`; `wave1()`/`wave2()` stay as the older spelling for exactly two waves, and `waves(a b)` gives the same results.
- `degree` and `density`, RSiena's names of the outdegree effect (the effect is the degree of an actor in a non-directed network). The coefficient is labelled as typed; `outdegree` works as before.

### Changed
- `nwsaom describe` prints Stata-style tables (label column, `|` separator, rules); the Jaccard warning is a note below the tables.
- The dialog labels `waves()` as the way to give the waves and `wave1()`/`wave2()` as the older spelling for two waves; `degree` and `density` are flags of the baseline tab.
- The manual and the tutorials use `waves(a b)` also for two waves.

### Fixed
- `estat mems` accepted only a fit made with `wave1()`/`wave2()`; it now also accepts a fit with two waves given in `waves()` (more than two waves are still refused).

## [1.4.0] - 2026-10-30

Minor release: joint estimation of several groups with several co-evolving behaviors. Works with nwcommands 3.6.0 and later. The Mata libraries `lnwsaom1.mlib` and `lnwsaom2.mlib` are rebuilt (Stata 17); the compiled plugin of this release is needed for this feature (an older plugin gives a clear message). Fits without this feature are unchanged.

### Added
- `groups()` now works with several co-evolving behaviors (`behavior(a1 a2 a3 : ... | b1 b2 b3 : ...)`): the constants RSiena keeps per group (mean, similarity mean) are per group for every behavior, each period of each group has its own network rate and its own rate for every behavior. Needs the compiled plugin of this release (protocol 152). Not with `estat` after such a fit. Validated against `siena07` (three groups, alcohol and smoking, 10 seeds): effects and all rates agree; test `test_nwsaom_groups_mb.do`.

## [1.3.4] - 2026-10-28

Patch release (dialogs only). The Mata libraries and the plugin are unchanged.

### Added
- **Dialog box.** New dialog `db nwsaom_simulate`, opened by the button "Simulate..." under Related dialogs (new last tab "Related" of the main dialog). Its first choice is "Use the model of the last nwsaom fit" (`estat simulate`; chosen at opening when the last estimation was nwsaom, otherwise the second choice is). The second choice, "Specify the model" (`nwsaom simulate`), has fields for waves(), the effects in command syntax, theta(), behtheta(), rates(), ratesbeh() and a free field for other model options; nsim(), seed() and generate() serve both; nsim() is prefilled with 1 and generate() with sim (clear generate() to only print the summary, no networks are created; the simulate part of the postestimation dialog has the same defaults). The fields of the second choice are greyed out while the first is chosen.
- **Dialog box.** The main dialog has a drop-down "Network type" (auto / directed / undirected / two-mode), set from the wave1 network, that greys out (never hides) the options that do not apply to the type, for example reciprocity-type effects on undirected networks, symtype() on directed ones, actormode() on one-mode ones. Which options apply is taken from the effects inventory; "auto" switches everything on again. A helper `_nwsaom_dlgprep.ado` supplies the network types when a dialog opens (works with core 3.12.1).

### Changed
- **Dialog box.** The main dialog no longer has a simulate-only mode (it could not take theta()); use the new simulate dialog.
- **Dialog box.** The buttons that open the related dialogs gave a Stata error message ("Wait until Stata has completed the current command..."). They now queue the command, so the related dialog opens.
- **Dialog box.** The command built by the dialogs no longer has a blank before a closing bracket, and options that come from different parts of a dialog are always separated by a blank.
- **Dialog box.** The "append" drop-down fields (waves(), endow(), creation()) carry the option name like all other fields.

## [1.3.3] - 2026-10-28

Hotfix for the dialog boxes. The Mata libraries and the plugin are unchanged.

### Fixed
- The OK button of the main nwsaom dialog did nothing (no command, no message) since the dialogs were introduced: the interact() part of the command program used parentheses in a condition, which the dialog engine cannot evaluate, so it silently stopped building the command. The condition is rewritten without parentheses.
- New test `dlg/cmd_assembly_test.py` runs the command program of every dialog in Stata and compares the command it builds.

## [1.3.2] - 2026-10-28

Patch release. The Mata libraries and the plugin are unchanged.

### Changed
- **Dialog box.** The main dialog (`db nwsaom`) has a group "Related dialogs" on its last tab (Estimate 2) with buttons that open the dialogs for Bayesian estimation, several networks (multinet), multiplex networks, postestimation, describing the data and meta-analysis. The commands the dialogs build are unchanged.
- The main dialog has fields for `groups()` and `gwaves()` (several groups estimated together) on the last tab (Estimate 2). The postestimation dialog has a `grp()` field for `estat gof`, `estat simulate` and `estat importance` after a fit with groups.
- The dialog for `nwsaom describe` now has the `actormode()` field that the command already had.

## [1.3.1] - 2026-10-28

Patch release. Works with nwcommands 3.6.0 and later; the Mata libraries and the plugin are unchanged.

### Fixed
- With structural zeros and ones (the codes 10 and 11 in the wave networks) `nwsaom` printed one stray line with the number of fixed dyads per wave (for example 1250) before the results header. Nothing is printed now.

## [1.3.0] - 2026-10-28

Minor release: more of the joint estimation of several groups, and structural zeros and ones. Works with nwcommands 3.6.0 and later. The Mata libraries `lnwsaom1.mlib` and `lnwsaom2.mlib` are rebuilt (Stata 17); the compiled plugin of this release (protocol 151) is needed for groups and for the codes (an older plugin gives a clear message). Structural zeros and ones: RSiena's codes 10 and 11 in the wave networks. Needs the compiled plugin of this release (an older plugin gives a clear message; there is no Mata implementation of the new part). Fits that use neither the codes nor `structural()` are unchanged.

### Added
- `groups()` now also works with `joinat()`/`leaveat()` (times on the scale of the waves of the actor's group), `behrate()` and non-directed networks (`symmetric`, `symtype()`). `gwaves()` without `groups()` stops with an error (it used to run silently).
- Postestimation after a fit with `groups()`: `estat gof` (per group, option `group(#)`, the p-values of the groups are combined by the inverse-normal method; RSiena's `sienaGOF(groupName=)`), `estat simulate` and `nwsaom simulate` (per group, `group(#)`, `generate()` saves the networks of each group as `<stub>_g#`, `rates()` takes one rate per period of all groups), `estat importance` (per group). Also for fits with one behavior, `ratecov()` and `present()` (`estat importance` not with `present()`).
- **The values 10 and 11 in a wave network are structural zeros and ones, as in RSiena (1.6.14).** `nwsaom` detects them (no option). They are accepted in the networks of `wave1()`/`wave2()`/`waves()` of a directed one-mode network or a two-mode network, for any number of waves, in the method of moments (conditional and unconditional). The codes may differ from wave to wave. Rules, all checked against RSiena 1.6.14: a dyad that is structural at the start of a period keeps its start value (11 is a tie) and is not among the alternatives of the actors; a dyad that is structural at the end of a period only is free during the period and takes its end value before the statistics; the targets are those of the end network with the dyads that were structural at the start set to their start value; the observed distance (rate target, conditional estimation) leaves out the dyads that are structural or missing at either end while the conditional simulation counts every change of a dyad that is not missing (RSiena's behavior); an actor with no free alternative among the active actors has rate 0; a dyad that is missing at a wave takes the code of the previous wave. They combine with covariates, interactions, missing network data (`missnet()`), composition change (`present()`, `joinat()`/`leaveat()`), network endowment/creation, covariate rate effects and the structural rate effects.
- Validation: the observed statistics and distances agree with `siena07` exactly on five coded data sets (constant and changing sets, frozen actors, missing data, composition change, endowment/creation, a two-mode network, one co-evolving behavior), simulation at fixed parameters agrees with `siena07` within Monte Carlo error (unconditional and conditional), and 8-seed estimates agree. Test `test_nwsaom_structural_codes.do`.
- `nwsaom multinet` takes the codes in its one-mode directed networks (cross-network effects included): targets and 8-seed estimates agree with `siena07`.
- Non-directed relations (`symmetric`, all model types): the codes must be given for both directions of a dyad with the same value (otherwise an error). Fixed-parameter simulation (joint, forcing, confirmation), the rates and the targets agree with `siena07` (modelType 6, 2, 3).
- With co-evolving behaviors (one or several, also with covariate rate effects of the network) the codes work for the network (targets and estimates agree with `siena07`, 8 seeds; one behavior, and two behaviors alcohol/smoking); behaviors have no structural values in RSiena.
- Not yet with the codes (each refused with a message): `groups()`, `nwsaom multiplex`, `nwsaom multinet` with a two-mode or non-directed member or a behavior, `ml`, `nwsaom bayes`.
- Postestimation after a fit with codes: `nwsaom describe` (counts of the codes per wave, RSiena's print01Report numbers; the distance leaves out the structural dyads, the kept/created/dissolved table and the Jaccard index include them as RSiena's), `estat gof` (observed network with the start-structural dyads at their start value), `estat simulate`/`nwsaom simulate` and `estat mems` (new single-call command of the plugin), `estat importance` (structural choices excluded), `estat score`, `estat timetest`. `estat simulate` agrees with `siena07` simulations (tie counts and mutual dyads after each period).

### Changed
- The constants that RSiena keeps per group are now per group for the centred degree effects (`inpopc`, `outpopc`, `outactc`, `inactc`, `degplus`, `degplusc`: average degree of the group) and for the `ownx()` effects (average degrees, structural-equivalence mean, size of the group in `instructeq`), so these effects can be used with `groups()`. Needs the compiled plugin of this release (protocol 144).
- `structural(matname)` (a 0/1 matrix) is deprecated: it is converted to the per-wave lists of the codes 10 and 11 (a note is printed), so it now works with `waves()`, behaviors, `ratecov()`, endowment/creation and the other options; the value of a marked dyad is its value in the data and must be the same at every wave. The two-mode structure of the program itself still uses its internal mask. Removal planned for 2.0.
- The check of the tie values (`_nwsaom_chkbin`) accepts 1, 10 and 11 and names the offending value and dyad otherwise. The 1.0.10 text above that the program "does not accept 10 and 11 yet" described its state then; the comment in `_nwsaom_chkbin.ado` that quoted RSiena's message as if both were accepted is corrected.

### Not yet implemented with `groups()`
- Two-mode networks, `nwsaom multinet`/`multiplex`, several behaviors in `behavior()`, `ml`, `nwsaom bayes`, `structural()` and the structural codes 10/11 (refused with a message).

## [1.2.0] - 2026-10-27

Minor release: joint estimation of several groups. Works with nwcommands 3.6.0 and later. The Mata libraries `lnwsaom1.mlib` and `lnwsaom2.mlib` are rebuilt (Stata 17) against the unchanged core library; the compiled plugin of this release is needed for groups (an older plugin gives a clear message), and everything else works with an older plugin, only slower where the new code paths apply.

### Added
- Joint estimation of several groups: option `groups(varname)` (RSiena's `sienaGroupCreate()` + `siena07()`). The actors of all groups are the rows of the data set, `varname` gives the group, the wave networks have no ties between groups. One set of effect parameters for all groups, one rate per period of each group (also of a behavior), named with RSiena's period numbering (`period1 period2 period4 ...`); `e(rates_group)`, `e(rates_period)`, `e(ngroups)`, `e(groupn)`, `e(groupwaves)`, `e(groupvar)`. Conditional and unconditional method of moments.
- `gwaves()`: groups with different numbers of waves.
- Works with actor covariates (centred over all groups), dyadic covariates (centred within the group), changing covariates, rate covariates, interactions, composition change (`present()`), missing network and behavior data, and a co-evolving behavior (linear, quadratic, average alter, average similarity, egoX/altX/simX of the behavior, behavior rate covariates).
- The constants that RSiena keeps per group are per group here: similarity mean of a covariate, balance mean, mean/similarity mean/variance of a behavior, centring of dyadic covariates. `simx()` and `balance` therefore work with groups.
- `estat timetest` after a fit with groups: joint, effect-wise, per-group and per-period tests; `estat score` after such a fit.
- The compiled plugin restricts the alternatives of an actor to its own group and takes per-period constants (needs the plugin of this release; there is no Mata fallback for groups).
- Not yet with groups: `estat gof`/`simulate`/`importance`, `nwsaom bayes`, `ml`, `structural()`, `joinat()`/`leaveat()`, two-mode and non-directed networks, several behaviors, the centred degree effects, `avdeg`, `transtriads`.

### Fixed
- `present()`: an actor who leaves at an observation now acts in the period that starts at its last wave, as RSiena's `sienaCompositionChange()` does (RSiena: active at the START of a period; a leave event at the integer time of the wave is dropped). Before, an actor was active in a period only if present at BOTH its waves, so leavers were switched off one period too early. Joiners are unchanged. Checked against RSiena 1.6.14 in one group and in groups (10 runs each, all z-scores below 1.6).
- Network effects of the dependent behavior as covariate (`behegox`, `behaltx`, `behegoplusalt`, `behsim`) skip, in the statistic, a tie whose covariate value was missing at the start of the period (RSiena's `CovariateDependentNetworkEffect::missing()` / `tieStatistic()`); the ministep contributions use the imputed value, as before. With missing behavior values this changes the estimates of these effects slightly in one group and clearly in groups (plugin protocol 143 for the native part).

### Changed
- The checks of `symmetric`/`symtype()` live in `_nwsaom_symcheck.ado` (nwsaom.ado is at the size limit of one ado program).

### Fixed (continued)
- `nwsaom describe` on a two-mode network counted the cells within the modes (it reported an undirected network with all 32 nodes of an 18 x 14 network); it now reports the actors, events, attendances, density over the actors-by-events cells and the average number of events per actor, also in `r()`. New option `actormode()`.
- `estat simulate` and `nwsaom simulate` work after / for a two-mode model (the simulation runs on the actors-by-events network; `generate()` saves two-mode networks). A `theta()` matrix of the wrong shape gives a message instead of a conformability error.
- `nwsaom meta, rates` took the standard errors of the rates from a row that does not exist, so every rate had a missing standard error and was silently excluded; it now uses `e(rates_se)`. `r(theta)` and `r(se)` carry the names of the stored estimates (rows) and of the effects (columns).
- The refusal of `reciprocity` for a non-directed network no longer prints a second line "invalid syntax".

## [1.1.1] - 2026-10-27

Patch release. Works with nwcommands 3.6.0 and later (the Mata library `lnwsaom1.mlib` is rebuilt with Stata 17 against the unchanged core library). Results are unchanged: with a fixed seed every estimate, standard error and statistic is identical to the last digit to that of 1.1.0.

### Changed
- Faster estimation with the compiled plugin, most for two-mode networks and for fits that need many Robbins-Monro steps. The check of the plugin version (a look-up of the plugin file on the search path) was made once per step of phase 2; it is now made only where a rate covariate needs it. For the two-mode benchmark model (40 x 30, six effects) this alone halves the running time.
- Two-mode networks in the plugin: an actor's free alternatives (the other mode) are kept as a list, and the degree effects (indegpopularity, outactivity, outiso, antiiniso, antiiniso2, in3plus) are evaluated directly, so a ministep no longer loops over the whole node set and no longer goes through the general effect dispatch. The random stream is unchanged.
- The argument string of each plugin call is built with one vectorised conversion per block.
- An older plugin binary (for example a Linux or Windows file that has not yet been rebuilt) works with the new library and gives the same numbers, only more slowly.

## [1.1.0] - 2026-10-26

Minor release. Works with nwcommands 3.6.0 and later. The Mata library `lnwsaom1.mlib` is rebuilt (Stata 17) against the unchanged core library of 3.6.0.

### Added
- A visible warning when a fit runs on the slow Mata fallback instead of the compiled plugin. One line is printed once, before the estimation starts, and says why: the plugin file for the platform was not found, the installed plugin is older than the model needs, the model is outside the capacity of the plugin, or the testing switch `NWSAOM_NONATIVE` is set. The results do not change; `quietly` suppresses the line; `e(engine)` and `e(engine_why)` are set as before. Before, the fit ran without any message until the note after the table. New test `cscripts/test_nwsaom_fallbackwarn.do`.

### Changed
- The manual is relabelled "Manual for version 1.1" (it holds for all versions 1.1.x) and brought up to date: installation (`net install nwcommands, from(https://nwcommands.org/net/) replace`, then `nwinstall, all` and `nwinstall, modelpkg(nwsaom)`, or `nwinstall, everything`), Stata 17 or later (tested with 17 and 18), the rule for the tie values (0, 1, 10 and 11; real shares are refused), the engine warning, and the changes of the releases 1.0.4 to 1.0.11. The manual is archived at Zenodo under the all-versions DOI 10.5281/zenodo.23623807.
- Help text: the pages say that the Mata fallback gives a warning and how to check which engine ran.

## [1.0.11] - 2026-10-26

Patch release. Works with nwcommands 3.6.0 and later; no change of the Mata library.

### Changed
- Help text corrected: the provenance line no longer calls the package an independent reimplementation (it was developed from RSiena and is distributed under the GPL-3); references to development scripts removed from the help; the README install lines start with nwinstall. No change in code or results; the Mata libraries are unchanged.

## [1.0.10] - 2026-10-26

Patch release. Works with nwcommands 3.6.0 and later (the Mata libraries are rebuilt, with Stata 17, against the unchanged core library of 3.6.0).

### Results that change (read before you re-run old analyses)
- **`nwsaom` refuses a network that holds real shares or any value other than 0 and 1, whatever its Valued flag says.** The wave networks are judged by their tie values, as RSiena does. (RSiena also accepts the values 10 and 11 for structural zeros and ones; `nwsaom` does not accept them yet and stops with "binary ties only". Until then use `structural()`.) A network of shares that was saved as not valued by an earlier release used to be turned into ties silently; it now stops the command. `nwsaom multiplex` and `nwsaom multinet` check their networks in the same way (before they did not check at all). Ties that are all 1 are accepted, also in a network created with a value variable (which nwcommands 3.6.0 flags as valued and which was refused as "valued").

### Fixed
- With nwcommands 3.6.0 the Valued flag is set when a network is created, so a 0/1 network made with a value variable (`nwfromedge a b one`, every value 1) is valued and was refused as "valued"; see above.

### Changed
- The help file no longer quotes plugin protocol numbers, and `nwsaom version` prints "plugin build N" instead of "plugin protocol N".
- The error messages that said "native plugin (protocol N or later)" now say "a newer native plugin is needed (update nwcommands and nwsaom)".

## [1.0.9] - 2026-10-26

### Changed
- Rebuilt for nwcommands (core) 3.6.0: the Mata library libraries are compiled against the core library of 3.6.0 (built with Stata 17) and the package needs nwcommands 3.6.0 or later. No change in results.
- Install lines and the README: `nwinstall, everything` installs the core and the four model packages in one step. Supported Stata versions: 17 or later, tested with Stata 17 and 18.

## [1.0.8] - 2026-10-25

### Fixed
- The Mata libraries were built with Stata 18 and could not be used in Stata 17; they are now built with Stata 17 (works in Stata 17 and 18). Needs nwcommands 3.5.1 or later.

### Changed
- Requirements stated plainly: Stata 17 or later; tested with Stata 17 and Stata 18.


## [1.0.7] - 2026-10-25

### Fixed
- `nwsaom version` as the first command of a fresh session no longer reports the native plugin as "missing": the Mata library is indexed before the plugin path is looked up.

## [1.0.6] - 2026-10-25

### Changed
- Rebuilt for nwcommands 3.4.0; requires core 3.4.0 or later.
- Help: the ML point estimates come from phase 2 and do not change with `n3()` (only the standard errors and the convergence check do); a p-value of 0.000 in `estat gof` means none of the simulated distances reached the observed one.

### Fixed
- `nwsaom multinet` with a behavior no longer prints the effect list ("linear quadratic avalt") and three blank lines before the results table.

## [1.0.5] - 2026-10-25

### Fixed
- Works right after a fresh install: the Mata libraries are indexed automatically. Before, the first call in a new Stata session could stop with r(3499) "... not found" (or, for nwergm, "class ErgmGraph undefined") until `mata mlib index` was run by hand.

## [1.0.4] - 2026-10-25

### Changed
- Rebuilt for nwcommands 3.3.0. nwsaom now requires the core nwcommands 3.3.0 or later.
- A clear message if the core and nwsaom libraries do not match: instead of the raw error r(3021) ("class compiled at different times"), nwsaom, `nwsaom multinet` and `nwsaom describe` say that the installed core nwcommands and nwsaom were built for different versions and how to reinstall the model package (`nwinstall, models`).
- `lib/build.do` now compiles the Mata libraries against the core's finished library `lnwcommands.mlib` instead of recompiling the core source.

## [1.0.3] - 2026-10-25

### Fixed
- A co-evolution fit with a behavior rate effect (`behrate()`, for example `avexposure` or `avtinexposuredist2`) could run for hours: when the data do not fit such an effect, its coefficient and the behavior rate grow without bound, and one simulated period then needs ever more ministeps. The `thetaBound` safeguard of phase 2 (as RSiena, 50 in absolute value) now covers every free parameter, the rates and the rate-effect coefficients included, and the plugin abandons a simulated period of more than max(1000000, 500 n) ministeps. Both stop the fit within seconds with r(498) and a message; RSiena stops the same models with "thetaBound should be set higher". Test `cscripts/test_nwsaom_behratediv.do`. The Linux and Windows plugins need a rebuild (CI) for the ministep guard; the `thetaBound` part works with any plugin.
### Changed
- Dialog boxes: every option and every effect of `nwsaom` can be set from a dialog (`db nwsaom`, `db nwsaom_multinet`, `db nwsaom_bayes`, `db nwsaom_meta`, `db nwsaom_describe`, `db nwsaom_estat`); the dialogs are generated from a specification (`dlg/`).
- The version is shown at the bottom of each help file.

## [1.0.2] - 2026-10-24

### Fixed
- Behavior centring with missing behavior data (`missbeh()`): every behavior effect is now centred by the mean of the wave means of the observed values, as in RSiena (it was the pooled mean of the imputed values). Identical without missing data. New stored result `e(behmean)`; test `cscripts/test_nwsaom_behcentre.do`.

### Changed
- The convergence message prints RSiena's two criteria on separate lines (overall maximum ratio below 0.25; every t-ratio below 0.1 in absolute value), each marked met or not met, instead of one combined "good" remark.
- `tools/set_version.py` leaves the manual citation line of NOTICE.md unchanged.

## [1.0.1] - 2026-10-24

### Changed
- The help file documents the `nwsaom version` subcommand and the stored results `r(version)`, `r(date)`, `r(core)`, `r(license)` and `e(version)`.

## [1.0.0] - 2026-10-24

First release of nwsaom as a package of its own.

### Added
- Stochastic actor-oriented models (SAOM) for network and network-behavior panels declared with `nwset`: all network effect families, including two-mode, non-directed and multi-network (`nwsaom multinet`, `multiplex`) models.
- Rate effects (structural, covariate and behavior rate effects), co-evolution of networks and behavior, composition change, missing data, time-varying and dyadic covariates.
- Endowment and creation effects, interactions of effects, `structural()` effects.
- Estimators: method of moments, maximum likelihood (`nwsaom ml`) and Bayesian (`nwsaom bayes`).
- Post-estimation: `estat gof`, `estat simulate` and `nwsaom simulate`, `estat score`, `estat timetest`, `estat importance`.
- `nwsaom describe` (data description before estimation) and `nwsaom meta` (multi-group meta-analysis).
- Native C plugin (macOS, Linux, Windows) for simulation, estimation and post-estimation; Mata reference engine.
- `nwsaom version`: package, core and plugin versions; `e(version)` in the results.
- Compared with and validated against RSiena 1.6.6 and 1.6.14 and multiSiena 1.2.40.
