# Relational history effects (branch `nwsaom-history`)

Status: design spec, 2026-12-07. Origin: the "ended ties as a relational state" paper (RECENS / FIS / Knecht). There,
history entered RSiena as a changing dyadic covariate fixed at each period start ("former friend": ego named alter at some
earlier wave, not now). Two things RSiena cannot do motivate this branch:

1. **Real-time history.** A tie that dissolves inside a period (in the simulated micro-steps) should count as history from
   that moment on, not only from the next observation.
2. **Fading history.** Empirically re-formation is stronger for recently ended ties than for older ones. Memory should decay
   with the time since the pair was last tied, at a rate lambda.

A pilot in RSiena (co-evolving up-only "ever" network H, crprod(H) as a creation effect) gave the same estimate as the fixed
covariate on Knecht (1.11 vs 1.08), so the real-time part is expected to be small at short spacing; decay is the new part.

## The effect

New network effect `history`, directed one-mode networks. It is a **creation** effect: it enters the objective function only
when ego considers creating a tie to an alter it is not currently tied to.

For ego i and alter j with x_ij = 0 at the moment of the micro-step:

    s_ij = exp(-lambda * a_ij)   if i->j existed at some earlier time
    s_ij = 0                     if i->j never existed (as far as observed + simulated)

a_ij = time since i->j was last present, in units of periods (one period = the time between two observations).

- lambda = 0 (default): s_ij is the real-time indicator "was tied before".
- lambda > 0: memory fades; its half-life is ln(2)/lambda periods.

### Memory state

The simulator keeps, per directed dyad, `last_tied_ij` (time at which the tie was last present; -inf / flag = never).

- **Initialisation at the start of period m** (observations w_1..w_M given in `waves()`; period m runs from w_m to w_{m+1}):
  for x_ij(w_m) = 0, let L = the last observed wave < m with x_ij(w_L) = 1. If none: never tied. Otherwise the tie ended at an
  unobserved time in (w_L, w_{L+1}); use the midpoint, so the age at the start of period m is a_ij = (m - L) - 0.5.
  Missing (.) observations count as not tied. Ties present at w_m: last_tied = period start (relevant only if they dissolve,
  which then overwrites it).
- **Update inside the period**: when a micro-step dissolves i->j at simulated time t, the tie becomes history with age 0.5 at that
  moment (the same convention as an observed ending, the midpoint of the unobserved interval): age = (t_now - t) + 0.5, so
  s = exp(-lambda * ((t_now - t) + 0.5)). (Changed 2026-12-07, see "Age offset" below; the first implementation used age t_now - t.) Creation of a tie needs no update (the tie is present; memory is
  irrelevant while it lasts).
- Time: use the simulator's own continuous time within the period (exponential waiting times scaled so that one period has
  length 1, as in unconditional simulation). In conditional simulation (stop at the observed distance) use the same
  accumulated time; document that the period length is then only approximately 1.

### Option `historystatic`

Freezes s_ij at its period-start value (no in-period updates). This is exactly RSiena's
`includeEffects(X, interaction1 = "M", type = "creation")` with M = the period-start memory matrix (changing dyadic
covariate, centered = FALSE). It exists (a) as the "exogenous history" comparison model and (b) to validate the
implementation against RSiena exactly.

## Estimation (Method of Moments)

Target statistic, as for RSiena creation effects: sum over dyads with x_ij(w_m) = 0 and x_ij(w_{m+1}) = 1 of s_ij evaluated at
the period start (the memory matrix at w_m), summed over periods like other non-rate statistics. Simulated statistic: same
formula on the simulated end-of-period network with the same period-start memory. The parameter acts through the dynamic
s_ij in the micro-steps; the moment is the period-start version (valid MoM: monotone in the parameter).

- lambda is fixed by the user (like gwesp's decay). Profiling lambda is left to the user (fit over a grid); note it in the help.
- If every period-start memory matrix is zero (e.g. two waves only), stop with a clear message: the effect is not identified.

## Syntax (proposal; follow the package's conventions where they differ)

    nwsaom ..., waves(w1 w2 w3 ...) outdegree reciprocity ... history [historydecay(#)] [historystatic]

- `history`: include the effect. `historydecay(#)`: lambda >= 0 (default 0). `historystatic`: frozen period-start memory.
- Scope of the first version: one directed one-mode dependent network, network-only, MoM (conditional and unconditional).
  Refuse with a clear message: behavior(), several networks (multinet/multiplex), groups(), ml, bayes, two-mode, symmetric,
  composition change, structural(). These can come later.

## Validation (required)

1. **Static = RSiena.** `history historystatic` (lambda 0 and one lambda > 0, e.g. 1) vs RSiena X(creation) with the
   corresponding period-start memory matrix as a varDyadCovar(centered = FALSE): identical observed target statistics; estimates
   within Monte Carlo error. Data: a public dataset with >= 3 waves (RSiena's s50, or van de Bunt; van de Bunt is at
   https://www.stats.ox.ac.uk/~snijders/siena/vdBunt_data.zip).
2. **Mata twin = plugin.** The observed statistic computed in Mata equals the plugin's NETSTAT.
3. **Dynamic behaves.** With the dynamic version: (a) a simulation with a large positive history parameter re-creates
   in-period dissolved ties more often than the static version; (b) lambda -> large drives the effect toward zero; (c) lambda = 0
   static and dynamic estimates are close on s50 (they differ only by in-period history).
4. Add a cscript test (`cscripts/test_nwsaom_history.do`) and an R cross-check script under `dev/` (pattern of existing
   `dev/saom_*.R` files).

## Documentation

Help file entry (effect list), CHANGELOG `[Unreleased]`, `docs/SAOM_EFFECTS_INVENTORY` row (marked as an nwsaom-only effect,
RSiena equivalent only for `historystatic`).

## Implementation (2026-12-07)

- **Syntax** as proposed: `history [historydecay(#)] [historystatic]`, coefficient `history`. The options are taken out of nwsaom's
  catch-all options by `_nwsaom_history.ado` (nwsaom.ado is at Stata's per-program size cap; to make room the network endowment/creation
  pair checks moved to `_nwsaom_precheck netec`, same messages).
- **Plugin** (`native/saom_sim.c`, protocol 411): term codes 760 (dynamic) and 761 (`historystatic`). The period's memory matrix T travels
  as a time-varying dyadic covariate (n attribute columns, as `tvdyadcov()`): T_ij = 0 present at the start, -a absent and last observed
  present a = (m - L) - 0.5 periods ago, 1 never. Change statistic `hist_change()`: 0 for a withdrawal (creation effect); dynamic: a live
  n x (n + 1) array of last-tied times per simulation (thread-local, initialised from T, set to the simulation time when a ministep
  dissolves the tie), s = exp(-lambda (t - L)); static: s = exp(lambda T) for T < 0, else 0. Statistic `hist_stat()`: sum over the ties of
  the end network with T < 0 of exp(lambda T). The observed target comes from the plugin too (NETSTAT); there is no Mata implementation:
  the term is registered as a native-only term with the usual stub (`stat_saom_nat()` calls NETSTAT, `change_saom_nat()` stops with the
  "needs a newer plugin" message). Mata only builds T from the wave networks (`SaomRegHistory()` in unw_saom.do) and refuses an older plugin.
- **Postestimation** (`estat gof/simulate/mems/importance`) works; the single-call simulations now use each period's own memory matrix
  (`SaomGofSimNet()` synchronises the changing covariates to the period being simulated; before, every changing covariate was read at the
  last period there - fixed for all of them). `ml` and `nwsaom bayes` refuse a model with `history`.

### Design changes against the spec above

1. **`historystatic`: a tie present at the period start has value 0, not 1.** The spec leaves the frozen value of a tie that is present at
   the start open ("last_tied = period start" only matters once it dissolves). With 1, a tie that dissolves during the period is
   immediately attractive to re-create (value 1, while the observed memory of older ties is at most exp(-lambda/2)): with lambda = 1 the
   simulated periods churn, the rates run away and both RSiena (X(creation) with that matrix: "Unlikely to terminate this epoch" in
   conditional mode, thetaBound in unconditional mode) and nwsaom fail on s50. With 0 the static version is the RECENS "former friend"
   covariate (ego named alter at an earlier wave, not at the start), which is what it is meant to reproduce, and it is stable. At lambda 0
   the static and dynamic versions then differ exactly by the in-period history (ties dissolved during the period).
2. **Dynamic version with lambda > 0 is estimated unconditionally.** Conditional simulation runs at rate 1 until the observed distance is
   reached, so the period lasts about rho (5-10 on s50) time units, not 1: ages measured in that time are not in periods. nwsaom switches
   to unconditional estimation (with a note). lambda = 0 and `historystatic` do not need the time and keep the conditional default.
3. **Memory and missing data:** the earlier waves count a missing value as no tie (as specified); the start wave of a period uses the
   network the simulation starts from (missing values imputed as nwsaom does), so T = 0 exactly for the ties the simulation starts with.
4. **Two waves** (or no dyad with memory at any period start): stop with r(498), not identified.
5. **Refused** (first version): behavior(), groups(), ml, nwsaom bayes, symmetric / non-directed, two-mode, present()/joinat()/leaveat(),
   structural() and structural codes 10/11, settings, gmm(), history inside interact(). `nwsaom multinet/multiplex` have no such option.
   (Structural codes and groups() are supported since 2026-12-08, see the sections at the end.)

### Validation (s50, three waves; all numbers from the native plugin, the only simulation layer)

1. **Static = RSiena** (`dev/saom_history.R` with RSiena 1.6.14, the memory matrices built independently in R; `dev/saom_history.do`;
   n3 = 1000, seeds 1-3 each). Targets identical: density 238, history 14 (lambda 0) and 8.4914 (lambda 1); reciprocity 160 in RSiena =
   2 x 80 in nwsaom (RSiena counts each mutual dyad twice, same parameter). Estimates, mean of three seeds (RSiena / nwsaom), history SE
   about 0.42 (lambda 0) and 0.70 (lambda 1):

   | model | density | reciprocity | history | rate 1 | rate 2 |
   |---|---|---|---|---|---|
   | lambda 0, conditional | -2.420 / -2.424 | 2.815 / 2.819 | 2.343 / 2.323 | 5.87 / 5.91 | 4.33 / 4.33 |
   | lambda 1, conditional | -2.418 / -2.426 | 2.814 / 2.823 | 3.846 / 3.838 | 5.86 / 5.90 | 4.32 / 4.33 |
   | lambda 0, unconditional | -2.399 / -2.401 | 2.784 / 2.782 | 2.323 / 2.320 | 5.95 / 5.92 | 4.35 / 4.37 |
   | lambda 1, unconditional | -2.400 / -2.403 | 2.785 / 2.785 | 3.834 / 3.811 | 5.93 / 5.91 | 4.38 / 4.39 |

   Differences of the history means: 0.020 (0.05 SE), 0.008, 0.003 and 0.023 (0.03 SE); every other parameter within 0.1 SE.
2. (Mata twin = plugin: dropped; the observed statistic comes from the plugin's NETSTAT, there is no Mata twin.)
3. **Dynamic behaviour.** Fixed parameters (density -2.4, reciprocity 2.8, history 4, rate 6; period 2 of s50, 400 simulations, same
   random numbers): mean distance from the start 131.5 static (lambda 0), 107.0 dynamic (lambda 0): ties dissolved within the period are
   re-created; dynamic with lambda 50: 119.0, as the model without history (121.4); without history static = dynamic exactly. (a) and (b)
   hold. (c) lambda 0, conditional, seeds 1-3: dynamic history 2.393 / 2.435 / 2.378 against static 2.323 / 2.342 / 2.305 (difference
   0.08 = 0.2 SE); the dynamic rates are larger (9.0-9.3 and 5.9-6.0 against 5.9 and 4.3), the price of in-period re-creation.
   Dynamic with lambda 1: see "Age offset" below (converges since the offset).
4. `cscripts/test_nwsaom_history.do` (quick list; also the converged dynamic lambda-1 fit): targets, static estimates against the RSiena references, the fixed-parameter checks,
   the lambda-0 static/dynamic comparison, postestimation, the refusals.

### Open

- Several networks (multinet/multiplex), behavior(), ml / bayes, non-directed and two-mode networks, composition change, groups() together
  with structural codes (P5, not implemented in nwsaom at all). (groups() and structural codes each: done 2026-12-08, below.)
- Profiling lambda (a grid search command).

### Age offset for in-period dissolutions (2026-12-07, approved)

Without it, the dynamic version with lambda 1 did not converge on s50 (unconditional, seeds 1-3: history about 5.6, rates 52-74 and
29-38, convergence ratio 0.5-1.5): the observed re-formations are of ties whose memory is at most exp(-0.5) = 0.61, so the parameter
grew, and a tie that had just dissolved (value 1) was re-created almost at once, which inflated the rates. Now a tie dissolved in the
period starts at age 0.5, as an observed ending does, so the memory never exceeds exp(-lambda/2) and observed and simulated endings are
treated alike (no user option). At lambda 0 nothing changes (s = 1 either way): every lambda-0 fit and every static fit of the table
above is identical to the digit after the change. Dynamic, lambda 1, unconditional, s50, seeds 1-3 (native plugin):

| seed | density | reciprocity | history (SE) | rate 1 | rate 2 | max. convergence ratio |
|---|---|---|---|---|---|---|
| 1 | -2.557 | 2.446 | 5.983 (1.04) | 11.81 | 7.07 | 0.068 |
| 2 | -2.572 | 2.459 | 5.998 (1.03) | 11.98 | 7.21 | 0.147 |
| 3 | -2.570 | 2.448 | 6.048 (1.06) | 12.12 | 7.20 | 0.102 |

All three converge. The history parameter (6.0) is larger than the static one (3.8) and the rates are about twice the static ones
(5.9 and 4.4): in-period re-creation of recently dissolved ties still takes part of the change. Fixed-parameter check: with lambda 50
the dynamic distance now equals the model without history exactly (121.44; the memory is at most exp(-25)).

## The memory network M (2026-12-07, protocol 412)

The plugin keeps one weighted memory network per simulated period, M_ij = exp(-lambda * age_ij) if i->j existed before and is absent
now, else 0 (age in periods; an in-period dissolution starts at age 0.5). It is initialised at the period start from T and updated when a
ministep dissolves a tie; every history effect reads it (`hmem_val()` in native/saom_sim.c), and all of them share lambda
(`historydecay()`, carried on the diagonal of T) and the `historystatic` switch (frozen at the period start). `history` is the creation
effect of M on the dyad itself. Refactor check: all 21 s50 fits of `dev/saom_history.do` (static and dynamic, lambda 0 and 1, conditional
and unconditional, seeds 1-3) and the fixed-parameter simulations of the cscript are identical to the digit before and after.

## historygwesp(#alpha) (2026-12-07, protocol 412, codes 762 dynamic / 763 static)

"My ex's friends": a creation effect for ego i and an absent alter j, s_ij = exp(alpha) (1 - (1 - exp(-alpha))^w_ij) with
w_ij = sum_h M_ih x_hj: the 2-paths whose first leg i -> h is in the memory network (a former tie of i, absent now, weight M_ih) and whose
second leg h -> j is a current tie, discounted as `gwesp()` (the package's convention: exp(alpha) (1 - (1 - exp(-alpha))^w), here for a real
weight w; alpha > 0). It reads the same memory network as `history` (lambda, `historystatic`, the age offset of in-period dissolutions,
requirements and refusals are shared) and can be used with or without `history`. The target is the creation statistic with the
period-start memory and the end network's x_hj. Not added (optional in the request): separate WXX / XWX / XXW effects with M as W.

Validation (s50 three waves, native plugin; `dev/saom_historygwesp.R`, `dev/saom_historygwesp.do`, `cscripts/test_nwsaom_history.do`):

(a) Static with alpha 20 (linear weight up to O(w^2 exp(-20))) against RSiena 1.6.14 WXX(creation) of the start-of-period memory matrix
(varDyadCovar, centered = FALSE; RSiena's WXX is sum_h w_ih x_hj, the same direction): targets identical, 13 (lambda 0) and 7.8849
(lambda 1). Estimates, conditional, n3 = 1000, seeds 1-3:

| | RSiena WXX | nwsaom historygwesp(20) historystatic |
|---|---|---|
| lambda 0 | 1.780, 1.838, 1.808 (SE 0.43-0.48) | 1.775, 1.776, 1.784 (SE 0.42-0.46) |
| lambda 1 | 2.918, 2.970, 2.981 (SE 0.72-0.76) | 2.925, 2.948, 2.958 (SE 0.74-0.75) |

Density, reciprocity and rates agree too (RSiena -2.44 / 2.89 / 5.9 / 4.5, nwsaom -2.44 / 2.89 / 5.9 / 4.5). Mean differences 0.031 (0.07 SE)
and 0.012 (0.02 SE).

(b) Toy panel (six actors, three waves): 1->2 and 1->3 end after wave 1 (memory exp(-lambda/2) each at the start of period 2), 2->4 and
3->4 are present; in period 2, 1->4 is created (two memory 2-paths, w = 2 exp(-lambda/2)), 5->2 (only the wrong direction 5 -x-> 1 -M-> 2)
and 4->6 (none). For lambda 0 and 1, alpha 0.5 and 2, the target and the change statistic of 1->4 in the end network both equal the hand
value exactly (1.393469, 1.864665, 1.116920, 1.194911), which also confirms the direction.

(c) Dynamic. Fixed parameters (density -2.4, reciprocity 2.8, historygwesp(2) 3, rate 6; period 2, 400 simulations, same random numbers):
mean distance 127.5 static, 144.6 dynamic (a tie i->h dissolved in the period makes ties to h's out-neighbours attractive, so the dynamic
version changes more ties; with `history` it is the reverse), 121.44 with lambda 50 = the model without the effect exactly, static =
dynamic without the effect. Fits (alpha 2, seeds 1-3, all converged, max. convergence ratio 0.06-0.20): static lambda 0 1.818 / 1.804 /
1.858; dynamic lambda 0 (conditional) 1.839 / 1.860 / 1.872 (SE 0.43-0.49); static lambda 1 2.884 / 2.913 / 2.928; dynamic lambda 1
(unconditional) 4.93 / 5.02 / 4.95 (SE 1.6-2.0), rates 6.2 / 4.8 against 5.9 / 4.5 static. history and historygwesp(2) together (static,
lambda 0, seed 1): history 2.09 (SE 0.43), historygwesp 1.56 (SE 0.51), converged.

Bug found and fixed on the way: SaomRegHistory() first reused one SaomTermData variable for both terms, but addterm() keeps a pointer to
its argument, so with both effects the history term read historygwesp's settings (its target was 12.73 instead of 14). Separate
variables now; the single-effect results above were not affected.

## Duration weight and simulation weight (2026-12-07, protocol 413): historybuild(#tau), historysimweight(#w)

Memory of an ended tie: s = B(d) exp(-lambda age) (for `historysimweight()` see the mixture section below), B(d) = 1 - exp(-d / tau) (B = 1 for
tau = 0, the default), d = duration of the tie's last episode in periods, w = `historysimweight()` (default 1). The memory network M,
`history` and `historygwesp()` all use this s.

- Observed episodes: the run of consecutive waves k..L at which the tie was observed (a missing value breaks a run; a run touching
  wave 1 is treated the same way); midpoint convention, began k - 0.5, ended L + 0.5, so d = L - k + 1.
- Simulated episodes: d = dissolution time - creation time (the plugin keeps the creation time per dyad). A tie present at the period
  start continues its observed duration: it began r = m - k + 0.5 periods before the start (a tie imputed at a missing value: r = 0.5).
- `historystatic` uses the observed d only (and w does not enter).
- `historysimweight()` is a fixed setting for sensitivity analysis, not estimated: the target statistic is computed with the observed
  (period-start) memory only, so w would enter the moment equations only through the simulated trajectories and be weakly identified.
- Encoding: the period-start matrix T now carries the duration and the running duration of present ties (T = -(age + 4096 d) for a
  former tie, 1 + r for a present one, 0 never; lambda, tau, w on T_11, T_22, T_33), so the history effects need plugin 413.

Validation (s50 and toy panels; native plugin):

1. tau = 0 and w = 1 reproduce the previous results to the digit: all 21 fits of `dev/saom_history.do`, all 6 of
   `dev/saom_historygwesp.do` and the cscript's fixed-parameter simulations are identical before and after.
2. (Superseded by the mixture definition below; with the first definition, in-period memory x w, w = 0 was close to but not equal to
   the static version: 127.6 against 131.5 at fixed parameters, 6.37 against 3.84 at lambda 1.)
3. Toy panel by hand (six actors, four waves; 1->2 at waves 1-2, 1->3 at 2, 1->4 at 1, 5->6 at 1 and 3; all come back later): target
   (B(2) + 2 B(1)) exp(-lambda/2) + B(1) exp(-3 lambda/2), equal to the plugin's to 1e-12 for lambda 0 and 1, tau 0.5 and 2, static and
   dynamic (3.575679, 1.812529, 1.837246, 0.948498).
4. Short in-period ties leave little memory as tau grows. Fixed parameters as in 2, distance static / dynamic (w = 1) and their gap
   (the in-period re-creation): tau 0: 131.5 / 107.0 (24.5); tau 0.5: 130.3 / 105.5 (24.8); tau 2: 122.8 / 110.2 (12.7); tau 10: 121.6 /
   118.5 (3.0). (With tau 0.5 the gap does not shrink yet: the ties that end in the period are mostly ones present at the start, which
   keep their observed durations of one wave or more.) Lambda 1: gaps 14.8, 12.9, 6.1, 1.3.
5. Dynamic, lambda 1, unconditional, seeds 1-3: converges with tau 0.5 (history 7.016 / 7.048 / 7.118, SE 1.2-1.3, rates 10.2 / 6.9,
   max. convergence ratio 0.05-0.12) and with tau 2 (15.53 / 15.59 / 15.76, SE 3.3-4.0, rates 9.6 / 7.7, ratio 0.10-0.21; the target is
   small, 3.34, so the parameter is large and imprecise). Static lambda 1, tau 2: 9.756 / 9.783 / 9.728 (SE 1.7-1.8). Dynamic lambda 0,
   tau 2 (conditional): 5.99 / 6.05 / 6.09, rates 17.0-17.4 / 11.5-11.7.

### historysimweight as a mixture (2026-12-07, approved, protocol 414)

The first definition (memory of in-period endings x w, observed memory unchanged) did not make w = 0 the static version: the observed
memory keeps ageing within the period in the dynamic version, and a former tie that comes back and ends again loses its observed memory.
Now the dynamic memory is

    s = w * s_live + (1 - w) * s_static,

s_live the live memory (updated within the period, ageing, age offset 0.5), s_static the period-start memory frozen for the period with
exactly the `historystatic` convention (a tie present at the start: 0); `historybuild(tau)` applies to both; `historygwesp` reads the same
mixed M. With w = 0 no time is needed, so the dynamic version with lambda > 0 is then estimated conditionally like the static one. The
encoding of T is unchanged; the protocol is bumped (414) because the meaning of w changed, and older plugins are refused.

Validation (s50, native plugin):

1. w = 1 reproduces every dynamic result to the digit: all 21 fits of `dev/saom_history.do`, all 6 of `dev/saom_historygwesp.do`, every
   w = 1 fixed-parameter simulation and fit of the phase-4 run (tau 0, 0.5, 2, 10; lambda 0 and 1).
2. w = 0 reproduces `historystatic` to the digit: fixed-parameter simulations (distance / statistic) 131.458 / 33.920 at lambda 0 and
   126.022 / 10.328 at lambda 1, and identical for tau 0.5, 2 and 10; targets 14 and 8.4914; fits (seeds 1-3, conditional) lambda 0
   2.3231 / 2.3423 / 2.3046 and lambda 1 3.8372 / 3.8524 / 3.8248, identical to the static fits in every digit printed (density,
   reciprocity, rates, SE, convergence ratio). Both equalities are assertions in `cscripts/test_nwsaom_history.do` (reldif < 1e-12 for
   the simulations, < 1e-10 for the estimates).
3. w = 0.5, lambda 1 (unconditional), seeds 1-3: history 4.721 / 4.654 / 4.682 (SE 0.84-0.90), density -2.41, reciprocity 2.65, rates
   6.7-6.8 / 4.7-4.8, max. convergence ratio 0.10-0.12: converged, between the static (3.84) and the dynamic (6.0) estimates.

## History with structural codes 10/11 (2026-12-08)

For the FIS school data (grade-level networks, pairs in different classrooms in a wave coded 10, classrooms changing across waves). No
plugin change: the gate in `_nwsaom_history.ado` is lifted; `structural(matname)` (converted to codes) works too.

Design.

- **Memory from observed ties.** After `SaomStructFix()` the Mata wave graphs `__nwsaom_last_G<w>` carry the values: a structural one
  (11) is a tie, a structural zero (10) is not. `SaomRegHistory()` builds T from these graphs unchanged, so a dyad coded 11 at a wave counts
  as tied (it starts or continues an episode), a dyad coded 10 as not tied (a tie observed earlier and coded 10 now is a former tie with
  memory: "former friend now in another classroom"). The memory of a dyad fixed in a period is still part of the memory network M (it
  enters `historygwesp()` through 2-paths i -M-> h -x-> j), but the dyad itself is never an alternative.
- **Targets (RSiena's rule).** The observed statistic of period p is computed on T_p = x_{p+1} with the dyads structural at the START of the
  period (S_p) set to their start value (RSiena's replaceNetwork(x_{p+1}, S_p); `SaomStructTargets()`, unchanged). Hence: a dyad fixed at
  the start and free at the end with an observed tie at the end is not counted (its value is the start value); a dyad free at the start and
  structural at the end keeps its end (data) value, counted if it is 1 and was absent at the start; the plugin sets these end-structural
  dyads to their end value before the simulated statistics (the same rule), and dyads fixed in the period keep their start value in the
  simulation, so both statistics treat fixed dyads alike. `hist_stat()` decides "absent at the start" from T (T > 0: present), i.e. from the
  start wave graph, which carries the structural values.
- RSiena's behaviour was checked rather than assumed: the reference builds the memory matrices independently in R from the coded arrays
  (10 -> 0, 11 -> 1) and passes the same coded arrays to `sienaDependent`; the targets agree exactly, including the boundary cases present
  in the data (period 2 of the test data: 7 re-formations of free dyads, 1 dyad free at the start and 11 at the end (counted), 1 dyad 10 at
  the start with an observed tie at the end (not counted), 2 dyads free at the start and 10 at the end (not counted), 13 dyads with memory
  that are fixed at the start).

Data (`dev/saom_history_codes.R data`, files `dev/saom_history_codes_w1..3.csv`): s50, classrooms 1-25 / 26-50 at wave 1; 20-25 move to
class 2 and 26-28 to class 1 at wave 2; 20-22 move back and 45-50 move to class 1 at wave 3; cross-class dyads 10 (1250 / 1232 / 1178),
six within-class ties per wave coded 11.

Validation (`dev/saom_history_codes.R` RSiena 1.6.14, `dev/saom_history_codes.do`; outdegree, reciprocity, history historystatic; n3 = 1000,
seeds 1-3, means; RSiena / nwsaom). Targets identical: density 137, reciprocity 106 in RSiena = 2 x 53, history 8 (lambda 0) and 4.8522
(lambda 1).

| model | density | reciprocity | history (SE) | rate 1 | rate 2 |
|---|---|---|---|---|---|
| lambda 0, conditional | -3.431 / -3.435 | 4.140 / 4.158 | 3.041 / 3.049 (0.95 / 0.93) | 2.72 / 2.72 | 1.53 / 1.54 |
| lambda 1, conditional | -3.450 / -3.444 | 4.178 / 4.168 | 5.064 / 5.040 (1.60 / 1.47) | 2.73 / 2.72 | 1.55 / 1.56 |
| lambda 0, unconditional | -3.202 / -3.219 | 3.939 / 3.953 | 2.440 / 2.455 (0.82 / 0.83) | 4.30 / 4.26 | 2.26 / 2.29 |
| lambda 1, unconditional | -3.204 / -3.208 | 3.944 / 3.935 | 4.068 / 4.069 (1.34 / 1.36) | 4.30 / 4.28 | 2.27 / 2.27 |

History differences 0.01-0.02 SE; all other parameters within 0.05 SE.

Fixed-parameter simulations (period 2, theta (-3.4, 4.1, 4), rate 2, 400 simulations, same random numbers, through the postestimation
path `SaomGofSimNet()` with the period's structural sets): no simulated network changes a dyad fixed in the period or misses an end
override (0 violations in every run); distance static 53.55, dynamic 47.35 (in-period re-creation), dynamic with lambda 50 49.7675 =
the model without history exactly; w = 0 = static exactly at lambda 0 and 1 (53.5475, 51.4025).

Dynamic fits (seeds 1-3, all converged, max. convergence ratio <= 0.15): lambda 0 conditional history 3.07 / 3.00 / 3.02 (SE 0.9; static
3.05), rates 3.8 / 1.8 (static 2.7 / 1.5); lambda 1 unconditional 6.65 / 6.45 / 6.40 (SE 1.9-2.5; static 4.07 unconditional), rates 8.0-8.7
/ 3.0-3.2 (rate 1 SE up to 8: imprecise). A very large lambda is not identified as a fit (lambda 50: the target is about exp(-25), the
estimate runs to thetaBound), but the fixed-parameter check above shows the dynamic model becomes the model without history.

Postestimation: `estat simulate, nsim() generate(stub)` (generated networks respect the fixed dyads: checked in the cscript), `estat gof`,
`nwsaom refit` run with codes + history.

## History with groups() (2026-12-08)

`groups()` glues the groups into one chain of virtual waves (`SaomGroupsWave()`); at virtual wave k the block of group h holds its wave
c_h(k) = min(max(k - s_h, 1), nW_h), so a group's block is held at its first wave before its periods and at its last wave after them.

Design (`SaomRegHistory()`): period pd belongs to group h = `SaomGroupsPeriodGroup()[pd]`. The run/last-tie bookkeeping (Lw, Kw) of the
block of h is reset at the group's first period (`SaomGroupsPeriodIdx()[pd] == 1`), so each group's memory comes from its own waves only:
no memory or duration crosses the joins of the chain, the waves at which the block is held at its first wave do not count as observed
episodes, and the first period of every group starts without memory. T of period pd carries memory only inside the block of h; every other
cell is encoded as present (1.5) or never tied (0): the other actors are inactive and their ties unchanged, so they add nothing to the
statistic. The virtual waves are consecutive within a group, so ages and durations in virtual-wave units are those of the group's waves.
Postestimation per group (`SaomModelSubsetBegin()`): the history terms' T is cut down to the group's actors and periods (the settings
lambda, tau, w re-set on the diagonal); other changing covariates still refuse estat after groups, as before. groups() with structural
codes (P5) stays refused by `_nwsaom_structural` ("not yet supported together with: groups()").

Validation (s50 in three groups of 15, 20, 15 actors, ties between groups removed: `dev/saom_groups_w*.csv`, as `dev/saom_rsiena_groups.R`):

1. **Memory per group = separate fits.** For `historystatic`, `historystatic historydecay(1) historybuild(1)` and `historydecay(1)
   historybuild(0.5) historysimweight(0.5)`: the grouped target equals the sum of the targets of separate fits of the three groups
   (9, 3.450604, 4.720011) and the per-group period-start matrices (estat subset) equal the separate fits' matrices exactly (max |diff| 0;
   the historybuild case would differ if the waves at which a block is held at its first wave counted as an episode). With gwaves(2: 2 3)
   group 2 has one period and no memory (target 9 - 2).
2. **Static = RSiena** (`dev/saom_history_groups.R`: `sienaGroupCreate()` of one sienaData per group with its own varDyadCovar memory,
   allowOnly = FALSE; `dev/saom_history_groups.do`, noallowonly; n3 = 1000, seeds 1-3, means; RSiena / nwsaom). Targets identical: history
   9 (lambda 0) and 5.4588 (lambda 1).

   | model | density | reciprocity | history (SE) | rates (6, RSiena / nwsaom) |
   |---|---|---|---|---|
   | lambda 0, conditional | -2.926 / -2.929 | 3.508 / 3.516 | 2.572 / 2.564 (0.62) | 3.41/3.40 1.47/1.47 5.60/5.68 2.17/2.19 1.03/1.04 1.77/1.80 |
   | lambda 1, conditional | -2.940 / -2.921 | 3.526 / 3.497 | 4.257 / 4.218 (1.03) | 3.38/3.37 1.47/1.49 5.65/5.62 2.17/2.18 1.04/1.03 1.75/1.75 |
   | lambda 0, unconditional | -2.793 / -2.782 | 3.309 / 3.295 | 2.515 / 2.540 (0.64) | 3.48/3.50 1.51/1.48 5.81/5.80 2.23/2.23 1.06/1.05 1.80/1.79 |
   | lambda 1, unconditional | -2.792 / -2.781 | 3.306 / 3.293 | 4.162 / 4.188 (1.05) | 3.45/3.49 1.53/1.48 5.82/5.78 2.22/2.23 1.07/1.05 1.79/1.79 |

   History differences 0.01-0.04 SE.
3. **Dynamic.** lambda 0 conditional (seeds 1-3) converges: history 2.67 / 2.68 / 2.65 (SE 0.7), rates larger than static (5.2 / 1.7 /
   10.0 / 2.7 / 1.2 / 2.2). lambda 1 unconditional is unstable on these small groups (history 7.4-8.7, rates up to 20-60, max. ratio
   0.14-0.35); separate ungrouped fits of the same groups behave the same way (group 1 not converged, group 3 diverges even static), so this
   is the data (15-20 actors, targets 2-4 per group), not the grouping.
4. `estat simulate` (also `generate()`) and `estat gof` after a grouped fit with history run per group with the group's own memory.
