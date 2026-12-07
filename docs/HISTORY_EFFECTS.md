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

- groups(), several networks (multinet/multiplex), behavior(), ml / bayes, non-directed and two-mode networks, composition change.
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
