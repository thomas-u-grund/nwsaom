{smcl}
{* *! version 1.16.1  20dec2026 author: Thomas Grund}{...}


{title:Title}

{p2colset 9 25 26 2}{...}
{p2col :nwsaom postestimation {hline 2}}Postestimation tools for {cmd:nwsaom}{p_end}
{p2colreset}{...}


{title:Dialog box}

{pstd}
{cmd:db nwsaom_estat} sets the options of {cmd:estat gof}, {cmd:mems}, {cmd:score}, {cmd:timetest}, {cmd:importance} and {cmd:simulate} and runs the one you choose.


{title:Description}

{pstd}
The following postestimation command is available after {helpb nwsaom}:

{p2colset 9 29 30 2}{...}
{p2col: {cmd:estat gof}}RSiena-style goodness-of-fit test and violin plot{p_end}
{p2col: {cmd:estat mems}}Micro Effects on Macro Structure (Duxbury) mediation-style sensitivity analysis{p_end}
{p2col: {cmd:estat simulate}}Simulate the fitted model (or the model at chosen coefficients) forward from the observed waves{p_end}
{p2col: {cmd:estat score}}Score-type test of the effects held fixed with {opt fix()}{p_end}
{p2col: {cmd:estat timetest}}Test of time heterogeneity of the effects (RSiena's {cmd:sienaTimeTest}){p_end}
{p2col: {cmd:estat importance}}Relative importance of the effects (RSiena's {cmd:sienaRI}){p_end}
{p2col: {cmd:estat convergence}}Convergence t-ratios of the estimation, with a plot{p_end}
{p2colreset}{...}

{pstd}
All but {cmd:estat convergence} stop with an error after a fit with time-varying covariates ({opt tvcov()}); all stop after a fit with a behavior together with
{opt ratecov()}, {opt behratecov()} or {opt behrate()}. After a fit with several behaviors in {opt behavior()} all but {cmd:estat mems}
are available (together with {opt groups()} only {cmd:estat convergence} is: the others stop with r(198)); they need the native plugin. After {cmd:nwsaom multinet} {cmd:estat score},
{cmd:estat timetest}, {cmd:estat gof} and {cmd:estat simulate} (with or without a behavior, and also when one of the two networks is two-mode) and (two one-mode networks, with or without a
behavior) {cmd:estat importance} are available ({cmd:estat mems} and {cmd:estat convergence} are not: r(198)), {cmd:estat gof} with {opt stats()} {bf:outdegree},
{bf:indegree} and {bf:geodesic} of both networks (not {bf:geodesic} of a two-mode network) and, with
a behavior, {bf:behavior}; after a fit of the settings model ({opt settings}) {cmd:estat gof}, {cmd:estat simulate} and {cmd:estat importance} are available (the importance is that of the ordinary
choice of an actor over all alters with the fitted coefficients, as RSiena's {cmd:sienaRI} computes it for such a fit; the rates do not enter); after {cmd:nwsaom continuous} {cmd:estat gof} (network
statistics) and {cmd:estat simulate}; after a fit with
{opt groups()} all but {cmd:estat mems}; after {cmd:nwsaom multiplex} none (fit the model with {cmd:nwsaom multinet}).
They also stop when the estimates in memory are not those of the last {cmd:nwsaom} fit (after {cmd:estimates restore} of an earlier fit, or after a later
{cmd:nwsaom} call that stopped with an error once it had begun to set up its model): the model they simulate is kept in memory for the last fit only; rerun the fit
({cmd:nwsaom refit} reruns it starting from the estimates).{p_end}


{title:estat gof}

{p 8 17 2}
{cmd:estat gof} [{cmd:,} {opt nsim(int)} {opt seed(int)} {opt stats(namelist)} {opt auxiliary(program)} {opt maxdeg(int)} {opt maxdist(int)} {opt twotailed} {opt name(string)} {opt join(off)}
{opt sav:ing(filename)} {opt exp:ort(filename [, options])} {it:graph_options}]

{synoptset 20 tabbed}{...}
{synopthdr}
{synoptline}
{synopt:{opt nsim(int)}}Number of fresh post-fit simulated replicates forming the reference distribution; default 50, minimum 5{p_end}
{synopt:{opt seed(int)}}Set the random-number seed before simulating{p_end}
{synopt:{opt stats(namelist)}}Auxiliary statistics to test, any of {bf:outdegree}, {bf:indegree}, {bf:geodesic}, {bf:triad}, {bf:behavior}; default
the three network distribution statistics, plus {bf:behavior} automatically whenever the fit in memory used {opt behavior()} ({bf:behavior} itself
requires a co-evolution fit; {bf:triad} is never added by default, request it explicitly){p_end}
{synopt:{opt auxiliary(program)}}Your own auxiliary statistic (RSiena's {cmd:sienaGOF(auxiliaryFunction = )}): the name of an {cmd:rclass} program that gets the name of a network and returns the
statistic as a row vector in {cmd:r(stat)}. It is called for the observed and for every simulated network of each period, enters the test as {bf:auxiliary} (also listed in {opt stats()}), and is
returned as {cmd:r(p_auxiliary)} and {cmd:r(mhd_auxiliary)}{p_end}
{synopt:{opt maxdeg(int)}}Highest EXACT out-/in-degree category before the ("maxdeg+") overflow bin; default 15{p_end}
{synopt:{opt maxdist(int)}}Highest EXACT geodesic-distance category before the ("NR", not reached) overflow bin; default 6{p_end}
{synopt:{opt twotailed}}Report a two-tailed p-value instead of the one-tailed default (RSiena's own {cmd:twoTailed=FALSE} default: reject for a SMALL p only, i.e. the observed network is an outlier
relative to what the fitted model simulates){p_end}
{synopt:{opt name(string)}}Stub for the violin-plot graph names; default {cmd:gof} (graphs are named {it:name}{cmd:_outdegree},
{it:name}{cmd:_indegree}, {it:name}{cmd:_geodesic}, {it:name}{cmd:_triad}, and {it:name}{cmd:_behavior} for a co-evolution fit's fourth statistic;
with {opt join(off)} each period gets its own graph instead, e.g. {it:name}{cmd:_outdegree_p1}/{it:name}{cmd:_outdegree_p2}){p_end}
{synopt:{opt join(off)}}Run a SEPARATE Mahalanobis test (and violin) per wave-period instead of the default pooled/summed one - real RSiena's own {cmd:join=FALSE} (non-default); omit for the default
pooled behavior ({cmd:join=TRUE}){p_end}
{synopt:{opt saving(filename)}}Save every violin graph as a {cmd:.gph} file; with several graphs, and always after {opt groups()}, the graph name is put before the extension (e.g. {cmd:gof.gph} gives
{cmd:gof_gof_outdegree.gph}){p_end}
{synopt:{opt export(filename [, options])}}Export every violin graph with {help graph export} (the extension of the file name sets the format; same naming as {opt saving()}); {opt saving()},
{opt export()} and graph options need nwcommands 3.29.0 or later{p_end}
{synopt:{it:graph_options}}Any {help twoway_options}, for example {cmd:title()} or {cmd:scheme()}; they are passed to every violin graph{p_end}
{synoptline}

{pstd}
{cmd:estat gof} reports real RSiena's own goodness-of-fit methodology ({cmd:sienaGOF()}/
{cmd:plot.sienaGOF()}, Lospinoso & Snijders 2019) - a fundamentally different, more rigorous
construction than a simple descriptive comparison. For each requested auxiliary statistic (a
user-chosen SUMMARY of the network, not a raw model term - the out-degree distribution, in-degree
distribution, and geodesic-distance distribution, the same trio real RSiena itself uses by
default), {opt nsim()} fresh post-fit replicates are simulated at the fitted coefficients, and a
Mahalanobis-distance hypothesis test compares the observed wave's own auxiliary-statistic vector
against that simulated reference distribution. A small p-value (below 0.05, RSiena's own
convention) is evidence AGAINST the fitted model on that statistic; rough agreement is evidence
for it, not proof.

{pstd}
{bf:The test itself} is a direct, line-by-line port of real RSiena's own {cmd:applyTest()}
closure inside {cmd:sienaGOF()} (verified against the installed package's own R source, not
re-derived from a description): the simulated replicates' own covariance matrix is inverted via a
Moore-Penrose pseudoinverse ({bf:required}, not merely convenient - a distribution's own category
proportions are collinear by construction, e.g. they sum to 1, so the plain covariance matrix is
rank-deficient), each replicate's own Mahalanobis distance from the simulated mean is computed,
and the reported p-value is the empirical proportion of simulated distances at or beyond the
observed vector's own distance - a permutation-style p-value, not a chi-square/normal-theory one.
A p-value printed as 0.000 means that none of the simulated distances reached the observed one; with {it:B} simulations read it as p < 1/({it:B}+1).

{pstd}
{bf:Simulation source differs from real RSiena, disclosed.} Real RSiena's own {cmd:iterations}
reuses networks already simulated and stored during the fit itself. {cmd:nwsaom} has no such
storage, so {cmd:estat gof} runs {opt nsim()} FRESH simulations instead, restarting from
each period's own observed starting wave exactly as {cmd:nwsaom}'s own estimation does - this does
not change the statistical construction (the Mahalanobis test is agnostic to how its reference
draws were generated, only that they are genuine, independent draws at the fitted parameters).

{pstd}
{bf:Pooling across periods.} With three or more waves, each auxiliary statistic's own vector is by
default POOLED (summed) across every period before a single test is run - real RSiena's own
{cmd:join=TRUE} default, matching {cmd:nwsaom}'s own established summation-pooling convention for
the rate/eval parameters themselves. {opt join(off)} switches to real RSiena's own non-default
{cmd:join=FALSE}: a completely SEPARATE test (and violin) per wave-period, replacing the pooled
report entirely for that call rather than adding to it.

{pstd}
{bf:Your own statistic.} Example: {cmd:program ntiesaux, rclass} / {cmd:args nm} / {cmd:quietly nwtomata `nm', mat(A)} / {cmd:mata: st_matrix("v", sum(A))} / {cmd:return matrix stat = v} / {cmd:end},
then {cmd:estat gof, auxiliary(ntiesaux)}. Not available after several behaviors or groups.
{p_end}

{bf:Triad census.} {opt stats(triad)} adds the full 16-category MAN triad census (real RSiena's
own {cmd:TriadCensus()}), reusing {helpb nwtriads}'s own census machinery on a temporary network
built from each simulated/observed wave. Unlike the three distribution statistics above, the triad
census reports RAW counts, not proportions - verified directly against real RSiena's own R source,
matching it exactly (not merely "similar in spirit"). All 16 categories are always reported. After a non-directed fit ({opt symmetric} or undirected
waves) every dyad is mutual or null, so only the categories without asymmetric dyads can be non-zero.

{pstd}
{bf:Limits.} after a two-mode (bipartite) fit {cmd:estat gof} gives the {bf:outdegree} (events per actor) and {bf:indegree} (actors per event) distributions only, and, after {cmd:nwsaom multinet}
with a two-mode member, the two-mode network has the same two statistics (no {bf:geodesic}: its row of the table is marked n/a and no {cmd:r(p_net}{it:#}{cmd:_geodesic)} is returned; a triad census is
not offered after {cmd:nwsaom multinet}) and the one-mode network is judged on its actors. After a two-mode fit of a single network {cmd:estat mems} is not available. After {cmd:nwsaom multinet} with a behavior {opt stats()} also takes
{bf:behavior}, the distribution of the behavior at the end of the periods (RSiena's {cmd:BehaviorDistribution}); it
is in the default list, and {cmd:r(p_behavior)} and {cmd:r(mhd_behavior)} are returned beside {cmd:r(p_net1_}{it:stat}{cmd:)} and {cmd:r(p_net2_}{it:stat}{cmd:)}. After the settings model the
simulations use the universal and primary setting rates of every period ({cmd:e(rates)}) and all statistics of {opt stats()} are available. After {cmd:nwsaom continuous} the statistics are
{bf:outdegree}, {bf:indegree} and {bf:geodesic} of the network (RSiena has no goodness-of-fit statistic for a continuous behavior); the results are {cmd:r(p_}{it:stat}{cmd:)} and
{cmd:r(mhd_}{it:stat}{cmd:)}. Not available: {bf:geodesic} and {bf:triad} after a two-mode fit. It works after directed and non-directed one-mode fits with the native-only effects.

{pstd}
{bf:Co-evolution fits} (a {opt behavior()} model) add a fourth default auxiliary statistic,
{bf:behavior} (real RSiena's own {cmd:BehaviorDistribution()}), and simulate network and behavior
JOINTLY for every replicate regardless of which {opt stats()} were actually requested - the fitted
coefficients were estimated jointly, so a network-only simulation would not be faithful to the
fitted model even when only network statistics are being checked. After a fit with several behaviors
{bf:behavior} stands for one statistic per behavior, {bf:behavior_}{it:name} (RSiena's {cmd:sienaGOF()} with
{cmd:BehaviorDistribution} and {cmd:varName}), with the results {cmd:r(p_behavior_}{it:name}{cmd:)} and
{cmd:r(mhd_behavior_}{it:name}{cmd:)} and the plots {cmd:gof_behavior_}{it:name}. GOF simulates the fitted model -
endowment/creation, {opt structural()}, {opt ratecov()}, {opt present()} and non-directed model
types included - in the native plugin when it covers the model (co-evolution too).

{pstd}
{bf:The plot.} Each statistic's own result is additionally rendered as a violin plot: a
kernel-density shape per category (Stata has no native violin geom - this is the standard
{cmd:kdensity}+{cmd:twoway rarea, horizontal} technique), a thin embedded box (interquartile
range), dashed 2.5th/97.5th-percentile envelope lines, and the observed value overlaid as a
red connected line - reproducing real RSiena's own {cmd:plot.sienaGOF()} panel layout (violin +
{cmd:panel.bwplot(box.ratio=0.1)} + dashed percentile lines + red observed overlay) as closely as
Stata's own graphics primitives allow, with the test's own p-value shown as the plot's x-axis
title, matching RSiena's own {cmd:xlabel = paste("p:", round(x$p,3))} convention exactly.


{title:estat mems}

{p 8 17 2}
{cmd:estat mems, } {opt effect(string)} {opt macro(string)} [{opt nsim(int)} {opt seed(int)} {opt interval(numlist)} {opt nodots}]

{synoptset 20 tabbed}{...}
{synopthdr}
{synoptline}
{synopt:{opt effect(string)}}Which fitted coefficient is the "micro process" under test - must be one of this fit's own {cmd:e(b)} column names{p_end}
{synopt:{opt macro(string)}}Name of a Stata program computing ONE macro-level network summary - takes a single argument (a network name) and must
{cmd:return scalar stat} - your own choice of statistic (density, centralization, segregation, ...), matching real {cmd:netmediate}'s own
user-supplied {cmd:macro_function}{p_end}
{synopt:{opt nsim(int)}}Number of Monte Carlo theta draws; default 500 (matching real {cmd:netmediate}'s own default), minimum 20{p_end}
{synopt:{opt seed(int)}}Set the random-number seed before simulating{p_end}
{synopt:{opt interval(numlist)}}Multipliers applied to {opt effect()}'s own coefficient, sorted into ascending order;
default {bf:0 1} (real {cmd:netmediate}'s own default: "as if the effect did not operate at all" vs
"at its actual fitted strength"){p_end}
{synopt:{opt nodots}}Suppress the per-interval progress dots{p_end}
{synoptline}

{pstd}
{cmd:estat mems} is a direct port of Scott Duxbury's real {cmd:netmediate} R package
({cmd:MEMS()}/{cmd:netmediate:::MEMS_saom()}, fetched and read directly from the installed
package's own source, not guessed) - "Micro Effects on Macro Structure", a mediation-style
sensitivity analysis asking how much a chosen MICRO-level effect (one of this model's own
coefficients) changes a MACRO-level network summary the user supplies. {cmd:MEMS()} is real
{cmd:netmediate}'s own SAOM-specific function - the package's separate {cmd:AMME()} function
targets cross-sectional (ERGM-style) models instead and is NOT what this command implements.

{pstd}
The real algorithm: draw {opt nsim()} coefficient vectors from an "empirical" multivariate normal
with mean {cmd:e(b)} and covariance {cmd:e(V)} - confirmed from {cmd:MASS::mvrnorm}'s own real
source that {cmd:empirical=TRUE} is an EXACT sample-moment-matching construction (the drawn
sample's OWN mean/covariance equal {cmd:e(b)}/{cmd:e(V)} exactly, not merely asymptotically);
{cmd:estat mems} achieves the identical statistical guarantee via a Cholesky-based whitening
transform rather than {cmd:MASS}'s own SVD-based one - a different but equally valid route to the
same property, not a bit-for-bit RNG-path replication (impossible regardless, since Mata's own RNG
stream is unrelated to R's). For each value in {opt interval()} (default {bf:0 1}), every draw's
own {opt effect()} coefficient is scaled by that value and a fresh network is simulated forward
from the fitted model's OBSERVED starting wave; {opt macro()} is applied to each simulated network.
The paired difference (macro at the last interval value minus macro at the first, pooled across
every draw and consecutive interval pair when {opt interval()} has more than two values, matching
real {cmd:netmediate}'s own whole-matrix pooling) gives the "MEMS" estimate, its Monte Carlo SD, a
95% percentile interval (R's own default {cmd:quantile()} algorithm), and a Monte Carlo p-value
(the real, specific convention: the proportion of draws whose sign is OPPOSITE the overall mean
effect - not doubled). "Prop. Change in M" reports that same difference as a proportion of the
macro value at the LAST interval - real {cmd:netmediate}'s own summary table reports only a point
estimate for this row, no SE/CI/p-value, and this command matches that exactly.

{pstd}
{bf:Scope}: two-wave ({opt wave1()}/{opt wave2()} or {opt waves()} with two networks), network-only fits.
Co-evolution ({opt behavior()}) fits, fits with three or more waves, and {cmd:nwsaom multiplex}/{cmd:multinet} fits
are rejected with a message (each adds real complexity in real {cmd:netmediate}'s own
construction too, e.g. a genuine multi-period forward simulation chained through each period's own
SIMULATED, not observed, end state - not chased here).
A non-directed fit ({opt symmetric} or undirected waves) is simulated as in {cmd:estat gof} and {cmd:estat simulate}, with the fit's model type
({cmd:e(symtype)}) and the per-actor rate ({cmd:e(rate_actor)} or {cmd:e(rates_actor)}), and {opt macro()} receives undirected networks. Two-mode fits are rejected with a message. The VanderWeele
E-value sensitivity bound
({cmd:netmediate}'s own {cmd:sensitivity_ev} argument) is not implemented - real
{cmd:netmediate}'s own bootstrap implementation of it has what looks like a genuine copy-paste bug
(reusing its own lower confidence bound for the upper one too), not something worth faithfully
reproducing. No
common-random-numbers pairing between a draw's own interval simulations either - only the THETA
draw itself is shared across a row's own interval values, each simulation call draws its own fresh
randomness.


{marker estat_simulate}{...}
{title:estat simulate}

{p 8 17 2}
{cmd:estat simulate} [{cmd:,} {opt nsim(int)} {opt seed(int)} {opt theta(matname)} {opt rates(numlist)} {opt ratesbeh(numlist)} {opt gen:erate(stub)} {opt na:me(stub)} {opt replace}]

{pstd}
After {cmd:nwsaom multinet} (two networks, one of which may be two-mode; with or without a behavior) the same options {opt nsim()}, {opt seed()}, {opt generate()} (or {opt name()}) and {opt replace} are available (not
{opt theta()} and {opt rates()}): both networks (and the behavior) are simulated together from the observed start wave of every period at the fitted coefficients and rates, the table gives the mean
number of ties and of mutual dyads of every network and period beside the observed ones, {cmd:r(sim)} and {cmd:r(obs)} have one row per network and period (ties, mutual, transtrip), and
{opt generate(stub)} saves the networks as {it:stub}{cmd:_}{it:net}{cmd:_}{it:run}{cmd:_p}{it:period}. With a behavior a second table gives its mean at the end of every period beside the observed mean
({cmd:r(beh)}, columns sim and obs) and {opt generate()} also saves the simulated behavior as variables {it:stub}{cmd:_beh_}{it:run}{cmd:_p}{it:period}.
With a two-mode member the two-mode network is saved as a two-mode network (actors by events), the one-mode network on the actors, and the behavior has one value per actor;
the mutual dyads and transitive triples of the two-mode network are missing in {cmd:r(sim)} and {cmd:r(obs)}.

{pstd}
After the settings model {cmd:estat simulate} works as for any other fit, with the setting rates of the fit ({opt rates()} is not available). After {cmd:nwsaom continuous} the table shows, for every
period, the mean number of ties and mutual dyads, and the mean and standard deviation of the continuous behavior, simulated and observed; {cmd:r(sim)} and {cmd:r(obs)} have one row per period (ties,
mutual, transitive, mean_z, sd_z), and {opt generate(stub)} saves the networks as {it:stub}{cmd:_}{it:run}{cmd:_p}{it:period} and the behavior as variables
{it:stub}{cmd:_z_}{it:run}{cmd:_p}{it:period}.

{pstd}
Simulates the fitted model {opt nsim()} times (default 100). Every inter-wave period starts at the observed
start wave of the period and runs for the period's length at the fitted coefficients and rates, the same
simulation that {cmd:estat gof} uses. With {opt theta()} (a row vector in the order of {cmd:e(b)}) and
{opt rates()} (one rate per period; {opt ratesbeh()} for the behavior) the model is simulated at coefficients
of your choice, which is the simulation-only mode (RSiena's {cmd:siena07} with {cmd:simOnly}). The rates are on the scale of
{cmd:e(rate)} and {cmd:e(rates)}, RSiena's scale; after a non-directed fit of the pairwise types joint, force and agree they are
converted to the per-actor rates the simulation uses as the fit does it (see {cmd:e(rate_actor)} in {help nwsaom##results:nwsaom}). {opt generate(stub)}
(or {opt name(stub)}, the same option) saves the simulated networks as {cmd:nwcommands} networks named {it:stub}{cmd:_}{it:s}{cmd:_p}{it:period}; after a
co-evolution fit the simulated behavior is saved as variables of the same names. After a fit with several behaviors
{cmd:r(sim)} and {cmd:r(obs)} have one column of means per behavior ({cmd:behmean_}{it:name}), the behaviors are saved as
variables {it:stub}{cmd:_}{it:s}{cmd:_p}{it:period}{cmd:_}{it:name}, and {opt ratesbeh()} gives one rate per behavior and period
(the rates of the first behavior for every period, then those of the second, and so on). The names have at most 32 characters, so the
stub must be short enough for the longest name; networks (and variables) of these names that already exist are overwritten only with
{opt replace}. Both are checked before anything is simulated. After a two-mode fit the simulation
runs on the actors-by-events network; the table shows the number of ties (attendances) only, {cmd:r(sim)} and
{cmd:r(obs)} leave the mutual-dyad and transitive-triple columns missing, and {opt generate()} saves two-mode networks
in the layout of the observed waves (the actors in the mode given by {opt actormode()}), so that they can be fitted with the same call.
After a fit with {opt present()} or {opt joinat()}/{opt leaveat()} the actors that are not active at the start of a period do not
act in that period (active actors may still create ties to them, as in RSiena); joining and leaving within a period is not simulated,
the actors active at the start of the period stay active to its end.

{pstd}
The table has one block per period with the number of ties, mutual dyads and transitive triples (and the mean behavior
after a co-evolution fit): {cmd:Sim} is the mean over the replications and {cmd:Obs} the observed end wave.

{pstd}
Returns {cmd:r(sim)} (one row per simulation and period: simulation, period, number of ties, mutual dyads,
transitive triples, mean behavior), {cmd:r(obs)} (the same for the observed end waves) and {cmd:r(nsim)}.
{cmd:r(sim)} is a Stata matrix, so {opt nsim()} times the number of periods may not exceed {cmd:c(max_matdim)} (800 in Stata/BE).
To simulate without a prior fit, give the model options of {cmd:nwsaom} and the coefficients to
{cmd:nwsaom simulate} ({help nwsaom##simulate:see the nwsaom help}).


{marker estat_score}{...}
{title:estat score}

{p 8 17 2}
{cmd:estat score} [{cmd:,} {opt tested(namelist)}]

{pstd}
The generalised score-type test of Schweinberger (2012), RSiena's {cmd:test = TRUE} effects and
{cmd:score.Test()}. Fit the restricted model first, with the effects to be tested held fixed at the restricted
values: {cmd:nwsaom ..., theta0(}{it:values}{cmd:) fix(}{it:effects}{cmd:)}. {cmd:estat score} then asks, from
the phase-3 simulations of the restricted model alone, whether freeing the fixed effects would improve the fit.
It reports the joint chi-squared test (degrees of freedom = number of tested effects), each tested effect
separately (two-sided chi-squared and the one-sided normal variate, signed so that it is positive when the
effect is expected to be positive) and the one-step estimates of all parameters. {opt tested()} restricts the
test to some of the fixed effects. Returns {cmd:r(chi2)}, {cmd:r(df)}, {cmd:r(p)}, {cmd:r(separate)} and
{cmd:r(onestep)}.

{pstd}
After {cmd:nwsaom multinet} the restricted model is fitted with {cmd:theta0()} and {cmd:fix()} of that command (coefficient names such as {cmd:net1_x_crprod}); the rates of all networks and of the
behavior are estimated along.


{marker estat_timetest}{...}
{title:estat timetest}

{p 8 17 2}
{cmd:estat timetest} [{cmd:,} {opt eff:ects(namelist)} {opt fixr:ates} {opt plot} {opt name(string)} {opt sav:ing(filename)} {opt exp:ort(filename [, options])} {it:graph_options}]

{pstd}
Tests whether the effects of a fit with at least three waves have the same parameter in every period
(RSiena's {cmd:sienaTimeTest}). For every effect the model is extended by period-specific deviations (periods 2
to P), and a score-type test of "no deviation" is computed from the phase-3 simulations of the fit in memory; no
second fit is needed. Reported: a joint test of all deviations, a test per effect (degrees of freedom P - 1), and
per effect and period the one-step estimate of the deviation with its separate test. Returns {cmd:r(chi2)},
{cmd:r(df)}, {cmd:r(p)}, {cmd:r(effect)} and {cmd:r(individual)}.

{pstd}
{opt plot} draws RSiena's {cmd:plot.sienaTimeTest}: one panel per tested effect with the parameter value in each period, that is the estimate of the fit (period 1) and the
estimate plus the one-step deviation (later periods), with the 90, 95 and 97.5 percent intervals of the deviation (from its one-step standard error); the horizontal line is the estimate of the fit and
a period with
a deviation at P < 0.05 is drawn in red. {opt name()} names the combined graph (default {cmd:timetest}), {opt saving()} saves it, {opt export()} exports it with {help graph export}, and further graph
options go to
{help graph combine}. They need {opt plot} (r(198)); the plot options need nwcommands 3.29.0 or later.

{pstd}
By default the rate parameters are treated as estimated, so the tests are the score tests of the models that add one fixed period dummy to the fit
(the result of {cmd:score.Test} after adding a fixed time dummy in RSiena). {opt fixrates} treats the rate parameters as known instead, which is what
RSiena's {cmd:sienaTimeTest} does; the two agree closely except for effects whose statistic is strongly correlated with the rate, typically the outdegree
effect of a network whose changes are close to random, where the default gives the larger value.

{pstd}
Also available after {cmd:nwsaom multinet}, for the effects of all networks and of the behavior.

{pstd}
After a fit with {opt groups()} the periods are the periods of all groups (RSiena's numbering) and the output has two more tables: a test per group (the dummies of the periods of the
group; for the first group the sum of the dummies of each effect, as RSiena's group test) and a test per period (all effects at once; RSiena 1.6.14 reports this one under the name
group test), returned in {cmd:r(group)} and {cmd:r(period)}. {cmd:estat score} works after such a fit; {cmd:estat gof}, {cmd:estat simulate} and {cmd:estat importance} run per group: they use the
actors, waves, rates and covariate constants of one group ({opt group(#)}; by default all groups, one after the other); {opt rates()} and {opt ratesbeh()} of {cmd:estat simulate} then give one rate
per period of all groups, in RSiena's numbering. {cmd:estat gof} also reports the p-values of the groups combined by the
inverse-normal method. They also work after a fit with one behavior, or with {opt ratecov()} and {opt present()}; {cmd:estat importance} stops after {opt ratecov()} or {opt present()}, and all
stop after a fit that combines a behavior with {opt ratecov()}, {opt behratecov()} or {opt behrate()}.
After a fit with a behavior and {opt groups()}, {cmd:estat gof} tests the three network statistics and {bf:behavior} by default, as without groups.


{marker estat_convergence}{...}
{title:estat convergence}

{p 8 17 2}
{cmd:estat convergence} [{cmd:,} {opt plot} {opt name(string)} {opt sav:ing(filename)} {opt exp:ort(filename [, options])} {it:graph_options}{cmd:]}

{pstd}
Lists the t-ratios for convergence of the last method-of-moments fit ({cmd:e(tconv)}: one per coefficient and rate) and the overall maximum convergence ratio ({cmd:e(tconv_max)}).
RSiena calls the estimation converged when every t-ratio is below 0.1 in absolute value and the overall ratio below 0.25. {opt plot} draws the t-ratios as a dot chart with the
limits of 0.1 (RSiena prints the ratios in its table only, so the graph is an extension); {opt name()} names the graph (default {cmd:convergence}), {opt saving()} saves it,
{opt export()} exports it and graph options go to {help twoway}. Returns {cmd:r(tconv_max)}, {cmd:r(n_notconverged)} and {cmd:r(tconv)}. It needs the estimates only, not the model in memory;
it stops with r(498) after an estimate without convergence t-ratios (maximum likelihood, Bayesian). The plot options need nwcommands 3.29.0 or later.


{marker estat_importance}{...}
{title:estat importance}

{p 8 17 2}
{cmd:estat importance}

{pstd}
The relative importance of the effects (RSiena's {cmd:sienaRI}). At the start network of every period the change
contribution of each actor's every possible tie change is computed; the importance of an effect for an actor is the
L1 distance between the actor's choice probabilities with and without the effect, its relative importance the share
among all effects, averaged over the actors. Also reported: sigma (the within-actor standard deviation of the
contributions), the semi-standardised estimate (estimate times sigma) and the certainty R_H of the choices.
Available after fits of a one-mode (directed or non-directed) or two-mode network, with or without co-evolving behaviors, without endowment/creation effects,
{opt present()}, {opt joinat()}, {opt leaveat()} or the missing-data options {opt missnet()} and {opt missbeh()} (as in RSiena). After a co-evolution fit a second table gives the behavior effects (the
options of an actor are changing by -1, 0 or +1) and the results
{cmd:r(ri_beh)}, {cmd:r(importance_beh)}, {cmd:r(sigma_beh)}, {cmd:r(sigma_period_beh)} and {cmd:r(certainty_beh)}. After a fit
with several behaviors there is one table per behavior; the {cmd:_beh} results stack the effects of all behaviors and {cmd:r(certainty_beh)} has
one row per behavior. For a non-directed network the sizes are those of the forcing model, as in
RSiena. Returns {cmd:r(ri)}, {cmd:r(importance)}, {cmd:r(sigma)},
{cmd:r(sigma_period)} and {cmd:r(certainty)}. Needs the native plugin.


{pstd}
After {cmd:nwsaom multinet} (two one-mode networks, with or without a behavior) {cmd:estat importance} gives the table for the effects of both networks, each computed with the other network at its
observed start of the period; it returns {cmd:r(ri_net1)}, {cmd:r(ri_net2)}, {cmd:r(importance_net1)}, {cmd:r(importance_net2)}, {cmd:r(sigma_net1)} and {cmd:r(sigma_net2)} (effects by periods). With
a behavior the effects of the behavior (including those driven by the second network or by both networks and interactions of behavior effects) are the last block of the table, computed on the start
networks and the start behavior of the period, and {cmd:r(ri_beh)}, {cmd:r(importance_beh)} and {cmd:r(sigma_beh)} are returned; not available with endowment/creation effects or missing behavior
values. {cmd:estat importance} after {cmd:nwsaom multinet} with a two-mode network stops with r(198): RSiena's own importance function ({cmd:sienaRI}) does not support two-mode networks.

{title:Network types}

{pstd}
The {cmd:estat} commands use the waves of the last fit. {bf:Directed:} directed and non-directed fits. {bf:Valued:} not applicable ({cmd:nwsaom} fits 0/1 ties).
{bf:Two-mode:} {cmd:estat gof} (outdegree and indegree), {cmd:estat simulate} and {cmd:estat importance} work. {bf:Signed:} not applicable. See {help nwnetworktypes}.{p_end}


{title:Examples}

		{cmd:. nwset, mat((0,1,1,0,1,0\0,0,1,0,0,1\1,0,0,1,0,0\0,0,0,0,1,1\1,0,0,0,0,1\0,1,0,0,0,0)) directed name(wave1)}
		{cmd:. nwset, mat((0,1,1,1,1,0\1,0,1,0,0,1\1,1,0,1,0,0\0,0,1,0,1,1\1,0,1,0,0,1\0,1,0,1,0,0)) directed name(wave2)}
		{cmd:. nwsaom, wave1(wave1) wave2(wave2) outdegree reciprocity transtrip}
		{cmd:. estat gof}

		{cmd:. estat gof, nsim(200) stats(outdegree geodesic) maxdeg(10)}

		{cmd:. estat gof, twotailed name(mygof)}

		{cmd:. estat gof, stats(outdegree triad) nsim(200)}

		{cmd:. estat gof, join(off)}

		{cmd:. program myDensity, rclass}
		{cmd:.     args netname}
		{cmd:.     nwsummarize `netname', matonly}
		{cmd:.     return scalar stat = r(density)}
		{cmd:. end}
		{cmd:. estat mems, effect(reciprocity) macro(myDensity) nsim(500) seed(42)}


{title:Stored results}

{pstd}
{cmd:estat gof} stores the following in {cmd:r()}, one pair per requested statistic (default
{bf:outdegree}/{bf:indegree}/{bf:geodesic}, plus {bf:behavior} for a co-evolution fit, {bf:behavior_}{it:name} per behavior after several behaviors; {bf:triad}
only if requested via {opt stats()}). With {opt join(off)}, each period gets its own pair instead,
suffixed {cmd:_p{it:#}} (e.g. {cmd:r(p_outdegree_p1)}, {cmd:r(p_outdegree_p2)}):

{synoptset 23 tabbed}{...}
{p2col 5 23 27 2: Scalars}{p_end}
{synopt:{bf:r(p_{it:stat})}}empirical Mahalanobis-distance test p-value for that statistic{p_end}
{synopt:{bf:r(mhd_{it:stat})}}observed vector's own Mahalanobis distance from the simulated mean{p_end}

{pstd}
After a fit with {opt groups()}, {cmd:estat gof} stores {cmd:r(p_}{it:stat}{cmd:_g}{it:#}{cmd:)} and {cmd:r(mhd_}{it:stat}{cmd:_g}{it:#}{cmd:)} for every group {it:#} and,
when all groups are tested, {cmd:r(p_}{it:stat}{cmd:)}, the p-value of the groups combined; with {opt join(off)} none of these is stored.
{cmd:estat simulate} stores {cmd:r(sim_g}{it:#}{cmd:)} and {cmd:r(obs_g}{it:#}{cmd:)}, {cmd:estat importance} {cmd:r(ri_g}{it:#}{cmd:)} and {cmd:r(sigma_period_g}{it:#}{cmd:)}.{p_end}

{pstd}
{cmd:estat mems} stores the following in {cmd:r()}:

{synoptset 23 tabbed}{...}
{p2col 5 23 27 2: Scalars}{p_end}
{synopt:{bf:r(mems)}}MEMS point estimate (mean paired difference in the macro statistic){p_end}
{synopt:{bf:r(mems_sd)}}Monte Carlo standard deviation of the paired difference{p_end}
{synopt:{bf:r(mems_lb)}/{bf:r(mems_ub)}}95% percentile interval{p_end}
{synopt:{bf:r(mems_p)}}Monte Carlo p-value{p_end}
{synopt:{bf:r(propchange)}}"Prop. Change in M" point estimate{p_end}

{p2col 5 23 27 2: Macros}{p_end}
{synopt:{bf:r(effect)}}the {opt effect()} requested{p_end}
{synopt:{bf:r(macro)}}the {opt macro()} program name requested{p_end}


{title:References}

{pstd}
Lospinoso, J., Snijders, T.A.B. (2019). Goodness of fit for stochastic actor-oriented models.
{it:Methodological Innovations}, 12(3).

{pstd}
Ripley, R.M., Snijders, T.A.B., Boda, Z., Voros, A., Preciado, P. (2024). Manual for RSiena.

{pstd}
Duxbury, S.W. (2023). Micro Effects on Macro Structure. {it:Sociological Methodology}. DOI:
10.1177/00811750231209040.

{pstd}
Duxbury, S.W., Zhao, X. {cmd:netmediate}: Micro-Macro Analysis for Social Networks (R package).


{title:Compiled plugin, manual and version}

{pstd}
See {help nwsaom##plugin:compiled plugin and Mata library}, {help nwsaom##manual:manual} and {help nwsaom##version:version} in {help nwsaom}.


{title:Also see}

	{help nwsaom}

{hline}
{pstd}{it:nwsaom version 1.16.1, 20 December 2026}{p_end}{* nwversion}
