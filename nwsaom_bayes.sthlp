{smcl}
{* *! version 1.15.0  12dec2026 author: Thomas Grund}{...}
{vieweralsosee "nwsaom" "help nwsaom"}{...}
{vieweralsosee "nwsaom_estat" "help nwsaom_estat"}{...}
{vieweralsosee "nwsaom_meta" "help nwsaom_meta"}{...}


{title:Title}

{phang}
{bf:nwsaom bayes} {hline 2} Bayesian estimation of a stochastic actor-oriented model, following multiSiena's {cmd:multi_siena()} (the successor of RSiena's {cmd:sienaBayes}){p_end}


{title:Syntax}

{p 8 16 2}
{cmd:nwsaom bayes} [{cmd:,} {it:options}]{p_end}

{pstd}
{cmd:nwsaom bayes} is run after {cmd:nwsaom} and samples the posterior distribution of the model that was just fitted (same network waves, same effects, covariates included). It can also be called as
{cmd:nwsaom_bayes}.
The fitted model must be one directed one-mode network, with or without one co-evolving behavior, or one non-directed network of the forcing model (the default of {opt symmetric}; RSiena's modelType
2), or two directed one-mode
networks fitted with {helpb nwsaom_multinet:nwsaom multinet} (with or without one co-evolving behavior; the effects of each network, the cross-network effects, the constraints {cmd:higher},
{cmd:disjoint}, {cmd:atLeastOne} and {cmd:allowOnly} are part of the chain; the draws of the rates of the second
network are in the variables {cmd:net2rate}{it:#}, those of the behavior in {cmd:brate}{it:#}). A two-mode network (without a behavior of the actors or of the events) is also covered. The model has no endowment/creation effects,
rate covariates or composition-change options; the native plugin must be installed. Structural zeros and ones (the codes 10 and 11 in the wave networks) are covered for a directed one-mode network without missing data: the fixed dyads are not alternatives of the chain and an actor with no free alternative has rate 0 (not with {opt groups()}, a two-mode or non-directed network or missing data). Missing tie and behavior values ({opt missnet()}, {opt missbeh()} or Stata missing values in the
data) are covered for a directed or a two-mode network, for two directed networks of {cmd:nwsaom multinet} and for the groups of {opt groups()}; the missing start values are part of the sampled sequence. Missing data in a non-directed network, a
{cmd:multinet} fit with a two-mode or non-directed network, a behavior of the events of a two-mode network, the other non-directed model types (RSiena's maxlike does not evaluate them as such) and one-mode networks among the actors of a two-mode network are refused with an error message
(r(198)). A fit with {opt groups()} (one directed or non-directed network, at most one behavior, composition change refused; missing ties are covered)
gives one posterior for all groups with the same effects, one rate per period of each group (variables {cmd:rate_period}{it:#} in RSiena's numbering of the periods; the groups need not have the same
number of waves); the hierarchical analysis of the groups is described under {opt hierarchical}.
The estimates of the {cmd:nwsaom} fit are the starting values and its covariance matrix gives the proposal distribution for the effects.

{synoptset 28 tabbed}{...}
{synopthdr}
{synoptline}
{synopt:{opt nprewarm(#)}}pre-warming iterations, default 50{p_end}
{synopt:{opt hierarchical}}After a fit with {opt groups()}: the hierarchical Bayesian analysis of RSiena's {cmd:multiSiena} ({cmd:multi_siena}). The basic rates of the periods of a group and the
effects named in {opt random()} are drawn for every group from a normal distribution with mean {it:mu} and covariance matrix {it:Sigma}; the other effects are the same in all groups. All groups need
the same number of waves. One directed network without behavior, missing data or composition change (r(198) otherwise){p_end}
{synopt:{opt random(effects)}}The effects (names as in {cmd:e(b)}) that vary between the groups; implies {opt hierarchical}. Without a random effect only the rates vary{p_end}
{synopt:{opt priormu(numlist)}}Prior mean of {it:mu} (rates of a group, then the random effects); default: flat prior ({opt priorkappa(0)}), the starting value is the mean of the rates{p_end}
{synopt:{opt priorsigma(#)}}Prior scale of the variances of the random effects (default 1); the prior of {it:Sigma} is inverse Wishart with {opt priordf()} degrees of freedom and scale matrix df times
the prior scale; for the rates the scale is the covariance matrix of the rates over the groups times {opt reductionfactor()} (default 0.5) plus 0.01 on the diagonal{p_end}
{synopt:{opt priordf(#)}}Degrees of freedom of the prior of {it:Sigma}; default the number of varying parameters plus 2{p_end}
{synopt:{opt priorkappa(#)}}Strength of the normal prior of {it:mu} given {it:Sigma} (default 0: flat prior){p_end}
{synopt:{opt reductionfactor(#)}}see {opt priorsigma()}, default 0.5{p_end}
{synopt:{opt nsampvarying(#)}, {opt nsampconst(#)}}Metropolis steps for the group parameters and for the common effects per batch, default 1{p_end}
{synopt:{opt priormeaneta(numlist)}, {opt priorsigeta(numlist)}}Normal prior (mean, variance) of the common effects; default flat{p_end}
{synopt:{opt nwarm(#)}}warming iterations, default 50{p_end}
{synopt:{opt nmain(#)}}main iterations (one draw is saved per iteration), default 250{p_end}
{synopt:{opt nrunmh(#)}}batches per iteration, default 20 (the draw saved is the state after the last batch of the iteration){p_end}
{synopt:{opt nimprovemh(#)}}batches per round of tuning of the proposal scale factors (twice: before and after the warming), default 100{p_end}
{synopt:{opt mhgeom(#)}}draw the position of the second ministep of an inserted pair from a truncated geometric distribution with this ratio (between 0 and 1) instead of uniformly (the default 0 is
the uniform choice of RSiena);
shorter blocks are cheaper but mix the length of the sequence more slowly{p_end}
{synopt:{opt targetmh(#)}}target acceptance probability, default 0.25{p_end}
{synopt:{opt mult(#)}}the number of Metropolis-Hastings steps on the unobserved sequence of ministeps per batch and period is {opt mult()} times the observed number of tie changes (rounded to hundreds
above 100), default 5{p_end}
{synopt:{opt nmh(#)}}that number given directly{p_end}
{synopt:{opt nsampconst(#)}}proposals for the effects per batch, default 1 ({cmd:0} keeps the effects fixed){p_end}
{synopt:{opt nsamprates(#)}}additional proposals for the rates per batch, default 0{p_end}
{synopt:{opt priormeaneta(numlist)}, {opt priorsigeta(numlist)}}normal prior of the effects: means (default 0) and variances; without {opt priorsigeta()} the prior is flat{p_end}
{synopt:{opt ratepriormean(numlist)}, {opt ratepriorsd(#)}}normal prior of the rates: means (default: the rates of the fit) and standard deviation (default 1; {cmd:0} = flat){p_end}
{synopt:{opt gibbsrates}, {opt priorrate(# #)}}draw the rates from their gamma full conditional (shape and rate of the prior, default flat) instead of a Metropolis step{p_end}
{synopt:{opt fixrates}}keep the rates at their starting values{p_end}
{synopt:{opt theta0(numlist)}, {opt rate0(numlist)}}starting values (default: the fit){p_end}
{synopt:{opt seed(#)}}random-number seed{p_end}
{synopt:{opt frame(name)}}frame for the draws, default {cmd:nwsaom_bayes_draws}{p_end}
{synopt:{opt level(#)}}credible interval level, default 95{p_end}
{synopt:{opt notable}, {opt noheader}}display control{p_end}
{synoptline}


{title:Dialog box}

{pstd}
{cmd:db nwsaom_bayes} sets all options of the command and runs {cmd:nwsaom bayes} on the model in memory.


{title:Description}

{pstd}
The unobserved sequence of ministeps between two waves (who considered which tie change, including ministeps without a change) is part of the state of the sampler, as in the maximum likelihood
estimation of Snijders, Koskinen and Schweinberger (2010) and the Bayesian estimation of
Koskinen and Snijders (2007). The algorithm and its controls follow {cmd:multi_siena()} of the R package multiSiena (Snijders, Koskinen and Ripley) for one group. One batch consists of

{phang2}1. Metropolis-Hastings steps on the sequences of all periods: with probabilities 0.05, 0.05, 0.2, 0.3 and 0.3 insertion of a ministep without change, deletion of one, permutation of up to c0
consecutive ministeps, insertion of a pair of
ministeps that cancel (a tie toggled twice with no other toggle of that tie between) while permuting the ministeps in between, and deletion of such a pair with permutation; the remaining probability
(0.1) belongs to the moves for missing data (insertion and deletion of a ministep of an entry missing at the end, and of a ministep with a change of a missing start value) and does nothing without
missing data.
The permutation length c0 starts at 20, is adapted between 2 and 40 during the pre-warming and warming, and is then kept fixed;{p_end}
{phang2}2. one Metropolis proposal for the rates of all periods, from a normal distribution with the standard errors of the fit as scale, with a normal prior;{p_end}
{phang2}3. {opt nsampconst()} Metropolis proposals for the effects from a normal distribution with the covariance matrix of the fit (flat prior unless {opt priorsigeta()} is given).{p_end}

{pstd}
The proposal scale factors start at 2.38^2 divided by the number of parameters and are tuned by rounds of {opt nimprovemh()} batches that leave the parameters unchanged, as multiSiena's
{cmd:improveMH}, before and after the warming;
as in multiSiena the effects are tuned to twice {opt targetmh()} per half round.
The schedule is: pre-warming, tuning, warming, tuning, main run; only the main iterations are saved.

{pstd}
Differences from multi_siena: the hierarchical prior (group-level mean and covariance matrix, randomly varying effects) is only used with {opt hierarchical}; without it, and with one group, the rate prior is fixed
as in multi_siena itself, at a normal distribution around the initial rate estimates with variance 1 (the default here);
the starting values and proposal covariance come from the {cmd:nwsaom} fit (multi_siena first runs a short method-of-moments estimation of its own);
the Metropolis-Hastings steps were written from the published description of the algorithm and the probability of each proposal is derived and checked, the permutation length is kept fixed in the main
run;
several behaviors, missing data in several networks, in a non-directed network, composition change, rate covariates and the other non-directed model types are not available;
the hierarchical analysis is not available with a behavior, missing data or composition change. The posterior of the effects is, for a flat prior,
close to
the maximum likelihood estimate and its standard error.


{title:Remarks}

{pstd}
The draws are autocorrelated; check the effective sample sizes in the table and increase {opt nmain()} or {opt nrunmh()} when they are small. With a behavior the sequences also contain behavior
ministeps (the actor changes the behavior by -1, 0 or +1;
their rates are separate parameters, {cmd:e(rates_beh)}) and the permuted blocks and inserted pairs follow the rules of RSiena's maximum likelihood chain for behavior. The sampler is slower than the
method of moments; {opt mult()} larger than 5 slows it further but mixes better.


{title:Stored results}

{pstd}
{cmd:nwsaom bayes} stores the following in {cmd:e()}:

{synoptset 24 tabbed}{...}
{p2col 5 24 28 2: Scalars}{p_end}
{synopt:{cmd:e(N)}, {cmd:e(nodes)}}number of actors{p_end}
{synopt:{cmd:e(nwaves)}}number of waves{p_end}
{synopt:{cmd:e(has_behavior)}}1 with a co-evolving behavior, 0 otherwise{p_end}
{synopt:{cmd:e(p_net)}}number of network effects (the first columns of {cmd:e(b)}){p_end}
{synopt:{cmd:e(twomode)}}1 for a two-mode network, 0 otherwise{p_end}
{synopt:{cmd:e(centered)}}1 if the covariates were centred, as in the fit{p_end}
{synopt:{cmd:e(nprewarm)}, {cmd:e(nwarm)}, {cmd:e(nmain)}, {cmd:e(nrunmh)}}the iteration settings{p_end}
{synopt:{cmd:e(ndraws)}}number of saved draws{p_end}
{synopt:{cmd:e(seed)}}the seed used (drawn at random when {opt seed()} is not given){p_end}
{synopt:{cmd:e(accept_effects)}, {cmd:e(accept_rates)}}acceptance rates of the proposals in the main run{p_end}
{synopt:{cmd:e(accept_diag)}, {cmd:e(accept_permute)}, {cmd:e(accept_insperm)}, {cmd:e(accept_delperm)}}acceptance rates of the steps on the sequences{p_end}
{synopt:{cmd:e(scale_effects)}, {cmd:e(scale_rates)}}tuned scale factors{p_end}
{synopt:{cmd:e(mean_chain_length)}}mean number of ministeps in the sequences{p_end}
{synopt:{cmd:e(seconds)}}running time of the sampler{p_end}

{p2col 5 24 28 2: Macros}{p_end}
{synopt:{cmd:e(cmd)}}{cmd:nwsaom_bayes}{p_end}
{synopt:{cmd:e(version)}}version of {cmd:nwsaom}{p_end}
{synopt:{cmd:e(title)}}title of the estimation{p_end}
{synopt:{cmd:e(waves)}}the wave networks of the fit{p_end}
{synopt:{cmd:e(post_frame)}}name of the frame with the draws: {cmd:b1}...{cmd:b}K (effects), {cmd:rate1}..., {cmd:brate1}... (behavior rates), {cmd:nchain} (total number of ministeps),
{cmd:loglik} (log-likelihood of the sequences){p_end}
{synopt:{cmd:e(priors)}}a short description of the priors{p_end}

{p2col 5 24 28 2: Matrices}{p_end}
{synopt:{cmd:e(b)}, {cmd:e(V)}}posterior means and covariance matrix of the effects{p_end}
{synopt:{cmd:e(rates)}}2 x periods: posterior mean and standard deviation of the rates{p_end}
{synopt:{cmd:e(rates_beh)}}the same for the behavior rates (co-evolution){p_end}
{synopt:{cmd:e(interval)}}3 x (effects + rates): lower limit, median, upper limit{p_end}
{synopt:{cmd:e(ess)}}effective sample sizes of the effects and rates{p_end}

{pstd}
The estimates of {cmd:nwsaom} are replaced; use {cmd:estimates store} first to keep them.{p_end}


{title:References}

{phang}Koskinen, J. H., and T. A. B. Snijders (2007). Bayesian inference for dynamic social network data. Journal of Statistical Planning and Inference 137: 3930-3938.{p_end}
{phang}Snijders, T. A. B., J. H. Koskinen, and M. Schweinberger (2010). Maximum likelihood estimation for social network dynamics. Annals of Applied Statistics 4: 567-588.{p_end}


{title:Compiled plugin, manual and version}

{pstd}
See {help nwsaom##plugin:compiled plugin and Mata library}, {help nwsaom##manual:manual} and {help nwsaom##version:version} in {help nwsaom}.


{title:Also see}

{pstd}
{help nwsaom}

{hline}
{pstd}{it:nwsaom version 1.15.0, 12 December 2026}{p_end}{* nwversion}
