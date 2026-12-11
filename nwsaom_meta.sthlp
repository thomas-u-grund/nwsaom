{smcl}
{* *! version 1.14.0  11dec2026 author: Thomas Grund}{...}
{vieweralsosee "nwsaom" "help nwsaom"}{...}
{vieweralsosee "nwsaom_estat" "help nwsaom_estat"}{...}


{title:Title}

{phang}
{bf:nwsaom meta} {hline 2} Multi-group meta-analysis of separate {cmd:nwsaom} fits (RSiena's {cmd:siena08}){p_end}


{title:Syntax}

{p 8 16 2}
{cmd:nwsaom meta} {it:name1 name2} [{it:name3} ...] [{cmd:,} {opt bound(#)} {opt alpha(#)} {opt maxit(#)} {opt rates} {opt notable} {opt plot} {opt name(string)} {opt sav:ing(filename)}
{opt exp:ort(filename [, options])} {it:graph_options}]{p_end}

{pstd}
{it:name1 name2 ...} are stored estimates ({cmd:estimates store}) of the {it:same} {cmd:nwsaom} model fitted to several networks (groups, for example school classes): same effects in the same order.


{pstd}
{opt plot} draws RSiena's {cmd:plot.sienaMeta}: for every effect the estimates of the groups against their standard errors, with the lines estimate = +-1.96 standard errors (a group outside the lines
differs from
zero at the 5 percent level); groups with a standard error of {opt bound()} or more are left out. {opt name()} names the combined graph (default {cmd:meta}), {opt saving()} saves it as a {cmd:.gph}
file,
{opt export()} exports it with {help graph export}, and further graph options go to {help graph combine}. They need {opt plot} (r(198)); the plot options need nwcommands 3.29.0 or later.


{title:Dialog box}

{pstd}
{cmd:db nwsaom_meta} asks for the stored estimates and the options of the command and runs it.


{title:Description}

{pstd}
{cmd:nwsaom meta} is the name of the command; {cmd:nwsaom_meta} works as well and does the same.

{pstd}
For every effect {cmd:nwsaom_meta} combines the group estimates {it:theta_j} and standard errors {it:s_j} as {cmd:siena08} (Snijders and Baerveldt 2003): the robust IWLS random-effects mean with its t
test and
the estimated between-group standard deviation, the heterogeneity test Q, Fisher's combination of the one-sided tests, and the maximum likelihood estimates of the mean and the between-group standard
deviation
under normality with profile-likelihood confidence intervals. The Mata port reproduces RSiena's numbers (checked on made-up estimates to five decimals).
The correlation between estimates and standard errors (a diagnostic for bias) is Spearman's rho with the usual t approximation for its p value (RSiena uses the exact/Edgeworth p value).


{title:Options}

{phang}{opt bound(#)} excludes group estimates with a standard error of at least # (default 10), as RSiena.{p_end}
{phang}{opt alpha(#)} the level of the profile-likelihood intervals (default 0.05).{p_end}
{phang}{opt maxit(#)} maximum number of IWLS iterations (default 20).{p_end}
{phang}{opt rates} also combines the rate parameters ({cmd:e(rates)} with their standard errors {cmd:e(rates_se)}, one per period; RSiena's {cmd:siena08} does the same, so combine them only when the
rates are comparable across the groups, for example the same time span between the waves). The fits must have the same number of periods. A fit with
{opt wave1()}/{opt wave2()} stores its one rate as the scalar {cmd:e(rate)} (standard error {cmd:e(rate_se)}); it is combined as {cmd:rate_period1}. The rows are named {cmd:rate_period1},
{cmd:rate_period2},
... in the table and in {cmd:r(theta)}, {cmd:r(se)} and {cmd:r(meta)}.{p_end}
{phang}{opt notable} suppresses the output; the results are in {cmd:r()}.{p_end}


{title:Examples}

{pstd}
The usual use is a set of networks of the same kind, for example school classes, each fitted separately with the same model, then combined. In outline, with the names of your own waves:

{phang2}{cmd:nwsaom, waves(c1a c1b) outdegree reciprocity transtrip}{p_end}
{phang2}{cmd:estimates store class1}{p_end}
{phang2}{cmd:nwsaom, waves(c2a c2b) outdegree reciprocity transtrip}{p_end}
{phang2}{cmd:estimates store class2}{p_end}
{phang2}{cmd:nwsaom meta class1 class2 class3}{p_end}

{pstd}
A complete example that runs with the data that come with the package. Four groups are made by simulating the model
{cmd:outdegree reciprocity transtrip} four times from the same start network, at the coefficients -2.3, 2 and 0.5 ({help nwsaom##simulate:nwsaom simulate});
each group is then fitted on its own, and the four fits are combined. The combined estimates should be close to the values used for the simulation:

{phang2}{cmd:. nwwebuse glasgow, nwclear}{p_end}
{phang2}{cmd:. nwsaom simulate, wave1(glasgow1) wave2(glasgow2) outdegree reciprocity transtrip theta(-2.3 2 0.5) rates(5) nsim(4) seed(7) generate(g)}{p_end}
{phang2}{cmd:. forvalues s = 1/4 {c -(}}{p_end}
{phang2}{cmd:.     quietly nwsaom, wave1(glasgow1) wave2(g_`s'_p1) outdegree reciprocity transtrip k3(500) seed(`s')}{p_end}
{phang2}{cmd:.     estimates store grp`s'}{p_end}
{phang2}{cmd:. {c )-}}{p_end}
{phang2}{cmd:. nwsaom meta grp1 grp2 grp3 grp4}{p_end}

{pstd}
The first table gives, for every effect, the combined mean (IWLS), its standard error and t test, the estimated standard deviation between the groups, and the
heterogeneity test Q (a small p value means that the groups differ more than their standard errors allow). In the example the means are about -2.26 (outdegree), 1.87 (reciprocity) and 0.47 (transtrip)
and no effect differs between groups
(P>Q = 0.48, 0.80, 0.98), as it should be for groups simulated from the same model.


{title:Stored results}

{synoptset 17 tabbed}{...}
{synopt:{cmd:r(meta)}}effects x 24 matrix: n_used, corr, corr_p, iwls_mean, iwls_se, iwls_t, iwls_p, iwls_sd, Tsq, Tsq_p, Q, Q_p, ml_mean, ml_se, mu_lo, mu_hi, ml_sd, sd_lo, sd_hi, fisher_right,
fisher_right_p, fisher_left, fisher_left_p, level{p_end}
{synopt:{cmd:r(theta)}, {cmd:r(se)}}groups x effects estimates and standard errors{p_end}
{synopt:{cmd:r(groups)}}number of groups{p_end}


{title:References}

{pstd}Snijders, T.A.B. and Baerveldt, C. (2003). A multilevel network study of the effects of delinquent behavior on friendship evolution. {it:Journal of Mathematical Sociology} 27: 123-151.{p_end}


{title:Compiled plugin, manual and version}

{pstd}
See {help nwsaom##plugin:compiled plugin and Mata library}, {help nwsaom##manual:manual} and {help nwsaom##version:version} in {help nwsaom}.


{title:Also see}

{pstd}
{help nwsaom}

{hline}
{pstd}{it:nwsaom version 1.14.0, 11 December 2026}{p_end}{* nwversion}
