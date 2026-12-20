{smcl}
{* *! version 1.16.1  20dec2026 author: Thomas Grund}{...}
{marker topic}
{helpb nwtopical##analysis_statmodels:[NW-2.6.6] Statistical Estimation of Networks}


{title:Title}

{p2colset 9 21 22 2}{...}
{p2col :nwsaom {hline 2}}Stochastic actor-oriented model (SAOM) estimation between observed network waves{p_end}
{p2colreset}{...}


{title:Syntax}

{p 8 17 2}
{cmdab: nwsaom}
{cmd:,}
{opt wave1(netname)} {opt wave2(netname)}
{it:or}
{opt waves(netlist)}
{opt outdegree} [{opt reciprocity}]
{it:or} {opt outdegreeendow} {opt outdegreecreation} [{opt reciprocity} {it:or} {opt reciprocityendow} {opt reciprocitycreation}]
[{opt endow(effects)} {opt creation(effects)}]
[{it:{help nwsaom##covariate_options:covariate_options}}
{it:{help nwsaom##structural_options:structural_options}}
{it:{help nwsaom##interaction_options:interaction_options}}
{it:{help nwsaom##alias_options:alias_options}}
{it:{help nwsaom##coev_options:coev_options}}
{it:{help nwsaom##compchange_options:compchange_options}}
{it:{help nwsaom##ratecov_options:ratecov_options}}
{it:{help nwsaom##symmetric_options:symmetric_options}}
{it:{help nwsaom##control_options:control_options}}]

{pstd}
Redisplay the results of the last fit (also {cmd:estimates replay}):

{p 8 17 2}
{cmd:nwsaom} [{cmd:,} {opt ci} {opt level(#)} {opt det:ail} {it:display_options}]

{pstd}
Two networks that change together ({help nwsaom##multiplex:nwsaom multiplex}):

{p 8 17 2}
{cmd:nwsaom multiplex}
{cmd:,}
{opt netawave1(netname)} {opt netawave2(netname)}
{opt netbwave1(netname)} {opt netbwave2(netname)}
[{it:{help nwsaom##multiplex_options:multiplex_options}}]

{synoptset 20}{...}
{p2col:{it:options}}Description{p_end}
{p2line}
{p2col:{it:{help nwsaom##covariate_options:covariate_options}}}node covariate main effects ({opt nodematch()}, {opt nodecov()}, {opt nodeicov()}, {opt nodeocov()}){p_end}
{p2col:{it:{help nwsaom##structural_options:structural_options}}}structural network effects (popularity, activity, triadic closure, isolates, assortativity, {opt gwesp()}){p_end}
{p2col:{it:{help nwsaom##interaction_options:interaction_options}}}two- or three-way interaction effects between already-included effects ({opt interact()}){p_end}
{p2col:{it:{help nwsaom##alias_options:alias_options}}}RSiena-spelling aliases for the covariate effects above ({opt simcov()}/{opt egox()}/{opt altx()}/{opt samex()}/{opt simx()}){p_end}
{p2col:{it:{help nwsaom##coev_options:coev_options}}}behavior co-evolution: a second, jointly-evolving dependent variable and its own effects{p_end}
{p2col:{it:{help nwsaom##compchange_options:compchange_options}}}composition change (joiners/leavers) and missing tie/behavior data{p_end}
{p2col:{it:{help nwsaom##ratecov_options:ratecov_options}}}covariate-dependent opportunity rate{p_end}
{p2col:{it:{help nwsaom##symmetric_options:symmetric_options}}}undirected/symmetric relations{p_end}
{p2col:{it:{help nwsaom##control_options:control_options}}}estimation method, starting values, replicate counts, and the random seed{p_end}

{p2colreset}{...}
{synoptset 24 tabbed}{...}
{synopthdr}
{synoptline}
{syntab:Observed waves}
{synopt:{opt wave1(netname)}}First observed wave; requires {opt wave2()}, exactly two waves. Not combinable with {opt waves()}{p_end}
{synopt:{opt wave2(netname)}}Second (ending) observed wave; requires {opt wave1()}{p_end}
{synopt:{opt waves(netlist)}}Two or more observed waves, in temporal order (e.g. {cmd:waves(w1 w2 w3)}) - chains {it:netlist}{cmd:-1} inter-wave periods into one pooled fit. A {help netlist} may use
patterns ({cmd:waves(glasgow*)}, {cmd:waves(w1-w3)}), which expand in the order in which the networks were created; with two waves this is the form to use, {opt wave1()}/{opt wave2()} is an equivalent
spelling{p_end}
{synopt:{opt groups(varname)}}Joint estimation of several groups (RSiena's {cmd:sienaGroupCreate()} + {cmd:siena07()}): the actors of all groups are the observations of the data set, {it:varname}
gives the group of each actor, and every wave network has no ties between groups. The effects are shared by all groups, every period of every group has its own rate (also of a behavior). Works with
actor and dyadic covariates, changing covariates (also changing dyadic covariates: each group is centred by its own mean), a behavior, composition change, missing data, structural zeros and ones (the codes 10 and 11, Method of Moments) and interactions; also with a two-mode network (the group variable has a value for the
events as well as for the actors; network effects and the covariate effects of actors and events, see {help nwsaom_remarks##groupstm:Two-mode networks in groups}); {opt ml} and {cmd:nwsaom bayes} for a directed
network, a two-mode network or a non-directed network of the forcing model, with at most one behavior. Stops with
r(198):
{opt ml}/{cmd:nwsaom bayes} with composition change, several behaviors or the structural codes 10 and 11, {opt structural()}, {cmd:nwsaom multinet}, {opt netx()} and {opt dyadx()}; with a two-mode network also {opt ratecov()},
{opt behavior()}, {opt present()}/{opt joinat()}/{opt leaveat()}, {opt missnet()}, {opt dyadcov()}, {opt ownx()}, {opt avdeg()} and the {cmd:estat} commands. See
{help nwsaom_remarks##groups:Several groups}{p_end}
{synopt:{opt gwaves(spec)}}With {opt groups()}: the waves of the groups when they differ, e.g. {cmd:gwaves(2: 1 2 | 3: 2 3)} (group value, colon, indices into {opt waves()}); a group not named has all
waves{p_end}
{synopt:{opt tvcov(groups)}}Time-varying covariates (RSiena's {cmd:varCovar}): {cmd:tvcov(a1 a2 a3 | s1 s2 s3)} declares covariates with one variable per wave ('|' separates
covariates); period {it:p} takes the value of wave {it:p} (the last wave's value is not used). Each is named after its first variable without trailing digits ({cmd:a}, {cmd:s}) and
used by that name in {opt nodeocov()}/{opt nodeicov()}/{opt nodecov()}/{opt nodematch()}/{opt simcov()} (or {opt egox()}/{opt altx()}/{opt samex()}/{opt simx()}), e.g.
{cmd:tvcov(a1 a2 a3) egox(a) simx(a)}. Centred by the mean of all values, as RSiena. No missing values; also with {opt behavior()} (network covariate effects; not as behavior
covariates), also with two-mode networks (nodeocov/nodeicov, egosqx/altsqx and the two-mode netx effects below), not with {opt interact()}; the {cmd:estat} commands:
{cmd:estat gof}, {cmd:simulate}, {cmd:importance} and {cmd:timetest} are not available after such a fit (r(198)); {cmd:estat convergence} is. See
{help nwsaom_remarks##tvcov:Time-varying covariates}{p_end}
{synopt:{opt actormode(#)}}Two-mode networks: the mode whose nodes are the actors (they choose their ties to the other mode, the events); 1 or 2, default 2 = the {it:rows} of the
affiliation matrix given to {cmd:nwset, bipartite}. Covariate effects in a two-mode network (native; the covariate is a variable on the nodes of one mode, other nodes
ignored): {cmd:egosqx()} (actors), {cmd:altsqx()} (events),
{cmd:netx(altindist2 totindist2 simegoindist2 sameegoindist2 crossxoutact samexcycle4 avgroupegox totgroupegox:}{it:var}{cmd:)} on the actor mode,
{cmd:netx(sameinxcycle4 homxoutact2:}{it:var}{cmd:)} on the event mode ({cmd:homxoutact2} needs {cmd:xparam(3)} for RSiena's default); a {cmd:tvcov()} covariate works in all of
them ({cmd:avgroupegox/totgroupegox} only with {cmd:tvcov()}, as in RSiena). RSiena's {cmd:sameXOutAct}/{cmd:diffXOutAct} cannot be evaluated by siena07 in a two-mode network and
are not offered. With {opt behavior()} the behavior belongs to the actors (one value per actor; the rows of the events are ignored) or, when its values are given for the events only (missing for every
actor),
to the events, as RSiena's behavior on the second node set: the actors change their ties to the events, the events change their behavior. The behavior of the events has RSiena's generic behavior
effects
({opt linear}, {opt quadratic}, {opt behshape()}, {opt behx()} and their endowment/creation versions) and acts on the network through {opt behaltx} and {opt netbeh(altsqx)} (the alter effects); the
effects tied to the direction of the
network ({opt avalt}, {opt avsim}, {opt behsim}, {opt behegox}) do not exist for it (r(198)), and it is not available with {opt ml}, {cmd:nwsaom bayes}, rate covariates, several behaviors or
{cmd:estat gof}/{cmd:simulate}. ({cmd:nwsaom multinet} takes a behavior of the events too; see there.) Missing ties of a two-mode network (a Stata missing value in the affiliation matrix, or a 0/1 {it:na} x {it:ne} matrix per wave in {opt missnet()}, one row per actor
and one column per event) are treated as RSiena treats them: imputed for the simulation, left out of the statistics; also with {opt ml} and {cmd:nwsaom bayes}.
See {help nwsaom_remarks##twomode:Two-mode networks}{p_end}

{syntab:Baseline network effects}
{synopt:{opt endow(effects)}}Endowment role (RSiena effect type "endow": the effect counts only for tie/value withdrawals). {it:effects} is a list of
{bf:outdegree reciprocity transties cycle4 gwesp balance transtrip cycle3 transmedtrip transrectrip inpop outpop inact outactsqrt indegpopularity outpopularity outactivity inactivity}
(network; the degree effects follow RSiena's inPop, outPop, inAct, outActSqrt, inPopSqrt, outPopSqrt, outAct, inActSqrt split, the creation statistic of the ego-activity ones on
the start-network degrees as RSiena does; {bf:gwesp} takes its decay from {opt gwesp(#)}, which with {opt endow()}/{opt creation()} gives the parameter and not an evaluation role)
and {bf:linear quadratic avalt avsim} (behavior). An effect named in {it:both} {opt endow()} and {opt creation()} is split into its two roles and takes the place of the plain
effect; naming it in only one list, or also giving the plain effect, is an error. The long option pairs below ({opt outdegreeendow}/{opt outdegreecreation},
{opt reciprocityendow}/..., {opt transtiesendow}/..., {opt linearendow}/...) are the same thing. Example:
{cmd:nwsaom, waves(w1 w2 w3) outdegree reciprocity endow(transties) creation(transties)}. See {help nwsaom_remarks##endowcreation:Endowment/creation functions} in
nwsaom_remarks{p_end}
{synopt:{opt endow(eff:var)}}Covariate effects are split per variable: {cmd:endow(altx:alc) creation(altx:alc)} (effect {cmd:egox}, {cmd:altx},
{cmd:samex}, {cmd:simx} or {cmd:nodecov}, a colon, the variable; the same token in both options). The split takes the place of the plain effect for
that variable (do not also give it in {opt altx()}); coefficients {cmd:altxendow_alc}, {cmd:altxcreation_alc}. No missing values in the covariate (r(198)){p_end}
{synopt:{opt creation(effects)}}Creation role (RSiena effect type "creation": the effect counts only for new ties / value gains); see {opt endow()}{p_end}
{synopt:{opt outdegree}}Outdegree (density) effect, evaluation-function role; {bf:required} in every model UNLESS {opt outdegreeendow}/{opt outdegreecreation} are given instead{p_end}
{synopt:{opt degree}, {opt density}}RSiena's names of the same effect (for a non-directed network the effect is the degree of an actor); the coefficient is labelled as typed, and only one of the three
may be given{p_end}
{synopt:{opt outdegreeendow}}Outdegree effect, ENDOWMENT (tie-withdrawal) role - splits outdegree's own contribution so it fires only on ties that are REMOVED between waves; must
be given together with {opt outdegreecreation}, and not combined with plain {opt outdegree} (all three roles together are exactly collinear). {bf:Currently refused}: the endowment
and creation statistics (lost and gained ties) add up to the rate's distance statistic, so with the rate estimated the model is not identified (RSiena reports a singular covariance
matrix for it too). See {help nwsaom_remarks##endowcreation:Endowment/creation functions} in nwsaom_remarks{p_end}
{synopt:{opt outdegreecreation}}Outdegree effect, CREATION (new-tie) role - the mirror of {opt outdegreeendow}, firing only on ties that are ADDED between waves; must be given together with it{p_end}
{synopt:{opt reciprocity}}Reciprocated-tie effect, evaluation-function role{p_end}
{synopt:{opt reciprocityendow}}Reciprocity effect, ENDOWMENT role - same mechanism/rules as {opt outdegreeendow}, applied to reciprocity instead, with
{opt outdegree}. Works with {opt waves()}, {opt present()} and {opt missnet()}, and with co-evolution ({opt behavior()}; native plugin preferred, Mata
fallback available). See {help nwsaom_remarks##endowcreation:Endowment/creation functions} in nwsaom_remarks{p_end}
{synopt:{opt reciprocitycreation}}Reciprocity effect, CREATION role - the mirror of {opt reciprocityendow}; must be given together with it{p_end}
{synopt:{opt transtiesendow}}Transitive ties ({opt transties}), ENDOWMENT role (RSiena: transTies, type endow) - the effect counts only for tie
withdrawals, and its statistic is minus the number of lost ties that had a two-path in the start network; must be given together with
{opt transtiescreation} and not with plain {opt transties}. Works with {opt waves()}, {opt present()} and {opt missnet()} and {opt behavior()}; not
with {opt symmetric}{p_end}
{synopt:{opt transtiescreation}}Transitive ties, CREATION role - counts only new ties; its statistic is the number of gained ties that have a two-path in the end network; must be given together with
{opt transtiesendow}{p_end}

{marker covariate_options}{...}
{syntab:Node covariate effects}
{synopt:{opt absdiffx(varlist)}}Absolute difference of a covariate between sender and receiver, |x_j - x_i| (RSiena {cmd:absDiffX}); one effect per variable. Missing values: ties with a missing value
are skipped in the statistic (RSiena).{p_end}
{synopt:{opt egoxaltx(varlist)}}Product of sender and receiver values of a (centred) covariate, x_i * x_j (RSiena {cmd:egoXaltX}); one effect per variable. Missing values: ties with a missing value
are skipped in the statistic (RSiena).{p_end}
{synopt:{opt diffx(varlist)}}RSiena {cmd:diffX}: sum over ties of x_j - x_i (centred covariate){p_end}
{synopt:{opt higher(varlist)}}RSiena {cmd:higher}: sum over ties of 1 if x_i > x_j (0.5 if equal, as RSiena){p_end}
{synopt:{opt egosqx(varlist)}}RSiena {cmd:egoSqX}: sum over ties of x_i^2{p_end}
{synopt:{opt altsqx(varlist)}}RSiena {cmd:altSqX}: sum over ties of x_j^2{p_end}
{synopt:{opt samexrecip(varlist)}}RSiena {cmd:sameXRecip}: number of reciprocated ties between actors with the same value (counted per tie){p_end}
{synopt:{opt simrecipx(varlist)}}RSiena {cmd:simRecipX}: similarity (as {opt simx}) summed over reciprocated ties{p_end}
{synopt:{opt dyadcov(matnames)}}Dyadic covariate (RSiena's {cmd:X} effect): each name is a Stata {it:n} x {it:n} matrix (rows and columns in the node order of the waves) whose
value x_ij enters an actor's utility for the tie i -> j. Centred by the mean of its non-missing off-diagonal cells (not with {opt nocenter}); missing cells ({bf:.}) count as 0
after centring and are left out of the statistic, as in RSiena. One effect and coefficient ({cmd:dyadcov_}{it:name}) per matrix; constant over time. In a two-mode network the matrix has one row per
actor and one column per event (in the node order of each mode), RSiena's bipartite dyadic covariate, centred by the mean of all its cells ({opt dyadcovrecip()} does not exist there). Uses {it:n}
native attribute
columns per matrix (Stata variable limit). Not combinable with {opt interact()}{p_end}
{synopt:{opt dyadcovrecip(matnames)}}RSiena's {cmd:XRecip}: the same matrices, but the value counts only when the reverse tie j -> i exists{p_end}
{synopt:{opth nodematch(varlist)}}Homophily on categorical node attributes (exact match), one effect per variable - RSiena alias {opt samex()}. A string variable is accepted here and in the other
effects that compare categories (the {it:same*}, {it:hom*}, {it:jump*} and {cmd:unequalx} effects and {opt groups()}): it is encoded for the fit and put back afterwards (needs nwcommands
3.20.1). Effects that use the values as numbers stop with an error for a string variable{p_end}
{synopt:{opth nodecov(varlist)}}Continuous covariate main effect (sum over sender's and receiver's own values), one effect per variable{p_end}
{synopt:{opth nodeicov(varlist)}}Alter (receiver) covariate effect - RSiena's own "altX", one effect per variable - RSiena alias {opt altx()}{p_end}
{synopt:{opth nodeocov(varlist)}}Ego (sender) covariate effect - RSiena's own "egoX", one effect per variable - RSiena alias {opt egox()}{p_end}

{synoptline}
{p2colreset}{...}

{synoptset 23 tabbed}{...}
{synopthdr}
{synoptline}
{marker structural_options}{...}
{syntab:Structural network effects}
{synopt:{opt indegpopularity}}Indegree popularity, sqrt-transformed ("preferential attachment" toward already-popular alters){p_end}
{synopt:{opt outpopularity}}Outdegree popularity, sqrt-transformed (RSiena's outPopSqrt as documented; see {help nwsaom_remarks##nwsaom_interaction:the note on RSiena's default}){p_end}
{synopt:{opt outactivity}}Outdegree activity, squared (concentrates out-ties on already-active senders){p_end}
{synopt:{opt inpop}}RSiena {cmd:inPop}: indegree popularity, sum of squared indegrees (evaluation role; actor i's term is the sum over its ties of the alter's indegree). Compare {opt indegpopularity}
(inPopSqrt){p_end}
{synopt:{opt outpop}}RSiena {cmd:outPop}: outdegree popularity, sum over ties of the alter's outdegree{p_end}
{synopt:{opt inact}}RSiena {cmd:inAct}: indegree activity, sum of own outdegree x own indegree (same total statistic as {opt outpop}, so the pair is not identified: RSiena accepts it with arbitrary
estimates, {cmd:nwsaom} refuses it){p_end}
{synopt:{opt outactsqrt}}RSiena {cmd:outActSqrt}: sum of outdegree^1.5{p_end}
{synopt:{it:default parameters}}The options that take a parameter {it:#} may be written without it, as in RSiena where an effect included without {cmd:parameter} takes its default, or as
{it:option}{cmd:(default)}: {opt gwesp}, {opt gwespfb}, {opt gwespbf}, {opt gwespbb}, {opt gwesprr}, {opt gwdspff}, {opt gwdspfb} take the decay 0.69 (RSiena's parameter 69), {opt outtrunc},
{opt outmore}, {opt outthreshold}, {opt outinv}, {opt outsqinv} take 1, {opt avdeg} takes 2. For example {cmd:nwsaom, waves(w1 w2 w3) outdegree reciprocity gwesp outtrunc} is
{cmd:gwesp(.69) outtrunc(1)}. The expanded options are the ones stored in {cmd:e(cmdline)}. A bare {opt gwesp} inside {opt endow()} or {opt creation()} is the role list; the parameter of the split
effect is then given by {opt gwesp} or {opt gwesp(#)} outside the lists. The effects of {opt ownx()} that have a parameter take their RSiena default when the {cmd::}{it:#} is left out{p_end}
{synopt:{opt outtrunc(#)}}RSiena {cmd:outTrunc}: sum over actors of min(outdegree, #); one term per value given, # a positive integer{p_end}
{synopt:{opt outmore(#)}}RSiena {cmd:outMore}: sum over actors of max(outdegree - #, 0){p_end}
{synopt:{opt outthreshold(#)}}RSiena {cmd:outThreshold}: number of actors with outdegree greater than #{p_end}
{synopt:{opt outinv(#)}}RSiena {cmd:outInv}: sum over actors of 1/(outdegree + #), # at least 1{p_end}
{synopt:{opt outsqinv(#)}}RSiena {cmd:outSqInv}: sum over actors of 1/((outdegree + #)(outdegree + # + 1)){p_end}
{synopt:{opt gwdspff(#)}}RSiena {cmd:gwdspFF}: geometrically weighted dyadwise shared partners, sum over ordered pairs of the weight of the number of
two-paths i->k->j; # is the decay (RSiena's parameter / 100, e.g. 0.69). Copied from RSiena exactly (its simulation contribution only changes the
ego's own row){p_end}
{synopt:{opt gwdspfb(#)}}RSiena {cmd:gwdspFB}: as {opt gwdspff()} for common out-neighbours i->k<-j{p_end}
{synopt:{opt between}}RSiena {cmd:between}: betweenness, the number of open two-paths h->i->j (no tie h->j). Copied from RSiena exactly{p_end}
{synopt:{opt gwespfb(#)}, {opt gwespbf(#)}, {opt gwespbb(#)}, {opt gwesprr(#)}}RSiena {cmd:gwespFB}, {cmd:gwespBF}, {cmd:gwespBB}, {cmd:gwespRR}:
geometrically weighted edgewise shared partners over ties i->j, with the shared partners being common out-neighbours (FB), common in-neighbours (BF),
two-paths j->h->i (BB) or actors with mutual ties to both (RR); # is the decay (RSiena's parameter / 100, e.g. 0.69). {opt gwesp(#)} is gwespFF{p_end}
{synopt:{opt nbrdist2}, {opt dblnbrdist2}}RSiena {cmd:nbrDist2} (number of actors at distance two from some actor, i.e. reached by at least one
two-path and not a direct tie) and {cmd:nbrDist2twice} (at least two two-paths; the option is {opt dblnbrdist2} because Stata's {cmd:syntax} rejects
option names with a digit followed by letters). Copied from RSiena exactly (its simulation contribution only follows the ego's row){p_end}
{synopt:{opt sqrtcycle4}}RSiena {cmd:cycle4} (= {cmd:sharedPop}, the same effect) with parameter 2: square root of the three-paths, copied from RSiena exactly{p_end}
{synopt:{opt recipop}}RSiena {cmd:reciPop}: sum over ties of the alter's reciprocal degree (its number of mutual ties). Copied from RSiena exactly, including that its simulation uses a contribution
that is not the change of this statistic{p_end}
{synopt:{opt recipopsqrt}}RSiena {cmd:reciPopSqrt}: as {opt recipop} with the square root of the reciprocal degree{p_end}
{synopt:{opt reciact}}RSiena {cmd:reciAct}: sum over ties of the sender's reciprocal degree (copied exactly, as {opt recipop}){p_end}
{synopt:{opt reciactsqrt}}RSiena {cmd:reciAct} with parameter 2: the square root of the sender's reciprocal degree{p_end}
{synopt:{opt inactivity}}Indegree activity, sqrt-transformed{p_end}
{synopt:{opt transtrip}}Transitive triplets (weighted count of transitive closures i->j via existing two-paths){p_end}
{synopt:{opt transmedtrip}}Transitive mediated triplets: for each tie i->j, the number of other actors with an incoming tie to both i and j (RSiena's own "transMedTrip") - a distinct measure of shared
incoming ties from `transtrip'{p_end}
{synopt:{opt cycle3}}Directed 3-cycles (i->j->h->i){p_end}
{synopt:{opt cycle4}}Directed four-cycles effect: a directed three-path i->h<-k->j, closed by the tie
	i->j itself (RSiena's own "four cycles" effect). Base/fixed (non-sqrt) parameterization only{p_end}
{synopt:{opt transties}}Existence-indicator triadic closure - simpler, more robust alternative to {opt transtrip} (RSiena's own "transTies"); no parameter{p_end}
{synopt:{opt balance}}Structural balance effect (RSiena's own {cmd:balance}); no user-supplied parameter - the "balanceMean" constant is computed automatically from the observed wave data{p_end}
{synopt:{opt isolatenet}}Counts actors with BOTH indegree and outdegree exactly 0, true isolates (RSiena's own "network-isolate"); no parameter{p_end}
{synopt:{opt outiso}}Counts actors with outdegree exactly 0, regardless of indegree (RSiena's own "out-isolate"); no parameter{p_end}
{synopt:{opt antiiso}}Counts actors with indegree>=1 AND outdegree=0, a "pure receiver" (RSiena's own "anti isolates"); no parameter{p_end}
{synopt:{opt antiiniso}}Counts actors with indegree>=1, the complement of an in-isolate (RSiena's own "anti in-isolates"); no parameter{p_end}
{synopt:{opt antiiniso2}}Counts actors with indegree>=2 (RSiena's own "anti in-near-isolates"); no parameter{p_end}
{synopt:{opt inplus3}}Counts actors with indegree>=3 (RSiena's own "in3Plus", same effect family as {opt antiiniso}/{opt antiiniso2} with a higher threshold); no parameter{p_end}
{synopt:{opt isolatepop}}For each actor, counts its own ties to alters with indegree exactly 1 and outdegree 0 (RSiena's own "isolate - popularity"); no parameter{p_end}
{synopt:{opt transrectrip}}Like {opt transtrip}, but only counting two-paths i->j->h whose final leg j->h is itself reciprocated (RSiena's own "transitive reciprocated triplets"); no parameter{p_end}
{synopt:{opt outoutass}}Actors with high outdegree preferentially tie to other high-outdegree actors, default/non-sqrt parameterization only (RSiena's own "out-out degree assortativity"); no
parameter{p_end}
{synopt:{opt ininass}}The {opt outoutass} sibling using indegree instead, default/non-sqrt parameterization only (RSiena's own "in-in degree assortativity"); no parameter{p_end}
{synopt:{opt outinass}}Actors with high outdegree preferentially tie to actors with high indegree, default/non-sqrt parameterization only (RSiena's own "out-in degree assortativity"); no
parameter{p_end}
{synopt:{opt inoutass}}Actors with high indegree preferentially tie to actors with high outdegree, default/non-sqrt parameterization only (RSiena's own "in-out degree assortativity"); no
parameter{p_end}
{synopt:{opt gwesp(real)}}Geometrically weighted edgewise shared partners (OTP-directed), fixed decay - argument is the DIRECT decay value (Statnet's
own {opt gwesp(decay=)} scale), NOT RSiena's own "parameter" (RSiena's own value is 100x this one - RSiena {cmd:gwespFF(69)} = {opt gwesp(.69)}
here){p_end}

{synoptline}
{p2colreset}{...}

{synoptset 22 tabbed}{...}
{synopthdr}
{synoptline}
{marker interaction_options}{...}
{syntab:Interaction effects}
{synopt:{opt interact(effect1#effect2[#effect3] [effect4#effect5 ...])}}Two- or three-way interaction (RSiena's {cmd:includeInteraction()}) of network effects already in the model
as main effects, with its own coefficient; its contribution to a ministep is the product of the components' contributions. Several interactions may be listed. The effects allowed
follow RSiena's rule: each effect is an ego effect ({opt egox()}, {opt inactivity}, {opt isolatenet}, {opt isolatepop}), a dyadic effect ({opt outdegree}, {opt reciprocity},
{opt samex()}, {opt altx()}, {opt nodecov()}, {opt simx()}, {opt gwesp()}, {opt outpopularity}, {opt inoutass}) or another effect ({opt transtrip}, {opt transmedtrip},
{opt transrectrip}, {opt cycle3}, {opt cycle4}, {opt transties}, {opt balance}, {opt indegpopularity}, {opt outactivity}, {opt outiso}, {opt outoutass}, {opt outinass},
{opt ininass}), in directed, non-directed and two-mode networks (a two-mode network: {opt egox()}, {opt altx()}, {opt outdegree} ...); two effects need an ego effect or two dyadic effects, three
effects two ego effects or only ego and dyadic effects. Interactions RSiena accepts but cannot compute
are refused too: {opt outiso} and {opt isolatenet} only with {opt egox()} (and {opt outdegree}), and the anti-isolate effects not at all. A covariate effect given for several
variables is named by its coefficient name, e.g. {cmd:interact(samex_smoke1#egox_alcohol1)} (either spelling, {cmd:nodematch_smoke1} or {cmd:samex_smoke1}); with one variable the
effect type alone works ({cmd:interact(samex#egox)}). Coefficients are named interact_{it:A}_{it:B}, or ix_{it:A}_{it:B} when that is longer than 32 characters; RSiena's name is in
{bf:e(rsiena_labels)} and listed under the table with {opt detail}. Interactions of behavior effects are given in {opt beheff()} (see there). See
{help nwsaom_remarks##nwsaom_interaction:Interaction effects} in
nwsaom_remarks{p_end}

{marker alias_options}{...}
{syntab:RSiena naming aliases}
{synopt:{opth simcov(varlist)}}Covariate similarity effect, 1 - |x_i - x_j|/range minus its mean over all pairs (RSiena's simX), one effect per variable - RSiena alias {opt simx()}{p_end}
{synopt:{opth egox(varlist)}}RSiena naming alias for {opt nodeocov()} - identical effect, coefficient label follows this spelling{p_end}
{synopt:{opth altx(varlist)}}RSiena naming alias for {opt nodeicov()} - identical effect, coefficient label follows this spelling{p_end}
{synopt:{opth samex(varlist)}}RSiena naming alias for {opt nodematch()} - identical effect, coefficient label follows this spelling{p_end}
{synopt:{opth simx(varlist)}}RSiena naming alias for {opt simcov()} - identical effect, coefficient label follows this spelling{p_end}

{synoptline}
{p2colreset}{...}

{synoptset 26 tabbed}{...}
{synopthdr}
{synoptline}
{marker coev_options}{...}
{syntab:Behavior co-evolution effects}
{synopt:{opth behavior(varlist)}}Co-evolution: one bounded-integer behavior variable (several behaviors: {cmd:behavior(a1 a2 a3 : linear avalt | s1 s2 s3 : linear)}, see
{help nwsaom_remarks##multibeh:Several behaviors}), ONE Stata variable name per wave, same temporal order as {opt wave1()}/{opt wave2()} or {opt waves()} (e.g. two waves:
{cmd:behavior(b1 b2)}; three: {cmd:behavior(b1 b2 b3)}). Requires {opt linear}. A SECOND dependent variable evolving jointly with the network - see
{help nwsaom_remarks##coev:Co-evolution} in nwsaom_remarks{p_end}
{synopt:{opt linear}}Behavior linear shape effect (RSiena's own baseline behavior effect), evaluation-function role; {bf:required} whenever
{opt behavior()} is specified UNLESS {opt linearendow}/{opt linearcreation} are given instead, matching {opt outdegree}'s own required-baseline role
on the network side{p_end}
{synopt:{opt linearendow}}Behavior linear effect, ENDOWMENT (loss/decrease) role - splits the linear effect's downward direction into its own parameter; must be given together with
{opt linearcreation}, and not combined with {opt linear} (all three roles together are exactly collinear). {bf:Currently refused}: the two statistics (decreases and increases) add
up to the behavior rate's distance statistic, so with the behavior rate estimated the model is not identified (RSiena reports a singular covariance matrix for it too); use
{opt linear}. See {help nwsaom_remarks##endowcreation:Endowment/creation functions} in nwsaom_remarks{p_end}
{synopt:{opt linearcreation}}Behavior linear effect, CREATION (gain/increase) role - the upward-direction counterpart to {opt linearendow}; must be given together with it{p_end}
{synopt:{opt quadratic}}Behavior quadratic shape effect; requires {opt behavior()}, not combinable with {opt quadraticendow}/{opt quadraticcreation}{p_end}
{synopt:{opt quadraticendow} {opt quadraticcreation}}Behavior quadratic effect split into its ENDOWMENT/CREATION roles - same mechanism/rules as
{opt linearendow}/{opt linearcreation} (must be given together, not combined with plain {opt quadratic}), applied to the quadratic shape effect
instead; independent of whichever baseline role ({opt linear} or {opt linearendow}/{opt linearcreation}) is in use{p_end}
{synopt:{opt avalt}}Behavior "average alter" influence effect - own value moves toward network neighbors' own average value; requires {opt behavior()}{p_end}
{synopt:{opt avaltendow} {opt avaltcreation}}{opt avalt} split into its ENDOWMENT/CREATION roles - same mechanism/rules as {opt linearendow}/{opt linearcreation}{p_end}
{synopt:{opt avsim}}Behavior "average similarity" influence effect - own value moves to maximize average similarity to network neighbors' own values, net of a data-derived centering constant; requires
{opt behavior()}{p_end}
{synopt:{opt avsimendow} {opt avsimcreation}}{opt avsim} split into its ENDOWMENT/CREATION roles - same mechanism/rules as {opt linearendow}/{opt linearcreation}{p_end}
{synopt:{opt behsim}}Network-side SELECTION effect on the co-evolving behavior (RSiena's {cmd:simX} with the dependent behavior, e.g. "drinking similarity"): actors prefer ties to
others whose CURRENT behavior value is similar to their own. Tie-level contribution 1 - |z_i - z_j|/range - simMean, with range and simMean the behavior's own (the same constants
{opt avsim} uses). Unlike {opt simcov()}, which reads a fixed covariate, the values change during the simulation as the behavior co-evolves. A network effect: its coefficient
appears among the network coefficients, after the other network effects. Requires {opt behavior()}; with several behaviors, {cmd:behsim} in the effect list of
a behavior selects on that behavior (coefficient {cmd:behsim} for the first behavior, {cmd:behsim_}{it:name} for the others){p_end}
{synopt:{opt behegox}, {opt behaltx}, {opt behegoplusalt}}Network-side SELECTION effects on the co-evolving behavior, RSiena's {cmd:egoX}, {cmd:altX} and {cmd:egoPlusAltX} with the
dependent behavior as the covariate ("alcohol ego", "alcohol alter", "alcohol ego and alt"): the tie contribution is the sender's, the receiver's or the sum of both CURRENT
behavior values minus the behavior's overall mean. As {opt behsim} the statistic uses the starting behavior and the simulation the live one. Network effects; require
{opt behavior()}; with several behaviors, in the effect list of the behavior that is the covariate (coefficients {cmd:behegox_}{it:name} ... for behaviors 2, 3, ...){p_end}
{synopt:{opt beheff(tokens)}}Behavior effects of network position, alters and similarity (RSiena's behavior-section effects of the network). A token {it:e1}{bf:#}{it:e2}[{bf:#}{it:e3}] of {bf:linear},
{bf:quadratic}, {bf:avalt} and {bf:avsim} is the interaction of two or three behavior effects (RSiena's {cmd:includeInteraction} on behavior effects; the components need not be in the model); its
coefficient is {cmd:beh_}{it:e1}{cmd:_x_}{it:e2}. {bf:linear#avalt} equals {bf:avalt}, so RSiena and nwsaom cannot tell them apart. Tokens:
{cmd:indeg outdeg recipdeg isolate outisolate} (ego's behavior times in-/out-/reciprocated degree, or indicator of being an in-/out-isolate),
{cmd:totalt avaltpop totaltpop maxalt minalt avrecalt totrecalt} (sum, popularity-weighted average/sum, maximum, minimum of the alters' behavior; average/sum over reciprocated
alters),
{cmd:totsim avatthigher avattlower totatthigher totattlower avsimpopalt totsimpopalt avsimpopego avinsim totinsim avinsimpopalt totinsimpopalt avsimrecip totsimrecip avsimrecpop totsimrecpop popalt}
{cmd:totpopalt avinalt totinalt}
(total similarity and the attraction-to-higher/lower, popularity-weighted and ego-popularity-weighted similarity variants). All 20 observed statistics equal siena07's targets,
estimates agree within noise for the identified effects. Requires {opt behavior()}; also allowed inside a {opt behavior(vars : ...)} group{p_end}
{synopt:{it:more beheff() tokens}}{cmd:avinsim totinsim avinsimpopalt totinsimpopalt avsimrecip totsimrecip avsimrecpop totsimrecpop popalt totpopalt avinalt totinalt avaltdist2 totaltdist2}
{cmd:avtaltdist2 totaaltdist2 avinaltdist2 totinaltdist2 avtinaltdist2 totainaltdist2}:
RSiena's (the last eight: avAltDist2, totAltDist2, avTAltDist2, totAAltDist2, avInAltDist2, totInAltDist2, avTInAltDist2, totAInAltDist2)  avInSim, totInSim, avInSimPopAlt,
totInSimPopAlt, avSimRecip, totSimRecip, avSimRecPop, totSimRecPop, popAlt, totPopAlt, avInAlt, totInAlt (in-/reciprocated-alter similarity and averages, popularity of the alters).
Estimates agree with siena07. Native only{p_end}
{synopt:{opt behfrom(varlist)}}Covariate main effects on the co-evolving behavior (RSiena's {cmd:effFrom}): for each numeric variable the behavior's tendency to be higher where the
covariate is higher (contribution = change x centred covariate; coefficient {cmd:beh_from_}{it:var}). Constant covariates or {opt tvcov()} covariates (use the stem; period {it:p}
takes wave {it:p}), the first behavior; missing values are set to the mean. The other behaviors of {opt behavior()} take their covariates in their own effect list, as {cmd:from:}{it:var}
(see {help nwsaom_remarks##multibeh:Several behaviors}); {cmd:from:}{it:var} in the list of the first behavior is the same as {opt behfrom()}. At most 16 different covariates in all behavior covariate
effects ({opt behfrom()}, {opt behx()}, {opt behavxalt()} ... and the covariate effects in the effect lists). Observed statistics and estimates equal siena07. Requires {opt behavior()}{p_end}
{synopt:{opt netx(effect:var ...)}, {opt xparam(#)}}Further covariate network effects, native only: {it:effect} is one of
{cmd:crossxoutact homxoutact2 outxmore indties transtripx jumpxtranstrip altdist2 totdist2 simdist2 simegodist2 sameegodist2 altindist2 totindist2 simegoindist2 sameegoindist2 homxtransrectrip}
{cmd:samextransrectrip diffxtransrectrip egoxaltxrecip samexcycle4 sameinxcycle4 avgroupegox totgroupegox}
(RSiena's crossXOutAct, homXOutAct2, outXMore, IndTies, transTripX, jumpXTransTrip, altDist2, totDist2, simDist2, simEgoDist2, sameEgoDist2, altInDist2, totInDist2, simEgoInDist2,
sameEgoInDist2, homXTransRecTrip, sameXTransRecTrip, diffXTransRecTrip, egoXaltXRecip, sameXCycle4, sameInXCycle4 - {opt xparam(1|2)} is their parameter -, avGroupEgoX,
totGroupEgoX - changing covariate or dependent behavior only) and {it:var} a numeric variable or a {opt tvcov()} stem (not for the three similarity versions). {opt xparam()} is
outXMore's c (default 1). homXOutAct2 needs categories 1, 2, .... The observed statistic is computed by the plugin itself. Directed and symmetric relations. Estimates agree with
siena07. With {opt netbeh()}: the same effects (except homxoutact2; the similarity versions simdist2 simegodist2 simegoindist2 use the behavior's range and similarity mean) with
the dependent behavior as the covariate{p_end}
{synopt:{opt netbeh(effects)}}Network effects with the {it:dependent behavior} as the covariate (RSiena's "a behavior variable" contexts): any of
{cmd:samex diffx higher egosqx altsqx samexrecip absdiffx egoxaltx samextranstrip diffxtranstrip homxtranstrip samexoutact diffxoutact samexreciact diffxreciact homxoutact altxoutact inpopx outpopx}
{cmd:inactx outactx samexinpop diffxinpop egoplusaltsqx diffsqx egodiffx althigheregox unequalx egolthresholdx egorthresholdx altlthresholdx altrthresholdx degabsdiffx degposdiffx degnegdiffx}.
The value is the behavior's current value minus its overall mean in the simulation and its value at the start of the period in the statistic (like {opt behsim}).
With several behaviors, {cmd:netbeh:}{it:effect} in the effect list of a behavior makes that behavior the covariate (for example
{cmd:behavior(a1 a2 a3 : linear avalt | s1 s2 s3 : linear avalt behsim netbeh:higher)}; coefficients {cmd:bv_}{it:effect}{cmd:_}{it:name} or
{cmd:natb_}{it:effect}{cmd:_}{it:name}); not with {opt groups()} for behaviors 2, 3, ...;
in a two-mode network {cmd:crossxoutact}, {cmd:avgroupegox} and {cmd:totgroupegox} (the behavior of the actors, read at the event's index within its mode as RSiena does, so at least as many
actors as events are needed) are available besides {cmd:egosqx altindist2 totindist2 simegoindist2 sameegoindist2 samexcycle4}; coefficients {cmd:bv_}{it:effect}. Estimates agree with
siena07. {bf:Native plugin only}{p_end}
{synopt:{opt behx(family:var ...)}}Behavior effects of the network x a covariate (RSiena's avXInAlt, totXInAlt, avXRecAlt, totXRecAlt, avSameXInAlt, totSameXInAlt, avSameXRecAlt,
totSameXRecAlt, avAltSameX, totAltSameX, avRecAltSameX, totRecAltSameX, avAltAltX, avSimAltX, totSimAltX, minXAlt, maxXAlt, degAbsContrX, degPosContrX, degNegContrX): {it:family}
is the lower-case effect name, {it:var} a numeric variable or a {opt tvcov()} stem, e.g. {cmd:behx(avsamexinalt:sex maxxalt:age)}; shares the covariate slots (at most 16 different
covariates) with {opt behfrom()}. With several behaviors {opt behx()} is the first behavior's; the other behaviors write {it:family}{cmd::}{it:var} in their own effect list, for
example {cmd:behavior(a1 a2 a3 : linear avalt | s1 s2 s3 : linear avalt avxinalt:sex maxxalt:age)}. {it:var} may also be {cmd:beh2}, {cmd:beh3}, ...: another {it:co-evolving behavior} of {opt behavior()} as the covariate
(the statistics read its start-of-period values, the ministeps its current values; same for {opt behfrom()}, {opt behavxalt()} ...). Coefficients {cmd:beh_}{it:family}{cmd:_}{it:var}.
Estimates agree with siena07. {bf:Native plugin only}{p_end}
{synopt:{opt tvdyadcov(stem ...)} {opt tvdyadcovrecip(stem ...)} {opt tvdyadx(effect:stem ...)}}Changing dyadic covariates (RSiena varDyadCovar): the
matrices {it:stem}1 ... {it:stem}P (Stata matrices, P = waves - 1, the matrix of period p is the one of the period's start wave) for {opt dyadcov} /
{opt dyadcovrecip} (centred by the overall mean, as RSiena; with {opt groups()} each group is centred by the mean of its own matrices) and for the {opt dyadx()} effects (raw). With {opt groups()} the matrices cover all actors
and only the cells within a group are used; the matrix of a period is the one of its start wave in the group. Directed and symmetric relations. Statistics and
estimates agree with siena07{p_end}
{synopt:{opt history} [{opt historydecay(#)}] [{opt historystatic}]}Relational history (nwsaom only, no RSiena effect): a creation effect for a tie
i->j that existed before. Its value for an absent tie is exp(-{it:lambda} x age) if i->j was present earlier and 0 if never; age is the time since the tie was
last present, in periods ({it:lambda} = {opt historydecay()}, default 0: "was tied before"; half-life ln(2)/{it:lambda}). The memory comes from the observed
waves (a tie last observed at wave L, absent at the start wave m of the period, is taken to have ended midway between L and L + 1: age (m - L) - 0.5; a missing
value counts as no tie) and is updated during the simulation when a ministep dissolves a tie; such a tie starts at age 0.5, as an observed ending. The statistic (the
target) is the creation statistic with the
memory at the start of the period: the sum of the values over the ties gained in the period. {opt historystatic} freezes the memory at the start of the period
(a tie present at the start then has value 0): this is RSiena's X(creation) of the start-of-period memory matrix as a changing dyadic covariate
(varDyadCovar, centered = FALSE), and its statistics and estimates agree with siena07. {it:lambda} is fixed; to choose it, fit a grid of values and compare
(for example the convergence and the fit). Needs {opt waves()} with at least three waves (with two waves there is no memory: not identified). With the
dynamic version and {opt historydecay()} > 0 the fit is unconditional (the time within the period is needed). With structural codes 10/11 in the
waves (or {opt structural()}) a structural one counts as a tie and a structural zero as no tie in the memory; dyads fixed in a period are not
alternatives, and the target uses the end network with the dyads that are structural at the start of the period at their start value, as RSiena.
With {opt groups()} each group's memory comes from its own waves only (each group's first period starts without memory). One directed one-mode
network, network-only, Method of Moments: not with {opt behavior()}, {opt ml}, {cmd:nwsaom bayes}, non-directed or two-mode networks, composition
change, {opt settings}, {opt gmm()} or in {opt interact()}. Coefficient {cmd:history}. {bf:Native plugin only}{p_end}
{synopt:{opt historybuild(#)} {opt historysimweight(#)}}Settings of the memory used by {opt history} and {opt historygwesp()}. {opt historybuild(#tau)},
# >= 0, default 0, weighs the memory of a tie by the duration d of its last episode, (1 - exp(-d/{it:tau})) exp(-{it:lambda} x age): short ties leave little
memory. An observed episode is the run of consecutive waves k..L at which the tie was observed (a missing value ends a run); with the midpoint convention it
began at k - 0.5 and ended at L + 0.5, so d = L - k + 1. In the simulation, d is the time from the tie's creation to its dissolution; a tie present at the
start of the period continues its observed duration. {opt historystatic} uses the observed d. {opt historysimweight(#w)}, 0 <= # <= 1, default 1,
sets the dynamic memory to w x (the live memory, updated and ageing within the period) + (1 - w) x (the memory at the start of the period, frozen as
with {opt historystatic}); {opt historybuild()} applies to both. w = 1 is the dynamic version, w = 0 is {opt historystatic} exactly (and is estimated
conditionally like it). It is a fixed setting for a sensitivity analysis, not estimated: the target statistic only sees the start-of-period memory, so w
would be weakly identified.{p_end}
{synopt:{opt historygwesp(#)}}Relational history through third parties ("my ex's friends", nwsaom only): a creation effect for a tie i->j that weighs the
2-paths i -> h -> j whose first leg is a former tie of i (memory value M_ih, as for {opt history}, absent now) and whose second leg h->j is a current
tie, geometrically discounted as {opt gwesp()}: exp(# ) (1 - (1 - exp(-#))^w) with w = sum over h of M_ih x_hj; # = alpha > 0. It shares the memory
with {opt history} ({opt historydecay()}, {opt historystatic}, the same requirements and refusals) and can be used with or without it. With
{opt historystatic} and a large alpha (linear weight) it is RSiena's WXX(creation) of the start-of-period memory matrix, and its statistics and
estimates agree with siena07. Coefficient {cmd:historygwesp}. {bf:Native plugin only}{p_end}
{synopt:{opt netx(samexv:v1:v2) netx(samexvinpop:v1:v2[:#])}}RSiena's sameXV, sameXVInPop (= sameXVInPop2) for two integer category covariates (0 .. 20, uncentred); part of {opt netx()}. Estimates
agree with siena07{p_end}
{synopt:{opt settings}}RSiena's settings model (createSettings): universal and primary setting steps, one universal and one primary rate per period, no basic rate; network only, unconditional,
native; not combined with {opt ml}, behaviors, rate covariates, {opt symmetric}, missing data, structural zeros, {opt groups} or {opt endow}. The setting-size effects are requested through
{opt ownx()}: {cmd:settingsizeact settingsizeactsqrt settingsizeactlog settingsizeactinv settingoppact settingoppactsqrt settingoppactlog}
{cmd:settinglogcreationact settingoppactd settingoppactsqrtd settingoppactlogd settinglogcreationactd} (RSiena settingSizeAct ... settingLogCreationActD); they need
{opt settings}. Example: {cmd:nwsaom, wave1(w1) wave2(w2) outdegree reciprocity settings}{p_end}
{synopt:{opt ownx(effect[:#] ...)}}Own-network effects without a covariate (native; also {cmd:outinass[:2]} {cmd:outoutass[:2]} {cmd:ininass[:2]}
{cmd:inoutass[:2]} (RSiena outInAss, outOutAss, inInAss, inOutAss; default parameter 2 = square roots, :1 = plain products); also the primary-setting effects
{cmd:primary primcompress nonpcompress primdegact primdegactlog primdegactsqrt primdegactinv primdegactdiff primdegactdiffsqrt}, {cmd:inpopdya[:2]} (inPop_dya), {cmd:inisdegree},
{cmd:instructeq} (inStructEq) and {cmd:densetriads[:5|6]}; {cmd:primcompress}[{cmd::}{it:#}] has default parameter 10, as in RSiena, and acts only for actors
whose primary setting exceeds their outdegree by more than {it:#}: if estimation diverges, try a smaller value, e.g. {cmd:primcompress:5}, and report the value used; also in two-mode and non-directed
networks, together with {cmd:gwdspfb()}, {cmd:avdeg()} and
{cmd:outtrunc()}/{cmd:outmore()}/{cmd:outthreshold()} there): {cmd:jin jout transtrip1 transtrip2 transrectrip2 transtripfr transtripfe transtripee outpopmore:}{it:#}
{cmd:outpopsqrtmore:}{it:#} {cmd:outpopthreshold:}{it:#} (RSiena Jin, Jout, transTrip1, transTrip2, transRecTrip2, transTrip.FR/FE/EE, outPopMore, outPopSqrtMore, outPopThreshold)
and the ego degree effects {cmd:outactego[:2] outactmoreego:}{it:#} {cmd:outactsqrtmoreego:}{it:#} {cmd:outmoreego:}{it:#}
{cmd:divoutego[:2] inactego[:2] divinego[:2] reciactego[:2]} (RSiena's *_ego forms; parameter 2 = square root). {cmd:outpopmore}, {cmd:outpopsqrtmore} and {cmd:outpopthreshold}
need a parameter of at least 1 (the default; RSiena stops with an error below 1). Statistics and estimates agree with siena07{p_end}
{synopt:{opt dyadx(effect:matrix ...)}}Network effects of a constant dyadic covariate W (RSiena's WWX, cyWWX, InWWX, OutWWX, WXX, XWX, XWX1, XWX2,
XXW): {it:effect} is the lower-case name, {it:matrix} a Stata {it:n} x {it:n} matrix used {bf:raw} (not centred, missing cells = 0), e.g.
{cmd:dyadx(xwx:DM wwx:DM)}. {cmd:wxzx:}{it:W}{cmd::}{it:Z} is RSiena's WXZX, the closure of the paths i -W-> h -X-> k -Z-> j by the tie i -> j, with two matrices.
In a two-mode network the available effects are {cmd:wxx} (a matrix among the actors, {it:na} x {it:na}), {cmd:xwx xwx1 xwx2} (a matrix among the events) and {cmd:wxzx:}{it:W}{cmd::}{it:Z}
(W among the actors, Z among the events). Coefficients {cmd:nat_}{it:effect}{cmd:_}{it:matrix}. Observed statistics and estimates agree with siena07.
{bf:Native plugin only}{p_end}
{synopt:{opt behshape(effect[:#] ...)}}RSiena's further behavior shape effects (native): {cmd:quad_cc} and {cmd:quad_nc} (centred / non-centred quadratic shape - use
them {it:instead of} {cmd:quadratic}), {cmd:threshold:}{it:#}, {cmd:simallnear:}{it:#} (default 2), {cmd:simallfar:}{it:#} (default 4), {cmd:avgroup}[{cmd::}{it:#}],
{cmd:totgroup}[{cmd::}{it:#}] (default parameter 1), {cmd:constant} (minus the sum of the absolute changes: equal to minus the behavior rate statistic, so the fit stops with a
singular Jacobian). Coefficients {cmd:beh_}{it:effect}[{cmd:(}{it:#}{cmd:)}]. Estimates agree with siena07{p_end}
{synopt:{opt behnet2(effect[:#] ...)}}Further RSiena behavior effects of the network (native):
{cmd:indegavgroup[:}{it:#}{cmd:] indegtotgroup[:}{it:#}{cmd:] avaltcc totaltcc avinaltdist2nc totinaltdist2nc avtinaltdist2nc totainaltdist2nc avinsimdist2 totinsimdist2}
{cmd:totgwdspffalt[:}{it:#}{cmd:] totgwdspfbalt[:}{it:#}{cmd:] totgwdspffaltnc[:}{it:#}{cmd:] totgwdspfbaltnc[:}{it:#}{cmd:] varalt avsimvaralt behdensetriads[:5|6] simdensetriads[:5|6]}
(RSiena indegAvGroup, indegTotGroup, avAlt_cc, totAlt_cc, avInAltDist2_nc, totInAltDist2_nc, avTInAltDist2_nc, totAInAltDist2_nc, avInSimDist2, totInSimDist2, totGwdspFFAlt,
totGwdspFBAlt and the _nc versions; the number is RSiena's effect parameter: centring value of the group effects (default 1), gwdsp weight (default 69)). Estimates agree with
siena07{p_end}
{synopt:{opt tvbehw(family:stem ...)}}The same ten effects with a changing dyadic covariate (RSiena varDyadCovar): the Stata matrices {it:stem}1 ... {it:stem}(waves-1), one per period (native). May be
combined with {opt behw()}; estimates agree with siena07{p_end}
{synopt:{opt behw(family:matrix ...)}}Behavior effects of the network x a constant dyadic covariate W (RSiena's avAltW, totAltW, avInAltW, totInAltW, avWAlt, totWAlt, avWInAlt,
totWInAlt, avSimW, totSimW): {it:family} is the lower-case effect name, {it:matrix} a Stata {it:n} x {it:n} matrix (centred like {opt dyadcov()}), e.g.
{cmd:behw(avsimw:DM totaltw:DM)}; at most 8 different matrices. Coefficients {cmd:beh_}{it:family}{cmd:_}{it:matrix}. Observed statistics and estimates agree with siena07; avAltW
and avSimW with parameter 2 (RSiena's default) are unstable in siena07 as well when the weights nearly sum to zero. {bf:Native plugin only}{p_end}
{synopt:{opt behwparam(#)}}RSiena's effect parameter of avAltW, avInAltW and avSimW: 2 (default, the denominator is the sum of the weights) or 1 (the number of alters); the names then carry
{cmd:_p1}{p_end}
{synopt:{opt outrate}, {opt inrate}, {opt reciprate}, {opt outrateinv}, {opt inrateinv}, {opt reciprateinv}, {opt outratelog}, {opt inratelog}, {opt recipratelog}}Structural rate
effects (RSiena's outRate, inRate, recipRate and their Inv / Log versions): the actor's rate is the period rate times exp(sum of b_k f_k) with f = out-, in- or reciprocated degree
(or 1/(d+1), log(d+1) of it) of the actor in the {it:current} network; the rate changes with every tie change of the simulation. Each adds one covariate-rate coefficient
(e(ratecoefs), like {opt ratecov()}); the statistic is the sum over the differing dyads of the degree function at the start of the period. Plain waves only (no behavior, present(),
missnet()). A non-directed or a two-mode network has only the degree versions {opt outrate}, {opt outrateinv}, {opt outratelog}, as in RSiena. Estimates agree with
siena07. {bf:Native plugin only}{p_end}
{synopt:{opt egoplusaltsqx()} {it:etc.}}Covariate contrast and threshold effects: {opt egoplusaltsqx(varlist)}, {opt diffsqx()}, {opt egodiffx()}, {opt althigheregox()}, {opt unequalx()},
{opt egolthresholdx()}, {opt egorthresholdx()}, {opt altlthresholdx()}, {opt altrthresholdx()}, {opt degabsdiffx()}, {opt degposdiffx()}, {opt degnegdiffx()}, {opt covthreshold(#)}
(RSiena's egoPlusAltSqX, diffSqX, egoDiffX, altHigherEgoX, unequalX, egoLThresholdX, egoRThresholdX, altLThresholdX, altRThresholdX, degAbsDiffX,
degPosDiffX, degNegDiffX). The four threshold effects compare the {it:centred} covariate with {opt covthreshold(#)} (default 0, as RSiena's internal parameter). The deg*DiffX
effects compare the outdegree with floor of the centred covariate (copied from RSiena). Directed relations, no missing values. Observed statistics and estimates equal siena07.
{bf:Native plugin only}{p_end}
{synopt:{opt inpopc}, {opt outpopc}, {opt outactc}, {opt inactc}, {opt degplus}, {opt degplusc}, {opt avdeg(#)}, {opt transtriads}}Centred and combined degree effects and the
triangle count (RSiena's inPop.c, outPop.c, outAct.c, inAct.c, degPlus, degPlus.c, avDeg, transTriads). The centring constant is the average degree over all waves (degplusc: twice
the average out-degree; avdeg: the constant {it:#} you give, RSiena's default is 2). {opt degplus}, {opt degplusc} and {opt transtriads} are offered for a non-directed relation
({opt symmetric}) only, {opt outpopc} and {opt inactc} for a directed relation only. Observed statistics and estimates equal siena07. {bf:Native plugin only}{p_end}
{synopt:{opt samextranstrip()} {it:etc.}}Covariate x triad / popularity / activity effects: {opt samextranstrip(varlist)}, {opt diffxtranstrip()}, {opt simxtranstrip()}, {opt homxtranstrip()},
{opt samexoutact()}, {opt diffxoutact()}, {opt samexreciact()}, {opt diffxreciact()}, {opt homxoutact()}, {opt altxoutact()}, {opt inpopx()}, {opt outpopx()}, {opt inactx()}, {opt outactx()},
{opt samexinpop()}, {opt diffxinpop()}
(RSiena's sameXTransTrip, diffXTransTrip, simXTransTrip, homXTransTrip, sameXOutAct, diffXOutAct, sameXReciAct, diffXReciAct, homXOutAct,
altXOutAct, inPopX, outPopX, inActX, outActX, sameXInPop, diffXInPop; internal parameter 1). One numeric covariate per name, no missing values, directed one-mode networks. Observed
statistics and estimates equal siena07. {bf:Native plugin only}: there is no Mata implementation of the simulation{p_end}
{synopt:{opt behavxalt(varlist)}, {opt behavsamexalt(varlist)}, {opt behtotxalt(varlist)}, {opt behtotsamexalt(varlist)}}Covariate-moderated influence on the co-evolving behavior
(RSiena's {cmd:avXAlt}, {cmd:avSameXAlt}, {cmd:totXAlt}, {cmd:totSameXAlt}): the ego's behavior times the average (av) or sum (tot) over its out-alters of the centred covariate (X)
or of the indicator that the alter has the ego's covariate value (SameX). Constant covariates, first behavior (the other behaviors give {cmd:avxalt:}{it:var}, {cmd:avsamexalt:}{it:var}, {cmd:totxalt:}{it:var},
{cmd:totsamexalt:}{it:var} in their effect list); together with {opt behfrom()} and {opt behx()} at most 16 different covariates.
Coefficients {cmd:beh_avxalt_}{it:var} etc.; estimates equal siena07{p_end}
{synopt:{opt behtheta0(numlist)}}Starting values for the behavior-side eval-parameter vector, one per requested behavior effect in the order {opt linear} (or
{opt linearendow}/{opt linearcreation})/{opt quadratic}/{opt avalt}/{opt avsim} appear above; default all zero{p_end}

{synoptline}
{p2colreset}{...}

{synoptset 22 tabbed}{...}
{synopthdr}
{synoptline}
{marker compchange_options}{...}
{syntab:Composition change and missing data}
{synopt:{opth present(varlist)}}Composition change ("joiners and leavers"): one 0/1 variable per wave, same "one variable per wave" convention as
{opt behavior()}, marking which actors are present at each wave; an actor acts in the period that starts at a wave where it is present (RSiena's {cmd:activeStart}, so a leaver acts in the period that
starts at its last wave). Optional - omitting it means every actor is present the whole time. See
{help nwsaom_remarks##compchange:Composition change} in nwsaom_remarks{p_end}
{synopt:{opth joinat(varname)}, {opth leaveat(varname)}}Composition change with joiners and leavers at {it:fractional} times inside a period, exactly as RSiena's
{cmd:sienaCompositionChange()} (option 1): one numeric node variable each, on RSiena's time scale (wave 1 = time 1, the last wave = time W). An actor is active from {opt joinat()}
to {opt leaveat()}; a missing value means from the first wave / to the last wave; one interval per actor, and every interval must contain a wave. Alternative to {opt present()}
(which is the special case of whole-period presence). Works with {opt behavior()} (one or several behaviors; not with behsim or endowment/creation effects). Works with
{opt symmetric} (not together with {opt ratecov()}). Not with {opt endow()}/{opt creation()}. In {cmd:nwsaom multinet}, {opt present()}, {opt joinat()} and {opt leaveat()} belong to the actors and work with directed, non-directed and two-mode members (Method of Moments); with a two-mode member
{opt leaveat()} must be a whole wave number (joining inside a period is allowed), and a composition change of the events is not available. See {help nwsaom_remarks##compchange:Composition change} in nwsaom_remarks{p_end}
{synopt:{opt missnet(matlist)}}Missing tie data: one 0/1 n x n MATRIX name per wave (n x n actors; for a two-mode network the number of actors x the number of events), marking dyads as missing at that
wave. Ties with a missing value in the networks are missing without it. See
{help nwsaom_remarks##missingdata:Missing data} in nwsaom_remarks{p_end}
{synopt:{opth missbeh(varlist)}}Missing behavior data: one 0/1 variable per wave, same "one variable per wave" convention as {opt present()}, marking
actors whose behavior value is missing at that wave. Requires {opt behavior()}. Missing values of the behavior variables are missing without it.
See {help nwsaom_remarks##missingdata:Missing data} in nwsaom_remarks{p_end}
{synopt:{opt structural(matname)}}Deprecated alternative for structural zeros/ones: ONE 0/1 n x n MATRIX (zero diagonal) of dyads whose tie value is fixed in all periods (converted to the codes of
every wave). Use instead the codes
10 (structural zero) and 11 (structural one) in the wave networks, which {cmd:nwsaom} detects without any option and which may change from wave to wave. See
{help nwsaom_remarks##structural:Structural zeros/ones} in
nwsaom_remarks{p_end}

{marker ratecov_options}{...}
{syntab:Covariate-dependent rate}
{synopt:{opt fix(namelist)}}Hold the named effects fixed at their {opt theta0()} values (RSiena's {cmd:fix = TRUE}): they are not estimated and have
no standard error; {cmd:fix(_all)} fixes every effect. As in RSiena, the convergence criteria apply to the estimated parameters only: a fixed
effect's t-ratio is kept in {bf:e(tconv)} and listed by {opt detail}, but it is never reported as "not met" and is left out of {bf:e(tconv_max)}. Used to fit a restricted model for
{help nwsaom_estat##estat_score:estat score}, to simulate at
chosen coefficients ({cmd:nwsaom simulate}) and to profile models. Works with {opt behavior()} and with {help nwsaom##multinet:nwsaom multinet}{p_end}
{synopt:{opt offset(#)}}RSiena's {cmd:Offset}: a fixed value added to the log-odds that the alter confirms a new tie in a non-directed relation of model type 3 ({cmd:symmetric symtype(confirmation)}),
not estimated. A positive offset makes confirmation more likely; the estimates then adjust (the rate and the density fall). Method of Moments of one group only (not with {opt ml}, {opt gmm()},
{opt groups()}); {cmd:estat gof} and {cmd:estat simulate} use it. RSiena's documented use in the settings model has no effect in {cmd:siena07}, so {opt offset()} is refused with {opt settings}. Stored
in {cmd:e(offset)}{p_end}
{synopt:{opt behmodeltype(#...)}}RSiena's {cmd:behModelType}: one value per co-evolving behavior (in the order of {opt behavior()}), 1 = the standard model (default), 2 = boundary-absorbing: for an
actor whose behavior is at the lower or upper end of its range the impossible direction counts as a second no-change option, so that the probability of no change is twice as large relative to the
possible change. Method of Moments with the native plugin, one group ({opt estat gof} and {opt estat simulate} use it; not with {opt ml}, {opt gmm()}, {opt groups()}, {cmd:nwsaom bayes},
{cmd:nwsaom multinet}). Stored in {cmd:e(behabs)} (bit mask: 1 = first behavior, 2 = second, ...){p_end}
{synopt:{opt maxdegree(#)}}RSiena's {cmd:MaxDegree}: an actor creates a tie only while its outdegree is below {it:#}. Directed one-mode network, Method of Moments (not with {opt ml}, {opt gmm()},
{opt settings}, {opt symmetric}); the observed outdegrees must not exceed {it:#}{p_end}
{synopt:{opt noallowonly}}Switch off RSiena's {cmd:allowOnly} rule. By default, as in RSiena (data created with {cmd:allowOnly = TRUE}), a period in which the observed network only gains ties (or only
loses ties), or a behavior only increases (only decreases), is simulated in that direction only: ties are never dropped (never created) and the behavior never decreases (never increases) in that
period. A note names the periods; the density and the linear shape effect cannot be estimated then and RSiena leaves them out, so hold them fixed with {opt fix()}. The rule applies to directed,
non-directed, two-mode and {cmd:multinet} networks, to every co-evolving behavior and to each group of {opt groups()}, estimated by Method of Moments, maximum likelihood ({opt ml}) and
{cmd:nwsaom bayes} (also in the {cmd:estat} simulations); with composition change the direction is read from the whole matrix difference, as in RSiena; {opt noallowonly} gives the simulation of both
directions{p_end}
{synopt:{opt gmm(statlist)}}Estimate by the generalized method of moments (RSiena's {cmd:gmm = TRUE} with {cmd:includeGMoMStatistics()}). The listed statistics are
added to the moment conditions without a parameter of their own, so that there are more moment conditions than parameters; the estimates solve a weighted
combination of them, with the weight matrix and the derivative matrix estimated as in RSiena. Statistics of the network: {cmd:newrecip} (reciprocated ties
that are new in the period), {cmd:realrecip} (reciprocated ties with one tie present at the start), {cmd:persistrecip} (reciprocated ties present at the start),
{cmd:realtrans} (transitive triplets i->h->j whose two ties existed at the start and whose closing tie i->j is new), {cmd:agreetrans} (the same with agreement
i->h, j->h), {cmd:egox:}{it:varname} and {cmd:simx:}{it:varname} (RSiena's {cmd:egoX_gmm} and {cmd:simX_gmm} of a constant covariate: the sum over the actors of the
covariate times the outdegree, the sum over the ties of the similarity; centred as the covariate effects, see {opt nocenter} and {opt uncentered()}); the name of a covariate of
{opt tvcov()} gives the statistic of a changing covariate (in period p the covariate of the start of the next period, the covariate of its own period in the last period of a group; see {opt tvcov()}). With
{opt behavior()}: {cmd:egox:behavior} and {cmd:simx:behavior} (the same with the end values of the dependent behavior) and the statistics of the first behavior
{cmd:avalt}, {cmd:avsim}, {cmd:totalt}, {cmd:maxalt} and {cmd:minalt} (RSiena's {cmd:avAlt_gmm}, {cmd:avSim_gmm}, {cmd:totAlt_gmm}, {cmd:maxAlt_gmm}, {cmd:minAlt_gmm}:
the effect's statistic on the end network and the end behavior); {cmd:avalt:}{it:#} (likewise {cmd:avsim:}{it:#}, {cmd:totalt:}{it:#}, {cmd:maxalt:}{it:#}, {cmd:minalt:}{it:#}) is the statistic of
behavior number {it:#} of {cmd:behavior(... | ...)}. Choose the statistics so that they are not linear combinations of the statistics of the model (for
example not all three reciprocity statistics together with {cmd:reciprocity}); the fit stops when the covariance matrix of the statistics is singular. Unconditional
estimation: the rates are estimated as parameters. Needs {opt waves()}. Works with missing network data ({opt missnet()}; the statistics use the networks without the
dyads that are missing at either end of the period, as RSiena), with composition change ({opt present()}, {opt joinat()}, {opt leaveat()}) and with {opt groups()}, also with a co-evolving
behavior and composition change or groups. For a non-directed relation ({opt symmetric}; checked against RSiena for the forcing and the confirmation model, the other model types run but are not
cross-checked) RSiena has only the statistics of covariates and, with a co-evolving behavior, of the behavior as the covariate: use
{cmd:egox:}{it:varname} and {cmd:simx:}{it:varname} ({cmd:egox:behavior} and {cmd:simx:behavior} with {opt behavior()}) there. Not with {opt ml} or {opt fix()} (r(198)), and not
with a co-evolving behavior together with {opt missnet()} or {opt missbeh()}. The statistics that
involve a second network are an option of {helpb nwsaom##multinet:nwsaom multinet}. The convergence criteria refer to the weighted moment conditions; the result {cmd:e(gmm)} lists the
statistics{p_end}
{synopt:{opt noallowonly}}Switch off RSiena's {cmd:allowOnly} rule. By default, as in RSiena (data created with {cmd:allowOnly = TRUE}), a period in which the observed network only gains ties (or only
loses ties), or the first behavior only increases (only decreases), is simulated in that direction only: ties are never dropped (never created) and the behavior never decreases (never increases) in
that period. A note names the periods; the density and the linear shape effect cannot be estimated then and RSiena leaves them out, so hold them fixed with {opt fix()}. The rule applies to directed
one-mode networks estimated by Method of Moments (also in the {cmd:estat} simulations); {opt noallowonly} gives the simulation of both directions{p_end}
{synopt:{opth ratecov(varlist)}}Let node covariates raise or lower each actor's own opportunity to make a network change, instead of every actor sharing one constant rate for the
period - actor i's own rate becomes {it:rate}*exp(sum of {it:b_k}*{it:x_k}[i]) over the variables, one coefficient each (RSiena's RateX effects). The coefficient is estimated
jointly with every other effect. Works with {opt waves()} (one shared coefficient per variable, as RSiena's RateX), {opt symmetric} and two-mode networks. A name of {opt tvcov()} is a changing
covariate; with {opt behavior()} the behavior's name is the behavior itself. Not with {opt present()}, {opt missnet()}. See {help nwsaom_remarks:Remarks}{p_end}
{synopt:{opt ratecovcoef(numlist)}}Starting values for the {opt ratecov()} coefficients, one per variable or one for all (default 0){p_end}
{synopt:{opt behratecov(varlist)}}Covariates of the behavior's rate (RSiena's RateX of the behavior): constants, changing covariates of {opt tvcov()}, the behavior itself; needs {opt behavior()},
{opt waves()}{p_end}
{synopt:{opt behrate(list)}}Network-dependent rate effects of the behavior (outrate, inrate, reciprate, avexposure, totexposure, infectin, ... ); see {help nwsaom_remarks##behrate:Remarks}{p_end}
{synopt:{opt behratecoef(numlist)}}Starting values for the {opt behratecov()}/{opt behrate()} coefficients (default 0){p_end}
{synopt:{opt nocenter}}Use the raw values of the covariates of {opt egox()}, {opt altx()}, {opt nodecov()} and {opt ratecov()}. By default they are centred by their means (missing
values set to the mean), as RSiena's {cmd:coCovar(centered = TRUE)}, so that all coefficients, including outdegree and the rate, are RSiena's; the means are returned in
{bf:e(covmeans)} and listed under the table with {opt detail}. Centring changes only the outdegree coefficient (and the rate intercept), not the covariate coefficients.
{opt samex()} does not depend on it; {opt simx()} is centred by its similarity mean either way{p_end}
{synopt:{opt uncentered(varlist)}}Use the raw values of the listed covariates of {opt egox()}, {opt altx()}, {opt samex()}, {opt nodecov()} and related effects, and centre the others as
usual: RSiena's {cmd:coCovar(..., centered = FALSE)} for single covariates. Centring changes only the outdegree parameter (by the covariate's coefficient times its mean), so use this option to
reproduce a script that sets {cmd:centered = FALSE} for a covariate, such as the log of the group size in RSiena's multi-group examples.{p_end}

{marker symmetric_options}{...}
{syntab:Undirected/symmetric relations}
{synopt:{opt symmetric}}Model a non-directed relation (x_ij always equals x_ji). Not needed for waves declared undirected ({cmd:nwset ..., undirected}, {help nwsym}) or directed
waves that are all tie-symmetric: like RSiena, {cmd:nwsaom} then models a non-directed relation automatically (tie-symmetric directed waves stay directed only with
{opt reciprocity} or where the non-directed model does not apply: outdegree/reciprocity endowment/creation effects). With directed waves that are not tie-symmetric {opt symmetric}
is an error; it does not symmetrize data. Several effects are not meaningful for a non-directed relation and are rejected - see {help nwsaom_remarks##undirected:Remarks}.
Combinable with {opt waves()}, {opt present()}, {opt missnet()}, {opt ratecov()} (not with {opt behavior()}) and with co-evolution ({opt behavior()}; native plugin required){p_end}
{synopt:{opt symtype(string)}}Model type of a non-directed relation, by name or RSiena's modelType number: {bf:forcing} (2; default, RSiena's default for a symmetric network) - an
actor chooses a tie to change and imposes it; {bf:confirmation} (3) - as forcing, but a new tie needs the alter's confirmation; {bf:force} (4), {bf:agree} (5), {bf:joint} (6) -
pairwise: a random pair meets and the tie changes if the initiator wants it (force), if both want a new tie or either wants to end one (agree), or if their summed preferences favor
it (joint). See {help nwsaom_remarks##undirected:Remarks}{p_end}

{synoptline}
{p2colreset}{...}

{synoptset 22 tabbed}{...}
{synopthdr}
{synoptline}
{marker control_options}{...}
{syntab:Estimation control}
{synopt:{opt uncond:itional}}Estimate a network-only model by UNCONDITIONAL Method of Moments (RSiena's {cmd:cond = FALSE}): the rates become
Method-of-Moments parameters. The default for a network-only model is CONDITIONAL estimation, RSiena's default for a single dependent network
({cmd:cond = TRUE}); co-evolution and {cmd:nwsaom multiplex} models are always unconditional, as in RSiena (see
{help nwsaom_remarks##estimation:Estimation} in nwsaom_remarks){p_end}
{synopt:{opt rate0(numlist)}}Starting value(s) of the network rate(s) of an unconditional network-only fit: one value, or one per inter-wave period;
default RSiena's closed-form starting value, computed from the data. With {opt theta0()}, restarts a fit from earlier estimates. {help nwsaom##refit:nwsaom refit} does this for you. For
{opt symmetric}
fits on RSiena's scale, as e(rate). Not used under conditional estimation, where the rates are not estimated by Robbins-Monro (see
{help nwsaom_remarks##estimation:Estimation} in nwsaom_remarks){p_end}
{synopt:{opt theta0(numlist)}}Starting values for the eval-parameter vector, one per requested effect IN THE ORDER LISTED IN THE ERROR MESSAGE if
omitted or mis-sized (outdegree first, then every other effect in the order its own option appears above); default all zero, except that
{opt outdegree} starts at RSiena's data-derived starting value, in network-only and co-evolution models{p_end}
{synopt:{opt k0(int)}}Phase-1 replicate count (Jacobian estimation via the score-function derivative estimator); default, as RSiena, max(50, 7 + 3{it:p}), where {it:p} is the number of estimated
parameters{p_end}
{synopt:{opt k3(int)}}Phase-3 replicate count (convergence diagnostics and the covariance matrix e(V)); default 1,000{p_end}
{synopt:{opt ml}}estimate by maximum likelihood (Robbins-Monro on the likelihood of the augmented data) instead of the method of moments (one directed network with at most one behavior, one
non-directed network of the forcing model, one two-mode network (no behavior), or, with {cmd:nwsaom multinet, ml}, two directed networks, also with one co-evolving behavior; missing tie and behavior
values are allowed for a directed network, for two directed networks in {cmd:nwsaom multinet} and (missing ties) for a two-mode network (not for a non-directed network outside {cmd:multinet}: r(198)); {cmd:nwsaom multinet} allows missing ties in two-mode and non-directed members as well; with {opt groups()} for a directed network (with at
most one behavior) or a non-directed network of the forcing model, also with missing
ties: one likelihood for all groups, the chain of every period uses the actors of its group; not for composition change, the other non-directed model types, endowment/creation effects, rate
covariates;
the codes 10 and 11 for structural zeros and ones are covered for a directed one-mode network without missing network data); see {help nwsaom_remarks##ml:Maximum likelihood}{p_end}
{synopt:{opt mloptions(string)}}controls of the maximum likelihood estimator: {opt n1(#)}, {opt nsub(#)}, {opt nstart2(#)}, {opt n3(#)}, {opt mult(#)}, {opt gain(#)}, {opt seed(#)}{p_end}
{synopt:{opt firstg(real)}}Phase-2 starting gain (Robbins-Monro step size); default 0.2, matching RSiena's own default{p_end}
{synopt:{opt rmoptions(string)}}Controls of the Robbins-Monro algorithm of the Method of Moments, with the names and meaning of RSiena's {cmd:sienaAlgorithmCreate()} arguments:
{opt nsub(#)} number of subphases of phase 2 (4); {opt n2start(#)} minimum number of iterations in subphase 1 (default {cmd:trunc(2.52*max(5, 7+}{it:p}{cmd:))}, {it:p} parameters);
{opt reduceg(#)} factor by which the gain is reduced in each subphase (0.5; a value of 0 or less is replaced by 0.2, as RSiena);
{opt truncation(#)} limit of the standardised deviation in a step (5); {opt doubleaveraging(#)} the number of subphases before double averaging starts (0);
{opt diagonalize(#)} weight of the diagonal of the derivative matrix in the update, from 0 to below 1 (0.2; RSiena's value 1, a purely diagonal update, is not offered);
{opt standardizevar(#)} 0 or 1, whether the deviations are limited to unit variance (1). Example: {cmd:rmoptions(nsub(3) n2start(100) reduceg(0.4))}. Applies to the fit with this command only. Not
with
{opt ml} or {opt gmm()}; also available in {cmd:nwsaom multinet}{p_end}
{synopt:{opt seed(int)}}Set the random-number seed before simulating (for reproducibility){p_end}
{synopt:{opt cores(#)}}Number of threads the native simulator uses; default 0, all physical cores; {cmd:cores(1)} runs single-threaded. Every
simulation draws from its own random stream derived from the seed and its position, so results for a given {opt seed()} are identical whatever the
number of threads. Applies to fits with the native backend; see {help nwsaom_remarks##estimation:Estimation} in nwsaom_remarks{p_end}
{synopt:{opt det:ail}}Also display RSiena's names of the covariate, interaction and behavior effects, the covariates' centring means, an explanation of
the conditional rate, and the convergence t-ratio of every parameter. By default only the overall maximum convergence ratio is shown, with any
estimated parameter whose t-ratio is 0.1 or more in absolute value (fixed parameters are not judged, as in RSiena); the full information is always stored in {bf:e(rsiena_labels)}, {bf:e(covmeans)} and
{bf:e(tconv)}{p_end}
{synopt:{opt ci}}Show the confidence intervals in the coefficient table. By default the table shows the coefficient names in full, and the intervals are left out (as with {opt noci}) at a
{cmd:set linesize} below 100, where names of up to 32 characters do not fit next to them. With {opt ci} the intervals are shown and long names are cut (e.g. {cmd:indegpopula~y}){p_end}
{synopt:{opt level(#)}}Confidence level of the intervals; giving it also shows them, as {opt ci}; default {cmd:level(95)} or as set by {cmd:set level}{p_end}
{synopt:{it:{help estimation_options##display_options:display_options}}}{opt noci}, {opt nopvalues}, {opt cformat(%fmt)}, {opt pformat(%fmt)}, {opt sformat(%fmt)} and the other display
options of Stata's estimation commands. These options (with {opt ci} and {opt level()}) apply to the coefficient table, with {opt ml} also to the table of the maximum likelihood
estimates; they work as well when the results are redisplayed, and with {cmd:nwsaom multinet}, {cmd:nwsaom multiplex}, {cmd:nwsaom_ml} and {cmd:nwsaom refit}{p_end}
{synoptline}
{p2colreset}{...}

{marker multiplex_options}{...}
{synoptset 22 tabbed}{...}
{synopthdr:multiplex_options}
{synoptline}
{syntab:Waves (all required)}
{synopt:{opt netawave1(netname)}}first network (A) at the first wave{p_end}
{synopt:{opt netawave2(netname)}}network A at the second wave{p_end}
{synopt:{opt netbwave1(netname)}}second network (B) at the first wave{p_end}
{synopt:{opt netbwave2(netname)}}network B at the second wave{p_end}
{syntab:Effects}
{synopt:{opt crprod}}effect of a tie in B on the same tie in A (coefficient {bf:net1_x_crprod}){p_end}
{synopt:{opt crprodb}}effect of a tie in A on the same tie in B (coefficient {bf:net2_x_crprod}){p_end}
{syntab:Estimation}
{synopt:{opt theta01(numlist)}}starting values for network A's effects, in the order {bf:outdegree}, {bf:reciprocity}, {bf:crprod}; default 0; one value per effect: three with {opt crprod}, two
without{p_end}
{synopt:{opt theta02(numlist)}}starting values for network B's effects, in the order {bf:outdegree}, {bf:reciprocity}, {bf:crprodb}; default 0; three values with {opt crprodb}, two without (another
number of values stops with r(198)){p_end}
{synopt:{opt k0(#)}}Phase 1 simulations; default, as RSiena, max(50, 7 + 3{it:p}){p_end}
{synopt:{opt k3(#)}}Phase 3 simulations; default 1,000{p_end}
{synopt:{opt firstg(#)}}initial Robbins-Monro gain; default 0.2{p_end}
{synopt:{opt seed(#)}}random-number seed{p_end}
{synopt:{opt det:ail}}list the convergence t-ratio of every parameter{p_end}
{synoptline}
{p2colreset}{...}


{title:Dialog boxes}

{pstd}
Every option and effect of {cmd:nwsaom} can be set in dialog boxes: {cmd:db nwsaom} (a network or co-evolution model, estimation or simulation), {cmd:db nwsaom_multinet}
(several dependent networks, with or without a behavior), {cmd:db nwsaom_bayes}, {cmd:db nwsaom_meta}, {cmd:db nwsaom_describe} and {cmd:db nwsaom_estat} (the postestimation commands).
Effects are listed with their {cmd:nwsaom} name and RSiena's name; families such as {opt netx()}, {opt behx()} or {opt cross1()} are chosen from lists. The dialog shows the command
it builds in the Results window when you press Submit or OK.


{title:Description}

{pstd}
{cmd:nwsaom} fits a stochastic actor-oriented model (SAOM, Snijders-style) between two or more
observed panel waves of the same network on a fixed set of actors. It fits the same models as
the {browse "https://www.stats.ox.ac.uk/~snijders/siena/":RSiena} package (Ripley, Snijders et
al.), with the same effects and estimation algorithm, and gives the same estimates; no R or other
outside software is needed. {cmd:nwsaom} is not affiliated with or endorsed by the RSiena
project.

{pstd}
An SAOM models network change as a sequence of unobserved, actor-driven "ministeps": between
consecutive observed waves, actors are activated one at a time (at a rate governed by the model's
own rate parameter) and each activated actor may create or drop exactly one of its own outgoing
ties, choosing among the available alternatives (including "no change") via a multinomial-logit
choice model on a linear combination of effect-specific "change statistics", weighted by the
effect's estimated coefficient. An actor evaluates a choice only by its own resulting
statistics, not by its effect on other actors; this distinguishes an SAOM from an ERGM (see
{help nwergm}), which describes a probability distribution over whole networks. Coefficients are
estimated by the Method of Moments via Robbins-Monro stochastic approximation, RSiena's default.

{marker multiplex}{...}
{pstd}
{cmd:nwsaom multiplex} fits two directed networks on the same actors that change together
between two waves, for example friendship and advice. Each network has its own
{bf:outdegree} and {bf:reciprocity} effects and its own rate; {opt crprod} adds the effect of a
tie in the second network on the same tie in the first, and {opt crprodb} the reverse. In a
ministep the other network's current state counts; the {opt crprod} statistics use the other
network at the start of the period, as RSiena does for effects linking two dependent variables.
Both rates are estimated with the effects (unconditional Method of Moments, RSiena's default for
two dependent variables). Other effects, more than two waves, and {cmd:estat gof} are not
available for multiplex models. On a friendship network and a simulated advice network, every
parameter agrees with RSiena 1.6.6 within 0.06 standard errors (five seeds). See
{help nwsaom_remarks##multiplex:Multiplex} in nwsaom_remarks for details.


{marker describe}{...}
{title:Describing the data before a fit: nwsaom describe}

{p 8 17 2}
{cmd:nwsaom describe,} {opt waves(netlist)} [{opt beh:avior(varlist)} {opt actormode(#)}]

{p 4 4 2}
Prints what RSiena prints before an estimation: for every wave the number of ties, the density and the average degree; for every period the numbers of ties kept, created and dissolved, the Jaccard
index and the Hamming distance; and, with {opt behavior()}, the mean of the behavior in every wave and the numbers of actors whose behavior goes up, down or stays the same.
A period with a Jaccard index below about 0.3 has few stable ties and carries little information about the change process.
For a two-mode network the ties are the attendances (cells of the actors-by-events matrix), the density is taken over those cells and the average degree is the mean number of events per actor;
{opt actormode(#)} names the mode of the actors (default 2, as in {cmd:nwsaom}).
Undirected waves may be mixed with directed waves that are tie-symmetric (as in {cmd:nwsaom}); they are then described as undirected.
Missing tie values are reported per wave, in {cmd:r(missing)}; the density and the changes of a period leave the missing pairs out.
Results are in {cmd:r(periods)} (one row per period; columns {cmd:kept}, {cmd:created}, {cmd:dissolved}, {cmd:jaccard}, {cmd:hamming} and {cmd:persistence},
the share of the ties at the start of the period that are kept, kept / (kept + dissolved)), {cmd:r(waves)} (one row per wave; columns {cmd:ties}, {cmd:density},
{cmd:avgdegree}, {cmd:structural0} and {cmd:structural1}), {cmd:r(twomode)} (1 for a two-mode network), {cmd:r(behchange)} (with {opt behavior()}) and, for a two-mode network,
{cmd:r(n_actors)} and {cmd:r(n_events)}.


{marker meta}{...}
{title:Several groups: nwsaom meta}

{p 8 17 2}
{cmd:nwsaom meta} {it:name1 name2} [{it:name3} ...] [{cmd:,} {opt bound(#)} {opt alpha(#)} {opt maxit(#)} {opt rates} {opt notable}]

{pstd}
Combines the estimates of the same model fitted separately to several groups (stored with {cmd:estimates store}), as RSiena's {cmd:siena08}: random-effects mean and
between-group standard deviation of every effect, heterogeneity test, Fisher's combination of one-sided tests. See {help nwsaom_meta}, which has a complete example.


{marker multinet}{...}
{title:Several dependent networks: nwsaom multinet}

{p 8 17 2}
{cmd:nwsaom multinet,} {opt net1(namelist)} {opt net2(namelist)} [{opt eff1(effects)} {opt eff2(effects)} {opt cross1(effects)} {opt cross2(effects)} [{opt sym1}] [{opt sym2}] [{opt actor:mode(#)}]
[{opt tvcov(groups)}]
[{opt beh:avior(namelist)} {opt beheff1(effects)} {opt beheff2(effects)} {opt beheff12(effects)} {opt beheff21(effects)} {opt behint(interactions)} {opt missbeh(namelist)}] [{opt theta0(numlist)}
{opt fix(namelist)}] [{opt gmm(statlist)}] [{opt noconstraints}] {opt k0(#)} {opt k3(#)} {opt firstg(#)} {opt seed(#)} {opt ci} {opt level(#)} {it:display_options}]

{p 4 4 2}
Two one-mode networks (directed, or undirected with {opt sym1}/{opt sym2}) on the same actors evolve together (RSiena: two dependent network variables; unconditional Method of Moments, rates per
network and period). {opt net1()} and {opt net2()} list the waves (the same number, at least two). {opt eff1()} / {opt eff2()}: the within-network effects of
each network (default {cmd:outdegree reciprocity}): {cmd:outdegree reciprocity transtrip cycle3 transmedtrip cycle4 indegpop outact} and, with a variable,
{cmd:egox:}{it:var} {cmd:altx:}{it:var} {cmd:samex:}{it:var} {cmd:simx:}{it:var}. {opt cross1()} lists the cross-network effects of network 1 that depend on network 2,
{opt cross2()} those of network 2 on network 1: {cmd:crprod crprodrecip crprodmutual from frommutual fromany to toback torecip clxwx clxwx1 clxwx2 mixedinxw}
(RSiena's crprod, crprodRecip, crprodMutual, from, fromMutual, fromAny, to, toBack, toRecip, cl.XWX, cl.XWX1, cl.XWX2, mixedInXW; a parameter after a colon,
e.g. {cmd:from:2}, is RSiena's effect parameter). The cross-network statistics read the other network at the start of the period, the simulation its current
state, as RSiena. {opt sym1} / {opt sym2} declare the first / second network non-directed (undirected {cmd:nwset}, forcing model). {bf:Native plugin only}; observed statistics and estimates agree with
siena07.
{bf:A two-mode network.} One of the two networks may be two-mode ({cmd:nwset, bipartite}, detected from the data): its actors (the mode given by {opt actormode()}, default 2 = the rows)
choose among the events, and the other network is a one-mode network among the same actors. See {help nwsaom_remarks##twomode:the remarks on two-mode networks}.
{bf:A two-mode network and a behavior.} With {opt behavior()} the behavior belongs to the actors (RSiena: a behavior on the node set of the actors; a behavior variable with values for the event
nodes only is the behavior of the events, see below). The events never change a behavior value and do not enter its mean, range or
similarity constants. Of the two-mode network the
behavior effects {cmd:outdeg outisolate popalt totpopalt} (RSiena's {cmd:outdeg}, {cmd:outIsolate}, {cmd:popAlt}, {cmd:totPopAlt} with the two-mode network as the interaction
variable) can be listed in {opt beheff1()} / {opt beheff2()}, and {cmd:behegox} in {opt eff1()} / {opt eff2()}; the other behavior effects of the one-mode network work as without a
two-mode network. Not with {opt missbeh()}, {opt behint()}, {opt beheff12()} / {opt beheff21()}, {opt ml}, {cmd:nwsaom bayes} or {cmd:estat importance} (RSiena's importance function does not support two-mode networks); {cmd:estat gof}, {cmd:estat simulate}, {cmd:estat score} and {cmd:estat timetest} are available.

{bf:A behavior of the events.} When the behavior variables have values for the event nodes only (missing for every actor), the behavior belongs to the second node set of the two-mode network
(RSiena: {cmd:sienaDependent(type = "behavior", nodeSet = ...)} for the events): the actors change their ties to the events and the events change their behavior, in the Method of Moments.
The behavior effects are {cmd:linear} and {cmd:quadratic} in {opt beheff1()} / {opt beheff2()}; RSiena has no behavior effect that reads the ties of such a behavior. The behavior acts on the two-mode
network through {cmd:behaltx} and {cmd:netbeh:altsqx} in {opt eff1()} / {opt eff2()} (RSiena's {cmd:altX} and {cmd:altSqX}); the one-mode network has no effect of it. The rate of the behavior is a rate
per event. Not with {opt missbeh()} (a missing value of an event stops with r(198)), {opt ml}, {cmd:nwsaom bayes}, {cmd:estat gof} / {cmd:simulate}, the behavior as covariate of a cross-network effect,
{cmd:behegox}, {cmd:behsim}, covariate and endowment/creation effects of the behavior, or missing ties of the two-mode network. Needs the native plugin of this release.

{p 4 4 2}
{bf:A co-evolving behavior.} {cmd:behavior(}{it:b1 b2 ...}{cmd:)} adds one behavior variable (one variable per wave, as in {cmd:nwsaom}) that
evolves together with the two networks (own rate per period, like each network). {opt beheff1()} lists the behavior effects of the behavior itself
and of the {it:first} network on it ({cmd:linear quadratic avalt avsim} and the other tokens of the behavior effects of {cmd:nwsaom}; default
{cmd:linear quadratic avalt}), {opt beheff2()} the behavior effects driven by the {it:second} network (for example {cmd:avalt}; they are shown
as {cmd:beh2_}{it:effect}). The behavior can also be a covariate of the network effects: {cmd:behsim behegox behaltx behegoplusalt} in
{opt eff1()}/{opt eff2()}, and of the cross-network effects: {it:effect}{cmd::behavior} in {opt cross1()}/{opt cross2()} (any of the covariate
cross-network effects below, e.g. {cmd:cross1(samewwclosure:behavior)}; with a two-mode network only {cmd:samewxclosure}). Behavior effects of both networks
({opt beheff12()}, {opt beheff21()}), covariate and shape effects, {cmd:netbeh:} effects of
the
behavior on tie formation, endowment/creation, {opt behint()} and {opt missbeh()} are described in {help nwsaom_remarks##multinetbeh:the remarks}. {bf:Native plugin only}.

{p 4 4 2}
{opt theta0()} gives the starting values of all effects in the order of the coefficients ({cmd:net1_*}, {cmd:net2_*}, then the behavior effects);
without it, each one-mode network's {opt outdegree} and the behavior's {opt linear} effect start at RSiena's data-derived values and the other
effects at 0. {opt fix()} holds the named effects (coefficient names, or {cmd:_all}) at those values, as in the single-network fit. After a {cmd:multinet} fit,
{help nwsaom_estat##estat_score:estat score}, {help nwsaom_estat##estat_timetest:estat timetest}, {help nwsaom_estat:estat gof} and {help nwsaom_estat##estat_simulate:estat simulate} are available (also when one of the networks is two-mode), and {cmd:estat importance} for two one-mode networks.

{p 4 4 2}
Further cross-network effects (all validated against siena07; the names are RSiena's short names in lower case): the degree and distance-two
families ({cmd:inpopintn inactintn crprodinactintn outpopintn outactintn divoutegointn divinegointn divoutaltintn divinaltintn avdegintn absoutdiffintn both outoutactintn}
{cmd:outoutavintn dist2outinactintn outoutdist2actintn outoutdist2avintn ndist2actintn doubleoutact}), closure and mixed-triad effects ({cmd:closure cyclosure sharedin wwxee wwxfr wxxfe}
{cmd:wxxer xwxer xwxfe jinmix joutmix gwespffmix gwespbbmix gwespbfmix gwespfbmix gwesprrmix inpopoutw sharedto avalt2mtie avalt2mtot doubleinpop}).
Also {cmd:toany}, {cmd:betweenpop} and {cmd:gwespmix} (= gwespfbmix), and RSiena's from.w.ind as {cmd:fromwindoo} (the other network for both the agreement and the in-degree weights),
{cmd:fromwindow} (agreement in the other, weights from the own network) and {cmd:fromwindwo} (agreement in the own, weights from the other network).
With a {bf:dyadic covariate} (a Stata matrix, written {it:effect}{cmd::}{it:matrix}[{cmd::}{it:#}], e.g. {cmd:cross1(sharedtou:W:1)}): {cmd:tou sharedtou avaltutie} (RSiena toU, sharedToU,
avAltU.2M.tie). 
{cmd:tou} counts, for the ego i and the alter j, the actors q with a tie i -> q in the {it:other} network and a tie q -> j in the own network,
each weighted by the covariate value for (i,q) (RSiena 1.6.12 and later).
{bf:With a covariate} of the actors (a variable in the current dataset, written {it:effect}{cmd::}{it:var}[{cmd::}{it:#}], e.g. {cmd:cross1(covnetnet:alc homcovnetnet:alc)}; a covariate that changes
between waves is declared with
{cmd:tvcov(a1 a2 a3)}, one variable per period, and used by its stem: {cmd:cross1(samewxclosure:a)}; not for the three similarity effects):
{cmd:samewwclosure diffwwclosure jumpwwclosure jumpfrom jumpsharedin samewxclosure diffwxclosure jumpwxclosure homwxclosure samexwclosure diffxwclosure covnetnet homcovnetnet}
{cmd:contrastcovnetnet alldifcovnetnet covnetnetin homcovnetnetin contrastcovnetnetin alldifcovnetnetin inpopintnx inactintnx outpopintnx outactintnx samexinpopintn samexinactintn}
{cmd:samexoutpopintn samexoutactintn altdist2w totdist2w simdist2w altindist2w totindist2w simegodist2w simegoindist2w} (RSiena sameWWClosure, diffWWClosure, jumpWWClosure, jumpFrom,
jumpSharedIn, sameWXClosure, ..., covNetNet, homCovNetNet, ..., inPopIntnX, ..., altDist2W, ..., simEgoInDist2W; the number is RSiena's effect parameter).


{marker continuous}{...}
{title:A continuous behavior: nwsaom continuous}

{p 8 17 2}
{cmd:nwsaom continuous,} {opt net(namelist)} {opt z(varlist)} [{opt eff:ects(effects)} {opt ze:ffects(effects)} {opt theta0(numlist)} {opt fix(namelist)} {opt gmm(statlist)}
{opt k0(#)} {opt k3(#)} {opt firstg(#)} {opt seed(#)} {opt ci} {opt level(#)} {it:display_options}]

{p 4 4 2}
A directed one-mode network and a {bf:continuous} behavior of the actors (RSiena's {cmd:sienaDependent(type = "continuous")}, Niezink and Snijders 2017) evolve together. Between the
network ministeps the behavior follows a stochastic differential equation, dz = (a z + sum of b * effect) dt + dW, which is simulated exactly over the time to the next network
ministep. {opt net()} lists the waves of the network, {opt z()} the variable with the behavior of each wave (one observation per actor, in the order of the nodes of the network; the same
number of waves, at least two). The model has the feedback effect {cmd:a} and an intercept ({cmd:cont_feedback}, {cmd:cont_intercept}; always in the model), one rate of
the network and one scale parameter of the behavior per period. {opt eff:ects()} gives the effects of the network (default {cmd:outdegree reciprocity}; also
{cmd:behsim behegox behaltx behegoplusalt} for the continuous behavior as covariate, and {cmd:netbeh:}{it:effect} for the further network effects of RSiena's table
with the continuous behavior as covariate:
{cmd:altsqx altlthresholdx altrthresholdx egosqx egolthresholdx egorthresholdx degabsdiffx degposdiffx degnegdiffx diffx absdiffx diffsqx egodiffx althigheregox higher egoplusaltsqx simrecipx}
{cmd:simxtranstrip samex unequalx samexrecip samexoutact diffxoutact crossxoutact homxoutact altxoutact samexreciact diffxreciact}
{cmd:transtripx homxtranstrip jumpxtranstrip homxtransrectrip samexcycle4}
{cmd:sameinxcycle4 egoxaltx egoxaltxrecip samextranstrip diffxtranstrip}
{cmd:samextransrectrip diffxtransrectrip indties}; the covariate is the behavior at the start of the period, centred by its overall mean,
and the effect names are those of {opt netbeh()} for a discrete behavior.
For the same/different triplet effects values less than 1 apart count as equal, as in RSiena, which truncates the difference to an integer; {cmd:indties} does not count the actor itself.
Other {cmd:netbeh} effects (those that {cmd:siena07} cannot evaluate with a continuous variable, and {cmd:avgroupegox},
{cmd:totgroupegox}, which are always 0 there) stop with an error message); {opt ze:ffects()} the further effects of the behavior
({cmd:avalt maxalt minalt indeg indegsqrt outdeg outdegsqrt isolateout recipdeg outinbalance nonrecipdeg wiener}; RSiena's avAlt, maxAlt, minAlt, indeg, indeg root, outdeg,
outdeg root, isolateOut, recipDeg root, outInBalance, nonRecipDeg root, wiener (the Wiener parameter of the noise, estimated; two waves only,
where the scale parameter is then fixed at 1, RSiena's {cmd:onePeriodSde}; without it the Wiener parameter is 1 and the scale parameter is estimated);
{it:effect1}{cmd:#}{it:effect2} adds the interaction of two of these effects that are also listed,
for example {cmd:avalt#indeg}: RSiena's unspecified interaction effect, shown as {cmd:cont_avalt_x_indeg}).
The estimation is unconditional Method of Moments; the starting values of feedback, intercept and the scale parameters are the maximum-likelihood
values of the model without the network, as RSiena. {opt theta0()} gives the starting values of all effects in the order of the coefficients (network effects, then {cmd:cont_feedback},
{cmd:cont_intercept} and {opt ze:ffects()}); {opt fix()} holds the named effects (or {cmd:_all}) at those values. {opt gmm(egox:behavior simx:behavior)} estimates by RSiena's
generalized method of moments with the statistics egoX_gmm and simX_gmm of the continuous behavior as the covariate (the sum over the actors of the centred end value
times the outdegree, the sum over the
ties of the similarity of the end values; they have no parameter; not with {opt theta0()} or {opt fix()}); the result {cmd:e(gmm)} lists them. RSiena's own estimates
converge poorly with these statistics. {cmd:e(rates)} has the estimated network rates and scale parameters with their
standard errors. {bf:Native plugin only.} Postestimation commands are not available after this command.


{title:Performance}

{pstd}
{cmd:nwsaom} has a native (C) simulation backend, used automatically whenever the fitted model's
effects all have native coverage (no option needed to opt in). See {help nwsaom_remarks:Remarks}
for a comparison with RSiena.


{marker simulate}{...}
{title:Simulation without estimation: nwsaom simulate}

{p 8 17 2}
{cmd:nwsaom simulate,} {it:model options of nwsaom} {opt theta(numlist)} [{opt behtheta(numlist)}] {opt rates(numlist)}
[{opt ratesbeh(numlist)} {opt nsim(int)} {opt seed(int)} {opt gen:erate(stub)} {opt na:me(stub)} {opt replace}]

{pstd}
Simulates a model at coefficients chosen by you, without estimating anything (RSiena's {cmd:siena07} with
{cmd:simOnly = TRUE}). The model is specified exactly as in {cmd:nwsaom} (waves, effects, covariates, {opt behavior()},
...). {opt theta()} gives one coefficient per network effect in the order of the coefficient table of a fit of the same model (the order {cmd:nwsaom} lists the effects, not necessarily the order you
typed them), {opt behtheta()} one
per behavior effect, {opt rates()} the rate of every period (on the scale of {cmd:e(rates)}, RSiena's scale) and {opt ratesbeh()} the behavior rates; {opt nsim()} is the number of simulations (default
100).
{opt generate()} may be abbreviated to {opt gen()}, and {opt name()} is the same option; {opt replace} overwrites networks of the generated names that already exist. The result is that of
{help nwsaom_estat##estat_simulate:estat simulate}. After a fit, {cmd:estat simulate} simulates the fitted model.
{cmd:nwsaom simulate} sets the model up with a fit of the same model in which every coefficient is fixed, so it replaces the estimation results in
{cmd:e()} by that set-up fit (store earlier results with {cmd:estimates store} first). {opt nsim()}, {opt seed()} and the names of {opt generate()} are
checked before the set-up fit; an error after it leaves the set-up fit in {cmd:e()}.


{marker refit}{...}
{title:Refitting from the last estimates: nwsaom refit}

{p 8 17 2}
{cmd:nwsaom refit} [{cmd:,} {opt maxruns(#)} {opt k3(#)} {opt seed(#)} {opt cores(#)} {opt firstg(#)} {opt tconv(#)} {opt tmax(#)} {opt nodisp:lay} {opt ci} {opt level(#)} {it:display_options}]

{pstd}
Runs the last {cmd:nwsaom} fit again, starting from its estimates: the counterpart of RSiena's {cmd:prevAns}. The command
is the one stored in {cmd:e(cmdline)}; {opt theta0()} and {opt behtheta0()} are replaced by the coefficients in {cmd:e(b)},
{opt rate0()} by the rates of an unconditional network-only fit, and {opt ratecovcoef()} by {cmd:e(ratecoefs)}. Everything else
(the effects, the data, {opt fix()}, {opt k0()}, the seed) is kept unless given here. Unlike RSiena, Phase 1 is run again.
Co-evolution models start their rates from the closed form, as with {opt theta0()}. After {cmd:nwsaom multinet}, {opt theta0()} gets all coefficients
(both networks and the behavior) in the order of {cmd:e(b)}.

{synoptset 16}{...}
{synopt:{opt maxruns(#)}}refit up to # times, stopping once the fit has converged (every |t| below {opt tconv()}, overall ratio below {opt tmax()}); default 1{p_end}

{pstd}
{bf:Generalized method of moments with the second network.} {opt gmm(statlist)} estimates the two networks by RSiena's generalized method of moments ({cmd:gmm = TRUE}) with extra statistics
that involve both networks (also when the first network is non-directed or two-mode): {cmd:crprod} ({cmd:crprod_gmm}: the number of ties of the first network that are
also ties of the second network at the end of the period), {cmd:from}
({cmd:from_gmm}: for every tie i->j of the first network the number of ties of the second network that end in j) and {cmd:to} ({cmd:to_gmm}: the number of two-paths i->h in the second
and h->j in the first network); they are statistics of the end state of both networks and have no parameter. A statistic acts on the first network;
{cmd:net2:}{it:name} (for example {cmd:gmm(net2:from)}) puts it on the second network. The observed values equal RSiena's targets. Without a behavior; not with
{opt ml}, {opt theta0()}, {opt fix()} or {opt tvcov()}. The first network may be non-directed ({opt sym1}) or two-mode, the second one directed, non-directed or a one-mode network on the
actors of a two-mode first network ({cmd:to} of the two-mode network on the one-mode network, {cmd:net2:from} of the one-mode network on the two-mode one; RSiena offers
no other statistic there). Convergence statistics refer to the weighted moment conditions, see {opt gmm()} of {helpb nwsaom}.
Example: {cmd:nwsaom multinet, net1(f1 f2 f3) net2(g1 g2 g3) eff1(outdegree reciprocity transtrip) eff2(outdegree reciprocity) gmm(crprod from)}.{p_end}

{pstd}
{bf:Constraints between the two networks.} As RSiena ({cmd:sienaDataCreate} detects them, {cmd:sienaDataConstraint} changes them), {cmd:nwsaom multinet} checks all waves of two one-mode networks on
the same actors and, when the first network is {it:higher} (every tie of the second network is also a tie of the first), when the two are {it:disjoint} (never both ties) or when {it:at least one} of
the two ties is present in every dyad, the simulations never leave that state: a change that would violate it is not an alternative. A note names what was found. Option {opt noconstraints} simulates
without the constraints.
{p_end}
{synopt:{opt k3(#)}}replace {opt k3()} of the stored command; a longer Phase 3 gives more precise t-ratios{p_end}
{synopt:{opt seed(#)}}replace {opt seed()} of the stored command{p_end}
{synopt:{opt cores(#)}}replace {opt cores()} of the stored command{p_end}
{synopt:{opt firstg(#)}}replace {opt firstg()} of the stored command{p_end}
{synopt:{opt tconv(#)}}convergence criterion of {opt maxruns()}: every |t| below #; default 0.1, as in RSiena{p_end}
{synopt:{opt tmax(#)}}convergence criterion of {opt maxruns()}: overall maximum convergence ratio below #; default 0.25, as in RSiena{p_end}
{synopt:{opt nodisp:lay}}show one line per run instead of the full output{p_end}
{synopt:{opt ci}, {opt level(#)}, {it:display_options}}display options of the coefficient table ({opt ci}, {opt nopvalues}, {opt cformat()}, ...); given here, they replace those of the stored
command{p_end}

{pstd}
Besides the results of the new fit, {cmd:e(refit_runs)} holds the number of runs and {cmd:e(refit_converged)} whether the last one met both
criteria. Example: {cmd:nwsaom, waves(glasgow1 glasgow2 glasgow3) outdegree reciprocity transtrip k3(200) seed(12345)}, then
{cmd:nwsaom refit, k3(1000) seed(12346)}. Also available after {cmd:nwsaom multinet} ({opt cores()} does not apply there); not
available after {cmd:nwsaom multiplex}.

{pstd}
{bf:Syntax rule.} A property of the data (two-mode, non-directed) is detected from the network; an option changes
how a model is specified or fitted ({opt behavior()}, {opt present()}, {opt fix()}); a different job is a subcommand
({cmd:nwsaom multinet}, {cmd:nwsaom simulate}, {cmd:nwsaom refit}) or a postestimation command ({cmd:estat}). {cmd:nwsaom multiplex} is
deprecated: use {cmd:nwsaom multinet}.


{title:Remarks}

{pstd}
A user manual and reference (archived at Zenodo, {browse "https://doi.org/10.5281/zenodo.23623807":doi:10.5281/zenodo.23623807}, all versions; also nwsaom_manual.pdf in the {cmd:manual} folder of the
package source) covers the model, every option, the complete effects
reference, the validation against siena07 and a list of what RSiena offers that nwsaom does not implement. See {help nwsaom_remarks} for the full
effect-derivation library (every effect's own ministep
formula and how it was verified against RSiena's real source), interaction/multiplex/co-evolution
mechanics, composition-change/missing-data/structural-zero handling, the full performance
benchmark, and the estimation-algorithm background (Method-of-Moments phase structure, rate
estimation).


{title:Postestimation}

{pstd}
{cmd:estat gof} is available after {cmd:nwsaom} (not after {cmd:nwsaom multiplex}).

{pstd}
{cmd:estat gof} reports RSiena's own goodness-of-fit methodology
({cmd:sienaGOF()}/{cmd:plot.sienaGOF()}, Lospinoso & Snijders 2019) - a fundamentally different,
more rigorous construction than a simple descriptive comparison: for each requested auxiliary
statistic (out-degree distribution, in-degree distribution, geodesic-distance distribution - the
same trio RSiena itself uses by default), {opt nsim()} fresh post-fit replicates are simulated at
the fitted coefficients (a genuine, disclosed architectural difference from real RSiena, which
reuses networks already stored during the fit itself - statistically equivalent, since the
Mahalanobis test is agnostic to how its reference draws were generated, only that they are genuine
independent draws at the fitted parameters), and a Mahalanobis-distance hypothesis test (a direct,
verified port of RSiena's own {cmd:applyTest()} construction, including its own Moore-Penrose
pseudoinverse handling of the collinear covariance matrix every distribution-category vector
produces) compares the observed wave's own auxiliary-statistic vector against that simulated
reference distribution. A small p-value (below 0.05, RSiena's own convention) is evidence AGAINST
the fitted model on that statistic. With three or more waves, the auxiliary-statistic vector is
POOLED (summed) across every period before the single test is run - RSiena's own {cmd:join=TRUE}
default, matching this package's own established summation-pooling convention for theta/the
Jacobian. Each statistic's own result is additionally rendered as a violin plot (kernel-density
shape per category, a thin embedded interquartile box, dashed 95% envelope lines, and the observed
value as a red overlay - Stata's standard DIY {cmd:kdensity}+{cmd:twoway rarea, horizontal}
technique, reproducing RSiena's own {cmd:plot.sienaGOF()} panel layout as closely as Stata's
graphics primitives allow) with the test's own p-value as the plot's x-axis title, matching
RSiena's own convention exactly.

{pstd}
To combine the same model fitted to several networks (for example school classes) see {help nwsaom_meta}, the counterpart of RSiena's {cmd:siena08}.

{pstd}
See {help nwsaom_estat} for the full option reference for {cmd:estat gof} (and {cmd:estat mems},
Duxbury's Micro Effects on Macro Structure sensitivity analysis).{p_end}


{title:Network types}

{pstd}
{bf:Directed:} the default model; undirected or tie-symmetric waves are detected and modelled as a non-directed relation, as in RSiena (see {opt symmetric}).
{bf:Valued:} not supported: every wave must hold 0/1 ties (a valued network whose ties are all 1 is accepted; else {help nwdichotomize}); the codes 10 and 11 are
structural zeros and ones. {bf:Two-mode:} supported, with the two-mode effects (see {opt actormode()}). {bf:Signed:} not supported.
Several networks: {help nwsaom##multinet:nwsaom multinet}. See {help nwnetworktypes}.{p_end}


{title:Limitations}

{pstd}
{cmd:nwsaom} estimates {bf:binary} SAOMs (directed one-mode, non-directed and two-mode); remaining limits:

{p2colset 9 13 15 2}{...}
{p2col: o}Two-mode (bipartite) waves are supported (see {help nwsaom_remarks##twomode:Two-mode networks}); temporal-metadata
and waves with tie values other than 0/1 are rejected with an explicit error - never silently coerced.{p_end}
{p2col: o}Composition change (actors joining/leaving between waves, {opt present()}) and missing
tie/behavior data ({opt missnet()}/{opt missbeh()}) are both supported - see
{help nwsaom_remarks##compchange:Composition change} and {help nwsaom_remarks##missingdata:Missing data} in nwsaom_remarks for
each one's own scope and caveats. Joiners and leavers at fractional times inside a period are supported through
{opt joinat()}/{opt leaveat()} (RSiena's {cmd:sienaCompositionChange()} option 1).{p_end}
{p2col: o}Behavior co-evolution ({opt behavior()}) supports several co-evolving behaviors
({cmd:behavior(a1 a2 a3 : linear quadratic avalt | s1 s2 s3 : linear avalt)}), which interact only through the
network; see {help nwsaom_remarks##multibeh:Several behaviors}. The linear shape effect can be split into endowment/creation roles
({opt linearendow}/{opt linearcreation}); the same split is also available for
{opt quadratic}/{opt avalt}/{opt avsim} - see {help nwsaom_remarks##coev:Co-evolution} in nwsaom_remarks.{p_end}
{p2colreset}{...}

{pstd}
Each of {opt nodematch()}/{opt samex()}, {opt nodecov()}, {opt nodeicov()}/{opt altx()},
{opt nodeocov()}/{opt egox()}, {opt simcov()}/{opt simx()} and {opt ratecov()} takes a varlist:
one effect, with its own coefficient, per variable (as RSiena allows any number). Coefficients are
named {it:effect}_{it:variable}, using the spelling of the option given ({cmd:samex(smoke1 sport1)}
gives {cmd:samex_smoke1} and {cmd:samex_sport1}). In e(b), and so in {opt theta0()}, the effect types come in their fixed order and,
within a type, the variables in the order listed; {cmd:matrix list e(b)} shows it.


{marker effects}{...}


{title:Examples}

{pstd}
All examples except the last use the Glasgow friendship data (RSiena's s50 data): three waves of
friendship among 50 pupils ({cmd:glasgow1}-{cmd:glasgow3}) and smoking, alcohol and sport at each
wave ({cmd:smoke1}-{cmd:smoke3}, {cmd:alcohol1}-{cmd:alcohol3}, {cmd:sport1}-{cmd:sport3}).

		{cmd:. nwwebuse glasgow, nwclear}

{pstd}{bf:Network change between two waves, and over three waves}{p_end}
		{cmd:. nwsaom, wave1(glasgow1) wave2(glasgow2) outdegree reciprocity seed(1)}
		{cmd:. nwsaom, waves(glasgow1 glasgow2 glasgow3) outdegree reciprocity seed(1)}

{pstd}{bf:Generalized method of moments} (extra statistics newrecip and realtrans in the moment conditions, as RSiena's {cmd:gmm = TRUE}){p_end}
		{cmd:. nwsaom, waves(glasgow1 glasgow2 glasgow3) outdegree reciprocity transtrip gmm(newrecip realtrans) seed(1)}
		{cmd:. nwsaom, waves(glasgow1 glasgow2 glasgow3) outdegree reciprocity transtrip gmm(egox:alcohol1 simx:alcohol1) seed(1)}
		{cmd:. nwsaom, waves(glasgow1 glasgow2 glasgow3) outdegree reciprocity transtrip behavior(alcohol1 alcohol2 alcohol3) linear quadratic avalt gmm(egox:behavior avalt) seed(1)}

{pstd}{bf:Triadic closure and degree effects}{p_end}
		{cmd:. nwsaom, waves(glasgow1 glasgow2 glasgow3) outdegree reciprocity transtrip cycle3 seed(1)}
		{cmd:. nwsaom, waves(glasgow1 glasgow2 glasgow3) outdegree reciprocity gwesp(.69) indegpopularity outactivity seed(1)}

{pstd}{bf:Covariate effects} (homophily on smoking; ego, alter and similarity effects of alcohol and
sport); {opt detail} also lists RSiena's effect names, the covariate means and every convergence
t-ratio{p_end}
		{cmd:. nwsaom, waves(glasgow1 glasgow2 glasgow3) outdegree reciprocity gwesp(.69) samex(smoke1) egox(alcohol1 sport1) altx(alcohol1 sport1) simx(alcohol1) seed(1)}
		{cmd:. nwsaom, waves(glasgow1 glasgow2 glasgow3) outdegree reciprocity gwesp(.69) samex(smoke1) seed(1) detail}

{pstd}{bf:Interaction}: does the effect of reciprocity depend on the sender's alcohol use?{p_end}
		{cmd:. nwsaom, waves(glasgow1 glasgow2 glasgow3) outdegree reciprocity gwesp(.69) egox(alcohol1) interact(egox#reciprocity) seed(1)}

{pstd}{bf:Goodness of fit}{p_end}
		{cmd:. estat gof}

{pstd}{bf:Restarting from the estimates} when the overall maximum convergence ratio is above 0.25{p_end}
		{cmd:. nwsaom, waves(glasgow1 glasgow2 glasgow3) outdegree reciprocity gwesp(.69) seed(1)}
		{cmd:. matrix b = e(b)}
		{cmd:. nwsaom, waves(glasgow1 glasgow2 glasgow3) outdegree reciprocity gwesp(.69) theta0(`=b[1,1]' `=b[1,2]' `=b[1,3]') seed(2)}

{pstd}{bf:Unconditional estimation} (RSiena's {cmd:cond = FALSE}; restart it with {opt rate0()} as well
as {opt theta0()}){p_end}
		{cmd:. nwsaom, waves(glasgow1 glasgow2 glasgow3) outdegree reciprocity gwesp(.69) unconditional seed(1)}

{pstd}{bf:Covariate-dependent rate}: do heavier drinkers change their friendships more often?{p_end}
		{cmd:. nwsaom, wave1(glasgow1) wave2(glasgow2) outdegree reciprocity ratecov(alcohol1) seed(1)}

{pstd}{bf:Co-evolution of friendship and drinking}: selection ({opt behsim}) and influence
({opt avalt}, or {opt avsim} as the alternative influence effect){p_end}
		{cmd:. nwsaom, waves(glasgow1 glasgow2 glasgow3) outdegree reciprocity gwesp(.69) behsim behavior(alcohol1 alcohol2 alcohol3) linear quadratic avalt seed(1)}
		{cmd:. nwsaom, waves(glasgow1 glasgow2 glasgow3) outdegree reciprocity gwesp(.69) behsim behavior(alcohol1 alcohol2 alcohol3) linear quadratic avsim seed(1)}
		{cmd:. estat gof}

{pstd}{bf:Separate effects for increasing and decreasing behavior} (endowment and creation){p_end}
		{cmd:. nwsaom, wave1(glasgow1) wave2(glasgow2) outdegree reciprocity behavior(alcohol1 alcohol2) linear quadraticendow quadraticcreation seed(1)}

{pstd}{bf:Undirected networks}: symmetrized friendship; RSiena's default model type (forcing), and
the pairwise model in which both actors decide jointly{p_end}
		{cmd:. nwsym glasgow1, generate(u1) mode(max)}
		{cmd:. nwsym glasgow2, generate(u2) mode(max)}
		{cmd:. nwsaom, wave1(u1) wave2(u2) outdegree gwesp(.69) samex(smoke1) seed(1)}
		{cmd:. nwsaom, wave1(u1) wave2(u2) outdegree symtype(joint) seed(1)}

{pstd}{bf:Composition change}: three pupils leave after the first wave ({cmd:p1}, {cmd:p2} mark who
is present){p_end}
		{cmd:. generate byte p1 = 1}
		{cmd:. generate byte p2 = _n > 3}
		{cmd:. nwsaom, wave1(glasgow1) wave2(glasgow2) outdegree reciprocity present(p1 p2) seed(1)}

{pstd}{bf:Missing data}: a missing behavior value ({opt missbeh()}: one 0/1 variable per wave) and
missing tie values ({opt missnet()}: one 0/1 matrix per wave){p_end}
		{cmd:. generate byte mb1 = _n == 5}
		{cmd:. generate byte mb2 = 0}
		{cmd:. nwsaom, wave1(glasgow1) wave2(glasgow2) outdegree reciprocity behavior(alcohol1 alcohol2) linear avalt missbeh(mb1 mb2) seed(1)}
		{cmd:. matrix miss1 = J(50, 50, 0)}
		{cmd:. matrix miss1[1,2] = 1}
		{cmd:. matrix miss2 = J(50, 50, 0)}
		{cmd:. nwsaom, wave1(glasgow1) wave2(glasgow2) outdegree reciprocity missnet(miss1 miss2) seed(1)}

{pstd}{bf:Structural zeros}: dyads that cannot change are coded 10 (structural zero) or 11 (structural one) in the wave networks, as in RSiena; here, ties from pupil 1 to
pupils 11-20 are structural zeros at both waves{p_end}
		{cmd:. nwtomata glasgow1, mat(G1)}
		{cmd:. nwtomata glasgow2, mat(G2)}
		{cmd:. forvalues j = 11/20 {c -(}}
		{cmd:.     mata: G1[1,`j'] = 10; G2[1,`j'] = 10}
		{cmd:. {c )-}}
		{cmd:. mata: st_matrix("g1m", G1); st_matrix("g2m", G2)}
		{cmd:. nwset, mat(g1m) directed name(g1)}
		{cmd:. nwset, mat(g2m) directed name(g2)}
		{cmd:. nwsaom, wave1(g1) wave2(g2) outdegree reciprocity seed(1)}

{pstd}{bf:Threads}: the same results on one thread (the default uses all physical cores){p_end}
		{cmd:. nwsaom, waves(glasgow1 glasgow2 glasgow3) outdegree reciprocity gwesp(.69) cores(1) seed(1)}

{pstd}{bf:Two networks that change together} ({cmd:nwsaom multiplex}). The Glasgow data have one
network, so this example simulates a second one, "advice", that overlaps with friendship:{p_end}
		{cmd:. nwtomata glasgow1, mat(F1)}
		{cmd:. nwtomata glasgow2, mat(F2)}
		{cmd:. set seed 20261001}
		{cmd:. mata: A1 = (F1 :* (runiform(50, 50) :< 0.7) + (runiform(50, 50) :< 0.005)) :> 0}
		{cmd:. mata: _diag(A1, 0)}
		{cmd:. mata: A2 = (A1 :* (runiform(50, 50) :< 0.8) + F2 :* (1 :- A1) :* (runiform(50, 50) :< 0.4)) :> 0}
		{cmd:. mata: _diag(A2, 0)}
		{cmd:. nwset, mat(A1) directed name(advice1)}
		{cmd:. nwset, mat(A2) directed name(advice2)}

{pstd}Each network with outdegree and reciprocity, and the effect of each network on the other:{p_end}
		{cmd:. nwsaom multiplex, netawave1(glasgow1) netawave2(glasgow2) netbwave1(advice1) netbwave2(advice2) crprod crprodb seed(1)}

{pstd}Restarting from the estimates (one starting value per effect of each network):{p_end}
		{cmd:. matrix b = e(b)}
		{cmd:. nwsaom multiplex, netawave1(glasgow1) netawave2(glasgow2) netbwave1(advice1) netbwave2(advice2) crprod crprodb theta01(`=b[1,1]' `=b[1,2]' `=b[1,3]') theta02(`=b[1,4]' `=b[1,5]' `=b[1,6]') seed(2)}


{marker results}{...}
{title:Stored results}

{pstd}
{cmd:nwsaom} stores the following in {cmd:e()}:

{synoptset 26 tabbed}{...}
{p2col 5 26 30 2: Scalars}{p_end}
{synopt:{bf:e(N)}}number of actors (= e(nodes)){p_end}
{synopt:{bf:e(nodes)}}number of actors{p_end}
{synopt:{bf:e(nwaves)}}number of waves supplied{p_end}
{synopt:{bf:e(rate)}}network rate parameter (wave1()/wave2() path; with several behaviors the rate of the first period): conditional estimation, the mean simulated time to reach the observed distance
(RSiena's rate); unconditional, a Method-of-Moments estimate (see {help nwsaom_remarks##estimation:Estimation} in nwsaom_remarks). {opt symmetric}
fits: on RSiena's scale for pairwise models (see {help nwsaom_remarks##undirected:Undirected/symmetric relations} in nwsaom_remarks){p_end}
{synopt:{bf:e(ratecoef)}}{opt ratecov()} fits with one variable: the covariate-rate coefficient; also {bf:e(ratecoef_se)}, {bf:e(ratecoef_tratio)} and (network-only fits)
{bf:e(ratecoef_fixed)}{p_end}
{synopt:{bf:e(behratecoef)}}{opt behratecov()}/{opt behrate()} fits with one effect: its coefficient; also {bf:e(behratecoef_se)} and {bf:e(behratecoef_tratio)}{p_end}
{synopt:{bf:e(rate_actor)}}non-directed fits with {opt wave1()}/{opt wave2()}: the rate at which an actor gets an opportunity to change, the scale of every other {cmd:nwsaom} rate
(differs from e(rate), RSiena's rate, only for the pairwise types force/agree/joint); {cmd:estat gof}, {cmd:estat simulate} and {cmd:estat mems} simulate at this rate{p_end}
{synopt:{bf:e(conditional)}}1 for conditional estimation, 0 for unconditional{p_end}
{synopt:{bf:e(centered)}}1 if the covariates were centred (the default), 0 with {opt nocenter}{p_end}
{synopt:{bf:e(rate_tratio)}}network rate parameter's convergence t-ratio on RSiena's scale, missing under conditional estimation (wave1()/wave2() path only - see
{help nwsaom_remarks##estimation:Estimation} in nwsaom_remarks){p_end}
{synopt:{bf:e(rate_se)}}standard error of e(rate) (wave1()/wave2() path only); conditional estimation: RSiena's, the standard deviation of the simulated times{p_end}
{synopt:{bf:e(has_behavior)}}1 if this is a co-evolution fit ({opt behavior()} specified), 0 otherwise{p_end}
{synopt:{bf:e(p_net)}}number of network-side eval-parameter coefficients (co-evolution fits only; the first e(p_net) columns of e(b)/e(V)/e(tratio) are the network's own, the remainder the behavior's
own, prefixed {cmd:beh_}){p_end}
{synopt:{bf:e(rate_beh)}}estimated behavior rate parameter (co-evolution, wave1()/wave2() path only), estimated jointly with the other parameters (see {help nwsaom_remarks##coev:Co-evolution} in
nwsaom_remarks){p_end}
{synopt:{bf:e(rate_beh_se)}}standard error of e(rate_beh) (co-evolution, wave1()/wave2() path only){p_end}
{synopt:{bf:e(rate_beh_tratio)}}behavior rate parameter's convergence t-ratio on RSiena's scale (co-evolution, wave1()/wave2() path only){p_end}
{synopt:{bf:e(tconv_max)}}RSiena's overall maximum convergence ratio; one of the two criteria of good convergence (below 0.25; the other: every t-ratio in e(tconv) of an estimated parameter below 0.1
in absolute value); computed over the estimated parameters, fixed ones left out, as in RSiena{p_end}
{synopt:{bf:e(twomode)}}1 for a two-mode network, 0 otherwise{p_end}
{synopt:{bf:e(n_actors)}, {bf:e(n_events)}}two-mode fits: the numbers of actors and events{p_end}
{synopt:{bf:e(actormode)}}two-mode fits: the mode of the actors ({opt actormode()}){p_end}
{synopt:{bf:e(fitid)}}identifies the fit; the {cmd:estat} commands and {cmd:nwsaom bayes} check that the model kept in memory belongs to the estimates in {cmd:e()}{p_end}
{synopt:{bf:e(behmean)}}co-evolution fits: the centring value of the behavior{p_end}
{synopt:{bf:e(nbeh)}}fits with several behaviors: the number of behaviors{p_end}
{synopt:{bf:e(ngroups)}}{opt groups()} fits: the number of groups ({bf:e(nwaves)} is then the number of waves of {opt waves()}){p_end}
{synopt:{bf:e(tconv_max_ml)}}{opt ml} fits: the largest absolute t-ratio of the scores{p_end}
{synopt:{bf:e(ml_cov_ok)}}{opt ml} fits: 1 if the information matrix was positive definite, 0 if the standard errors are those of the complete-data information{p_end}
{synopt:{bf:e(ml_seconds)}}{opt ml} fits: seconds used by the maximum likelihood step{p_end}

{p2col 5 26 30 2: Macros}{p_end}
{synopt:{bf:e(cmd)}}{bf:nwsaom}{p_end}
{synopt:{bf:e(cmdline)}}the command as typed; {help nwsaom##refit:nwsaom refit} reruns it{p_end}
{synopt:{bf:e(title)}}title of estimation{p_end}
{synopt:{bf:e(gmm)}}the GMoM statistics of {opt gmm()}, if used{p_end}
{synopt:{bf:e(waves)}}list of wave network names, in temporal order{p_end}
{synopt:{bf:e(symtype)}}non-directed fits only: the model type, {bf:forcing}, {bf:confirmation}, {bf:force}, {bf:agree}, or {bf:joint}{p_end}
{synopt:{bf:e(modeltype)}}non-directed fits only: RSiena's modelType number of e(symtype) (2, 3, 4, 5, 6){p_end}
{synopt:{bf:e(wave1)}}first wave name (wave1()/wave2() path only){p_end}
{synopt:{bf:e(wave2)}}second wave name (wave1()/wave2() path only){p_end}
{synopt:{bf:e(behavior)}}list of behavior variable names, one per wave, in temporal order (co-evolution fits only){p_end}
{synopt:{bf:e(estat_cmd)}}{bf:nwsaom_estat} (postestimation dispatch){p_end}
{synopt:{bf:e(version)}}version of {cmd:nwsaom}{p_end}
{synopt:{bf:e(engine)}}{bf:native} if the simulations ran in the C plugin, {bf:mata} if in Mata (then also a warning before the estimation, a note after the table and {bf:e(engine_why)}){p_end}
{synopt:{bf:e(engine_why)}}why the Mata simulator was used (empty with the native plugin){p_end}
{synopt:{bf:e(rsiena_labels)}}RSiena's effect names of the coefficients, in {bf:e(b)}'s order, separated by "|" (e.g. "alcohol1 ego", "same smoke1", "alcohol1 ego x reciprocity"){p_end}
{synopt:{bf:e(tvcov)}}names of the time-varying covariates of {opt tvcov()} (empty without){p_end}
{synopt:{bf:e(behavior_names)}}fits with several behaviors: the names of the behaviors{p_end}
{synopt:{bf:e(ratecov)}}{opt ratecov()} fits: the rate covariates{p_end}
{synopt:{bf:e(behratecov)}, {bf:e(behrate)}}{opt behratecov()}/{opt behrate()} fits: the options as given{p_end}
{synopt:{bf:e(groupvar)}}{opt groups()} fits: the group variable{p_end}
{synopt:{bf:e(present)}, {bf:e(joinat)}, {bf:e(leaveat)}, {bf:e(missnet)}, {bf:e(missbeh)}}the composition-change and missing-data options as given (empty without){p_end}
{synopt:{bf:e(estimator)}}{bf:ml} after a fit with {opt ml}{p_end}

{p2col 5 26 30 2: Matrices}{p_end}
{synopt:{bf:e(b)}}coefficient vector (eval parameters only - excludes rate; network then behavior for a co-evolution fit, see e(p_net) above){p_end}
{synopt:{bf:e(V)}}variance-covariance matrix (eval parameters only){p_end}
{synopt:{bf:e(tratio)}}1 x nparam convergence t-ratios on RSiena's scale (phase-3 mean deviation / its standard deviation), one per coefficient of e(b) - the matching columns of e(tconv){p_end}
{synopt:{bf:e(rates)}}1 x (nwaves-1) per-period network rate parameters (waves() path only), as e(rate){p_end}
{synopt:{bf:e(rate_tratios)}}1 x (nwaves-1) per-period network rate convergence t-ratios (waves() path only){p_end}
{synopt:{bf:e(rates_se)}}1 x (nwaves-1) per-period standard errors of e(rates) (waves() path only){p_end}
{synopt:{bf:e(rates_actor)}}non-directed fits with {opt waves()}: the per-actor network rate of every period, as e(rate_actor); {cmd:estat gof}, {cmd:estat simulate} and {cmd:estat mems} simulate at
these rates{p_end}
{synopt:{bf:e(rates_beh)}}1 x (nwaves-1) per-period estimated behavior rate parameters (co-evolution, waves() path only){p_end}
{synopt:{bf:e(rate_beh_tratios)}}1 x (nwaves-1) per-period behavior rate convergence t-ratios (co-evolution, waves() path only){p_end}
{synopt:{bf:e(rates_beh_se)}}1 x (nwaves-1) per-period standard errors of e(rates_beh) (co-evolution, waves() path only){p_end}
{synopt:{bf:e(ratecoefs)}}{opt ratecov()} fits: 1 x K covariate-rate coefficients, columns named by the variables; also {bf:e(ratecoefs_se)},
{bf:e(ratecoefs_tratio)} and (network-only fits) {bf:e(ratecoefs_fixed)}{p_end}
{synopt:{bf:e(behratecoefs)}}{opt behratecov()}/{opt behrate()} fits: 1 x K coefficients; also {bf:e(behratecoefs_se)}, {bf:e(behratecoefs_tratio)}, and {bf:e(rc_target)} (observed statistics of the
covariate rate effects){p_end}
{synopt:{bf:e(groupn)}, {bf:e(groupwaves)}}{opt groups()} fits: the number of actors and of waves of every group{p_end}
{synopt:{bf:e(rates_group)}, {bf:e(rates_period)}}{opt groups()} fits: for every column of {bf:e(rates)}, its group and its period in RSiena's numbering{p_end}
{synopt:{bf:e(rates_ml)}}{opt ml} fits: 3 x periods, the maximum likelihood rates, their standard errors and convergence t-ratios ({bf:e(rates_beh_ml)} the same for the behavior){p_end}
{synopt:{bf:e(ml_score)}}{opt ml} fits: the mean score of phase 3 of every parameter (effects, then rates){p_end}
{synopt:{bf:e(covmeans)}}means of the covariates of {opt egox()}/{opt altx()}/{opt nodecov()}/{opt ratecov()}, columns named by the variables (subtracted unless {opt nocenter}){p_end}
{synopt:{bf:e(tconv)}}RSiena-style convergence t-ratios (phase-3 mean deviation / its standard deviation), one per parameter including the rates; all
below 0.1 in absolute value indicates good convergence. Only the estimated parameters count: the t-ratio of a parameter held fixed (with {opt fix()}, or kept at its starting value because its
derivative was not positive) is stored but not judged, and e(tconv_max) leaves the fixed parameters out. Printed after the coefficient table, followed by e(tconv_max).{p_end}

{pstd}
{cmd:estat gof} stores the following in {cmd:r()}, one pair per requested statistic (default
{bf:outdegree}/{bf:indegree}/{bf:geodesic}):

{synoptset 26 tabbed}{...}
{p2col 5 26 30 2: Scalars}{p_end}
{synopt:{bf:r(p_{it:stat})}}empirical Mahalanobis-distance test p-value for that statistic{p_end}
{synopt:{bf:r(mhd_{it:stat})}}observed vector's own Mahalanobis distance from the simulated mean{p_end}

{pstd}
{cmd:nwsaom multiplex} stores the following in {cmd:e()}:

{synoptset 26 tabbed}{...}
{p2col 5 26 30 2: Scalars}{p_end}
{synopt:{bf:e(N)}}number of actors{p_end}
{synopt:{bf:e(rate1)}, {bf:e(rate2)}}rates of networks A and B{p_end}
{synopt:{bf:e(rate1_se)}, {bf:e(rate2_se)}}their standard errors{p_end}
{synopt:{bf:e(tconv_max)}}overall maximum convergence ratio{p_end}
{p2col 5 26 30 2: Macros}{p_end}
{synopt:{bf:e(cmd)}}{bf:nwsaom_multiplex}{p_end}
{synopt:{bf:e(engine)}}{bf:native} or {bf:mata}{p_end}
{p2col 5 26 30 2: Matrices}{p_end}
{synopt:{bf:e(b)}}coefficients: {bf:net1_outdegree}, {bf:net1_reciprocity}, [{bf:net1_x_crprod}], {bf:net2_outdegree}, {bf:net2_reciprocity}, [{bf:net2_x_crprod}]{p_end}
{synopt:{bf:e(V)}}their covariance matrix{p_end}
{synopt:{bf:e(tconv)}}convergence t-ratios of the coefficients and the two rates{p_end}
{pstd}
Without {opt theta01()}/{opt theta02()} the model is fitted by {cmd:nwsaom multinet}, whose results (below) are kept as well.{p_end}

{pstd}
{cmd:nwsaom multinet} stores the following in {cmd:e()}:

{synoptset 26 tabbed}{...}
{p2col 5 26 30 2: Scalars}{p_end}
{synopt:{bf:e(N)}}number of nodes{p_end}
{synopt:{bf:e(nwaves)}}number of waves{p_end}
{synopt:{bf:e(twomode1)}, {bf:e(twomode2)}}1 if the first / second network is two-mode{p_end}
{synopt:{bf:e(n_actors)}, {bf:e(n_events)}}with a two-mode network: the numbers of actors and events{p_end}
{synopt:{bf:e(tconv_max)}}overall maximum convergence ratio{p_end}
{p2col 5 26 30 2: Macros}{p_end}
{synopt:{bf:e(cmd)}}{bf:nwsaom_multinet}{p_end}
{synopt:{bf:e(cmdline)}}the command as typed; {help nwsaom##refit:nwsaom refit} reruns it{p_end}
{synopt:{bf:e(version)}}version of {cmd:nwsaom}{p_end}
{synopt:{bf:e(estat_cmd)}}{bf:nwsaom_estat}{p_end}
{synopt:{bf:e(engine)}}{bf:native} or {bf:mata}{p_end}
{p2col 5 26 30 2: Matrices}{p_end}
{synopt:{bf:e(b)}, {bf:e(V)}}coefficients ({cmd:net1_*}, {cmd:net2_*}, then the behavior effects) and their covariance matrix{p_end}
{synopt:{bf:e(target)}}observed statistics of the effects{p_end}
{synopt:{bf:e(rates)}}rates per period (columns): rows {bf:rate_net1}, {bf:rate_net2} [, {bf:rate_beh}], then their standard errors {bf:se_net1}, {bf:se_net2} [, {bf:se_beh}]{p_end}
{synopt:{bf:e(tconv)}}convergence t-ratios{p_end}


{title:References}

{pstd}
Snijders, T.A.B. (2001). The statistical evaluation of social network dynamics. {it:Sociological Methodology}, 31(1), 361-395. (SAOM/Method of Moments)

{pstd}
Snijders, T.A.B., van de Bunt, G.G., Steglich, C.E.G. (2010). Introduction to stochastic
actor-based models for network dynamics. {it:Social Networks}, 32(1), 44-60.

{pstd}
Ripley, R.M., Snijders, T.A.B., Boda, Z., Voros, A., Preciado, P. (2024). Manual for RSiena.
University of Oxford. {browse "https://www.stats.ox.ac.uk/~snijders/siena/":stats.ox.ac.uk/~snijders/siena/}

{pstd}
Lospinoso, J., Snijders, T.A.B. (2019). Goodness of fit for stochastic actor-oriented models.
{it:Methodological Innovations}, 12(3).

{pstd}
{cmd:nwsaom} was developed from RSiena and is distributed under the GNU General Public License, version 3.
It is not affiliated with or endorsed by the RSiena project.


{marker plugin}{...}
{title:Compiled plugin and Mata library}

{pstd}
{cmd:net install} installs the compiled plugins (macOS, Linux and Windows) and the compiled Mata library of {cmd:nwsaom}.

{pstd}
{bf:Plugin.} If the plugin of your platform is missing, older than the {cmd:.ado} files or does not work on your computer, compile it there with
{cmd:nwinstall, buildplugin(nwsaom)}. It fetches the C source, compiles it with the C compiler of your computer (macOS, Linux and Windows) and installs the
plugin. Restart Stata afterwards. {help nwinstall##buildplugin:nwinstall} says which compiler is needed. The C source also comes with
{cmd:net get nwsaom, from(https://raw.githubusercontent.com/thomas-u-grund/nwsaom/main)}, which copies it into the current directory, and is in the folder
{cmd:native/} of the repository at {browse "https://github.com/thomas-u-grund/nwsaom"}.

{pstd}
{bf:Mata library.} If the Mata library of {cmd:nwsaom} (lnwsaom1.mlib and lnwsaom2.mlib) does not load in your Stata, for example with r(3499) because a newer Stata built it,
build it with your own Stata: {cmd:nwinstall, buildmata(nwsaom)}. Restart Stata afterwards. The library is compiled against the core library, so if the core
library does not load either, use {cmd:nwinstall, buildmata(all)}. The build clears the data and the Mata objects in memory. See {help nwinstall##buildmata:nwinstall}.


{marker manual}{...}
{title:Manual}

{pstd}
A user manual (PDF in the {cmd:manual} folder of the package source) is archived at Zenodo, {browse "https://doi.org/10.5281/zenodo.23623807":doi:10.5281/zenodo.23623807}, all versions. Please cite it
by that address and report the package version printed by {cmd:nwsaom version}.
{p_end}


{marker version}{...}
{marker provenance}{...}
{title:Version}

{p 8 17 2}
{cmd:nwsaom version}
{p_end}

{pstd}
{cmd:nwsaom version} displays the installed release of {cmd:nwsaom}, the version of the {cmd:nwcommands} core, the license and the version of the R package that the results were compared with, and the
native plugin in use. It stores the release in {cmd:r(version)} and {cmd:r(date)}, the core version in {cmd:r(core)}, and the license in {cmd:r(license)}. After estimation by the method of moments,
the release that produced the results is in {cmd:e(version)}; quote it when reporting an analysis. {cmd:nwversion} lists the core and all installed model packages.
{p_end}


{title:Author}

{pstd}
Thomas U. Grund, RWTH Aachen University{break}
{browse "https://github.com/thomas-u-grund/nwsaom"}


{* try-it-first: begin}{...}
{title:Try it first}

{pstd}
A short exercise in the browser introduces the idea before the command
(about five minutes, no Stata needed). The last step of the exercise runs the same network in Stata:{p_end}
{p 8 10 2}{browse "https://nwcommands.org/play/saom-steps/":Chose them, or became like them?}:
Friends end up alike. Did they choose each other, or did they become alike?
Then read {browse "https://nwcommands.org/nwsaom/tutorial-4-selection-influence/":nwsaom Tutorial 4: Selection and influence}.{p_end}

{* try-it-first: end}{...}

{title:Also see}

	{help nwergm}, {help nwset}, {help nwrandom}

{hline}
{pstd}{it:nwsaom version 1.16.1, 20 December 2026}{p_end}{* nwversion}
