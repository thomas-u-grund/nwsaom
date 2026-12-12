*! version 1.16.0  12dec2026 nwcommands: post-estimation for nwsaom (harmonisation units 21+26, RSiena-faithful GOF + co-evolution, N-wave)
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
/*
	nwsaom_estat.ado -- post-estimation commands for nwsaom (SAOM/
	Method-of-Moments). v1: `estat gof` only.

	See the development notes ("GOF (estat gof)" and "Co-evolution
	(network + behavior)") and the development notes for the design
	account.

	HARMONISATION UNIT 26 (co-evolution) added a fourth default auxiliary
	statistic, `behavior` (RSiena's own `BehaviorDistribution`), whenever
	the last `nwsaom` fit in memory used `behavior()` - see the roadmap's
	own unit-26 entry for the full account, including a real Stata
	`tempname`-recycling bug found and fixed while wiring this in (every
	Mata-persistent object in this file now uses an explicit, namespaced
	name - `__nwsaom_gof_densemat` etc. - rather than `tempname`, which is
	only safe for objects that never outlive the ISSUING program).

	HARMONISATION UNIT 21 - COMPLETE REBUILD, replacing units 19-20's own
	Statnet/`nwergm'-style GOF (mean degree/avg geodesic/triad-census
	table, box-and-whisker plot) entirely, per explicit user direction
	("build the gof plot entirely like in Rsiena. drop anything else").
	That earlier version was ported from `nwergm_estat.ado`'s own `estat
	gof` WITHOUT first checking whether it matches how real RSiena itself
	does GOF - it does not, a real process gap caught only when the user
	asked directly. Verified this time BEFORE writing any code (this
	session's own established discipline): the installed RSiena package
	retains its function bodies even without raw source files
	(`get(..., envir=asNamespace("RSiena"))` reads them directly).
	Real RSiena's own GOF (`sienaGOF()`/`plot.sienaGOF()`, rsiena's own R
	source) is a fundamentally different, more rigorous methodology than
	Statnet's own descriptive comparison:

	1. AUXILIARY STATISTICS, not raw model terms - a user-chosen summary
	   function of the network (RSiena's own standard trio: out-degree
	   distribution, in-degree distribution, geodesic distance
	   distribution - `OutdegreeDistribution`/`IndegreeDistribution`/
	   `GeodesicDistribution` in real RSiena). This file's own v1 scope
	   matched that trio exactly (`stats()` option, default "outdegree
	   indegree geodesic"). **Harmonisation unit 162 added a fifth
	   `stats()` value, `triad`** - RSiena's own `TriadCensus`, the full
	   16-category MAN census, reusing `nwtriads`' real census machinery
	   (see `nwsaom_gof_triadvec` below) exactly the way `nwergm_estat.ado`
	   already does for its own (differently-structured) GOF report. A
	   genuine, disclosed difference from the other three auxiliary
	   statistics: `TriadCensus` returns RAW counts, not proportions -
	   verified directly against the installed RSiena package's own R
	   source rather than assumed by analogy to the other three.

	2. A REAL HYPOTHESIS TEST (Mahalanobis distance, Lospinoso & Snijders
	   2019), not just an eyeball comparison - verified EXACTLY from
	   RSiena's own `applyTest()` closure inside `sienaGOF()`:
	     a       = cov(simulated draws)              // k x k
	     ainv    = ginv(a)                            // Moore-Penrose
	               pseudoinverse (Mata: pinv()) - REQUIRED, not merely
	               convenient: a distribution's own categories are
	               collinear (e.g. out-degree proportions sum to 1), so
	               `a' is genuinely rank-deficient, and a plain inverse
	               would not exist.
	     simMHD  = for each simulated draw, (draw-mean)' ainv (draw-mean)
	     obsMHD  = (observed-mean)' ainv (observed-mean)
	     p       = P(simMHD >= obsMHD), estimated as the empirical
	               proportion of simulated draws whose own MHD exceeds
	               the observed's - a permutation-style p-value, NOT a
	               chi-square/normal-theory one (`twoTailed=FALSE' is
	               RSiena's own default, matching this file's own
	               default: reject for a SMALL p, i.e. the observed
	               network is an outlier relative to the simulated
	               distribution).
	   `saom_gof_mhdtest()' below is a direct, faithful port of this
	   exact construction.

	3. POOLING ACROSS PERIODS BY SUMMATION is real RSiena's own DEFAULT
	   (`join=TRUE' in `sienaGOF()' - not merely one option among several,
	   the one nobody has to ask for) - the auxiliary-statistic VECTOR is
	   summed across every period before the single MHD test is run, the
	   exact same "sum-across-periods" pooling convention this codebase
	   already uses for theta/the Jacobian (harmonisation units 17-18,
	   SaomEstimateRMMulti() - unw_saom.do) - genuinely consistent with
	   an already-established design choice, not a new one invented for
	   GOF. **Harmonisation unit 162 implemented `join=FALSE` too**, as
	   the Stata-idiomatic `join(off)` option - a SEPARATE MHD test (and
	   violin) per wave-period, REPLACING the pooled test entirely rather
	   than adding to it (matching real RSiena's own semantics: `join` is
	   a single toggle, not two independent reports). The pooled
	   (default) computation path is untouched by this addition - the
	   per-period vectors are accumulated ALONGSIDE the existing pooled
	   ones during the very same simulation loop (no extra simulation
	   work), and the reporting loop below simply branches on which set
	   of vectors to feed the (unmodified) MHD test with.

	4. THE PLOT: a VIOLIN (kernel density shape) per category, not a
	   plain box-and-whisker - real RSiena's own `panel.violin()` +
	   a thin embedded `panel.bwplot(box.ratio=0.1)` + dashed 2.5th/
	   97.5th percentile envelope lines + the OBSERVED value as a
	   red connected line/points/labels (`plot.sienaGOF()`'s own exact
	   `panelFunction`) + the test's own p-value as the plot's x-axis
	   title (RSiena's own `xlabel = paste("p:", round(x$p,3))`) - this
	   file's own `nwsaom_estat_gofviolin' below reproduces all of this
	   via Stata's own `kdensity'+`twoway rarea, horizontal' (Stata has
	   no native violin geom; this is the standard community DIY
	   technique - a real, own reimplementation, not a literal Lattice
	   port, since Stata's own graphics engine is not R's `lattice').

	Simulation source differs, disclosed: real RSiena's own `iterations`
	reuses networks ALREADY simulated and stored during the fit itself
	(`returnDeps=TRUE'); `nwsaom` has no such storage today, so this file
	runs `nsim' FRESH post-hoc simulations instead (same "restart fresh
	from each period's own observed starting wave, never chained" rule
	SaomEstimateRM()/SaomEstimateRMMulti() themselves already use). This
	does not change the STATISTICAL construction (the MHD test is
	agnostic to how the reference distribution's draws were generated,
	only that they are genuine, independent draws at the fitted
	parameters) - disclosed as a real, deliberate architectural
	difference, not silently glossed over.
*/

capture program drop nwsaom_estat
program define nwsaom_estat, rclass
	_nwsaom_libcheck
	// estat convergence needs the estimates only (e(tconv)), not the model kept in Mata
	gettoken __es_sub __es_rest : 0, parse(" ,")
	if lower(`"`__es_sub'"') == "convergence" {
		nwsaom_estat_convergence `__es_rest'
		return add
		exit
	}
	// the Mata model kept for postestimation must belong to the estimates in memory (not after estimates restore of an
	// earlier fit, or after a later nwsaom call that was refused or failed after it had started to replace the model)
	if `"`e(cmd)'"' == "nwsaom" & e(fitid) < . {
		mata: st_numscalar("__nwsaom_fidok", SaomFitIdIs(st_numscalar("e(fitid)")))
		if scalar(__nwsaom_fidok) != 1 {
			scalar drop __nwsaom_fidok
			di as err "{p 0 0 2}the model of the nwsaom estimates in memory is no longer available for postestimation: a later nwsaom call has replaced it (or these estimates were restored from an earlier fit). Rerun the fit; {bf:nwsaom refit} reruns it starting from these estimates.{p_end}"
			exit 498
		}
		scalar drop __nwsaom_fidok
	}
	local __es_frame = c(frame)
	capture noisily nwsaom_estat_run `0'
	local __es_rc = _rc
	capture mata: mata drop __nwsaom_gofopts
	capture mata: mata drop __nwsaom_gof_setrates
	// an error inside a simulation can leave the user in the plugin's data frame
	if `"`c(frame)'"' != `"`__es_frame'"' {
		frame change `__es_frame'
		capture frame drop __saom_native
	}
	if `__es_rc' exit `__es_rc'
	return add
end

capture program drop nwsaom_estat_run
program define nwsaom_estat_run, rclass
	gettoken subcmd rest : 0, parse(" ,")
	local subcmd = lower(trim("`subcmd'"))
	if `"`e(cmd)'"' == "nwsaom" & e(ngroups) < . & e(nbeh) < . {
		if e(nbeh) > 1 {
			di as err "{p 0 0 2}estat `subcmd' is implemented after a fit with one behavior; it is not implemented after a fit with several behaviors in {bf:behavior()}.{p_end}"
			exit 198
		}
	}
	if e(behevents) == 1 & inlist("`subcmd'", "gof", "simulate") {
		di as err "{p 0 0 2}estat `subcmd' is not implemented after a fit with a behavior of the events of a two-mode network (the second node set); it is available after a two-mode fit without such a behavior and after a behavior of the actors.{p_end}"
		exit 198
	}
	if `"`e(cmd)'"' == "nwsaom" & e(ngroups) < . & e(twomode) == 1 & inlist("`subcmd'", "gof", "simulate", "importance", "score", "timetest") {
		di as err "{p 0 0 2}estat `subcmd' is not implemented after a fit with groups() and a two-mode network.{p_end}"
		exit 198
	}
	if `"`e(cmd)'"' == "nwsaom" & e(ngroups) < . & "`subcmd'" == "gof" & !strpos(`"`rest'"', "grp(") {
		nwsaom_estat_gofgroups `rest'
		return add
		exit
	}
	if `"`e(cmd)'"' == "nwsaom" & e(ngroups) < . & "`subcmd'" == "simulate" & !strpos(`"`rest'"', "grp(") {
		nwsaom_estat_simgroups `rest'
		return add
		exit
	}
	if `"`e(cmd)'"' == "nwsaom" & e(ngroups) < . & "`subcmd'" == "importance" & !strpos(`"`rest'"', "grp(") {
		nwsaom_estat_impgroups `rest'
		return add
		exit
	}
	if `"`e(cmd)'"' == "nwsaom" & e(ngroups) < . & !inlist("`subcmd'", "timetest", "score", "gof", "simulate", "importance") {
		di as err "estat `subcmd' is not implemented after a fit with groups() (implemented: gof, simulate, importance, score, timetest)."
		exit 198
	}
	if `"`e(cmd)'"' == "nwsaom_continuous" {
		if "`subcmd'" == "gof" {
			nwsaom_estat_gofct `rest'
			return add
			exit
		}
		if "`subcmd'" == "simulate" {
			nwsaom_estat_simct `rest'
			return add
			exit
		}
		if !inlist("`subcmd'", "score", "timetest") | 1 {
			di as err "{p 0 0 2}estat `subcmd' is not implemented after nwsaom continuous (available: {bf:gof}, {bf:simulate}).{p_end}"
			exit 198
		}
	}
	if `"`e(cmd)'"' == "nwsaom_multiplex" {
		di as err "{p 0 0 2}estat `subcmd' is not available after nwsaom multiplex; fit the model with {bf:nwsaom multinet}, after which {bf:estat score} and {bf:estat timetest} are available.{p_end}"
		exit 321
	}
	if `"`e(cmd)'"' == "nwsaom_multinet" & "`subcmd'" == "simulate" {
		nwsaom_estat_simmn `rest'
		return add
		exit
	}
	if `"`e(cmd)'"' == "nwsaom_multinet" & "`subcmd'" == "importance" {
		nwsaom_estat_impmn `rest'
		return add
		exit
	}
	if `"`e(cmd)'"' == "nwsaom_multinet" & "`subcmd'" == "gof" {
		nwsaom_estat_gofmn `rest'
		return add
		exit
	}
	if `"`e(cmd)'"' == "nwsaom_multinet" & !inlist("`subcmd'", "score", "timetest") {
		di as err "{p 0 0 2}estat `subcmd' is not implemented after nwsaom multinet (implemented: {bf:gof}, {bf:simulate}, {bf:importance}, {bf:score}, {bf:timetest}).{p_end}"
		exit 198
	}
	if `"`e(cmd)'"' == "nwsaom" {
		mata: st_numscalar("__nwsaom_sflast", SaomStructLastOn())
		if scalar(__nwsaom_sflast) == 1 {
			mata: SaomStructRestoreLast()
		}
		if scalar(__nwsaom_sflast) == 1 & !inlist("`subcmd'", "gof", "mems", "simulate", "importance", "score", "timetest") {
			di as err "{p 0 0 2}estat `subcmd' is not implemented after a fit with structural zeros or ones (the codes 10 and 11 in the wave networks); implemented: gof, mems, simulate, importance, score, timetest.{p_end}"
			exit 198
		}
	}
	// RSiena's Offset of the fit (offset()): the simulations of estat use it (SaomOffsetSend())
	global NWSAOM_OFFSET ""
	if e(offset) < . global NWSAOM_OFFSET = e(offset)
	global NWSAOM_BEHABS ""
	if e(behabs) < . global NWSAOM_BEHABS = e(behabs)
	if e(settings) == 1 {
		if !inlist("`subcmd'", "gof", "simulate", "importance") {
			di as err "{p 0 0 2}estat `subcmd' is not implemented after a fit of the settings model ({bf:settings}); implemented: {bf:gof}, {bf:simulate}, {bf:importance}.{p_end}"
			exit 198
		}
		// the universal and primary setting rates of every period: the simulations of estat gof and estat simulate use them (SaomSettingsSend1())
		mata: __nwsaom_gof_setrates = st_matrix("e(rates)")
	}
	if e(behevents) == 1 & inlist("`subcmd'", "gof", "simulate") {
		di as err "{p 0 0 2}estat `subcmd' is not implemented after a fit with a behavior of the events of a two-mode network (the second node set).{p_end}"
		exit 198
	}
	if "`e(tvcov)'" != "" {
		di as err "{p 0 0 2}estat `subcmd' is not implemented after a fit with time-varying covariates ({bf:tvcov()}).{p_end}"
		exit 198
	}
	if "`e(behratecov)'`e(behrate)'" != "" | (e(has_behavior) == 1 & "`e(ratecov)'" != "") {
		di as err "{p 0 0 2}estat `subcmd' is not implemented after a fit with a behavior and covariate rate effects ({bf:ratecov()}, {bf:behratecov()}, {bf:behrate()}).{p_end}"
		exit 198
	}
	if "`subcmd'" == "gof" {
		nwsaom_estat_gof `rest'
		// see nwergm_estat.ado's own identical `return add' - without
		// it, r() results set inside nwsaom_estat_gof (a SEPARATE
		// rclass program) do not survive as this program's own return
		// values once it exits.
		return add
	}
	else if "`subcmd'" == "mems" {
		nwsaom_estat_mems `rest'
		return add
	}
	else if "`subcmd'" == "score" {
		nwsaom_estat_score `rest'
		return add
	}
	else if "`subcmd'" == "timetest" {
		nwsaom_estat_timetest `rest'
		return add
	}
	else if "`subcmd'" == "importance" {
		nwsaom_estat_importance `rest'
		return add
	}
	else if "`subcmd'" == "simulate" {
		nwsaom_estat_simulate `rest'
		return add
	}
	else {
		di as err "{p 0 0 2}estat `subcmd' not allowed after nwsaom - only {bf:gof}, {bf:mems}, {bf:simulate}, {bf:score}, {bf:timetest}, {bf:importance} and {bf:convergence} are currently supported.{p_end}"
		exit 321
	}
end

capture program drop nwsaom_estat_gof
program define nwsaom_estat_gof, rclass
	syntax [, NSIM(integer 50) SEED(integer -1) STATS(string) AUXiliary(string) MAXDEG(integer 15) ///
		MAXDIST(integer 6) TWOTAILED NAME(string) JOIN(string) GRP(integer 0) SAVing(string) EXPort(string asis) *]
	capture _nw_gfinish version
	if _rc | r(api) < 1 {
		di as err `"{p 0 0 2}estat gof needs nwcommands 3.29.0 or later (the installed core is older). Update: {stata ado update nwcommands:ado update nwcommands}, or run nwinstall.{p_end}"'
		exit 199
	}
	_nw_gfinish check, always name(`"`name'"') saving(`"`saving'"') export(`"`export'"') gopts(`"`options'"') default(gof) cmd(estat gof)
	local saving `"`r(saving)'"'
	// graph options go to every violin plot (they are read by nwsaom_estat_gofviolin)
	mata: __nwsaom_gofopts = st_local("options")

	// harmonisation unit 162: real RSiena's own `join=FALSE' (sienaGOF()'s
	// non-default option) - a SEPARATE MHD test per wave-period instead of
	// pooling (summing) the auxiliary statistic across periods first. Only
	// two states exist, so a plain string toggle (empty = default
	// join=TRUE/pooled, "off" = join=FALSE/per-period) rather than a
	// numlist/onoff-typed option - matches this codebase's own existing
	// idiom for similar binary "off" switches (e.g. `nonative').
	if !inlist("`join'", "", "off") {
		di as err "{p 0 0 2}join() only accepts {bf:off} (v1 scope - omit join() entirely for the default pooled/join=TRUE behavior).{p_end}"
		exit 198
	}
	local __gof_join = ("`join'" != "off")

	if `"`e(cmd)'"' != "nwsaom" {
		di as err "last nwsaom estimates not found"
		exit 301
	}
	if e(nbeh) > 1 & e(nbeh) < . {
		nwsaom_estat_gofmb `0'
		return add
		exit
	}

	if "`e(twomode)'" == "1" {
		// two-mode: the degree distributions of the actors by events network (rows: actors, columns: events)
		if "`stats'" == "" local stats "outdegree indegree"
		foreach __s of local stats {
			if !inlist("`__s'", "outdegree", "indegree") {
				di as err "{p 0 0 2}after a two-mode fit, estat gof supports stats() {bf:outdegree} (the number of events of an actor) and {bf:indegree} (the number of actors of an event); got `__s'.{p_end}"
				exit 198
			}
		}
	}
	capture mata: __nwsaom_last_M.nparam()
	if _rc {
		di as err "{p 0 0 2}no fitted nwsaom model available for simulation - re-run nwsaom before estat gof.{p_end}"
		exit 498
	}
	if `seed' != -1 {
		set seed `seed'
	}
	if `nsim' < 5 {
		di as err "{p 0 0 2}nsim() must be at least 5 - the Mahalanobis test needs a genuine reference distribution, not a handful of draws.{p_end}"
		exit 198
	}

	// --- harmonisation unit 26: co-evolution models default to a FOURTH
	// auxiliary statistic, `behavior' (RSiena's own BehaviorDistribution),
	// alongside the existing network trio - per explicit user requirement,
	// a co-evolution model's own GOF check must cover more than just
	// network structure. e(has_behavior) is ALWAYS present (0 or 1) for
	// any nwsaom fit, old or new, so this check is safe regardless of
	// which model produced the estimates in memory.
	local __gof_coev = e(has_behavior)
	if "`stats'" == "" {
		if `__gof_coev' local stats "outdegree indegree geodesic behavior"
		else local stats "outdegree indegree geodesic"
	}
	// auxiliary(prog): RSiena's sienaGOF(auxiliaryFunction = ) - a user program prog (class rclass) that gets the NAME of a network and returns the
	// statistic as a row vector in r(stat); it is called for the observed and for every simulated network of each period
	if `"`auxiliary'"' != "" {
		capture program list `auxiliary'
		if _rc {
			di as err "{p 0 0 2}auxiliary(): program {bf:`auxiliary'} not found.{p_end}"
			exit 111
		}
		if !strpos(" `stats' ", " auxiliary ") local stats "`stats' auxiliary"
	}
	foreach __gof_s of local stats {
		if "`__gof_s'" == "auxiliary" & `"`auxiliary'"' == "" {
			di as err "{p 0 0 2}stats(auxiliary) needs the option {bf:auxiliary(}{it:program}{bf:)}.{p_end}"
			exit 198
		}
		if !inlist("`__gof_s'", "outdegree", "indegree", "geodesic", "behavior", "triad", "auxiliary") {
			di as err "{p 0 0 2}stats() only supports {bf:outdegree}, {bf:indegree}, {bf:geodesic}, {bf:behavior}, {bf:triad}, {bf:auxiliary} (v1 scope; got `__gof_s').{p_end}"
			exit 198
		}
		if "`__gof_s'" == "behavior" & !`__gof_coev' {
			di as err "{p 0 0 2}stats(behavior) requires a co-evolution fit (nwsaom's own {bf:behavior()} option) - the last nwsaom estimates in memory have no behavior variable.{p_end}"
			exit 198
		}
	}

	local nodes = e(nodes)
	local nwaves = e(nwaves)
	local nperiods = `nwaves' - 1

	tempname bmat
	matrix `bmat' = e(b)

	// per-period rate(s): e(rate) (scalar) for the exactly-two-wave
	// wave1()/wave2() path, e(rates) (1 x nperiods matrix) for the
	// waves() path (harmonisation unit 17) - `confirm matrix' is the
	// reliable way to tell which is actually present (e(rate) is a
	// scalar, not testable via a string-macro check).
	capture confirm matrix e(rates)
	if _rc == 0 {
		tempname __gof_ratesmat
		matrix `__gof_ratesmat' = e(rates)
		forvalues __pd = 1/`nperiods' {
			local __gof_rate`__pd' = `__gof_ratesmat'[1,`__pd']
		}
	}
	else {
		local __gof_rate1 = e(rate)
	}
	// non-directed fits report e(rate)/e(rates) on RSiena's scale; the
	// simulation uses the per-actor rates e(rate_actor) (wave1()/wave2())
	// or e(rates_actor) (one per period) and the ministep of e(symtype)
	local __gof_symtype = 0
	if "`e(symtype)'" != "" {
		capture confirm matrix e(rates_actor)
		if _rc == 0 {
			tempname __gof_ramat
			matrix `__gof_ramat' = e(rates_actor)
			forvalues __pd = 1/`nperiods' {
				local __gof_rate`__pd' = `__gof_ramat'[1,`__pd']
			}
		}
		else local __gof_rate1 = e(rate_actor)
		local __gof_symtypes "joint force agree forcing confirmation"
		local __gof_symtype : list posof "`e(symtype)'" in __gof_symtypes
	}
	// harmonisation unit 26: co-evolution's own SEPARATE behavior rate,
	// per-period just like the network rate above ("extend it to N
	// waves" - e(rates_beh), a 1 x nperiods matrix, for the waves()
	// path; e(rate_beh), a scalar, for the exactly-two-wave path).
	capture confirm matrix e(rates_beh)
	if _rc == 0 {
		tempname __gof_ratesbehmat
		matrix `__gof_ratesbehmat' = e(rates_beh)
		forvalues __pd = 1/`nperiods' {
			local __gof_ratebeh`__pd' = `__gof_ratesbehmat'[1,`__pd']
		}
	}
	else {
		local __gof_ratebeh1 = e(rate_beh)
	}

	// one group of a fit with groups (called by nwsaom_estat_gofgroups): the graphs and the model of that group, its rates
	local __gof_gname "__nwsaom_last_G"
	if `grp' > 0 {
		nwsaom_gof_groupbegin, group(`grp')
		local nodes = r(nodes)
		local nwaves = r(nwaves)
		local nperiods = `nwaves' - 1
		forvalues __pd = 1/`nperiods' {
			local __gof_rate`__pd' = r(rate`__pd')
			if `__gof_coev' local __gof_ratebeh`__pd' = r(ratebeh`__pd')
		}
		local __gof_gname "__nwsaom_gofg_G"
	}
	capture mata: mata drop __nwsaom_gof_cfg
	if `__gof_coev' {
		// harmonisation unit 26: co-evolution is Mata-only in v1 (no
		// native port yet, the development notes' own unit-26 entry) -
		// SaomNativeSetup() only knows about the NETWORK model and would
		// silently ignore the co-evolving behavior's own influence on
		// the network if used here, so it is not even attempted.
		local __gof_usenative = 0
		local __nwsaom_gof_pnet = e(p_net)
	}
	else {
		mata: __nwsaom_gof_cfg = SaomNativeSetup(__nwsaom_last_M)
		mata: st_numscalar("__nwsaom_gof_native", __nwsaom_gof_cfg.eligible & SaomNativeAvailable())
		local __gof_usenative = __nwsaom_gof_native
	}
	// ratecov(): the covariates and coefficients of the fit
	mata: __nwsaom_gof_rcattr = J(0, 0, 0)
	mata: __nwsaom_gof_rccoef = J(1, 0, 0)
	if "`e(ratecov)'" != "" {
		mata: __nwsaom_gof_rcattr = st_data(1::`=e(nodes)', "`e(ratecov)'")
		mata: __nwsaom_gof_rccoef = st_matrix("e(ratecoefs)")
		if `grp' > 0 mata: __nwsaom_gof_rcattr = SaomGroupsRateCov("`e(ratecov)'", `=e(centered)', `grp')
	}

	// --- observed auxiliary-statistic vectors, POOLED (summed) across
	// every period - real RSiena's own `join=TRUE' default (this file's
	// own header comment), the same pooling convention
	// SaomEstimateRMMulti() already uses for theta/the Jacobian. Behavior
	// (unit 26, N-wave extension) is now pooled the SAME way: each
	// period `pd' contributes its own ENDING wave's behavior
	// distribution, via __nwsaom_last_Behwaves[pd+1] (the pointer array
	// nwsaom.ado itself builds over all N waves) - not the old
	// two-wave-only hardcoded __nwsaom_beh_endvals.
	foreach __gof_s of local stats {
		if "`__gof_s'" == "geodesic" local __gof_k`__gof_s' = `maxdist' + 1
		else if "`__gof_s'" == "behavior" {
			mata: st_local("__gof_kbehavior", strofreal(__nwsaom_beh_maxval - __nwsaom_beh_minval + 1))
		}
		else if "`__gof_s'" == "triad" local __gof_k`__gof_s' = 16
		else if "`__gof_s'" == "auxiliary" {
			// the length of the user's statistic: one call on the first observed end network
			mata: __nwsaom_gof_densemat = SaomStructObsDense(`__gof_gname'2, 1)
			nwsaom_gof_auxvec __nwsaom_gof_densemat __nwsaom_gof_thisval `auxiliary'
			mata: st_local("__gof_kauxiliary", strofreal(cols(__nwsaom_gof_thisval)))
			mata: mata drop __nwsaom_gof_densemat
		}
		else local __gof_k`__gof_s' = `maxdeg' + 2
		mata: __nwsaom_gof_obs_`__gof_s' = J(1, `__gof_k`__gof_s'', 0)
		// join(off): also need each period's own UN-pooled vector kept
		// separately (see the accumulation loop below) - initialized here
		// alongside the pooled accumulator so both stay in lockstep.
		if !`__gof_join' {
			forvalues __pd = 1/`nperiods' {
				mata: __nwsaom_gof_obsP`__pd'_`__gof_s' = J(1, `__gof_k`__gof_s'', 0)
			}
		}
	}
	forvalues __pd = 1/`nperiods' {
		local __pdend = `__pd' + 1
		if `__gof_coev' & strpos(" `stats' ", " behavior ") {
			mata: __nwsaom_gof_thisval = saom_gof_behdist(*__nwsaom_last_Behwaves[`__pdend'], __nwsaom_beh_minval, __nwsaom_beh_maxval)
			mata: __nwsaom_gof_obs_behavior = __nwsaom_gof_obs_behavior + __nwsaom_gof_thisval
			if !`__gof_join' mata: __nwsaom_gof_obsP`__pd'_behavior = __nwsaom_gof_thisval
		}
		// NOT `tempname' here (real, found-the-hard-way bug, harmonisation
		// unit 26): a Stata `tempname' string is only guaranteed unique
		// for the ISSUING PROGRAM's own lifetime - once that program
		// returns, Stata's own allocator is free to reissue the SAME
		// underlying name to a LATER, unrelated tempname() call. Every
		// `__td_*' object nwsaom.ado itself builds via `tempname' (e.g.
		// `__td_recip') is a MATA variable meant to persist indefinitely
		// (referenced by pointer from __nwsaom_last_M's own `td' array,
		// unw_ergm.do), entirely outside Stata's own tempname lifecycle -
		// if a LATER `tempname' call in THIS program happens to be
		// reissued that same string and then does `mata: `name' = ...',
		// it silently overwrites the SAME Mata variable `td' still
		// points to, corrupting the model out from under it (confirmed:
		// this manifested as "[6,6] found where scalar required" inside
		// sn_change_mutual() - a real SaomTermData variable had been
		// clobbered with a to_dense() 6x6 matrix by exactly this
		// mechanism). Explicit, namespaced Mata names side-step the
		// entire Stata-tempname-recycling risk.
		mata: __nwsaom_gof_densemat = SaomStructObsDense(`__gof_gname'`__pdend', `__pd')
			if "`e(twomode)'" == "1" mata: __nwsaom_gof_densemat = __nwsaom_gof_densemat[selectindex(vec(__nwsaom_tm_isactor)), selectindex(vec(__nwsaom_tm_isactor) :== 0)]
		foreach __gof_s of local stats {
			if "`__gof_s'" == "outdegree" {
				mata: __nwsaom_gof_thisval = saom_gof_degdist(__nwsaom_gof_densemat, `maxdeg')
				mata: __nwsaom_gof_obs_outdegree = __nwsaom_gof_obs_outdegree + __nwsaom_gof_thisval
				if !`__gof_join' mata: __nwsaom_gof_obsP`__pd'_outdegree = __nwsaom_gof_thisval
			}
			if "`__gof_s'" == "indegree" {
				mata: __nwsaom_gof_thisval = saom_gof_indegdist(__nwsaom_gof_densemat, `maxdeg')
				mata: __nwsaom_gof_obs_indegree = __nwsaom_gof_obs_indegree + __nwsaom_gof_thisval
				if !`__gof_join' mata: __nwsaom_gof_obsP`__pd'_indegree = __nwsaom_gof_thisval
			}
			if "`__gof_s'" == "geodesic" {
				mata: __nwsaom_gof_thisval = saom_gof_geodist(__nwsaom_gof_densemat, `maxdist')
				mata: __nwsaom_gof_obs_geodesic = __nwsaom_gof_obs_geodesic + __nwsaom_gof_thisval
				if !`__gof_join' mata: __nwsaom_gof_obsP`__pd'_geodesic = __nwsaom_gof_thisval
			}
			// harmonisation unit 162: full 16-category MAN triad census,
			// RSiena's own TriadCensus() auxiliary statistic - see
			// nwsaom_gof_triadvec's own header comment below for why this
			// needs a real temporary NWdef network (nwtriads' own real
			// census machinery), not a pure-Mata function like the three
			// distributions above.
			if "`__gof_s'" == "triad" {
				nwsaom_gof_triadvec __nwsaom_gof_densemat __nwsaom_gof_thisval
				mata: __nwsaom_gof_obs_triad = __nwsaom_gof_obs_triad + __nwsaom_gof_thisval
				if !`__gof_join' mata: __nwsaom_gof_obsP`__pd'_triad = __nwsaom_gof_thisval
			}
			if "`__gof_s'" == "auxiliary" {
				nwsaom_gof_auxvec __nwsaom_gof_densemat __nwsaom_gof_thisval `auxiliary'
				mata: __nwsaom_gof_obs_auxiliary = __nwsaom_gof_obs_auxiliary + __nwsaom_gof_thisval
				if !`__gof_join' mata: __nwsaom_gof_obsP`__pd'_auxiliary = __nwsaom_gof_thisval
			}
		}
		mata: mata drop __nwsaom_gof_densemat
	}
	capture mata: mata drop __nwsaom_gof_thisval

	// --- simulated auxiliary-statistic matrices (nsim x k per stat) -
	// each ROW is one FULL replicate: one fresh simulated draw PER
	// PERIOD (never chained across periods or draws, matching
	// SaomEstimateRM()/SaomEstimateRMMulti()'s own simulation contract),
	// summed across periods into a single pooled vector for that
	// replicate - matches the observed side's own identical pooling. For
	// a co-evolution fit, EVERY replicate simulates network and behavior
	// JOINTLY (SaomSimulateIntervalCoev(), unw_saom.do) regardless of
	// which stats() were actually requested - the fitted coefficients
	// were estimated jointly, so a network-only simulation would not be
	// faithful to the fitted model even when only network statistics are
	// being checked.
	foreach __gof_s of local stats {
		mata: __nwsaom_gof_sim_`__gof_s' = J(`nsim', `__gof_k`__gof_s'', 0)
		if !`__gof_join' {
			forvalues __pd = 1/`nperiods' {
				mata: __nwsaom_gof_simP`__pd'_`__gof_s' = J(`nsim', `__gof_k`__gof_s'', 0)
			}
		}
	}
	// harmonisation unit 26, N-wave extension: the behavior overallMean
	// used by SaomBehavior.init() is pooled across ALL N waves - the
	// same pooling SaomEstimateRMCoevMulti() itself uses (unw_saom.do)
	// for the very same field - not just the two endpoint waves.
	if `__gof_coev' {
		mata: __nwsaom_gof_allbehvals = *__nwsaom_last_Behwaves[1]
		forvalues __w = 2/`nwaves' {
			mata: __nwsaom_gof_allbehvals = __nwsaom_gof_allbehvals \ *__nwsaom_last_Behwaves[`__w']
		}
		mata: st_numscalar("__nwsaom_gof_behmean", SaomBehCentre(__nwsaom_gof_allbehvals))
		local __gof_behoverallmean = __nwsaom_gof_behmean
		mata: mata drop __nwsaom_gof_allbehvals
	}
	// 1.5.2: without the triad census the simulation loop runs in one Mata function (saom_gof_simloop(), the same calls
	// in the same order, so the same random numbers and results; the triad census needs Stata commands per network)
	local __gof_fast = !strpos(" `stats' ", " triad ") & !strpos(" `stats' ", " auxiliary ") & "`e(twomode)'" != "1"
	if `__gof_fast' {
		local __gof_rl ""
		local __gof_rbl ""
		forvalues __pd = 1/`nperiods' {
			local __gof_rl "`__gof_rl'`=cond(`__pd'>1, ",", "")'`__gof_rate`__pd''"
			if `__gof_coev' local __gof_rbl "`__gof_rbl'`=cond(`__pd'>1, ",", "")'`__gof_ratebeh`__pd''"
		}
		if !`__gof_coev' local __gof_rbl "J(1,0,0)"
		local __gof_pn = cond(`__gof_coev', "`__nwsaom_gof_pnet'", "0")
		local __gof_bm = cond(`__gof_coev', "`__gof_behoverallmean'", "0")
		mata: saom_gof_simloop(tokens("`stats'"), `nsim', `nperiods', "`__gof_gname'", `__gof_coev', `__gof_join', st_matrix("`bmat'"), `__gof_pn', (`__gof_rl'), (`__gof_rbl'), `__gof_symtype', `grp', ("`e(present)'`e(joinat)'`e(leaveat)'" != ""), `maxdeg', `maxdist', `__gof_bm')
	}
	else forvalues __s = 1/`nsim' {
		foreach __gof_s of local stats {
			mata: __nwsaom_gof_row_`__gof_s' = J(1, `__gof_k`__gof_s'', 0)
		}
		forvalues __pd = 1/`nperiods' {
			mata: __nwsaom_gof_Gwork = SaomGraph()
			mata: SaomCopyGraph(`__gof_gname'`__pd', __nwsaom_gof_Gwork)
			mata: SaomStructPeriodSet(`__pd')
			if `grp' == 0 mata: SaomSimPresSet(`__pd')
			if `__gof_coev' {
				// N-wave extension: seed THIS period's own simulation from
				// THIS period's own starting wave
				// (__nwsaom_last_Behwaves[__pd]), not always wave 1, and
				// use THIS period's own behavior rate, not a single shared
				// scalar.
				// avsim's own data-derived similarityMean constant
				// (harmless 0 whenever avsim was not in the fitted
				// model) - reused from the persisted __nwsaom_last_Mbeh,
				// exactly as nwsaom.ado itself already computed it once
				// at fit time, not recomputed here.
				mata: __nwsaom_gof_Behwork = SaomBehavior()
				mata: __nwsaom_gof_Behwork.init(*__nwsaom_last_Behwaves[`__pd'], __nwsaom_beh_minval, __nwsaom_beh_maxval, `__gof_behoverallmean', __nwsaom_last_Mbeh.simMean)
				mata: __nwsaom_gof_eng = SaomGofSimCoev(__nwsaom_gof_Gwork, __nwsaom_last_M, st_matrix("`bmat'")[1,1..`__nwsaom_gof_pnet'], ///
					__nwsaom_gof_Behwork, __nwsaom_last_Mbeh, st_matrix("`bmat'")[1,(`__nwsaom_gof_pnet'+1)..cols(st_matrix("`bmat'"))], `__gof_rate`__pd'', `__gof_ratebeh`__pd'', `__gof_symtype')
				if strpos(" `stats' ", " behavior ") {
					mata: __nwsaom_gof_thisval = saom_gof_behdist(__nwsaom_gof_Behwork.values, __nwsaom_beh_minval, __nwsaom_beh_maxval)
					mata: __nwsaom_gof_row_behavior = __nwsaom_gof_row_behavior + __nwsaom_gof_thisval
					if !`__gof_join' mata: __nwsaom_gof_simP`__pd'_behavior[`__s',.] = __nwsaom_gof_thisval
				}
			}
			else {
				// the fitted model, native when the plugin covers it
				// (endowment/creation, structural(), ratecov(), present(),
				// non-directed types)
				if `grp' > 0 & "`e(present)'`e(joinat)'`e(leaveat)'" != "" mata: SaomGroupsPresSet(`grp', `__pd')
				mata: __nwsaom_gof_eng = SaomGofSimNet(__nwsaom_gof_Gwork, __nwsaom_last_M, st_matrix("`bmat'"), `__gof_rate`__pd'', `__gof_symtype', __nwsaom_gof_rcattr, __nwsaom_gof_rccoef)
			}
			// see the observed-side block above (harmonisation unit 26)
			// for why this is an explicit Mata name, not `tempname'.
			mata: __nwsaom_gof_densemat = __nwsaom_gof_Gwork.to_dense()
			if "`e(twomode)'" == "1" mata: __nwsaom_gof_densemat = __nwsaom_gof_densemat[selectindex(vec(__nwsaom_tm_isactor)), selectindex(vec(__nwsaom_tm_isactor) :== 0)]
			foreach __gof_s of local stats {
				if "`__gof_s'" == "outdegree" {
					mata: __nwsaom_gof_thisval = saom_gof_degdist(__nwsaom_gof_densemat, `maxdeg')
					mata: __nwsaom_gof_row_outdegree = __nwsaom_gof_row_outdegree + __nwsaom_gof_thisval
					if !`__gof_join' mata: __nwsaom_gof_simP`__pd'_outdegree[`__s',.] = __nwsaom_gof_thisval
				}
				if "`__gof_s'" == "indegree" {
					mata: __nwsaom_gof_thisval = saom_gof_indegdist(__nwsaom_gof_densemat, `maxdeg')
					mata: __nwsaom_gof_row_indegree = __nwsaom_gof_row_indegree + __nwsaom_gof_thisval
					if !`__gof_join' mata: __nwsaom_gof_simP`__pd'_indegree[`__s',.] = __nwsaom_gof_thisval
				}
				if "`__gof_s'" == "geodesic" {
					mata: __nwsaom_gof_thisval = saom_gof_geodist(__nwsaom_gof_densemat, `maxdist')
					mata: __nwsaom_gof_row_geodesic = __nwsaom_gof_row_geodesic + __nwsaom_gof_thisval
					if !`__gof_join' mata: __nwsaom_gof_simP`__pd'_geodesic[`__s',.] = __nwsaom_gof_thisval
				}
				if "`__gof_s'" == "triad" {
					nwsaom_gof_triadvec __nwsaom_gof_densemat __nwsaom_gof_thisval
					mata: __nwsaom_gof_row_triad = __nwsaom_gof_row_triad + __nwsaom_gof_thisval
					if !`__gof_join' mata: __nwsaom_gof_simP`__pd'_triad[`__s',.] = __nwsaom_gof_thisval
				}
				if "`__gof_s'" == "auxiliary" {
					nwsaom_gof_auxvec __nwsaom_gof_densemat __nwsaom_gof_thisval `auxiliary'
					mata: __nwsaom_gof_row_auxiliary = __nwsaom_gof_row_auxiliary + __nwsaom_gof_thisval
					if !`__gof_join' mata: __nwsaom_gof_simP`__pd'_auxiliary[`__s',.] = __nwsaom_gof_thisval
				}
			}
			mata: mata drop __nwsaom_gof_densemat
		}
		foreach __gof_s of local stats {
			mata: __nwsaom_gof_sim_`__gof_s'[`__s',.] = __nwsaom_gof_row_`__gof_s'
		}
	}
	capture mata: mata drop __nwsaom_gof_Gwork __nwsaom_gof_cres __nwsaom_gof_Behwork __nwsaom_gof_coevres __nwsaom_gof_thisval

	// --- the Mahalanobis test + violin plot, per auxiliary statistic.
	local __gof_twotailed = ("`twotailed'" != "")
	di
	di as txt "Goodness of fit: Mahalanobis distance test"
	di as res `nsim' as txt " simulations at the estimates" _continue
	if `__gof_join' {
		if `nperiods' > 1 di as txt ", " as res `nperiods' as txt " periods pooled"
		else di ""
	}
	else di as txt ", one test per period"
	local __gof_graphs ""
	di
	di as txt "{hline 21}{c TT}{hline 32}"
	di as txt %20s "Statistic" " {c |}" %14s "Mahalanobis" %9s "P-value" %9s "Fit"
	di as txt "{hline 21}{c +}{hline 32}"
	foreach __gof_s of local stats {
	  if `__gof_join' {
		mata: st_numscalar("__nwsaom_gof_p", .)
		mata: st_numscalar("__nwsaom_gof_obsmhd", .)
		mata: saom_gof_mhdtest(__nwsaom_gof_sim_`__gof_s', __nwsaom_gof_obs_`__gof_s', `__gof_twotailed', "__nwsaom_gof_p", "__nwsaom_gof_obsmhd")
		local __gof_pval = __nwsaom_gof_p
		local __gof_mhd = __nwsaom_gof_obsmhd

		local __gof_label = proper("`__gof_s'")
		di as txt %20s "`__gof_label'" " {c |}" as res %14.3f `__gof_mhd' %9.3f `__gof_pval' ///
			as txt %9s cond(`__gof_pval' < 0.05, "rejected", "ok")

		local __gof_thisname = cond("`name'"=="", "gof_`__gof_s'", "`name'_`__gof_s'")
		local __gof_graphs "`__gof_graphs' `__gof_thisname'"
		local __gof_behminval = 0
		if "`__gof_s'" == "behavior" mata: st_local("__gof_behminval", strofreal(__nwsaom_beh_minval))
		nwsaom_estat_gofviolin __nwsaom_gof_sim_`__gof_s' __nwsaom_gof_obs_`__gof_s' ///
			"`__gof_label' distribution" "`__gof_thisname'" `__gof_k`__gof_s'' `__gof_pval' "`__gof_s'" `maxdeg' `maxdist' `__gof_behminval'

		return scalar p_`__gof_s' = `__gof_pval'
		return scalar mhd_`__gof_s' = `__gof_mhd'
	  }
	  else {
		forvalues __pd = 1/`nperiods' {
			mata: st_numscalar("__nwsaom_gof_p", .)
			mata: st_numscalar("__nwsaom_gof_obsmhd", .)
			mata: saom_gof_mhdtest(__nwsaom_gof_simP`__pd'_`__gof_s', __nwsaom_gof_obsP`__pd'_`__gof_s', `__gof_twotailed', "__nwsaom_gof_p", "__nwsaom_gof_obsmhd")
			local __gof_pval = __nwsaom_gof_p
			local __gof_mhd = __nwsaom_gof_obsmhd

			local __gof_label = proper("`__gof_s'") + " (period `__pd')"
			di as txt %20s abbrev("`__gof_label'", 20) " {c |}" as res %14.3f `__gof_mhd' %9.3f `__gof_pval' ///
				as txt %9s cond(`__gof_pval' < 0.05, "rejected", "ok")

			local __gof_thisname = cond("`name'"=="", "gof_`__gof_s'_p`__pd'", "`name'_`__gof_s'_p`__pd'")
			local __gof_graphs "`__gof_graphs' `__gof_thisname'"
			local __gof_behminval = 0
			if "`__gof_s'" == "behavior" mata: st_local("__gof_behminval", strofreal(__nwsaom_beh_minval))
			nwsaom_estat_gofviolin __nwsaom_gof_simP`__pd'_`__gof_s' __nwsaom_gof_obsP`__pd'_`__gof_s' ///
				"`__gof_label' distribution" "`__gof_thisname'" `__gof_k`__gof_s'' `__gof_pval' "`__gof_s'" `maxdeg' `maxdist' `__gof_behminval'

			return scalar p_`__gof_s'_p`__pd' = `__gof_pval'
			return scalar mhd_`__gof_s'_p`__pd' = `__gof_mhd'
		}
	  }
	}
	di as txt "{hline 21}{c BT}{hline 32}"
	di as txt "{p 0 0 2}rejected: P < 0.05 (" cond(`__gof_twotailed', "two", "one") "-tailed); the model does not reproduce this statistic{p_end}"
	// the graph names, broken between names
	local __gof_line "Violin plots:"
	foreach __g of local __gof_graphs {
		if strlen("`__gof_line' `__g'") > 78 {
			di as txt "`__gof_line'"
			local __gof_line " "
		}
		local __gof_line "`__gof_line' `__g'"
	}
	di as txt "`__gof_line'"
	_nw_gfinish save, graphs(`__gof_graphs') saving(`"`saving'"') export(`"`export'"') `=cond(e(ngroups) < ., "always", "")'

	capture mata: mata drop __nwsaom_gof_cfg
	foreach __gof_s of local stats {
		capture mata: mata drop __nwsaom_gof_obs_`__gof_s' __nwsaom_gof_sim_`__gof_s' __nwsaom_gof_row_`__gof_s'
		if !`__gof_join' {
			forvalues __pd = 1/`nperiods' {
				capture mata: mata drop __nwsaom_gof_obsP`__pd'_`__gof_s' __nwsaom_gof_simP`__pd'_`__gof_s'
			}
		}
	}
	// BUGFIX: a bare (uncaptured) trivial `local' does NOT reset a stale
	// nonzero _rc left by an earlier failed internal `capture' above (of
	// which this program has several, e.g. around the mata drops just
	// above and nwtriads/nwgeodesic calls elsewhere in this file) -
	// confirmed by direct empirical test (see nwergm_estat.ado's own
	// identical, now-fixed bug for the full account). Only a command
	// wrapped in `capture' itself resets _rc, since `capture' explicitly
	// manages it as part of its own contract; an uncaptured command,
	// however trivial or substantive, does not touch a pre-existing
	// stale value at all.
	capture qui local __nwsaom_gof_donothing = 0
end

// estat gof after a fit with several behaviors: the network statistics and one behavior distribution per behavior (RSiena's
// sienaGOF(..., BehaviorDistribution, varName = <behavior>)); the simulations are the plugin's (no Mata implementation)
capture program drop nwsaom_estat_gofmb
program define nwsaom_estat_gofmb, rclass
	syntax [, NSIM(integer 50) SEED(integer -1) STATS(string) MAXDEG(integer 15) ///
		MAXDIST(integer 6) TWOTAILED NAME(string) JOIN(string) GRP(integer 0) SAVing(string) EXPort(string asis) *]
	capture _nw_gfinish version
	if _rc | r(api) < 1 {
		di as err `"{p 0 0 2}estat gof needs nwcommands 3.29.0 or later (the installed core is older). Update: {stata ado update nwcommands:ado update nwcommands}, or run nwinstall.{p_end}"'
		exit 199
	}
	_nw_gfinish check, always name(`"`name'"') saving(`"`saving'"') export(`"`export'"') gopts(`"`options'"') default(gof) cmd(estat gof)
	local saving `"`r(saving)'"'
	// graph options go to every violin plot (they are read by nwsaom_estat_gofviolin)
	mata: __nwsaom_gofopts = st_local("options")
	if !inlist("`join'", "", "off") {
		di as err "{p 0 0 2}join() only accepts {bf:off}.{p_end}"
		exit 198
	}
	local jn = ("`join'" != "off")
	if `nsim' < 5 {
		di as err "{p 0 0 2}nsim() must be at least 5 - the Mahalanobis test needs a genuine reference distribution, not a handful of draws.{p_end}"
		exit 198
	}
	if `seed' != -1 set seed `seed'
	local nb = e(nbeh)
	local bnames `e(behavior_names)'
	local nper = e(nwaves) - 1
	if "`stats'" == "" local stats "outdegree indegree geodesic behavior"
	// the keys of the statistics: behavior is one statistic per behavior (key beh<b>)
	local keys ""
	foreach s of local stats {
		if !inlist("`s'", "outdegree", "indegree", "geodesic", "behavior", "triad") {
			di as err "{p 0 0 2}stats() only supports {bf:outdegree}, {bf:indegree}, {bf:geodesic}, {bf:behavior}, {bf:triad} (got `s').{p_end}"
			exit 198
		}
		if "`s'" == "behavior" forvalues b = 1/`nb' {
			local keys `keys' beh`b'
		}
		else local keys `keys' `s'
	}
	local keys : list uniq keys
	tempname par
	matrix `par' = e(rates_beh)
	mata: __nwsaom_gofmb_par = (st_matrix("e(b)"), st_matrix("e(rates)"), vec(st_matrix("`par'")')')
	foreach k of local keys {
		if "`k'" == "geodesic" local K`k' = `maxdist' + 1
		else if "`k'" == "triad" local K`k' = 16
		else if substr("`k'", 1, 3) == "beh" mata: st_local("K`k'", strofreal(__ns_mbmax[`=substr("`k'", 4, .)'] - __ns_mbmin[`=substr("`k'", 4, .)'] + 1))
		else local K`k' = `maxdeg' + 2
		mata: __nwsaom_gof_sim_`k' = J(`nsim', `K`k'', 0)
		mata: __nwsaom_gof_obs_`k' = J(1, `K`k'', 0)
		forvalues pd = 1/`nper' {
			mata: __nwsaom_gof_simP`pd'_`k' = J(`nsim', `K`k'', 0)
		}
	}
	mata: saom_gof_simloopmb(tokens("`keys'"), `nsim', `nper', __nwsaom_gofmb_par, `maxdeg', `maxdist')

	local tt = ("`twotailed'" != "")
	di
	di as txt "Goodness of fit: Mahalanobis distance test"
	di as res `nsim' as txt " simulations at the estimates" _continue
	if `jn' {
		if `nper' > 1 di as txt ", " as res `nper' as txt " periods pooled"
		else di ""
	}
	else di as txt ", one test per period"
	local graphs ""
	di
	di as txt "{hline 21}{c TT}{hline 32}"
	di as txt %20s "Statistic" " {c |}" %14s "Mahalanobis" %9s "P-value" %9s "Fit"
	di as txt "{hline 21}{c +}{hline 32}"
	foreach k of local keys {
		local st "`k'"
		local lab = proper("`k'")
		local bmin = 0
		if substr("`k'", 1, 3) == "beh" {
			local b = substr("`k'", 4, .)
			local bn : word `b' of `bnames'
			local st "behavior"
			local lab "Behavior `bn'"
			mata: st_local("bmin", strofreal(__ns_mbmin[`b']))
			local k2 = substr("behavior_`bn'", 1, 26)
		}
		else local k2 "`k'"
		local pds = cond(`jn', "0", "1/`nper'")
		foreach pd of numlist `pds' {
			local sfx = cond(`pd' == 0, "", "P`pd'")
			local psfx = cond(`pd' == 0, "", "_p`pd'")
			mata: st_numscalar("__nwsaom_gof_p", .)
			mata: st_numscalar("__nwsaom_gof_obsmhd", .)
			mata: saom_gof_mhdtest(__nwsaom_gof_sim`sfx'_`k', __nwsaom_gof_obs`sfx'_`k', `tt', "__nwsaom_gof_p", "__nwsaom_gof_obsmhd")
			local pval = __nwsaom_gof_p
			local mhd = __nwsaom_gof_obsmhd
			local lab2 = "`lab'" + cond(`pd' == 0, "", " (period `pd')")
			di as txt %20s abbrev("`lab2'", 20) " {c |}" as res %14.3f `mhd' %9.3f `pval' as txt %9s cond(`pval' < 0.05, "rejected", "ok")
			local gn = cond("`name'" == "", "gof_`k2'`psfx'", "`name'_`k2'`psfx'")
			local graphs "`graphs' `gn'"
			nwsaom_estat_gofviolin __nwsaom_gof_sim`sfx'_`k' __nwsaom_gof_obs`sfx'_`k' "`lab2' distribution" "`gn'" `K`k'' `pval' "`st'" `maxdeg' `maxdist' `bmin'
			return scalar p_`k2'`psfx' = `pval'
			return scalar mhd_`k2'`psfx' = `mhd'
		}
	}
	di as txt "{hline 21}{c BT}{hline 32}"
	di as txt "{p 0 0 2}rejected: P < 0.05 (" cond(`tt', "two", "one") "-tailed); the model does not reproduce this statistic{p_end}"
	local line "Violin plots:"
	foreach g of local graphs {
		if strlen("`line' `g'") > 78 {
			di as txt "`line'"
			local line " "
		}
		local line "`line' `g'"
	}
	di as txt "`line'"
	_nw_gfinish save, graphs(`graphs') saving(`"`saving'"') export(`"`export'"') `=cond(e(ngroups) < ., "always", "")'
	foreach k of local keys {
		capture mata: mata drop __nwsaom_gof_obs_`k' __nwsaom_gof_sim_`k'
		forvalues pd = 1/`nper' {
			capture mata: mata drop __nwsaom_gof_obsP`pd'_`k' __nwsaom_gof_simP`pd'_`k'
		}
	}
	capture mata: mata drop __nwsaom_gofmb_par
	capture qui local __nwsaom_gof_donothing = 0
end

// Full 16-category MAN triad census (harmonisation unit 162), matching
// real RSiena's own TriadCensus() auxiliary statistic EXACTLY: RAW
// counts, NOT normalized to proportions the way outdegree/indegree/
// geodesic above are - verified directly against the installed RSiena
// package's own R source (`get("TriadCensus", envir=asNamespace("RSiena"))`):
// `tc[1] <- 1/6*N*(N-1)*(N-2) - sum(tc[2:16])`, i.e. the "003" (empty
// triad) count is derived by subtraction from the total triad count,
// with every category left as a plain count - a genuine, disclosed
// difference from this file's other three auxiliary statistics, not an
// oversight (matches this whole effort's own standing instruction: when
// in doubt, mimic what R/RSiena actually does). SAOM networks are always
// directed (the development notes: "SAOM's own ministep formulation is
// inherently directed" - undirected relations remain unimplemented, and
// nwsaom's own e()-space never stores a directedness flag at all, unlike
// nwergm), so this always requests the full 16-category census, matching
// RSiena's own unconditional `levls = 1:16` default - no undirected-
// network special case is needed here the way nwergm_estat.ado's own
// analogous triad-census code needs one (nwergm supports both
// directednesses).
//
// Reuses nwtriads' own real MAN-census machinery via a temporary NWdef
// network materialized from the dense adjacency matrix - the SAME
// preserve/nwset/nwtriads/nwdrop idiom nwergm_estat.ado's own triad-
// census code already established (including its own documented,
// pre-existing nwtriads zero-tie crash defense, wrapped in `capture'
// here too since a near-empty simulated draw is a real possibility).
// Category order matches nwtriads.ado's own r(_XXX) scalar set exactly
// (and nwergm_estat.ado's own identical `__gof_triadcats' ordering) -
// nwsaom_estat_gofviolin's own triad x-axis labels below MUST stay in
// this same order.
// estat gof, auxiliary(): the user's statistic of one dense adjacency matrix. The matrix becomes a temporary network, the user's program gets its name
// and returns the statistic as a row vector in r(stat).
capture program drop nwsaom_gof_auxvec
program define nwsaom_gof_auxvec
	args matname outname prog

	preserve
	qui drop _all
	mata: st_numscalar("__nwsaom_gof_auxn", rows(`matname'))
	qui set obs `=__nwsaom_gof_auxn'
	capture nwdrop __nwsaom_gof_auxtmp
	qui nwset, mat(`matname') directed name(__nwsaom_gof_auxtmp) nooutput
	capture noisily `prog' __nwsaom_gof_auxtmp
	local __rc = _rc
	if `__rc' == 0 {
		capture confirm matrix r(stat)
		if _rc {
			di as err "{p 0 0 2}auxiliary(): the program {bf:`prog'} must return the statistic as a row vector in {bf:r(stat)}.{p_end}"
			local __rc = 498
		}
	}
	if `__rc' == 0 {
		tempname __v
		matrix `__v' = r(stat)
		if rowsof(`__v') != 1 {
			di as err "{p 0 0 2}auxiliary(): r(stat) of {bf:`prog'} must be a row vector.{p_end}"
			local __rc = 498
		}
		else mata: `outname' = st_matrix("`__v'")
	}
	capture nwdrop __nwsaom_gof_auxtmp
	restore
	if `__rc' exit `__rc'
end

capture program drop nwsaom_gof_triadvec
program define nwsaom_gof_triadvec
	args matname outname

	preserve
	qui drop _all
	mata: st_numscalar("__nwsaom_gof_triadn", rows(`matname'))
	qui set obs `=__nwsaom_gof_triadn'
	capture nwdrop __nwsaom_gof_triadtmp
	qui nwset, mat(`matname') directed name(__nwsaom_gof_triadtmp) nooutput
	capture qui nwtriads __nwsaom_gof_triadtmp
	if _rc == 0 {
		// st_numscalar("r(...)") - NOT a bare `r(_003)` call, which is
		// Stata's own r()-result syntax and not valid inside a Mata
		// expression at all (caught immediately: "_003 not found", r(3499),
		// the first time this ran).
		mata: `outname' = (st_numscalar("r(_003)"), st_numscalar("r(_012)"), st_numscalar("r(_021D)"), st_numscalar("r(_021U)"), st_numscalar("r(_021C)"), st_numscalar("r(_030T)"), st_numscalar("r(_030C)"), st_numscalar("r(_102)"), st_numscalar("r(_111D)"), st_numscalar("r(_111U)"), st_numscalar("r(_120D)"), st_numscalar("r(_120U)"), st_numscalar("r(_120C)"), st_numscalar("r(_210)"), st_numscalar("r(_201)"), st_numscalar("r(_300)"))
	}
	else {
		mata: `outname' = J(1,16,0)
	}
	capture nwdrop __nwsaom_gof_triadtmp
	restore
	// same _rc-staleness class as nwsaom_estat_gof's own fix above -
	// `restore' does not reset a stale _rc left by the `capture nwdrop'
	// just above it if that happened to fail, so callers of this helper
	// could otherwise inherit a leaked, unrelated stale _rc.
	capture qui local __nwsaom_triadvec_donothing = 0
end

// ===========================================================================
// Mata helpers (harmonisation unit 21). saom_gof_degdist()/_geodist() are
// this file's own pre-existing (unit 20) auxiliary-statistic generators,
// kept as-is; saom_gof_indegdist() and saom_gof_mhdtest() are new.
// Independently reimplemented under SAOM-specific names throughout, NOT a
// dependency on nwergm_estat.ado's own identically-purposed functions - see
// this file's own header comment for why a distinct copy, not a shared
// dependency on the concurrent nwergm session's own runtime state, is the
// deliberate, established pattern here.
// ===========================================================================
capture mata: mata drop saom_gof_degdist()
capture mata: mata drop saom_gof_indegdist()
capture mata: mata drop saom_gof_geodist()
capture mata: mata drop saom_gof_simloop()
capture mata: mata drop saom_gof_mhdtest()
capture mata: mata drop SaomMNGof()
capture mata: mata drop SaomMNImportance()
capture mata: mata drop SaomMNSimulate()
capture mata: mata drop SaomMNSimNet()
capture mata: mata drop SaomMNMember()
capture mata: mata drop SaomMNIsTM()
capture mata: mata drop SaomMNSimStats()
capture mata: mata drop SaomMNSetupBatchB()
capture mata: mata drop SaomMNFinalsB()
capture mata: mata drop SaomMNSimBeh()
capture mata: mata drop SaomMNBehHas()
capture mata: mata drop SaomCtSetup()
capture mata: mata drop SaomCtFinal()
capture mata: mata drop SaomCtRun()
capture mata: mata drop SaomCtGof()
capture mata: mata drop SaomCtSimulate()
capture mata: mata drop SaomCtSimVar()
mata:
// OUT-degree distribution (rowsum of the directed adjacency matrix - RSiena's
// own OutdegreeDistribution()). counts[1..maxdeg+1] = exact out-degree
// 0..maxdeg, counts[maxdeg+2] = "maxdeg+" overflow category.
real rowvector saom_gof_degdist(real matrix M, real scalar maxdeg) {
	real scalar n, i, d
	real colvector deg
	real rowvector counts

	n = rows(M)
	deg = rowsum(M)
	counts = J(1, maxdeg+2, 0)
	for (i=1; i<=n; i++) {
		d = deg[i]
		if (d > maxdeg) d = maxdeg + 1
		counts[d+1] = counts[d+1] + 1
	}
	return(counts / n)
}

// IN-degree distribution (colsum of the directed adjacency matrix - RSiena's
// own IndegreeDistribution()) - the mirror-image of saom_gof_degdist() above,
// same maxdeg+2-category convention so both share one x-axis scale.
real rowvector saom_gof_indegdist(real matrix M, real scalar maxdeg) {
	real scalar n, i, d
	real rowvector indeg
	real rowvector counts

	n = cols(M)
	indeg = colsum(M)
	counts = J(1, maxdeg+2, 0)
	for (i=1; i<=n; i++) {
		d = indeg[i]
		if (d > maxdeg) d = maxdeg + 1
		counts[d+1] = counts[d+1] + 1
	}
	return(counts / n)
}

// Unweighted BFS from every node, respecting DIRECTION (M[i,j]=1 means i->j;
// SAOM is always directed). counts[1..maxdist] = proportion of ordered pairs
// i!=j at that exact distance; counts[maxdist+1] = unreached pairs ("NR") -
// RSiena's own GeodesicDistribution().
real rowvector saom_gof_geodist(real matrix M, real scalar maxdist) {
	// 1.5.2: all sources at once, one matrix product per distance (the same counts as a breadth-first search from
	// every node): F holds the pairs (s, j) first reached at distance d, R the pairs reached so far
	real scalar n, d, npairs, nreach
	real matrix A, F, R
	real rowvector counts

	n = rows(M)
	counts = J(1, maxdist+1, 0)
	A = (M :!= 0)
	_diag(A, 0)
	R = I(n)
	F = I(n)
	nreach = 0
	for (d=1; d<=maxdist; d++) {
		F = ((F * A) :> 0) :& (!R)
		counts[d] = sum(F)
		if (counts[d] == 0) break
		nreach = nreach + counts[d]
		R = R :| F
	}
	npairs = n*(n-1)
	counts[maxdist+1] = npairs - nreach
	if (npairs > 0) counts = counts / npairs
	return(counts)
}

// 1.5.2: the simulation loop of estat gof (without triad) in one function - the statements of the ado loop it
// replaces, in the same order: per simulation and period a copy of the period's start graph, the structural set of
// the period, one simulation (co-evolution or network), then the auxiliary statistics of the end network
void saom_gof_simloop(string rowvector stats, real scalar nsim, real scalar nper, string scalar gname,
	real scalar coev, real scalar join, real rowvector theta, real scalar pnet, real rowvector rates,
	real rowvector ratesbeh, real scalar symtype, real scalar grp, real scalar haspres,
	real scalar maxdeg, real scalar maxdist, real scalar behmean) {

	real scalar s, pd, q, nst, eng, minv, maxv
	real rowvector v
	real matrix D, rcattr, rccoef
	pointer(real rowvector) rowvector acc
	pointer(real matrix) rowvector sim
	pointer(real matrix) matrix simP
	pointer(class SaomModel scalar) scalar pM
	pointer(class SaomGraph scalar) rowvector pG
	pointer(class SaomBehaviorModel scalar) scalar pMb
	pointer(pointer(real colvector) rowvector) scalar pBw
	class SaomGraph scalar Gw
	class SaomBehavior scalar Bw

	nst = cols(stats)
	pM = findexternal("__nwsaom_last_M")
	sim = J(1, nst, NULL)
	simP = J(nper, nst, NULL)
	for (q=1; q<=nst; q++) {
		sim[q] = findexternal("__nwsaom_gof_sim_" + stats[q])
		if (!join) for (pd=1; pd<=nper; pd++) simP[pd, q] = findexternal("__nwsaom_gof_simP" + strofreal(pd) + "_" + stats[q])
	}
	if (coev) {
		pMb = findexternal("__nwsaom_last_Mbeh")
		pBw = findexternal("__nwsaom_last_Behwaves")
		minv = *findexternal("__nwsaom_beh_minval")
		maxv = *findexternal("__nwsaom_beh_maxval")
	}
	else {
		rcattr = *findexternal("__nwsaom_gof_rcattr")
		rccoef = *findexternal("__nwsaom_gof_rccoef")
	}
	pG = J(1, nper, NULL)		// the start graphs, looked up once (findexternal() is slow with many Mata globals)
	for (pd=1; pd<=nper; pd++) pG[pd] = findexternal(gname + strofreal(pd))
	acc = J(1, nst, NULL)
	for (s=1; s<=nsim; s++) {
		for (q=1; q<=nst; q++) acc[q] = &(J(1, cols(*sim[q]), 0))
		for (pd=1; pd<=nper; pd++) {
			Gw = SaomGraph()
			SaomCopyGraph(*pG[pd], Gw)
			SaomStructPeriodSet(pd)
			if (grp == 0) SaomSimPresSet(pd)
			if (coev) {
				Bw = SaomBehavior()
				Bw.init(*(*pBw)[pd], minv, maxv, behmean, (*pMb).simMean)
				eng = SaomGofSimCoev(Gw, *pM, theta[1..pnet], Bw, *pMb, theta[(pnet+1)..cols(theta)], rates[pd], ratesbeh[pd], symtype)
				for (q=1; q<=nst; q++) if (stats[q] == "behavior") {
					v = saom_gof_behdist(Bw.values, minv, maxv)
					*acc[q] = *acc[q] + v
					if (!join) (*simP[pd, q])[s, .] = v
				}
			}
			else {
				if (grp > 0 & haspres) SaomGroupsPresSet(grp, pd)
				eng = SaomGofSimNet(Gw, *pM, theta, rates[pd], symtype, rcattr, rccoef)
			}
			D = Gw.to_dense()
			for (q=1; q<=nst; q++) {
				if (stats[q] == "behavior") continue
				if (stats[q] == "outdegree") v = saom_gof_degdist(D, maxdeg)
				else if (stats[q] == "indegree") v = saom_gof_indegdist(D, maxdeg)
				else v = saom_gof_geodist(D, maxdist)
				*acc[q] = *acc[q] + v
				if (!join) (*simP[pd, q])[s, .] = v
			}
		}
		for (q=1; q<=nst; q++) (*sim[q])[s, .] = *acc[q]
	}
}

// estat gof after a fit with several behaviors: observed and simulated statistics (keys outdegree, indegree, geodesic, triad,
// beh<b>); every period starts at its observed wave and is simulated once per replicate by the plugin (SaomMBSimFinal())
void saom_gof_simloopmb(string rowvector keys, real scalar nsim, real scalar nper, real rowvector par, real scalar maxdeg, real scalar maxdist) {
	struct SaomMBCtx scalar C
	real scalar s, pd, q, nst, b
	real matrix ties, behs, D
	real rowvector v
	pointer(real matrix) rowvector sim, obs, acc
	pointer(real matrix) matrix simP, obsP
	pointer(real matrix) scalar pD

	nst = cols(keys)
	C = SaomMBLastCtx()
	sim = obs = acc = J(1, nst, NULL)
	simP = obsP = J(nper, nst, NULL)
	for (q=1; q<=nst; q++) {
		sim[q] = findexternal("__nwsaom_gof_sim_" + keys[q])
		obs[q] = findexternal("__nwsaom_gof_obs_" + keys[q])
		for (pd=1; pd<=nper; pd++) {
			simP[pd, q] = findexternal("__nwsaom_gof_simP" + strofreal(pd) + "_" + keys[q])
			obsP[pd, q] = crexternal("__nwsaom_gof_obsP" + strofreal(pd) + "_" + keys[q])
			if (obsP[pd, q] == NULL) obsP[pd, q] = findexternal("__nwsaom_gof_obsP" + strofreal(pd) + "_" + keys[q])
		}
	}
	pD = crexternal("__nwsaom_gof_densemat")
	if (pD == NULL) pD = findexternal("__nwsaom_gof_densemat")
	for (pd=1; pd<=nper; pd++) {
		D = (*C.Gwaves[pd+1]).to_dense()
		behs = J(C.n, C.nb, .)
		for (b=1; b<=C.nb; b++) behs[., b] = *C.Behwaves[b, pd+1]
		for (q=1; q<=nst; q++) {
			v = saom_gof_mbstat(keys[q], D, behs, C, maxdeg, maxdist, pD)
			*obsP[pd, q] = v
			*obs[q] = *obs[q] + v
		}
	}
	for (s=1; s<=nsim; s++) {
		for (q=1; q<=nst; q++) acc[q] = &(J(1, cols(*sim[q]), 0))
		for (pd=1; pd<=nper; pd++) {
			SaomMBSimFinal(C, par, pd, ties, behs)
			D = SaomTiesDense(ties, C.n)
			for (q=1; q<=nst; q++) {
				v = saom_gof_mbstat(keys[q], D, behs, C, maxdeg, maxdist, pD)
				*acc[q] = *acc[q] + v
				(*simP[pd, q])[s, .] = v
			}
		}
		for (q=1; q<=nst; q++) (*sim[q])[s, .] = *acc[q]
	}
	if (C.use_native) SaomBatchCleanup()
	rmexternal("__nwsaom_gof_densemat")
	rmexternal("__nwsaom_gof_mbtv")
}
real rowvector saom_gof_mbstat(string scalar key, real matrix D, real matrix behs, struct SaomMBCtx scalar C, real scalar maxdeg,
	real scalar maxdist, pointer(real matrix) scalar pD) {
	real scalar b
	if (key == "outdegree") return(saom_gof_degdist(D, maxdeg))
	if (key == "indegree") return(saom_gof_indegdist(D, maxdeg))
	if (key == "geodesic") return(saom_gof_geodist(D, maxdist))
	if (key == "triad") {
		*pD = D
		stata("nwsaom_gof_triadvec __nwsaom_gof_densemat __nwsaom_gof_mbtv")
		return(*findexternal("__nwsaom_gof_mbtv"))
	}
	b = strtoreal(substr(key, 4, .))
	return(saom_gof_behdist(behs[., b], C.behmin[b], C.behmax[b]))
}

// Behavior-value distribution (harmonisation unit 26, co-evolution) -
// RSiena's own BehaviorDistribution() auxiliary statistic, confirmed
// present in the installed RSiena's own live namespace (unlike
// GeodesicDistribution - unit 21's own disclosure). counts[k] =
// proportion of actors whose current value equals minval+k-1, for
// k=1..(maxval-minval+1) - no overflow category needed, unlike the
// degree distributions above: every value a behavior ministep can ever
// produce is already clamped to [minval,maxval] by construction
// (SaomBehaviorMinistep()'s own range guard, unw_saom.do).
real rowvector saom_gof_behdist(real colvector vals, real scalar minval, real scalar maxval) {
	real scalar n, i, k, ncat
	real rowvector counts

	n = rows(vals)
	ncat = maxval - minval + 1
	counts = J(1, ncat, 0)
	for (i=1; i<=n; i++) {
		k = vals[i] - minval + 1
		counts[k] = counts[k] + 1
	}
	return(counts / n)
}

// Mahalanobis-distance goodness-of-fit test - a DIRECT, faithful port of
// real RSiena's own applyTest() closure inside sienaGOF() (verified line by
// line against the installed package's own R source, see this file's own
// header comment - not a re-derivation). `sims' is nsim x k (one simulated
// replicate per row), `obs' is 1 x k (the pooled observed vector). Returns
// (by writing into the NAMED Stata scalars `pname'/`obsmhdname' - Mata
// arguments are pass-by-reference for named variables, the standard idiom
// this codebase already uses elsewhere for multi-output Mata calls from
// Stata) the empirical one-/two-tailed p-value and the observed vector's
// own Mahalanobis distance from the simulated mean.
void saom_gof_mhdtest(real matrix sims, real rowvector obs, real scalar twotailed,
	string scalar pname, string scalar obsmhdname) {

	real matrix a, ainv, centered
	real rowvector expectation, centobs
	real rowvector simMHD
	real scalar nsim, r, obsMHD, p

	nsim = rows(sims)
	a = variance(sims)
	ainv = pinv(a)
	expectation = mean(sims)
	centered = sims :- expectation
	simMHD = J(1, nsim, 0)
	for (r=1; r<=nsim; r++) simMHD[r] = centered[r,.] * ainv * centered[r,.]'
	centobs = obs - expectation
	obsMHD = centobs * ainv * centobs'

	if (twotailed) p = 1 - abs(1 - 2*sum(obsMHD :<= simMHD)/nsim)
	else p = sum(obsMHD :<= simMHD) / nsim

	st_numscalar(pname, p)
	st_numscalar(obsmhdname, obsMHD)
}
/* 1 when the multinet model in memory has a co-evolving behavior */
real scalar SaomMNBehHas() {
	return(findexternal("__nwsaom_mn_Mbeh") != NULL & findexternal("__nwsaom_mn_Bw") != NULL & rows(st_matrix("e(rates)")) == 6)
}
/* the plugin's batch state of a multinet model with a behavior, as SaomEstimateMNB() sets it up (the fit cleans it up at its end) */
void SaomMNSetupBatchB(real scalar sym1, real scalar sym2) {
	external pointer(class SaomGraph scalar) rowvector __nwsaom_mn_Gs1, __nwsaom_mn_Gs2
	external class SaomModel scalar __nwsaom_mn_M1, __nwsaom_mn_M2
	external class SaomBehaviorModel scalar __nwsaom_mn_Mbeh
	external pointer(real colvector) rowvector __nwsaom_mn_Bw
	external real rowvector __nwsaom_mn_net2flag
	external real scalar __nwsaom_mn_behmin, __nwsaom_mn_behmax
	struct SaomNativeConfig scalar cfg1, cfg2
	struct SaomBehaviorNativeConfig scalar cfgB
	pointer(real matrix) rowvector noev
	real matrix missPd
	real colvector allb
	real rowvector codes
	real scalar P, n, pd, hasmissb, overallMean, ver
	P = cols(__nwsaom_mn_Gs1) - 1
	n = (*__nwsaom_mn_Gs1[1]).n
	ver = SaomNativePluginVersion()
	if (ver < 230) {
		errprintf("{p 0 2 2}estat after nwsaom multinet with a behavior needs a newer native plugin (update nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)).{p_end}\n")
		exit(198)
	}
	cfg1 = SaomNativeSetup(__nwsaom_mn_M1)
	cfg2 = SaomNativeSetup(__nwsaom_mn_M2)
	cfg1.structpairs = SaomMNStructTM(1, n)
	cfg2.structpairs = SaomMNStructTM(2, n)
	cfgB = SaomBehaviorNativeSetup(__nwsaom_mn_Mbeh)
	allb = *__nwsaom_mn_Bw[1]
	for (pd=2; pd<=P+1; pd++) allb = allb \ *__nwsaom_mn_Bw[pd]
	missPd = J(n, P, 0)
	hasmissb = 0
	if (findexternal("__nwsaom_mn_Miss") != NULL) {
		if (cols(*findexternal("__nwsaom_mn_Miss")) == P + 1) {
			for (pd=1; pd<=P; pd++) missPd[., pd] = ((*(*findexternal("__nwsaom_mn_Miss"))[pd] :| *(*findexternal("__nwsaom_mn_Miss"))[pd+1]) :!= 0)
			hasmissb = (max(missPd) > 0)
		}
	}
	overallMean = SaomBehCentre(allb)
	SaomSetEngine(1, "")
	noev = J(1, P, NULL)
	codes = cfgB.termcodes :+ 10000 * __nwsaom_mn_net2flag
	SaomSetBatchSlot(0)
	SaomBatchSetup(__nwsaom_mn_Gs1, P, cfg1, codes, __nwsaom_mn_Bw, __nwsaom_mn_behmin, __nwsaom_mn_behmax, __nwsaom_mn_Mbeh.simMean, overallMean, hasmissb, J(0, 3, 0), missPd, 0, J(n, P, 1), cfgB.fntype, 4 * sym1, J(0, 0, 0), noev)
	SaomSetBatchSlot(1)
	SaomBatchSetup(__nwsaom_mn_Gs2, P, cfg2, J(1, 0, 0), J(1, 0, NULL), 0, 0, 0, 0, 0, J(0, 3, 0), J(n, P, 0), 0, J(n, P, 1), J(1, 0, 0), 4 * sym2, J(0, 0, 0), noev)
	SaomSetBatchSlot(0)
}
/* the end networks (as SaomMNFinals()) and the end behaviors (Bres, one per run and period) of nsim simulated runs of a multinet model with a behavior;
   par = (effects of net 1, net 2, behavior, rates of net 1, net 2, behavior) */
pointer(real matrix) colvector SaomMNFinalsB(real scalar nsim, real rowvector par, real scalar p1, real scalar p2, real scalar P, real scalar n, real scalar sym1, real scalar sym2,
	pointer(real colvector) colvector Bres) {
	real scalar p, k, pd, net, i
	real matrix out
	string scalar origframe, argstr
	string rowvector names
	pointer(real matrix) colvector res
	p = cols(par) - 3 * P
	res = J(nsim * P * 2, 1, NULL)
	Bres = J(nsim * P, 1, NULL)
	stata("capture program saomnativesim, plugin using(" + char(34) + SaomNativePluginPath() + char(34) + ")")
	SaomMNSetupBatchB(sym1, sym2)
	stata("plugin call saomnativesim, " + char(34) + "MNKEEP|1" + char(34))
	out = SaomMNRunB(P, nsim, 0, par[1..p1], par[(p1+1)..(p1+p2)], par[(p1+p2+1)..p], par[(p+1)..(p+P)], par[(p+P+1)..(p+2*P)], par[(p+2*P+1)..(p+3*P)])
	names = J(1, n, "")
	for (i=1; i<=n; i++) names[i] = "o" + strofreal(i)
	origframe = st_framecurrent()
	st_framecurrent("__saom_batch_out")
	if (st_nvar() < n) for (i=st_nvar()+1; i<=n; i++) (void) st_addvar("double", names[i])
	if (st_nobs() < n) st_addobs(n - st_nobs())
	for (k=1; k<=nsim; k++) for (pd=1; pd<=P; pd++) {
		for (net=1; net<=2; net++) {
			argstr = "MNFIN|" + strofreal(k-1) + " " + strofreal(pd-1) + " " + strofreal(net-1)
			stata("plugin call saomnativesim " + invtokens(names) + ", " + char(34) + argstr + char(34))
			res[((k-1) * P + pd - 1) * 2 + net] = &(st_data((1::n), names))
		}
		stata("plugin call saomnativesim o1, " + char(34) + "MNFINB|" + strofreal(k-1) + " " + strofreal(pd-1) + char(34))
		Bres[(k-1) * P + pd] = &(st_data((1::n), "o1"))
	}
	st_framecurrent(origframe)
	SaomBatchCleanup()
	SaomNativeCleanupFrame()
	return(res)
}
void SaomMNSimBeh(real scalar k, real scalar pd, real scalar P, string scalar vname) {
	external pointer(real colvector) colvector __nwsaom_mnsim_FB
	real scalar nA
	nA = SaomMNnA(rows(*__nwsaom_mnsim_FB[(k-1) * P + pd]))
	st_store((1::nA), vname, (*__nwsaom_mnsim_FB[(k-1) * P + pd])[1::nA])
}
/* nwsaom continuous (RSiena's continuous behavior, SDE model): the plugin's batch state as SaomEstimateCont() sets it up; returns the number of periods */
real scalar SaomCtSetup() {
	external pointer(class SaomGraph scalar) rowvector __nwsaom_mn_Gs1
	external class SaomModel scalar __nwsaom_mn_M1
	external pointer(real colvector) rowvector __nwsaom_mn_Bw
	struct SaomNativeConfig scalar cfg
	pointer(real matrix) rowvector noev
	string rowvector cn, nm
	real rowvector codes, allc
	real colvector allz
	real scalar P, n, pd, k, zmin, zmax, om, sm, pC
	if (SaomNativePluginVersion() < 230) {
		errprintf("{p 0 2 2}estat after nwsaom continuous needs a newer native plugin (update nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)).{p_end}\n")
		exit(198)
	}
	P = cols(__nwsaom_mn_Gs1) - 1
	n = (*__nwsaom_mn_Gs1[1]).n
	cn = st_matrixcolstripe("e(b)")[., 2]'
	nm = SaomContNames()
	allc = SaomContCodes()
	codes = J(1, 0, 0)
	for (k=1; k<=cols(cn); k++) if (substr(cn[k], 1, 5) == "cont_") codes = (codes, allc[selectindex(nm :== substr(cn[k], 6, .))])
	pC = cols(codes)
	cfg = SaomNativeSetup(__nwsaom_mn_M1)
	if (!cfg.eligible) {
		errprintf("estat after nwsaom continuous: an effect has no native implementation.\n")
		exit(198)
	}
	allz = *__nwsaom_mn_Bw[1]
	for (pd=2; pd<=P+1; pd++) allz = allz \ *__nwsaom_mn_Bw[pd]
	zmin = min(allz); zmax = max(allz); om = mean(allz)
	sm = saom_similarity_mean(__nwsaom_mn_Bw, zmax - zmin)
	SaomSetEngine(1, "")
	noev = J(1, P, NULL)
	SaomSetBatchSlot(0)
	SaomBatchSetup(__nwsaom_mn_Gs1, P, cfg, codes, __nwsaom_mn_Bw, zmin, zmax, sm, om, 0, J(0, 3, 0), J(n, P, 0), 0, J(n, P, 1), J(1, pC, 0), 0, J(0, 0, 0), noev)
	return(P)
}
/* one simulation of period pd (the batch set up by SaomCtSetup()) at par = (effects of the network, of the continuous behavior, network rates, scale parameters); the final network (dense) and z */
void SaomCtFinal(real rowvector par, real scalar pN, real scalar pC, real scalar P, real scalar pd, real scalar n, real matrix D, real colvector z) {
	real scalar i, seed, junk, nt
	real matrix ties
	string rowvector names
	string scalar origframe, argstr
	names = ("f1", "f2", "f3")
	origframe = st_framecurrent()
	if (!st_frameexists("__saom_batch_fin")) stata("frame create __saom_batch_fin")
	st_framecurrent("__saom_batch_fin")
	if (st_nvar() < 3) for (i=st_nvar()+1; i<=3; i++) junk = st_addvar("double", names[i])
	if (st_nobs() < max((n * (n - 1), n, 1))) st_addobs(max((n * (n - 1), n, 1)) - st_nobs())
	seed = floor(runiform(1,1) * 2147483647)
	argstr = "BATCHRUN|1 " + strofreal(seed, "%12.0f") + " 1 0 0"
	for (i=1; i<=pN + pC; i++) argstr = argstr + " " + strofreal(par[i], "%25.17g")
	for (i=1; i<=P; i++) argstr = argstr + " " + strofreal(par[pN + pC + i], "%25.17g")
	for (i=1; i<=P; i++) argstr = argstr + " " + strofreal(par[pN + pC + P + i], "%25.17g")
	for (i=1; i<=P; i++) argstr = argstr + " 0"
	argstr = argstr + " 0 0 " + strofreal(pd)
	stata("plugin call saomnativesim " + invtokens(names) + ", " + char(34) + argstr + char(34))
	nt = st_numscalar("__saom_native_finalties")
	ties = (nt > 0 ? st_data((1::nt), names[1..2]) : J(0, 2, 0))
	z = st_data((1::n), names[3])
	st_framecurrent(origframe)
	D = J(n, n, 0)
	for (i=1; i<=rows(ties); i++) D[ties[i,1], ties[i,2]] = 1
}
/* nsim simulated runs of all periods of the fitted continuous-behavior model: the end networks and the end values of z */
void SaomCtRun(real scalar nsim, pointer(real matrix) colvector F, pointer(real colvector) colvector FB) {
	external pointer(class SaomGraph scalar) rowvector __nwsaom_mn_Gs1
	external class SaomModel scalar __nwsaom_mn_M1
	real rowvector par
	real matrix rt, D
	real colvector z
	real scalar P, n, pN, pC, k, pd
	stata("capture program saomnativesim, plugin using(" + char(34) + SaomNativePluginPath() + char(34) + ")")
	P = SaomCtSetup()
	n = (*__nwsaom_mn_Gs1[1]).n
	pN = __nwsaom_mn_M1.nparam()
	rt = st_matrix("e(rates)")
	par = (st_matrix("e(b)"), rt[1, 1..P], rt[2, 1..P])
	pC = cols(st_matrix("e(b)")) - pN
	F = J(nsim * P, 1, NULL)
	FB = J(nsim * P, 1, NULL)
	for (k=1; k<=nsim; k++) for (pd=1; pd<=P; pd++) {
		SaomCtFinal(par, pN, pC, P, pd, n, D, z)
		F[(k-1) * P + pd] = &(D :+ 0)
		FB[(k-1) * P + pd] = &(z :+ 0)
	}
	SaomBatchCleanup()
	SaomNativeCleanupFrame()
}
/* estat gof after nwsaom continuous: the degree and geodesic distributions of the network, pooled over the periods (as sienaGOF on the network of the model) */
void SaomCtGof(real scalar nsim, string rowvector stats, real scalar maxdeg, real scalar maxdist, real scalar twotailed) {
	external pointer(class SaomGraph scalar) rowvector __nwsaom_mn_Gs1
	pointer(real matrix) colvector F
	pointer(real colvector) colvector FB
	real rowvector v, ob
	real matrix sm, D
	real scalar P, k, pd, si, K, pv, mhd
	string scalar s
	P = cols(__nwsaom_mn_Gs1) - 1
	SaomCtRun(nsim, F, FB)
	printf("\n{txt}Goodness of fit: Mahalanobis distance test\n{res}%g{txt} simulations at the estimates, %g periods pooled\n\n", nsim, P)
	printf("{txt}{hline 21}{c TT}{hline 32}\n{txt}%20s {c |}%14s%9s%9s\n{hline 21}{c +}{hline 32}\n", "Statistic", "Mahalanobis", "P-value", "Fit")
	for (si=1; si<=cols(stats); si++) {
		s = stats[si]
		for (pd=1; pd<=P; pd++) {
			D = (*__nwsaom_mn_Gs1[pd+1]).to_dense()
			v = (s == "outdegree" ? saom_gof_degdist(D, maxdeg) : (s == "indegree" ? saom_gof_indegdist(D, maxdeg) : saom_gof_geodist(D, maxdist)))
			ob = (pd == 1 ? v : ob + v)
		}
		K = cols(ob)
		sm = J(nsim, K, 0)
		for (k=1; k<=nsim; k++) for (pd=1; pd<=P; pd++) {
			D = *F[(k-1) * P + pd]
			v = (s == "outdegree" ? saom_gof_degdist(D, maxdeg) : (s == "indegree" ? saom_gof_indegdist(D, maxdeg) : saom_gof_geodist(D, maxdist)))
			sm[k,.] = sm[k,.] + v
		}
		st_numscalar("__nwsaom_gof_p", .); st_numscalar("__nwsaom_gof_obsmhd", .)
		saom_gof_mhdtest(sm, ob, twotailed, "__nwsaom_gof_p", "__nwsaom_gof_obsmhd")
		pv = st_numscalar("__nwsaom_gof_p"); mhd = st_numscalar("__nwsaom_gof_obsmhd")
		printf("{txt}%20s {c |}{res}%14.3f%9.3f{txt}%9s\n", s, mhd, pv, (pv < 0.05 ? "rejected" : "ok"))
		st_numscalar("r_p_" + s, pv)
		st_numscalar("r_mhd_" + s, mhd)
	}
	printf("{txt}{hline 21}{c BT}{hline 32}\n{p 0 0 2}rejected: P < 0.05 (%s-tailed); the model does not reproduce this statistic{p_end}\n", twotailed ? "two" : "one")
}
/* estat simulate after nwsaom continuous: ties, mutual dyads and transitive triples of the simulated end networks, mean and standard deviation of z; rows (period) of
   __nwsaom_ctsim_sim and __nwsaom_ctsim_obs: ties, mutual, transitive, mean z, sd z */
void SaomCtSimulate(real scalar nsim) {
	external pointer(class SaomGraph scalar) rowvector __nwsaom_mn_Gs1
	external pointer(real colvector) rowvector __nwsaom_mn_Bw
	external pointer(real matrix) colvector __nwsaom_ctsim_F
	external pointer(real colvector) colvector __nwsaom_ctsim_FB
	real matrix D, simm, obsm
	real scalar P, k, pd
	P = cols(__nwsaom_mn_Gs1) - 1
	SaomCtRun(nsim, __nwsaom_ctsim_F, __nwsaom_ctsim_FB)
	simm = J(P, 5, 0); obsm = J(P, 5, 0)
	for (pd=1; pd<=P; pd++) {
		D = (*__nwsaom_mn_Gs1[pd+1]).to_dense()
		obsm[pd,.] = (sum(D), sum(D :* D') / 2, sum((D * D) :* D), mean(*__nwsaom_mn_Bw[pd+1]), sqrt(variance(*__nwsaom_mn_Bw[pd+1])))
		for (k=1; k<=nsim; k++) {
			D = *__nwsaom_ctsim_F[(k-1) * P + pd]
			simm[pd,.] = simm[pd,.] + (sum(D), sum(D :* D') / 2, sum((D * D) :* D), mean(*__nwsaom_ctsim_FB[(k-1) * P + pd]), sqrt(variance(*__nwsaom_ctsim_FB[(k-1) * P + pd]))) / nsim
		}
	}
	st_matrix("__nwsaom_ctsim_sim", simm)
	st_matrix("__nwsaom_ctsim_obs", obsm)
}
void SaomCtSimVar(real scalar k, real scalar pd, real scalar P, string scalar mname) {
	external pointer(real matrix) colvector __nwsaom_ctsim_F
	st_matrix(mname, *__nwsaom_ctsim_F[(k-1) * P + pd])
}
/* ties, mutual dyads and transitive triples of a member (the last two are missing for a two-mode network) */
real rowvector SaomMNSimStats(real matrix D, real scalar net) {
	if (SaomMNIsTM(net)) return((sum(D), ., .))
	return((sum(D), sum(D :* D') / 2, sum((D * D) :* D)))
}
/* estat simulate after nwsaom multinet (network-only): nsim runs from the observed first wave of every period; ties, mutual dyads and transitive triples of both networks */
void SaomMNSimulate(real scalar nsim, real scalar sym1, real scalar sym2) {
	external pointer(class SaomGraph scalar) rowvector __nwsaom_mn_Gs1, __nwsaom_mn_Gs2
	external class SaomModel scalar __nwsaom_mn_M1, __nwsaom_mn_M2
	external class SaomBehaviorModel scalar __nwsaom_mn_Mbeh
	external pointer(real colvector) rowvector __nwsaom_mn_Bw
	external pointer(real matrix) colvector __nwsaom_mnsim_F
	external pointer(real colvector) colvector __nwsaom_mnsim_FB
	real rowvector par
	real matrix rt, D, simm, obsm, bm
	real scalar P, n, p1, p2, k, pd, net, r, hasb
	P = cols(__nwsaom_mn_Gs1) - 1
	n = (*__nwsaom_mn_Gs1[1]).n
	p1 = __nwsaom_mn_M1.nparam(); p2 = __nwsaom_mn_M2.nparam()
	rt = st_matrix("e(rates)")
	hasb = SaomMNBehHas()
	if (hasb) {
		par = (st_matrix("e(b)")[1, 1..(p1+p2+__nwsaom_mn_Mbeh.nparam())], rt[1, 1..P], rt[2, 1..P], rt[3, 1..P])
		__nwsaom_mnsim_F = SaomMNFinalsB(nsim, par, p1, p2, P, n, sym1, sym2, __nwsaom_mnsim_FB)
		bm = J(P, 2, 0)
		for (pd=1; pd<=P; pd++) {
			bm[pd, 2] = mean((*__nwsaom_mn_Bw[pd+1])[1::SaomMNnA(n)])
			for (k=1; k<=nsim; k++) bm[pd, 1] = bm[pd, 1] + mean((*__nwsaom_mnsim_FB[(k-1) * P + pd])[1::SaomMNnA(n)]) / nsim
		}
		st_matrix("__nwsaom_mnsim_beh", bm)
	}
	else {
		par = (st_matrix("e(b)")[1, 1..(p1+p2)], rt[1, 1..P], rt[2, 1..P])
		__nwsaom_mnsim_F = SaomMNFinals(nsim, par, p1, P, n, sym1, sym2)
	}
	simm = J(2 * P, 3, 0); obsm = J(2 * P, 3, 0)
	for (net=1; net<=2; net++) for (pd=1; pd<=P; pd++) {
		r = (net - 1) * P + pd
		D = SaomMNMember(net == 1 ? (*__nwsaom_mn_Gs1[pd+1]).to_dense() : (*__nwsaom_mn_Gs2[pd+1]).to_dense(), net)
		obsm[r,.] = SaomMNSimStats(D, net)
		for (k=1; k<=nsim; k++) {
			D = SaomMNMember(*__nwsaom_mnsim_F[((k-1) * P + pd - 1) * 2 + net], net)
			simm[r,.] = simm[r,.] + SaomMNSimStats(D, net) / nsim
		}
	}
	st_matrix("__nwsaom_mnsim_sim", simm)
	st_matrix("__nwsaom_mnsim_obs", obsm)
}
void SaomMNSimNet(real scalar k, real scalar pd, real scalar net, real scalar P, string scalar mname) {
	external pointer(real matrix) colvector __nwsaom_mnsim_F
	st_matrix(mname, SaomMNMember(*__nwsaom_mnsim_F[((k-1) * P + pd - 1) * 2 + net], net))
}
/* estat importance after nwsaom multinet (network-only): RSiena's sienaRI for each of the two networks, the other network held at its observed start of the period */
void SaomMNImportance(real scalar sym1, real scalar sym2) {
	external pointer(class SaomGraph scalar) rowvector __nwsaom_mn_Gs1, __nwsaom_mn_Gs2
	external class SaomModel scalar __nwsaom_mn_M1, __nwsaom_mn_M2
	external class SaomBehaviorModel scalar __nwsaom_mn_Mbeh
	struct SaomBehaviorNativeConfig scalar cfgB
	pointer(real matrix) rowvector Cb
	real rowvector thb
	real matrix RIb, Ivb, SGb
	real scalar hasb, Kb
	pointer(real matrix) rowvector Cm
	real rowvector th, thn
	real matrix X0, mk0, RI, Iv, SG
	real colvector eRI, eI, sg
	real scalar P, n, p1, p2, net, K, w, k, rh, junk
	string scalar origframe
	P = cols(__nwsaom_mn_Gs1) - 1
	n = (*__nwsaom_mn_Gs1[1]).n
	p1 = __nwsaom_mn_M1.nparam(); p2 = __nwsaom_mn_M2.nparam()
	th = st_matrix("e(b)")
	hasb = SaomMNBehHas()
	if (hasb) {
		cfgB = SaomBehaviorNativeSetup(__nwsaom_mn_Mbeh)
		if (!cfgB.eligible | any(cfgB.fntype :!= 0)) {
			errprintf("{p 0 2 2}estat importance is not available with a behavior effect that has no native implementation or with endowment/creation effects.{p_end}\n")
			exit(198)
		}
		if (findexternal("__nwsaom_mn_Miss") != NULL) if (cols(*findexternal("__nwsaom_mn_Miss")) == P + 1) for (k=1; k<=P+1; k++) if (any(*(*findexternal("__nwsaom_mn_Miss"))[k] :!= 0)) {
			errprintf("{p 0 2 2}estat importance is not available after a fit with missing behavior values.{p_end}\n")
			exit(198)
		}
		SaomMNSetupBatchB(sym1, sym2)
	}
	else SaomMNSetupBatch(sym1, sym2)
	origframe = st_framecurrent()
	stata("capture frame drop __saom_contrib")
	stata("frame create __saom_contrib")
	st_framecurrent("__saom_contrib")
	st_addobs(n)
	junk = st_addvar("double", "c" :+ strofreal(1..n))
	stata("capture program saomnativesim, plugin using(" + char(34) + SaomNativePluginPath() + char(34) + ")")
	for (net=1; net<=2; net++) {
		thn = (net == 1 ? th[1..p1] : th[(p1+1)..(p1+p2)])
		K = cols(thn)
		RI = J(K, P, .); Iv = J(K, P, .); SG = J(K, P, .)
		stata("plugin call saomnativesim, " + char(34) + "CONTRIBX|" + strofreal(net-1) + " " + strofreal(2-net) + char(34))
		for (w=1; w<=P; w++) {
			Cm = J(1, K, NULL)
			for (k=1; k<=K; k++) {
				stata("plugin call saomnativesim " + invtokens("c" :+ strofreal(1..n)) + ", " + char(34) + "CONTRIBK|" + strofreal(w) + " " + strofreal(k) + char(34))
				X0 = st_data((1::n), (1..n))
				Cm[k] = &(X0 :+ 0)
			}
			SaomImpPeriod(Cm, thn, eRI, eI, sg, rh)
			RI[., w] = eRI; Iv[., w] = eI; SG[., w] = sg
		}
		st_matrix("__nwsaom_mnimp_RI" + strofreal(net), RI)
		st_matrix("__nwsaom_mnimp_I" + strofreal(net), Iv)
		st_matrix("__nwsaom_mnimp_sigma" + strofreal(net), SG)
	}
	if (hasb) {
		Kb = __nwsaom_mn_Mbeh.nparam()
		thb = th[(p1+p2+1)..(p1+p2+Kb)]
		RIb = J(Kb, P, .); Ivb = J(Kb, P, .); SGb = J(Kb, P, .)
		for (w=1; w<=P; w++) {
			Cb = J(1, Kb, NULL)
			for (k=1; k<=Kb; k++) {
				stata("plugin call saomnativesim c1 c2, " + char(34) + "CONTRIBM|" + strofreal(w) + " " + strofreal(k) + char(34))
				X0 = st_data((1::n), (1, 2))
				Cb[k] = &((X0[., 1], J(n, 1, 0), X0[., 2]) :+ 0)
			}
			SaomImpPeriod(Cb, thb, eRI, eI, sg, rh)
			RIb[., w] = eRI; Ivb[., w] = eI; SGb[., w] = sg
		}
		st_matrix("__nwsaom_mnimp_RI3", RIb)
		st_matrix("__nwsaom_mnimp_I3", Ivb)
		st_matrix("__nwsaom_mnimp_sigma3", SGb)
	}
	stata("plugin call saomnativesim, " + char(34) + "CONTRIBX|0 -1" + char(34))
	st_framecurrent(origframe)
	stata("capture frame drop __saom_contrib")
	SaomBatchCleanup()
	SaomNativeCleanupFrame()
}
/* the part of the embedded matrix D of member `net' that is the network itself: with a two-mode member the actors come first (rows 1..nA), the events after them;
   the two-mode member is the actors-by-events block, the one-mode member the actors-by-actors block; without a two-mode member D itself */
real matrix SaomMNMember(real matrix D, real scalar net) {
	real scalar n, nA
	n = rows(D)
	nA = SaomMNnA(n)
	if (nA >= n) return(D)
	if (*findexternal(net == 1 ? "__nwsaom_mn_tm1" : "__nwsaom_mn_tm2")) return(D[1::nA, (nA+1)::n])
	return(D[1::nA, 1::nA])
}
/* 1 when member `net' of the multinet model in memory is a two-mode network */
real scalar SaomMNIsTM(real scalar net) {
	pointer(real scalar) scalar p
	p = findexternal(net == 1 ? "__nwsaom_mn_tm1" : "__nwsaom_mn_tm2")
	if (p == NULL) return(0)
	return(*p != 0)
}
/* estat gof after nwsaom multinet (network-only): outdegree, indegree and geodesic distributions of both networks, pooled over the periods, Mahalanobis test as sienaGOF */
void SaomMNGof(real scalar nsim, string rowvector stats, real scalar maxdeg, real scalar maxdist, real scalar twotailed, real scalar sym1, real scalar sym2) {
	external pointer(class SaomGraph scalar) rowvector __nwsaom_mn_Gs1, __nwsaom_mn_Gs2
	external class SaomModel scalar __nwsaom_mn_M1, __nwsaom_mn_M2
	external class SaomBehaviorModel scalar __nwsaom_mn_Mbeh
	external pointer(real colvector) rowvector __nwsaom_mn_Bw
	external real scalar __nwsaom_mn_behmin, __nwsaom_mn_behmax
	pointer(real matrix) colvector F
	pointer(real colvector) colvector FB
	real rowvector par, v, ob
	real matrix rt, sm, D
	real scalar P, n, p1, p2, k, pd, net, si, K, pv, mhd, hasb, nn, skipped
	string scalar s, lab
	skipped = 0
	P = cols(__nwsaom_mn_Gs1) - 1
	n = (*__nwsaom_mn_Gs1[1]).n
	p1 = __nwsaom_mn_M1.nparam(); p2 = __nwsaom_mn_M2.nparam()
	rt = st_matrix("e(rates)")
	hasb = SaomMNBehHas()
	if (hasb) {
		par = (st_matrix("e(b)")[1, 1..(p1+p2+__nwsaom_mn_Mbeh.nparam())], rt[1, 1..P], rt[2, 1..P], rt[3, 1..P])
		F = SaomMNFinalsB(nsim, par, p1, p2, P, n, sym1, sym2, FB)
	}
	else {
		par = (st_matrix("e(b)")[1, 1..(p1+p2)], rt[1, 1..P], rt[2, 1..P])
		F = SaomMNFinals(nsim, par, p1, P, n, sym1, sym2)
	}
	printf("\n{txt}Goodness of fit: Mahalanobis distance test\n{res}%g{txt} simulations at the estimates, %g periods pooled\n\n", nsim, P)
	printf("{txt}{hline 21}{c TT}{hline 32}\n{txt}%20s {c |}%14s%9s%9s\n{hline 21}{c +}{hline 32}\n", "Statistic", "Mahalanobis", "P-value", "Fit")
	nn = (hasb ? 3 : 2)
	for (net=1; net<=nn; net++) for (si=1; si<=cols(stats); si++) {
		s = stats[si]
		if ((net == 3) != (s == "behavior")) continue
		if (net < 3) if (s == "geodesic" & SaomMNIsTM(net)) {
			printf("{txt}%20s {c |}{res}%14s%9s{txt}%9s\n", "net" + strofreal(net) + " " + s, ".", ".", "n/a")
			skipped = 1
			continue
		}
		for (pd=1; pd<=P; pd++) {
			if (net == 3) v = saom_gof_behdist((*__nwsaom_mn_Bw[pd+1])[1::SaomMNnA(n)], __nwsaom_mn_behmin, __nwsaom_mn_behmax)
			else {
				D = SaomMNMember(net == 1 ? (*__nwsaom_mn_Gs1[pd+1]).to_dense() : (*__nwsaom_mn_Gs2[pd+1]).to_dense(), net)
				v = (s == "outdegree" ? saom_gof_degdist(D, maxdeg) : (s == "indegree" ? saom_gof_indegdist(D, maxdeg) : saom_gof_geodist(D, maxdist)))
			}
			ob = (pd == 1 ? v : ob + v)
		}
		K = cols(ob)
		sm = J(nsim, K, 0)
		for (k=1; k<=nsim; k++) for (pd=1; pd<=P; pd++) {
			if (net == 3) v = saom_gof_behdist((*FB[(k-1) * P + pd])[1::SaomMNnA(n)], __nwsaom_mn_behmin, __nwsaom_mn_behmax)
			else {
				D = SaomMNMember(*F[((k-1) * P + pd - 1) * 2 + net], net)
				v = (s == "outdegree" ? saom_gof_degdist(D, maxdeg) : (s == "indegree" ? saom_gof_indegdist(D, maxdeg) : saom_gof_geodist(D, maxdist)))
			}
			sm[k,.] = sm[k,.] + v
		}
		pv = .; mhd = .
		st_numscalar("__nwsaom_gof_p", .); st_numscalar("__nwsaom_gof_obsmhd", .)
		saom_gof_mhdtest(sm, ob, twotailed, "__nwsaom_gof_p", "__nwsaom_gof_obsmhd")
		pv = st_numscalar("__nwsaom_gof_p"); mhd = st_numscalar("__nwsaom_gof_obsmhd")
		lab = (net == 3 ? "behavior" : "net" + strofreal(net) + " " + s)
		printf("{txt}%20s {c |}{res}%14.3f%9.3f{txt}%9s\n", lab, mhd, pv, (pv < 0.05 ? "rejected" : "ok"))
		if (net == 3) {
			st_numscalar("r_p_behavior", pv)
			st_numscalar("r_mhd_behavior", mhd)
		}
		else {
			st_numscalar("r_p_net" + strofreal(net) + "_" + s, pv)
			st_numscalar("r_mhd_net" + strofreal(net) + "_" + s, mhd)
		}
	}
	printf("{txt}{hline 21}{c BT}{hline 32}\n{p 0 0 2}rejected: P < 0.05 (%s-tailed); the model does not reproduce this statistic{p_end}\n", twotailed ? "two" : "one")
	if (skipped) printf("{p 0 0 2}n/a: the geodesic distribution is not available for a two-mode network; a triad census is not available after multinet.{p_end}\n")
}
end

// Renders one violin panel: kernel-density violin per category (Stata has no
// native violin geom - this is the standard `kdensity' + `twoway rarea,
// horizontal' DIY technique, a real own implementation, not a lattice port)
// + a thin embedded box (IQR) + dashed 2.5th/97.5th percentile envelope
// lines + the OBSERVED value as a red connected line/points - reproducing
// real RSiena's own plot.sienaGOF() panelFunction (violin + panel.bwplot
// box.ratio=0.1 + dashed percentile lines + red observed overlay, see this
// file's own header comment for the exact citation) as closely as Stata's
// own graphics primitives allow. The p-value from the matching MHD test is
// shown as the x-axis title, matching RSiena's own `xlab = paste("p:", ...)'.
capture program drop nwsaom_estat_gofviolin
program define nwsaom_estat_gofviolin
	args simmat obsvec title graphname ncat pval statkind maxdeg maxdist behminval

	preserve
	qui drop _all
	mata: st_addobs(rows(`simmat'))
	forvalues __c = 1/`ncat' {
		mata: st_store(., st_addvar("double", "v`__c'"), `simmat'[.,`__c'])
	}

	// per-category summary: median, p25/p75 (thin embedded box), p2.5/p97.5
	// (dashed envelope) - RSiena's own default perc=0.05, i.e. a 95%
	// envelope.
	// fixed Mata names, not tempname: a recycled tempname can overwrite the
	// fitted model's term data, which nwsaom keeps under tempnames
	local __gv_summ "__nwsaom_gv_summ"
	mata: `__gv_summ' = J(`ncat', 5, .)
	forvalues __c = 1/`ncat' {
		qui summarize v`__c', detail
		mata: `__gv_summ'[`__c',1] = st_numscalar("r(p50)")
		mata: `__gv_summ'[`__c',2] = st_numscalar("r(p25)")
		mata: `__gv_summ'[`__c',3] = st_numscalar("r(p75)")
	}
	mata: st_local("__gv_nsim", strofreal(rows(`simmat')))
	local __gv_lo = max(1, round(`__gv_nsim' * 0.025))
	local __gv_hi = round(`__gv_nsim' * 0.975)
	forvalues __c = 1/`ncat' {
		qui mata: st_matrix("__gv_sorted", sort(`simmat'[.,`__c'], 1))
		mata: `__gv_summ'[`__c',4] = st_matrix("__gv_sorted")[`__gv_lo',1]
		mata: `__gv_summ'[`__c',5] = st_matrix("__gv_sorted")[`__gv_hi',1]
	}

	// --- violin polygons: one kdensity per category, normalized to a
	// fixed max half-width (0.4, leaving a gap between adjacent
	// integer-spaced categories), stacked into ONE long dataset with a
	// missing-value separator row between categories so a SINGLE
	// `twoway rarea ..., horizontal' layer renders every violin without
	// spuriously connecting one category's shape to the next.
	local __gv_stack "__nwsaom_gv_stack"
	mata: `__gv_stack' = J(0, 3, .)		// xlo, xhi, y
	// `kdensity ..., generate() n(50)' needs at least 50 OBSERVATIONS in
	// the current dataset to store its own 50-point grid (missing
	// values in v1..vK beyond the original `nsim' rows are harmless -
	// kdensity's own density estimate only ever uses the NON-missing
	// values of its own input variable, regardless of how many total
	// rows exist).
	qui set obs `=max(_N, 50)'
	forvalues __c = 1/`ncat' {
		cap drop kx ky
		qui kdensity v`__c', n(50) generate(kx ky) nograph
		// kdensity's own 50-point grid always lands in rows 1..50,
		// regardless of the dataset's own (possibly larger, if
		// nsim>50) total row count - reading exactly those 50 rows
		// (not `.', all rows) avoids pulling in kdensity's own missing
		// tail beyond its grid.
		qui summarize ky in 1/50, meanonly
		local __gv_maxdens = r(max)
		if `__gv_maxdens' <= 0 local __gv_maxdens = 1
		qui gen double __gv_hw = 0.4 * ky / `__gv_maxdens'
		mata: `__gv_stack' = `__gv_stack' \ (`__c' :- st_data((1::50),"__gv_hw"), `__c' :+ st_data((1::50),"__gv_hw"), st_data((1::50),"kx")) \ (.,.,.)
		drop kx ky __gv_hw
	}
	qui drop _all
	mata: st_addobs(rows(`__gv_stack'))
	mata: st_store(., st_addvar("double", "vxlo"), `__gv_stack'[.,1])
	mata: st_store(., st_addvar("double", "vxhi"), `__gv_stack'[.,2])
	mata: st_store(., st_addvar("double", "vy"), `__gv_stack'[.,3])
	mata: mata drop `__gv_stack'

	// --- box/envelope/observed overlay dataset: one row per category.
	qui set obs `=max(_N,`ncat')'
	mata: st_store((1::`ncat'), st_addvar("double", "cat"), (1::`ncat'))
	mata: st_store((1::`ncat'), st_addvar("double", "bmedian"), `__gv_summ'[.,1])
	mata: st_store((1::`ncat'), st_addvar("double", "bp25"), `__gv_summ'[.,2])
	mata: st_store((1::`ncat'), st_addvar("double", "bp75"), `__gv_summ'[.,3])
	mata: st_store((1::`ncat'), st_addvar("double", "envlo"), `__gv_summ'[.,4])
	mata: st_store((1::`ncat'), st_addvar("double", "envhi"), `__gv_summ'[.,5])
	mata: st_store((1::`ncat'), st_addvar("double", "obsval"), `obsvec'')
	mata: mata drop `__gv_summ'

	local __gv_xtitle = `"p: `pval'"'
	local __gv_xlabopt ""
	if "`statkind'" == "behavior" {
		// harmonisation unit 26: every category is an EXACT, bounded
		// behavior value (minval..maxval) - no overflow/"NR" category
		// at all, unlike the network distributions below (every
		// simulated/observed value is clamped to [minval,maxval] by
		// SaomBehaviorMinistep()'s own construction, unw_saom.do).
		forvalues __c = 1/`ncat' {
			local __gv_thislab = `behminval' + `__c' - 1
			local __gv_xlabopt `"`__gv_xlabopt' `__c' "`__gv_thislab'""'
		}
	}
	else if "`statkind'" == "auxiliary" {
		forvalues __c = 1/`ncat' {
			local __gv_xlabopt `"`__gv_xlabopt' `__c' "`__c'""'
		}
	}
	else if "`statkind'" == "triad" {
		// Order MUST match nwsaom_gof_triadvec's own output vector order
		// exactly (both above).
		local __gv_triadlabs "003 012 021D 021U 021C 030T 030C 102 111D 111U 120D 120U 120C 210 201 300"
		local __gv_c = 0
		foreach __gv_lab of local __gv_triadlabs {
			local __gv_c = `__gv_c' + 1
			local __gv_xlabopt `"`__gv_xlabopt' `__gv_c' "`__gv_lab'""'
		}
	}
	else {
		local __gv_lastlabel = cond("`statkind'"=="geodesic", "NR", "`maxdeg'+")
		forvalues __c = 1/`=`ncat'-1' {
			local __gv_thislab = cond("`statkind'"=="geodesic", "`__c'", "`=`__c'-1'")
			local __gv_xlabopt `"`__gv_xlabopt' `__c' "`__gv_thislab'""'
		}
		local __gv_xlabopt `"`__gv_xlabopt' `ncat' "`__gv_lastlabel'""'
	}

	// Category on the X-axis (matching real RSiena's own `scales$x$labels
	// = key' convention), statistic value on the Y-axis. Only the violin
	// itself (`rarea', drawing an X-RANGE as a function of Y - the
	// opposite of `rarea's own default "Y-range as a function of X")
	// needs `horizontal'; every other layer is plotted in its normal,
	// default (y, x) orientation - a fixed category position on X, the
	// actual statistic value on Y.
	local __gv_opts ""
	capture mata: st_local("__gv_opts", __nwsaom_gofopts)
	// released look kept: plain title in size small (noblack); a title() of the user replaces it
	_nw_gfinish title `"`title'"', gopts(`"`__gv_opts'"') noblack size(small)
	local __gv_ttl `"`r(t)'"'
	twoway (rarea vxlo vxhi vy, horizontal fcolor(gs14) lcolor(gs10) lwidth(vthin)) ///
		(rcap bp75 bp25 cat, lcolor(black) lwidth(medium)) ///
		(scatter bmedian cat, msymbol(diamond) mcolor(black) msize(small)) ///
		(line envlo cat, lpattern(dash) lcolor(gs8) lwidth(medthin)) ///
		(line envhi cat, lpattern(dash) lcolor(gs8) lwidth(medthin)) ///
		(connected obsval cat, lcolor(red) mcolor(red) msymbol(circle) lwidth(medthin)), ///
		xlabel(`__gv_xlabopt', angle(0) labsize(vsmall)) ///
		ytitle("Statistic") xtitle("`__gv_xtitle'") ///
		`__gv_ttl' legend(off) name(`graphname', replace) `__gv_opts'
	restore

end

// ===========================================================================
// estat mems (MEMs, Duxbury's netmediate package): "Micro Effects on Macro
// Structure" - a mediation-style sensitivity analysis asking "how much does
// a chosen MICRO-level effect (one of this model's own coefficients) change
// a MACRO-level network summary the user supplies?", scoped and derived
// against the real installed `netmediate' R package's own source (not
// guessed - `deparse(body(netmediate:::MEMS_saom))` and
// `deparse(args(netmediate::MEMS))`, both read directly). Real algorithm:
//   1. Draw `nsim' theta vectors from MASS::mvrnorm(mu=e(b), Sigma=e(V),
//      empirical=TRUE) - "empirical=TRUE" is not an ordinary MVN draw, it
//      is an EXACT-MOMENT-MATCHING construction (confirmed from MASS's own
//      real source, `deparse(MASS::mvrnorm)`): the nsim draws' OWN sample
//      mean/covariance equal e(b)/e(V) EXACTLY (up to floating point), not
//      merely asymptotically as nsim -> infinity. MASS's own real
//      construction whitens via an SVD; `saom_mems_draw_theta()' below
//      achieves the IDENTICAL statistical guarantee (exact sample
//      mean/covariance) via a Cholesky-based whitening instead - a
//      different but equally valid route to the same property (which
//      orthogonal transform is used has no bearing on the validity of the
//      resulting Monte Carlo estimate), disclosed here since it is not a
//      bit-for-bit RNG-path replication (impossible anyway - Mata's RNG
//      stream is unrelated to R's).
//   2. For each of `interval()' (default 0 1, matching netmediate's own
//      default exactly), scale ONLY the named `effect()' coefficient in
//      each theta draw by that interval value (0 = as if the effect did
//      not operate at all; 1 = its actual fitted strength), then simulate
//      ONE fresh network forward from the model's own OBSERVED wave1 under
//      that scaled theta (reusing the exact same
//      SaomSimulateIntervalNative()/SaomSimulateIntervalCounted() machinery
//      `estat gof' already uses for its own post-hoc simulations - same
//      "restart fresh from the observed starting wave" convention, no
//      chaining).
//   3. Apply the user's own `macro()' Stata program (one macro-level
//      network summary, e.g. density/centralization/segregation - the
//      user's own choice, matching netmediate's own `macro_function'
//      argument) to each simulated network.
//   4. Report the paired difference (macro at interval=1 minus macro at
//      interval=0, pooled across every draw and consecutive interval pair
//      when interval() has more than 2 values, matching real
//      `netmediate:::MEMS_saom''s own `mean(diff_data, na.rm=TRUE)' over
//      the WHOLE matrix): mean ("MEMS" estimate), SD, a 95% PERCENTILE
//      interval (R's own default `quantile()' algorithm - type 7, linear
//      interpolation on the sorted sample - `saom_mems_quantile()' below),
//      a Monte Carlo p-value (the literal real formula: the proportion of
//      draws whose SIGN is opposite the overall mean effect - NOT doubled,
//      confirmed from source, a specific convention not the usual
//      two-sided count), and "Prop. Change in M" (mean of
//      diff/macro-at-interval-1, excluding non-finite ratios - confirmed
//      from source that ONLY the point estimate is reported for this row,
//      no SE/CI/p-value, matching netmediate's own summary matrix, which
//      leaves those cells as NA).
//
// v1 scope, disclosed: exactly-two-wave (`wave1()'/`wave2()'), network-only
// fits - co-evolution (`behavior()'), multi-wave (`waves()' with three or
// more waves) and multiplex are all rejected with a clear message rather than silently
// mishandled (each adds real complexity in real RSiena's own MEMS
// construction too - e.g. a genuine multi-period forward simulation chained
// through each period's own simulated, not observed, end state - not
// chased here). Non-directed fits are simulated as estat gof/simulate do (per-actor rate and ministep of
// e(symtype)), and macro() gets an undirected network; two-mode fits are refused, as by estat gof. The VanderWeele E-value sensitivity bound (netmediate's own
// `sensitivity_ev' argument, default TRUE there) is NOT implemented - a
// disclosed, deliberately narrower v1 (real netmediate's own bootstrap
// implementation of it has what looks like a genuine copy-paste bug,
// `CI_upper_boot <- E_fun(CI_lower_boot)' reusing the LOWER bound twice -
// not something to faithfully reproduce, and correctly reimplementing it
// was not this pass's own priority). No common-random-numbers pairing
// between a draw's own interval=0/interval=1 simulations either (each
// simulation call draws its own fresh randomness) - only the THETA draw
// itself is shared across a row's own interval values, matching what the
// real source's own `theta2 <- theta; theta2[,idx] <- theta2[,idx]*interval'
// construction guarantees and no more.
// ===========================================================================

capture program drop nwsaom_estat_mems
program define nwsaom_estat_mems, rclass
	syntax , EFFECT(string) MACRO(string) [NSIM(integer 500) SEED(integer -1) INTERVAL(numlist sort) NODOTS]

	if `"`e(cmd)'"' != "nwsaom" {
		di as err "last nwsaom estimates not found"
		exit 301
	}
	capture mata: __nwsaom_last_M.nparam()
	if _rc {
		di as err "{p 0 0 2}no fitted nwsaom model available for simulation - re-run nwsaom before estat mems.{p_end}"
		exit 498
	}
	if "`e(twomode)'" == "1" {
		di as err "estat mems is not available after a two-mode (bipartite) fit."
		exit 198
	}
	if e(has_behavior) {
		di as err "{p 0 0 2}estat mems is available after network-only fits; it is not available after a fit with {bf:behavior()}.{p_end}"
		exit 498
	}
	local __mems_rate = .
	capture confirm matrix e(rates)
	if _rc == 0 {
		// `: colsof e()' and copies of e() matrices: under a caller of version 15 or older, colsof(e(b)) and el(e(V),..) stop with r(509)
		if `: colsof e(rates)' > 1 {
			di as err "{p 0 0 2}estat mems is implemented for fits of exactly two waves ({bf:waves(a b)}); it is not implemented for more waves.{p_end}"
			exit 498
		}
		mata: st_local("__mems_rate", strofreal(st_matrix("e(rates)")[1, 1], "%21.0g"))
	}
	else {
		capture confirm scalar e(rate)
		if _rc {
			di as err "{p 0 0 2}estat mems requires a two-wave network-only nwsaom fit (no co-evolution, multiplex or multinet fit).{p_end}"
			exit 498
		}
		local __mems_rate = e(rate)
	}
	// as estat gof and estat simulate: a non-directed (symmetric) fit is simulated with the per-actor rate e(rate_actor) and the
	// ministep of its model type e(symtype), and macro() receives undirected networks
	local __mems_symtype = 0
	local __mems_nettype "directed"
	if "`e(symtype)'" != "" {
		capture confirm matrix e(rates_actor)
		if _rc == 0 mata: st_local("__mems_rate", strofreal(st_matrix("e(rates_actor)")[1, 1], "%21.0g"))
		else local __mems_rate = e(rate_actor)
		local __mems_symtypes "joint force agree forcing confirmation"
		local __mems_symtype : list posof "`e(symtype)'" in __mems_symtypes
		local __mems_nettype "undirected"
	}

	if "`interval'" == "" local interval "0 1"
	local __mems_nint : word count `interval'
	if `__mems_nint' < 2 {
		di as err "interval() needs at least two values (default: 0 1)."
		exit 198
	}
	if `nsim' < 20 {
		di as err "{p 0 0 2}nsim() must be at least 20 - MEMs needs a genuine Monte Carlo reference distribution, not a handful of draws.{p_end}"
		exit 198
	}

	if `seed' != -1 set seed `seed'

	tempname bmat Vmat
	matrix `bmat' = e(b)
	matrix `Vmat' = e(V)
	local __mems_names : colnames `bmat'
	local __mems_effpos : list posof "`effect'" in __mems_names
	if `__mems_effpos' == 0 {
		di as err "{p 0 0 2}effect(`effect') is not one of this fitted model's own coefficients. Available: `__mems_names'{p_end}"
		exit 198
	}


	// Validate macro() with a real trial call (on the observed starting
	// network) BEFORE burning time on nsim simulations - there is no
	// reliable way to check "is this a defined Stata program" without
	// actually calling it (Stata's own `which'/`confirm' only recognize
	// built-ins and ado-files ON DISK, confirmed directly - a real, easy
	// mistake: an EARLIER version of this check used `capture which
	// `macro'', which ALWAYS failed for a plain in-session `program
	// define'd macro(), caught only by an actual end-to-end test, not by
	// inspection). This also catches a macro() that exists but has the
	// wrong calling convention (no r(stat), wrong argument count) up
	// front, with a clear message, rather than nsim calls deep into a
	// long-running loop.
	mata: __nwsaom_mems_trialmat = __nwsaom_last_G1.to_dense()
	capture nwsaom_mems_callmacro __nwsaom_mems_trialmat "`macro'" `__mems_nettype'
	if _rc {
		di as err "{p 0 0 2}macro(`macro') failed on a trial call using the observed starting network (rc=`=_rc'). `macro' must be a defined Stata program taking ONE argument (a network name) and returning its own macro-level statistic in r(stat) - e.g. a program that runs args netname, then nwsummarize on that network name with the matonly option, then return scalar stat = r(density).{p_end}"
		mata: mata drop __nwsaom_mems_trialmat
		exit 498
	}
	mata: mata drop __nwsaom_mems_trialmat

	mata: st_matrix("__mems_theta", saom_mems_draw_theta(st_matrix("`bmat'"), st_matrix("`Vmat'"), `nsim'))

	capture mata: mata drop __nwsaom_mems_cfg
	mata: __nwsaom_mems_cfg = SaomNativeSetup(__nwsaom_last_M)
	mata: st_numscalar("__nwsaom_mems_native", __nwsaom_mems_cfg.eligible & SaomNativeAvailable())
	local __mems_usenative = __nwsaom_mems_native
	mata: __nwsaom_mems_rcattr = J(0, 0, 0)
	mata: __nwsaom_mems_rccoef = J(1, 0, 0)
	if "`e(ratecov)'" != "" {
		mata: __nwsaom_mems_rcattr = st_data(1::`=e(nodes)', "`e(ratecov)'")
		mata: __nwsaom_mems_rccoef = st_matrix("e(ratecoefs)")
	}

	mata: __nwsaom_mems_outdata = J(`nsim', `__mems_nint', .)
	// composition change: the actors active at the start of the (one) period
	mata: SaomSimPresSet(1)

	local __mems_i = 0
	foreach __mems_ival of local interval {
		local ++__mems_i
		if "`nodots'" == "" di as text "interval `__mems_ival': " _continue
		forvalues __mems_s = 1/`nsim' {
			mata: __nwsaom_mems_theta_s = st_matrix("__mems_theta")[`__mems_s',.]
			mata: __nwsaom_mems_theta_s[1,`__mems_effpos'] = __nwsaom_mems_theta_s[1,`__mems_effpos'] * (`__mems_ival')
			mata: __nwsaom_mems_Gwork = SaomGraph()
			mata: SaomCopyGraph(__nwsaom_last_G1, __nwsaom_mems_Gwork)
			mata: SaomStructPeriodSet(1)
			// the fitted model (endowment/creation, structural(),
			// ratecov(), present()), native when the plugin covers it
			// (2026-10-01; before, the plain model)
			mata: __nwsaom_mems_eng = SaomGofSimNet(__nwsaom_mems_Gwork, __nwsaom_last_M, __nwsaom_mems_theta_s, `__mems_rate', `__mems_symtype', __nwsaom_mems_rcattr, __nwsaom_mems_rccoef)
			mata: __nwsaom_mems_densemat = __nwsaom_mems_Gwork.to_dense()
			nwsaom_mems_callmacro __nwsaom_mems_densemat "`macro'" `__mems_nettype'
			mata: __nwsaom_mems_outdata[`__mems_s',`__mems_i'] = `r(stat)'
			mata: mata drop __nwsaom_mems_densemat __nwsaom_mems_Gwork __nwsaom_mems_theta_s
			if "`nodots'" == "" & mod(`__mems_s',50)==0 di as text "." _continue
		}
		if "`nodots'" == "" di ""
	}

	tempname __mems_resmat
	mata: st_matrix("`__mems_resmat'", saom_mems_report(__nwsaom_mems_outdata, `__mems_nint'))
	local __mems_est = `__mems_resmat'[1,1]
	local __mems_sd = `__mems_resmat'[1,2]
	local __mems_lo = `__mems_resmat'[1,3]
	local __mems_hi = `__mems_resmat'[1,4]
	local __mems_pval = `__mems_resmat'[1,5]
	local __mems_prop = `__mems_resmat'[1,6]

	di
	di as text "MEMS: micro effects on macro structure (Duxbury), macro statistic " as result "`macro'"
	di as text "Micro process: " as result "`effect'" as text "  Interval: " as result "`interval'" as text "  nsim: " as result `nsim'
	di as text "{hline 13}{c TT}{hline 57}"
	di as text %12s "" " {c |}" %10s "Estimate" %11s "Std. dev." %24s "[95% conf. interval]" %12s "MC p-value"
	di as text "{hline 13}{c +}{hline 57}"
	di as text %12s "MEMS" " {c |}" as result %10.4f `__mems_est' %11.4f `__mems_sd' %12.4f `__mems_lo' %12.4f `__mems_hi' %12.4f `__mems_pval'
	di as text %12s "Prop. change" " {c |}" as result %10.4f `__mems_prop'
	di as text "{hline 13}{c BT}{hline 57}"
	local __mems_hiI = word("`interval'", `__mems_nint')
	local __mems_loI = word("`interval'", 1)
	di as text "{p 0 0 2}MEMS: mean difference in {bf:`macro'} between interval=`__mems_hiI' and interval=`__mems_loI'.{p_end}"
	di as text "Prop. change: that difference as a share of the value at interval=`__mems_hiI'."
	di as text "MC p-value: share of draws with the opposite sign. Each draw is simulated"
	di as text "independently (no common random numbers); no E-value sensitivity bound."

	return scalar mems = `__mems_est'
	return scalar mems_sd = `__mems_sd'
	return scalar mems_lb = `__mems_lo'
	return scalar mems_ub = `__mems_hi'
	return scalar mems_p = `__mems_pval'
	return scalar propchange = `__mems_prop'
	return local effect "`effect'"
	return local macro "`macro'"

	capture mata: mata drop __nwsaom_mems_cfg __nwsaom_mems_outdata
	capture qui local __nwsaom_mems_donothing = 0
end

/* nwsaom_mems_callmacro: builds a real, temporary NWdef network from a dense
   Mata adjacency matrix and calls the user's own `macro' program on it,
   returning its own r(stat) - the exact same "dense matrix -> temporary
   nwset network -> read back r()" round trip nwsaom_gof_triadvec() already
   established above for calling nwtriads per simulated replicate. */
capture program drop nwsaom_mems_callmacro
program define nwsaom_mems_callmacro, rclass
	args matname macroname nettype
	if "`nettype'" == "" local nettype "directed"

	// the current network is restored and the temporary network dropped also when macro() fails
	capture quietly nwcurrent
	local cur ""
	if _rc == 0 local cur "`r(current)'"
	preserve
	qui drop _all
	mata: st_numscalar("__nwsaom_mems_n", rows(`matname'))
	qui set obs `=__nwsaom_mems_n'
	capture nwdrop __nwsaom_mems_tmpnet
	qui nwset, mat(`matname') `nettype' name(__nwsaom_mems_tmpnet) nooutput
	capture noisily `macroname' __nwsaom_mems_tmpnet
	local rc = _rc
	tempname st
	if `rc' == 0 scalar `st' = r(stat)
	capture nwdrop __nwsaom_mems_tmpnet
	if "`cur'" != "" capture quietly nwcurrent `cur'
	restore
	if `rc' exit `rc'
	return scalar stat = `st'
	// same _rc-staleness class as nwsaom_estat_gof's/nwsaom_gof_triadvec's
	// own fix - `restore' does not reset a stale _rc left by a failed
	// `capture nwdrop' just above it.
	capture qui local __nwsaom_mems_donothing = 0
end

// ===========================================================================
// Mata helpers for estat mems (see that program's own header comment for
// the full derivation/source-verification account).
// ===========================================================================
mata:

/* saom_mems_draw_theta(): nsim draws from an "empirical" (exact
   sample-moment-matching) MVN(b, V) - see this section's own header
   comment for the real MASS::mvrnorm(empirical=TRUE) derivation and why
   this Cholesky-based route achieves the identical statistical guarantee
   via a different (but equally valid) internal transform. */
real matrix saom_mems_draw_theta(real rowvector b, real matrix V, real scalar nsim) {
	real matrix Z, Zc, S, L, A, Zw, Lv

	Z = rnormal(nsim, cols(b), 0, 1)
	Zc = Z :- J(nsim, 1, 1) * mean(Z)			// exact column mean 0
	S = cross(Zc, Zc) / (nsim - 1)				// Zc's own (near-identity) sample covariance
	L = cholesky(S)						// S = L*L'
	A = luinv(L')
	Zw = Zc * A						// Zw'Zw/(nsim-1) == I(cols(b)) EXACTLY
	Lv = cholesky(V)					// V = Lv*Lv'
	return(J(nsim, 1, 1) * b + Zw * Lv')			// sample mean == b, sample covariance == V EXACTLY
}

/* saom_mems_quantile(): R's own default `quantile()' algorithm (type 7,
   linear interpolation on the sorted sample) - matches
   `quantile(diff_data, 0.025)'/`quantile(diff_data, 0.975)' in real
   netmediate's own source exactly. */
real scalar saom_mems_quantile(real colvector x, real scalar p) {
	real colvector xs
	real scalar n, h, lo, hi

	xs = sort(x, 1)
	n = length(xs)
	h = (n - 1) * p + 1
	lo = floor(h)
	hi = ceil(h)
	if (lo < 1) lo = 1
	if (hi > n) hi = n
	return(xs[lo] + (h - lo) * (xs[hi] - xs[lo]))
}

/* saom_mems_report(): the real netmediate:::MEMS_saom() summary-matrix
   construction (see this section's own header comment) - pools every
   consecutive interval-pair difference (matching `diff_data' there, and
   its own whole-matrix `mean()'/`sd()'/`quantile()' calls) rather than
   assuming interval() has exactly 2 values, though that IS the default and
   by far the common case. Returns (est, sd, lo, hi, pval, propest) as a
   plain rowvector - no Mata globals (this codebase's own established
   discipline, see e.g. unw_ergm.do's own "avoids needing genuine Mata
   'global' variables" comment) - the calling .ado program reads it back
   via a single `st_matrix()' round trip. */
real rowvector saom_mems_report(real matrix outdata, real scalar nint) {
	real matrix diffdata, propdata
	real colvector pooled, pooledprop
	real scalar est, sd, lo, hi, pval, propest

	diffdata = outdata[., 2::nint] - outdata[., 1::(nint - 1)]
	pooled = vec(diffdata)

	est = mean(pooled)
	sd = sqrt(variance(pooled))
	lo = saom_mems_quantile(pooled, 0.025)
	hi = saom_mems_quantile(pooled, 0.975)
	if (est < 0) pval = sum(pooled :> 0) / length(pooled)
	else pval = sum(pooled :< 0) / length(pooled)

	propdata = diffdata :/ outdata[., 2::nint]
	pooledprop = vec(propdata)
	pooledprop = select(pooledprop, pooledprop :< .)		// drop non-finite (division by an exact-0 macro value)
	propest = mean(pooledprop)

	return((est, sd, lo, hi, pval, propest))
}
end

/* estat gof after nwsaom multinet (two one-mode networks, with or without a co-evolving behavior): the degree and geodesic distributions of both networks and, with a behavior, its distribution, pooled over the periods */
program define nwsaom_estat_gofmn, rclass
	syntax [, NSIM(integer 50) SEED(integer -1) STATS(string) MAXDEG(integer 15) MAXDIST(integer 6) TWOTAILED]
	if `nsim' < 5 {
		di as err "{p 0 0 2}nsim() must be at least 5 - the Mahalanobis test needs a genuine reference distribution, not a handful of draws.{p_end}"
		exit 198
	}
	local hasb = (`: rowsof e(rates)' == 6)
	if "`stats'" == "" {
		local stats "outdegree indegree geodesic"
		if `hasb' local stats "`stats' behavior"
	}
	foreach s of local stats {
		if !inlist("`s'", "outdegree", "indegree", "geodesic", "behavior") {
			di as err "{p 0 0 2}after nwsaom multinet, stats() supports {bf:outdegree}, {bf:indegree}, {bf:geodesic} and (with a behavior) {bf:behavior} (got `s').{p_end}"
			exit 198
		}
		if "`s'" == "behavior" & !`hasb' {
			di as err "{p 0 0 2}stats(behavior) requires a fit with a co-evolving behavior; this multinet fit has none.{p_end}"
			exit 198
		}
	}
	if !inlist(`: rowsof e(rates)', 4, 6) {
		di as err "{p 0 0 2}estat gof after nwsaom multinet is available for two networks (one-mode, or one of them two-mode), with or without a behavior.{p_end}"
		exit 198
	}
	if `seed' >= 0 set seed `seed'
	mata: SaomMNGof(`nsim', tokens("`stats'"), `maxdeg', `maxdist', `=("`twotailed'" != "")', `=regexm(`"`e(cmdline)'"', "[, ]sym1")', `=regexm(`"`e(cmdline)'"', "[, ]sym2")')
	foreach n in 1 2 {
		foreach s of local stats {
			if "`s'" == "behavior" continue
			if "`s'" == "geodesic" & e(twomode`n') == 1 continue
			return scalar p_net`n'_`s' = scalar(r_p_net`n'_`s')
			return scalar mhd_net`n'_`s' = scalar(r_mhd_net`n'_`s')
		}
	}
	if strpos(" `stats' ", " behavior ") {
		return scalar p_behavior = scalar(r_p_behavior)
		return scalar mhd_behavior = scalar(r_mhd_behavior)
	}
end

/* estat simulate after nwsaom multinet (two one-mode networks, with or without a co-evolving behavior) */
program define nwsaom_estat_simmn, rclass
	syntax [, NSIM(integer 100) SEED(integer -1) GENerate(string) NAme(string) REPlace]
	if "`generate'" == "" local generate "`name'"
	if !inlist(`: rowsof e(rates)', 4, 6) {
		di as err "{p 0 0 2}estat simulate after nwsaom multinet is available for two networks (one-mode, or one of them two-mode), with or without a behavior.{p_end}"
		exit 198
	}
	local hasb = (`: rowsof e(rates)' == 6)
	if `nsim' < 1 {
		di as err "nsim() must be positive"
		exit 198
	}
	local P = e(nwaves) - 1
	if "`generate'" != "" & "`replace'" == "" {
		forvalues net = 1/2 {
			forvalues pd = 1/`P' {
				capture _nwsyntax `generate'_`net'_1_p`pd', max(1)
				if !_rc {
					di as err "{p 0 0 2}network {bf:`generate'_`net'_1_p`pd'} already exists; use {opt replace}.{p_end}"
					exit 110
				}
			}
		}
		if `hasb' {
			capture confirm variable `generate'_beh_1_p1
			if !_rc {
				di as err "{p 0 0 2}variable {bf:`generate'_beh_1_p1} already exists; use {opt replace}.{p_end}"
				exit 110
			}
		}
	}
	if `seed' >= 0 set seed `seed'
	mata: SaomMNSimulate(`nsim', `=regexm(`"`e(cmdline)'"', "[, ]sym1")', `=regexm(`"`e(cmdline)'"', "[, ]sym2")')
	tempname S O
	matrix `S' = __nwsaom_mnsim_sim
	matrix `O' = __nwsaom_mnsim_obs
	matrix colnames `S' = ties mutual transtrip
	matrix colnames `O' = ties mutual transtrip
	di
	di as txt "Simulated (mean of " as res `nsim' as txt " runs) and observed end networks"
	di as txt "{hline 14}{c TT}{hline 44}"
	di as txt %13s "Network/period" " {c |}" %9s "Ties" %9s "(obs)" %9s "Mutual" %9s "(obs)"
	di as txt "{hline 14}{c +}{hline 44}"
	forvalues net = 1/2 {
		forvalues pd = 1/`P' {
			local r = (`net' - 1) * `P' + `pd'
			di as txt %13s "net`net' period `pd'" " {c |}" as res %9.1f `S'[`r', 1] %9.0f `O'[`r', 1] %9.1f `S'[`r', 2] %9.0f `O'[`r', 2]
		}
	}
	di as txt "{hline 14}{c BT}{hline 44}"
	if `hasb' {
		tempname BM
		matrix `BM' = __nwsaom_mnsim_beh
		matrix colnames `BM' = sim obs
		di as txt "Mean of the behavior at the end of the period (simulated mean of " as res `nsim' as txt " runs, observed)"
		di as txt "{hline 14}{c TT}{hline 22}"
		forvalues pd = 1/`P' {
			di as txt %13s "period `pd'" " {c |}" as res %11.3f `BM'[`pd', 1] %11.3f `BM'[`pd', 2]
		}
		di as txt "{hline 14}{c BT}{hline 22}"
	}
	if "`generate'" != "" {
		forvalues k = 1/`nsim' {
			forvalues net = 1/2 {
				forvalues pd = 1/`P' {
					mata: SaomMNSimNet(`k', `pd', `net', `P', "__nwsaom_mnsim_one")
					if "`replace'" != "" capture nwdrop `generate'_`net'_`k'_p`pd'
					if e(twomode`net') == 1 qui nwset, mat(__nwsaom_mnsim_one) bipartite name(`generate'_`net'_`k'_p`pd') nooutput
					else qui nwset, mat(__nwsaom_mnsim_one) directed name(`generate'_`net'_`k'_p`pd') nooutput
				}
			}
			if `hasb' {
				forvalues pd = 1/`P' {
					if "`replace'" != "" capture drop `generate'_beh_`k'_p`pd'
					qui generate double `generate'_beh_`k'_p`pd' = .
					mata: SaomMNSimBeh(`k', `pd', `P', "`generate'_beh_`k'_p`pd'")
				}
			}
		}
		di as txt "Saved " as res `nsim' * 2 * `P' as txt " networks named `generate'_{it:net}_{it:run}_p{it:period}."
		if `hasb' di as txt "Saved " as res `nsim' * `P' as txt " behavior variables named `generate'_beh_{it:run}_p{it:period}."
	}
	return matrix sim = `S'
	return matrix obs = `O'
	if `hasb' return matrix beh = `BM'
	capture matrix drop __nwsaom_mnsim_sim __nwsaom_mnsim_obs __nwsaom_mnsim_one __nwsaom_mnsim_beh
end

/* estat importance after nwsaom multinet (two one-mode networks, with or without a co-evolving behavior) */
program define nwsaom_estat_impmn, rclass
	syntax [, SEED(integer -1)]
	if e(twomode1) == 1 | e(twomode2) == 1 {
		di as err "{p 0 0 2}estat importance is not available after nwsaom multinet with a two-mode network: RSiena's own importance function (sienaRI) does not support two-mode networks.{p_end}"
		exit 198
	}
	if !inlist(`: rowsof e(rates)', 4, 6) {
		di as err "{p 0 0 2}estat importance after nwsaom multinet is available for two one-mode networks, with or without a behavior.{p_end}"
		exit 198
	}
	local hasb = (`: rowsof e(rates)' == 6)
	mata: SaomMNImportance(`=regexm(`"`e(cmdline)'"', "[, ]sym1")', `=regexm(`"`e(cmdline)'"', "[, ]sym2")')
	local names `"`e(coefnames)'"'
	local cn : colnames e(b)
	local nnet = 2 + `hasb'
	forvalues net = 1/`nnet' {
		tempname RI`net' I`net' SG`net' m`net'
		matrix `RI`net'' = __nwsaom_mnimp_RI`net'
		matrix `I`net'' = __nwsaom_mnimp_I`net'
		matrix `SG`net'' = __nwsaom_mnimp_sigma`net'
	}
	local P = e(nwaves) - 1
	forvalues net = 1/`nnet' {
		local p`net' = rowsof(__nwsaom_mnimp_RI`net')
	}
	di
	di as txt "Relative importance of the effects (RSiena's sienaRI), averaged over the " as res `P' as txt " periods"
	di as txt "{hline 28}{c TT}{hline 22}"
	di as txt %27s "Effect" " {c |}" %11s "Importance" %11s "Rel. imp."
	di as txt "{hline 28}{c +}{hline 22}"
	local j = 0
	forvalues net = 1/`nnet' {
		local K = `p`net''
		forvalues k = 1/`K' {
			local ++j
			local nm : word `j' of `cn'
			local ri = 0
			local im = 0
			forvalues pd = 1/`P' {
				local ri = `ri' + `RI`net''[`k', `pd'] / `P'
				local im = `im' + `I`net''[`k', `pd'] / `P'
			}
			di as txt %27s abbrev("`nm'", 27) " {c |}" as res %11.3f `im' %11.3f `ri'
		}
		if `net' < `nnet' di as txt "{hline 28}{c +}{hline 22}"
	}
	di as txt "{hline 28}{c BT}{hline 22}"
	return matrix ri_net1 = `RI1'
	return matrix ri_net2 = `RI2'
	return matrix importance_net1 = `I1'
	return matrix importance_net2 = `I2'
	return matrix sigma_net1 = `SG1'
	return matrix sigma_net2 = `SG2'
	if `hasb' {
		return matrix ri_beh = `RI3'
		return matrix importance_beh = `I3'
		return matrix sigma_beh = `SG3'
	}
	capture matrix drop __nwsaom_mnimp_RI1 __nwsaom_mnimp_RI2 __nwsaom_mnimp_I1 __nwsaom_mnimp_I2 __nwsaom_mnimp_sigma1 __nwsaom_mnimp_sigma2
	capture matrix drop __nwsaom_mnimp_RI3 __nwsaom_mnimp_I3 __nwsaom_mnimp_sigma3
end

/* estat gof after nwsaom continuous: the degree and geodesic distributions of the network (RSiena's sienaGOF has no statistic for the continuous behavior itself) */
program define nwsaom_estat_gofct, rclass
	syntax [, NSIM(integer 50) SEED(integer -1) STATS(string) MAXDEG(integer 15) MAXDIST(integer 6) TWOTAILED]
	if `nsim' < 5 {
		di as err "{p 0 0 2}nsim() must be at least 5 - the Mahalanobis test needs a genuine reference distribution, not a handful of draws.{p_end}"
		exit 198
	}
	if "`stats'" == "" local stats "outdegree indegree geodesic"
	foreach s of local stats {
		if !inlist("`s'", "outdegree", "indegree", "geodesic") {
			di as err "{p 0 0 2}after nwsaom continuous, stats() supports {bf:outdegree}, {bf:indegree} and {bf:geodesic} (got `s'); the continuous behavior has no goodness-of-fit statistic in RSiena either.{p_end}"
			exit 198
		}
	}
	if `seed' >= 0 set seed `seed'
	mata: SaomCtGof(`nsim', tokens("`stats'"), `maxdeg', `maxdist', `=("`twotailed'" != "")')
	foreach s of local stats {
		return scalar p_`s' = scalar(r_p_`s')
		return scalar mhd_`s' = scalar(r_mhd_`s')
	}
end

/* estat simulate after nwsaom continuous */
program define nwsaom_estat_simct, rclass
	syntax [, NSIM(integer 100) SEED(integer -1) GENerate(string) NAme(string) REPlace]
	if "`generate'" == "" local generate "`name'"
	if `nsim' < 1 {
		di as err "nsim() must be positive"
		exit 198
	}
	local P = e(nwaves) - 1
	if "`generate'" != "" & "`replace'" == "" {
		forvalues pd = 1/`P' {
			capture _nwsyntax `generate'_1_p`pd', max(1)
			if !_rc {
				di as err "{p 0 0 2}network {bf:`generate'_1_p`pd'} already exists; use {opt replace}.{p_end}"
				exit 110
			}
		}
		capture confirm variable `generate'_z_1_p1
		if !_rc {
			di as err "{p 0 0 2}variable {bf:`generate'_z_1_p1} already exists; use {opt replace}.{p_end}"
			exit 110
		}
	}
	if `seed' >= 0 set seed `seed'
	mata: SaomCtSimulate(`nsim')
	tempname S O
	matrix `S' = __nwsaom_ctsim_sim
	matrix `O' = __nwsaom_ctsim_obs
	matrix colnames `S' = ties mutual transitive mean_z sd_z
	matrix colnames `O' = ties mutual transitive mean_z sd_z
	di
	di as txt "Simulated (mean of " as res `nsim' as txt " runs) and observed end waves"
	di as txt "{hline 10}{c TT}{hline 60}"
	di as txt %9s "Period" " {c |}" %9s "Ties" %7s "(obs)" %9s "Mutual" %7s "(obs)" %9s "Mean z" %7s "(obs)" %9s "SD z" %7s "(obs)"
	di as txt "{hline 10}{c +}{hline 60}"
	forvalues pd = 1/`P' {
		di as txt %9s "`pd'" " {c |}" as res %9.1f `S'[`pd', 1] %7.0f `O'[`pd', 1] %9.1f `S'[`pd', 2] %7.0f `O'[`pd', 2] %9.3f `S'[`pd', 4] %7.3f `O'[`pd', 4] %9.3f `S'[`pd', 5] %7.3f `O'[`pd', 5]
	}
	di as txt "{hline 10}{c BT}{hline 60}"
	if "`generate'" != "" {
		forvalues k = 1/`nsim' {
			forvalues pd = 1/`P' {
				mata: SaomCtSimVar(`k', `pd', `P', "__nwsaom_ctsim_one")
				if "`replace'" != "" capture nwdrop `generate'_`k'_p`pd'
				qui nwset, mat(__nwsaom_ctsim_one) directed name(`generate'_`k'_p`pd') nooutput
				if "`replace'" != "" capture drop `generate'_z_`k'_p`pd'
				qui generate double `generate'_z_`k'_p`pd' = .
				mata: st_store((1::rows(*__nwsaom_ctsim_FB[(`k'-1) * `P' + `pd'])), "`generate'_z_`k'_p`pd'", *__nwsaom_ctsim_FB[(`k'-1) * `P' + `pd'])
			}
		}
		di as txt "Saved " as res `nsim' * `P' as txt " networks named `generate'_{it:run}_p{it:period} and the simulated behavior in the variables `generate'_z_{it:run}_p{it:period}."
	}
	return matrix sim = `S'
	return matrix obs = `O'
	capture matrix drop __nwsaom_ctsim_sim __nwsaom_ctsim_obs __nwsaom_ctsim_one
end
