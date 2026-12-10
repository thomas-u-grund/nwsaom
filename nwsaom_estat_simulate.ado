*! version 1.12.2  10dec2026 nwcommands: estat simulate after nwsaom
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
/*
	estat simulate: simulate the fitted model forward. For every inter-wave
	period the simulation starts at the OBSERVED start wave of the period and
	runs for the period's length at the fitted parameters (the same procedure
	as the simulations behind estat gof), nsim times.

	theta(matname) and rates(numlist) replace the fitted coefficients and
	rates, which turns the command into a simulation-only mode (RSiena's
	siena07 with simOnly): the model, the data and the effect list are those
	of the last nwsaom fit.

	Results: r(sim), one row per simulation and period (columns sim, period,
	ties, mutual dyads, transitive triples, behavior mean), r(obs) the same
	statistics for the observed end waves. generate(stub) additionally saves
	the simulated networks as nw networks stub_<sim>_p<period>; for a
	co-evolution fit the simulated behavior is saved as variables of the same
	names.
*/
capture program drop nwsaom_estat_simulate
program define nwsaom_estat_simulate, rclass
	_nwsaom_libcheck
	// name() is the same option as generate() (the stub of the names of the simulated networks)
	if regexm(`"`0'"', "(^|[ ,])na(m|me)?\(") {
		if regexm(`"`0'"', "(^|[ ,])gen(e|er|era|erat|erate)?\(") {
			di as err "{p 0 0 2}Specify {bf:name()} or {bf:generate()}, not both (they are the same option here).{p_end}"
			exit 198
		}
		local 0 = regexr(`"`0'"', "(^|[ ,])na(m|me)?\(", " generate(")
		if substr(strtrim(`"`0'"'), 1, 1) != "," local 0 `", `0'"'
	}
	syntax [, NSIM(integer 100) SEED(integer -1) THETA(name) RATES(numlist >0) RATESBEH(numlist >0) GENerate(name) REPLACE GRP(integer 0)]

	if `"`e(cmd)'"' != "nwsaom" {
		di as err "last nwsaom estimates not found"
		exit 301
	}
	if e(nbeh) > 1 & e(nbeh) < . {
		nwsaom_estat_simmb `0'
		return add
		exit
	}
	// a two-mode fit is simulated on its embedding (actors choose among events; every other dyad is structurally zero)
	local tm = ("`e(twomode)'" == "1")
	capture mata: __nwsaom_last_M.nparam()
	if _rc {
		di as err "{p 0 0 2}no fitted nwsaom model available for simulation - re-run nwsaom before estat simulate.{p_end}"
		exit 498
	}
	if `nsim' < 1 {
		di as err "nsim() must be at least 1."
		exit 198
	}
	if e(settings) == 1 & "`rates'" != "" {
		di as err "{p 0 0 2}rates() is not available after the settings model (there are two rates per period); use {bf:theta()} to change the coefficients.{p_end}"
		exit 198
	}
	if `seed' != -1 set seed `seed'

	local nodes = e(nodes)
	local nwaves = e(nwaves)
	local nperiods = `nwaves' - 1
	local coev = e(has_behavior)

	tempname bmat
	matrix `bmat' = e(b)
	if "`theta'" != "" {
		capture confirm matrix `theta'
		if _rc {
			di as err "theta(): matrix `theta' not found."
			exit 111
		}
		if colsof(`theta') != colsof(`bmat') | rowsof(`theta') != 1 {
			di as err "{p 0 0 2}theta() must be a row vector with " colsof(`bmat') " coefficient(s), in the order of e(b) (a 1 x " colsof(`bmat') " matrix, not a network or covariate matrix; matrix `theta' is " rowsof(`theta') " x " colsof(`theta') ").{p_end}"
			exit 198
		}
		matrix `bmat' = `theta'
	}

	forvalues pd = 1/`nperiods' {
		local rate`pd' .
		local ratebeh`pd' .
	}
	capture confirm matrix e(rates)
	if _rc == 0 {
		tempname ratesmat
		matrix `ratesmat' = e(rates)
		forvalues pd = 1/`nperiods' {
			local rate`pd' = `ratesmat'[1,`pd']
		}
	}
	else local rate1 = e(rate)
	local symtype = 0
	local pairwise = 0
	if "`e(symtype)'" != "" {
		// the per-actor rates of a non-directed fit (e(rates) is on RSiena's scale)
		capture confirm matrix e(rates_actor)
		if _rc == 0 {
			tempname ramat
			matrix `ramat' = e(rates_actor)
			forvalues pd = 1/`nperiods' {
				local rrs`pd' = `rate`pd''
				local rate`pd' = `ramat'[1,`pd']
			}
		}
		else {
			local rrs1 = `rate1'
			local rate1 = e(rate_actor)
		}
		local symtypes "joint force agree forcing confirmation"
		local symtype : list posof "`e(symtype)'" in symtypes
		// pairwise types: rates() is on RSiena's scale, as e(rates)/e(rate); the per-actor rate is rfac * rate (conditional
		// estimation) or rfac * rate^2 (unconditional), rfac = actors - 1 as in the fit (SaomSymRateToRSiena())
		local pairwise = inlist(`symtype', 1, 2, 3)
		forvalues pd = 1/`nperiods' {
			if "`rrs`pd''" != "" local rfac`pd' = cond(e(conditional) == 1, `rate`pd'' / `rrs`pd'', `rate`pd'' / `rrs`pd''^2)
		}
	}
	capture confirm matrix e(rates_beh)
	if _rc == 0 {
		tempname ratesbehmat
		matrix `ratesbehmat' = e(rates_beh)
		forvalues pd = 1/`nperiods' {
			local ratebeh`pd' = `ratesbehmat'[1,`pd']
		}
	}
	else local ratebeh1 = e(rate_beh)
	// after groups() the number of periods is that of the group (checked below)
	if "`rates'" != "" & `grp' == 0 {
		local nr : word count `rates'
		if `nr' != `nperiods' & !(`nr' == 1 & `nperiods' == 1) {
			di as err "rates() needs one rate per period (`nperiods')."
			exit 198
		}
		forvalues pd = 1/`nperiods' {
			local rate`pd' : word `pd' of `rates'
			if `pairwise' local rate`pd' = cond(e(conditional) == 1, `rate`pd'' * `rfac`pd'', `rate`pd''^2 * `rfac`pd'')
		}
	}
	if "`ratesbeh'" != "" {
		if !`coev' {
			di as err "ratesbeh() requires a co-evolution fit."
			exit 198
		}
		local nr : word count `ratesbeh'
		if `nr' != `nperiods' & `grp' == 0 {
			di as err "ratesbeh() needs one behavior rate per period (`nperiods')."
			exit 198
		}
		if `grp' == 0 forvalues pd = 1/`nperiods' {
			local ratebeh`pd' : word `pd' of `ratesbeh'
		}
	}
	forvalues pd = 1/`nperiods' {
		if `rate`pd'' >= . {
			di as err "no rate available for period `pd': give rates()."
			exit 198
		}
		if `coev' & `ratebeh`pd'' >= . {
			di as err "no behavior rate available for period `pd': give ratesbeh()."
			exit 198
		}
	}

	// one group of a fit with groups (called by nwsaom_estat_simgroups): the graphs and the model of that group, its rates
	local __sim_gname "__nwsaom_last_G"
	if `grp' > 0 {
		nwsaom_gof_groupbegin, group(`grp')
		local nodes = r(nodes)
		local nwaves = r(nwaves)
		local nperiods = `nwaves' - 1
		if "`rates'" != "" {
			if `: word count `rates'' != `nperiods' {
				di as err "rates() needs one rate per period of group `grp' (`nperiods')."
				exit 198
			}
		}
		if "`ratesbeh'" != "" {
			if `: word count `ratesbeh'' != `nperiods' {
				di as err "ratesbeh() needs one behavior rate per period of group `grp' (`nperiods')."
				exit 198
			}
		}
		forvalues pd = 1/`nperiods' {
			local rate`pd' = r(rate`pd')
			if `coev' local ratebeh`pd' = r(ratebeh`pd')
			if `coev' & "`ratesbeh'" != "" local ratebeh`pd' : word `pd' of `ratesbeh'
			if "`rates'" != "" {
				local rate`pd' : word `pd' of `rates'
				if `pairwise' local rate`pd' = cond(e(conditional) == 1, `rate`pd'' * r(rfac`pd'), `rate`pd''^2 * r(rfac`pd'))
			}
		}
		local __sim_gname "__nwsaom_gofg_G"
	}
	// r(sim) has one row per simulation and period: a Stata matrix, limited to c(max_matdim) rows (800 in Stata/BE)
	local maxmd = c(max_matdim)
	if `nsim' * `nperiods' > `maxmd' {
		di as err "{p 0 0 2}nsim() too large: r(sim) has one row per simulation and period, here `=`nsim' * `nperiods'' rows, and a matrix of this Stata has at most `maxmd' rows; use nsim() of at most `=floor(`maxmd' / `nperiods')'.{p_end}"
		exit 198
	}
	// generate(): every name is checked before anything is simulated or created
	if "`generate'" != "" {
		_nwsaom_genstub `generate', nsim(`nsim') nperiods(`nperiods') coev(`coev') `replace'
	}
	mata: __nwsaom_sim_rcattr = J(0, 0, 0)
	mata: __nwsaom_sim_rccoef = J(1, 0, 0)
	if "`e(ratecov)'" != "" {
		mata: __nwsaom_sim_rcattr = st_data(1::`nodes', "`e(ratecov)'")
		mata: __nwsaom_sim_rccoef = st_matrix("e(ratecoefs)")
		if `grp' > 0 mata: __nwsaom_sim_rcattr = SaomGroupsRateCov("`e(ratecov)'", `=e(centered)', `grp')
	}
	if `coev' {
		local pnet = e(p_net)
		mata: __nwsaom_sim_allbeh = *__nwsaom_last_Behwaves[1]
		forvalues w = 2/`nwaves' {
			mata: __nwsaom_sim_allbeh = __nwsaom_sim_allbeh \ *__nwsaom_last_Behwaves[`w']
		}
		mata: st_numscalar("__nwsaom_sim_behmean", SaomBehCentre(__nwsaom_sim_allbeh))
		local behoverall = __nwsaom_sim_behmean
		mata: mata drop __nwsaom_sim_allbeh
	}

	tempname sim obs
	matrix `sim' = J(`nsim' * `nperiods', 6, .)
	matrix `obs' = J(`nperiods', 6, .)
	forvalues pd = 1/`nperiods' {
		local pe = `pd' + 1
		mata: st_matrix("__nwsaom_sim_row", SaomSimSummary(SaomStructObsDense(`__sim_gname'`pe', `pd'), `pd', `=cond(`coev', "mean(*__nwsaom_last_Behwaves[`pe'])", ".")'))
		forvalues c = 1/6 {
			if `tm' & inlist(`c', 4, 5) continue
			matrix `obs'[`pd', `c'] = __nwsaom_sim_row[1, `c']
		}
	}

	local row = 0
	forvalues s = 1/`nsim' {
		forvalues pd = 1/`nperiods' {
			local ++row
			mata: __nwsaom_sim_G = SaomGraph()
			mata: SaomCopyGraph(`__sim_gname'`pd', __nwsaom_sim_G)
			mata: SaomStructPeriodSet(`pd')
			// composition change: the actors active at the start of this period
			if `grp' == 0 mata: SaomSimPresSet(`pd')
			if `coev' {
				mata: __nwsaom_sim_B = SaomBehavior()
				mata: __nwsaom_sim_B.init(*__nwsaom_last_Behwaves[`pd'], __nwsaom_beh_minval, __nwsaom_beh_maxval, `behoverall', __nwsaom_last_Mbeh.simMean)
				mata: __nwsaom_sim_eng = SaomGofSimCoev(__nwsaom_sim_G, __nwsaom_last_M, st_matrix("`bmat'")[1,1..`pnet'], ///
					__nwsaom_sim_B, __nwsaom_last_Mbeh, st_matrix("`bmat'")[1,(`pnet'+1)..cols(st_matrix("`bmat'"))], `rate`pd'', `ratebeh`pd'', `symtype')
				mata: st_matrix("__nwsaom_sim_row", (`s', `pd', SaomSimSummary(__nwsaom_sim_G.to_dense(), `pd', mean(__nwsaom_sim_B.values))[3..6]))
			}
			else {
				if `grp' > 0 & "`e(present)'`e(joinat)'`e(leaveat)'" != "" mata: SaomGroupsPresSet(`grp', `pd')
				mata: __nwsaom_sim_eng = SaomGofSimNet(__nwsaom_sim_G, __nwsaom_last_M, st_matrix("`bmat'"), `rate`pd'', `symtype', __nwsaom_sim_rcattr, __nwsaom_sim_rccoef)
				mata: st_matrix("__nwsaom_sim_row", (`s', `pd', SaomSimSummary(__nwsaom_sim_G.to_dense(), `pd', .)[3..6]))
			}
			forvalues c = 1/6 {
				if `tm' & inlist(`c', 4, 5) continue
				matrix `sim'[`row', `c'] = __nwsaom_sim_row[1, `c']
			}
			if "`generate'" != "" {
				if `tm' {
					// the actors x events matrix, as a two-mode network (the rows are the actors, the columns the events, each in the order of the nodes)
					mata: st_matrix("__nwsaom_sim_mat", __nwsaom_sim_G.to_dense()[selectindex(__nwsaom_tm_isactor), selectindex(1 :- __nwsaom_tm_isactor)])
					// the layout of the observed waves: the rows of a two-mode matrix are mode 2, so after actormode(1) the actors are the columns
					if e(actormode) == 1 matrix __nwsaom_sim_mat = __nwsaom_sim_mat'
					nwset, mat(__nwsaom_sim_mat) bipartite name(`generate'_`s'_p`pd') nooutput `replace'
				}
				else {
				mata: st_matrix("__nwsaom_sim_mat", __nwsaom_sim_G.to_dense())
				if `symtype' != 0 nwset, mat(__nwsaom_sim_mat) undirected name(`generate'_`s'_p`pd') nooutput `replace'
				else nwset, mat(__nwsaom_sim_mat) directed name(`generate'_`s'_p`pd') nooutput `replace'
				}
				if `coev' {
					capture drop `generate'_`s'_p`pd'
					quietly generate double `generate'_`s'_p`pd' = .
					if `grp' > 0 mata: st_store(selectindex(SaomGroupsKept("groupid") :== `grp'), "`generate'_`s'_p`pd'", __nwsaom_sim_B.values)
					else mata: st_store((1::`nodes'), "`generate'_`s'_p`pd'", __nwsaom_sim_B.values)
				}
			}
		}
	}
	if `grp' == 0 mata: SaomSimPresReset()
	capture mata: mata drop __nwsaom_sim_G __nwsaom_sim_B __nwsaom_sim_eng __nwsaom_sim_rcattr __nwsaom_sim_rccoef
	capture matrix drop __nwsaom_sim_row __nwsaom_sim_mat

	matrix colnames `sim' = sim period ties mutual transitive behmean
	matrix colnames `obs' = sim period ties mutual transitive behmean
	di as txt "{p 0 0 2}Simulation from the fitted model: " as res `nsim' as txt " replication(s) of " as res `nperiods' as txt " period(s){p_end}"
	if `tm' di as txt "(two-mode network: " e(n_actors) " actors x " e(n_events) " events; ties are attendances)"
	di
	di as txt "{hline 13}{c TT}{hline 22}"
	di as txt %12s "Statistic" " {c |}" %10s "Sim" %10s "Obs"
	di as txt "{hline 13}{c +}{hline 22}"
	forvalues pd = 1/`nperiods' {
		mata: st_numscalar("__nwsaom_sim_m3", mean(select(st_matrix("`sim'")[., 3], st_matrix("`sim'")[., 2] :== `pd')))
		mata: st_numscalar("__nwsaom_sim_m4", mean(select(st_matrix("`sim'")[., 4], st_matrix("`sim'")[., 2] :== `pd')))
		mata: st_numscalar("__nwsaom_sim_m5", mean(select(st_matrix("`sim'")[., 5], st_matrix("`sim'")[., 2] :== `pd')))
		di as txt %-12s "Period `pd'" " {c |}"
		di as txt %12s "Ties" " {c |}" as res %10.1f __nwsaom_sim_m3 %10.0f `obs'[`pd', 3]
		if !`tm' {
			di as txt %12s "Mutual" " {c |}" as res %10.1f __nwsaom_sim_m4 %10.0f `obs'[`pd', 4]
			di as txt %12s "Transitive" " {c |}" as res %10.1f __nwsaom_sim_m5 %10.0f `obs'[`pd', 5]
		}
		if `coev' {
			mata: st_numscalar("__nwsaom_sim_m6", mean(select(st_matrix("`sim'")[., 6], st_matrix("`sim'")[., 2] :== `pd')))
			di as txt %12s "Behavior" " {c |}" as res %10.2f __nwsaom_sim_m6 %10.2f `obs'[`pd', 6]
		}
	}
	di as txt "{hline 13}{c BT}{hline 22}"
	di as txt "Sim is the mean over the replications; Obs is the observed end wave."
	capture scalar drop __nwsaom_sim_m3 __nwsaom_sim_m4 __nwsaom_sim_m5 __nwsaom_sim_m6
	return matrix sim = `sim'
	return matrix obs = `obs'
	return scalar nsim = `nsim'
end
