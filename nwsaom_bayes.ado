*! version 1.15.0  12dec2026 nwcommands: Bayesian estimation of a SAOM (data augmentation, Metropolis-Hastings) after nwsaom
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
/*
	nwsaom bayes -- Bayesian estimation of the model of the last nwsaom fit. The unobserved sequence of ministeps between each pair
	of waves is a parameter of the sampler (Koskinen & Snijders 2007; Snijders, Koskinen & Schweinberger 2010); given it, the effects
	are updated by a random-walk Metropolis step and the rate of each period from its gamma full conditional. The sampler is
	implemented in the plugin (BAYESRUN), the Mata wrapper and the summaries are SaomBayesRun()/SaomBayesSummary() in unw_saom.do.
*/
capture program drop nwsaom_bayes
program nwsaom_bayes, eclass
	version 14
	_nwsaom_libcheck
	// hierarchical analysis of several groups (the model of multiSiena's multi_siena): hierarchical or random(): _nwsaom_bayesh.ado
	if strpos(lower(`"`0'"'), "hier") | strpos(lower(`"`0'"'), "random(") {
		_nwsaom_bayesh `0'
		exit
	}
	syntax [, NPREWARM(integer 50) NWARM(integer 50) NMAIN(integer 250) NRUNMH(integer 20) NIMPROVEMH(integer 100) MHGEOM(real 0) MULT(real 5) TARGETMH(real 0.25) ///
		NMH(integer 0) NSAMPCONST(integer 1) NSAMPRATES(integer 0) THETA0(numlist) RATE0(numlist >0) FIXRATES ///
		SEED(integer -1) PRIORMEANETA(numlist) PRIORSIGETA(numlist >0) RATEPRIORMEAN(numlist) RATEPRIORSD(real 1) GIBBSRATES PRIORRATE(numlist min=2 max=2 >=0) ///
		FRAME(name) LEVEL(cilevel) NOTABLE NOHEADER]

	local mn = (`"`e(cmd)'"' == "nwsaom_multinet" | (`"`e(cmd)'"' == "nwsaom_bayes" & e(mnet) == 1))
	local isg = (inlist(`"`e(cmd)'"', "nwsaom", "nwsaom_bayes") & e(ngroups) < .)
	local pnames ""
	if `isg' {
		local pnames : colnames e(rates)
		local pnames : subinstr local pnames "rate_" "", all
		local pnames : subinstr local pnames "period" "", all
		tempname gm_rg gm_rp gm_gn gm_gw
		matrix `gm_rg' = e(rates_group)
		matrix `gm_rp' = e(rates_period)
		matrix `gm_gn' = e(groupn)
		matrix `gm_gw' = e(groupwaves)
		local gm_var `"`e(groupvar)'"'
		local gm_ng = e(ngroups)
		local gm_nw = e(nwaves)
	}
	if `isg' {
		_nwsaom_groupsml, check `=cond(e(has_behavior) == 1, "behavior", "")'
	}
	if !inlist(`"`e(cmd)'"', "nwsaom", "nwsaom_bayes", "nwsaom_multinet") {
		di as err "nwsaom bayes works on the model of the last nwsaom fit; run nwsaom first."
		exit 301
	}
	if `mn' {
		capture mata: __nwsaom_mn_M1.nparam()
		if _rc {
			di as err "no fitted nwsaom multinet model available - re-run nwsaom multinet before nwsaom bayes."
			exit 498
		}
		if e(twomode1) == 1 | e(twomode2) == 1 {
			di as err "{p 0 0 2}nwsaom bayes after nwsaom multinet is not implemented with a two-mode network.{p_end}"
			exit 198
		}
		if `"`e(cmd)'"' == "nwsaom_multinet" & "$NWSAOM_MNSYM" != "" {
			di as err "{p 0 0 2}nwsaom bayes after nwsaom multinet is not implemented with a non-directed network.{p_end}"
			exit 198
		}
	}
	capture mata: __nwsaom_last_M.nparam()
	if !`mn' & _rc {
		di as err "no fitted nwsaom model available - re-run nwsaom before nwsaom bayes."
		exit 498
	}
	if !`mn' & `"`e(cmd)'"' == "nwsaom" & e(fitid) < . {
		mata: st_numscalar("__nwsaom_fidok", SaomFitIdIs(st_numscalar("e(fitid)")))
		if scalar(__nwsaom_fidok) != 1 {
			scalar drop __nwsaom_fidok
			di as err "{p 0 0 2}the model of the nwsaom estimates in memory is no longer available: a later nwsaom call has replaced it (or these estimates were restored from an earlier fit). Rerun the fit; {bf:nwsaom refit} reruns it starting from these estimates.{p_end}"
			exit 498
		}
		scalar drop __nwsaom_fidok
	}
	if `mn' scalar __nwsaom_sflast = 0
	else mata: st_numscalar("__nwsaom_sflast", SaomStructLastOn())
	if e(behabs) < . {
		di as err "{p 0 0 2}nwsaom bayes is not available after a fit with behmodeltype(2) (absorbing boundaries of the behavior).{p_end}"
		exit 198
	}
	scalar __nwsaom_hist = 0
	if !`mn' mata: st_numscalar("__nwsaom_hist", SaomHasHistory())
	if scalar(__nwsaom_hist) == 1 {
		scalar drop __nwsaom_hist
		di as err "{p 0 0 2}nwsaom bayes is not available after a fit with {bf:history}.{p_end}"
		exit 198
	}
	capture scalar drop __nwsaom_hist
	local symval = 0
	if !`mn' & `"`e(symtype)'"' != "" {
		if `"`e(symtype)'"' != "forcing" {
			di as err "{p 0 0 2}nwsaom bayes for a non-directed network is available for the forcing model (the default; RSiena's modelType 2) only. RSiena's maximum likelihood does not evaluate the other types as such (its chain for the confirmation model is the chain of the forcing model, its pairwise types break down, and it refuses the double-step types), so they are not offered.{p_end}"
			exit 198
		}
		local symval = 4
	}
	if !`mn' & e(nbeh) < . {
		if e(nbeh) > 1 {
			di as err "{p 0 0 2}nwsaom bayes is not available with several co-evolving behaviors.{p_end}"
			exit 198
		}
	}
	if !`mn' & e(behevents) == 1 {
		di as err "{p 0 0 2}nwsaom bayes is not implemented for a behavior of the events of a two-mode network (the second node set); it is available for a two-mode network without a behavior.{p_end}"
		exit 198
	}
	if !`mn' & ((e(twomode) == 1 & e(has_behavior) == 1) | `"`e(ratecov)'"' != "") {
		di as err "{p 0 0 2}nwsaom bayes covers one directed one-mode network, one non-directed network of the forcing model or one two-mode network, with at most one co-evolving behavior (not for a two-mode network), without rate covariates.{p_end}"
		exit 198
	}
	if !`mn' mata: st_numscalar("__nwsaom_by_bad", any(_SaomGofExt("__nwsaom_last_fntype", J(1, 0, 0)) :!= 0) | rows(_SaomGofExt("__nwsaom_last_present", J(0, 1, 0))) > 0 | (rows(_SaomGofExt("__nwsaom_last_struct", J(0, 0, 0))) > 0 & `=(e(twomode) == 1)' == 0))
	if `mn' scalar __nwsaom_by_bad = 0
	if `mn' & `"`e(present)'`e(joinat)'`e(leaveat)'"' != "" {
		di as err "{p 0 0 2}Not possible to use Bayesian estimation with composition change.{p_end}"
		exit 198
	}
	if scalar(__nwsaom_by_bad) == 1 | `"`e(present)'`e(joinat)'`e(leaveat)'"' != "" {
		if `"`e(groupvar)'"' != "" & `"`e(present)'`e(joinat)'`e(leaveat)'"' != "" {
			di as err "{p 0 0 2}Not possible to use maximum likelihood estimation with composition change.{p_end}"
			exit 198
		}
		di as err "{p 0 0 2}nwsaom bayes is not implemented with endowment/creation effects or structural() after a fit of this kind; with present()/joinat()/leaveat() RSiena refuses it as well, because its Bayesian estimation rests on maximum likelihood estimation, which RSiena refuses with composition change.{p_end}"
		exit 198
	}
	local __nsm_mlmiss ""
	_nwsaom_mlmiss, mn(`mn') symval(`symval')
	local __nsm_sf = (scalar(__nwsaom_sflast) == 1)
	if `__nsm_sf' _nwsaom_structural mlgate, what(nwsaom bayes) mlmiss(`__nsm_mlmiss')
	if `nprewarm' < 0 | `nwarm' < 0 | `nmain' < 1 | `nrunmh' < 1 | `nsampconst' < 0 | `nsamprates' < 0 | `nmh' < 0 | `nimprovemh' < 0 | `mult' <= 0 {
		di as err "{p 0 0 2}nprewarm(), nwarm(), nimprovemh() must be >= 0 and nmain(), nrunmh(), nsampconst(), mult() positive.{p_end}"
		exit 198
	}
	local nwaves = e(nwaves)
	local nper = `nwaves' - 1
	if `isg' {
		local nper : colsof e(rates)
		local nwaves = `nper' + 1
	}
	tempname b V rt Vp
	matrix `b' = e(b)
	matrix `V' = e(V)
	local names : colnames `b'
	local K = colsof(`b')
	local coev = (e(has_behavior) == 1)
	local pnet = e(p_net)
	local nvar = 1 + `coev'
	local mb = 0
	if `mn' {
		local mb = (e(has_behavior) == 1)
		local coev = 0
		local nvar = 2 + `mb'
	}
	local NR = `nper' * `nvar'
	tempname rse
	if `mn' {
		tempname rmn rmn2
		matrix `rmn' = e(rates)
		matrix `rt' = J(1, `NR', 0)
		matrix `rse' = J(1, `NR', 0)
		if `"`e(cmd)'"' == "nwsaom_bayes" {
			matrix `rmn2' = e(rates_net2)
			forvalues pd = 1/`nper' {
				matrix `rt'[1, `pd'] = `rmn'[1, `pd']
				matrix `rt'[1, `nper' + `pd'] = `rmn2'[1, `pd']
				matrix `rse'[1, `pd'] = `rmn'[2, `pd']
				matrix `rse'[1, `nper' + `pd'] = `rmn2'[2, `pd']
			}
			if `mb' {
				tempname rmn3
				matrix `rmn3' = e(rates_beh)
				forvalues pd = 1/`nper' {
					matrix `rt'[1, 2 * `nper' + `pd'] = `rmn3'[1, `pd']
					matrix `rse'[1, 2 * `nper' + `pd'] = `rmn3'[2, `pd']
				}
			}
		}
		else forvalues pd = 1/`nper' {
			matrix `rt'[1, `pd'] = `rmn'[1, `pd']
			matrix `rt'[1, `nper' + `pd'] = `rmn'[2, `pd']
			if `mb' {
				matrix `rt'[1, 2 * `nper' + `pd'] = `rmn'[3, `pd']
				matrix `rse'[1, `pd'] = `rmn'[4, `pd']
				matrix `rse'[1, `nper' + `pd'] = `rmn'[5, `pd']
				matrix `rse'[1, 2 * `nper' + `pd'] = `rmn'[6, `pd']
			}
			else {
				matrix `rse'[1, `pd'] = `rmn'[3, `pd']
				matrix `rse'[1, `nper' + `pd'] = `rmn'[4, `pd']
			}
		}
		local pnet = .
	}
	else {
		_nwsaom_getrates `nper' `coev'
		matrix `rt' = r(rt)
		matrix `rse' = r(se)
	}
	if "`theta0'" != "" {
		if `: word count `theta0'' != `K' {
			di as err "theta0() takes one value per effect (`K')."
			exit 198
		}
		forvalues k = 1/`K' {
			matrix `b'[1, `k'] = `: word `k' of `theta0''
		}
	}
	if "`rate0'" != "" {
		if `: word count `rate0'' != `NR' {
			di as err "rate0() takes one value per period and dependent variable (`NR')."
			exit 198
		}
		forvalues pd = 1/`NR' {
			matrix `rt'[1, `pd'] = `: word `pd' of `rate0''
		}
	}
	if `seed' < 0 local seed = floor(runiform() * 1e9) + 1

	// priors as multi_siena: the effects have a flat prior unless priormeaneta()/priorsigeta() (a variance) give a normal prior; the rates have
	// a normal prior with mean the initial rate estimate and variance 1 (multi_siena's one-group value; ratepriorsd(0): flat), sampled by a
	// Metropolis step; gibbsrates draws them from the gamma full conditional instead (priorrate(shape rate), default flat)
	local pm ""
	local ps ""
	local nm : word count `priormeaneta'
	local ns : word count `priorsigeta'
	if `nm' != 0 & `nm' != 1 & `nm' != `K' {
		di as err "priormeaneta() takes one value or one value per effect (`K')."
		exit 198
	}
	if `ns' != 0 & `ns' != 1 & `ns' != `K' {
		di as err "priorsigeta() takes one value or one value per effect (`K')."
		exit 198
	}
	forvalues k = 1/`K' {
		local m = 0
		if `nm' == 1 local m : word 1 of `priormeaneta'
		else if `nm' == `K' local m : word `k' of `priormeaneta'
		local s = 0
		if `ns' == 1 local s = sqrt(`: word 1 of `priorsigeta'')
		else if `ns' == `K' local s = sqrt(`: word `k' of `priorsigeta'')
		local pm `pm' `m'
		local ps `ps' `s'
	}
	local ratemode = 0
	if "`gibbsrates'" != "" | "`priorrate'" != "" local ratemode = 1
	if "`fixrates'" != "" local ratemode = 2
	local pshape 1
	local prate 0
	if "`priorrate'" != "" {
		local pshape : word 1 of `priorrate'
		local prate : word 2 of `priorrate'
	}
	local rpm ""
	local rps ""
	local rsdl ""
	forvalues pd = 1/`NR' {
		local m = `rt'[1, `pd']
		if "`ratepriormean'" != "" local m : word `pd' of `ratepriormean'
		local rpm `rpm' `m'
		local rps `rps' `ratepriorsd'
		local sdp = `rse'[1, `pd']
		if missing(`sdp') | `sdp' <= 0 local sdp = 0.15 * `rt'[1, `pd']
		local rsdl `rsdl' `sdp'
	}
	if "`frame'" == "" local frame nwsaom_bayes_draws

	// the random-walk proposal starts at the fit's covariance matrix (the scale factor 2.38^2/K is applied by the sampler), or 0.01 * I when that is unusable
	matrix `Vp' = `V'
	local badV = 0
	forvalues i = 1/`K' {
		forvalues j = 1/`K' {
			if missing(`Vp'[`i', `j']) local badV = 1
		}
		if `Vp'[`i', `i'] <= 0 local badV = 1
	}
	if `badV' matrix `Vp' = I(`K') * 0.01
	local gs ""
	if !`mn' forvalues pd = 1/`nwaves' {
		local gs `gs'`=cond(`pd' > 1, ", ", "")'&__nwsaom_last_G`pd'
	}
	local vn ""
	forvalues k = 1/`K' {
		local vn `vn' b`k'
	}
	forvalues pd = 1/`nper' {
		local vn `vn' rate`pd'
	}
	if `coev' {
		forvalues pd = 1/`nper' {
			local vn `vn' brate`pd'
		}
	}
	if `mn' {
		forvalues pd = 1/`nper' {
			local vn `vn' net2rate`pd'
		}
	}
	if `mb' {
		forvalues pd = 1/`nper' {
			local vn `vn' brate`pd'
		}
	}
	local vn `vn' nchain loglik
	if `coev' local mbs "__nwsaom_last_Mbeh, __nwsaom_last_Behwaves, __nwsaom_beh_minval, __nwsaom_beh_maxval"
	else if `mn' local mbs ""
	else {
		capture mata: mata drop __nwsaom_by_Mb0 __nwsaom_by_Bw0
		mata: __nwsaom_by_Mb0 = SaomBehaviorModel()
		mata: __nwsaom_by_Bw0 = J(1, 0, NULL)
		local mbs "__nwsaom_by_Mb0, __nwsaom_by_Bw0, 0, 0"
	}
	if !`mn' mata: __nwsaom_by_Gs = (`gs')
	if `__nsm_sf' mata: SaomStructMLCheck(__nwsaom_by_Gs, `nper', "Bayesian estimation")
	mata: __nwsaom_by_names = tokens("`vn'")
	mata: __nwsaom_by_th = st_matrix("`b'")
	mata: __nwsaom_by_V = st_matrix("`Vp'")
	mata: __nwsaom_by_rho = st_matrix("`rt'")
	mata: __nwsaom_by_pm = strtoreal(tokens("`pm'"))
	mata: __nwsaom_by_ps = strtoreal(tokens("`ps'"))
	mata: __nwsaom_by_rpm = strtoreal(tokens("`rpm'"))
	mata: __nwsaom_by_rps = strtoreal(tokens("`rps'"))
	mata: __nwsaom_by_rsd = strtoreal(tokens("`rsdl'"))
	if `isg' mata: st_numscalar("__nwsaom_g_ok", SaomGroupsRestore())
	di as txt "{p 0 0 2}Sampling: `nprewarm' pre-warming + `nwarm' warming + `nmain' main iterations of `nrunmh' batches ...{p_end}"
	local pbmb = 0
	if `mb' mata: st_local("pbmb", strofreal(__nwsaom_mn_Mbeh.nparam()))
	if `mn' mata: st_numscalar("__nwsaom_by_n", SaomMNBayesRun(`nper', __nwsaom_by_th, __nwsaom_by_V, __nwsaom_by_rho, __nwsaom_by_pm, __nwsaom_by_ps, __nwsaom_by_rpm, __nwsaom_by_rps, `pshape', `prate', __nwsaom_by_rsd, `nprewarm', `nwarm', `nmain', `nrunmh', `nimprovemh', `nmh', `nsampconst', `nsamprates', `seed', `mult', `targetmh', `ratemode', `mhgeom', "`frame'", __nwsaom_by_names, `pbmb'))
	else {
		global NWSAOM_MLMISS "`__nsm_mlmiss'"
		global NWSAOM_MLTM "`=(e(twomode) == 1)'"
		capture noisily mata: st_numscalar("__nwsaom_by_n", SaomBayesRun(__nwsaom_by_Gs, `nper', __nwsaom_last_M, `coev', `mbs', __nwsaom_by_th, __nwsaom_by_V, __nwsaom_by_rho, __nwsaom_by_pm, __nwsaom_by_ps, __nwsaom_by_rpm, __nwsaom_by_rps, `pshape', `prate', __nwsaom_by_rsd, `nprewarm', `nwarm', `nmain', `nrunmh', `nimprovemh', `nmh', `nsampconst', `nsamprates', `seed', `mult', `targetmh', `ratemode', `mhgeom', "`frame'", __nwsaom_by_names, `symval'))
		local __rc = _rc
		global NWSAOM_MLMISS
		global NWSAOM_MLTM
		if `__nsm_sf' mata: SaomStructReset()
		if `__rc' exit `__rc'
	}
	capture mata: mata drop __nwsaom_by_Mb0 __nwsaom_by_Bw0 __nwsaom_by_Gs __nwsaom_by_names __nwsaom_by_th __nwsaom_by_V __nwsaom_by_rho __nwsaom_by_pm __nwsaom_by_ps __nwsaom_by_rpm __nwsaom_by_rps __nwsaom_by_rsd
	if `isg' mata: SaomGroupsReset()
	local ndraw = scalar(__nwsaom_by_n)
	local acc_th = scalar(__saom_bayes_acc_theta)
	local acc_dg = scalar(__saom_bayes_acc_diag)
	local acc_pe = scalar(__saom_bayes_acc_permute)
	local acc_ip = scalar(__saom_bayes_acc_insperm)
	local acc_dp = scalar(__saom_bayes_acc_delperm)
	local acc_ra = scalar(__saom_bayes_acc_rates)
	local meanR = scalar(__saom_bayes_meanR)
	local secs = scalar(__saom_bayes_secs)
	if `ndraw' < 2 {
		di as err "too few draws saved."
		exit 498
	}
	local Kp = `K' + `NR'
	mata: SaomBayesSummary("`frame'", `K', `Kp', `level')
	// label the draws
	forvalues k = 1/`K' {
		local nmk : word `k' of `names'
		frame `frame': label variable b`k' "`nmk'"
	}

	tempname mean sd Vb Q ess bb rr
	matrix `mean' = __nwsaom_bayes_mean
	matrix `sd' = __nwsaom_bayes_sd
	matrix `Q' = __nwsaom_bayes_q
	matrix `ess' = __nwsaom_bayes_ess
	matrix `Vb' = __nwsaom_bayes_V
	matrix `bb' = `mean'[1, 1..`K']
	matrix colnames `bb' = `names'
	matrix colnames `Vb' = `names'
	matrix rownames `Vb' = `names'
	tempname rrb
	matrix `rr' = `mean'[1, `K'+1..`K'+`nper'] \ `sd'[1, `K'+1..`K'+`nper']
	local rcn ""
	forvalues pd = 1/`nper' {
		local rcn `rcn' rate_period`=cond(`isg', word("`pnames'", `pd'), "`pd'")'
	}
	matrix colnames `rr' = `rcn'
	matrix rownames `rr' = mean sd
	tempname rrc
	if `coev' | `mn' {
		matrix `rrb' = `mean'[1, `K'+`nper'+1..`K'+2*`nper'] \ `sd'[1, `K'+`nper'+1..`K'+2*`nper']
		matrix colnames `rrb' = `rcn'
		matrix rownames `rrb' = mean sd
	}
	if `mb' {
		matrix `rrc' = `mean'[1, `K'+2*`nper'+1..`Kp'] \ `sd'[1, `K'+2*`nper'+1..`Kp']
		matrix colnames `rrc' = `rcn'
		matrix rownames `rrc' = mean sd
	}
	local nobs_keep = e(nodes)
	if `mn' local nobs_keep = e(N)
	local nodes_keep = `nobs_keep'
	if `mn' local nodes_keep = `nobs_keep'
	local mnflag = `mn'
	local waves_keep `"`e(waves)'"'
	local symkeep `"`e(symtype)'"'
	local tm_keep = e(twomode)
	local missnet_keep `"`e(missnet)'"'
	local missbeh_keep `"`e(missbeh)'"'
	local cent_keep = e(centered)
	ereturn post `bb' `Vb', obs(`nodes_keep')
	ereturn local cmd "nwsaom_bayes"
	ereturn local version "1.15.0"
	ereturn local title "Stochastic actor-oriented model (Bayesian: data augmentation, Metropolis-Hastings)"
	ereturn local waves `"`waves_keep'"'
	if "`symkeep'" != "" ereturn local symtype "`symkeep'"
	if `"`missnet_keep'"' != "" ereturn local missnet `"`missnet_keep'"'
	if `"`missbeh_keep'"' != "" ereturn local missbeh `"`missbeh_keep'"'
	ereturn local post_frame "`frame'"
	if `isg' {
		ereturn matrix rates_group = `gm_rg'
		ereturn matrix rates_period = `gm_rp'
		ereturn matrix groupn = `gm_gn'
		ereturn matrix groupwaves = `gm_gw'
		ereturn scalar ngroups = `gm_ng'
		ereturn local groupvar `"`gm_var'"'
	}
	ereturn local priors "effects: flat, or normal(priormeaneta, priorsigeta); rates: normal(ratepriormean, ratepriorsd), gamma(priorrate) with gibbsrates"
	ereturn scalar nodes = `nodes_keep'
	ereturn scalar nwaves = `nwaves'
	ereturn scalar has_behavior = `coev' | `mb'
	ereturn scalar p_net = `pnet'
	ereturn scalar twomode = (`tm_keep' == 1)
	ereturn scalar mnet = `mnflag'
	ereturn scalar centered = `cent_keep'
	ereturn scalar nwarm = `nwarm'
	ereturn scalar nmain = `nmain'
	ereturn scalar nprewarm = `nprewarm'
	ereturn scalar nrunmh = `nrunmh'
	ereturn scalar ndraws = `ndraw'
	ereturn scalar seed = `seed'
	ereturn scalar accept_effects = `acc_th'
	ereturn scalar accept_diag = `acc_dg'
	ereturn scalar accept_rates = `acc_ra'
	ereturn scalar accept_permute = `acc_pe'
	ereturn scalar accept_insperm = `acc_ip'
	ereturn scalar accept_delperm = `acc_dp'
	ereturn scalar scale_effects = scalar(__saom_bayes_scale_eta)
	ereturn scalar scale_rates = scalar(__saom_bayes_scale_rate)
	ereturn scalar mean_chain_length = `meanR'
	ereturn scalar seconds = `secs'
	ereturn matrix rates = `rr'
	if `coev' ereturn matrix rates_beh = `rrb'
	if `mn' ereturn matrix rates_net2 = `rrb'
	if `mb' ereturn matrix rates_beh = `rrc'
	ereturn matrix ess = `ess'
	ereturn matrix interval = `Q'

	if "`notable'" == "" {
		tempname EQ ES QQ
		matrix `EQ' = e(ess)
		matrix `QQ' = e(interval)
		di
		if "`noheader'" == "" {
			di as txt "Bayesian SAOM (data augmentation)" _col(50) "Number of actors  = " as res %8.0f e(nodes)
			di as txt "Waves: `waves_keep'" _col(50) "Saved draws       = " as res %8.0f e(ndraws)
			di as txt "Pre-warm `nprewarm', warm `nwarm', main `nmain' x `nrunmh'" _col(50) "Mean chain length = " as res %8.1f e(mean_chain_length)
			di as txt "Acceptance rates: effects " as res %5.3f `acc_th' as txt ", rates " as res %5.3f `acc_ra'
			di as txt "Chain steps accepted: diagonal " as res %5.3f `acc_dg' as txt ", permute " as res %5.3f `acc_pe'
			di as txt "                      insert-permute " as res %5.3f `acc_ip' as txt ", delete-permute " as res %5.3f `acc_dp'
		}
		di as txt "{hline 13}{c TT}{hline 63}"
		di as txt %12s "Effect" " {c |}" %11s "Mean" %11s "Std. dev." %24s "[`level'% cred. interval]" %11s "Median" %6s "ESS"
		di as txt "{hline 13}{c +}{hline 63}"
		forvalues k = 1/`Kp' {
			if `k' <= `K' local nmk : word `k' of `names'
			else if `k' <= `K' + `nper' {
				local pk = `k' - `K'
				if `isg' local pk : word `pk' of `pnames'
				local nmk "rate_period`pk'"
			}
			else if `mb' & `k' > `K' + 2 * `nper' local nmk "brate_period`=`k'-`K'-2*`nper''"
			else {
				local pk = `k' - `K' - `nper'
				if `isg' local pk : word `pk' of `pnames'
				local nmk "`=cond(`mn', "net2rate", "brate")'_period`pk'"
			}
			local nmk = abbrev("`nmk'", 12)
			di as txt %12s "`nmk'" " {c |}" as res %11.4f `mean'[1, `k'] %11.4f `sd'[1, `k'] %12.4f `QQ'[1, `k'] %12.4f `QQ'[3, `k'] %11.4f `QQ'[2, `k'] %6.0f `EQ'[1, `k']
		}
		di as txt "{hline 13}{c BT}{hline 63}"
		di as txt "Draws (one per main iteration) are in frame {bf:`frame'}:"
		di as txt "{p 2 2 2}b1..b`K' (effects), " cond(`nper' > 1, "rate1..rate`nper'", "rate1") cond(`coev', cond(`nper' > 1, ", brate1..brate`nper'", ", brate1"), "") cond(`mn', cond(`nper' > 1, ", net2rate1..net2rate`nper'", ", net2rate1"), "") cond(`mb', cond(`nper' > 1, ", brate1..brate`nper'", ", brate1"), "") ", nchain, loglik.{p_end}"
		di as txt "{p 0 0 2}Priors: effects flat unless priorsigeta() (with priormeaneta()) is given; rates normal with ratepriormean() and ratepriorsd() (ratepriorsd(0): flat), or gamma with gibbsrates/priorrate().{p_end}"
	}
	mata: st_numscalar("__nwsaom_by_dummy", 0)
	capture scalar drop __nwsaom_by_dummy __nwsaom_by_bad __nwsaom_by_n
end
