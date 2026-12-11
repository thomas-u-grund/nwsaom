*! version 1.14.0  11dec2026 _nwsaom_bayesh: hierarchical Bayesian analysis of several groups after nwsaom, groups() (the model of multiSiena's multi_siena)
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
/*
	nwsaom bayes, hierarchical [random(effects)] -- called by nwsaom_bayes. Every group has its own basic rates and its own values of the effects named in
	random(); these vary between the groups as draws from a normal distribution with mean mu and covariance matrix Sigma (inverse Wishart prior); the other
	effects are the same in all groups. The sampler is BAYESHRUN of the plugin (native/saom_bayesh.c), the Mata wrapper SaomBayesHRun() in unw_saom.do.
*/
capture program drop _nwsaom_bayesh
program _nwsaom_bayesh, eclass
	version 14
	_nwsaom_libcheck
	syntax [, HIERarchical RANDOM(string) NPREWARM(integer 50) NWARM(integer 50) NMAIN(integer 250) NRUNMH(integer 20) NIMPROVEMH(integer 100) MHGEOM(real 0) MULT(real 5) TARGETMH(real 0.25) ///
		NMH(integer 0) NSAMPVARYING(integer 1) NSAMPCONST(integer 1) THETA0(numlist) RATE0(numlist >0) SEED(integer -1) PRIORMEANETA(numlist) PRIORSIGETA(numlist >0) ///
		PRIORMU(numlist) PRIORSIGMA(real 1) PRIORDF(real -1) PRIORKAPPA(real 0) REDUCTIONFACTOR(real 0.5) FRAME(name) LEVEL(cilevel) NOTABLE NOHEADER]

	if !inlist(`"`e(cmd)'"', "nwsaom", "nwsaom_bayes") | e(ngroups) >= . {
		di as err "{p 0 0 2}the hierarchical analysis of several groups needs a fit with {bf:groups()} as the last estimates.{p_end}"
		exit 301
	}
	if e(has_behavior) == 1 {
		di as err "{p 0 0 2}the hierarchical analysis of several groups is implemented for networks without a co-evolving behavior; it is not implemented with a behavior.{p_end}"
		exit 198
	}
	if `"`e(cmd)'"' == "nwsaom_bayes" & `"`e(hier)'"' == "1" {
		di as err "{p 0 0 2}run the fit with groups() again before another hierarchical analysis.{p_end}"
		exit 301
	}
	_nwsaom_groupsml, check
	capture mata: __nwsaom_last_M.nparam()
	if _rc {
		di as err "no fitted nwsaom model available - re-run nwsaom before nwsaom bayes."
		exit 498
	}
	if `"`e(cmd)'"' == "nwsaom" & e(fitid) < . {
		mata: st_numscalar("__nwsaom_fidok", SaomFitIdIs(st_numscalar("e(fitid)")))
		if scalar(__nwsaom_fidok) != 1 {
			scalar drop __nwsaom_fidok
			di as err "{p 0 0 2}the model of the nwsaom estimates in memory is no longer available: a later nwsaom call has replaced it. Rerun the fit.{p_end}"
			exit 498
		}
		scalar drop __nwsaom_fidok
	}
	mata: st_numscalar("__nwsaom_sflast", SaomStructLastOn())
	local symval = 0
	if scalar(__nwsaom_sflast) == 1 | e(twomode) == 1 | `"`e(ratecov)'"' != "" | `"`e(symtype)'"' != "" | `"`e(missnet)'`e(missbeh)'`e(present)'`e(joinat)'`e(leaveat)'"' != "" {
		di as err "{p 0 0 2}the hierarchical analysis of several groups is implemented for directed one-mode networks without missing data, rate covariates or structural zeros and ones; it is not implemented with composition change, which RSiena refuses for maximum likelihood estimation.{p_end}"
		exit 198
	}
	mata: st_numscalar("__nwsaom_by_bad", any(_SaomGofExt("__nwsaom_last_fntype", J(1, 0, 0)) :!= 0) | rows(_SaomGofExt("__nwsaom_last_present", J(0, 1, 0))) > 0 | rows(_SaomGofExt("__nwsaom_last_struct", J(0, 0, 0))) > 0)
	if scalar(__nwsaom_by_bad) == 1 {
		di as err "{p 0 0 2}the hierarchical analysis does not cover endowment/creation effects.{p_end}"
		exit 198
	}
	if `nprewarm' < 0 | `nwarm' < 0 | `nmain' < 1 | `nrunmh' < 1 | `nsampvarying' < 1 | `nsampconst' < 0 | `nmh' < 0 | `nimprovemh' < 0 | `mult' <= 0 | `reductionfactor' < 0 | `priorsigma' <= 0 | `priorkappa' < 0 {
		di as err "{p 0 0 2}nprewarm(), nwarm(), nimprovemh() must be >= 0, nmain(), nrunmh(), nsampvarying(), mult(), priorsigma() positive.{p_end}"
		exit 198
	}
	tempname b V gw rt rse
	matrix `b' = e(b)
	matrix `V' = e(V)
	matrix `gw' = e(groupwaves)
	local names : colnames `b'
	local K = colsof(`b')
	local G = e(ngroups)
	local P : colsof e(rates)
	local Pg = `gw'[1, 1] - 1
	forvalues g = 1/`G' {
		if `gw'[1, `g'] - 1 != `Pg' {
			di as err "{p 0 0 2}the hierarchical analysis needs the same number of waves in every group (as RSiena's sienaBayes).{p_end}"
			exit 198
		}
	}
	// the randomly varying effects
	local rnd ""
	local pos ""
	local Ke = 0
	local Kr = 0
	local rlist `"`random'"'
	foreach r of local rlist {
		local ok = 0
		foreach nm of local names {
			if "`nm'" == "`r'" local ok = 1
		}
		if !`ok' {
			di as err "{p 0 0 2}random(): `r' is not an effect of the model; the effects are: `names'.{p_end}"
			exit 198
		}
	}
	local effidxr ""
	local effidxe ""
	local k 0
	foreach nm of local names {
		local ++k
		local isr = 0
		foreach r of local rlist {
			if "`nm'" == "`r'" local isr = 1
		}
		if `isr' {
			local rnd `rnd' 1
			local pos `pos' `Kr'
			local ++Kr
			local effidxr `effidxr' `k'
		}
		else {
			local rnd `rnd' 0
			local pos `pos' `Ke'
			local ++Ke
			local effidxe `effidxe' `k'
		}
	}
	local p1 = `Pg' + `Kr'
	if `p1' > 40 | `G' > 60 | `P' > 64 {
		di as err "{p 0 0 2}too many groups, periods or randomly varying effects.{p_end}"
		exit 198
	}
	if `G' < 3 & `Kr' > 0 {
		di as txt "{p 0 0 2}(warning: with `G' groups the between-group covariance matrix is hardly determined by the data; the prior decides.){p_end}"
	}
	// the rates of the periods (virtual period order = group by group)
	_nwsaom_getrates `P' 0
	matrix `rt' = r(rt)
	matrix `rse' = r(se)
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
		if `: word count `rate0'' != `P' {
			di as err "rate0() takes one value per period (`P')."
			exit 198
		}
		forvalues pd = 1/`P' {
			matrix `rt'[1, `pd'] = `: word `pd' of `rate0''
		}
	}
	if `seed' < 0 local seed = floor(runiform() * 1e9) + 1
	// priors: eta flat or normal; rates and random effects: mu flat (kappa 0), Sigma inverse Wishart (df, df * priorSigma) with the rate block from the data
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
	local pem ""
	local pes ""
	foreach k of local effidxe {
		local m = 0
		if `nm' == 1 local m : word 1 of `priormeaneta'
		else if `nm' == `K' local m : word `k' of `priormeaneta'
		local s = 0
		if `ns' == 1 local s = sqrt(`: word 1 of `priorsigeta'')
		else if `ns' == `K' local s = sqrt(`: word `k' of `priorsigeta'')
		local pem `pem' `m'
		local pes `pes' `s'
	}
	local pdf = `priordf'
	if `pdf' <= 0 local pdf = `p1' + 2
	if `pdf' + `G' <= `p1' local pdf = `p1' - `G' + 2
	if "`frame'" == "" local frame nwsaom_bayes_draws
	tempname Rg PS PM PC PE
	matrix `Rg' = J(`G', `Pg', 0)
	forvalues g = 1/`G' {
		forvalues q = 1/`Pg' {
			matrix `Rg'[`g', `q'] = `rt'[1, (`g' - 1) * `Pg' + `q']
		}
	}
	matrix `PS' = J(`p1', `p1', 0)
	matrix `PM' = J(1, `p1', 0)
	matrix `PC' = J(`p1', `p1', 0)
	matrix `PE' = J(max(`Ke', 1), max(`Ke', 1), 0)
	if "`priormu'" != "" {
		if `: word count `priormu'' != `p1' {
			di as err "priormu() takes `p1' values: the mean basic rate of each period of a group, then the mean of the randomly varying effects."
			exit 198
		}
		forvalues i = 1/`p1' {
			matrix `PM'[1, `i'] = `: word `i' of `priormu''
		}
	}
	else forvalues q = 1/`Pg' {
		mata: st_numscalar("__nwsaom_g_m", mean(st_matrix("`Rg'")[., `q']))
		matrix `PM'[1, `q'] = scalar(__nwsaom_g_m)
	}
	// the rate block of the prior covariance matrix of the groups: reductionfactor() * the covariance matrix of the rates over the groups, + 0.01 on the diagonal
	mata: st_matrix("`PS'", SaomBayesHPriorSigma(st_matrix("`Rg'"), `Kr', `priorsigma', `reductionfactor'))
	// the starting proposal covariance matrices: the rate standard errors and, for the random effects, G times their variances in the joint fit; the scale factors are then tuned
	forvalues q = 1/`Pg' {
		local s2 = 0
		forvalues g = 1/`G' {
			local sd = `rse'[1, (`g' - 1) * `Pg' + `q']
			if missing(`sd') | `sd' <= 0 local sd = 0.2 * `rt'[1, (`g' - 1) * `Pg' + `q']
			local s2 = `s2' + `sd'^2 / `G'
		}
		matrix `PC'[`q', `q'] = `G' * `s2'
	}
	local i = 0
	foreach k of local effidxr {
		local ++i
		local j = 0
		foreach l of local effidxr {
			local ++j
			local v = `V'[`k', `l']
			if missing(`v') local v = cond(`i' == `j', 0.01, 0)
			matrix `PC'[`Pg' + `i', `Pg' + `j'] = `G' * `v'
		}
		if `PC'[`Pg' + `i', `Pg' + `i'] <= 0 matrix `PC'[`Pg' + `i', `Pg' + `i'] = 0.1
	}
	local i = 0
	foreach k of local effidxe {
		local ++i
		local j = 0
		foreach l of local effidxe {
			local ++j
			local v = `V'[`k', `l']
			if missing(`v') local v = cond(`i' == `j', 0.01, 0)
			matrix `PE'[`i', `j'] = `v'
		}
		if `PE'[`i', `i'] <= 0 matrix `PE'[`i', `i'] = 0.01
	}
	// the names of the draws
	local vn ""
	foreach k of local effidxe {
		local vn `vn' eta_`k'
	}
	forvalues q = 1/`Pg' {
		local vn `vn' mu_rate`q'
	}
	foreach k of local effidxr {
		local vn `vn' mu_`k'
	}
	forvalues i = 1/`p1' {
		forvalues j = 1/`i' {
			local vn `vn' sigma_`i'_`j'
		}
	}
	forvalues g = 1/`G' {
		forvalues i = 1/`p1' {
			local vn `vn' v`g'_`i'
		}
	}
	local vn `vn' nchain loglik
	local gs ""
	local nwaves = `P' + 1
	forvalues pd = 1/`nwaves' {
		local gs `gs'`=cond(`pd' > 1, ", ", "")'&__nwsaom_last_G`pd'
	}
	mata: __nwsaom_by_Gs = (`gs')
	mata: __nwsaom_by_names = tokens("`vn'")
	mata: __nwsaom_by_rnd = strtoreal(tokens("`rnd'"))
	mata: __nwsaom_by_pos = strtoreal(tokens("`pos'"))
	mata: __nwsaom_by_pem = strtoreal(tokens("`pem'"))
	mata: __nwsaom_by_pes = strtoreal(tokens("`pes'"))
	di as txt "{p 0 0 2}Hierarchical analysis of `G' groups: `nprewarm' pre-warming + `nwarm' warming + `nmain' main iterations of `nrunmh' batches ...{p_end}"
	mata: st_numscalar("__nwsaom_g_ok", SaomGroupsRestore())
	mata: st_numscalar("__nwsaom_by_n", SaomBayesHRun(__nwsaom_by_Gs, `P', __nwsaom_last_M, __nwsaom_by_rnd, __nwsaom_by_pos, st_matrix("`b'"), st_matrix("`rt'"), __nwsaom_by_pem, __nwsaom_by_pes, st_matrix("`PM'"), st_matrix("`PS'"), `pdf', `priorkappa', st_matrix("`PC'"), st_matrix("`PE'"), `G', `Pg', `nprewarm', `nwarm', `nmain', `nrunmh', `nimprovemh', `nmh', `nsampvarying', `nsampconst', `seed', `mult', `targetmh', `mhgeom', "`frame'", __nwsaom_by_names))
	mata: SaomGroupsReset()
	capture mata: mata drop __nwsaom_by_Gs __nwsaom_by_names __nwsaom_by_rnd __nwsaom_by_pos __nwsaom_by_pem __nwsaom_by_pes
	local ndraw = scalar(__nwsaom_by_n)
	if `ndraw' < 2 {
		di as err "too few draws saved."
		exit 498
	}
	local acc_g = scalar(__saom_bayes_acc_groups)
	local acc_e = scalar(__saom_bayes_acc_theta)
	local acc_dg = scalar(__saom_bayes_acc_diag)
	local acc_pe = scalar(__saom_bayes_acc_permute)
	local acc_ip = scalar(__saom_bayes_acc_insperm)
	local acc_dp = scalar(__saom_bayes_acc_delperm)
	local meanR = scalar(__saom_bayes_meanR)
	local secs = scalar(__saom_bayes_secs)
	// summary variables: the standard deviations of the random effects
	local sumv ""
	local rowl ""
	foreach k of local effidxe {
		local sumv `sumv' eta_`k'
		local rowl `rowl' `: word `k' of `names''
	}
	local iq = 0
	foreach k of local effidxr {
		local ++iq
		local sumv `sumv' mu_`k'
		local rowl `rowl' `: word `k' of `names''
	}
	// order the effects as in e(b): the mean of the constant effects, the population mean of the random effects
	local ord ""
	local sumord ""
	forvalues k = 1/`K' {
		local isr : word `k' of `rnd'
		if `isr' local sumord `sumord' mu_`k'
		else local sumord `sumord' eta_`k'
	}
	forvalues q = 1/`Pg' {
		local sumord `sumord' mu_rate`q'
	}
	local iq = 0
	foreach k of local effidxr {
		local ++iq
		frame `frame': quietly gen double sd_`k' = sqrt(sigma_`=`Pg' + `iq''_`=`Pg' + `iq'')
		local sumord `sumord' sd_`k'
	}
	forvalues q = 1/`Pg' {
		frame `frame': quietly gen double sd_rate`q' = sqrt(sigma_`q'_`q')
		local sumord `sumord' sd_rate`q'
	}
	local Kp : word count `sumord'
	mata: SaomBayesSummary("`frame'", `K', `Kp', `level', tokens("`sumord'"))
	tempname mean sd Vb Q ess bb sg sgs gm gmv rr
	matrix `mean' = __nwsaom_bayes_mean
	matrix `sd' = __nwsaom_bayes_sd
	matrix `Q' = __nwsaom_bayes_q
	matrix `ess' = __nwsaom_bayes_ess
	matrix `Vb' = __nwsaom_bayes_V
	matrix `bb' = `mean'[1, 1..`K']
	matrix colnames `bb' = `names'
	matrix colnames `Vb' = `names'
	matrix rownames `Vb' = `names'
	// the posterior mean of Sigma and of the group parameters
	local sigl ""
	forvalues q = 1/`Pg' {
		local sigl `sigl' rate`q'
	}
	foreach k of local effidxr {
		local sigl `sigl' `: word `k' of `names''
	}
	matrix `sg' = J(`p1', `p1', 0)
	forvalues i = 1/`p1' {
		forvalues j = 1/`i' {
			quietly frame `frame': summarize sigma_`i'_`j', meanonly
			matrix `sg'[`i', `j'] = r(mean)
			matrix `sg'[`j', `i'] = r(mean)
		}
	}
	matrix colnames `sg' = `sigl'
	matrix rownames `sg' = `sigl'
	matrix `gm' = J(`G', `p1', 0)
	forvalues g = 1/`G' {
		forvalues i = 1/`p1' {
			quietly frame `frame': summarize v`g'_`i', meanonly
			matrix `gm'[`g', `i'] = r(mean)
		}
	}
	matrix colnames `gm' = `sigl'
	tempname rrm
	matrix `rrm' = J(2, `Pg', 0)
	forvalues q = 1/`Pg' {
		local c = `K' + `q'
		matrix `rrm'[1, `q'] = `mean'[1, `c']
		matrix `rrm'[2, `q'] = `sd'[1, `c']
	}
	local rcn ""
	forvalues q = 1/`Pg' {
		local rcn `rcn' rate`q'
	}
	matrix colnames `rrm' = `rcn'
	matrix rownames `rrm' = mean sd
	tempname sdr
	matrix `sdr' = J(2, max(`Kr', 1), .)
	local iq = 0
	local cn ""
	foreach k of local effidxr {
		local ++iq
		local c = `K' + `Pg' + `iq'
		matrix `sdr'[1, `iq'] = `mean'[1, `c']
		matrix `sdr'[2, `iq'] = `sd'[1, `c']
		local cn `cn' `: word `k' of `names''
	}
	if `Kr' > 0 {
		matrix colnames `sdr' = `cn'
		matrix rownames `sdr' = mean sd
	}
	local nodes_keep = e(nodes)
	local waves_keep `"`e(waves)'"'
	local gvar `"`e(groupvar)'"'
	tempname gn gwk
	matrix `gn' = e(groupn)
	matrix `gwk' = e(groupwaves)
	local cent_keep = e(centered)
	ereturn post `bb' `Vb', obs(`nodes_keep')
	ereturn local cmd "nwsaom_bayes"
	ereturn local version "1.14.0"
	ereturn local title "Hierarchical Bayesian SAOM of several groups (data augmentation, Metropolis-Hastings)"
	ereturn local waves `"`waves_keep'"'
	ereturn local post_frame "`frame'"
	ereturn local hier "1"
	ereturn local groupvar `"`gvar'"'
	ereturn local randomeffects `"`rlist'"'
	ereturn scalar nodes = `nodes_keep'
	ereturn scalar nwaves = `P' + 1
	ereturn scalar has_behavior = 0
	ereturn scalar twomode = 0
	ereturn scalar centered = `cent_keep'
	ereturn scalar ngroups = `G'
	ereturn scalar periods_group = `Pg'
	ereturn scalar nwarm = `nwarm'
	ereturn scalar nmain = `nmain'
	ereturn scalar nprewarm = `nprewarm'
	ereturn scalar nrunmh = `nrunmh'
	ereturn scalar ndraws = `ndraw'
	ereturn scalar seed = `seed'
	ereturn scalar accept_groups = `acc_g'
	ereturn scalar accept_effects = `acc_e'
	ereturn scalar accept_diag = `acc_dg'
	ereturn scalar accept_permute = `acc_pe'
	ereturn scalar accept_insperm = `acc_ip'
	ereturn scalar accept_delperm = `acc_dp'
	ereturn scalar mean_chain_length = `meanR'
	ereturn scalar seconds = `secs'
	ereturn scalar prior_df = `pdf'
	ereturn scalar prior_kappa = `priorkappa'
	ereturn matrix groupn = `gn'
	ereturn matrix groupwaves = `gwk'
	ereturn matrix sigma = `sg'
	ereturn matrix group_means = `gm'
	ereturn matrix rates = `rrm'
	if `Kr' > 0 ereturn matrix sd_random = `sdr'
	ereturn matrix ess = `ess'
	ereturn matrix interval = `Q'

	if "`notable'" == "" {
		tempname EQ QQ
		matrix `EQ' = e(ess)
		matrix `QQ' = e(interval)
		local mean2 = 1
		di
		if "`noheader'" == "" {
			di as txt "Hierarchical Bayesian SAOM, `G' groups" _col(50) "Number of actors  = " as res %8.0f e(nodes)
			di as txt "Random effects: " as res cond("`rlist'" == "", "(none; the rates vary)", "`rlist'") _col(50) as txt "Saved draws       = " as res %8.0f e(ndraws)
			di as txt "Pre-warm `nprewarm', warm `nwarm', main `nmain' x `nrunmh'" _col(50) "Mean chain length = " as res %8.1f e(mean_chain_length)
			di as txt "Acceptance rates: groups " as res %5.3f `acc_g' as txt ", constant effects " as res %5.3f `acc_e'
			di as txt "Chain steps accepted: diagonal " as res %5.3f `acc_dg' as txt ", permute " as res %5.3f `acc_pe'
			di as txt "                      insert-permute " as res %5.3f `acc_ip' as txt ", delete-permute " as res %5.3f `acc_dp'
		}
		di as txt "{hline 13}{c TT}{hline 63}"
		di as txt %12s "Parameter" " {c |}" %11s "Mean" %11s "Std. dev." %24s "[`level'% cred. interval]" %11s "Median" %6s "ESS"
		di as txt "{hline 13}{c +}{hline 63}"
		forvalues c = 1/`Kp' {
			if `c' <= `K' {
				local k = `c'
				local isr : word `k' of `rnd'
				local nmk : word `k' of `names'
				if `isr' {
					local nmk "mu:`nmk'"
				}
			}
			else if `c' <= `K' + `Pg' {
				local nmk "mu:rate`=`c' - `K''"
			}
			else if `c' <= `K' + `Pg' + `Kr' {
				local nmk "sd:`: word `=`c' - `K' - `Pg'' of `cn''"
			}
			else {
				local nmk "sd:rate`=`c' - `K' - `Pg' - `Kr''"
			}
			local nmk = abbrev("`nmk'", 12)
			di as txt %12s "`nmk'" " {c |}" as res %11.4f `mean'[1, `c'] %11.4f `sd'[1, `c'] %12.4f `QQ'[1, `c'] %12.4f `QQ'[3, `c'] %11.4f `QQ'[2, `c'] %6.0f `EQ'[1, `c']
		}
		di as txt "{hline 13}{c BT}{hline 63}"
		di as txt "{p 0 0 2}mu: mean over the groups of a randomly varying effect (the posterior mean of the effect of a typical group) or of the basic rate of period q of a group; sd: between-group standard deviation (the square root of a diagonal element of Sigma). Effects not in random() are the same in all groups.{p_end}"
		di as txt "Draws (one per main iteration) are in frame {bf:`frame'}: eta_#, mu_#, mu_rate#, sigma_#_#, v<group>_#, nchain, loglik."
	}
	capture scalar drop __nwsaom_by_n __nwsaom_by_bad __nwsaom_sflast __nwsaom_g_ok __nwsaom_g_m
end
