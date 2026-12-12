*! version 1.15.0  12dec2026 nwcommands: maximum likelihood estimation of a SAOM (Robbins-Monro on the score of the augmented data) after nwsaom
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
/*
	nwsaom_ml -- called by nwsaom with the option ml, after the method of moments fit (whose estimates are the starting values).
	The estimates, standard errors and rates replace those of the fit in e(); everything else of the fit (so that estat works) is kept.
	The algorithm is in the plugin (MLRUN, native/saom_ml.c); the Mata wrapper is SaomMLRun() in unw_saom.do.
*/
capture program drop nwsaom_ml
program nwsaom_ml, eclass
	version 14
	_nwsaom_libcheck
	syntax [, N1(integer 50) NSUB(integer 4) NSTART2(integer 100) N3(integer 1000) MULT(real 5) NMH(integer 0) GAIN(real 0.2) MHGEOM(real 0) SEED(integer -1) THETA0(numlist) RATE0(numlist >0) NOTABLE *]
	// display options of the coefficient table (ci, level(), noci, nopvalues, cformat(), ...)
	local tabopts `"`options'"'
	_nwsaom_tabopts __chk check, `tabopts'
	if !inlist(`"`e(cmd)'"', "nwsaom", "nwsaom_multinet") {
		di as err "nwsaom ml works on the model of the last nwsaom fit."
		exit 301
	}
	local mn = (`"`e(cmd)'"' == "nwsaom_multinet")
	if `mn' {
		capture mata: __nwsaom_mn_M1.nparam()
		if _rc {
			di as err "no fitted nwsaom multinet model available."
			exit 498
		}
		if e(twomode1) == 1 | e(twomode2) == 1 {
			di as err "{p 0 0 2}maximum likelihood estimation after nwsaom multinet is not implemented with a two-mode network.{p_end}"
			exit 198
		}
		if "$NWSAOM_MNSYM" != "" {
			di as err "{p 0 0 2}maximum likelihood estimation after nwsaom multinet is not implemented with a non-directed network.{p_end}"
			exit 198
		}
	}
	capture mata: __nwsaom_last_M.nparam()
	if !`mn' & _rc {
		di as err "no fitted nwsaom model available."
		exit 498
	}
	if `mn' scalar __nwsaom_sflast = 0
	else mata: st_numscalar("__nwsaom_sflast", SaomStructLastOn())
	scalar __nwsaom_hist = 0
	if !`mn' mata: st_numscalar("__nwsaom_hist", SaomHasHistory())
	if scalar(__nwsaom_hist) == 1 {
		scalar drop __nwsaom_hist
		di as err "{p 0 0 2}maximum likelihood estimation is not available after a fit with {bf:history}.{p_end}"
		exit 198
	}
	capture scalar drop __nwsaom_hist
	local symval = 0
	if !`mn' & `"`e(symtype)'"' != "" {
		if `"`e(symtype)'"' != "forcing" {
			di as err "{p 0 0 2}maximum likelihood estimation of a non-directed network is available for the forcing model (the default; RSiena's modelType 2) only. RSiena's maximum likelihood does not evaluate the other types as such (its chain for the confirmation model is the chain of the forcing model, its pairwise types break down, and it refuses the double-step types), so they are not offered.{p_end}"
			exit 198
		}
		local symval = 4
	}
	if !`mn' & e(nbeh) < . {
		if e(nbeh) > 1 {
			di as err "{p 0 0 2}maximum likelihood estimation is not available with several co-evolving behaviors.{p_end}"
			exit 198
		}
	}
	if !`mn' & e(behevents) == 1 {
		di as err "{p 0 0 2}maximum likelihood estimation is not implemented for a behavior of the events of a two-mode network (the second node set); it is available for a two-mode network without a behavior.{p_end}"
		exit 198
	}
	if !`mn' & ((e(twomode) == 1 & e(has_behavior) == 1) | `"`e(ratecov)'"' != "") {
		di as err "{p 0 0 2}maximum likelihood estimation covers one directed one-mode network, one non-directed network of the forcing model or one two-mode network, with at most one co-evolving behavior (not for a two-mode network), without rate covariates.{p_end}"
		exit 198
	}
	if !`mn' mata: st_numscalar("__nwsaom_ml_bad", any(_SaomGofExt("__nwsaom_last_fntype", J(1, 0, 0)) :!= 0) | rows(_SaomGofExt("__nwsaom_last_present", J(0, 1, 0))) > 0 | (rows(_SaomGofExt("__nwsaom_last_struct", J(0, 0, 0))) > 0 & `=(e(twomode) == 1)' == 0))
	if `mn' scalar __nwsaom_ml_bad = 0
	if `mn' & `"`e(present)'`e(joinat)'`e(leaveat)'"' != "" {
		di as err "{p 0 0 2}Not possible to use maximum likelihood estimation with composition change.{p_end}"
		exit 198
	}
	if scalar(__nwsaom_ml_bad) == 1 | `"`e(present)'`e(joinat)'`e(leaveat)'"' != "" {
		if `"`e(groupvar)'"' != "" & `"`e(present)'`e(joinat)'`e(leaveat)'"' != "" {
			di as err "{p 0 0 2}Not possible to use maximum likelihood estimation with composition change.{p_end}"
			exit 198
		}
		di as err "{p 0 0 2}maximum likelihood estimation is not implemented with endowment/creation effects or structural() after a fit of this kind; with present()/joinat()/leaveat() RSiena itself refuses it (siena07 stops with: Not possible to use maximum likelihood estimation with composition change).{p_end}"
		exit 198
	}
	local __nsm_mlmiss ""
	_nwsaom_mlmiss, mn(`mn') symval(`symval')
	local __nsm_sf = (scalar(__nwsaom_sflast) == 1)
	if `__nsm_sf' _nwsaom_structural mlgate, what(maximum likelihood estimation) mlmiss(`__nsm_mlmiss')
	local nwaves = e(nwaves)
	local nper = `nwaves' - 1
	// joint estimation of several groups: the chain of virtual waves of the fit, one period per period of every group (see the groups chapter of the manual)
	local isg = (!`mn' & `"`e(groupvar)'"' != "")
	if `isg' {
		_nwsaom_groupsml, check `=cond(e(has_behavior) == 1, "behavior", "")'
		local nper : colsof e(rates)
		local nwaves = `nper' + 1
	}
	local coev = (e(has_behavior) == 1)
	local mb = (`mn' & e(has_behavior) == 1)
	if `mn' local coev = 0
	local nvar = 1 + `coev' + `mn' + `mb'
	local NR = `nper' * `nvar'
	tempname b rt out bb VV rr rrb
	matrix `b' = e(b)
	local names : colnames `b'
	local K = colsof(`b')
	if `mn' {
		tempname rmn
		matrix `rmn' = e(rates)
		matrix `rt' = J(1, `NR', 0)
		forvalues pd = 1/`nper' {
			matrix `rt'[1, `pd'] = `rmn'[1, `pd']
			matrix `rt'[1, `nper' + `pd'] = `rmn'[2, `pd']
			if `mb' matrix `rt'[1, 2 * `nper' + `pd'] = `rmn'[3, `pd']
		}
	}
	else {
		_nwsaom_getrates `nper' `coev'
		matrix `rt' = r(rt)
	}
	if "`theta0'" != "" {
		forvalues k = 1/`K' {
			matrix `b'[1, `k'] = `: word `k' of `theta0''
		}
	}
	if "`rate0'" != "" {
		forvalues pd = 1/`NR' {
			matrix `rt'[1, `pd'] = `: word `pd' of `rate0''
		}
	}
	local pbmb = 0
	if `mb' mata: st_local("pbmb", strofreal(__nwsaom_mn_Mbeh.nparam()))
	if `seed' < 0 local seed = floor(runiform() * 1e9) + 1
	local gs ""
	if !`mn' forvalues pd = 1/`nwaves' {
		local gs `gs'`=cond(`pd' > 1, ", ", "")'&__nwsaom_last_G`pd'
	}
	if `coev' local mbs "__nwsaom_last_Mbeh, __nwsaom_last_Behwaves, __nwsaom_beh_minval, __nwsaom_beh_maxval"
	else {
		capture mata: mata drop __nwsaom_ml_Mb0 __nwsaom_ml_Bw0
		mata: __nwsaom_ml_Mb0 = SaomBehaviorModel()
		mata: __nwsaom_ml_Bw0 = J(1, 0, NULL)
		local mbs "__nwsaom_ml_Mb0, __nwsaom_ml_Bw0, 0, 0"
	}
	if !`mn' mata: __nwsaom_ml_Gs = (`gs')
	if `__nsm_sf' mata: SaomStructMLCheck(__nwsaom_ml_Gs, `nper', "maximum likelihood estimation")
	di as txt "{p 0 0 2}Maximum likelihood (iterations: phase 1 `n1', phase 2 `nsub' x `nstart2', phase 3 `n3') ...{p_end}"
	if `isg' mata: st_numscalar("__nwsaom_g_ok", SaomGroupsRestore())
	if `mn' mata: st_matrix("`out'", SaomMNMLRun(`nper', st_matrix("`b'"), st_matrix("`rt'"), `n1', `nsub', `nstart2', `n3', `nmh', `seed', `mult', `gain', `mhgeom', `pbmb'))
	else {
		global NWSAOM_MLMISS "`__nsm_mlmiss'"
		global NWSAOM_MLTM "`=(e(twomode) == 1)'"
		capture noisily mata: st_matrix("`out'", SaomMLRun(__nwsaom_ml_Gs, `nper', __nwsaom_last_M, `coev', `mbs', st_matrix("`b'"), st_matrix("`rt'"), `n1', `nsub', `nstart2', `n3', `nmh', `seed', `mult', `gain', `mhgeom', `symval'))
		local __rc = _rc
		global NWSAOM_MLMISS
		global NWSAOM_MLTM
		if `__nsm_sf' mata: SaomStructReset()
		if `__rc' exit `__rc'
	}
	capture mata: mata drop __nwsaom_ml_Gs __nwsaom_ml_Mb0 __nwsaom_ml_Bw0
	if `isg' mata: SaomGroupsReset()
	local KP = `K' + `NR'
	local ok = scalar(__saom_ml_okinfo)
	matrix `bb' = J(1, `K', 0)
	matrix `VV' = J(`K', `K', 0)
	matrix `rr' = J(3, `NR', 0)
	forvalues k = 1/`K' {
		matrix `bb'[1, `k'] = `out'[`k', 1]
		forvalues l = 1/`K' {
			matrix `VV'[`k', `l'] = cond(missing(`out'[`k', 2 + `l']), 0, `out'[`k', 2 + `l'])
		}
	}
	forvalues p = 1/`NR' {
		matrix `rr'[1, `p'] = `out'[`K' + `p', 1]
		matrix `rr'[2, `p'] = sqrt(`out'[`K' + `p', 2 + `K' + `p'])
		matrix `rr'[3, `p'] = `out'[`K' + `p', 2]
	}
	matrix colnames `bb' = `names'
	matrix colnames `VV' = `names'
	matrix rownames `VV' = `names'
	local rcn ""
	local rcnb ""
	forvalues p = 1/`nper' {
		local rcn `rcn' period`p'
		local rcnb `rcnb' period`p'
	}
	if `isg' {
		local rcn : colnames e(rates)
		local rcnb `rcn'
	}
	matrix rownames `rr' = rate se tconv
	tempname tc sc
	matrix `tc' = `out'[1..`KP', 2]'
	matrix `sc' = `out'[1..`KP', 3 + `KP']'
	local tmax = 0
	forvalues k = 1/`KP' {
		if abs(`tc'[1, `k']) > `tmax' local tmax = abs(`tc'[1, `k'])
	}
	ereturn repost b = `bb' V = `VV'
	ereturn local title "Stochastic actor-oriented model (Maximum likelihood)"
	ereturn local estimator "ml"
	ereturn scalar tconv_max_ml = `tmax'
	ereturn scalar ml_cov_ok = `ok'
	ereturn scalar ml_seconds = scalar(__saom_ml_secs)
	ereturn matrix ml_score = `sc'
	tempname r2 r3
	matrix `r2' = `rr'[1..3, 1..`nper']
	matrix colnames `r2' = `rcn'
	ereturn matrix rates_ml = `r2'
	matrix `r2' = e(rates_ml)
	matrix `r3' = `r2'[1..2, 1..`nper']
	matrix rownames `r3' = rate se
	if `mn' {
		// the layout of nwsaom multinet: rate_net1 rate_net2 se_net1 se_net2 by period; the ml rows (rate, se, tconv) of network 2 are in e(rates_net2_ml)
		tempname rn4 rb2 rb3
		matrix `rn4' = J(4 + 2 * `mb', `nper', 0)
		matrix `rb2' = `rr'[1..3, `nper' + 1..2 * `nper']
		if `mb' matrix `rb3' = `rr'[1..3, 2 * `nper' + 1..3 * `nper']
		forvalues pd = 1/`nper' {
			matrix `rn4'[1, `pd'] = `rr'[1, `pd']
			matrix `rn4'[2, `pd'] = `rr'[1, `nper' + `pd']
			if `mb' {
				matrix `rn4'[3, `pd'] = `rr'[1, 2 * `nper' + `pd']
				matrix `rn4'[4, `pd'] = `rr'[2, `pd']
				matrix `rn4'[5, `pd'] = `rr'[2, `nper' + `pd']
				matrix `rn4'[6, `pd'] = `rr'[2, 2 * `nper' + `pd']
			}
			else {
				matrix `rn4'[3, `pd'] = `rr'[2, `pd']
				matrix `rn4'[4, `pd'] = `rr'[2, `nper' + `pd']
			}
		}
		matrix colnames `rn4' = `rcn'
		if `mb' matrix rownames `rn4' = rate_net1 rate_net2 rate_beh se_net1 se_net2 se_beh
		else matrix rownames `rn4' = rate_net1 rate_net2 se_net1 se_net2
		matrix colnames `rb2' = `rcn'
		ereturn matrix rates_net2_ml = `rb2'
		if `mb' {
			matrix colnames `rb3' = `rcn'
			ereturn matrix rates_beh_ml = `rb3'
		}
		ereturn matrix rates = `rn4'
	}
	else if `nper' > 1 ereturn matrix rates = `r3'
	else {
		ereturn scalar rate = el(`r3', 1, 1)
		ereturn scalar rate_se = el(`r3', 2, 1)
	}
	if `coev' {
		tempname rb
		matrix `rb' = `rr'[1..3, `nper' + 1..`NR']
		matrix colnames `rb' = `rcn'
		ereturn matrix rates_beh_ml = `rb'
		matrix `rb' = e(rates_beh_ml)
		matrix `r3' = `rb'[1..2, 1..`nper']
		matrix rownames `r3' = rate se
		if `nper' > 1 ereturn matrix rates_beh = `r3'
		else {
			ereturn scalar rate_beh = el(`r3', 1, 1)
			ereturn scalar rate_beh_se = el(`r3', 2, 1)
		}
	}
	if "`notable'" == "" {
		di
		di as txt "Maximum likelihood estimates (Robbins-Monro on the score of the augmented data)"
		_nwsaom_tabopts __t, `tabopts'
		ereturn display, `__t'
		di as txt "Rate parameters (one per inter-wave period" cond(`mn', ", network 1" , "") "):"
		_nwsaom_matlist e(rates_ml), format(%9.4f) border(top bottom)
		if `mn' {
			di as txt "Rate parameters of network 2:"
			_nwsaom_matlist e(rates_net2_ml), format(%9.4f) border(top bottom)
		}
		if `mb' {
			di as txt "Behavior rate parameters:"
			_nwsaom_matlist e(rates_beh_ml), format(%9.4f) border(top bottom)
		}
		if `coev' {
			di as txt "Behavior rate parameters:"
			_nwsaom_matlist e(rates_beh_ml), format(%9.4f) border(top bottom)
		}
		di as txt "Overall maximum t-ratio of the scores: " as res %5.3f `tmax' as txt cond(`tmax' < 0.1, " (good; below 0.1)", cond(`tmax' < 0.25, " (acceptable)", " (poor; increase n3() and nstart2())"))
		if !`ok' di as txt "{p 0 0 2}(the information matrix was not positive definite: the standard errors are those of the complete-data information, too small){p_end}"
	}
end
