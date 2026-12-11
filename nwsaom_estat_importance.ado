*! version 1.14.0  11dec2026 nwcommands: estat importance after nwsaom
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
/*
	estat importance: the relative importance of the effects (RSiena's sienaRI()
	/ interpret_size()). At the start network of every inter-wave period, the
	change contribution of every actor and every possible tie change is
	computed (by the plugin); the importance of an effect is how much the
	actors' choice probabilities change when its coefficient is set to 0
	(L1 distance), expressed as a share of all effects. Also reported: the
	semi-standardised estimates (coefficient times the within-actor standard
	deviation of the effect's contributions) and the certainty R_H of the
	actors' choices.

	Available after fits of a one-mode (directed or non-directed) or two-mode network, with or without behaviors (with several
	behaviors: one table per behavior), without endowment/creation effects, missing-data or composition-change options.
*/
capture program drop nwsaom_estat_importance
program define nwsaom_estat_importance, rclass
	_nwsaom_libcheck
	syntax [, GRP(integer 0)]

	if `"`e(cmd)'"' != "nwsaom" {
		di as err "last nwsaom estimates not found"
		exit 301
	}
	capture mata: __nwsaom_last_M.nparam()
	if _rc {
		di as err "no fitted nwsaom model available - re-run nwsaom before estat importance."
		exit 498
	}
	local coev = (e(has_behavior) == 1)
	mata: st_numscalar("__nwsaom_imp_bad", any(_SaomGofExt("__nwsaom_last_fntype", J(1, 0, 0)) :!= 0) | rows(_SaomGofExt("__nwsaom_last_present", J(0, 1, 0))) > 0)
	if scalar(__nwsaom_imp_bad) == 1 | `"`e(missnet)'`e(missbeh)'`e(present)'`e(joinat)'`e(leaveat)'"' != "" {
		di as err "{p 0 0 2}estat importance is not available with endowment/creation effects, present(), joinat(), leaveat() or missing-data options (as in RSiena's sienaRI).{p_end}"
		exit 198
	}
	local nwaves = e(nwaves)
	local nper = `nwaves' - 1
	local __imp_gname "__nwsaom_last_G"
	if `grp' > 0 {
		nwsaom_gof_groupbegin, group(`grp')
		local nwaves = r(nwaves)
		local nper = `nwaves' - 1
		local __imp_gname "__nwsaom_gofg_G"
	}
	tempname b V
	matrix `b' = e(b)
	matrix `V' = e(V)
	local names : colnames `b'
	local p : word count `names'
	local gs ""
	forvalues pd = 1/`nper' {
		local gs `gs'`=cond(`pd' > 1, ", ", "")'&`__imp_gname'`pd'
	}
	mata: __nwsaom_imp_Gs = (`gs')
	if e(nbeh) > 1 & e(nbeh) < . {
		nwsaom_estat_impmb, b(`b') v(`V') names(`names') nper(`nper')
		return add
		exit
	}
	if `coev' {
		mata: st_local("pnet", strofreal(__nwsaom_last_M.nparam()))
		mata: SaomImportanceRunB(__nwsaom_imp_Gs, `nper', __nwsaom_last_M, st_matrix("e(b)")[1, 1..`pnet'], __nwsaom_last_Mbeh, __nwsaom_last_Behwaves, __nwsaom_beh_minval, __nwsaom_beh_maxval, st_matrix("e(b)")[1, (`pnet'+1)..`p'])
	}
	else {
		local pnet = `p'
		mata: SaomImportanceRun(__nwsaom_imp_Gs, `nper', __nwsaom_last_M, st_matrix("e(b)")[1, 1..`p'])
	}
	capture mata: mata drop __nwsaom_imp_Gs
	tempname RI I sg sgs RH RIb Ib sgb sgsb RHb
	matrix `RI' = __nwsaom_imp_RI
	matrix `I' = __nwsaom_imp_I
	matrix `sgs' = __nwsaom_imp_sigmas
	matrix `sg' = __nwsaom_imp_sigma
	matrix `RH' = __nwsaom_imp_RH
	local names_net ""
	local names_beh ""
	forvalues k = 1/`p' {
		local nm : word `k' of `names'
		if `k' <= `pnet' local names_net `names_net' `nm'
		else local names_beh `names_beh' `nm'
	}

	di
	di as txt "Relative importance of effects" _n "Expected over the actors at the start of each period"
	if "`e(symtype)'" != "" di as txt "{p 0 0 2}Non-directed network: effect sizes are for the forcing model (RSiena modelType 2), as in RSiena.{p_end}"
	if `coev' di as txt "Network effects"
	nwsaom_imp_table, names(`names_net') first(1) b(`b') v(`V') sg(`sg') ri(`RI') rh(`RH') nper(`nper')
	if `coev' {
		matrix `RIb' = __nwsaom_impb_RI
		matrix `Ib' = __nwsaom_impb_I
		matrix `sgsb' = __nwsaom_impb_sigmas
		matrix `sgb' = __nwsaom_impb_sigma
		matrix `RHb' = __nwsaom_impb_RH
		di
		di as txt "Behavior effects (the options are changing by -1, 0, +1)"
		nwsaom_imp_table, names(`names_beh') first(`=`pnet'+1') b(`b') v(`V') sg(`sgb') ri(`RIb') rh(`RHb') nper(`nper')
		matrix rownames `RIb' = `names_beh'
		matrix rownames `Ib' = `names_beh'
		matrix rownames `sgsb' = `names_beh'
		return matrix ri_beh = `RIb'
		return matrix importance_beh = `Ib'
		return matrix sigma_period_beh = `sgsb'
		return matrix sigma_beh = `sgb'
		return matrix certainty_beh = `RHb'
	}
	di as txt "RI: share of the effect in the actors' choices. Semi-std.: estimate x sigma."
	di as txt "Certainty: RSiena's R_H, the expected certainty of the choices."
	capture scalar drop __nwsaom_imp_bad
	matrix rownames `RI' = `names_net'
	matrix rownames `I' = `names_net'
	matrix rownames `sgs' = `names_net'
	return matrix ri = `RI'
	return matrix importance = `I'
	return matrix sigma_period = `sgs'
	return matrix sigma = `sg'
	return matrix certainty = `RH'
end

capture program drop nwsaom_imp_table
program define nwsaom_imp_table
	syntax , NAMES(string) FIRST(integer) B(name) V(name) SG(name) RI(name) RH(name) NPER(integer)
	local p : word count `names'
	local w = 40 + 10 * `nper'
	di as txt "{hline 13}{c TT}{hline `w'}"
	di as txt %12s "Effect" " {c |}" %9s "Estimate" %11s "Std. err." %9s "Sigma" %11s "Semi-std." _continue
	forvalues pd = 1/`nper' {
		di as txt %10s "RI p`pd'" _continue
	}
	di
	di as txt "{hline 13}{c +}{hline `w'}"
	forvalues j = 1/`p' {
		local nm : word `j' of `names'
		local k = `first' + `j' - 1
		local se = sqrt(`v'[`k', `k'])
		di as txt %12s abbrev("`nm'", 12) " {c |}" as res %9.4f `b'[1, `k'] %11.4f `se' %9.4f `sg'[`j', 1] %11.4f `b'[1, `k'] * `sg'[`j', 1] _continue
		forvalues pd = 1/`nper' {
			di as res %10.4f `ri'[`j', `pd'] _continue
		}
		di
	}
	di as txt "{hline 13}{c +}{hline `w'}"
	di as txt %12s "Certainty" " {c |}" as res %9s "" %11s "" %9s "" %11s "" _continue
	forvalues pd = 1/`nper' {
		di as res %10.4f `rh'[1, `pd'] _continue
	}
	di
	di as txt "{hline 13}{c BT}{hline `w'}"
end

// several behaviors: the network effects and one table per behavior (RSiena's sienaRI() for every dependent variable)
capture program drop nwsaom_estat_impmb
program define nwsaom_estat_impmb, rclass
	syntax , B(name) V(name) NAMES(string) NPER(integer)
	local pnet = e(p_net)
	mata: SaomImportanceMB(st_matrix("e(b)"))
	tempname RI I sg sgs RH RIb Ib sgb sgsb RHb rhb
	matrix `RI' = __nwsaom_imp_RI
	matrix `I' = __nwsaom_imp_I
	matrix `sgs' = __nwsaom_imp_sigmas
	matrix `sg' = __nwsaom_imp_sigma
	matrix `RH' = __nwsaom_imp_RH
	matrix `RIb' = __nwsaom_impb_RI
	matrix `Ib' = __nwsaom_impb_I
	matrix `sgsb' = __nwsaom_impb_sigmas
	matrix `sgb' = __nwsaom_impb_sigma
	matrix `RHb' = __nwsaom_impb_RH
	local names_net ""
	local names_beh ""
	local p : word count `names'
	forvalues k = 1/`p' {
		local nm : word `k' of `names'
		if `k' <= `pnet' local names_net `names_net' `nm'
		else local names_beh `names_beh' `nm'
	}
	di
	di as txt "Relative importance of effects" _n "Expected over the actors at the start of each period"
	di as txt "Network effects"
	nwsaom_imp_table, names(`names_net') first(1) b(`b') v(`v') sg(`sg') ri(`RI') rh(`RH') nper(`nper')
	local bnames `e(behavior_names)'
	local nb = e(nbeh)
	local first = `pnet' + 1
	forvalues bb = 1/`nb' {
		local pb = __nwsaom_impb_pb[1, `bb']
		local nmb ""
		forvalues j = 1/`pb' {
			local nmb `nmb' `: word `=`first' - `pnet' + `j' - 1' of `names_beh''
		}
		tempname rib sgbb
		matrix `rib' = `RIb'[`=`first' - `pnet''..`=`first' - `pnet' + `pb' - 1', 1...]
		matrix `sgbb' = `sgb'[`=`first' - `pnet''..`=`first' - `pnet' + `pb' - 1', 1...]
		matrix `rhb' = `RHb'[`bb', 1...]
		di
		di as txt "Behavior `: word `bb' of `bnames'' (the options are changing by -1, 0, +1)"
		nwsaom_imp_table, names(`nmb') first(`first') b(`b') v(`v') sg(`sgbb') ri(`rib') rh(`rhb') nper(`nper')
		local first = `first' + `pb'
	}
	capture matrix drop __nwsaom_impb_pb
	di as txt "RI: share of the effect in the actors' choices. Semi-std.: estimate x sigma."
	di as txt "Certainty: RSiena's R_H, the expected certainty of the choices."
	matrix rownames `RI' = `names_net'
	matrix rownames `I' = `names_net'
	matrix rownames `sgs' = `names_net'
	matrix rownames `RIb' = `names_beh'
	matrix rownames `Ib' = `names_beh'
	matrix rownames `sgsb' = `names_beh'
	matrix rownames `RHb' = `bnames'
	return matrix ri_beh = `RIb'
	return matrix importance_beh = `Ib'
	return matrix sigma_period_beh = `sgsb'
	return matrix sigma_beh = `sgb'
	return matrix certainty_beh = `RHb'
	return matrix ri = `RI'
	return matrix importance = `I'
	return matrix sigma_period = `sgs'
	return matrix sigma = `sg'
	return matrix certainty = `RH'
end
