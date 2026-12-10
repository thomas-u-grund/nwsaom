*! version 1.13.0  10dec2026 nwsaom continuous: a continuous behavior variable (RSiena's sienaDependent(type = "continuous"))
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
// The Mata block below is compiled when this file is loaded and uses classes of the Mata library of the package, so the
// library must be visible by then (Stata indexes the .mlib files once per session): index it first if needed.
capture quietly _nwsaom_libcheck
capture mata: mata drop __nwsaom_ct_post()
mata:
/* nwsaom continuous: estimates the model and posts the results (the network waves are in __nwsaom_mn_Gs1, the continuous waves in __nwsaom_mn_Bw) */
void __nwsaom_ct_post(string rowvector conteff, real rowvector theta0, real scalar K0, real scalar K3, real scalar firstg,
	string scalar bname, string scalar Vname, string scalar ratename, string scalar tcname, string scalar ncoefname, string scalar targetname, | string scalar gmmitems) {
	external pointer(class SaomGraph scalar) rowvector __nwsaom_mn_Gs1
	external class SaomModel scalar __nwsaom_mn_M1
	external pointer(real colvector) rowvector __nwsaom_mn_Bw
	struct SaomContFit scalar fit
	string rowvector nm, cn
	real rowvector codes, t0N, t0C, allc
	real scalar p, P, k, j, pN, ng, pkeep
	string rowvector gi
	nm = SaomContNames()
	allc = SaomContCodes()
	codes = (allc[1], allc[2])
	cn = ("cont_feedback", "cont_intercept")
	for (k=1; k<=cols(conteff); k++) {
		if (strpos(conteff[k], "#")) {
			// an interaction of two effects of the behavior (RSiena's includeInteraction on the behavior; plugin code 9100 + 20 a + b)
			real scalar ja, jb
			ja = selectindex(nm :== substr(conteff[k], 1, strpos(conteff[k], "#") - 1))
			jb = selectindex(nm :== substr(conteff[k], strpos(conteff[k], "#") + 1, .))
			codes = (codes, 9100 + 20 * (allc[ja] - 9000) + (allc[jb] - 9000))
			cn = (cn, "cont_" + substr(conteff[k], 1, strpos(conteff[k], "#") - 1) + "_x_" + substr(conteff[k], strpos(conteff[k], "#") + 1, .))
			continue
		}
		j = selectindex(nm :== conteff[k])
		codes = (codes, allc[j])
		cn = (cn, "cont_" + conteff[k])
	}
	pN = __nwsaom_mn_M1.nparam()
	t0N = J(1, pN, .)
	t0C = J(1, cols(codes), .)
	if (cols(theta0) > 0) {
		t0N = theta0[1..pN]
		t0C = theta0[(pN+1)..(pN+cols(codes))]
	}
	else {
		for (k=1; k<=pN; k++) t0N[k] = 0
		if (SaomHasOutdegree(__nwsaom_mn_M1)) t0N[SaomOutdegreeIdx(__nwsaom_mn_M1)] = SaomOutdegreeStart(__nwsaom_mn_Gs1, 0)
	}
	ng = 0
	if (args() >= 12) if (gmmitems != "") {
		// GMoM statistics of the continuous behavior as the covariate (RSiena's egoX_gmm and simX_gmm): the terms behegox / behsim of the model, no parameter
		gi = tokens(gmmitems)
		pkeep = __nwsaom_mn_M1.nterms
		for (k=1; k<=cols(gi); k++) {
			SaomMNAddEff(__nwsaom_mn_M1, (gi[k] == "egox:behavior" ? "behegox" : "behsim"), "", (*__nwsaom_mn_Gs1[1]).n, 0)
			__nwsaom_mn_M1.coefnames[sum(__nwsaom_mn_M1.npar[1..__nwsaom_mn_M1.nterms])] = "gmm_" + subinstr(gi[k], ":", "_")
		}
		ng = cols(gi)
		pN = __nwsaom_mn_M1.nparam()
		t0N = J(1, pN - ng, 0)
		if (SaomHasOutdegree(__nwsaom_mn_M1)) t0N[SaomOutdegreeIdx(__nwsaom_mn_M1)] = SaomOutdegreeStart(__nwsaom_mn_Gs1, 0)
	}
	fit = SaomEstimateCont(__nwsaom_mn_Gs1, __nwsaom_mn_M1, __nwsaom_mn_Bw, codes, t0N, t0C, K0, K3, firstg, ng)
	if (ng > 0) SaomGmmTrim(__nwsaom_mn_M1, pkeep)
	p = fit.pN + fit.pC
	P = fit.P
	st_matrix(bname, fit.par[1..p])
	st_matrix(Vname, fit.Vfull[1..p, 1..p])
	st_matrix(ratename, (fit.par[(p+1)..(p+P)] \ fit.par[(p+P+1)..(p+2*P)] \ sqrt(diagonal(fit.Vfull)[(p+1)..(p+P)])' \ sqrt(diagonal(fit.Vfull)[(p+P+1)..(p+2*P)])'))
	st_matrix(tcname, fit.tconv)
	st_matrix(targetname, fit.target)
	st_numscalar(tcname + "_max", fit.tconvMax)
	st_global(ncoefname, invtokens((__nwsaom_mn_M1.coefnames, cn)))
}
real scalar SaomHasOutdegree(class SaomModel scalar M) return(any(M.coefnames :== "outdegree"))
real scalar SaomOutdegreeIdx(class SaomModel scalar M) return(selectindex(M.coefnames :== "outdegree")[1])
end

capture program drop nwsaom_continuous
program define nwsaom_continuous, eclass
	version 14
	_nwsaom_libcheck
	// the command as typed, stored in e(cmdline)
	local __ct_cmdline = trim(`"`0'"')
	while substr(`"`__ct_cmdline'"', 1, 1) == "," {
		local __ct_cmdline = trim(substr(`"`__ct_cmdline'"', 2, .))
	}
	local __ct_cmdline `"nwsaom continuous, `__ct_cmdline'"'
	syntax , NET(string) Z(string) [ EFFects(string) ZEFFects(string) THETA0(numlist) FIX(string) GMM(string) ///
		K0(integer 0) K3(integer 1000) FIRSTG(real 0.2) seed(integer -1) * ]
	local __ct_tabopts `"`options'"'
	_nwsaom_tabopts __ct_t check, `__ct_tabopts'
	if `seed' != -1 set seed `seed'
	foreach __m in fixmask score_D score_S score_m score_fix score_par score_Zp score_Sp mn_theta0 {
		capture mata: mata drop __nwsaom_`__m'
	}
	// gmm(): RSiena's generalized method of moments with the statistics of the continuous behavior as the covariate (egoX_gmm, simX_gmm)
	local __gmmitems ""
	if `"`gmm'"' != "" {
		if "`theta0'`fix'" != "" {
			di "{p 0 0 2}{err}gmm() is not available together with theta0() or fix().{p_end}"
			error 198
		}
		foreach __g of local gmm {
			local __g = lower("`__g'")
			if !inlist("`__g'", "egox:behavior", "simx:behavior") {
				di "{p 0 0 2}{err}gmm(): `__g' is not a GMoM statistic of a continuous behavior; the statistics are egox:behavior and simx:behavior (RSiena's egoX_gmm and simX_gmm).{p_end}"
				error 198
			}
			local __gmmitems `__gmmitems' `__g'
		}
		local __gmmitems : list uniq __gmmitems
	}
	local nw : word count `net'
	local nc : word count `z'
	if `nw' < 2 | `nw' != `nc' {
		di "{err}net() and z() need the same number (at least two) of waves."
		error 198
	}
	mata: __nwsaom_engine = ""
	mata: __nwsaom_engine_why = ""
	capture mata: mata drop __nwsaom_mn_Gs1 __nwsaom_mn_Gs2 __nwsaom_mn_M1 __nwsaom_mn_M2
	mata: __nwsaom_mn_Gs1 = J(1, 0, NULL)
	mata: __nwsaom_mn_Gs2 = J(1, 0, NULL)
	capture mata: mata drop __nwsaom_mn_nA __nwsaom_mn_tm1 __nwsaom_mn_tm2 __nwsaom_mn_nsr
	mata: __nwsaom_mn_nsr = J(1, 0, 0)
	mata: SaomStructReset()
	local nodes = .
	forvalues __w = 1/`nw' {
		local __wname : word `__w' of `net'
		_nwsyntax `__wname', max(1) other(ct_`__w')
		_nwsaom_chkbin, netobj(`ct_`__w'netobj') name(`__wname') valued(`ct_`__w'valued') wave(`__w')
		if r(nstruct) > 0 {
			di "{p 0 0 2}{err}structural zeros and ones (the codes 10 and 11) are not available in nwsaom continuous.{p_end}"
			error 198
		}
		_nwsaom_nomiss, netobj(`ct_`__w'netobj') name(`__wname') cmd(nwsaom continuous) tm(0) actormode(2)
		if "`ct_`__w'is2mode'" == "true" | "`ct_`__w'directed'" != "true" {
			di "{p 0 0 2}{err}nwsaom continuous needs a directed one-mode network.{p_end}"
			error 198
		}
		if `nodes' == . local nodes = `ct_`__w'nodes'
		if `ct_`__w'nodes' != `nodes' {
			di "{err}every wave of net() must have the same number of nodes."
			error 198
		}
		mata: SaomMNAddWave(`ct_`__w'netobj', `nodes', 1, 0, 2, `nodes', 0)
	}
	// the continuous behavior: one variable per wave, one observation per actor, in the order of the nodes
	if _N < `nodes' {
		di "{err}the data in memory have fewer observations than the network has nodes (one observation per actor, in the order of the nodes)."
		error 198
	}
	mata: __nwsaom_mn_Bw = J(1, 0, NULL)
	mata: __nwsaom_mn_Miss = J(1, 0, NULL)
	foreach __v of local z {
		confirm numeric variable `__v'
		mata: SaomMNAddBeh("`__v'", `nodes')
	}
	// the centre as RSiena computes it (the last bits matter for sameXTransTrip and friends)
	mata: st_numscalar("__nwsaom_ctf", SaomContFlag(1))
	mata: SaomBehSetCentre(SaomContOverallMean(__nwsaom_mn_Bw), __nwsaom_mn_Bw)
	mata: __nwsaom_mn_behmin = SaomMNBehMin(__nwsaom_mn_Bw)
	mata: __nwsaom_mn_behmax = SaomMNBehMax(__nwsaom_mn_Bw)
	mata: __nwsaom_last_Behwaves = __nwsaom_mn_Bw
	mata: __nwsaom_mn_Mbeh = SaomBehaviorModel()
	mata: __nwsaom_mn_Mbeh.init()
	mata: __nwsaom_mn_Mbeh.setsimmean(saom_similarity_mean(__nwsaom_mn_Bw, __nwsaom_mn_behmax - __nwsaom_mn_behmin))
	// the network model: effects of the network, those of the continuous behavior on it (behsim behegox behaltx behegoplusalt netbeh:effect)
	if `"`effects'"' == "" local effects "outdegree reciprocity"
	mata: __nwsaom_mn_M1 = SaomModel()
	mata: __nwsaom_mn_M1.init()
	// netbeh:<effect>: the network effects of the continuous behavior as the covariate (RSiena's effects of "a continuous dependent variable"); the
	// start values of the period are the covariate, centred by the overall mean. Not offered: effects that siena07 cannot evaluate with a continuous
	// variable (C++ exception), and a few whose statistics could not be reproduced.
	local __nbok "altsqx altlthresholdx altrthresholdx egosqx egolthresholdx egorthresholdx degabsdiffx degposdiffx degnegdiffx diffx absdiffx diffsqx egodiffx"
	local __nbok `__nbok' althigheregox higher egoplusaltsqx simrecipx simxtranstrip samex unequalx samexrecip samexoutact diffxoutact crossxoutact homxoutact
	local __nbok `__nbok' altxoutact samexreciact diffxreciact transtripx homxtranstrip jumpxtranstrip homxtransrectrip samexcycle4 sameinxcycle4 egoxaltx egoxaltxrecip samextranstrip diffxtranstrip samextransrectrip diffxtransrectrip indties
	local __nbno "outxmore inpopx outpopx inactx outactx samexinpop diffxinpop altdist2 totdist2 simdist2 simegodist2 sameegodist2 altindist2 totindist2 simegoindist2 sameegoindist2"
	foreach __t of local effects {
		gettoken __e __v : __t, parse(":")
		local __v = subinstr("`__v'", ":", "", 1)
		if "`__e'" == "netbeh" {
			gettoken __nbn __nbp : __v, parse(":")
			local __nbn = lower("`__nbn'")
			if `: list __nbn in __nbno' {
				di "{p 0 0 2}{err}netbeh:`__nbn' is not offered for a continuous behavior: siena07 cannot evaluate this effect with a continuous dependent variable.{p_end}"
				error 198
			}
			if !`: list __nbn in __nbok' {
				di "{p 0 0 2}{err}netbeh:`__nbn' is not an effect of a continuous behavior as covariate; available: `__nbok'.{p_end}"
				error 198
			}
		}
		mata: SaomMNAddEff(__nwsaom_mn_M1, "`__e'", "`__v'", `nodes', 0)
	}
	local __okc "avalt maxalt minalt indeg indegsqrt outdeg outdegsqrt isolateout recipdeg outinbalance nonrecipdeg wiener"
	local __zplain ""
	foreach __e of local zeffects {
		if strpos("`__e'", "#") == 0 local __zplain `__zplain' `__e'
	}
	foreach __e of local zeffects {
		if strpos("`__e'", "#") {
			// avalt#indeg: the interaction of two effects of the behavior that are in the model (RSiena's contUnspInt)
			local __ia = substr("`__e'", 1, strpos("`__e'", "#") - 1)
			local __ib = substr("`__e'", strpos("`__e'", "#") + 1, .)
			if !`: list __ia in __zplain' | !`: list __ib in __zplain' | "`__ia'" == "`__ib'" {
				di "{err}zeffects(): `__e': an interaction takes two different effects of the behavior that are also in zeffects() (for example avalt#indeg)."
				error 198
			}
			if `: list posof "`__e'" in zeffects' != `: list posof "`__ib'#`__ia'" in zeffects' & `: list posof "`__ib'#`__ia'" in zeffects' > 0 {
				di "{err}zeffects(): `__e' and `__ib'#`__ia' are the same interaction."
				error 198
			}
			mata: st_local("__pv", strofreal(SaomNativePluginVersion()))
			if `__pv' < 415 {
				di "{p 0 0 2}{err}zeffects(): an interaction needs the native plugin of this release; update nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom).{p_end}"
				error 198
			}
			continue
		}
		if !`: list __e in __okc' {
			di "{err}zeffects(): `__e' is not an effect of a continuous behavior; available: `__okc' (feedback and intercept are always in the model)."
			error 198
		}
	}
	if `: list posof "wiener" in zeffects' > 0 {
		// RSiena's wiener effect (onePeriodSde): the Wiener parameter g is estimated and the scale parameter is fixed at 1; only for two waves
		if `nw' != 2 {
			di "{p 0 0 2}{err}zeffects(wiener) estimates the Wiener parameter of one period and needs exactly two waves (RSiena's onePeriodSde).{p_end}"
			error 198
		}
		if strpos("`zeffects'", "wiener#") | strpos("`zeffects'", "#wiener") | "`__gmmitems'" != "" {
			di "{p 0 0 2}{err}zeffects(wiener) is not available in an interaction or together with gmm().{p_end}"
			error 198
		}
		mata: st_local("__pv", strofreal(SaomNativePluginVersion()))
		if `__pv' < 416 {
			di "{p 0 0 2}{err}zeffects(wiener) needs the native plugin of this release; update nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom).{p_end}"
			error 198
		}
	}
	local __conteff : list uniq zeffects
	// theta0() / fix(): in the order of the coefficients (network effects, then cont_feedback cont_intercept and the zeffects())
	mata: st_local("__cnnet", invtokens(__nwsaom_mn_M1.coefnames))
	local __cnall `__cnnet' cont_feedback cont_intercept
	foreach __e of local __conteff {
		local __cnall `__cnall' cont_`=subinstr("`__e'", "#", "_x_", 1)'
	}
	local __pall : word count `__cnall'
	if "`theta0'" != "" {
		local __nt : word count `theta0'
		if `__nt' != `__pall' {
			di "{p 0 0 2}{err}theta0() must supply exactly `__pall' starting value(s), in the order: `__cnall'.{p_end}"
			error 198
		}
	}
	if "`fix'" != "" {
		if "`fix'" == "_all" local fix "`__cnall'"
		foreach __w of local fix {
			if !`: list __w in __cnall' {
				di "{err}fix(): `__w' is not one of the effects: `__cnall'."
				error 198
			}
		}
		local __fm ""
		foreach __w of local __cnall {
			local __fm `__fm' `: list __w in fix'
		}
		mata: __nwsaom_fixmask = strtoreal(tokens("`__fm'"))
	}
	tempname b V R tc tg
	local __t0 "J(1, 0, 0)"
	if "`theta0'" != "" local __t0 "strtoreal(tokens(`"`theta0'"'))"
	capture mata: SaomContFlag(0)
	capture noisily mata: __nwsaom_ct_post(tokens("`__conteff'"), `__t0', `k0', `k3', `firstg', "`b'", "`V'", "`R'", "`tc'", "__NWSAOM_CT_COEFNAMES__", "`tg'", "`__gmmitems'")
	local __ct_rc = _rc
	capture mata: rmexternal("__nwsaom_rm_dhook")
	if `__ct_rc' exit `__ct_rc'
	local __cn "$__NWSAOM_CT_COEFNAMES__"
	macro drop __NWSAOM_CT_COEFNAMES__
	matrix colnames `b' = `__cn'
	matrix colnames `V' = `__cn'
	matrix rownames `V' = `__cn'
	local __tgn "`__cn'"
	if "`__gmmitems'" != "" {
		// the target has the statistics of gmm() after those of the network, before those of the behavior
		local __nnet : word count `__cnnet'
		local __tgn ""
		forvalues __k = 1/`__nnet' {
			local __tgn `__tgn' `: word `__k' of `__cn''
		}
		foreach __g of local __gmmitems {
			local __tgn `__tgn' gmm_`=subinstr("`__g'", ":", "_", 1)'
		}
		local __np : word count `__cn'
		forvalues __k = `=`__nnet' + 1'/`__np' {
			local __tgn `__tgn' `: word `__k' of `__cn''
		}
	}
	matrix colnames `tg' = `__tgn'
	ereturn post `b' `V', depname(SAOM) obs(`nodes')
	ereturn matrix target = `tg'
	ereturn scalar nwaves = `nw'
	local P = `nw' - 1
	forvalues __k = 1/`P' {
		local __rn "`__rn' period`__k'"
	}
	matrix colnames `R' = `__rn'
	matrix rownames `R' = rate_net scale_cont se_net se_scale
	ereturn matrix rates = `R'
	matrix `tc' = `tc'
	ereturn matrix tconv = `tc'
	ereturn scalar tconv_max = scalar(`tc'_max)
	if "`__gmmitems'" != "" ereturn local gmm "`__gmmitems'"
	ereturn local cmd "nwsaom_continuous"
	ereturn local estat_cmd "nwsaom_estat"
	ereturn local cmdline `"`__ct_cmdline'"'
	ereturn local version "1.13.0"
	_nwsaom_postengine
	di
	di as text "{p 0 0 2}Network and continuous behavior (`=cond("`__gmmitems'" != "", "Generalized ", "")'Method of Moments), `nw' waves, `nodes' actors{p_end}"
	di
	_nwsaom_tabopts __ct_t, `__ct_tabopts'
	ereturn display, `__ct_t'
	di as text "Rates (estimated; the scale parameters belong to the continuous behavior):"
	_nwsaom_matlist e(rates), format(%8.3f) border(top bottom)
	di as text "Overall maximum convergence ratio: " as result %5.3f e(tconv_max) as text " (criterion: below 0.25; " cond(e(tconv_max) < 0.25, "met", "{bf:not met}") ")"
end
