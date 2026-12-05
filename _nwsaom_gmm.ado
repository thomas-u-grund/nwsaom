*! version 1.10.2  01dec2026 _nwsaom_gmm - nwsaom's gmm() option (RSiena's generalized method of moments): checks and the estimation call
program define _nwsaom_gmm
	version 17
	gettoken sub 0 : 0, parse(" ,")
	if "`sub'" == "check" {
		syntax, CMD(string asis)
		local c = lower(`"`cmd'"')
		local bad ""
		foreach o in ml behavior groups present joinat leaveat missnet missbeh structural ratecov symmetric symtype fix tvcov endow creation {
			if regexm(`"`c'"', "[ ,]`o'[ (,]") | regexm(`"`c'"', "[ ,]`o'$") local bad "`bad' `o'"
		}
		if "`bad'" != "" {
			di "{p 0 0 2}{err}gmm() is not available together with:`bad'. The generalized method of moments is implemented for a one-mode directed network without composition change or missing data.{p_end}"
			error 198
		}
		if !regexm(`"`c'"', "[ ,]waves[ ]*\(") {
			di "{p 0 0 2}{err}gmm() needs {bf:waves(netlist)}.{p_end}"
			error 198
		}
		if !regexm(`"`c'"', "gmm[ ]*\(([^)]*)\)") {
			di "{err}gmm() cannot be read."
			error 198
		}
		local list = regexs(1)
		foreach g of local list {
			if !inlist("`g'", "newrecip", "realrecip", "persistrecip", "realtrans", "agreetrans") {
				di "{p 0 0 2}{err}gmm(): `g' is not a GMoM statistic; the statistics are newrecip, realrecip, persistrecip, realtrans and agreetrans.{p_end}"
				error 198
			}
		}
		local list : list uniq list
		global NWSAOM_GMM "`list'"
		if `: word count `list'' < 1 {
			di "{err}gmm() needs at least one statistic."
			error 198
		}
	}
	else if "`sub'" == "run" {
		syntax, K0(integer) K3(integer) FIRSTG(real)
		mata: __nwsaom_fit = SaomEstimateRMGMM(__nwsaom_last_Gwaves, __nwsaom_last_M, __nwsaom_theta0, tokens("$NWSAOM_GMM"), `k0', `k3', `firstg', __ns_rates0)
	}
end
