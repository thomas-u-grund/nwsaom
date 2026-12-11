*! version 1.14.0  11dec2026 _nwsaom_gmm - nwsaom's gmm() option (RSiena's generalized method of moments): checks and the estimation call
program define _nwsaom_gmm
	version 17
	gettoken sub 0 : 0, parse(" ,")
	if "`sub'" == "check" {
		syntax, CMD(string asis)
		local c = lower(`"`cmd'"')
		local bad ""
		foreach o in ml structural ratecov fix endow creation {
			if regexm(`"`c'"', "[ ,]`o'[ (,]") | regexm(`"`c'"', "[ ,]`o'$") local bad "`bad' `o'"
		}
		if "`bad'" != "" {
			di "{p 0 0 2}{err}gmm() is not available together with:`bad'. The generalized method of moments is implemented for a network estimated by the Method of Moments.{p_end}"
			error 198
		}
		if regexm(`"`c'"', "[ ,]behavior[ ]*\(") & (regexm(`"`c'"', "[ ,]missnet[ ]*\(") | regexm(`"`c'"', "[ ,]missbeh[ ]*\(")) {
			di "{p 0 0 2}{err}gmm() with a co-evolving behavior is not available together with missnet() or missbeh(); without behavior(), gmm() works with missing network data.{p_end}"
			error 198
		}
		if !regexm(`"`c'"', "[ ,]waves[ ]*\(") {
			di "{p 0 0 2}{err}gmm() needs {bf:waves(netlist)}.{p_end}"
			error 198
		}
		if !regexm(`"`cmd'"', "[gG][mM][mM][ ]*\(([^)]*)\)") {
			di "{err}gmm() cannot be read."
			error 198
		}
		local list = regexs(1)
		local nocen = regexm(`"`c'"', "[ ,]nocenter[ ,]") | regexm(`"`c'"', "[ ,]nocenter$")
		local unc ""
		if regexm(`"`cmd'"', "[uU][nN][cC][eE][nN][tT][eE][rR][eE][dD][ ]*\(([^)]*)\)") local unc = regexs(1)
		// the covariates of tvcov(): each is named after its first variable without trailing digits
		local tvstems ""
		if regexm(`"`cmd'"', "[tT][vV][cC][oO][vV][ ]*\(([^)]*)\)") {
			local tvl = regexs(1)
			while `"`tvl'"' != "" {
				local bar = strpos(`"`tvl'"', "|")
				if `bar' > 0 {
					local grp = strtrim(substr(`"`tvl'"', 1, `bar' - 1))
					local tvl = strtrim(substr(`"`tvl'"', `bar' + 1, .))
				}
				else {
					local grp = strtrim(`"`tvl'"')
					local tvl ""
				}
				local fv : word 1 of `grp'
				local stem = ustrregexra("`fv'", "[0-9]+$", "")
				if "`stem'" != "" local tvstems `tvstems' `stem'
			}
		}
		global NWSAOM_GMMTV "`tvstems'"
		global NWSAOM_GMMCTR = 1 - `nocen'
		global NWSAOM_GMMUNC "`unc'"
		foreach g of local list {
			if strpos("`g'", ":") {
				gettoken kd vn : g, parse(":")
				local vn = subinstr("`vn'", ":", "", 1)
				if inlist(lower("`kd'"), "avalt", "avsim", "totalt", "maxalt", "minalt") {
					// the statistic of behavior number #: avalt:2
					capture confirm integer number `vn'
					if _rc | "`vn'" == "" {
						di "{p 0 0 2}{err}gmm(): `g': write the number of the behavior after the colon, for example avalt:2.{p_end}"
						error 198
					}
					if `vn' < 1 | !regexm(`"`c'"', "[ ,]behavior[ ]*\(") {
						di "{p 0 0 2}{err}gmm(): `g' needs {bf:behavior()} and a behavior number of 1 or more.{p_end}"
						error 198
					}
					continue
				}
				if "`vn'" == "behavior" & inlist(lower("`kd'"), "egox", "simx") {
					local hasb = regexm(`"`c'"', "[ ,]behavior[ ]*\(")
					if !`hasb' {
						di "{p 0 0 2}{err}gmm(): `g' needs {bf:behavior()}.{p_end}"
						error 198
					}
					continue
				}
				if !inlist(lower("`kd'"), "egox", "simx") | "`vn'" == "" {
					di "{p 0 0 2}{err}gmm(): `g' is not a GMoM statistic; covariate statistics are written egox:varname and simx:varname (a covariate of tvcov(): its name).{p_end}"
					error 198
				}
				if `: list vn in tvstems' {
					continue
				}
				capture confirm numeric variable `vn'
				if _rc {
					di "{err}gmm(): `vn' is not a numeric variable."
					error 198
				}
				continue
			}
			if inlist("`g'", "avalt", "avsim", "totalt", "maxalt", "minalt") {
				if !regexm(`"`c'"', "[ ,]behavior[ ]*\(") {
					di "{p 0 0 2}{err}gmm(): `g' is a statistic of a behavior and needs {bf:behavior()}.{p_end}"
					error 198
				}
				continue
			}
			if !inlist("`g'", "newrecip", "realrecip", "persistrecip", "realtrans", "agreetrans") {
				di "{p 0 0 2}{err}gmm(): `g' is not a GMoM statistic; the statistics are newrecip, realrecip, persistrecip, realtrans, agreetrans, egox:varname, simx:varname, egox:behavior, simx:behavior, avalt, avsim, totalt, maxalt and minalt.{p_end}"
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
	else if "`sub'" == "runmb" {
		syntax, K0(integer) K3(integer) FIRSTG(real) [SYM(integer 0)]
		mata: __ns_fit_mb = SaomEstimateRMGMMB(__ns_mbGw, __nwsaom_last_M, __ns_mbBw, __ns_mbmin, __ns_mbmax, __ns_mbsim, __ns_mbover, __ns_mbMb, __nwsaom_theta0, __nwsaom_theta0beh, tokens("$NWSAOM_GMM"), `k0', `k3', `firstg')
	}
	else if "`sub'" == "run" {
		syntax, K0(integer) K3(integer) FIRSTG(real) [HASMISS(integer 0) HASPRES(integer 0) SYM(integer 0)]
		if `sym' {
			foreach g in $NWSAOM_GMM {
				if !inlist(lower(substr("`g'", 1, 5)), "egox:", "simx:") | "`g'" == "egox:behavior" | "`g'" == "simx:behavior" {
					di "{p 0 0 2}{err}gmm(): `g' is not available for a non-directed relation; RSiena's GMoM of a non-directed network has only the statistics of covariates (egox:varname, simx:varname).{p_end}"
					error 198
				}
			}
		}
		local pm "J(0, 0, 0)"
		local mm "J(1, 0, NULL)"
		if `haspres' | `hasmiss' local pm "__nwsaom_presentmat"
		if `hasmiss' local mm "__ns_missmaskptr"
		mata: __nwsaom_fit = SaomEstimateRMGMM(__nwsaom_last_Gwaves, __nwsaom_last_M, __nwsaom_theta0, tokens("$NWSAOM_GMM"), `k0', `k3', `firstg', __ns_rates0, `pm', `mm', `sym')
	}
end
