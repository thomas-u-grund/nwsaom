*! version 1.12.1  09dec2026 _nwsaom_groupspost: e() results of nwsaom for the joint estimation of several groups of a grouped fit (groups() option)
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
capture program drop nwsaom_estat_gofgroups
program define nwsaom_estat_gofgroups, rclass
	syntax [, NSIM(integer 50) SEED(integer -1) STATS(string) MAXDEG(integer 15) MAXDIST(integer 6) TWOTAILED NAME(string) JOIN(string) GROUP(integer 0) SAVing(string) EXPort(string asis) *]
	local G = e(ngroups)
	if `group' < 0 | `group' > `G' {
		di as err "group() must be between 1 and `G'."
		exit 198
	}
	// as for a fit without groups: behavior is a default statistic of a co-evolution fit
	if "`stats'" == "" {
		if e(has_behavior) == 1 local stats "outdegree indegree geodesic behavior"
		else local stats "outdegree indegree geodesic"
	}
	local opts "nsim(`nsim') seed(`seed') stats(`stats') maxdeg(`maxdeg') maxdist(`maxdist') `twotailed'"
	if "`join'" != "" local opts "`opts' join(`join')"
	tempname gsz
	matrix `gsz' = e(groupn)
	forvalues g = `=cond(`group' > 0, `group', 1)'/`=cond(`group' > 0, `group', `G')' {
		di
		di as txt "Group `g' of `G' (" as res `gsz'[1, `g'] as txt " actors)"
		local gsv ""
		if `"`saving'"' != "" local gsv `"saving(`"`saving'"')"'
		local gex ""
		if `"`export'"' != "" local gex `"export(`export')"'
		capture noisily nwsaom_estat gof, `opts' name(`=cond("`name'" == "", "gof_g`g'", "`name'_g`g'")') grp(`g') `gsv' `gex' `options'
		local rc = _rc
		foreach s of local stats {
			if "`join'" == "off" | `rc' continue
			local p`g'_`s' = r(p_`s')
			return scalar p_`s'_g`g' = r(p_`s')
			return scalar mhd_`s'_g`g' = r(mhd_`s')
		}
		capture mata: SaomModelSubsetEnd(__nwsaom_last_M)
		if e(has_behavior) == 1 capture mata: SaomGroupsBehEnd()
		if "`e(present)'`e(joinat)'`e(leaveat)'" != "" capture mata: SaomSimPresReset()
		if `rc' exit `rc'
	}
	if `group' == 0 & `G' > 1 & "`join'" != "off" {
		di
		di as txt "Combined over the groups (inverse normal method, Liptak)"
		di
		di as txt "{hline 13}{c TT}{hline 12}"
		di as txt %12s "Statistic" " {c |}" %12s "Combined P"
		di as txt "{hline 13}{c +}{hline 12}"
		foreach s of local stats {
			local z 0
			forvalues g = 1/`G' {
				local pp = min(max(`p`g'_`s'', 1e-6), 1 - 1e-6)
				local z = `z' + invnormal(1 - `pp')
			}
			local pc = 1 - normal(`z' / sqrt(`G'))
			di as txt %12s proper("`s'") " {c |}" as res %12.3f `pc'
			return scalar p_`s' = `pc'
		}
		di as txt "{hline 13}{c BT}{hline 12}"
	}
end

