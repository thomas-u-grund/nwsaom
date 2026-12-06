*! version 1.11.1  06dec2026 nwcommands: multi-group meta-analysis of separate nwsaom fits (RSiena's siena08)
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
/*
	nwsaom_meta -- combine the estimates of the same nwsaom model fitted to several networks (groups), as RSiena's siena08
	(Snijders & Baerveldt 2003): for every effect the IWLS random-effects mean, the t test, Fisher's combination of one-sided tests, the
	heterogeneity test, and the maximum likelihood mean and between-group standard deviation with profile-likelihood intervals.
	The fits are given as stored estimates (estimates store). Mata functions: unw_saom.do (SaomMeta*).
*/
program nwsaom_meta, rclass
	version 14
	_nwsaom_libcheck
	syntax namelist(min=2) [, BOUND(real 10) ALPHA(real 0.05) MAXIT(integer 20) RATES NOTABLE PLOT NAME(string) SAVing(string) EXPort(string asis) *]
	local __gopts `"`options'"'
	// the plot options need the shared graph helper of the core (3.29.0 or later); without them the command works with an older core
	if "`plot'" != "" | `"`name'`saving'`export'`__gopts'"' != "" {
		capture _nw_gfinish version
		if _rc | r(api) < 1 {
			di as err `"{p 0 0 2}nwsaom meta, plot needs nwcommands 3.29.0 or later (the installed core is older). Update: {stata ado update nwcommands:ado update nwcommands}, or run nwinstall.{p_end}"'
			exit 199
		}
		_nw_gfinish check, plot(`plot') name(`"`name'"') saving(`"`saving'"') export(`"`export'"') gopts(`"`__gopts'"') default(meta) cmd(nwsaom meta)
		local name `"`r(name)'"'
		local saving `"`r(saving)'"'
	}
	if `alpha' <= 0 | `alpha' >= 1 {
		di "{err}{bf:alpha()} must be between 0 and 1."
		error 198
	}
	local ng : word count `namelist'
	tempname B SE R b V names0
	local first 1
	local k 0
	foreach nm of local namelist {
		capture quietly estimates restore `nm'
		if _rc {
			di "{p 0 0 2}{err}stored estimates {bf:`nm'} not found (use {bf:estimates store `nm'} after each {bf:nwsaom} fit).{p_end}"
			error 111
		}
		matrix `b' = e(b)
		matrix `V' = e(V)
		local cn : colnames `b'
		local nb = colsof(`b')
		matrix `SE' = J(1, `nb', .)
		forvalues j = 1/`nb' {
			matrix `SE'[1, `j'] = sqrt(`V'[`j', `j'])
		}
		if "`rates'" != "" {
			capture confirm matrix e(rates)
			if !_rc {
				tempname rt rts
				matrix `rt' = e(rates)
				// the standard errors of the rates are in e(rates_se) (not a second row of e(rates)); missing when not available
				capture confirm matrix e(rates_se)
				if !_rc matrix `rts' = e(rates_se)
				else matrix `rts' = J(1, colsof(`rt'), .)
				local np = colsof(`rt')
				forvalues j = 1/`np' {
					matrix `b' = `b', `rt'[1, `j']
					matrix `SE' = `SE', `rts'[1, `j']
					local cn "`cn' rate_period`j'"
				}
				local nb = colsof(`b')
			}
			else {
				// a two-wave fit with wave1()/wave2() stores its one rate as the scalars e(rate) and e(rate_se): the same rate_period1 row
				capture confirm scalar e(rate)
				if !_rc {
					local __rse = .
					capture confirm scalar e(rate_se)
					if !_rc local __rse = e(rate_se)
					matrix `b' = `b', e(rate)
					matrix `SE' = `SE', `__rse'
					local cn "`cn' rate_period1"
					local nb = colsof(`b')
				}
				else di as text "{p 0 0 2}note: {bf:`nm'} has no rate parameters (no e(rates) or e(rate)); it adds no rate rows.{p_end}"
			}
		}
		if `first' {
			matrix `B' = `b'
			matrix `R' = `SE'
			local names0 "`cn'"
			local nb0 = `nb'
			local first 0
		}
		else {
			if `nb' != `nb0' | "`cn'" != "`names0'" {
				di "{p 0 0 2}{err}the fits must have the same effects in the same order; {bf:`nm'} differs from {bf:`: word 1 of `namelist''}.{p_end}"
				error 198
			}
			matrix `B' = `B' \ `b'
			matrix `R' = `R' \ `SE'
		}
	}
	tempname M
	mata: st_matrix("`M'", SaomMeta(st_matrix("`B'"), st_matrix("`R'"), `bound', `alpha', `maxit'))
	local rn ""
	foreach c of local names0 {
		local c = subinstr("`c'", ".", "_", .)
		local rn "`rn' `c'"
	}
	matrix rownames `M' = `rn'
	// the group results carry the names of the stored estimates (rows) and of the effects (columns)
	matrix rownames `B' = `namelist'
	matrix rownames `R' = `namelist'
	matrix colnames `B' = `rn'
	matrix colnames `R' = `rn'
	matrix colnames `M' = n_used corr corr_p iwls_mean iwls_se iwls_t iwls_p iwls_sd Tsq Tsq_p Q Q_p ml_mean ml_se mu_lo mu_hi ml_sd sd_lo sd_hi fisher_right fisher_right_p fisher_left fisher_left_p level
	if "`notable'" == "" {
		* Stata-style layout: a header block (label = value) and four tables of one width (78 characters)
		local ci "[`=strofreal(100*(1-`alpha'))'% conf. interval]"
		di
		di as text "Meta-analysis of separate fits" _col(49) "Number of fits" _col(67) "=" as result %10.0f `ng'
		di
		di as text "Estimates with a standard error of " as result `bound' as text " or more are excluded;"
		di as text "tests of the means use a t distribution with N-1 d.f."
		di
		di as text "{bf:IWLS estimates} (Snijders and Baerveldt 2003)"
		di as text "{hline 13}{c TT}{hline 64}"
		di as text %12s "Effect" " {c |}" %3s "N" %10s "Mean" %10s "Std. err." %9s "t" %8s "P>|t|" %8s "SD" %8s "Q" %8s "P>Q"
		di as text "{hline 13}{c +}{hline 64}"
		local i 0
		foreach c of local rn {
			local ++i
			di as text %12s abbrev("`c'", 12) " {c |}" as result %3.0f `M'[`i', 1] %10.4f `M'[`i', 4] %10.4f `M'[`i', 5] %9.2f `M'[`i', 6] %8.3f `M'[`i', 7] %8.4f `M'[`i', 8] %8.2f `M'[`i', 11] %8.3f `M'[`i', 12]
		}
		di as text "{hline 13}{c BT}{hline 64}"
		di
		di as text "{bf:Maximum likelihood under normality}: mean of the parameter"
		di as text "{hline 13}{c TT}{hline 64}"
		di as text %12s "Effect" " {c |}" %15s "Mean" %15s "Std. err." %34s "`ci'"
		di as text "{hline 13}{c +}{hline 64}"
		local i 0
		foreach c of local rn {
			local ++i
			di as text %12s abbrev("`c'", 12) " {c |}" as result %15.4f `M'[`i', 13] %15.4f `M'[`i', 14] %17.4f `M'[`i', 15] %17.4f `M'[`i', 16]
		}
		di as text "{hline 13}{c BT}{hline 64}"
		di
		di as text "{bf:Maximum likelihood under normality}: standard deviation between groups"
		di as text "{hline 13}{c TT}{hline 64}"
		di as text %12s "Effect" " {c |}" %15s "SD" %34s "`ci'"
		di as text "{hline 13}{c +}{hline 64}"
		local i 0
		foreach c of local rn {
			local ++i
			di as text %12s abbrev("`c'", 12) " {c |}" as result %15.4f `M'[`i', 17] %17.4f `M'[`i', 18] %17.4f `M'[`i', 19]
		}
		di as text "{hline 13}{c BT}{hline 64}"
		di
		di as text "{bf:Fisher's combination of one-sided tests} (chi-squared, 2N d.f.)"
		di as text "{hline 13}{c TT}{hline 64}"
		di as text %12s "" " {c |}" %32s "Right-sided" %32s "Left-sided"
		di as text %12s "Effect" " {c |}" %16s "chi2" %16s "Prob > chi2" %16s "chi2" %16s "Prob > chi2"
		di as text "{hline 13}{c +}{hline 64}"
		local i 0
		foreach c of local rn {
			local ++i
			di as text %12s abbrev("`c'", 12) " {c |}" as result %16.3f `M'[`i', 20] %16.3f `M'[`i', 21] %16.3f `M'[`i', 22] %16.3f `M'[`i', 23]
		}
		di as text "{hline 13}{c BT}{hline 64}"
		di as text "Correlations of estimates and standard errors are in {bf:r(meta)}."
	}
	if "`plot'" != "" {
		nwsaom_meta_plot, theta(`B') se(`R') bound(`bound') name(`name') saving(`saving') export(`export') `__gopts'
	}
	return matrix meta = `M'
	return matrix theta = `B'
	return matrix se = `R'
	return scalar groups = `ng'
end


// nwsaom meta, plot: RSiena's plot.sienaMeta. For every effect the estimates of the groups against their standard errors; the lines are
// estimate = +-1.96 standard errors, so a group outside them differs from 0 at the 5 percent level. Groups with a missing estimate or a
// standard error of bound() or more (the exclusion rule of the meta-analysis) are not drawn.
capture program drop nwsaom_meta_plot
program define nwsaom_meta_plot
	syntax , THETA(name) SE(name) BOUND(real) [NAME(string) SAVing(string) EXPort(string asis) *]
	local __opts `"`options'"'
	local cn : colnames `theta'
	local ne = colsof(`theta')
	local ng = rowsof(`theta')
	local graphs ""
	preserve
	quietly drop _all
	quietly set obs `ng'
	quietly gen double est = .
	quietly gen double se = .
	forvalues j = 1/`ne' {
		local nm : word `j' of `cn'
		forvalues i = 1/`ng' {
			quietly replace est = `theta'[`i', `j'] in `i'
			quietly replace se = `se'[`i', `j'] in `i'
		}
		quietly replace est = . if se >= `bound'
		quietly summarize se, meanonly
		if r(N) == 0 continue
		local smax = r(max) * 1.05
		quietly summarize est, meanonly
		local emax = max(abs(r(min)), abs(r(max)), 1.96 * `smax')
		local g "__nwsaom_mt`j'"
		quietly twoway (function y = 1.96 * x, range(0 `smax') lcolor(gs10) lpattern(dash)) (function y = -1.96 * x, range(0 `smax') lcolor(gs10) lpattern(dash)) ///
			(scatter est se, mcolor(black) msymbol(circle)), yline(0, lcolor(gs12)) xscale(range(0 `smax')) yscale(range(`=-`emax'' `emax')) ///
			xtitle("standard error") ytitle("estimate", size(small)) title("`nm'", size(medsmall)) legend(off) ylabel(, angle(horizontal) labsize(small)) ///
			name(`g', replace) nodraw
		local graphs "`graphs' `g'"
	}
	if "`graphs'" == "" {
		restore
		di as err "no effect has a group with a standard error below bound()"
		exit 498
	}
	_nw_gfinish title "Meta-analysis: estimates and standard errors of the groups", gopts(`"`__opts'"')
	local ttl `"`r(t)'"'
	local np : word count `graphs'
	graph combine `graphs', cols(`=min(`np', 3)') `ttl' note("dashed: estimate = +-1.96 standard errors", size(vsmall)) name(`name', replace) `__opts'
	foreach g of local graphs {
		capture graph drop `g'
	}
	restore
	_nw_gfinish save, name(`name') saving(`"`saving'"') export(`"`export'"')
end
