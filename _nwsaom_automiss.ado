*! version 1.10.2  01dec2026 _nwsaom_automiss - missing values of the data are treated as missing (as RSiena treats NA)
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
* Looks for missing tie values in the wave networks and for missing values in the behavior variables. When there are
* any, the caller's missnet() and missbeh() are filled in, so that the estimator imputes and masks them:
*   ties      missnet() gets the placeholder _nwdata for every wave (when the user gave no matrices); the Mata matrices
*             __ns_datamiss_w1, ... hold the missing dyads of the data and are added to the user's matrices, if any;
*   behavior  the variables named in newvars() are created as 0/1 indicators (1 = missing in the data, or marked by
*             the user's missbeh() variable) and missbeh() is set to them.
* With complete data nothing is changed.

capture program drop _nwsaom_automiss
program define _nwsaom_automiss
	version 14
	syntax , NWAVES(integer) NODES(integer) NETOBJS(string) TM(integer) [NONETS ACTORMODE(integer 2) MISSNET(string) MISSBEH(string) BEHavior(string) NEWvars(string) MBVARS(string) ML(string)]
	local any = 0
	local counts ""
	if "`nonets'" == "" forvalues w = 1/`nwaves' {
		local obj : word `w' of `netobjs'
		capture mata: mata drop __ns_datamiss_w`w'
		mata: __ns_datamiss_w`w' = SaomDataMiss(`obj', `tm', `actormode')
		mata: st_local("k", strofreal(sum(__ns_datamiss_w`w')))
		local counts "`counts' `k'"
		if `k' > 0 local any = 1
	}
	if `any' {
		di "{p 0 6 2}{txt}note: the networks have missing tie values (wave 1, 2, ...: {res}`=strtrim("`counts'")'{txt} ordered pairs). They are treated as missing, as in RSiena and as with {bf:missnet()}: imputed for the simulation and left out of the statistics. To treat them as no tie, set them to 0 before the fit ({help nwrecode}).{p_end}"
		if "`missnet'" == "" {
			local missnet ""
			forvalues w = 1/`nwaves' {
				local missnet "`missnet' _nwdata"
			}
			c_local missnet "`=strtrim("`missnet'")'"
		}
	}

	// the behaviors after the first one (several co-evolving behaviors) cannot be missing
	foreach v of local mbvars {
		quietly count if missing(`v') in 1/`nodes'
		if r(N) > 0 {
			di "{p 0 0 2}{err}behavior variable {bf:`v'} has missing values. A model with several co-evolving behaviors cannot treat missing values yet.{p_end}"
			error 416
		}
	}
	local anyb = 0
	local counts ""
	local nb : word count `behavior'
	if `nb' == `nwaves' {
		forvalues w = 1/`nwaves' {
			local v : word `w' of `behavior'
			confirm numeric variable `v'
			local m : word `w' of `missbeh'
			local marked ""
			if "`m'" != "" {
				capture confirm numeric variable `m'
				if !_rc local marked "& `m' != 1"
			}
			quietly count if missing(`v') `marked' in 1/`nodes'
			local counts "`counts' `r(N)'"
			if r(N) > 0 local anyb = 1
		}
	}
	if `anyb' {
		local nm : word count `missbeh'
		if `nm' != 0 & `nm' != `nwaves' exit
		local mbl ""
		forvalues w = 1/`nwaves' {
			local v : word `w' of `behavior'
			local new : word `w' of `newvars'
			local m : word `w' of `missbeh'
			if "`m'" != "" {
				capture assert inlist(`m', 0, 1) in 1/`nodes'
				if _rc {
					di "{p 0 0 2}{err}option {bf:missbeh()} variables must be coded 0/1 (0=observed, 1=missing) - `m' has a value outside {0,1}.{p_end}"
					error 198
				}
				quietly generate byte `new' = (`m' == 1 | missing(`v')) in 1/`nodes'
			}
			else quietly generate byte `new' = missing(`v') in 1/`nodes'
			quietly replace `new' = 0 if missing(`new')
			local mbl "`mbl' `new'"
		}
		c_local missbeh "`=strtrim("`mbl'")'"
		di "{p 0 6 2}{txt}note: the behavior has missing values (wave 1, 2, ...: {res}`=strtrim("`counts'")'{txt} actors). They are treated as missing, as in RSiena and as with {bf:missbeh()}.{p_end}"
	}
	// for e(missnet)/e(missbeh) (_nwsaom_epost): nwsaom bayes, ml and estat importance refuse a fit with missing data
	scalar __nwsaom_am_net = `any'
	scalar __nwsaom_am_beh = `anyb'
	if (`any' | `anyb') {
		if "`ml'" != "" {
			di "{p 0 0 2}{err}maximum likelihood estimation cannot treat missing values. Use the default method of moments.{p_end}"
			error 416
		}
		di "{p 6 6 2}{txt}(If a message below says that something cannot be combined with {bf:missnet()} or {bf:missbeh()}, these missing values are the reason.){p_end}"
	}
end
