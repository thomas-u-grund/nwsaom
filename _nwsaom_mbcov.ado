*! version 1.14.0  11dec2026 _nwsaom_mbcov - covariate effects of the behaviors of nwsaom: slots and effect tokens (nwsaom.ado is near Stata's size limit for one program)
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P.).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
* Called by nwsaom with the covariate tokens of a behavior (from:var, avxalt:var, avsamexalt:var, totxalt:var, totsamexalt:var, family:var; see _nwsaom_mbparse):
*   tokens() alone         : r(vars) = the covariates of the tokens, in order, without repeats
*   tokens() and slots()   : r(beheff) = the behavior-effect tokens (effcov<slot>, avxalt<slot>, ..., bs<family>_<slot>) of the covariates in the slot table `slots'
*   check                  : stop with a clear message when the native plugin is too old for covariate effects of later behaviors or more than 8 covariates
capture program drop _nwsaom_mbcov
program define _nwsaom_mbcov, rclass
	version 14
	syntax , [ TOKens(string) SLOTs(string) CHECK LATER NCOV(integer 0) ]
	if "`check'" != "" {
		local __v = 0
		capture mata: st_local("__v", strofreal(SaomNativePluginVersion()))
		if `__v' < 431 {
			if "`later'" != "" di "{p 0 0 2}{err}covariate effects of the behaviors after the first need the native plugin of this release (update nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)).{p_end}"
			else di "{p 0 0 2}{err}more than 8 different covariates of behavior effects need the native plugin of this release (update nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)).{p_end}"
			error 198
		}
		exit
	}
	local bxfam "avxinalt totxinalt avxrecalt totxrecalt avsamexinalt totsamexinalt avsamexrecalt totsamexrecalt avaltsamex totaltsamex avrecaltsamex totrecaltsamex avaltaltx avsimaltx totsimaltx minxalt maxxalt degabscontrx degposcontrx degnegcontrx avxaltdist2 totxaltdist2 avtxaltdist2 totaxaltdist2 avxinaltdist2 totxinaltdist2 avtxinaltdist2 totaxinaltdist2 avsimegox totsimegox avaltegox totaltegox"
	local vars ""
	local out ""
	foreach t of local tokens {
		gettoken f v : t, parse(":")
		local v = subinstr("`v'", ":", "", 1)
		local vars "`vars' `v'"
		if "`slots'" != "" {
			local sl : list posof "`v'" in slots
			if `sl' == 0 {
				di "{err}covariate `v' has no slot."
				error 198
			}
			if "`f'" == "from" local out "`out' effcov`sl'"
			else if inlist("`f'", "avxalt", "avsamexalt", "totxalt", "totsamexalt") local out "`out' `f'`sl'"
			else {
				local fi : list posof "`f'" in bxfam
				local out "`out' bs`=`fi'-1'_`sl'"
			}
		}
	}
	local vars : list uniq vars
	return local vars `vars'
	return local beheff `out'
end
