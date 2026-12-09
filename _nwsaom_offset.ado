*! version 1.12.1  09dec2026 _nwsaom_offset - the algorithm options noallowonly, maxdegree(), behmodeltype() and RSiena's Offset (offset(#)): checks and globals
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
* RSiena's Offset is a fixed value added to the log-odds of the alter's confirmation in the non-directed model type 3 (symtype(confirmation)).
* (RSiena 1.6.14 documents it for the universal setting steps of the settings model as well, but there it has no effect: the simulated statistics
* are identical for offsets 0, 50 and -50, dev/saom_offset.R; nwsaom refuses it with settings.) Called by nwsaom:
*   _nwsaom_offset, offset(#) maxdegree(#) noallowonly(string) behmodeltype(string) behavior(string) settings(on) symtype(string) symmetric(on) ml(on) gmm(string) groups(string)
capture program drop _nwsaom_offset
program define _nwsaom_offset
	version 14
	syntax , OFFSET(real) MAXDEGREE(integer) [NOALLOWONLY(string) SETTINGS(string) BEHMODELTYPE(string) BEHAVIOR(string) SYMTYPE(string) SYMMETRIC(string) ML(string) GMM(string) GROUPS(string)]
	global NWSAOM_NOALLOWONLY "`noallowonly'"
	global NWSAOM_MAXDEG ""
	if `maxdegree' != 0 {
		// RSiena's MaxDegree (sienaModelCreate): the largest outdegree up to which a tie can be created, Method of Moments, directed one-mode network
		if `maxdegree' < 1 | "`ml'`gmm'`settings'`symmetric'`symtype'" != "" {
			di "{p 0 0 2}{err}maxdegree() must be a positive number and cannot be combined with ml, gmm(), settings, symmetric or symtype() (RSiena: MaxDegree and maxlike are incompatible).{p_end}"
			error 198
		}
		global NWSAOM_MAXDEG "`maxdegree'"
	}
	// RSiena's behModelType: 1 = standard (the behavior stays within its range), 2 = absorbing boundaries; one value per behavior, as a bit mask for the plugin
	global NWSAOM_BEHABS ""
	if "`behmodeltype'" != "" {
		local nb = 1 + (length(`"`behavior'"') - length(subinstr(`"`behavior'"', "|", "", .)))
		local mask 0
		local k 0
		foreach v of local behmodeltype {
			local ++k
			if !inlist("`v'", "1", "2") {
				di "{p 0 0 2}{err}behmodeltype() takes the values 1 (standard) and 2 (absorbing boundaries), one per behavior.{p_end}"
				error 198
			}
			if "`v'" == "2" local mask = `mask' + 2^(`k' - 1)
		}
		if "`behavior'" == "" | `k' != `nb' | "`ml'`gmm'`groups'`settings'" != "" {
			di "{p 0 0 2}{err}behmodeltype() needs behavior() and one value per behavior (`nb'); not with ml, gmm(), groups() or settings.{p_end}"
			error 198
		}
		if `mask' > 0 global NWSAOM_BEHABS "`mask'"
	}
	global NWSAOM_OFFSET ""
	if `offset' == 0 exit
	local st = lower("`symtype'")
	local conf = ("`symmetric'`symtype'" != "") & inlist("`st'", "confirmation", "3")
	if "`settings'" != "" {
		di "{p 0 0 2}{err}offset() is not available with {bf:settings}: RSiena documents its Offset for the settings model, but siena07 ignores it there (the simulated statistics do not change).{p_end}"
		error 198
	}
	if !`conf' {
		di "{p 0 0 2}{err}offset() is RSiena's Offset: a fixed value added to the log-odds of the alter's confirmation in a non-directed relation of model type 3; it needs {bf:symmetric symtype(confirmation)}.{p_end}"
		error 198
	}
	if "`ml'`gmm'`groups'" != "" {
		di "{p 0 0 2}{err}offset() is available for the Method of Moments of a single group only (not with {bf:ml}, {bf:gmm()} or {bf:groups()}).{p_end}"
		error 198
	}
	global NWSAOM_OFFSET "`offset'"
end
