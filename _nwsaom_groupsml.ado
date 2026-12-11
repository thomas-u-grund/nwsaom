*! version 1.14.0  11dec2026 _nwsaom_groupsml: helpers of nwsaom ml and nwsaom bayes after a fit with groups() (kept out of nwsaom.ado, whose size is at Stata's limit)
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
/* check: the group tables of the last fit are still there (they are kept when the fit ends). */
capture program drop _nwsaom_groupsml
program define _nwsaom_groupsml
	syntax , CHECK [BEHavior]
	mata: st_numscalar("__nwsaom_g_n", rows(SaomGroupsKept("groupid")))
	if scalar(__nwsaom_g_n) == 0 {
		scalar drop __nwsaom_g_n
		di as err "{p 0 0 2}the group tables of the nwsaom fit are no longer available; rerun the fit with groups().{p_end}"
		exit 498
	}
	scalar drop __nwsaom_g_n
	if "`behavior'" != "" {
		mata: st_numscalar("__nwsaom_g_pv", SaomNativePluginVersion())
		if scalar(__nwsaom_g_pv) < 417 {
			scalar drop __nwsaom_g_pv
			di as err "{p 0 0 2}ml and bayes with groups() and a co-evolving behavior need a newer native plugin (update nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)).{p_end}"
			exit 198
		}
		scalar drop __nwsaom_g_pv
	}
end
