*! version 1.15.0  12dec2026 _nwsaom_mlmiss - missing data under maximum likelihood and Bayes: checks the fit and tells the caller
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
* Sets the caller's local __nsm_mlmiss to 1 when the last fit has missing tie or behavior values that the chain has to carry (the masks of the fit are
* the Mata matrices __ns_missnet_w#, the vectors __ns_missbeh_w#); refuses the cases the chain does not cover.
capture program drop _nwsaom_mlmiss
program define _nwsaom_mlmiss
	version 14
	syntax , MN(integer) SYMval(integer)
	c_local __nsm_mlmiss ""
	if `"`e(missnet)'`e(missbeh)'"' == "" exit
	if `mn' {
		// nwsaom multinet: the masks of the missing tie values (waves of both networks) and the indicators of the missing behavior values
		mata: st_local("__nsm_have", strofreal((`"`e(missnet)'"' == "" | findexternal("__nwsaom_mn_mp1") != NULL | findexternal("__nwsaom_mn_mp2") != NULL) & (`"`e(missbeh)'"' == "" | findexternal("__nwsaom_mn_Miss") != NULL)))
		if `__nsm_have' != 1 {
			di as err "{p 0 0 2}the missing-data masks of the fit are no longer available; fit the model again.{p_end}"
			exit 498
		}
		c_local __nsm_mlmiss "1"
		exit
	}
	if `symval' == 4 {
		di as err "{p 0 0 2}maximum likelihood and Bayesian estimation do not cover missing data in a non-directed network.{p_end}"
		exit 198
	}
	mata: st_local("__nsm_have", strofreal(findexternal("__ns_missnet_w1") != NULL | findexternal("__ns_missbeh_w1") != NULL))
	if `__nsm_have' != 1 {
		di as err "{p 0 0 2}the missing-data masks of the fit are no longer available; fit the model again.{p_end}"
		exit 498
	}
	c_local __nsm_mlmiss "1"
end
