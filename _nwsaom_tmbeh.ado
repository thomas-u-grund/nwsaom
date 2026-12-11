*! version 1.14.0  11dec2026 _nwsaom_tmbeh - a behavior of the second node set (the events) of a two-mode network
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
* RSiena accepts sienaDependent(type = "behavior", nodeSet = <second node set>) next to a two-mode network: the events change their behavior, the actors change
* their ties to the events. The behavior is recognised from the data: the values of the first wave are missing for every actor and not for every event.
*   _nwsaom_tmbeh detect, netobj() actormode() behavior() nodes() newvars() mb()
*       sets in the caller: __ns_tmbehB (1 when the behavior belongs to the events) and, then, behavior (the waves' variables with placeholder values for the actors)
*   _nwsaom_tmbeh check, ...   refuses what RSiena does not offer for such a behavior
capture program drop _nwsaom_tmbeh
program define _nwsaom_tmbeh
	version 14
	gettoken sub 0 : 0, parse(" ,")
	if "`sub'" == "detect" {
		syntax , NETOBJ(string) ACTORMODE(integer) BEHavior(string) NODES(integer) NEWvars(string) NWAVES(integer) MB(integer)
		c_local __ns_tmbehB 0
		if `: word count `behavior'' != `nwaves' exit
		foreach v of local behavior {
			capture confirm numeric variable `v'
			if _rc exit
		}
		mata: st_local("isb", strofreal(SaomTmBehDetect(`netobj', `actormode', tokens(st_local("behavior")), `nodes')))
		if !`isb' exit
		if `mb' {
			di "{p 0 0 2}{err}a behavior of the events of a two-mode network cannot be combined with several co-evolving behaviors.{p_end}"
			exit 198
		}
		mata: SaomTmBehFill(`netobj', `actormode', tokens(st_local("behavior")), tokens(st_local("newvars")), `nodes')
		c_local __ns_tmbehB 1
		c_local behavior "`newvars'"
		exit
	}
	if "`sub'" == "check" {
		syntax , [AVALT(string) AVSIM(string) BEHSIM(string) BEHEGOX(string) BEHEFF(string) NETBEH(string)]
		mata: __nwsaom_tm_behB = 1
		local n 0
		if "`avalt'" != "" local n "avalt"
		if "`avsim'" != "" local n "avsim"
		if "`behsim'" != "" local n "behsim"
		if "`behegox'" != "" local n "behegox/behegoplusalt"
		if "`beheff'" != "" local n "beheff/behfrom/behw/tvbehw/behnet2/behavxalt"
		if "`n'" != "0" {
			di "{p 0 0 2}{err}{bf:`n'} is not available for a behavior of the events of a two-mode network: as in RSiena, the behavior of the second node set has the effects {bf:linear}, {bf:quadratic}, {bf:behshape()}, {bf:behx()} (and their endowment/creation versions) and the network effects {bf:behaltx} and {bf:netbeh(altsqx)}.{p_end}"
			exit 198
		}
		foreach e of local netbeh {
			if "`e'" != "altsqx" {
				di "{p 0 0 2}{err}netbeh(`e') is not available for a behavior of the events of a two-mode network (available: altsqx; {bf:behaltx}).{p_end}"
				exit 198
			}
		}
		exit
	}
	di "{err}_nwsaom_tmbeh: unknown subcommand"
	exit 198
end
