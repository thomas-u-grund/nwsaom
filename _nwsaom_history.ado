*! version 1.15.0  12dec2026 _nwsaom_history - the relational history effect of nwsaom (history, historydecay(#), historystatic), split out of nwsaom.ado because Stata caps one ado program at about 141 KB of code
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
// One program (no sub-programs), so that c_local reaches nwsaom.
//   _nwsaom_history parse <options>   takes history, historygwesp(#), historydecay(#), historystatic, historybuild(#) and historysimweight(#) out of nwsaom's catch-all
//                                      options; sets the locals __ns_hist (the coefficient names) and options (the rest) in nwsaom
//   _nwsaom_history reg, n() w() m() f() u() o() i()   (decay, static, gwesp alpha, build, simweight: globals NWSAOM_HISTD / _HISTS / _HISTA /
//                                      _HISTB / _HISTW set by parse)
//                                      refuses the settings outside the first version's scope (f, o, i, see below), registers
//                                      the term (SaomRegHistory() in unw_saom.do builds the period-start memory matrices; the effect
//                                      itself, its statistic and its simulation, lives in native/saom_sim.c) and stops when no period
//                                      starts with memory (not identified). With the dynamic version and a decay > 0 the fit is
//                                      switched to unconditional estimation (sets the local unconditional in nwsaom).
// See docs/HISTORY_EFFECTS.md.
capture program drop _nwsaom_history
program _nwsaom_history
	version 14
	gettoken __sub 0 : 0, parse(" ,")
	if "`__sub'" == "parse" {
		local __h ""
		local __d ""
		local __s ""
		local __a ""
		local __b ""
		local __w ""
		local __rest ""
		while `"`0'"' != "" {
			gettoken __o 0 : 0, bind
			local __l = strlower(`"`__o'"')
			if "`__l'" == "history" local __h history
			else if "`__l'" == "historystatic" local __s historystatic
			else if substr("`__l'", 1, 13) == "historydecay(" & substr("`__l'", -1, 1) == ")" {
				local __d = substr("`__l'", 14, strlen("`__l'") - 14)
				capture confirm number `__d'
				if _rc | real("`__d'") < 0 {
					di "{err}{bf:historydecay()} must be a number >= 0 (the decay rate lambda; 0, the default, means no decay)."
					exit 198
				}
			}
			else if substr("`__l'", 1, 13) == "historybuild(" & substr("`__l'", -1, 1) == ")" {
				local __b = substr("`__l'", 14, strlen("`__l'") - 14)
				capture confirm number `__b'
				if _rc | real("`__b'") < 0 {
					di "{err}{bf:historybuild()} must be a number >= 0 (tau, the time scale of the duration weight 1 - exp(-d/tau); 0, the default, means no duration weight)."
					exit 198
				}
			}
			else if substr("`__l'", 1, 17) == "historysimweight(" & substr("`__l'", -1, 1) == ")" {
				local __w = substr("`__l'", 18, strlen("`__l'") - 18)
				capture confirm number `__w'
				if _rc | real("`__w'") < 0 | real("`__w'") > 1 {
					di "{err}{bf:historysimweight()} must be a number between 0 and 1 (the weight of the memory of ties that end in the simulation; 1, the default)."
					exit 198
				}
			}
			else if substr("`__l'", 1, 13) == "historygwesp(" & substr("`__l'", -1, 1) == ")" {
				local __a = substr("`__l'", 14, strlen("`__l'") - 14)
				capture confirm number `__a'
				if _rc | real("`__a'") <= 0 {
					di "{err}{bf:historygwesp()} must be a number > 0 (the GWESP decay alpha of the shared partners)."
					exit 198
				}
			}
			else local __rest `"`__rest' `__o'"'
		}
		if "`__h'`__a'" == "" & ("`__d'`__b'`__w'" != "" | "`__s'" != "") {
			di "{err}{bf:historydecay()}, {bf:historystatic}, {bf:historybuild()} and {bf:historysimweight()} need the effect {bf:history} or {bf:historygwesp()}."
			exit 198
		}
		c_local __ns_hist = strtrim("`__h'" + cond("`__a'" == "", "", " historygwesp"))
		global NWSAOM_HISTA = cond("`__a'" == "", ".", "`__a'")
		global NWSAOM_HISTH = ("`__h'" != "")
		global NWSAOM_HISTB = cond("`__b'" == "", "0", "`__b'")
		global NWSAOM_HISTW = cond("`__w'" == "", "1", "`__w'")
		global NWSAOM_HISTD = cond("`__d'" == "", "0", "`__d'")
		global NWSAOM_HISTS = ("`__s'" != "")
		c_local options `"`__rest'"'
		exit
	}
	if "`__sub'" != "reg" {
		di "{err}_nwsaom_history: unknown subcommand `__sub'"
		exit 198
	}
	syntax , N(integer) W(integer) M(integer) F(string) [ U(string) O(string) I(string) ]
	local d = $NWSAOM_HISTD
	local s = $NWSAOM_HISTS
	local a = $NWSAOM_HISTA
	local h = $NWSAOM_HISTH
	local b = $NWSAOM_HISTB
	local sw = $NWSAOM_HISTW
	// f: behavior(), two-mode, waves() (multi-wave), structural codes 10/11 as 0/1 digits; o: the other options outside the scope, run
	// together (empty = none given); i: interact(). Structural codes 10/11 (and structural(matname), converted to them) and groups() are
	// supported (the memory comes from the wave graphs, in which a structural one is a tie and a structural zero is not; with groups() from
	// each group's own waves, see SaomRegHistory()); groups() together with structural codes works (the store of the codes is in virtual waves, see SaomStructGroups()).
	if substr("`f'", 1, 1) == "1" | substr("`f'", 2, 1) == "1" | `"`o'"' != "" | strpos(`"`i'"', "history") {
		di "{p 0 0 2}{err}{bf:history} is not available with behavior(), ml, a non-directed (symmetric) or two-mode network, composition change (present(), joinat(), leaveat()), settings, gmm() or as a component of interact(): it covers one directed one-mode network, network-only, Method of Moments (also with structural codes 10/11 or groups()).{p_end}"
		exit 198
	}
	if substr("`f'", 3, 1) != "1" | `w' < 3 {
		di "{p 0 0 2}{err}{bf:history} is not identified with two waves: the memory comes from the observed waves before a period's start, so it needs {bf:waves()} with at least three waves.{p_end}"
		exit 498
	}
	mata: st_local("__nm", strofreal(SaomRegHistory(__nwsaom_last_M, `n', `w', `d', `s', `m', `h', `a', `b', `sw')))
	if `__nm' == 0 {
		di "{p 0 0 2}{err}{bf:history} (the memory network) is not identified: no dyad that is absent at the start of a period was observed as a tie at an earlier wave, so its target statistic is 0 in every period.{p_end}"
		exit 498
	}
	// with historysimweight(0) the dynamic memory is the period-start one (no time needed)
	if !`s' & `d' > 0 & `sw' > 0 & "`u'" == "" {
		di as text "{p 0 0 2}(the dynamic memory with historydecay() > 0 needs the time within the period: estimated unconditionally){p_end}"
		c_local unconditional unconditional
	}
end
