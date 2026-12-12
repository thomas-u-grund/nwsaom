*! version 1.15.0  12dec2026 _nwsaom_structural - structural zeros and ones (the codes 10 and 11 in the wave networks, as RSiena): build the per-wave sets, refuse the combinations that are not implemented
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
* Called by nwsaom after the wave graphs are built (the codes were recorded by SaomStructFix() while the graphs were built):
*   _nwsaom_structural build, nodes() nwaves() hasmissnet() tm() ml() symmetric() symtype() groups() behavior() structural()
* The state is the Mata external __nwsaom_sset (see unw_saom_struct.do); SaomRatesReset() removes it at the start and the end of every nwsaom call.
capture program drop _nwsaom_structural
program define _nwsaom_structural, rclass
	version 14
	gettoken sub 0 : 0, parse(" ,")
	if "`sub'" == "build" {
		_nwsaom_structural_build `0'
		exit
	}
	if "`sub'" == "mlgate" {
		_nwsaom_structural_mlgate `0'
		exit
	}
	di "{err}_nwsaom_structural: unknown subcommand `sub'"
	error 198
end

capture program drop _nwsaom_structural_build
program define _nwsaom_structural_build
	version 14
	syntax , [USTRUCT(string)] NODES(integer) NWAVES(integer) HASMISSNET(integer) TM(integer) [ML(string) SYMMETRIC(string) SYMTYPE(string) GROUPS(string) BEHAVIOR(string) STRUCTURAL(string) MB(string) RATE(string)]
	// the combinations that are not supported yet
	local bad ""
	if "`ml'" != "" & (`tm' | "`symmetric'`symtype'" != "" | `hasmissnet' | "`groups'" != "") {
		// maximum likelihood (and Bayes after the fit) with the codes: a directed one-mode network without missing network data
		if `tm' local bad "`bad' ml (two-mode network)"
		else if "`symmetric'`symtype'" != "" local bad "`bad' ml (non-directed network)"
		else if `hasmissnet' local bad "`bad' ml (missing network data)"
		else local bad "`bad' ml (groups())"
	}
	if "`structural'" != "" & !(`tm' & "`structural'" == "__nwsaom_tm_structmat") local bad "`bad' structural()"
	if "`bad'" != "" {
		di "{p 0 0 2}{err}structural zeros and ones (the codes 10 and 11 in the wave networks) are not implemented together with:`bad'.{p_end}"
		error 198
	}
	// structural(matname), the older way: converted to the per-wave lists of the codes (the value of a marked dyad is the value of the data)
	if "`ustruct'" != "" {
		di as txt "{p 0 0 2}(note: structural(matname) is deprecated; it is replaced by the codes 10 and 11 in the wave networks and converted to them here){p_end}"
		local ptrs ""
		forvalues w = 1/`nwaves' {
			local ptrs "`ptrs'`=cond(`w' > 1, ",", "")'&__nwsaom_last_G`w'"
		}
		mata: SaomStructFromMask("`ustruct'", (`ptrs'), `nodes')
	}
	// missing data: a dyad that is missing at a wave takes the structural code of the previous wave (RSiena)
	if `hasmissnet' {
		forvalues w = 2/`nwaves' {
			mata: SaomStructCarry(`w', __ns_missnet_w`w', `nodes')
		}
	}
	if "`symmetric'`symtype'" != "" {
		mata: st_local("symbad", strofreal(SaomStructSymCheck(`nwaves', `nodes')))
		if `symbad' {
			di "{p 0 0 2}{err}in a non-directed relation the structural codes (10 and 11) must be given for both directions of a dyad, with the same value (wave `symbad' has a code that is not mirrored); RSiena would treat the network as directed.{p_end}"
			error 198
		}
	}
	mata: SaomStructBuild(`nwaves', `nodes')
end

* The gate of nwsaom ml and nwsaom bayes after a fit with the codes 10 and 11: what is covered (a directed one-mode network, no missing data; behavior as without codes)
capture program drop _nwsaom_structural_mlgate
program define _nwsaom_structural_mlgate
	version 14
	syntax , WHAT(string) [MLMISS(string)]
	if `"`e(twomode)'"' == "1" | `"`e(symtype)'"' != "" | `"`e(groupvar)'"' != "" | "`mlmiss'" == "1" {
		di as err "{p 0 0 2}`what' with structural zeros and ones (the codes 10 and 11 in the wave networks) covers a directed one-mode network without missing data, without {bf:groups()}; it is not implemented for a two-mode or a non-directed network, with missing data, or with {bf:groups()}.{p_end}"
		exit 198
	}
end
