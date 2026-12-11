*! version 1.14.0  11dec2026 _nwsaom_behshn - parses behshape() and behnet2() of nwsaom into behavior-effect tokens (nwsaom.ado is near Stata's size limit for one program)
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P.).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
* Called by nwsaom: _nwsaom_behshn, behshape(...) behnet2(...); returns r(beheff), the tokens sh<f>_<par> and bu<f>_<par>.
capture program drop _nwsaom_behshn
program define _nwsaom_behshn, rclass
	version 14
	syntax , [ BEHSHape(string) BEHNET2(string) ]
	local beheff ""
	// behshape(effect[:#] ...): RSiena's behavior shape effects (protocol 51): quad_cc quad_nc constant threshold:# simallnear:# simallfar:# avgroup[:#] totgroup[:#]
	local __shfam "quad_cc quad_nc constant threshold simallnear simallfar avgroup totgroup"
	foreach __t of local behshape {
		gettoken __f __pp : __t, parse(":")
		local __pp = subinstr("`__pp'", ":", "", 1)
		local __fi : list posof "`__f'" in __shfam
		if `__fi' == 0 {
			di "{p 0 0 2}{err}behshape(): `__t' is not an effect; effects: `__shfam' (threshold, simallnear, simallfar, avgroup, totgroup take :#).{p_end}"
			error 198
		}
		if "`__pp'" == "" {
			// RSiena's default parameters: simAllNear 2, simAllFar 4, avGroup / totGroup 1; the threshold has none
			if `__fi' == 4 {
				di "{err}behshape(threshold) needs the threshold, e.g. {bf:threshold:3}."
				error 198
			}
			else if `__fi' == 5 local __pp 2
			else if `__fi' == 6 local __pp 4
			else if inlist(`__fi', 7, 8) local __pp 1
			else local __pp 0
		}
		if "`__pp'" != "0" & !inlist(`__fi', 4, 5, 6, 7, 8) {
			di "{err}behshape(): `__f' takes no parameter."
			error 198
		}
		capture confirm integer number `__pp'
		if _rc | real("`__pp'") < 0 | real("`__pp'") > 99 {
			di "{err}behshape(): the parameter of `__f' must be an integer from 0 to 99."
			error 198
		}
		local beheff "`beheff' sh`=`__fi'-1'_`__pp'"
	}
	// behnet2(effect[:#] ...): further RSiena behavior effects of the network (protocol 55): indegavgroup[:#] indegtotgroup[:#] avaltcc totaltcc avinaltdist2nc totinaltdist2nc avtinaltdist2nc
	// totainaltdist2nc avinsimdist2 totinsimdist2 totgwdspffalt[:#] totgwdspfbalt[:#] totgwdspffaltnc[:#] totgwdspfbaltnc[:#] (the gwdsp parameter is RSiena's, default 69)
	local __bu_fam "indegavgroup indegtotgroup avaltcc totaltcc avinaltdist2nc totinaltdist2nc avtinaltdist2nc totainaltdist2nc avinsimdist2 totinsimdist2 totgwdspffalt totgwdspfbalt totgwdspffaltnc totgwdspfbaltnc varalt avsimvaralt behdensetriads simdensetriads"
	foreach __t of local behnet2 {
		gettoken __f __pp : __t, parse(":")
		local __pp = subinstr("`__pp'", ":", "", 1)
		local __fi : list posof "`__f'" in __bu_fam
		if `__fi' == 0 {
			di "{err}behnet2(): `__t' is not an effect; effects: `__bu_fam'."
			error 198
		}
		if "`__pp'" == "" {
			if inlist(`__fi', 1, 2) local __pp 1
			else if `__fi' >= 17 local __pp 5
			else if `__fi' >= 15 local __pp 0
			else if `__fi' >= 11 local __pp 69
			else local __pp 0
		}
		capture confirm integer number `__pp'
		if _rc | real("`__pp'") < 0 | real("`__pp'") > 99 {
			di "{err}behnet2(): the parameter of `__f' must be an integer from 0 to 99."
			error 198
		}
		local beheff "`beheff' bu`=`__fi'-1'_`__pp'"
	}
	return local beheff `beheff'
end
