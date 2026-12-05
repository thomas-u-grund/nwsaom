*! version 1.10.2  01dec2026 _nwsaom_settings - option checks of the settings model (nwsaom, settings)
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P.).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
* Called by nwsaom with the option settings:
*   _nwsaom_settings check, [wave1() wave2() waves() and the options the settings model does not cover]
*       refuses the options outside the scope of the settings model; returns r(waves), the list of the waves
capture program drop _nwsaom_settings
program define _nwsaom_settings, rclass
	version 14
	gettoken sub 0 : 0, parse(" ,")
	syntax [, WAVE1(string) WAVE2(string) WAVES(string) ML(string) BEHAVIOR(string) RATECOV(string) BEHRATECOV(string) BEHRATE(string) ///
		SYMMETRIC(string) SYMTYPE(string) MISSNET(string) MISSBEH(string) PRESENT(string) JOINAT(string) LEAVEAT(string) STRUCTURAL(string) ///
		GROUPS(string) ENDOW(string) CREATION(string) ]
	local bad ""
	foreach o in ml behavior ratecov behratecov behrate symmetric symtype missnet missbeh present joinat leaveat structural groups endow creation {
		if `"``o''"' != "" local bad "`bad' `o'"
	}
	if "`bad'" != "" {
		di "{p 0 0 2}{err}the settings model (option {bf:settings}, RSiena's createSettings) does not combine with `bad'.{p_end}"
		exit 198
	}
	if "`waves'" != "" {
		if "`wave1'`wave2'" != "" {
			di "{p 0 0 2}{err}specify either {bf:wave1()}/{bf:wave2()} or {bf:waves()}, not both.{p_end}"
			exit 198
		}
		return local waves "`waves'"
	}
	else {
		if "`wave1'" == "" | "`wave2'" == "" {
			di "{p 0 0 2}{err}options {bf:wave1()} and {bf:wave2()} are both required together - or use {bf:waves()}.{p_end}"
			exit 198
		}
		return local waves "`wave1' `wave2'"
	}
end
