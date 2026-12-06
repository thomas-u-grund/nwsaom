*! version 1.11.1  06dec2026 _nwsaom_defparm - effect parameters with RSiena's default: a bare option (gwesp) or name(default) takes RSiena's default value
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
* Called by nwsaom with the command line (after the comma): returns the line in r(line) with every top-level
*   gwesp  gwespfb gwespbf gwespbb gwesprr gwdspff gwdspfb   -> name(.69)   (RSiena parameter 69)
*   outtrunc outmore outthreshold outinv outsqinv           -> name(1)     (RSiena parameter 1)
*   avdeg                                                   -> name(2)     (RSiena parameter 2)
* written without a value, or as name(default), replaced by the value; everything else (including words inside parentheses, as in endow(gwesp)) is left alone.
capture program drop _nwsaom_defparm
program define _nwsaom_defparm, rclass
	version 14
	local line `"`0'"'
	local names "gwesp gwespfb gwespbf gwespbb gwesprr gwdspff gwdspfb outtrunc outmore outthreshold outinv outsqinv avdeg"
	local vals ".69 .69 .69 .69 .69 .69 .69 1 1 1 1 1 2"
	local out ""
	local rest `"`line'"'
	local changed 0
	while `"`rest'"' != "" {
		gettoken tok rest : rest, parse(" ,") bind
		local new `"`tok'"'
		local k : list posof `"`tok'"' in names
		if `k' > 0 {
			local nx = substr(ltrim(`"`rest'"'), 1, 1)
			if `"`nx'"' != "(" {
				local new "`tok'(`: word `k' of `vals'')"
				local changed 1
			}
		}
		else {
			local p = strpos(`"`tok'"', "(")
			if `p' > 1 & substr(`"`tok'"', -1, 1) == ")" {
				local nm = substr(`"`tok'"', 1, `p' - 1)
				local k : list posof "`nm'" in names
				if `k' > 0 {
					local inner = strtrim(substr(`"`tok'"', `p' + 1, strlen(`"`tok'"') - `p' - 1))
					if "`inner'" == "default" {
						local new "`nm'(`: word `k' of `vals'')"
						local changed 1
					}
				}
			}
		}
		local out `"`out' `new'"'
	}
	return scalar changed = `changed'
	return local line `"`=ltrim(`"`out'"')'"'
end
