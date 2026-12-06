*! version 1.11.0  06dec2026 _nwsaom_nomiss - for the commands that cannot treat missing tie values: stop, never read them as no tie
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.

capture program drop _nwsaom_nomiss
program define _nwsaom_nomiss
	version 14
	syntax , NETOBJ(string) NAME(string) CMD(string) [TM(integer 0) ACTORMODE(integer 2)]
	mata: st_local("k", strofreal(sum(SaomDataMiss(`netobj', `tm', `actormode'))))
	if `k' > 0 {
		di "{p 0 0 2}{err}network {bf:`name'} has missing tie values (`k' ordered pairs). {bf:`cmd'} cannot treat missing ties. If you want to treat them as no tie, set them to 0 first ({help nwrecode}).{p_end}"
		error 416
	}
end
