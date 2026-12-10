*! version 1.13.0  10dec2026 _nwsaom_rmopts - rmoptions(): the algorithm controls of the Robbins-Monro estimation (RSiena's sienaAlgorithmCreate arguments)
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
* Called by nwsaom with the text of rmoptions(): checks it and sets the global NWSAOM_RMOPT read by the estimator (SaomRMOpts() in unw_saom.do):
* nsub n2start reduceg truncation doubleaveraging diagonalize standardizevar (n2start . = RSiena's default). Always clears the global first.
capture program drop _nwsaom_rmopts
program define _nwsaom_rmopts
	version 14
	syntax [, OPTS(string) ML(string) GMM(string)]
	global NWSAOM_RMOPT ""
	if `"`opts'"' == "" exit
	local __rm_ml "`ml'`gmm'"
	local 0 `", `opts'"'
	syntax [, NSUB(integer 4) N2start(string) REDUCEg(real 0.5) TRUNCation(real 5) DOUBLEAveraging(integer 0) DIAGonalize(real 0.2) STANDARDIZEVar(integer 1)]
	if "`__rm_ml'" != "" {
		di "{p 0 0 2}{err}rmoptions() controls the Robbins-Monro algorithm of the Method of Moments; it is not available with {bf:ml} or {bf:gmm()}.{p_end}"
		error 198
	}
	if `nsub' < 1 {
		di "{err}rmoptions(): nsub() must be 1 or more."
		error 198
	}
	if "`n2start'" != "" {
		capture confirm integer number `n2start'
		if _rc | real("`n2start'") < 1 {
			di "{err}rmoptions(): n2start() must be an integer, 1 or more."
			error 198
		}
	}
	if `reduceg' <= 0 {
		// RSiena: "This is not allowed; changed to 0.2."
		di "{txt}rmoptions(): reduceg() must be positive; changed to 0.2, as RSiena."
		local reduceg 0.2
	}
	if `truncation' <= 0 {
		di "{err}rmoptions(): truncation() must be positive."
		error 198
	}
	if `doubleaveraging' < 0 {
		di "{err}rmoptions(): doubleaveraging() must be 0 or more."
		error 198
	}
	if `diagonalize' < 0 local diagonalize 0
	if `diagonalize' > 1 local diagonalize 1
	if `diagonalize' >= 0.9999 {
		di "{p 0 0 2}{err}rmoptions(): diagonalize() of 1 (RSiena's purely diagonal update) is not available; use a value below 1.{p_end}"
		error 198
	}
	if !inlist(`standardizevar', 0, 1) {
		di "{err}rmoptions(): standardizevar() must be 0 or 1."
		error 198
	}
	local n2s = cond("`n2start'" == "", ".", "`n2start'")
	global NWSAOM_RMOPT "`nsub' `n2s' `reduceg' `truncation' `doubleaveraging' `diagonalize' `standardizevar'"
end
