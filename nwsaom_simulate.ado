*! version 1.15.0  12dec2026 nwcommands: nwsaom simulate (simulation-only mode)
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
/*
	nwsaom simulate, <the model options of nwsaom> theta(#...) [behtheta(#...)] rates(#...) [ratesbeh(#...)]
		[nsim(#) seed(#) generate(stub)]

	Simulates a stochastic actor-oriented model at parameters chosen by the
	user, without estimating anything (RSiena's siena07 with simOnly = TRUE).
	The model is specified exactly as in nwsaom (waves, effects, covariates, behavior(), ...);
	theta() gives one coefficient per network effect in the order of the effect
	options, behtheta() one per behavior effect, rates() the rate of every
	period (one value per inter-wave period), ratesbeh() the behavior rates.

	Implementation: the model is set up by an ordinary nwsaom call with every
	coefficient fixed (fix(_all)) at the chosen values and a very short run,
	so every data option nwsaom has is understood; estat simulate then
	simulates at the chosen coefficients and rates.
*/
capture program drop nwsaom_simulate
program define nwsaom_simulate, rclass
	_nwsaom_libcheck
	local cmdline `"`0'"'
	local theta ""
	local behtheta ""
	local rates ""
	local ratesbeh ""
	local nsim 100
	local seed -1
	local gen ""
	// generate() may be abbreviated to gen(), and name() is the same option, as in estat simulate
	if regexm(`"`cmdline'"', "(^|[ ,])na(m|me)?\(") & regexm(`"`cmdline'"', "(^|[ ,])gen(e|er|era|erat|erate)?\(") {
		di as err "{p 0 0 2}Specify {bf:name()} or {bf:generate()}, not both (they are the same option here).{p_end}"
		exit 198
	}
	foreach o in behtheta ratesbeh theta rates nsim seed generate generat genera gener gene gen name nam na {
		if regexm(`"`cmdline'"', "(^|[ ,])`o'\(([^)]*)\)") {
			local v = regexs(2)
			local cmdline = regexr(`"`cmdline'"', "(^|[ ,])`o'\([^)]*\)", " ")
			if substr("`o'", 1, 3) == "gen" | substr("`o'", 1, 2) == "na" local gen "`v'"
			else local `o' "`v'"
		}
	}
	// replace: overwrite the networks of generate()
	local replace ""
	if regexm(`"`cmdline'"', "(^|[ ,])replace([ ,]|$)") {
		local replace "replace"
		local cmdline = regexr(`"`cmdline'"', "(^|[ ,])replace([ ,]|$)", " ")
	}
	if "`theta'" == "" & "`behtheta'" == "" {
		di as err "{p 0 0 2}nwsaom simulate needs theta() (and behtheta() with behavior effects): the coefficients to simulate at.{p_end}"
		exit 198
	}
	if "`rates'" == "" {
		di as err "nwsaom simulate needs rates(): one rate per inter-wave period."
		exit 198
	}
	// nsim(), seed() and the names of generate() are checked before the model is set up (which replaces e())
	capture confirm integer number `nsim'
	if _rc | real("`nsim'") < 1 {
		di as err "nsim() must be a positive integer."
		exit 198
	}
	local nper : word count `rates'
	if `nsim' * `nper' > c(max_matdim) {
		di as err "{p 0 0 2}nsim() too large: r(sim) has one row per simulation and period, here `=`nsim' * `nper'' rows, and a matrix of this Stata has at most `c(max_matdim)' rows; use nsim() of at most `=floor(c(max_matdim) / `nper')'.{p_end}"
		exit 198
	}
	capture confirm integer number `seed'
	if _rc {
		di as err "seed() must be an integer."
		exit 198
	}
	if "`gen'" != "" {
		capture confirm name `gen'
		if _rc {
			di as err "generate(): `gen' is not a valid name."
			exit 198
		}
		_nwsaom_genstub `gen', nsim(`nsim') nperiods(`: word count `rates'') `replace'
	}
	local thopt ""
	if "`theta'" != "" local thopt "theta0(`theta')"
	if "`behtheta'" != "" local thopt "`thopt' behtheta0(`behtheta')"
	capture noisily quietly nwsaom `cmdline' `thopt' fix(_all) k0(20) k3(40) seed(1)
	if _rc {
		di as err "nwsaom simulate: the model could not be set up (see the message above)."
		exit _rc
	}
	tempname tm
	matrix `tm' = e(b)
	local nt : word count `theta' `behtheta'
	if `nt' != colsof(`tm') {
		di as err "{p 0 0 2}theta()/behtheta() give `nt' value(s) but the model has " colsof(`tm') " coefficient(s).{p_end}"
		exit 198
	}
	local j 0
	foreach v in `theta' `behtheta' {
		local ++j
		matrix `tm'[1, `j'] = `v'
	}
	local ropt "rates(`rates')"
	if "`ratesbeh'" != "" local ropt "`ropt' ratesbeh(`ratesbeh')"
	local gopt ""
	if "`gen'" != "" local gopt "generate(`gen') `replace'"
	estat simulate, nsim(`nsim') seed(`seed') theta(`tm') `ropt' `gopt'
	return add
end
