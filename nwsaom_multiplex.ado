*! version 1.14.0  11dec2026 nwsaom multiplex (split out of nwsaom.ado: the programs of one ado-file all count towards Stata's 1000 KB adosize while loaded)
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
/* ===================================================================
   nwsaom multiplex: Stage 1 of multiplex/multi-relation SAOM support
   (the development notes' own "v1-scope exclusions" entry) - two
   networks co-evolving, WITHIN-network effects only (outdegree +
   reciprocity on each), no cross-network effects yet. A separate,
   self-contained subcommand (matching nwergm's own `nwergm simulate'
   dispatch precedent above) rather than folding a second network into
   the main `nwsaom' syntax/dispatch above - keeps this Stage-1 addition
   at ZERO regression risk to every existing single-network/co-evolution
   model, which the main command's own already-large option surface
   (present()/missnet()/waves()/behavior()/ratecov()/etc.) would
   otherwise have to reason about jointly with a second network.

   Mata engine: SaomSimulateIntervalCoevNetNet()/SaomEstimateRMCoevNetNet()
   (unw_saom.do) - a parallel implementation of SaomEstimateRMCoev()'s
   own three-phase joint Robbins-Monro structure for two SaomModel/
   SaomGraph instances instead of one SaomModel + one SaomBehaviorModel,
   verified against RSiena's own real EpochSimulation.cpp source
   (chooseVariable()/chooseActor(): a rate-proportional choice among ALL
   of a model's dependent variables is a fully generic mechanism -
   network+behavior and network+network co-evolution are the SAME
   underlying RSiena process, just different variable types).

   Stage 2 (the development notes): adds the first real cross-network
   effect, `crprod()` - RSiena's own real "netA: netB" term (verified
   from real RSiena 1.6.6 source - see stat_crprod()/change_crprod()'s
   own header comment in unw_saom.do for the full account). `crprod`
   adds it to net1's own effect list (net1's ties rewarded/penalized by
   the SAME dyad's current state in net2); `crprodb` is the mirror,
   adding it to net2's own list reading net1 - independent flags, either
   or both may be given. Still v1 Stage-1/2 scope, disclosed not
   silently narrowed: exactly two waves per network, outdegree+
   reciprocity(+crprod) only, no composition change/missing data. Fully
   native (C) across all three Robbins-Monro phases (phase 1's Jacobian,
   phase 2's own theta updates, phase 3's sandwich covariance) whenever
   eligible - stale note removed here since an earlier version of this
   comment predated that work and was never updated afterward.
   =================================================================== */
capture program drop nwsaom_multiplex
program define nwsaom_multiplex, eclass
	version 14
	_nwsaom_libcheck
	syntax , NETAWAVE1(string) NETAWAVE2(string) NETBWAVE1(string) NETBWAVE2(string) ///
		[ THETA01(string) THETA02(string) K0(integer 0) K3(integer 1000) FIRSTG(real 0.2) seed(integer -1) CRPROD CRPRODB DETail * ]
	global NWSAOM_RMOPT ""
	// display options of the coefficient table (ci, level(), noci, nopvalues, cformat(), ...)
	local __mp_tabopts `"`options'"'
	_nwsaom_tabopts __mp_t check, `__mp_tabopts'

	di as text "{p 0 0 2}note: {bf:nwsaom multiplex} is deprecated; use {bf:nwsaom multinet} (net1() net2() ...), which includes everything multiplex does.{p_end}"
	// the estimates of multiplex and multinet agree (same model, same engine); forward unless start values are given
	if "`theta01'" == "" & "`theta02'" == "" {
		local __c1 ""
		local __c2 ""
		if "`crprod'" != "" local __c1 "cross1(crprod)"
		if "`crprodb'" != "" local __c2 "cross2(crprod)"
		nwsaom_multinet , net1(`netawave1' `netawave2') net2(`netbwave1' `netbwave2') `__c1' `__c2' k0(`k0') k3(`k3') firstg(`firstg') seed(`seed') `__mp_tabopts'
		// the results nwsaom multiplex always returned (two waves: one rate per network)
		tempname __r
		matrix `__r' = e(rates)
		ereturn scalar rate1 = `__r'[1, 1]
		ereturn scalar rate2 = `__r'[2, 1]
		ereturn scalar rate1_se = `__r'[3, 1]
		ereturn scalar rate2_se = `__r'[4, 1]
		ereturn local cmd "nwsaom_multiplex"
		ereturn local estat_cmd "nwsaom_estat"
		ereturn local version "1.14.0"
		if "`detail'" != "" _nwsaom_tconvtable, detail
		exit
	}
	if `seed' != -1 set seed `seed'

	mata: __nwsaom_engine = ""
	mata: __nwsaom_engine_why = ""
	_nwsyntax `netawave1', max(1) other(w1a)
	_nwsyntax `netawave2', max(1) other(w1b)
	_nwsyntax `netbwave1', max(1) other(w2a)
	_nwsyntax `netbwave2', max(1) other(w2b)
	_nwrowalign `netawave1' `netawave2' `netbwave1' `netbwave2'

	foreach __w in w1a w1b w2a w2b {
		_nwsaom_chkbin, netobj(``__w'netobj') name(``__w'netname') valued(``__w'valued')
		_nwsaom_nomiss, netobj(``__w'netobj') name(``__w'netname') cmd(nwsaom multiplex)
		if "``__w'directed'" != "true" {
			di "{p 0 0 2}{err}nwsaom multiplex requires directed networks, matching plain nwsaom's own v1 scope.{p_end}"
			error 198
		}
		if "``__w'is2mode'" == "true" {
			di "{err}nwsaom multiplex does not support two-mode (bipartite) networks."
			error 198
		}
	}
	if `w1anodes' != `w1bnodes' | `w1anodes' != `w2anodes' | `w1anodes' != `w2bnodes' {
		di "{p 0 0 2}{err}every network/wave passed to nwsaom multiplex must share the same, fixed number of nodes.{p_end}"
		error 198
	}
	local nodes = `w1anodes'

	local wantcrprod = ("`crprod'" != "")
	local wantcrprodb = ("`crprodb'" != "")

	// theta01()/theta02(): numbers separated by spaces or commas, passed to
	// Mata as a comma-separated row vector; one value per effect of that
	// network (outdegree, reciprocity, and crprod/crprodb if requested)
	foreach __t in theta01 theta02 {
		if "``__t''" != "" {
			local __v : subinstr local `__t' "," " ", all
			local `__t' ""
			foreach __x of local __v {
				confirm number `__x'
				local `__t' = cond("``__t''" == "", "`__x'", "``__t'', `__x'")
			}
			// one starting value per effect of the network: a vector of another length does not fit the model (the engine
			// went on with it and stopped in phase 1 with Mata error 3301, subscript invalid)
			local __want = 2 + cond("`__t'" == "theta01", `wantcrprod', `wantcrprodb')
			local __have : word count `__v'
			if `__have' != `__want' {
				local __net = cond("`__t'" == "theta01", "A", "B")
				local __eff = cond(`__want' == 3, "outdegree, reciprocity and crprod" + cond("`__net'" == "B", "b", ""), "outdegree and reciprocity")
				di "{p 0 0 2}{err}{bf:`__t'()} has `__have' values, but the model of network `__net' has `__want' effects (`__eff'): one starting value per effect" ///
					cond(`__want' == 2, "; the cross-network effect is part of the model only with " + cond("`__net'" == "A", "{bf:crprod}", "{bf:crprodb}"), "") ".{p_end}"
				error 198
			}
		}
	}
	if "`theta01'" == "" local theta01 = cond(`wantcrprod', "0, 0, 0", "0, 0")
	if "`theta02'" == "" local theta02 = cond(`wantcrprodb', "0, 0, 0", "0, 0")

	tempname b V
	// Single one-line call into a real, file-scope Mata function
	// (__nwsaom_mp_fit_and_post(), defined near __nwsaom_bridge_from_netobj()
	// above) rather than an inline multi-line `mata:'/`end' block nested
	// inside this program body - see that function's own header comment
	// for the real, reproducible parser bug the earlier inline-block
	// version hit (Stata silently closed THIS `program define' at the
	// inline block's own `end', dropping everything meant to run after
	// it) and why this codebase's own file-scope-Mata-function
	// convention exists.
	mata: __nwsaom_mp_fit_and_post(`w1anetobj', `w1bnetobj', `w2anetobj', `w2bnetobj', `nodes', (`theta01'), (`theta02'), `k0', `k3', `firstg', `wantcrprod', `wantcrprodb', "`b'", "`V'", "__nwsaom_mp_rate1", "__nwsaom_mp_rate2", "__NWSAOM_MP_COEFNAMES__")

	// Coefficient names/count now vary with crprod()/crprodb() (Mata's
	// own M1.coefnames/M2.coefnames, the actual source of truth for what
	// each SaomModel really contains) rather than the old fixed 4-column
	// literal - posted back as a Stata global (cleared immediately after
	// reading) since `matrix colnames' needs a plain token list, not a
	// Mata return value directly.
	local __mp_coefnames "$__NWSAOM_MP_COEFNAMES__"
	macro drop __NWSAOM_MP_COEFNAMES__
	// the cross effects carry the names of the default path (nwsaom multinet): net1_x_crprod, net2_x_crprod
	local __mp_coefnames : subinstr local __mp_coefnames "net1_crprod" "net1_x_crprod", word
	local __mp_coefnames : subinstr local __mp_coefnames "net2_crprod" "net2_x_crprod", word
	matrix colnames `b' = `__mp_coefnames'
	matrix colnames `V' = `__mp_coefnames'
	matrix rownames `V' = `__mp_coefnames'

	ereturn post `b' `V', depname(SAOM) obs(`nodes')
	ereturn scalar rate1 = __nwsaom_mp_rate1
	ereturn scalar rate2 = __nwsaom_mp_rate2
	ereturn scalar rate1_se = __nwsaom_mp_rate1_se
	ereturn scalar rate2_se = __nwsaom_mp_rate2_se
	ereturn scalar tconv_max = __nwsaom_mp_rate1_tconvmax
	scalar drop __nwsaom_mp_rate1 __nwsaom_mp_rate2 __nwsaom_mp_rate1_se __nwsaom_mp_rate2_se __nwsaom_mp_rate1_tconvmax
	matrix colnames __nwsaom_mp_rate1_tconv = `__mp_coefnames' rate1 rate2
	matrix rownames __nwsaom_mp_rate1_tconv = tconv
	ereturn matrix tconv = __nwsaom_mp_rate1_tconv
	ereturn local cmd "nwsaom_multiplex"
	ereturn local estat_cmd "nwsaom_estat"
	ereturn local version "1.14.0"
	_nwsaom_postengine

	di
	if `wantcrprod' | `wantcrprodb' di as text "Multiplex SAOM (Stage 2: crprod cross-network effect), Method of Moments"
	else di as text "Multiplex SAOM (Stage 1: within-network effects only), Method of Moments"
	di
	_nwsaom_tabopts __mp_t, `__mp_tabopts'
	ereturn display, `__mp_t'
	di as text "Rates (estimated): net1 " as result %6.3f e(rate1) as text " (" as result %5.3f e(rate1_se) as text "), net2 " as result %6.3f e(rate2) as text " (" as result %5.3f e(rate2_se) as text ")"
	_nwsaom_tconvtable, `detail'
end
