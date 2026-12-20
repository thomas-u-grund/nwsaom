*! version 1.16.1  20dec2026 nwsaom multinet (split out of nwsaom.ado, see nwsaom_multiplex.ado)
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
* nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
// The Mata block below is compiled when this file is loaded and uses classes of the Mata library of the package, so the
// library must be visible by then (Stata indexes the .mlib files once per session): index it first if needed.
capture quietly _nwsaom_libcheck
capture mata: mata drop __nwsaom_mn_addwave()
capture mata: mata drop __nwsaom_mn_post()
capture mata: mata drop __nwsaom_mn_startnet()
capture mata: mata drop __nwsaom_mnb_post()
capture mata: mata drop __nwsaom_mn_avg()
capture mata: mata drop __nwsaom_mn_avgsq()
mata:
/* nwsaom multinet (protocol 52): collects the wave graphs of one network (slot 1 or 2) and posts the fit */
void __nwsaom_mn_addwave(pointer(class nw_def scalar) scalar netobj, real scalar n, real scalar slot) {
	external pointer(class SaomGraph scalar) rowvector __nwsaom_mn_Gs1, __nwsaom_mn_Gs2
	class SaomGraph scalar G
	G = SaomGraph()
	G.init(n, 1)
	__nwsaom_bridge_from_netobj(netobj, G)
	if (slot == 1) __nwsaom_mn_Gs1 = (__nwsaom_mn_Gs1, &(G))
	else __nwsaom_mn_Gs2 = (__nwsaom_mn_Gs2, &(G))
}
/* average degree over all waves of network `slot' (RSiena NetworkLongitudinalData::averageInDegree()) */
real scalar __nwsaom_mn_avg(real scalar slot) {
	external pointer(class SaomGraph scalar) rowvector __nwsaom_mn_Gs1, __nwsaom_mn_Gs2
	pointer(class SaomGraph scalar) rowvector Gs
	real scalar w, tot, n
	Gs = (slot == 1 ? __nwsaom_mn_Gs1 : __nwsaom_mn_Gs2)
	tot = 0
	n = (*Gs[1]).n
	for (w=1; w<=cols(Gs); w++) tot = tot + rows((*Gs[w]).all_ties())
	return(tot / (n * cols(Gs)))
}
/* average squared in-degree over all waves of network `slot' */
real scalar __nwsaom_mn_avgsq(real scalar slot) {
	external pointer(class SaomGraph scalar) rowvector __nwsaom_mn_Gs1, __nwsaom_mn_Gs2
	pointer(class SaomGraph scalar) rowvector Gs
	real scalar w, tot, n, k
	real colvector d
	real matrix e
	Gs = (slot == 1 ? __nwsaom_mn_Gs1 : __nwsaom_mn_Gs2)
	tot = 0
	n = (*Gs[1]).n
	for (w=1; w<=cols(Gs); w++) {
		d = J(n, 1, 0)
		e = (*Gs[w]).all_ties()
		if (rows(e) > 0) for (k=1; k<=rows(e); k++) d[e[k,2]] = d[e[k,2]] + 1
		tot = tot + sum(d :^ 2)
	}
	return(tot / (n * cols(Gs)))
}
/* RSiena's data-derived starting values (getEffects()) for a model without theta0(): the outdegree (density)
   effect of a one-mode network, from its waves (SaomOutdegreeStart()), and the linear shape effect of the
   behavior (SaomBehLinearStart()). Not for a model with a two-mode network, whose effects keep 0. */
real rowvector __nwsaom_mn_startnet(real rowvector t, string rowvector cn, pointer(class SaomGraph scalar) rowvector Gs, real scalar sym) {
	real scalar k
	if (findexternal("__nwsaom_mn_tm1") != NULL) return(t)
	for (k=1; k<=cols(cn); k++) if (cn[k] == "outdegree") t[k] = SaomOutdegreeStart(Gs, sym)
	if (st_global("NWSAOM_TRACE") == "1") {
		printf("TRACE starting values:")
		for (k=1; k<=cols(t); k++) printf(" %s %9.4f", cn[k], t[k])
		printf("\n")
	}
	return(t)
}
void __nwsaom_mn_post(real rowvector theta01, real rowvector theta02, real scalar K0, real scalar K3, real scalar firstg, real scalar sym1, real scalar sym2,
	string scalar bname, string scalar Vname, string scalar ratename, string scalar tcname, string scalar ncoefname, string scalar targetname, | string scalar gmmitems) {
	external pointer(class SaomGraph scalar) rowvector __nwsaom_mn_Gs1, __nwsaom_mn_Gs2
	external class SaomModel scalar __nwsaom_mn_M1, __nwsaom_mn_M2
	struct SaomMNFit scalar fit
	real scalar p, P
	real rowvector t1, t2
	t1 = (cols(theta01) == __nwsaom_mn_M1.nparam() & !any(theta01 :>= .) ? theta01 : J(1, __nwsaom_mn_M1.nparam(), 0))
	t2 = (cols(theta02) == __nwsaom_mn_M2.nparam() & !any(theta02 :>= .) ? theta02 : J(1, __nwsaom_mn_M2.nparam(), 0))
	if (findexternal("__nwsaom_mn_theta0") != NULL) {
		t1 = (*findexternal("__nwsaom_mn_theta0"))[1..__nwsaom_mn_M1.nparam()]
		t2 = (*findexternal("__nwsaom_mn_theta0"))[(__nwsaom_mn_M1.nparam()+1)..(__nwsaom_mn_M1.nparam()+__nwsaom_mn_M2.nparam())]
	}
	else {
		t1 = __nwsaom_mn_startnet(t1, __nwsaom_mn_M1.coefnames, __nwsaom_mn_Gs1, sym1)
		t2 = __nwsaom_mn_startnet(t2, __nwsaom_mn_M2.coefnames, __nwsaom_mn_Gs2, sym2)
	}
	if (args() >= 14 ? gmmitems != "" : 0) {
		fit = SaomEstimateMN(__nwsaom_mn_Gs1, __nwsaom_mn_M1, __nwsaom_mn_Gs2, __nwsaom_mn_M2, t1, t2, K0, K3, firstg, sym1, sym2, tokens(gmmitems))
	}
	else fit = SaomEstimateMN(__nwsaom_mn_Gs1, __nwsaom_mn_M1, __nwsaom_mn_Gs2, __nwsaom_mn_M2, t1, t2, K0, K3, firstg, sym1, sym2)
	p = fit.p1 + fit.p2
	P = fit.P
	st_matrix(bname, fit.par[1..p])
	st_matrix(Vname, fit.Vfull[1..p, 1..p])
	st_matrix(ratename, (fit.par[(p+1)..(p+P)] \ fit.par[(p+P+1)..(p+2*P)] \ sqrt(diagonal(fit.Vfull)[(p+1)..(p+P)])' \ sqrt(diagonal(fit.Vfull)[(p+P+1)..(p+2*P)])'))
	st_matrix(tcname, fit.tconv)
	st_matrix(targetname, fit.target)
	st_numscalar(tcname + "_max", fit.tconvMax)
	st_global(ncoefname, invtokens(("net1_" :+ __nwsaom_mn_M1.coefnames, "net2_" :+ __nwsaom_mn_M2.coefnames)))
}
/* nwsaom multinet with a behavior (protocol 64) */
void __nwsaom_mnb_post(real rowvector theta01, real rowvector theta02, real rowvector thetab0, real scalar K0, real scalar K3, real scalar firstg, real scalar sym1, real scalar sym2,
	string scalar bname, string scalar Vname, string scalar ratename, string scalar tcname, string scalar ncoefname, string scalar targetname) {
	external pointer(class SaomGraph scalar) rowvector __nwsaom_mn_Gs1, __nwsaom_mn_Gs2
	external class SaomModel scalar __nwsaom_mn_M1, __nwsaom_mn_M2
	external class SaomBehaviorModel scalar __nwsaom_mn_Mbeh
	external pointer(real colvector) rowvector __nwsaom_mn_Bw
	external real rowvector __nwsaom_mn_net2flag
	external real scalar __nwsaom_mn_behmin, __nwsaom_mn_behmax
	struct SaomMNBFit scalar fit
	real scalar p, P, k
	real rowvector t1, t2, tb
	t1 = (cols(theta01) == __nwsaom_mn_M1.nparam() & !any(theta01 :>= .) ? theta01 : J(1, __nwsaom_mn_M1.nparam(), 0))
	t2 = (cols(theta02) == __nwsaom_mn_M2.nparam() & !any(theta02 :>= .) ? theta02 : J(1, __nwsaom_mn_M2.nparam(), 0))
	tb = (cols(thetab0) == __nwsaom_mn_Mbeh.nparam() & !any(thetab0 :>= .) ? thetab0 : J(1, __nwsaom_mn_Mbeh.nparam(), 0))
	if (findexternal("__nwsaom_mn_theta0") != NULL) {
		t1 = (*findexternal("__nwsaom_mn_theta0"))[1..__nwsaom_mn_M1.nparam()]
		t2 = (*findexternal("__nwsaom_mn_theta0"))[(__nwsaom_mn_M1.nparam()+1)..(__nwsaom_mn_M1.nparam()+__nwsaom_mn_M2.nparam())]
		tb = (*findexternal("__nwsaom_mn_theta0"))[(__nwsaom_mn_M1.nparam()+__nwsaom_mn_M2.nparam()+1)..(__nwsaom_mn_M1.nparam()+__nwsaom_mn_M2.nparam()+__nwsaom_mn_Mbeh.nparam())]
	}
	else {
		t1 = __nwsaom_mn_startnet(t1, __nwsaom_mn_M1.coefnames, __nwsaom_mn_Gs1, sym1)
		t2 = __nwsaom_mn_startnet(t2, __nwsaom_mn_M2.coefnames, __nwsaom_mn_Gs2, sym2)
		if (findexternal("__nwsaom_mn_tm1") == NULL) for (k=1; k<=cols(__nwsaom_mn_Mbeh.coefnames); k++) {
			if (__nwsaom_mn_Mbeh.coefnames[k] == "beh_linear" | __nwsaom_mn_Mbeh.coefnames[k] == "linear") tb[k] = SaomBehLinearStart(__nwsaom_mn_Bw, __nwsaom_mn_behmin, __nwsaom_mn_behmax)
		}
		if (st_global("NWSAOM_TRACE") == "1") {
			printf("TRACE behavior starting values:")
			for (k=1; k<=cols(tb); k++) printf(" %s %9.4f", __nwsaom_mn_Mbeh.coefnames[k], tb[k])
			printf("\n")
		}
	}
	fit = SaomEstimateMNB(__nwsaom_mn_Gs1, __nwsaom_mn_M1, __nwsaom_mn_Gs2, __nwsaom_mn_M2, __nwsaom_mn_Bw, __nwsaom_mn_behmin, __nwsaom_mn_behmax, __nwsaom_mn_Mbeh,
		__nwsaom_mn_net2flag, t1, t2, tb, K0, K3, firstg, sym1, sym2)
	p = fit.p1 + fit.p2 + fit.pb
	P = fit.P
	st_matrix(bname, fit.par[1..p])
	st_matrix(Vname, fit.Vfull[1..p, 1..p])
	st_matrix(ratename, (fit.par[(p+1)..(p+P)] \ fit.par[(p+P+1)..(p+2*P)] \ fit.par[(p+2*P+1)..(p+3*P)] \ sqrt(diagonal(fit.Vfull)[(p+1)..(p+P)])' \ sqrt(diagonal(fit.Vfull)[(p+P+1)..(p+2*P)])' \ sqrt(diagonal(fit.Vfull)[(p+2*P+1)..(p+3*P)])'))
	st_matrix(tcname, fit.tconv)
	st_matrix(targetname, fit.target)
	st_numscalar(tcname + "_max", fit.tconvMax)
	st_global(ncoefname, invtokens(("net1_" :+ __nwsaom_mn_M1.coefnames, "net2_" :+ __nwsaom_mn_M2.coefnames, __nwsaom_mn_Mbeh.coefnames)))
}
end

capture program drop nwsaom_multinet
program define nwsaom_multinet, eclass
	version 14
	_nwsaom_libcheck
	capture mata: SaomContFlag(0)
	// the command as typed, stored in e(cmdline); nwsaom refit reruns it
	local __mn_cmdline = trim(`"`0'"')
	while substr(`"`__mn_cmdline'"', 1, 1) == "," {
		local __mn_cmdline = trim(substr(`"`__mn_cmdline'"', 2, .))
	}
	local __mn_cmdline `"nwsaom multinet, `__mn_cmdline'"'
	syntax , NET1(string) NET2(string) [ GMM(string) ML MLOPTIONS(string) RMOPTIONS(string) NOCONSTRaints NOALLOWonly EFF1(string) EFF2(string) CROSS1(string) CROSS2(string) SYM1 SYM2 BEHavior(string) BEHEFF1(string) BEHEFF2(string) BEHEFF12(string) BEHEFF21(string) MISSBEH(string) BEHINT(string) THETA0(numlist) FIX(string) TVCOV(string) PRESENT(string) JOINAT(string) LEAVEAT(string) ///
		K0(integer 0) K3(integer 1000) FIRSTG(real 0.2) seed(integer -1) ACTORmode(integer 2) * ]
	_nwsaom_rmopts, opts(`rmoptions') ml(`ml') gmm(`gmm')
	local __gmmitems ""
	if `"`gmm'"' != "" {
		if "`ml'`behavior'`theta0'`fix'`tvcov'`present'`joinat'`leaveat'" != "" {
			di "{p 0 0 2}{err}gmm() is available for two networks (one-mode, non-directed with sym1/sym2, or one two-mode) without behavior(), ml, theta0(), fix() and tvcov().{p_end}"
			error 198
		}
		foreach __g of local gmm {
			local __g = lower("`__g'")
			local __gn 1
			if strpos("`__g'", ":") {
				gettoken __gp __g : __g, parse(":")
				local __g = subinstr("`__g'", ":", "", 1)
				if !inlist("`__gp'", "net1", "net2") {
					di "{p 0 0 2}{err}gmm(): `__gp':`__g' is not valid; write net1:name or net2:name.{p_end}"
					error 198
				}
				local __gn = substr("`__gp'", 4, 1)
			}
			if !inlist("`__g'", "crprod", "from", "to") {
				di "{p 0 0 2}{err}gmm(): `__g' is not a GMoM statistic of a second network; the statistics are crprod, from and to (crprod_gmm, from_gmm, to_gmm of RSiena), for the network the effects of the other network act on: net1:crprod, net2:from, or without a prefix for net1.{p_end}"
				error 198
			}
			local __gmmitems `__gmmitems' `__gn':`__g'
		}
		local __gmmitems : list uniq __gmmitems
		global NWSAOM_GMM "`__gmmitems'"
	}
	global NWSAOM_NOCONSTRAINT "`noconstraints'"
	global NWSAOM_NOALLOWONLY "`noallowonly'"
	global NWSAOM_MNSYM "`sym1'`sym2'"
	// display options of the coefficient table (ci, level(), noci, nopvalues, cformat(), ...); any other option is
	// refused here with Stata's usual message
	local __mn_tabopts `"`options'"'
	_nwsaom_tabopts __mn_t check, `__mn_tabopts'

	if `seed' != -1 set seed `seed'
	capture mata: mata drop __nwsaom_fixmask
	capture mata: mata drop __nwsaom_score_D
	capture mata: mata drop __nwsaom_score_S
	capture mata: mata drop __nwsaom_score_m
	capture mata: mata drop __nwsaom_score_fix
	capture mata: mata drop __nwsaom_score_par
	capture mata: mata drop __nwsaom_score_Zp
	capture mata: mata drop __nwsaom_score_Sp
	capture mata: mata drop __nwsaom_mn_theta0
	local nw1 : word count `net1'
	local nw2 : word count `net2'
	if `nw1' != `nw2' | `nw1' < 2 {
		di "{err}net1() and net2() need the same number (at least two) of waves."
		error 198
	}
	mata: __nwsaom_engine = ""
	mata: __nwsaom_engine_why = ""
	capture mata: mata drop __nwsaom_mn_Gs1 __nwsaom_mn_Gs2 __nwsaom_mn_M1 __nwsaom_mn_M2
	mata: __nwsaom_mn_Gs1 = J(1, 0, NULL)
	mata: __nwsaom_mn_Gs2 = J(1, 0, NULL)
	// changing covariates: tvcov(a1 a2 a3 | s1 s2 s3), referred to by the stem of the first variable (the name without trailing digits)
	local __tvrest `"`tvcov'"'
	while `"`__tvrest'"' != "" {
		gettoken __g __tvrest : __tvrest, parse("|")
		if `"`__g'"' == "|" continue
		local __st : word 1 of `__g'
		local __st = regexr("`__st'", "[0-9]+$", "")
		local __tvl_`__st' `__g'
	}
	local nodes = .
	// a two-mode (bipartite) member: the actors (mode actormode(), default 2 = the rows of the affiliation matrix of nwset, bipartite) choose among the events;
	// every member is embedded in the graph on all nodes of the two-mode network (actors first), see SaomMNAddWave()
	local __tmany = 0
	local __evbeh 0
	capture mata: mata drop __nwsaom_mn_evb
	local __mnsc 0
	mata: SaomStructReset()
	// missing tie values and composition change (Method of Moments): the masks, the imputed waves, the actors present in each period
	mata: SaomMNExtraReset()
	mata: __nwsaom_mn_mw1 = J(1, 0, NULL)
	mata: __nwsaom_mn_mw2 = J(1, 0, NULL)
	local __mnmiss = 0
	local __mnmisstm = 0
	local __mnmisscount ""
	capture mata: mata drop __nwsaom_compstart __nwsaom_compev
	local __mnhpr = 0
	if "`present'" != "" & "`joinat'`leaveat'" != "" {
		di "{p 0 0 2}{err}{bf:joinat()}/{bf:leaveat()} and {bf:present()} are alternatives: give the actors' joining and leaving times, or their presence at each wave, not both.{p_end}"
		error 198
	}
	if "`present'`joinat'`leaveat'" != "" {
		if "`ml'" != "" {
			di "{p 0 0 2}{err}Not possible to use maximum likelihood estimation with composition change.{p_end}"
			error 198
		}
		foreach __o in joinat leaveat {
			if "``__o''" != "" confirm numeric variable ``__o''
		}
		local __mnhpr = 1
	}
	forvalues __s = 1/2 {
		local __tm`__s' = 0
		forvalues __w = 1/`nw`__s'' {
			local __wname : word `__w' of `net`__s''
			_nwsyntax `__wname', max(1) other(mn`__s'_`__w')
			_nwsaom_chkbin, netobj(`mn`__s'_`__w'netobj') name(`__wname') valued(`mn`__s'_`__w'valued') wave(`=100*(`__s'-1)+`__w'')
			local __mnsc_`__s'_`__w' = r(nstruct)
			local __mnsc = `__mnsc' + r(nstruct)
			local __wtm = ("`mn`__s'_`__w'is2mode'" == "true")
			mata: st_local("__mk", strofreal(SaomMNAddMiss(`mn`__s'_`__w'netobj', `__s', `__wtm', `=cond(`actormode' == 0, 2, `actormode')')))
			local __mnmisscount "`__mnmisscount' `__mk'"
			if `__mk' > 0 local __mnmiss = 1
			if `__mk' > 0 & `__wtm' local __mnmisstm = 1
			if `__mk' > 0 & `__mnsc_`__s'_`__w'' > 0 {
				di "{p 0 0 2}{err}network {bf:`__wname'} has missing tie values and structural zeros or ones (the codes 10 and 11); nwsaom multinet does not combine the two.{p_end}"
				error 198
			}
			if `__mnsc_`__s'_`__w'' > 0 & (`__wtm' | "`sym`__s''" != "" | "`behavior'" != "") {
				di "{p 0 0 2}{err}structural zeros and ones (the codes 10 and 11) are not implemented in nwsaom multinet for a two-mode or non-directed network, or together with behavior().{p_end}"
				error 198
			}
			if `__w' == 1 local __tm`__s' = `__wtm'
			else if `__wtm' != `__tm`__s'' {
				di "{err}the waves of net`__s'() mix two-mode and one-mode networks."
				error 198
			}
			if !`__wtm' & "`mn`__s'_`__w'directed'" != "true" & "`sym`__s''" == "" {
				di "{p 0 0 2}{err}nwsaom multinet needs directed one-mode networks (or undirected ones with sym1 / sym2).{p_end}"
				error 198
			}
			if `__wtm' & "`sym`__s''" != "" {
				di "{err}sym`__s' does not apply to a two-mode network."
				error 198
			}
		}
		if `__tm`__s'' local __tmany = 1
	}
	if `__tmany' {
		if !inlist(`actormode', 1, 2) {
			di "{err}actormode() must be 1 or 2 (the mode whose nodes are the actors)."
			error 198
		}
		// a behavior that is given for the event nodes only (no value for any actor) is a behavior of the second node set (RSiena: sienaDependent(type = "behavior", nodeSet = events)); the behavior of a one-mode and a two-mode network on the actors is the other case
		if "`behavior'" != "" {
			local __am = cond(`actormode' == 0, 2, `actormode')
			local __nevonly 0
			foreach __v of local behavior {
				capture mata: md = st_sdata(., "_nwmode"); st_local("__nact", strofreal(sum((st_data(., "`__v'") :< .) :& (md :== "`__am'")))); st_local("__nev", strofreal(sum((st_data(., "`__v'") :< .) :& (md :!= "`__am'"))))
				if _rc == 0 & real("`__nact'") == 0 & real("`__nev'") > 0 local ++__nevonly
			}
			if `__nevonly' > 0 & `__nevonly' < `: word count `behavior'' {
				di "{p 0 0 2}{err}behavior(): some waves have values for the event nodes only and others have values for actors; the behavior belongs either to the events or to the actors in all waves.{p_end}"
				error 198
			}
			if `__nevonly' > 0 {
				local __evbeh 1
				mata: __nwsaom_mn_evb = 1
			}
		}
		if `__evbeh' & `__mnmisstm' {
			di "{p 0 0 2}{err}missing ties of the two-mode network are not implemented together with a behavior of the events of that network (the second node set); they are available with a behavior of the actors and without a behavior.{p_end}"
			error 416
		}
		if `__evbeh' & "`ml'" != "" {
			di "{p 0 0 2}{err}maximum likelihood estimation is not implemented for a behavior of the events of a two-mode network (the second node set); it is available for a two-mode network without a behavior.{p_end}"
			error 198
		}
		if "`behavior'" != "" & "`missbeh'`behint'`beheff12'`beheff21'" != "" {
			di "{p 0 0 2}{err}with a two-mode network, behavior() does not take missbeh(), behint(), beheff12() or beheff21().{p_end}"
			error 198
		}
		if "`behavior'" != "" {
			foreach __t in `cross1' `cross2' {
				if strpos("`__t'", ":behavior") & (!strpos("`__t'", "samewxclosure:behavior") | `__evbeh') {
					di "{p 0 0 2}{err}`__t': the behavior is not available as the covariate of a cross-network effect together with a two-mode network.{p_end}"
					error 198
				}
			}
			forvalues __s = 1/2 {
				if `__evbeh' {
					// the behavior of the events: RSiena offers the network effects altX and altSqX of the behavior (alter = event) for the two-mode network; the one-mode network has none
					foreach __t of local eff`__s' {
						if inlist("`__t'", "behsim", "behegox", "behegoplusalt") | (inlist("`__t'", "behaltx") & !`__tm`__s'') | (substr("`__t'", 1, 7) == "netbeh:" & ("`__t'" != "netbeh:altsqx" | !`__tm`__s'')) {
							di "{p 0 0 2}{err}eff`__s'(): `__t' is not available for the behavior of the events of a two-mode network (available for the two-mode network: behaltx and netbeh:altsqx; the one-mode network has no effect of this behavior).{p_end}"
							error 198
						}
					}
					foreach __t of local beheff`__s' {
						if !inlist("`__t'", "linear", "quadratic") {
							di "{p 0 0 2}{err}beheff`__s'(): `__t' is not available for the behavior of the events of a two-mode network (available: linear and quadratic).{p_end}"
							error 198
						}
					}
				}
				else if `__tm`__s'' {
					foreach __t of local eff`__s' {
						if inlist("`__t'", "behsim", "behaltx", "behegoplusalt") | substr("`__t'", 1, 7) == "netbeh:" {
							di "{p 0 0 2}{err}eff`__s'(): `__t' is not available for a two-mode network (the behavior effect on the two-mode network is behegox).{p_end}"
							error 198
						}
					}
				}
			}
		}
		if "`behavior'" != "" & !`__evbeh' {
			// the behavior effects driven by a two-mode member: only those that read the actor's own ties or the degrees of the events
			forvalues __s = 1/2 {
				if `__tm`__s'' {
					foreach __t of local beheff`__s' {
						if !inlist("`__t'", "outdeg", "outisolate", "popalt", "totpopalt", "linear", "quadratic") {
							di "{p 0 0 2}{err}beheff`__s'(): `__t' is not available for a two-mode network (available: outdeg, outisolate, popalt, totpopalt).{p_end}"
							error 198
						}
					}
				}
			}
		}
		forvalues __s = 1/2 {
			forvalues __w = 1/`nw`__s'' {
				if `__tm`__s'' {
					mata: st_local("__na", strofreal(sum(`mn`__s'_`__w'netobj'->get_modes() :== "`actormode'")))
					mata: st_local("__sameact", strofreal(all((`mn`__s'_`__w'netobj'->get_modes() :== "`actormode'") :== (`mn`__s'_1netobj'->get_modes() :== "`actormode'"))))
					if !`__sameact' {
						di "{err}the waves of net`__s'() have different two-mode node sets (modes)."
						error 198
					}
					if `__w' == 1 local __nA`__s' = `__na'
				}
				else if `__w' == 1 local __nA`__s' = `mn`__s'_`__w'nodes'
				if `mn`__s'_`__w'nodes' != `mn`__s'_1nodes' {
					di "{err}every wave of net`__s'() must have the same number of nodes."
					error 198
				}
			}
		}
		if `__nA1' != `__nA2' {
			di "{p 0 0 2}{err}the actors of the two networks differ in number (`__nA1' and `__nA2'); a two-mode network and a one-mode one need the same actors.{p_end}"
			error 198
		}
		if `__tm1' & `__tm2' {
			di "{p 0 0 2}{err}only one of the two networks can be two-mode (the other one is a one-mode network on the actors).{p_end}"
			error 198
		}
		local nodes = cond(`__tm1', `mn1_1nodes', `mn2_1nodes')
		if `nodes' < 12 {
			di "{err}a two-mode member needs at least 12 nodes (actors plus events)."
			error 198
		}
		mata: __nwsaom_mn_nA = `__nA1'
		mata: __nwsaom_mn_actmode = `actormode'
		mata: __nwsaom_mn_tm1 = `__tm1'
		mata: __nwsaom_mn_tm2 = `__tm2'
		mata: SaomMNSetNSR(`nodes', `__nA1', `__tm1', `__tm2')
	}
	else {
		capture mata: mata drop __nwsaom_mn_nA __nwsaom_mn_tm1 __nwsaom_mn_tm2
		capture mata: mata drop __nwsaom_mn_nsr
		mata: __nwsaom_mn_nsr = J(1, 0, 0)
	}
	forvalues __s = 1/2 {
		forvalues __w = 1/`nw`__s'' {
			if `nodes' == . local nodes = `mn`__s'_`__w'nodes'
			if `mn`__s'_`__w'nodes' != `nodes' & !`__tmany' {
				di "{p 0 0 2}{err}every network/wave passed to nwsaom multinet must share the same number of nodes.{p_end}"
				error 198
			}
			if !`__tmany' local __nA`__s' = `mn`__s'_`__w'nodes'
			mata: SaomMNAddWave(`mn`__s'_`__w'netobj', `nodes', `__s', `__tm`__s'', `actormode', `__nA`__s'', `=cond(`__mnsc_`__s'_`__w'' > 0, 100*(`__s'-1)+`__w', 0)')
		}
	}
	if `__mnmiss' {
		mata: SaomMNImputeMiss()
		di "{p 0 6 2}{txt}note: the networks have missing tie values (waves of network 1 then of network 2: {res}`=strtrim("`__mnmisscount'")'{txt} ordered pairs). They are treated as missing, as in RSiena: imputed for the simulation and left out of the statistics. To treat them as no tie, set them to 0 before the fit ({help nwrecode}).{p_end}"
	}
	if `__mnhpr' {
		if `__mnsc' > 0 {
			di "{p 0 0 2}{err}present()/joinat()/leaveat() are not implemented together with structural zeros or ones in nwsaom multinet.{p_end}"
			error 198
		}
		if `__tmany' {
			if "`joinat'" != "" mata: SaomMNEventCompCheck("`joinat'", 2, `nw1', `__nA1', `nodes')
			if "`leaveat'" != "" mata: SaomMNEventCompCheck("`leaveat'", 3, `nw1', `__nA1', `nodes')
			foreach __v of local present {
				capture confirm variable `__v'
				if !_rc mata: SaomMNEventCompCheck("`__v'", 1, `nw1', `__nA1', `nodes')
			}
		}
		if "`joinat'`leaveat'" != "" mata: SaomMNTimedFromVars(`nodes', `nw1', "`joinat'", "`leaveat'")
		else {
			if `: word count `present'' != `nw1' {
				di "{p 0 0 2}{err}option {bf:present()} must supply exactly `nw1' variable name(s), one per wave, in the same temporal order.{p_end}"
				error 198
			}
			mata: __nwsaom_presentmat = J(`nodes', `nw1', 1)
			local __iw 0
			foreach __v of local present {
				local ++__iw
				confirm variable `__v'
				if `__tmany' {
					mata: __nwsaom_pcol = SaomMNActorData("`__v'", `__nA1', `nodes')
					mata: st_local("__mnpok", strofreal(all((__nwsaom_pcol :== 0) :| (__nwsaom_pcol :== 1))))
					mata: __nwsaom_presentmat[1::`__nA1', `__iw'] = __nwsaom_pcol
					mata: mata drop __nwsaom_pcol
				}
				else {
					capture assert inlist(`__v', 0, 1) in 1/`nodes'
					local __mnpok = (_rc == 0)
					if `__mnpok' mata: __nwsaom_presentmat[., `__iw'] = st_data(1::`nodes', "`__v'")
				}
				if !`__mnpok' {
					di "{p 0 0 2}{err}option {bf:present()} variables must be coded 0/1 (0=absent, 1=present) - `__v' has a value outside 0 and 1.{p_end}"
					error 198
				}
			}
		}
		mata: SaomMNSetPresent(__nwsaom_presentmat[., 1..(cols(__nwsaom_presentmat) - 1)], `nodes', `=`nw1'-1')
	}
	if `__mnsc' > 0 mata: SaomStructBuild(`nw1', `nodes')
	if "`behavior'" != "" {
		local nb : word count `behavior'
		if `nb' != `nw1' {
			di "{err}behavior() needs one variable per wave (`nw1')."
			error 198
		}
		mata: __nwsaom_mn_Bw = J(1, 0, NULL)
		mata: __nwsaom_mn_Miss = J(1, 0, NULL)
		if "`missbeh'" != "" {
			if `: word count `missbeh'' != `nb' {
				di "{p 0 0 2}{err}missbeh() needs one 0/1 variable per wave (`nb'): 1 = the behavior value is missing.{p_end}"
				error 198
			}
		}
		if `__evbeh' {
			// a behavior of the events: the actors' values are placeholders (the events' mean of the wave), as in _nwsaom_tmbeh of a single network; missing values of the events are not available
			local __evnew ""
			forvalues __iw = 1/`nb' {
				tempvar __evb`__iw'
				local __evnew "`__evnew' `__evb`__iw''"
			}
			local __evnet = cond(`__tm1', "`mn1_1netobj'", "`mn2_1netobj'")
			mata: st_local("__evmiss", strofreal(SaomTmBehMissEvents(`__evnet', `=cond(`actormode' == 0, 2, `actormode')', tokens(st_local("behavior")), `nodes')))
			if `__evmiss' {
				di "{p 0 0 2}{err}the behavior of the events has missing values; they are not available in nwsaom multinet (missbeh() and missing behavior values need a behavior of the actors).{p_end}"
				error 198
			}
			mata: SaomMNEvFill(`__evnet', `=cond(`actormode' == 0, 2, `actormode')', tokens(st_local("behavior")), tokens("`__evnew'"), `nodes')
			local behavior "`__evnew'"
		}
		local __mnamb ""
		forvalues __iw = 1/`nb' {
			tempvar __mnmb`__iw'
			local __mnamb "`__mnamb' `__mnmb`__iw''"
		}
		_nwsaom_automiss, nwaves(`nb') nodes(`nodes') netobjs(none) tm(0) behavior(`behavior') missbeh(`missbeh') newvars(`__mnamb') nonets
		local __iw 0
		foreach __v of local behavior {
			local ++__iw
			local __mv : word `__iw' of `missbeh'
			if "`__mv'" != "" mata: SaomMNAddBeh("`__v'", `nodes', "`__mv'")
			else mata: SaomMNAddBeh("`__v'", `nodes')
		}
		if `__tmany' mata: SaomMNPadBeh(`nodes')
		if "`missbeh'" != "" mata: SaomMNImputeBeh(`nb', `nodes')
		mata: __nwsaom_mn_behmin = SaomMNBehMin(__nwsaom_mn_Bw)
		mata: __nwsaom_mn_behmax = SaomMNBehMax(__nwsaom_mn_Bw)
		mata: __nwsaom_last_Behwaves = __nwsaom_mn_Bw
		mata: __nwsaom_mn_Mbeh = SaomBehaviorModel()
		mata: __nwsaom_mn_Mbeh.init()
	}
	else {
		capture mata: mata drop __nwsaom_mn_Bw
		capture mata: mata drop __nwsaom_mn_Miss
		if "`missbeh'`beheff1'`beheff2'`beheff12'`beheff21'`behint'" != "" {
			di "{p 0 0 2}{err}missbeh(), beheff1(), beheff2(), beheff12(), beheff21() and behint() need behavior().{p_end}"
			error 198
		}
	}
	if "`eff1'" == "" local eff1 = cond("`sym1'" != "" | `__tm1', "outdegree", "outdegree reciprocity")
	if "`eff2'" == "" local eff2 = cond("`sym2'" != "" | `__tm2', "outdegree", "outdegree reciprocity")
	// the models: within-network effects, then the cross-network effects of the other network (effect[:#])
	forvalues __s = 1/2 {
		mata: __nwsaom_mn_M`__s' = SaomModel()
		mata: __nwsaom_mn_M`__s'.init()
		foreach __t of local eff`__s' {
			gettoken __e __v : __t, parse(":")
			if `__tm`__s'' & !inlist("`__e'", "outdegree", "indegpop", "outact", "cycle4") & !("`__e'" == "behegox" & "`behavior'" != "" & !`__evbeh') & !(inlist("`__e'", "behaltx", "netbeh") & `__evbeh') {
				di "{p 0 0 2}{err}`__e' is not available for a two-mode network in nwsaom multinet (available: outdegree indegpop outact cycle4).{p_end}"
				error 198
			}
			local __v = subinstr("`__v'", ":", "", 1)
			mata: SaomMNAddEff(__nwsaom_mn_M`__s', "`__e'", "`__v'", `nodes', 0)
		}
		foreach __t of local cross`__s' {
			gettoken __e __pp : __t, parse(":")
			local __pp = subinstr("`__pp'", ":", "", 1)
			mata: st_local("__isdy", strofreal(anyof(SaomMNDyNames(), "`__e'")))
			if `__isdy' {
				// a dyadic covariate (Stata matrix): effect:matrix[:#]
				gettoken __cv __pp : __pp, parse(":")
				local __pp = subinstr("`__pp'", ":", "", 1)
				if "`__pp'" == "" mata: st_local("__pp", strofreal(SaomMNDyDefaultParam("`__e'")))
				mata: __nwsaom_dgo = SaomMNDeg(3 - `__s')
				local __co = 0
				local __os = 3 - `__s'
				if `__tmany' {
					if `__tm`__os'' local __co = `__nA1'
					if `__tm`__os'' & "`__e'" == "tou" & `nodes' - `__nA1' > `__nA1' {
						di "{p 0 0 2}{err}tou needs at most as many events as actors when the other network is two-mode (the effect indexes both networks by the same node number).{p_end}"
						error 198
					}
				}
				mata: SaomMNAddCrossDy(__nwsaom_mn_M`__s', "`__e'", "`__cv'", `nodes', `__pp', `__co')
				continue
			}
			mata: st_local("__iscov", strofreal(anyof(SaomMNCovNames(), "`__e'")))
			if `__iscov' {
				if `__tmany' {
					if `__tm`__s'' & inlist("`__e'", "altdist2w", "totdist2w", "simdist2w", "altindist2w", "totindist2w", "simegodist2w", "simegoindist2w") & `nodes' - `__nA1' > `__nA1' {
						di "{p 0 0 2}{err}`__e' needs at most as many events as actors when the own network is two-mode (the effect indexes the other network by the event number).{p_end}"
						error 198
					}
				}
				gettoken __cv __pp : __pp, parse(":")
				local __pp = subinstr("`__pp'", ":", "", 1)
				if "`__pp'" == "" local __pp 1
				if "`__tvl_`__cv''" != "" {
					mata: SaomMNAddCrossCovTV(__nwsaom_mn_M`__s', "`__e'", "`__tvl_`__cv''", `nodes', `__pp', `=`nw1'-1')
					continue
				}
				mata: SaomMNAddCrossCov(__nwsaom_mn_M`__s', "`__e'", "`__cv'", `nodes', `__pp')
				continue
			}
			if "`__pp'" == "" mata: st_local("__pp", strofreal(SaomMNDefaultParam("`__e'")))
			local __os = 3 - `__s'
			if `__tmany' {
				local __nE = `nodes' - `__nA1'
				// RSiena reads the other network's (or the own network's) node with the index of an event for these effects: defined only when the events are not more than the actors
				if (`__tm`__s'' & inlist("`__e'", "divinaltintn", "joutmix", "gwespfbmix") & `__nE' > `__nA1') | (`__tm`__os'' & inlist("`__e'", "outoutactintn", "outoutavintn") & `__nE' > `__nA1') {
					di "{p 0 0 2}{err}`__e' needs at most as many events as actors when a two-mode network is combined with a one-mode one (the effect indexes both networks by the same node number).{p_end}"
					error 198
				}
				if `__tm`__os'' & "`__e'" == "toany" {
					di "{err}toany needs a one-mode other network."
					error 198
				}
			}
			mata: __nwsaom_dgo = SaomMNDeg(`__os'); __nwsaom_dgs = SaomMNDeg(`__s')
			mata: SaomMNAddCross(__nwsaom_mn_M`__s', "`__e'", `nodes', `__pp', __nwsaom_dgo[1], __nwsaom_dgs[2], __nwsaom_dgo[3], __nwsaom_dgo[2], __nwsaom_dgo[5])
		}
	}
	local hasbeh = ("`behavior'" != "")
	if `hasbeh' {
		if "`beheff1'`beheff2'`beheff12'`beheff21'" == "" {
			if `__evbeh' local beheff1 "linear quadratic"
			else if `__tm1' {
				local beheff1 "linear quadratic"
				local beheff2 "avalt"
			}
			else local beheff1 "linear quadratic avalt"
		}
		// covariate, shape and further network effects named as family:variable (see _nwsaom_mnbeh.ado)
		_nwsaom_mnbeh, nodes(`nodes') eff1(`beheff1') eff2(`beheff2')
		local beheff1 "`r(eff1)'"
		local beheff2 "`r(eff2)'"
		local __bcovs "`r(covs)'"
		mata: __nwsaom_mn_Mbeh = SaomBehaviorModel()
		mata: __nwsaom_mn_Mbeh.init()
		mata: (void) SaomMBAddTerms(__nwsaom_mn_Mbeh, "`beheff1'", "beh_")
		mata: st_local("__n1", strofreal(__nwsaom_mn_Mbeh.nterms))
		mata: (void) SaomMBAddTerms(__nwsaom_mn_Mbeh, "`beheff2'", "beh_")
		mata: st_local("__n2", strofreal(__nwsaom_mn_Mbeh.nterms - `__n1'))
		// coefficient names: covariate / shape terms get their readable names; the terms of the second network the prefix beh2_
		mata: SaomBehCovRename(__nwsaom_mn_Mbeh, tokens("`__bcovs'"))
		mata: SaomMNPrefix2(__nwsaom_mn_Mbeh, `__n1')
		// behavior effects of both networks (beheff12: the first network of the effect is net1, beheff21: it is net2)
		mata: (void) SaomMNAddBoth(__nwsaom_mn_Mbeh, "`beheff12'", 0, "beh12_")
		mata: (void) SaomMNAddBoth(__nwsaom_mn_Mbeh, "`beheff21'", 1, "beh21_")
		mata: SaomMNAddBehInt(__nwsaom_mn_Mbeh, "`behint'")
		mata: st_local("__n34", strofreal(__nwsaom_mn_Mbeh.nterms - `__n1' - `__n2'))
		mata: __nwsaom_mn_net2flag = (J(1, `__n1', 0), J(1, `__n2', 1), J(1, `__n34', 0))
		mata: __nwsaom_mn_Mbeh.setsimmean(SaomMNSimMean(__nwsaom_mn_Bw, __nwsaom_mn_behmax - __nwsaom_mn_behmin))
	}
	// theta0() / fix(): starting values and fixed effects, in the order of the coefficients (net1_*, net2_*, beh_*)
	if "`theta0'`fix'" != "" {
		mata: st_local("__cnall", invtokens(("net1_" :+ __nwsaom_mn_M1.coefnames, "net2_" :+ __nwsaom_mn_M2.coefnames)))
		if `hasbeh' {
			mata: st_local("__cnb", invtokens(__nwsaom_mn_Mbeh.coefnames))
			local __cnall `__cnall' `__cnb'
		}
		local __pall : word count `__cnall'
		if "`theta0'" != "" {
			local __nt : word count `theta0'
			if `__nt' != `__pall' {
				di "{p 0 0 2}{err}theta0() must supply exactly `__pall' starting value(s), in the order: `__cnall'.{p_end}"
				error 198
			}
			mata: __nwsaom_mn_theta0 = strtoreal(tokens("`theta0'"))
		}
		if "`fix'" != "" {
			if "`fix'" == "_all" local fix "`__cnall'"
			foreach __w of local fix {
				if !`: list __w in __cnall' {
					di "{err}fix(): `__w' is not one of the effects: `__cnall'."
					error 198
				}
			}
			local __fm ""
			foreach __w of local __cnall {
				local __fm `__fm' `: list __w in fix'
			}
			mata: __nwsaom_fixmask = strtoreal(tokens("`__fm'"))
		}
	}
	tempname b V R tc tg
	if `hasbeh' {
		mata: __nwsaom_mnb_post((.), (.), (.), `k0', `k3', `firstg', ("`sym1'" != ""), ("`sym2'" != ""), "`b'", "`V'", "`R'", "`tc'", "__NWSAOM_MN_COEFNAMES__", "`tg'")
	}
	else mata: __nwsaom_mn_post((.), (.), `k0', `k3', `firstg', ("`sym1'" != ""), ("`sym2'" != ""), "`b'", "`V'", "`R'", "`tc'", "__NWSAOM_MN_COEFNAMES__", "`tg'", "`__gmmitems'")
	local __cn "$__NWSAOM_MN_COEFNAMES__"
	macro drop __NWSAOM_MN_COEFNAMES__
	matrix colnames `b' = `__cn'
	matrix colnames `V' = `__cn'
	matrix rownames `V' = `__cn'
	matrix colnames `tg' = `__cn'
	ereturn post `b' `V', depname(SAOM) obs(`nodes')
	ereturn matrix target = `tg'
	ereturn scalar nwaves = `nw1'
	ereturn scalar has_behavior = `hasbeh'
	ereturn scalar behevents = `__evbeh'
	ereturn scalar twomode1 = `__tm1'
	ereturn scalar twomode2 = `__tm2'
	if `__tmany' {
		ereturn scalar n_actors = `__nA1'
		ereturn scalar n_events = `nodes' - `__nA1'
	}
	ereturn local estat_cmd "nwsaom_estat"
	capture mata: mata drop __nwsaom_mn_theta0
	local P = `nw1' - 1
	forvalues __k = 1/`P' {
		local __rn "`__rn' period`__k'"
	}
	matrix colnames `R' = `__rn'
	if `hasbeh' matrix rownames `R' = rate_net1 rate_net2 rate_beh se_net1 se_net2 se_beh
	else matrix rownames `R' = rate_net1 rate_net2 se_net1 se_net2
	ereturn matrix rates = `R'
	matrix `tc' = `tc'
	ereturn matrix tconv = `tc'
	ereturn scalar tconv_max = scalar(`tc'_max)
	if "`__gmmitems'" != "" ereturn local gmm "`__gmmitems'"
	ereturn local cmd "nwsaom_multinet"
	// the missing data and the composition change of the fit (nwsaom ml and nwsaom bayes read them)
	if `__mnmiss' ereturn local missnet "_nwdata"
	if `hasbeh' {
		mata: st_local("__mnbm", strofreal(sum(J(1, 1, 0)) + sum(_SaomMNMissCount())))
		if `__mnbm' > 0 ereturn local missbeh "_nwdata"
	}
	foreach __o in present joinat leaveat {
		if `"``__o''"' != "" ereturn local `__o' `"``__o''"'
	}
	ereturn local cmdline `"`__mn_cmdline'"'
	ereturn local version "1.16.1"
	_nwsaom_postengine
	di
	if `__tmany' di as text "{p 0 0 2}Several co-evolving networks (Method of Moments), `nw1' waves, `__nA1' actors and `=`nodes'-`__nA1'' events (network " cond(`__tm1', "1", "2") " is two-mode){p_end}"
	else di as text "{p 0 0 2}Several co-evolving networks (`=cond("`__gmmitems'" != "", "Generalized ", "")'Method of Moments), `nw1' waves, `nodes' actors{p_end}"
	di
	_nwsaom_tabopts __mn_t, `__mn_tabopts'
	ereturn display, `__mn_t'
	di as text "Rates (estimated):"
	_nwsaom_matlist e(rates), format(%8.3f) border(top bottom)
	di as text "Overall maximum convergence ratio: " as result %5.3f e(tconv_max) as text " (criterion: below 0.25; " cond(e(tconv_max) < 0.25, "met", "{bf:not met}") ")"
	if e(tconv_max) >= 0.25 di as text "To refit starting from these estimates, type {bf:nwsaom refit}."
	if "`ml'" != "" nwsaom_ml, `mloptions' `__mn_tabopts'
end
