/*
 * Copyright (C) 2026 Thomas U. Grund
 * This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
 * nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
 * Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
 * that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
 * or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
 */
/*
	unw_saom.do -- native SAOM (stochastic actor-oriented model) estimation
	core for nwcommands (nwsaom).

	See the development notes (scope/status) and the development notes
	(design reference) for the full account. Summary: this file contains its
	own copy of the graph/model/term classes SaomGraph/SaomModel/SaomTermData
	and the sn_stat_X/sn_change_X term functions (copied from nwergm's
	unw_ergm.do and renamed, see the section right after `mata:`), because a
	SAOM ministep's per-alternative objective-function delta is, for every
	v1 effect (outdegree, reciprocity, nodematch), mathematically identical
	to the dyad-local change statistic of the same ERGM term. nwsaom does
	not need nwergm to be installed.

	Compiled into lnwcommands.mlib (see lib/build.do). For development and
	tests, `do unw_core.do` then `do unw_saom.do`.

	Clean-room implementation against the published SAOM statistical
	definition (Snijders 1996, 2001, 2005 "Models for Longitudinal
	Network Data"; Snijders, van de Bunt & Steglich 2010 "Introduction to
	stochastic actor-based models for network dynamics" - the Method of
	Moments / Robbins-Monro estimator these describe is v1's own
	estimator). No RSiena source code, comment, or identifier is copied
	here.
*/

set matastrict on

mata:

/* ===================================================================
   Graph / model / term machinery used by the SAOM code below.

   Copied from nwergm's unw_ergm.do (same author; nwergm is GPL-3 and
   its term definitions follow the Statnet `ergm` R package) so that
   nwsaom is self-contained and can be installed with or without
   nwergm. Renamed so that both libraries can be loaded side by side:
   SaomGraph/SaomModel/SaomTermData -> SaomGraph/SaomModel/SaomTermData,
   stat_X()/change_X() -> sn_stat_X()/sn_change_X(), ergm_X() -> sn_X(),
   _ergm_X() -> _sn_X(). Behaviour is identical to the originals; the
   SAOM-specific terms are the change_saom_* functions further down.
   =================================================================== */

/* ===================================================================
   SaomGraph: mutable, toggle-friendly binary graph state for MCMC.
   =================================================================== */
class SaomGraph {
	real scalar n
	real scalar directed
	pointer rowvector adjout	// adjout[i]: asarray handle; keys = neighbors reachable via an outgoing tie from i (out-neighbors if directed, all neighbors if undirected); values unused (always 1)
	pointer rowvector adjin		// directed only; adjin[i]: asarray handle of in-neighbors of i
	real colvector dout		// out-degree (directed) or degree (undirected)
	real colvector din		// in-degree (directed only; unused/left at 0 for undirected)
	real scalar nties		// number of ties: arcs (directed) or edges (undirected)
	real matrix elist		// live-edge array: rows 1..nties hold canonical (i,j)
					// pairs for every current tie (directed: (tail,head)
					// as toggled; undirected: (min,max)); rows beyond
					// nties are stale capacity, never read. Maintained
					// incrementally by toggle() (O(1)-amortized append
					// via capacity doubling, O(1) removal via swap-
					// with-last) so TNT's own tie-pick never has to
					// rebuild the tie list from scratch - see
					// ergm_propose_tnt()'s own header comment and
					// the development notes' harmonisation-unit-80
					// entry for the benchmarked payoff (this replaced
					// an O(n+nties)-per-proposal cost measured at
					// ~185x the uniform proposal's own cost).
	pointer scalar edgepos		// asarray("real",2): canonical (i,j) -> row
					// index (1..nties) in elist, for O(1) removal.
	real scalar sp_cache_enabled	// 0 unless enable_sp_cache() has been
					// called (opt-in - see that method's own
					// header comment for why); toggle() checks
					// this once (a single boolean test) before
					// doing any shared-partner bookkeeping, so
					// models that never use gwesp pay nothing.
	pointer scalar sp_counts	// asarray("real",2), only allocated when
					// sp_cache_enabled: canonical (a,b) -> current
					// shared-partner count. Sparse - pairs with a
					// count of 0 are simply absent, never stored.
	real scalar bipartite		// 0 (default, one-mode) or 1 - set once via
					// set_bipartite(), never touched by init()
					// itself, mirroring sp_cache_enabled's own
					// "opt-in, called once after init" contract.
	real colvector mode		// n x 1, 1/2 per node - only meaningful when
					// bipartite==1. Deliberately NOT the R/Statnet
					// convention of "mode-1 nodes are a contiguous
					// 1..bipartite prefix" - every other part of
					// this package (nodecov/nodematch/edgecov/...)
					// already assumes node index i is exactly
					// nwset's own row/label order with no
					// reordering anywhere, so this field is a
					// general, non-contiguous per-node label
					// instead (see the development notes' own
					// bipartite-terms planning note for the full
					// reasoning).
	real colvector mode1nodes	// cached node indices with mode==1, built
	real colvector mode2nodes	// once by set_bipartite() - every bipartite
					// dyad-space computation (proposal, MPLE
					// design matrix, brute-force certification)
					// works off these two lists, never re-scans
					// `mode` itself.
	real scalar has_dyadmask	// 0 (default) or 1 - set once via
					// set_dyadmask() (constraints, first piece -
					// the development notes' "Constraints beyond
					// v1's free binary dyad space" row), mirroring
					// bipartite/sp_cache_enabled's own "opt-in flag,
					// never touched by init() again" contract.
					// Read ONLY by the proposal layer
					// (ergm_propose_uniform_masked(),
					// ErgmNativeSetup()'s own native-ineligibility
					// check) - full_statistic()/MPLE's own design-
					// matrix build never consult it, deliberately:
					// a "fixed" dyad still contributes its true
					// observed state to every term's sufficient
					// statistic, only the MCMC proposal is barred
					// from ever touching it.
	real matrix freedyadmat		// n x n boolean (1 = eligible/free, 0 =
					// fixed at its current observed value);
					// only meaningful when has_dyadmask==1.
	real scalar nfreedyads		// total FREE dyad count over the canonical
					// dyad space (bipartite/directed/undirected,
					// same walk _sn_count_free_onemode()/
					// _sn_count_free_bipartite() use) - a
					// constant, computed once by set_dyadmask()
					// (dyad ELIGIBILITY never changes mid-fit,
					// only which free dyads are currently tied
					// does) - ergm_propose_tnt_masked()'s own D.
	real matrix freeelist		// live list of CURRENTLY TIED dyads that
					// are ALSO free, same (i,j)-canonical/
					// O(1)-amortized-append/O(1)-swap-removal
					// contract as elist above, restricted to
					// the free subspace - only meaningful when
					// has_dyadmask==1, maintained by
					// set_dyadmask() (initial population from
					// the observed network) and toggle() (kept
					// current thereafter, gated on
					// freedyadmat[.] so a toggle on a fixed
					// dyad - never proposed during masked MCMC,
					// but not assumed impossible - cannot
					// corrupt it). ergm_propose_tnt_masked()'s
					// own "pick a random existing FREE tie"
					// branch needs this: G.elist also holds
					// FIXED ties, which must never be proposed
					// for removal.
	pointer scalar freeedgepos	// asarray("real",2): canonical (i,j) -> row
					// index (1..nfreeties) in freeelist, for
					// O(1) removal - the freeelist analogue of
					// edgepos above.
	real scalar nfreeties		// current count of live rows in freeelist
					// (<=nties always, since every free tie is
					// also a tie) - ergm_propose_tnt_masked()'s
					// own E.

	void init()
	void set_bipartite()
	void set_dyadmask()
	real scalar has_edge()
	void toggle()
	real rowvector neighbors_out()
	real rowvector neighbors_in()
	real scalar degree_out()
	real scalar degree_in()
	real scalar degree_total()
	real scalar common_neighbors()
	real matrix all_ties()
	real matrix to_dense()
	void enable_sp_cache()
	void sp_adjust()
	real scalar shared_partners()
	real scalar shared_partners_otp()
	real scalar shared_partners_itp()
	real scalar shared_partners_osp()
	real scalar shared_partners_isp()
	real scalar common_neighbors_in()
	real scalar shared_partners_rtp()
	real rowvector mutual_neighbors()
}


void SaomGraph::init(real scalar n0, real scalar directed0){
	real scalar i

	n = n0
	directed = directed0
	dout = J(n, 1, 0)
	din  = J(n, 1, 0)
	nties = 0
	elist = J(8, 2, 0)
	edgepos = &(asarray_create("real", 2))
	sp_cache_enabled = 0
	bipartite = 0
	has_dyadmask = 0
	nfreedyads = 0
	nfreeties = 0

	adjout = J(1, n, NULL)
	for (i=1; i<=n; i++) adjout[i] = &(asarray_create("real", 1))

	if (directed) {
		adjin = J(1, n, NULL)
		for (i=1; i<=n; i++) adjin[i] = &(asarray_create("real", 1))
	}
	else {
		adjin = adjout	// undirected: a tie is stored symmetrically in both
				// endpoints' own adjout, so "in" and "out" coincide -
				// aliasing avoids a second, redundant set of arrays.
	}
}

/*
	Opt-in bipartite marking (harmonisation unit 155 - see
	the development notes' own bipartite-terms plan), called once
	right after init(), mirroring enable_sp_cache()'s own contract.
	Deliberately does NOT reorder nodes or touch `directed` - a
	bipartite network is always undirected (nwergm.ado's own caller
	enforces this before ever reaching here, matching a real hard
	limit in R ergm itself, not a v1 simplification) - this method
	only records which of the two modes each existing node index
	belongs to. `modevec' is a real colvector, one entry per node,
	each either 1 or 2 - the exact numeric form nwergm.ado builds from
	NWdef::get_modes()'s own "1"/"2" string vector. Every downstream
	bipartite dyad-space computation (ergm_total_dyads(),
	ergm_propose_uniform(), SaomModel::build_mple_data(),
	ErgmCertifyChangeStat()) reads mode1nodes/mode2nodes, built once
	here via selectindex(), never modevec directly.
*/
void SaomGraph::set_bipartite(real colvector modevec){
	bipartite = 1
	mode = modevec
	// BUGFIX (harmonisation unit 155): selectindex() PRESERVES its
	// input's own orientation (a colvector argument returns a
	// colvector of indices, not a rowvector) - confirmed directly via
	// a standalone Mata repro, since this is easy to get backwards.
	// The original code here transposed the (already-correct) colvector
	// result, silently turning mode1nodes/mode2nodes into ROW vectors;
	// every caller's own rows(G.mode1nodes)/rows(G.mode2nodes) (the
	// mode-1/mode-2 node COUNT) then read as 1 regardless of the true
	// node counts, collapsing ergm_total_dyads()'s own bipartite branch
	// to always report 1 total dyad - caught via a real end-to-end
	// smoke test on an actual bipartite network (6x4 nodes), not by
	// inspection.
	mode1nodes = selectindex(modevec :== 1)
	mode2nodes = selectindex(modevec :== 2)
}


void SaomGraph::set_dyadmask(real matrix freemat){
	real scalar i, j, a, b
	real matrix obs

	has_dyadmask = 1
	freedyadmat = freemat
	if (sum(freemat) == 0) {
		errprintf("{p 0 2 2}freedyads()/blockdiag(): the given dyad-eligibility mask leaves no free dyad at all (freedyads(): an all-untied network; blockdiag(): every node in its own singleton block) - every dyad would be fixed, leaving no dyad for the MCMC proposal to ever toggle.{p_end}\n")
		exit(error(198))
	}

	// nfreedyads: total free-dyad count over the SAME canonical dyad-space
	// walk _sn_count_free_onemode()/_sn_count_free_bipartite() already
	// use for build_mple_data()'s own preallocation - inlined here rather
	// than called (those two are free functions taking G as a parameter;
	// a method has no "self" handle to pass itself as one) rather than
	// duplicated logic drifting from theirs, since both walks are the
	// exact same canonical-dyad enumeration this file already establishes
	// elsewhere (ergm_total_dyads(), all_ties(), build_mple_data()).
	nfreedyads = 0
	if (bipartite) {
		for (a=1; a<=rows(mode1nodes); a++) {
			for (b=1; b<=rows(mode2nodes); b++) {
				if (freedyadmat[mode1nodes[a], mode2nodes[b]]) nfreedyads++
			}
		}
	}
	else {
		for (i=1; i<=n; i++) {
			for (j=1; j<=n; j++) {
				if (i==j) continue
				if (!directed && j<i) continue
				if (freedyadmat[i,j]) nfreedyads++
			}
		}
	}

	// Live free-tie list (ergm_propose_tnt_masked()'s own "pick a random
	// existing FREE tie" branch) - populated from the network's CURRENT
	// ties, which at this point are exactly the OBSERVED ties (this
	// method is always called immediately after the graph is built from
	// the observed network, before any MCMC toggle ever runs).
	freeelist = J(8, 2, 0)
	freeedgepos = &(asarray_create("real", 2))
	nfreeties = 0
	obs = all_ties()
	for (i=1; i<=rows(obs); i++) {
		if (freedyadmat[obs[i,1], obs[i,2]]) {
			nfreeties++
			if (nfreeties > rows(freeelist)) freeelist = freeelist \ J(rows(freeelist), 2, 0)
			freeelist[nfreeties, .] = obs[i, .]
			asarray(*freeedgepos, (obs[i,1], obs[i,2]), nfreeties)
		}
	}
}


real scalar SaomGraph::has_edge(real scalar i, real scalar j){
	return(asarray_contains(*adjout[i], j))
}


void SaomGraph::toggle(real scalar i, real scalar j){
	real scalar ci, cj, k, was_edge, m, x
	real rowvector nbi, nbj

	ci = directed ? i : min((i,j))
	cj = directed ? j : max((i,j))
	was_edge = has_edge(i, j)

	// Shared-partner cache bookkeeping needs i's and j's own neighbor
	// sets exactly as they stand BEFORE this toggle mutates anything
	// below - captured here, once, regardless of add/remove, then
	// applied after the normal adjacency/elist bookkeeping (see
	// enable_sp_cache()'s own header comment for why this update is
	// correct and why it is a SEPARATE derivation from that method's
	// own from-scratch initialization formula).
	if (sp_cache_enabled) {
		nbi = neighbors_out(i)
		nbj = neighbors_out(j)
	}

	if (was_edge) {
		asarray_remove(*adjout[i], j)
		dout[i] = dout[i] - 1
		if (directed) {
			asarray_remove(*adjin[j], i)
			din[j] = din[j] - 1
		}
		else {
			asarray_remove(*adjout[j], i)
			dout[j] = dout[j] - 1
		}
		// O(1) removal from the live edge list: move the CURRENT LAST
		// live row into the removed edge's own slot (unless it already
		// IS the last row), then shrink the live count - never shifts
		// or rebuilds the rest of the array.
		k = asarray(*edgepos, (ci,cj))
		if (k != nties) {
			elist[k, .] = elist[nties, .]
			asarray(*edgepos, (elist[k,1], elist[k,2]), k)
		}
		asarray_remove(*edgepos, (ci,cj))
		nties = nties - 1
		// freedyads() follow-on (masked TNT, the development notes'
		// "Constraints beyond v1's free binary dyad space" row): mirror
		// the SAME O(1) swap-removal into freeelist/freeedgepos, but
		// ONLY for a free dyad - gated on has_dyadmask (a single cheap
		// flag check, mirroring sp_cache_enabled's own "pay nothing when
		// unused" contract) and freedyadmat[ci,cj] (masked MCMC only
		// ever toggles free dyads, but this method has no way to assume
		// that of every caller - e.g. a future code path calling
		// toggle() directly on a fixed dyad must never corrupt this
		// list, so the check stays explicit rather than assumed).
		if (has_dyadmask) if (freedyadmat[ci,cj]) {
			k = asarray(*freeedgepos, (ci,cj))
			if (k != nfreeties) {
				freeelist[k, .] = freeelist[nfreeties, .]
				asarray(*freeedgepos, (freeelist[k,1], freeelist[k,2]), k)
			}
			asarray_remove(*freeedgepos, (ci,cj))
			nfreeties = nfreeties - 1
		}
	}
	else {
		asarray(*adjout[i], j, 1)
		dout[i] = dout[i] + 1
		if (directed) {
			asarray(*adjin[j], i, 1)
			din[j] = din[j] + 1
		}
		else {
			asarray(*adjout[j], i, 1)
			dout[j] = dout[j] + 1
		}
		nties = nties + 1
		// O(1)-amortized append: double elist's own capacity only when
		// the live count would exceed it (standard dynamic-array
		// doubling - each doubling costs O(current capacity) but
		// happens only log2(nties) times in total), rather than
		// reallocating on every single toggle.
		if (nties > rows(elist)) elist = elist \ J(rows(elist), 2, 0)
		elist[nties, .] = (ci, cj)
		asarray(*edgepos, (ci,cj), nties)
		if (has_dyadmask) if (freedyadmat[ci,cj]) {
			nfreeties = nfreeties + 1
			if (nfreeties > rows(freeelist)) freeelist = freeelist \ J(rows(freeelist), 2, 0)
			freeelist[nfreeties, .] = (ci, cj)
			asarray(*freeedgepos, (ci,cj), nfreeties)
		}
	}

	// Adding tie (i,j) makes j a NEW shared-partner contributor for
	// every pair (i,x) where x is (already) a neighbor of j - and
	// symmetrically i for every pair (j,x); removing (i,j) undoes
	// exactly that. O(deg_i + deg_j) per toggle, not O(min(deg_i,deg_j))
	// per LOOKUP the way on-demand common_neighbors() costs when this
	// cache is not enabled.
	if (sp_cache_enabled) {
		m = was_edge ? -1 : 1
		for (x=1; x<=cols(nbj); x++) {
			if (nbj[x] != i) sp_adjust(i, nbj[x], m)
		}
		for (x=1; x<=cols(nbi); x++) {
			if (nbi[x] != j) sp_adjust(j, nbi[x], m)
		}
	}
}


real rowvector SaomGraph::neighbors_out(real scalar i){
	return(asarray_keys(*adjout[i])')
}


real rowvector SaomGraph::neighbors_in(real scalar i){
	if (directed) return(asarray_keys(*adjin[i])')
	return(asarray_keys(*adjout[i])')
}


real scalar SaomGraph::degree_out(real scalar i){
	return(dout[i])
}


real scalar SaomGraph::degree_in(real scalar i){
	if (directed) return(din[i])
	return(dout[i])
}


real scalar SaomGraph::degree_total(real scalar i){
	if (directed) return(dout[i] + din[i])
	return(dout[i])
}

/*
	Number of nodes k that are neighbors of BOTH i and j (undirected
	sense: k s.t. has_edge(i,k) and has_edge(j,k)) - the "shared
	partner" count GWESP needs. Iterates whichever of i/j has the
	smaller neighbor set, checking membership in the other's set -
	O(min(deg_i,deg_j)), not O(n).
*/
real scalar SaomGraph::common_neighbors(real scalar i, real scalar j){
	real rowvector nb
	real scalar k, cnt, a, b

	if (degree_out(i) <= degree_out(j)) {
		a = i; b = j
	}
	else {
		a = j; b = i
	}
	nb = neighbors_out(a)
	cnt = 0
	for (k=1; k<=cols(nb); k++) {
		if (nb[k] != b && has_edge(b, nb[k])) cnt++
	}
	return(cnt)
}

/*
	Enables the incremental shared-partner cache (Part XXV performance
	work, the development notes harmonisation unit 82): builds
	`sp_counts' from scratch in O(sum_i deg_i^2) = O(m*davg) - for each
	node i, every UNORDERED PAIR of i's own neighbors gains i as exactly
	one shared partner. This specific "iterate pairs of one node's own
	neighbors" formulation is deliberate, not incidental: an earlier,
	independently-prototyped version of this same cache (during this
	project's own initial development, before v1 shipped) instead tried
	to build it by iterating over EDGES ("for edge (i,j), for every
	other neighbor k of i: sp(j,k)+=1; for every other neighbor k of j:
	sp(i,k)+=1") and that formulation DOUBLE-COUNTS every pair of a
	shared node's own two edges - confirmed by direct comparison against
	brute-force common_neighbors() at the time, which is exactly why v1
	shipped with the on-demand version instead of this cache. Opt-in
	(never called automatically by init()) because it costs real memory
	and one-time setup work that only pays off for models that actually
	use gwesp - `nwergm.ado' calls this only when a gwesp() term is
	requested, immediately after bridging the graph and before any MCMC
	runs. Once enabled, toggle() maintains `sp_counts' incrementally
	forever after (see its own comment) - this method is meant to be
	called exactly once, right after the graph's own initial ties are in
	place, not repeatedly.
*/
void SaomGraph::enable_sp_cache(){
	real scalar i, j1, j2, m
	real rowvector nb

	sp_counts = &(asarray_create("real", 2))
	for (i=1; i<=n; i++) {
		nb = neighbors_out(i)
		m = cols(nb)
		for (j1=1; j1<=m-1; j1++) {
			for (j2=j1+1; j2<=m; j2++) {
				sp_adjust(nb[j1], nb[j2], 1)
			}
		}
	}
	sp_cache_enabled = 1
}

/*
	Adds `delta' to the cached shared-partner count for canonical pair
	(a,b), keeping `sp_counts' sparse (a pair whose count reaches exactly
	0 is removed rather than stored as an explicit zero - `nties' itself
	can reach into the hundreds of thousands, and most dyads never share
	a partner at all, so this matters for memory at scale).
*/
void SaomGraph::sp_adjust(real scalar a, real scalar b, real scalar delta){
	real scalar ca, cb, cur

	ca = min((a,b))
	cb = max((a,b))
	if (asarray_contains(*sp_counts, (ca,cb))) {
		cur = asarray(*sp_counts, (ca,cb)) + delta
	}
	else {
		cur = delta
	}
	if (cur == 0) asarray_remove(*sp_counts, (ca,cb))
	else asarray(*sp_counts, (ca,cb), cur)
}

/*
	O(1) shared-partner count when the cache is enabled; otherwise falls
	back to on-demand common_neighbors() (O(min(deg_i,deg_j))) - the
	exact same value either way, just a different cost. sn_stat_gwesp()/
	change_gwesp() call this instead of common_neighbors() directly so
	they automatically benefit once a caller enables the cache, with zero
	change needed to either function.
*/
real scalar SaomGraph::shared_partners(real scalar a, real scalar b){
	real scalar ca, cb

	if (!sp_cache_enabled) return(common_neighbors(a,b))
	ca = min((a,b))
	cb = max((a,b))
	if (asarray_contains(*sp_counts, (ca,cb))) return(asarray(*sp_counts, (ca,cb)))
	return(0)
}

/*
	Directed "outgoing two-path" (OTP) shared-partner count for the
	ORDERED pair (i,j): #{k : i->k and k->j} - i.e. the number of nodes
	k such that i-k-j forms a two-step directed path FROM i TO j
	(harmonisation unit 91, term-expansion wave 5). This is R ergm's own
	default shared-partner definition for directed networks (fresh-
	checked against `R/InitErgmTerm.dgw_sp.R`'s own `type="OTP"`
	default) - NOT symmetric in (i,j) the way the undirected
	`shared_partners()' above is (SP_OTP(i,j) != SP_OTP(j,i) in
	general), so it deliberately gets its own dedicated function rather
	than trying to generalize the existing one in place. No incremental
	cache (unlike `shared_partners()' above) - matches this session's
	own "decide term by term through profiling" discipline (unit 82's
	UTP cache was added only after evidence, not preemptively; the same
	standard applies here until evidence says otherwise). ITP/OSP/ISP/RTP
	(the other four directed shared-partner definitions R ergm supports
	via the same `type=' argument) are implemented in their own dedicated
	functions below (`shared_partners_itp()'/`_osp()'/`_isp()'/`_rtp()').
*/
real scalar SaomGraph::shared_partners_otp(real scalar i, real scalar j){
	real rowvector nb
	real scalar k, m, cnt

	nb = neighbors_out(i)
	cnt = 0
	for (m=1; m<=cols(nb); m++) {
		k = nb[m]
		if (k==j) continue
		if (has_edge(k,j)) cnt++
	}
	return(cnt)
}

/*
	Directed "incoming two-path" (ITP) shared-partner count for the
	ORDERED pair (i,j): #{k : j->k and k->i} - i.e. the mirror image of
	shared_partners_otp() above (fresh-checked against the real
	`statnet/ergm` C source, `src/changestats_dgw_sp.h`'s own type
	comment "ITP - Incoming two-path (i<-k<-j)", which reads exactly as
	`j->k->i`): ITP(i,j) = OTP(j,i) by construction, so this is a one-
	line reuse of the already-certified OTP function with its arguments
	swapped, not a second independent traversal.
*/
real scalar SaomGraph::shared_partners_itp(real scalar i, real scalar j){
	return(shared_partners_otp(j, i))
}

/*
	Directed "outgoing shared partner" (OSP) count for (i,j): #{k :
	i->k and j->k} - fresh-checked against the real `statnet/ergm` C
	source's type comment "OSP - Outgoing shared partner (i->k<-j)".
	UNLIKE OTP/ITP, this is SYMMETRIC in (i,j) (swapping i and j leaves
	the defining set unchanged) - and turns out to be EXACTLY what
	common_neighbors() above already computes when called on a directed
	graph (it always traverses via neighbors_out()/has_edge() in the
	"out" direction, regardless of `directed`), so this is a pure alias,
	not new traversal code.
*/
real scalar SaomGraph::shared_partners_osp(real scalar i, real scalar j){
	return(common_neighbors(i, j))
}

/*
	Directed "incoming shared partner" (ISP) count for (i,j): #{k :
	k->i and k->j} - fresh-checked against the real `statnet/ergm` C
	source's type comment "ISP - Incoming shared partner (i<-k->j)".
	Also symmetric in (i,j), like OSP, but needs its own traversal
	(common_neighbors_in(), below) since it walks IN-neighbors/checks
	arcs INTO the candidate k, the mirror image of common_neighbors()'s
	own out-neighbor/has_edge(b,k) discipline.
*/
real scalar SaomGraph::shared_partners_isp(real scalar i, real scalar j){
	return(common_neighbors_in(i, j))
}

/*
	Number of nodes k that point to BOTH i and j (k s.t. has_edge(k,i)
	and has_edge(k,j)) - the in-neighbor mirror of common_neighbors()
	above, needed for shared_partners_isp(). Same "iterate the smaller
	in-neighbor set, test membership in the other's" discipline,
	O(min(indeg_i,indeg_j)).
*/
real scalar SaomGraph::common_neighbors_in(real scalar i, real scalar j){
	real rowvector nb
	real scalar k, cnt, a, b

	if (degree_in(i) <= degree_in(j)) {
		a = i; b = j
	}
	else {
		a = j; b = i
	}
	nb = neighbors_in(a)
	cnt = 0
	for (k=1; k<=cols(nb); k++) {
		if (nb[k] != b && has_edge(nb[k], b)) cnt++
	}
	return(cnt)
}

/*
	Directed "reciprocated two-path" (RTP) count for (i,j): #{k : i<->k
	and k<->j} (k != j), where a<->b means BOTH has_edge(a,b) and
	has_edge(b,a) - i.e. k is a shared partner only through a MUTUAL tie
	on each leg, not a bare one-directional arc. This is R ergm's fifth
	and last directed shared-partner definition, fresh-checked against
	the real `statnet/ergm` C source's own `espRTP_change` comment
	("configurations for edge i->j such that i<->k and j<->k (with
	k!=j)", `src/changestats_dgw_sp.h`) - deliberately NOT derived from
	the type comment alone, same standard OTP/ITP/OSP/ISP were held to.
	SYMMETRIC in (i,j) like OSP/ISP (mutual() is itself symmetric), so
	RTP(i,j) == RTP(j,i) always - confirmed by construction, not just
	assumed, since both legs are mutual-tie tests with no directional
	asymmetry between i and j.
*/
real scalar SaomGraph::shared_partners_rtp(real scalar i, real scalar j){
	real rowvector nb
	real scalar k, m, cnt

	nb = neighbors_out(i)
	cnt = 0
	for (m=1; m<=cols(nb); m++) {
		k = nb[m]
		if (k==j) continue
		if (!has_edge(k,i)) continue		// require i<->k (mutual)
		if (has_edge(k,j) & has_edge(j,k)) cnt++	// require k<->j (mutual)
	}
	return(cnt)
}

/*
	Nodes with a MUTUAL (reciprocated) tie to x: #{k : x<->k}, as a row
	vector - the RTP analogue of `neighbors_out()'/`neighbors_in()',
	needed by `change_gwesp_rtp()'/`change_gwdsp_rtp()'/
	`change_esp_rtp()'/`change_dsp_rtp()' below to enumerate the dyads
	RTP-based statistics changed by an (i,j) toggle without rescanning
	every node in the graph. O(degree_out(x)), same cost class as
	`common_neighbors()'.
*/
real rowvector SaomGraph::mutual_neighbors(real scalar x){
	real rowvector nb, out
	real scalar m, k, cnt

	nb = neighbors_out(x)
	out = J(1, cols(nb), 0)
	cnt = 0
	for (m=1; m<=cols(nb); m++) {
		k = nb[m]
		if (has_edge(k,x)) {
			cnt++
			out[cnt] = k
		}
	}
	return(cnt ? out[1..cnt] : J(1,0,0))
}

/*
	All current ties as an nties x 2 matrix of (i,j) pairs. Directed:
	one row per arc. Undirected: one row per edge, canonicalized i<j.
	O(nties) - a direct slice of the live edge array toggle() already
	maintains incrementally (elist rows 1..nties); this used to be an
	O(n+nties) neighbor-set reconstruction (iterating every node's own
	adjacency to rebuild the list from scratch) before elist existed.
*/
real matrix SaomGraph::all_ties(){
	if (nties == 0) return(J(0, 2, 0))
	return(elist[1::nties, .])
}

/*
	Dense n x n 0/1 adjacency matrix (1 = tie present), matching the
	shape `nwset, mat(...)' expects - used only by nwergm's own `estat
	gof' (Part XX) to materialize a simulated network back into a real
	nw_def object so the package's own already-tested nwgeodesic/nwtriads
	commands can compute genuine goodness-of-fit comparison statistics on
	it, rather than reimplementing geodesic distance/triad census a
	second time. Not used anywhere in the MCMC inner loop itself - O(n +
	nties), called at most `nsim' times per `estat gof' call, the same
	"materialize outside the hot loop" discipline all_ties() already
	follows.
*/
real matrix SaomGraph::to_dense(){
	real matrix out
	real rowvector nb
	real scalar i, k

	out = J(n, n, 0)
	for (i=1; i<=n; i++) {
		nb = neighbors_out(i)
		for (k=1; k<=cols(nb); k++) out[i, nb[k]] = 1
	}
	return(out)
}

/* ===================================================================
   SaomTermData: generic per-term-instance parameter container.

   One instance per term appearing in a fitted model. Rather than a
   distinct Mata class per term (impossible to dispatch polymorphically
   in Mata anyway - see the function-pointer design below), every term
   instance carries the same, small set of possible auxiliary fields;
   each term's own statistic()/change() function reads only the fields
   it actually needs. This is the "C struct" alternative the design
   brief explicitly permits in place of C++ virtual classes.
   =================================================================== */
class SaomTermData {
	real scalar decay		// gwesp/gwdegree/gwodegree/gwidegree/gwdsp
	real colvector attr		// nodematch/nodecov/nodeicov/nodeocov/absdist/nodefactor/nodemix: node-indexed covariate (already numeric-coded)
	real matrix edgecovmat		// edgecov: dense n x n dyadic covariate
	real matrix edgecovpd		// nwsaom changing dyadic covariates: n x (n * periods), the period p matrix in columns (p-1)*n+1..p*n (td.edgecovmat holds the current period's matrix); 0 x 0 for every other term
	real matrix attrpd		// nwsaom time-varying covariates: n x periods, column p = the values used in period p (td.attr holds the current period's column); 0 x 0 for every other term
	real colvector levels		// nodematch(diff=TRUE)/nodefactor: distinct attribute levels present, one per output statistic (index k <-> levels[k])
	real matrix levelpairs		// nodemix: distinct UNORDERED level-pairs present, one row (a,b), a<=b, per output statistic
	string scalar sptype		// gwesp/gwdsp/gwnsp/esp/dsp: shared-partner definition on a DIRECTED network - "" (default) means the undirected/UTP definition (used as-is for undirected networks); one of "OTP"/"ITP"/"OSP"/"ISP"/"RTP" selects the corresponding directed definition (harmonisation unit 91 wave 5 added OTP; a later wave added ITP/OSP/ISP; RTP (reciprocated two-path) added last - all five of R ergm's own directed shared-partner types are now implemented).
	real scalar center		// nwsaom behsim (unw_saom.do): the behavior variable's similarity mean, subtracted from every tie's similarity (RSiena's simX centering). Unused by every other term.
	real scalar dynb		// nwsaom several behaviors: the behavior (2, 3, ...) a network term with the dependent behavior as covariate reads; missing = the first
	pointer(class SaomGraph scalar) scalar xnet	// nwsaom multiplex's crprod (unw_saom.do): a LIVE pointer to the OTHER co-evolving network's own current SaomGraph, re-pointed by SaomEstimateRMCoevNetNet()/SaomSimulateIntervalCoevNetNet() every time a fresh working copy of that other network is created (a fresh G1work/G2work per Robbins-Monro replicate) - addterm() stores &td0 (a POINTER into the caller's own td0 storage, not a copy), so mutating td.xnet through that same pointer from inside the estimator is visible to the registered term instance immediately, no re-registration needed. NULL/unused by every other term (nwergm never sets or reads it).
}

/* ===================================================================
   Term API: each term is a pair of Mata functions with a fixed
   signature, registered by name (see ErgmTermRegistry below). Adding a
   new term means writing one such pair (plus a short registry entry
   and Stata-side argument parsing in nwergm.ado) - the sampler, MPLE
   builder, and MCMLE controller never reference a term by name and
   never need to change.

     statistic:  real rowvector fn(class SaomGraph scalar G,
                                    class SaomTermData scalar td)
                 -> current value of this term's statistic(s) (length
                    = this term's own npar) on the whole graph G.

     change:     real rowvector fn(class SaomGraph scalar G,
                                    real scalar i, real scalar j,
                                    class SaomTermData scalar td)
                 -> the signed effect on this term's statistic(s) of
                    toggling dyad (i,j) on graph G (G is NOT yet
                    toggled when this is called - has_edge(i,j) still
                    reflects the pre-toggle state).
   =================================================================== */
real rowvector sn_stat_edges(class SaomGraph scalar G, class SaomTermData scalar td){
	return(G.nties)
}


real rowvector sn_change_edges(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	return(G.has_edge(i,j) ? -1 : 1)
}

/*
	Reciprocated-tie count (directed only). Toggling (i,j) can only
	affect the mutual count if the reverse tie (j,i) already exists;
	otherwise the toggle is change=0 for this term, exactly as
	confirmed from ergm's own c_mutual (src/changestats.c:2239) during
	the Part I study.
*/
real rowvector sn_stat_mutual(class SaomGraph scalar G, class SaomTermData scalar td){
	real scalar i, j, cnt
	real rowvector nb

	cnt = 0
	for (i=1; i<=G.n; i++) {
		nb = G.neighbors_out(i)
		for (j=1; j<=cols(nb); j++) {
			if (nb[j] > i && G.has_edge(nb[j], i)) cnt++
		}
	}
	return(cnt)
}


real rowvector sn_change_mutual(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	if (!G.has_edge(j,i)) return(0)
	return(G.has_edge(i,j) ? -1 : 1)
}

/*
	Homophily on a single categorical node attribute (exact match,
	v1 scope - see the development notes for the diff=/levels
	extension already anticipated by this same td.attr field). Counts
	ties whose two endpoints share the same (already numeric-coded)
	attribute value.
*/
real rowvector sn_stat_nodematch(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, cnt

	ties = G.all_ties()
	cnt = 0
	for (k=1; k<=rows(ties); k++) {
		if (td.attr[ties[k,1]] == td.attr[ties[k,2]]) cnt++
	}
	return(cnt)
}


real rowvector sn_change_nodematch(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	if (td.attr[i] != td.attr[j]) return(0)
	return(G.has_edge(i,j) ? -1 : 1)
}

/*
	Continuous node covariate (main effect): sum over ties of
	attr[i]+attr[j] - the same symmetric-sum definition Statnet's own
	nodecov uses for both directed and undirected networks (directional
	decomposition is nodeicov/nodeocov below, not a variant of plain
	nodecov itself - confirmed from the Part I study).
*/
real rowvector sn_stat_nodecov(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) tot = tot + td.attr[ties[k,1]] + td.attr[ties[k,2]]
	return(tot)
}


real rowvector sn_change_nodecov(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar v
	v = td.attr[i] + td.attr[j]
	return(G.has_edge(i,j) ? -v : v)
}

/*
	Directed sender covariate: sum over arcs of the SENDER's covariate
	value (attr[tail]) - equivalently attr . outdegree. Directed only.
*/
real rowvector sn_stat_nodeocov(class SaomGraph scalar G, class SaomTermData scalar td){
	real scalar i, tot
	tot = 0
	for (i=1; i<=G.n; i++) tot = tot + td.attr[i]*G.degree_out(i)
	return(tot)
}


real rowvector sn_change_nodeocov(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	return(G.has_edge(i,j) ? -td.attr[i] : td.attr[i])
}

/*
	Directed receiver covariate: sum over arcs of the RECEIVER's
	covariate value (attr[head]) - equivalently attr . indegree.
	Directed only.
*/
real rowvector sn_stat_nodeicov(class SaomGraph scalar G, class SaomTermData scalar td){
	real scalar i, tot
	tot = 0
	for (i=1; i<=G.n; i++) tot = tot + td.attr[i]*G.degree_in(i)
	return(tot)
}


real rowvector sn_change_nodeicov(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	return(G.has_edge(i,j) ? -td.attr[j] : td.attr[j])
}

/*
	Shared weighting kernel used by both the GWESP and GW(o/i)degree
	families (Hunter 2007): w(d) = exp(decay)*(1-(1-exp(-decay))^d),
	the contribution a single node/edge with "local count" d (a degree
	or a shared-partner count) makes to the sum. Both families are
	exactly "sum of w(local count) over some set of graph elements" -
	they differ only in which elements and which local count, which is
	exactly what makes k-star-family fixed-decay terms cheap additions
	once one of them exists (Stage 6/7 of the roadmap).
*/
real scalar sn_gw_kernel(real scalar d, real scalar decay){
	return(exp(decay) * (1 - (1-exp(-decay))^d))
}

/* ===================================================================
   Curved-parameter support (harmonisation unit 133, first slice):
   the theta -> eta map and its Jacobian for the geometrically weighted
   decay family, shared by every GW term (gwesp/gwdsp/gwnsp/gwdegree/
   gwodegree/gwidegree) when the decay itself is estimated rather than
   fixed. v1's own fixed-decay GW terms collapse the whole weighted sum
   into ONE canonical (eta-space) statistic per term, computed directly
   by sn_stat_gwesp()/change_gwesp() etc. below - a curved (free-decay)
   term instead needs the FULL vector of per-count statistics (e.g.
   esp(1), esp(2), ..., esp(n-2) for gwesp), each with its own eta
   value, related to the term's two THETA parameters (an overall
   weight, and the decay itself) via this nonlinear map. This is a
   deliberately standalone, independently certifiable first slice -
   NOT YET wired into SaomTermData/SaomModel/MPLE/MCMLE (a curved model
   cannot be requested through nwergm.ado yet); that wiring is later
   work once this piece is certified on its own.

   Clean-room reimplementation from the published Hunter (2007)
   geometrically-weighted construction, cross-checked numerically
   (not copied) against the installed R `ergm' package's own internal
   `ergm:::ergm_GWDECAY' object (ergm 4.13.0, confirmed via direct
   inspection, harmonisation unit 133) - see
   cscripts/test_nwergm_curved.do for the exact transcribed reference
   values. That inspection resolved a real ambiguity left open in
   the development notes' own earlier transcription (which was
   unsure whether ergm_GWDECAY's second free parameter is the decay
   alpha itself or log(alpha)): confirmed directly, by matching
   ergm_GWDECAY$map() against the closed-form GWESP weighted-sum
   formula to machine precision, that it is alpha itself, matching
   this project's own existing fixed-decay `td.decay' convention
   exactly (no extra log/exp reparameterization needed when a term
   transitions from fixed to curved).

   eta_i(theta_w, alpha) = theta_w * exp(alpha) * (1 - (1-exp(-alpha))^i),
   i = 1..n - i.e. theta_w is the usual GW term's own overall
   coefficient, exactly as reported today for a FIXED-decay term, and
   fixing alpha at a caller-chosen value collapses this whole vector
   back into a scalar multiple of v1's own single combined eta
   statistic (confirmed as an identity below, not merely plausible).
   =================================================================== */

/*
	Numerically stable log(1-exp(-a)) for a>0 (the standard two-branch
	form: expm1() avoids the catastrophic cancellation of computing
	1-exp(-a) directly when a is small and exp(-a) is close to 1;
	log1p() avoids a similar loss computing log(1-x) directly when x
	is close to 0, i.e. when a is large and exp(-a) is already small -
	both expm1()/log1p() confirmed as genuine Mata built-ins, not
	polyfilled, harmonisation unit 133). a<=0 is a caller error (alpha
	must be positive - ergm_GWDECAY's own minpar enforces alpha>=0)
	and returns missing rather than silently producing a wrong value.
*/
real scalar sn_log1mexp(real scalar a){
	if (a <= 0) return(.)
	if (a <= ln(2)) return(ln(-expm1(-a)))
	return(log1p(-exp(-a)))
}

/*
	theta -> eta map for the GW decay family: theta_w (overall weight,
	unconstrained) and alpha (decay, must be >0) -> an n-vector of
	canonical (eta-space) statistics, one per achievable shared-
	partner/degree count 1..n. Certified against R's own
	ergm:::ergm_GWDECAY$map() - see cscripts/test_nwergm_curved.do.
*/
real rowvector sn_gwdecay_map(real scalar theta_w, real scalar alpha, real scalar n){
	real scalar a, k
	real rowvector eta

	// a = log(1-exp(-alpha)), always < 0 for alpha>0 - deliberately a
	// SINGLE call on alpha itself, then reused (times k) inside the
	// per-k log1mexp call below. Collapsing this into one direct
	// sn_log1mexp(alpha*k) call per k is WRONG - that computes
	// exp(alpha)*(1-exp(-alpha*k)), not the required
	// exp(alpha)*(1-(1-exp(-alpha))^k) - caught only by tracing R's own
	// two-step `a <- log1mexp(x[2])` / `log1mexp(-a*i)' structure
	// literally rather than assuming a single substitution would do.
	a = sn_log1mexp(alpha)
	eta = J(1, n, .)
	for (k=1; k<=n; k++) eta[k] = theta_w * exp(alpha + sn_log1mexp(-a * k))
	return(eta)
}

/*
	Jacobian of sn_gwdecay_map() above: a 2 x n matrix, row 1 =
	d(eta_i)/d(theta_w), row 2 = d(eta_i)/d(alpha). Certified against
	R's own ergm:::ergm_GWDECAY$gradient() - see
	cscripts/test_nwergm_curved.do. Used later (curved MCMLE) both to
	project an eta-space Newton step back onto the 2-parameter theta
	space and, via the delta method, to transform eta's own sandwich
	covariance into a theta-space one.
*/
real matrix sn_gwdecay_gradient(real scalar theta_w, real scalar alpha, real scalar n){
	real scalar a, k
	real rowvector w, d_alpha

	a = sn_log1mexp(alpha)
	w = J(1, n, .)
	for (k=1; k<=n; k++) w[k] = exp(alpha + sn_log1mexp(-a * k))
	d_alpha = J(1, n, .)
	// exp(a*(k-1)) = (1-exp(-alpha))^(k-1) since exp(a) = 1-exp(-alpha)
	// by construction (a = log of exactly that quantity) - matches the
	// analytic derivative of eta_k = exp(alpha)*(1-(1-exp(-alpha))^k)
	// w.r.t. alpha term-for-term with R's own gradient() source.
	for (k=1; k<=n; k++) d_alpha[k] = theta_w * (w[k] - k * exp(a * (k-1)))
	return(w \ d_alpha)
}

/*
	Geometrically weighted edgewise shared partners (GWESP; Hunter
	2007). Undirected only in v1 (directed OTP/ITP/OSP/ISP variants -
	see the Part I study - are a roadmap item, not a cheap extension of
	this one: they need a directed common-neighbor definition this
	term does not compute). Statistic: exp(decay) * sum over edges
	(i,j) of [1-(1-exp(-decay))^p_ij], p_ij = number of shared
	partners of the tied dyad (i,j) - i.e. sum of sn_gw_kernel(p_ij,decay)
	over edges, same kernel as GWdegree, applied to shared-partner
	counts instead of degrees.

	Change statistic for toggling (i,j) has TWO parts, computed on the
	graph BEFORE the toggle (has_edge/common_neighbors both read
	pre-toggle state, matching every other change() function's own
	contract):
	  (1) the toggled dyad's own contribution, evaluated at its current
	      shared-partner count p_ij (this does not depend on whether
	      (i,j) itself is tied - shared partners are common neighbors,
	      unrelated to the direct tie).
	  (2) for every node k that is CURRENTLY a common neighbor of both
	      i and j, the two edges (i,k) and (j,k) already exist and each
	      have their own shared-partner count shift by +-1 (matching
	      the sign of the (i,j) toggle) - their contribution to the sum
	      changes accordingly. No other edge in the graph is affected.
	This is the standard published GWESP change-statistic construction
	(confirmed against ergm's own espOTP_change macro structure during
	the Part I study, though that C code additionally maintains a
	shared-partner cache for performance). v1 originally used
	common_neighbors() directly here (O(min(deg_i,deg_j)) per lookup,
	deemed sufficient at v1's own target scale); a real R-vs-Stata
	benchmark subsequently showed GWESP-involving models 40-68x slower
	than Statnet's own ergm() where GWESP-free models of similar or
	larger size were only ~3x slower (the development notes harmonisation
	unit 81), pinning the gap specifically on this shared-partner
	machinery - both functions below now call SaomGraph::shared_partners()
	instead, which is O(1) once a caller has enabled the incremental
	cache (unit 82) and falls back to the identical common_neighbors()
	computation otherwise, so this is a pure performance change with no
	effect on either function's own return value.
*/
real rowvector sn_stat_gwesp(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot, p

	if (td.sptype == "OTP") return(sn_stat_gwesp_otp(G, td))
	if (td.sptype == "ITP") return(sn_stat_gwesp_itp(G, td))
	if (td.sptype == "OSP") return(sn_stat_gwesp_osp(G, td))
	if (td.sptype == "ISP") return(sn_stat_gwesp_isp(G, td))
	if (td.sptype == "RTP") return(sn_stat_gwesp_rtp(G, td))
	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) {
		p = G.shared_partners(ties[k,1], ties[k,2])
		tot = tot + sn_gw_kernel(p, td.decay)
	}
	return(tot)
}

/*
	Directed OTP variants of GWESP/GWDSP (harmonisation unit 91,
	term-expansion wave 5) - dispatched to from `sn_stat_gwesp()'/
	`change_gwesp()'/`stat_gwdsp()'/`change_gwdsp()' above whenever
	`td.sptype == "OTP"' (set by `nwergm.ado' automatically whenever the
	network is directed, matching R ergm's own default `type="OTP"' for
	directed shared-partner terms - fresh-checked against
	`R/InitErgmTerm.dgw_sp.R'). `gwnsp' needs NO separate OTP variant:
	it is already a thin composition of gwdsp/gwesp (`stat_gwnsp() =
	stat_gwdsp(G,td) - sn_stat_gwesp(G,td)'), which will call the OTP
	dispatch above automatically once `td.sptype' is set - the
	composition itself is completely direction-agnostic.

	SP_OTP(a,b) = #{k : a->k and k->b} (see `SaomGraph::shared_partners_
	otp()' above) is NOT symmetric in (a,b), so toggling arc i->j
	affects two structurally DIFFERENT sets of other ordered pairs,
	unlike the undirected case's single symmetric neighbor loop:
	  (A) for every a with a->i (a is an IN-neighbor of i): i can serve
	      as the "k" connecting a->i->j, so SP_OTP(a,j) changes by
	      delta whenever arc i->j toggles.
	  (B) for every b with j->b (b is an OUT-neighbor of j): j can serve
	      as the "k" connecting i->j->b, so SP_OTP(i,b) changes by
	      delta.
	This is the same "own dyad term (esp only) + two adjustment loops"
	shape as the undirected functions, just with `neighbors_in(i)'/
	`neighbors_out(j)' replacing the undirected `neighbors_out(i)' used
	symmetrically for both loops there, and GWDSP's own dyad-space
	genuinely doubling in size (ALL n*(n-1) ORDERED pairs i != j, not
	just the n*(n-1)/2 unordered ones - SP_OTP(i,j) != SP_OTP(j,i) in
	general, so both directions must be enumerated separately).
*/
real rowvector sn_stat_gwesp_otp(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot, p

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) {
		p = G.shared_partners_otp(ties[k,1], ties[k,2])
		tot = tot + sn_gw_kernel(p, td.decay)
	}
	return(tot)
}

/*
	Directed ITP/OSP/ISP variants of GWESP/GWDSP (term-expansion "directed
	shared-partner types" wave, following the OTP wave above), fresh-
	derived from - and cross-checked line-by-line against - the real
	`statnet/ergm` C source (`src/changestats_dgw_sp.h`'s own
	`espITP_change`/`espOSP_change`/`espISP_change`/`dspITP_change`/
	`dspOSP_change`/`dspISP_change` macros, plus `src/changestats_dgw_sp.c`'s
	`all_calcs`/`all_calcs2` dispatch table), not just the one-line R-level
	type comment - getting a directed shared-partner definition backwards
	would silently corrupt every estimate that uses it.

	ITP(i,j) := OTP(j,i) (shared_partners_itp() above) - so ITP's change
	statistics are OTP's own two loops with every dyad MIRRORED: OTP's
	"(A) a in neighbors_in(i): adjust dyad (a,j) using OTP(a,j)" / "(B) b
	in neighbors_out(j): adjust dyad (i,b) using OTP(i,b)" become, for
	ITP, "(A') k in neighbors_in(i): adjust dyad (j,k) using OTP(k,j)" /
	"(B') k in neighbors_out(j): adjust dyad (k,i) using OTP(i,k)" -
	confirmed against `espITP_change'/`dspITP_change' directly (their own
	"hk"/"kt" dyad labels are exactly these mirrored pairs, traced through
	the C macro's own GETDDMUI cache-index arguments).

	OSP(i,j) := #{k: i->k, j->k} and ISP(i,j) := #{k: k->i, k->j} (both
	above) are SYMMETRIC in (i,j), unlike OTP/ITP - so toggling arc i->j
	affects exactly ONE family of other dyads for each (not two): OSP(i,q)
	for q in neighbors_in(j) (mirrored for ISP: ISP(p,j) for p in
	neighbors_out(i)). GWESP only sums over TIED arcs, and OSP(i,q) ==
	OSP(q,i) could be attributed to EITHER the (i,q) arc or the (q,i) arc
	independently (both, one, or neither may exist) - `change_gwesp_osp()'/
	`change_gwesp_isp()' therefore check has_edge() in BOTH directions per
	affected node, confirmed against `espOSP_change'/`espISP_change''s own
	two `IS_OUTEDGE()' guards. `change_gwdsp_osp()'/`change_gwdsp_isp()'
	need no such guard (GWDSP counts every dyad regardless of tie status)
	but must instead DOUBLE each loop iteration's contribution, since a
	single pass only ever visits the affected UNORDERED dyad {i,q} once
	while GWDSP's own statistic - like OTP/ITP's - counts BOTH ordered
	instances (i,q) and (q,i) (confirmed against the real C source's own
	`all_calcs2`/`gw_calc2` macros, which apply this exact `*2`
	specifically to OSP/ISP/RTP and nowhere else) - the direct-enumeration
	`stat_gwdsp()' (harmonisation unit 151) no longer materializes this
	unordered-pairs-doubled loop itself (it now sums `change_gwdsp_osp()'/
	`change_gwdsp_isp()' incrementally instead - see that function's own
	header comment), but the `*2' convention documented here is exactly
	what makes that telescoping sum land on the same total.
*/
real rowvector sn_stat_gwesp_itp(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot, p

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) {
		p = G.shared_partners_itp(ties[k,1], ties[k,2])
		tot = tot + sn_gw_kernel(p, td.decay)
	}
	return(tot)
}


real rowvector sn_stat_gwesp_osp(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot, p

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) {
		p = G.shared_partners_osp(ties[k,1], ties[k,2])
		tot = tot + sn_gw_kernel(p, td.decay)
	}
	return(tot)
}


real rowvector sn_stat_gwesp_isp(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot, p

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) {
		p = G.shared_partners_isp(ties[k,1], ties[k,2])
		tot = tot + sn_gw_kernel(p, td.decay)
	}
	return(tot)
}

/*
	Directed RTP variant of GWESP - term-expansion "RTP" wave, following
	OTP/ITP/OSP/ISP above. RTP(a,b) is SYMMETRIC (like OSP/ISP) but,
	unlike OSP/ISP, toggling arc i->j leaves every OTHER dyad's RTP
	value COMPLETELY UNCHANGED unless the REVERSE arc j->i already
	exists: RTP is defined purely on the derived MUTUAL-tie graph
	(a<->b), and if j->i is absent, dyad (i,j) is never mutual regardless
	of i->j's own state, so toggling i->j cannot add or remove any edge
	of that mutual-tie graph - confirmed against `espRTP_change''s own
	`htedge=IS_OUTEDGE(head,tail)' gate in the real `statnet/ergm' C
	source, and structurally identical to this file's own
	`sn_change_mutual()' gate (`if (!G.has_edge(j,i)) return(0)') above -
	RTP's own gate is the same fact, just consequential for a whole
	family of OTHER dyads' shared-partner counts here rather than for
	the toggled dyad's own contribution to a DIFFERENT term.

	When j->i DOES exist, toggling i->j flips whether j is a mutual
	partner of i (equivalently i a mutual partner of j) - i.e. adds or
	removes exactly one edge of the mutual-tie graph. That single edge
	change affects RTP(a,b) for two DISTINCT families of other dyads
	(unlike OSP/ISP's single family - RTP is not "one-sided" the way a
	shared OUTGOING or INCOMING target is, because the flipped mutual
	edge is itself symmetric and newly shared from BOTH i's and j's own
	side): (1) every k mutually tied to j gains/loses i as a shared
	RTP-partner for dyad (k,i)/(i,k), and (2) every k mutually tied to i
	gains/loses j as a shared RTP-partner for dyad (k,j)/(j,k) - fresh-
	derived from, and matching, `espRTP_change''s own four
	`L2kt'/`L2tk'/`L2kh'/`L2hk' loops (the first two collapse to family
	(1) here, the last two to family (2); each pair of C loops become
	one loop here with two `has_edge()' guards, the same
	one-loop-two-guard pattern `change_gwesp_osp()'/`change_gwesp_isp()'
	already use above for their own single family).
*/
real rowvector sn_stat_gwesp_rtp(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot, p

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) {
		p = G.shared_partners_rtp(ties[k,1], ties[k,2])
		tot = tot + sn_gw_kernel(p, td.decay)
	}
	return(tot)
}

/*
	transitiveties/cyclicalties (harmonisation unit 91, term-expansion
	wave 6, directed only) - fresh-checked against R ergm's own current
	`R/InitErgmTerm.transitiveties.R` (a file search found these two are
	NOT in the main `InitErgmTerm.R` dispatcher list any more - they get
	their own dedicated file, easy to miss without checking): R's own
	stated definitions are "the number of ties i->j such that there
	exists a two-path from i to j" (transitiveties) and "...from j to i"
	(cyclicalties). Both are threshold/existence indicators built
	directly on the OTP shared-partner machinery wave 5 just added:

	  transitiveties = sum over existing arcs (i,j) of I(SP_OTP(i,j)>=1)
	  cyclicalties   = sum over existing arcs (i,j) of I(SP_OTP(j,i)>=1)
	                   (SP_OTP(j,i) counts k with j->k and k->i - a
	                   two-path from j back to i, which together with
	                   the existing arc i->j closes a directed 3-cycle,
	                   hence the name)

	Change statistic for toggling arc (i,j), delta = has_edge(i,j)?-1:1:
	the SAME two families of affected shared-partner counts as
	`change_gwesp_otp()'/`change_gwdsp_otp()' above (SP_OTP(a,j) for a in
	neighbors_in(i); SP_OTP(i,b) for b in neighbors_out(j)) - but now
	each affected count only contributes to the sum through a THRESHOLD
	CROSSING (0->1 or 1->0), and only when the AFFECTED ARC ITSELF
	exists (both terms sum over existing arcs only), and — critically —
	transitiveties/cyclicalties read that threshold off DIFFERENT
	directed arcs than gwesp/gwdsp did, because each term uses a
	different orientation of SP_OTP as its own per-arc statistic:
	  - transitiveties needs SP_OTP(a,j) attributed to arc a->j itself
	    (`has_edge(a,j)'), and SP_OTP(i,b) attributed to arc i->b itself
	    (`has_edge(i,b)').
	  - cyclicalties needs SP_OTP(a,j) attributed to the REVERSED arc
	    j->a (`has_edge(j,a)', since cyclicalties(p,q) reads SP_OTP(q,p)
	    - here q=a,p=j means the arc in question is (p,q)=(j,a)), and
	    SP_OTP(i,b) attributed to the reversed arc b->i (`has_edge(b,i)').
	Own-arc term for transitiveties uses SP_OTP(i,j) itself (unaffected
	by toggling i-j, same reasoning as every shared-partner term above);
	for cyclicalties it uses SP_OTP(j,i) (also unaffected - i-j does not
	appear inside the SP_OTP(j,i) definition, since that function's own
	internal `k==i'/`k==j' guards exclude i and j as candidate
	intermediaries of their own endpoint pair).
*/
real rowvector sn_stat_transitiveties(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) {
		if (G.shared_partners_otp(ties[k,1], ties[k,2]) >= 1) tot++
	}
	return(tot)
}

/* ===================================================================
   SaomModel: an ordered list of term instances (name, npar, function
   pointers, SaomTermData). This is the ONLY place that knows a model
   is "a list of terms" - the sampler, MPLE builder and MCMLE
   controller (below) only ever call full_statistic()/full_change(),
   never a term by name, so adding a term to the registry (see
   nwergm.ado's own Stata-side dispatch) never requires touching them.
   =================================================================== */
class SaomModel {
	real scalar nterms
	string rowvector names		// one entry per term INSTANCE (not per coefficient)
	real rowvector npar		// coefficients contributed by each term instance
	pointer rowvector statfn	// pointer(real rowvector function) scalar, one per instance
	pointer rowvector chgfn	// pointer(real rowvector function) scalar, one per instance
	pointer rowvector td		// pointer(class SaomTermData scalar) scalar, one per instance
	string rowvector coefnames	// flat, length = sum(npar)

	// Native (C) MCMC backend config (harmonisation unit 83) - NOT part
	// of "what a model is" in any statistical sense; carried on SaomModel
	// purely because M already flows through every relevant call site
	// (ErgmNativeSetup(), ErgmMCMCSample(), ErgmMCMCSampleDiag(),
	// ErgmMCMLE()) and Mata class instances exhibit reference semantics
	// across function calls (the same property SaomGraph's own toggle()
	// already relies on for MCMLE's sequential design) - this avoids
	// needing genuine Mata "global" variables, which set matastrict on
	// does not support declaring inside function bodies the way this
	// unit's own first draft assumed (confirmed by direct trial). See
	// this file's own "Native (C) MCMC backend" section for the full
	// design.
	real scalar native_enabled
	real rowvector native_termcodes	// one entry per OUTPUT COLUMN (not per term instance - a multi-column term instance like nodefactor(3 levels) expands into 3 consecutive slots, one per level)
	real rowvector native_attridx		// per-slot: 1-based index into native_attrmat's own columns (0 = no attribute needed)
	real rowvector native_p1		// per-slot: generic scalar parameter #1 (decay for gw* terms; target level for nodefactor-family; low level for nodemix)
	real rowvector native_p2		// per-slot: generic scalar parameter #2 (high level for nodemix only; unused - left 0 - by every other term)
	real matrix native_attrmat		// one column per distinct attribute array actually needed across the model's own terms (native_attridx indexes into THIS, not into any one term's own td.attr)
	real rowvector native_covidx		// per-slot: 1-based index into native_covmatstack's own n-column BLOCKS (0 = no dyadic covariate matrix needed) - edgecov()/hamming() only; every other term leaves this 0, mirroring native_attridx's own "0 = unused" convention
	real matrix native_covmatstack		// distinct dense n x n dyadic covariate matrices needed across the model's own terms, horizontally concatenated as n-column blocks (block k = columns ((k-1)*n+1)..(k*n)) - a genuinely different shape from native_attrmat's own one-column-per-array convention (a dyadic covariate is one value per DYAD, not per node), so it cannot reuse that mechanism; native_covidx's block index times n tells the wire-protocol callers which columns to slice out and send as their own new dataset variables (see ErgmNativeSampleCore()'s own header comment on this)
	real scalar native_proposal
	real scalar native_lastaccept
	real scalar native_enabled_sample	// harmonisation unit 168 (freedyads() masked TNT native port): native_enabled itself stays FORCED TO 0 for a masked model (ErgmNativeBuildMPLEData()/ErgmNativeCurvedMPLEFit() have no mask awareness at all - MPLE keeps using its own already-correct Mata free-dyad-only path), but MCMC SAMPLING now has a real native masked proposal - this SEPARATE flag gates ONLY the two ErgmMCMCSample()/ErgmMCMCSampleDiag() call sites. For an UNMASKED model this is always set equal to native_enabled (byte-identical old behavior, single shared flag in practice) - the split only ever does anything for a masked model.
	real matrix native_maskmat		// G.freedyadmat, copied here only when native_enabled_sample==1 for a masked model - ErgmNativeSampleCore()'s own wire-protocol payload for the new dense n x n mask field, mirroring native_covmatstack's own "stash on M, read back by the wire-building function" contract

	real scalar fixed_density		// R ergm's own `constraints=~edges` (nwergm's `fixdensity` option): 0 (default, explicitly set by ErgmNativeSetup(), which runs for every model) or 1 - when 1, ErgmMCMCSample()/ErgmMCMCSampleDiag() dispatch to ErgmMCMCSampleSwap()/ErgmMCMCSampleDiagSwap() instead of their own ordinary single-toggle loop; not a dyad-eligibility mask like has_dyadmask above (that restricts WHICH dyads may be proposed; this changes the PROPOSAL SHAPE itself to a tie/non-tie swap that holds the total tie count invariant) - see those functions' own header comments. Native (C) port not attempted (v1 Mata-only, matching this option's own initial scope) - set alongside native_enabled/native_enabled_sample being forced to 0 for a fixed-density model in nwergm.ado.

	// Curved-parameter support (harmonisation unit 134, second slice -
	// generalizes unit 133's own single-term theta->eta map/gradient to
	// a full, possibly-mixed model). `curved' is 0 for every ordinary
	// term instance (theta IS eta, one-to-one) and 1 for a term whose
	// npar[t] eta-space columns are instead generated by a 2-parameter
	// (weight, decay) curved map - v1 scope is exactly
	// sn_gwdecay_map()/sn_gwdecay_gradient() for every curved term,
	// so no per-term function pointer is needed (unlike statfn/chgfn
	// above, which genuinely differ term to term). MPLE/MCMLE/SE wiring
	// that actually CONSUMES theta_to_eta()/theta_to_eta_jacobian()
	// below is later, separate work - not yet done.
	real rowvector curved

	// Fixed-coefficient (offset) support (harmonisation unit 183,
	// the development notes' own "Offsets/fixed-coefficient terms" row) -
	// PER COEFFICIENT/eta-column (length nparam(), same indexing as
	// `coefnames' - NOT per term instance like `curved' above, since a
	// single multi-column term instance, e.g. a 3-level `nodefactor()',
	// can have just ONE of its columns fixed while the others are still
	// estimated). `isfixed[k]==1' holds `coefnames[k]''s own coefficient
	// at `fixedvalue[k]' throughout MPLE/MCMLE rather than estimating
	// it, matching R ergm's own `offset()' formula wrapper - reported,
	// not estimated (SE exactly 0, matching R's own real output,
	// confirmed directly: `vcov(fit)' has an entirely zero row/column
	// for an offset coefficient, not merely a small value). v1 scope:
	// ordinary (non-curved) coefficients only - rejected at the
	// `nwergm.ado' validation stage for a curved term's own columns,
	// not silently mishandled here.
	real rowvector isfixed

	// Missing-dyad (observational) support: when obs_active==1 the MCMLE
	// draws a second, constrained sample (only the missing dyads free,
	// every observed dyad held fixed) from obs_G and estimates with the
	// difference of the two samples, as R ergm does for a network with NA dyads.
	real scalar obs_active
	pointer scalar obs_G
	pointer scalar obs_propfn
	real matrix obs_mask
	real rowvector fixedvalue
	// statistic transforms (R's Log()/Exp() operators), per coefficient
	// column: opkind 0 = none, 1 = log, 2 = exp; opparam = log0.  Empty
	// (0 columns) unless nwergm's logstat()/expstat() set them.
	real rowvector opkind
	real rowvector opparam

	void init()
	void addterm()
	void mark_curved()
	void mark_fixed()
	real rowvector freeidx()
	real scalar findcoef()
	real scalar nparam()
	real scalar ntheta()
	real rowvector theta_to_eta()
	real matrix theta_to_eta_jacobian()
	real rowvector project_eta_to_theta()
	string rowvector theta_coefnames()
	real rowvector full_statistic()
	real rowvector full_change()
	real rowvector change_toward_one()
	real matrix build_mple_data()
}


void SaomModel::init(){
	nterms = 0
	names = J(1, 0, "")
	npar = J(1, 0, .)
	statfn = J(1, 0, NULL)
	chgfn = J(1, 0, NULL)
	td = J(1, 0, NULL)
	coefnames = J(1, 0, "")
	native_enabled = 0
	native_enabled_sample = 0
	fixed_density = 0		// see this field's own class-header comment - this is the TRUE universal init site (init() always runs, unlike ErgmNativeSetup(), which is skipped entirely for a `nonative' fit, so relying on that call alone would leave this at Mata's own missing-value default - truthy in an if() - for every nonative model)
	obs_active = 0
	curved = J(1, 0, .)
	isfixed = J(1, 0, .)
	fixedvalue = J(1, 0, .)
	opkind = J(1, 0, .)
	opparam = J(1, 0, .)
}

/*
	Register one term instance. `cnames' must have length `npar' -
	the caller (nwergm.ado's term-dispatch code) is responsible for
	generating the right coefficient name(s) for this instance (e.g.
	"nodematch_sex" for a single-category match, or multiple names for
	a future diff=TRUE expansion) - the model object itself is
	agnostic to what a term "means", only how many numbers it produces.
*/
void SaomModel::addterm(string scalar name, real scalar npar0,
	pointer(real rowvector function) scalar sfn,
	pointer(real rowvector function) scalar cfn,
	class SaomTermData scalar td0,
	string rowvector cnames){

	nterms++
	names = (names, name)
	npar = (npar, npar0)
	statfn = (statfn, sfn)
	chgfn = (chgfn, cfn)
	td = (td, &td0)
	coefnames = (coefnames, cnames)
	curved = (curved, 0)
	isfixed = (isfixed, J(1, npar0, 0))
	fixedvalue = (fixedvalue, J(1, npar0, 0))
}

/*
	Marks the LAST-added term instance as curved (2 free theta
	parameters - weight and decay - generating its npar[nterms] eta
	columns via sn_gwdecay_map()). Deliberately "the last one added",
	not an arbitrary index - nwergm.ado's own term-dispatch code always
	calls this (if at all) immediately after the matching addterm(),
	mirroring how every other per-instance annotation in this codebase
	is set right at construction time, not patched in later by index.
*/
void SaomModel::mark_curved(){
	curved[nterms] = 1
}

/*
	Marks eta-space column `colidx' (1-based, into `coefnames'/`isfixed'/
	`fixedvalue' - NOT a term-instance index like mark_curved()'s own
	implicit "last term" convention, since a specific COLUMN, not term
	instance, is what a user names via offset()) as fixed at `value'.
	Called from `nwergm.ado' once per (coefname,value) pair in the
	user's own `offset()' option, after resolving each name against
	`coefnames' - this method itself does no name resolution, matching
	the existing division of labor (the Stata layer parses/validates
	user-facing option syntax; the Mata layer only ever indexes by
	position).
*/
void SaomModel::mark_fixed(real scalar colidx, real scalar value){
	isfixed[colidx] = 1
	fixedvalue[colidx] = value
}

/*
	1-based column indices of the NOT-fixed eta-space coefficients, in
	their original order - the reduced index set MPLE/MCMLE restrict
	their own estimating equations to when one or more coefficients are
	held fixed via offset(). Equals (1..nparam()) unchanged whenever no
	coefficient is fixed (the ordinary case, `isfixed' all zero).
*/
real rowvector SaomModel::freeidx(){
	return(selectindex(!isfixed))
}

/*
	1-based position of `cname' in `coefnames' (harmonisation unit 183,
	offset() support) - 0 if not found. `nwergm.ado' uses this to
	resolve each user-supplied "coefname value" pair in offset() to the
	eta-space column `mark_fixed()' actually needs, with a clear error
	on a typo'd name rather than a silent no-op.
*/
real scalar SaomModel::findcoef(string scalar cname){
	real scalar k
	for (k=1; k<=cols(coefnames); k++) if (coefnames[k]==cname) return(k)
	return(0)
}


real scalar SaomModel::nparam(){
	return(sum(npar))
}

/*
	Theta-space dimension: same as nparam() (eta-space dimension) for a
	model with no curved terms, strictly SMALLER whenever a curved term
	is present (its npar[t] eta columns collapse to exactly 2 theta
	parameters). Curved MPLE/MCMLE optimize in this smaller space;
	theta_to_eta() below maps a point in it back to the full eta vector
	every existing statistic/change/MCMC machinery already understands.
*/
real scalar SaomModel::ntheta(){
	real scalar t, tot

	tot = 0
	for (t=1; t<=nterms; t++) tot = tot + (curved[t] ? 2 : npar[t])
	return(tot)
}

/*
	Assembles the full eta-space vector (length nparam()) from a
	theta-space vector (length ntheta()): identity for every ordinary
	term's own theta value(s), sn_gwdecay_map() for a curved term's
	own (weight, decay) pair. Order matches coefnames/npar exactly (term
	by term, in registration order) - the same ordering convention every
	other flat vector in this class already uses.
*/
real rowvector SaomModel::theta_to_eta(real rowvector theta){
	real rowvector eta
	real scalar t, tpos, epos

	eta = J(1, nparam(), .)
	tpos = 1
	epos = 1
	for (t=1; t<=nterms; t++) {
		if (curved[t]) {
			eta[(epos..epos+npar[t]-1)] = sn_gwdecay_map(theta[tpos], theta[tpos+1], npar[t])
			tpos = tpos + 2
		}
		else {
			eta[(epos..epos+npar[t]-1)] = theta[(tpos..tpos+npar[t]-1)]
			tpos = tpos + npar[t]
		}
		epos = epos + npar[t]
	}
	return(eta)
}

/*
	Jacobian of theta_to_eta() above: nparam() x ntheta(), J[i,j] =
	d(eta_i)/d(theta_j). Block-diagonal by term (a curved term's own 2
	theta columns only ever affect ITS OWN eta rows, never another
	term's) - an ordinary term's own block is simply the identity
	(d(eta)/d(theta) = 1 when eta IS theta), a curved term's own block is
	sn_gwdecay_gradient()'s own 2 x npar[t] output, transposed to
	npar[t] x 2 to match this matrix's own (eta-row, theta-col)
	convention. Deliberately named `Jac', not `J' - `J' is Mata's own
	matrix-constant function (J(r,c,val)), used inside this very function
	to allocate the zero matrix below; shadowing it with a same-named
	local would be exactly the kind of subtle self-inflicted bug this
	project's own certification discipline exists to catch before it
	ships, not after.
*/
real matrix SaomModel::theta_to_eta_jacobian(real rowvector theta){
	real matrix Jac, g
	real scalar t, tpos, epos, k

	Jac = J(nparam(), ntheta(), 0)
	tpos = 1
	epos = 1
	for (t=1; t<=nterms; t++) {
		if (curved[t]) {
			g = sn_gwdecay_gradient(theta[tpos], theta[tpos+1], npar[t])
			Jac[(epos..epos+npar[t]-1), (tpos..tpos+1)] = g'
			tpos = tpos + 2
		}
		else {
			for (k=1; k<=npar[t]; k++) Jac[epos+k-1, tpos+k-1] = 1
			tpos = tpos + npar[t]
		}
		epos = epos + npar[t]
	}
	return(Jac)
}

/*
	Given a target point in eta-space (`eta_target', length nparam())
	and a weight matrix `W' (nparam() x nparam() - typically an inverse
	covariance, e.g. from a preceding closed-form logit fit's own
	cov.unscaled, or from an MCMLE iteration's own sample covariance)
	and a starting theta (length ntheta()), finds the theta minimizing
	the weighted sum of squares (eta_target - theta_to_eta(theta))' W
	(eta_target - theta_to_eta(theta)) - the shared core numerical step
	BOTH curved MPLE (later work: an initial value from an unconstrained
	logit fit) and curved MCMLE (later work: projecting each iteration's
	own eta-space Newton-step target back onto the smaller theta space)
	will reduce to; built once here so both can call the same certified
	routine rather than each reimplementing it.

	DECOUPLES EXACTLY by term, not merely as a convenient approximation:
	an ORDINARY term's own theta_to_eta() is the identity, so its block
	of the objective can always be driven to EXACTLY ZERO by setting
	that block of theta to that block of eta_target, regardless of what
	the curved block's own theta is chosen to be - i.e. the ordinary
	blocks never trade off against the curved block in the joint
	objective (completing the square in the ordinary block's own theta
	always has a zero-residual solution available, independent of the
	curved block), so minimizing the FULL joint weighted objective is
	identical to minimizing each term's own block independently. Each
	curved term's own 2-parameter block is solved by Gauss-Newton using
	the exact analytic Jacobian from theta_to_eta_jacobian() (no numeric
	differencing, no external optimizer needed for a 2-parameter
	problem with a closed-form derivative already in hand) - projecting
	`alpha' back to a small positive value if a step would drive it
	non-positive (`sn_gwdecay_map'/`_gradient' are only defined for
	alpha>0, matching R ergm's own `ergm_GWDECAY$minpar` constraint).
*/
real rowvector SaomModel::project_eta_to_theta(real rowvector eta_target, real matrix W,
	real rowvector theta_start, real scalar maxit, real scalar tol){

	real rowvector theta, target_block, resid, resid_try, delta, theta_try
	real matrix Jb, Wb
	real scalar t, tpos, epos, iter, obj0, obj1, step, halvings, found

	theta = J(1, ntheta(), .)
	tpos = 1
	epos = 1
	for (t=1; t<=nterms; t++) {
		if (curved[t]) {
			theta[(tpos..tpos+1)] = theta_start[(tpos..tpos+1)]
			target_block = eta_target[(epos..epos+npar[t]-1)]
			Wb = W[(epos..epos+npar[t]-1), (epos..epos+npar[t]-1)]
			resid = target_block - sn_gwdecay_map(theta[tpos], theta[tpos+1], npar[t])
			obj0 = resid * Wb * resid'
			for (iter=1; iter<=maxit; iter++) {
				Jb = sn_gwdecay_gradient(theta[tpos], theta[tpos+1], npar[t])'
				delta = (invsym(Jb' * Wb * Jb) * Jb' * Wb * resid')'

				// Damped Gauss-Newton (backtracking line search): an
				// undamped step here can overshoot just as badly as
				// ErgmCurvedMPLEFit()'s own analogous fix (unit 137)
				// found - measured directly running this function
				// INSIDE curved MCMLE's own per-iteration loop
				// (harmonisation unit 138), where the eta-space
				// Newton step's own raw target can be far from the
				// achievable curved manifold, especially early on:
				// an undamped projection drove decay to 105 and the
				// whole MCMC chain into a 0%-acceptance degenerate
				// region on a real test network. Halve the step
				// (up to 30 times) until it both keeps decay
				// positive AND does not increase the weighted
				// residual norm - the exact same textbook fix, just
				// checking improvement in the least-squares objective
				// here instead of a log-likelihood, since this
				// function solves a weighted-least-squares problem,
				// not a likelihood maximization.
				step = 1
				found = 0
				for (halvings=1; halvings<=30; halvings++) {
					theta_try = theta[(tpos..tpos+1)] + step :* delta
					if (theta_try[2] > 1e-6) {
						resid_try = target_block - sn_gwdecay_map(theta_try[1], theta_try[2], npar[t])
						obj1 = resid_try * Wb * resid_try'
						if (obj1 <= obj0) {
							found = 1
							break
						}
					}
					step = step / 2
				}
				if (!found) {
					// no improving, decay-positive step exists even
					// after 30 halvings - graceful boundary stop
					// (clamp decay to its floor, keep weight at its
					// own last valid value), matching
					// ErgmCurvedMPLEFit()'s own identical fix.
					theta[tpos+1] = 1e-6
					break
				}
				theta[(tpos..tpos+1)] = theta_try
				resid = resid_try
				if (obj0 - obj1 < tol) break
				obj0 = obj1
			}
			tpos = tpos + 2
		}
		else {
			theta[(tpos..tpos+npar[t]-1)] = eta_target[(epos..epos+npar[t]-1)]
			tpos = tpos + npar[t]
		}
		epos = epos + npar[t]
	}
	return(theta)
}

/*
	Theta-space coefficient names (length ntheta()): an ordinary term's
	own eta-space names unchanged (theta IS eta there), a curved term's
	own npar[t] internal eta-space names (e.g. "gwespfree_1".."_maxd" -
	never shown to the user) replaced by exactly 2 fixed display names,
	"gwesp_weight"/"gwesp_decay". Hardcoding that specific pair is a
	deliberate v1 simplification, not a general curved-term-naming
	scheme - matching this same file's own existing "not a fully
	independent per-term thing" convention for v1-scope simplifications
	(e.g. type() applying uniformly to every shared-partner term in a
	model rather than per-term) - v1 supports at most one curved term
	per model, and it is always this same weight/decay pair.
*/
string rowvector SaomModel::theta_coefnames(){
	string rowvector out
	real scalar t, tpos, epos

	out = J(1, ntheta(), "")
	tpos = 1
	epos = 1
	for (t=1; t<=nterms; t++) {
		if (curved[t]) {
			// names[t] is the underlying statistic family the curved
			// term was registered under (harmonisation unit 139: "esp"
			// for gwespfree(), "degree" for gwdegreefree() - each
			// reusing that family's own already-certified statistic/
			// change functions directly, exactly as their own
			// addterm() call sites do) - used here only to pick the
			// right pair of DISPLAY names; v1 still supports at most
			// one curved term per model (nwergm.ado's own mutual-
			// exclusivity checks enforce this), so no per-model
			// disambiguation beyond this lookup is needed.
			if (names[t] == "degree") {
				out[tpos] = "gwdegree_weight"
				out[tpos+1] = "gwdegree_decay"
			}
			else if (names[t] == "dsp") {
				out[tpos] = "gwdsp_weight"
				out[tpos+1] = "gwdsp_decay"
			}
			else if (names[t] == "nsp") {
				out[tpos] = "gwnsp_weight"
				out[tpos+1] = "gwnsp_decay"
			}
			else if (names[t] == "odegree") {
				out[tpos] = "gwodegree_weight"
				out[tpos+1] = "gwodegree_decay"
			}
			else if (names[t] == "idegree") {
				out[tpos] = "gwidegree_weight"
				out[tpos+1] = "gwidegree_decay"
			}
			else {
				out[tpos] = "gwesp_weight"
				out[tpos+1] = "gwesp_decay"
			}
			tpos = tpos + 2
		}
		else {
			out[(tpos..tpos+npar[t]-1)] = coefnames[(epos..epos+npar[t]-1)]
			tpos = tpos + npar[t]
		}
		epos = epos + npar[t]
	}
	return(out)
}


real scalar _sn_op_apply(real scalar kind, real scalar param, real scalar x){
	if (kind == 1) return(x == 0 ? param : ln(x))
	return(exp(x))
}


real rowvector SaomModel::full_statistic(class SaomGraph scalar G){
	real rowvector out, part
	real scalar t, pos, k

	out = J(1, nparam(), 0)
	pos = 1
	for (t=1; t<=nterms; t++) {
		part = (*statfn[t])(G, *td[t])
		for (k=1; k<=npar[t]; k++) {
			if (cols(opkind) >= pos) {
				if (opkind[pos] > 0) part[k] = _sn_op_apply(opkind[pos], opparam[pos], part[k])
			}
			out[pos] = part[k]
			pos++
		}
	}
	return(out)
}


real rowvector SaomModel::full_change(class SaomGraph scalar G, real scalar i, real scalar j){
	real rowvector out, part, raw
	real scalar t, pos, k

	out = J(1, nparam(), 0)
	pos = 1
	for (t=1; t<=nterms; t++) {
		part = (*chgfn[t])(G, i, j, *td[t])
		if (cols(opkind) > 0) {
			if (any(opkind[pos..(pos+npar[t]-1)] :> 0)) raw = (*statfn[t])(G, *td[t])
			for (k=1; k<=npar[t]; k++) {
				if (opkind[pos+k-1] > 0) {
					if (part[k] == 0) part[k] = 0
					else part[k] = _sn_op_apply(opkind[pos+k-1], opparam[pos+k-1], raw[k] + part[k]) - _sn_op_apply(opkind[pos+k-1], opparam[pos+k-1], raw[k])
				}
			}
		}
		for (k=1; k<=npar[t]; k++) {
			out[pos] = part[k]
			pos++
		}
	}
	return(out)
}

/* ===================================================================
   MPLE (maximum pseudolikelihood estimation; Hunter & Handcock 2006 -
   see the development notes Appendix A section 5). For every dyad
   (i,j), the change statistic "toward tie present" (NOT the raw
   change() value, which is signed by the dyad's CURRENT state - a tied
   dyad's own change() returns the REMOVAL effect, the negative of the
   addition effect) is used as a row of covariates; the observed tie
   indicator is the response. Fitting
       logit P(Y_ij=1 | Y_-ij) = theta' * covariates_ij
   by ordinary logistic regression on this design (done in Stata, via
   nwergm.ado, not here - see Part XII of the governing task brief: use
   Stata's own logit rather than reimplementing IRLS) recovers the MPLE
   theta. This is exactly the MLE when every term is dyad-independent
   AND the sample space itself is unconstrained (the "MPLE_is_MLE"
   shortcut Statnet itself also takes - see the development notes
   section 1 step 5); it is the STARTING VALUE for MCMLE otherwise.
   =================================================================== */

/*
	Change statistic for dyad (i,j) in the "toward tie present"
	direction, regardless of the dyad's current state - i.e. Δg_ij
	always means "value of g if Y_ij were set to 1", not "value of g if
	the CURRENT tie were toggled". change() itself is antisymmetric in
	the toggle direction (removing an existing tie is exactly the
	negative of adding it back), so this is simply change() negated
	when the dyad is currently tied.
*/
real rowvector SaomModel::change_toward_one(class SaomGraph scalar G, real scalar i, real scalar j){
	real rowvector chg

	chg = full_change(G, i, j)
	if (G.has_edge(i,j)) return(-chg)
	return(chg)
}

/*
	Build the MPLE design: one row per dyad (ordered pairs for a
	directed graph, i<j unordered pairs for undirected), columns =
	change_toward_one()'s own nparam() covariates, final column = the
	observed tie indicator (the response). Returned as a single real
	matrix - nwergm.ado splits it into a Stata dataset (covariates +
	response variable) and calls `logit ..., noconstant` (noconstant:
	the edges term already plays the role of an intercept; adding a
	second, redundant constant would make the design rank-deficient).
*/
real matrix SaomModel::build_mple_data(class SaomGraph scalar G){
	real matrix out
	real scalar i, j, ndyads, pos, p, a, b, masked

	p = nparam()
	masked = G.has_dyadmask

	// freedyads() (constraints, first piece - the development notes'
	// "Constraints beyond v1's free binary dyad space" row): a FIXED
	// dyad's own likelihood contribution is a constant given theta under
	// R ergm's own `constraints=~fixallbut(free)' (its tie state can
	// never differ from its observed value, so it drops entirely out of
	// the pseudolikelihood's dependence on theta) - confirmed directly
	// against real, installed R ergm 4.12.0 (`estimate="MPLE"' under
	// `fixallbut()' on a hand-built 6-node/15-dyad network with a 5-dyad
	// free mask reproduced R's OWN reported coefficient, -0.4054651,
	// EXACTLY logit(2/5) - the free-dyads-ONLY closed form - not
	// logit(8/15) (0.1335314, the unconstrained full-network density).
	// This means MPLE must skip fixed dyads' rows entirely, unlike
	// SaomModel::full_statistic() (used as MCMLE's own OBSERVED target,
	// deliberately unmasked - see that method's own comment) - a fixed
	// dyad still contributes its true observed value to the FULL
	// network's sufficient statistic that a constrained MCMLE fit is
	// solving to match, it just never appears as its own row in the
	// per-dyad pseudolikelihood design matrix.

	// harmonisation unit 155 (bipartite support, the development notes):
	// a bipartite model's own valid dyad space is ONLY cross-mode pairs
	// (mode1nodes x mode2nodes), never the full n(n-1)/2 undirected
	// space - iterating the ordinary loop below would silently include
	// same-mode pairs no toggle/proposal ever visits, corrupting the
	// pseudolikelihood with rows for dyads that can never actually be
	// tied.
	if (G.bipartite) {
		if (masked) ndyads = _sn_count_free_bipartite(G)
		else ndyads = rows(G.mode1nodes) * rows(G.mode2nodes)
		out = J(ndyads, p+1, 0)
		pos = 1
		for (a=1; a<=rows(G.mode1nodes); a++) {
			for (b=1; b<=rows(G.mode2nodes); b++) {
				i = G.mode1nodes[a]
				j = G.mode2nodes[b]
				if (masked) if (!G.freedyadmat[i,j]) continue
				out[pos, (1..p)] = change_toward_one(G, i, j)
				out[pos, p+1] = G.has_edge(i,j)
				pos++
			}
		}
		return(out)
	}

	if (G.directed) ndyads = G.n * (G.n - 1)
	else ndyads = G.n * (G.n - 1) / 2
	if (masked) ndyads = _sn_count_free_onemode(G)

	out = J(ndyads, p+1, 0)
	pos = 1
	for (i=1; i<=G.n; i++) {
		for (j=1; j<=G.n; j++) {
			if (i==j) continue
			if (!G.directed && j<i) continue
			if (masked) if (!G.freedyadmat[i,j]) continue
			out[pos, (1..p)] = change_toward_one(G, i, j)
			out[pos, p+1] = G.has_edge(i,j)
			pos++
		}
	}
	return(out)
}

// Free-dyad counters for build_mple_data()'s own preallocation above -
// split out rather than inlined so the exact same canonical dyad-space
// walk (one-mode vs bipartite) is never duplicated/risking drift between
// a counting pass and the real data-filling pass.
real scalar _sn_count_free_onemode(class SaomGraph scalar G){
	real scalar i, j, cnt
	cnt = 0
	for (i=1; i<=G.n; i++) {
		for (j=1; j<=G.n; j++) {
			if (i==j) continue
			if (!G.directed && j<i) continue
			if (G.freedyadmat[i,j]) cnt++
		}
	}
	return(cnt)
}


real scalar _sn_count_free_bipartite(class SaomGraph scalar G){
	real scalar a, b, i, j, cnt
	cnt = 0
	for (a=1; a<=rows(G.mode1nodes); a++) {
		for (b=1; b<=rows(G.mode2nodes); b++) {
			i = G.mode1nodes[a]
			j = G.mode2nodes[b]
			if (G.freedyadmat[i,j]) cnt++
		}
	}
	return(cnt)
}


/* ===================================================================
   SaomMinistep: one actor's single-tie-change opportunity.

   Actor i chooses among "toggle tie i->j" for every j != i, plus "no
   change", via a multinomial logit over the objective-function delta
   theta . M.full_change(G,i,j) - the SAME dyad-local change-statistic
   machinery nwergm's own MCMC already uses (see this file's own header
   and the development notes). "No change" is the reference
   alternative (utility normalized to 0, standard for a multinomial
   logit with one baseline category).

   Mutates G in place (via G.toggle()) if a real alternative is drawn.
   Returns the chosen j (1..n), or 0 if "no change" was drawn - callers
   that don't need this (e.g. SaomSimulateInterval) can discard it.

   `present' (harmonisation unit 33, composition change - "joiners and
   leavers", Huisman and Snijders 2003; see the development notes' own
   unit-33 entry for the full method/scope account) is an OPTIONAL
   trailing n x 1 real colvector, 1/0 per actor - when supplied, an
   ABSENT actor (present[j]==0) never acts (its rate is 0) but, as in
   RSiena (NetworkVariable::calculatePermissibleChanges(), "for
   comparability with siena3"), it stays among the alternatives j of an
   active ego; ties made to it vanish at the end of the period when it
   is still absent (setLeaversBack(); see SaomPeriodTimed()). Omitting `present' entirely (every pre-existing call
   site) is IDENTICAL to passing an all-ones vector - a true no-op,
   zero behavior change for any caller not yet updated for composition
   change. Does NOT restrict which actor i itself may be i - callers
   own that restriction (SaomSimulateInterval's own actor-draw step,
   for the SAME reason: presence gates the RATE/opportunity, decided at
   the caller level).
   =================================================================== */
/* SaomNetworkFullChangeGated(): harmonisation unit 167 (network-side
   endowment/creation) - the network-side analogue of
   SaomBehaviorModel::full_change()'s own `fntype' direction gating
   above, but deliberately built as a SEPARATE, SAOM-owned wrapper
   around SaomModel::full_change() rather than a new field on
   SaomModel itself - SaomModel is also nwergm's own static-ERGM
   estimation class, which has no "before/after direction" concept at
   all (a static ERGM has no ministep, only tie-present-or-not), so a
   `fntype'-style field added directly there would leak SAOM-only
   semantics into every nwergm code path forever. `fntype' here is
   instead an ordinary parameter, threaded through by whichever SAOM
   caller needs it - SaomModel/unw_ergm.do is untouched by this unit.

   Gating rule verified directly against real RSiena C++ source
   (`NetworkVariable.cpp`'s own `calculateTieFlipContributions()`,
   the exact same real source the behavior-side gate above was
   verified against): a creation-role move is a toggle FROM untied TO
   tied (`!G.has_edge(i,j)' BEFORE the toggle); an endowment-role move
   is a toggle FROM tied TO untied (`G.has_edge(i,j)' BEFORE the
   toggle) - i.e. "does this ministep create a new tie, or withdraw an
   existing one", evaluated on G's CURRENT (pre-toggle) state, exactly
   mirroring the behavior-side gate's own "is this ministep a value
   increase or decrease" check on `diff's sign. An eval-type term
   (fntype=0) is unaffected, exactly as on the behavior side. */
real rowvector SaomNetworkFullChangeGated(class SaomModel scalar M, real rowvector fntype,
	class SaomGraph scalar G, real scalar i, real scalar j){

	real rowvector out, full
	real scalar t, creation

	full = M.full_change(G, i, j)
	creation = !G.has_edge(i, j)		// BEFORE the toggle: untied -> tied is a creation-role move
	out = J(1, cols(full), 0)
	for (t=1; t<=cols(full); t++) {
		if (fntype[t] == 1 & creation) continue	// endowment: only on withdrawals (tied -> untied)
		if (fntype[t] == 2 & !creation) continue	// creation: only on new ties (untied -> tied)
		out[t] = full[t]
	}
	return(out)
}

/* SaomStructuralMatchesWaves(): structural zeros/ones ("expansion",
   2026-09-02) - nwsaom.ado's own registration-time validation helper.
   Returns 1 iff every dyad marked `structural[i,j]==1' holds the SAME
   tie value in BOTH `Gstart' and `Gend' - a frozen dyad that genuinely
   differs between the two observed waves means something toggled it
   despite being declared structurally fixed, a real data/declaration
   mismatch nwsaom.ado rejects with a clear error rather than silently
   simulating from an inconsistent starting assumption. */
real scalar SaomStructuralMatchesWaves(class SaomGraph scalar Gstart,
	class SaomGraph scalar Gend, real matrix structural) {

	real scalar n, i, j

	n = Gstart.n
	for (i=1; i<=n; i++) {
		for (j=1; j<=n; j++) {
			if (i == j) continue
			if (structural[i,j] != 1) continue
			if (Gstart.has_edge(i,j) != Gend.has_edge(i,j)) return(0)
		}
	}
	return(1)
}

real scalar SaomMinistep(class SaomGraph scalar G, class SaomModel scalar M,
	real rowvector theta, real scalar i, | real colvector present, real rowvector fntype,
	real matrix structural) {

	real scalar n, j, k, maxu, denom, draw, cum, choice, haspresent, hasfntype, hasstructural
	real rowvector u
	real rowvector chg

	n = G.n
	haspresent = (args() >= 5)
	// CONTENT-based (not args()>=6) - matching SaomNetCtxInit()'s own
	// content-based hasnetgate convention, since a caller reaching
	// past fntype to supply `structural' must pass SOME fntype value in
	// this slot even when it doesn't genuinely want gating (Mata's own
	// optional-argument ordering rule) - an args()-count check would
	// wrongly read that filler as a real fntype request.
	hasfntype = (args() >= 6) & (cols(fntype) > 0) & any(fntype :!= 0)
	// Structural zeros/ones ("expansion", 2026-09-02 - RSiena's own
	// dyad-level frozen-tie mechanism, see this file's own "Structural
	// zeros/ones" header comment above SaomBuildStructuralMask() for the
	// full design account). CONTENT-based detection (rows(structural)>0),
	// NOT args()-count-based - this file's own established lesson
	// (content-based hasnetgate/hasratecov in SaomNetCtxInit()): an args()==7 check would break the moment any FURTHER
	// optional argument is added after this one, forcing every future
	// caller reaching past it to also look "structural-active" even when
	// passing an empty filler matrix.
	hasstructural = (rows(structural) > 0)
	u = J(1, n, 0)		// u[j] for j!=i; u[i] itself unused (self-toggle undefined)
	for (j=1; j<=n; j++) {
		if (j == i) continue
		if (hasstructural) if (structural[i,j] == 1) continue
		chg = hasfntype ? SaomNetworkFullChangeGated(M, fntype, G, i, j) : M.full_change(G, i, j)
		u[j] = theta * chg'
	}

	// numerically stable softmax over {u[1..n excl. i, excl. absent, excl. structural], 0 for "stay"}
	maxu = 0	// "stay"'s own utility, always included as a candidate max
	for (j=1; j<=n; j++) {
		if (j == i) continue
		if (hasstructural) if (structural[i,j] == 1) continue
		if (u[j] > maxu) maxu = u[j]
	}

	denom = exp(0 - maxu)	// "stay"'s own exp term
	for (j=1; j<=n; j++) {
		if (j == i) continue
		if (hasstructural) if (structural[i,j] == 1) continue
		denom = denom + exp(u[j] - maxu)
	}

	draw = runiform(1,1) * denom
	cum = exp(0 - maxu)
	if (draw <= cum) {
		return(0)	// "stay" drawn - no toggle
	}
	choice = 0
	for (j=1; j<=n; j++) {
		if (j == i) continue
		if (hasstructural) if (structural[i,j] == 1) continue
		cum = cum + exp(u[j] - maxu)
		choice = j	// last alternative enumerated so far - fallback if draw==denom exactly (floating-point edge case)
		if (draw <= cum) break
	}

	G.toggle(i, choice)
	return(choice)
}

/* ===================================================================
   SaomSimulateInterval: forward-simulate G from "start of period" to
   "end of period" under a constant, actor-homogeneous rate function.

   Continuous-time construction: with n actors each at constant rate
   `rate`, the pooled process is Poisson(n*rate) over the unit interval
   [0,1) - so successive waiting times are i.i.d. Exponential(n*rate),
   and conditional on an opportunity occurring, the acting actor is
   uniform over 1..n (no Poisson-count generator needed). See
   the development notes' "The interval simulator" section.

   Mutates G in place. Returns the number of ministeps executed (used
   for rate re-estimation by the caller).

   `present' (harmonisation unit 33, composition change - same optional,
   backward-compatible convention as SaomMinistep()'s own identical
   parameter, see its own header comment for the full account): when
   supplied, restricts BOTH which actor gets to act (drawn uniformly
   from PRESENT actors only, not 1..n) AND the pooled rate (scaled by
   the PRESENT actor count, not G.n - real RSiena's own joiners/leavers
   construction: absent actors get no activation opportunities at all,
   so they cannot contribute to the pooled rate either), and is passed
   through to SaomMinistep() unchanged so an absent actor is also never
   offered as a tie-target alternative. Omitting `present' is IDENTICAL
   to every actor being present - a true no-op for every pre-existing
   call site.
   =================================================================== */
real scalar SaomSimulateInterval(class SaomGraph scalar G, class SaomModel scalar M,
	real rowvector theta, real scalar rate, | real colvector present) {

	real scalar t, steps, i, picked, haspresent, npresent
	real colvector presentIdx

	haspresent = (args() == 5)
	if (haspresent) {
		presentIdx = selectindex(present)
		npresent = length(presentIdx)
	}
	else npresent = G.n

	t = 0
	steps = 0
	while (t < 1) {
		t = t - ln(runiform(1,1)) / (npresent * rate)
		if (t < 1) {
			if (haspresent) i = presentIdx[ceil(runiform(1,1) * npresent)]
			else i = ceil(runiform(1,1) * G.n)
			if (haspresent) picked = SaomMinistep(G, M, theta, i, present)
			else picked = SaomMinistep(G, M, theta, i)
			steps = steps + 1
		}
	}
	return(steps)
}

/* ===================================================================
   SaomSimulateConditionalTime: conditional simulation, as in RSiena's
   CONDITIONAL estimation (its default for a single dependent network):
   ministeps at reference rate 1 until the current DISTANCE from the
   starting network (dyads that differ from Gstart; a toggle that
   restores a starting value lowers it, as in RSiena's
   EpochSimulation::runEpoch()) reaches `targetChange'; returns the
   elapsed time. Averaged over replicates at given effects, the elapsed
   time estimates the rate that reproduces the target distance.

   The estimators do not call this (conditional estimation uses the
   conditional mode of the interval simulators, which also return the
   statistics and scores - see SaomEstimateNet()). It is kept, with its
   native counterpart
   SaomSimulateCondTimeNative() and the batch condmode=1 of
   SaomBatchRun(), as a simulation utility; cscripts/test_nwsaom_native.do
   checks the native version against it.
   =================================================================== */
real scalar SaomSimulateConditionalTime(class SaomGraph scalar G, class SaomGraph scalar Gstart,
	class SaomModel scalar M, real rowvector theta, real scalar targetChange) {

	real scalar t, simDist, i, picked

	t = 0
	simDist = 0
	while (simDist < targetChange) {
		t = t - ln(runiform(1,1)) / G.n		// reference rate = 1 (verified, see this function's own header comment)
		i = ceil(runiform(1,1) * G.n)
		picked = SaomMinistep(G, M, theta, i)
		if (picked != 0) {
			// EpochSimulation::runEpoch()'s own stopping check compares
			// `simulatedDistance()' - CURRENT distance from the STARTING
			// network - against the target, NOT a monotonic count of
			// accepted toggles (a real, easy-to-miss subtlety: a toggle
			// that reverts a dyad back to its OWN starting value REDUCES
			// simulatedDistance, it does not count as "more progress" the
			// way a naive accepted-change counter would) - confirmed
			// directly from source, not assumed (see this function's own
			// header comment for the account, including the real,
			// disclosed numerical finding this correction was based on).
			if (G.has_edge(i, picked) == Gstart.has_edge(i, picked)) simDist = simDist - 1
			else simDist = simDist + 1
		}
	}
	return(t)
}

/* ===================================================================
   SaomScoredResult / SaomSimulateIntervalScored: a SEPARATE interval
   simulator for the Mata path of SaomEstimateNet()'s phases 1 and 3
   (Jacobian estimation) - see the development notes'
   "Robbins-Monro estimation" section. Deliberately not a modification of SaomMinistep/
   SaomSimulateInterval above (those stay exactly as certified in
   harmonisation unit 1 and are still what phase 2/3 and the native
   backend use) - this is a parallel implementation that additionally
   accumulates the ministep-choice SCORE vector, the standard
   likelihood-ratio/score-function derivative-estimator identity real
   RSiena's own `derivativeFromScoresAndDeviations()` (rsiena/R/phase1.r)
   uses: for a multinomial-logit ministep with utilities u_j =
   theta.chg(i,j), d/dtheta E[chg] = chg(chosen) - E_p[chg] (the CHOSEN
   alternative's own change-statistic vector minus its softmax-
   probability-weighted average over every alternative, including
   "stay", whose own chg is the zero vector by definition). Summed over
   every ministep in the simulated interval, this gives d/dtheta of the
   interval's own expected final statistic - the Jacobian phases 1 and 3
   of SaomEstimateNet() need (Cov(deviation, score) across many
   independent replicates, matching RSiena's own construction exactly).
   =================================================================== */
struct SaomScoredResult {
	real scalar steps
	real scalar t			// elapsed time (conditional simulation: the time the target distance took)
	real scalar nchanges		// ACCEPTED ministeps only (excludes "stay"); the rate's statistic is the end-vs-start distance instead (SaomEstimateNet())
	real rowvector score
	real rowvector rcscore		// one entry per ratecov() variable (2026-10-01: several); harmonisation unit 172 - covariate-rate coefficient's own SCORE (a compensated-counting-process martingale score, NOT a moment statistic), ONLY populated by SaomSimIntScoredRateCov(); see that function's own header comment for the real-RSiena-verified formula this reproduces (DependentVariable.cpp's accumulateRateScores())
}

struct SaomScoredResult scalar SaomSimulateIntervalScored(class SaomGraph scalar G,
	class SaomModel scalar M, real rowvector theta, real scalar rate, | real colvector present,
	real rowvector fntype, real matrix structural, real scalar condtarget, real matrix distmask) {

	struct SaomScoredResult scalar res
	real matrix chgmat
	real rowvector u, ebar, chosen_chg
	real scalar iscond, hasdm, simDist
	real matrix dflip
	real scalar t, n, p, i, j, k, maxu, denom, draw, cum, choice, haspresent, npresent, hasfntype, hasstructural
	real colvector presentIdx

	n = G.n
	p = M.nparam()
	res.score = J(1, p, 0)
	res.steps = 0
	res.nchanges = 0

	// harmonisation unit 33 (composition change) - same optional,
	// backward-compatible convention as SaomMinistep()/
	// SaomSimulateInterval()'s own identical parameter; see
	// SaomSimulateInterval()'s own header account. `structural'
	// ("expansion", 2026-09-02) - see SaomMinistep()'s own header
	// comment for the full design account; CONTENT-based detection
	// throughout (not args()==), matching this file's own hasnetgate/
	// hasratecov lesson.
	// conditional simulation (RSiena's conditional estimation, see
	// SaomEstimateNet()): run until the distance from the starting network
	// reaches `condtarget' (at least one step); `distmask' flags dyads not
	// counted (missing at either end of the period); condtarget missing or
	// < 0 = the ordinary unit interval
	iscond = 0
	if (args() >= 8) iscond = (condtarget < . & condtarget >= 0)
	hasdm = 0
	if (args() >= 9) hasdm = (rows(distmask) > 0)
	simDist = 0
	if (iscond) dflip = J(G.n, G.n, 0)
	haspresent = (args() >= 5)
	hasfntype = (args() >= 6) & (cols(fntype) > 0) & any(fntype :!= 0)
	hasstructural = (rows(structural) > 0)
	if (haspresent) {
		presentIdx = selectindex(present)
		npresent = length(presentIdx)
	}
	else npresent = n

	t = 0
	while (iscond ? (res.steps == 0 | simDist < condtarget) : (t < 1)) {
		// RSiena's guard against a conditional period that cannot reach
		// the observed distance (see SaomCondTimeCheck())
		if (iscond & res.steps >= 1000000) {
			t = .
			break
		}
		t = t - ln(runiform(1,1)) / (npresent * rate)
		if (iscond | t < 1) {
			if (haspresent) i = presentIdx[ceil(runiform(1,1) * npresent)]
			else i = ceil(runiform(1,1) * n)

			chgmat = J(n, p, 0)
			u = J(1, n, 0)
			maxu = 0
			for (j=1; j<=n; j++) {
				if (j == i) continue
				if (hasstructural) if (structural[i,j] == 1) continue
				chgmat[j,.] = hasfntype ? SaomNetworkFullChangeGated(M, fntype, G, i, j) : M.full_change(G, i, j)
				u[j] = theta * chgmat[j,.]'
				if (u[j] > maxu) maxu = u[j]
			}

			denom = exp(0 - maxu)
			for (j=1; j<=n; j++) {
				if (j == i) continue
				if (hasstructural) if (structural[i,j] == 1) continue
				denom = denom + exp(u[j] - maxu)
			}

			ebar = J(1, p, 0)
			for (j=1; j<=n; j++) {
				if (j == i) continue
				if (hasstructural) if (structural[i,j] == 1) continue
				ebar = ebar + (exp(u[j]-maxu)/denom) * chgmat[j,.]
			}

			draw = runiform(1,1) * denom
			cum = exp(0 - maxu)
			choice = 0
			chosen_chg = J(1, p, 0)
			if (draw > cum) {
				for (j=1; j<=n; j++) {
					if (j == i) continue
					if (hasstructural) if (structural[i,j] == 1) continue
					cum = cum + exp(u[j] - maxu)
					choice = j
					if (draw <= cum) break
				}
				chosen_chg = chgmat[choice, .]
			}

			res.score = res.score + (chosen_chg - ebar)
			if (choice != 0) {
				G.toggle(i, choice)
				res.nchanges = res.nchanges + 1
				if (iscond) {
					if (hasdm) {
						if (distmask[i, choice] == 0) {
							dflip[i, choice] = 1 - dflip[i, choice]
							simDist = simDist + (dflip[i, choice] ? 1 : -1)
						}
					}
					else {
						dflip[i, choice] = 1 - dflip[i, choice]
						simDist = simDist + (dflip[i, choice] ? 1 : -1)
					}
				}
			}
			res.steps = res.steps + 1
		}
	}
	res.t = t
	return(res)
}

/* ===================================================================
   SaomCountedResult / SaomSimulateIntervalCounted: like
   SaomSimulateInterval() (same ministep loop, via SaomMinistep() -
   unmodified, still the certified unit-1 sampler) but ALSO tracks
   `nchanges` (accepted ministeps only) alongside `steps` (all
   opportunities; SaomEstimateNet()'s rate score is steps/rate - active
   actors). Kept separate
   from SaomSimulateInterval() itself (not a signature change) since
   that function's plain "returns steps" contract is relied on elsewhere
   (units 1-5 tests, direct callers) and changing it would be a needless
   breaking change for callers that only ever wanted the step count.
   =================================================================== */
struct SaomCountedResult {
	real scalar steps
	real scalar t			// elapsed time (conditional simulation: the time the target distance took)
	real scalar nchanges
	real rowvector stat		// harmonisation unit 14 - ONLY populated by SaomSimulateIntervalNative(); SaomSimulateIntervalCounted() (the Mata path) leaves it empty, since callers on that path already call M.full_statistic() themselves as before
	real rowvector score		// harmonisation unit 16 - ONLY populated by SaomSimulateIntervalNative() when called with want_score=1 (phase 1's own native path); empty otherwise
	real scalar netdist		// SaomSimulateIntervalNative() only: dyads in which the final network differs from the start (missing dyads excluded)
	real rowvector rcscore		// one entry per ratecov() variable; ratecov (native-first) - the covariate-rate coefficient's own martingale score, ONLY populated by SaomSimulateIntervalNative() when called with a genuine ratecov (hasratecov) request AND want_score=1; matches SaomScoredResult's own identical-purpose field (SaomSimIntScoredRateCov(), the Mata reference this native path reproduces)
}

struct SaomCountedResult scalar SaomSimulateIntervalCounted(class SaomGraph scalar G,
	class SaomModel scalar M, real rowvector theta, real scalar rate, | real colvector present,
	real rowvector fntype, real matrix structural, real scalar condtarget, real matrix distmask) {

	struct SaomCountedResult scalar res
	real scalar iscond, hasdm, simDist
	real matrix dflip
	real scalar t, i, picked, haspresent, npresent, hasfntype, hasstructural
	real colvector presentIdx

	// harmonisation unit 33 (composition change) - same optional,
	// backward-compatible convention as SaomSimulateInterval()'s own
	// identical parameter; see its own header comment for the full
	// account. harmonisation unit 167: `fntype' (network endow/creation
	// gating) is a further optional trailing argument, same chained
	// convention - reaching it requires `present' to also be supplied
	// (Mata's own optional-argument ordering rule), matching this
	// file's own established "a fntype-only caller passes an
	// all-present placeholder" precedent (see SaomEstimateRM()'s own
	// header comment on placeholders). `structural'
	// ("expansion", 2026-09-02) is a further trailing argument, same
	// chained convention - see SaomMinistep()'s own header comment for
	// the full design account; CONTENT-based detection (not args()==),
	// matching this file's own hasnetgate/hasratecov lesson.
	// conditional simulation (RSiena's conditional estimation, see
	// SaomEstimateNet()): run until the distance from the starting network
	// reaches `condtarget' (at least one step); `distmask' flags dyads not
	// counted (missing at either end of the period); condtarget missing or
	// < 0 = the ordinary unit interval
	iscond = 0
	if (args() >= 8) iscond = (condtarget < . & condtarget >= 0)
	hasdm = 0
	if (args() >= 9) hasdm = (rows(distmask) > 0)
	simDist = 0
	if (iscond) dflip = J(G.n, G.n, 0)
	haspresent = (args() >= 5)
	hasfntype = (args() >= 6) & (cols(fntype) > 0) & any(fntype :!= 0)
	hasstructural = (rows(structural) > 0)
	if (haspresent) {
		presentIdx = selectindex(present)
		npresent = length(presentIdx)
	}
	else npresent = G.n

	res.steps = 0
	res.nchanges = 0
	t = 0
	while (iscond ? (res.steps == 0 | simDist < condtarget) : (t < 1)) {
		// RSiena's guard against a conditional period that cannot reach
		// the observed distance (see SaomCondTimeCheck())
		if (iscond & res.steps >= 1000000) {
			t = .
			break
		}
		t = t - ln(runiform(1,1)) / (npresent * rate)
		if (iscond | t < 1) {
			if (haspresent) i = presentIdx[ceil(runiform(1,1) * npresent)]
			else i = ceil(runiform(1,1) * G.n)
			if (hasstructural) picked = SaomMinistep(G, M, theta, i, (haspresent ? present : J(G.n,1,1)), (hasfntype ? fntype : J(1,0,0)), structural)
			else if (hasfntype) picked = SaomMinistep(G, M, theta, i, present, fntype)
			else if (haspresent) picked = SaomMinistep(G, M, theta, i, present)
			else picked = SaomMinistep(G, M, theta, i)
			if (picked != 0) {
				res.nchanges = res.nchanges + 1
				if (iscond) {
					if (hasdm) {
						if (distmask[i, picked] == 0) {
							dflip[i, picked] = 1 - dflip[i, picked]
							simDist = simDist + (dflip[i, picked] ? 1 : -1)
						}
					}
					else {
						dflip[i, picked] = 1 - dflip[i, picked]
						simDist = simDist + (dflip[i, picked] ? 1 : -1)
					}
				}
			}
			res.steps = res.steps + 1
		}
	}
	res.t = t
	return(res)
}

/* ===================================================================
   Covariate-dependent rate ("ratecov()", nwsaom's port of RSiena's own
   covariate-dependent rate effect - real name/mechanism verified
   directly from RSiena 1.6.6's C++ source, not guessed: `
   DependentVariable::updateCovariateRates()` sets
   `lcovariateRates[i] = exp(sum_k beta_k * x_k(i))`, and
   `calculateRates()` sets actor i's own total opportunity rate to
   `lcovariateRates[i] * structuralRate(i)` - i.e. `rate_i = rate0 *
   exp(beta*x_i)`, a log-linear multiplicative rate covariate. In real
   RSiena's own Method-of-Moments estimator this coefficient IS jointly
   Robbins-Monro-estimated (its own real target statistic, verified
   from `StatisticCalculator.cpp`: sum over dyads that differ between
   the two waves of the ACTING actor's own covariate value).
   SaomEstimateNet() estimates beta jointly with the effects and the
   rate, with that statistic and the compensated counting-process score
   (rcscore) computed below.

   Deliberately separate functions (not new optional trailing args on
   SaomSimulateIntervalCounted/Scored above) - mirrors this file's own
   SaomNetworkFullChangeGated() precedent (a parallel wrapper, not a
   change to shared machinery) so every existing call site and every
   already-certified model is providably unaffected when ratecov isn't
   requested. `ratecovattr` weights are computed ONCE (exp() is not
   free) since they don't change across ministeps within one simulated
   interval (composition change subsets the SAME fixed weight vector
   by whichever actors are currently present, it does not change any
   actor's own underlying rate).
   =================================================================== */
struct SaomCountedResult scalar SaomSimIntCountedRateCov(class SaomGraph scalar G,
	class SaomModel scalar M, real rowvector theta, real scalar rate,
	real matrix ratecovattr, real rowvector ratecoef, | real colvector present,
	real rowvector fntype, real scalar condtarget, real matrix distmask) {

	struct SaomCountedResult scalar res
	real scalar iscond, hasdm, simDist
	real matrix dflip
	real scalar t, i, k, picked, haspresent, npresent, hasfntype, totw, draw, cum
	real colvector presentIdx
	real rowvector wfull, w

	// conditional simulation (RSiena's conditional estimation, see
	// SaomEstimateNet()): run until the distance from the starting network
	// reaches `condtarget' (at least one step); `distmask' flags dyads not
	// counted (missing at either end of the period); condtarget missing or
	// < 0 = the ordinary unit interval
	iscond = 0
	if (args() >= 9) iscond = (condtarget < . & condtarget >= 0)
	hasdm = 0
	if (args() >= 10) hasdm = (rows(distmask) > 0)
	simDist = 0
	if (iscond) dflip = J(G.n, G.n, 0)
	haspresent = (args() >= 7)
	hasfntype = 0
	if (args() >= 8) hasfntype = (cols(fntype) > 0) & any(fntype :!= 0)
	if (haspresent) {
		presentIdx = selectindex(present)
		npresent = length(presentIdx)
	}
	else npresent = G.n

	// several ratecov() variables: w_i = exp(sum_k ratecoef_k x_ik)
	wfull = exp(ratecovattr * ratecoef')'

	res.steps = 0
	res.nchanges = 0
	t = 0
	while (iscond ? (res.steps == 0 | simDist < condtarget) : (t < 1)) {
		// RSiena's guard against a conditional period that cannot reach
		// the observed distance (see SaomCondTimeCheck())
		if (iscond & res.steps >= 1000000) {
			t = .
			break
		}
		w = haspresent ? wfull[presentIdx] : wfull
		totw = sum(w)
		t = t - ln(runiform(1,1)) / totw / rate
		if (iscond | t < 1) {
			draw = runiform(1,1) * totw
			cum = 0
			k = npresent
			for (i=1; i<=length(w); i++) {
				cum = cum + w[i]
				if (draw <= cum) {
					k = i
					break
				}
			}
			i = haspresent ? presentIdx[k] : k
			if (hasfntype) picked = SaomMinistep(G, M, theta, i, present, fntype)
			else if (haspresent) picked = SaomMinistep(G, M, theta, i, present)
			else picked = SaomMinistep(G, M, theta, i)
			if (picked != 0) {
				res.nchanges = res.nchanges + 1
				if (iscond) {
					if (hasdm) {
						if (distmask[i, picked] == 0) {
							dflip[i, picked] = 1 - dflip[i, picked]
							simDist = simDist + (dflip[i, picked] ? 1 : -1)
						}
					}
					else {
						dflip[i, picked] = 1 - dflip[i, picked]
						simDist = simDist + (dflip[i, picked] ? 1 : -1)
					}
				}
			}
			res.steps = res.steps + 1
		}
	}
	res.t = t
	return(res)
}

struct SaomScoredResult scalar SaomSimIntScoredRateCov(class SaomGraph scalar G,
	class SaomModel scalar M, real rowvector theta, real scalar rate,
	real matrix ratecovattr, real rowvector ratecoef, | real colvector present,
	real rowvector fntype, real scalar condtarget, real matrix distmask) {

	struct SaomScoredResult scalar res
	real matrix chgmat
	real rowvector u, ebar, chosen_chg, wfull, w
	real scalar iscond, hasdm, simDist
	real matrix dflip
	real scalar t, n, p, i, k, j, maxu, denom, draw, cum, choice, haspresent, npresent, hasfntype, totw, tau
	real rowvector covrateSum
	real colvector presentIdx

	n = G.n
	p = M.nparam()
	res.score = J(1, p, 0)
	res.steps = 0
	res.nchanges = 0
	res.rcscore = J(1, cols(ratecovattr), 0)

	// conditional simulation (RSiena's conditional estimation, see
	// SaomEstimateNet()): run until the distance from the starting network
	// reaches `condtarget' (at least one step); `distmask' flags dyads not
	// counted (missing at either end of the period); condtarget missing or
	// < 0 = the ordinary unit interval
	iscond = 0
	if (args() >= 9) iscond = (condtarget < . & condtarget >= 0)
	hasdm = 0
	if (args() >= 10) hasdm = (rows(distmask) > 0)
	simDist = 0
	if (iscond) dflip = J(G.n, G.n, 0)
	haspresent = (args() >= 7)
	hasfntype = 0
	if (args() >= 8) hasfntype = (cols(fntype) > 0) & any(fntype :!= 0)
	if (haspresent) {
		presentIdx = selectindex(present)
		npresent = length(presentIdx)
	}
	else npresent = n

	// several ratecov() variables: w_i = exp(sum_k ratecoef_k x_ik)
	wfull = exp(ratecovattr * ratecoef')'
	// harmonisation unit 172: sum_i ratecovattr[i]*wfull[i] over ALL n
	// actors (never the present-restricted subset - ratecov()'s own v1
	// scope never combines with composition change, see nwsaom.ado's own
	// rejection of that combination), matching RSiena's real
	// calculateScoreSumTerms() exactly ("for (i=0;i<n();i++) timesRate +=
	// covariate->value(i)*lrate[i]" - always the FULL actor set, not
	// whichever subset happened to be eligible for the ministep just
	// selected).
	// real bug, found and fixed via direct evidence (not inspection): a
	// proper compensated-counting-process score must have mean exactly 0
	// under simulation at ANY parameter value (a martingale property,
	// not merely "at the truth") - a direct K0-replicate probe found
	// mean(score) nonzero by ~100 of its own standard errors, decisively
	// ruling out ordinary Monte Carlo noise. Root cause: `lrate[i]' in
	// RSiena's own real source is the actor's FULL combined rate
	// (basicRate * covariateRate[i] * ...), but `wfull[i]' here is the
	// covariate contribution ALONE (this function's own overall `rate'
	// argument is applied separately, only inside the waiting-time draw
	// below) - omitting that same `rate' factor here under-scaled the
	// compensator relative to the jump term, which fires at the TRUE
	// combined rate `rate*wfull[i]'. Fixed by including it explicitly.
	// composition change: an absent actor has rate 0, so the compensator sums over the present actors only (RSiena's lrate[i] = 0)
	covrateSum = rate * (haspresent ? wfull[presentIdx] * ratecovattr[presentIdx, .] : wfull * ratecovattr)

	t = 0
	while (iscond ? (res.steps == 0 | simDist < condtarget) : (t < 1)) {
		// RSiena's guard against a conditional period that cannot reach
		// the observed distance (see SaomCondTimeCheck())
		if (iscond & res.steps >= 1000000) {
			t = .
			break
		}
		w = haspresent ? wfull[presentIdx] : wfull
		totw = sum(w)
		tau = - ln(runiform(1,1)) / totw / rate
		t = t + tau
		if (iscond | t < 1) {
			// harmonisation unit 172: the REAL covariate-rate score,
			// verified directly from RSiena's own C++ source
			// (DependentVariable.cpp's accumulateRateScores(): a
			// compensated-counting-process martingale score, not a
			// moment/target-comparable statistic - "+covariate[selected
			// actor]" at each jump (this ministep OPPORTUNITY, whether or
			// not it ends in an accepted change - real RSiena's own
			// jump/compensator pair increments on every SELECTED actor,
			// gated only by realizing tau<1, matching this function's own
			// existing `if (t<1)' gate), "-tau*sum(covariate*rate)"
			// continuously between jumps (`calculateScoreSumTerms()"'s
			// own `lconstantCovariateSumTerm', verified as `sum_i
			// covariate[i]*lrate[i]' from its own real source). This is
			// what makes Cov(deviation, this score) a CORRECTLY-SIGNED
			// Jacobian for ratecoef (the earlier Var()-based proxy this unit
			// tried first was a genuine, disclosed design error - it can
			// never represent a negative true derivative, which direct
			// recovery testing found this exact problem can have).
			// Compensator term first (does not depend on which actor i
			// ends up being drawn) - the jump term is added right after i
			// is determined, a few lines below.
			res.rcscore = res.rcscore - tau * covrateSum
			draw = runiform(1,1) * totw
			cum = 0
			k = npresent
			for (i=1; i<=length(w); i++) {
				cum = cum + w[i]
				if (draw <= cum) {
					k = i
					break
				}
			}
			i = haspresent ? presentIdx[k] : k
			res.rcscore = res.rcscore + ratecovattr[i,.]	// harmonisation unit 172 - the jump term, see this function's own header comment above

			chgmat = J(n, p, 0)
			u = J(1, n, 0)
			maxu = 0
			for (j=1; j<=n; j++) {
				if (j == i) continue
				chgmat[j,.] = hasfntype ? SaomNetworkFullChangeGated(M, fntype, G, i, j) : M.full_change(G, i, j)
				u[j] = theta * chgmat[j,.]'
				if (u[j] > maxu) maxu = u[j]
			}

			denom = exp(0 - maxu)
			for (j=1; j<=n; j++) {
				if (j == i) continue
				denom = denom + exp(u[j] - maxu)
			}

			ebar = J(1, p, 0)
			for (j=1; j<=n; j++) {
				if (j == i) continue
				ebar = ebar + (exp(u[j]-maxu)/denom) * chgmat[j,.]
			}

			draw = runiform(1,1) * denom
			cum = exp(0 - maxu)
			choice = 0
			chosen_chg = J(1, p, 0)
			if (draw > cum) {
				for (j=1; j<=n; j++) {
					if (j == i) continue
					cum = cum + exp(u[j] - maxu)
					choice = j
					if (draw <= cum) break
				}
				chosen_chg = chgmat[choice, .]
			}

			res.score = res.score + (chosen_chg - ebar)
			if (choice != 0) {
				G.toggle(i, choice)
				res.nchanges = res.nchanges + 1
				if (iscond) {
					if (hasdm) {
						if (distmask[i, choice] == 0) {
							dflip[i, choice] = 1 - dflip[i, choice]
							simDist = simDist + (dflip[i, choice] ? 1 : -1)
						}
					}
					else {
						dflip[i, choice] = 1 - dflip[i, choice]
						simDist = simDist + (dflip[i, choice] ? 1 : -1)
					}
				}
			}
			res.steps = res.steps + 1
		}
	}
	res.t = t
	return(res)
}

/* ===================================================================
   SAOM-native effect library: unlike unit 1's effects (outdegree,
   reciprocity, nodematch - and unit 2's nodecov/nodeicov/nodeocov,
   registered directly from nwsaom.ado using nwergm's own sn_stat_nodecov/
   sn_change_nodecov etc.), these two effects are NOT reused from
   unw_ergm.do - see the development notes' "The reuse is not a
   shortcut" section for why the reuse argument only holds for effects
   whose global ERGM statistic is a simple sum of single-actor-local
   contributions. Popularity/activity effects fail that test (a toggle
   on (i,j) changes ANOTHER actor h's own popularity statistic too,
   whenever h also ties to j), so they need their own fresh
   change-statistic derivation - done here, from the published SAOM
   effect definitions (Snijders et al.), not ported.

   IMPORTANT ASYMMETRY (expected, not a bug): change_saom_X(G,i,j,td)
   below returns actor i's own LOCAL objective-function delta (what
   SaomMinistep needs) - it is NOT required to equal, and for these two
   effects genuinely does NOT equal, stat_saom_X(G_after) -
   stat_saom_X(G_before) (the GLOBAL network statistic's own delta),
   because toggling (i,j) can change OTHER actors' own local
   contributions too (every other actor h with an existing tie to j
   sees ITS OWN popularity statistic change when j's indegree changes).
   This is fine: change() is only ever used for the ACTING actor's own
   ministep choice; stat() is only ever evaluated directly (never
   incrementally accumulated via change()) at the end of a simulated
   interval, via the estimators' calls to M.full_statistic(). Contrast
   with unit 1/2's effects, where this asymmetry happens not to arise
   (see their own header comments) - do not assume every future SAOM
   effect shares that property.
   =================================================================== */

/*
   Indegree popularity (Snijders' default sqrt-transformed "popularity"
   effect - the square root avoids the degeneracy plain linear
   popularity is prone to). Global statistic: S(x) = sum_j
   indegree(j)^1.5 (each of j's indegree(j) incoming arcs contributes
   sqrt(indegree(j)) once). Actor i's own local contribution: s_i(x) =
   sum_{j: x_ij=1} sqrt(indegree(j)).

   Derivation of the ministep delta (actor i toggling tie i->j; d =
   indegree(j) BEFORE this toggle):
     - creating i->j (previously absent): j newly enters i's own sum,
       contributing sqrt(d+1) (j's indegree after the toggle, which
       this very toggle raises by 1) - so delta = sqrt(d+1).
     - deleting i->j (previously present): j leaves i's own sum, whose
       prior contribution was sqrt(d) (d already includes the tie
       being removed) - so delta = -sqrt(d).
   Directed-graph indegree only (G.din) - undirected v1 out of scope,
   matching unit 1's own reciprocity/nodematch (both meaningful only on
   a directed relation, per the development notes' v1 scope).
*/
real rowvector stat_saom_indegpop(class SaomGraph scalar G, class SaomTermData scalar td){
	real scalar j, tot

	tot = 0
	for (j=1; j<=G.n; j++) tot = tot + G.din[j]^1.5
	return(tot)
}
real rowvector change_saom_indegpop(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar d

	d = G.din[j]
	return(G.has_edge(i,j) ? -sqrt(d) : sqrt(d+1))
}

/*
   Outdegree activity (squared own out-degree - actors already sending
   many ties are differentially more/less likely to send further ones).
   Global statistic: S(x) = sum_i outdegree(i)^2. Actor i's own local
   contribution is this same term read as i's OWN statistic: s_i(x) =
   x_i+^2.

   Derivation of the ministep delta (actor i toggling tie i->j; d =
   i's OWN out-degree BEFORE this toggle):
     - creating i->j: d' = d+1, delta = (d+1)^2 - d^2 = 2d+1.
     - deleting i->j: d' = d-1, delta = (d-1)^2 - d^2 = -(2d-1).
   Unlike indegree popularity above, this effect genuinely IS a
   single-actor-local quantity in the SAME sense unit 1's effects are
   (toggling i's own tie only ever changes i's OWN out-degree, never
   another actor's) - so here, unusually for a non-reused effect,
   change() DOES equal the global stat's own delta too. Kept as a
   freshly-derived function anyway (not reused from unw_ergm.do) since
   no ERGM term computes this squared-degree form.
*/

/* RSiena inPop / outPop / inAct / outActSqrt (protocol 22): actor i's evaluation terms are sum_j x_ij x_+j, sum_j x_ij x_j+,
   x_i+ x_+i and x_i+^1.5 */
real rowvector stat_saom_inpop(class SaomGraph scalar G, class SaomTermData scalar td){
	return(sum(G.din :^ 2))
}
real rowvector change_saom_inpop(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar d
	d = G.din[j]
	return(G.has_edge(i,j) ? -d : d + 1)
}
real rowvector stat_saom_outpoplin(class SaomGraph scalar G, class SaomTermData scalar td){
	return(sum(G.dout :* G.din))
}
real rowvector change_saom_outpoplin(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar d
	d = G.dout[j]
	return(G.has_edge(i,j) ? -d : d)
}
real rowvector stat_saom_inactlin(class SaomGraph scalar G, class SaomTermData scalar td){
	return(sum(G.dout :* G.din))
}
real rowvector change_saom_inactlin(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar d
	d = G.din[i]
	return(G.has_edge(i,j) ? -d : d)
}
real rowvector stat_saom_outactsqrt(class SaomGraph scalar G, class SaomTermData scalar td){
	return(sum(G.dout :^ 1.5))
}
real rowvector change_saom_outactsqrt(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar d
	d = G.dout[i]
	return(G.has_edge(i,j) ? -(d^1.5 - (d-1)^1.5) : ((d+1)^1.5 - d^1.5))
}

/* RSiena's reciprocated-degree effects, copied exactly (2026-10-22, your decision "copy RSiena exactly"): reciPop / reciPopSqrt (statistic: sum over ties i->j of the
   reciprocal degree of j, or its square root) and reciAct / reciAct with parameter 2 (sum over ties i->j of the reciprocal degree of i, or its square root). RSiena's
   calculateContribution() is NOT the change of that statistic (it ignores the indegrees whose terms change when a dyad becomes mutual); the simulation uses the
   contribution, the target and the simulated statistic use the statistic, so both are copied separately. reciprocal degree = number of mutual ties of an actor. */
real scalar _saom_recdeg(class SaomGraph scalar G, real scalar j) {
	real rowvector nb
	real scalar k, c
	nb = G.neighbors_out(j)
	c = 0
	for (k=1; k<=cols(nb); k++) if (G.has_edge(nb[k], j)) c++
	return(c)
}
real scalar _saom_recistat(class SaomGraph scalar G, real scalar kind) {
	real scalar j, rd, tot
	tot = 0
	for (j=1; j<=G.n; j++) {
		rd = _saom_recdeg(G, j)
		if (kind == 1) tot = tot + G.din[j] * rd
		else if (kind == 2) tot = tot + G.din[j] * sqrt(rd)
		else if (kind == 3) tot = tot + G.dout[j] * rd
		else tot = tot + G.dout[j] * sqrt(rd)
	}
	return(tot)
}
real scalar _saom_recichange(class SaomGraph scalar G, real scalar i, real scalar j, real scalar kind) {
	real scalar tied, back, rd, ch, rr, outd, dif
	tied = G.has_edge(i, j)
	back = G.has_edge(j, i)
	if (kind <= 2) {
		ch = _saom_recdeg(G, j) + back
		if (kind == 2) ch = sqrt(ch)
	}
	else if (kind == 3) {
		rd = _saom_recdeg(G, i)
		if (back) rd = rd + G.dout[i] + (tied ? -1 : 1)
		ch = rd
	}
	else {
		// RSiena's SqrtTable::sqrt(-1) reads just before its table (about 0): the square root of a negative count is taken as 0
		rd = _saom_recdeg(G, i) - tied
		rr = (rd > 0 ? sqrt(rd) : 0)
		dif = 0
		if (back) {
			outd = G.dout[i] + (tied ? 0 : 1)
			dif = outd * ((rd + 1 > 0 ? sqrt(rd + 1) : 0) - rr)
		}
		ch = rr + dif
	}
	return(tied ? -ch : ch)
}
real rowvector stat_saom_recipop(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_recistat(G, 1))
real rowvector change_saom_recipop(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_recichange(G, i, j, 1))
real rowvector stat_saom_recipopsqrt(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_recistat(G, 2))
real rowvector change_saom_recipopsqrt(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_recichange(G, i, j, 2))
real rowvector stat_saom_reciact(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_recistat(G, 3))
real rowvector change_saom_reciact(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_recichange(G, i, j, 3))
real rowvector stat_saom_reciactsqrt(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_recistat(G, 4))
real rowvector change_saom_reciactsqrt(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_recichange(G, i, j, 4))

/* RSiena's gwdspFF / gwdspFB (geometrically weighted dyadwise shared partners; statistic: sum over ordered pairs (i,h), h != i, of the weight of the number of
   two-paths i->k->h (FF) or of common out-neighbours i->k<-h (FB); decay = 0.01 * RSiena's parameter) and betweenness (number of open two-paths h->i->j,
   h != j, no tie h->j). As reciPop, RSiena's calculateContribution() is only the change in the ego's own row (and for betweenness omits the closed paths), so the
   statistic and the contribution are coded separately. */
real scalar _saom_gwdsp_stat(class SaomGraph scalar G, real scalar decay, real scalar fb) {
	real scalar i, k, h, a, b, tot
	real rowvector nk, nh
	real colvector cnt
	tot = 0
	for (i=1; i<=G.n; i++) {
		cnt = J(G.n, 1, 0)
		nk = G.neighbors_out(i)
		for (a=1; a<=cols(nk); a++) {
			k = nk[a]
			nh = (fb ? G.neighbors_in(k) : G.neighbors_out(k))
			for (b=1; b<=cols(nh); b++) {
				h = nh[b]
				if (h != i) cnt[h] = cnt[h] + 1
			}
		}
		for (h=1; h<=G.n; h++) if (cnt[h] > 0) tot = tot + sn_gw_kernel(cnt[h], decay)
	}
	return(tot)
}
real scalar _saom_gwdsp_change(class SaomGraph scalar G, real scalar i, real scalar j, real scalar decay, real scalar fb) {
	real scalar tied, a, h, c, contr
	real rowvector nh
	tied = G.has_edge(i, j)
	nh = (fb ? G.neighbors_in(j) : G.neighbors_out(j))
	contr = 0
	for (a=1; a<=cols(nh); a++) {
		h = nh[a]
		if (h == i) continue
		c = (fb ? G.shared_partners_osp(i, h) : G.shared_partners_otp(i, h))
		if (tied) contr = contr + sn_gw_kernel(c, decay) - sn_gw_kernel(c - 1, decay)
		else contr = contr + sn_gw_kernel(c + 1, decay) - sn_gw_kernel(c, decay)
	}
	return(tied ? -contr : contr)
}
real rowvector stat_saom_gwdspff(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_gwdsp_stat(G, td.decay, 0))
real rowvector change_saom_gwdspff(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_gwdsp_change(G, i, j, td.decay, 0))
real rowvector stat_saom_gwdspfb(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_gwdsp_stat(G, td.decay, 1))
real rowvector change_saom_gwdspfb(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_gwdsp_change(G, i, j, td.decay, 1))
real rowvector stat_saom_between(class SaomGraph scalar G, class SaomTermData scalar td) {
	real matrix ties
	real scalar k, tot, i, j
	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) {
		i = ties[k,1]
		j = ties[k,2]
		tot = tot + G.din[i] - G.has_edge(j, i) - G.shared_partners_isp(i, j)
	}
	return(tot)
}
real rowvector change_saom_between(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) {
	real scalar c
	c = G.din[i] - G.has_edge(j, i) - G.shared_partners_isp(i, j)
	return(G.has_edge(i, j) ? -c : c)
}

/* RSiena's gwespFB / gwespBF / gwespBB / gwespRR: sum over ties i->j of sn_gw_kernel(count, decay) with count = common out-neighbours of i and j (FB), common
   in-neighbours (BF), two-paths j->h->i (BB), or actors m with i<->m<->j (RR); RSiena's contribution is just the kernel of the tie (no neighbour adjustment) */
real scalar _saom_gwesp_count(class SaomGraph scalar G, real scalar i, real scalar j, real scalar kind) {
	real scalar m, c
	if (kind == 1) return(G.shared_partners_osp(i, j))
	if (kind == 2) return(G.shared_partners_isp(i, j))
	if (kind == 3) return(G.shared_partners_otp(j, i))
	c = 0
	for (m=1; m<=G.n; m++) {
		if (m == i | m == j) continue
		if (G.has_edge(i, m) & G.has_edge(m, i) & G.has_edge(j, m) & G.has_edge(m, j)) c++
	}
	return(c)
}
real scalar _saom_gwesp_stat(class SaomGraph scalar G, class SaomTermData scalar td, real scalar kind) {
	real matrix ties
	real scalar k, tot
	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) tot = tot + sn_gw_kernel(_saom_gwesp_count(G, ties[k,1], ties[k,2], kind), td.decay)
	return(tot)
}
real scalar _saom_gwesp_change(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td, real scalar kind) {
	real scalar d
	d = sn_gw_kernel(_saom_gwesp_count(G, i, j, kind), td.decay)
	return(G.has_edge(i, j) ? -d : d)
}
real rowvector stat_saom_gwespfb(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_gwesp_stat(G, td, 1))
real rowvector change_saom_gwespfb(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_gwesp_change(G, i, j, td, 1))
real rowvector stat_saom_gwespbf(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_gwesp_stat(G, td, 2))
real rowvector change_saom_gwespbf(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_gwesp_change(G, i, j, td, 2))
real rowvector stat_saom_gwespbb(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_gwesp_stat(G, td, 3))
real rowvector change_saom_gwespbb(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_gwesp_change(G, i, j, td, 3))
real rowvector stat_saom_gwesprr(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_gwesp_stat(G, td, 4))
real rowvector change_saom_gwesprr(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_gwesp_change(G, i, j, td, 4))

/* RSiena's nbrDist2 (c = 1) and nbrDist2twice (c = 2): the number of actors h at distance two from some i (no tie i->h, h != i) with at least c two-paths i->k->h;
   RSiena's contribution only follows the ego's own row */
real scalar _saom_nbrdist2_stat(class SaomGraph scalar G, real scalar c) {
	real scalar i, a, b, h, tot
	real rowvector nk, nh
	real colvector cnt
	tot = 0
	for (i=1; i<=G.n; i++) {
		cnt = J(G.n, 1, 0)
		nk = G.neighbors_out(i)
		for (a=1; a<=cols(nk); a++) {
			nh = G.neighbors_out(nk[a])
			for (b=1; b<=cols(nh); b++) cnt[nh[b]] = cnt[nh[b]] + 1
		}
		for (h=1; h<=G.n; h++) if (h != i & cnt[h] >= c & !G.has_edge(i, h)) tot = tot + 1
	}
	return(tot)
}
real scalar _saom_nbrdist2_change(class SaomGraph scalar G, real scalar i, real scalar j, real scalar c) {
	real scalar tied, ch, crit, a, h
	real rowvector nh
	tied = G.has_edge(i, j)
	ch = 0
	if (G.shared_partners_otp(i, j) >= c) ch = ch - 1
	crit = c - (tied ? 0 : 1)
	nh = G.neighbors_out(j)
	for (a=1; a<=cols(nh); a++) {
		h = nh[a]
		if (h != i & !G.has_edge(i, h) & G.shared_partners_otp(i, h) == crit) ch = ch + 1
	}
	return(tied ? -ch : ch)
}
real rowvector stat_saom_nbrdist2(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_nbrdist2_stat(G, 1))
real rowvector change_saom_nbrdist2(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_nbrdist2_change(G, i, j, 1))
real rowvector stat_saom_nbrdist2twice(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_nbrdist2_stat(G, 2))
real rowvector change_saom_nbrdist2twice(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_nbrdist2_change(G, i, j, 2))


/* ===================================================================
   MULTI-GROUP META-ANALYSIS of separate nwsaom fits (RSiena's siena08, R/siena08.r, iwlsm.R, observationErrors.r; Snijders & Baerveldt 2003).
   Per effect, from the group estimates theta_j and standard errors s_j: the IWLS (robust random-effects) mean, the t test, the heterogeneity
   test Q, Fisher's combination of one-sided tests, and the ML estimate of mean and between-group standard deviation under normality with
   profile-likelihood confidence intervals. R's optimize() (Brent fmin) and uniroot() (Brent zeroin) are ported with their default tolerances.
   The only difference from R: the correlation diagnostic between estimates and standard errors uses the normal-theory t approximation for its p value.
   =================================================================== */
real scalar _saom_meta_dev(real scalar mu, real scalar sig, real colvector x, real colvector se) {
	real colvector v
	v = sig^2 :+ se:^2
	return(sum((x :- mu):^2 :/ v) + sum(ln(v)))
}
/* objective of kind: 1 = deviance(mu = p1, sig = t); 2 = deviance(mu = t, sig = p1); 3 = profile deviance for mu = t; 4 = profile deviance for sigma = t */
real scalar _saom_meta_f(real scalar kind, real scalar t, real scalar p1, real colvector x, real colvector se) {
	real colvector r
	if (kind == 1) return(_saom_meta_dev(p1, t, x, se))
	if (kind == 2) return(_saom_meta_dev(t, p1, x, se))
	if (kind == 3) {
		r = _saom_meta_fmin(1, 0, max(x) - min(x), t, x, se)
		return(r[2])
	}
	r = _saom_meta_fmin(2, min(x), max(x), t, x, se)
	return(r[2])
}
/* R's optimize(): Brent's fmin, tol = .Machine$double.eps^0.25; returns (minimum, objective) */
real rowvector _saom_meta_fmin(real scalar kind, real scalar a, real scalar b, real scalar p1, real colvector x, real colvector se) {
	real scalar c, eps, v, w, xx, d, e, fx, fv, fw, tol3, xm, tol1, t2, p, q, r, u, fu, tol
	tol = 2.220446049250313e-16^0.25
	c = (3 - sqrt(5)) * 0.5
	eps = sqrt(2.220446049250313e-16)
	v = a + c * (b - a)
	w = v
	xx = v
	d = 0
	e = 0
	fx = _saom_meta_f(kind, xx, p1, x, se)
	fv = fx
	fw = fx
	tol3 = tol / 3
	while (1) {
		xm = (a + b) * 0.5
		tol1 = eps * abs(xx) + tol3
		t2 = tol1 * 2
		if (abs(xx - xm) <= t2 - (b - a) * 0.5) break
		p = 0
		q = 0
		r = 0
		if (abs(e) > tol1) {
			r = (xx - w) * (fx - fv)
			q = (xx - v) * (fx - fw)
			p = (xx - v) * q - (xx - w) * r
			q = (q - r) * 2
			if (q > 0) p = -p
			else q = -q
			r = e
			e = d
		}
		if (abs(p) >= abs(q * 0.5 * r) | p <= q * (a - xx) | p >= q * (b - xx)) {
			if (xx < xm) e = b - xx
			else e = a - xx
			d = c * e
		}
		else {
			d = p / q
			u = xx + d
			if (u - a < t2 | b - u < t2) {
				d = tol1
				if (xx >= xm) d = -d
			}
		}
		if (abs(d) >= tol1) u = xx + d
		else if (d > 0) u = xx + tol1
		else u = xx - tol1
		fu = _saom_meta_f(kind, u, p1, x, se)
		if (fu <= fx) {
			if (u < xx) b = xx
			else a = xx
			v = w
			w = xx
			xx = u
			fv = fw
			fw = fx
			fx = fu
		}
		else {
			if (u < xx) a = u
			else b = u
			if (fu <= fw | w == xx) {
				v = w
				fv = fw
				w = u
				fw = fu
			}
			else if (fu <= fv | v == xx | v == w) {
				v = u
				fv = fu
			}
		}
	}
	return((xx, fx))
}
/* maximum likelihood (mu, sigma, se(mu), deviance), R's maxlik() */
real rowvector _saom_meta_maxlik(real colvector x, real colvector se) {
	real rowvector opmu, inner
	real scalar mu, dev, sig, semu
	opmu = _saom_meta_fmin(3, min(x), max(x), 0, x, se)
	mu = opmu[1]
	dev = opmu[2]
	inner = _saom_meta_fmin(1, 0, max(x) - min(x), mu, x, se)
	sig = inner[1]
	semu = sqrt(1 / sum(1 :/ (se:^2 :+ sig^2)))
	return((mu, sig, semu, dev))
}
/* R's uniroot() (zeroin), f of kind/p-offset: root of g(t) = _saom_meta_f(kind, t, 0, x, se) - target */
real scalar _saom_meta_g(real scalar kind, real scalar t, real scalar target, real colvector x, real colvector se) {
	return(_saom_meta_f(kind + 2, t, 0, x, se) - target)
}
real scalar _saom_meta_uniroot(real scalar kind, real scalar target, real scalar ax, real scalar bx, real colvector x, real colvector se) {
	real scalar a, b, c, fa, fb, fc, tol, tolact, newstep, prevstep, cb, t1, t2, p, q, it, EPS
	EPS = 2.220446049250313e-16
	tol = EPS^0.25
	a = ax
	b = bx
	fa = _saom_meta_g(kind, a, target, x, se)
	fb = _saom_meta_g(kind, b, target, x, se)
	c = a
	fc = fa
	if (fa == 0) return(a)
	if (fb == 0) return(b)
	for (it=1; it<=1001; it++) {
		prevstep = b - a
		if (abs(fc) < abs(fb)) {
			a = b
			b = c
			c = a
			fa = fb
			fb = fc
			fc = fa
		}
		tolact = 2 * EPS * abs(b) + tol / 2
		newstep = (c - b) / 2
		if (abs(newstep) <= tolact | fb == 0) return(b)
		if (abs(prevstep) >= tolact & abs(fa) > abs(fb)) {
			cb = c - b
			if (a == c) {
				t1 = fb / fa
				p = cb * t1
				q = 1 - t1
			}
			else {
				q = fa / fc
				t1 = fb / fc
				t2 = fb / fa
				p = t2 * (cb * q * (q - t1) - (b - a) * (t1 - 1))
				q = (q - 1) * (t1 - 1) * (t2 - 1)
			}
			if (p > 0) q = -q
			else p = -p
			if (p < (0.75 * cb * q - abs(tolact * q) / 2) & p < abs(prevstep * q / 2)) newstep = p / q
		}
		if (abs(newstep) < tolact) newstep = (newstep > 0 ? tolact : -tolact)
		a = b
		fa = fb
		b = b + newstep
		fb = _saom_meta_g(kind, b, target, x, se)
		if ((fb > 0 & fc > 0) | (fb < 0 & fc < 0)) {
			c = a
			fc = fa
		}
	}
	return(.)
}
/* R's unisroot(): extend the interval to the left (or right) until the endpoints have opposite signs */
real scalar _saom_meta_unisroot(real scalar kind, real scalar target, real scalar lo, real scalar hi, real scalar left, real colvector x, real colvector se) {
	real scalar x1, x2, ra, it
	x1 = lo
	x2 = hi
	if (_saom_meta_g(kind, x1, target, x, se) * _saom_meta_g(kind, x2, target, x, se) < 0) return(_saom_meta_uniroot(kind, target, x1, x2, x, se))
	ra = x2 - x1
	for (it=1; it<=1000; it++) {
		if (left) x1 = x1 - ra
		else x2 = x2 + ra
		if (_saom_meta_g(kind, x1, target, x, se) * _saom_meta_g(kind, x2, target, x, se) < 0) break
	}
	if (_saom_meta_g(kind, x1, target, x, se) * _saom_meta_g(kind, x2, target, x, se) < 0) return(_saom_meta_uniroot(kind, target, x1, x2, x, se))
	return(.)
}
real scalar _saom_meta_median(real colvector v) {
	real colvector s
	real scalar n
	s = sort(v, 1)
	n = rows(s)
	return(mod(n, 2) ? s[(n + 1) / 2] : (s[n / 2] + s[n / 2 + 1]) / 2)
}
/* R's iwlsm(theta ~ 1, psi = psi.iwlsm, ses = se^2, maxit): returns (mean, se of mean, stddev) */
real rowvector _saom_meta_iwls(real colvector y, real colvector se, real scalar maxit) {
	real colvector w, resid, hh, s2, old, ww
	real scalar n, mu, scale, v, v1, conv, it, S
	n = rows(y)
	s2 = se:^2
	w = J(n, 1, 1 / n)
	mu = mean(y)
	resid = y :- mu
	hh = w / sum(w)
	for (it=1; it<=maxit; it++) {
		old = resid
		scale = _saom_meta_median(abs(resid)) / 0.6745
		if (scale == 0) break
		v = sum(w :* resid:^2) / (1 - sum(w :* hh))
		v1 = max((0, v - sum(w :* s2) / sum(w)))
		ww = 1 :/ (v1 :+ s2)
		w = ww / sum(ww)
		mu = sum(w :* y) / sum(w)
		resid = y :- mu
		hh = w / sum(w)
		conv = sqrt(sum((old :- resid):^2) / max((1e-20, sum(old:^2))))
		if (conv <= 1e-4) break
	}
	hh = w / sum(w)
	S = sum(w :* resid:^2) / (1 - sum(w :* hh))
	return((mu, sqrt(S) / sqrt(n), sqrt(S)))
}
/* one effect: theta and se (column vectors, one entry per group); returns the 1 x 24 result row */
real rowvector SaomMetaOne(real colvector theta, real colvector se, real scalar bound, real scalar alpha, real scalar maxit) {
	real rowvector R, im, ml
	real colvector x, s, rk1, rk2
	real scalar n1, rho, tsq, ttilde, qst, cjp, cjm, chi, mu, sig, mu1, mu2, sg1, sg2, mindev, chidev, ra, mlesig, mlemu, tt
	R = J(1, 24, .)
	// a fixed effect has a standard error of 0 (siena08 sees NA): it is not an estimate and is left out, as are estimates with se >= bound
	x = select(theta, theta :< . :& se :< . :& se :> 0 :& se :< bound)
	s = select(se, theta :< . :& se :< . :& se :> 0 :& se :< bound)
	n1 = rows(x)
	R[1] = n1
	if (n1 < 1) return(R)
	if (all(x :== 0)) {
		R[1] = 0
		return(R)
	}
	if (n1 >= 3) {
		rk1 = mm_ranks_dummy(x)
		rk2 = mm_ranks_dummy(s)
		rho = correlation((rk1, rk2))[1, 2]
		tt = rho * sqrt((n1 - 2) / max((1e-12, 1 - rho^2)))
		R[2] = rho
		R[3] = 2 * ttail(n1 - 2, abs(tt))
	}
	if (n1 < 2) {
		R[4] = x[1]
		R[5] = s[1]
		return(R)
	}
	im = _saom_meta_iwls(x, s, maxit)
	R[4] = im[1]
	R[5] = im[2]
	R[6] = im[1] / im[2]
	R[7] = 2 * ttail(n1 - 1, abs(R[6]))
	R[8] = im[3]
	tsq = sum((x :/ s):^2)
	R[9] = tsq
	R[10] = chi2tail(n1, tsq)
	ttilde = sum(x :/ s:^2) / sqrt(sum(1 :/ s:^2))
	qst = tsq - ttilde^2
	R[11] = qst
	R[12] = chi2tail(n1 - 1, qst)
	cjp = -2 * sum(lnnormal(-(x :/ s)))
	cjm = -2 * sum(lnnormal(x :/ s))
	R[20] = cjp
	R[21] = chi2tail(2 * n1, cjp)
	R[22] = cjm
	R[23] = chi2tail(2 * n1, cjm)
	ml = _saom_meta_maxlik(x, s)
	mlemu = ml[1]
	mlesig = ml[2]
	mindev = ml[4]
	R[13] = mlemu
	R[14] = ml[3]
	R[17] = mlesig
	chidev = invchi2(1, 1 - alpha)
	ra = max(x) - min(x)
	R[15] = _saom_meta_unisroot(1, mindev + chidev, min(x), mlemu, 1, x, s)
	R[16] = _saom_meta_unisroot(1, mindev + chidev, mlemu, max(x), 0, x, s)
	if (_saom_meta_f(4, 0, 0, x, s) <= mindev + chidev) R[18] = 0
	else R[18] = _saom_meta_uniroot(2, mindev + chidev, 0, mlesig, x, s)
	R[19] = _saom_meta_unisroot(2, mindev + chidev, mlesig, ra, 0, x, s)
	R[24] = 1 - alpha
	return(R)
}
real colvector mm_ranks_dummy(real colvector v) {
	real scalar n, i, j, lo, hi
	real colvector o, r, sv
	n = rows(v)
	o = order(v, 1)
	sv = v[o]
	r = J(n, 1, .)
	i = 1
	while (i <= n) {
		j = i
		while (j < n) {
			if (sv[j + 1] == sv[i]) j++
			else break
		}
		lo = i
		hi = j
		r[o[i::j]] = J(j - i + 1, 1, (lo + hi) / 2)
		i = j + 1
	}
	return(r)
}
/* all effects: THETA, SE are groups x effects; returns effects x 24 */
real matrix SaomMeta(real matrix THETA, real matrix SE, real scalar bound, real scalar alpha, real scalar maxit) {
	real matrix R
	real scalar k
	R = J(cols(THETA), 24, .)
	for (k=1; k<=cols(THETA); k++) R[k, .] = SaomMetaOne(THETA[., k], SE[., k], bound, alpha, maxit)
	return(R)
}

/* RSiena's functions of the outdegree: outTrunc(c) min(d,c), outMore(c) max(d-c,0), outThreshold(c) 1{d>c}, outInv(c) 1/(d+c),
   outSqInv(c) 1/((d+c)(d+c+1)); statistic = sum over actors, change = f(d_without+1) - f(d_without), negated for an existing tie */
real scalar _saom_degfun(real scalar kind, real scalar d, real scalar c) {
	if (kind == 1) return(min((d, c)))
	if (kind == 2) return(max((d - c, 0)))
	if (kind == 3) return(d > c)
	if (kind == 4) return(1 / (d + c))
	return(1 / ((d + c) * (d + c + 1)))
}
real scalar _saom_degfun_stat(class SaomGraph scalar G, class SaomTermData scalar td, real scalar kind) {
	real scalar i, tot
	tot = 0
	for (i=1; i<=G.n; i++) tot = tot + _saom_degfun(kind, G.dout[i], td.decay)
	return(tot)
}
real scalar _saom_degfun_change(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td, real scalar kind) {
	real scalar tied, dwo, diff
	tied = G.has_edge(i, j)
	dwo = G.dout[i] - tied
	diff = _saom_degfun(kind, dwo + 1, td.decay) - _saom_degfun(kind, dwo, td.decay)
	return(tied ? -diff : diff)
}
real rowvector stat_saom_outtrunc(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_degfun_stat(G, td, 1))
real rowvector change_saom_outtrunc(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_degfun_change(G, i, j, td, 1))
real rowvector stat_saom_outmore(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_degfun_stat(G, td, 2))
real rowvector change_saom_outmore(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_degfun_change(G, i, j, td, 2))
real rowvector stat_saom_outthreshold(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_degfun_stat(G, td, 3))
real rowvector change_saom_outthreshold(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_degfun_change(G, i, j, td, 3))
real rowvector stat_saom_outinv(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_degfun_stat(G, td, 4))
real rowvector change_saom_outinv(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_degfun_change(G, i, j, td, 4))
real rowvector stat_saom_outsqinv(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_degfun_stat(G, td, 5))
real rowvector change_saom_outsqinv(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_degfun_change(G, i, j, td, 5))

real rowvector stat_saom_outactivity(class SaomGraph scalar G, class SaomTermData scalar td){
	real scalar i, tot

	tot = 0
	for (i=1; i<=G.n; i++) tot = tot + G.dout[i]^2
	return(tot)
}
real rowvector change_saom_outactivity(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar d

	d = G.degree_out(i)
	return(G.has_edge(i,j) ? -(2*d - 1) : (2*d + 1))
}

/*
   isolateNet (harmonisation unit 34 - RSiena's own "network-isolate",
   from the effect-catalog priority list's own "isolate-related
   effects" entry): counts TRUE isolates - actors with BOTH indegree
   AND outdegree exactly 0. Global statistic: S(x) = #{i : indegree(i)=0
   AND outdegree(i)=0}.

   Derivation of the ministep delta (actor i toggling arc i->j),
   verified directly against RSiena's real IsolateNetEffect.cpp source,
   not assumed: that file's own calculateContribution() returns a raw
   value under an "as if CREATING" convention that RSiena's simulation
   engine (NetworkVariable.cpp's own calculateTieFlipContributions(),
   read directly too, not guessed) then NEGATES whenever the toggle is
   actually a WITHDRAWAL (outTieExists(alter) true) - reconciling that
   raw source with this codebase's own "signed delta already reflects
   current state" change() convention (see sn_change_edges()'s own
   identical pattern in unw_ergm.do) confirms the simplification below.

   IMPORTANT ASYMMETRY (expected, not a bug - the SAME kind this
   section's own header comment already warns indegpopularity/
   outactivity have, discovered here the hard way via a FAILED global-
   recompute certification attempt before being corrected to the right
   test, not assumed correct on the first try): unlike outIso below,
   change_saom_isolatenet() returns ONLY actor i's OWN local ministep
   contribution (exactly what RSiena's own calculateContribution() is -
   an ego's own choice-relevant delta, never a global-statistic delta),
   which genuinely does NOT equal the GLOBAL isolate count's own
   before/after difference: creating i->j also raises j's OWN indegree,
   which can independently flip j's OWN isolate status too (if j was
   itself isolated, gaining an incoming tie un-isolates j) - a SECOND
   actor's own local contribution changing from the SAME toggle, exactly
   the multi-actor spillover indegpopularity/outactivity already have.
   change_saom_isolatenet()'s own delta below is i's own local piece
   only; RSiena's own real ministep sum still gets every OTHER affected
   actor's own contribution correctly, because each actor's own
   contribution is evaluated separately when THAT actor is later
   activated - this function is never called to represent j's own share
   of a toggle i itself did not initiate.

   i's OWN isolate status requires indegree(i)==0 (never affected by
   i's own outgoing-tie choices):
     - if indegree(i) != 0: i can never be an isolate either way -
       delta = 0 always, regardless of the toggle.
     - else (indegree(i)==0): currently an isolate iff outdegree(i)==0.
       - creating i->j (i currently NOT tied to j): new outdegree >= 1,
         never an isolate afterward.
       - deleting i->j (i currently tied to j, so outdegree(i)>=1,
         i.e. NOT currently an isolate): new outdegree =
         outdegree(i)-1; becomes an isolate afterward iff
         outdegree(i)==1 before the toggle.
*/
real rowvector stat_saom_isolatenet(class SaomGraph scalar G, class SaomTermData scalar td){
	real scalar i, tot

	tot = 0
	for (i=1; i<=G.n; i++) tot = tot + (G.din[i]==0 & G.dout[i]==0)
	return(tot)
}
real rowvector change_saom_isolatenet(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar cur_isolate, new_isolate

	if (G.din[i] != 0) return(0)
	cur_isolate = (G.dout[i] == 0)
	if (G.has_edge(i,j)) new_isolate = (G.dout[i] - 1 == 0)
	else new_isolate = 0
	return(new_isolate - cur_isolate)
}

/*
   outIso (harmonisation unit 34 - RSiena's own "out-isolate"): counts
   actors with outdegree exactly 0, regardless of indegree - a WEAKER
   condition than isolateNet's own true-isolate definition above (which
   additionally requires indegree=0 too). Global statistic:
   S(x) = #{i : outdegree(i)=0}.

   Derivation of the ministep delta, verified directly against RSiena's
   real TruncatedOutdegreeEffect.cpp source - EffectFactory.cpp's own
   dispatch table confirms "outIso" maps to that class with
   (right=true, outIso=true, lc=1), not a separate dedicated class -
   same "as-if-creating, framework-negates on withdrawal" convention as
   isolateNet above, reconciled the identical way, case by case against
   the raw source (not assumed by analogy alone). Unlike isolateNet
   above, this effect genuinely IS single-actor-local (no asymmetry,
   confirmed by a passing GLOBAL-recompute certification, not just
   assumed by analogy): toggling i's own outgoing tie changes i's own
   outdegree only - it changes j's own INdegree, which this
   outdegree-only condition never reads - so no OTHER actor's own
   isolate-by-this-definition status can ever be touched by i's own
   ministep. Only i's own outdegree is relevant here (no indegree gate
   at all, unlike isolateNet):
     - creating i->j (i currently NOT tied to j): new outdegree =
       outdegree(i)+1 >= 1, never an isolate afterward.
     - deleting i->j (i currently tied to j, so outdegree(i)>=1, i.e.
       NOT currently an isolate): new outdegree = outdegree(i)-1;
       becomes an isolate afterward iff outdegree(i)==1 before the
       toggle.
*/
real rowvector stat_saom_outiso(class SaomGraph scalar G, class SaomTermData scalar td){
	real scalar i, tot

	tot = 0
	for (i=1; i<=G.n; i++) tot = tot + (G.dout[i]==0)
	return(tot)
}
real rowvector change_saom_outiso(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar cur_isolate, new_isolate

	cur_isolate = (G.dout[i] == 0)
	if (G.has_edge(i,j)) new_isolate = (G.dout[i] - 1 == 0)
	else new_isolate = 0
	return(new_isolate - cur_isolate)
}

/*
   antiIso/antiInIso/antiInIso2/isolatePop (harmonisation unit 36 - the
   alter-indexed isolate family deferred when isolateNet/outIso were
   built, per the development notes' own "correctly scoped OUT, not
   attempted" note). Verified directly against RSiena 1.6.6's own real
   C++ source (fetched fresh from CRAN, not from memory or the general
   SAOM literature - this file's own established discipline):
   EffectFactory.cpp's dispatch confirms
     antiIso     -> AntiIsolateEffect(outAlso=true,  minDegree=1)
     antiInIso   -> AntiIsolateEffect(outAlso=false, minDegree=1)
     antiInIso2  -> AntiIsolateEffect(outAlso=false, minDegree=2)
     isolatePop  -> IsolatePopEffect(outgoing=true)
   (in3Plus, AntiIsolateEffect(false,3), is a fifth sibling RSiena
   exposes but this unit's own scope - matching the roadmap's own
   named list - does not include; add it later the same mechanical way
   if ever wanted, using the minDegree>=2 branch below with 3 in place
   of 2).

   UNLIKE isolateNet, these four are ALTER-indexed, not ego-indexed:
   AntiIsolateEffect.cpp's own calculateContribution(alter) reads
   ONLY alter's indegree/outdegree, never ego's own degree at all -
   this codebase already has a precedent for that exact shape
   (change_saom_indegpop() above, which reads G.din[j] not G.din[i]),
   so no new architecture is needed, contrary to what this family's
   "structurally different" framing in the roadmap might suggest at
   first glance - the real complication instead turned out to be
   getting each of the two DISTINCT branches of RSiena's own
   calculateContribution() exactly right (see below), not the
   alter-vs-ego indexing itself.

   A REAL first-attempt certification failure here too (this file's
   own established "test before trusting" discipline, after
   isolateNet's own identical experience): reasoning alone suggested
   these four condition ONLY on alter j's degree, so toggling i->j
   should only ever flip j's OWN indicator, giving outIso's own
   "no spillover, matches the raw global before/after difference
   exactly" property - this reasoning is INCOMPLETE and was caught
   empirically, not assumed correct. It holds exactly for
   antiInIso/antiInIso2 (their condition reads ONLY alter's indegree,
   confirmed spillover-free by a 3000-toggle global-recompute check,
   maxerr=0). It does NOT hold for antiIso/isolatePop, because both
   ALSO gate on alter's own OUTdegree - and creating/removing i->j
   changes i's OWN outdegree too. If i itself independently satisfies
   (or stops satisfying) the same indegree+outdegree condition as a
   result, i's OWN membership in the global count flips as a pure
   side effect of i's own choice, a genuine second actor's own status
   changing from the SAME toggle - exactly isolateNet's own multi-
   actor-spillover shape, confirmed by a real, reproducible mismatch
   (first found at a global-recompute maxerr of 1.0 over 3000 random
   toggles, root-caused to exactly this outdegree side effect, not a
   formula error - change_saom_antiiso()/change_saom_isolatepop()
   themselves are correct, verified below against the RIGHT target
   once identified). Each of the four is therefore certified against
   whichever of this codebase's own three EXISTING certification
   shapes actually matches its own statistic's structure (not
   assumed to be interchangeable, and not a fourth new pattern):
     antiInIso/antiInIso2: outIso's own "no spillover, exact global
       before/after match" shape (maxerr=0, both a 15- and 30-node
       network, 3000 toggles each).
     antiIso: isolateNet's own "genuine spillover, ego's local piece
       only" shape - change_saom_antiiso() exactly predicts ALTER j's
       own before/after membership delta (indicator(din[j]>=1 &
       dout[j]<=0)), maxerr=0 across 3000 toggles - but NOT the full
       global sum's own delta, by the same design as isolateNet.
     isolatePop: indegpop's own "ego = sum over ego's own current
       ties of a per-alter value" shape - change_saom_isolatepop()
       exactly predicts EGO i's own local sum (sum over i's current
       out-neighbors k of indicator(din[k]==1 & dout[k]==0)) before/
       after delta, maxerr=0 across 3000 toggles (mirroring
       saom_ego_indegpop()'s own certification style exactly) - NOT
       alter j's own single-node membership the way antiIso needs
       (confirmed these are genuinely different targets: testing
       isolatePop's change function against antiIso's own alter-
       membership target fails, at exactly the boundary case where
       the two effects' underlying statistics diverge - see the
       stat_saom_isolatepop() vs stat_saom_antiiso() distinction
       below).

   RSiena's own calculateContribution(alter) for AntiIsolateEffect has
   TWO branches depending on minDegree, reproduced literally below
   rather than "cleaned up" into one formula - the two are NOT
   algebraically the same shape even at minDegree=1 (the tied branch
   for minDegree<=1 is `degree<=1`, not `degree==minDegree`; verified
   by literal reading of AntiIsolateEffect.cpp's own source comment
   "The following could be combined in one statement but this would
   require more comparisons" - confirming the split is deliberate, not
   an oversight to be simplified away):
     minDegree<=1 (antiIso, antiInIso): raw = (degree<=0) if not tied,
       (degree<=1) if tied [degree<=0 is impossible while tied, since
       i itself is one of j's in-neighbors then, so this reduces to
       degree==1 in practice but is written as RSiena's own `<=1` for
       a literal port]; antiIso ALSO requires alter's own outdegree=0.
     minDegree=2 (antiInIso2): raw = (degree==1) if not tied,
       (degree==2) if tied - genuinely the OTHER shape, not a
       parametrized generalization of the minDegree<=1 case.
   Every RSiena NetworkVariable evaluation-effect contribution is then
   sign-flipped by the simulation engine on a withdrawal
   (NetworkVariable.cpp's own calculateTieFlipContributions(), read
   directly - confirmed to apply uniformly to every effect, not
   something isolateNet/outIso's own header comment discovered as a
   special case of those two effects specifically) - already folded
   into the tied ? -1 : 1 below, matching every change_saom_X()
   function's own "already-signed, ready-to-return" convention.

   isolatePop's own change function is DERIVED separately (from
   IsolatePopEffect.cpp's own calculateContribution, outgoing=true
   branch) but turns out to be ALGEBRAICALLY IDENTICAL to antiIso's -
   confirmed by direct comparison of both derivations, not assumed
   from the similar names. Their GLOBAL statistics genuinely differ,
   though (stat_saom_X below): antiIso counts nodes with indegree>=1
   AND outdegree=0 (any positive indegree), while isolatePop's own
   egoStatistic is left at NetworkEffect's DEFAULT ("sum over ego's
   own current ties of tieStatistic(alter)", the SAME shape
   indegpop/outactivity already use - AntiIsolateEffect, by contrast,
   OVERRIDES egoStatistic() entirely with its own all-nodes sum,
   exactly because - per its own source comment - "it also applies to
   two-mode networks [so] it cannot be represented as a sum over ego"),
   which reduces algebraically (grouping the tie-sum by alter, since
   indegree(j) many ties share the same tieStatistic(j) term and the
   indicator only fires when indegree(j)==1 exactly, making that
   count-times-indicator collapse to a plain 0/1) to: the count of
   nodes with indegree EXACTLY 1 and outdegree 0 - a strictly narrower
   condition than antiIso's own indegree>=1, not the same statistic
   despite the identical per-toggle change formula.
*/
real rowvector stat_saom_antiiso(class SaomGraph scalar G, class SaomTermData scalar td){
	real scalar i, tot

	tot = 0
	for (i=1; i<=G.n; i++) tot = tot + (G.din[i]>=1 & G.dout[i]<=0)
	return(tot)
}
real rowvector change_saom_antiiso(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar d, tied, cond

	d = G.din[j]
	tied = G.has_edge(i,j)
	cond = tied ? (d<=1) : (d==0)
	if (cond & G.dout[j]<=0) return(tied ? -1 : 1)
	return(0)
}

real rowvector stat_saom_antiiniso(class SaomGraph scalar G, class SaomTermData scalar td){
	real scalar i, tot

	tot = 0
	for (i=1; i<=G.n; i++) tot = tot + (G.din[i]>=1)
	return(tot)
}
real rowvector change_saom_antiiniso(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar d, tied, cond

	d = G.din[j]
	tied = G.has_edge(i,j)
	cond = tied ? (d<=1) : (d==0)
	return(cond ? (tied ? -1 : 1) : 0)
}

real rowvector stat_saom_antiiniso2(class SaomGraph scalar G, class SaomTermData scalar td){
	real scalar i, tot

	tot = 0
	for (i=1; i<=G.n; i++) tot = tot + (G.din[i]>=2)
	return(tot)
}
real rowvector change_saom_antiiniso2(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar d, tied, cond

	d = G.din[j]
	tied = G.has_edge(i,j)
	cond = tied ? (d==2) : (d==1)
	return(cond ? (tied ? -1 : 1) : 0)
}

real rowvector stat_saom_isolatepop(class SaomGraph scalar G, class SaomTermData scalar td){
	real scalar j, tot

	tot = 0
	for (j=1; j<=G.n; j++) tot = tot + (G.din[j]==1 & G.dout[j]==0)
	return(tot)
}
real rowvector change_saom_isolatepop(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar d, tied, cond

	d = G.din[j]
	tied = G.has_edge(i,j)
	cond = (G.dout[j]==0) & (tied ? (d<=1) : (d==0))
	return(cond ? (tied ? -1 : 1) : 0)
}

/* ===================================================================
   Harmonisation unit 37: three effects from RSiena's own real,
   current effect catalog (`getEffects()`'s "eval" rows for a network
   dependent variable, RSiena 1.6.6 - confirmed via direct inspection,
   not guessed from the SAOM literature), picked as a small, genuinely
   commonly-used batch rather than attempting the full 70+-effect
   remaining catalog in one pass (the development notes' own framing).
   All three verified against the REAL RSiena C++ source
   (github.com/stocnet/rsiena, src/model/effects, fetched fresh this
   unit) - default/base parameterization only in each case (v1 scope,
   matching every other multi-parameter effect's own history in this
   file, e.g. gwesp's own fixed-decay-first precedent): `transTies`'s
   sqrt-free base case, `transRecTrip`'s only parameterization (it has
   none), `outOutAss`'s non-`sqrt` (parameter=1) case - each source
   file's own "root"/parameter-2 branch is left as a disclosed,
   well-scoped follow-on, not silently dropped.

   `cycle4` (four-cycles) was investigated and DELIBERATELY NOT
   included this unit: its real C++ source (`FourCyclesEffect.cpp`)
   builds its 3-path count via `Network::inTies()`/`outTies()`
   iterators whose exact directed-vs-undirected semantics could not be
   confirmed from the source alone without a materially larger dive
   into RSiena's own `Network`/`OneModeNetwork` class hierarchy (four-
   cycles are also a more naturally UNDIRECTED concept in the SAOM
   literature generally, and `nwsaom` does not support undirected
   networks at all yet - see the development notes' own "Undirected
   relations" v1-exclusion). Implementing it with an unverified
   directedness assumption risks a silently wrong effect - left for a
   dedicated follow-on unit that can verify directedness empirically
   against real R output on both a directed and (once supported)
   undirected test network, rather than guessed here.
   =================================================================== */

/*
   IMPORTANT, disclosed property shared by ALL THREE effects below
   (transRecTrip/outOutAss/inInAss): each has a GENUINE multi-actor
   spillover, the same class of thing isolateNet (unit 34) was first
   found to have - change_saom_X() below correctly computes ONLY ego
   i's OWN local ministep delta (exactly matching RSiena's own real
   `calculateContribution`, which is itself scoped to ego's own
   out-neighborhood via `preprocessEgo`), NOT the raw graph-wide
   before/after difference in stat_saom_X(). Toggling i's own tie to j
   can also change OTHER actors' own separate local statistics (e.g.
   for outOutAss: any existing arc (h,i) uses outdeg(i) as its OWN
   alter-degree factor, so i's outdegree changing retroactively shifts
   h's own separate s_h(x) too) - by SAOM's own "myopic actor" design
   (an actor's ministep utility never accounts for how its own action
   affects OTHER actors' statistics), this is correct and NOT a bug,
   but it DOES mean a naive "stat_saom_X(before)+change_saom_X()==
   stat_saom_X(after)" test is the WRONG certification methodology for
   these three (a real first-attempt failure this unit hit directly,
   root-caused via a hand-traced counterexample before concluding it
   was a methodology error rather than a code bug - see
   cscripts/test_nwsaom_mata.do's own unit 37 certify test, which
   instead compares against ego i's own recomputed LOCAL statistic
   only, matching unit 36's own isolateNet-shape precedent, and passes
   at exactly 0.00e+00 across three network sizes). stat_saom_X() below
   remains the correct TRUE graph-wide statistic for the target/
   simulated-endpoint comparison MoM estimation actually needs - only
   the per-toggle CHANGE function is ego-scoped.
*/

/*
   transRecTrip (RSiena's own "transitive reciprocated triplets" -
   like transTrip above, but only counting two-paths i->h->j where the
   FINAL leg is itself reciprocated). Verified directly against the
   real `TransitiveReciprocatedTripletsEffect.cpp`:
   s_i(x) = sum_j x_ij * x_ji * OTP(i,j) - summed only over i's own
   MUTUALLY-tied out-neighbors j, weighted by the ordinary (non-
   reciprocity-filtered) two-path count OTP(i,j).

   Change-statistic derivation (toggling arc (i,j), ego i, alter j; all
   quantities BEFORE the toggle), re-derived from the global statistic
   above to confirm the real source's own two-term split
   (`contribution1` + `pRBTable`):

   (1) The (i,j) term itself: x_ji * OTP(i,j) - if j already ties back
       to i, toggling (i,j) adds/removes this whole term (OTP(i,j) is
       independent of x_ij itself, same no-self-loop argument as
       transTies above). Matches `contribution1`.

   (2) For every OTHER out-neighbor h of i that is ALSO reciprocated
       (x_ih=1 AND x_hi=1, h != j): toggling (i,j) makes j a new/lost
       candidate bridge k=j for OTP(i,h) exactly when j->h. Since h is
       a DIFFERENT term in the sum (s_i's own h-th summand, weighted by
       the ALREADY-mutual x_ih*x_hi, unaffected by toggling (i,j)),
       each such h contributes exactly +-1 (not scaled by OTP(i,h)
       itself, since only ONE candidate bridge - j - is changing).
       Matches `pRBTable`'s own real semantics ("i<->h<-j": h mutually
       tied to i, and j->h) exactly.
*/
real rowvector stat_saom_transrectrip(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) {
		if (G.has_edge(ties[k,2], ties[k,1])) tot = tot + G.shared_partners_otp(ties[k,1], ties[k,2])
	}
	return(tot)
}
real rowvector change_saom_transrectrip(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar tied, delta, h, k
	real rowvector outnbrs

	tied = G.has_edge(i,j)
	delta = G.has_edge(j,i) ? G.shared_partners_otp(i,j) : 0

	outnbrs = G.neighbors_out(i)
	for (k=1; k<=cols(outnbrs); k++) {
		h = outnbrs[k]
		if (h == j) continue
		if (G.has_edge(h,i) & G.has_edge(j,h)) delta++
	}
	return(tied ? -delta : delta)
}

/*
   outOutAss (RSiena's own "out-out degree assortativity"): actors
   with high out-degree preferentially tie to other high-out-degree
   actors (or the reverse, for a negative coefficient). Verified
   directly against the real `OutOutDegreeAssortativityEffect.cpp`,
   default (non-`sqrt`, `internalEffectParameter()==1`) case only:
   s_i(x) = sum_j x_ij * outdeg(i) * outdeg(j).

   Change-statistic derivation (toggling arc (i,j), ego i, alter j; all
   degrees read BEFORE the toggle), re-derived from the global
   statistic to confirm the real source's own
   `neighborDegreeSum`/`ldegree` construction: toggling (i,j) changes
   BOTH the (i,j) term itself AND every OTHER existing out-tie term
   (i,h) (h in i's current out-neighbors), since outdeg(i) itself
   changes by 1 - unlike transTies/transRecTrip above, this effect's
   own delta is NOT confined to a single third-party bridge check.
   CREATING: new term (ldegree+1)*outdeg(j), plus every existing term's
   own +outdeg(h) increment (outdeg(i) rising by 1) summed over i's
   CURRENT out-neighbors = neighborDegreeSum. Matches the source's own
   "else" (no out-tie yet) branch exactly. DELETING (j is currently one
   of the out-neighbors summed into neighborDegreeSum): removes the
   (i,j) term itself (ldegree*outdeg(j)) plus every REMAINING term's
   own -outdeg(h) decrement, summed over the OTHER out-neighbors
   (neighborDegreeSum - outdeg(j)). Matches the source's own
   "outTieExists" branch exactly.
*/
real rowvector stat_saom_outoutass(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) tot = tot + G.degree_out(ties[k,1]) * G.degree_out(ties[k,2])
	return(tot)
}
real rowvector change_saom_outoutass(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar tied, ldegree, alterdeg, neighborsum, delta, k
	real rowvector outnbrs

	tied = G.has_edge(i,j)
	ldegree = G.degree_out(i)
	alterdeg = G.degree_out(j)
	outnbrs = G.neighbors_out(i)
	neighborsum = 0
	for (k=1; k<=cols(outnbrs); k++) neighborsum = neighborsum + G.degree_out(outnbrs[k])

	if (tied) {
		delta = (neighborsum - alterdeg) + ldegree*alterdeg
		return(-delta)
	}
	else {
		delta = neighborsum + (ldegree+1)*alterdeg
		return(delta)
	}
}

/*
   inInAss (RSiena's own "in-in degree assortativity" - a sibling of
   outOutAss above, but structurally SIMPLER, not merely a degree-
   direction relabeling: verified directly against the real
   `InInDegreeAssortativityEffect.cpp`, which is genuinely different in
   shape from `OutOutDegreeAssortativityEffect.cpp`, not just in-degree
   substituted for out-degree.
   s_i(x) = sum_j x_ij * indeg(i) * indeg(j).

   Change-statistic derivation (toggling arc (i,j), ego i, alter j; all
   degrees read BEFORE the toggle): unlike outOutAss, toggling ego's
   own OUT-tie to j never changes ego's own IN-degree (in-degree counts
   INCOMING ties, unaffected by i's own outgoing choices) - so EVERY
   other existing out-tie term (i,h), h != j, is completely unaffected
   (indeg(i) unchanged, indeg(h) unchanged - h's own indegree only
   changes if h itself gains/loses an incoming tie, and this toggle's
   only incoming-tie effect is on j, not h). Only the (i,j) term itself
   is affected, via j's own indegree changing by +-1:
   CREATING: new term = indeg(i) * (indeg(j)+1) - matches the source's
   own `if (!outTieExists(alter)) alterDegree++` then multiply.
   DELETING: removed term = indeg(i) * indeg(j) (indeg(j) read BEFORE
   removal already includes this very tie) - matches the source's own
   "outTieExists" branch, which leaves alterDegree unincremented.
*/
real rowvector stat_saom_ininass(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) tot = tot + G.degree_in(ties[k,1]) * G.degree_in(ties[k,2])
	return(tot)
}
real rowvector change_saom_ininass(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar tied, egodeg, alterdeg, delta

	tied = G.has_edge(i,j)
	egodeg = G.degree_in(i)
	alterdeg = G.degree_in(j)
	delta = egodeg * (tied ? alterdeg : alterdeg + 1)
	return(tied ? -delta : delta)
}

/*
   outInAss (RSiena's own "out-in degree assortativity" - harmonisation
   unit 165, the first of the two directions explicitly left "still
   remaining" by unit 37 above): actors with high OUT-degree
   preferentially tie to actors with high IN-degree. Verified directly
   against the real `OutInDegreeAssortativityEffect.cpp` (fetched
   fresh, cached locally from unit 37's own earlier fetch), default
   (non-`sqrt`) case only:
   s_i(x) = sum_j x_ij * outdeg(i) * indeg(j).

   This is NOT simply outOutAss with indeg substituted for outdeg in
   the alter role - the real source's own `preprocessEgo` builds
   `lneighborDegreeSum` from alters' IN-degree (not out-degree, as
   outOutAss does), and - the genuine asymmetry a naive
   degree-substitution guess would miss - toggling (i,j) changes
   ALTER's own in-degree too (an out-tie FROM i IS an in-tie TO j),
   unlike outOutAss where toggling ego's own out-tie never changes
   alter's own out-degree. Change-statistic derivation (toggling arc
   (i,j), ego i, alter j; all degrees read BEFORE the toggle),
   confirmed term-for-term against the source's own `else`
   (creating)/`if (outTieExists)` (deleting) branches:

   CREATING (j not currently an out-neighbor): the new (i,j) term is
   (ldegree+1)*(alterdeg+1) - BOTH factors shift, since creating the
   tie raises ego's own out-degree AND alter's own in-degree
   simultaneously. Every OTHER existing out-tie term (i,h), h!=j, gets
   +indeg(h) from ego's own out-degree rising by 1 (alter h's own
   in-degree is unaffected by this toggle) - summed over i's CURRENT
   out-neighbors (j not yet among them) = neighborsum. Matches the
   source's own `lneighborDegreeSum + (ldegree+1)*(alterDegree+1)`
   exactly (note the `+1` on alterDegree too - the one detail a
   degree-substitution guess from outOutAss would miss).

   DELETING (j currently an out-neighbor, already counted in
   neighborsum): the (i,j) term itself (ldegree*alterdeg, read BEFORE
   removal) disappears entirely. Every REMAINING out-tie term (i,h),
   h!=j, loses -indeg(h) from ego's own out-degree falling by 1 -
   summed over the OTHER out-neighbors = neighborsum - alterdeg.
   Matches the source's own `(lneighborDegreeSum - alterDegree) +
   ldegree*alterDegree` exactly.

   Same genuine multi-actor spillover class as outOutAss/inInAss/
   isolateNet above (toggling (i,j) also shifts OTHER actors' own
   summands wherever alter j appears as someone else's alter, since
   j's own in-degree changed) - change_saom_outinass() below is
   correctly scoped to ego i's own local ministep delta only, matching
   RSiena's real per-ego `calculateContribution` exactly; see this
   file's own header comment above stat_saom_transrectrip for why a
   naive graph-wide before/after test is the wrong certification
   methodology for this whole effect family.
*/
real rowvector stat_saom_outinass(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) tot = tot + G.degree_out(ties[k,1]) * G.degree_in(ties[k,2])
	return(tot)
}
real rowvector change_saom_outinass(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar tied, ldegree, alterdeg, neighborsum, delta, k
	real rowvector outnbrs

	tied = G.has_edge(i,j)
	ldegree = G.degree_out(i)
	alterdeg = G.degree_in(j)
	outnbrs = G.neighbors_out(i)
	neighborsum = 0
	for (k=1; k<=cols(outnbrs); k++) neighborsum = neighborsum + G.degree_in(outnbrs[k])

	if (tied) {
		delta = (neighborsum - alterdeg) + ldegree*alterdeg
		return(-delta)
	}
	else {
		delta = neighborsum + (ldegree+1)*(alterdeg+1)
		return(delta)
	}
}

/*
   inOutAss (RSiena's own "in-out degree assortativity" - harmonisation
   unit 165, the second of unit 37's own deferred directions): actors
   with high IN-degree preferentially tie to actors with high
   OUT-degree. Verified directly against the real
   `InOutDegreeAssortativityEffect.cpp`: structurally the SIMPLEST of
   all four assortativity directions (simpler even than inInAss) -
   `calculateContribution` reads `egoDegree = inDegree(ego)` and
   `alterDegree = outDegree(alter)` and returns their PLAIN PRODUCT
   with no `outTieExists` branching and no `preprocessEgo`/neighbor-sum
   machinery at all, because NEITHER factor is affected by toggling
   arc (i,j) in either direction: ego's own IN-degree only changes via
   ties INTO i (unaffected by i's own outgoing choice), and alter's own
   OUT-degree only changes via ties OUT OF j (i->j is not one of j's
   own outgoing ties). s_i(x) = sum_j x_ij * indeg(i) * outdeg(j), and
   toggling (i,j) only ever adds/removes this ONE term at its own
   BEFORE-toggle value - no spillover onto ego's own other out-tie
   terms (matching inInAss's own already-established simpler shape,
   confirmed here to be shared by this direction too, not merely
   assumed by analogy).
*/
real rowvector stat_saom_inoutass(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) tot = tot + G.degree_in(ties[k,1]) * G.degree_out(ties[k,2])
	return(tot)
}
real rowvector change_saom_inoutass(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar tied, egodeg, alterdeg, delta

	tied = G.has_edge(i,j)
	egodeg = G.degree_in(i)
	alterdeg = G.degree_out(j)
	delta = egodeg * alterdeg
	return(tied ? -delta : delta)
}

/*
   Transitive triplets (harmonisation unit 4 - Snijders et al.'s
   "transTrip", the archetypal SAOM structural effect): s_i(x) = sum_j
   sum_h x_ij * x_ih * x_hj - for actor i, the number of ordered pairs
   (j,h) of i's own out-neighbors such that h also ties to j (i is
   involved in a transitive triangle i->j, i->h, h->j).

   Derivation of the ministep delta (actor i toggling arc i->j; all
   quantities read on the graph BEFORE this toggle, matching every
   other change() function's own contract): splitting the double sum
   by which factor the toggled arc (i,j) supplies -
     - as the "i->j" factor (summation index j itself): contributes
       x_ij * |{h in N_out(i): h->j}| = x_ij * OTP(i,j), reusing
       SaomGraph's own already-certified shared_partners_otp() (unit
       91/93, the development notes) rather than a fresh traversal - OTP
       is EXACTLY "count of i's out-neighbors h with h->j" by its own
       definition (#{k: i->k, k->j}).
     - as the "i->h" factor (summation index h itself): contributes
       x_ij * |{j' in N_out(i): j->j'}| = x_ij * OSP(i,j), again
       reusing shared_partners_osp() unmodified (#{k: i->k, j->k}
       exactly matches "i's out-neighbors j' with j->j'" once relabeled
       k=j').
     - no other term in the double sum can equal the toggled arc
       (i,j) (the third factor is x_hj', a DIFFERENT dyad from (i,j)
       unless h=i, excluded since h ranges over i's own out-neighbors
       and this package has no self-loops).
   So: creating i->j -> delta = OTP(i,j)+OSP(i,j); deleting i->j ->
   delta = -(OTP(i,j)+OSP(i,j)). Global statistic (used only by
   full_statistic(), never accumulated via change()): for each existing
   arc h->j, the number of actors i with BOTH i->h and i->j is exactly
   ISP(h,j) (#{k: k->h, k->j}) - so S(x) = sum over existing arcs (h,j)
   of shared_partners_isp(h,j), again pure reuse of an existing
   certified primitive, no new traversal.
*/
real rowvector stat_saom_transtrip(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) tot = tot + G.shared_partners_isp(ties[k,1], ties[k,2])
	return(tot)
}
real rowvector change_saom_transtrip(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar delta

	delta = G.shared_partners_otp(i,j) + G.shared_partners_osp(i,j)
	return(G.has_edge(i,j) ? -delta : delta)
}

/*
   Transitive MEDIATED triplets ("transMedTrip", RSiena's own real,
   DISTINCT sibling of transTrip above - verified from RSiena's real
   TransitiveMediatedTripletsEffect.cpp source, cached this session at
   /private/tmp/rsiena_src/RSiena/src/model/effects/): calculateContribution
   AND tieStatistic are BOTH literally `pOutStarTable()->get(alter)` alone
   (no OTP/OSP combination the way transTrip needs) - confirmed from
   NetworkCache.cpp's own real table construction that OutStarTable is
   built as `TwoPathTable(BACKWARD, FORWARD)`: first step BACKWARD from
   ego i (h->i) then FORWARD from the SAME h (h->j), i.e. exactly
   #{h: h->i AND h->j} = ISP(i,j) - the number of actors with an
   incoming tie to BOTH i and j. This is genuinely NOT the same
   quantity as transTrip's own OTP(i,j)+OSP(i,j) (a real, distinct
   RSiena effect, not a duplicate) despite both eventually reusing the
   same shared_partners_isp() primitive somewhere. Zero new derivation
   needed beyond that primitive - both this stat/change pair below and
   the native/saom_sim.c port (TERMCODE_TRANSMEDTRIP) call it directly,
   matching transTrip's own established two-primitive-reuse discipline.
   Sign convention (ij_exists ? -delta : delta) matches every other
   ministep effect in this file - RSiena's own calculateContribution has
   no explicit sign branch because its OWN framework applies the
   create/withdraw distinction outside individual effect classes, not a
   discrepancy with this file's internal toggle-delta representation.
*/
real rowvector stat_saom_transmedtrip(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) tot = tot + G.shared_partners_isp(ties[k,1], ties[k,2])
	return(tot)
}
real rowvector change_saom_transmedtrip(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar delta

	delta = G.shared_partners_isp(i,j)
	return(G.has_edge(i,j) ? -delta : delta)
}

/*
   in3Plus (RSiena real effect, `EffectFactory.cpp': "in3Plus" -> new
   AntiIsolateEffect(pEffectInfo, false, 3) - the SAME class already
   certified for antiInIso (minDegree=1)/antiInIso2 (minDegree=2) above,
   just with the threshold raised to 3: alter-indexed, counts actors with
   indegree>=3, spillover-free (matches antiInIso2's own exact shape -
   the change function only fires when the TOGGLED alter's own indegree
   crosses the threshold, never touching any third actor's own count).
*/
real rowvector stat_saom_in3plus(class SaomGraph scalar G, class SaomTermData scalar td){
	real scalar i, tot

	tot = 0
	for (i=1; i<=G.n; i++) tot = tot + (G.din[i]>=3)
	return(tot)
}
real rowvector change_saom_in3plus(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar d, tied, cond

	d = G.din[j]
	tied = G.has_edge(i,j)
	cond = tied ? (d==3) : (d==2)
	return(cond ? (tied ? -1 : 1) : 0)
}

/*
   reciAct/reciPop (RSiena real effects "reciAct"/"reciPop") - INVESTIGATED,
   NOT SHIPPED (unlike in3Plus above, which the same investigation
   confirmed correct, maxerr=0e+00). Both formulas below were transcribed
   faithfully from the real RecipdegreeActivityEffect.cpp/
   RecipdegreePopularityEffect.cpp `calculateContribution()' source
   (default/non-sqrt parameterization, not guessed), but certification
   against the "ego's own recomputed local statistic before/after the
   toggle equals before + predicted delta" property - the SAME
   methodology that already certifies every other myopic-actor effect in
   this file (indegpopularity/outactivity/outoutass/etc.) - failed with a
   large, consistent (not noise-sized: 15-40 vs an expected ~0) discrepancy
   on both a 10- and a 16-node network, 3000 toggles each. This suggests
   RSiena's own `calculateContribution()' for these two specific effects
   may represent an ABSOLUTE per-alternative multinomial-logit score
   rather than an incremental delta of a "local statistic" the way most
   other effects in this codebase's own convention already do - a genuine
   semantic difference this investigation did not have time to fully
   resolve, not a transcription error (the C++ formulas below are ported
   verbatim). Kept here as plain comments (not live Mata code, and not
   registered in nwsaom.ado's own term dispatch) so a future attempt has
   the real, source-verified starting formulas on record rather than
   having to re-derive them from scratch:

   stat_saom_reciact(G, td): global/observed statistic - sum over ties
   (ego,alter) of ego's own reciprocal degree (mutual-tie count) = sum
   over nodes of outdegree(node)*reciprocalDegree(node) (confirmed from
   `tieStatistic()': contributes reciprocalDegree(ego) once per tie).
       tot = 0
       for (i=1; i<=G.n; i++) tot = tot + G.degree_out(i)*cols(G.mutual_neighbors(i))
       return(tot)

   change_saom_reciact(G, i, j, td): ministep delta, ported verbatim from
   `calculateContribution()' - i=ego, j=candidate alter.
       rdegree = cols(G.mutual_neighbors(i))
       if (G.has_edge(j,i)) {
           rdegree = rdegree + G.degree_out(i)
           if (G.has_edge(i,j)) rdegree--
           else rdegree++
       }
       return(rdegree)

   stat_saom_recipop(G, td): global/observed statistic - sum over ties
   (ego,alter) of alter's own reciprocal degree (confirmed from
   `tieStatistic()': returns reciprocalDegree(alter) as-is) = sum over
   nodes of indegree(node)*reciprocalDegree(node).
       tot = 0
       for (i=1; i<=G.n; i++) tot = tot + G.din[i]*cols(G.mutual_neighbors(i))
       return(tot)

   change_saom_recipop(G, i, j, td): ministep delta, ported verbatim -
   alter j's own current reciprocal degree, +1 if i already ties to j
   (creating this candidate tie would make the pair mutual).
       degree = cols(G.mutual_neighbors(j))
       if (G.has_edge(i,j)) degree++
       return(degree)
*/

/*
   3-cycles (harmonisation unit 5 - RSiena's "cycle3"): s_i(x) = sum_j
   sum_h x_ij * x_jh * x_hi - the number of directed 3-cycles i->j->h->i
   actor i participates in as the cycle's own start/end point. Genuinely
   different from transitive triplets above (a CYCLIC configuration, not
   a hierarchical/transitive one): both i->j and j->h and h->i must all
   point "forward around the loop", not converge on a shared third node.

   Derivation of the ministep delta (actor i toggling arc i->j; j0
   denotes the specific alter being toggled, to avoid clashing with the
   formula's own bound variable j): the toggled arc (i,j0) appears in
   the double sum ONLY as the "i->j" factor (summation index j=j0) -
   sum_h x_j0,h * x_h,i = |{h: j0->h, h->i}|, exactly OTP(j0,i)
   (#{k: j0->k, k->i}) by definition, reused unmodified. It cannot
   appear as either of the other two factors (x_jh is dyad (j,h), never
   equal to ordered dyad (i,j0) unless j=i - excluded, j ranges over
   i's own out-neighbors and there are no self-loops; x_hi is dyad
   (h,i), the OPPOSITE-direction arc from (i,j0), a genuinely different
   dyad).
   So: creating i->j -> delta = OTP(j,i); deleting i->j -> delta =
   -OTP(j,i) (note the SWAPPED argument order vs. transitive triplets
   above - a real, easy-to-get-backwards detail, not a typo: transitive
   triplets needs OTP(i,j), 3-cycles needs OTP(j,i)). Global statistic:
   for each existing arc i->j, the count of h completing a 3-cycle
   (j->h->i) is exactly OTP(j,i) - so S(x) = sum over existing arcs
   (i,j) of shared_partners_otp(j,i).
*/
real rowvector stat_saom_cycle3(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) tot = tot + G.shared_partners_otp(ties[k,2], ties[k,1])
	return(tot)
}
real rowvector change_saom_cycle3(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar delta

	delta = G.shared_partners_otp(j,i)
	return(G.has_edge(i,j) ? -delta : delta)
}

/*
   cycle4 (four-cycles, harmonisation unit 168) - deferred by unit 37
   pending a directedness verification of RSiena's own real source,
   now completed: `FourCyclesEffect.cpp`'s own `countThreePaths(i,
   pNetwork, counters)` walks `pNetwork->outTies(i)` for the first leg
   (i->h), then `pNetwork->inTies(h)` for the second (k->h, i.e. h's
   own IN-neighbors), then `pNetwork->outTies(k)` for the third
   (k->j). This construction is GENUINELY directed - it deliberately
   uses `outTies'/`inTies' as two distinct sets at different points in
   the same traversal, which only differ from each other on a directed
   network (on an undirected network they would be identical, and the
   whole "directed vs undirected" question this unit was blocked on
   would simply be moot). Since it is a real, well-defined directed
   construction rather than an undirected concept smuggled onto
   directed data, it fits nwsaom's directed-only architecture exactly
   the same way `cycle3' (a directed 3-cycle count) already does - no
   further ambiguity to resolve.

   Base (non-`lroot'/sqrt) case only - v1 scope, matching every other
   multi-parameter RSiena effect in this file's own "fixed/base
   parameterization first" precedent (gwesp/gwdegree's own history).
   `FourCyclesEffect::tieStatistic()' returns `counters[alter] * 0.25'
   per existing out-tie (the 0.25 divisor RSiena's own source comment
   explains as "avoid counting each 4-cycle four times") -
   `stat_saom_cycle4()' below reproduces this exactly, not a rescaled
   equivalent, so fitted coefficients match RSiena's own reported
   magnitude directly, not just up to a constant multiple.

   `calculateContribution(alter)' (non-`lroot' branch) returns exactly
   `this->lcounters[alter]' - RSiena's own per-ego, per-candidate-alter
   THREE-PATH COUNT, with no separate exists/doesn't-exist branch,
   because for this LINEAR (non-sqrt) case the magnitude of the change
   is symmetric in direction: creating tie i->j ADDS exactly this many
   completed 4-cycles' worth of contribution, removing it REMOVES the
   identical amount - matching every other already-implemented
   effect's own `change_saom_X()' contract in this file (a plain
   signed delta keyed off `G.has_edge(i,j)', not RSiena's own
   create/remove-branching convention verbatim, since nwsaom's own
   architecture already has ITS uniform change-function contract).

   CRITICAL: `calculateContribution()' does NOT carry the `* 0.25'
   `tieStatistic()' has - a real asymmetry in RSiena's own real
   source, re-checked verbatim, not an oversight to "fix" into
   consistency. `tieStatistic()`'s own 0.25 exists specifically to
   correct the GLOBAL statistic's own quadruple-counting (each true
   4-cycle is seen once by EACH of its own 4 member ties when summed
   over every tie in the network); `calculateContribution()' is a
   single ministep's own per-actor decision value, never summed across
   ties the way the global statistic is, so there is no analogous
   over-counting there to correct. A first version of this port
   mistakenly applied the SAME 0.25 to both functions (an easy trap -
   both read `lcounters[alter]' verbatim) - caught via a real R
   comparison finding a STABLE (not noisy) ~3.8x-too-large fitted
   coefficient (1.6 vs RSiena's own 0.42 on real s50 data, consistent
   across two seeds) that resolved almost exactly to RSiena's own value
   once divided by 4 (0.402 vs 0.4233) - the tell that pointed straight
   at a missing/extra 4x scaling rather than a genuine estimation-noise
   gap. `change_saom_cycle4()' below is therefore UNSCALED (matching
   `calculateContribution()' exactly); `stat_saom_cycle4()' above keeps
   the `* 0.25' (matching `tieStatistic()' exactly) - the two
   functions' own scale genuinely differ by design, not a bug to
   reconcile into one shared constant.

   `_saom_cycle4_threepaths(G,i,j)' below is `countThreePaths(i)[j]'
   from ego i's own perspective - a NEW primitive, not a reuse of
   `shared_partners_otp()'/etc. (those are two-arc "shared partner"
   counts; this is a genuinely different three-arc traversal with a
   direction reversal at the middle step). It is inherently ego-i-
   local by construction (reads only i's own out-neighbors and their
   own in-neighbors' own out-neighbors in the CURRENT graph state),
   matching RSiena's own `calculateContribution''s ego-scoping exactly
   - so `change_saom_cycle4()' needs no special third-party-spillover
   handling in ITS OWN definition. The GLOBAL statistic
   `stat_saom_cycle4()' still has the SAME kind of spillover unit 37's
   own `outOutAss'/`inInAss' already found (toggling (i,j) changes
   OTHER (i',j') pairs' own three-path counts too) - so this effect's
   own certification must compare against ego i's own RECOMPUTED LOCAL
   statistic (unit 36/37's own established methodology), never a naive
   graph-wide before/after diff, which would fail exactly the way
   `outOutAss'/`inInAss' first did.
*/
real scalar _saom_cycle4_threepaths(class SaomGraph scalar G, real scalar i, real scalar j){
	real scalar h, k, hidx, kidx, tot
	real rowvector houts, kins

	tot = 0
	houts = G.neighbors_out(i)
	for (hidx=1; hidx<=cols(houts); hidx++) {
		h = houts[hidx]
		if (h == j) continue
		kins = G.neighbors_in(h)
		for (kidx=1; kidx<=cols(kins); kidx++) {
			k = kins[kidx]
			if (k == i) continue
			if (G.has_edge(k,j)) tot++
		}
	}
	return(tot)
}
/* RSiena cycle4 / sharedPop with parameter 2 (FourCyclesEffect, lroot): statistic = sum over ties of 0.5 * sqrt(three-paths i->h<-k->j); contribution =
   |sqrt(new cycle count) - sqrt(current cycle count)| with the ego's current count = floor(sum over its out-ties of the three-paths / 2), the new count
   current -/+ the alter's three-paths (not halved: RSiena's own arithmetic; a negative count has the square root 0, as RSiena's table lookup effectively gives) */
real rowvector stat_saom_cycle4sqrt(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot
	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) tot = tot + 0.5 * sqrt(_saom_cycle4_threepaths(G, ties[k,1], ties[k,2]))
	return(tot)
}
real rowvector change_saom_cycle4sqrt(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar tied, cur, newc, tp, a, ch
	real rowvector nb
	tied = G.has_edge(i, j)
	nb = G.neighbors_out(i)
	cur = 0
	for (a=1; a<=cols(nb); a++) cur = cur + _saom_cycle4_threepaths(G, i, nb[a])
	cur = floor(cur / 2)
	tp = _saom_cycle4_threepaths(G, i, j)
	newc = (tied ? cur - tp : cur + tp)
	ch = abs((newc > 0 ? sqrt(newc) : 0) - sqrt(cur))
	return(tied ? -ch : ch)
}

real rowvector stat_saom_cycle4(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) tot = tot + _saom_cycle4_threepaths(G, ties[k,1], ties[k,2])
	return(tot * 0.25)
}
real rowvector change_saom_cycle4(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar delta

	delta = _saom_cycle4_threepaths(G, i, j)
	return(G.has_edge(i,j) ? -delta : delta)
}

/* crprod (multiplex SAOM Stage 2, the development notes): the first
   cross-network effect, RSiena's own real "netA: netB" term - verified
   directly from real RSiena 1.6.6 source (`getEffects()` on a genuine
   two-network dataset confirms "crprod" is the real shortName;
   src/model/effects/EffectFactory.cpp dispatches it to
   `GenericNetworkEffect(pEffectInfo, new OutTieFunction(interactionName1()))`;
   OutTieFunction::value(alter) (generic/OutTieFunction.cpp) returns
   `pNetworkCache()->outTieValue(alter)` - the OTHER network's own
   current out-tie value from ego to alter; GenericNetworkEffect's own
   single-function constructor (generic/GenericNetworkEffect.cpp) uses
   that SAME function for both `calculateContribution` (the change
   statistic) and `tieStatistic` (the observed-statistic accumulator) -
   confirmed, not assumed, since GenericNetworkEffect ALSO has a
   two-function constructor for effects where those differ). This is
   therefore structurally IDENTICAL to nwergm's own `edgecov()`
   (stat_edgecov()/change_edgecov() above in unw_ergm.do) - sum over
   ties of a per-dyad value read from a second source - except the
   "source" here is a LIVE second network's current adjacency, not a
   static covariate matrix, which is exactly what `td.xnet` (a pointer
   the estimator keeps re-pointed at whichever SaomGraph copy is
   currently "the other network" for this simulation replicate - see
   its own field comment on SaomTermData) is for. No third-party/
   multi-actor spillover: toggling (i,j) in G changes only (i,j)'s own
   contribution, since (*td.xnet).has_edge(i,j) does not depend on G at
   all - the SAME dyad-independent shape edgecov() already has, so no
   ego-local-statistic certification subtlety applies here (unlike
   isolateNet/transRecTrip/outOutAss and friends). */
real rowvector stat_crprod(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) tot = tot + (*td.xnet).has_edge(ties[k,1], ties[k,2])
	return(tot)
}
real rowvector change_crprod(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar v

	v = (*td.xnet).has_edge(i, j)
	return(G.has_edge(i,j) ? -v : v)
}

/* ===================================================================
   Harmonisation unit 9 (the development notes): three more effects,
   each independently VERIFIED against the real RSiena C++ source
   (github.com/stocnet/rsiena, src/model/effects, per-effect .cpp files - read directly,
   per the user's own "always check against real R results and code"
   instruction) before being derived/implemented here, not assumed from
   the general SAOM literature.

   Outdegree popularity (sqrt) - RSiena's OutdegreePopularityEffect.cpp:
   calculateContribution(alter) = sqrt(outDegree(alter)) with NO +/-1
   adjustment for create vs. delete (verified: toggling ego's own tie
   to alter never changes alter's own OUT-degree, only alter's
   IN-degree - unlike indegree-popularity above, which unit 3 already
   derived and independently verified matches
   IndegreePopularityEffect.cpp's own +1-on-create adjustment exactly).
   s_i(x) = sum_{j: x_ij=1} sqrt(outdegree(j)); global
   S(x) = sum_j sqrt(outdegree(j)) * indegree(j).
*/
real rowvector stat_saom_outpop(class SaomGraph scalar G, class SaomTermData scalar td){
	real scalar j, tot

	tot = 0
	for (j=1; j<=G.n; j++) tot = tot + sqrt(G.dout[j]) * G.din[j]
	return(tot)
}
real rowvector change_saom_outpop(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar delta

	delta = sqrt(G.dout[j])
	return(G.has_edge(i,j) ? -delta : delta)
}

/*
   Indegree activity (sqrt) - RSiena's IndegreeActivityEffect.cpp:
   calculateContribution(alter) = sqrt(inDegree(EGO)) - note this reads
   the EGO's own indegree, not alter's, and does NOT depend on `alter`
   at all (verified directly from source: no `alter` parameter used in
   the formula) - so every "create" alternative gets the SAME additive
   contribution, and every "delete" alternative the same negative one.
   s_i(x) = sum_{j: x_ij=1} sqrt(indegree(i)) = outdegree(i)*sqrt(indegree(i));
   global S(x) = sum_i outdegree(i)*sqrt(indegree(i)).
*/
real rowvector stat_saom_inact(class SaomGraph scalar G, class SaomTermData scalar td){
	real scalar i, tot

	tot = 0
	for (i=1; i<=G.n; i++) tot = tot + G.dout[i] * sqrt(G.din[i])
	return(tot)
}
real rowvector change_saom_inact(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar delta

	delta = sqrt(G.din[i])
	return(G.has_edge(i,j) ? -delta : delta)
}

/*
   Covariate similarity ("simX") - RSiena's CovariateSimilarityEffect.cpp
   + Covariate.cpp's own similarity(a,b) = 1 - |a-b|/range - similarityMean.
   Dyad-local, no create/delete adjustment (verified directly from
   source - calculateContribution(alter) just returns actor_similarity()
   unconditionally, the same "no adjustment needed" shape as nodematch/
   nodecov). v1 DISCLOSED SIMPLIFICATION: omits the similarityMean
   centering term - a fixed constant subtracted from every dyad's score
   in real RSiena purely to reduce confounding with the density/outdegree
   parameter (itself always present in this package's own v1 models,
   unit 1) - since it is a per-toggle CONSTANT offset, omitting it
   changes how density and simX's own coefficients split credit for the
   overall tie count, not whether the model can represent the data;
   both parameters remain jointly identified. `td.decay` (otherwise
   unused by this term - a generic scalar slot SaomTermData already
   carries for nwergm's own gwesp-family terms) is repurposed to cache
   `range = max(attr)-min(attr)`, computed once at term-registration
   time rather than recomputed on every change-statistic call.
*/
real rowvector stat_saom_simcov(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) {
		tot = tot + 1 - abs(td.attr[ties[k,1]] - td.attr[ties[k,2]]) / td.decay - _saom_center0(td)
	}
	return(tot)
}
real rowvector change_saom_simcov(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar delta

	// RSiena's simX: similarity minus its mean over all pairs (td.center,
	// SaomSimMean(); 2026-10-01, before: not centered)
	delta = 1 - abs(td.attr[i] - td.attr[j]) / td.decay - _saom_center0(td)
	return(G.has_edge(i,j) ? -delta : delta)
}

/* ---- Covariates with MISSING values (sameX, simX; altX/egoX/nodecov when not
   centred). RSiena (CovariateAlterEffect/CovariateEgoEffect/SameCovariateEffect/
   CovariateSimilarityEffect .cpp): a missing value is imputed by the covariate mean
   for the ministep (SaomCovPrep()), but the STATISTIC - target and simulated - skips
   a tie whose relevant actor is missing: altX the alter, egoX the ego, sameX and
   simX either. With centred altX/egoX/nodecov the imputed value is 0, so skipping
   changes nothing; these masked statistics are used only where it does. simX's
   similarity mean and range come from the OBSERVED values only
   (rangeAndSimilarity() in sienaDataCreate.r).
   Encoding: td.attr = imputed (and, for the three, centred) values, td.levels = 0/1
   mask (1 = missing); simcov also td.decay (range) and td.center (simMean). The
   ministep change functions are the ordinary ones. SaomRegCov() registers. */
real rowvector stat_saom_nodematch_m(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, cnt

	ties = G.all_ties()
	cnt = 0
	for (k=1; k<=rows(ties); k++) {
		if (td.levels[ties[k,1]] == 0 & td.levels[ties[k,2]] == 0) {
			if (td.attr[ties[k,1]] == td.attr[ties[k,2]]) cnt++
		}
	}
	return(cnt)
}
real rowvector stat_saom_nodeicov_m(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) {
		if (td.levels[ties[k,2]] == 0) tot = tot + td.attr[ties[k,2]]
	}
	return(tot)
}
real rowvector stat_saom_nodeocov_m(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) {
		if (td.levels[ties[k,1]] == 0) tot = tot + td.attr[ties[k,1]]
	}
	return(tot)
}
real rowvector stat_saom_nodecov_m(class SaomGraph scalar G, class SaomTermData scalar td){
	return(stat_saom_nodeicov_m(G, td) + stat_saom_nodeocov_m(G, td))
}
real rowvector stat_saom_simcov_m(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) {
		if (td.levels[ties[k,1]] == 0 & td.levels[ties[k,2]] == 0) {
			tot = tot + 1 - abs(td.attr[ties[k,1]] - td.attr[ties[k,2]]) / td.decay - _saom_center0(td)
		}
	}
	return(tot)
}

/* mean similarity over ordered pairs of OBSERVED actors */
real scalar SaomSimMeanObs(real colvector x, real colvector miss) {
	real colvector o
	real scalar r, i, tot, no

	o = select(x, miss :== 0)
	no = rows(o)
	r = max(o) - min(o)
	if (r == 0 | no < 2) return(0)
	tot = 0
	for (i=1; i<=no; i++) tot = tot + sum(1 :- abs(o[i] :- o) :/ r) - 1
	return(tot / (no * (no - 1)))
}

/* ---- Dyadic covariates (RSiena's X and XRecip, sienaDataCreate.r / DyadicCovariate*Effect.cpp).
   The covariate is an n x n matrix; unless nocenter it is centred by the mean of its non-missing off-diagonal
   cells; missing cells and the diagonal are then 0 (RSiena excludes missing dyads from the statistic and sets
   them to 0 after centring). td.edgecovmat holds this matrix.
   X:      ministep contribution = value(i,j) (negated for a withdrawal); statistic = sum over ties of value(i,j).
   XRecip: the same, but only when the reverse tie j -> i exists. */
/* RSiena diffX, higher, egoSqX, altSqX, sameXRecip, simRecipX (protocol 23): a value per tie from the (centred) covariate
   td.attr; the Recip effects count only reciprocated ties (a tie i->j adds the value times x_ji) */
real scalar _saom_cov2val(string scalar nm, real scalar vi, real scalar vj, class SaomTermData scalar td) {
	if (nm == "diffx") return(vj - vi)
	if (nm == "higher") return(vi > vj ? 1 : (vi == vj ? 0.5 : 0))		// RSiena: ties count half
	if (nm == "egosqx") return(vi^2)
	if (nm == "altsqx") return(vj^2)
	if (nm == "samexrecip") return(vi == vj)
	return(1 - abs(vi - vj) / td.decay - td.center)		// simrecipx
}
real scalar _saom_cov2stat(string scalar nm, class SaomGraph scalar G, class SaomTermData scalar td) {
	real matrix ties
	real scalar k, tot, rec

	rec = (nm == "samexrecip" | nm == "simrecipx")
	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) {
		if (rows(td.levels) == G.n) {
			// RSiena: egoSqX skips a tie with a missing ego value, altSqX with a missing alter value, the others either
			if (nm == "egosqx") {
				if (td.levels[ties[k,1]]) continue
			}
			else if (nm == "altsqx") {
				if (td.levels[ties[k,2]]) continue
			}
			else if (nm != "higher") {
				if (td.levels[ties[k,1]] | td.levels[ties[k,2]]) continue
			}
		}
		if (rec) if (!G.has_edge(ties[k,2], ties[k,1])) continue
		if (nm == "higher" & rows(td.levels) == G.n) if (td.levels[ties[k,1]] | td.levels[ties[k,2]]) {
			tot = tot + 0.5		// RSiena: a pair with a missing value counts as a tie
			continue
		}
		tot = tot + _saom_cov2val(nm, td.attr[ties[k,1]], td.attr[ties[k,2]], td)
	}
	return(tot)
}
real scalar _saom_cov2chg(string scalar nm, class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) {
	real scalar v

	v = _saom_cov2val(nm, td.attr[i], td.attr[j], td)
	if (nm == "higher" & rows(td.levels) == G.n) if (td.levels[i] | td.levels[j]) v = 0.5
	if (nm == "samexrecip" | nm == "simrecipx") if (!G.has_edge(j, i)) v = 0
	return(G.has_edge(i,j) ? -v : v)
}
real rowvector stat_saom_diffx(class SaomGraph scalar G, class SaomTermData scalar td){
	return(_saom_cov2stat("diffx", G, td))
}
real rowvector change_saom_diffx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	return(_saom_cov2chg("diffx", G, i, j, td))
}
real rowvector stat_saom_higher(class SaomGraph scalar G, class SaomTermData scalar td){
	return(_saom_cov2stat("higher", G, td))
}
real rowvector change_saom_higher(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	return(_saom_cov2chg("higher", G, i, j, td))
}
real rowvector stat_saom_egosqx(class SaomGraph scalar G, class SaomTermData scalar td){
	return(_saom_cov2stat("egosqx", G, td))
}
real rowvector change_saom_egosqx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	return(_saom_cov2chg("egosqx", G, i, j, td))
}
real rowvector stat_saom_altsqx(class SaomGraph scalar G, class SaomTermData scalar td){
	return(_saom_cov2stat("altsqx", G, td))
}
real rowvector change_saom_altsqx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	return(_saom_cov2chg("altsqx", G, i, j, td))
}
real rowvector stat_saom_samexrecip(class SaomGraph scalar G, class SaomTermData scalar td){
	return(_saom_cov2stat("samexrecip", G, td))
}
real rowvector change_saom_samexrecip(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	return(_saom_cov2chg("samexrecip", G, i, j, td))
}
real rowvector stat_saom_simrecipx(class SaomGraph scalar G, class SaomTermData scalar td){
	return(_saom_cov2stat("simrecipx", G, td))
}
real rowvector change_saom_simrecipx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	return(_saom_cov2chg("simrecipx", G, i, j, td))
}

/* absDiffX (|x_j - x_i|) and egoXaltX (x_i * x_j) on centred covariate values (td.attr) */
real rowvector stat_saom_absdiffx(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) {
		if (rows(td.levels) == G.n) if (td.levels[ties[k,1]] | td.levels[ties[k,2]]) continue
		tot = tot + abs(td.attr[ties[k,2]] - td.attr[ties[k,1]])
	}
	return(tot)
}
real rowvector change_saom_absdiffx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar d

	d = abs(td.attr[j] - td.attr[i])
	return(G.has_edge(i,j) ? -d : d)
}
real rowvector stat_saom_egoxaltx(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) {
		if (rows(td.levels) == G.n) if (td.levels[ties[k,1]] | td.levels[ties[k,2]]) continue
		tot = tot + td.attr[ties[k,1]] * td.attr[ties[k,2]]
	}
	return(tot)
}
real rowvector change_saom_egoxaltx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar d

	d = td.attr[i] * td.attr[j]
	return(G.has_edge(i,j) ? -d : d)
}
real matrix SaomDyadPrep(real matrix X, real scalar center, real scalar m) {
	real matrix W, ok, Wg, okg
	real scalar n, i

	n = rows(X)
	ok = (X :< .)
	for (i=1; i<=n; i++) ok[i,i] = 0
	m = (sum(ok) > 0 ? sum(select(vec(X), vec(ok))) / sum(ok) : 0)
	W = editmissing(X, 0)
	for (i=1; i<=n; i++) W[i,i] = 0
	// (a missing cell stays missing under :* 0 in Mata, hence editmissing() first)
	if (center & SaomGroupsMode()) {
		// several groups (RSiena): a dyadic covariate is centred by the mean of its non-missing off-diagonal cells WITHIN each group
		real colvector code, idx
		real scalar h, mh
		code = SaomGroupsId()
		if (rows(code) == n) {
			Wg = J(n, n, 0)
			for (h=1; h<=max(code); h++) {
				idx = selectindex(code :== h)
				okg = ok[idx, idx]
				mh = (sum(okg) > 0 ? sum(select(vec(X[idx, idx]), vec(okg))) / sum(okg) : 0)
				Wg[idx, idx] = (W[idx, idx] :- mh) :* okg
			}
			return(Wg)
		}
	}
	if (center) W = (W :- m) :* ok
	else W = W :* ok
	return(W)
}
/* a bipartite dyadic covariate (RSiena X with two node sets): X is actors x events; embedded in the n x n matrix of the two-mode graph at the actor / event nodes (ia, ie),
   centred by the mean of all its non-missing cells (RSiena does not drop a diagonal for a bipartite covariate); a missing cell stays 0 */
real matrix SaomDyadPrepTm(real matrix X, real colvector ia, real colvector ie, real scalar n, real scalar center, real scalar m) {
	real matrix W, ok, V
	real scalar r, c
	ok = (X :< .)
	m = (sum(ok) > 0 ? sum(select(vec(X), vec(ok))) / sum(ok) : 0)
	V = editmissing(X, 0)
	if (center) V = (V :- m) :* ok
	else V = V :* ok
	W = J(n, n, 0)
	for (r=1; r<=rows(X); r++) for (c=1; c<=cols(X); c++) W[ia[r], ie[c]] = V[r, c]
	return(W)
}
real rowvector stat_saom_dyadcov(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) tot = tot + td.edgecovmat[ties[k,1], ties[k,2]]
	return(tot)
}
real rowvector change_saom_dyadcov(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar d

	d = td.edgecovmat[i,j]
	return(G.has_edge(i,j) ? -d : d)
}
real rowvector stat_saom_dyadcovrecip(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) if (G.has_edge(ties[k,2], ties[k,1])) tot = tot + td.edgecovmat[ties[k,1], ties[k,2]]
	return(tot)
}
real rowvector change_saom_dyadcovrecip(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar d

	if (!G.has_edge(j,i)) return(0)
	d = td.edgecovmat[i,j]
	return(G.has_edge(i,j) ? -d : d)
}

/* protocol 39: covariate x triad / popularity / activity effects (RSiena sameXTransTrip ... diffXInPop). NATIVE ONLY: Mata evaluates the observed
   statistic (the target) from RSiena's tieStatistic() summed over the ties; the simulation needs the plugin (protocol 39). */
real scalar _saom_cxsame(real colvector a, real scalar i, real scalar j) return(abs(a[i] - a[j]) < 1e-6)
real scalar _saom_cxsum(real colvector a, real rowvector nb) {
	real scalar m, t
	t = 0
	for (m=1; m<=cols(nb); m++) t = t + a[nb[m]]
	return(t)
}
real scalar _saom_cxcnt(class SaomGraph scalar G, real colvector a, real scalar i, real scalar j, real scalar v, real scalar p1) {
	real rowvector nb
	real scalar m, h, c, same
	c = 0
	nb = G.neighbors_out(i)
	if (v == 0 | v == 1) {
		if (_saom_cxsame(a, j, i) == (v == 0)) {
			for (m=1; m<=cols(nb); m++) c = c + G.has_edge(nb[m], j)
		}
		return(c)
	}
	if (v == 2) {
		for (m=1; m<=cols(nb); m++) c = c + G.has_edge(nb[m], j)
		return((1 - abs(a[i] - a[j]) - p1) * c)
	}
	if (v == 3) {
		if (_saom_cxsame(a, j, i)) {
			for (m=1; m<=cols(nb); m++) {
				h = nb[m]
				if (_saom_cxsame(a, h, i)) c = c + G.has_edge(h, j)
			}
		}
		return(c)
	}
	if (v == 4 | v == 5) {
		same = (v == 4)
		if (_saom_cxsame(a, j, i) == same) {
			for (m=1; m<=cols(nb); m++) c = c + (_saom_cxsame(a, nb[m], i) == same)
		}
		return(c)
	}
	if (v == 6 | v == 7) {
		same = (v == 6)
		for (m=1; m<=cols(nb); m++) {
			h = nb[m]
			if (_saom_cxsame(a, h, i) == same & G.has_edge(h, i)) c = c + 1
		}
		return(c)
	}
	if (v == 8) {
		for (m=1; m<=cols(nb); m++) c = c + _saom_cxsame(a, nb[m], j)
		return(c)
	}
	if (v == 9) return(a[j] * _saom_cxsum(a, nb))
	if (v == 10) return(_saom_cxsum(a, G.neighbors_in(j)))
	if (v == 11) return(_saom_cxsum(a, G.neighbors_out(j)))
	if (v == 12) return(_saom_cxsum(a, G.neighbors_in(i)))
	if (v == 13) return(_saom_cxsum(a, nb))
	same = (v == 14)
	nb = G.neighbors_in(j)
	for (m=1; m<=cols(nb); m++) c = c + (_saom_cxsame(a, nb[m], i) == same)
	return(c)
}
real scalar _saom_cxstat(real scalar v, class SaomGraph scalar G, class SaomTermData scalar td) {
	real matrix ties
	real scalar k, tot, a1
	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) tot = tot + _saom_cxcnt(G, td.attr, ties[k,1], ties[k,2], v, (v == 2 ? td.center : 0))
	return(tot)
}
real rowvector _saom_cxchg(string scalar nm) {
	errprintf("nwsaom: " + nm + " needs a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)); there is no Mata implementation of this effect.\n")
	exit(198)
	return(0)
}
real rowvector stat_saom_samextranstrip(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_cxstat(0, G, td))
real rowvector change_saom_samextranstrip(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_cxchg("samextranstrip"))
real rowvector stat_saom_diffxtranstrip(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_cxstat(1, G, td))
real rowvector change_saom_diffxtranstrip(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_cxchg("diffxtranstrip"))
real rowvector stat_saom_simxtranstrip(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_cxstat(2, G, td))
real rowvector change_saom_simxtranstrip(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_cxchg("simxtranstrip"))
real rowvector stat_saom_homxtranstrip(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_cxstat(3, G, td))
real rowvector change_saom_homxtranstrip(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_cxchg("homxtranstrip"))
real rowvector stat_saom_samexoutact(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_cxstat(4, G, td))
real rowvector change_saom_samexoutact(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_cxchg("samexoutact"))
real rowvector stat_saom_diffxoutact(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_cxstat(5, G, td))
real rowvector change_saom_diffxoutact(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_cxchg("diffxoutact"))
real rowvector stat_saom_samexreciact(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_cxstat(6, G, td))
real rowvector change_saom_samexreciact(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_cxchg("samexreciact"))
real rowvector stat_saom_diffxreciact(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_cxstat(7, G, td))
real rowvector change_saom_diffxreciact(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_cxchg("diffxreciact"))
real rowvector stat_saom_homxoutact(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_cxstat(8, G, td))
real rowvector change_saom_homxoutact(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_cxchg("homxoutact"))
real rowvector stat_saom_altxoutact(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_cxstat(9, G, td))
real rowvector change_saom_altxoutact(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_cxchg("altxoutact"))
real rowvector stat_saom_inpopx(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_cxstat(10, G, td))
real rowvector change_saom_inpopx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_cxchg("inpopx"))
real rowvector stat_saom_outpopx(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_cxstat(11, G, td))
real rowvector change_saom_outpopx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_cxchg("outpopx"))
real rowvector stat_saom_inactx(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_cxstat(12, G, td))
real rowvector change_saom_inactx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_cxchg("inactx"))
real rowvector stat_saom_outactx(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_cxstat(13, G, td))
real rowvector change_saom_outactx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_cxchg("outactx"))
real rowvector stat_saom_samexinpop(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_cxstat(14, G, td))
real rowvector change_saom_samexinpop(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_cxchg("samexinpop"))
real rowvector stat_saom_diffxinpop(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_cxstat(15, G, td))
real rowvector change_saom_diffxinpop(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_cxchg("diffxinpop"))

/* protocol 40: centred / combined degree effects and transTriads (RSiena inPop.c, outPop.c, outAct.c, inAct.c, degPlus, degPlus.c, avDeg,
   transTriads). NATIVE ONLY: Mata evaluates the observed statistic (arcs of the graph, td.decay = the centring constant); the simulation
   needs the plugin (protocol 40). */
real scalar _saom_dfstat(real scalar v, class SaomGraph scalar G, class SaomTermData scalar td) {
	real rowvector nb, nbj, nbi
	real colvector dout, din
	real scalar i, m, j, tot, n, D, h, c
	n = G.n
	c = td.decay
	dout = J(n, 1, 0)
	din = J(n, 1, 0)
	for (i=1; i<=n; i++) {
		nb = G.neighbors_out(i)
		dout[i] = cols(nb)
		for (m=1; m<=cols(nb); m++) din[nb[m]] = din[nb[m]] + 1
	}
	D = sum(dout)
	if (v == 6) return(D * (D / (rows(td.attr) > 0 ? td.attr[1] : n) - c))
	tot = 0
	for (i=1; i<=n; i++) {
		nb = G.neighbors_out(i)
		for (m=1; m<=cols(nb); m++) {
			j = nb[m]
			if (v == 0) tot = tot + din[j] - c
			else if (v == 1) tot = tot + dout[j] - c
			else if (v == 2) tot = tot + dout[i] - c
			else if (v == 3) tot = tot + din[i] - c
			else if (v == 4) tot = tot + din[j] + dout[i]
			else if (v == 5) tot = tot + din[j] + dout[i] - c
			else {
				nbi = G.neighbors_out(i)
				for (h=1; h<=cols(nbi); h++) tot = tot + G.has_edge(nbi[h], j)
			}
		}
	}
	return(v == 7 ? tot / 6 : tot)
}
real rowvector _saom_dfchg(string scalar nm) {
	errprintf("nwsaom: " + nm + " needs a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)); there is no Mata implementation of this effect.\n")
	exit(198)
	return(0)
}
real rowvector stat_saom_inpopc(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_dfstat(0, G, td))
real rowvector change_saom_inpopc(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_dfchg("inpopc"))
real rowvector stat_saom_outpopc(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_dfstat(1, G, td))
real rowvector change_saom_outpopc(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_dfchg("outpopc"))
real rowvector stat_saom_outactc(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_dfstat(2, G, td))
real rowvector change_saom_outactc(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_dfchg("outactc"))
real rowvector stat_saom_inactc(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_dfstat(3, G, td))
real rowvector change_saom_inactc(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_dfchg("inactc"))
real rowvector stat_saom_degplus(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_dfstat(4, G, td))
real rowvector change_saom_degplus(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_dfchg("degplus"))
real rowvector stat_saom_degplusc(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_dfstat(5, G, td))
real rowvector change_saom_degplusc(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_dfchg("degplusc"))
real rowvector stat_saom_avdeg(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_dfstat(6, G, td))
real rowvector change_saom_avdeg(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_dfchg("avdeg"))
real rowvector stat_saom_transtriads(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_dfstat(7, G, td))
real rowvector change_saom_transtriads(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_dfchg("transtriads"))

/* protocol 41: covariate threshold / contrast effects (RSiena egoPlusAltSqX ... degNegDiffX). NATIVE ONLY: Mata evaluates the observed statistic;
   td.attr = the centred covariate, td.decay = the threshold. */
real scalar _saom_ctstat(real scalar v, class SaomGraph scalar G, class SaomTermData scalar td) {
	real rowvector nb
	real colvector a
	real scalar i, m, j, tot, xi, xj, thr, x, dd
	a = td.attr
	thr = td.decay
	tot = 0
	for (i=1; i<=G.n; i++) {
		nb = G.neighbors_out(i)
		xi = a[i]
		if (v >= 9) {
			x = floor(xi)
			dd = cols(nb) - x
			if (v == 9) tot = tot + abs(dd)
			else if (v == 10) tot = tot + (dd > 0 ? dd : 0)
			else tot = tot + (dd < 0 ? -dd : 0)
			continue
		}
		for (m=1; m<=cols(nb); m++) {
			xj = a[nb[m]]
			if (v == 0) tot = tot + xi^2 + xj^2
			else if (v == 1) tot = tot + (xj - xi)^2
			else if (v == 2) tot = tot + (xj - xi) * xi
			else if (v == 3) tot = tot + (xi > xj ? -1 : (xi < xj ? 1 : 0))
			else if (v == 4) tot = tot + (abs(xj - xi) >= 1e-6)
			else if (v == 5) tot = tot + (xi <= thr + 1e-12)
			else if (v == 6) tot = tot + (xi >= thr - 1e-12)
			else if (v == 7) tot = tot + (xj <= thr + 1e-12)
			else tot = tot + (xj >= thr - 1e-12)
		}
	}
	return(tot)
}
real rowvector _saom_ctchg(string scalar nm) {
	errprintf("nwsaom: " + nm + " needs a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)); there is no Mata implementation of this effect.\n")
	exit(198)
	return(0)
}
real rowvector stat_saom_egoplusaltsqx(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_ctstat(0, G, td))
real rowvector change_saom_egoplusaltsqx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_ctchg("egoplusaltsqx"))
real rowvector stat_saom_diffsqx(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_ctstat(1, G, td))
real rowvector change_saom_diffsqx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_ctchg("diffsqx"))
real rowvector stat_saom_egodiffx(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_ctstat(2, G, td))
real rowvector change_saom_egodiffx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_ctchg("egodiffx"))
real rowvector stat_saom_althigheregox(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_ctstat(3, G, td))
real rowvector change_saom_althigheregox(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_ctchg("althigheregox"))
real rowvector stat_saom_unequalx(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_ctstat(4, G, td))
real rowvector change_saom_unequalx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_ctchg("unequalx"))
real rowvector stat_saom_egolthresholdx(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_ctstat(5, G, td))
real rowvector change_saom_egolthresholdx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_ctchg("egolthresholdx"))
real rowvector stat_saom_egorthresholdx(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_ctstat(6, G, td))
real rowvector change_saom_egorthresholdx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_ctchg("egorthresholdx"))
real rowvector stat_saom_altlthresholdx(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_ctstat(7, G, td))
real rowvector change_saom_altlthresholdx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_ctchg("altlthresholdx"))
real rowvector stat_saom_altrthresholdx(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_ctstat(8, G, td))
real rowvector change_saom_altrthresholdx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_ctchg("altrthresholdx"))
real rowvector stat_saom_degabsdiffx(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_ctstat(9, G, td))
real rowvector change_saom_degabsdiffx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_ctchg("degabsdiffx"))
real rowvector stat_saom_degposdiffx(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_ctstat(10, G, td))
real rowvector change_saom_degposdiffx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_ctchg("degposdiffx"))
real rowvector stat_saom_degnegdiffx(class SaomGraph scalar G, class SaomTermData scalar td) return(_saom_ctstat(11, G, td))
real rowvector change_saom_degnegdiffx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(_saom_ctchg("degnegdiffx"))

/* two-mode: the centred covariate of one mode (rows idx of the full-length vector, mean-imputed), 0 for the other mode's nodes */
real colvector SaomCovPrepIdx(real colvector xfull, real colvector idx, real scalar center, real scalar m) {
	real colvector out
	out = J(rows(xfull), 1, 0)
	out[idx] = SaomCovPrep(xfull[idx], center, m)
	return(out)
}
/* protocol 42: rate covariates = the user's ratecov() columns plus S zero placeholder columns for the structural rate effects (the plugin
   computes their values from each period's starting network) */
real matrix SaomRateAttr(real scalar n, string scalar vars, real scalar center, real scalar S, | real colvector idx) {
	real matrix U, X
	if (strtrim(vars) == "") U = J(n, 0, 0)
	else if (args() >= 5) {
		/* two-mode network (protocol 70): the covariate belongs to the actors (rows idx of the node list), centred by their mean; the events get 0 */
		X = st_data(1::n, vars)
		U = J(n, cols(X), 0)
		U[idx, .] = SaomCovPrepMat(X[idx, .], center)
	}
	else U = SaomCovPrepMat(st_data(1::n, vars), center)
	return((U, J(n, S, 0)))
}
/* protocol 71: changing covariates among the ratecov() columns: the (pooled-mean centred) values of the periods, n x nper per covariate.
   SaomRateTVReset() at the start of every fit, SaomRateTVAdd() for each (1-based column of the ratecov() matrix, its per-period variables). */
void SaomRateTVReset() {
	external real rowvector __saom_rctvcol
	external real matrix __saom_rctvval
	external real scalar __saom_rctvnper
	__saom_rctvcol = J(1, 0, 0)
	__saom_rctvval = J(0, 0, 0)
	__saom_rctvnper = 0
}
void SaomRateTVAdd(real scalar col, string scalar vlist, real scalar n, real scalar nper, real scalar center, | real colvector idx) {
	external real rowvector __saom_rctvcol
	external real matrix __saom_rctvval
	external real scalar __saom_rctvnper
	class SaomTermData scalar td
	real scalar m
	td = SaomTermData()
	if (args() >= 6) SaomCovTVAttr(td, vlist, n, nper, center, m, idx)
	else SaomCovTVAttr(td, vlist, n, nper, center, m)
	__saom_rctvcol = __saom_rctvcol, col
	__saom_rctvval = (cols(__saom_rctvval) > 0 ? (__saom_rctvval, td.attrpd) : td.attrpd)
	__saom_rctvnper = nper
}
real scalar SaomRateTVCount() {
	external real rowvector __saom_rctvcol
	return(cols(__saom_rctvcol))
}
/* the ratecov() matrix as it is in period pd (changing covariates take that period's values) */
real matrix SaomRCPd(real matrix rcattr, real scalar pd) {
	external real rowvector __saom_rctvcol
	external real matrix __saom_rctvval
	external real scalar __saom_rctvnper
	real matrix A
	real scalar t
	if (cols(__saom_rctvcol) == 0) return(rcattr)
	A = rcattr
	for (t=1; t<=cols(__saom_rctvcol); t++) A[., __saom_rctvcol[t]] = __saom_rctvval[., (t-1) * __saom_rctvnper + pd]
	return(A)
}
string scalar SaomRCTVTrailer() {
	external real rowvector __saom_rctvcol
	external real matrix __saom_rctvval
	external real scalar __saom_rctvnper
	real scalar t, nper
	string scalar s
	if (cols(__saom_rctvcol) == 0) return(" 0")
	nper = __saom_rctvnper
	s = " " + strofreal(cols(__saom_rctvcol))
	for (t=1; t<=cols(__saom_rctvcol); t++) s = s + " " + strofreal(__saom_rctvcol[t]) + " " + invtokens(strofreal(vec(__saom_rctvval[., ((t-1) * nper + 1)..(t * nper)])', "%25.17g"))
	return(s)
}
/* protocol 72: rate effects of the dependent behavior (RSiena's behavior rate effects: covariates, the behavior itself, structural effects of the network,
   diffusion effects) and the ratecov() columns of the NETWORK rate that are the live behavior. State of one fit, set by the caller:
   SaomBRReset(); SaomBRAddData(values) -> index of a data column (n x 1: constant, n x nper: changing); SaomBRAdd(type, datacolumn or 0, parameter);
   SaomBRNetBeh(column of ratecov()). Types as br_value() of native/saom_sim.c. */
void SaomBRReset() {
	external real rowvector __saom_brtype, __saom_brcol, __saom_brpar, __saom_brdattv, __saom_rcbehcol
	external real matrix __saom_brdatv
	external real scalar __saom_brnper
	__saom_brnper = 0
	__saom_brtype = J(1, 0, 0)
	__saom_brcol = J(1, 0, 0)
	__saom_brpar = J(1, 0, 0)
	__saom_brdattv = J(1, 0, 0)
	__saom_rcbehcol = J(1, 0, 0)
	__saom_brdatv = J(0, 0, 0)
}
void SaomRatesReset() {
	rmexternal("__nwsaom_bsm")
	rmexternal("__nwsaom_settings")
	SaomRateTVReset()
	SaomBRReset()
	SaomGroupsReset()
	if (SaomStructOn()) SaomStructKeepLast(); else rmexternal("__nwsaom_last_sset")
	SaomStructReset()
}
real scalar SaomBRAddData(real matrix vals) {
	external real rowvector __saom_brdattv
	external real matrix __saom_brdatv
	external real scalar __saom_brnper
	if (cols(vals) > 1) __saom_brnper = cols(vals)
	__saom_brdattv = __saom_brdattv, (cols(vals) > 1)
	__saom_brdatv = (cols(__saom_brdatv) > 0 ? (__saom_brdatv, vals) : vals)
	return(cols(__saom_brdattv))
}
/* a constant covariate (centred as RSiena's coCovar) / a changing covariate (pooled-mean centred, one variable per period) as a data column */
real scalar SaomBRDataConst(string scalar var, real scalar n, real scalar center) {
	real scalar m
	return(SaomBRAddData(SaomCovPrep(st_data(1::n, var), center, m)))
}
real scalar SaomBRDataTV(string scalar vlist, real scalar n, real scalar nper, real scalar center) {
	class SaomTermData scalar td
	real scalar m
	td = SaomTermData()
	SaomCovTVAttr(td, vlist, n, nper, center, m)
	return(SaomBRAddData(td.attrpd))
}
void SaomBRAdd(real scalar type, real scalar datacol, real scalar par) {
	external real rowvector __saom_brtype, __saom_brcol, __saom_brpar
	__saom_brtype = __saom_brtype, type
	__saom_brcol = __saom_brcol, (datacol > 0 ? datacol - 1 : -1)
	__saom_brpar = __saom_brpar, par
}
void SaomBRNetBeh(real scalar col) {
	external real rowvector __saom_rcbehcol
	__saom_rcbehcol = __saom_rcbehcol, col
}
real scalar SaomBRCount() {
	external real rowvector __saom_brtype
	return(cols(__saom_brtype))
}
real scalar SaomRCBehCount() {
	external real rowvector __saom_rcbehcol
	return(cols(__saom_rcbehcol))
}
string scalar SaomBRTrailer() {
	external real rowvector __saom_brtype, __saom_brcol, __saom_brpar, __saom_brdattv, __saom_rcbehcol
	external real matrix __saom_brdatv
	external real scalar __saom_brnper
	real scalar k, c, off
	string scalar s
	s = " " + strofreal(cols(__saom_rcbehcol))
	for (k=1; k<=cols(__saom_rcbehcol); k++) s = s + " " + strofreal(__saom_rcbehcol[k])
	s = s + " " + strofreal(cols(__saom_brtype))
	for (k=1; k<=cols(__saom_brtype); k++) s = s + " " + strofreal(__saom_brtype[k]) + " " + strofreal(__saom_brcol[k]) + " " + strofreal(__saom_brpar[k], "%25.17g")
	if (cols(__saom_brtype) > 0) {
		s = s + " " + strofreal(cols(__saom_brdattv))
		off = 0
		for (c=1; c<=cols(__saom_brdattv); c++) {
			s = s + " " + strofreal(__saom_brdattv[c])
			if (__saom_brdattv[c]) {
				s = s + " " + invtokens(strofreal(vec(__saom_brdatv[., (off+1)..(off+__saom_brnper)])', "%25.17g"))
				off = off + __saom_brnper
			}
			else {
				s = s + " " + invtokens(strofreal(__saom_brdatv[., off+1]', "%25.17g"))
				off = off + 1
			}
		}
	}
	return(s)
}
/* start-of-period values of the structural rate covariates (types as in sr_value() of native/saom_sim.c): n x S */
real matrix SaomStructRateAttr(class SaomGraph scalar G, real rowvector types) {
	real matrix A
	real colvector dout, din, rd
	real rowvector nb
	real scalar i, m, s, kind, d
	dout = J(G.n, 1, 0)
	din = J(G.n, 1, 0)
	rd = J(G.n, 1, 0)
	for (i=1; i<=G.n; i++) {
		nb = G.neighbors_out(i)
		dout[i] = cols(nb)
		for (m=1; m<=cols(nb); m++) {
			din[nb[m]] = din[nb[m]] + 1
			if (G.has_edge(nb[m], i)) rd[i] = rd[i] + 1
		}
	}
	A = J(G.n, cols(types), 0)
	for (s=1; s<=cols(types); s++) {
		kind = (types[s] <= 3 ? types[s] : (types[s] <= 6 ? types[s] - 3 : types[s] - 6))
		for (i=1; i<=G.n; i++) {
			d = (kind == 1 ? dout[i] : (kind == 2 ? din[i] : rd[i]))
			A[i, s] = (types[s] <= 3 ? d : (types[s] <= 6 ? 1 / (d + 1) : ln(d + 1)))
		}
	}
	return(A)
}
real rowvector SaomSRTypes() {
	external real rowvector __saom_srtypes
	if (findexternal("__saom_srtypes") == NULL) return(J(1, 0, 0))
	return(__saom_srtypes)
}
string scalar SaomSRTrailer() {
	real rowvector t
	t = SaomSRTypes()
	if (cols(t) == 0) return(" 0")
	return(" " + strofreal(cols(t)) + " " + invtokens(strofreal(t)))
}
/* time-varying covariate of one of the native covariate effects: td.attrpd = the (pooled-mean centred) values of the periods, td.attr = period 1 */
void SaomCovTVAttr(class SaomTermData scalar td, string scalar vlist, real scalar n, real scalar nper, real scalar center, real scalar m, | real colvector idx) {
	string rowvector vv
	real matrix X, Xi
	real colvector oth
	vv = tokens(vlist)
	if (cols(vv) < nper) {
		errprintf("nwsaom: the time-varying covariate " + vlist + " needs a variable for each of the " + strofreal(nper) + " periods.\n")
		exit(198)
	}
	X = st_data(1::n, vv[1..nper])
	if (args() >= 7) {
		// a two-mode network: the covariate lives on the nodes idx (one mode) only
		Xi = X[idx, .]
		if (any(Xi :>= .)) {
			errprintf("nwsaom: the time-varying covariate " + vlist + " has missing values (not supported).\n")
			exit(198)
		}
		X = J(n, nper, mean(vec(Xi)))
		X[idx, .] = Xi
	}
	if (any(X :>= .)) {
		errprintf("nwsaom: the time-varying covariate " + vlist + " has missing values (not supported).\n")
		exit(198)
	}
	m = mean(vec(X))
	td.attrpd = (center ? X :- m : X)
	if (args() >= 7) {
		oth = J(n, 1, 1)
		oth[idx] = J(rows(idx), 1, 0)
		td.attrpd[selectindex(oth), .] = J(sum(oth), nper, 0)
	}
	td.attr = td.attrpd[., 1]
	td.levels = J(0, 1, 0)
}
/* protocol 45: network effects with the DEPENDENT BEHAVIOR as the covariate (RSiena "a behavior variable" contexts; the option value @beh). The term is
   named bv_<effect>: SaomBehSimSync() keeps td.attr = the (raw) behavior values, td.center = their overall mean; the statistic is that of <effect>
   with the centred behavior. NATIVE ONLY (term code of <effect> + 1000). */
real scalar _saom_bvcode(string scalar nm) {
	string rowvector nms
	real rowvector cds
	real scalar k
	nms = ("diffx", "higher", "egosqx", "altsqx", "samexrecip", "absdiffx", "egoxaltx", "samex", "samextranstrip", "diffxtranstrip", "homxtranstrip", "samexoutact", "diffxoutact", "samexreciact", "diffxreciact", "homxoutact", "altxoutact", "inpopx", "outpopx", "inactx", "outactx", "samexinpop", "diffxinpop", "egoplusaltsqx", "diffsqx", "egodiffx", "althigheregox", "unequalx", "egolthresholdx", "egorthresholdx", "altlthresholdx", "altrthresholdx", "degabsdiffx", "degposdiffx", "degnegdiffx")
	cds = (48, 49, 50, 51, 52, 42, 43, 3, 165, 166, 168, 169, 170, 171, 172, 173, 174, 175, 176, 177, 178, 179, 180, 189, 190, 191, 192, 193, 194, 195, 196, 197, 198, 199, 200)
	for (k=1; k<=cols(nms); k++) if (nms[k] == nm) return(cds[k])
	return(0)
}
real scalar change_saom_bv(string scalar nm) {
	errprintf("nwsaom: " + nm + " with the behavior as covariate needs a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)).\n")
	exit(198)
	return(0)
}
real rowvector stat_saom_bv_samex(class SaomGraph scalar G, class SaomTermData scalar td) {
	real matrix ties
	real scalar k, cnt
	ties = G.all_ties()
	cnt = 0
	for (k=1; k<=rows(ties); k++) if (td.attr[ties[k,1]] == td.attr[ties[k,2]]) cnt++
	return(cnt)
}
real rowvector change_saom_bv_samex(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("samex"))
real rowvector stat_saom_bv_diffx(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_diffx(G, t2))
}
real rowvector change_saom_bv_diffx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("diffx"))
real rowvector stat_saom_bv_higher(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_higher(G, t2))
}
real rowvector change_saom_bv_higher(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("higher"))
real rowvector stat_saom_bv_egosqx(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_egosqx(G, t2))
}
real rowvector change_saom_bv_egosqx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("egosqx"))
real rowvector stat_saom_bv_altsqx(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_altsqx(G, t2))
}
real rowvector change_saom_bv_altsqx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("altsqx"))
real rowvector stat_saom_bv_samexrecip(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_samexrecip(G, t2))
}
real rowvector change_saom_bv_samexrecip(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("samexrecip"))
real rowvector stat_saom_bv_absdiffx(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_absdiffx(G, t2))
}
real rowvector change_saom_bv_absdiffx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("absdiffx"))
real rowvector stat_saom_bv_egoxaltx(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_egoxaltx(G, t2))
}
real rowvector change_saom_bv_egoxaltx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("egoxaltx"))
real rowvector stat_saom_bv_samextranstrip(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_samextranstrip(G, t2))
}
real rowvector change_saom_bv_samextranstrip(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("samextranstrip"))
real rowvector stat_saom_bv_diffxtranstrip(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_diffxtranstrip(G, t2))
}
real rowvector change_saom_bv_diffxtranstrip(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("diffxtranstrip"))
real rowvector stat_saom_bv_homxtranstrip(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_homxtranstrip(G, t2))
}
real rowvector change_saom_bv_homxtranstrip(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("homxtranstrip"))
real rowvector stat_saom_bv_samexoutact(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_samexoutact(G, t2))
}
real rowvector change_saom_bv_samexoutact(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("samexoutact"))
real rowvector stat_saom_bv_diffxoutact(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_diffxoutact(G, t2))
}
real rowvector change_saom_bv_diffxoutact(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("diffxoutact"))
real rowvector stat_saom_bv_samexreciact(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_samexreciact(G, t2))
}
real rowvector change_saom_bv_samexreciact(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("samexreciact"))
real rowvector stat_saom_bv_diffxreciact(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_diffxreciact(G, t2))
}
real rowvector change_saom_bv_diffxreciact(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("diffxreciact"))
real rowvector stat_saom_bv_homxoutact(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_homxoutact(G, t2))
}
real rowvector change_saom_bv_homxoutact(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("homxoutact"))
real rowvector stat_saom_bv_altxoutact(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_altxoutact(G, t2))
}
real rowvector change_saom_bv_altxoutact(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("altxoutact"))
real rowvector stat_saom_bv_inpopx(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_inpopx(G, t2))
}
real rowvector change_saom_bv_inpopx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("inpopx"))
real rowvector stat_saom_bv_outpopx(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_outpopx(G, t2))
}
real rowvector change_saom_bv_outpopx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("outpopx"))
real rowvector stat_saom_bv_inactx(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_inactx(G, t2))
}
real rowvector change_saom_bv_inactx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("inactx"))
real rowvector stat_saom_bv_outactx(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_outactx(G, t2))
}
real rowvector change_saom_bv_outactx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("outactx"))
real rowvector stat_saom_bv_samexinpop(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_samexinpop(G, t2))
}
real rowvector change_saom_bv_samexinpop(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("samexinpop"))
real rowvector stat_saom_bv_diffxinpop(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_diffxinpop(G, t2))
}
real rowvector change_saom_bv_diffxinpop(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("diffxinpop"))
real rowvector stat_saom_bv_egoplusaltsqx(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_egoplusaltsqx(G, t2))
}
real rowvector change_saom_bv_egoplusaltsqx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("egoplusaltsqx"))
real rowvector stat_saom_bv_diffsqx(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_diffsqx(G, t2))
}
real rowvector change_saom_bv_diffsqx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("diffsqx"))
real rowvector stat_saom_bv_egodiffx(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_egodiffx(G, t2))
}
real rowvector change_saom_bv_egodiffx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("egodiffx"))
real rowvector stat_saom_bv_althigheregox(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_althigheregox(G, t2))
}
real rowvector change_saom_bv_althigheregox(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("althigheregox"))
real rowvector stat_saom_bv_unequalx(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_unequalx(G, t2))
}
real rowvector change_saom_bv_unequalx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("unequalx"))
real rowvector stat_saom_bv_egolthresholdx(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_egolthresholdx(G, t2))
}
real rowvector change_saom_bv_egolthresholdx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("egolthresholdx"))
real rowvector stat_saom_bv_egorthresholdx(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_egorthresholdx(G, t2))
}
real rowvector change_saom_bv_egorthresholdx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("egorthresholdx"))
real rowvector stat_saom_bv_altlthresholdx(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_altlthresholdx(G, t2))
}
real rowvector change_saom_bv_altlthresholdx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("altlthresholdx"))
real rowvector stat_saom_bv_altrthresholdx(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_altrthresholdx(G, t2))
}
real rowvector change_saom_bv_altrthresholdx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("altrthresholdx"))
real rowvector stat_saom_bv_degabsdiffx(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_degabsdiffx(G, t2))
}
real rowvector change_saom_bv_degabsdiffx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("degabsdiffx"))
real rowvector stat_saom_bv_degposdiffx(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_degposdiffx(G, t2))
}
real rowvector change_saom_bv_degposdiffx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("degposdiffx"))
real rowvector stat_saom_bv_degnegdiffx(class SaomGraph scalar G, class SaomTermData scalar td) {
	class SaomTermData scalar t2
	t2 = SaomTermData()		// a class assignment is a reference: build a fresh object
	t2.attr = td.attr :- td.center
	t2.decay = td.decay
	t2.levels = J(0, 1, 0)
	return(stat_saom_degnegdiffx(G, t2))
}
real rowvector change_saom_bv_degnegdiffx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) return(change_saom_bv("degnegdiffx"))
/* protocol 46: the generic bridge for NATIVE-ONLY network terms. The observed statistic is evaluated by the plugin (command NETSTAT, the same
   saom_stat_term() the simulation uses), so a new native term needs no Mata twin. A term "nat_<effect>" (static or tvcov covariate) or "natb_<effect>"
   (the dependent behavior as covariate: td.attr = raw behavior, td.center = its overall mean) carries td.levels = (term code \ dynamic flag), td.attr
   the covariate (td.attrpd per period for a changing covariate) and td.decay = p1 (similarity mean, the parameter c, ...). */
real scalar SaomNativeNetStat(class SaomGraph scalar G, real scalar code, real scalar p1, real colvector a, | real matrix Wd, real scalar scale) {
	external pointer(class SaomGraph scalar) rowvector __saom_sg
	external real scalar __saom_curpd
	class SaomGraph scalar G0
	real matrix E, E0
	real scalar ne0
	real rowvector nb
	real scalar i, m, ne, n, junk
	string scalar origframe
	n = G.n
	E = J(0, 2, 0)
	for (i=1; i<=n; i++) {
		nb = G.neighbors_out(i)
		for (m=1; m<=cols(nb); m++) E = E \ (i, nb[m])
	}
	ne = rows(E)
	// protocol 61: the primary-setting effects also need the START network of the period (the arcs go in the last two columns)
	E0 = J(0, 2, 0)
	if (((code >= 296 & code <= 304) | (code >= 700 & code < 720) | (code >= 7000 & code < 7012)) & findexternal("__saom_sg") != NULL) {
		if (__saom_curpd >= 1 & __saom_curpd <= cols(__saom_sg)) {
			G0 = *__saom_sg[__saom_curpd]
			for (i=1; i<=n; i++) {
				nb = G0.neighbors_out(i)
				for (m=1; m<=cols(nb); m++) E0 = E0 \ (i, nb[m])
			}
		}
	}
	ne0 = rows(E0)
	origframe = st_framecurrent()
	stata("capture frame drop __saom_netstat")
	stata("frame create __saom_netstat")
	st_framecurrent("__saom_netstat")
	st_addobs(max((ne, ne0, n, (args() >= 5 ? rows(Wd) : 0), 1)))
	junk = st_addvar("double", ("ev1", "ev2", "aa"))
	if (args() >= 5) if (rows(Wd) == n | rows(Wd) == 2*n) for (i=1; i<=n; i++) junk = st_addvar("double", "dd" + strofreal(i))
	if (ne0 > 0) {
		junk = st_addvar("double", ("s1", "s2"))
		st_store((1::ne0), ("s1", "s2"), E0)
	}
	if (ne > 0) st_store((1::ne), ("ev1", "ev2"), E)
	st_store((1::n), "aa", a)
	if (args() >= 5) if (rows(Wd) == n | rows(Wd) == 2*n) for (i=1; i<=n; i++) st_store((1::rows(Wd)), "dd" + strofreal(i), Wd[., i])
	stata("capture program saomnativesim, plugin using(" + char(34) + SaomNativePluginPath() + char(34) + ")")
	stata("plugin call saomnativesim ev1 ev2 aa " + (args() >= 5 ? ((rows(Wd) == n | rows(Wd) == 2*n) ? invtokens("dd" :+ strofreal(1..n)) : "") : "") + (ne0 > 0 ? " s1 s2" : "") + ", " + char(34) + "NETSTAT|" + strofreal(n) + " " + strofreal(ne) + " " + strofreal(code) + " " + strofreal(p1, "%25.17g") + " " + (args() >= 6 ? strofreal(scale, "%25.17g") : "1") + " " + strofreal(ne0) + char(34))
	st_framecurrent(origframe)
	stata("capture frame drop __saom_netstat")
	return(st_numscalar("__saom_netstat_val"))
}
real rowvector stat_saom_nat(class SaomGraph scalar G, class SaomTermData scalar td) {
	real colvector a, nact
	real matrix ties
	real scalar dyn
	dyn = (td.levels[2] != 0)
	if (rows(td.edgecovmat) == G.n | (rows(td.edgecovmat) == 2 * G.n & td.levels[1] == 259)) return(SaomNativeNetStat(G, td.levels[1], td.decay, J(G.n, 1, 0), td.edgecovmat))
	if (td.levels[2] == 2) {
		// a two-mode network, the behavior of the actors as the covariate of crossXOutAct / avGroupEgoX / totGroupEgoX: the events carry the behavior of the actor with
		// the same index within its mode (RSiena reads the covariate at the event's index); the mean over those is passed in the scale slot
		real colvector mp, am
		real scalar gm
		mp = td.levels[4..rows(td.levels)]
		a = td.attr :- td.center
		am = selectindex(mp :> 0.5)
		a[am] = a[mp[am]]
		gm = (rows(am) > 0 ? mean(a[am]) : 0)
		return(SaomNativeNetStat(G, td.levels[1] + 1000, td.decay, a, J(0, 0, 0), gm))
	}
	a = (dyn ? td.attr :- td.center : td.attr)
	if (dyn & rows(td.levels) >= 3) return(SaomNativeNetStat(G, td.levels[1] + 1000, td.decay, a, J(0, 0, 0), td.levels[3]))
	if (td.levels[1] == 281 & !dyn & SaomGroupsMode()) {
		// inStructEq in groups: (n - 2) * structmean uses the number of actors of the group of the tie (RSiena: the group is its own data object); a[3] = structmean of the period's group
		nact = SaomGroupsNact()
		ties = G.all_ties()
		if (rows(nact) > 0 & rows(ties) > 0) return(SaomNativeNetStat(G, td.levels[1], td.decay, a) :+ a[3] * sum(nact[ties[., 1]] :- G.n))
	}
	return(SaomNativeNetStat(G, td.levels[1] + (dyn ? 1000 : 0), td.decay, a))
}
real rowvector change_saom_nat(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td) {
	errprintf("{p 0 2 2}nwsaom: this network effect needs a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)); there is no Mata implementation of its simulation.{p_end}\n")
	exit(198)
	return(0)
}
/* registers a native-only covariate network effect. kind: "c" centred covariate, "r" raw values (categories), "s" similarity type (centred /
   range, p1 = the similarity mean). vlist: one variable, or the per-period variables of a tvcov covariate. */
void SaomRegNat(class SaomModel scalar M, string scalar eff, real scalar code, string scalar kind, string scalar label, string scalar vlist,
	real scalar n, real scalar nper, real scalar center, real scalar p1, | real colvector idx, real colvector idx2) {
	class SaomTermData scalar td
	string rowvector vv
	real matrix X
	real scalar m, rng
	td = SaomTermData()
	vv = tokens(vlist)
	td.levels = (code \ 0)
	td.decay = p1
	if (cols(vv) > 1) {
		if (args() >= 11) SaomCovTVAttr(td, vlist, n, nper, (kind == "r" ? 0 : center), m, idx)
		else SaomCovTVAttr(td, vlist, n, nper, (kind == "r" ? 0 : center), m)
		if (kind == "s") {
			// similarity effects of a changing covariate: the pooled range and the pooled similarity mean (as simcov of a tvcov)
			real colvector ix
			real matrix Xs
			real scalar rngs, ss, cn, p2, a2, b2
			ix = (args() >= 11 ? idx : (1::n))
			Xs = td.attrpd[ix, .]
			rngs = max(vec(Xs)) - min(vec(Xs))
			if (rngs <= 0) rngs = 1
			td.attrpd = td.attrpd :/ rngs
			Xs = td.attrpd[ix, .]
			ss = 0
			cn = 0
			for (p2=1; p2<=cols(Xs); p2++) for (a2=1; a2<=rows(Xs); a2++) for (b2=1; b2<=rows(Xs); b2++) {
				if (a2 == b2) continue
				ss = ss + 1 - abs(Xs[a2,p2] - Xs[b2,p2])
				cn++
			}
			td.decay = (max(vec(Xs)) == min(vec(Xs)) ? 0 : ss / cn)
			td.attr = td.attrpd[., 1]
		}
		if (args() >= 12) {
			if (eff == "crossxoutact") {
				// RSiena reads the actor covariate at the event's index within its mode (crossXOutAct)
				td.attrpd[idx2, .] = td.attrpd[idx[1..rows(idx2)], .]
			}
			else {
				// avGroupEgoX / totGroupEgoX: RSiena averages the covariate over the first m (= number of events) ACTORS and multiplies by m; every node carries that period mean
				real scalar pd2
				for (pd2=1; pd2<=cols(td.attrpd); pd2++) td.attrpd[., pd2] = J(n, 1, mean(td.attrpd[idx[1..rows(idx2)], pd2]))
				td.decay = rows(idx2)
			}
			td.attr = td.attrpd[., 1]
		}
		td.levels = (code \ 0)
	}
	else {
		X = st_data(1::n, vv[1])
		if (args() >= 11) {
			// a two-mode network: the covariate lives on the nodes idx (one mode) only, the other nodes get 0
			real colvector Xf
			Xf = X
			X = Xf[idx]
			if (any(X :>= .)) {
				errprintf("nwsaom: " + eff + "(): " + vv[1] + " has missing values (not supported).\n")
				exit(198)
			}
			m = mean(X)
			td.attr = J(n, 1, 0)
			if (kind == "r") td.attr[idx] = X
			else if (kind == "s") {
				rng = max(X) - min(X)
				if (rng <= 0) rng = 1
				td.decay = SaomSimMean(X)
				td.attr[idx] = (X :- m) :/ rng
			}
			else td.attr[idx] = (center ? X :- m : X)
			if (args() >= 12) td.attr[idx2] = td.attr[idx[1..rows(idx2)]]
		}
		else {
		if (any(X :>= .)) {
			errprintf("nwsaom: " + eff + "(): " + vv[1] + " has missing values (not supported).\n")
			exit(198)
		}
		m = mean(X)
		if (kind == "r") td.attr = X
		else if (kind == "s") {
			rng = max(X) - min(X)
			if (rng <= 0) rng = 1
			td.decay = SaomSimMean(X)
			td.attr = (X :- m) :/ rng
		}
		else td.attr = (center ? X :- m : X)
		}
	}
	M.addterm("nat_" + eff, 1, &stat_saom_nat(), &change_saom_nat(), td, ("nat_" + eff + "_" + label))
}
/* the period matrices stem1 .. stemP (Stata matrices) side by side, missing cells and the diagonal 0; center: subtract the mean of ALL the periods' non-missing
   off-diagonal cells from the non-missing off-diagonal cells (RSiena centres a varDyadCovar by its overall mean); m returns that mean */
real matrix SaomDycTVPrep(string scalar stem, real scalar P, real scalar n, real scalar center, real scalar m) {
	real matrix W, X, ok
	real scalar pd, i, tot, cnt
	W = J(n, 0, 0)
	tot = 0
	cnt = 0
	for (pd=1; pd<=P; pd++) {
		X = st_matrix(stem + strofreal(pd))
		if (rows(X) != n | cols(X) != n) {
			errprintf("nwsaom: the matrix " + stem + strofreal(pd) + " must be " + strofreal(n) + " x " + strofreal(n) + "\n")
			exit(198)
		}
		ok = (X :< .)
		for (i=1; i<=n; i++) ok[i,i] = 0
		tot = tot + sum(select(vec(X), vec(ok)))
		cnt = cnt + sum(ok)
		X = editmissing(X, 0)
		for (i=1; i<=n; i++) X[i,i] = 0
		W = (W, X :* ok)
	}
	m = (cnt > 0 ? tot / cnt : 0)
	return(W)
}
/* registers a changing dyadic covariate effect: kind "dyadcov", "dyadcovrecip" or a W effect code (3250 + v) */
void SaomRegDycTV(class SaomModel scalar M, string scalar kind, real scalar code, string scalar stem, real scalar n, real scalar P, real scalar center) {
	class SaomTermData scalar td
	real matrix W, X, ok
	real scalar m, pd, i
	td = SaomTermData()
	W = SaomDycTVPrep(stem, P, n, 0, m)
	if (center) {
		// centre the non-missing off-diagonal cells by the overall mean (a missing cell stays 0)
		for (pd=1; pd<=P; pd++) {
			X = st_matrix(stem + strofreal(pd))
			ok = (X :< .)
			for (i=1; i<=n; i++) ok[i,i] = 0
			W[., ((pd-1)*n+1)..(pd*n)] = (editmissing(W[., ((pd-1)*n+1)..(pd*n)], 0) :- m) :* ok
		}
	}
	td.edgecovpd = W
	td.edgecovmat = W[., 1..n]
	if (kind == "dyadcov") M.addterm("dyadcov", 1, &stat_saom_dyadcov(), &change_saom_dyadcov(), td, ("dyadcov_" + stem))
	else if (kind == "dyadcovrecip") M.addterm("dyadcovrecip", 1, &stat_saom_dyadcovrecip(), &change_saom_dyadcovrecip(), td, ("dyadcovrecip_" + stem))
	else {
		td.levels = (code \ 0)
		td.decay = 0
		M.addterm("nat_" + kind, 1, &stat_saom_nat(), &change_saom_nat(), td, ("nat_" + kind + "_" + stem))
	}
}

/* protocol 54: an own-network effect without a covariate (codes 260 + v); the term carries the average degree (over all waves) and the average reciprocal degree
   in its dummy attribute column */
void SaomRegDg(class SaomModel scalar M, string scalar eff, real scalar v, real scalar p1, real scalar n, real scalar avDeg, real scalar avRec, | real scalar sm) {
	class SaomTermData scalar td
	real rowvector sp
	sp = (1, 2, 0, 0, 1, 2, 0, 1, 1, 2, 0, 1)
	td = SaomTermData()
	td.levels = ((v >= 100 ? 6900 + v : 260 + v) \ 0)
	td.decay = (v >= 100 ? sp[v - 99] : p1)	// the setting-size effects: the parameter RSiena gives each (0 log, 2 square root, else the size)
	td.attr = J(n, 1, 0)
	td.attr[1] = avDeg
	td.attr[2] = avRec
	td.attr[3] = (args() >= 8 ? sm : 0)
	M.addterm("nat_" + eff, 1, &stat_saom_nat(), &change_saom_nat(), td, ("nat_" + eff))
}
/* protocol 59: two integer covariates (sameXV / sameXVInPop): attr = 64 * first + second (raw categories 0 .. 20), code 260 + v */
void SaomRegDc(class SaomModel scalar M, string scalar eff, real scalar v, string scalar var1, string scalar var2, real scalar n, real scalar p1) {
	class SaomTermData scalar td
	real colvector x1, x2
	x1 = st_data(1::n, var1)
	x2 = st_data(1::n, var2)
	if (any(x1 :>= .) | any(x2 :>= .) | any(x1 :< 0) | any(x2 :< 0) | any(x1 :> 20) | any(x2 :> 20)) {
		errprintf("nwsaom: " + eff + "(): " + var1 + " and " + var2 + " must be integer categories 0 .. 20 without missing values.\n")
		exit(198)
	}
	td = SaomTermData()
	td.levels = (260 + v \ 0)
	td.decay = p1
	td.attr = 64 :* round(x1) :+ round(x2)
	M.addterm("nat_" + eff, 1, &stat_saom_nat(), &change_saom_nat(), td, ("nat_" + eff + "_" + var1 + "_" + var2))
}
/* netx(samexv:var1:var2[:#]): returns the display name, "" when the token is another netx effect */
string scalar SaomRegDcAll(class SaomModel scalar M, string scalar opt, real scalar n) {
	string rowvector tk, parts
	string scalar nm, eff
	real scalar k, p1
	nm = ""
	tk = tokens(opt)
	for (k=1; k<=cols(tk); k++) {
		parts = tokens(tk[k], ":")
		parts = select(parts, parts :!= ":")
		if (!anyof(("samexv", "samexvinpop", "samexvinpop2"), parts[1])) continue
		if (cols(parts) < 3) {
			errprintf("netx(): " + tk[k] + " needs two variables: samexv:var1:var2[:#].\n")
			exit(198)
		}
		eff = parts[1]
		p1 = (cols(parts) >= 4 ? strtoreal(parts[4]) : 3)
		SaomRegDc(M, eff, (eff == "samexv" ? 33 : 34), parts[2], parts[3], n, p1)
		nm = nm + " " + eff + "(" + parts[2] + "," + parts[3] + ")"
	}
	return(nm)
}
/* protocol 49: a native-only network effect of a dyadic covariate: W is the raw n x n matrix (missing and the diagonal 0, never centred) */
void SaomRegNatDy(class SaomModel scalar M, string scalar eff, real scalar code, string scalar matname, real scalar n) {
	class SaomTermData scalar td
	real scalar m
	td = SaomTermData()
	td.levels = (code \ 0)
	td.decay = 0
	td.edgecovmat = SaomDyadPrep(st_matrix(matname), 0, m)
	M.addterm("nat_" + eff, 1, &stat_saom_nat(), &change_saom_nat(), td, ("nat_" + eff + "_" + matname))
}
/* protocol 130: dyadx() effects in a two-mode network and WXZX. mat1 = W (WXX: actors x actors; XWX XWX1 XWX2: events x events in a two-mode network), mat2 = Z (WXZX only, events x events
   in a two-mode network); the matrices are embedded in the n x n graph at the nodes ia (actors) / ie (events); a one-mode network has tm = 0 (all matrices n x n). WXZX (code 259) carries W and Z stacked. */
void SaomRegNatDy2(class SaomModel scalar M, string scalar eff, real scalar code, string scalar mat1, string scalar mat2, real scalar n, real scalar tm, | real colvector ia, real colvector ie) {
	class SaomTermData scalar td
	real matrix W, Z
	real scalar m
	if ((code == 259 | tm) & (!SaomNativeAvailable() | SaomNativePluginVersion() < 130)) {
		errprintf("nwsaom: dyadx(" + eff + ") needs the native plugin of a newer version; update it, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom).\n")
		exit(198)
	}
	td = SaomTermData()
	td.levels = (code \ 0)
	td.decay = 0
	W = SaomDyadPrep(st_matrix(mat1), 0, m)
	if (tm) {
		real matrix Wf
		Wf = J(n, n, 0)
		if (code == 259 | code == 254) Wf[ia, ia] = W
		else Wf[ie, ie] = W
		W = Wf
	}
	if (code == 259) {
		Z = SaomDyadPrep(st_matrix(mat2), 0, m)
		if (tm) {
			real matrix Zf
			Zf = J(n, n, 0)
			Zf[ie, ie] = Z
			Z = Zf
		}
		td.edgecovmat = W \ Z
		M.addterm("nat_" + eff, 1, &stat_saom_nat(), &change_saom_nat(), td, ("nat_" + eff + "_" + mat1 + "_" + mat2))
	}
	else {
		td.edgecovmat = W
		M.addterm("nat_" + eff, 1, &stat_saom_nat(), &change_saom_nat(), td, ("nat_" + eff + "_" + mat1))
	}
}
/* the dependent behavior (first one, raw start values behw1, overall mean bmean) as the covariate */
void SaomRegNatBeh(class SaomModel scalar M, string scalar eff, real scalar code, real colvector behw1, real scalar bmean, real scalar p1, | real scalar scale) {
	class SaomTermData scalar td
	td = SaomTermData()
	td.levels = (code \ 1)
	if (args() >= 7) td.levels = (code \ 1 \ scale)
	td.attr = behw1
	td.center = bmean
	td.decay = p1
	M.addterm("natb_" + eff, 1, &stat_saom_nat(), &change_saom_nat(), td, ("natb_" + eff))
}
/* a two-mode network: the dependent behavior of the actors (first behavior, start values behw1, overall mean bmean) as the covariate of RSiena's crossXOutAct (code 220),
   avGroupEgoX (243) or totGroupEgoX (244); map[v] = for an event node the actor node of the same index within its mode, else 0; p1 = the number of events */
void SaomRegNatBehTm(class SaomModel scalar M, string scalar eff, real scalar code, real colvector behw1, real scalar bmean, real scalar p1, real colvector map) {
	class SaomTermData scalar td
	td = SaomTermData()
	td.levels = (code \ 2 \ 0 \ map)
	td.attr = behw1
	td.center = bmean
	td.decay = p1
	M.addterm("natb_" + eff, 1, &stat_saom_nat(), &change_saom_nat(), td, ("natb_" + eff))
}
/* is this term instance a covariate effect with a missing-value mask? */
real scalar _saom_cov_masked(class SaomTermData scalar td, string scalar nm, real scalar n) {
	return((nm == "nodematch" | nm == "nodecov" | nm == "nodeicov" | nm == "nodeocov" | nm == "simcov" | nm == "absdiffx" | nm == "egoxaltx" | ///
		nm == "diffx" | nm == "higher" | nm == "egosqx" | nm == "altsqx" | nm == "samexrecip" | nm == "simrecipx") & n > 0 & rows(td.levels) == n)
}

/* SaomRegCov(): register a covariate effect. kind: nodematch/nodecov/nodeicov/
   nodeocov/simcov; vn: the variable; center: RSiena's coCovar centring (applies to
   nodecov/nodeicov/nodeocov only); m receives the variable's mean (SaomCovPrep()).
   A variable without missing values is registered exactly as before. */
/* time-varying covariates (RSiena varCovar): a term whose covariate differs by period carries the n x periods
   values in td.attrpd; SaomTVSync() sets td.attr to the values of period `pd' (the period's START wave) before that
   period's targets/simulation are evaluated in Mata. The plugin gets the per-period values by the batch frame. */
real scalar SaomModelHasTV(class SaomModel scalar M) {
	real scalar t
	pointer(class SaomTermData scalar) scalar pt
	for (t=1; t<=M.nterms; t++) {
		pt = M.td[t]
		if (rows(pt->attrpd) > 0) return(1)
		if (cols(pt->edgecovpd) > 0) return(1)
		if (rows(pt->levels) >= 2) if ((pt->levels[1] >= 296 & pt->levels[1] <= 304) | (pt->levels[1] >= 700 & pt->levels[1] < 720)) return(1)		// protocol 61: the primary-setting effects read the start network of the period
		if (rows(pt->levels) >= 2) if ((pt->levels[1] >= 296 & pt->levels[1] <= 304) | (pt->levels[1] >= 7000 & pt->levels[1] < 7012)) return(1)		// protocol 61: the primary-setting effects read the start network of the period
	}
	return(0)
}

void SaomTVSync(class SaomModel scalar M, real scalar pd) {
	external real scalar __saom_curpd
	real scalar t
	__saom_curpd = pd
	pointer(class SaomTermData scalar) scalar pt
	for (t=1; t<=M.nterms; t++) {
		pt = M.td[t]
		if (rows(pt->attrpd) > 0) pt->attr = pt->attrpd[., pd]
		if (cols(pt->edgecovpd) > 0) pt->edgecovmat = pt->edgecovpd[., ((pd-1)*rows(pt->edgecovpd)+1)..(pd*rows(pt->edgecovpd))]
	}
}

/* registers a time-varying covariate effect (nodematch, nodecov, nodeicov, nodeocov, simcov): `vlist' = one variable
   per period (the period's start wave); centred (nodecov/nodeicov/nodeocov) by the mean of ALL the values, as RSiena
   centres a varCovar; simX's range and similarity mean pool all periods. Missing values are refused. */
void SaomRegCovTV(class SaomModel scalar M, string scalar kind, string scalar vlist, real scalar n,
	real scalar nper, real scalar center, class SaomTermData scalar td, string rowvector coefname, real scalar m, | real colvector idx) {

	string rowvector vv
	real matrix X, Xc, Xi
	real colvector oth
	real scalar usecenter, pd, i, j, tot, cnt

	vv = tokens(vlist)
	if (cols(vv) < nper) {
		errprintf("nwsaom: the time-varying covariate " + vlist + " needs a variable for each of the " + strofreal(nper) + " periods.\n")
		exit(198)
	}
	X = st_data(1::n, vv[1..nper])
	if (args() >= 10) {
		Xi = X[idx, .]
		if (any(Xi :>= .)) {
			errprintf("nwsaom: the time-varying covariate " + vlist + " has missing values (not supported).\n")
			exit(198)
		}
		X = J(n, nper, mean(vec(Xi)))
		X[idx, .] = Xi
	}
	if (any(X :>= .)) {
		errprintf("nwsaom: the time-varying covariate " + vlist + " has missing values (not supported).\n")
		exit(198)
	}
	usecenter = (kind == "nodecov" | kind == "nodeicov" | kind == "nodeocov") ? center : 0
	m = mean(vec(X))
	Xc = (usecenter ? X :- m : X)
	if (args() >= 10) {
		oth = J(n, 1, 1)
		oth[idx] = J(rows(idx), 1, 0)
		Xc[selectindex(oth), .] = J(sum(oth), nper, 0)
	}
	td.attrpd = Xc
	td.attr = Xc[., 1]
	if (kind == "simcov") {
		td.decay = max(vec(X)) - min(vec(X))
		if (td.decay <= 0) td.decay = 1
		tot = 0
		cnt = 0
		for (pd=1; pd<=nper; pd++) {
			for (i=1; i<=n; i++) for (j=1; j<=n; j++) {
				if (i == j) continue
				tot = tot + 1 - abs(X[i,pd] - X[j,pd]) / td.decay
				cnt++
			}
		}
		td.center = tot / cnt
		if (max(vec(X)) == min(vec(X))) td.center = 0
	}
	if (kind == "nodematch") M.addterm("nodematch", 1, &sn_stat_nodematch(), &sn_change_nodematch(), td, coefname)
	else if (kind == "nodecov") M.addterm("nodecov", 1, &sn_stat_nodecov(), &sn_change_nodecov(), td, coefname)
	else if (kind == "nodeicov") M.addterm("nodeicov", 1, &sn_stat_nodeicov(), &sn_change_nodeicov(), td, coefname)
	else if (kind == "nodeocov") M.addterm("nodeocov", 1, &sn_stat_nodeocov(), &sn_change_nodeocov(), td, coefname)
	else M.addterm("simcov", 1, &stat_saom_simcov(), &change_saom_simcov(), td, coefname)
}

/* endow/creation split of a covariate effect (RSiena includeEffects(altX, type = "endow"/"creation")): the name of a split term
   is <kind>endow or <kind>creation, kind = nodematch/nodecov/nodeicov/nodeocov/simcov */
string scalar _saom_covsplit_base(string scalar nm) {
	string scalar b
	string rowvector kinds
	real scalar i

	kinds = ("nodematch", "nodecov", "nodeicov", "nodeocov", "simcov")
	for (i=1; i<=cols(kinds); i++) {
		if (nm == kinds[i] + "endow" | nm == kinds[i] + "creation") return(kinds[i])
	}
	return("")
}

/* registers the endowment and the creation term of a covariate effect (td1, td2: separate SaomTermData objects); missing values
   are not supported for the split effects */
void SaomRegCovSplit(class SaomModel scalar M, string scalar kind, string scalar vn, real scalar n, real scalar center,
	class SaomTermData scalar td1, class SaomTermData scalar td2, string rowvector coefname, real scalar m) {

	real colvector x
	real scalar usecenter

	x = st_data(1::n, vn)
	if (any(x :>= .)) {
		errprintf("nwsaom: the covariate " + vn + " has missing values; the endow/creation split of a covariate effect does not support them yet.\n")
		exit(198)
	}
	usecenter = (kind == "nodecov" | kind == "nodeicov" | kind == "nodeocov") ? center : 0
	td1.attr = SaomCovPrep(x, usecenter, m)
	if (kind == "simcov") {
		td1.decay = max(td1.attr) - min(td1.attr)
		td1.center = SaomSimMean(td1.attr)
	}
	td2.attr = td1.attr
	td2.decay = td1.decay
	td2.center = td1.center
	if (kind == "nodematch") {
		M.addterm("nodematchendow", 1, &sn_stat_nodematch(), &sn_change_nodematch(), td1, (coefname[1]))
		M.addterm("nodematchcreation", 1, &sn_stat_nodematch(), &sn_change_nodematch(), td2, (coefname[2]))
	}
	else if (kind == "nodecov") {
		M.addterm("nodecovendow", 1, &sn_stat_nodecov(), &sn_change_nodecov(), td1, (coefname[1]))
		M.addterm("nodecovcreation", 1, &sn_stat_nodecov(), &sn_change_nodecov(), td2, (coefname[2]))
	}
	else if (kind == "nodeicov") {
		M.addterm("nodeicovendow", 1, &sn_stat_nodeicov(), &sn_change_nodeicov(), td1, (coefname[1]))
		M.addterm("nodeicovcreation", 1, &sn_stat_nodeicov(), &sn_change_nodeicov(), td2, (coefname[2]))
	}
	else if (kind == "nodeocov") {
		M.addterm("nodeocovendow", 1, &sn_stat_nodeocov(), &sn_change_nodeocov(), td1, (coefname[1]))
		M.addterm("nodeocovcreation", 1, &sn_stat_nodeocov(), &sn_change_nodeocov(), td2, (coefname[2]))
	}
	else {
		M.addterm("simcovendow", 1, &stat_saom_simcov(), &change_saom_simcov(), td1, (coefname[1]))
		M.addterm("simcovcreation", 1, &stat_saom_simcov(), &change_saom_simcov(), td2, (coefname[2]))
	}
}

void SaomRegCov(class SaomModel scalar M, string scalar kind, string scalar vn, real scalar n,
	real scalar center, class SaomTermData scalar td, string rowvector coefname, real scalar m,
	| real colvector idx) {

	real colvector x, miss, xs, ys
	real scalar usecenter, masked

	usecenter = (kind == "nodecov" | kind == "nodeicov" | kind == "nodeocov") ? center : 0
	if (args() >= 9) if (rows(idx) > 0) {
		// two-mode: the covariate belongs to ONE node set (the actors or the events): its values at that set's
		// nodes (rows of the node dataset, nwcommands' node order) are centred within the set (as RSiena) and
		// placed at the set's nodes, 0 elsewhere
		xs = st_data(1::n, vn)[idx]
		if (any(xs :>= .)) {
			errprintf("nwsaom: the two-mode covariate " + vn + " has missing values (not supported for two-mode networks).\n")
			exit(198)
		}
		ys = SaomCovPrep(xs, usecenter, m)
		x = J(n, 1, 0)
		x[idx] = xs
		td.attr = J(n, 1, 0)
		td.attr[idx] = ys
		miss = J(n, 1, 0)
		masked = 0
		if (kind == "nodeicov") M.addterm("nodeicov", 1, &sn_stat_nodeicov(), &sn_change_nodeicov(), td, coefname)
		else if (kind == "nodeocov") M.addterm("nodeocov", 1, &sn_stat_nodeocov(), &sn_change_nodeocov(), td, coefname)
		else {
			errprintf("nwsaom: the covariate effect " + kind + " is not available for two-mode networks (only nodeocov() = egoX on the actors and nodeicov() = altX on the events).\n")
			exit(198)
		}
		return
	}
	x = st_data(1::n, vn)
	miss = (x :>= .)
	td.attr = SaomCovPrep(x, usecenter, m)
	masked = any(miss) & (kind == "nodematch" | kind == "simcov" | !center)
	if (kind == "simcov") {
		td.decay = max(td.attr) - min(td.attr)
		td.center = (masked ? SaomSimMeanObs(x, miss) : SaomSimMean(td.attr))
	}
	if (masked) td.levels = miss
	if (kind == "nodematch") {
		if (masked) M.addterm("nodematch", 1, &stat_saom_nodematch_m(), &sn_change_nodematch(), td, coefname)
		else M.addterm("nodematch", 1, &sn_stat_nodematch(), &sn_change_nodematch(), td, coefname)
	}
	else if (kind == "nodecov") {
		if (masked) M.addterm("nodecov", 1, &stat_saom_nodecov_m(), &sn_change_nodecov(), td, coefname)
		else M.addterm("nodecov", 1, &sn_stat_nodecov(), &sn_change_nodecov(), td, coefname)
	}
	else if (kind == "nodeicov") {
		if (masked) M.addterm("nodeicov", 1, &stat_saom_nodeicov_m(), &sn_change_nodeicov(), td, coefname)
		else M.addterm("nodeicov", 1, &sn_stat_nodeicov(), &sn_change_nodeicov(), td, coefname)
	}
	else if (kind == "nodeocov") {
		if (masked) M.addterm("nodeocov", 1, &stat_saom_nodeocov_m(), &sn_change_nodeocov(), td, coefname)
		else M.addterm("nodeocov", 1, &sn_stat_nodeocov(), &sn_change_nodeocov(), td, coefname)
	}
	else {
		if (masked) M.addterm("simcov", 1, &stat_saom_simcov_m(), &change_saom_simcov(), td, coefname)
		else M.addterm("simcov", 1, &stat_saom_simcov(), &change_saom_simcov(), td, coefname)
	}
}

/*
   behsim: similarity on the CO-EVOLVING behavior (RSiena's simX with the
   dependent behavior as interaction1, e.g. "drinking similarity" - the
   standard selection effect of a co-evolution model). Same tie-level
   quantity as simcov() above, but (1) the values are the behavior's
   CURRENT simulated values, which change during a simulated period, and
   (2) centered by the behavior's own similarity mean, exactly as RSiena
   centers simX:

       s_i(x) = sum_j x_ij * (1 - |z_i - z_j|/range - simMean)

   range = observed behavior range (max-min over all waves), simMean =
   saom_similarity_mean() (the same constant avsim uses). Checked against
   RSiena 1.6.6's own target statistic on s50 (end-of-period network,
   START-of-period behavior - see SaomCoevStatNet() below), which it
   reproduces to machine precision.

   td.attr holds the behavior values the term reads. The co-evolution
   simulators keep it in step with the simulated behavior
   (SaomBehSimSync()/SaomBehSimSetValue()); the estimators set it to the
   period's STARTING behavior before computing a statistic.
   td.decay = range, td.center = simMean.
*/
real rowvector stat_saom_behsim(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot

	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) {
		if (rows(td.levels) == rows(td.attr)) if (td.levels[ties[k,1]] | td.levels[ties[k,2]]) continue
		tot = tot + 1 - abs(td.attr[ties[k,1]] - td.attr[ties[k,2]]) / td.decay - td.center
	}
	return(tot)
}
real rowvector change_saom_behsim(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar delta

	delta = 1 - abs(td.attr[i] - td.attr[j]) / td.decay - td.center
	return(G.has_edge(i,j) ? -delta : delta)
}

/* SaomBehSimSync(): point every behsim term of M at the behavior values
   `vals' (the whole vector). SaomBehSimSetValue(): update actor i only,
   after a behavior ministep changed its value. Both are no-ops for a model
   without behsim. M.td is an untyped pointer rowvector, so the field is
   reached through a typed intermediate pointer (see the crprod note in
   SaomEstimateRMCoevNetNet()). */
/* the network terms that read the co-evolving behavior (behsim and RSiena's egoX / altX / egoPlusAltX of the dependent behavior) */
real scalar _saom_isdynname(string scalar nm) {
	return(nm == "behsim" | nm == "behegox" | nm == "behaltx" | nm == "behegoplusalt" | substr(nm, 1, 3) == "bv_" | substr(nm, 1, 5) == "natb_")
}
void SaomBehSimSync(class SaomModel scalar M, real colvector vals){
	real scalar t
	pointer(class SaomTermData scalar) scalar ptd

	for (t=1; t<=M.nterms; t++) {
		if (!_saom_isdynname(M.names[t])) continue
		ptd = M.td[t]
		if ((*ptd).dynb > 1 & (*ptd).dynb < .) continue
		(*ptd).attr = vals
	}
}
/* several behaviors: the network terms with behavior 2, 3, ... as the covariate read the values of that behavior at wave w */
void SaomBehSimSyncMB(class SaomModel scalar M, pointer(real colvector) matrix Bw, real scalar w){
	real scalar t
	pointer(class SaomTermData scalar) scalar ptd

	for (t=1; t<=M.nterms; t++) {
		if (!_saom_isdynname(M.names[t])) continue
		ptd = M.td[t]
		if ((*ptd).dynb > 1 & (*ptd).dynb < .) (*ptd).attr = *Bw[(*ptd).dynb, w]
	}
}
real scalar SaomHasDynB(class SaomModel scalar M){
	real scalar t
	pointer(class SaomTermData scalar) scalar ptd
	for (t=1; t<=M.nterms; t++) {
		if (!_saom_isdynname(M.names[t])) continue
		ptd = M.td[t]
		if ((*ptd).dynb > 1 & (*ptd).dynb < .) return(1)
	}
	return(0)
}
/* protocol 157: the slot selector of a network term with behavior 2, 3, ... as the covariate (0: none; see dynb_decode() in native/saom_sim.c) */
real scalar _saom_dynsel(class SaomModel scalar M, real scalar t){
	pointer(class SaomTermData scalar) scalar ptd
	real scalar b, kind
	string scalar nm
	nm = M.names[t]
	if (!_saom_isdynname(nm)) return(0)
	ptd = M.td[t]
	b = (*ptd).dynb
	if (b >= . | b <= 1) return(0)
	if (nm == "behsim") kind = 1
	else if (nm == "behegox" | nm == "behaltx" | nm == "behegoplusalt") kind = 0
	else if (anyof(("natb_simdist2", "natb_simegodist2", "natb_simegoindist2", "natb_simrecipx", "natb_simxtranstrip"), nm)) kind = 3
	else kind = 2
	return(4 * (b - 2) + kind + 1)
}
void SaomBehSimSetValue(class SaomModel scalar M, real scalar i, real scalar v){
	real scalar t
	real colvector a
	pointer(class SaomTermData scalar) scalar ptd

	for (t=1; t<=M.nterms; t++) {
		if (!_saom_isdynname(M.names[t])) continue
		ptd = M.td[t]
		if ((*ptd).dynb > 1 & (*ptd).dynb < .) continue
		a = (*ptd).attr		// (*ptd).attr[i] = v is not a valid lvalue in Mata
		a[i] = v
		(*ptd).attr = a
	}
}
/* the dependent behavior as covariate of a network effect: RSiena skips, in the statistic, a tie whose covariate value is MISSING at the start of the period
   (CovariateDependentNetworkEffect::missing(), tieStatistic()); the ministep contributions use the imputed value. __nwsaom_bsm (n x P) holds those flags. */
void SaomBehStartMissSet(real scalar pd, real colvector col) {
	pointer(real matrix) scalar p
	p = findexternal("__nwsaom_bsm")
	if (pd == 1 | p == NULL) {
		rmexternal("__nwsaom_bsm")
		p = crexternal("__nwsaom_bsm")
		*p = col
	}
	else *p = (*p, col)
}
real matrix SaomBehStartMiss() {
	pointer(real matrix) scalar p
	p = findexternal("__nwsaom_bsm")
	if (p == NULL) return(J(0, 0, 0))
	return(*p)
}
void SaomBehStartMissSync(class SaomModel scalar M, real scalar pd) {
	real matrix b
	real scalar t
	pointer(class SaomTermData scalar) scalar ptd
	b = SaomBehStartMiss()
	if (cols(b) < pd) return
	for (t=1; t<=M.nterms; t++) {
		if (!(M.names[t] == "behsim" | M.names[t] == "behegox" | M.names[t] == "behaltx" | M.names[t] == "behegoplusalt")) continue
		ptd = M.td[t]
		(*ptd).levels = b[., pd]
	}
}
real scalar SaomHasBehSim(class SaomModel scalar M){
	real scalar t
	for (t=1; t<=M.nterms; t++) if (_saom_isdynname(M.names[t])) return(1)
	return(0)
}
/* RSiena egoX / altX / egoPlusAltX with the dependent behavior as the covariate: the value is the current behavior minus its overall mean (td.center) */
real rowvector stat_saom_behegox(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot
	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) {
		if (rows(td.levels) == rows(td.attr)) if (td.levels[ties[k,1]]) continue
		tot = tot + td.attr[ties[k,1]] - td.center
	}
	return(tot)
}
real rowvector change_saom_behegox(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar d
	d = td.attr[i] - td.center
	return(G.has_edge(i,j) ? -d : d)
}
real rowvector stat_saom_behaltx(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot
	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) {
		if (rows(td.levels) == rows(td.attr)) if (td.levels[ties[k,2]]) continue
		tot = tot + td.attr[ties[k,2]] - td.center
	}
	return(tot)
}
real rowvector change_saom_behaltx(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar d
	d = td.attr[j] - td.center
	return(G.has_edge(i,j) ? -d : d)
}
real rowvector stat_saom_behegoplusalt(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, tot
	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) {
		if (rows(td.levels) == rows(td.attr)) if (td.levels[ties[k,1]] | td.levels[ties[k,2]]) continue
		tot = tot + td.attr[ties[k,1]] + td.attr[ties[k,2]] - 2 * td.center
	}
	return(tot)
}
real rowvector change_saom_behegoplusalt(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar d
	d = td.attr[i] + td.attr[j] - 2 * td.center
	return(G.has_edge(i,j) ? -d : d)
}

/*
	GWESP (harmonisation unit 22, CORRECTED - see this codebase's own
	change history: the FIRST version of this term wrongly reused
	nwergm's own change_gwesp_otp() directly, on the assumption that a
	SAOM ministep's own change statistic always equals the full
	ERGM/MCMC-style "how does the global statistic change when this
	dyad toggles" delta - true for outdegree/reciprocity/nodematch
	(units 1-2) and, it turns out, transtrip/cycle3 (units 4-5, whose
	own single-term formulas happen to have zero cross-tie spillover),
	but NOT true here. Caught only by reading real RSiena's own
	GenericNetworkEffect.cpp (the actual C++ wrapper class RSiena uses
	for `gwespFF`), not assumed: `GenericNetworkEffect::
	calculateContribution(alter)` is EXACTLY
	`this->lpEffectFunction->value(alter)' - i.e. JUST the GwespFunction
	kernel's own lookup for the (ego,alter) dyad's OWN CURRENT
	shared-partner count, no delta computation, no neighbor-adjustment
	loops at all. `nwergm`'s own change_gwesp_otp() (own-dyad term PLUS
	TWO neighbor loops, na/nb, computing how the toggle ripples onto
	OTHER already-existing ties' own shared-partner counts) is the
	CORRECT formula for what an ERGM MCMC toggle does to the GLOBAL
	sum - but real RSiena's own actor-level ministep evaluation function
	for this specific effect is a genuinely SIMPLER approximation that
	ignores that ripple entirely (a real, documented characteristic of
	RSiena's own "Generic" effect framework for nonlinear
	geometrically-weighted terms, not a bug in nwergm - each package's
	own construction is internally consistent, they are just genuinely
	DIFFERENT mathematical objects for this specific effect).
	sn_stat_gwesp()/sn_stat_gwesp_otp() (unw_ergm.do, reused UNCHANGED for the
	GLOBAL/observed statistic - RSiena's own `tieStatistic()` DOES match
	that formula exactly, confirmed separately and unaffected by this
	correction) are still reused directly; only the MINISTEP/change
	formula below is SAOM-specific, reusing just the sn_gw_kernel() helper
	(also unaffected - the kernel itself was always correct), not the
	full change_gwesp_otp() function.
*/
real rowvector change_saom_gwesp(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar delta

	delta = sn_gw_kernel(G.shared_partners_otp(i,j), td.decay)
	return(G.has_edge(i,j) ? -delta : delta)
}

/*
	transTies (harmonisation unit 23). Applying the lesson unit 22's own
	correction just established (read the ACTUAL ministep-contribution
	class, not just a statistic/kernel helper) FROM THE START: real
	RSiena's own `TransitiveTiesEffect.cpp' (verified directly,
	`stocnet/rsiena' on GitHub - not a "Generic"-wrapped effect like
	`gwespFF', its OWN dedicated `NetworkEffect'-derived class) has:

	    calculateContribution(alter=j) = CriticalInStarTable(j)
	        + (TwoPathTable(j) > 0 ? 1 : 0)

	"Suppose we introduce the tie from ego i to alter j, which causes
	another tie (i,h) to become transitive... <(i,h),(j,h)> is one of
	the critical in-stars between i and j" (RSiena's own comment,
	verbatim) - i.e. CriticalInStar(j) = #{h : (i,h) is an EXISTING tie,
	currently NOT transitive (OTP(i,h)==0), that WOULD become
	transitive if i->j were added (requires j->h)}. Mapped onto
	nwergm's own change_transitiveties() (unw_ergm.do) structure
	directly:
	  - RSiena's own "TwoPathTable(j)>0 ? 1 : 0" term = nwergm's own
	    "own dyad" term (`shared_partners_otp(i,j)>=1', sign-flipped for
	    deletion) - OTP(i,j) is itself invariant to toggling arc i->j
	    (j can never serve as its own intermediate), so this correctly
	    represents the NEW/removed term's own value either way.
	  - RSiena's own "CriticalInStarTable(j)" = EXACTLY nwergm's own
	    "nb" loop (neighbors_out(j) with i->b already existing: does
	    OTP(i,b) cross the >=1 threshold due to the NEW two-path
	    i->j->b?) - both count EXISTING ties (i,b)/(i,h) becoming newly
	    transitive due to THIS SAME mechanism.
	  - nwergm's own "na" loop (neighbors_in(i) with a->j existing: does
	    OTP(a,j) cross the threshold?) is about OTHER ACTORS' ties
	    (a,j), NOT i's own - RSiena's own comment restricts ENTIRELY to
	    "(i,h)" ties, never mentioning any "(a,j)" case. This is the
	    SAME "myopic actor" restriction transtrip/cycle3 (units 4-5)
	    already correctly apply (an actor's own ministep utility never
	    accounts for how its action affects OTHER actors' own
	    statistics) - the loop nwergm's own GENERIC ERGM change function
	    needs (since an MCMC toggle's effect on the GLOBAL sum
	    legitimately includes every actor's own ties) but a SAOM
	    ministep must not.

	UNLIKE gwesp() (harmonisation unit 22): this effect has its OWN
	dedicated RSiena class, not a "Generic effect" wrapper - its own
	ministep formula genuinely IS the exact ego-restricted gradient of
	s_i(x) = sum over i's own existing ties h of indicator(OTP(i,h)>=1)
	(own dyad + ripple onto i's OWN other ties, no approximation - see
	this term's own certification, which uses the standard ego-level
	brute-force methodology successfully, unlike gwesp()'s own).
*/
real rowvector change_saom_transties(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar delta, chg, b, m, oldb
	real rowvector nb

	delta = G.has_edge(i,j) ? -1 : 1
	chg = delta * (G.shared_partners_otp(i,j) >= 1)

	nb = G.neighbors_out(j)
	for (m=1; m<=cols(nb); m++) {
		b = nb[m]
		if (b==i) continue
		if (!G.has_edge(i,b)) continue
		oldb = G.shared_partners_otp(i,b)
		chg = chg + ((oldb+delta>=1) - (oldb>=1))
	}
	return(chg)
}

/*
   Structural balance (harmonisation unit 25 - RSiena's "balance"),
   verified against the real source FIRST (`stocnet/rsiena`,
   `src/model/effects/BalanceEffect.cpp` + the R-side `calcBalmean()`
   in `R/sienaDataCreate.r`) per this whole initiative's own established
   discipline - not derived from the SIENA manual's formula alone.

   Manual formula: s_i(x) = sum_j x_ij * sum_{h!=i,j} (b0 - |x_ih-x_jh|),
   where b0 ("balanceMean") is a DATA-DERIVED constant (NOT a free
   parameter, NOT user-supplied) - the empirical mean of |x_ih-x_jh|
   over every valid distinct actor triple (i,j,h) in the observed data,
   pooled by SUMMING numerators/denominators separately THEN dividing
   ONCE at the end (confirmed from `calcBalmean()`'s own `for (k in
   1:(dims[3]-1))` loop - pooled across every PERIOD-BASE wave, i.e.
   every observation except the very last, matching this codebase's own
   established summation-pooling convention for theta/Jacobian (units
   17-18) and GOF auxiliary statistics (`join=TRUE`, unit 21)). This
   package has no missing-tie support (v1 scope), so `saom_balance_mean()`
   below omits `calcBalmean()`'s own missing-data bookkeeping entirely -
   every actor h has exactly n-1 valid rows.

   RSiena's own `BalanceEffect::calculateContribution(alter)` is its OWN
   dedicated `NetworkEffect`-derived class (like `TransitiveTiesEffect`,
   unit 23 - NOT a "Generic effect" wrapper like `gwespFF`, unit 22), so
   it computes a real, state-independent-of-(i,alter) delta, algebraically
   engineered (via explicit `inTieExists()`/`outTieExists()` corrections)
   to represent "the value of s_i if tie (i,alter) were set to 1"
   regardless of whether that tie currently exists - exactly this
   codebase's own `has_edge(i,j) ? -val : val` convention, just with the
   sign correction folded INTO the algebra rather than applied
   externally (cross-checked against the simplest possible RSiena effect,
   `DensityEffect::calculateContribution()`, which always returns the
   constant 1 regardless of create/remove direction - confirming RSiena's
   own framework, not the individual effect class, normally applies the
   sign; `BalanceEffect` instead self-corrects via the same
   `outDegree(ego)-1` trick used below, which is mathematically
   equivalent).

   Re-deriving `calculateContribution()`'s own "A-B" decomposition in
   this codebase's own primitives (`degree_out()`, `has_edge()`,
   `shared_partners_osp()`=RSiena's own "InStarTable" - confirmed via
   `NetworkCache.cpp`'s own header comment, "the number of in-stars
   between i and j equals ... traverse (i,h) followed by an incoming tie
   of h", i.e. #{h: i->h AND alter->h}, EXACTLY `shared_partners_osp()`'s
   own #{k: i->k, j->k} definition already certified for transtrip/
   cycle3/transties above; `shared_partners_otp()`=RSiena's own
   "TwoPathTable"):

       val = (n-2)*b0 - degree_out(alter)
             + 2*shared_partners_osp(i,alter) + 2*shared_partners_otp(i,alter)
             + (has_edge(alter,i) ? 1 : 0)
             - 2*(degree_out(i) - (has_edge(i,alter) ? 1 : 0))

   with the actual ministep delta = `has_edge(i,alter) ? -val : val'.
   `stat_saom_balance()`'s own per-tie term is a SEPARATE (but
   algebraically consistent) re-derivation of `tieStatistic()`, verified
   by directly transcribing its merge-iterator logic into a closed form:
   for an EXISTING tie (i,j), `tieStatistic()` = (n-2)*b0 - D(i,j), where
   D(i,j) = |{h!=i,j : x_ih != x_jh}| = (degree_out(i)-1) +
   (degree_out(j) - (has_edge(j,i)?1:0)) - 2*shared_partners_osp(i,j) (a
   symmetric-difference-of-out-neighborhoods count, algebraically
   |Oi|+|Oj|-2|Oi∩Oj| with Oi/Oj excluding i,j themselves - the merge-walk
   in `tieStatistic()` correctly excludes h=i,j via its own "flagged
   invalid actor" mechanism, confirmed by direct inspection of the C++).

   Certified via the STANDARD ego-level brute-force methodology (like
   transTies, unit 23, NOT gwesp()'s own weaker standard, unit 22) -
   `BalanceEffect` is a dedicated class, so its formula is expected to be
   the exact gradient of `s_i(x) = sum over i's own existing ties j of
   [(n-2)*b0 - D(i,j)]` - confirmed to actually pass, not merely assumed
   (`cscripts/test_nwsaom_mata.do`'s own unit 25 certify test).
*/
real scalar saom_balance_mean(pointer(class SaomGraph scalar) rowvector Gbases, | pointer(real matrix) rowvector masks){
	class SaomGraph scalar G
	real scalar k, K, n, h, indeg, tempra, temprb, m, ones, hasmask
	real matrix X, Mk
	real colvector ok

	tempra = 0
	temprb = 0
	K = cols(Gbases)
	hasmask = (args() >= 2) ? (cols(masks) > 0) : 0
	for (k=1; k<=K; k++) {
		G = *Gbases[k]
		n = G.n
		if (hasmask) {
			// RSiena's calcBalmean() with missing data: per column h only the observed off-diagonal entries count
			X = G.to_dense()
			Mk = *masks[k]
			for (h=1; h<=n; h++) {
				ok = (Mk[., h] :== 0)
				ok[h] = 0
				m = sum(ok)
				ones = sum(X[., h] :* ok)
				tempra = tempra + 2*ones*(m - ones)
				temprb = temprb + m*(m-1)
			}
			continue
		}
		for (h=1; h<=n; h++) {
			indeg = G.degree_in(h)
			tempra = tempra + 2*indeg*((n-1)-indeg)
		}
		temprb = temprb + n*(n-1)*(n-2)
	}
	return(tempra/temprb)
}

real rowvector stat_saom_balance(class SaomGraph scalar G, class SaomTermData scalar td){
	real matrix ties
	real scalar k, i, j, n, b0, D, tot
	real colvector nact

	n = G.n
	nact = SaomGroupsNact()
	b0 = td.decay
	ties = G.all_ties()
	tot = 0
	for (k=1; k<=rows(ties); k++) {
		i = ties[k,1]
		j = ties[k,2]
		D = (G.degree_out(i)-1) + (G.degree_out(j) - (G.has_edge(j,i)?1:0)) - 2*G.shared_partners_osp(i,j)
		tot = tot + (((rows(nact) > 0 ? nact[i] : n)-2)*b0 - D)
	}
	return(tot)
}

/* ===================================================================
   SaomCheckThetaBound: harmonisation unit 29 - real RSiena's own
   thetaBound safeguard, verified directly from source
   (`R/phase2.r`'s own per-ITERATION check, executed immediately after
   EVERY Robbins-Monro update step - `if (max(abs(z$theta[!z$fixed])) >
   z$thetaBound) { ... stop("thetaBound should be set higher.") }` in
   batch/non-interactive mode; `R/initializeFRAN.r`'s own
   `if(is.null(z$thetaBound)) z$thetaBound <- 50` gives the default
   this port reuses exactly).

   A real, disclosed gap this codebase had until now: NO estimator here
   previously had ANY such check, for ANY effect (confirmed by direct
   grep - zero prior matches for "thetaBound" anywhere in this file).
   Surfaced by harmonisation unit 28's own confirmed finding: a genuine
   identification failure (a saturation ridge in a co-evolution
   behavior effect's own joint parameter space, root-caused via a
   direct response-surface sweep, not assumed - see
   the development notes' own unit-28 entry for the full account) could
   previously run theta to +-100 or more before eventually crashing
   downstream with an opaque Mata conformability/missing-value error
   eventually. This does NOT fix any underlying identification problem
   - neither does real RSiena's own identical check - it only turns a
   silent, confusing runaway into an explicit, immediately diagnosable
   stop the moment it happens, exactly matching real RSiena's own
   behavior (`stop()` in batch mode) rather than continuing until some
   LATER, unrelated-looking failure. Called at the SAME point in EVERY
   phase-2 Robbins-Monro loop this file has (SaomEstimateRM()/
   SaomEstimateRMMulti()/SaomEstimateRMCoev()/SaomEstimateRMCoevMulti()) -
   immediately after `theta`'s own per-iteration update, before the
   next iteration's own simulation call, matching RSiena's own exact
   placement.

   Deliberately self-contained (errprintf()/exit() directly, NOT a call
   to unw_core.do's own error_handle()) - unw_core.do is not always
   sourced alongside unw_saom.do (e.g. cscripts/test_nwsaom_mata.do's
   own header only does "do unw_ergm.do" then "do unw_saom.do", never
   "do unw_core.do" - confirmed the hard way: an earlier version of
   this function called error_handle() directly and broke that whole
   test suite with "error_handle() not found", a real regression caught
   by running it, not assumed safe).
   =================================================================== */
void SaomCheckThetaBound(real rowvector theta, real scalar thetaBound) {
	if (cols(theta) == 0) return
	if (max(abs(theta)) > thetaBound) {
		errprintf("{p 0 2 2}SAOM estimation diverged during phase 2: a coefficient's own magnitude exceeded thetaBound (" + strofreal(thetaBound) + ") after a Robbins-Monro update step - matching real RSiena's own safeguard (R/phase2.r), which halts under the identical condition rather than let an update run away. This usually signals a genuine identification problem for this specific model/data combination (a real, diagnosed example: a co-evolution behavior effect's own joint parameter direction turning out to be an unidentified saturation ridge), not a software defect. Try a narrower effect specification, a larger/different dataset, or different starting values (theta0()/theta0beh()).{p_end}\n")
		exit(498)
	}
}

/* ===================================================================
   SaomCheckCovarianceFinite: a second, related safeguard found while
   writing the book's own real endowment/creation example on real
   Glasgow data (harmonisation unit 28/29's own weak-identification
   diagnosis) - `thetaBound' catches theta itself running away during
   phase 2, but a genuinely weakly-identified model can ALSO leave
   theta comfortably under thetaBound while phase 3's own SEPARATE
   Jacobian (Dhat3, no diagonalize blend - see this file's own phase-3
   header comments) is too close to singular to invert reliably,
   producing missing values in `fit.V' that previously reached the
   user only as Stata's own opaque "estimates post: matrix has missing
   values" - a real, confirmed gap (not a hypothetical), found on real
   data, not a toy case. Same self-contained errprintf()/exit()
   convention as SaomCheckThetaBound() (no error_handle() dependency -
   see that function's own header comment for why), called right after
   `fit.V' is computed in every estimator.
   =================================================================== */
/* SaomCondTimeCheck(): under conditional estimation a simulated period
   that does not reach the observed distance within a million ministeps
   is abandoned and returns a missing time (native/saom_sim.c and the
   Mata simulators), as RSiena stops with "Unlikely to terminate this
   epoch: more than 1000000 steps" (EpochSimulation::runEpoch()). Before
   2026-10-01 such a period ran on indefinitely. */
/* SaomSetEngine(): which simulator a fit used, for e(engine) ("native"
   or "mata") and the note nwsaom prints when it is Mata (2026-10-01; a
   model the plugin covers must never fall back silently). */
/* SaomSlowWarn(): one warning line, before the long computation, when a fit runs on the Mata fallback (the plugin file is
   missing for the platform, the global NWSAOM_NONATIVE is set, the plugin is older than the model needs, or the model is outside
   the plugin's capacity). The Mata simulator is orders of magnitude slower, so the slowness must not be silent (nwergm does the
   same). Printed once per fit (SaomSetEngine() is called once per fit; the commands reset the engine to "" first) and, like every
   output, suppressed by quietly. */
void SaomSlowWarn(string scalar reason) {
	string scalar why
	if (strtoreal(st_global("NWSAOM_NONATIVE")) == 1) why = "the global NWSAOM_NONATIVE is set"
	else if (reason == "no native plugin for this platform") why = "the plugin file " + SaomNativePluginFilename() + " was not found; reinstall the package with {bf:net install nwsaom, replace}"
	else if (strpos(reason, "too old") > 0) why = "the installed plugin is older than this model needs; update it with {bf:net install nwsaom, replace}"
	else why = "the model is outside the capacity of the plugin: " + reason
	displayas("txt")
	printf("{p 0 2 2}(Warning: the compiled plugin is not used for this fit (%s); the Mata fallback is much slower, possibly hours. See {help nwsaom_remarks##engine:Check which engine ran}. If the plugin of your platform does not work, compile it on this computer: {cmd:nwinstall, buildplugin(nwsaom)}.){p_end}\n", why)
}

void SaomSetEngine(real scalar native, string scalar reason) {
	external string scalar __nwsaom_engine, __nwsaom_engine_why
	if (!native & __nwsaom_engine != "mata") SaomSlowWarn(reason)
	__nwsaom_engine = (native ? "native" : "mata")
	__nwsaom_engine_why = (native ? "" : reason)
}

void SaomCondTimeCheck(real matrix T) {
	if (hasmissing(T)) {
		errprintf("{p 0 2 2}SAOM simulation: a simulated period did not reach the observed distance within 1000000 ministeps (RSiena: Unlikely to terminate this epoch: more than 1000000 steps). The estimates probably diverged (e.g. a phase-1 derivative estimated from too few simulations, k0()); try the default k0(), other starting values (theta0()), or a narrower model.{p_end}\n")
		exit(498)
	}
}

/* SaomDerivativeRule(): RSiena's rule for the phase-3 derivative matrix (CalculateDerivative3() in R/phase3.r): a parameter with a
   NEGATIVE diagonal element gets a zero row and column and 1 on the diagonal. This happens when changing the parameter hardly changes
   its statistic, so that simulation noise or rounding decides the sign. Its standard error is then the standard deviation of the
   simulated statistic and says nothing about precision, which is why a note names the parameter. __nwsaom_parnames (set by
   nwsaom.ado) holds the names of the effects in the order of the parameters. */
void SaomDerivativeRule(real matrix D) {
	pointer(string rowvector) scalar pn
	string scalar nm
	real scalar k

	pn = findexternal("__nwsaom_parnames")
	for (k=1; k<=rows(D); k++) {
		if (!(D[k,k] < 0)) continue
		D[k,.] = J(1, cols(D), 0)
		D[.,k] = J(rows(D), 1, 0)
		D[k,k] = 1
		nm = "number " + strofreal(k)
		if (pn != NULL) if (k <= cols(*pn)) nm = (*pn)[k]
		printf("{txt}{p 0 6 2}note: parameter %s had a negative diagonal element in the phase-3 derivative matrix; as RSiena, nwsaom replaced it by 1 and its cross terms by 0. This usually means that changing the parameter hardly changes its statistic, so the data may not identify it. {bf:Its standard error does not measure the precision of the estimate.}{p_end}\n", nm)
	}
}

void SaomCheckCovarianceFinite(real matrix V) {
	if (hasmissing(V)) {
		errprintf("{p 0 2 2}SAOM estimation's own phase-3 covariance matrix (e(V)) contains missing values - the phase-3 Jacobian was too close to singular to invert reliably. This is a further symptom of the SAME kind of weak identification thetaBound exists to catch - theta itself stayed within thetaBound's own limit, but the separate phase-3 covariance computation still broke down, which usually signals a genuine identification problem for this specific model/data combination, not a software defect. Try a narrower effect specification, a larger/different dataset, or different starting values (theta0()/theta0beh()).{p_end}\n")
		exit(505)
	}
}

real rowvector change_saom_balance(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	real scalar n, b0, val
	real colvector nact

	n = G.n
	nact = SaomGroupsNact()
	if (rows(nact) > 0) n = nact[i]
	b0 = td.decay
	val = (n-2)*b0 - G.degree_out(j) ///
		+ 2*G.shared_partners_osp(i,j) + 2*G.shared_partners_otp(i,j) ///
		+ (G.has_edge(j,i) ? 1 : 0) ///
		- 2*(G.degree_out(i) - (G.has_edge(i,j) ? 1 : 0))
	return(G.has_edge(i,j) ? -val : val)
}

/* ===================================================================
   Interaction effects (RSiena's includeInteraction()): a two-way
   product term between two ALREADY-REGISTERED "dyadic" (tie-summed)
   network effects. Direct port of RSiena's real NetworkInteractionEffect
   (confirmed from RSiena/src/model/effects/NetworkInteractionEffect.cpp,
   cached at /private/tmp/rsiena_src/RSiena/): calculateContribution() =
   product of the two components' own calculateContribution();
   tieStatistic() = product of the two components' own tieStatistic() -
   a GENUINELY DIFFERENT formula for any component with ministep
   neighbor-spillover (transties/outoutass/ininass/outinass/inoutass/
   cycle4/balance - confirmed from RSiena's own real
   NetworkEffect::egoStatistic()/tieStatistic() vs
   calculateContribution() split, RSiena/src/model/effects/
   NetworkEffect.cpp), identical to it for every other (spillover-free)
   effect. The native/saom_sim.c port (TERMCODE_INTERACT2) mirrors this
   Mata implementation exactly - see that termcode's own #define comment
   and its saom_tie_stat()/saom_eval_change() header comments for the
   parallel account.

   Wire-protocol note: unw_ergm.do's own SaomModel::addterm()/
   SaomModel::full_change()/full_statistic() dispatch every term through
   a UNIFORM (G,[i,j,]td) signature with no access to the surrounding
   model M - so an interaction term cannot reach its own two component
   effects' chgfn/statfn pointers or td objects through that generic
   path (and unw_ergm.do is READ ONLY for this initiative - see this
   file's own header comment). Instead, EVERYTHING an interaction needs
   is packed into its OWN td at registration time (nwsaom.ado), reusing
   three existing SaomTermData fields no SAOM main-effect term needs for
   anything else: td.sptype holds "nameA|nameB" (both component names,
   split on "|"); td.levels holds (decayA \ decayB) (2x1 - only
   gwesp/simcov/balance ever read a decay); td.attr holds (attrA \ attrB)
   stacked into ONE 2*n x 1 colvector (rows 1..n = component A's own
   attribute array, or a harmless all-zero placeholder if component A
   doesn't use one; rows n+1..2n = component B's) - n is always
   G.n, so unpacking needs no extra bookkeeping. This is a
   self-contained, purely-additive convention entirely on nwsaom's own
   side, touching no unw_ergm.do field's existing meaning for any other
   term.
   =================================================================== */

/* _saom_tiestat: tieStatistic(ego,alter) for a SINGLE component
   effect, named `nm' - a literal copy of that effect's own tie-loop
   summand in its stat_saom_X()/stat_X() function above (not
   re-derived), i.e. exactly what that function sums over G.all_ties()
   already. Restricted to the "dyadic" termcode subset that has a
   well-defined tieStatistic() at all - nwsaom.ado's own interact()
   eligibility check rejects every node-level/"ego effect" name
   (indegpopularity, outactivity, outpopularity, inactivity, isolatenet,
   outiso, antiiniso, antiiniso2, inplus3) before an interaction naming
   one of them can ever reach here. */
/* plugin term code of RSiena's functions of the outdegree (0 = not one of them) */
real scalar _saom_degfun_code(string scalar nm) {
	if (nm == "outtrunc") return(54)
	if (nm == "outmore") return(55)
	if (nm == "outthreshold") return(56)
	if (nm == "outinv") return(57)
	if (nm == "outsqinv") return(58)
	if (nm == "recipop") return(59)
	if (nm == "recipopsqrt") return(60)
	if (nm == "reciact") return(61)
	if (nm == "reciactsqrt") return(62)
	if (nm == "gwdspff") return(63)
	if (nm == "gwdspfb") return(64)
	if (nm == "between") return(65)
	if (nm == "gwespfb") return(66)
	if (nm == "gwespbf") return(67)
	if (nm == "gwespbb") return(68)
	if (nm == "gwesprr") return(69)
	if (nm == "nbrdist2") return(70)
	if (nm == "nbrdist2twice") return(71)
	if (nm == "cycle4sqrt") return(72)
	return(0)
}

/* plugin term code of a degree effect's endowment/creation term (0 = not one of them) */
real scalar _saom_degsplit_code(string scalar nm) {
	string scalar base
	real scalar l

	l = strlen(nm)
	base = ""
	if (l > 5) if (substr(nm, l - 4, .) == "endow") base = substr(nm, 1, l - 5)
	if (l > 8) if (substr(nm, l - 7, .) == "creation") base = substr(nm, 1, l - 8)
	if (base == "indegpopularity") return(7)
	if (base == "outactivity") return(8)
	if (base == "outpopularity") return(9)
	if (base == "inactivity") return(10)
	if (base == "inpop") return(44)
	if (base == "outpoplin") return(45)
	if (base == "inactlin") return(46)
	if (base == "outactsqrt") return(47)
	return(0)
}

real scalar _saom_tiestat(class SaomGraph scalar G, string scalar nm,
	real colvector a, real scalar decay, real scalar ego, real scalar alter, | real scalar center){

	real scalar nterm, b0, D

	if (nm == "outdegree") return(1)
	// RSiena's tieStatistic() of the degree effects (2026-10-01):
	// inPopSqrt, outPopSqrt, outAct (outdegree of ego), inActSqrt (ego)
	if (nm == "indegpopularity") return(sqrt(G.din[alter]))
	if (nm == "inpop") return(G.din[alter])
	if (nm == "outpoplin") return(G.dout[alter])
	if (nm == "inactlin") return(G.din[ego])
	if (nm == "outactsqrt") return(sqrt(G.dout[ego]))
	if (nm == "outpopularity") return(sqrt(G.dout[alter]))
	if (nm == "outactivity") return(G.dout[ego])
	if (nm == "inactivity") return(sqrt(G.din[ego]))
	if (nm == "isolatepop") return(G.dout[alter] == 0 & G.din[alter] == 1)
	if (nm == "reciprocity") return(G.has_edge(alter, ego) ? 1 : 0)
	if (nm == "nodematch") return(a[ego] == a[alter] ? 1 : 0)
	if (nm == "nodecov") return(a[ego] + a[alter])
	if (nm == "nodeicov") return(a[alter])
	if (nm == "nodeocov") return(a[ego])
	// RSiena's tieStatistic(): transTrip the two-paths ego -> h -> alter,
	// cycle3 a third of the two-paths alter -> h -> ego (2026-10-01;
	// before, in-shared partners and all of the two-paths: only their sum
	// over all ties was right, which mattered only for the interactions
	// RSiena does not allow)
	if (nm == "transtrip") return(G.shared_partners_otp(ego, alter))
	if (nm == "transmedtrip") return(G.shared_partners_isp(ego, alter))
	if (nm == "cycle3") return(G.shared_partners_otp(alter, ego) / 3)
	if (nm == "simcov") return(1 - abs(a[ego] - a[alter]) / decay - (args() >= 7 ? center : 0))
	if (nm == "transrectrip") return(G.has_edge(alter, ego) ? G.shared_partners_otp(ego, alter) : 0)
	if (nm == "outoutass") return(G.degree_out(ego) * G.degree_out(alter))
	if (nm == "ininass") return(G.degree_in(ego) * G.degree_in(alter))
	if (nm == "outinass") return(G.degree_out(ego) * G.degree_in(alter))
	if (nm == "inoutass") return(G.degree_in(ego) * G.degree_out(alter))
	if (nm == "cycle4") return(0.25 * _saom_cycle4_threepaths(G, ego, alter))
	if (nm == "gwesp") return(sn_gw_kernel(G.shared_partners_otp(ego, alter), decay))
	if (nm == "transties") return(G.shared_partners_otp(ego, alter) >= 1 ? 1 : 0)
	if (nm == "balance") {
		nterm = G.n - 2
		b0 = decay
		D = (G.degree_out(ego) - 1) + (G.degree_out(alter) - (G.has_edge(alter, ego) ? 1 : 0)) - 2 * G.shared_partners_osp(ego, alter)
		return(nterm * b0 - D)
	}
	return(0)		// node-level/"ego effect" name - rejected upstream, never reached in practice
}

/* _saom_tiechange: calculateContribution(alter), the ministep CHANGE
   contribution for a single component effect `nm' - a literal copy of
   that effect's own change_saom_X()/change_X() Mata function above (not
   re-derived), including the neighbor-spillover loops those seven
   termcodes (transties/outoutass/ininass/outinass/inoutass/cycle4/
   balance) genuinely have and _saom_tiestat() above deliberately does
   NOT (see this section's own header comment for why these are two
   different functions, per RSiena's own real source). */
real scalar _saom_tiechange(class SaomGraph scalar G, string scalar nm,
	real colvector a, real scalar decay, real scalar i, real scalar j, | real scalar center){

	real scalar tied, delta, chg, egodeg, alterdeg, ldegree, neighborsum, oldb, b0, n, val, k, h
	real rowvector nb

	tied = G.has_edge(i, j)

	if (nm == "outdegree") return(tied ? -1 : 1)
	// the degree effects' changes (as their change_saom_X())
	if (nm == "indegpopularity") return(tied ? -sqrt(G.din[j]) : sqrt(G.din[j] + 1))
	if (nm == "outpopularity") return(tied ? -sqrt(G.dout[j]) : sqrt(G.dout[j]))
	if (nm == "outactivity") return(tied ? -(2 * G.dout[i] - 1) : (2 * G.dout[i] + 1))
	if (nm == "inactivity") return(tied ? -sqrt(G.din[i]) : sqrt(G.din[i]))
	if (nm == "outiso") return((tied ? (G.dout[i] - 1 == 0) : 0) - (G.dout[i] == 0))
	if (nm == "isolatenet") {
		if (G.din[i] != 0) return(0)
		return((tied ? (G.dout[i] - 1 == 0) : 0) - (G.dout[i] == 0))
	}
	if (nm == "isolatepop") {
		if (G.dout[j] > 0) return(0)
		if (tied) return(G.din[j] <= 1 ? -1 : 0)
		return(G.din[j] == 0 ? 1 : 0)
	}
	if (nm == "reciprocity") {
		if (!G.has_edge(j, i)) return(0)
		return(tied ? -1 : 1)
	}
	if (nm == "nodematch") {
		if (a[i] != a[j]) return(0)
		return(tied ? -1 : 1)
	}
	if (nm == "nodecov") {
		delta = a[i] + a[j]
		return(tied ? -delta : delta)
	}
	if (nm == "nodeicov") return(tied ? -a[j] : a[j])
	if (nm == "nodeocov") return(tied ? -a[i] : a[i])
	if (nm == "transtrip") {
		delta = G.shared_partners_otp(i, j) + G.shared_partners_osp(i, j)
		return(tied ? -delta : delta)
	}
	if (nm == "transmedtrip") {
		delta = G.shared_partners_isp(i, j)
		return(tied ? -delta : delta)
	}
	if (nm == "cycle3") {
		delta = G.shared_partners_otp(j, i)
		return(tied ? -delta : delta)
	}
	if (nm == "simcov") {
		delta = 1 - abs(a[i] - a[j]) / decay - (args() >= 7 ? center : 0)
		return(tied ? -delta : delta)
	}
	if (nm == "transrectrip") {
		delta = G.has_edge(j, i) ? G.shared_partners_otp(i, j) : 0
		nb = G.neighbors_out(i)
		for (k=1; k<=cols(nb); k++) {
			h = nb[k]
			if (h == j) continue
			if (G.has_edge(h, i) & G.has_edge(j, h)) delta++
		}
		return(tied ? -delta : delta)
	}
	if (nm == "outoutass") {
		ldegree = G.degree_out(i)
		alterdeg = G.degree_out(j)
		nb = G.neighbors_out(i)
		neighborsum = 0
		for (k=1; k<=cols(nb); k++) neighborsum = neighborsum + G.degree_out(nb[k])
		if (tied) return(-((neighborsum - alterdeg) + ldegree*alterdeg))
		return(neighborsum + (ldegree+1)*alterdeg)
	}
	if (nm == "ininass") {
		egodeg = G.degree_in(i)
		alterdeg = G.degree_in(j)
		delta = egodeg * (tied ? alterdeg : alterdeg + 1)
		return(tied ? -delta : delta)
	}
	if (nm == "outinass") {
		ldegree = G.degree_out(i)
		alterdeg = G.degree_in(j)
		nb = G.neighbors_out(i)
		neighborsum = 0
		for (k=1; k<=cols(nb); k++) neighborsum = neighborsum + G.degree_in(nb[k])
		if (tied) return(-((neighborsum - alterdeg) + ldegree*alterdeg))
		return(neighborsum + (ldegree+1)*(alterdeg+1))
	}
	if (nm == "inoutass") {
		egodeg = G.degree_in(i)
		alterdeg = G.degree_out(j)
		delta = egodeg * alterdeg
		return(tied ? -delta : delta)
	}
	if (nm == "cycle4") {			// UNSCALED (no *0.25) - matches change_saom_cycle4()/RSiena's own real FourCyclesEffect::calculateContribution() exactly (unlike this SAME effect's own tieStatistic(), which _saom_tiestat() above DOES scale by 0.25 - a real, previously-caught asymmetry, see native/saom_sim.c's own TERMCODE_CYCLE4 comment)
		delta = _saom_cycle4_threepaths(G, i, j)
		return(tied ? -delta : delta)
	}
	if (nm == "gwesp") {
		delta = sn_gw_kernel(G.shared_partners_otp(i, j), decay)
		return(tied ? -delta : delta)
	}
	if (nm == "transties") {
		delta = tied ? -1 : 1
		chg = delta * (G.shared_partners_otp(i, j) >= 1)
		nb = G.neighbors_out(j)
		for (k=1; k<=cols(nb); k++) {
			b0 = nb[k]
			if (b0 == i) continue
			if (!G.has_edge(i, b0)) continue
			oldb = G.shared_partners_otp(i, b0)
			chg = chg + ((oldb+delta>=1) - (oldb>=1))
		}
		return(chg)
	}
	if (nm == "balance") {
		n = G.n
		b0 = decay
		val = (n-2)*b0 - G.degree_out(j) ///
			+ 2*G.shared_partners_osp(i,j) + 2*G.shared_partners_otp(i,j) ///
			+ (G.has_edge(j,i) ? 1 : 0) ///
			- 2*(G.degree_out(i) - (tied ? 1 : 0))
		return(tied ? -val : val)
	}
	return(0)		// node-level/"ego effect" name - rejected upstream, never reached in practice
}

/* SaomBuildInteractTd(): nwsaom.ado's own registration-time helper -
   looks up the two (or three, "expansion" 2026-09-02 - see
   stat_saom_interact()'s own header comment) named component effects
   among M's ALREADY-ADDED terms (by name; every one must already be
   registered as its own main-effect term, giving a clear error
   otherwise rather than ever guessing) and packs tdout: td.sptype =
   "nameA|nameB" (two-way) or "nameA|nameB|nameC" (three-way, nameC
   passed as ""for two-way - the OMITTED case, distinct from an empty
   name being an error), td.levels = (decayA \ decayB [\ decayC]),
   td.attr = (attrA \ attrB [\ attrC]) stacked into 2*n or 3*n rows (a
   zero-filled placeholder for whichever component does not use an
   attribute array - every eligible name has rows(attr) EITHER 0
   (unused) or exactly n, so this check is unambiguous). `n' is the
   caller's own actor count (not re-derived from G, since this runs at
   REGISTRATION time, before any per-model G object need be in scope
   here). */
/* _SaomInteractComponent(): the term instance an interact() component
   names. A component is either an effect type (M.names: "nodematch",
   "transtrip", ...), which must then occur exactly once, or a
   coefficient name (M.coefnames: "samex_smoke1", "egox_alcohol1",
   ...), which names one instance when a covariate effect is given for
   several variables (2026-10-01). Returns the instance index; *type
   receives the instance's effect type. */
real scalar _SaomInteractComponent(class SaomModel scalar M, string scalar nm, string scalar type) {
	real scalar si, found, nfound, ci

	found = 0
	nfound = 0
	for (si=1; si<=M.nterms; si++) {
		if (M.names[si] == nm) {
			nfound++
			if (found == 0) found = si
		}
	}
	if (nfound > 1) {
		errprintf("nwsaom: interact() names the effect type '" + nm + "', which this model has for several variables; name one by its coefficient name as shown in e(b) (e.g. samex_smoke1#transtrip).\n")
		exit(error(198))
	}
	if (found == 0) {
		ci = 0
		for (si=1; si<=M.nterms; si++) {
			if (M.npar[si] == 1 & M.coefnames[ci + 1] == nm) found = si
			ci = ci + M.npar[si]
		}
	}
	if (found == 0) {
		errprintf("nwsaom: interact() names '" + nm + "' as a component effect, but it is not itself included in this model - add it as its own main effect first.\n")
		exit(error(198))
	}
	type = M.names[found]
	return(found)
}

real scalar _saom_center0(class SaomTermData scalar td) {
	return(td.center < . ? td.center : 0)
}

/* SaomSimMean(): RSiena's similarity mean of a covariate
   (rangeAndSimilarity() in sienaDataCreate.r): the mean of
   1 - |x_i - x_j| / range over all ordered pairs i != j; 0 for a
   constant covariate. simX/simcov() subtracts it from every tie's
   similarity. */
real scalar SaomSimMean(real colvector x) {
	real scalar n, r, i, tot

	n = rows(x)
	r = max(x) - min(x)
	if (r == 0 | n < 2) return(0)
	tot = 0
	for (i=1; i<=n; i++) tot = tot + sum(1 :- abs(x[i] :- x) :/ r) - 1
	return(tot / (n * (n - 1)))
}

void SaomBuildInteractTd(class SaomModel scalar M, real scalar n,
	string scalar nameA, string scalar nameB, string scalar nameC, class SaomTermData scalar tdout){

	real scalar subA, subB, subC, threeway
	string scalar tA, tB, tC
	class SaomTermData scalar tdA, tdB, tdC

	threeway = (nameC != "")
	tA = ""
	tB = ""
	tC = ""
	subA = _SaomInteractComponent(M, nameA, tA)
	subB = _SaomInteractComponent(M, nameB, tB)
	subC = (threeway ? _SaomInteractComponent(M, nameC, tC) : 0)
	tdA = *M.td[subA]
	tdB = *M.td[subB]
	if (_saom_cov_masked(tdA, tA, n) | _saom_cov_masked(tdB, tB, n)) {
		errprintf("{p 0 2 2}nwsaom: interact() does not support a covariate effect whose variable has missing values (its statistic skips the missing actors, which an interaction's per-tie product cannot represent).{p_end}\n")
		exit(error(198))
	}
	if (threeway) {
		tdC = *M.td[subC]
		if (_saom_cov_masked(tdC, tC, n)) {
			errprintf("{p 0 2 2}nwsaom: interact() does not support a covariate effect whose variable has missing values.{p_end}\n")
			exit(error(198))
		}
	}
	// td.sptype holds the component TYPES (stat/change dispatch on them);
	// td.levels the components' decays, followed by the component
	// instance indices (SaomNativeSetup() uses those, so that the right
	// instance is found when an effect type occurs several times)
	if (threeway) {
		tdC = *M.td[subC]
		tdout.sptype = tA + "|" + tB + "|" + tC
		tdout.levels = (tdA.decay \ tdB.decay \ tdC.decay \ subA \ subB \ subC \
			_saom_center0(tdA) \ _saom_center0(tdB) \ _saom_center0(tdC))
		tdout.attr = ((rows(tdA.attr) == n ? tdA.attr : J(n, 1, 0)) \
			(rows(tdB.attr) == n ? tdB.attr : J(n, 1, 0)) \
			(rows(tdC.attr) == n ? tdC.attr : J(n, 1, 0)))
	}
	else {
		tdout.sptype = tA + "|" + tB
		tdout.levels = (tdA.decay \ tdB.decay \ subA \ subB \ _saom_center0(tdA) \ _saom_center0(tdB))
		tdout.attr = ((rows(tdA.attr) == n ? tdA.attr : J(n, 1, 0)) \ (rows(tdB.attr) == n ? tdB.attr : J(n, 1, 0)))
	}
}

/* stat_saom_interact()/change_saom_interact(): the TERMCODE_INTERACT2
   registration pair (nwsaom.ado's own addterm() call), unpacking td's
   own "nameA|nameB" or "nameA|nameB|nameC" (td.sptype),
   (decayA \ decayB [\ decayC]) (td.levels), and stacked
   (attrA \ attrB [\ attrC]) (td.attr, 2*G.n or 3*G.n rows) - see this
   section's own header comment for why this packing exists. Three-way
   interactions ("expansion", 2026-09-02 - RSiena's own OPTIONAL third
   effect in includeInteraction(), confirmed directly from its real
   source: NetworkInteractionEffect::tieStatistic() simply multiplies
   in a third component's own tieStatistic() when present, no other
   change to the formula) are detected via cols(nms) == 5 (tokens()
   returns the "|" delimiters themselves as their own tokens - real
   names live at positions 1/3/5, not 1/2/3, confirmed directly). Mata
   only - native/saom_sim.c's own TERMCODE_INTERACT2 wire protocol only
   has room for two component slot references (attridx/p1); a genuine
   third slot needs new wire-protocol fields, a disclosed follow-on -
   see SaomNativeSetup()'s own eligible=0 gate for cols(nms)>3. */
/* the c-th component's centering constant (simcov's similarity mean),
   stored after the decays and instance indices in td.levels; 0 for
   interactions registered before 2026-10-01 */
real scalar _saom_ixcenter(class SaomTermData scalar td, real scalar c, real scalar threeway) {
	real scalar k
	k = (threeway ? 3 : 2)
	if (rows(td.levels) < 3*k) return(0)
	return(td.levels[2*k + c])
}

real rowvector stat_saom_interact(class SaomGraph scalar G, class SaomTermData scalar td){
	string rowvector nms, comp
	real scalar n, k, c, e, tot, nc, nego, ne, v, s_e
	real matrix A
	real rowvector nb

	// RSiena's NetworkInteractionEffect::egoStatistic(): when all
	// components but one are ego effects (egoX, density), the ego's
	// statistic is the product of the ego effects' values and the other
	// component's egoStatistic(); otherwise the sum over the ego's ties of
	// the product of the components' tie statistics (2026-10-01; before,
	// always the latter, which differs for outIso)
	nms = tokens(td.sptype, "|")
	nc = (cols(nms) + 1) / 2
	comp = J(1, nc, "")
	for (c=1; c<=nc; c++) comp[c] = nms[2*c - 1]
	n = G.n
	A = J(n, nc, 0)
	for (c=1; c<=nc; c++) A[., c] = td.attr[((c-1)*n+1)::(c*n)]
	nego = 0
	ne = 0
	for (c=1; c<=nc; c++) {
		if (_saom_isegoeffect(comp[c])) nego++
		else ne = c
	}
	tot = 0
	for (e=1; e<=n; e++) {
		if (nego == nc - 1) {
			s_e = 1
			for (c=1; c<=nc; c++) if (c != ne) s_e = s_e * _saom_tiestat(G, comp[c], A[., c], td.levels[c], e, e, _saom_ixcenter(td, c, nc == 3))
			if (comp[ne] == "outiso") v = (G.dout[e] == 0)
			else if (comp[ne] == "isolatenet") v = (G.dout[e] == 0 & G.din[e] == 0)
			else {
				v = 0
				nb = G.neighbors_out(e)
				for (k=1; k<=cols(nb); k++) v = v + _saom_tiestat(G, comp[ne], A[., ne], td.levels[ne], e, nb[k], _saom_ixcenter(td, ne, nc == 3))
			}
			tot = tot + s_e * v
		}
		else {
			nb = G.neighbors_out(e)
			for (k=1; k<=cols(nb); k++) {
				v = 1
				for (c=1; c<=nc; c++) v = v * _saom_tiestat(G, comp[c], A[., c], td.levels[c], e, nb[k], _saom_ixcenter(td, c, nc == 3))
				tot = tot + v
			}
		}
	}
	return(tot)
}

/* the effects whose C++ class is an ego effect in RSiena
   (Effect::egoEffect(): egoX and density) - these, not the R-level
   interactionType "ego" used by the rule in nwsaom.ado, select
   NetworkInteractionEffect::egoStatistic()'s special case. It matters
   only for outIso, which has an egoStatistic() but no tieStatistic() */
real scalar _saom_isegoeffect(string scalar nm) {
	return(nm == "nodeocov" | nm == "outdegree")
}
real rowvector change_saom_interact(class SaomGraph scalar G, real scalar i, real scalar j, class SaomTermData scalar td){
	string rowvector nms
	real scalar n, threeway
	real colvector aA, aB, aC
	real scalar cvA, cvB, cvC

	nms = tokens(td.sptype, "|")
	threeway = (cols(nms) == 5)
	n = G.n
	aA = td.attr[1::n]
	aB = td.attr[(n+1)::(2*n)]
	cvA = _saom_tiechange(G, nms[1], aA, td.levels[1], i, j, _saom_ixcenter(td, 1, threeway))
	cvB = _saom_tiechange(G, nms[3], aB, td.levels[2], i, j, _saom_ixcenter(td, 2, threeway))
	// RSiena (NetworkInteractionEffect::calculateContribution(), then
	// NetworkVariable::calculateTieFlipContributions()): the product of
	// the components' contributions for CREATING the tie, negated once
	// when the tie exists. The components' changes are signed (negative
	// for a withdrawal), so for two components their product must be
	// negated again (for three the signs already give -1). Before
	// 2026-10-01 a two-way interaction had the wrong sign on withdrawals.
	if (!threeway) return((G.has_edge(i, j) ? -1 : 1) * cvA * cvB)
	aC = td.attr[(2*n+1)::(3*n)]
	cvC = _saom_tiechange(G, nms[5], aC, td.levels[3], i, j, _saom_ixcenter(td, 3, threeway))
	return(cvA * cvB * cvC)
}

/* ===================================================================
   SaomCopyGraph: deep-copy an SaomGraph's edge structure onto a fresh
   graph of the same size/directedness - SaomEstimateRM needs a clean
   restart from the OBSERVED starting-wave network for every phase-2/
   phase-3 simulation run (runs are never chained), and SaomGraph has
   reference semantics (asarray-backed), so a plain `Gcopy = G` would
   alias the same underlying adjacency storage, not copy it.
   =================================================================== */
void SaomCopyGraph(class SaomGraph scalar Gsrc, class SaomGraph scalar Gdst) {
	real matrix ties
	real scalar k

	Gdst.init(Gsrc.n, Gsrc.directed)
	ties = Gsrc.all_ties()
	for (k=1; k<=rows(ties); k++) {
		Gdst.toggle(ties[k,1], ties[k,2])
	}
}

/* ===================================================================
   SaomCountDiffering: symmetric difference (Hamming distance) between
   two same-node-set directed graphs - the rate's statistic in
   SaomEstimateNet() (simulated end network vs the period's starting
   observation; the target is the observed distance between the two
   waves, RSiena's "distance"). Equals the sum of
   nwturnover's own "dissolved" and "formed" tie counts, computed
   directly here rather than via that command since only the scalar
   count is needed, not its full per-node/Jaccard reporting.
   =================================================================== */
real scalar SaomCountDiffering(class SaomGraph scalar G1, class SaomGraph scalar G2) {
	real matrix t1, t2
	real scalar k, cnt

	t1 = G1.all_ties()
	t2 = G2.all_ties()
	cnt = 0
	for (k=1; k<=rows(t1); k++) if (!G2.has_edge(t1[k,1], t1[k,2])) cnt++
	for (k=1; k<=rows(t2); k++) if (!G1.has_edge(t2[k,1], t2[k,2])) cnt++
	return(cnt)
}

/* ===================================================================
   SaomCovariateDifferingSum (harmonisation unit 172): the OBSERVED
   target for a covariate-dependent rate effect's own coefficient -
   verified directly from RSiena's real C++ source
   (StatisticCalculator.cpp's calculateNetworkRateStatistics(),
   "covariate" rateType branch): sum, over every tie in the wave-1/
   wave-2 SYMMETRIC DIFFERENCE network, of the covariate value at that
   tie's own tail ("iter.ego()" in RSiena's own directed-network
   iterator convention - the acting/initiating actor, i.e. this
   function's own `t1[k,1]'/`t2[k,1]', exactly mirroring
   SaomCountDiffering()'s own unweighted loop shape one level up but
   weighted by ratecovattr[tail] instead of counting 1 per differing
   dyad. SaomEstimateRM() calls this SAME function again on each
   simulated interval's own (Gobs_start, Gwork-after-simulating) pair for
   the simulated-side counterpart of this moment - NOT an accumulated
   per-toggle sum (a real, disclosed design correction: an earlier
   version of this unit accumulated ratecovattr[actor] over every
   ACCEPTED ministep during simulation, mirroring how nchanges/rate_hist
   already work for the plain rate parameter - direct testing found this
   diverges wildly from the net-difference quantity here whenever a
   simulated interval revisits/reverts the same dyad multiple times
   (observed directly: 179 accumulated vs. 23 net-difference on the same
   interval), which real RSiena's own StatisticCalculator.cpp settles
   unambiguously - it operates on `pDifference', the FINAL symmetric
   difference, never an accumulated running total. Fixed by calling this
   same function on the simulated graph too, mirroring exactly how
   `M.full_statistic(Gwork)' (a final-state snapshot, not an
   accumulator) already works for the eval parameters' own deviation).
   =================================================================== */
real rowvector SaomCovariateDifferingSum(class SaomGraph scalar G1, class SaomGraph scalar G2,
	real matrix ratecovattr, | real matrix missMask) {

	real matrix t1, t2
	real scalar k
	real rowvector s

	// one column per ratecov() variable, one entry per column
	t1 = G1.all_ties()
	t2 = G2.all_ties()
	s = J(1, cols(ratecovattr), 0)
	for (k=1; k<=rows(t1); k++) {
		if (args() >= 4) if (rows(missMask) > 0) if (missMask[t1[k,1], t1[k,2]] != 0) continue		// missing dyads do not count
		if (!G2.has_edge(t1[k,1], t1[k,2])) s = s + ratecovattr[t1[k,1],.]
	}
	for (k=1; k<=rows(t2); k++) {
		if (args() >= 4) if (rows(missMask) > 0) if (missMask[t2[k,1], t2[k,2]] != 0) continue
		if (!G1.has_edge(t2[k,1], t2[k,2])) s = s + ratecovattr[t2[k,1],.]
	}
	return(s)
}

/* ===================================================================
   Missing data (harmonisation unit 35, the development notes' own
   unit-35 entry has the full RSiena Section 5.3.2 source account).
   Two independent mechanisms, matching RSiena's own real design:

   (1) IMPUTATION (SaomImputeNetworkWave/SaomImputeBehaviorWave below) -
   fills in a determinate STARTING value for every missing dyad/actor
   BEFORE simulation begins, so ministeps have an ordinary, fully-
   determined graph/behavior to start from (composition change, by
   contrast, restricts WHO can act; missing data does not restrict
   ministep eligibility at all - every actor/dyad participates
   normally in simulation once imputed). Network: last-observation-
   carried-forward per dyad (RSiena's own convention), 0 if never
   observed. Behavior: previous observation, else next observation,
   else the observationwise (cross-sectional, same-wave) mode.

   (2) STATISTIC MASKING (SaomMaskedStatistic/SaomMaskedBehaviorStatistic
   below) - RSiena's manual: "the tie variable ... must provide valid
   data both at the beginning and at the end of a period for being
   counted in the respective statistics." A dyad/actor missing at
   EITHER endpoint wave of a period is excluded from BOTH the observed
   target statistic AND every simulated replicate's own final
   statistic for that period, so the moment condition (target minus
   simulated) is not biased by the exclusion. Network: excluded dyads
   are forced to 0 (matching sparse-network absence as the neutral
   default). Behavior: RSiena's own rule operates on CENTERED values
   ("the value is replaced by 0 ... equivalent to the overall mean") -
   reproduced here at the RAW-value level (excluded actors' values are
   set to Beh.overallMean before computing the statistic) rather than
   by rewriting each behavior effect's own formula to work in centered
   space, since "raw value = overallMean" is exactly "centered value =
   0" for ANY effect, uniformly, with zero changes to already-certified
   stat_saom_X()/change_saom_X() code.

   Both masking helpers build a fresh scratch copy (SaomCopyGraph() /
   a fresh SaomBehavior) and call the EXISTING, unmodified
   M.full_statistic()/Mbeh.full_statistic() on it - reusing every
   already-certified term's own statistic function rather than adding
   per-term masking logic, the same reuse strategy this file already
   uses throughout (e.g. SaomCopyGraph() + M.full_statistic() for
   every ordinary phase-2/3 simulated-statistic computation above).
   =================================================================== */
/* SaomCountDifferingMasked: the RATE parameter's own target statistic
   (SaomCountDiffering above), but excluding masked dyads from the
   count - matching RSiena's own "valid at both endpoint waves" rule
   applied to the rate's own target/simulated statistic, not just the
   eval-parameter one. */
real scalar SaomCountDifferingMasked(class SaomGraph scalar G1, class SaomGraph scalar G2,
	real matrix missMaskPeriod) {

	real matrix t1, t2
	real scalar k, cnt

	t1 = G1.all_ties()
	t2 = G2.all_ties()
	cnt = 0
	for (k=1; k<=rows(t1); k++) {
		if (missMaskPeriod[t1[k,1], t1[k,2]] != 0) continue
		if (!G2.has_edge(t1[k,1], t1[k,2])) cnt++
	}
	for (k=1; k<=rows(t2); k++) {
		if (missMaskPeriod[t2[k,1], t2[k,2]] != 0) continue
		if (!G1.has_edge(t2[k,1], t2[k,2])) cnt++
	}
	return(cnt)
}

/* SaomMaskToDyadList: converts an n x n 0/1 missingness mask into a
   sparse (i,j) dyad list - harmonisation unit 35's own NATIVE port
   needs this exactly ONCE per fit (the wire protocol's own sparse
   mv1/mv2 convention, native/saom_sim.c's "MISSING DATA" header
   section), NOT once per native call. A real, measured performance bug
   found via direct benchmark, not assumed safe: the FIRST version of
   this conversion lived INSIDE SaomSimulateIntervalNative() itself
   (recomputed on every one of the hundreds-to-thousands of native
   calls a single Robbins-Monro fit makes) and used matrix-growing
   concatenation (`missdyads = missdyads \ (i,j)`) - fine for a ONE-TIME
   cost, but O(n^2) reallocation repeated per call completely erased
   the native speed advantage (a direct benchmark found ZERO improvement
   over the pure-Mata fallback, contradicting this unit's own explicit
   purpose). Fixed by hoisting this conversion here, called once by each
   estimator right where `cfg = SaomNativeSetup(M)' is already decided
   once per fit (not per call) - the SAME `use_native'-gated, decide-
   once-never-in-a-loop discipline the development notes' own
   "Native backend" section already documents for every OTHER native
   dispatch decision in this file. */
real matrix SaomMaskToDyadList(real matrix missMask) {
	real matrix out
	real scalar n, i, j

	n = rows(missMask)
	out = J(0, 2, 0)
	for (i=1; i<=n; i++) {
		for (j=1; j<=n; j++) {
			if (i==j) continue
			if (missMask[i,j] != 0) out = out \ (i,j)
		}
	}
	return(out)
}

/* SaomBuildMaskedGraph: a scratch copy of G with every masked dyad
   forced to 0 - the shared primitive behind SaomMaskedStatistic()
   below AND SaomMaskedBehaviorStatistic() further down this file.
   Exposing this as its own function (rather than leaving the masking
   loop inlined only inside SaomMaskedStatistic(), as it originally
   was) was a real, needed fix found via a direct certification
   failure: a network-dependent behavior effect (avAlt) read the RAW,
   UNMASKED graph when SaomMaskedBehaviorStatistic() only masked its
   own VALUES, so a corrupted/masked dyad could still corrupt an
   unrelated (behavior-unmasked) actor's own avAlt reading via its
   alters' true (masked) ties - see SaomMaskedBehaviorStatistic()'s own
   header comment for the full account. */
class SaomGraph scalar SaomBuildMaskedGraph(class SaomGraph scalar G, real matrix missMaskPeriod) {
	class SaomGraph scalar Gm
	real scalar n, i, j

	n = G.n
	Gm = SaomGraph()
	SaomCopyGraph(G, Gm)
	for (i=1; i<=n; i++) {
		for (j=1; j<=n; j++) {
			if (i==j) continue
			if (missMaskPeriod[i,j] != 0 & Gm.has_edge(i,j)) Gm.toggle(i,j)
		}
	}
	return(Gm)
}

real rowvector SaomMaskedStatistic(class SaomGraph scalar G, class SaomModel scalar M,
	real matrix missMaskPeriod) {

	return(M.full_statistic(SaomBuildMaskedGraph(G, missMaskPeriod)))
}

/* SaomBuildLostTiesGraph()/SaomBuildGainedTiesGraph(): harmonisation unit
   167 (network-side endowment/creation) - the network-side analogue of
   SaomBuildMaskedGraph() above, built the same way (a scratch
   SaomCopyGraph() then selectively toggled), but for a different
   purpose: constructing the two DERIVED networks RSiena's own real
   `NetworkEffect.cpp' evaluates an endowment/creation term's own
   observed statistic on (`statistic(pSummationTieNetwork)', X=initial/
   Y=lost-ties-network for endowment, X=initial/Y=gained-ties-network for
   creation - see SaomNetworkPatchEndowCreation()'s own header comment
   for the full citation). "Lost ties" = tied in Gstart, untied in Gend
   (a withdrawal); "gained ties" = untied in Gstart, tied in Gend (a
   creation) - each dyad visited exactly once (no double-toggle risk),
   directed/undirected branching matching stat_hamming()'s own established
   dyad-enumeration convention in unw_ergm.do. */
class SaomGraph scalar SaomBuildLostTiesGraph(class SaomGraph scalar Gstart, class SaomGraph scalar Gend) {
	class SaomGraph scalar Gl
	real scalar n, i, j

	n = Gstart.n
	Gl = SaomGraph()
	SaomCopyGraph(Gstart, Gl)
	if (Gl.directed) {
		for (i=1; i<=n; i++) {
			for (j=1; j<=n; j++) {
				if (i==j) continue
				if (Gl.has_edge(i,j) & !(Gstart.has_edge(i,j) & !Gend.has_edge(i,j))) Gl.toggle(i,j)
			}
		}
	}
	else {
		for (i=1; i<=n-1; i++) {
			for (j=i+1; j<=n; j++) {
				if (Gl.has_edge(i,j) & !(Gstart.has_edge(i,j) & !Gend.has_edge(i,j))) Gl.toggle(i,j)
			}
		}
	}
	return(Gl)
}

class SaomGraph scalar SaomBuildGainedTiesGraph(class SaomGraph scalar Gstart, class SaomGraph scalar Gend) {
	class SaomGraph scalar Gg
	real scalar n, i, j

	n = Gend.n
	Gg = SaomGraph()
	SaomCopyGraph(Gend, Gg)
	if (Gg.directed) {
		for (i=1; i<=n; i++) {
			for (j=1; j<=n; j++) {
				if (i==j) continue
				if (Gg.has_edge(i,j) & !(Gend.has_edge(i,j) & !Gstart.has_edge(i,j))) Gg.toggle(i,j)
			}
		}
	}
	else {
		for (i=1; i<=n-1; i++) {
			for (j=i+1; j<=n; j++) {
				if (Gg.has_edge(i,j) & !(Gend.has_edge(i,j) & !Gstart.has_edge(i,j))) Gg.toggle(i,j)
			}
		}
	}
	return(Gg)
}

/* SaomNetworkPatchEndowCreation(): replaces the endowment/creation slots
   of an already-computed statistic vector `stat' (from the end network)
   by RSiena's endowment and creation statistics (NetworkEffect.cpp's
   endowmentStatistic()/creationStatistic()):
     endowment: minus the sum, over ties LOST between Gstart and Gend, of
                the effect's tie statistic in the STARTING network;
     creation:  the sum, over ties GAINED, of the tie statistic in the END
                network.
   Tie statistics: 1 for outdegree, x_ji for reciprocity. On s50 waves
   1-2 this gives RSiena's targets exactly (reciprocity endowment -35,
   creation 27; outdegree endowment -56 and creation 36 on the isoiso
   test data). A term with another name falls back to evaluating its
   statistic on the lost-/gained-ties network. (Before 2026-10-01 every
   term used that fallback: right for the outdegree count up to sign,
   but for reciprocity it counted dyads lost or gained in BOTH directions
   - 14 and 10 on s50 - a statistic that barely responds to the
   parameter; and the positive sign of the outdegree endowment count
   made its phase-1 derivative negative.) */
/* the endowment (1) / creation (2) role of every network term, from the term names
   ("...endow" / "...creation"); 0 = evaluation. Independent of the order the terms were registered in. */
real rowvector SaomFntypeFromNames(class SaomModel scalar M) {
	real rowvector f
	real scalar t, l
	string scalar nm

	f = J(1, M.nterms, 0)
	for (t=1; t<=M.nterms; t++) {
		nm = M.names[t]
		l = strlen(nm)
		if (l > 4) if (substr(nm, l - 4, .) == "endow") f[t] = 1
		if (l > 8) if (substr(nm, l - 7, .) == "creation") f[t] = 2
	}
	return(f)
}

/* does the model carry a balance endowment/creation term? (its tie statistic depends on the missing-data mask,
   which the native plugin knows from protocol 17 on) */
real scalar SaomHasBalanceSplit(class SaomModel scalar M, real rowvector fntype) {
	real scalar t

	for (t=1; t<=M.nterms; t++) if (fntype[t] != 0) if (strpos(M.names[t], "balance") == 1) return(1)
	return(0)
}

/* RSiena's BalanceEffect::tieStatistic() with missing data: sum over the actors h (not ego/alter, with no missing
   tie from ego or alter in either wave of the period) of (b0 - |x_ih - x_jh|) */
real scalar _saom_balance_tiestat_masked(class SaomGraph scalar G, real scalar b0, real scalar ego,
	real scalar alter, real matrix missMask) {
	real scalar h, nvalid, ndiff

	nvalid = 0
	ndiff = 0
	for (h=1; h<=G.n; h++) {
		if (h == ego | h == alter) continue
		if (missMask[ego,h] != 0 | missMask[alter,h] != 0) continue
		nvalid++
		if (G.has_edge(ego, h) != G.has_edge(alter, h)) ndiff++
	}
	return(nvalid * b0 - ndiff)
}

real rowvector SaomNetworkPatchEndowCreation(class SaomModel scalar M, real rowvector fntype,
	real rowvector stat, class SaomGraph scalar Gstart, class SaomGraph scalar Gend, | real matrix missMask) {
	real scalar usemask
	class SaomGraph scalar Gcm

	class SaomGraph scalar Glost, Ggained
	real rowvector out, part
	real matrix ties
	real scalar t, k, pos, built_lost, built_gained, recip, v
	string scalar nm, base
	class SaomTermData scalar td

	usemask = (args() >= 6) ? (rows(missMask) > 0) : 0
	Gcm = (usemask ? SaomBuildMaskedGraph(Gend, missMask) : Gend)
	out = stat
	built_lost = 0
	built_gained = 0
	pos = 1
	for (t=1; t<=M.nterms; t++) {
		if (fntype[t] == 0) {
			pos = pos + M.npar[t]
			continue
		}
		nm = M.names[t]
		if (strpos(nm, "outdegree") == 1 | strpos(nm, "reciprocity") == 1) {
			recip = (strpos(nm, "reciprocity") == 1)
			v = 0
			if (fntype[t] == 1) {
				ties = Gstart.all_ties()
				for (k=1; k<=rows(ties); k++) {
					if (Gend.has_edge(ties[k,1], ties[k,2])) continue
					v = v - (recip ? Gstart.has_edge(ties[k,2], ties[k,1]) : 1)
				}
			}
			else {
				ties = Gend.all_ties()
				for (k=1; k<=rows(ties); k++) {
					if (Gstart.has_edge(ties[k,1], ties[k,2])) continue
					if (usemask) if (missMask[ties[k,1], ties[k,2]] != 0) continue
					v = v + (recip ? Gend.has_edge(ties[k,2], ties[k,1]) : 1)
				}
			}
			out[pos] = v
		}
		else {
			// any other dyadic effect (transTies, ...): RSiena's endowmentStatistic() /
			// creationStatistic() = minus the sum over LOST ties (plus the sum over GAINED
			// ties) of the effect's tie statistic, evaluated in the start (end) network
			td = *M.td[t]
			base = (fntype[t] == 1 ? substr(nm, 1, strlen(nm) - 5) : substr(nm, 1, strlen(nm) - 8))
			v = 0
			if (fntype[t] == 1) {
				ties = Gstart.all_ties()
				for (k=1; k<=rows(ties); k++) {
					if (Gend.has_edge(ties[k,1], ties[k,2])) continue
					v = v - ((usemask & base == "balance") ? _saom_balance_tiestat_masked(Gstart, td.decay, ties[k,1], ties[k,2], missMask) : _saom_tiestat(Gstart, base, td.attr, td.decay, ties[k,1], ties[k,2], td.center))
				}
			}
			else {
				ties = Gend.all_ties()
				for (k=1; k<=rows(ties); k++) {
					if (Gstart.has_edge(ties[k,1], ties[k,2])) continue
					if (usemask) if (missMask[ties[k,1], ties[k,2]] != 0) continue
					// RSiena: the ego-activity effects override endowmentStatistic() (start-network degree times the lost ties), and
					// creationStatistic() reuses it, so for them the creation statistic uses the START network degrees too
					v = v + ((usemask & base == "balance") ? _saom_balance_tiestat_masked(Gend, td.decay, ties[k,1], ties[k,2], missMask) : _saom_tiestat((anyof(("outactivity", "inactivity", "inactlin", "outactsqrt"), base) ? Gstart : Gcm), base, td.attr, td.decay, ties[k,1], ties[k,2], td.center))
				}
			}
			out[pos] = v
		}
		pos = pos + M.npar[t]
	}
	return(out)
}

/* SaomImputeNetworkWave: mutates G in place, forcing every dyad marked
   missing (missMask[i,j]!=0) to `lastObserved's own current value
   (last-observation-carried-forward - lastObserved starts at all-0,
   matching "impute 0 if a wave-1 dyad is missing / never yet
   observed"), and returns an UPDATED lastObserved reflecting every
   dyad that WAS observed at this wave (for the next wave's own call).
   Called once per wave, in temporal order, by the .ado data-prep
   layer - not relied on inside any estimator, since starting graphs
   are built once, before estimation, exactly like every other
   SaomGraph this file's estimators receive already-built. */
real matrix SaomImputeNetworkWave(class SaomGraph scalar G, real matrix missMask,
	real matrix lastObserved) {

	real scalar n, i, j, curval
	real matrix updated

	n = G.n
	updated = lastObserved
	for (i=1; i<=n; i++) {
		for (j=1; j<=n; j++) {
			if (i==j) continue
			if (missMask[i,j] == 0) updated[i,j] = G.has_edge(i,j)
			else {
				curval = G.has_edge(i,j)
				if (curval != lastObserved[i,j]) G.toggle(i,j)
			}
		}
	}
	return(updated)
}

/* SaomBehaviorModeAtWave: observationwise mode - the mode of every
   OTHER actor's own observed value at wave `w' (used only as the
   last-resort fallback for an actor missing at every single wave). */
real scalar SaomBehaviorModeAtWave(pointer(real colvector) rowvector rawBeh,
	pointer(real colvector) rowvector missBeh, real scalar w, real scalar n) {

	real colvector allvals, uniq
	real scalar i, k, best, bestcount, cnt

	allvals = J(0, 1, 0)
	for (i=1; i<=n; i++) {
		if ((*missBeh[w])[i] == 0) allvals = allvals \ (*rawBeh[w])[i]
	}
	if (rows(allvals) == 0) return(0)
	uniq = uniqrows(allvals)
	best = uniq[1]
	bestcount = 0
	for (k=1; k<=rows(uniq); k++) {
		cnt = sum(allvals :== uniq[k])
		if (cnt > bestcount) {
			bestcount = cnt
			best = uniq[k]
		}
	}
	return(best)
}

/* SaomImputeBehaviorWave: imputed values for ALL actors at wave `w' -
   previous observation (scanning backward), else next observation
   (scanning forward - unlike the network side, this needs visibility
   across ALL waves at once, since "next" can be any later wave), else
   the observationwise mode. Called once per wave by the .ado data-prep
   layer, exactly like SaomImputeNetworkWave. */
real colvector SaomImputeBehaviorWave(pointer(real colvector) rowvector rawBeh,
	pointer(real colvector) rowvector missBeh, real scalar nwaves, real scalar n,
	real scalar w) {

	real colvector imputed
	real scalar i, wprime, found

	imputed = J(n, 1, 0)
	for (i=1; i<=n; i++) {
		if ((*missBeh[w])[i] == 0) {
			imputed[i] = (*rawBeh[w])[i]
			continue
		}
		found = 0
		for (wprime=w-1; wprime>=1; wprime--) {
			if ((*missBeh[wprime])[i] == 0) {
				imputed[i] = (*rawBeh[wprime])[i]
				found = 1
				break
			}
		}
		if (found) continue
		for (wprime=w+1; wprime<=nwaves; wprime++) {
			if ((*missBeh[wprime])[i] == 0) {
				imputed[i] = (*rawBeh[wprime])[i]
				found = 1
				break
			}
		}
		if (found) continue
		imputed[i] = SaomBehaviorModeAtWave(rawBeh, missBeh, w, n)
	}
	return(imputed)
}

/* ===================================================================
   SaomNativeConfig: native (C) backend eligibility/dispatch config,
   populated by SaomNativeSetup() (defined later in this file, alongside
   the rest of the native-backend dispatch code) - declared here,
   textually before SaomEstimateRM's own use of it below, because Mata
   requires a struct's fields to be known at the point it is used as a
   variable TYPE (unlike plain function calls, which may forward-
   reference a function defined later in the same compiled block).
   =================================================================== */
struct SaomNativeConfig {
	real scalar eligible
	string scalar whynot		// why not eligible: the first term the plugin does not cover
	real rowvector fntype		// protocol 11: network endowment/creation codes per term (set by the estimator)
	real matrix structpairs		// protocol 11: structural (fixed) dyads, k x 2 (set by the estimator)
	real scalar needv11		// protocol 11 needed (endowment/creation, three-way interactions, large models)
	real rowvector termcodes	// one per term instance in M, in M's own order
	real rowvector attridx		// 0 = no attribute needed; else 1-based column into attrmat
	real rowvector p1		// one generic scalar per term instance (only simcov uses it - the covariate's own range); 0 for every other term
	real matrix attrmat		// one column per term instance that needs an attribute array (harmonisation unit 10: NOT deduplicated across terms sharing the same underlying variable - simple over maximally compact, matches MAXATTR's own generous cap)
	real rowvector tvcol		// protocol 21: the attrmat columns (1-based) that vary by period
	real matrix tvmat		// protocol 21: n x (ntv*periods): for tvcol[j] the periods' values in columns (j-1)*periods+1..j*periods
}

/* Co-evolution's own native-config counterpart (harmonisation unit 26)
   - declared here for the same forward-reference reason as
   SaomNativeConfig above (SaomEstimateRMCoev()/SaomEstimateRMCoevMulti()
   use it as a variable TYPE before SaomBehaviorNativeSetup() itself is
   defined). No attrmat/attridx/p1 - none of linear/quadratic/avalt/
   avsim take a per-term attribute array, unlike some network terms. */
struct SaomBehaviorNativeConfig {
	real scalar eligible
	real rowvector termcodes	// one per term instance in Mbeh, in Mbeh's own order
	real rowvector fntype		// protocol 11: endowment (1)/creation (2) codes per term
	real scalar needv43		// protocol 43: behavior effects of the network x a covariate
	real scalar needv169		// protocol 169: interactions of behavior effects
	real scalar needv36		// protocol 36: effFrom terms (covariate main effects on a behavior)
	real scalar needv35		// protocol 35: network-position / alter / similarity-family behavior effects (term codes 105-124)
	real scalar needv154		// protocol 154: the quadratic shape statistic of the centred values (an older plugin sums the raw squares)
}

/* ===================================================================
   SaomFit: result of SaomEstimateRM() (two waves) and
   SaomEstimateRMMulti() (two or more waves).
   =================================================================== */
struct SaomFit {
	real rowvector theta		// estimated effect coefficients (length M.nparam())
	real rowvector tratio		// RSiena convergence t-ratio per effect, phase-3 mean deviation / sd (= tconv[1..p])
	real scalar rate		// SaomEstimateRM(): the ESTIMATED rate
	real scalar rate_tratio		// SaomEstimateRM(): phase-3 t-ratio of the rate's distance statistic
	real scalar rate_se		// SaomEstimateRM(): standard error of the rate (sandwich covariance)
	real matrix theta_path		// phase-2 subphase-end effect coefficients (nsub x nparam), for diagnostics
	real rowvector rates		// one ESTIMATED rate per inter-wave period (both estimators)
	real rowvector rate_tratios	// per period, same convention as rate_tratio
	real rowvector rate_ses		// per period, standard errors
	real rowvector rates_actor	// per period, the rate on nwsaom's per-actor scale (the simulation's rate; differs from rates for the pairwise symmetric types)
	real matrix V			// covariance of theta (effects only)
	real matrix Vfull		// covariance of every estimated parameter: theta, rates, ratecoef (in that order)
	real rowvector tconv		// RSiena convergence t-ratios, mean deviation / sd, same order as Vfull
	real scalar tconvMax		// RSiena overall maximum convergence ratio, sqrt(m' S^-1 m)
	real rowvector rmfixed		// 1 for a parameter held fixed at its starting value because its phase-1 derivative was non-positive (see SaomEstimateNet())
	real rowvector ratecoef		// ratecov(): estimated covariate-rate coefficient(s), one per variable
	real rowvector ratecoef_se
	real rowvector ratecoef_tratio
	real scalar rate_actor		// SaomEstimateRM(): the rate on nwsaom's per-actor scale (differs from rate for symmetric models, see SaomSymRateToRSiena())
	real scalar cond		// 1: conditional estimation (RSiena's default for one network); the rates are then mean phase-3 times, rate_se(s) their SDs, rate_tratio(s) missing
	real rowvector ratecoef_fixed	// ratecov(): 1 if ratecoef was held fixed at its starting value (non-positive derivative), see rmfixed
}

/* ===================================================================
   Network-only estimation: Method of Moments, CONDITIONAL (RSiena's
   default for one dependent network, cond = TRUE) or UNCONDITIONAL
   (sienaAlgorithmCreate(cond = FALSE), nwsaom's `unconditional' option).

   Parameters, in this internal order (unconditional):
     theta (p effects), one network rate per period, and, with
     ratecov(), the covariate-rate coefficient; conditional: the same
     without the rates (see the CONDITIONAL paragraph below).
   Every one of them is an ordinary Method-of-Moments parameter,
   estimated jointly in phases 1-3 with the same multi-subphase
   Robbins-Monro algorithm RSiena uses (rsiena/R/phase1.r, phase2.r,
   phase3.r; nsub=4, firstg=0.2, reduceg=0.5, diagonalize=0.2,
   truncation=5, n2minimum = trunc(max(5, 7+#parameters)*2.52) and
   *2.52 per subphase, n2maximum = n2minimum+200).

   Statistics, per period:
     effects: the effect statistics of the simulated end network (masked
              for missing data; endowment/creation effects on the lost/
              gained-ties networks), summed over periods;
     rate:    the DISTANCE between the simulated end network and the
              period's starting observation (number of differing dyads,
              missing dyads excluded); the target is the observed
              distance between the period's two waves;
     ratecoef: sum over the differing dyads of the tail actor's
              covariate value (RSiena's covariate rate statistic).
   Scores (phase-1 and phase-3 Jacobians, by the score-function method):
   the effect score is the sum over ministeps of the chosen minus the
   expected change statistic; the rate score is (ministeps)/rate minus
   (active actors) - with ratecov() the actors' rate weights
   exp(ratecoef*x_i) are summed instead of counted; the ratecoef score
   is RSiena's compensated counting-process score.

   CONDITIONAL estimation (C.cond = 1, RSiena's default for a single
   dependent network - initializeFRAN(): !maxlike & one dependent
   variable, and not with composition change): the rates are removed from
   the parameter vector; every period is simulated at rate 1 until the
   distance from its starting observation reaches the observed distance
   (at least one ministep; missing dyads not counted; symmetric networks
   in steps of two, as EpochSimulation::runEpoch() and
   NetworkVariable::makeChange()), with the effect statistics and scores
   of the network at that point; a period's rate is the mean of those
   simulated times over the phase-3 replicates and its reported standard
   error their standard deviation (terminateFRAN(): colMeans/sd of
   z$ntim). A ratecov() coefficient stays a Method-of-Moments parameter,
   as in RSiena (only the basic rates are conditioned on). The two
   estimators are consistent for the same model but differ in finite
   samples: on s50, RSiena's conditional and unconditional estimates
   differ by up to 0.3 SE. Unconditional starting values for the rates:
   rate0() when given, else RSiena's closed form
   n_active*(0.2 + 2*distance)/(n_active*(n_active-1) + 1).

   Phase 1 ends with RSiena's partial quasi-Newton step (phase1.2):
   0.5*firstg times Dinv*mean(deviation), scaled so that no parameter
   moves by more than 1 and no rate by more than half its value.
   Phase 2: a rate update that would more than halve a rate is limited
   to halving it (RSiena's positivity rule for rate parameters). If the
   plain Jacobian lets an effect run past |50| (thetaBound), the fit is
   retried once with every parameter whose phase-1 derivative diagonal
   is non-positive FIXED at its starting value (RSiena's last-resort
   treatment in phase1.r: zero cross terms, unit diagonal, no updates,
   excluded from the bound; standard error 0), reported in
   rmfixed/ratecoef_fixed. Phase 3: K3 replicates at the final estimate
   give the convergence t-ratios (the overall maximum over the free
   parameters) and the sandwich covariance Dinv3 * cov(deviations) *
   Dinv3' with the phase-3 Jacobian after
   SaomDerivativeRule() (a negative diagonal element is replaced by 1, as RSiena's phase3.r does).

   The algorithm itself lives in SaomRMCore(), shared with the
   two-network estimator SaomEstimateRMCoevNetNet().
   =================================================================== */
struct SaomNetCtx {
	pointer(class SaomGraph scalar) rowvector Gwaves
	pointer(class SaomModel scalar) scalar Mp	// set by SaomEstimateNet()
	struct SaomNativeConfig scalar cfg
	real scalar use_native, use_batch, native_netdist
	real scalar cond		// 1: conditional estimation (set by the caller before SaomNetCtxInit(); 0 under composition change)
	real matrix lastT		// conditional: elapsed times of the last K replicates (K x P)
	real scalar P, p, ptot, n
	real scalar hasmiss, haspresent, hasnetgate, hasstructural, hasratecov, symtype
	real matrix target		// P x p
	real rowvector targetRate	// 1 x P
	real scalar settings		// 1: RSiena's settings model (createSettings): two rates per period (universal, primary setting), see SaomSettingsTargets()
	real rowvector targetSet	// settings model: 1 x 2P, the observed setting distances (universal, primary) of period 1, 2, ...
	real matrix targetRateCov	// P x K (ratecov only; K = ratecov() variables)
	real matrix presentPd		// n x P, all ones without composition change; with timed composition change: active at the START of the period
	real rowvector npresentPd	// active actors (timed composition change: time-integrated over the period)
	real scalar hastimed		// RSiena-style joiners/leavers at fractional times within a period (Mata externals __nwsaom_compev)
	pointer(real matrix) rowvector compEv	// per period: rows (time, actor, type 1 join/2 leave), sorted by time
	pointer(real matrix) rowvector missMaskPd
	real matrix missDyadsPd		// stacked (period, i, j)
	real rowvector fntype
	real matrix structural
	real matrix ratecovattr		// n x K
	real scalar wantper		// 1: SaomNetSimMany() also returns the per-period deviations and scores
	real scalar perok		// the plugin returns per-period statistics and scores (protocol 18+)
	real scalar hastv		// the model has time-varying covariates (protocol 21 for the plugin)
	real matrix Zper, Sper		// K x (P*ptot): period pd in columns (pd-1)*ptot+1..pd*ptot (RSiena's derivative matrix is a sum over periods)
}

/* joinat()/leaveat() -> the externals __nwsaom_compstart (n x P, active at
   the start of period pd), __nwsaom_compev (period, time, actor, type) and
   __nwsaom_presentmat (n x W, active at wave w). RSiena's
   sienaDataCreate(): active at wave w iff ceil(join) <= w <= trunc(leave);
   a joining event at join-trunc(join) in period trunc(join) if join > 1, a
   leaving event likewise if leave < W; events at time 0 are dropped
   (unpackCompositionChange(): time > 1e-10). */
void SaomTimedFromVars(real scalar n, real scalar W, string scalar jv, string scalar lv) {
	real colvector join, leave
	real matrix act, ev
	real scalar i, w, per, tm
	pointer(real matrix) scalar pc, pe, pp

	join = J(n, 1, 1)
	leave = J(n, 1, W)
	if (jv != "") join = st_data(1::n, jv)
	if (lv != "") leave = st_data(1::n, lv)
	for (i=1; i<=n; i++) {
		if (join[i] >= .) join[i] = 1
		if (leave[i] >= .) leave[i] = W
		if (join[i] < 1 | leave[i] > W | join[i] > leave[i]) {
			errprintf("{p 0 2 2}joinat()/leaveat(): actor %g has the times %g and %g; they must satisfy 1 <= joinat <= leaveat <= %g (the number of waves){p_end}\n", i, join[i], leave[i], W)
			exit(198)
		}
		if (ceil(join[i]) > trunc(leave[i])) {
			errprintf("{p 0 2 2}joinat()/leaveat(): actor %g (times %g and %g) is not active at any observation; RSiena requires every interval to contain a wave{p_end}\n", i, join[i], leave[i])
			exit(198)
		}
	}
	act = J(n, W, 0)
	for (w=1; w<=W; w++) act[., w] = (ceil(join) :<= w) :& (w :<= trunc(leave))
	ev = J(0, 4, 0)
	for (i=1; i<=n; i++) {
		if (join[i] > 1) {
			per = trunc(join[i])
			tm = join[i] - per
			if (tm > 1e-10) ev = ev \ (per, tm, i, 1)
		}
		if (leave[i] < W) {
			per = trunc(leave[i])
			tm = leave[i] - per
			if (tm > 1e-10) ev = ev \ (per, tm, i, 2)
		}
	}
	if (rows(ev) > 0) ev = sort(ev, (1, 2))
	pp = crexternal("__nwsaom_presentmat")
	*pp = act
	pc = crexternal("__nwsaom_compstart")
	*pc = act[., 1..(W-1)]
	pe = crexternal("__nwsaom_compev")
	*pe = ev
}

/* ===================================================================
   Composition change at fractional times (RSiena's sienaCompositionChange()
   with joiners/leavers inside a period, ccOption 1). Supplied through two
   Mata externals set by nwsaom.ado: __nwsaom_compstart (n x P, active at
   the start of period pd) and __nwsaom_compev (rows: period, time in
   (0,1), actor, type 1 join / 2 leave). As in EpochSimulation: the active
   actors act at rate `rate' each; a joiner takes on its start-of-period
   ties to the other active actors (NetworkVariable::actOnJoiner), a
   leaver loses all ties (actOnLeaver), and at the end of the period the
   ties of every inactive actor are put back to their start-of-period
   values (setLeaversBack). The period is simulated as a sequence of
   segments with a constant active set, each by the ordinary engine with
   rate*duration (the process is memoryless), so native and Mata share the
   logic. The rate score's compensator is the time-integral of the active
   rates (SaomTimedIntegral()).
   =================================================================== */
/* loads the externals into (presentPd = active at the start of each period, compEv, npresentPd = the time-integrated number
   of active actors); returns 0 if no composition change at fractional times was set */
real scalar SaomTimedLoad(real scalar n, real scalar P, real matrix presentPd, pointer(real matrix) rowvector compEv,
	real rowvector npresentPd) {
	pointer(real matrix) scalar ps, pe
	real matrix ev, evp
	real scalar pd

	ps = findexternal("__nwsaom_compstart")
	if (ps == NULL) return(0)
	if (rows(*ps) != n | cols(*ps) != P) {
		errprintf("{p 0 2 2}internal error: the composition-change start matrix must be n x P{p_end}\n")
		exit(498)
	}
	presentPd = *ps
	pe = findexternal("__nwsaom_compev")
	ev = (pe == NULL ? J(0, 4, 0) : *pe)
	if (rows(ev) == 0) ev = J(0, 4, 0)
	compEv = J(1, P, NULL)
	npresentPd = J(1, P, 0)
	for (pd=1; pd<=P; pd++) {
		evp = select(ev[., 2..4], ev[., 1] :== pd)
		if (rows(evp) > 0) evp = sort(evp, 1)
		else evp = J(0, 3, 0)
		compEv[pd] = &(evp :+ 0)
		npresentPd[pd] = SaomTimedIntegralG(presentPd[., pd], evp, J(n, 1, 1))
	}
	return(1)
}

void SaomTimedInit(struct SaomNetCtx scalar C) {
	C.hastimed = 0
	C.compEv = J(1, C.P, NULL)
	if (SaomTimedLoad(C.n, C.P, C.presentPd, C.compEv, C.npresentPd)) {
		C.hastimed = 1
		C.haspresent = 1
	}
}

/* the time-integral over the period of sum_i w_i * active_i(t); act0 = active at the start, ev = (time, actor, type) sorted */
real scalar SaomTimedIntegralG(real colvector act0, real matrix ev, real colvector w) {
	real colvector act
	real scalar t, tot, s

	act = (act0 :!= 0)
	t = 0
	tot = 0
	for (s=1; s<=rows(ev); s++) {
		tot = tot + (ev[s,1] - t) * sum(w :* act)
		act[ev[s,2]] = (ev[s,3] == 1)
		t = ev[s,1]
	}
	return(tot + (1 - t) * sum(w :* act))
}

/* pairwise (symmetric) models with a rate covariate: the integral of (S(t)^2 - sum w^2)/(n-1), S = sum of the active weights */
real scalar SaomTimedIntegralSym(struct SaomNetCtx scalar C, real scalar pd, real colvector w) {
	real colvector act
	real matrix ev
	real scalar t, tot, s

	ev = *C.compEv[pd]
	act = (C.presentPd[., pd] :!= 0)
	t = 0
	tot = 0
	for (s=1; s<=rows(ev); s++) {
		tot = tot + (ev[s,1] - t) * (sum(w :* act)^2 - sum(w:^2 :* act)) / (C.n - 1)
		act[ev[s,2]] = (ev[s,3] == 1)
		t = ev[s,1]
	}
	return(tot + (1 - t) * (sum(w :* act)^2 - sum(w:^2 :* act)) / (C.n - 1))
}

real scalar SaomTimedIntegral(struct SaomNetCtx scalar C, real scalar pd, real colvector w) {
	return(SaomTimedIntegralG(C.presentPd[., pd], *C.compEv[pd], w))
}

void SaomSetTie(class SaomGraph scalar G, real scalar i, real scalar j, real scalar v) {
	if (G.has_edge(i, j) != v) G.toggle(i, j)
}

/* a joiner (type 1) or leaver (type 2); type 3: put the ties of actor a
   back to their values at the start of the period (end of period) */
void SaomTimedApply(class SaomGraph scalar G, class SaomGraph scalar G0, real scalar a, real scalar type, real colvector act) {
	real scalar j

	if (type == 1) act[a] = 1
	if (type == 2) act[a] = 0
	for (j=1; j<=G.n; j++) {
		if (j == a) continue
		if (type == 1) {
			// NetworkVariable::actOnJoiner(): ties of the start network are
			// switched on; ties made to the joiner before it joined stay
			if (act[j]) {
				if (G0.has_edge(a, j)) SaomSetTie(G, a, j, 1)
				if (G0.has_edge(j, a)) SaomSetTie(G, j, a, 1)
			}
		}
		else if (type == 2) {
			SaomSetTie(G, a, j, 0)
			SaomSetTie(G, j, a, 0)
		}
		else {
			SaomSetTie(G, a, j, G0.has_edge(a, j))
			SaomSetTie(G, j, a, G0.has_edge(j, a))
		}
	}
}

/* one period of a model with composition change at fractional times */
void SaomPeriodTimed(struct SaomNetCtx scalar C, class SaomModel scalar M, real rowvector theta, real scalar rate,
	real rowvector ratecoef, real scalar pd, real scalar want_score, real scalar K,
	real rowvector stat, real scalar netdist, real scalar steps, real rowvector scpd,
	real rowvector rcstat, real rowvector rcscore, | class SaomGraph Gout) {

	class SaomGraph scalar Gwork
	struct SaomCountedResult scalar cres
	struct SaomScoredResult scalar sres
	real colvector act
	real matrix ev, mdy
	real scalar t, s, tend, d, j

	ev = *C.compEv[pd]
	act = (C.presentPd[., pd] :!= 0)
	Gwork = SaomGraph()
	SaomCopyGraph(*C.Gwaves[pd], Gwork)
	mdy = J(0, 2, 0)
	if (C.use_native & C.hasmiss) {
		mdy = select(C.missDyadsPd[., 2..3], C.missDyadsPd[., 1] :== pd)
		if (rows(mdy) == 0) mdy = J(0, 2, 0)
	}
	steps = 0
	scpd = J(1, C.p, 0)
	rcscore = J(1, max((K, 1)), 0)
	t = 0
	for (s=1; s<=rows(ev)+1; s++) {
		tend = (s <= rows(ev) ? ev[s,1] : 1)
		d = tend - t
		if (d > 1e-12) {
			if (C.use_native) {
				if (K) cres = SaomSimulateIntervalNative(Gwork, M, C.cfg, theta, rate*d, 1, want_score, mdy, act, C.symtype, C.ratecovattr, ratecoef)
				else cres = SaomSimulateIntervalNative(Gwork, M, C.cfg, theta, rate*d, 1, want_score, mdy, act, C.symtype)
				steps = steps + cres.steps
				if (want_score) {
					scpd = scpd + cres.score
					if (K) rcscore = rcscore + cres.rcscore
				}
			}
			else if (want_score) {
				if (K) sres = SaomSimIntScoredRateCov(Gwork, M, theta, rate*d, C.ratecovattr, ratecoef, act, C.fntype)
				else if (C.hasstructural) sres = SaomSimulateIntervalScored(Gwork, M, theta, rate*d, act, J(1, 0, 0), C.structural)
				else sres = SaomSimulateIntervalScored(Gwork, M, theta, rate*d, act)
				steps = steps + sres.steps
				scpd = scpd + sres.score
				if (K) rcscore = rcscore + sres.rcscore
			}
			else {
				if (K) cres = SaomSimIntCountedRateCov(Gwork, M, theta, rate*d, C.ratecovattr, ratecoef, act, C.fntype)
				else if (C.hasstructural) cres = SaomSimulateIntervalCounted(Gwork, M, theta, rate*d, act, J(1, 0, 0), C.structural)
				else cres = SaomSimulateIntervalCounted(Gwork, M, theta, rate*d, act)
				steps = steps + cres.steps
			}
		}
		if (s <= rows(ev)) SaomTimedApply(Gwork, *C.Gwaves[pd], ev[s,2], ev[s,3], act)
		t = tend
	}
	// EpochSimulation::runEpoch(): setLeaversBack() only when the period has composition events
	if (rows(ev) > 0) for (j=1; j<=C.n; j++) if (!act[j]) SaomTimedApply(Gwork, *C.Gwaves[pd], j, 3, act)
	if (C.hasmiss) {
		stat = SaomMaskedStatistic(Gwork, M, *C.missMaskPd[pd])
		netdist = SaomCountDifferingMasked(*C.Gwaves[pd], Gwork, *C.missMaskPd[pd])
	}
	else {
		stat = M.full_statistic(Gwork)
		netdist = SaomCountDiffering(*C.Gwaves[pd], Gwork)
	}
	rcstat = J(1, max((K, 1)), 0)
	if (K) rcstat = SaomCovariateDifferingSum(*C.Gwaves[pd], Gwork, C.ratecovattr, (C.hasmiss ? *C.missMaskPd[pd] : J(0, 0, 0)))
	if (args() >= 15) Gout = Gwork
}

/* Fills the context: targets, native dispatch. presentPd is n x P (or
   0 x 0), missMaskPd one n x n mask per period (or empty). */
/* allowOnly (RSiena's sienaDependent(allowOnly = TRUE), the default): in a period in which the observed network only gains ties (uponly) or only loses ties
   (downonly) the simulations allow only that direction.  flags per period: 0 both, 1 uponly, 2 downonly.  Missing dyads are ignored, as RSiena. */
real rowvector SaomUpDownFlags(pointer(class SaomGraph scalar) rowvector Gw, real scalar P, real scalar hasmiss, pointer(real matrix) rowvector mm) {
	real rowvector f
	real matrix t1, t2
	real scalar pd, k, ups, downs

	f = J(1, P, 0)
	for (pd=1; pd<=P; pd++) {
		ups = 0
		downs = 0
		t1 = (*Gw[pd]).all_ties()
		t2 = (*Gw[pd+1]).all_ties()
		for (k=1; k<=rows(t1); k++) {
			if (hasmiss) if ((*mm[pd])[t1[k,1], t1[k,2]] != 0) continue
			if (!(*Gw[pd+1]).has_edge(t1[k,1], t1[k,2])) downs++
		}
		for (k=1; k<=rows(t2); k++) {
			if (hasmiss) if ((*mm[pd])[t2[k,1], t2[k,2]] != 0) continue
			if (!(*Gw[pd]).has_edge(t2[k,1], t2[k,2])) ups++
		}
		if (ups > 0 & downs == 0) f[pd] = 1
		else if (downs > 0 & ups == 0) f[pd] = 2
	}
	return(f)
}

/* the same for the first co-evolving behavior: flags per period (1 only increases, 2 only decreases), missing values ignored */
real rowvector SaomUpDownBehFlags(pointer(real colvector) rowvector Bw, real scalar P, real matrix missBeh) {
	real rowvector f
	real colvector d, ok
	real scalar pd

	f = J(1, P, 0)
	for (pd=1; pd<=P; pd++) {
		d = *Bw[pd+1] - *Bw[pd]
		ok = (*Bw[pd] :< .) :& (*Bw[pd+1] :< .)
		if (rows(missBeh) == rows(d)) ok = ok :& (missBeh[., pd] :== 0)
		if (any(ok :& (d :> 0)) & !any(ok :& (d :< 0))) f[pd] = 1
		else if (any(ok :& (d :< 0)) & !any(ok :& (d :> 0))) f[pd] = 2
	}
	return(f)
}

/* detect the periods with only gains / only losses of a one-mode directed network (and of the first behavior) and tell the plugin (after BATCHSETUP); the flags stay
   in an external for the postestimation commands */
void SaomUpDownApply(pointer(class SaomGraph scalar) rowvector Gw, real scalar P, real scalar symtype, real scalar hasmiss,
	pointer(real matrix) rowvector mm, real scalar haspresent, | pointer(real colvector) rowvector Bw, real matrix missBeh) {
	real rowvector f, fb
	pointer(real matrix) scalar pf
	real scalar pd
	string scalar txt

	SaomMaxDegSend(0)
	rmexternal("__nwsaom_updown")
	if (st_global("NWSAOM_NOALLOWONLY") != "") return
	if (SaomGroupsMode() ? SaomGroupsHasPres() : haspresent) return
	f = SaomUpDownFlags(Gw, P, hasmiss, mm)
	fb = J(1, P, 0)
	if (args() >= 7) if (cols(Bw) >= P + 1) fb = SaomUpDownBehFlags(Bw, P, (args() >= 8 ? missBeh : J(0, 0, 0)))
	if (all(f :== 0) & all(fb :== 0)) return
	if (SaomNativePluginVersion() < 160) return
	stata("plugin call saomnativesim, " + char(34) + "UPDOWN|" + strofreal(P) + " " + invtokens(strofreal(f)) + " " + invtokens(strofreal(fb)) + char(34))
	pf = crexternal("__nwsaom_updown")
	*pf = (f \ fb)
	txt = ""
	for (pd=1; pd<=P; pd++) if (f[pd] != 0) txt = txt + (txt == "" ? "" : ", ") + strofreal(pd) + (f[pd] == 1 ? " (only gained ties)" : " (only lost ties)")
	if (txt != "") printf("{txt}{p 0 2 2}Note: the network of period %s changes in one direction only; as in RSiena, the simulations allow only that direction (option {bf:noallowonly} switches this off).{p_end}\n", txt)
	txt = ""
	for (pd=1; pd<=P; pd++) if (fb[pd] != 0) txt = txt + (txt == "" ? "" : ", ") + strofreal(pd) + (fb[pd] == 1 ? " (only increases)" : " (only decreases)")
	if (txt != "") printf("{txt}{p 0 2 2}Note: the behavior of period %s changes in one direction only; as in RSiena, the simulations allow only that direction (option {bf:noallowonly} switches this off).{p_end}\n", txt)
}

/* RSiena's MaxDegree (option maxdegree()): the plugin lets an actor create a tie only while its outdegree is below the limit; one = 1 sets it for the next single-call simulation */
void SaomMaxDegSend(real scalar one) {
	real scalar md
	md = strtoreal(st_global("NWSAOM_MAXDEG"))
	if (md == . | md < 1) return
	if (SaomNativePluginVersion() < 170) {
		errprintf("{p 0 2 2}nwsaom: maxdegree() needs a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)).{p_end}\n")
		exit(198)
	}
	stata("capture program saomnativesim, plugin using(" + char(34) + SaomNativePluginPath() + char(34) + ")")
	stata("plugin call saomnativesim, " + char(34) + (one ? "MAXDEG1|" : "MAXDEG|") + strofreal(md) + char(34))
}

/* allowOnly for a model with several behaviors: the flags of the network and of every behavior (rows of Bw, the first row is the first behavior) */
void SaomUpDownApplyMB(pointer(class SaomGraph scalar) rowvector Gw, real scalar P, real scalar symtype, real scalar haspresent, pointer(real colvector) matrix Bw) {
	real rowvector f, fb
	real scalar b, pd
	string scalar txt
	SaomMaxDegSend(0)
	rmexternal("__nwsaom_updown")
	if (st_global("NWSAOM_NOALLOWONLY") != "") return
	if (SaomGroupsMode() ? SaomGroupsHasPres() : haspresent) return
	if (SaomNativePluginVersion() < 164) return
	f = SaomUpDownFlags(Gw, P, 0, J(1, 0, NULL))
	fb = SaomUpDownBehFlags(Bw[1,.], P, J(0, 0, 0))
	if (all(f :== 0) & all(fb :== 0) & rows(Bw) < 2) return
	stata("plugin call saomnativesim, " + char(34) + "UPDOWN|" + strofreal(P) + " " + invtokens(strofreal(f)) + " " + invtokens(strofreal(fb)) + char(34))
	txt = ""
	for (pd=1; pd<=P; pd++) if (f[pd] != 0) txt = txt + " network, period " + strofreal(pd) + (f[pd] == 1 ? " (only gained ties);" : " (only lost ties);")
	if (any(fb :!= 0)) for (pd=1; pd<=P; pd++) if (fb[pd] != 0) txt = txt + " behavior 1, period " + strofreal(pd) + (fb[pd] == 1 ? " (only increases);" : " (only decreases);")
	for (b=2; b<=rows(Bw); b++) {
		fb = SaomUpDownBehFlags(Bw[b,.], P, J(0, 0, 0))
		if (any(fb :!= 0)) {
			stata("plugin call saomnativesim, " + char(34) + "UPDOWNB" + strofreal(b-1) + "|" + invtokens(strofreal(fb)) + char(34))
			for (pd=1; pd<=P; pd++) if (fb[pd] != 0) txt = txt + " behavior " + strofreal(b) + ", period " + strofreal(pd) + (fb[pd] == 1 ? " (only increases);" : " (only decreases);")
		}
	}
	if (txt != "") printf("{txt}{p 0 2 2}Note: as in RSiena, the simulations allow only one direction of change where an observed variable changes in one direction only:%s (option {bf:noallowonly} switches this off).{p_end}\n", txt)
}

/* postestimation single-call simulations: the allowOnly flags of the period for the NEXT plugin simulation */
void SaomUpDownSend1(| real scalar symtype) {
	real colvector f
	SaomMaxDegSend(1)
	f = SaomUpDownGet(SaomStructPeriodGet())
	if (all(f :== 0)) return
	if (SaomNativePluginVersion() < 160) return
	stata("capture program saomnativesim, plugin using(" + char(34) + SaomNativePluginPath() + char(34) + ")")
	stata("plugin call saomnativesim, " + char(34) + "UPDOWN1|" + strofreal(f[1]) + " " + strofreal(f[2]) + char(34))
}

/* the flags (network, first behavior) of period pd for the postestimation simulations */
real colvector SaomUpDownGet(real scalar pd) {
	pointer(real matrix) scalar pf
	pf = findexternal("__nwsaom_updown")
	if (pf == NULL) return((0 \ 0))
	if (pd < 1 | pd > cols(*pf)) return((0 \ 0))
	return((*pf)[., pd])
}

void SaomNetCtxInit(struct SaomNetCtx scalar C, pointer(class SaomGraph scalar) rowvector Gwaves,
	class SaomModel scalar M, real matrix presentPd, pointer(real matrix) rowvector missMaskPd,
	real rowvector fntype, real matrix ratecovattr, real scalar symtype, real matrix structural) {
	string scalar why

	real scalar pd, ver
	real matrix mdt

	SaomGroupsRegister(M)
	C.Gwaves = Gwaves
	C.P = cols(Gwaves) - 1
	C.n = (*Gwaves[1]).n
	C.p = M.nparam()
	C.haspresent = (rows(presentPd) > 0)
	C.presentPd = (C.haspresent ? presentPd : J(C.n, C.P, 1))
	C.npresentPd = colsum(C.presentPd :!= 0)
	SaomTimedInit(C)
	C.hasmiss = 0
	if (cols(missMaskPd) > 0) {
		for (pd=1; pd<=C.P; pd++) if (any(*missMaskPd[pd] :!= 0)) C.hasmiss = 1
	}
	C.missMaskPd = missMaskPd
	C.hasnetgate = (cols(fntype) > 0)
	if (C.hasnetgate) C.hasnetgate = any(fntype :!= 0)
	C.fntype = fntype
	C.hasstructural = (rows(structural) > 0)
	C.structural = structural
	// hasratecov = number of ratecov() variables (0: none)
	C.hasratecov = (rows(ratecovattr) > 0 ? cols(ratecovattr) : 0)
	C.ratecovattr = ratecovattr
	C.symtype = symtype
	C.wantper = 0
	C.perok = 0
	C.hastv = SaomModelHasTV(M)
	// RSiena (initializeFRAN()): conditional estimation is not used with
	// composition change
	if (C.cond) {
		if (C.haspresent & (!SaomGroupsMode() | SaomGroupsHasPres())) if (min(C.npresentPd) < C.n) C.cond = 0
		if (C.hastimed) C.cond = 0
	}
	C.settings = SaomSettingsOn()
	if (C.settings) {
		// RSiena's settings model: unconditional, network only; two rates per period
		C.cond = 0
		C.ptot = C.p + 2 * C.P
	}
	else C.ptot = C.p + (C.cond ? 0 : C.P) + C.hasratecov

	C.target = J(C.P, C.p, 0)
	C.targetRate = J(1, C.P, 0)
	C.targetRateCov = J(C.P, max((C.hasratecov, 1)), 0)
	C.targetSet = J(1, 0, 0)
	for (pd=1; pd<=C.P; pd++) {
		if (C.settings) C.targetSet = C.targetSet, SaomSettingsTargets(*Gwaves[pd], *Gwaves[pd+1])
		if (C.hastv) SaomTVSync(M, pd)
		SaomGroupsSync(M, pd)
		if (C.hasmiss) {
			C.target[pd,.] = SaomMaskedStatistic(*Gwaves[pd+1], M, *missMaskPd[pd])
			C.targetRate[pd] = SaomCountDifferingMasked(*Gwaves[pd], *Gwaves[pd+1], *missMaskPd[pd])
		}
		else {
			C.target[pd,.] = M.full_statistic(*Gwaves[pd+1])
			C.targetRate[pd] = SaomCountDiffering(*Gwaves[pd], *Gwaves[pd+1])
		}
		if (C.hasnetgate) C.target[pd,.] = SaomNetworkPatchEndowCreation(M, fntype, C.target[pd,.], *Gwaves[pd], *Gwaves[pd+1], (C.hasmiss ? *missMaskPd[pd] : J(0, 0, 0)))
		if (C.hasratecov) C.targetRateCov[pd,.] = SaomCovariateDifferingSum(*Gwaves[pd], *Gwaves[pd+1], SaomRCPd(ratecovattr, pd), (C.hasmiss ? *missMaskPd[pd] : J(0, 0, 0)))
		if (cols(SaomSRTypes()) > 0) C.targetRateCov[pd, (C.hasratecov - cols(SaomSRTypes()) + 1)..C.hasratecov] = SaomCovariateDifferingSum(*Gwaves[pd], *Gwaves[pd+1], SaomStructRateAttr(*Gwaves[pd], SaomSRTypes()), J(0, 0, 0))
	}

	// structural zeros and ones (the codes 10 and 11 of the wave networks): targets and distances of the periods (unw_saom_struct.do)
	if (SaomStructOn()) SaomStructTargets(C, M, Gwaves, fntype, missMaskPd)

	// native dispatch, decided once per fit. Endowment/creation gating
	// and structural zeros/ones exist only in Mata. The distance
	// statistic comes from the plugin from protocol 5 on; with an older
	// binary the simulated graph is read back and the distance counted
	// in Mata. The threaded batch path covers the plain, missing-data and
	// composition-change cases.
	C.cfg = SaomNativeSetup(M)
	// protocol 11: endowment/creation and structural() run natively too
	if (C.hasnetgate) C.cfg.fntype = fntype
	if (C.hasstructural) C.cfg.structpairs = SaomMaskToDyadList(structural :== 1)
	C.use_native = C.cfg.eligible & SaomNativeAvailable()
	ver = (C.use_native ? SaomNativePluginVersion() : 0)
	if ((C.hasnetgate | C.hasstructural) & ver < 11) C.use_native = 0
	if (C.hastv & ver < 21) C.use_native = 0
	// protocol 26: an inactive actor stays among the alters of an active ego (RSiena)
	if (C.haspresent & ver < 26) C.use_native = 0
	// protocol 28: the pairwise models draw the alter among the active actors
	if (C.haspresent & C.symtype >= 1 & C.symtype <= 3 & ver < 28) C.use_native = 0
	if (C.hasnetgate & C.hasmiss & ver < 17) if (SaomHasBalanceSplit(M, fntype)) C.use_native = 0
	// conditional estimation needs protocol 6 (missing-aware distance,
	// symmetric distance, batch condmode 2); older binaries: Mata
	if (C.cond & ver < 6) C.use_native = 0
	// symmetric (pairwise) models with ratecov() draw the alter by the
	// covariate as RSiena does from protocol 7 on
	if (C.symtype != 0 & C.hasratecov & ver < 7) C.use_native = 0
	// several ratecov() variables from protocol 9 on
	if (C.hasratecov > 1 & ver < 9) C.use_native = 0
	// unilateral-initiative model types (forcing, confirmation) from
	// protocol 8 on
	if (C.symtype >= 4 & ver < 8) C.use_native = 0
	why = ""
	if (!SaomNativeAvailable()) why = "no native plugin for this platform"
	else if (!C.cfg.eligible) why = C.cfg.whynot
	else why = "native plugin too old for this model"
	SaomSetEngine(C.use_native, why)
	if (SaomStructOn() & ver < 150) {
		errprintf("{p 0 2 2}nwsaom: structural zeros and ones (the codes 10 and 11) need the native plugin of this release (update nwsaom: net install ... replace, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)); there is no Mata implementation.{p_end}\n")
		exit(198)
	}
	C.native_netdist = (ver >= 5)
	C.perok = (ver >= 18)
	// the threaded batch path: every model from protocol 11 on
	C.use_batch = C.use_native & (!C.hastimed | ver >= 27) & (ver >= 5) & ((!C.hasratecov & C.symtype == 0 & !C.hasnetgate & !C.hasstructural) | ver >= 11)
	if (SaomGroupsMode()) {
		if (!C.use_batch | ver < 151) {
			errprintf("{p 0 2 2}nwsaom: groups() needs the native plugin of this release (update nwsaom: net install ... replace, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)); there is no Mata implementation.{p_end}\n")
			exit(198)
		}
	}
	if (SaomRateTVCount() > 0) {
		if (!C.use_batch | ver < 71) {
			errprintf("{p 0 2 2}nwsaom: a changing covariate in ratecov() needs a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)); there is no Mata implementation.{p_end}\n")
			exit(198)
		}
	}
	if (C.hasratecov & C.hasstructural & ver < 70) {
		errprintf("{p 0 2 2}nwsaom: rate effects of a two-mode network need a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)); there is no Mata implementation.{p_end}\n")
		exit(198)
	}
	if (cols(SaomSRTypes()) > 0) {
		if (C.symtype != 0 & ver < 70) {
			errprintf("{p 0 2 2}nwsaom: the structural rate effects of a non-directed network need a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)); there is no Mata implementation.{p_end}\n")
			exit(198)
		}
		if (!C.use_batch | ver < 42) {
			errprintf("{p 0 2 2}nwsaom: the structural rate effects (outrate, inrate, ...) need a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)); there is no Mata implementation.{p_end}\n")
			exit(198)
		}
	}
	if (C.symtype != 0 & !C.use_native) {
		errprintf("{p 0 2 2}SAOM estimation of a non-directed relation (symmetric, symtype()) requires the native (C) backend (a newer native plugin may be needed: update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)) for symtype(forcing)/(confirmation); it is not available for this model/platform (there is no Mata fallback for these ministeps).{p_end}\n")
		exit(198)
	}
	C.missDyadsPd = J(0, 3, 0)
	if (C.use_native & C.hasmiss) {
		for (pd=1; pd<=C.P; pd++) {
			mdt = SaomMaskToDyadList(*missMaskPd[pd])
			if (rows(mdt) > 0) C.missDyadsPd = C.missDyadsPd \ (J(rows(mdt), 1, pd), mdt)
		}
	}
	if (strtoreal(st_global("NWSAOM_TRACE")) == 4) printf("{p 0 2 2}TRACE ctx: ver %g native %g batch %g timed %g{p_end}\n", ver, C.use_native, C.use_batch, C.hastimed)
	if (C.settings & (!C.use_batch | ver < 163)) {
		errprintf("{p 0 2 2}nwsaom: the settings model needs the native plugin of this release (update nwsaom: net install ... replace, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)); there is no Mata implementation.{p_end}\n")
		exit(198)
	}
	if (C.use_batch) {
		SaomBatchSetup(Gwaves, C.P, C.cfg, J(1, 0, 0), J(1, 0, NULL), 0, 0, 0, 0,
			C.hasmiss, C.missDyadsPd, J(C.n, C.P, 0), C.haspresent, C.presentPd,
			J(1, 0, 0), C.symtype, (C.hasratecov ? C.ratecovattr : J(0, 0, 0)), C.compEv)
		if (SaomStructOn()) SaomStructSend(C.P, C.n)
		SaomUpDownApply(Gwaves, C.P, C.symtype, C.hasmiss, (C.hasmiss ? missMaskPd : J(1, 0, NULL)), (C.haspresent & !all(C.presentPd :== 1)))
		if (C.settings) {
			stata("capture program saomnativesim, plugin using(" + char(34) + SaomNativePluginPath() + char(34) + ")")
			stata("plugin call saomnativesim, " + char(34) + "SETTINGS|1" + char(34))
		}
	}
	else if (SaomStructOn()) {
		errprintf("{p 0 2 2}nwsaom: structural zeros and ones (the codes 10 and 11) need the native plugin of this release (update nwsaom: net install ... replace, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)); there is no Mata implementation.{p_end}\n")
		exit(198)
	}
}

/* One replicate over every period at parameter vector `par' (internal
   order): deviations from the targets in `dev', scores in `sco'
   (1 x ptot each; scores only when want_score). */
void SaomNetReplicate(struct SaomNetCtx scalar C, class SaomModel scalar M,
	real rowvector par, real scalar want_score, real rowvector dev, real rowvector sco, | real matrix devp, real matrix scop) {

	struct SaomCountedResult scalar cres
	struct SaomScoredResult scalar sres
	class SaomGraph scalar Gwork
	real rowvector theta, stat
	real colvector pres, presNat, pmask
	real matrix mdy
	real scalar pd, p, P, rate, steps, netdist, active, rebuild, K
	real rowvector ratecoef, rcstat, rcscore, rcix, scpd
	real scalar wantp

	p = C.p
	P = C.P
	theta = par[1..p]
	K = C.hasratecov
	rcix = (K ? (C.ptot-K+1)..C.ptot : J(1, 0, 0))
	ratecoef = (K ? par[rcix] : 0)
	dev = J(1, C.ptot, 0)
	sco = J(1, C.ptot, 0)
	wantp = (args() >= 7)
	if (wantp) {
		devp = J(P, C.ptot, 0)
		scop = J(P, C.ptot, 0)
	}
	for (pd=1; pd<=P; pd++) {
		if (C.hastv) SaomTVSync(M, pd)
		rate = par[p + pd]
		pres = C.presentPd[., pd]
		presNat = (C.haspresent ? pres : J(0, 1, 0))
		rcstat = J(1, max((K, 1)), 0)
		rcscore = J(1, max((K, 1)), 0)
		if (C.hastimed) {
			SaomPeriodTimed(C, M, theta, rate, ratecoef, pd, want_score, K, stat, netdist, steps, scpd, rcstat, rcscore)
		}
		else if (C.use_native) {
			mdy = J(0, 2, 0)
			if (C.hasmiss) {
				mdy = select(C.missDyadsPd[., 2..3], C.missDyadsPd[., 1] :== pd)
				if (rows(mdy) == 0) mdy = J(0, 2, 0)
			}
			rebuild = C.hasratecov | !C.native_netdist
			if (rebuild) {
				Gwork = SaomGraph()
				SaomCopyGraph(*C.Gwaves[pd], Gwork)
				if (C.hasratecov) cres = SaomSimulateIntervalNative(Gwork, M, C.cfg, theta, rate, 1, want_score, mdy, presNat, C.symtype, C.ratecovattr, ratecoef)
				else cres = SaomSimulateIntervalNative(Gwork, M, C.cfg, theta, rate, 1, want_score, mdy, presNat, C.symtype)
				if (C.hasratecov) {
					rcstat = SaomCovariateDifferingSum(*C.Gwaves[pd], Gwork, C.ratecovattr, (C.hasmiss ? *C.missMaskPd[pd] : J(0, 0, 0)))
					if (want_score) rcscore = cres.rcscore
				}
				if (C.native_netdist) netdist = cres.netdist
				else if (C.hasmiss) netdist = SaomCountDifferingMasked(*C.Gwaves[pd], Gwork, *C.missMaskPd[pd])
				else netdist = SaomCountDiffering(*C.Gwaves[pd], Gwork)
			}
			else {
				cres = SaomSimulateIntervalNative(*C.Gwaves[pd], M, C.cfg, theta, rate, 0, want_score, mdy, presNat, C.symtype)
				netdist = cres.netdist
			}
			stat = cres.stat
			steps = cres.steps
			if (want_score) scpd = cres.score
		}
		else {
			Gwork = SaomGraph()
			SaomCopyGraph(*C.Gwaves[pd], Gwork)
			if (want_score) {
				if (C.hasratecov) sres = SaomSimIntScoredRateCov(Gwork, M, theta, rate, C.ratecovattr, ratecoef, pres, C.fntype)
				else if (C.hasnetgate) sres = SaomSimulateIntervalScored(Gwork, M, theta, rate, pres, C.fntype)
				else if (C.hasstructural) sres = SaomSimulateIntervalScored(Gwork, M, theta, rate, pres, J(1, 0, 0), C.structural)
				else if (C.haspresent) sres = SaomSimulateIntervalScored(Gwork, M, theta, rate, pres)
				else sres = SaomSimulateIntervalScored(Gwork, M, theta, rate)
				steps = sres.steps
				scpd = sres.score
				if (C.hasratecov) rcscore = sres.rcscore
			}
			else {
				if (C.hasratecov) cres = SaomSimIntCountedRateCov(Gwork, M, theta, rate, C.ratecovattr, ratecoef, pres, C.fntype)
				else if (C.hasnetgate) cres = SaomSimulateIntervalCounted(Gwork, M, theta, rate, pres, C.fntype)
				else if (C.hasstructural) cres = SaomSimulateIntervalCounted(Gwork, M, theta, rate, pres, J(1, 0, 0), C.structural)
				else if (C.haspresent) cres = SaomSimulateIntervalCounted(Gwork, M, theta, rate, pres)
				else cres = SaomSimulateIntervalCounted(Gwork, M, theta, rate)
				steps = cres.steps
			}
			if (C.hasmiss) {
				stat = SaomMaskedStatistic(Gwork, M, *C.missMaskPd[pd])
				netdist = SaomCountDifferingMasked(*C.Gwaves[pd], Gwork, *C.missMaskPd[pd])
			}
			else {
				stat = M.full_statistic(Gwork)
				netdist = SaomCountDiffering(*C.Gwaves[pd], Gwork)
			}
			if (C.hasnetgate) stat = SaomNetworkPatchEndowCreation(M, C.fntype, stat, *C.Gwaves[pd], Gwork, (C.hasmiss ? *C.missMaskPd[pd] : J(0, 0, 0)))
			if (C.hasratecov) rcstat = SaomCovariateDifferingSum(*C.Gwaves[pd], Gwork, C.ratecovattr, (C.hasmiss ? *C.missMaskPd[pd] : J(0, 0, 0)))
		}
		dev[1..p] = dev[1..p] + (stat - C.target[pd, .])
		dev[p + pd] = netdist - C.targetRate[pd]
		if (K) dev[rcix] = dev[rcix] + (rcstat - C.targetRateCov[pd,.])
		if (wantp) {
			devp[pd, 1..p] = stat - C.target[pd, .]
			devp[pd, p + pd] = netdist - C.targetRate[pd]
			if (K) devp[pd, rcix] = rcstat - C.targetRateCov[pd,.]
		}
		if (want_score) {
			sco[1..p] = sco[1..p] + scpd
			// present actors only (RSiena: rate 0 for absent actors)
			active = SaomActiveRate(C, par, pd)
			sco[p + pd] = steps / rate - active
			if (K) sco[rcix] = sco[rcix] + rcscore
			if (wantp) {
				scop[pd, 1..p] = scpd
				scop[pd, p + pd] = steps / rate - active
				if (K) scop[pd, rcix] = rcscore
			}
		}
	}
}

/* Symmetric (pairwise, RSiena model types BFORCE/BAGREE/BJOINT) models:
   the rate on RSiena's scale.

   nwsaom simulates a pairwise ministep as: an actor at rate rho (the
   per-actor rate of every other nwsaom model), an alter uniformly among
   the m - 1 others (m: actors present), so an ordered pair (i, j) is
   chosen at rate rho / (m - 1).  RSiena (DependentVariable::
   calculateRates(), NetworkVariable::calculateModelTypeBProbabilities())
   gives each actor the basic rate lambda, chooses the actor and then the
   alter by these rates, with total rate (sum lambda_i)^2 - sum lambda_i^2
   = m (m - 1) lambda^2, so a pair at rate lambda^2.  The two agree with
   lambda^2 = rho / (m - 1).  With ratecov() both use actor rates
   lambda * w_i, w_i = exp(ratecoef * x_i), and rho = lambda^2 (n - 1)
   (saom_sim.c), so the same conversion holds with m = n.

   Reported rate:
     unconditional estimation: lambda = sqrt(rho / (m - 1)), the basic
       rate parameter RSiena estimates; its SE by the delta method,
       se(lambda) = se(rho) / (2 sqrt(rho (m - 1)));
     conditional estimation: RSiena reports the mean phase-3 time taken
       at basic rate 1 to reach the observed distance (terminateFRAN(),
       z$rate = colMeans(z$ntim)).  At basic rate 1 pairs occur at rate
       1, in nwsaom's conditional simulation (rho = 1) at rate 1/(m - 1),
       so RSiena's time is nwsaom's time / (m - 1): rate and SD are
       divided by m - 1.  This is on the scale of lambda^2, not lambda
       (RSiena's own convention for these model types: the time at basic
       rate 1 equals lambda^2), so conditional and unconditional rates of
       a symmetric model are not directly comparable, in RSiena as here.
   The convergence t-ratio of the rate is scale-free and unchanged; the
   per-actor rate rho is kept in fit.rate_actor. */
real scalar SaomSymRateScale(struct SaomNetCtx scalar C) {
	return((C.hasratecov ? C.n : C.npresentPd[1]) - 1)
}

void SaomSymRateToRSiena(struct SaomFit scalar fit, struct SaomNetCtx scalar C, real scalar p) {
	real scalar m1, rho, d

	m1 = SaomSymRateScale(C)
	if (fit.cond) {
		fit.rate = fit.rate / m1
		fit.rate_se = fit.rate_se / m1
	}
	else {
		rho = fit.rate
		d = 1 / (2 * sqrt(rho * m1))
		fit.rate = sqrt(rho / m1)
		fit.rate_se = fit.rate_se * d
		fit.Vfull[p+1, .] = fit.Vfull[p+1, .] :* d
		fit.Vfull[., p+1] = fit.Vfull[., p+1] :* d
	}
}

/* Conditional counterpart of SaomNetReplicate() (RSiena's conditional
   estimation, C.cond == 1): every period is simulated at rate 1 until the
   distance from its starting observation reaches the observed distance;
   `par' = (theta, [ratecoef]); the elapsed times go to `tim' (1 x P). */
void SaomNetReplicateCond(struct SaomNetCtx scalar C, class SaomModel scalar M,
	real rowvector par, real scalar want_score, real rowvector dev, real rowvector sco,
	real rowvector tim, | real matrix devp, real matrix scop) {

	struct SaomCountedResult scalar cres
	struct SaomScoredResult scalar sres
	class SaomGraph scalar Gwork
	real rowvector theta, stat, fnarg
	real colvector pres, presNat
	real matrix rcattr
	real matrix mdy, dm
	real scalar pd, p, P, ct, K, wantp
	real rowvector scpd
	real rowvector ratecoef, rcstat, rcscore, rcix

	p = C.p
	P = C.P
	theta = par[1..p]
	K = C.hasratecov
	rcix = (K ? (C.ptot-K+1)..C.ptot : J(1, 0, 0))
	ratecoef = (K ? par[rcix] : 0)
	rcattr = (K ? C.ratecovattr : J(0, 1, 0))
	fnarg = (C.hasnetgate ? C.fntype : J(1, 0, 0))
	dev = J(1, C.ptot, 0)
	sco = J(1, C.ptot, 0)
	tim = J(1, P, 0)
	wantp = (args() >= 7)
	if (wantp) {
		devp = J(P, C.ptot, 0)
		scop = J(P, C.ptot, 0)
	}
	scpd = J(1, p, 0)
	for (pd=1; pd<=P; pd++) {
		if (C.hastv) SaomTVSync(M, pd)
		ct = C.targetRate[pd]
		pres = C.presentPd[., pd]
		presNat = (C.haspresent ? pres : J(0, 1, 0))
		dm = (C.hasmiss ? *C.missMaskPd[pd] : J(0, 0, 0))
		rcstat = J(1, max((K, 1)), 0)
		rcscore = J(1, max((K, 1)), 0)
		Gwork = SaomGraph()
		if (C.use_native) {
			mdy = J(0, 2, 0)
			if (C.hasmiss) {
				mdy = select(C.missDyadsPd[., 2..3], C.missDyadsPd[., 1] :== pd)
				if (rows(mdy) == 0) mdy = J(0, 2, 0)
			}
			if (C.hasratecov) {
				SaomCopyGraph(*C.Gwaves[pd], Gwork)
				cres = SaomSimulateIntervalNative(Gwork, M, C.cfg, theta, 1, 1, want_score, mdy, presNat, C.symtype, rcattr, ratecoef, ct)
				rcstat = SaomCovariateDifferingSum(*C.Gwaves[pd], Gwork, C.ratecovattr, (C.hasmiss ? *C.missMaskPd[pd] : J(0, 0, 0)))
				if (want_score) rcscore = cres.rcscore
			}
			else cres = SaomSimulateIntervalNative(*C.Gwaves[pd], M, C.cfg, theta, 1, 0, want_score, mdy, presNat, C.symtype, rcattr, 0, ct)
			stat = cres.stat
			tim[pd] = cres.t
			if (want_score) scpd = cres.score
		}
		else {
			SaomCopyGraph(*C.Gwaves[pd], Gwork)
			if (want_score) {
				if (C.hasratecov) sres = SaomSimIntScoredRateCov(Gwork, M, theta, 1, C.ratecovattr, ratecoef, pres, fnarg, ct, dm)
				else sres = SaomSimulateIntervalScored(Gwork, M, theta, 1, pres, fnarg, (C.hasstructural ? C.structural : J(0, 0, 0)), ct, dm)
				scpd = sres.score
				if (C.hasratecov) rcscore = sres.rcscore
				tim[pd] = sres.t
			}
			else {
				if (C.hasratecov) cres = SaomSimIntCountedRateCov(Gwork, M, theta, 1, C.ratecovattr, ratecoef, pres, fnarg, ct, dm)
				else cres = SaomSimulateIntervalCounted(Gwork, M, theta, 1, pres, fnarg, (C.hasstructural ? C.structural : J(0, 0, 0)), ct, dm)
				tim[pd] = cres.t
			}
			stat = (C.hasmiss ? SaomMaskedStatistic(Gwork, M, *C.missMaskPd[pd]) : M.full_statistic(Gwork))
			if (C.hasnetgate) stat = SaomNetworkPatchEndowCreation(M, C.fntype, stat, *C.Gwaves[pd], Gwork, (C.hasmiss ? *C.missMaskPd[pd] : J(0, 0, 0)))
			if (C.hasratecov) rcstat = SaomCovariateDifferingSum(*C.Gwaves[pd], Gwork, C.ratecovattr, (C.hasmiss ? *C.missMaskPd[pd] : J(0, 0, 0)))
		}
		dev[1..p] = dev[1..p] + (stat - C.target[pd, .])
		if (want_score) sco[1..p] = sco[1..p] + scpd
		if (wantp) {
			devp[pd, 1..p] = stat - C.target[pd, .]
			if (want_score) scop[pd, 1..p] = scpd
		}
		if (K) {
			dev[rcix] = dev[rcix] + (rcstat - C.targetRateCov[pd,.])
			if (want_score) sco[rcix] = sco[rcix] + rcscore
			if (wantp) {
				devp[pd, rcix] = rcstat - C.targetRateCov[pd,.]
				if (want_score) scop[pd, rcix] = rcscore
			}
		}
	}
}

/* K replicates at `par': K x ptot deviations `Z' and scores `S'. */
void SaomNetSimMany(struct SaomNetCtx scalar C, class SaomModel scalar M,
	real rowvector par, real scalar K, real scalar want_score, real matrix Z, real matrix S) {

	real matrix out, devp, scop
	real rowvector dev, sco, tim, rcc
	real scalar k, pd, p, b, doper, doperb, useint, bint

	p = C.p
	Z = J(K, C.ptot, 0)
	S = J(K, C.ptot, 0)
	doper = (C.wantper & want_score)
	if (doper) {
		C.Zper = J(K, C.P * C.ptot, 0)
		C.Sper = J(K, C.P * C.ptot, 0)
	}
	rcc = (C.hasratecov ? par[(C.ptot-C.hasratecov+1)..C.ptot] : J(1, 0, 0))
	if (C.cond) {
		// conditional: the elapsed times are kept in C.lastT (K x P); the
		// rate estimate is their mean over phase 3 (RSiena terminateFRAN())
		C.lastT = J(K, C.P, 0)
		if (C.use_batch) {
			doperb = doper & C.perok
			out = SaomBatchRun(C.P, p, 0, par[1..p], J(1, 0, 0), J(1, C.P, 1), J(1, 0, 0), C.targetRate, K, want_score, 2, rcc, doperb)
			Z[., 1..p] = out[., 1..p] :- colsum(C.target)
			if (want_score) S[., 1..p] = out[., (p+1)..(2*p)]
			for (pd=1; pd<=C.P; pd++) C.lastT[., pd] = out[., 2*p + 7*(pd-1) + 7]
			if (C.hasratecov) SaomBatchRateCovCols(C, out, 2*p + 7*C.P, want_score, Z, S)
			if (doperb) SaomBatchPerPeriod(C, out, par, 1)
			else if (doper) {
				C.Zper = Z
				C.Sper = S
			}
			SaomCondTimeCheck(C.lastT)
			return
		}
		for (k=1; k<=K; k++) {
			if (doper) SaomNetReplicateCond(C, M, par, want_score, dev, sco, tim, devp, scop)
			else SaomNetReplicateCond(C, M, par, want_score, dev, sco, tim)
			Z[k,.] = dev
			S[k,.] = sco
			C.lastT[k,.] = tim
			if (doper) {
				C.Zper[k,.] = rowshape(devp, 1)
				C.Sper[k,.] = rowshape(scop, 1)
			}
		}
		SaomCondTimeCheck(C.lastT)
		return
	}
	if (C.use_batch) {
		doperb = doper & C.perok
		// structural rate effects change during the period: the rate score's compensator is the plugin's time integral of the total rate (protocol 72)
		// Mata's & does not short-circuit: the plugin probe (a file-system lookup of the plugin) must only run when the rest holds,
		// not once per Robbins-Monro iteration
		useint = 0
		if (C.hasratecov) if (cols(SaomSRTypes()) > 0) if (want_score) useint = (SaomNativePluginVersion() >= 72)
		if (C.settings) {
			SaomSettingsSimMany(C, par, K, want_score, doperb, Z, S)
			return
		}
		out = SaomBatchRun(C.P, p, 0, par[1..p], J(1, 0, 0), par[(p+1)..(p+C.P)], J(1, 0, 0), J(1, 0, 0), K, want_score, 0, rcc, doperb, useint)
		Z[., 1..p] = out[., 1..p] :- colsum(C.target)
		if (want_score) S[., 1..p] = out[., (p+1)..(2*p)]
		bint = 2*p + 6*C.P + 2*C.hasratecov + (doperb ? C.P * (2*p + 2*C.hasratecov) : 0)
		for (pd=1; pd<=C.P; pd++) {
			b = 2*p + 6*(pd-1)
			Z[., p+pd] = out[., b+1] :- C.targetRate[pd]
			if (want_score) S[., p+pd] = out[., b+3] / par[p+pd] :- (useint ? out[., bint + 2*pd - 1] : SaomActiveRate(C, par, pd))
		}
		if (C.hasratecov) SaomBatchRateCovCols(C, out, 2*p + 6*C.P, want_score, Z, S)
		if (doperb) SaomBatchPerPeriod(C, out, par, 0, useint, bint)
		else if (doper) {
			C.Zper = Z
			C.Sper = S
		}
		return
	}
	for (k=1; k<=K; k++) {
		if (doper) SaomNetReplicate(C, M, par, want_score, dev, sco, devp, scop)
		else SaomNetReplicate(C, M, par, want_score, dev, sco)
		Z[k,.] = dev
		S[k,.] = sco
		if (doper) {
			C.Zper[k,.] = rowshape(devp, 1)
			C.Sper[k,.] = rowshape(scop, 1)
		}
	}
}

/* ===================================================================
   RSiena's settings model (createSettings(data, "net")). Each ego step is of one of two types, drawn with probability rate_s / (rate_u + rate_p):
   a universal step (one other actor drawn uniformly, the tie is created or the step is void) or a primary-setting step (the ego chooses among the
   actors at distance one or two of the current network, a tie to one of them changes). There is one rate parameter per setting and period and no
   basic rate. The statistic of a setting rate is the setting distance: each dyad that differs between the start network and the end network counts
   for the universal setting and, when the dyad lies in the primary setting of the start network, also for the primary setting
   (StatisticCalculator::calcDifferences()); the score is the number of steps of that type over the rate minus the number of actors.
   The plugin returns the two distances and the two step counts in the netdist, behdist, stepsNet and stepsBeh columns of every period.
   Parameter order: theta, then per period the universal and the primary rate.
   =================================================================== */
real scalar SaomSettingsOn() {
	pointer(real scalar) scalar ps
	ps = findexternal("__nwsaom_settings")
	if (ps == NULL) return(0)
	return(*ps == 1)
}

/* the setting distances (universal, primary) between two observed waves */
real rowvector SaomSettingsTargets(class SaomGraph scalar G1, class SaomGraph scalar G2) {
	real matrix t1, t2, nb
	real scalar k, cu, cp, n

	n = G1.n
	// the primary setting of the start network: undirected neighbours and their neighbours
	nb = J(n, n, 0)
	t1 = G1.all_ties()
	for (k=1; k<=rows(t1); k++) {
		nb[t1[k,1], t1[k,2]] = 1
		nb[t1[k,2], t1[k,1]] = 1
	}
	t2 = G2.all_ties()
	cu = 0
	cp = 0
	for (k=1; k<=rows(t1); k++) {
		if (!G2.has_edge(t1[k,1], t1[k,2])) {
			cu++
			cp = cp + SaomSettingsInPrim(nb, t1[k,1], t1[k,2])
		}
	}
	for (k=1; k<=rows(t2); k++) {
		if (!G1.has_edge(t2[k,1], t2[k,2])) {
			cu++
			cp = cp + SaomSettingsInPrim(nb, t2[k,1], t2[k,2])
		}
	}
	return((cu, cp))
}

/* 1 if j is a neighbour of i or shares a neighbour with i (the primary setting of i) in the 0/1 symmetric matrix nb */
real scalar SaomSettingsInPrim(real matrix nb, real scalar i, real scalar j) {
	if (nb[i, j]) return(1)
	return(any(nb[i, .] :& nb[j, .]))
}

/* K replicates at par (unconditional, settings): the deviations and scores of the K x ptot matrices */
void SaomSettingsSimMany(struct SaomNetCtx scalar C, real rowvector par, real scalar K, real scalar want_score, real scalar doperb,
	real matrix Z, real matrix S) {
	real matrix out
	real rowvector ru, rp
	real scalar p, pd, b, bb, blk, doper

	p = C.p
	ru = par[p + 1 :+ 2 * (0..(C.P-1))]
	rp = par[p + 2 :+ 2 * (0..(C.P-1))]
	doper = (C.wantper & want_score)
	out = SaomBatchRun(C.P, p, 0, par[1..p], J(1, 0, 0), ru, rp, J(1, 0, 0), K, want_score, 0, J(1, 0, 0), doperb)
	Z[., 1..p] = out[., 1..p] :- colsum(C.target)
	if (want_score) S[., 1..p] = out[., (p+1)..(2*p)]
	for (pd=1; pd<=C.P; pd++) {
		b = 2*p + 6*(pd-1)
		Z[., p+2*pd-1] = out[., b+1] :- C.targetSet[2*pd-1]
		Z[., p+2*pd] = out[., b+2] :- C.targetSet[2*pd]
		if (want_score) {
			S[., p+2*pd-1] = out[., b+3] / ru[pd] :- C.npresentPd[pd]
			S[., p+2*pd] = out[., b+4] / rp[pd] :- C.npresentPd[pd]
		}
	}
	if (doperb) {
		for (pd=1; pd<=C.P; pd++) {
			blk = (pd-1) * C.ptot
			b = 2*p + 6*C.P + 2*p*(pd-1)
			C.Zper[., blk :+ (1..p)] = out[., b :+ (1..p)] :- C.target[pd, .]
			C.Sper[., blk :+ (1..p)] = out[., (b + p) :+ (1..p)]
			bb = 2*p + 6*(pd-1)
			C.Zper[., blk + p + 2*pd - 1] = out[., bb+1] :- C.targetSet[2*pd-1]
			C.Zper[., blk + p + 2*pd] = out[., bb+2] :- C.targetSet[2*pd]
			C.Sper[., blk + p + 2*pd - 1] = out[., bb+3] / ru[pd] :- C.npresentPd[pd]
			C.Sper[., blk + p + 2*pd] = out[., bb+4] / rp[pd] :- C.npresentPd[pd]
		}
	}
	else if (doper) {
		C.Zper = Z
		C.Sper = S
	}
}

/* per-period deviations and scores from the batch output (protocol 18, appended after the summed columns):
   C.Zper / C.Sper, period pd in columns (pd-1)*ptot+1..pd*ptot */
void SaomBatchPerPeriod(struct SaomNetCtx scalar C, real matrix out, real rowvector par, real scalar cond, | real scalar useint, real scalar bint) {
	real scalar pd, kk, p, P, nrc, W0, wper, blk, b, bb
	real rowvector ie, ic

	p = C.p
	P = C.P
	nrc = C.hasratecov
	W0 = 2*p + (cond ? 7 : 6)*P + 2*nrc
	wper = 2*p + 2*nrc
	for (pd=1; pd<=P; pd++) {
		blk = (pd-1) * C.ptot
		b = W0 + wper*(pd-1)
		ie = (1..p)
		ic = blk :+ ie
		C.Zper[., ic] = out[., b :+ ie] :- C.target[pd, .]
		C.Sper[., ic] = out[., (b + p) :+ ie]
		if (!cond) {
			bb = 2*p + 6*(pd-1)
			C.Zper[., blk + p + pd] = out[., bb+1] :- C.targetRate[pd]
			C.Sper[., blk + p + pd] = out[., bb+3] / par[p+pd] :- (args() >= 6 ? (useint ? out[., bint + 2*pd - 1] : SaomActiveRate(C, par, pd)) : SaomActiveRate(C, par, pd))
		}
		for (kk=1; kk<=nrc; kk++) {
			C.Zper[., blk + C.ptot - nrc + kk] = out[., b + 2*p + 2*kk - 1] :- C.targetRateCov[pd, kk]
			C.Sper[., blk + C.ptot - nrc + kk] = out[., b + 2*p + 2*kk]
		}
	}
}

/* the batch path's ratecov() columns: per covariate the summed statistic
   and score after column `base' */
void SaomBatchRateCovCols(struct SaomNetCtx scalar C, real matrix out, real scalar base,
	real scalar want_score, real matrix Z, real matrix S) {
	real scalar kk, K, c0
	K = C.hasratecov
	c0 = C.ptot - K
	for (kk=1; kk<=K; kk++) {
		Z[., c0+kk] = out[., base + 2*kk - 1] :- colsum(C.targetRateCov[., kk])
		if (want_score) S[., c0+kk] = out[., base + 2*kk]
	}
}

/* the rate score's compensator: steps/rate minus this (the total rate
   divided by the rate), as in SaomNetReplicate() */
real scalar SaomActiveRate(struct SaomNetCtx scalar C, real rowvector par, real scalar pd) {
	real scalar active, K
	real rowvector ratecoef
	K = C.hasratecov
	if (!K) return(C.npresentPd[pd])
	ratecoef = par[(C.ptot-K+1)..C.ptot]
	if (C.hastimed) {
		if (C.symtype >= 1 & C.symtype <= 3) return(SaomTimedIntegralSym(C, pd, exp(C.ratecovattr * ratecoef')))
		return(SaomTimedIntegral(C, pd, exp(C.ratecovattr * ratecoef')))
	}
	active = sum(exp(C.ratecovattr * ratecoef') :* (C.presentPd[., pd] :!= 0))
	if (C.symtype >= 1 & C.symtype <= 3) active = (active^2 - sum(exp(2 :* (C.ratecovattr * ratecoef')) :* (C.presentPd[., pd] :!= 0))) / (C.n - 1)
	return(active)
}

/* SaomDolbyCoef(): RSiena's Dolby option (dolby = TRUE, the default; phase1.2 in R/phase1.r). For each
   statistic, the coefficient of its regression on its own score over the phase-1 simulations,
   cov(Zdev[.,k], Zsco[.,k]) / var(Zsco[.,k]); 0 where either has no variation. Phase 2 subtracts
   coefficient times score from each simulated deviation, which removes noise without changing its mean
   (a score has expectation 0). */
real rowvector SaomDolbyCoef(real matrix Zdev, real matrix Zsco) {
	real rowvector b
	real scalar k, vs, vz
	real matrix V
	b = J(1, cols(Zdev), 0)
	if (rows(Zdev) < 2 | cols(Zsco) != cols(Zdev)) return(b)
	for (k=1; k<=cols(Zdev); k++) {
		V = variance((Zdev[., k], Zsco[., k]))
		vz = V[1,1]
		vs = V[2,2]
		if (vs > 0 & vz > 0 & vs < . & vz < .) {
			b[k] = V[2,1] / vs
			if (b[k] >= .) b[k] = 0
		}
	}
	return(b)
}

/* One simulation at `par' for SaomPhase1FD(): deviations only, 1 x ptot. coev = 0: the SaomRMCore() callback
   `simfn'; coev = 1: SaomCoevSimMany() with the models M and Mbeh. */
void _SaomFDSim(real scalar coev, transmorphic C, pointer(function) scalar simfn, transmorphic M, transmorphic Mbeh,
	real rowvector par, real matrix Z) {
	real matrix S
	if (coev) SaomCoevSimMany(C, M, Mbeh, par, 1, 0, Z, S)
	else (*simfn)(C, par, 1, 0, Z, S)
}

/* SaomPhase1FD(): RSiena's phase 1 with finite differences (phase1.1, phase1.2 and FiniteDifferences in
   R/phase1.r). RSiena runs it when the score-function estimate of the derivative matrix still has a
   non-positive diagonal element for a free parameter after phase 1 has been doubled up to at least 200
   simulations (CalculateDerivative). Each of the K iterations simulates once at `par' and once at
   par + eps[i] * e_i for each free parameter i, all with the same random numbers (RSiena reuses the stored
   seed, fromFiniteDiff = TRUE; here Stata's RNG state is restored, from which the simulation draws its seed).
   The derivative D[j,i] (statistic j, parameter i, as SaomJacobianPerPeriod()) is the mean of the difference
   quotients. eps is RSiena's epsilon: min(0.1, scale) = 0.1 for an effect, 0.1 * theta for a rate. After the
   first 10 iterations, a free coordinate whose own statistic changed (by more than 1e-6) in fewer than 5 of
   them gets a larger epsilon (times 10, or sqrt(10) with 3 to 4 changes; times 3 or 2 for a rate; kept
   between 0.01 and 10) and phase 1 starts again, at most 4 times; the 5th time it goes on with the new
   epsilon, as RSiena does. Zdev returns the K deviations at `par'. */
real matrix SaomPhase1FD(real scalar coev, transmorphic C, pointer(function) scalar simfn, transmorphic M,
	transmorphic Mbeh, real rowvector par, real scalar K, real rowvector israte, real rowvector fixed,
	real matrix Zdev, real scalar trace) {
	real matrix D, Zb, Zi
	real rowvector eps, npos, parI
	real scalar ptot, k, i, rep, again
	string scalar st0, st1

	ptot = cols(par)
	eps = J(1, ptot, 0.1)
	for (i=1; i<=ptot; i++) if (israte[i]) eps[i] = 0.1 * par[i]
	rep = 0
	while (1) {
		D = J(ptot, ptot, 0)
		Zdev = J(K, ptot, 0)
		npos = J(1, ptot, 0)
		again = 0
		for (k=1; k<=K; k++) {
			st0 = rngstate()
			_SaomFDSim(coev, C, simfn, M, Mbeh, par, Zb)
			st1 = rngstate()
			Zdev[k,.] = Zb[1,.]
			for (i=1; i<=ptot; i++) {
				if (fixed[i]) continue
				parI = par
				parI[i] = par[i] + eps[i]
				rngstate(st0)
				_SaomFDSim(coev, C, simfn, M, Mbeh, parI, Zi)
				if (k <= 10 & abs(Zi[1,i] - Zb[1,i]) > 1e-6) npos[i] = npos[i] + 1
				D[.,i] = D[.,i] + (Zi[1,.] - Zb[1,.])' / eps[i]
			}
			rngstate(st1)
			if (k == 10) {
				for (i=1; i<=ptot; i++) {
					if (fixed[i] | npos[i] >= 5) continue
					if (npos[i] <= 2) eps[i] = (israte[i] ? 3 : 10) * eps[i]
					else eps[i] = (israte[i] ? 2 : sqrt(10)) * eps[i]
					eps[i] = max((min((eps[i], 10)), 0.01))
					again = 1
				}
				if (trace & again) {
					printf("{p 0 2 2}TRACE phase 1, finite differences: epsilon enlarged (%f){p_end}\n", rep + 1)
					eps
				}
				if (again & rep < 4) break
				again = 0
			}
		}
		if (!again) break
		rep++
	}
	return(D / K)
}

/* SaomRMCore() callback: K replicates at `par' */
void SaomNetSimManyCB(struct SaomNetCtx scalar C, real rowvector par, real scalar K,
	real scalar want_score, real matrix Z, real matrix S, | real matrix Zp, real matrix Sp) {
	C.wantper = (args() >= 8)
	SaomNetSimMany(C, *C.Mp, par, K, want_score, Z, S)
	if (C.wantper & want_score) {
		Zp = C.Zper
		Sp = C.Sper
	}
	else if (args() >= 8) {
		Zp = Z
		Sp = S
	}
	C.wantper = 0
}

struct SaomNetFit {
	real rowvector par		// theta, rates, ratecoef
	real rowvector tratio		// = tconv (kept for the wrappers' field names)
	real rowvector tconv		// mean/sd, 1 x ptot
	real scalar tconvMax
	real matrix Vfull
	real matrix theta_path		// nsub x p
	real rowvector rmfixed		// 1 x ptot
	real matrix T			// conditional estimation: phase-3 times, K3 x P
}

/* RSiena's derivative matrix (R/phase1.r derivativeFromScoresAndDeviations()): the sum over periods of the
   covariance of that period's scores and deviations; Zp, Sp are K x (nper*ptot), period pd in columns
   (pd-1)*ptot+1..pd*ptot. (Not the covariance of the period sums, which adds the cross-period covariances,
   zero in expectation but noise in a sample.) */
real matrix SaomJacobianPerPeriod(real matrix Zp, real matrix Sp, real scalar nper, real scalar ptot) {
	real matrix D, Zb, Sb
	real scalar pd, K

	K = rows(Zp)
	D = J(ptot, ptot, 0)
	for (pd=1; pd<=nper; pd++) {
		Zb = Zp[., ((pd-1)*ptot+1)..(pd*ptot)]
		Sb = Sp[., ((pd-1)*ptot+1)..(pd*ptot)]
		D = D + ((Zb :- mean(Zb))' * (Sb :- mean(Sb))) / K
	}
	return(D)
}

/* SaomTconvMaxFree(): RSiena's overall maximum convergence ratio over the parameters that are not fixed,
   sqrt(m' S^-1 m) on the free rows/columns. Index vectors, not select(): select() of a 1 x 1 matrix with a 1 x 1
   mask cannot tell rows from columns, and a model with one parameter, fixed, failed with r(3200). 0 when every
   parameter is fixed. */
real scalar SaomTconvMaxFree(real rowvector m3, real matrix S3, real rowvector fixed) {
	real rowvector idx
	real scalar k
	idx = J(1, 0, .)
	for (k=1; k<=cols(fixed); k++) if (!fixed[k]) idx = idx, k
	if (cols(idx) == 0) return(0)
	return(sqrt(max((m3[idx] * invsym(S3[idx, idx]) * m3[idx]', 0))))
}

/* SaomRMCore: the three-phase Robbins-Monro algorithm (see the header
   comment above SaomNetCtx) over a parameter vector whose first `p'
   entries are effects. `simfn' simulates K replicates at a parameter
   vector: (*simfn)(C, par, K, want_score, Z, S) fills K x ptot
   deviations Z and scores S. `israte' flags rate parameters (positivity
   rule), `bounded' the parameters thetaBound applies to. Used by
   SaomEstimateNet() and SaomEstimateRMCoevNetNet(). */
struct SaomNetFit scalar SaomRMCore(transmorphic C, pointer(function) scalar simfn,
	real rowvector par0, real scalar p, real rowvector israte, real rowvector bounded,
	real scalar K0, real scalar K3, real scalar firstg) {

	struct SaomNetFit scalar fit
	real matrix Zdev, Zsco, Dhat, DhatDec, Dinv, DinvOrig, DinvDec, msf, sfinvcov, Z1, S1, Z3, S3, Sc3, Dhat3, Zp1, Sp1, Zp3, Sp3
	real rowvector par, par1, dev, prevdev, prod0, prod1, ac, stdcap, thav, fchange, changestep, thprev, m3
	real rowvector rmfixed, rmfixedDec, userfix, fm
	real scalar ptot, k, nsub, subphase, gain, reduceg, n2min0, maxRatio, thavn, nit, maxacor, minacor, reprun
	real scalar nfree
	real rowvector fx, dolby
	real scalar attempt, diverged, kp1, trace, findiff
	real rowvector n2minimum, n2maximum

	ptot = cols(par0)
	trace = (strtoreal(st_global("NWSAOM_TRACE")) == 1)

	// user-fixed parameters (the fix() option, RSiena's fix = TRUE): kept at their starting values, never updated,
	// no standard error; the decoupled derivative matrix is used from the start
	userfix = J(1, ptot, 0)
	if (findexternal("__nwsaom_fixmask") != NULL) {
		fm = *findexternal("__nwsaom_fixmask")
		if (cols(fm) <= ptot) userfix[1..cols(fm)] = fm
	}

	// --- Phase 1: Jacobian by the score-function method. As RSiena (CalculateDerivative in phase1.r): if the
	// diagonal of the derivative matrix has a non-positive element for a free parameter, a new phase 1 of twice
	// the length is run while phase 1 has fewer than 200 replicates, and then a phase 1 of the same length with
	// finite differences (SaomPhase1FD(); without the Dolby correction, as in RSiena, where it needs scores).
	// A parameter whose diagonal element is still not positive after that is fixed (below).
	// phase-1 length: k0(), or RSiena's default max(50, 7 + 3 * #parameters) (robmon.r, with dolby)
	kp1 = (K0 > 0 ? K0 : max((50, 7 + 3 * ptot)))
	findiff = 0
	while (1) {
		(*simfn)(C, par0, kp1, 1, Zdev, Zsco, Zp1, Sp1)
		Dhat = SaomJacobianPerPeriod(Zp1, Sp1, cols(Zp1) / ptot, ptot)
		// an estimator may replace entries of the derivative matrix by analytic ones (the SDE parameters of a continuous behavior, as RSiena's updateDerivativeSde())
		if (findexternal("__nwsaom_rm_dhook") != NULL) Dhat = (*(*findexternal("__nwsaom_rm_dhook")))(C, par0, Dhat)
		if (any(select(diagonal(Dhat)', !userfix) :<= 0)) {
			if (kp1 < 200) {
				kp1 = kp1 * 2
				continue
			}
			findiff = 1
			printf("{txt}{p 0 2 2}note: the derivative estimate of phase 1 had a non-positive diagonal element after %f simulations; phase 1 was run again with finite differences, as RSiena does.{p_end}\n", kp1)
			Dhat = SaomPhase1FD(0, C, simfn, ., ., par0, kp1, israte, userfix, Zdev, trace)
		}
		break
	}
	if (trace) {
		printf("TRACE phase 1: replicates %f%s, diag(Dhat) =", kp1, (findiff ? " (finite differences)" : ""))
		diagonal(Dhat)'
		printf("TRACE mean(Zdev) =")
		mean(Zdev)
	}
	rmfixedDec = J(1, ptot, 0)
	DhatDec = Dhat
	for (k=1; k<=ptot; k++) {
		if (Dhat[k,k] <= 0 | userfix[k]) {
			rmfixedDec[k] = 1
			DhatDec[k,.] = J(1, ptot, 0)
			DhatDec[.,k] = J(ptot, 1, 0)
			DhatDec[k,k] = 1
		}
	}
	DinvOrig = luinv(0.8 * Dhat + 0.2 * diag(diagonal(Dhat)))		// not symmetric: luinv, not invsym
	DinvDec = luinv(0.8 * DhatDec + 0.2 * diag(diagonal(DhatDec)))
	msf = variance(Zdev)
	// RSiena's Dolby option (dolby = TRUE, phase1.2): in phase 2 each statistic is corrected by its regression on
	// its own score, with the coefficients estimated from the phase-1 simulations (none after a phase 1 with
	// finite differences, which has no scores)
	dolby = (findiff ? J(1, ptot, 0) : SaomDolbyCoef(Zdev, Zsco))

	// quasi-Newton step after phase 1 (RSiena's phase1.2): half of firstg
	// times the full step, scaled down so that no parameter moves by more
	// than 1, and a rate by at most half its value
	par1 = (DinvOrig * mean(Zdev)')' * (0.5 * firstg)
	if (hasmissing(par1)) par1 = J(1, ptot, 0)
	if (max(abs(par1)) > 1) par1 = par1 / max(abs(par1))
	for (k=1; k<=ptot; k++) if (israte[k] & par1[k] >= par0[k]) par1[k] = 0.5 * par0[k]
	par1 = par0 - par1

	// --- Phase 2: multi-subphase Robbins-Monro
	nsub = 4
	reduceg = 0.5
	n2min0 = max((5, 7 + ptot))
	n2minimum = J(1, nsub, 0)
	n2maximum = J(1, nsub, 0)
	n2minimum[1] = trunc(n2min0 * 2.52)
	n2maximum[1] = n2minimum[1] + 200
	for (k=2; k<=nsub; k++) {
		n2minimum[k] = trunc(n2minimum[k-1] * 2.52)
		n2maximum[k] = n2minimum[k] + 200
	}

	attempt = (any(userfix) ? 2 : 1)
	while (1) {
		if (attempt == 1) {
			Dinv = DinvOrig
			rmfixed = J(1, ptot, 0)
		}
		else {
			// the plain attempt diverged: retry with the parameters whose
			// derivative estimate is non-positive FIXED at their starting
			// values, as RSiena does (phase1.r: decoupled from the others,
			// never updated, excluded from thetaBound)
			Dinv = DinvDec
			rmfixed = rmfixedDec
			for (k=1; k<=ptot; k++) {
				if (rmfixed[k] & !userfix[k]) printf("{txt}note: parameter %f of the Robbins-Monro estimation has a non-positive derivative estimate (%9.6f) and could not be estimated on this data; as RSiena does (R/phase1.r), it is kept fixed at its starting value (standard error 0). The other parameters are estimated.\n", k, Dhat[k,k])
			}
		}
		stdcap = J(1, ptot, 1)
		for (k=1; k<=ptot; k++) {
			stdcap[k] = 1 / sqrt(max((Dinv[k,.] * msf * Dinv[k,.]', 0)))
			if (stdcap[k] > 1) stdcap[k] = 1
		}
		// the truncation uses the free parameters only (RSiena: sf.invcov over !fixed)
		nfree = sum(!rmfixed)
		if (nfree > 0) {
			fx = selectindex(!rmfixed)
			sfinvcov = invsym(msf[fx, fx] + 0.0001 * I(nfree))
		}

		par = par1
		for (k=1; k<=ptot; k++) if (rmfixed[k]) par[k] = par0[k]
		fit.theta_path = J(nsub, p, 0)
		gain = firstg
		diverged = 0
		for (subphase=1; subphase<=nsub; subphase++) {
			// RSiena's proc2subphase: a subphase whose deviations oscillate
			// (an autocorrelation below -0.8 after 50 iterations) ends early
			// and is run again from the current values, with the same gain,
			// up to maxrepeatsubphase = 4 runs in all
			reprun = 0
			while (1) {
			reprun = reprun + 1
			thav = par
			thavn = 1
			prod0 = J(1, ptot, 0)
			prod1 = J(1, ptot, 0)
			prevdev = J(1, ptot, 0)
			nit = 0
			maxacor = 1
			minacor = 1
			while (1) {
				nit = nit + 1
				(*simfn)(C, par, 1, 1, Z1, S1)
				dev = Z1[1,.] - dolby :* S1[1,.]

				// autocorrelation on the raw deviation, odd/even pairs (phase2.r)
				if (mod(nit,2) == 1) prevdev = dev
				else {
					prod0 = prod0 + dev:^2
					prod1 = prod1 + dev:*prevdev
				}
				// Mahalanobis truncation
				maxRatio = (nfree > 0 ? sqrt((dev[fx] * sfinvcov * dev[fx]') / nfree) : 1)
				if (maxRatio > 5 & maxRatio > 0) dev = 5 * dev / maxRatio
				// double averaging: the step uses the cumulative deviation
				if (nit == 1) changestep = dev
				else changestep = changestep + dev
				fchange = gain * ((changestep * Dinv') :* stdcap) :* (1 :- rmfixed)

				// positivity of the rates (RSiena's posj): a step that would take a rate below 0 goes to half of its average
				for (k=1; k<=ptot; k++) if (israte[k] & fchange[k] > thav[k] / thavn) fchange[k] = 0.5 * thav[k] / thavn
				thprev = par
				par = (thav / thavn) - fchange
				thav = thav + par
				thavn = thavn + 1
				if (trace) if (nit <= 3 | mod(nit, 25) == 0) {
					printf("TRACE sub %f it %f gain %5.3f par =", subphase, nit, gain)
					par
					printf("TRACE    dev =")
					dev
				}
				if (any(bounded :& !rmfixed)) if (max(abs(select(par, bounded :& !rmfixed))) > 50) {
					diverged = 1
					break
				}

				if (nit >= 2) {
					ac = J(1, ptot, -1)
					for (k=1; k<=ptot; k++) if (prod0[k] > 1e-12) ac[k] = prod1[k] / prod0[k]
					// as RSiena, over the free parameters only
					maxacor = -99
					for (k=1; k<=ptot; k++) if (!rmfixed[k] & ac[k] > maxacor) maxacor = ac[k]
					// the smallest autocorrelation of the free parameters, as RSiena's minacor (values of -1, no variation, left out)
					minacor = 1
					for (k=1; k<=ptot; k++) if (!rmfixed[k] & ac[k] > -1 & ac[k] < minacor) minacor = ac[k]
				}
				if (nit >= n2maximum[subphase]) break
				if (nit >= n2minimum[subphase] & maxacor < 1e-10) break
				if (nit >= 50 & minacor < -0.8 & reprun < 4) break
			}
			if (diverged) break
			if (nit >= n2maximum[subphase] | maxacor < 1e-10 | reprun >= 4) break
			if (trace) printf("TRACE sub %f repeated after it %f (autocorrelation %5.3f)\n", subphase, nit, minacor)
			}
			if (diverged) break
			par = thav / thavn
			fit.theta_path[subphase, .] = par[1..p]
			gain = gain * reduceg
		}
		if (!diverged) break
		if (attempt >= 2) {
			SaomCheckThetaBound(select(par, bounded :& !rmfixed), 50)
			break
		}
		attempt = attempt + 1
	}
	fit.par = par
	fit.rmfixed = rmfixed

	// --- Phase 3: convergence check and sandwich covariance
	(*simfn)(C, par, K3, 1, Z3, Sc3, Zp3, Sp3)
	m3 = mean(Z3)
	S3 = variance(Z3)
	fit.tconv = J(1, ptot, 0)
	for (k=1; k<=ptot; k++) if (S3[k,k] > 1e-10) fit.tconv[k] = m3[k] / sqrt(S3[k,k])
	fit.tratio = fit.tconv
	if (max(rmfixed) == 0) fit.tconvMax = sqrt(max((m3 * invsym(S3) * m3', 0)))
	else fit.tconvMax = SaomTconvMaxFree(m3, S3, rmfixed)
	Dhat3 = SaomJacobianPerPeriod(Zp3, Sp3, cols(Zp3) / ptot, ptot)
	SaomDerivativeRule(Dhat3)
	SaomStoreScoreInputs(Dhat3, S3, m3, userfix, par, Zp3, Sp3)
	// a fixed parameter gets no standard error (0): decoupled Jacobian,
	// no variance
	for (k=1; k<=ptot; k++) {
		if (rmfixed[k]) {
			Dhat3[k,.] = J(1, ptot, 0)
			Dhat3[.,k] = J(ptot, 1, 0)
			Dhat3[k,k] = 1
			S3[k,.] = J(1, ptot, 0)
			S3[.,k] = J(ptot, 1, 0)
		}
	}
	Dinv = luinv(Dhat3)
	fit.Vfull = Dinv * S3 * Dinv'
	SaomCheckCovarianceFinite(fit.Vfull)
	return(fit)
}

struct SaomNetFit scalar SaomEstimateNet(struct SaomNetCtx scalar C, class SaomModel scalar M,
	real rowvector par0, real scalar K0, real scalar K3, real scalar firstg) {

	struct SaomNetFit scalar fit
	real rowvector israte

	C.Mp = &M
	israte = J(1, C.ptot, 0)
	if (C.settings) israte[(C.p+1)..(C.p+2*C.P)] = J(1, 2*C.P, 1)
	else if (!C.cond) israte[(C.p+1)..(C.p+C.P)] = J(1, C.P, 1)
	// thetaBound applies to the effects and ratecoef, not to the rates
	fit = SaomRMCore(C, &SaomNetSimManyCB(), par0, C.p, israte, 1 :- israte, K0, K3, firstg)
	// conditional: the rate of a period is the mean phase-3 time to reach
	// the observed distance, its reported standard error the standard
	// deviation of those times (RSiena's terminateFRAN(): z$rate <-
	// colMeans(z$ntim), z$vrate <- apply(z$ntim, 2, sd))
	if (C.cond) fit.T = C.lastT
	if (C.use_batch) SaomBatchCleanup()
	if (C.use_native) SaomNativeCleanupFrame()
	return(fit)
}

/* SaomCondRequested(): conditional estimation for the network-only
   wrappers when the Mata external __nwsaom_cond is 1 (set by nwsaom.ado:
   RSiena's default, off with the `unconditional' option); unset or 0 =
   unconditional (the default for direct Mata calls). */
real scalar SaomCondRequested(){
	pointer(real scalar) scalar pc
	pc = findexternal("__nwsaom_cond")
	if (pc == NULL) return(0)
	if (*pc == .) return(0)
	return(*pc != 0)
}

/* ===================================================================
   Joint estimation of several groups (RSiena's sienaGroupCreate() + siena07()).

   The actors of all groups are stacked (actor i of the data set belongs to group grp[i]); a wave network is block-diagonal.
   Group h has nW_h waves (any number >= 2, picked from the waves() list: row h of the matrix wl), so nW_h - 1 periods. The groups are
   glued one after the other: the estimator sees ONE chain of sum(nW_h - 1) + 1 "virtual waves" whose periods are the periods of group 1, then
   of group 2, ... At virtual wave k the block of group h holds its wave c_h(k) = min(max(k - s_h, 1), nW_h), s_h = sum of the periods of the groups
   before h: groups that have not started are at their first wave, finished groups stay at their last wave. In period pd only the actors of the
   group of pd act (presence matrix) and the alternatives of an actor are the other actors of its group (plugin), so the other blocks are
   carried unchanged and cancel from the deviation of every statistic. The effects are shared by all periods (statistics summed over all periods
   of all groups, as in RSiena), each period has its own rate, so the rates are group-specific. The switch from the last wave of a group to the
   first wave of the next one is not a period. Constants that RSiena keeps per group (similarity mean of a covariate, balance mean, the mean
   of the behavior ...) are registered per term (SaomGroupsRegister()) and take the value of the group of the period (SaomGroupsSync() for
   the targets in Mata, a per-period parameter table for the plugin).
   =================================================================== */
real scalar SaomGroupsMode() {
	pointer(real scalar) scalar p
	p = findexternal("__nwsaom_groupmode")
	if (p == NULL) return(0)
	return(*p != 0)
}

/* after a fit with groups the group tables stay available for the estat commands: copies of the live externals under the prefix __nwsaom_gk_ */
void SaomGroupsKeep() {
	string rowvector nm
	pointer(real matrix) scalar p, q
	real scalar i
	nm = ("groupid", "groupw", "gcreg", "gcval", "gbeh", "groupbal")
	for (i=1; i<=cols(nm); i++) {
		rmexternal("__nwsaom_gk_" + nm[i])
		p = findexternal("__nwsaom_" + nm[i])
		if (p == NULL) continue
		q = crexternal("__nwsaom_gk_" + nm[i])
		*q = *p
	}
}
real matrix SaomGroupsKept(string scalar nm) {
	pointer(real matrix) scalar p
	p = findexternal("__nwsaom_gk_" + nm)
	if (p == NULL) return(J(0, 0, 0))
	return(*p)
}

/* the subgraph of the actors of group h (rows idx) of a virtual-wave graph */
void SaomGroupsSubGraph(class SaomGraph scalar Gsrc, real scalar h, class SaomGraph scalar Gdst) {
	real colvector code, idx, pos
	real matrix t
	real scalar i
	code = SaomGroupsKept("groupid")
	idx = selectindex(code :== h)
	pos = J(rows(code), 1, 0)
	pos[idx] = 1::rows(idx)
	Gdst.init(rows(idx), Gsrc.directed)
	t = Gsrc.all_ties()
	if (rows(t) == 0) return
	t = select(t, code[t[., 1]] :== h)
	for (i=1; i<=rows(t); i++) Gdst.toggle(pos[t[i, 1]], pos[t[i, 2]])
}

/* the model of a fit with groups restricted to the actors of group h, in place: the actor-level data of every term are cut down to the group and the constants
   that RSiena keeps per group take the values of the group. SaomModelSubsetEnd() puts the originals back. */
void SaomModelSubsetBegin(class SaomModel scalar M, real scalar h) {
	external transmorphic scalar __nwsaom_sub_A
	real colvector code, idx
	real matrix wl, reg, val, tmp
	real rowvector pg, perh
	real scalar t, N, r, q, Pt, Ph, nT
	string rowvector fld
	pointer(class SaomTermData scalar) scalar tdp
	real matrix nc
	real colvector col
	nc = J(0, 0, 0)
	code = SaomGroupsKept("groupid")
	wl = SaomGroupsKept("groupw")
	reg = SaomGroupsKept("gcreg")
	val = SaomGroupsKept("gcval")
	N = rows(code)
	idx = selectindex(code :== h)
	pg = J(1, 0, 0)
	for (q=1; q<=rows(wl); q++) pg = pg, J(1, rowsum(wl[q, .] :> 0) - 1, q)
	Pt = cols(pg)
	perh = selectindex(pg :== h)
	__nwsaom_sub_A = asarray_create()
	for (t=1; t<=M.nterms; t++) {
		tdp = M.td[t]
		asarray(__nwsaom_sub_A, "attr" + strofreal(t), (*tdp).attr)
		asarray(__nwsaom_sub_A, "levels" + strofreal(t), (*tdp).levels)
		asarray(__nwsaom_sub_A, "ecm" + strofreal(t), (*tdp).edgecovmat)
		asarray(__nwsaom_sub_A, "ecp" + strofreal(t), (*tdp).edgecovpd)
		asarray(__nwsaom_sub_A, "apd" + strofreal(t), (*tdp).attrpd)
		asarray(__nwsaom_sub_A, "cen" + strofreal(t), (*tdp).center)
		asarray(__nwsaom_sub_A, "dec" + strofreal(t), (*tdp).decay)
		if (rows((*tdp).attrpd) > 0 & SaomGroupsIsDg(tdp, M.names[t])) {
			if (rows(nc) == 0) nc = SaomGroupsNetConst(code, rowsum(wl :> 0))
			col = J(rows(idx), 1, 0)
			col[1::3] = nc[., h]
			(*tdp).attr = col
			(*tdp).attrpd = J(0, 0, 0)
		}
		else if (rows((*tdp).attr) == N) (*tdp).attr = (*tdp).attr[idx, .]
		if (rows((*tdp).levels) == N & cols((*tdp).levels) == 1) (*tdp).levels = (*tdp).levels[idx, .]
		if (rows((*tdp).edgecovmat) == N & cols((*tdp).edgecovmat) == N) (*tdp).edgecovmat = (*tdp).edgecovmat[idx, idx]
		if (rows((*tdp).edgecovpd) > 0 | rows((*tdp).attrpd) > 0) {
			errprintf("{p 0 2 2}nwsaom: estat after a fit with groups is not available together with changing covariates.{p_end}\n")
			exit(198)
		}
	}
	for (r=1; r<=rows(reg); r++) {
		tdp = M.td[reg[r, 1]]
		if (reg[r, 2] == 1) (*tdp).center = val[r, h]
		else (*tdp).decay = val[r, h]
	}
}
void SaomModelSubsetEnd(class SaomModel scalar M) {
	external transmorphic scalar __nwsaom_sub_A
	real scalar t
	pointer(class SaomTermData scalar) scalar tdp
	if (findexternal("__nwsaom_sub_A") == NULL) return
	for (t=1; t<=M.nterms; t++) {
		tdp = M.td[t]
		(*tdp).attr = asarray(__nwsaom_sub_A, "attr" + strofreal(t))
		(*tdp).levels = asarray(__nwsaom_sub_A, "levels" + strofreal(t))
		(*tdp).edgecovmat = asarray(__nwsaom_sub_A, "ecm" + strofreal(t))
		(*tdp).edgecovpd = asarray(__nwsaom_sub_A, "ecp" + strofreal(t))
		(*tdp).attrpd = asarray(__nwsaom_sub_A, "apd" + strofreal(t))
		(*tdp).center = asarray(__nwsaom_sub_A, "cen" + strofreal(t))
		(*tdp).decay = asarray(__nwsaom_sub_A, "dec" + strofreal(t))
	}
	rmexternal("__nwsaom_sub_A")
}

void SaomGroupsReset() {
	real scalar r
	if (SaomGroupsMode()) SaomGroupsKeep()
	rmexternal("__nwsaom_groupmode")
	rmexternal("__nwsaom_groupid")
	rmexternal("__nwsaom_groupw")
	rmexternal("__nwsaom_groupbal")
	rmexternal("__nwsaom_grouppres")
	rmexternal("__nwsaom_gcreg")
	rmexternal("__nwsaom_gcval")
	for (r=1; r<=9; r++) rmexternal(SaomGroupsBehName(r))
}

/* the group codes of the actors (n x 1, the values 1..G in the order of the sorted group variable) or 0 x 1 */
real colvector SaomGroupsId() {
	pointer(real colvector) scalar p
	p = findexternal("__nwsaom_groupid")
	if (p == NULL) return(J(0, 1, 0))
	return(*p)
}

/* G x Wmax matrix: the waves (indices into waves()) of each group, 0-padded */
real matrix SaomGroupsWL() {
	pointer(real matrix) scalar p
	p = findexternal("__nwsaom_groupw")
	if (p == NULL) return(J(0, 0, 0))
	return(*p)
}

/* waves of each group (G x 1) */
real colvector SaomGroupsNW() {
	real matrix wl
	wl = SaomGroupsWL()
	if (rows(wl) == 0) return(J(0, 1, 0))
	return(rowsum(wl :> 0))
}

/* 1 x (total periods): group of each virtual period, and its period number within the group */
real rowvector SaomGroupsPeriodGroup() {
	real colvector nw
	real rowvector out
	real scalar h
	nw = SaomGroupsNW()
	out = J(1, 0, 0)
	for (h=1; h<=rows(nw); h++) out = out, J(1, nw[h] - 1, h)
	return(out)
}
real rowvector SaomGroupsPeriodIdx() {
	real colvector nw
	real rowvector out
	real scalar h
	nw = SaomGroupsNW()
	out = J(1, 0, 0)
	for (h=1; h<=rows(nw); h++) out = out, (1::(nw[h] - 1))'
	return(out)
}

/* RSiena's period number of each virtual period (the switching steps are skipped): periods before + waves of the earlier groups */
real rowvector SaomGroupsRSienaPeriod() {
	real colvector nw
	real rowvector out
	real scalar h, off
	nw = SaomGroupsNW()
	out = J(1, 0, 0)
	off = 0
	for (h=1; h<=rows(nw); h++) {
		out = out, (off :+ (1::(nw[h] - 1))')
		off = off + nw[h]
	}
	return(out)
}

real rowvector SaomGroupsSizes() {
	real colvector code
	real scalar h
	real rowvector out
	code = SaomGroupsId()
	out = J(1, max(code), 0)
	for (h=1; h<=cols(out); h++) out[h] = sum(code :== h)
	return(out)
}

/* number of actors of the group of each actor (n x 1); 0 x 1 without groups */
real colvector SaomGroupsNact() {
	real colvector code, out
	real rowvector sz
	if (!SaomGroupsMode()) return(J(0, 1, 0))
	code = SaomGroupsId()
	sz = SaomGroupsSizes()
	out = sz[code]'
	return(out)
}

/* 1 when the user gave present() (composition change): conditional estimation is then off, as in RSiena */
real scalar SaomGroupsHasPres() {
	pointer(real scalar) scalar p
	p = findexternal("__nwsaom_grouppres")
	if (p == NULL) return(0)
	return(*p != 0)
}

/* RSiena's balanceMean of group 1 (the default value of the term before the per-period table takes over) */
real scalar SaomGroupsBalMean() {
	pointer(real rowvector) scalar p
	p = findexternal("__nwsaom_groupbal")
	if (p == NULL) return(0)
	return((*p)[1])
}

/* gwaves("1: 1 2 3 | 2: 1 2"): the waves (indices into waves()) of the groups named by the value of the group variable; groups not named
   have all waves. Returns the G x W matrix (rows in the order of the sorted group values), 0-padded. */
real matrix SaomGroupsParseWaves(string scalar spec, real colvector grp, real scalar W) {
	real colvector lv
	real matrix wl
	string rowvector parts, kv, ws
	real scalar G, h, i, j, v, w
	lv = uniqrows(grp)
	G = rows(lv)
	wl = J(G, W, 0)
	for (h=1; h<=G; h++) wl[h, .] = 1..W
	spec = strtrim(spec)
	if (spec == "") return(wl)
	parts = tokens(spec, "|")
	for (i=1; i<=cols(parts); i++) {
		if (parts[i] == "|") continue
		kv = tokens(parts[i], ":")
		if (cols(kv) != 3 | kv[2] != ":") {
			errprintf("{p 0 2 2}nwsaom: gwaves(): each group is given as value: wave numbers, e.g. gwaves(1: 1 2 3 | 2: 1 2).{p_end}\n")
			exit(198)
		}
		v = strtoreal(strtrim(kv[1]))
		h = selectindex(lv :== v)
		if (rows(h) == 0) {
			errprintf("{p 0 2 2}nwsaom: gwaves(): %s is not a value of the group variable.{p_end}\n", strtrim(kv[1]))
			exit(198)
		}
		ws = tokens(strtrim(kv[3]))
		wl[h, .] = J(1, W, 0)
		for (j=1; j<=cols(ws); j++) {
			w = strtoreal(ws[j])
			if (w >= . | w < 1 | w > W | w != trunc(w)) {
				errprintf("{p 0 2 2}nwsaom: gwaves(): wave numbers must be integers between 1 and %g.{p_end}\n", W)
				exit(198)
			}
			wl[h, j] = w
		}
	}
	return(wl)
}

/* tvcov("a1 a2 a3 | s1 s2 s3") for the glued chain: every virtual period takes the variable of the START wave of its period in its group */
string scalar SaomGroupsTvExpand(string scalar tv) {
	string rowvector parts, vars
	string scalar out, one
	real matrix wl
	real rowvector pg, pi
	real scalar i, pd, P
	wl = SaomGroupsWL()
	pg = SaomGroupsPeriodGroup()
	pi = SaomGroupsPeriodIdx()
	P = cols(pg)
	parts = tokens(tv, "|")
	out = ""
	for (i=1; i<=cols(parts); i++) {
		if (parts[i] == "|") continue
		vars = tokens(parts[i])
		one = ""
		for (pd=1; pd<=P; pd++) {
			if (wl[pg[pd], pi[pd]] > cols(vars)) {
				errprintf("{p 0 2 2}nwsaom: tvcov() has too few variables for the waves of the groups.{p_end}\n")
				exit(198)
			}
			one = one + (pd > 1 ? " " : "") + vars[wl[pg[pd], pi[pd]]]
		}
		out = out + (out == "" ? "" : " | ") + one
	}
	return(out)
}

/* checks the groups against the wave networks (no tie between two groups in the waves a group uses, every group has at least 3 actors and
   2 waves), stores group codes, waves per group, the balance mean of each group and the mode flag; returns G. wl: G rows (sorted group
   value), the waves of the group (0-padded). Errors with a message. */
real scalar SaomGroupsSet(pointer(class SaomGraph scalar) rowvector Gw, real colvector grp, real matrix wl, real scalar haspres) {
	real colvector lv, code, nn
	real matrix t
	pointer(real scalar) scalar pm, pp
	pointer(real colvector) scalar pg
	pointer(real matrix) scalar pw
	pointer(real rowvector) scalar pb
	real rowvector bal
	real scalar G, h, c, bad, n, tempra, temprb, ng, hh, w, nwh

	n = rows(grp)
	if (n != (*Gw[1]).n) {
		errprintf("{p 0 2 2}nwsaom: groups(): the group variable has %g observations but the networks have %g actors.{p_end}\n", n, (*Gw[1]).n)
		exit(198)
	}
	if (any(grp :>= .)) {
		errprintf("nwsaom: groups(): the group variable has missing values.\n")
		exit(198)
	}
	lv = uniqrows(grp)
	G = rows(lv)
	if (G < 2) {
		errprintf("{p 0 2 2}nwsaom: groups(): the group variable takes only one value; fit a single group without groups().{p_end}\n")
		exit(198)
	}
	if (rows(wl) != G) {
		errprintf("{p 0 2 2}nwsaom: groups(): internal error, wave table has %g rows for %g groups.{p_end}\n", rows(wl), G)
		exit(198)
	}
	code = J(n, 1, .)
	for (h=1; h<=G; h++) code[selectindex(grp :== lv[h])] = J(sum(grp :== lv[h]), 1, h)
	for (h=1; h<=G; h++) {
		if (sum(code :== h) < 3) {
			errprintf("{p 0 2 2}nwsaom: groups(): group %g (value %g) has fewer than 3 actors.{p_end}\n", h, lv[h])
			exit(198)
		}
		nwh = sum(wl[h, .] :> 0)
		if (nwh < 2) {
			errprintf("{p 0 2 2}nwsaom: groups(): group %g (value %g) has fewer than 2 waves.{p_end}\n", h, lv[h])
			exit(198)
		}
		for (c=1; c<=nwh; c++) {
			if (wl[h, c] < 1 | wl[h, c] > cols(Gw)) {
				errprintf("{p 0 2 2}nwsaom: groups(): wave %g of group %g is not in waves().{p_end}\n", wl[h, c], h)
				exit(198)
			}
			if (c > 1) if (wl[h, c] <= wl[h, c-1]) {
				errprintf("{p 0 2 2}nwsaom: gwaves(): the waves of group %g must be in increasing order.{p_end}\n", h)
				exit(198)
			}
			t = (*Gw[wl[h, c]]).all_ties()
			if (rows(t) == 0) continue
			bad = sum((code[t[., 1]] :== h) :& (code[t[., 2]] :!= h))
			if (bad > 0) {
				errprintf("{p 0 2 2}nwsaom: groups(): wave %g has %g tie(s) from actors of group %g to actors of other groups; the networks of the waves must have no ties between groups (the groups are separate actor sets).{p_end}\n", wl[h, c], bad, h)
				exit(198)
			}
		}
	}
	// RSiena's balanceMean, group by group (every group keeps its own, calcBalmean(): base waves of the group, the group's own n)
	bal = J(1, G, 0)
	nn = J(n, 1, 0)
	for (h=1; h<=G; h++) {
		ng = sum(code :== h)
		tempra = 0
		temprb = 0
		nwh = sum(wl[h, .] :> 0)
		for (c=1; c<nwh; c++) {
			w = wl[h, c]
			for (hh=1; hh<=n; hh++) {
				if (code[hh] != h) continue
				tempra = tempra + 2 * (*Gw[w]).degree_in(hh) * ((ng - 1) - (*Gw[w]).degree_in(hh))
			}
			temprb = temprb + ng * (ng - 1) * (ng - 2)
		}
		bal[h] = tempra / temprb
	}
	SaomGroupsReset()
	pm = crexternal("__nwsaom_groupmode")
	*pm = 1
	pg = crexternal("__nwsaom_groupid")
	*pg = code
	pw = crexternal("__nwsaom_groupw")
	*pw = wl
	pb = crexternal("__nwsaom_groupbal")
	*pb = bal
	pp = crexternal("__nwsaom_grouppres")
	*pp = haspres
	return(G)
}

/* virtual wave k of the glued chain, see above: fills V (a fresh SaomGraph) */
void SaomGroupsWave(pointer(class SaomGraph scalar) rowvector Gw, real scalar k, class SaomGraph scalar V) {
	real colvector code, nw
	real matrix t, wl
	real scalar G, h, c, n, i, s
	code = SaomGroupsId()
	wl = SaomGroupsWL()
	nw = SaomGroupsNW()
	G = rows(nw)
	n = (*Gw[1]).n
	V.init(n, (*Gw[1]).directed)
	s = 0
	for (h=1; h<=G; h++) {
		c = min((max((k - s, 1)), nw[h]))
		s = s + nw[h] - 1
		t = (*Gw[wl[h, c]]).all_ties()
		if (rows(t) == 0) continue
		t = select(t, code[t[., 1]] :== h)
		for (i=1; i<=rows(t); i++) V.toggle(t[i, 1], t[i, 2])
	}
}

/* n x Wv presence matrix of the virtual waves: group h is present at the waves of its own periods (the product of two adjacent columns is
   the activity of a period); pmo (n x W, presence at the original waves, 0 x 0 = everybody present) gives composition change inside a group */
real matrix SaomGroupsPresent(real matrix pmo) {
	real colvector code, nw
	real matrix pm, wl
	real scalar G, h, Wv, c, s, k
	code = SaomGroupsId()
	nw = SaomGroupsNW()
	wl = SaomGroupsWL()
	G = rows(nw)
	Wv = sum(nw :- 1) + 1
	pm = J(rows(code), Wv, 0)
	s = 0
	for (h=1; h<=G; h++) {
		// column k = start of virtual period k: the actors of group h are active in its own periods (when present at the start wave)
		for (k=s+1; k<=s+nw[h]-1; k++) {
			c = k - s
			if (rows(pmo) == 0) pm[selectindex(code :== h), k] = J(sum(code :== h), 1, 1)
			else pm[selectindex(code :== h), k] = pmo[selectindex(code :== h), wl[h, c]]
		}
		s = s + nw[h] - 1
	}
	return(pm)
}

/* the same carry rule for any N x N (or N x 1) per-wave matrix list (missing-data masks, behavior values): virtual wave k of the blocks of group h
   is wave c_h(k); returns the virtual wave k as a matrix built from src[1..W] (pointers to matrices of equal size; rows are actors, for
   N x N matrices the columns too) */
real matrix SaomGroupsCarry(pointer(real matrix) rowvector src, real scalar k) {
	real colvector code, nw
	real matrix wl, out, m
	real scalar G, h, c, s, ncol
	code = SaomGroupsId()
	wl = SaomGroupsWL()
	nw = SaomGroupsNW()
	G = rows(nw)
	out = *src[1]
	ncol = cols(out)
	s = 0
	for (h=1; h<=G; h++) {
		c = min((max((k - s, 1)), nw[h]))
		s = s + nw[h] - 1
		m = *src[wl[h, c]]
		if (ncol == rows(m) & ncol > 1) out[selectindex(code :== h), selectindex(code :== h)] = m[selectindex(code :== h), selectindex(code :== h)]
		else out[selectindex(code :== h), .] = m[selectindex(code :== h), .]
	}
	return(out)
}

/* RSiena's rangeAndSimilarity() of the group: the mean over the ordered pairs i != j of the group of 1 - |x_i - x_j| / range, the range being the
   group's OWN range (the covariates keep the simMean of their own data object); 0 for a constant covariate. One value per group. */
real rowvector SaomGroupsSimMeansOwn(real colvector x) {
	real colvector code, idx, xs
	real rowvector out
	real scalar h, r, i, tot
	code = SaomGroupsId()
	out = J(1, max(code), 0)
	for (h=1; h<=cols(out); h++) {
		idx = selectindex(code :== h)
		xs = x[idx]
		r = max(xs) - min(xs)
		if (r == 0 | rows(xs) < 2) continue
		tot = 0
		for (i=1; i<=rows(xs); i++) tot = tot + sum(1 :- abs(xs[i] :- xs) :/ r) - 1
		out[h] = tot / (rows(xs) * (rows(xs) - 1))
	}
	return(out)
}

/* the same for a changing covariate (one column per virtual period, the values at the start of the period): RSiena pools the pairs of all periods
   of the group, with the range of all its values */
real rowvector SaomGroupsSimMeansOwnTV(real matrix xpd) {
	real colvector code, idx
	real rowvector out, pg, cols_
	real matrix xs
	real scalar h, r, i, j, tot, cnt
	code = SaomGroupsId()
	pg = SaomGroupsPeriodGroup()
	out = J(1, max(code), 0)
	for (h=1; h<=cols(out); h++) {
		idx = selectindex(code :== h)
		cols_ = selectindex(pg :== h)
		xs = xpd[idx, cols_]
		r = max(xs) - min(xs)
		if (r == 0 | rows(xs) < 2) continue
		tot = 0
		cnt = 0
		for (j=1; j<=cols(xs); j++) {
			for (i=1; i<=rows(xs); i++) tot = tot + sum(1 :- abs(xs[i, j] :- xs[., j]) :/ r) - 1
			cnt = cnt + rows(xs) * (rows(xs) - 1)
		}
		out[h] = tot / cnt
	}
	return(out)
}

/* A dependent behavior in groups. Z: n x W (the behavior at the original waves), MISS: the same size with 1 = missing or 0 x 0.
   RSiena keeps these constants per group (BehaviorLongitudinalData of every data object): overallMean = mean over the group's waves of the
   mean of the non-missing values; simMean = mean over the pairs of the group of 1 - |z_i - z_j| / range of the base waves (all but the last)
   of the group, the range of all the group's values; variance of the values of the base waves. Row 1: overallMean, 2: simMean, 3: variance
   (one column per group), stored in the external __nwsaom_gbeh. */
void SaomGroupsBehConstants(real matrix Z, real matrix MISS, | real scalar bidx) {
	real colvector code, idx, nw, v, ms, allv
	real matrix wl, res, B
	pointer(real matrix) scalar pb
	real scalar G, h, c, nWh, r, tot, cnt, i, w, om, sm, sq, nn
	code = SaomGroupsId()
	wl = SaomGroupsWL()
	nw = SaomGroupsNW()
	G = rows(nw)
	res = J(3, G, 0)
	for (h=1; h<=G; h++) {
		idx = selectindex(code :== h)
		nWh = nw[h]
		om = 0
		allv = J(0, 1, 0)
		for (c=1; c<=nWh; c++) {
			v = Z[idx, wl[h, c]]
			if (rows(MISS) > 0) v = select(v, MISS[idx, wl[h, c]] :== 0)
			om = om + (rows(v) > 0 ? mean(v) : 0)
			allv = allv \ v
		}
		res[1, h] = om / nWh
		r = (rows(allv) > 0 ? max(allv) - min(allv) : 0)
		tot = 0
		cnt = 0
		sq = 0
		sm = 0
		nn = 0
		for (c=1; c<nWh; c++) {
			v = Z[idx, wl[h, c]]
			ms = (rows(MISS) > 0 ? MISS[idx, wl[h, c]] : J(rows(v), 1, 0))
			sm = sm + sum(select(v, ms :== 0))
			sq = sq + sum(select(v, ms :== 0) :^ 2)
			nn = nn + sum(ms :== 0)
			if (r > 0) {
				for (i=1; i<=rows(v); i++) {
					if (ms[i]) continue
					w = sum((1 :- abs(v[i] :- v) :/ r) :* (ms :== 0)) - 1
					tot = tot + w
					cnt = cnt + sum(ms :== 0) - 1
				}
			}
		}
		res[2, h] = (r > 0 & cnt > 0 ? tot / cnt : 0)
		res[3, h] = (nn > 0 ? sq / nn - (sm / nn)^2 : 0)
	}
	rmexternal(SaomGroupsBehName(args() >= 3 ? bidx : 1))
	pb = crexternal(SaomGroupsBehName(args() >= 3 ? bidx : 1))
	*pb = res
}

/* the behavior at the virtual waves: n x Wv */
real matrix SaomGroupsBehVirtual(real matrix Z) {
	real colvector nw
	real matrix out, wl
	real colvector code
	real scalar Wv, k, h, c, s
	code = SaomGroupsId()
	nw = SaomGroupsNW()
	wl = SaomGroupsWL()
	Wv = sum(nw :- 1) + 1
	out = J(rows(Z), Wv, 0)
	for (k=1; k<=Wv; k++) {
		s = 0
		for (h=1; h<=rows(nw); h++) {
			c = min((max((k - s, 1)), nw[h]))
			s = s + nw[h] - 1
			out[selectindex(code :== h), k] = Z[selectindex(code :== h), wl[h, c]]
		}
	}
	return(out)
}

/* name of the external that holds the group constants of behavior idx (1 = the first behavior; several behaviors: 2, 3, ...) */
string scalar SaomGroupsBehName(real scalar idx) {
	return(idx <= 1 ? "__nwsaom_gbeh" : "__nwsaom_gbeh" + strofreal(idx))
}

/* 3 x G constants of behavior idx (default the first), or 0 x 0 */
real matrix SaomGroupsBehGet(| real scalar idx) {
	pointer(real matrix) scalar p
	p = findexternal(SaomGroupsBehName(args() >= 1 ? idx : 1))
	if (p == NULL) return(J(0, 0, 0))
	return(*p)
}

/* one constant (row 1 overallMean, 2 simMean, 3 variance) of the behavior for every virtual period; missing when not available */
real rowvector SaomGroupsBehPd(real scalar row, | real scalar idx) {
	real matrix b
	b = SaomGroupsBehGet(args() >= 2 ? idx : 1)
	if (rows(b) == 0) return(J(1, 0, .))
	return(b[row, SaomGroupsPeriodGroup()])
}

/* BATCHSETUP trailer: the per-period behavior constants: " 1" and then overallMean, simMean, variance for every period, or " 0" */
string scalar SaomGroupsBehTrailer(real scalar P) {
	real matrix b
	real rowvector pg
	real scalar r, pd
	string scalar s
	if (!SaomGroupsMode()) return("")
	b = SaomGroupsBehGet()
	if (rows(b) == 0) return(" 0")
	pg = SaomGroupsPeriodGroup()
	s = " 1"
	for (r=1; r<=3; r++) for (pd=1; pd<=P; pd++) s = s + " " + strofreal(b[r, pg[pd]], "%25.17g")
	return(s)
}

/* registers the group-specific constants of the terms of M: simcov -> td.center (the similarity mean), balance -> td.decay (the balance mean) */
void SaomGroupsRegister(class SaomModel scalar M) {
	pointer(real matrix) scalar preg, pval
	real matrix reg, val
	real scalar t, G
	pointer(class SaomTermData scalar) scalar tdp
	pointer(real rowvector) scalar pbal
	string scalar nm
	real matrix nc
	real colvector col
	real matrix ap
	real rowvector pg
	real scalar q
	if (!SaomGroupsMode()) return
	nc = J(0, 0, 0)
	G = max(SaomGroupsId())
	reg = J(0, 2, 0)
	val = J(0, G, 0)
	for (t=1; t<=M.nterms; t++) {
		nm = M.names[t]
		tdp = M.td[t]
		if (strpos(nm, "simcov") == 1) {
			reg = reg \ (t, 1)
			val = val \ (rows((*tdp).attrpd) > 0 ? SaomGroupsSimMeansOwnTV((*tdp).attrpd) : SaomGroupsSimMeansOwn((*tdp).attr))
		}
		else if ((nm == "behegox" | nm == "behaltx" | nm == "behegoplusalt") & rows(SaomGroupsBehGet()) > 0) {
			reg = reg \ (t, 1)
			val = val \ SaomGroupsBehGet()[1, .]
		}
		else if (nm == "behsim" & rows(SaomGroupsBehGet()) > 0) {
			reg = reg \ (t, 1)
			val = val \ SaomGroupsBehGet()[2, .]
		}
		else if ((strpos(nm, "bv_") == 1 | strpos(nm, "natb_") == 1) & rows(SaomGroupsBehGet()) > 0) {
			// netbeh(): network effects of the dependent behavior as the covariate, centred by the mean of the behavior WITHIN the group (RSiena);
			// kind 3: the center of the Mata statistic changes with the group, and the plugin takes the per-period mean from the behavior constants of the groups, so nothing is sent in the trailer
			reg = reg \ (t, 3)
			val = val \ SaomGroupsBehGet()[1, .]
		}
		else if (strpos(nm, "balance") == 1) {
			reg = reg \ (t, 2)
			pbal = findexternal("__nwsaom_groupbal")
			val = val \ *pbal
		}
		else if (anyof(("inpopc", "outpopc", "outactc", "inactc", "degplus", "degplusc"), nm)) {
			// RSiena (NetworkLongitudinalData::calculateProperties): the average degree is a property of the data object of the group
			if (rows(nc) == 0) nc = SaomGroupsNetConst(SaomGroupsId(), SaomGroupsNW())
			reg = reg \ (t, 2)
			val = val \ (nc[1, .] :* (nm == "degplusc" ? 2 : 1))
		}
		else if (SaomGroupsIsDg(tdp, nm)) {
			// ownx() effects and instructeq: average degree, average reciprocal degree and structmean in the first three rows of the dummy column, per period
			if (rows(nc) == 0) nc = SaomGroupsNetConst(SaomGroupsId(), SaomGroupsNW())
			pg = SaomGroupsPeriodGroup()
			col = (*tdp).attr
			ap = J(rows(col), cols(pg), 0)
			for (q=1; q<=cols(pg); q++) {
				col[1::3] = nc[., pg[q]]
				ap[., q] = col
			}
			(*tdp).attrpd = ap
		}
	}
	rmexternal("__nwsaom_gcreg")
	rmexternal("__nwsaom_gcval")
	preg = crexternal("__nwsaom_gcreg")
	*preg = reg
	pval = crexternal("__nwsaom_gcval")
	*pval = val
}

/* sets the registered constants of M to the values of the group of period pd (for the targets and for the Mata statistics) */
void SaomGroupsSync(class SaomModel scalar M, real scalar pd) {
	pointer(real matrix) scalar preg, pval
	pointer(class SaomTermData scalar) scalar tdp
	real rowvector pg
	real scalar r, g
	if (!SaomGroupsMode()) return
	preg = findexternal("__nwsaom_gcreg")
	if (preg == NULL) return
	pval = findexternal("__nwsaom_gcval")
	pg = SaomGroupsPeriodGroup()
	g = pg[pd]
	for (r=1; r<=rows(*preg); r++) {
		tdp = M.td[(*preg)[r, 1]]
		if ((*preg)[r, 2] == 1 | (*preg)[r, 2] == 3) (*tdp).center = (*pval)[r, g]
		else (*tdp).decay = (*pval)[r, g]
	}
}

/* BATCHSETUP trailer: the per-period values of the registered constants: " n" then per constant " slot v_1 ... v_P" (slot 0-based) */
string scalar SaomGroupsTrailer(real scalar P) {
	pointer(real matrix) scalar preg, pval
	real rowvector pg
	string scalar s
	real scalar r, pd
	if (!SaomGroupsMode()) return("")
	preg = findexternal("__nwsaom_gcreg")
	if (preg == NULL) return(" 0")
	pval = findexternal("__nwsaom_gcval")
	pg = SaomGroupsPeriodGroup()
	s = " " + strofreal(sum((*preg)[., 2] :!= 3))
	for (r=1; r<=rows(*preg); r++) {
		if ((*preg)[r, 2] == 3) continue
		s = s + " " + strofreal((*preg)[r, 1] - 1)
		for (pd=1; pd<=P; pd++) s = s + " " + strofreal((*pval)[r, pg[pd]], "%25.17g")
	}
	return(s)
}


/* closed-form starting rate (RSiena's effects.r): n_active*(0.2 +
   2*distance)/(n_active*(n_active-1) + 1) */
real scalar SaomRateStart(real scalar nactive, real scalar distance) {
	return(nactive * (0.2 + 2*distance) / (nactive*(nactive-1) + 1))
}

/* RSiena's data-derived starting value for the outdegree (density)
   effect (getNetworkStartingVals()): per period, alpha = log(p01/p10)/2
   with p01 = P(tie created | absent), p10 = P(tie dropped | present),
   both clamped to [.02, .98]; periods are weighted by the precision
   4/(p00/n01 + p11/n10); the result is clamped to [-3, 3]. `symmetric':
   every tie is stored in both directions, counted once. */
real scalar SaomOutdegreeStart(pointer(class SaomGraph scalar) rowvector Gwaves,
	| real scalar symmetric, real scalar ndyads) {

	real matrix A, B
	real scalar pd, P, n, c00, c01, c10, c11, p01, p10, p00, p11, h
	real rowvector alpha, prec

	P = cols(Gwaves) - 1
	n = (*Gwaves[1]).n
	h = ((args() >= 2 & symmetric != 0) ? 2 : 1)
	alpha = J(1, P, 0)
	prec = J(1, P, 0)
	for (pd=1; pd<=P; pd++) {
		A = (*Gwaves[pd]).to_dense()
		B = (*Gwaves[pd+1]).to_dense()
		c01 = floor((sum((1 :- A) :* B)) / h)
		c10 = floor((sum(A :* (1 :- B))) / h)
		c11 = floor((sum(A :* B)) / h)
		c00 = floor(((args() >= 3 ? ndyads : n*(n-1)) - sum(A :| B)) / h)
		p01 = (c00 + c01 >= 1 ? c01 / (c00 + c01) : 0.5)
		p10 = (c10 + c11 >= 1 ? c10 / (c10 + c11) : 0.5)
		p01 = min((max((p01, 0.02)), 0.98))
		p10 = min((max((p10, 0.02)), 0.98))
		alpha[pd] = 0.5 * ln(p01 / p10)
		p00 = (c00 + c01 >= 1 ? c00 / (c00 + c01) : 0)
		p11 = (c10 + c11 >= 1 ? c11 / (c10 + c11) : 0)
		p00 = min((max((p00, 0.02)), 0.98))
		p11 = min((max((p11, 0.02)), 0.98))
		prec[pd] = (c01 * c10 >= 1 ? 4 / (p00/c01 + p11/c10) : 1e-6)
	}
	return(min((max((sum(alpha :* prec) / sum(prec), -3)), 3)))
}

/* ===================================================================
   SaomEstimateRM: two waves. A wrapper around SaomEstimateNet() (one
   period); see there for the estimator.

   Gobs_start, Gobs_end: the observed waves (read-only).
   theta0: starting values of the effects; rate0: starting value of the
     rate (missing or <= 0: the closed form).
   K0, K3: phase-1 and phase-3 replicates; firstg: phase-2 initial gain.
   Optional, in this order (a later one requires the earlier ones;
   placeholders: an all-ones `present', an all-zero `missMask', an
   all-zero `fntype', a 0 x 1 `ratecovattr'):
     present (n x 1, composition change), missMask (n x n, 1 = dyad
     missing at either wave), fntype (network endowment/creation codes
     per term), ratecovattr (ratecov() covariate) and ratecoef (its
     starting value), symtype (0 directed, 1 BJOINT, 2 BFORCE, 3 BAGREE, 4 AFORCE, 5 AAGREE),
     structural (n x n, 1 = structurally fixed dyad).
   =================================================================== */
struct SaomFit scalar SaomEstimateRM(class SaomGraph scalar Gobs_start,
	class SaomGraph scalar Gobs_end, class SaomModel scalar M,
	real rowvector theta0, real scalar rate0,
	real scalar K0, real scalar K3, real scalar firstg, | real colvector present,
	real matrix missMask, real rowvector fntype,
	real matrix ratecovattr, real rowvector ratecoef, real scalar symtype,
	real matrix structural) {

	struct SaomFit scalar fit
	struct SaomNetCtx scalar C
	struct SaomNetFit scalar nf
	pointer(real matrix) rowvector mm
	real matrix presentArg, structArg
	real rowvector fnArg, par0
	real matrix rcArg
	real scalar nargs, symArg, p, k

	nargs = args()
	presentArg = J(0, 0, 0)
	mm = J(1, 0, NULL)
	fnArg = J(1, 0, 0)
	rcArg = J(0, 1, 0)
	symArg = 0
	structArg = J(0, 0, 0)
	if (nargs >= 9) presentArg = present
	if (nargs >= 10) {
		if (rows(missMask) > 0) mm = (&missMask)
	}
	if (nargs >= 11) fnArg = fntype
	if (nargs >= 12) rcArg = ratecovattr
	if (nargs >= 14) symArg = symtype
	if (nargs >= 15) structArg = structural

	C.cond = SaomCondRequested()
	SaomNetCtxInit(C, (&Gobs_start, &Gobs_end), M, presentArg, mm, fnArg, rcArg, symArg, structArg)
	p = C.p
	par0 = theta0
	// symmetric (pairwise) models: rate0() is on RSiena's scale, see
	// SaomSymRateScale()
	if (!C.cond) par0 = par0, ((rate0 < . & rate0 > 0) ? ((C.symtype >= 1 & C.symtype <= 3) ? rate0^2 * SaomSymRateScale(C) : rate0) : SaomRateStart(C.npresentPd[1], C.targetRate[1]))
	// one starting value per ratecov() variable (a single value is used
	// for all of them)
	if (C.hasratecov) par0 = par0, (nargs >= 13 ? (cols(ratecoef) == C.hasratecov ? ratecoef : J(1, C.hasratecov, ratecoef[1])) : J(1, C.hasratecov, 0))

	nf = SaomEstimateNet(C, M, par0, K0, K3, firstg)

	fit.theta = nf.par[1..p]
	fit.tratio = nf.tratio[1..p]
	fit.theta_path = nf.theta_path
	fit.Vfull = nf.Vfull
	fit.V = nf.Vfull[1..p, 1..p]
	fit.tconv = nf.tconv
	fit.tconvMax = nf.tconvMax
	fit.rmfixed = nf.rmfixed
	fit.cond = C.cond
	if (C.cond) {
		fit.rate = mean(nf.T)
		fit.rate_se = sqrt(variance(nf.T))
		fit.rate_tratio = .
	}
	else {
		fit.rate = nf.par[p+1]
		fit.rate_tratio = nf.tratio[p+1]
		fit.rate_se = sqrt(nf.Vfull[p+1, p+1])
	}
	fit.rate_actor = fit.rate
	// pairwise (B) types only; the unilateral (A) types use the per-actor
	// rate, which is RSiena's rate for them
	if (C.symtype >= 1 & C.symtype <= 3) SaomSymRateToRSiena(fit, C, p)
	fit.rates = fit.rate
	fit.rate_tratios = fit.rate_tratio
	fit.rate_ses = fit.rate_se
	fit.rates_actor = fit.rate_actor
	if (C.hasratecov) {
		k = C.ptot - C.hasratecov
		fit.ratecoef = nf.par[(k+1)..C.ptot]
		fit.ratecoef_se = sqrt(diagonal(nf.Vfull)[(k+1)..C.ptot])'
		fit.ratecoef_tratio = nf.tratio[(k+1)..C.ptot]
		fit.ratecoef_fixed = nf.rmfixed[(k+1)..C.ptot]
	}
	return(fit)
}

/* ===================================================================
   SaomEstimateRMMulti: two or more waves. The effects are shared by
   every period (their statistics are summed over periods, as in RSiena),
   each period has its own rate. A wrapper around SaomEstimateNet().

   Gwaves: pointers to the observed waves, in temporal order (read-only).
   Optional: presentMat (n x nwaves, actor present at each wave; an
   actor is active in a period when present at the wave where the period starts (RSiena activeStart)),
   missMaskPd (one n x n mask per period), rates0 (starting rates, one
   per period; empty or missing entries: the closed form). Placeholders
   to reach a later argument: J(0,0,0) and J(1,0,NULL).
   =================================================================== */
struct SaomFit scalar SaomEstimateRMMulti(pointer(class SaomGraph scalar) rowvector Gwaves,
	class SaomModel scalar M, real rowvector theta0, real scalar K0, real scalar K3,
	real scalar firstg, | real matrix presentMat, pointer(real matrix) rowvector missMaskPd,
	real rowvector rates0, real rowvector fntype, real scalar symtype,
	real matrix ratecovattr, real rowvector ratecoef, real matrix structural) {

	struct SaomFit scalar fit
	struct SaomNetCtx scalar C
	struct SaomNetFit scalar nf
	pointer(real matrix) rowvector mm
	real matrix presentPd, rcArg
	real rowvector par0, r0, fnArg
	real scalar P, pd, p, nargs, symArg, m1, rho, d, k

	nargs = args()
	P = cols(Gwaves) - 1
	presentPd = J(0, 0, 0)
	if (nargs >= 7) {
		if (rows(presentMat) > 0) {
			presentPd = J(rows(presentMat), P, 0)
			for (pd=1; pd<=P; pd++) presentPd[.,pd] = presentMat[.,pd]		// RSiena: active in a period when active at its START (activeStart); a leaver acts in the period that starts at its last wave
		}
	}
	mm = J(1, 0, NULL)
	if (nargs >= 8) mm = missMaskPd

	fnArg = J(1, 0, 0)
	if (nargs >= 10) fnArg = fntype
	symArg = 0
	if (nargs >= 11) symArg = symtype
	rcArg = J(0, 1, 0)
	if (nargs >= 12) rcArg = ratecovattr
	C.cond = SaomCondRequested()
	SaomNetCtxInit(C, Gwaves, M, presentPd, mm, fnArg, rcArg, symArg, (nargs >= 14 ? structural : J(0, 0, 0)))
	p = C.p
	r0 = J(1, P, .)
	if (nargs >= 9) {
		if (cols(rates0) == P) r0 = rates0
		else if (cols(rates0) == 1) r0 = J(1, P, rates0)
	}
	for (pd=1; pd<=P; pd++) {
		if (!(r0[pd] < . & r0[pd] > 0)) r0[pd] = SaomRateStart(C.npresentPd[pd], C.targetRate[pd])
		// symmetric (pairwise) models: a given rates0() is on RSiena's scale, the
		// estimator's rate is rho = rate^2 * (n - 1) per period (cf. SaomEstimateRM())
		else if (C.symtype >= 1 & C.symtype <= 3) r0[pd] = r0[pd]^2 * ((C.hasratecov ? C.n : C.npresentPd[pd]) - 1)
	}
	par0 = (C.cond ? theta0 : (theta0, r0))
	// one starting value per ratecov() variable (a single value is used for all of them)
	if (C.hasratecov) par0 = par0, (nargs >= 13 ? (cols(ratecoef) == C.hasratecov ? ratecoef : J(1, C.hasratecov, ratecoef[1])) : J(1, C.hasratecov, 0))

	nf = SaomEstimateNet(C, M, par0, K0, K3, firstg)

	fit.theta = nf.par[1..p]
	fit.tratio = nf.tratio[1..p]
	fit.theta_path = nf.theta_path
	fit.Vfull = nf.Vfull
	fit.V = nf.Vfull[1..p, 1..p]
	fit.tconv = nf.tconv
	fit.tconvMax = nf.tconvMax
	fit.rmfixed = nf.rmfixed
	fit.cond = C.cond
	if (C.cond) {
		fit.rates = mean(nf.T)
		fit.rate_ses = sqrt(diagonal(variance(nf.T)))'
		fit.rate_tratios = J(1, P, .)
	}
	else {
		fit.rates = nf.par[(p+1)..(p+P)]
		fit.rate_tratios = nf.tratio[(p+1)..(p+P)]
		fit.rate_ses = sqrt(diagonal(nf.Vfull)[(p+1)..(p+P)])'
	}
	fit.rates_actor = fit.rates
	// pairwise (B) symmetric types: report each period's rate on RSiena's scale
	// (SaomSymRateToRSiena(), per period; the unilateral A types already use the
	// per-actor rate)
	if (C.symtype >= 1 & C.symtype <= 3) {
		for (pd=1; pd<=P; pd++) {
			m1 = (C.hasratecov ? C.n : C.npresentPd[pd]) - 1
			if (C.cond) {
				fit.rates[pd] = fit.rates[pd] / m1
				fit.rate_ses[pd] = fit.rate_ses[pd] / m1
			}
			else {
				rho = fit.rates[pd]
				d = 1 / (2 * sqrt(rho * m1))
				fit.rates[pd] = sqrt(rho / m1)
				fit.rate_ses[pd] = fit.rate_ses[pd] * d
				fit.Vfull[p+pd, .] = fit.Vfull[p+pd, .] :* d
				fit.Vfull[., p+pd] = fit.Vfull[., p+pd] :* d
			}
		}
	}
	if (C.hasratecov) {
		k = C.ptot - C.hasratecov
		fit.ratecoef = nf.par[(k+1)..C.ptot]
		fit.ratecoef_se = sqrt(diagonal(nf.Vfull)[(k+1)..C.ptot])'
		fit.ratecoef_tratio = nf.tratio[(k+1)..C.ptot]
		fit.ratecoef_fixed = nf.rmfixed[(k+1)..C.ptot]
	}
	return(fit)
}

/* The settings model (see SaomSettingsOn()): estimation over the waves; fit.rates holds 2 P entries, per period the universal and the primary setting rate. */
struct SaomFit scalar SaomEstimateRMSettings(pointer(class SaomGraph scalar) rowvector Gwaves,
	class SaomModel scalar M, real rowvector theta0, real scalar K0, real scalar K3,
	real scalar firstg, | real rowvector rates0) {

	struct SaomFit scalar fit
	struct SaomNetCtx scalar C
	struct SaomNetFit scalar nf
	real rowvector par0, r0
	real scalar P, pd, p

	pointer(real scalar) scalar ps
	P = cols(Gwaves) - 1
	C.cond = 0
	rmexternal("__nwsaom_settings")
	ps = crexternal("__nwsaom_settings")
	*ps = 1
	SaomNetCtxInit(C, Gwaves, M, J(0, 0, 0), J(1, 0, NULL), J(1, 0, 0), J(0, 1, 0), 0, J(0, 0, 0))
	p = C.p
	r0 = J(1, 2*P, .)
	if (args() >= 7) {
		if (cols(rates0) == 2*P) r0 = rates0
		else if (cols(rates0) == 1) r0 = J(1, 2*P, rates0)
	}
	for (pd=1; pd<=P; pd++) {
		if (!(r0[2*pd-1] < . & r0[2*pd-1] > 0)) r0[2*pd-1] = 0.5
		if (!(r0[2*pd] < . & r0[2*pd] > 0)) r0[2*pd] = 0.75 * SaomRateStart(C.npresentPd[pd], C.targetRate[pd])
	}
	par0 = (theta0, r0)
	nf = SaomEstimateNet(C, M, par0, K0, K3, firstg)

	fit.theta = nf.par[1..p]
	fit.tratio = nf.tratio[1..p]
	fit.theta_path = nf.theta_path
	fit.Vfull = nf.Vfull
	fit.V = nf.Vfull[1..p, 1..p]
	fit.tconv = nf.tconv
	fit.tconvMax = nf.tconvMax
	fit.rmfixed = nf.rmfixed
	fit.cond = 0
	fit.rates = nf.par[(p+1)..(p+2*P)]
	fit.rate_tratios = nf.tratio[(p+1)..(p+2*P)]
	fit.rate_ses = sqrt(diagonal(nf.Vfull)[(p+1)..(p+2*P)])'
	fit.rates_actor = fit.rates
	rmexternal("__nwsaom_settings")
	return(fit)
}

/* ===================================================================
   Generalized method of moments (RSiena's siena07(gmm = TRUE), includeGMoMStatistics()).

   Besides the statistics of the effects of the model, extra statistics (the "gmm" statistics: new / real / persistent reciprocated
   ties, real and agreement transitive triplets) enter the moment conditions. They have no parameter of their own: the model has p
   parameters (effects and rates) and q = p + g moment conditions, g >= 1 the number of extra statistics. The statistics are native
   terms of the plugin (codes 700 .. 704, functions of the START and the END network of a period, no contribution to the objective
   function, a zero score), added to the model for the duration of the estimation. With the covariance S of the q statistics at the
   starting values, W = S^-1 and the q x p derivative matrix Gamma (the covariance of every statistic with the scores of the
   parameters; the columns of the extra statistics are dropped), RSiena's estimator solves B (E[s] - target) = 0 with B the
   row-normalised Gamma' W; the step of the Robbins-Monro algorithm is (B Gamma)^-1 B times the deviations; the covariance of the
   estimate is (B Gamma)^-1 B S B' (B Gamma)^-T, with W and Gamma re-estimated in phase 3. (R/phase1.r, phase2.r, phase3.r.)
   Unconditional estimation (rates are parameters), no Dolby correction (RSiena: dolby && !gmm). The same effect statistics of
   the objective function enter as moment conditions as in the usual Method of Moments.
   =================================================================== */
real scalar SaomGmmCode(string scalar nm) {
	if (nm == "newrecip") return(700)
	if (nm == "realrecip") return(701)
	if (nm == "persistrecip") return(702)
	if (nm == "realtrans") return(703)
	if (nm == "agreetrans") return(704)
	return(0)
}

void SaomGmmRegOne(class SaomModel scalar M, string scalar nm, real scalar n) {
	class SaomTermData scalar td
	td = SaomTermData()
	td.levels = (SaomGmmCode(nm) \ 0)
	td.decay = 0
	td.attr = J(n, 1, 0)
	M.addterm("nat_gmm_" + nm, 1, &stat_saom_nat(), &change_saom_nat(), td, ("gmm_" + nm))
}

/* adds the gmm statistics (a rowvector of names) as terms; returns their number */
real scalar SaomGmmAdd(class SaomModel scalar M, string rowvector nms, real scalar n) {
	real scalar k
	for (k=1; k<=cols(nms); k++) {
		if (SaomGmmCode(nms[k]) == 0) {
			errprintf("{p 0 2 2}gmm(): %s is not a GMoM statistic; the statistics are newrecip, realrecip, persistrecip, realtrans and agreetrans.{p_end}\n", nms[k])
			exit(198)
		}
		SaomGmmRegOne(M, nms[k], n)
	}
	return(cols(nms))
}

/* back to the first `keep' term instances (every term has one coefficient) */
void SaomGmmTrim(class SaomModel scalar M, real scalar keep) {
	real scalar nc
	nc = sum(M.npar[1..keep])
	M.nterms = keep
	M.names = M.names[1..keep]
	M.statfn = M.statfn[1..keep]
	M.chgfn = M.chgfn[1..keep]
	M.td = M.td[1..keep]
	M.coefnames = M.coefnames[1..nc]
	M.curved = M.curved[1..keep]
	M.isfixed = M.isfixed[1..nc]
	M.fixedvalue = M.fixedvalue[1..nc]
	M.npar = M.npar[1..keep]
}

/* W, B, D0 for the statistics `U' (index vector) and the parameters `F': Gamma = D[U, F] */
void SaomGmmBD(real matrix D, real matrix Sg, real rowvector U, real rowvector F, real matrix B, real matrix D0) {
	real matrix W, gamma, B0, Su
	real colvector rn
	Su = Sg[U, U]
	W = invsym(Su)
	if (any(diagonal(W) :== 0)) W = invsym(Su + 0.01 * diag(diagonal(Su)))
	gamma = D[U, F]
	B0 = gamma' * W
	rn = sqrt(rowsum(B0 :* B0))
	rn = rn :+ (rn :== 0)
	B = B0 :/ rn
	D0 = B * gamma
}

struct SaomNetFit scalar SaomRMCoreGMM(transmorphic C, pointer(function) scalar simfn,
	real rowvector par0, real scalar p, real scalar pall, real rowvector israte,
	real scalar K0, real scalar K3, real scalar firstg) {

	struct SaomNetFit scalar fit
	real matrix Zdev, Zsco, Dhat, Sg, B, D0, Dg, Dg3, msf, sfinvcov, Z1, S1, Z3, S3, Sc3, Dhat3, Zp1, Sp1, Zp3, Sp3, B3, D03, SB, Dinv3
	real rowvector par, par1, dev, prevdev, prod0, prod1, ac, stdcap, thav, fchange, changestep, thprev, m3, mB
	real rowvector F, U, israteF, boundedF, gm, vv, parF, thF
	real scalar ptot, k, nsub, subphase, gain, reduceg, n2min0, maxRatio, thavn, nit, maxacor, minacor, reprun, nF, nU, kp1, diverged, trace
	real rowvector n2minimum, n2maximum, dv

	ptot = cols(par0)
	trace = (strtoreal(st_global("NWSAOM_TRACE")) == 1)
	gm = J(1, ptot, 0)
	gm[(p+1)..pall] = J(1, pall - p, 1)
	F = selectindex(!gm)
	nF = cols(F)
	israteF = israte[F]
	boundedF = 1 :- israteF

	// --- phase 1: the Jacobian by the score-function method and the covariance of all q statistics
	kp1 = (K0 > 0 ? K0 : 100 + 7 * ptot)		// RSiena's n1 for gmm (robmon.r)
	while (1) {
		(*simfn)(C, par0, kp1, 1, Zdev, Zsco, Zp1, Sp1)
		Dhat = SaomJacobianPerPeriod(Zp1, Sp1, cols(Zp1) / ptot, ptot)
		if (any(diagonal(Dhat)[F] :<= 0) & kp1 < 200) {
			kp1 = kp1 * 2
			continue
		}
		break
	}
	Sg = variance(Zdev)
	vv = diagonal(Sg)'
	U = selectindex(vv :> 1e-10)
	nU = cols(U)
	if (nU < nF) {
		errprintf("{p 0 2 2}nwsaom, gmm: only %f of the moment conditions vary in the simulations at the starting values, but %f parameters are estimated; GMoM needs at least as many statistics as parameters. Choose other statistics in gmm().{p_end}\n", nU, nF)
		exit(498)
	}
	if (nU < ptot) printf("{txt}{p 0 2 2}note: %f statistic(s) without variation in the simulations are left out of the moment conditions.{p_end}\n", ptot - nU)
	SaomGmmBD(Dhat, Sg, U, F, B, D0)
	Dg = luinv(0.8 * D0 + 0.2 * diag(diagonal(D0))) * B
	msf = Sg[U, U]
	if (hasmissing(Dg)) {
		errprintf("{p 0 2 2}nwsaom, gmm: the derivative matrix of phase 1 cannot be inverted; use other statistics in gmm() or more phase-1 simulations (k0()).{p_end}\n")
		exit(498)
	}
	if (trace) {
		printf("TRACE gmm phase 1: replicates %f, parameters %f, statistics %f\n", kp1, nF, nU)
		mean(Zdev)
	}

	// quasi-Newton step after phase 1
	par1 = (Dg * mean(Zdev)[U]')' * (0.5 * firstg)
	if (hasmissing(par1)) par1 = J(1, nF, 0)
	if (max(abs(par1)) > 1) par1 = par1 / max(abs(par1))
	for (k=1; k<=nF; k++) if (israteF[k] & par1[k] >= par0[F[k]]) par1[k] = 0.5 * par0[F[k]]
	parF = par0[F] - par1

	// --- phase 2
	nsub = 4
	reduceg = 0.5
	n2min0 = max((5, 7 + ptot))
	n2minimum = J(1, nsub, 0)
	n2maximum = J(1, nsub, 0)
	n2minimum[1] = trunc(n2min0 * 2.52)
	n2maximum[1] = n2minimum[1] + 200
	for (k=2; k<=nsub; k++) {
		n2minimum[k] = trunc(n2minimum[k-1] * 2.52)
		n2maximum[k] = n2minimum[k] + 200
	}
	stdcap = J(1, nF, 1)
	for (k=1; k<=nF; k++) {
		stdcap[k] = 1 / sqrt(max((Dg[k,.] * msf * Dg[k,.]', 0)))
		if (stdcap[k] > 1) stdcap[k] = 1
	}
	sfinvcov = invsym(msf + 0.0001 * I(nU))
	fit.theta_path = J(nsub, p, 0)
	par = par0
	par[F] = parF
	gain = firstg
	diverged = 0
	for (subphase=1; subphase<=nsub; subphase++) {
		reprun = 0
		while (1) {
			reprun = reprun + 1
			thav = par
			thavn = 1
			prod0 = J(1, ptot, 0)
			prod1 = J(1, ptot, 0)
			prevdev = J(1, ptot, 0)
			nit = 0
			maxacor = 1
			minacor = 1
			while (1) {
				nit = nit + 1
				(*simfn)(C, par, 1, 1, Z1, S1)
				dev = Z1[1,.]
				if (mod(nit,2) == 1) prevdev = dev
				else {
					prod0 = prod0 + dev:^2
					prod1 = prod1 + dev:*prevdev
				}
				dv = dev[U]
				maxRatio = sqrt((dv * sfinvcov * dv') / nU)
				if (maxRatio > 5 & maxRatio > 0) dv = 5 * dv / maxRatio
				if (nit == 1) changestep = dv
				else changestep = changestep + dv
				fchange = gain * ((changestep * Dg') :* stdcap)
				thF = (thav[F] / thavn)
				for (k=1; k<=nF; k++) if (israteF[k] & fchange[k] > thF[k]) fchange[k] = 0.5 * thF[k]
				thprev = par
				par[F] = thF - fchange
				thav = thav + par
				thavn = thavn + 1
				if (trace) if (nit <= 3 | mod(nit, 25) == 0) {
					printf("TRACE gmm sub %f it %f gain %5.3f par =", subphase, nit, gain)
					par
				}
				if (any(boundedF :& (abs(par[F]) :> 50))) {
					diverged = 1
					break
				}
				if (nit >= 2) {
					ac = J(1, ptot, -1)
					for (k=1; k<=ptot; k++) if (prod0[k] > 1e-12) ac[k] = prod1[k] / prod0[k]
					maxacor = -99
					for (k=1; k<=nF; k++) if (ac[F[k]] > maxacor) maxacor = ac[F[k]]
					minacor = 1
					for (k=1; k<=nF; k++) if (ac[F[k]] > -1 & ac[F[k]] < minacor) minacor = ac[F[k]]
				}
				if (nit >= n2maximum[subphase]) break
				if (nit >= n2minimum[subphase] & maxacor < 1e-10) break
				if (nit >= 50 & minacor < -0.8 & reprun < 4) break
			}
			if (diverged) break
			if (nit >= n2maximum[subphase] | maxacor < 1e-10 | reprun >= 4) break
		}
		if (diverged) break
		par = thav / thavn
		par[(p+1)..pall] = J(1, pall - p, 0)
		fit.theta_path[subphase, .] = par[1..p]
		gain = gain * reduceg
	}
	if (diverged) {
		SaomCheckThetaBound(select(par[F], boundedF), 50)
		exit(498)
	}

	// --- phase 3: new W and Gamma at the estimate, convergence check, sandwich covariance
	(*simfn)(C, par, K3, 1, Z3, Sc3, Zp3, Sp3)
	m3 = mean(Z3)
	S3 = variance(Z3)
	vv = diagonal(S3)'
	U = selectindex(vv :> 1e-10)
	Dhat3 = SaomJacobianPerPeriod(Zp3, Sp3, cols(Zp3) / ptot, ptot)
	SaomGmmBD(Dhat3, S3, U, F, B3, D03)
	SaomDerivativeRule(D03)
	mB = (B3 * m3[U]')'
	SB = B3 * S3[U, U] * B3'
	fit.tconv = J(1, nF, 0)
	for (k=1; k<=nF; k++) if (SB[k,k] > 1e-10) fit.tconv[k] = mB[k] / sqrt(SB[k,k])
	fit.tratio = fit.tconv
	fit.tconvMax = sqrt(max((mB * invsym(SB) * mB', 0)))
	Dinv3 = luinv(D03)
	fit.Vfull = Dinv3 * SB * Dinv3'
	SaomCheckCovarianceFinite(fit.Vfull)
	fit.par = par[F]
	fit.rmfixed = J(1, nF, 0)
	fit.T = J(0, 0, 0)
	return(fit)
}

/* GMoM estimation of a network-only model of two or more waves (unconditional, directed or any network the plain path handles); `nms' the
   gmm statistics. M must not yet contain them; it does again after the call. */
struct SaomFit scalar SaomEstimateRMGMM(pointer(class SaomGraph scalar) rowvector Gwaves,
	class SaomModel scalar M, real rowvector theta0, string rowvector nms, real scalar K0, real scalar K3,
	real scalar firstg, real rowvector rates0) {

	struct SaomFit scalar fit
	struct SaomNetCtx scalar C
	struct SaomNetFit scalar nf
	external pointer(class SaomGraph scalar) rowvector __saom_sg
	real rowvector par0, r0, israte
	real scalar P, pd, p, pall, g, ver

	P = cols(Gwaves) - 1
	p = M.nparam()
	g = SaomGmmAdd(M, nms, (*Gwaves[1]).n)
	pall = p + g
	__saom_sg = Gwaves
	C.cond = 0
	SaomNetCtxInit(C, Gwaves, M, J(0, 0, 0), J(1, 0, NULL), J(1, 0, 0), J(0, 1, 0), 0, J(0, 0, 0))
	if (strtoreal(st_global("NWSAOM_TRACE")) == 5) st_matrix("__nwsaom_tr_target", C.target)
	ver = (C.use_native ? SaomNativePluginVersion() : 0)
	if (!C.use_batch | ver < 163) {
		SaomGmmTrim(M, p)
		errprintf("{p 0 2 2}nwsaom, gmm: the generalized method of moments needs the native plugin of this release (update nwsaom: net install ... replace, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)); there is no Mata implementation.{p_end}\n")
		exit(198)
	}
	r0 = J(1, P, .)
	if (cols(rates0) == P) r0 = rates0
	else if (cols(rates0) == 1) r0 = J(1, P, rates0)
	for (pd=1; pd<=P; pd++) if (!(r0[pd] < . & r0[pd] > 0)) r0[pd] = SaomRateStart(C.npresentPd[pd], C.targetRate[pd])
	par0 = (theta0, J(1, g, 0), r0)
	israte = J(1, C.ptot, 0)
	israte[(pall+1)..(pall+P)] = J(1, P, 1)
	C.Mp = &M
	nf = SaomRMCoreGMM(C, &SaomNetSimManyCB(), par0, p, pall, israte, K0, K3, firstg)
	if (C.use_batch) SaomBatchCleanup()
	if (C.use_native) SaomNativeCleanupFrame()
	SaomGmmTrim(M, p)

	fit.theta = nf.par[1..p]
	fit.tratio = nf.tratio[1..p]
	fit.theta_path = nf.theta_path
	fit.Vfull = nf.Vfull
	fit.V = nf.Vfull[1..p, 1..p]
	fit.tconv = nf.tconv
	fit.tconvMax = nf.tconvMax
	fit.rmfixed = nf.rmfixed
	fit.cond = 0
	fit.rates = nf.par[(p+1)..(p+P)]
	fit.rate_tratios = nf.tratio[(p+1)..(p+P)]
	fit.rate_ses = sqrt(diagonal(nf.Vfull)[(p+1)..(p+P)])'
	fit.rates_actor = fit.rates
	return(fit)
}

/* ===================================================================
   Co-evolution (harmonisation unit 26, the development notes "Co-evolution
   (network + behavior)" - DESIGN section has the full source-verification
   account). This section adds a SECOND kind of dependent variable - a
   bounded integer-valued actor attribute ("behavior") that evolves
   ALONGSIDE the network between the same observed waves - so that
   selection (network effects depending on the behavior, already
   implemented: simcov()/nodeicov()/nodeocov()) and influence (behavior
   effects depending on the network) can be estimated JOINTLY in one
   model, the gap this codebase's own the development notes chapter explicitly
   disclosed as not yet implemented.

   SaomBehavior: the behavior-side analogue of SaomGraph - owns the
   actor-level current values (mutated in place by ministeps, exactly
   like SaomGraph.toggle() mutates edges) plus the fixed, observed-data-
   derived constants (min/max/range/overallMean) every behavior effect
   below needs. `values' uses real (not integer) storage for uniformity
   with every other Mata numeric array in this codebase, but every value
   a ministep ever writes is a whole number by construction (initial
   integer values, changed only by +1/-1/0).
   =================================================================== */
class SaomBehavior {
	real scalar n
	real colvector values		// current, mutated in place by SaomBehaviorMinistep()
	real scalar minval
	real scalar maxval
	real scalar range		// maxval - minval, RSiena's own "range" (observed, not simulated)
	real scalar overallMean	// mean of every OBSERVED wave's own values, pooled - fixed for the whole model, matching RSiena's own BehaviorLongitudinalData::overallMean()
	real scalar simMean		// RSiena's own data-derived "similarityMean" constant (avsim only) - see saom_similarity_mean() below; defaults to 0 (harmless for every OTHER effect, which never reads this field)

	void init()
	real scalar value()
	void setvalue()
	real scalar centeredValue()
	void setsimmean()
}

void SaomBehavior::init(real colvector initvals, real scalar minv, real scalar maxv, real scalar mean0, | real scalar simmean0){
	n = rows(initvals)
	values = initvals
	minval = minv
	maxval = maxv
	range = maxv - minv
	overallMean = mean0
	simMean = (args()==5 ? simmean0 : 0)
}

void SaomBehavior::setsimmean(real scalar sm){
	simMean = sm
}

real scalar SaomBehavior::value(real scalar i){
	return(values[i])
}

void SaomBehavior::setvalue(real scalar i, real scalar v){
	values[i] = v
}

real scalar SaomBehavior::centeredValue(real scalar i){
	return(values[i] - overallMean)
}

/*
   Behavior effects (v1 scope: linear shape, quadratic shape, avAlt -
   see the development notes' own unit-26 DESIGN section for exactly
   which RSiena source file/formula each is verified against, and which
   are explicitly deferred - avSim, endowment/creation functions). Every
   stat/change function takes (Beh, G) uniformly, even though linear/
   quadratic never touch G - avAlt needs it, and a uniform signature
   lets SaomBehaviorModel below dispatch through one function-pointer
   type regardless of which specific effect is wired in, matching
   SaomModel's own established "uniform signature across genuinely
   different terms" convention.
*/

/*
   Linear shape (RSiena's own LinearShapeEffect.cpp) - the behavior-side
   analogue of `outdegree': REQUIRED in every co-evolution model, same
   "baseline, always-included" role. Ministep delta for actor i changing
   by `diff' (in {-1,0,1}) is exactly `diff' (calculateChangeContribution()
   returns the raw difference, unmodified). Global/observed statistic is
   the UNCENTERED sum of every actor's own current value
   (egoStatistic() returns currentValues[ego] directly, no centering).
*/
real rowvector stat_saom_linear(class SaomBehavior scalar Beh, class SaomGraph scalar G){
	return(sum(Beh.values))
}
real scalar change_saom_linear(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff){
	return(diff)
}

/*
   Quadratic shape (RSiena's own QuadraticShapeEffect.cpp) - captures
   whether actors' own behavior tends toward the extremes of its
   observed range (positive coefficient) or the middle (negative). The
   statistic is sum((value_i - overallMean)^2): RSiena's egoStatistic()
   squares currentValues, which its StatisticCalculator has centred at
   the overall mean. The ministep change (2*centeredValue(i) + diff) *
   diff is the exact change of that statistic. (Up to 1.5.6 the
   statistic summed the raw value_i^2: the estimates are the same, but
   the raw statistic mixes in 2*overallMean times the linear statistic,
   which broke the Dolby correction and the t-ratio of the quadratic.)
*/
real rowvector stat_saom_quadratic(class SaomBehavior scalar Beh, class SaomGraph scalar G){
	return(sum((Beh.values :- Beh.overallMean) :^ 2))
}
real scalar change_saom_quadratic(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff){
	return((2*Beh.centeredValue(i) + diff) * diff)
}

/*
   Average alter ("avAlt", RSiena's own AverageAlterEffect.cpp,
   divide=TRUE/alterPopularity=FALSE construction - the canonical
   INFLUENCE effect): s_i(x) = value_i * avg_{j in N_out(i)}(value_j), 0
   if i has no out-ties (confirmed from source: both the ministep delta
   and egoStatistic() guard on outDegree(i)>0, no fallback term). A
   positive coefficient means actors' own behavior moves toward their
   network neighbors' own average behavior - the influence side of
   co-evolution, the reason this whole unit exists. Ministep delta for
   actor i changing by `diff': `diff * avg_{j in N_out(i)}(value_j)' -
   PURELY linear in diff (no diff^2 term, unlike quadratic shape),
   because only i's own value changes during this ministep, never the
   alters' own (confirmed algebraically from the source: `contribution =
   difference * totalAlterValue(actor)', no self-interaction term).
*/
/* CENTERED values (fixed 2026-09-30). RSiena's AverageAlterEffect works
   on centered values throughout: the statistic is
   sum_i (z_i - zbar) * avg_{j in N_out(i)} (z_j - zbar) and the ministep
   contribution is diff * avg_{j in N_out(i)} (z_j - zbar), zbar =
   overallMean. The earlier version used raw values in both. For the
   change statistic that is not a reparametrization: the raw version adds
   diff*zbar for every actor WITH out-ties only, a different model. Checked
   against RSiena 1.6.6's target statistic on s50 (31.8586 for period 1,
   which only the centered formula reproduces). */
real rowvector stat_saom_avalt(class SaomBehavior scalar Beh, class SaomGraph scalar G){
	real scalar i, tot
	real rowvector nb

	tot = 0
	for (i=1; i<=G.n; i++) {
		nb = G.neighbors_out(i)
		if (cols(nb) == 0) continue
		tot = tot + Beh.centeredValue(i) * (mean(Beh.values[nb']) - Beh.overallMean)
	}
	return(tot)
}
real scalar change_saom_avalt(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff){
	real rowvector nb

	nb = G.neighbors_out(i)
	if (cols(nb) == 0) return(0)
	return(diff * (mean(Beh.values[nb']) - Beh.overallMean))
}

/*
   Average similarity ("avSim", RSiena's own SimilarityEffect.cpp,
   average=TRUE/alterPopularity=FALSE/egoPopularity=FALSE/hi=TRUE/
   lo=TRUE construction - confirmed directly from the real C++ source
   AND from EffectFactory.cpp's own `effectName == "avSim"' branch,
   `new SimilarityEffect(pEffectInfo, true, false, false, true, true)',
   not guessed from the SIENA manual): a SECOND, alternative influence
   parameterization to `avalt' above - instead of pulling an actor's own
   value toward its neighbors' own AVERAGE VALUE, `avsim' pulls it
   toward maximizing its own AVERAGE SIMILARITY to neighbors
   (sim(a,b) = 1 - |a-b|/range), net of a DATA-DERIVED "similarityMean"
   centering constant (RSiena's own `b0'-style constant, exactly the
   same role `balance''s own `balanceMean' plays on the network side -
   see `saom_similarity_mean()' below).

   `calculateChangeContribution()' (the ministep delta), re-derived
   algebraically from source for the exactly-two `diff' values a
   behavior ministep ever proposes (RSiena's own `numberAlterHigher(i)'/
   `numberAlterLower(i)'/`numberAlterEqual(i)' count out-neighbors with
   CURRENT value strictly greater/less/equal to actor i's own CURRENT
   value - confirmed from `NetworkDependentBehaviorEffect::
   preprocessEgo()'): for `diff'=+1, `totalChange' =
   `numberAlterHigher-numberAlterEqual-numberAlterLower' =
   `2*numberAlterHigher-outDegree(i)' (since the three counts sum to
   `outDegree(i)'); for `diff'=-1, `totalChange' =
   `2*numberAlterLower(i)-outDegree(i)' by the same algebra. Both are
   then divided by `range*outDegree(i)' (the `average=TRUE' branch) -
   `similarityMean' does NOT enter the ministep delta at all (only the
   GLOBAL statistic below is centered - confirmed directly from source:
   the centering `if' block in `calculateChangeContribution()' is
   INSIDE the `else' of `if (this->laverage)', so it is skipped whenever
   `average=TRUE', exactly `avsim''s own case).

   `egoStatistic()' (the global/observed statistic), for actor i with
   `outDegree(i)>0': `avg_{j in N_out(i)}(sim(value_i,value_j)) -
   similarityMean' - re-derived directly from the accumulator logic
   (`statistic = totalCount - sum(|diff_j|)/range', which is exactly
   `sum_j sim(value_i,value_j)' since `totalCount=outDegree(i)' here,
   then centered by `-outDegree(i)*similarityMean' and averaged by
   `/outDegree(i)'). 0 for an actor with no out-ties (confirmed: the
   real source's own `outDegree(ego)==0' short-circuit leaves
   `statistic' at its initial value 0, matching `avalt''s own identical
   convention above).
*/
real rowvector stat_saom_avsim(class SaomBehavior scalar Beh, class SaomGraph scalar G){
	real scalar i, tot, od, vego, sumabs, k
	real rowvector nb

	tot = 0
	for (i=1; i<=G.n; i++) {
		nb = G.neighbors_out(i)
		od = cols(nb)
		if (od == 0) continue
		vego = Beh.value(i)
		sumabs = 0
		for (k=1; k<=od; k++) sumabs = sumabs + abs(Beh.value(nb[k]) - vego)
		tot = tot + (1 - (sumabs/Beh.range)/od - Beh.simMean)
	}
	return(tot)
}
real scalar change_saom_avsim(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff){
	real rowvector nb
	real scalar od, vego, nhigh, nlow, k

	if (diff == 0) return(0)
	nb = G.neighbors_out(i)
	od = cols(nb)
	if (od == 0) return(0)
	vego = Beh.value(i)
	nhigh = 0
	nlow = 0
	for (k=1; k<=od; k++) {
		if (Beh.value(nb[k]) > vego) nhigh++
		else if (Beh.value(nb[k]) < vego) nlow++
	}
	if (diff > 0) return((2*nhigh - od) / (Beh.range * od))
	else return((2*nlow - od) / (Beh.range * od))
}

/*
   `saom_similarity_mean()': the data-derived `similarityMean' constant
   `avsim' needs (see above) - verified directly against the R-side
   `rangeAndSimilarity()' (`R/sienaDataCreate.r'), which is what
   actually computes it (the C++ side only ever reads a pre-computed
   value off the data object, `BehaviorLongitudinalData::
   similarityMean()' - confirmed by grepping `siena07internals.cpp',
   there is no C++-side computation to re-derive here). Pooled EXACTLY
   like `saom_balance_mean()' above: every PERIOD-BASE wave (i.e. every
   observed wave except the very last - confirmed from
   `rangeAndSimilarity(tmpmat[, -ncol(tmpmat)], rr)''s own column
   slice), every ORDERED pair of distinct actors within that wave,
   averaged as `sim(a,b) = 1-|a-b|/range' over the whole pooled set (sum
   of numerators over sum of counts, not an average of per-wave means -
   same summed-pooling convention as `balanceMean'/theta/the Jacobian
   throughout this codebase). A real, easy-to-miss quirk kept faithfully
   (verified directly from `rangeAndSimilarity()''s own `zeroOrNA(var(...))'
   branch, NOT invented): if every pooled base-wave value is IDENTICAL
   (zero variance), `simMean' is defined as exactly 0 - NOT the 1 the
   general formula would otherwise give when every pairwise difference
   is 0 (`1-0/range=1'). This only matters for a degenerate,
   already-unusable dataset (a behavior with no variation at all cannot
   identify ANY behavior effect), but is kept exactly as RSiena has it
   per this whole package's own certification standard.
*/
real scalar saom_similarity_mean(pointer(real colvector) rowvector Behwaves, real scalar range){
	real scalar nwaves, nbase, n, w, i, j, simTotal, simCnt
	real colvector v, allbase

	nwaves = cols(Behwaves)
	nbase = nwaves - 1
	if (nbase < 1) return(0)

	allbase = *Behwaves[1]
	for (w=2; w<=nbase; w++) allbase = allbase \ *Behwaves[w]
	if (variance(allbase) <= 0) return(0)

	simTotal = 0
	simCnt = 0
	for (w=1; w<=nbase; w++) {
		v = *Behwaves[w]
		n = rows(v)
		for (i=1; i<=n; i++) {
			for (j=1; j<=n; j++) {
				if (j == i) continue
				simTotal = simTotal + (1 - abs(v[i]-v[j])/range)
				simCnt++
			}
		}
	}
	return(simCnt==0 ? 0 : simTotal/simCnt)
}

/* ===================================================================
   SaomBehaviorModel: the behavior-side analogue of SaomModel - a
   minimal term registry (no curved-parameter support, no native-backend
   plumbing, no MPLE - none of those apply to a v1 behavior model),
   mirroring SaomModel's own addterm()/nparam()/full_statistic()/
   full_change() pattern exactly for the parts that DO carry over.
   =================================================================== */
class SaomBehaviorModel {
	real scalar nterms
	string rowvector names
	pointer rowvector statfn	// pointer(real rowvector function(SaomBehavior, SaomGraph)) scalar
	pointer rowvector chgfn	// pointer(real scalar function(SaomBehavior, SaomGraph, real scalar, real scalar)) scalar
	string rowvector coefnames	// one per term (every v1 behavior effect is single-parameter)
	real scalar simMean		// avsim's own data-derived constant, computed ONCE by nwsaom.ado (saom_similarity_mean()) and stored here - mirrors SaomTermData's own td.decay convention for balance's data-derived mean; 0 (harmless) whenever avsim is not in the model
	real rowvector fntype		// harmonisation unit 28 - one per term: 0=eval (default, every existing v1 effect), 1=endowment, 2=creation - see full_change()'s own header comment for the direction-gating this drives

	void init()
	void addterm()
	real scalar nparam()
	real rowvector full_statistic()
	real rowvector full_change()
	void setsimmean()
}

void SaomBehaviorModel::init(){
	nterms = 0
	names = J(1, 0, "")
	statfn = J(1, 0, NULL)
	chgfn = J(1, 0, NULL)
	coefnames = J(1, 0, "")
	simMean = 0
	fntype = J(1, 0, 0)
}

void SaomBehaviorModel::setsimmean(real scalar sm){
	simMean = sm
}

void SaomBehaviorModel::addterm(string scalar name,
	pointer(real rowvector function) scalar sfn,
	pointer(real scalar function) scalar cfn,
	string scalar cname, | real scalar ftype){

	nterms++
	names = (names, name)
	statfn = (statfn, sfn)
	chgfn = (chgfn, cfn)
	coefnames = (coefnames, cname)
	fntype = (fntype, (args()==5 ? ftype : 0))
}

real scalar SaomBehaviorModel::nparam(){
	return(nterms)
}

real rowvector SaomBehaviorModel::full_statistic(class SaomBehavior scalar Beh, class SaomGraph scalar G){
	real rowvector out
	real scalar t

	external string scalar __sb_cur_name
	out = J(1, nterms, 0)
	for (t=1; t<=nterms; t++) {
		__sb_cur_name = names[t]
		out[t] = (*statfn[t])(Beh, G)[1]
	}
	return(out)
}

/* SaomMaskedBehaviorStatistic - harmonisation unit 35 (missing data),
   see the "Missing data" header comment further up this file for the
   full design account. Reuses the EXISTING, unmodified
   Mbeh.full_statistic() on a scratch SaomBehavior copy whose masked
   actors' values are set to Beh.overallMean - equivalent to RSiena's
   own "replace the centered value by 0" rule at the raw-value level,
   for any behavior effect, with zero changes to already-certified
   stat_saom_X()/change_saom_X() code.

   `missMaskPeriodNet' (n x n) - REQUIRED, not optional, unlike its
   name might suggest - is used to build the SAME masked graph copy
   SaomMaskedStatistic() itself computes (SaomBuildMaskedGraph()),
   passed to Mbeh.full_statistic() INSTEAD of the raw G. A real,
   corrected bug: network-DEPENDENT behavior effects (avAlt/avSim, which
   read a behavior-unmasked actor's own ALTERS' current values) would
   otherwise read the raw, un-masked graph even when the model also has
   an active missnet() - a masked/corrupted dyad could then corrupt an
   otherwise-fully-observed actor's own avAlt/avSim reading via that
   actor's real (masked) ties, never excluded from the target/simulated
   statistic the way the network side's own outdegree/reciprocity
   statistics correctly are. Found via a direct, measured certification
   failure (SaomEstimateRMCoevMulti()'s own missing-data recovery test,
   cscripts/test_nwsaom_mata.do's saom_test_unit35_coevmulti_rec(),
   diverged severely and repeatably on thetaBeh before this fix, not an
   occasional fluke). Behavior-only missing data (no missnet()) passes
   an all-zero network mask here (nwsaom.ado's own established "never
   branch at the call site" convention), so this graph-masking is a
   pure no-op (SaomBuildMaskedGraph() returns an unmodified copy) in
   that case, at the cost of one harmless extra graph copy. */
real rowvector SaomMaskedBehaviorStatistic(class SaomBehavior scalar Beh,
	class SaomGraph scalar G, class SaomBehaviorModel scalar Mbeh,
	real colvector missMaskPeriodBeh, real matrix missMaskPeriodNet) {

	class SaomBehavior scalar Bm
	real scalar i, n

	n = Beh.n
	Bm = SaomBehavior()
	Bm.init(Beh.values, Beh.minval, Beh.maxval, Beh.overallMean, Beh.simMean)
	for (i=1; i<=n; i++) {
		if (missMaskPeriodBeh[i] != 0) Bm.setvalue(i, Beh.overallMean)
	}
	return(Mbeh.full_statistic(Bm, SaomBuildMaskedGraph(G, missMaskPeriodNet)))
}

/* full_change(): harmonisation unit 28 - endowment/creation direction
   gating, verified directly against real RSiena source
   (NetworkVariable.cpp's own calculateTieFlipContributions(): "The
   endowment effects have non-zero contributions on tie withdrawals
   only" / "The tie creation effects have non-zero contributions on tie
   creation only" - the behavior-side analogue,
   BehaviorVariable::totalEndowmentContribution(), gates identically on
   `difference' sign). An endowment-type term (fntype=1) contributes
   ONLY when `diff' is a DOWN move (diff<0); a creation-type term
   (fntype=2) contributes ONLY when `diff' is an UP move (diff>0); an
   eval-type term (fntype=0, every existing v1 effect) is unaffected,
   contributing at every diff exactly as before. Reuses each term's own
   ALREADY-CERTIFIED eval change_saom_X() function directly for the
   gated formula (verified for `linear' specifically: RSiena's own
   `egoEndowmentStatistic()'/`egoStatistic()' pair for
   LinearShapeEffect.cpp uses the SAME raw `difference' formula in both
   the eval and endowment/creation cases, just restricted to one sign -
   see the development notes' own unit-28 entry for the full
   derivation) - NOT a generic claim true of every possible effect,
   which is exactly why v1 scope is `linear' only (see nwsaom.ado's own
   validation). */
real rowvector SaomBehaviorModel::full_change(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff){
	real rowvector out
	real scalar t

	out = J(1, nterms, 0)
	for (t=1; t<=nterms; t++) {
		if (fntype[t] == 1 & diff >= 0) continue
		if (fntype[t] == 2 & diff <= 0) continue
		out[t] = (*chgfn[t])(Beh, G, i, diff)
	}
	return(out)
}

/* SaomBehaviorPatchEndowCreation(): harmonisation unit 28 - replaces
   the endowment/creation-type slots of an ALREADY-COMPUTED joint
   (network+behavior) statistic vector with their own REAL target,
   computed directly from a (starting values, current/final values)
   pair rather than via `full_statistic()' (which only ever evaluates a
   SINGLE behavior snapshot, the right contract for every eval-type
   term but not for endowment/creation - see NetworkEffect.cpp's own
   `statistic(pSummationTieNetwork)' - X=initial/Y=lost-ties-network for
   endowment, X=initial/Y=gained-ties-network for creation - the
   behavior-side analogue this function ports, restricted to `linear'
   per this unit's own v1 scope: RSiena's own `LinearShapeEffect::
   egoEndowmentStatistic()' sums the raw signed difference over actors
   whose value DECREASED - `sum(d :* (d:<0))' below is exactly that,
   re-derived in this codebase's own (end-start) sign convention;
   creation is the exact mirror, RSiena's own
   `creationStatistic()' trick of summing over GAINED changes instead
   of lost ones). Used identically for the OBSERVED target (startvals=
   Behobs_start_values, currentvals=Behobs_end_values) and for EVERY
   simulated replicate's own deviation (startvals=Behobs_start_values,
   currentvals=Behwork.values - Behwork always starts each replicate
   from Behobs_start_values by construction, matching the SAME
   (initial, current) pairing real RSiena's own construction uses). */
real rowvector SaomBehaviorPatchEndowCreation(class SaomBehaviorModel scalar Mbeh, real rowvector stat,
	real scalar pNet, real colvector startvals, real colvector currentvals,
	| pointer(class SaomGraph scalar) scalar Gp, real scalar overallMean, real colvector missvec){

	real scalar t, n, havegraph
	class SaomGraph scalar G0
	real colvector c, dd, miss
	string scalar nm

	// RSiena (StatisticCalculator::calculateBehaviorStatistics(),
	// BehaviorEffect::endowmentStatistic()/creationStatistic()):
	//   c  = current values centred by the overall mean (0 if missing),
	//   dd = initial - current (positive: a decrease; 0 if missing);
	//   endowment = sum over actors with dd > 0 of the effect's
	//     egoEndowmentStatistic(dd, c);
	//   creation = minus the endowment statistic computed with -dd (the
	//     actors that increased; RSiena's own "trick", reproduced as is).
	// The network is the period's starting (predictor) network. Before
	// 2026-10-01 every split used the linear statistic.
	n = rows(startvals)
	miss = (args() >= 8 ? (rows(missvec) == n ? missvec : J(n, 1, 0)) : J(n, 1, 0))
	havegraph = 0
	if (args() >= 6) havegraph = (Gp != NULL)
	G0 = SaomGraph()
	c = (currentvals :- (args() >= 7 ? overallMean : 0)) :* (miss :== 0)
	dd = (startvals - currentvals) :* (miss :== 0)
	// protocol 51: RSiena's constant effect, minus the sum of the absolute changes of the period (start vs current values)
	for (t=1; t<=Mbeh.nterms; t++) if (Mbeh.names[t] == "bn_2200_0") stat[pNet+t] = -sum(abs(currentvals - startvals) :* (miss :== 0))
	for (t=1; t<=Mbeh.nterms; t++) {
		if (Mbeh.fntype[t] == 0) continue
		nm = Mbeh.names[t]
		nm = subinstr(subinstr(nm, "_endow", ""), "_creation", "")
		if (!havegraph & nm != "linear") {
			errprintf("SaomBehaviorPatchEndowCreation(): the network is needed for " + nm + "\n")
			exit(198)
		}
		if (havegraph) {
			if (Mbeh.fntype[t] == 1) stat[pNet+t] = _SaomBehEndowStat(nm, *Gp, c, dd, miss)
			else stat[pNet+t] = -_SaomBehEndowStat(nm, *Gp, c, -dd, miss)
		}
		else {
			if (Mbeh.fntype[t] == 1) stat[pNet+t] = _SaomBehEndowStat(nm, G0, c, dd, miss)
			else stat[pNet+t] = -_SaomBehEndowStat(nm, G0, c, -dd, miss)
		}
	}
	return(stat)
}

/* RSiena's egoEndowmentStatistic() summed over the actors with dd > 0
   (LinearShapeEffect, QuadraticShapeEffect::endowmentStatistic(),
   AverageAlterEffect, SimilarityEffect with average similarity):
     linear     -dd_i
     quadratic  c_i^2 - (c_i + dd_i)^2
     avalt      (c_i * sum_j c_j - (c_i + dd_i) * sum_j (c_j + dd_j)) / outdeg_i
     avsim      (sum_j |c_j - c_i| - sum_j |c_j + dd_j - c_i - dd_i|) / n_i
   j over i's out-ties in G; avsim skips missing actors (n_i: the
   non-missing alters). */
real scalar _SaomBehEndowStat(string scalar nm, class SaomGraph scalar G, real colvector c,
	real colvector dd, real colvector miss) {

	real scalar n, i, k, s, a, b, nb
	real rowvector nbr

	n = rows(c)
	s = 0
	for (i=1; i<=n; i++) {
		if (dd[i] <= 0) continue
		if (nm == "linear") s = s - dd[i]
		else if (nm == "quadratic") s = s + c[i]^2 - (c[i] + dd[i])^2
		else if (nm == "avalt") {
			nbr = G.neighbors_out(i)
			if (cols(nbr) == 0) continue
			a = 0
			b = 0
			for (k=1; k<=cols(nbr); k++) {
				a = a + c[nbr[k]]
				b = b + c[nbr[k]] + dd[nbr[k]]
			}
			s = s + (c[i] * a - (c[i] + dd[i]) * b) / cols(nbr)
		}
		else if (nm == "avsim") {
			if (miss[i] != 0) continue
			nbr = G.neighbors_out(i)
			if (cols(nbr) == 0) continue
			a = 0
			b = 0
			nb = 0
			for (k=1; k<=cols(nbr); k++) {
				if (miss[nbr[k]] != 0) continue
				a = a + abs(c[nbr[k]] - c[i])
				b = b + abs(c[nbr[k]] + dd[nbr[k]] - c[i] - dd[i])
				nb++
			}
			if (nb > 0) s = s + (a - b) / nb
		}
		else {
			errprintf("nwsaom: no RSiena endowment/creation statistic for behavior effect " + nm + "\n")
			exit(198)
		}
	}
	return(s)
}

/* SaomMaskCoevEndowCreationValues: harmonisation unit 35 (missing
   data) masking for SaomBehaviorPatchEndowCreation() above - a design
   choice reasoned from first principles (RSiena's own manual does not
   spell out this specific endowment/creation-under-missing-data
   combination directly), not a direct RSiena-source citation like the
   rest of this unit's own masking rules. Endowment/creation statistics
   are sums of `currentvals - startvals' (a DIFFERENCE), so "exclude
   this actor" means forcing that actor's own difference to exactly 0
   (`currentvals[i] := startvals[i]'), NOT replacing the raw value with
   overallMean the way SaomMaskedBehaviorStatistic() does for ordinary
   eval-type eval effects - the two masking rules are genuinely
   different because the two statistic FORMS are genuinely different
   (a level vs. a difference), even though both express the same
   underlying intent ("this actor contributes nothing to this period's
   own statistic"). */
real colvector SaomMaskCoevEndowCreationValues(real colvector currentvals,
	real colvector startvals, real colvector missMaskBeh) {

	real colvector out
	real scalar i, n

	n = rows(currentvals)
	out = currentvals
	for (i=1; i<=n; i++) if (missMaskBeh[i] != 0) out[i] = startvals[i]
	return(out)
}

/* ===================================================================
   SaomBehaviorMinistep: one actor's own behavior ministep - exactly
   THREE alternatives (down/stay/up, clamped at the observed min/max
   range), confirmed directly from RSiena's own BehaviorVariable.cpp
   (`this->lprobabilities = new double[3]', `nextIntWithProbabilities(3,
   ...)'), NOT up to n-1 alternatives the way a network ministep has -
   the same multinomial-logit/softmax construction Chapter 22's own
   McFadden formula documents (the development notes' own DESIGN
   section), now over 3 alternatives instead of n. Mutates Beh in place
   via Beh.setvalue() if a real change is drawn. Returns the chosen
   diff (-1, 0, or +1).
   =================================================================== */
real scalar SaomBehaviorMinistep(class SaomBehavior scalar Beh, class SaomGraph scalar G,
	class SaomBehaviorModel scalar Mbeh, real rowvector theta, real scalar i) {

	real scalar cur, uDown, uUp, maxu, denom, draw, diff
	real rowvector chg

	cur = Beh.value(i)

	uDown = .
	if (cur > Beh.minval) {
		chg = Mbeh.full_change(Beh, G, i, -1)
		uDown = theta * chg'
	}
	uUp = .
	if (cur < Beh.maxval) {
		chg = Mbeh.full_change(Beh, G, i, 1)
		uUp = theta * chg'
	}

	// numerically stable softmax over {uDown (if valid), 0 for "stay", uUp (if valid)}
	maxu = 0
	if (uDown != . & uDown > maxu) maxu = uDown
	if (uUp != . & uUp > maxu) maxu = uUp

	denom = exp(0 - maxu)
	if (uDown != .) denom = denom + exp(uDown - maxu)
	if (uUp != .) denom = denom + exp(uUp - maxu)

	draw = runiform(1,1) * denom
	diff = 0
	if (uDown != .) {
		if (draw <= exp(uDown - maxu)) {
			diff = -1
			Beh.setvalue(i, cur - 1)
			return(diff)
		}
		draw = draw - exp(uDown - maxu)
	}
	if (draw <= exp(0 - maxu)) {
		return(0)	// "stay" drawn
	}
	// only uUp's own share remains
	diff = 1
	Beh.setvalue(i, cur + 1)
	return(diff)
}

/* ===================================================================
   Joint (network + behavior) simulation and estimation - the rest of
   harmonisation unit 26. Shipped Mata-only first (matching gwesp/
   transties/balance's own precedent, unit 22/23/25: ship
   correct-and-slow first, port to C only once certified) - a native
   (C) port now also exists (SaomSimulateIntervalCoevNative(),
   further below), used automatically whenever every term on BOTH
   sides has native coverage; SaomSimulateIntervalCoevScored() below
   remains the certified reference/fallback, always available. Mirrors
   RSiena's own multi-variable race directly (confirmed from
   `EpochSimulation.cpp`'s own `chooseVariable()`/`drawTimeIncrement()`,
   the development notes' own unit-26 DESIGN section): ONE pooled
   exponential waiting time drawn from the GRAND total rate (network's
   own total rate + behavior's own total rate), then the acting
   VARIABLE is chosen with probability proportional to its own share of
   the grand total, then an actor uniformly within that variable
   (constant, actor-homogeneous rate - matching the network side's own
   existing v1 scope), then that variable's own ministep runs.
   =================================================================== */

/*
   Behavior rate: no dedicated closed-form formula exists in RSiena's
   own R source the way `networkRateEffects()` has one for the network
   (confirmed by direct search - no `behaviorRateEffects` function
   exists); real RSiena's own logic lives in `getBehaviorStartingVals()`
   (R/sienaDataCreate.r). v1 disclosed simplification (see
   the development notes' own unit-26 DESIGN section): use that
   function's own general (non-binary) branch core formula uniformly -
   `max(var(wave-to-wave differences), 0.1 + mean(|differences|))` -
   for both binary and multi-level behavior variables, skipping
   RSiena's own separate binary-specific logistic formula and its own
   `tendency` starting-value refinement (which only affects
   Robbins-Monro's own starting point for the linear-shape coefficient,
   not correctness).
*/
/* RSiena's data-derived starting values for a behavior variable
   (getBehaviorStartingVals() and getEffects(), R/effects.r).
   SaomBehRateStartRange2(): the rate of one period for a behavior whose
   range (maximum - minimum over all waves) is 2: with u = share of actors
   at the minimum who move up and d = share at the maximum who move down,
   each count plus 1, val = u + d (0.5 if above 0.9), rate = -log(1 - val).
   SaomBehLinearStart(): the starting value of the linear shape effect
   ("tendency"), from the changes pooled over all periods. */
real scalar SaomBehRateStartRange2(real colvector s, real colvector e,
	real scalar minv, real scalar maxv) {

	real colvector d
	real scalar m0, m1, x0, x1, val

	d = e - s
	m0 = 1 + sum((s :== minv) :& (d :== 0))
	m1 = 1 + sum((s :== minv) :& (d :> 0))
	x0 = 1 + sum((s :== maxv) :& (d :== 0))
	x1 = 1 + sum((s :== maxv) :& (d :< 0))
	val = m1 / (m0 + m1) + x1 / (x0 + x1)
	if (val > 0.9) val = 0.5
	return(-ln(1 - val))
}

real scalar SaomBehLinearStart(pointer(real colvector) rowvector B,
	real scalar minv, real scalar maxv) {

	real colvector s, d, alld
	real scalar pd, P, m0, m1, x0, x1, t, md, vd

	P = cols(B) - 1
	if (round(maxv - minv) == 2) {
		m0 = m1 = x0 = x1 = 0
		for (pd=1; pd<=P; pd++) {
			s = *B[pd]
			d = *B[pd+1] - s
			m0 = m0 + 1 + sum((s :== minv) :& (d :== 0))
			m1 = m1 + 1 + sum((s :== minv) :& (d :> 0))
			x0 = x0 + 1 + sum((s :== maxv) :& (d :== 0))
			x1 = x1 + 1 + sum((s :== maxv) :& (d :< 0))
		}
		t = ln((m1 * (x0 + x1)) / (x1 * (m0 + m1)))
		return(min((max((t, -2)), 2)))
	}
	alld = J(0, 1, .)
	for (pd=1; pd<=P; pd++) alld = alld \ round(*B[pd+1] - *B[pd])
	md = mean(alld)
	vd = variance(alld)
	if (md < 0.9 * vd) t = 0.5 * ln((md + vd) / (vd - md))
	else t = md / (vd + 1)
	// RSiena trims only from below here (its upper bound is 3/0)
	return(max((t, -3)))
}

real scalar SaomBehaviorRateStart(real colvector startvals, real colvector endvals) {
	real colvector d

	d = endvals - startvals
	return(max((variance(d), 0.1 + mean(abs(d)))))
}

/* SaomBehaviorRateStartMasked: harmonisation unit 35 (missing data) -
   the SAME closed-form starting-rate formula above, but with every
   masked actor's own difference forced to 0 (excluded, "no apparent
   change" - the same neutral-difference convention
   SaomMaskCoevEndowCreationValues() already uses) before the variance/
   mean(abs()) computation. A real, measured gap this codebase's own
   network-side rate formula did NOT have (SaomEstimateRM()/Multi()
   start from the MASKED target distance -
   see SaomCountDifferingMasked()) but this behavior-side formula
   originally did: with `d' computed from RAW, unmasked endvals, even a
   handful of corrupted/imputed-placeholder actor values among a small
   n could dominate variance(d)/mean(abs(d)) and badly miscalibrate the
   whole period's own simulation rate (found via a real, direct
   certification failure - SaomEstimateRMCoevMulti()'s own missing-data
   recovery test occasionally diverged severely on thetaBeh before this
   fix, cscripts/test_nwsaom_mata.do's saom_test_unit35_coevmulti_rec()). */
real scalar SaomBehaviorRateStartMasked(real colvector startvals, real colvector endvals,
	real colvector missMaskBeh) {

	real colvector d
	real scalar i, n

	d = endvals - startvals
	n = rows(d)
	for (i=1; i<=n; i++) if (missMaskBeh[i] != 0) d[i] = 0
	return(max((variance(d), 0.1 + mean(abs(d)))))
}

/* ===================================================================
   SaomSimulateIntervalCoev: plain (non-scored) joint interval
   simulator - the co-evolution analogue of SaomSimulateInterval(),
   directly reusing the already-certified SaomMinistep()/
   SaomBehaviorMinistep() unmodified (unlike the scored version below,
   which must duplicate their internals to also expose the
   softmax-weighted expected-change vector). Mutates G and Beh in
   place. Used wherever a FITTED co-evolution model needs simulating
   forward (postestimation GOF, etc.) - estimation itself uses the
   scored version below.
   =================================================================== */
struct SaomCoevResult {
	real scalar steps
	real scalar nchangesNet
	real scalar nchangesBeh
	real scalar stepsNet		// ministep opportunities of each variable (the rate scores need them separately)
	real scalar stepsBeh
}

struct SaomCoevResult scalar SaomSimulateIntervalCoev(
	class SaomGraph scalar G, class SaomModel scalar M, real rowvector thetaNet,
	class SaomBehavior scalar Beh, class SaomBehaviorModel scalar Mbeh, real rowvector thetaBeh,
	real scalar rateNet, real scalar rateBeh, | real colvector present) {

	struct SaomCoevResult scalar res
	real scalar t, i, picked, totalRateNet, totalRateBeh, grandRate, draw, haspresent, npresent, hasbehsim
	real colvector presentIdx

	// harmonisation unit 33 (composition change) - same optional,
	// backward-compatible convention as every other simulator's own
	// identical parameter; see SaomSimulateInterval()'s own header
	// comment for the full account.
	haspresent = (args() == 9)
	if (haspresent) {
		presentIdx = selectindex(present)
		npresent = length(presentIdx)
	}
	else npresent = G.n

	res.steps = 0
	res.nchangesNet = 0
	res.nchangesBeh = 0
	res.stepsNet = 0
	res.stepsBeh = 0
	totalRateNet = npresent * rateNet
	totalRateBeh = npresent * rateBeh
	grandRate = totalRateNet + totalRateBeh
	hasbehsim = SaomHasBehSim(M)
	if (hasbehsim) SaomBehSimSync(M, Beh.values)	// behsim reads the CURRENT behavior

	t = 0
	while (t < 1) {
		t = t - ln(runiform(1,1)) / grandRate
		if (t < 1) {
			draw = runiform(1,1) * grandRate
			if (draw <= totalRateNet) {
				if (haspresent) i = presentIdx[ceil(runiform(1,1) * npresent)]
				else i = ceil(runiform(1,1) * G.n)
				if (haspresent) picked = SaomMinistep(G, M, thetaNet, i, present)
				else picked = SaomMinistep(G, M, thetaNet, i)
				if (picked != 0) res.nchangesNet = res.nchangesNet + 1
				res.stepsNet = res.stepsNet + 1
			}
			else {
				if (haspresent) i = presentIdx[ceil(runiform(1,1) * npresent)]
				else i = ceil(runiform(1,1) * Beh.n)
				picked = SaomBehaviorMinistep(Beh, G, Mbeh, thetaBeh, i)
				if (picked != 0) {
					res.nchangesBeh = res.nchangesBeh + 1
					if (hasbehsim) SaomBehSimSetValue(M, i, Beh.value(i))
				}
				res.stepsBeh = res.stepsBeh + 1
			}
			res.steps = res.steps + 1
		}
	}
	return(res)
}

/* ===================================================================
   SaomSimulateIntervalCoevScored: the SCORED joint interval simulator
   Robbins-Monro estimation needs (phases 1 and 3 - see
   SaomEstimateRMCoev() below), the co-evolution analogue of
   SaomSimulateIntervalScored(). Deliberately a PARALLEL implementation
   duplicating SaomMinistep()'s/SaomBehaviorMinistep()'s own internals
   (not a call-through), same rationale as
   SaomSimulateIntervalScored()'s own header comment: it needs the
   softmax-weighted EXPECTED change vector (`ebar') alongside the
   CHOSEN alternative's own change vector at every ministep, which the
   plain ministep functions don't expose.

   Score-function identity, generalized to two competing variables
   (verified algebraically, not assumed - see the development notes'
   own unit-26 DESIGN section): at any given ministep, only ONE
   variable acts (chosen via the constant, theta-independent rate
   race), and that variable's own choice probability depends ONLY on
   its OWN theta (via its own evaluation function) - the OTHER
   variable's theta contributes exactly ZERO to this specific
   ministep's own score, since neither the rate-based variable
   selection nor the acting variable's own softmax depends on it. So
   the joint score is simply the concatenation of "network score
   contribution when network acts, zero otherwise" and "behavior score
   contribution when behavior acts, zero otherwise", accumulated
   ministep by ministep exactly as SaomSimulateIntervalScored() already
   does for the network-only case.
   =================================================================== */
struct SaomCoevScoredResult {
	real scalar steps
	real scalar nchangesNet
	real scalar nchangesBeh
	real rowvector scoreNet
	real rowvector scoreBeh
	real rowvector stat		// harmonisation unit 31 - ONLY populated by SaomSimulateIntervalCoevNative() (the native path finally gets the SAME unit-14 optimization SaomSimulateIntervalNative() already had); SaomSimulateIntervalCoevScored() (the Mata path) leaves it empty, matching res.stat's own established convention on the network-only side
	real rowvector statBeh		// harmonisation unit 31 - behavior-side counterpart to `stat' above, same convention
	real scalar stepsNet		// ministep opportunities of each variable - the rate parameters' scores (stepsX/rateX - npresent) need them separately
	real scalar stepsBeh
	real rowvector statBehLag	// native path only (protocol >= 3): behavior statistics of the simulated end behavior on the period's STARTING network (the lagged statistics the co-evolution estimator uses), masked like SaomCoevStatBeh()
	real scalar netdist		// native path only: number of dyads in which the simulated end network differs from the start network (missing dyads excluded) - the network rate's moment statistic
}

struct SaomCoevScoredResult scalar SaomSimulateIntervalCoevScored(
	class SaomGraph scalar G, class SaomModel scalar M, real rowvector thetaNet,
	class SaomBehavior scalar Beh, class SaomBehaviorModel scalar Mbeh, real rowvector thetaBeh,
	real scalar rateNet, real scalar rateBeh, | real colvector present, real rowvector fntype) {

	struct SaomCoevScoredResult scalar res
	real scalar hasfntype
	real matrix chgmat
	real rowvector u, ebar, chosen_chg, chgDown, chgUp
	real scalar t, n, pNet, pBeh, i, j, maxu, denom, draw, draw2, cum, choice, haspresent, npresent
	real scalar totalRateNet, totalRateBeh, grandRate, cur, uDown, uUp, diff, hasbehsim
	real colvector presentIdx

	n = G.n
	pNet = M.nparam()
	pBeh = Mbeh.nparam()
	res.scoreNet = J(1, pNet, 0)
	res.scoreBeh = J(1, pBeh, 0)
	res.steps = 0
	res.nchangesNet = 0
	res.nchangesBeh = 0
	res.stepsNet = 0
	res.stepsBeh = 0
	hasfntype = (args() >= 9) & (cols(fntype) > 0) & any(fntype :!= 0)
	hasbehsim = SaomHasBehSim(M)
	if (hasbehsim) SaomBehSimSync(M, Beh.values)	// behsim reads the CURRENT behavior

	// harmonisation unit 33 (composition change) - same optional,
	// backward-compatible convention as every other simulator's own
	// identical parameter (see SaomSimulateInterval()'s own header
	// comment for the full account). A SINGLE `present' vector gates
	// BOTH variables - network and behavior share the same actor set in
	// co-evolution, so one presence mask suffices for which actor gets
	// ANY kind of ministep opportunity, and (network only) which actors
	// are eligible tie-target alternatives.
	haspresent = (args() == 9)
	if (haspresent) {
		presentIdx = selectindex(present)
		npresent = length(presentIdx)
	}
	else npresent = n

	totalRateNet = npresent * rateNet
	totalRateBeh = npresent * rateBeh
	grandRate = totalRateNet + totalRateBeh

	t = 0
	while (t < 1) {
		t = t - ln(runiform(1,1)) / grandRate
		if (t < 1) {
			draw = runiform(1,1) * grandRate
			if (draw <= totalRateNet) {
				// --- network ministep, scored (SaomSimulateIntervalScored()'s own inner logic, unmodified) ---
				if (haspresent) i = presentIdx[ceil(runiform(1,1) * npresent)]
				else i = ceil(runiform(1,1) * n)
				chgmat = J(n, pNet, 0)
				u = J(1, n, 0)
				maxu = 0
				for (j=1; j<=n; j++) {
					if (j == i) continue
					chgmat[j,.] = hasfntype ? SaomNetworkFullChangeGated(M, fntype, G, i, j) : M.full_change(G, i, j)
					u[j] = thetaNet * chgmat[j,.]'
					if (u[j] > maxu) maxu = u[j]
				}
				denom = exp(0 - maxu)
				for (j=1; j<=n; j++) {
					if (j == i) continue
					denom = denom + exp(u[j] - maxu)
				}
				ebar = J(1, pNet, 0)
				for (j=1; j<=n; j++) {
					if (j == i) continue
					ebar = ebar + (exp(u[j]-maxu)/denom) * chgmat[j,.]
				}
				draw2 = runiform(1,1) * denom
				cum = exp(0 - maxu)
				choice = 0
				chosen_chg = J(1, pNet, 0)
				if (draw2 > cum) {
					for (j=1; j<=n; j++) {
						if (j == i) continue
						cum = cum + exp(u[j] - maxu)
						choice = j
						if (draw2 <= cum) break
					}
					chosen_chg = chgmat[choice, .]
				}
				res.scoreNet = res.scoreNet + (chosen_chg - ebar)
				if (choice != 0) {
					G.toggle(i, choice)
					res.nchangesNet = res.nchangesNet + 1
				}
				res.stepsNet = res.stepsNet + 1
			}
			else {
				// --- behavior ministep, scored (SaomBehaviorMinistep()'s own 3-alternative logic, extended to track ebar/chosen_chg) ---
				if (haspresent) i = presentIdx[ceil(runiform(1,1) * npresent)]
				else i = ceil(runiform(1,1) * Beh.n)
				cur = Beh.value(i)

				uDown = .
				chgDown = J(1, pBeh, 0)
				if (cur > Beh.minval) {
					chgDown = Mbeh.full_change(Beh, G, i, -1)
					uDown = thetaBeh * chgDown'
				}
				uUp = .
				chgUp = J(1, pBeh, 0)
				if (cur < Beh.maxval) {
					chgUp = Mbeh.full_change(Beh, G, i, 1)
					uUp = thetaBeh * chgUp'
				}

				maxu = 0
				if (uDown != . & uDown > maxu) maxu = uDown
				if (uUp != . & uUp > maxu) maxu = uUp

				denom = exp(0 - maxu)
				if (uDown != .) denom = denom + exp(uDown - maxu)
				if (uUp != .) denom = denom + exp(uUp - maxu)

				ebar = J(1, pBeh, 0)
				if (uDown != .) ebar = ebar + (exp(uDown-maxu)/denom) * chgDown
				if (uUp != .) ebar = ebar + (exp(uUp-maxu)/denom) * chgUp
				// "stay"'s own change vector is the zero vector - contributes nothing to ebar

				draw2 = runiform(1,1) * denom
				diff = 0
				chosen_chg = J(1, pBeh, 0)
				if (uDown != . & draw2 <= exp(uDown - maxu)) {
					diff = -1
					chosen_chg = chgDown
					Beh.setvalue(i, cur - 1)
				}
				else {
					if (uDown != .) draw2 = draw2 - exp(uDown - maxu)
					if (draw2 <= exp(0 - maxu)) {
						diff = 0
					}
					else {
						diff = 1
						chosen_chg = chgUp
						Beh.setvalue(i, cur + 1)
					}
				}
				res.scoreBeh = res.scoreBeh + (chosen_chg - ebar)
				if (diff != 0) {
					res.nchangesBeh = res.nchangesBeh + 1
					if (hasbehsim) SaomBehSimSetValue(M, i, Beh.value(i))
				}
				res.stepsBeh = res.stepsBeh + 1
			}
			res.steps = res.steps + 1
		}
	}
	return(res)
}

/* ===================================================================
   Multiplex SAOM, Stage 1 (two networks co-evolving, WITHIN-network
   effects only - no cross-network effects yet, see the development notes'
   own multiplex entry for the full scoping account and the concrete
   follow-on work this deliberately leaves open).

   RSiena's own real mechanism, verified from source
   (EpochSimulation.cpp's chooseVariable()/chooseActor(): a variable is
   picked with probability proportional to its own totalRate() among ALL
   of a model's dependent variables, then an actor within that variable
   proportional to that variable's own per-actor rate) is a fully GENERIC
   N-variable-of-mixed-type mechanism - network+behavior co-evolution
   (SaomEstimateRMCoev() above) and network+network (here) are the exact
   SAME underlying process in real RSiena, just instantiated with
   different variable types. nwsaom's own SaomEstimateRMCoev() is
   hardcoded for exactly one SaomModel + one SaomBehaviorModel rather
   than a true N-variable list; rather than generalize that (a
   materially larger refactor touching the already-certified,
   heavily-relied-on net+behavior path), this is a PARALLEL
   implementation for exactly two SaomModel/SaomGraph instances -
   simpler in some ways than the net+behavior case, since both
   "variables" are the identical class (no SaomBehavior-specific
   min/max-value clamping, endowment/creation patching, or
   overallMean/simMean bookkeeping to carry).

   The two-network scored simulator below is NOT new logic - both of its
   branches are the IDENTICAL network-ministep mechanism already
   certified inside SaomSimulateIntervalCoevScored()'s own network
   branch (softmax over M.full_change() across every alternative alter,
   ebar/chosen_chg score-function bookkeeping), instantiated once per
   network rather than once for network + once for behavior. This is
   deliberately a duplication, not a call-through, matching this file's
   own established rationale elsewhere for why the scored simulators
   are hand-duplicated rather than composed (the softmax-weighted
   ebar/chosen_chg pair isn't exposed by the plain, unscored ministep
   helpers).

   v1 Stage-1 scope, matching how SaomEstimateRM() itself started before
   later units added present()/missMask()/N-wave chaining incrementally:
   exactly two waves, no composition change, no missing data, no native
   (C) port (falls through to pure Mata unconditionally) - each a
   disclosed, concretely-specified follow-on in the development notes,
   not a silent gap.
   =================================================================== */
struct SaomCoevNetNetScoredResult {
	real scalar steps
	real scalar steps1		// ministeps of network 1 (the rate-1 score is steps1/rate1 - n)
	real scalar steps2
	real scalar dist1		// native only: dyads in which network 1's end state differs from its start
	real scalar dist2
	real scalar nchanges1
	real scalar nchanges2
	real rowvector score1
	real rowvector score2
	real rowvector stat1		// native-only (SaomSimIntCoevNNNative()): the final simulated statistic vector for network 1, computed natively on the same final graph state - lets the caller skip a second Mata full_statistic() pass, mirroring the single-network native path's own res.stat optimization. Empty on the Mata path (SaomSimulateIntervalCoevNetNet() never sets it) - callers must branch on which simulator they called, not on whether this field happens to be populated.
	real rowvector stat2		// same, network 2
}

/* Native-first (per direct instruction) eligibility/termcode mapping for
   the two-network multiplex case - a SEPARATE, deliberately minimal
   helper from SaomNativeSetup() (the single-network mapping), not an
   extension of it: reusing SaomNativeSetup() directly would flag
   "crprod" as unrecognized and force cfg.eligible=0 for every multiplex
   model, since that function's own dispatch table has no entry for a
   cross-network effect (crprod was built Mata-only; this is its own
   first native consumer). v1 scope, matching
   SaomSimIntCoevNNNative()'s own restricted termcode set:
   outdegree/reciprocity/crprod only - anything else (nodecov, transtrip,
   isolatenet, ...) forces the existing, fully-general Mata fallback for
   the whole model, never a silent partial/wrong native run. */
struct SaomNNNativeConfig {
	real rowvector termcodes1, p1_1, termcodes2, p1_2
	real scalar eligible
}
struct SaomNNNativeConfig scalar SaomNativeSetupNN(class SaomModel scalar M1, class SaomModel scalar M2){
	struct SaomNNNativeConfig scalar cfg
	real scalar t
	string scalar nm

	cfg.termcodes1 = J(1, M1.nterms, 0)
	cfg.p1_1 = J(1, M1.nterms, 0)
	cfg.termcodes2 = J(1, M2.nterms, 0)
	cfg.p1_2 = J(1, M2.nterms, 0)
	cfg.eligible = 1

	for (t=1; t<=M1.nterms; t++) {
		nm = M1.names[t]
		if (nm == "outdegree") cfg.termcodes1[t] = 1
		else if (nm == "reciprocity") cfg.termcodes1[t] = 2
		else if (nm == "crprod") cfg.termcodes1[t] = 22
		else cfg.eligible = 0
	}
	for (t=1; t<=M2.nterms; t++) {
		nm = M2.names[t]
		if (nm == "outdegree") cfg.termcodes2[t] = 1
		else if (nm == "reciprocity") cfg.termcodes2[t] = 2
		else if (nm == "crprod") cfg.termcodes2[t] = 22
		else cfg.eligible = 0
	}
	return(cfg)
}

/* Native-first (per direct instruction) two-network ministep simulator -
   direct C port of SaomSimulateIntervalCoevNetNet() immediately above
   (native/saom_sim.c's own new argc>=3-dispatched branch in
   stata_call()), NOT a wrapper around the Mata version. Unlike that
   function, this one operates on G1/G2's OWN OBSERVED ties directly
   (never mutates them - the native side builds its own internal
   graph_t copies from the ties written to the frame below) and returns
   the FINAL simulated statistic vector (`res.stat1'/`res.stat2')
   computed natively on that final state, so the caller needs neither a
   SaomCopyGraph() working-copy pair NOR a second M.full_statistic()
   pass - eliminating both real, measured costs the Mata phase-2 loop
   otherwise pays on every single replicate. Score is NOT supported
   (returned as all-zero) - phase 1's own smaller-replicate Jacobian
   estimate, which needs it, stays on the Mata path; this native path is
   used for phase 2 only, where the actual 42x benchmark gap lived. */
/* SaomSetupNNFrame: writes G1/G2's OWN OBSERVED starting ties into the
   shared __saom_native_nn frame ONCE. Split out of
   SaomSimIntCoevNNNative() below after a direct A/B measurement found
   the two-graph native path giving only a modest ~1.27x speedup
   (70.7s vs the Mata path's 89.9s) despite the ministep loop itself
   being fully native - traced to this exact function re-calling
   G1.all_ties()/G2.all_ties() (an O(n) materialization) and rewriting
   the dataset via st_store()/st_addvar()/st_addobs() on EVERY SINGLE
   phase-2 replicate, even though G1obs_start/G2obs_start (the only
   graphs the native phase-2 loop ever reads - see
   SaomEstimateRMCoevNetNet()'s own phase-2 branch, which passes
   G1obs_start/G2obs_start directly, never a working copy) are fixed for
   the ENTIRE phase-2 loop. Call this ONCE before that loop starts;
   SaomSimIntCoevNNNative() itself now only ever updates theta/rate/seed
   per replicate - it does not touch the dataset at all. Returns the two
   real starting tie counts (needed by every per-replicate argstr, cheap
   to keep as plain scalars rather than re-deriving from `nn' each call). */
struct SaomNNFrameSetup {
	real matrix ties1, ties2
}
struct SaomNNFrameSetup scalar SaomSetupNNFrame(class SaomGraph scalar G1, class SaomGraph scalar G2){
	struct SaomNNFrameSetup scalar nn
	real scalar n, nties1, nties2, neededrows, junk
	string scalar origframe

	n = G1.n
	nn.ties1 = G1.all_ties()
	nn.ties2 = G2.all_ties()
	nties1 = rows(nn.ties1)
	nties2 = rows(nn.ties2)

	// sized for the full dyad space, not just the starting tie count -
	// the plugin writes back however many ties the simulation ends
	// with (which can exceed the starting count) into these SAME
	// columns, and every subsequent replicate's own re-write (in
	// SaomSimIntCoevNNNative() below) must fit in the space sized here -
	// this is a ONE-TIME check, done once for the whole phase-2 loop.
	neededrows = max((nties1, nties2, n*(n-1), 1))

	origframe = st_framecurrent()
	stata("capture frame create __saom_native_nn")
	st_framecurrent("__saom_native_nn")
	if (st_nvar() == 0) {
		junk = st_addvar("double", "v1"); junk = st_addvar("double", "v2")
		junk = st_addvar("double", "v3"); junk = st_addvar("double", "v4")
	}
	if (st_nobs() < neededrows) st_addobs(neededrows - st_nobs())
	st_framecurrent(origframe)
	return(nn)
}

struct SaomCoevNetNetScoredResult scalar SaomSimIntCoevNNNative(
	real scalar n, real matrix ties1, real rowvector tc1, real rowvector p1a, real rowvector theta1,
	real matrix ties2, real rowvector tc2, real rowvector p2a, real rowvector theta2,
	real scalar rate1, real scalar rate2){

	struct SaomCoevNetNetScoredResult scalar res
	real scalar nterms1, nterms2, nties1, nties2, i, rngseed
	string scalar argstr0, argstr1, argstr2, argstrnn, cmd
	string scalar origframe

	nterms1 = cols(tc1)
	nterms2 = cols(tc2)
	nties1 = rows(ties1)
	nties2 = rows(ties2)

	origframe = st_framecurrent()
	st_framecurrent("__saom_native_nn")
	// re-write the OBSERVED starting ties fresh before every single
	// replicate - cheap (a plain st_store() of an already-computed
	// matrix, not a graph traversal) but essential for correctness: the
	// plugin overwrites these same columns with its own FINAL simulated
	// state on return (see native/saom_sim.c's own write-back), and
	// every phase-2 replicate must restart from the true observed
	// network, never chain from the PRIOR replicate's own end state
	// (exactly matching the Mata path's own fresh SaomCopyGraph() per
	// iteration) - the real correctness bug an earlier version of this
	// optimization had, caught before certification, not after.
	if (nties1 > 0) st_store((1::nties1), ("v1","v2"), ties1)
	if (nties2 > 0) st_store((1::nties2), ("v3","v4"), ties2)

	rngseed = floor(runiform(1,1) * 2147483647)

	argstr0 = strofreal(n) + " " + strofreal(nties1) + " " + strofreal(nterms1)
	for (i=1; i<=nterms1; i++) argstr0 = argstr0 + " " + strofreal(tc1[i]) + " " + strofreal(p1a[i], "%25.17g") + " " + strofreal(theta1[i], "%25.17g")
	argstr0 = argstr0 + " " + strofreal(rate1, "%25.17g")

	argstr1 = strofreal(n) + " " + strofreal(nties2) + " " + strofreal(nterms2)
	for (i=1; i<=nterms2; i++) argstr1 = argstr1 + " " + strofreal(tc2[i]) + " " + strofreal(p2a[i], "%25.17g") + " " + strofreal(theta2[i], "%25.17g")
	argstr1 = argstr1 + " " + strofreal(rate2, "%25.17g")

	argstr2 = strofreal(rngseed, "%12.0f")

	// Single combined string (matching every other native call site's own
	// convention in this file - see e.g. SaomEstimateRM()'s own
	// single-graph `plugin call`), NOT three separate quoted arguments -
	// harmonisation follow-up unit testing whether the three-string form
	// itself was the source of a ~45ms/call anomaly measured on the
	// original three-string version. "NNMULTIPLEX|" is a sentinel prefix
	// the C side checks for BEFORE falling back to the ordinary
	// single-graph parse, since dispatch can no longer key off argc
	// (both paths now pass argc==1).
	argstrnn = "NNMULTIPLEX|" + argstr0 + "|" + argstr1 + "|" + argstr2

	stata("capture program saomnativesim, plugin using(" + char(34) + SaomNativePluginPath() + char(34) + ")")
	cmd = "plugin call saomnativesim v1 v2 v3 v4, " + char(34) + argstrnn + char(34)
	stata(cmd)

	res.steps = st_numscalar("__saom_native_nn_steps")
	res.steps1 = st_numscalar("__saom_native_nn_steps1")		// protocol >= 5
	res.steps2 = st_numscalar("__saom_native_nn_steps2")
	res.dist1 = st_numscalar("__saom_native_nn_dist1")
	res.dist2 = st_numscalar("__saom_native_nn_dist2")
	res.nchanges1 = st_numscalar("__saom_native_nn_nch1")
	res.nchanges2 = st_numscalar("__saom_native_nn_nch2")
	// Real score-function values (harmonisation follow-up): the C side
	// now accumulates the SAME "chosen - E_p[change]" identity the
	// single-graph native path already certifies, per network - no
	// longer the all-zero stub that blocked phase 1/3 from ever using
	// this native path (they need a real score for the Jacobian/
	// t-ratio, phase 2 does not, which is why phase 2 alone could use
	// this function safely before this fix).
	res.score1 = J(1, nterms1, 0)
	for (i=1; i<=nterms1; i++) res.score1[i] = st_numscalar("__saom_native_nn_score1_" + strofreal(i))
	res.score2 = J(1, nterms2, 0)
	for (i=1; i<=nterms2; i++) res.score2[i] = st_numscalar("__saom_native_nn_score2_" + strofreal(i))
	res.stat1 = J(1, nterms1, 0)
	for (i=1; i<=nterms1; i++) res.stat1[i] = st_numscalar("__saom_native_nn_stat1_" + strofreal(i))
	res.stat2 = J(1, nterms2, 0)
	for (i=1; i<=nterms2; i++) res.stat2[i] = st_numscalar("__saom_native_nn_stat2_" + strofreal(i))

	st_framecurrent(origframe)
	return(res)
}

struct SaomCoevNetNetScoredResult scalar SaomSimulateIntervalCoevNetNet(
	class SaomGraph scalar G1, class SaomModel scalar M1, real rowvector theta1,
	class SaomGraph scalar G2, class SaomModel scalar M2, real rowvector theta2,
	real scalar rate1, real scalar rate2) {

	struct SaomCoevNetNetScoredResult scalar res
	real matrix chgmat
	real rowvector u, ebar, chosen_chg
	real scalar t, n, p1, p2, i, j, maxu, denom, draw, draw2, cum, choice
	real scalar totalRate1, totalRate2, grandRate

	n = G1.n
	p1 = M1.nparam()
	p2 = M2.nparam()
	res.score1 = J(1, p1, 0)
	res.score2 = J(1, p2, 0)
	res.steps = 0
	res.steps1 = 0
	res.steps2 = 0
	res.nchanges1 = 0
	res.nchanges2 = 0

	totalRate1 = n * rate1
	totalRate2 = n * rate2
	grandRate = totalRate1 + totalRate2

	t = 0
	while (t < 1) {
		t = t - ln(runiform(1,1)) / grandRate
		if (t < 1) {
			draw = runiform(1,1) * grandRate
			if (draw <= totalRate1) {
				// --- network 1 ministep, scored - identical mechanism to
				// SaomSimulateIntervalCoevScored()'s own network branch.
				i = ceil(runiform(1,1) * n)
				chgmat = J(n, p1, 0)
				u = J(1, n, 0)
				maxu = 0
				for (j=1; j<=n; j++) {
					if (j == i) continue
					chgmat[j,.] = M1.full_change(G1, i, j)
					u[j] = theta1 * chgmat[j,.]'
					if (u[j] > maxu) maxu = u[j]
				}
				denom = exp(0 - maxu)
				for (j=1; j<=n; j++) {
					if (j == i) continue
					denom = denom + exp(u[j] - maxu)
				}
				ebar = J(1, p1, 0)
				for (j=1; j<=n; j++) {
					if (j == i) continue
					ebar = ebar + (exp(u[j]-maxu)/denom) * chgmat[j,.]
				}
				draw2 = runiform(1,1) * denom
				cum = exp(0 - maxu)
				choice = 0
				chosen_chg = J(1, p1, 0)
				if (draw2 > cum) {
					for (j=1; j<=n; j++) {
						if (j == i) continue
						cum = cum + exp(u[j] - maxu)
						choice = j
						if (draw2 <= cum) break
					}
					chosen_chg = chgmat[choice, .]
				}
				res.score1 = res.score1 + (chosen_chg - ebar)
				if (choice != 0) {
					G1.toggle(i, choice)
					res.nchanges1 = res.nchanges1 + 1
				}
				res.steps1 = res.steps1 + 1
			}
			else {
				// --- network 2 ministep, scored - same mechanism, second network.
				i = ceil(runiform(1,1) * n)
				chgmat = J(n, p2, 0)
				u = J(1, n, 0)
				maxu = 0
				for (j=1; j<=n; j++) {
					if (j == i) continue
					chgmat[j,.] = M2.full_change(G2, i, j)
					u[j] = theta2 * chgmat[j,.]'
					if (u[j] > maxu) maxu = u[j]
				}
				denom = exp(0 - maxu)
				for (j=1; j<=n; j++) {
					if (j == i) continue
					denom = denom + exp(u[j] - maxu)
				}
				ebar = J(1, p2, 0)
				for (j=1; j<=n; j++) {
					if (j == i) continue
					ebar = ebar + (exp(u[j]-maxu)/denom) * chgmat[j,.]
				}
				draw2 = runiform(1,1) * denom
				cum = exp(0 - maxu)
				choice = 0
				chosen_chg = J(1, p2, 0)
				if (draw2 > cum) {
					for (j=1; j<=n; j++) {
						if (j == i) continue
						cum = cum + exp(u[j] - maxu)
						choice = j
						if (draw2 <= cum) break
					}
					chosen_chg = chgmat[choice, .]
				}
				res.score2 = res.score2 + (chosen_chg - ebar)
				if (choice != 0) {
					G2.toggle(i, choice)
					res.nchanges2 = res.nchanges2 + 1
				}
				res.steps2 = res.steps2 + 1
			}
			res.steps = res.steps + 1
		}
	}
	return(res)
}

/* SaomEstimateRMCoevNetNet: two co-evolving networks (nwsaom multiplex),
   two waves. Unconditional Method of Moments, as RSiena estimates any
   model with more than one dependent variable: parameters (theta1,
   theta2, rate1, rate2), estimated jointly by SaomRMCore(). Statistics:
   each network's effect statistics on its end state, and each network's
   distance from its starting observation (the rate statistics, targets
   = the observed distances); rate scores steps_k/rate_k - n.
   A cross-network effect (crprod: a tie of network 1 in a dyad where
   network 2 has a tie) reads the other network's CURRENT state in the
   ministeps but its START-of-period state in the statistics (targets and
   simulated), as RSiena does: on a two-network s50 example RSiena's
   crprod targets are sum(x1(t2) * x2(t1)). */
/* ===================================================================
   protocol 52: several co-evolving networks (nwsaom multinet). Two one-mode directed networks, any number of waves (the same for both), the
   unconditional Method of Moments by SaomRMCore(); the simulation, the observed statistics and every cross-network term are native (the plugin's
   MNRUN / MNOBS), there is no Mata twin. Parameters: theta1, theta2, rate1 (per period), rate2 (per period). Cross-network statistics read the OTHER
   network at the START of the period, the ministeps its current state (RSiena).
   =================================================================== */
string scalar SaomBatchSlotTag() {
	pointer(real scalar) scalar ps
	ps = findexternal("__saom_bslot")
	if (ps == NULL) return("")
	if (*ps >= . | *ps < 1) return("")
	return(strofreal(*ps))
}
void SaomSetBatchSlot(real scalar k) {
	external real scalar __saom_bslot
	__saom_bslot = k
}
real rowvector SaomMNCodes() return((0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12))
string rowvector SaomMNCrossNames() return(("crprod", "crprodrecip", "crprodmutual", "from", "frommutual", "fromany", "to", "toback", "torecip", "clxwx", "clxwx1", "clxwx2", "mixedinxw", ///
	"inpopintn", "inactintn", "crprodinactintn", "outpopintn", "outactintn", "divoutegointn", "divinegointn", "divoutaltintn", "divinaltintn", "avdegintn", "absoutdiffintn", "both", ///
	"outoutactintn", "outoutavintn", "dist2outinactintn", "outoutdist2actintn", "outoutdist2avintn", "ndist2actintn", "doubleoutact", ///
	"closure", "cyclosure", "sharedin", "wwxee", "wwxfr", "wxxfe", "wxxer", "xwxer", "xwxfe", "jinmix", "joutmix", "gwespffmix", "gwespbbmix", "gwespbfmix", "gwespfbmix", "gwesprrmix", ///
	"inpopoutw", "sharedto", "avalt2mtie", "avalt2mtot", "doubleinpop", "toany", "betweenpop", "fromwindoo", "fromwindow", "fromwindwo"))
/* RSiena's default effect parameters (allEffects.csv column parm) */
real scalar SaomMNDefaultParam(string scalar eff) {
	if (anyof(("inpopintn", "inactintn", "crprodinactintn", "outpopintn", "outactintn", "divoutegointn", "divinegointn", "divoutaltintn", "divinaltintn", "avdegintn", "doubleoutact"), eff)) return(2)
	if (anyof(("gwespffmix", "gwespbbmix", "gwespbfmix", "gwespfbmix", "gwesprrmix", "gwespmix"), eff)) return(69)
	if (eff == "sharedto" | eff == "doubleinpop") return(eff == "sharedto" ? 3 : 2)
	if (eff == "betweenpop") return(2)
	if (anyof(("fromwindoo", "fromwindow", "fromwindwo"), eff)) return(1)
	if (eff == "avalt2mtie" | eff == "avalt2mtot") return(eff == "avalt2mtie" ? 1 : 1)
	if (anyof(("absoutdiffintn", "both", "outoutactintn", "outoutavintn", "dist2outinactintn", "outoutdist2actintn", "outoutdist2avintn", "ndist2actintn"), eff)) return(1)
	return(0)
}
/* a native-only cross-network term; code = 3000 + v */
void SaomMNAddCross(class SaomModel scalar M, string scalar eff, real scalar n, real scalar p1, real scalar avOther, real scalar avOwn, real scalar avSqOther, | real scalar avOutOther, real scalar mOther) {
	class SaomTermData scalar td
	real scalar k, v
	string rowvector nm
	nm = SaomMNCrossNames()
	v = -1
	// gwespMix is RSiena's name of gwespFBMix for a non-directed other network (the same effect)
	for (k=1; k<=cols(nm); k++) if (nm[k] == (eff == "gwespmix" ? "gwespfbmix" : eff)) v = k - 1
	if (v < 0) {
		errprintf("nwsaom multinet: unknown cross-network effect " + eff + "; available: " + invtokens(nm) + "\n")
		exit(198)
	}
	td = SaomTermData()
	td.levels = (3000 + v \ 0)
	td.decay = p1
	td.attr = J(max((n, 8)), 1, 0)
	td.attr[1] = avOther
	td.attr[2] = avOwn
	td.attr[3] = avSqOther
	// protocol 90: the other network's average out-degree and its number of receivers (a two-mode member: the sides differ)
	if (args() >= 9) {
		td.attr[4] = avOutOther
		td.attr[5] = mOther
	}
	M.addterm("nat_x" + eff, 1, &stat_saom_nat(), &change_saom_nat(), td, ("x_" + eff))
}
/* protocol 56: cross-network effects with a constant covariate (term code 3100 + w); eff:var[:#] */
string rowvector SaomMNCovNames() return(("samewwclosure", "diffwwclosure", "jumpwwclosure", "jumpfrom", "jumpsharedin", "samewxclosure", "diffwxclosure", "jumpwxclosure", "homwxclosure", ///
	"samexwclosure", "diffxwclosure", "covnetnet", "homcovnetnet", "contrastcovnetnet", "alldifcovnetnet", "covnetnetin", "homcovnetnetin", "contrastcovnetnetin", "alldifcovnetnetin", ///
	"inpopintnx", "inactintnx", "outpopintnx", "outactintnx", "samexinpopintn", "samexinactintn", "samexoutpopintn", "samexoutactintn", "altdist2w", "totdist2w", "simdist2w", ///
	"altindist2w", "totindist2w", "simegodist2w", "simegoindist2w"))
void SaomMNAddCrossCov(class SaomModel scalar M, string scalar eff, string scalar vn, real scalar n, real scalar p1) {
	class SaomTermData scalar td
	string rowvector nm
	real colvector X, XE
	real scalar k, w, rng, sm, nact
	nm = SaomMNCovNames()
	w = -1
	for (k=1; k<=cols(nm); k++) if (nm[k] == eff) w = k - 1
	if (w < 0) {
		errprintf("nwsaom multinet: unknown covariate cross-network effect " + eff + "; available: " + invtokens(nm) + "\n")
		exit(198)
	}
	if (vn == "behavior") {
		// protocol 65: the co-evolving behavior as the covariate of the cross-network effect (the dynamic variant, code + 1000)
		external pointer(real colvector) rowvector __nwsaom_mn_Bw
		real colvector allb
		real scalar bmean, brng, psim
		if (cols(__nwsaom_mn_Bw) == 0) {
			errprintf("nwsaom multinet: " + eff + ":behavior needs behavior().\n")
			exit(198)
		}
		allb = *__nwsaom_mn_Bw[1]
		for (k=2; k<=cols(__nwsaom_mn_Bw); k++) allb = allb \ *__nwsaom_mn_Bw[k]
		bmean = SaomBehCentre(allb)
		brng = max(allb) - min(allb)
		if (brng <= 0) brng = 1
		psim = p1
		if (anyof(("simdist2w", "simegodist2w", "simegoindist2w"), eff)) psim = saom_similarity_mean(__nwsaom_mn_Bw, brng)
		SaomRegNatBeh(M, "xc_" + eff, 3100 + w, *__nwsaom_mn_Bw[1], bmean, psim, 1 / brng)
		return
	}
	// protocol 90: with a two-mode member the covariate belongs to the actors (the first observations); the events get 0
	nact = n
	if (findexternal("__nwsaom_mn_nA") != NULL) if (*findexternal("__nwsaom_mn_nA") > 0) nact = *findexternal("__nwsaom_mn_nA")
	// protocol 130: a covariate of the EVENTS of the two-mode member (RSiena: a covariate of the second node set), recognised by the node data: values for the events only, the actors missing
	XE = (nact < n ? SaomMNEventData(vn, nact, n) : J(0, 1, .))
	if (rows(XE) > 0) {
		if (SaomNativePluginVersion() < 130) {
			errprintf("{p 0 2 2}nwsaom multinet: a covariate of the events needs a newer plugin; update it, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom).{p_end}\n")
			exit(198)
		}
		if (!anyof(("altdist2w", "totdist2w", "simdist2w", "outactintnx", "outpopintnx"), eff)) {
			errprintf("nwsaom multinet: " + eff + "(): " + vn + " is a covariate of the events; RSiena offers a covariate of the events only for altdist2w, totdist2w, simdist2w, outactintnx and outpopintnx.\n")
			exit(198)
		}
		if (anyof(("outactintnx", "outpopintnx"), eff) & n - nact < nact) {
			errprintf("nwsaom multinet: " + eff + "(): a covariate of the events needs at least as many events as actors (RSiena reads it with the index of an actor).\n")
			exit(198)
		}
		td = SaomTermData()
		td.levels = (3100 + w \ 0)
		td.decay = p1
		td.attr = J(nact, 1, 0) \ (XE :- mean(XE))
		if (eff == "simdist2w") {
			rng = max(XE) - min(XE)
			if (rng <= 0) rng = 1
			td.decay = SaomSimMean(XE)
			td.attr = J(nact, 1, 0) \ ((XE :- mean(XE)) :/ rng)
		}
		M.addterm("nat_xc" + eff, 1, &stat_saom_nat(), &change_saom_nat(), td, ("xc_" + eff + "_" + vn))
		return
	}
	if (nact < n) X = SaomMNActorData(vn, nact, n)
	else X = st_data(1::n, vn)
	if (any(X :>= .)) {
		errprintf("nwsaom multinet: " + eff + "(): " + vn + " has missing values (not supported).\n")
		exit(198)
	}
	td = SaomTermData()
	td.levels = (3100 + w \ 0)
	td.decay = p1
	td.attr = (X :- mean(X)) \ J(n - nact, 1, 0)
	if (anyof(("simdist2w", "simegodist2w", "simegoindist2w"), eff)) {
		rng = max(X) - min(X)
		if (rng <= 0) rng = 1
		td.decay = SaomSimMean(X)
		td.attr = ((X :- mean(X)) :/ rng) \ J(n - nact, 1, 0)
	}
	M.addterm("nat_xc" + eff, 1, &stat_saom_nat(), &change_saom_nat(), td, ("xc_" + eff + "_" + vn))
}
/* protocol 90: cross-network effects with a dyadic covariate (a Stata matrix; centred by its mean as RSiena): toU (code 3200), sharedToU (3201), avAltU.2M.tie (3202); eff:matrix[:#] */
string rowvector SaomMNDyNames() return(("tou", "sharedtou", "avaltutie"))
real scalar SaomMNDyDefaultParam(string scalar eff) return(eff == "tou" ? 0 : 1)
void SaomMNAddCrossDy(class SaomModel scalar M, string scalar eff, string scalar matname, real scalar n, real scalar p1, real scalar coloff) {
	class SaomTermData scalar td
	string rowvector nm
	real matrix X, W
	real scalar k, w, m, nact, ncol
	nm = SaomMNDyNames()
	w = -1
	for (k=1; k<=cols(nm); k++) if (nm[k] == eff) w = k - 1
	if (w < 0) {
		errprintf("nwsaom multinet: unknown dyadic-covariate cross-network effect " + eff + "; available: " + invtokens(nm) + "\n")
		exit(198)
	}
	nact = n
	if (findexternal("__nwsaom_mn_nA") != NULL) if (*findexternal("__nwsaom_mn_nA") > 0) nact = *findexternal("__nwsaom_mn_nA")
	X = st_matrix(matname)
	ncol = (coloff > 0 ? n - nact : nact)
	if (rows(X) != nact | cols(X) != ncol) {
		errprintf("nwsaom multinet: " + eff + ": the matrix " + matname + " must be " + strofreal(nact) + " x " + strofreal(ncol) + " (the actors by the receivers of the other network).\n")
		exit(198)
	}
	if (any(X :>= .)) {
		errprintf("nwsaom multinet: " + eff + ": the matrix " + matname + " has missing values (not supported).\n")
		exit(198)
	}
	if (ncol == nact) W = SaomDyadPrep(X, 1, m)
	else {
		// an actors x events matrix: the mean over all cells
		m = mean(vec(X))
		W = X :- m
	}
	if (nact < n) W = (J(nact, coloff, 0), W, J(nact, n - coloff - cols(W), 0)) \ J(n - nact, n, 0)
	td = SaomTermData()
	td.levels = (3200 + w \ 0)
	td.decay = p1
	td.edgecovmat = W
	M.addterm("nat_xd" + eff, 1, &stat_saom_nat(), &change_saom_nat(), td, ("xd_" + eff + "_" + matname))
}
/* a CHANGING covariate (RSiena varCovar: one variable per period, vlist = the variables of the periods) in a cross-network covariate effect; centred by the mean of all periods' values */
void SaomMNAddCrossCovTV(class SaomModel scalar M, string scalar eff, string scalar vlist, real scalar n, real scalar p1, real scalar nper) {
	class SaomTermData scalar td
	string rowvector nm
	string colvector md
	real colvector ia
	real scalar k, w, m, nact, am
	nm = SaomMNCovNames()
	w = -1
	for (k=1; k<=cols(nm); k++) if (nm[k] == eff) w = k - 1
	if (w < 0) {
		errprintf("nwsaom multinet: unknown covariate cross-network effect " + eff + "; available: " + invtokens(nm) + "\n")
		exit(198)
	}
	if (anyof(("simdist2w", "simegodist2w", "simegoindist2w"), eff)) {
		errprintf("nwsaom multinet: " + eff + " is not available with a changing covariate.\n")
		exit(198)
	}
	nact = n
	if (findexternal("__nwsaom_mn_nA") != NULL) if (*findexternal("__nwsaom_mn_nA") > 0) nact = *findexternal("__nwsaom_mn_nA")
	td = SaomTermData()
	td.decay = p1
	if (nact == n) SaomCovTVAttr(td, vlist, n, nper, 1, m)
	else if (st_nobs() == nact) {
		SaomCovTVAttr(td, vlist, nact, nper, 1, m)
		td.attrpd = td.attrpd \ J(n - nact, nper, 0)
		td.attr = td.attrpd[., 1]
	}
	else {
		am = 2
		if (findexternal("__nwsaom_mn_actmode") != NULL) am = *findexternal("__nwsaom_mn_actmode")
		md = st_sdata(., "_nwmode")
		ia = selectindex(md :== strofreal(am))
		// the actors come first in the embedded graph: their values (in the order of the actors) in rows 1..nact, zeros for the events
		SaomCovTVAttr(td, vlist, n, nper, 1, m, ia)
		td.attrpd = td.attrpd[ia, .] \ J(n - nact, nper, 0)
		td.attr = td.attrpd[., 1]
	}
	td.levels = (3100 + w \ 0)
	M.addterm("nat_xc" + eff, 1, &stat_saom_nat(), &change_saom_nat(), td, ("xc_" + eff + "_" + tokens(vlist)[1]))
}
/* the within-network effects: structural ones by name, covariate ones by (name, variable) */
void SaomMNAddEff(class SaomModel scalar M, string scalar eff, string scalar vn, real scalar n, real scalar p1) {
	class SaomTermData scalar td
	real scalar m
	td = SaomTermData()
	if (eff == "outdegree") M.addterm("outdegree", 1, &sn_stat_edges(), &sn_change_edges(), td, ("outdegree"))
	else if (eff == "reciprocity") M.addterm("reciprocity", 1, &sn_stat_mutual(), &sn_change_mutual(), td, ("reciprocity"))
	else if (eff == "transtrip") M.addterm("transtrip", 1, &stat_saom_transtrip(), &change_saom_transtrip(), td, ("transtrip"))
	else if (eff == "cycle3") M.addterm("cycle3", 1, &stat_saom_cycle3(), &change_saom_cycle3(), td, ("cycle3"))
	else if (eff == "transmedtrip") M.addterm("transmedtrip", 1, &stat_saom_transmedtrip(), &change_saom_transmedtrip(), td, ("transmedtrip"))
	else if (eff == "cycle4") M.addterm("cycle4", 1, &stat_saom_cycle4(), &change_saom_cycle4(), td, ("cycle4"))
	else if (eff == "indegpop") M.addterm("indegpopularity", 1, &stat_saom_indegpop(), &change_saom_indegpop(), td, ("indegpopularity"))
	else if (eff == "outact") M.addterm("outactivity", 1, &stat_saom_outactivity(), &change_saom_outactivity(), td, ("outactivity"))
	else if (eff == "egox") SaomRegCov(M, "nodeocov", vn, n, 1, td, ("egox_" + vn), m)
	else if (eff == "altx") SaomRegCov(M, "nodeicov", vn, n, 1, td, ("altx_" + vn), m)
	else if (eff == "samex") SaomRegCov(M, "nodematch", vn, n, 1, td, ("samex_" + vn), m)
	else if (eff == "simx") SaomRegCov(M, "simcov", vn, n, 1, td, ("simx_" + vn), m)
	else if (eff == "behsim" | eff == "behegox" | eff == "behaltx" | eff == "behegoplusalt") {
		// the co-evolving behavior as the covariate (needs behavior()); the statistic uses the starting behavior, the simulation the live one
		external pointer(real colvector) rowvector __nwsaom_mn_Bw
		real colvector allb
		real scalar k, brng
		if (cols(__nwsaom_mn_Bw) == 0) {
			errprintf("nwsaom multinet: " + eff + " needs behavior().\n")
			exit(198)
		}
		allb = *__nwsaom_mn_Bw[1]
		for (k=2; k<=cols(__nwsaom_mn_Bw); k++) allb = allb \ *__nwsaom_mn_Bw[k]
		brng = max(allb) - min(allb)
		if (brng <= 0) {
			errprintf("nwsaom multinet: " + eff + ": the behavior variable does not vary.\n")
			exit(198)
		}
		td.attr = *__nwsaom_mn_Bw[1]
		if (eff == "behsim") {
			td.decay = brng
			td.center = saom_similarity_mean(__nwsaom_mn_Bw, brng)
			M.addterm("behsim", 1, &stat_saom_behsim(), &change_saom_behsim(), td, ("behsim"))
		}
		else {
			td.center = SaomBehCentre(allb)
			if (eff == "behegox") M.addterm("behegox", 1, &stat_saom_behegox(), &change_saom_behegox(), td, ("behegox"))
			else if (eff == "behaltx") M.addterm("behaltx", 1, &stat_saom_behaltx(), &change_saom_behaltx(), td, ("behaltx"))
			else M.addterm("behegoplusalt", 1, &stat_saom_behegoplusalt(), &change_saom_behegoplusalt(), td, ("behegoplusalt"))
		}
	}
	else if (eff == "netbeh") SaomMNAddNetBeh(M, vn)
	else {
		errprintf("nwsaom multinet: unknown effect " + eff + "; available: outdegree reciprocity transtrip cycle3 transmedtrip cycle4 indegpop outact egox:var altx:var samex:var simx:var behsim behegox behaltx behegoplusalt netbeh:effect\n")
		exit(198)
	}
}

/* ===================================================================
   protocol 90: a TWO-MODE (bipartite) network as a member of several co-evolving networks. Every member is embedded in the graph on all nodes of the two-mode
   network: the actors first (1..nA, the nodes of the one-mode member), then the events (nA+1..n). The two-mode member can only change actor -> event dyads, the
   one-mode member (its n nodes: the actors, then isolated nodes for the events) only actor -> actor dyads; every other dyad is structural (fixed). Externals:
   __nwsaom_mn_nA (actors; 0 = no two-mode member), __nwsaom_mn_tm1/2 (the member is two-mode), __nwsaom_mn_nsr (senders and receivers of both members).
   =================================================================== */
/* a wave of the member `slot': a one-mode network (nOne nodes; embedded in n) or a two-mode one (actors of mode actmode first) */
void SaomMNAddWave(pointer(class nw_def scalar) scalar netobj, real scalar n, real scalar slot, real scalar tm, real scalar actmode, real scalar nOne, | real scalar key) {
	external pointer(class SaomGraph scalar) rowvector __nwsaom_mn_Gs1, __nwsaom_mn_Gs2
	class SaomGraph scalar G
	real rowvector isact, ia, ie, inv
	string rowvector modes
	real matrix nb
	real scalar i, k, nA
	rmexternal("__nwsaom_mn_con")
	rmexternal("__nwsaom_mn_ud")
	G = SaomGraph()
	G.init(n, 1)
	if (tm) {
		modes = netobj->get_modes()
		isact = (modes :== strofreal(actmode))
		ia = select(1..cols(isact), isact)
		ie = select(1..cols(isact), 1 :- isact)
		nA = cols(ia)
		inv = J(1, cols(isact), 0)
		inv[ia] = 1..nA
		inv[ie] = (nA+1)..(nA+cols(ie))
		for (i=1; i<=nA; i++) {
			nb = netobj->neighbors(ia[i])
			for (k=1; k<=rows(nb); k++) if (!isact[nb[k]]) G.toggle(i, inv[nb[k]])
		}
	}
	else {
		for (i=1; i<=nOne; i++) {
			nb = netobj->neighbors(i)
			for (k=1; k<=rows(nb); k++) G.toggle(i, nb[k])
		}
	}
	if (args() >= 7) if (key > 0) SaomStructFix(netobj, G, key, 0, J(1, 0, 0))
	if (slot == 1) __nwsaom_mn_Gs1 = (__nwsaom_mn_Gs1, &(G))
	else __nwsaom_mn_Gs2 = (__nwsaom_mn_Gs2, &(G))
}
/* the structural mask (1 = fixed dyad) of a member: two-mode actor -> event free, one-mode (among the nA actors) actor -> actor free */
real matrix SaomMNStructMask(real scalar n, real scalar nA, real scalar tm) {
	real matrix S
	S = J(n, n, 1)
	if (tm) S[1..nA, (nA+1)..n] = J(nA, n - nA, 0)
	else S[1..nA, 1..nA] = J(nA, nA, 0)
	S = S - diag(diag(S))
	return(S)
}
/* the values of a variable for the actors when a two-mode member is present: the dataset of the two-mode network (n observations, the actors are the nodes with _nwmode == actormode) or one
   with one observation per actor */
real colvector SaomMNActorData(string scalar vn, real scalar nact, real scalar n) {
	real colvector x, ia
	string colvector md
	real scalar am
	if (st_nobs() == nact) return(st_data(1::nact, vn))
	if (st_nobs() == n) {
		am = 2
		if (findexternal("__nwsaom_mn_actmode") != NULL) am = *findexternal("__nwsaom_mn_actmode")
		md = st_sdata(., "_nwmode")
		ia = selectindex(md :== strofreal(am))
		if (rows(ia) == nact) {
			x = st_data(., vn)
			return(x[ia])
		}
	}
	errprintf("nwsaom multinet: the covariate " + vn + " needs one observation per actor (" + strofreal(nact) + ") or the node data of the two-mode network (" + strofreal(n) + " observations).\n")
	exit(198)
}
/* protocol 130: the values of a covariate that belongs to the events of the two-mode member: the node data (n observations) hold values for the events only (the actors are
   missing); an empty vector otherwise */
real colvector SaomMNEventData(string scalar vn, real scalar nact, real scalar n) {
	real colvector x, ia, ie
	string colvector md
	real scalar am
	if (st_nobs() != n) return(J(0, 1, .))
	am = 2
	if (findexternal("__nwsaom_mn_actmode") != NULL) am = *findexternal("__nwsaom_mn_actmode")
	md = st_sdata(., "_nwmode")
	ia = selectindex(md :== strofreal(am))
	ie = selectindex(md :!= strofreal(am))
	if (rows(ia) != nact) return(J(0, 1, .))
	x = st_data(., vn)
	if (all(x[ia] :>= .) & all(x[ie] :< .)) return(x[ie])
	return(J(0, 1, .))
}
/* senders / receivers of the members, in the order (nS1, nR1, nS2, nR2) */
void SaomMNSetNSR(real scalar n, real scalar nA, real scalar tm1, real scalar tm2) {
	external real rowvector __nwsaom_mn_nsr
	__nwsaom_mn_nsr = (nA, (tm1 ? n - nA : nA), nA, (tm2 ? n - nA : nA))
}
/* RSiena's average in-degree, out-degree and squared in-degree over all waves, the numbers of senders and receivers: (avIn, avOut, avSqIn, nS, nR) */
real rowvector SaomMNDeg(real scalar slot) {
	external pointer(class SaomGraph scalar) rowvector __nwsaom_mn_Gs1, __nwsaom_mn_Gs2
	external real rowvector __nwsaom_mn_nsr
	pointer(class SaomGraph scalar) rowvector Gs
	real scalar w, k, tot, sq, nS, nR, n
	real colvector d
	real matrix e
	Gs = (slot == 1 ? __nwsaom_mn_Gs1 : __nwsaom_mn_Gs2)
	n = (*Gs[1]).n
	nS = n
	nR = n
	if (cols(__nwsaom_mn_nsr) == 4) {
		nS = __nwsaom_mn_nsr[2*slot-1]
		nR = __nwsaom_mn_nsr[2*slot]
	}
	tot = 0
	sq = 0
	for (w=1; w<=cols(Gs); w++) {
		e = (*Gs[w]).all_ties()
		d = J(n, 1, 0)
		if (rows(e) > 0) {
			tot = tot + rows(e)
			for (k=1; k<=rows(e); k++) d[e[k,2]] = d[e[k,2]] + 1
		}
		sq = sq + sum(d :^ 2)
	}
	return((tot / (nR * cols(Gs)), tot / (nS * cols(Gs)), sq / (nR * cols(Gs)), nS, nR))
}
/* nwsaom multinet: network effects with the dependent behavior as the covariate (RSiena's effects of a behavior variable on tie formation), spec = effect[:#] with the
   parameter # of the threshold effects (egolthresholdx ... degnegdiffx) or of outxmore; the first wave of the behavior is the covariate, centred by its pooled mean */
void SaomMNAddNetBeh(class SaomModel scalar M, string scalar spec) {
	external pointer(real colvector) rowvector __nwsaom_mn_Bw
	external class SaomBehaviorModel scalar __nwsaom_mn_Mbeh
	class SaomTermData scalar td
	string scalar eff
	string rowvector nbn_names
	real rowvector nbn_codes, pp
	real colvector allb
	real scalar k, brng, bmean, par, i
	eff = spec
	par = .
	if (strpos(spec, ":")) {
		eff = substr(spec, 1, strpos(spec, ":") - 1)
		par = strtoreal(substr(spec, strpos(spec, ":") + 1, .))
	}
	if (cols(__nwsaom_mn_Bw) == 0) {
		errprintf("nwsaom multinet: netbeh:" + eff + " needs behavior().\n")
		exit(198)
	}
	allb = *__nwsaom_mn_Bw[1]
	for (k=2; k<=cols(__nwsaom_mn_Bw); k++) allb = allb \ *__nwsaom_mn_Bw[k]
	bmean = SaomBehCentre(allb)
	brng = max(allb) - min(allb)
	if (brng <= 0) {
		errprintf("nwsaom multinet: netbeh:" + eff + ": the behavior variable does not vary.\n")
		exit(198)
	}
	if (eff == "indties") {
		errprintf("nwsaom multinet: netbeh:indties is not available.\n")
		exit(198)
	}
	nbn_names = ("crossxoutact", "outxmore", "indties", "transtripx", "jumpxtranstrip", "altdist2", "totdist2", "sameegodist2", "altindist2", "totindist2", "sameegoindist2", "homxtransrectrip", "samextransrectrip", "diffxtransrectrip", "egoxaltxrecip", "samexcycle4", "sameinxcycle4", "avgroupegox", "totgroupegox", "simdist2", "simegodist2", "simegoindist2", "simrecipx", "simxtranstrip")
	nbn_codes = (220, 222, 223, 224, 225, 226, 227, 230, 231, 232, 234, 235, 236, 237, 238, 239, 240, 241, 242, 228, 229, 233, 53, 167)
	i = 0
	for (k=1; k<=cols(nbn_names); k++) if (nbn_names[k] == eff) i = k
	if (i > 0) {
		pp = SaomNbSim(eff, (par < . ? par : 1), __nwsaom_mn_Mbeh, __nwsaom_mn_Bw, brng)
		SaomRegNatBeh(M, eff, nbn_codes[i], *__nwsaom_mn_Bw[1], bmean, pp[1], pp[2])
		return
	}
	td = SaomTermData()
	td.attr = *__nwsaom_mn_Bw[1]
	td.center = bmean
	td.decay = (par < . ? par : 0)
	if (eff == "samex") M.addterm("bv_samex", 1, &stat_saom_bv_samex(), &change_saom_bv_samex(), td, ("bv_samex"))
	else if (eff == "diffx") M.addterm("bv_diffx", 1, &stat_saom_bv_diffx(), &change_saom_bv_diffx(), td, ("bv_diffx"))
	else if (eff == "higher") M.addterm("bv_higher", 1, &stat_saom_bv_higher(), &change_saom_bv_higher(), td, ("bv_higher"))
	else if (eff == "egosqx") M.addterm("bv_egosqx", 1, &stat_saom_bv_egosqx(), &change_saom_bv_egosqx(), td, ("bv_egosqx"))
	else if (eff == "altsqx") M.addterm("bv_altsqx", 1, &stat_saom_bv_altsqx(), &change_saom_bv_altsqx(), td, ("bv_altsqx"))
	else if (eff == "samexrecip") M.addterm("bv_samexrecip", 1, &stat_saom_bv_samexrecip(), &change_saom_bv_samexrecip(), td, ("bv_samexrecip"))
	else if (eff == "absdiffx") M.addterm("bv_absdiffx", 1, &stat_saom_bv_absdiffx(), &change_saom_bv_absdiffx(), td, ("bv_absdiffx"))
	else if (eff == "egoxaltx") M.addterm("bv_egoxaltx", 1, &stat_saom_bv_egoxaltx(), &change_saom_bv_egoxaltx(), td, ("bv_egoxaltx"))
	else if (eff == "samextranstrip") M.addterm("bv_samextranstrip", 1, &stat_saom_bv_samextranstrip(), &change_saom_bv_samextranstrip(), td, ("bv_samextranstrip"))
	else if (eff == "diffxtranstrip") M.addterm("bv_diffxtranstrip", 1, &stat_saom_bv_diffxtranstrip(), &change_saom_bv_diffxtranstrip(), td, ("bv_diffxtranstrip"))
	else if (eff == "homxtranstrip") M.addterm("bv_homxtranstrip", 1, &stat_saom_bv_homxtranstrip(), &change_saom_bv_homxtranstrip(), td, ("bv_homxtranstrip"))
	else if (eff == "samexoutact") M.addterm("bv_samexoutact", 1, &stat_saom_bv_samexoutact(), &change_saom_bv_samexoutact(), td, ("bv_samexoutact"))
	else if (eff == "diffxoutact") M.addterm("bv_diffxoutact", 1, &stat_saom_bv_diffxoutact(), &change_saom_bv_diffxoutact(), td, ("bv_diffxoutact"))
	else if (eff == "samexreciact") M.addterm("bv_samexreciact", 1, &stat_saom_bv_samexreciact(), &change_saom_bv_samexreciact(), td, ("bv_samexreciact"))
	else if (eff == "diffxreciact") M.addterm("bv_diffxreciact", 1, &stat_saom_bv_diffxreciact(), &change_saom_bv_diffxreciact(), td, ("bv_diffxreciact"))
	else if (eff == "homxoutact") M.addterm("bv_homxoutact", 1, &stat_saom_bv_homxoutact(), &change_saom_bv_homxoutact(), td, ("bv_homxoutact"))
	else if (eff == "altxoutact") M.addterm("bv_altxoutact", 1, &stat_saom_bv_altxoutact(), &change_saom_bv_altxoutact(), td, ("bv_altxoutact"))
	else if (eff == "inpopx") M.addterm("bv_inpopx", 1, &stat_saom_bv_inpopx(), &change_saom_bv_inpopx(), td, ("bv_inpopx"))
	else if (eff == "outpopx") M.addterm("bv_outpopx", 1, &stat_saom_bv_outpopx(), &change_saom_bv_outpopx(), td, ("bv_outpopx"))
	else if (eff == "inactx") M.addterm("bv_inactx", 1, &stat_saom_bv_inactx(), &change_saom_bv_inactx(), td, ("bv_inactx"))
	else if (eff == "outactx") M.addterm("bv_outactx", 1, &stat_saom_bv_outactx(), &change_saom_bv_outactx(), td, ("bv_outactx"))
	else if (eff == "samexinpop") M.addterm("bv_samexinpop", 1, &stat_saom_bv_samexinpop(), &change_saom_bv_samexinpop(), td, ("bv_samexinpop"))
	else if (eff == "diffxinpop") M.addterm("bv_diffxinpop", 1, &stat_saom_bv_diffxinpop(), &change_saom_bv_diffxinpop(), td, ("bv_diffxinpop"))
	else if (eff == "egoplusaltsqx") M.addterm("bv_egoplusaltsqx", 1, &stat_saom_bv_egoplusaltsqx(), &change_saom_bv_egoplusaltsqx(), td, ("bv_egoplusaltsqx"))
	else if (eff == "diffsqx") M.addterm("bv_diffsqx", 1, &stat_saom_bv_diffsqx(), &change_saom_bv_diffsqx(), td, ("bv_diffsqx"))
	else if (eff == "egodiffx") M.addterm("bv_egodiffx", 1, &stat_saom_bv_egodiffx(), &change_saom_bv_egodiffx(), td, ("bv_egodiffx"))
	else if (eff == "althigheregox") M.addterm("bv_althigheregox", 1, &stat_saom_bv_althigheregox(), &change_saom_bv_althigheregox(), td, ("bv_althigheregox"))
	else if (eff == "unequalx") M.addterm("bv_unequalx", 1, &stat_saom_bv_unequalx(), &change_saom_bv_unequalx(), td, ("bv_unequalx"))
	else if (eff == "egolthresholdx") M.addterm("bv_egolthresholdx", 1, &stat_saom_bv_egolthresholdx(), &change_saom_bv_egolthresholdx(), td, ("bv_egolthresholdx"))
	else if (eff == "egorthresholdx") M.addterm("bv_egorthresholdx", 1, &stat_saom_bv_egorthresholdx(), &change_saom_bv_egorthresholdx(), td, ("bv_egorthresholdx"))
	else if (eff == "altlthresholdx") M.addterm("bv_altlthresholdx", 1, &stat_saom_bv_altlthresholdx(), &change_saom_bv_altlthresholdx(), td, ("bv_altlthresholdx"))
	else if (eff == "altrthresholdx") M.addterm("bv_altrthresholdx", 1, &stat_saom_bv_altrthresholdx(), &change_saom_bv_altrthresholdx(), td, ("bv_altrthresholdx"))
	else if (eff == "degabsdiffx") M.addterm("bv_degabsdiffx", 1, &stat_saom_bv_degabsdiffx(), &change_saom_bv_degabsdiffx(), td, ("bv_degabsdiffx"))
	else if (eff == "degposdiffx") M.addterm("bv_degposdiffx", 1, &stat_saom_bv_degposdiffx(), &change_saom_bv_degposdiffx(), td, ("bv_degposdiffx"))
	else if (eff == "degnegdiffx") M.addterm("bv_degnegdiffx", 1, &stat_saom_bv_degnegdiffx(), &change_saom_bv_degnegdiffx(), td, ("bv_degnegdiffx"))
	else {
		errprintf("nwsaom multinet: netbeh:" + eff + " is not an effect of the behavior as covariate; available: samex diffx higher egosqx altsqx samexrecip absdiffx egoxaltx samextranstrip diffxtranstrip homxtranstrip samexoutact diffxoutact samexreciact diffxreciact homxoutact altxoutact inpopx outpopx inactx outactx samexinpop diffxinpop egoplusaltsqx diffsqx egodiffx althigheregox unequalx egolthresholdx egorthresholdx altlthresholdx altrthresholdx degabsdiffx degposdiffx degnegdiffx crossxoutact outxmore indties transtripx jumpxtranstrip altdist2 totdist2 sameegodist2 altindist2 totindist2 sameegoindist2 homxtransrectrip samextransrectrip diffxtransrectrip egoxaltxrecip samexcycle4 sameinxcycle4 avgroupegox totgroupegox simdist2 simegodist2 simegoindist2 simrecipx simxtranstrip\n")
		exit(198)
	}
}
struct SaomMNCtx {
	real scalar P, n, p1, p2, p
	real matrix target		// P x p
	real rowvector tr1, tr2		// observed distances per period
}
struct SaomMNFit {
	real rowvector par, tconv
	real matrix Vfull, target
	real scalar tconvMax, p1, p2, P
}
/* RSiena's constraints between two dependent networks (sienaDataConstraint, detected from the data by sienaDataCreate): higher (net1 >= net2 in every
   wave), disjoint (never both), atLeastOne (at least one of the two ties in every dyad); the multinet simulations then never leave the constraint.
   Detected once per data set (the external is dropped by SaomMNAddWave) and sent to the plugin before each run. Option noconstraints switches it off. */
void SaomMNConstraintSend() {
	external pointer(class SaomGraph scalar) rowvector __nwsaom_mn_Gs1, __nwsaom_mn_Gs2
	pointer(real matrix) scalar pc, pu
	real rowvector c
	real matrix t1, t2, u
	real scalar w, W, k, n, n1, n2, inter, hi12, hi21, dis, alo, nd
	string scalar txt

	pc = findexternal("__nwsaom_mn_con")
	if (pc == NULL) {
		c = (0, 0)
		if (st_global("NWSAOM_NOCONSTRAINT") == "" & SaomNativePluginVersion() >= 161 & cols(__nwsaom_mn_Gs1) > 0 & cols(__nwsaom_mn_Gs1) == cols(__nwsaom_mn_Gs2)) {
			W = cols(__nwsaom_mn_Gs1)
			n = (*__nwsaom_mn_Gs1[1]).n
			if ((*__nwsaom_mn_Gs2[1]).n == n) {
				hi12 = 1; hi21 = 1; dis = 1; alo = 1
				nd = n * (n - 1)
				for (w=1; w<=W; w++) {
					t1 = (*__nwsaom_mn_Gs1[w]).all_ties()
					t2 = (*__nwsaom_mn_Gs2[w]).all_ties()
					inter = 0
					for (k=1; k<=rows(t2); k++) if ((*__nwsaom_mn_Gs1[w]).has_edge(t2[k,1], t2[k,2])) inter++
					n1 = rows(t1); n2 = rows(t2)
					if (inter < n2) hi12 = 0		// a tie of net 2 is missing in net 1: net 1 is not higher
					if (inter < n1) hi21 = 0
					if (inter > 0) dis = 0
					if (n1 + n2 - inter < nd) alo = 0
				}
				c = (hi12 + 2 * dis + 4 * alo, hi21 + 2 * dis + 4 * alo)
			}
		}
		pc = crexternal("__nwsaom_mn_con")
		*pc = c
		// RSiena's allowOnly for the networks of the run (periods in which a network only gains or only loses ties)
		u = J(2, 0, 0)
		if (st_global("NWSAOM_NOALLOWONLY") == "" & st_global("NWSAOM_MNSYM") == "" & SaomNativePluginVersion() >= 161 & cols(__nwsaom_mn_Gs1) > 1 & cols(__nwsaom_mn_Gs1) == cols(__nwsaom_mn_Gs2)) {
			W = cols(__nwsaom_mn_Gs1) - 1
			u = (SaomUpDownFlags(__nwsaom_mn_Gs1, W, 0, J(1, 0, NULL)) \ SaomUpDownFlags(__nwsaom_mn_Gs2, W, 0, J(1, 0, NULL)))
		}
		pu = crexternal("__nwsaom_mn_ud")
		*pu = u
		if (any(u :!= 0)) {
			txt = ""
			for (w=1; w<=cols(u); w++) {
				if (u[1,w] != 0) txt = txt + " network 1 in period " + strofreal(w) + (u[1,w] == 1 ? " (only gained ties);" : " (only lost ties);")
				if (u[2,w] != 0) txt = txt + " network 2 in period " + strofreal(w) + (u[2,w] == 1 ? " (only gained ties);" : " (only lost ties);")
			}
			printf("{txt}{p 0 2 2}Note: as in RSiena, the simulations allow only one direction of change where an observed network changes in one direction only:%s (option {bf:noallowonly} switches this off).{p_end}\n", txt)
		}
		if (c[1] != 0 | c[2] != 0) {
			txt = ""
			if (mod(c[1], 2) == 1) txt = txt + " net1 is higher than net2 (every tie of net2 is also a tie of net1);"
			if (mod(c[2], 2) == 1) txt = txt + " net2 is higher than net1;"
			if (mod(floor(c[1] / 2), 2) == 1) txt = txt + " the two networks are disjoint (never both ties);"
			if (floor(c[1] / 4) == 1) txt = txt + " at least one of the two ties is present in every dyad;"
			printf("{txt}{p 0 2 2}Note: constraints found in the data, as RSiena detects them:%s the simulations keep them (option {bf:noconstraints} switches this off).{p_end}\n", txt)
		}
	}
	pu = findexternal("__nwsaom_mn_ud")
	if (pu != NULL) if (any(*pu :!= 0) & SaomNativePluginVersion() >= 161) {
		for (k=1; k<=2; k++) if (any((*pu)[k,.] :!= 0)) stata("plugin call saomnativesim, " + char(34) + "UPDOWNS" + strofreal(k-1) + "|" + strofreal(cols(*pu)) + " " + invtokens(strofreal((*pu)[k,.])) + char(34))
	}
	if (SaomNativePluginVersion() >= 161) {
		stata("plugin call saomnativesim, " + char(34) + "CONSTR|" + strofreal((*pc)[1]) + " " + strofreal((*pc)[2]) + char(34))
	}
}

real matrix SaomMNRun(real scalar P, real scalar K, real scalar want_score, real rowvector th1, real rowvector th2, real rowvector r1, real rowvector r2) {
	real scalar W, i, seed, junk
	string rowvector names
	string scalar origframe, argstr
	real matrix out
	W = P * (2 * cols(th1) + 3 + 2 * cols(th2) + 3)
	names = J(1, W, "")
	for (i=1; i<=W; i++) names[i] = "o" + strofreal(i)
	origframe = st_framecurrent()
	if (!st_frameexists("__saom_batch_out")) stata("frame create __saom_batch_out")
	st_framecurrent("__saom_batch_out")
	if (st_nvar() < W) for (i=st_nvar()+1; i<=W; i++) junk = st_addvar("double", names[i])
	if (st_nobs() < K) st_addobs(K - st_nobs())
	SaomMNConstraintSend()
	seed = floor(runiform(1,1) * 2147483647)
	argstr = "MNRUN|" + strofreal(K) + " " + strofreal(seed, "%12.0f") + " " + strofreal(SaomCores()) + " " + strofreal(want_score) + " 2"
	for (i=1; i<=cols(th1); i++) argstr = argstr + " " + strofreal(th1[i], "%25.17g")
	for (i=1; i<=cols(th2); i++) argstr = argstr + " " + strofreal(th2[i], "%25.17g")
	for (i=1; i<=P; i++) argstr = argstr + " " + strofreal(r1[i], "%25.17g")
	for (i=1; i<=P; i++) argstr = argstr + " " + strofreal(r2[i], "%25.17g")
	stata("plugin call saomnativesim " + invtokens(names) + ", " + char(34) + argstr + char(34))
	out = st_data((1::K), names)
	st_framecurrent(origframe)
	return(out)
}
/* the end networks of nsim simulated runs of a multinet model (network-only), from the observed first wave of each period: one dense matrix per run, period and network */
/* the plugin's batch state of a network-only multinet model, as SaomEstimateMN sets it up (the fit cleans it up at its end) */
void SaomMNSetupBatch(real scalar sym1, real scalar sym2) {
	external pointer(class SaomGraph scalar) rowvector __nwsaom_mn_Gs1, __nwsaom_mn_Gs2
	external class SaomModel scalar __nwsaom_mn_M1, __nwsaom_mn_M2
	struct SaomNativeConfig scalar cfg1, cfg2
	pointer(real matrix) rowvector noev
	real scalar P, n
	P = cols(__nwsaom_mn_Gs1) - 1
	n = (*__nwsaom_mn_Gs1[1]).n
	cfg1 = SaomNativeSetup(__nwsaom_mn_M1)
	cfg2 = SaomNativeSetup(__nwsaom_mn_M2)
	SaomSetEngine(1, "")
	noev = J(1, P, NULL)
	SaomSetBatchSlot(0)
	SaomBatchSetup(__nwsaom_mn_Gs1, P, cfg1, J(1, 0, 0), J(1, 0, NULL), 0, 0, 0, 0, 0, J(0, 3, 0), J(n, P, 0), 0, J(n, P, 1), J(1, 0, 0), 4 * sym1, J(0, 0, 0), noev)
	SaomSetBatchSlot(1)
	SaomBatchSetup(__nwsaom_mn_Gs2, P, cfg2, J(1, 0, 0), J(1, 0, NULL), 0, 0, 0, 0, 0, J(0, 3, 0), J(n, P, 0), 0, J(n, P, 1), J(1, 0, 0), 4 * sym2, J(0, 0, 0), noev)
	SaomSetBatchSlot(0)
	SaomStructSendMN(P, n)
}
pointer(real matrix) colvector SaomMNFinals(real scalar nsim, real rowvector par, real scalar p1, real scalar P, real scalar n, real scalar sym1, real scalar sym2) {
	real scalar p, k, pd, net, i
	real matrix out, A
	string scalar origframe, argstr
	string rowvector names
	pointer(real matrix) colvector res
	p = cols(par) - 2 * P
	res = J(nsim * P * 2, 1, NULL)
	stata("capture program saomnativesim, plugin using(" + char(34) + SaomNativePluginPath() + char(34) + ")")
	SaomMNSetupBatch(sym1, sym2)
	stata("plugin call saomnativesim, " + char(34) + "MNKEEP|1" + char(34))
	out = SaomMNRun(P, nsim, 0, par[1..p1], par[(p1+1)..p], par[(p+1)..(p+P)], par[(p+P+1)..(p+2*P)])
	names = J(1, n, "")
	for (i=1; i<=n; i++) names[i] = "o" + strofreal(i)
	origframe = st_framecurrent()
	st_framecurrent("__saom_batch_out")
	if (st_nvar() < n) for (i=st_nvar()+1; i<=n; i++) (void) st_addvar("double", names[i])
	if (st_nobs() < n) st_addobs(n - st_nobs())
	for (k=1; k<=nsim; k++) for (pd=1; pd<=P; pd++) for (net=1; net<=2; net++) {
		argstr = "MNFIN|" + strofreal(k-1) + " " + strofreal(pd-1) + " " + strofreal(net-1)
		stata("plugin call saomnativesim " + invtokens(names) + ", " + char(34) + argstr + char(34))
		res[((k-1) * P + pd - 1) * 2 + net] = &(st_data((1::n), names))
	}
	st_framecurrent(origframe)
	SaomBatchCleanup()
	SaomNativeCleanupFrame()
	return(res)
}
/* the observed statistics of the end networks: P x (p1 + p2) and the distances (P x 2) */
void SaomMNObs(pointer(class SaomGraph scalar) rowvector G1, pointer(class SaomGraph scalar) rowvector G2, real scalar P, real scalar p1, real scalar p2,
	real matrix target, real rowvector tr1, real rowvector tr2) {
	real matrix E, e, rowv
	real scalar pd, ne, W, i, junk, c
	string rowvector names, vn
	string scalar origframe
	E = J(0, 4, 0)
	for (pd=1; pd<=P; pd++) {
		e = (*G1[pd+1]).all_ties()
		if (rows(e) > 0) E = E \ (J(rows(e), 1, 1), J(rows(e), 1, pd), e)
		e = (*G2[pd+1]).all_ties()
		if (rows(e) > 0) E = E \ (J(rows(e), 1, 2), J(rows(e), 1, pd), e)
	}
	ne = rows(E)
	W = P * (p1 + 1 + p2 + 1)
	vn = ("en", "ep", "ei", "ej")
	names = J(1, W, "")
	for (i=1; i<=W; i++) names[i] = "q" + strofreal(i)
	origframe = st_framecurrent()
	stata("capture frame drop __saom_mnobs")
	stata("frame create __saom_mnobs")
	st_framecurrent("__saom_mnobs")
	st_addobs(max((ne, 1)))
	junk = st_addvar("double", vn)
	junk = st_addvar("double", names)
	if (ne > 0) st_store((1::ne), vn, E)
	stata("capture program saomnativesim, plugin using(" + char(34) + SaomNativePluginPath() + char(34) + ")")
	stata("plugin call saomnativesim " + invtokens(vn) + " " + invtokens(names) + ", " + char(34) + "MNOBS|2 " + strofreal(ne) + char(34))
	rowv = st_data(1, names)
	st_framecurrent(origframe)
	stata("capture frame drop __saom_mnobs")
	target = J(P, p1 + p2, 0)
	tr1 = J(1, P, 0)
	tr2 = J(1, P, 0)
	c = 0
	for (pd=1; pd<=P; pd++) {
		target[pd, 1..p1] = rowv[(c+1)..(c+p1)]
		tr1[pd] = rowv[c+p1+1]
		c = c + p1 + 1
		target[pd, (p1+1)..(p1+p2)] = rowv[(c+1)..(c+p2)]
		tr2[pd] = rowv[c+p2+1]
		c = c + p2 + 1
	}
}
/* SaomRMCore() callback */
void SaomMNSimManyCB(struct SaomMNCtx scalar C, real rowvector par, real scalar K, real scalar want_score, real matrix Z, real matrix S, | real matrix Zp, real matrix Sp) {
	real matrix out
	real scalar P, p1, p2, p, ptot, pd, w1, wper, base, b2, n
	real rowvector r1, r2
	real matrix st1, sc1, st2, sc2
	P = C.P; p1 = C.p1; p2 = C.p2; p = C.p; n = C.n
	ptot = p + 2 * P
	r1 = par[(p+1)..(p+P)]
	r2 = par[(p+P+1)..ptot]
	out = SaomMNRun(P, K, want_score, par[1..p1], par[(p1+1)..p], r1, r2)
	Z = J(K, ptot, 0)
	S = J(K, ptot, 0)
	Zp = J(K, P * ptot, 0)
	Sp = J(K, P * ptot, 0)
	w1 = 2 * p1 + 3
	wper = w1 + 2 * p2 + 3
	for (pd=1; pd<=P; pd++) {
		base = (pd - 1) * wper
		b2 = base + w1
		st1 = out[., (base+1)..(base+p1)] :- C.target[pd, 1..p1]
		sc1 = out[., (base+p1+1)..(base+2*p1)]
		st2 = out[., (b2+1)..(b2+p2)] :- C.target[pd, (p1+1)..p]
		sc2 = out[., (b2+p2+1)..(b2+2*p2)]
		Z[., 1..p] = Z[., 1..p] + (st1, st2)
		S[., 1..p] = S[., 1..p] + (sc1, sc2)
		Zp[., ((pd-1)*ptot+1)..((pd-1)*ptot+p)] = (st1, st2)
		Sp[., ((pd-1)*ptot+1)..((pd-1)*ptot+p)] = (sc1, sc2)
		Z[., p+pd] = out[., base+2*p1+1] :- C.tr1[pd]
		Z[., p+P+pd] = out[., b2+2*p2+1] :- C.tr2[pd]
		S[., p+pd] = out[., base+2*p1+2] :/ r1[pd] :- n
		S[., p+P+pd] = out[., b2+2*p2+2] :/ r2[pd] :- n
		Zp[., (pd-1)*ptot+p+pd] = Z[., p+pd]
		Zp[., (pd-1)*ptot+p+P+pd] = Z[., p+P+pd]
		Sp[., (pd-1)*ptot+p+pd] = S[., p+pd]
		Sp[., (pd-1)*ptot+p+P+pd] = S[., p+P+pd]
	}
}
struct SaomMNFit scalar SaomEstimateMN(pointer(class SaomGraph scalar) rowvector G1, class SaomModel scalar M1,
	pointer(class SaomGraph scalar) rowvector G2, class SaomModel scalar M2,
	real rowvector theta01, real rowvector theta02, real scalar K0, real scalar K3, real scalar firstg, | real scalar sym1, real scalar sym2) {
	struct SaomMNFit scalar fit
	struct SaomMNCtx scalar C
	struct SaomNativeConfig scalar cfg1, cfg2
	struct SaomNetFit scalar nf
	real scalar P, n, p1, p2, pd, ver, nfree1, nfree2
	real rowvector par0, israte, rate10, rate20
	pointer(real matrix) rowvector noev
	P = cols(G1) - 1
	if (cols(G2) - 1 != P) {
		errprintf("{p 0 2 2}nwsaom multinet: both networks need the same number of waves{p_end}\n")
		exit(198)
	}
	n = (*G1[1]).n
	p1 = M1.nparam()
	p2 = M2.nparam()
	C.P = P; C.n = n; C.p1 = p1; C.p2 = p2; C.p = p1 + p2
	if (!SaomNativeAvailable()) {
		errprintf("{p 0 2 2}nwsaom multinet needs the native plugin (there is no Mata engine for several networks).{p_end}\n")
		exit(198)
	}
	ver = SaomNativePluginVersion()
	if ((args() >= 10 ? (sym1 | sym2) : 0) & ver < 62) {
		errprintf("{p 0 2 2}nwsaom multinet with a non-directed network needs a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)).{p_end}\n")
		exit(198)
	}
	if (ver < 52) {
		errprintf("{p 0 2 2}nwsaom multinet needs a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)).{p_end}\n")
		exit(198)
	}
	cfg1 = SaomNativeSetup(M1)
	cfg2 = SaomNativeSetup(M2)
	if (!cfg1.eligible | !cfg2.eligible) {
		errprintf("nwsaom multinet: an effect has no native implementation (" + (cfg1.eligible ? cfg2.whynot : cfg1.whynot) + ").\n")
		exit(198)
	}
	if ((any(cfg1.termcodes :== 3200) | any(cfg2.termcodes :== 3200)) & ver < 130) {
		errprintf("{p 0 2 2}nwsaom multinet: tou needs a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)).{p_end}\n")
		exit(198)
	}
	nfree1 = n * (n - 1)
	nfree2 = n * (n - 1)
	if (findexternal("__nwsaom_mn_nA") != NULL) if (*findexternal("__nwsaom_mn_nA") > 0) {
		// protocol 90: a two-mode member (structural dyads for both members)
		real scalar nA, tmf1, tmf2
		real matrix Sm
		nA = *findexternal("__nwsaom_mn_nA")
		tmf1 = *findexternal("__nwsaom_mn_tm1")
		tmf2 = *findexternal("__nwsaom_mn_tm2")
		if (ver < 90) {
			errprintf("{p 0 2 2}nwsaom multinet with a two-mode network needs a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)).{p_end}\n")
			exit(198)
		}
		Sm = SaomMNStructMask(n, nA, tmf1)
		cfg1.structpairs = SaomMaskToDyadList(Sm :== 1)
		nfree1 = n * (n - 1) - sum(Sm)
		Sm = SaomMNStructMask(n, nA, tmf2)
		cfg2.structpairs = SaomMaskToDyadList(Sm :== 1)
		nfree2 = n * (n - 1) - sum(Sm)
	}
	SaomSetEngine(1, "")
	noev = J(1, P, NULL)
	SaomSetBatchSlot(0)
	SaomBatchSetup(G1, P, cfg1, J(1, 0, 0), J(1, 0, NULL), 0, 0, 0, 0, 0, J(0, 3, 0), J(n, P, 0), 0, J(n, P, 1), J(1, 0, 0), (args() >= 10 ? 4 * sym1 : 0), J(0, 0, 0), noev)
	SaomSetBatchSlot(1)
	SaomBatchSetup(G2, P, cfg2, J(1, 0, 0), J(1, 0, NULL), 0, 0, 0, 0, 0, J(0, 3, 0), J(n, P, 0), 0, J(n, P, 1), J(1, 0, 0), (args() >= 11 ? 4 * sym2 : 0), J(0, 0, 0), noev)
	SaomSetBatchSlot(0)
	SaomStructSendMN(P, n)
	SaomStructMNObs(G1, G2, P, p1, p2, C.target, C.tr1, C.tr2)
	rate10 = J(1, P, 0)
	rate20 = J(1, P, 0)
	for (pd=1; pd<=P; pd++) {
		rate10[pd] = n * (0.2 + 2 * C.tr1[pd]) / (nfree1 + 1)
		rate20[pd] = n * (0.2 + 2 * C.tr2[pd]) / (nfree2 + 1)
	}
	par0 = (theta01, theta02, rate10, rate20)
	israte = (J(1, p1 + p2, 0), J(1, 2 * P, 1))
	nf = SaomRMCore(C, &SaomMNSimManyCB(), par0, p1 + p2, israte, 1 :- israte, K0, K3, firstg)
	fit.par = nf.par
	fit.tconv = nf.tconv
	fit.Vfull = nf.Vfull
	fit.tconvMax = nf.tconvMax
	fit.p1 = p1; fit.p2 = p2; fit.P = P
	fit.target = C.target
	SaomBatchCleanup()
	SaomNativeCleanupFrame()
	return(fit)
}

/* ===================================================================
   nwsaom multinet with a co-evolving behavior (protocol 64). Two networks (the first one's model carries the behavior terms in
   the plugin's BATCHSETUP slot 0) and one behavior; the behavior terms are driven by the first network, or by the second one
   for the terms flagged in net2flag (code + 10000 in the plugin). Parameter vector: effects (net 1, net 2, behavior), then the
   rates of net 1, net 2 and the behavior, one per period.
   =================================================================== */
struct SaomMNBCtx {
	real scalar P, n, p1, p2, pb, p
	real matrix target		// P x p
	real rowvector tr1, tr2, trb		// observed distances per period
}
struct SaomMNBFit {
	real rowvector par, tconv
	real matrix Vfull, target
	real scalar tconvMax, p1, p2, pb, P
}
real matrix SaomMNRunB(real scalar P, real scalar K, real scalar want_score, real rowvector th1, real rowvector th2, real rowvector thb,
	real rowvector r1, real rowvector r2, real rowvector rb) {
	real scalar W, i, seed, junk
	string rowvector names
	string scalar origframe, argstr
	real matrix out
	W = P * (2 * cols(th1) + 3 + 2 * cols(th2) + 3 + 2 * cols(thb) + 3)
	names = J(1, W, "")
	for (i=1; i<=W; i++) names[i] = "o" + strofreal(i)
	origframe = st_framecurrent()
	if (!st_frameexists("__saom_batch_out")) stata("frame create __saom_batch_out")
	st_framecurrent("__saom_batch_out")
	if (st_nvar() < W) for (i=st_nvar()+1; i<=W; i++) junk = st_addvar("double", names[i])
	if (st_nobs() < K) st_addobs(K - st_nobs())
	SaomMNConstraintSend()
	seed = floor(runiform(1,1) * 2147483647)
	argstr = "MNRUN|" + strofreal(K) + " " + strofreal(seed, "%12.0f") + " " + strofreal(SaomCores()) + " " + strofreal(want_score) + " 2"
	for (i=1; i<=cols(th1); i++) argstr = argstr + " " + strofreal(th1[i], "%25.17g")
	for (i=1; i<=cols(th2); i++) argstr = argstr + " " + strofreal(th2[i], "%25.17g")
	for (i=1; i<=cols(thb); i++) argstr = argstr + " " + strofreal(thb[i], "%25.17g")
	for (i=1; i<=P; i++) argstr = argstr + " " + strofreal(r1[i], "%25.17g")
	for (i=1; i<=P; i++) argstr = argstr + " " + strofreal(r2[i], "%25.17g")
	for (i=1; i<=P; i++) argstr = argstr + " " + strofreal(rb[i], "%25.17g")
	stata("plugin call saomnativesim " + invtokens(names) + ", " + char(34) + argstr + char(34))
	out = st_data((1::K), names)
	st_framecurrent(origframe)
	return(out)
}
/* SaomRMCore() callback */
void SaomMNBSimManyCB(struct SaomMNBCtx scalar C, real rowvector par, real scalar K, real scalar want_score, real matrix Z, real matrix S, | real matrix Zp, real matrix Sp) {
	real matrix out
	real scalar P, p1, p2, pb, p, ptot, pd, w1, w2, wper, base, b2, b3, n
	real rowvector r1, r2, rb
	real matrix st1, sc1, st2, sc2, stb, scb
	P = C.P; p1 = C.p1; p2 = C.p2; pb = C.pb; p = C.p; n = C.n
	ptot = p + 3 * P
	r1 = par[(p+1)..(p+P)]
	r2 = par[(p+P+1)..(p+2*P)]
	rb = par[(p+2*P+1)..ptot]
	out = SaomMNRunB(P, K, want_score, par[1..p1], par[(p1+1)..(p1+p2)], par[(p1+p2+1)..p], r1, r2, rb)
	Z = J(K, ptot, 0)
	S = J(K, ptot, 0)
	Zp = J(K, P * ptot, 0)
	Sp = J(K, P * ptot, 0)
	w1 = 2 * p1 + 3
	w2 = 2 * p2 + 3
	wper = w1 + w2 + 2 * pb + 3
	for (pd=1; pd<=P; pd++) {
		base = (pd - 1) * wper
		b2 = base + w1
		b3 = b2 + w2
		st1 = out[., (base+1)..(base+p1)] :- C.target[pd, 1..p1]
		sc1 = out[., (base+p1+1)..(base+2*p1)]
		st2 = out[., (b2+1)..(b2+p2)] :- C.target[pd, (p1+1)..(p1+p2)]
		sc2 = out[., (b2+p2+1)..(b2+2*p2)]
		stb = out[., (b3+1)..(b3+pb)] :- C.target[pd, (p1+p2+1)..p]
		scb = out[., (b3+pb+1)..(b3+2*pb)]
		Z[., 1..p] = Z[., 1..p] + (st1, st2, stb)
		S[., 1..p] = S[., 1..p] + (sc1, sc2, scb)
		Zp[., ((pd-1)*ptot+1)..((pd-1)*ptot+p)] = (st1, st2, stb)
		Sp[., ((pd-1)*ptot+1)..((pd-1)*ptot+p)] = (sc1, sc2, scb)
		Z[., p+pd] = out[., base+2*p1+1] :- C.tr1[pd]
		Z[., p+P+pd] = out[., b2+2*p2+1] :- C.tr2[pd]
		Z[., p+2*P+pd] = out[., b3+2*pb+1] :- C.trb[pd]
		S[., p+pd] = out[., base+2*p1+2] :/ r1[pd] :- n
		S[., p+P+pd] = out[., b2+2*p2+2] :/ r2[pd] :- n
		S[., p+2*P+pd] = out[., b3+2*pb+2] :/ rb[pd] :- n
		Zp[., (pd-1)*ptot+p+pd] = Z[., p+pd]
		Zp[., (pd-1)*ptot+p+P+pd] = Z[., p+P+pd]
		Zp[., (pd-1)*ptot+p+2*P+pd] = Z[., p+2*P+pd]
		Sp[., (pd-1)*ptot+p+pd] = S[., p+pd]
		Sp[., (pd-1)*ptot+p+P+pd] = S[., p+P+pd]
		Sp[., (pd-1)*ptot+p+2*P+pd] = S[., p+2*P+pd]
	}
}
struct SaomMNBFit scalar SaomEstimateMNB(pointer(class SaomGraph scalar) rowvector G1, class SaomModel scalar M1,
	pointer(class SaomGraph scalar) rowvector G2, class SaomModel scalar M2,
	pointer(real colvector) rowvector Behwaves, real scalar behmin, real scalar behmax, class SaomBehaviorModel scalar Mbeh, real rowvector net2flag,
	real rowvector theta01, real rowvector theta02, real rowvector thetab0, real scalar K0, real scalar K3, real scalar firstg, real scalar sym1, real scalar sym2) {
	struct SaomMNBFit scalar fit
	struct SaomMNBCtx scalar C
	struct SaomNativeConfig scalar cfg1, cfg2
	struct SaomBehaviorNativeConfig scalar cfgB
	struct SaomNetFit scalar nf
	class SaomBehavior scalar Bend
	real scalar P, n, p1, p2, pb, pd, ver, overallMean, k, hasmissb
	real rowvector par0, israte, rate10, rate20, rateb0, codes, tb1, tb2
	real colvector allb, zero
	real matrix missPd
	pointer(real matrix) rowvector noev
	P = cols(G1) - 1
	if (cols(G2) - 1 != P | cols(Behwaves) != P + 1) {
		errprintf("{p 0 2 2}nwsaom multinet: both networks and the behavior need the same number of waves{p_end}\n")
		exit(198)
	}
	n = (*G1[1]).n
	p1 = M1.nparam()
	p2 = M2.nparam()
	pb = Mbeh.nparam()
	C.P = P; C.n = n; C.p1 = p1; C.p2 = p2; C.pb = pb; C.p = p1 + p2 + pb
	if (!SaomNativeAvailable()) {
		errprintf("{p 0 2 2}nwsaom multinet needs the native plugin (there is no Mata engine for several networks).{p_end}\n")
		exit(198)
	}
	ver = SaomNativePluginVersion()
	if (ver < 64) {
		errprintf("{p 0 2 2}nwsaom multinet with a behavior needs a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)).{p_end}\n")
		exit(198)
	}
	cfg1 = SaomNativeSetup(M1)
	cfg2 = SaomNativeSetup(M2)
	cfgB = SaomBehaviorNativeSetup(Mbeh)
	if ((any(cfg1.termcodes :== 3200) | any(cfg2.termcodes :== 3200)) & ver < 130) {
		errprintf("{p 0 2 2}nwsaom multinet: tou needs a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)).{p_end}\n")
		exit(198)
	}
	if (cfgB.needv154 & ver < 154) {
		errprintf("{p 0 2 2}nwsaom multinet: the quadratic shape effect needs a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)).{p_end}\n")
		exit(198)
	}
	if (any(cfgB.termcodes :>= 30000) & ver < 103) {
		errprintf("{p 0 2 2}nwsaom multinet: interactions of behavior effects need a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)).{p_end}\n")
		exit(198)
	}
	if (any(cfgB.termcodes :>= 20000) & ver < 100) {
		errprintf("{p 0 2 2}nwsaom multinet: the behavior effects of both networks need a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)).{p_end}\n")
		exit(198)
	}
	if (!cfg1.eligible | !cfg2.eligible | !cfgB.eligible) {
		errprintf("nwsaom multinet: an effect has no native implementation.\n")
		exit(198)
	}
	if (any(cfgB.fntype :!= 0) & ver < 101) {
		errprintf("{p 0 2 2}nwsaom multinet: endowment/creation effects of the behavior need a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)).{p_end}\n")
		exit(198)
	}
	allb = *Behwaves[1]
	for (pd=2; pd<=P+1; pd++) allb = allb \ *Behwaves[pd]
	// missing behavior values (missbeh()): the period masks (missing at either wave), the statistics skip them
	missPd = J(n, P, 0)
	hasmissb = 0
	if (findexternal("__nwsaom_mn_Miss") != NULL) {
		if (cols(*findexternal("__nwsaom_mn_Miss")) == P + 1) {
			if (ver < 102) {
				errprintf("{p 0 2 2}nwsaom multinet: missbeh() needs a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)).{p_end}\n")
				exit(198)
			}
			for (pd=1; pd<=P; pd++) missPd[., pd] = ((*(*findexternal("__nwsaom_mn_Miss"))[pd] :| *(*findexternal("__nwsaom_mn_Miss"))[pd+1]) :!= 0)
			hasmissb = (max(missPd) > 0)
		}
	}
	overallMean = SaomBehCentre(allb)
	SaomSetEngine(1, "")
	noev = J(1, P, NULL)
	codes = cfgB.termcodes :+ 10000 * net2flag
	SaomSetBatchSlot(0)
	SaomBatchSetup(G1, P, cfg1, codes, Behwaves, behmin, behmax, Mbeh.simMean, overallMean, hasmissb, J(0, 3, 0), missPd, 0, J(n, P, 1), cfgB.fntype, 4 * sym1, J(0, 0, 0), noev)
	SaomSetBatchSlot(1)
	SaomBatchSetup(G2, P, cfg2, J(1, 0, 0), J(1, 0, NULL), 0, 0, 0, 0, 0, J(0, 3, 0), J(n, P, 0), 0, J(n, P, 1), J(1, 0, 0), 4 * sym2, J(0, 0, 0), noev)
	SaomSetBatchSlot(0)
	SaomMNObs(G1, G2, P, p1, p2, C.target, C.tr1, C.tr2)
	// behavior targets: the end behavior on the STARTING network of the period (the second one for the flagged terms)
	zero = J(n, 1, 0)
	C.trb = J(1, P, 0)
	C.target = (C.target, J(P, pb, 0))
	rateb0 = J(1, P, 0)
	for (pd=1; pd<=P; pd++) {
		Bend = SaomBehavior()
		Bend.init(*Behwaves[pd+1], behmin, behmax, overallMean, Mbeh.simMean)
		tb1 = SaomCoevStatBeh(Bend, *G1[pd], Mbeh, missPd[., pd])
		tb2 = SaomCoevStatBeh(Bend, *G2[pd], Mbeh, missPd[., pd])
		for (k=1; k<=pb; k++) C.target[pd, p1 + p2 + k] = (net2flag[k] ? tb2[k] : tb1[k])
		for (k=1; k<=pb; k++) if (cfgB.termcodes[k] >= 30000 & cfgB.termcodes[k] < 40000 | cfgB.termcodes[k] >= 1000000) {
			C.target[pd, p1 + p2 + k] = SaomMNIntStat(*Behwaves[pd+1] :* (missPd[., pd] :== 0) :+ overallMean :* (missPd[., pd] :!= 0), *G1[pd], *G2[pd], cfgB.termcodes, net2flag, k, overallMean, behmax - behmin, Mbeh.simMean)
		}
		if (any(cfgB.fntype :!= 0) | any(cfgB.termcodes :== 2200)) {
			// endowment / creation (and RSiena's constant effect): RSiena's statistics from the decreases / increases of the period, on the starting network of the term
			tb1 = SaomBehaviorPatchEndowCreation(Mbeh, tb1, 0, *Behwaves[pd], *Behwaves[pd+1], G1[pd], overallMean, missPd[., pd])
			tb2 = SaomBehaviorPatchEndowCreation(Mbeh, tb2, 0, *Behwaves[pd], *Behwaves[pd+1], G2[pd], overallMean, missPd[., pd])
			for (k=1; k<=pb; k++) if (cfgB.fntype[k] != 0 | cfgB.termcodes[k] == 2200) C.target[pd, p1 + p2 + k] = (net2flag[k] ? tb2[k] : tb1[k])
		}
		for (k=1; k<=pb; k++) if (cfgB.termcodes[k] >= 20000 & cfgB.termcodes[k] < 30000) C.target[pd, p1 + p2 + k] = SaomMNBothStat(*Behwaves[pd+1] :* (missPd[., pd] :== 0) :+ overallMean :* (missPd[., pd] :!= 0), *G1[pd], *G2[pd], cfgB.termcodes[k], overallMean)
		C.trb[pd] = sum(abs(*Behwaves[pd+1] - *Behwaves[pd]) :* (missPd[., pd] :== 0))
		rateb0[pd] = (hasmissb ? SaomBehaviorRateStartMasked(*Behwaves[pd], *Behwaves[pd+1], missPd[., pd]) : SaomBehaviorRateStart(*Behwaves[pd], *Behwaves[pd+1]))
	}
	rate10 = J(1, P, 0)
	rate20 = J(1, P, 0)
	for (pd=1; pd<=P; pd++) {
		rate10[pd] = n * (0.2 + 2 * C.tr1[pd]) / (n * (n - 1) + 1)
		rate20[pd] = n * (0.2 + 2 * C.tr2[pd]) / (n * (n - 1) + 1)
	}
	par0 = (theta01, theta02, thetab0, rate10, rate20, rateb0)
	israte = (J(1, C.p, 0), J(1, 3 * P, 1))
	nf = SaomRMCore(C, &SaomMNBSimManyCB(), par0, C.p, israte, 1 :- israte, K0, K3, firstg)
	fit.par = nf.par
	fit.tconv = nf.tconv
	fit.Vfull = nf.Vfull
	fit.tconvMax = nf.tconvMax
	fit.p1 = p1; fit.p2 = p2; fit.pb = pb; fit.P = P
	fit.target = C.target
	SaomBatchCleanup()
	SaomNativeCleanupFrame()
	return(fit)
}


/* ===================================================================
   CONTINUOUS BEHAVIOR (RSiena's sienaDependent(type = "continuous"), Niezink & Snijders 2017; plugin protocol 165)

   One directed network and one continuous behavior z. The behavior follows a stochastic differential equation between the network ministeps
   (see saom_sim.c): dz_i = (a z_i + sum_k b_k s_ik) dt + dW_i. Parameter order of the internal vector, as in RSiena's effect list: network effects,
   the effects of the SDE (feedback a, intercept, further effects), the network rates (one per period), the scale parameters tau (one per period).
   Targets of the moment equations: the network statistics of the observed end networks (the network terms that read z use the start values);
   sum_i z_i(end) s_ik(start network, start z) for the SDE effects, sum_i (z_i(end) - z_i(start))^2 for tau.
   =================================================================== */
string rowvector SaomContNames() return(("feedback", "intercept", "avalt", "maxalt", "minalt", "indeg", "indegsqrt", "outdeg", "outdegsqrt", "isolateout", "recipdeg", "outinbalance", "nonrecipdeg"))
real rowvector SaomContCodes() return((9001, 9002, 9003, 9004, 9005, 9006, 9007, 9008, 9009, 9010, 9011, 9012, 9013))

real matrix SaomContAdj(class SaomGraph scalar G) {
	real matrix A, e
	real scalar k
	A = J(G.n, G.n, 0)
	e = G.all_ties()
	for (k=1; k<=rows(e); k++) A[e[k,1], e[k,2]] = 1
	return(A)
}

/* the contribution s_ik of every actor to the effect with the plugin code `code': network A (n x n, 0/1), values z, overall mean om (RSiena's ContinuousEffect::calculateChangeContribution()) */
real colvector SaomContContrib(real scalar code, real matrix A, real colvector z, real scalar om) {
	real colvector od, id, v, x, rc
	real scalar n, i
	n = rows(z)
	od = rowsum(A)
	id = colsum(A)'
	if (code == 9001) return(z)
	if (code == 9002) return(J(n, 1, 1))
	if (code == 9003) return((A * (z :- om)) :/ (od :+ (od :== 0)))
	if (code == 9004 | code == 9005) {
		v = J(n, 1, 0)
		for (i=1; i<=n; i++) {
			if (od[i] == 0) continue
			x = select(z :- om, A[i,.]' :!= 0)
			v[i] = (code == 9004 ? max(x) : min(x))
		}
		return(v)
	}
	if (code == 9006) return(id)
	if (code == 9007) return(sqrt(id))
	if (code == 9008) return(od)
	if (code == 9009) return(sqrt(od))
	if (code == 9010) return(od :== 0)
	if (code == 9011 | code == 9013) {
		rc = rowsum(A :* A')
		return(code == 9011 ? sqrt(rc) : sqrt(od - rc))
	}
	if (code == 9012) {
		v = od + id
		return(((od - id) :/ (v :+ (v :== 0))) :* (v :> 0))
	}
	errprintf("nwsaom continuous: unknown effect code " + strofreal(code) + "\n")
	exit(198)
}

/* RSiena's starting values (getContinuousStartingVals()): the exact transition density of the SDE with Wiener parameter 1, fitted to the consecutive waves: a, intercept, tau per period */
void SaomContLL(real scalar todo, real rowvector th, pointer(real colvector) rowvector Zw, real scalar ll, real rowvector g, real matrix H) {
	real scalar a, b0, pd, P, tau, s
	real colvector r
	P = cols(Zw) - 1
	a = th[1]
	b0 = th[2]
	ll = 0
	if (abs(a) < 1e-8) {
		ll = .
		return
	}
	for (pd=1; pd<=P; pd++) {
		tau = th[2 + pd]
		s = (exp(2 * a * tau) - 1) / (2 * a)
		if (s <= 0 | s >= .) {
			ll = .
			return
		}
		r = *Zw[pd+1] - exp(a * tau) * *Zw[pd] :- (exp(a * tau) - 1) * b0 / a
		ll = ll + 0.5 * rows(r) * ln(2 * pi() * s) + 0.5 * sum(r :^ 2) / s
	}
}
real rowvector SaomContStart(pointer(real colvector) rowvector Zw) {
	transmorphic S
	real rowvector th0
	real scalar P
	P = cols(Zw) - 1
	th0 = (-0.5, 3, J(1, P, 1))
	S = optimize_init()
	optimize_init_evaluator(S, &SaomContLL())
	optimize_init_evaluatortype(S, "d0")
	optimize_init_technique(S, "bfgs")
	optimize_init_which(S, "min")
	optimize_init_argument(S, 1, Zw)
	optimize_init_params(S, th0)
	optimize_init_conv_maxiter(S, 1000)
	optimize_init_tracelevel(S, "none")
	optimize_init_conv_warning(S, "off")
	th0 = optimize(S)
	return(th0)
}

struct SaomContCtx {
	real scalar P, n, pN, pC, p
	pointer(real colvector) rowvector Zw		// the waves of the continuous behavior
	real matrix target		// P x p
	real rowvector trN, trC		// observed distances (network: Hamming; continuous: sum of squared differences)
}

/* RSiena's updateDerivativeSde() (R/phase1.r): the derivative of the expected statistics of feedback, intercept and the scale parameters with respect to
   these three parameters, analytic (Wiener parameter 1), replaces the entries of the score-based derivative matrix */
real matrix SaomContDhook(struct SaomContCtx scalar C, real rowvector par, real matrix D) {
	real matrix D2
	real scalar P, p, pd, a, b, tau, n, iA, iB, iT, ea, e2
	real colvector y, t1, t2, t3
	real rowvector ids
	P = C.P
	p = C.p
	iA = C.pN + 1
	iB = C.pN + 2
	D2 = D
	ids = (iA, iB, (p + P + 1)..(p + 2 * P))
	D2[ids, ids] = J(cols(ids), cols(ids), 0)
	a = par[iA]
	b = par[iB]
	for (pd=1; pd<=P; pd++) {
		iT = p + P + pd
		tau = par[iT]
		y = *C.Zw[pd]
		n = rows(y)
		ea = exp(a * tau)
		e2 = exp(2 * a * tau)
		D2[iA, iA] = D2[iA, iA] + sum(y :* (tau * ea * y :+ (1 + a * tau * ea - ea) * b / a^2))
		D2[iA, iB] = D2[iA, iB] + sum((ea - 1) / a * y)
		D2[iA, iT] = D2[iA, iT] + sum(ea * (b :+ a * y) :* y)
		D2[iB, iA] = D2[iB, iA] + sum(tau * ea * y :+ (1 + a * tau * ea - ea) * b / a^2)
		D2[iB, iB] = D2[iB, iB] + n * (ea - 1) / a
		D2[iB, iT] = D2[iB, iT] + sum(ea * (b :+ a * y))
		t1 = -4 * b^2 :+ a :- 4 * a * b * y
		t2 = 4 * ea * (b :+ a * y) :* (b * (-2 + a * tau) :+ a^2 * tau * y)
		t3 = e2 * (-4 * b^2 :+ 4 * a^3 * tau * (y :^ 2) :+ 2 * a^2 * tau * (1 :+ 4 * b * y) :- a * (1 :+ 4 * b * (-b * tau :+ y)))
		D2[iT, iA] = D2[iT, iA] + sum(t1 :- t2 :+ t3) / (2 * a^3)
		D2[iT, iB] = D2[iT, iB] + sum(1 / a^2 * (2 * (ea - 1)^2 * (b :+ a * y)))
		D2[iT, iT] = D2[iT, iT] + sum((-2 * ea * (b :+ a * y) :^ 2 :+ e2 * (2 * b^2 :+ a * (1 :+ 2 * y :* (2 * b :+ a * y)))) / a)
	}
	return(D2)
}
struct SaomContFit {
	real rowvector par, tconv
	real matrix Vfull, target
	real scalar tconvMax, pN, pC, P
}

/* SaomRMCore() callback */
void SaomContSimManyCB(struct SaomContCtx scalar C, real rowvector par, real scalar K, real scalar want_score, real matrix Z, real matrix S, | real matrix Zp, real matrix Sp) {
	real matrix out
	real scalar P, p, pN, ptot, pd, b, base, n
	real rowvector idx, ic
	P = C.P; p = C.p; pN = C.pN; n = C.n
	ptot = p + 2 * P
	out = SaomBatchRun(P, pN, C.pC, par[1..pN], par[(pN+1)..p], par[(p+1)..(p+P)], par[(p+P+1)..ptot], J(1, 0, 0), K, want_score, 0, J(1, 0, 0), 1)
	Z = J(K, ptot, 0)
	S = J(K, ptot, 0)
	Zp = J(K, P * ptot, 0)
	Sp = J(K, P * ptot, 0)
	Z[., 1..p] = out[., 1..p] :- colsum(C.target)
	S[., 1..p] = out[., (p+1)..(2*p)]
	idx = (1..p)
	for (pd=1; pd<=P; pd++) {
		b = 2*p + 6*(pd-1)
		Z[., p+pd] = out[., b+1] :- C.trN[pd]
		Z[., p+P+pd] = out[., b+2] :- C.trC[pd]
		S[., p+pd] = out[., b+3] :/ par[p+pd] :- n
		S[., p+P+pd] = out[., b+4]
		base = 2*p + 6*P + 2*p*(pd-1)
		ic = (pd-1)*ptot :+ idx
		Zp[., ic] = out[., base :+ idx] :- C.target[pd, .]
		Sp[., ic] = out[., (base + p) :+ idx]
		Zp[., (pd-1)*ptot + p + pd] = Z[., p+pd]
		Zp[., (pd-1)*ptot + p + P + pd] = Z[., p+P+pd]
		Sp[., (pd-1)*ptot + p + pd] = S[., p+pd]
		Sp[., (pd-1)*ptot + p + P + pd] = S[., p+P+pd]
	}
}

/* Gw: the waves of the network, Zw: the waves of the continuous behavior, M: the network model (terms that read z registered as for a co-evolving behavior),
   contcodes: the plugin codes of the SDE effects (feedback first, intercept second); theta0N / theta0C starting values (missing: data-derived) */
struct SaomContFit scalar SaomEstimateCont(pointer(class SaomGraph scalar) rowvector Gw, class SaomModel scalar M, pointer(real colvector) rowvector Zw,
	real rowvector contcodes, real rowvector theta0N, real rowvector theta0C, real scalar K0, real scalar K3, real scalar firstg) {
	struct SaomContFit scalar fit
	struct SaomContCtx scalar C
	struct SaomNativeConfig scalar cfg
	struct SaomNetFit scalar nf
	real scalar P, n, pN, pC, p, pd, k, ver, zmin, zmax, om, sm, hasdyn
	real matrix A, A2
	real rowvector par0, israte, rN0, rC0, sd0, thC, thN
	real colvector allz
	pointer(real matrix) rowvector noev
	external pointer(function) scalar __nwsaom_rm_dhook
	P = cols(Gw) - 1
	if (cols(Zw) != P + 1) {
		errprintf("{p 0 2 2}nwsaom continuous: the network and the continuous behavior need the same number of waves{p_end}\n")
		exit(198)
	}
	n = (*Gw[1]).n
	pN = M.nparam()
	pC = cols(contcodes)
	p = pN + pC
	C.P = P; C.n = n; C.pN = pN; C.pC = pC; C.p = p
	C.Zw = Zw
	if (!SaomNativeAvailable()) {
		errprintf("{p 0 2 2}nwsaom continuous needs the native plugin (there is no Mata engine for a continuous behavior).{p_end}\n")
		exit(198)
	}
	ver = SaomNativePluginVersion()
	if (ver < 165) {
		errprintf("{p 0 2 2}nwsaom continuous needs a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)).{p_end}\n")
		exit(198)
	}
	cfg = SaomNativeSetup(M)
	if (!cfg.eligible) {
		errprintf("nwsaom continuous: an effect has no native implementation.\n")
		exit(198)
	}
	allz = *Zw[1]
	for (pd=2; pd<=P+1; pd++) allz = allz \ *Zw[pd]
	zmin = min(allz)
	zmax = max(allz)
	if (zmax <= zmin) {
		errprintf("nwsaom continuous: all values of the continuous behavior are equal.\n")
		exit(198)
	}
	om = mean(allz)
	sm = saom_similarity_mean(Zw, zmax - zmin)
	// the starting values
	sd0 = SaomContStart(Zw)
	thN = (cols(theta0N) == pN & !any(theta0N :>= .) ? theta0N : J(1, pN, 0))
	thC = (cols(theta0C) == pC & !any(theta0C :>= .) ? theta0C : J(1, pC, 0))
	if (!(cols(theta0C) == pC & !any(theta0C :>= .))) {
		thC[1] = sd0[1]
		thC[2] = sd0[2]
	}
	rC0 = sd0[3..(2+P)]
	SaomSetEngine(1, "")
	noev = J(1, P, NULL)
	SaomSetBatchSlot(0)
	SaomBatchSetup(Gw, P, cfg, contcodes, Zw, zmin, zmax, sm, om, 0, J(0, 3, 0), J(n, P, 0), 0, J(n, P, 1), J(1, pC, 0), 0, J(0, 0, 0), noev)
	// the observed statistics
	hasdyn = SaomHasBehSim(M)
	C.target = J(P, p, 0)
	C.trN = J(1, P, 0)
	C.trC = J(1, P, 0)
	rN0 = J(1, P, 0)
	for (pd=1; pd<=P; pd++) {
		if (hasdyn) SaomBehSimSync(M, *Zw[pd])
		C.target[pd, 1..pN] = M.full_statistic(*Gw[pd+1])
		A = SaomContAdj(*Gw[pd])
		for (k=1; k<=pC; k++) {
			if (contcodes[k] == 9003) C.target[pd, pN + k] = sum(*Zw[pd+1] :* ((A * *Zw[pd+1]) :/ (rowsum(A) :+ (rowsum(A) :== 0))))
			else C.target[pd, pN + k] = sum(*Zw[pd+1] :* SaomContContrib(contcodes[k], A, *Zw[pd], om))
		}
		A2 = SaomContAdj(*Gw[pd+1])
		C.trN[pd] = sum(A :!= A2)
		C.trC[pd] = sum((*Zw[pd+1] - *Zw[pd]) :^ 2)
		rN0[pd] = n * (0.2 + 2 * C.trN[pd]) / (n * (n - 1) + 1)
	}
	par0 = (thN, thC, rN0, rC0)
	israte = (J(1, p, 0), J(1, 2 * P, 1))
	__nwsaom_rm_dhook = &SaomContDhook()
	nf = SaomRMCore(C, &SaomContSimManyCB(), par0, p, israte, 1 :- israte, K0, K3, firstg)
	rmexternal("__nwsaom_rm_dhook")
	fit.par = nf.par
	fit.tconv = nf.tconv
	fit.Vfull = nf.Vfull
	fit.tconvMax = nf.tconvMax
	fit.pN = pN; fit.pC = pC; fit.P = P
	fit.target = C.target
	SaomBatchCleanup()
	SaomNativeCleanupFrame()
	return(fit)
}

/* protocol 100: behavior effects of two networks (RSiena FFDeg BBDeg FBDeg FRDeg BRDeg BFDeg indegMixedPop outdegMixedPop). code = 20000 + 100*swap + 10*f + sub
   (see native/saom_sim.c): the observed statistic sum_i (z_i - mean) * D_i of the end behavior z on the STARTING networks. */
real colvector SaomMNBothDeg(class SaomGraph scalar Ga, class SaomGraph scalar Gb, real scalar code) {
	real scalar n, f, sub, swap, r
	real matrix A1, A2, e
	real colvector D
	n = Ga.n
	sub = mod(code - 20000, 10)
	f = mod(floor((code - 20000) / 10), 10)
	A1 = J(n, n, 0)
	A2 = J(n, n, 0)
	e = Ga.all_ties()
	for (r=1; r<=rows(e); r++) A1[e[r,1], e[r,2]] = 1
	e = Gb.all_ties()
	for (r=1; r<=rows(e); r++) A2[e[r,1], e[r,2]] = 1
	if (f == 0) D = rowsum(A1 :* A2)
	else if (f == 1) D = colsum(A1 :* A2)'
	else if (f == 2) D = rowsum(A1 :* A2')
	else if (f == 3) D = rowsum(A1 :* A2 :* A2')
	else if (f == 4) D = colsum(A1 :* A2 :* A2')'
	else if (f == 5) D = colsum(A1 :* A2')'
	else if (f == 6) D = A1' * colsum(A2)'
	else D = A1 * colsum(A2)'
	if (sub & f < 6) D = D - ((f == 0 | f == 2 | f == 3) ? rowsum(A1) : colsum(A1)')
	return(D)
}
real scalar SaomMNBothStat(real colvector z, class SaomGraph scalar G1, class SaomGraph scalar G2, real scalar code, real scalar zmean) {
	if (mod(floor((code - 20000) / 100), 10) == 1) return(sum((z :- zmean) :* SaomMNBothDeg(G2, G1, code)))
	return(sum((z :- zmean) :* SaomMNBothDeg(G1, G2, code)))
}
/* adds the behavior effects of two networks named in `tokens' (ffdeg bbdeg fbdeg frdeg brdeg bfdeg indegmixedpop outdegmixedpop, each optionally with :2 = subtract the
   degree, as RSiena's parameter 2) to a behavior model; swap = 1 when the first network of the effect is the second network of the model. Returns the names added. */
string scalar SaomMNAddBoth(class SaomBehaviorModel scalar Mbeh, string scalar tokens, real scalar swap, string scalar pre) {
	string rowvector tk
	string scalar nm, par, out
	real scalar i, f, sub
	string rowvector fams
	fams = ("ffdeg", "bbdeg", "fbdeg", "frdeg", "brdeg", "bfdeg", "indegmixedpop", "outdegmixedpop")
	tk = tokens(tokens)
	out = ""
	for (i=1; i<=cols(tk); i++) {
		nm = tk[i]
		par = ""
		if (strpos(nm, ":")) {
			par = substr(nm, strpos(nm, ":") + 1, .)
			nm = substr(nm, 1, strpos(nm, ":") - 1)
		}
		f = 0
		for (sub=1; sub<=cols(fams); sub++) if (fams[sub] == nm) f = sub
		if (f == 0) {
			errprintf("nwsaom multinet: unknown behavior effect of both networks " + nm + "; available: " + invtokens(fams) + "\n")
			exit(198)
		}
		sub = 0
		if (par != "") {
			if (par != "1" & par != "2" & par != "0") {
				errprintf("nwsaom multinet: the parameter of " + nm + " must be 1 or 2 (2 subtracts the degree in the first network).\n")
				exit(198)
			}
			sub = (strtoreal(par) >= 2)
			if (sub & f >= 7) {
				errprintf("nwsaom multinet: " + nm + " has no parameter.\n")
				exit(198)
			}
		}
		Mbeh.addterm("bn_" + strofreal(20000 + 100 * swap + 10 * (f - 1) + sub) + "_0", &stat_saom_bn(), &change_saom_bs0_1(), pre + nm + (sub ? "2" : ""))
		out = out + (out == "" ? "" : " ") + nm
	}
	return(out)
}

/* protocol 103: the observed statistic of an interaction of behavior effects (RSiena BehaviorInteractionEffect::egoStatistic()): sum_i s_a(i) s_b(i) [s_c(i)] / z_i^(ncomp-1),
   z the centred end behavior, s the ego statistics of the components (linear quadratic avalt avsim) on the STARTING network of the period (net 2 for the flagged components) */
real colvector SaomMNEgoStat(real colvector z, class SaomGraph scalar G, real scalar base, real scalar mean, real scalar rng, real scalar simMean) {
	real scalar n, r
	real matrix A, e
	real colvector zc, od, sa
	n = rows(z)
	zc = z :- mean
	if (base == 101) return(zc)
	if (base == 102) return(zc :^ 2)
	A = J(n, n, 0)
	e = G.all_ties()
	for (r=1; r<=rows(e); r++) A[e[r,1], e[r,2]] = 1
	od = rowsum(A)
	if (base == 103) return((od :> 0) :* zc :* ((A * z) :/ (od :+ (od :== 0)) :- mean))
	sa = rowsum(A :* abs(J(n, 1, 1) * z' :- z * J(1, n, 1)))
	return((od :> 0) :* (1 :- (sa :/ rng) :/ (od :+ (od :== 0)) :- simMean))
}
real scalar SaomMNIntStat(real colvector z, class SaomGraph scalar G1, class SaomGraph scalar G2, real rowvector codes, real rowvector net2flag, real scalar k, real scalar mean, real scalar rng, real scalar simMean) {
	real scalar code, nc, q, r
	real rowvector idx
	real colvector pr, zc
	code = codes[k]
	if (code >= 1000000) {
		r = code - 1000000
		idx = (floor(r / 10000), mod(floor(r / 100), 100), mod(r, 100))
	}
	else {
		r = code - 30000
		idx = (floor(r / 100), mod(r, 100))
	}
	nc = cols(idx)
	zc = z :- mean
	pr = J(rows(z), 1, 1)
	for (q=1; q<=nc; q++) {
		pr = pr :* SaomMNEgoStat(z, (net2flag[idx[q]] ? G2 : G1), codes[idx[q]], mean, rng, simMean)
		if (q > 1) pr = pr :/ (zc :+ (zc :== 0))
	}
	return(sum(pr :* (zc :!= 0)))
}
/* nwsaom multinet behint(): interactions of behavior effects of the model, each written as the coefficient names joined by #, e.g. beh_avalt#beh_avsim; the components must be linear, quadratic,
   avalt or avsim (of the first network: beh_*, of the second: beh2_*) and are added to the model as further terms */
void SaomMNAddBehInt(class SaomBehaviorModel scalar Mbeh, string scalar spec) {
	string rowvector tk, parts
	string scalar nm, base, lab
	real scalar i, q, j, a, code
	real rowvector idx
	tk = tokens(spec)
	for (i=1; i<=cols(tk); i++) {
		parts = tokens(subinstr(tk[i], "#", " "))
		if (cols(parts) < 2 | cols(parts) > 3) {
			errprintf("nwsaom multinet: behint(" + tk[i] + ") needs two or three effects joined by #.\n")
			exit(198)
		}
		idx = J(1, cols(parts), 0)
		lab = ""
		for (q=1; q<=cols(parts); q++) {
			a = 0
			for (j=1; j<=Mbeh.nterms; j++) if (Mbeh.coefnames[j] == parts[q]) a = j
			if (a == 0) {
				errprintf("nwsaom multinet: behint(): " + parts[q] + " is not an effect of the behavior (coefficient names: " + invtokens(Mbeh.coefnames) + ").\n")
				exit(198)
			}
			nm = Mbeh.coefnames[a]
			base = (substr(nm, 1, 5) == "beh2_" ? substr(nm, 6, .) : substr(nm, 5, .))
			if (!anyof(("linear", "quadratic", "avalt", "avsim"), base) | a > 99) {
				errprintf("{p 0 2 2}nwsaom multinet: behint(): the effects of an interaction must be linear, quadratic, avalt or avsim (" + nm + ").{p_end}\n")
				exit(198)
			}
			idx[q] = a
			lab = lab + (q > 1 ? "_x_" : "") + base + (substr(nm, 1, 5) == "beh2_" ? "@2" : "")
		}
		code = (cols(idx) == 2 ? 30000 + 100 * idx[1] + idx[2] : 1000000 + 10000 * idx[1] + 100 * idx[2] + idx[3])
		Mbeh.addterm("bn_" + strofreal(code) + "_0", &stat_saom_bn(), &change_saom_bs0_1(), "beh_" + lab)
	}
}
/* nwsaom multinet: the behavior terms after the first n1 ones are driven by the second network: coefficient prefix beh_ -> beh2_ */
void SaomMNPrefix2(class SaomBehaviorModel scalar Mbeh, real scalar n1) {
	real scalar t
	for (t=n1+1; t<=Mbeh.nterms; t++) if (substr(Mbeh.coefnames[t], 1, 4) == "beh_") Mbeh.coefnames[t] = "beh2_" + substr(Mbeh.coefnames[t], 5, .)
}
/* nwsaom multinet with a behavior: the wave variables (one value per actor), the range of the behavior over all waves */
void SaomMNAddBeh(string scalar vn, real scalar n, | string scalar mvn) {
	external pointer(real colvector) rowvector __nwsaom_mn_Bw, __nwsaom_mn_Miss
	real colvector x, m
	x = st_data(1::n, vn)
	m = J(n, 1, 0)
	if (args() >= 3) {
		m = st_data(1::n, mvn)
		if (any((m :!= 0) :& (m :!= 1))) {
			errprintf("nwsaom multinet: missbeh() variable " + mvn + " must be coded 0 (observed) / 1 (missing).\n")
			exit(198)
		}
		x = x :* (m :== 0)
		if (any(x :>= .)) x = editmissing(x, 0)
	}
	if (any(x :>= .)) {
		errprintf("nwsaom multinet: behavior() variable " + vn + " has missing values (declare them with missbeh()).\n")
		exit(198)
	}
	__nwsaom_mn_Bw = (__nwsaom_mn_Bw, &(x))
	__nwsaom_mn_Miss = (__nwsaom_mn_Miss, &(m))
}
/* nwsaom multinet missbeh(): replace the missing values of each wave by the previous observation, else the next, else the observation-wise mode (RSiena's rule; SaomImputeBehaviorWave()) */
void SaomMNImputeBeh(real scalar nwaves, real scalar n) {
	external pointer(real colvector) rowvector __nwsaom_mn_Bw, __nwsaom_mn_Miss
	pointer(real colvector) rowvector raw, imp
	real scalar w
	raw = __nwsaom_mn_Bw
	imp = J(1, 0, NULL)
	for (w=1; w<=nwaves; w++) imp = (imp, &(SaomImputeBehaviorWave(raw, __nwsaom_mn_Miss, nwaves, n, w)))
	SaomBehSetCentre(SaomBehObsMean(raw, __nwsaom_mn_Miss), imp)
	__nwsaom_mn_Bw = imp
}
real scalar SaomMNBehMin(pointer(real colvector) rowvector Bw) {
	external pointer(real colvector) rowvector __nwsaom_mn_Miss
	real scalar w, m
	m = .
	for (w=1; w<=cols(Bw); w++) if (any(*__nwsaom_mn_Miss[w] :== 0)) m = min((m, min(select(*Bw[w], *__nwsaom_mn_Miss[w] :== 0))))
	return(m)
}
real scalar SaomMNBehMax(pointer(real colvector) rowvector Bw) {
	external pointer(real colvector) rowvector __nwsaom_mn_Miss
	real scalar w, m
	m = .
	for (w=1; w<=cols(Bw); w++) if (any(*__nwsaom_mn_Miss[w] :== 0)) m = (m >= . ? max(select(*Bw[w], *__nwsaom_mn_Miss[w] :== 0)) : max((m, max(select(*Bw[w], *__nwsaom_mn_Miss[w] :== 0)))))
	return(m)
}

struct SaomCoevNetNetFit {
	real rowvector theta1
	real rowvector theta2
	real scalar rate1
	real scalar rate2
	real scalar rate1SE
	real scalar rate2SE
	real rowvector tratio1
	real rowvector tratio2
	real scalar rate1Tratio
	real scalar rate2Tratio
	real rowvector tconv		// RSiena convergence t-ratios: theta1, theta2, rate1, rate2
	real scalar tconvMax
	real matrix V			// theta1, theta2
	real matrix Vfull		// theta1, theta2, rate1, rate2
}

struct SaomNNCtx {
	pointer(class SaomGraph scalar) scalar G1s, G2s
	pointer(class SaomModel scalar) scalar M1, M2
	struct SaomNNNativeConfig scalar nncfg
	struct SaomNNFrameSetup scalar nnframe
	real scalar use_native, n, p1, p2
	real rowvector target		// 1 x (p1+p2)
	real rowvector targetRate	// 1 x 2
}

/* points every crprod term of M1 at network x1 and of M2 at x2 */
void SaomNNPointCrprod(class SaomModel scalar M1, class SaomModel scalar M2,
	pointer(class SaomGraph scalar) scalar x1, pointer(class SaomGraph scalar) scalar x2) {

	pointer(class SaomTermData scalar) scalar tdp	// M.td is an untyped pointer rowvector: go through a typed pointer (matastrict)
	real scalar k

	for (k=1; k<=M1.nterms; k++) {
		if (M1.names[k] == "crprod") {
			tdp = M1.td[k]
			(*tdp).xnet = x1
		}
	}
	for (k=1; k<=M2.nterms; k++) {
		if (M2.names[k] == "crprod") {
			tdp = M2.td[k]
			(*tdp).xnet = x2
		}
	}
}

/* SaomRMCore() callback: K replicates at `par' = (theta1, theta2, rate1, rate2) */
void SaomNNSimManyCB(struct SaomNNCtx scalar C, real rowvector par, real scalar K,
	real scalar want_score, real matrix Z, real matrix S, | real matrix Zp, real matrix Sp) {

	struct SaomCoevNetNetScoredResult scalar sres
	class SaomGraph scalar G1work, G2work
	real rowvector th1, th2, simstat
	real scalar k, p, r1, r2, d1, d2

	p = C.p1 + C.p2
	th1 = par[1..C.p1]
	th2 = par[(C.p1+1)..p]
	r1 = par[p+1]
	r2 = par[p+2]
	Z = J(K, p+2, 0)
	S = J(K, p+2, 0)
	for (k=1; k<=K; k++) {
		if (C.use_native) {
			sres = SaomSimIntCoevNNNative(C.n, C.nnframe.ties1, C.nncfg.termcodes1, C.nncfg.p1_1, th1, C.nnframe.ties2, C.nncfg.termcodes2, C.nncfg.p1_2, th2, r1, r2)
			simstat = (sres.stat1, sres.stat2)		// crprod lagged by the plugin
			d1 = sres.dist1
			d2 = sres.dist2
		}
		else {
			G1work = SaomGraph()
			SaomCopyGraph(*C.G1s, G1work)
			G2work = SaomGraph()
			SaomCopyGraph(*C.G2s, G2work)
			SaomNNPointCrprod(*C.M1, *C.M2, &G2work, &G1work)	// ministeps: current state
			sres = SaomSimulateIntervalCoevNetNet(G1work, *C.M1, th1, G2work, *C.M2, th2, r1, r2)
			SaomNNPointCrprod(*C.M1, *C.M2, C.G2s, C.G1s)		// statistics: lagged
			simstat = ((*C.M1).full_statistic(G1work), (*C.M2).full_statistic(G2work))
			d1 = SaomCountDiffering(*C.G1s, G1work)
			d2 = SaomCountDiffering(*C.G2s, G2work)
		}
		Z[k,.] = (simstat - C.target, d1 - C.targetRate[1], d2 - C.targetRate[2])
		S[k,.] = (sres.score1, sres.score2, sres.steps1 / r1 - C.n, sres.steps2 / r2 - C.n)
	}
	if (args() >= 8) {
		Zp = Z
		Sp = S
	}
}

struct SaomCoevNetNetFit scalar SaomEstimateRMCoevNetNet(
	class SaomGraph scalar G1obs_start, class SaomGraph scalar G1obs_end, class SaomModel scalar M1,
	class SaomGraph scalar G2obs_start, class SaomGraph scalar G2obs_end, class SaomModel scalar M2,
	real rowvector theta01, real rowvector theta02,
	real scalar K0, real scalar K3, real scalar firstg) {
	string scalar why

	struct SaomCoevNetNetFit scalar fit
	struct SaomNNCtx scalar C
	struct SaomNetFit scalar nf
	real rowvector par0, israte
	real scalar p, n

	n = G1obs_start.n
	C.G1s = &G1obs_start
	C.G2s = &G2obs_start
	C.M1 = &M1
	C.M2 = &M2
	C.n = n
	C.p1 = M1.nparam()
	C.p2 = M2.nparam()
	p = C.p1 + C.p2

	// the native two-network path needs protocol 5 (per-network ministep
	// counts, distances and lagged crprod statistics)
	C.nncfg = SaomNativeSetupNN(M1, M2)
	C.use_native = C.nncfg.eligible & SaomNativeAvailable()
	if (C.use_native) C.use_native = (SaomNativePluginVersion() >= 5)
	why = ""
	if (!SaomNativeAvailable()) why = "no native plugin for this platform"
	else if (!C.nncfg.eligible) why = "an effect without a native implementation"
	else why = "native plugin too old for this model"
	SaomSetEngine(C.use_native, why)
	if (C.use_native) C.nnframe = SaomSetupNNFrame(G1obs_start, G2obs_start)

	// targets: end networks, crprod lagged (the other network at the start)
	SaomNNPointCrprod(M1, M2, &G2obs_start, &G1obs_start)
	C.target = (M1.full_statistic(G1obs_end), M2.full_statistic(G2obs_end))
	C.targetRate = (SaomCountDiffering(G1obs_start, G1obs_end), SaomCountDiffering(G2obs_start, G2obs_end))

	par0 = (theta01, theta02, SaomRateStart(n, C.targetRate[1]), SaomRateStart(n, C.targetRate[2]))
	israte = (J(1, p, 0), 1, 1)
	nf = SaomRMCore(C, &SaomNNSimManyCB(), par0, p, israte, 1 :- israte, K0, K3, firstg)

	fit.theta1 = nf.par[1..C.p1]
	fit.theta2 = nf.par[(C.p1+1)..p]
	fit.rate1 = nf.par[p+1]
	fit.rate2 = nf.par[p+2]
	fit.Vfull = nf.Vfull
	fit.V = nf.Vfull[1..p, 1..p]
	fit.rate1SE = sqrt(nf.Vfull[p+1, p+1])
	fit.rate2SE = sqrt(nf.Vfull[p+2, p+2])
	fit.tratio1 = nf.tratio[1..C.p1]
	fit.tratio2 = nf.tratio[(C.p1+1)..p]
	fit.rate1Tratio = nf.tratio[p+1]
	fit.rate2Tratio = nf.tratio[p+2]
	fit.tconv = nf.tconv
	fit.tconvMax = nf.tconvMax
	return(fit)
}

/* ===================================================================
   Co-evolution estimation (network + behavior): UNCONDITIONAL Method of
   Moments, as RSiena does it whenever a model has two or more dependent
   variables (rewritten 2026-09-30).

   Parameters, in this internal order:
     thetaNet (pNet), thetaBeh (pBeh), network rates (one per period),
     behavior rates (one per period).
   The rates are ordinary Method-of-Moments parameters here, estimated
   jointly with every other parameter in phases 1-3. Their statistics, per
   period, are the DISTANCE between the simulated end state and the
   period's starting observation:
     network rate:  number of dyads in which the simulated network differs
                    from the starting network (missing dyads excluded);
     behavior rate: sum_i |z_i(simulated end) - z_i(start)| (missing actors
                    excluded).
   Targets are the same distances between consecutive observed waves
   (RSiena 1.6.6 reports exactly these as the rate targets on s50: 115/106
   network, 27/33 behavior). The score of a constant rate lambda for a
   period is (number of that variable's ministeps)/lambda - (number of
   active actors), the derivative of the exponential waiting-time
   likelihood over the unit interval. The network-only estimator,
   SaomEstimateNet(), treats its rates the same way.

   Cross-variable statistics are LAGGED, as in RSiena (Snijders, Steglich
   & Schweinberger 2007): a network effect that reads the behavior (behsim)
   is evaluated on the end-of-period network with the START-of-period
   behavior, and a behavior effect that reads the network (avalt, avsim)
   on the end-of-period behavior with the START-of-period network, for
   both the observed targets and the simulated statistics. Verified
   against RSiena's per-period targets on s50 (simX 13.521/8.475, avAlt
   31.859/22.050). The ministep change statistics always use the current
   simulated state.

   Robbins-Monro schedule, truncation, diagonalization and phase-3
   sandwich covariance are those of SaomEstimateNet(), over the extended
   parameter vector. A rate
   update that would more than halve the rate is limited to halving it
   (RSiena's positivity rule for rate parameters in phase 2).
   =================================================================== */
struct SaomCoevCtx {
	real scalar hasnetgate		// network endowment/creation terms in the model
	real scalar symtype		// non-directed relation: RSiena model type code (0 = directed), see SaomEstimateRMMulti()
	pointer(class SaomGraph scalar) rowvector Gwaves
	pointer(class SaomGraph scalar) rowvector GpStat	// per period: the starting network the behavior statistics are evaluated on (masked when missing data are present)
	pointer(real colvector) rowvector Behwaves
	pointer(real matrix) rowvector missMaskNetPd
	struct SaomNativeConfig scalar cfg
	struct SaomBehaviorNativeConfig scalar cfgBeh
	real scalar behminval, behmaxval, overallMean, simMean
	real rowvector overallMeanPd, simMeanPd		// per period (groups: the constants of the group of the period)
	real scalar use_native, use_batch, hasmiss, haspresent, needsExtras
	real scalar nperiods, pNet, pBeh, p, ptot, n
	real matrix target			// nperiods x p
	real rowvector targetRateNet, targetRateBeh, npresentPd
	real matrix missDyadsPd		// stacked (period, i, j)
	real matrix missBehPd			// n x nperiods, 0/1
	real matrix presentPd			// n x nperiods, 0/1 (timed composition change: active at the start of the period)
	real scalar hastimed			// composition change at fractional times (joinat()/leaveat())
	pointer(real matrix) rowvector compEv
	real scalar perok		// the plugin returns per-period statistics and scores (protocol 18+)
	real scalar nrcN, nrcB		// protocol 72: covariate rate effects of the network / of the behavior
	real matrix targetRC		// nperiods x (nrcN + nrcB)
	real matrix rcattr		// n x nrcN
}

/* behavior statistics on a given (lagged) network, missing actors set to
   the overall mean (SaomMaskedBehaviorStatistic()'s rule, without
   rebuilding the masked graph on every call) */
real rowvector SaomCoevStatBeh(class SaomBehavior scalar Beh, class SaomGraph scalar Gstat,
	class SaomBehaviorModel scalar Mbeh, real colvector missBeh) {

	class SaomBehavior scalar Bm
	real scalar i

	if (max((missBeh \ 0)) == 0) return(Mbeh.full_statistic(Beh, Gstat))
	Bm = SaomBehavior()
	Bm.init(Beh.values, Beh.minval, Beh.maxval, Beh.overallMean, Beh.simMean)
	for (i=1; i<=Beh.n; i++) if (missBeh[i] != 0) Bm.setvalue(i, Beh.overallMean)
	return(Mbeh.full_statistic(Bm, Gstat))
}

/* one period of a co-evolution model with composition change at fractional times, see SaomPeriodTimed(): segments of constant
   composition by the ordinary engines (rate*duration), the network joiner/leaver rules between them, the behavior of an inactive
   actor put back to its starting value at the end of a period with events. The statistics are evaluated here, on the final state. */
void SaomCoevPeriodTimed(struct SaomCoevCtx scalar C, class SaomModel scalar M, class SaomBehaviorModel scalar Mbeh,
	real rowvector thetaNet, real rowvector thetaBeh, real scalar rateNet, real scalar rateBeh, real scalar pd,
	class SaomBehavior scalar Behwork, real colvector behStart, real colvector missBeh,
	struct SaomCoevScoredResult scalar sres, real rowvector statNet, real rowvector statBeh, real scalar distNet) {

	struct SaomCoevScoredResult scalar seg
	class SaomGraph scalar Gwork
	real colvector act
	real matrix ev, mdy
	real scalar t, s, tend, d, j

	ev = *C.compEv[pd]
	act = (C.presentPd[., pd] :!= 0)
	Gwork = SaomGraph()
	SaomCopyGraph(*C.Gwaves[pd], Gwork)
	mdy = J(0, 2, 0)
	if (C.use_native & rows(C.missDyadsPd) > 0) {
		mdy = select(C.missDyadsPd[., 2..3], C.missDyadsPd[., 1] :== pd)
		if (rows(mdy) == 0) mdy = J(0, 2, 0)
	}
	sres.stepsNet = 0
	sres.stepsBeh = 0
	sres.scoreNet = J(1, C.pNet, 0)
	sres.scoreBeh = J(1, C.pBeh, 0)
	t = 0
	for (s=1; s<=rows(ev)+1; s++) {
		tend = (s <= rows(ev) ? ev[s,1] : 1)
		d = tend - t
		if (d > 1e-12) {
			if (C.use_native) seg = SaomSimulateIntervalCoevNative(Gwork, M, C.cfg, thetaNet, Behwork, Mbeh, C.cfgBeh, thetaBeh, rateNet*d, rateBeh*d, 1, mdy, missBeh, act)
			else seg = SaomSimulateIntervalCoevScored(Gwork, M, thetaNet, Behwork, Mbeh, thetaBeh, rateNet*d, rateBeh*d, act)
			sres.stepsNet = sres.stepsNet + seg.stepsNet
			sres.stepsBeh = sres.stepsBeh + seg.stepsBeh
			sres.scoreNet = sres.scoreNet + seg.scoreNet
			sres.scoreBeh = sres.scoreBeh + seg.scoreBeh
		}
		if (s <= rows(ev)) SaomTimedApply(Gwork, *C.Gwaves[pd], ev[s,2], ev[s,3], act)
		t = tend
	}
	if (rows(ev) > 0) {
		for (j=1; j<=C.n; j++) if (!act[j]) {
			SaomTimedApply(Gwork, *C.Gwaves[pd], j, 3, act)
			Behwork.setvalue(j, behStart[j])
		}
	}
	if (C.hasmiss) {
		statNet = SaomMaskedStatistic(Gwork, M, *C.missMaskNetPd[pd])
		distNet = SaomCountDifferingMasked(*C.Gwaves[pd], Gwork, *C.missMaskNetPd[pd])
	}
	else {
		statNet = M.full_statistic(Gwork)
		distNet = SaomCountDiffering(*C.Gwaves[pd], Gwork)
	}
	statBeh = SaomCoevStatBeh(Behwork, *C.GpStat[pd], Mbeh, missBeh)
}

/* One simulated replicate over every period at parameter vector `theta'
   (internal order, see above). Returns the deviation from the targets in
   `dev' and the score in `sco' (both 1 x ptot). */
void SaomCoevReplicate(struct SaomCoevCtx scalar C, class SaomModel scalar M,
	class SaomBehaviorModel scalar Mbeh, real rowvector theta,
	real rowvector dev, real rowvector sco, | real matrix devp, real matrix scop) {

	struct SaomCoevScoredResult scalar sres
	class SaomGraph scalar Gwork
	class SaomBehavior scalar Behwork
	real rowvector thetaNet, thetaBeh, statNet, statBeh, simstat
	real colvector behStart, missBeh
	real scalar pd, rateNet, rateBeh, distNet, distBeh, P, hasbehsim
	real matrix mdy

	P = C.nperiods
	thetaNet = theta[1..C.pNet]
	thetaBeh = theta[(C.pNet+1)..C.p]
	dev = J(1, C.ptot, 0)
	sco = J(1, C.ptot, 0)
	if (args() >= 7) {
		devp = J(P, C.ptot, 0)
		scop = J(P, C.ptot, 0)
	}
	hasbehsim = SaomHasBehSim(M)

	for (pd=1; pd<=P; pd++) {
		rateNet = theta[C.p + pd]
		rateBeh = theta[C.p + P + pd]
		behStart = *C.Behwaves[pd]
		missBeh = C.missBehPd[., pd]
		Behwork = SaomBehavior()
		Behwork.init(behStart, C.behminval, C.behmaxval, C.overallMean, C.simMean)

		if (C.hastimed) {
			SaomCoevPeriodTimed(C, M, Mbeh, thetaNet, thetaBeh, rateNet, rateBeh, pd, Behwork, behStart, missBeh, sres, statNet, statBeh, distNet)
		}
		else if (C.use_native) {
			if (C.needsExtras) {
				mdy = (rows(C.missDyadsPd) ? select(C.missDyadsPd[.,2..3], C.missDyadsPd[.,1] :== pd) : J(0, 2, 0))
				if (rows(mdy) == 0) mdy = J(0, 2, 0)
				sres = SaomSimulateIntervalCoevNative(*C.Gwaves[pd], M, C.cfg, thetaNet, Behwork, Mbeh, C.cfgBeh, thetaBeh, rateNet, rateBeh, 0, mdy, missBeh, C.presentPd[., pd])
			}
			else sres = SaomSimulateIntervalCoevNative(*C.Gwaves[pd], M, C.cfg, thetaNet, Behwork, Mbeh, C.cfgBeh, thetaBeh, rateNet, rateBeh, 0)
			statNet = sres.stat		// behsim already evaluated with the starting behavior by the plugin
			statBeh = sres.statBehLag	// lagged, computed by the plugin
			distNet = sres.netdist
		}
		else {
			Gwork = SaomGraph()
			SaomCopyGraph(*C.Gwaves[pd], Gwork)
			if (C.hasnetgate) sres = SaomSimulateIntervalCoevScored(Gwork, M, thetaNet, Behwork, Mbeh, thetaBeh, rateNet, rateBeh, (C.haspresent ? C.presentPd[., pd] : J(C.n, 1, 1)), C.cfg.fntype)
			else if (C.haspresent) sres = SaomSimulateIntervalCoevScored(Gwork, M, thetaNet, Behwork, Mbeh, thetaBeh, rateNet, rateBeh, C.presentPd[., pd])
			else sres = SaomSimulateIntervalCoevScored(Gwork, M, thetaNet, Behwork, Mbeh, thetaBeh, rateNet, rateBeh)
			if (hasbehsim) SaomBehSimSync(M, behStart)		// lagged: behsim statistic uses the starting behavior
			if (C.hasmiss) {
				statNet = SaomMaskedStatistic(Gwork, M, *C.missMaskNetPd[pd])
				distNet = SaomCountDifferingMasked(*C.Gwaves[pd], Gwork, *C.missMaskNetPd[pd])
			}
			else {
				statNet = M.full_statistic(Gwork)
				distNet = SaomCountDiffering(*C.Gwaves[pd], Gwork)
			}
			// lagged: behavior statistics on the period's STARTING network
			statBeh = SaomCoevStatBeh(Behwork, *C.GpStat[pd], Mbeh, missBeh)
		}
		if (C.hasnetgate & !C.use_native) statNet = SaomNetworkPatchEndowCreation(M, C.cfg.fntype, statNet, *C.Gwaves[pd], Gwork, (C.hasmiss ? *C.missMaskNetPd[pd] : J(0, 0, 0)))
		simstat = SaomBehaviorPatchEndowCreation(Mbeh, (statNet, statBeh), C.pNet, behStart,
			Behwork.values, C.GpStat[pd], C.overallMean, missBeh)
		distBeh = sum(abs(Behwork.values - behStart) :* (1 :- missBeh))

		dev[1..C.p] = dev[1..C.p] + (simstat - C.target[pd, .])
		dev[C.p + pd] = distNet - C.targetRateNet[pd]
		dev[C.p + P + pd] = distBeh - C.targetRateBeh[pd]
		sco[1..C.p] = sco[1..C.p] + (sres.scoreNet, sres.scoreBeh)
		sco[C.p + pd] = sres.stepsNet / rateNet - C.npresentPd[pd]
		sco[C.p + P + pd] = sres.stepsBeh / rateBeh - C.npresentPd[pd]
		if (args() >= 7) {
			devp[pd, 1..C.p] = simstat - C.target[pd, .]
			devp[pd, C.p + pd] = distNet - C.targetRateNet[pd]
			devp[pd, C.p + P + pd] = distBeh - C.targetRateBeh[pd]
			scop[pd, 1..C.p] = (sres.scoreNet, sres.scoreBeh)
			scop[pd, C.p + pd] = sres.stepsNet / rateNet - C.npresentPd[pd]
			scop[pd, C.p + P + pd] = sres.stepsBeh / rateBeh - C.npresentPd[pd]
		}
	}
}

/* K replicates at `theta' (internal order): K x ptot deviations `Z' and
   scores `S'. Batch (threaded native) path when available, otherwise K
   calls of SaomCoevReplicate(). */
void SaomCoevSimMany(struct SaomCoevCtx scalar C, class SaomModel scalar M,
	class SaomBehaviorModel scalar Mbeh, real rowvector theta, real scalar K,
	real scalar want_score, real matrix Z, real matrix S, | real matrix Zp, real matrix Sp) {

	real matrix out, devp, scop
	real rowvector dev, sco, tsum, idx, ic
	real scalar k, pd, P, p, b, doper, blk, base, perok, nrcT, kc, bint

	P = C.nperiods
	p = C.p
	doper = (args() >= 10)
	Z = J(K, C.ptot, 0)
	S = J(K, C.ptot, 0)
	if (doper) {
		Zp = J(K, P * C.ptot, 0)
		Sp = J(K, P * C.ptot, 0)
	}
	if (C.use_batch) {
		doper = doper & want_score
		perok = C.perok
		nrcT = C.nrcN + C.nrcB
		out = SaomBatchRun(P, C.pNet, C.pBeh, theta[1..C.pNet], theta[(C.pNet+1)..p],
			theta[(p+1)..(p+P)], theta[(p+P+1)..(p+2*P)], J(1, 0, 0), K, want_score, 0, (nrcT > 0 ? theta[(p+2*P+1)..C.ptot] : J(1, 0, 0)), doper & perok, (nrcT > 0))
		tsum = colsum(C.target)
		Z[., 1..p] = out[., 1..p] :- tsum
		S[., 1..p] = out[., (p+1)..(2*p)]
		idx = (1..p)
		// with rate covariates the rate scores' compensators are the plugin's time integrals of the total rates
		bint = 2*p + 6*P + 2*nrcT + (doper & perok ? P * (2*p + 2*nrcT) : 0)
		for (pd=1; pd<=P; pd++) {
			b = 2*p + 6*(pd-1)
			Z[., p+pd] = out[., b+1] :- C.targetRateNet[pd]
			Z[., p+P+pd] = out[., b+2] :- C.targetRateBeh[pd]
			S[., p+pd] = out[., b+3] / theta[p+pd] :- (nrcT > 0 ? out[., bint + 2*pd - 1] : C.npresentPd[pd])
			S[., p+P+pd] = out[., b+4] / theta[p+P+pd] :- (nrcT > 0 ? out[., bint + 2*pd] : C.npresentPd[pd])
		}
		for (kc=1; kc<=nrcT; kc++) {
			Z[., p+2*P+kc] = out[., 2*p + 6*P + 2*kc - 1] :- colsum(C.targetRC[., kc])
			S[., p+2*P+kc] = out[., 2*p + 6*P + 2*kc]
		}
		for (pd=1; pd<=P; pd++) {
			if (doper & perok) {
				blk = (pd-1) * C.ptot
				base = 2*p + 6*P + 2*nrcT + (2*p + 2*nrcT)*(pd-1)
				ic = blk :+ idx
				Zp[., ic] = out[., base :+ idx] :- C.target[pd, .]
				Sp[., ic] = out[., (base + p) :+ idx]
				Zp[., blk + p + pd] = Z[., p+pd]
				Zp[., blk + p + P + pd] = Z[., p+P+pd]
				Sp[., blk + p + pd] = S[., p+pd]
				Sp[., blk + p + P + pd] = S[., p+P+pd]
				for (kc=1; kc<=nrcT; kc++) {
					Zp[., blk + p + 2*P + kc] = out[., base + 2*p + 2*kc - 1] :- C.targetRC[pd, kc]
					Sp[., blk + p + 2*P + kc] = out[., base + 2*p + 2*kc]
				}
			}
		}
		if (doper & !perok) {
			Zp = Z
			Sp = S
		}
		if (doper & perok) if (strtoreal(st_global("NWSAOM_TRACE")) == 3) {
			real matrix Zs, Ss
			real scalar pp
			Zs = J(K, C.ptot, 0)
			Ss = J(K, C.ptot, 0)
			for (pp=1; pp<=P; pp++) {
				Zs = Zs + Zp[., ((pp-1)*C.ptot+1)..(pp*C.ptot)]
				Ss = Ss + Sp[., ((pp-1)*C.ptot+1)..(pp*C.ptot)]
			}
			printf("{p 0 2 2}PERCHECK coev: K=%f  max|sum_p Zp - Z| = %g  max|sum_p Sp - S| = %g{p_end}\n", K, max(abs(Zs - Z)), max(abs(Ss - S)))
		}
		return
	}
	for (k=1; k<=K; k++) {
		if (doper) SaomCoevReplicate(C, M, Mbeh, theta, dev, sco, devp, scop)
		else SaomCoevReplicate(C, M, Mbeh, theta, dev, sco)
		Z[k,.] = dev
		S[k,.] = sco
		if (doper) {
			Zp[k,.] = rowshape(devp, 1)
			Sp[k,.] = rowshape(scop, 1)
		}
	}
}

struct SaomCoevMultiFit {
	real rowvector thetaNet
	real rowvector thetaBeh
	real rowvector ratesNet		// 1 x nperiods, ESTIMATED
	real rowvector ratesBeh		// 1 x nperiods, ESTIMATED
	real rowvector ratesNetSE		// 1 x nperiods
	real rowvector ratesBehSE		// 1 x nperiods
	real rowvector tratioNet		// RSiena's convergence t-ratio, phase-3 mean deviation / sd (= the matching tconv entries)
	real rowvector tratioBeh
	real rowvector rateNetTratios		// 1 x nperiods, same, on the rate's distance statistic
	real rowvector rateBehTratios		// 1 x nperiods
	real rowvector tconv		// RSiena's convergence t-ratio mean/sd, 1 x ptot in the order: effects (net, beh), network rates, behavior rates
	real scalar tconvMax		// RSiena's overall maximum convergence ratio, sqrt(m' S^-1 m)
	real matrix V			// effects only, (pNet+pBeh) x (pNet+pBeh)
	real matrix Vfull		// every parameter incl. rates, internal order
	real rowvector fixed		// 1 for an effect kept fixed at its starting value (non-positive phase-1 derivative, RSiena's rule)
	real rowvector ratesNetActor	// 1 x nperiods, the network rates on nwsaom's per-actor scale (the simulation's rates; differ from ratesNet for the pairwise symmetric types)
	real rowvector rateCovTarget		// the observed statistics of the covariate rate effects (sum over the periods)
	real rowvector rateCov, rateCovSE, rateCovTratio		// protocol 72: coefficients of the covariate rate effects (network, then behavior), standard errors, convergence t-ratios
}

/* a two-mode network with a co-evolving behavior: the behavior of the EVENT rows is set to the actors' mean (so the mean, the range and the centred shape statistics are those of the actors) */
real colvector SaomTmBeh(real colvector x) {
	pointer(real rowvector) scalar pa
	real rowvector ia
	real colvector out
	pa = findexternal("__nwsaom_tm_isactor")
	if (pa == NULL) return(x)
	ia = *pa
	if (cols(ia) != rows(x)) return(x)
	out = x :* ia' :+ mean(select(x, ia')) :* (1 :- ia')
	return(out)
}
/* protocol 62: structural (fixed) dyads of a two-mode network with a co-evolving behavior: the mask is the external __nwsaom_coev_struct (1 = fixed), set by nwsaom.ado */
/* no structural dyads in this fit: also drop the mask of an earlier two-mode fit (it would be applied to the next co-evolution fit) */
void SaomClearStruct() {
	external real matrix __nwsaom_last_struct, __nwsaom_coev_struct
	__nwsaom_last_struct = J(0, 0, 0)
	__nwsaom_coev_struct = J(0, 0, 0)
}
void SaomCfgStruct(struct SaomNativeConfig scalar cfg) {
	external real matrix __nwsaom_coev_struct
	if (findexternal("__nwsaom_coev_struct") == NULL) return
	if (rows(__nwsaom_coev_struct) == 0) return
	cfg.structpairs = SaomMaskToDyadList(__nwsaom_coev_struct :== 1)
}
struct SaomCoevMultiFit scalar SaomEstimateRMCoevMulti(
	pointer(class SaomGraph scalar) rowvector Gwaves,
	class SaomModel scalar M,
	pointer(real colvector) rowvector Behwaves, real scalar behminval, real scalar behmaxval,
	class SaomBehaviorModel scalar Mbeh,
	real rowvector theta0Net, real rowvector theta0Beh,
	real scalar K0, real scalar K3, real scalar firstg, | real matrix presentMat,
	pointer(real matrix) rowvector missMaskNetPd, pointer(real colvector) rowvector missMaskBehPd,
	real rowvector fntype, real scalar symtype, real matrix ratecovattr, real rowvector ratecoef0) {
	string scalar why
	real scalar m1, rho, d, nrcT, kc

	struct SaomCoevMultiFit scalar fit
	struct SaomCoevCtx scalar C
	class SaomGraph scalar Gp, Gpend
	class SaomBehavior scalar Behpend
	real matrix Zdev, Zsco, Ddev, Dsco, Dhat, temp, Dinv, msf, sfinvcov, Zphase3, Zsco3
	real matrix Ddev3, Dsco3, Dhat3, Dinv3, missDyadsPdTmp, S3, Z1, S1, Zp1, Sp1, Zp3, Sp3
	real rowvector theta, theta0, dev, sco, prevdev, prod0, prod1, ac, stdcap
	real rowvector thav, fchange, changestep, ratesNet0, ratesBeh0, thprev, m3
	real rowvector step1
	real scalar attempt, restart, behtarget, nshort
	real rowvector theta0start
	real rowvector behwin
	real scalar pd, k, nwaves, P, p, ptot, n, hasbehsim
	real scalar nsub, subphase, gain, reduceg, n2min0, maxRatio, thavn, nit, maxacor, minacor, reprun
	real scalar nfree
	real rowvector fx, dolby
	real rowvector n2minimum, n2maximum
	real scalar kp1, findiff
	real rowvector coevfixed, userfixc, fmc, israteC
	real colvector allbehvals, missBehZero

	nwaves = cols(Gwaves)
	P = nwaves - 1
	n = (*Gwaves[1]).n
	C.Gwaves = Gwaves
	C.Behwaves = Behwaves
	C.nperiods = P
	C.n = n
	C.pNet = M.nparam()
	C.pBeh = Mbeh.nparam()
	p = C.pNet + C.pBeh
	// protocol 72: covariate rate effects of the network (ratecov()) and of the behavior
	C.nrcN = 0
	C.nrcB = SaomBRCount()
	C.rcattr = J(0, 0, 0)
	if (args() >= 17) if (rows(ratecovattr) > 0) {
		C.nrcN = cols(ratecovattr)
		C.rcattr = ratecovattr
	}
	nrcT = C.nrcN + C.nrcB
	ptot = p + 2*P + nrcT
	C.p = p
	C.ptot = ptot
	C.behminval = behminval
	C.behmaxval = behmaxval
	hasbehsim = SaomHasBehSim(M)

	// composition change (present) and missing data - same optional
	// arguments and per-period derivation as before
	C.haspresent = (args() >= 12)
	C.presentPd = J(n, P, 1)
	if (C.haspresent) {
		for (pd=1; pd<=P; pd++) C.presentPd[.,pd] = presentMat[.,pd]		// active at the start of the period, as RSiena
	}
	C.npresentPd = colsum(C.presentPd)
	C.compEv = J(1, P, NULL)
	C.hastimed = SaomTimedLoad(n, P, C.presentPd, C.compEv, C.npresentPd)
	if (C.hastimed) C.haspresent = 1
	C.hasmiss = (args() >= 14)
	if (C.hasmiss) C.hasmiss = (cols(missMaskNetPd) > 0)
	// network endowment/creation (a 15th, trailing argument: the role of every network term)
	C.hasnetgate = 0
	if (args() >= 15) C.hasnetgate = (cols(fntype) > 0) & any(fntype :!= 0)
	C.symtype = 0
	if (args() >= 16) C.symtype = symtype
	missBehZero = J(n, 1, 0)
	C.missBehPd = J(n, P, 0)
	if (C.hasmiss) {
		C.missMaskNetPd = missMaskNetPd
		for (pd=1; pd<=P; pd++) C.missBehPd[.,pd] = *missMaskBehPd[pd]
	}
	C.needsExtras = C.hasmiss | C.haspresent

	// native dispatch: every term on both sides natively covered, and a
	// plugin new enough for unconditional estimation (protocol >= 3)
	C.cfg = SaomNativeSetup(M)
	SaomCfgStruct(C.cfg)
	if (C.hasnetgate) C.cfg.fntype = fntype
	C.cfgBeh = SaomBehaviorNativeSetup(Mbeh)
	C.use_native = C.cfg.eligible & C.cfgBeh.eligible & SaomNativeAvailable()
	C.use_batch = 0
	C.perok = 0
	if (C.use_native) {
		k = SaomNativePluginVersion()
		C.use_native = (k >= 3)
		C.use_batch = (k >= 4)
		C.perok = (k >= 18) & (strtoreal(st_global("NWSAOM_NOPER")) != 1)
		// network endowment/creation from protocol 11 on
		if (C.hasnetgate & k < 11) {
			C.use_native = 0
			C.use_batch = 0
		}
		if (C.hasnetgate & C.hasmiss & k < 17) if (SaomHasBalanceSplit(M, fntype)) {
			C.use_native = 0
			C.use_batch = 0
		}
		if (C.cfgBeh.needv169 & k < 169) {
			errprintf("{p 0 2 2}nwsaom: interactions of behavior effects need a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)).{p_end}\n")
			exit(198)
		}
		if ((C.cfgBeh.needv35 & k < 35) | (C.cfgBeh.needv36 & k < 38) | (C.cfgBeh.needv43 & k < 44) | (C.cfgBeh.needv154 & k < 154)) {
			C.use_native = 0
			C.use_batch = 0
		}
		// the alters of an active ego include the inactive actors (RSiena), protocol 26
		if (C.haspresent & k < 26) {
			C.use_native = 0
			C.use_batch = 0
		}
		if (C.hastimed & k < 27) C.use_batch = 0
		// behavior endowment/creation from protocol 12 on (RSiena's
		// statistics; protocol 11 had the linear one for every split)
		if (any(C.cfgBeh.fntype :!= 0) & k < 12) {
			C.use_native = 0
			C.use_batch = 0
		}
	}
	why = ""
	if (!SaomNativeAvailable()) why = "no native plugin for this platform"
	else if (!C.cfg.eligible) why = C.cfg.whynot
	else if (!C.cfgBeh.eligible) why = "a behavior effect without a native implementation (e.g. an endowment/creation split)"
	else why = "native plugin too old for this model"
	SaomSetEngine(C.use_native, why)
	if (C.symtype != 0 & !C.use_batch) {
		errprintf("{p 0 2 2}nwsaom: co-evolution of a non-directed (symmetric) relation needs the native (C) plugin with the threaded batch path (a newer native plugin may be needed: update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)), which is not available for this model/platform.{p_end}\n")
		exit(198)
	}
	if (nrcT > 0 | SaomRCBehCount() > 0) {
		if (!C.use_batch) {
			errprintf("{p 0 2 2}nwsaom: rate effects in a model with a behavior need a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)); there is no Mata implementation.{p_end}\n")
			exit(198)
		}
		if (SaomNativePluginVersion() < 72) {
			errprintf("{p 0 2 2}nwsaom: rate effects in a model with a behavior need a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)); there is no Mata implementation.{p_end}\n")
			exit(198)
		}
	}
	C.missDyadsPd = J(0, 3, 0)
	if (C.use_native & C.hasmiss) {
		for (pd=1; pd<=P; pd++) {
			missDyadsPdTmp = SaomMaskToDyadList(*missMaskNetPd[pd])
			if (rows(missDyadsPdTmp) > 0) C.missDyadsPd = C.missDyadsPd \ (J(rows(missDyadsPdTmp), 1, pd), missDyadsPdTmp)
		}
	}

	allbehvals = *Behwaves[1]
	for (pd=2; pd<=nwaves; pd++) allbehvals = allbehvals \ *Behwaves[pd]
	C.overallMean = SaomBehCentre(allbehvals)
	C.simMean = Mbeh.simMean
	C.overallMeanPd = J(1, P, C.overallMean)
	C.simMeanPd = J(1, P, C.simMean)
	if (SaomGroupsMode()) {
		if (rows(SaomGroupsBehGet()) > 0) {
			C.overallMeanPd = SaomGroupsBehPd(1)
			C.simMeanPd = SaomGroupsBehPd(2)
			C.overallMean = C.overallMeanPd[1]
			C.simMean = C.simMeanPd[1]
		}
		SaomGroupsRegister(M)
	}

	// per period: lagged statistic network, targets, distance targets,
	// closed-form rate starting values
	C.GpStat = J(1, P, NULL)
	C.target = J(P, p, 0)
	C.targetRateNet = J(1, P, 0)
	C.targetRateBeh = J(1, P, 0)
	ratesNet0 = J(1, P, 0)
	ratesBeh0 = J(1, P, 0)
	for (pd=1; pd<=P; pd++) {
		Gp = *Gwaves[pd]
		Gpend = *Gwaves[pd+1]
		SaomBehCovPd(pd)
		if (C.hasmiss) C.GpStat[pd] = &(SaomBuildMaskedGraph(*Gwaves[pd], *missMaskNetPd[pd]))
		else C.GpStat[pd] = Gwaves[pd]
		Behpend = SaomBehavior()
		Behpend.init(*Behwaves[pd+1], behminval, behmaxval, C.overallMeanPd[pd], C.simMeanPd[pd])
		SaomGroupsSync(M, pd)
		if (hasbehsim) SaomBehSimSync(M, *Behwaves[pd])		// lagged: starting behavior
		if (hasbehsim) SaomBehStartMissSync(M, pd)
		if (C.hasmiss) C.target[pd,.] = (SaomMaskedStatistic(Gpend, M, *missMaskNetPd[pd]), SaomCoevStatBeh(Behpend, *C.GpStat[pd], Mbeh, C.missBehPd[.,pd]))
		else C.target[pd,.] = (M.full_statistic(Gpend), SaomCoevStatBeh(Behpend, *C.GpStat[pd], Mbeh, missBehZero))
		C.target[pd,.] = SaomBehaviorPatchEndowCreation(Mbeh, C.target[pd,.], C.pNet, *Behwaves[pd],
			*Behwaves[pd+1], C.GpStat[pd], C.overallMeanPd[pd], C.missBehPd[.,pd])
		if (C.hasnetgate) C.target[pd,1..C.pNet] = SaomNetworkPatchEndowCreation(M, fntype, C.target[pd,1..C.pNet], Gp, Gpend, (C.hasmiss ? *missMaskNetPd[pd] : J(0, 0, 0)))

		if (C.hasmiss) C.targetRateNet[pd] = SaomCountDifferingMasked(Gp, Gpend, *missMaskNetPd[pd])
		else C.targetRateNet[pd] = SaomCountDiffering(Gp, Gpend)
		if (SaomStructOn()) SaomStructCoevPd(C, M, pd, (args() >= 15 ? fntype : J(1, 0, 0)))
		C.targetRateBeh[pd] = sum(abs((*Behwaves[pd+1] - *Behwaves[pd]) :* (1 :- C.missBehPd[.,pd])))

		ratesNet0[pd] = C.npresentPd[pd] * (0.2 + 2*C.targetRateNet[pd]) / (C.npresentPd[pd]*(C.npresentPd[pd]-1) + 1)
		if (C.hasmiss) ratesBeh0[pd] = SaomBehaviorRateStartMasked(*Behwaves[pd], *Behwaves[pd+1], C.missBehPd[.,pd])
		else if (round(behmaxval - behminval) == 2) ratesBeh0[pd] = SaomBehRateStartRange2(*Behwaves[pd], *Behwaves[pd+1], behminval, behmaxval)
		else ratesBeh0[pd] = SaomBehaviorRateStart(*Behwaves[pd], *Behwaves[pd+1])
	}

	theta0 = (theta0Net, theta0Beh, ratesNet0, ratesBeh0)
	if (nrcT > 0) theta0 = (theta0, (args() >= 18 ? (cols(ratecoef0) == nrcT ? ratecoef0 : J(1, nrcT, ratecoef0[1])) : J(1, nrcT, 0)))

	if (C.use_batch) {
		if (C.hasmiss & rows(C.missDyadsPd) == 0) C.missDyadsPd = J(0, 3, 0)
		SaomBatchSetup(Gwaves, P, C.cfg, C.cfgBeh.termcodes, Behwaves, behminval, behmaxval,
			C.simMean, C.overallMean, C.hasmiss, C.missDyadsPd, C.missBehPd, C.haspresent, C.presentPd,
			C.cfgBeh.fntype, C.symtype, (C.nrcN > 0 ? C.rcattr : J(0, 0, 0)), C.compEv)
	}
	SaomStructNeedBatch(C.use_batch)
	if (SaomStructOn()) SaomStructSend(P, n)
	if (C.use_batch) SaomUpDownApply(Gwaves, P, C.symtype, C.hasmiss, (C.hasmiss ? C.missMaskNetPd : J(1, 0, NULL)), C.haspresent, Behwaves, C.missBehPd)
	// the observed statistics of the covariate rate effects, from the start values of the plugin (one implementation of every effect)
	C.targetRC = J(P, max((nrcT, 1)), 0)
	if (nrcT > 0) {
		real matrix rcs, rcA
		rcs = SaomRCStart(P, n, C.nrcN, C.nrcB)
		for (pd=1; pd<=P; pd++) {
			rcA = rcs[., ((pd-1) * nrcT + 1)..(pd * nrcT)]
			if (C.nrcN > 0) C.targetRC[pd, 1..C.nrcN] = SaomCovariateDifferingSum(*Gwaves[pd], *Gwaves[pd+1], rcA[., 1..C.nrcN], (C.hasmiss ? *missMaskNetPd[pd] : J(0, 0, 0)))
			if (C.nrcN > 0 & SaomStructOn()) C.targetRC[pd, 1..C.nrcN] = SaomStructRC(C, pd, rcA[., 1..C.nrcN])
			if (C.nrcB > 0) C.targetRC[pd, (C.nrcN+1)..nrcT] = (abs(*Behwaves[pd+1] - *Behwaves[pd]) :* (1 :- C.missBehPd[., pd]))' * rcA[., (C.nrcN+1)..nrcT]
		}
	}

	// A behavior can get stuck (see phase 2 below). Then phases 1 and 2
	// are run once more, with new simulations.
	behtarget = sum(C.targetRateBeh)
	theta0start = theta0
	for (attempt=1; attempt<=2; attempt++) {
	theta0 = theta0start

	coevfixed = J(1, ptot, 0)
	userfixc = J(1, ptot, 0)
	if (findexternal("__nwsaom_fixmask") != NULL) {
		fmc = *findexternal("__nwsaom_fixmask")
		if (cols(fmc) <= ptot) userfixc[1..cols(fmc)] = fmc
	}
	// fix() applies to the effects here (the rates are estimated)
	if (ptot > p) userfixc[(p+1)..ptot] = J(1, ptot - p, 0)
	israteC = J(1, ptot, 0)
	israteC[(p+1)..(p+2*P)] = J(1, 2*P, 1)

	// --- Phase 1: Jacobian by the score-function method. As RSiena (CalculateDerivative in phase1.r): a
	// non-positive diagonal element of the derivative for a free parameter doubles the length of phase 1 while
	// it is below 200 simulations; then phase 1 is run with finite differences, at the same length
	// (SaomPhase1FD(); without the Dolby correction, which needs scores). A parameter whose diagonal element is
	// still not positive is then fixed at its starting value (below).
	// phase-1 length: k0(), or RSiena's default max(50, 7 + 3 * #parameters) (robmon.r, with dolby)
	kp1 = (K0 > 0 ? K0 : max((50, 7 + 3 * ptot)))
	findiff = 0
	while (1) {
		SaomCoevSimMany(C, M, Mbeh, theta0, kp1, 1, Zdev, Zsco, Zp1, Sp1)
		Dhat = SaomJacobianPerPeriod(Zp1, Sp1, cols(Zp1) / ptot, ptot)
		if (any(select(diagonal(Dhat)', !userfixc) :<= 0)) {
			if (kp1 < 200) {
				kp1 = 2 * kp1
				continue
			}
			findiff = 1
			printf("{txt}{p 0 2 2}note: the derivative estimate of phase 1 had a non-positive diagonal element after %f simulations; phase 1 was run again with finite differences, as RSiena does.{p_end}\n", kp1)
			Dhat = SaomPhase1FD(1, C, NULL, M, Mbeh, theta0, kp1, israteC, userfixc, Zdev, (strtoreal(st_global("NWSAOM_TRACE")) == 1))
		}
		break
	}
	for (k=1; k<=ptot; k++) {
		if (Dhat[k,k] <= 0 | userfixc[k]) {
			coevfixed[k] = 1
			Dhat[k,.] = J(1, ptot, 0)
			Dhat[.,k] = J(ptot, 1, 0)
			Dhat[k,k] = 1
			if (!userfixc[k]) printf("{txt}{p 0 2 2}note: parameter %f has a non-positive derivative estimate and is kept fixed at its starting value, as RSiena does (R/phase1.r).{p_end}\n", k)
		}
	}
	fit.fixed = coevfixed
	temp = 0.8 * Dhat + 0.2 * diag(diagonal(Dhat))
	Dinv = luinv(temp)

	msf = variance(Zdev)
	// RSiena's Dolby option: phase-2 statistics corrected by their regression on their own scores (phase1.2);
	// none after a phase 1 with finite differences
	dolby = (findiff ? J(1, ptot, 0) : SaomDolbyCoef(Zdev, Zsco))
	// the truncation uses the free parameters only (RSiena: sf.invcov over !fixed)
	nfree = sum(!coevfixed)
	if (nfree > 0) {
		fx = selectindex(!coevfixed)
		sfinvcov = invsym(msf[fx, fx] + 0.0001 * I(nfree))
	}
	stdcap = J(1, ptot, 1)
	for (k=1; k<=ptot; k++) {
		stdcap[k] = 1 / sqrt(max((Dinv[k,.] * msf * Dinv[k,.]', 0)))
		if (stdcap[k] > 1) stdcap[k] = 1
	}

	// quasi-Newton step after phase 1 (RSiena's phase1.2, as in
	// SaomEstimateRMMulti()): half of firstg times the full step, scaled
	// down so that no parameter moves by more than 1, a rate by at most
	// half its value, and fixed parameters not at all
	step1 = (Dinv * mean(Zdev)')' * (0.5 * firstg) :* (1 :- coevfixed)
	if (hasmissing(step1)) step1 = J(1, ptot, 0)
	if (max(abs(step1)) > 1) step1 = step1 / max(abs(step1))
	for (k=p+1; k<=p+2*P; k++) if (step1[k] >= theta0[k]) step1[k] = 0.5 * theta0[k]
	theta0 = theta0 - step1

	// --- Phase 2: Robbins-Monro, same schedule as before
	nsub = 4
	reduceg = 0.5
	gain = firstg
	n2min0 = max((5, 7 + ptot))
	n2minimum = J(1, nsub, 0)
	n2maximum = J(1, nsub, 0)
	n2minimum[1] = trunc(n2min0 * 2.52)
	n2maximum[1] = n2minimum[1] + 200
	for (k=2; k<=nsub; k++) {
		n2minimum[k] = trunc(n2minimum[k-1] * 2.52)
		n2maximum[k] = n2minimum[k] + 200
	}

	// A behavior can get stuck: if phase 2 overshoots, for example to a
	// large quadratic shape effect, simulated actors (nearly) stop
	// changing the behavior, raising the behavior rate no longer helps, and
	// the updates drift without end. When, in two consecutive windows of
	// 25 steps of the first subphase (from step 50 on), the simulated
	// behavior changes on average by less than three quarters of the
	// observed amount in every period, the estimation starts again once
	// from phase 1, with new simulations. (In a fit that is on track,
	// these window averages lie close to the observed amount.)
	restart = 0
	behwin = J(1, P, 0)
	nshort = 0
	gain = firstg
	theta = theta0
	for (subphase=1; subphase<=nsub; subphase++) {
		// RSiena's proc2subphase: a subphase whose deviations oscillate (an
		// autocorrelation below -0.8 after 50 iterations) ends early and is run
		// again from the current values, with the same gain, up to 4 runs in all
		reprun = 0
		while (1) {
		reprun = reprun + 1
		thav = theta
		thavn = 1
		prod0 = J(1, ptot, 0)
		prod1 = J(1, ptot, 0)
		prevdev = J(1, ptot, 0)
		nit = 0
		maxacor = 1
		minacor = 1
		behwin = J(1, P, 0)
		nshort = 0

		while (1) {
			nit = nit + 1
			SaomCoevSimMany(C, M, Mbeh, theta, 1, 1, Z1, S1)
			dev = Z1[1,.] - dolby :* S1[1,.]
			if (attempt == 1 & behtarget > 0 & subphase == 1) {
				behwin = behwin + Z1[1,(p+P+1)..(p+2*P)]
				if (mod(nit, 25) == 0) {
					if (nit >= 50 & all(behwin/25 :< -0.25 * C.targetRateBeh)) nshort = nshort + 1
					else nshort = 0
					behwin = J(1, P, 0)
					if (nshort >= 2) {
						restart = 1
						break
					}
				}
			}

			if (mod(nit,2) == 1) prevdev = dev
			else {
				prod0 = prod0 + dev:^2
				prod1 = prod1 + dev:*prevdev
			}

			maxRatio = (nfree > 0 ? sqrt((dev[fx] * sfinvcov * dev[fx]') / nfree) : 1)
			if (maxRatio > 5 & maxRatio > 0) dev = 5 * dev / maxRatio

			if (nit == 1) changestep = dev
			else changestep = changestep + dev
			fchange = gain * ((changestep * Dinv') :* stdcap) :* (1 :- coevfixed)

			// positivity of the rates (RSiena's posj): a step that would take a rate below 0 goes to half of its average
			for (k=p+1; k<=p+2*P; k++) if (fchange[k] > thav[k] / thavn) fchange[k] = 0.5 * thav[k] / thavn
			thprev = theta
			theta = (thav / thavn) - fchange
			thav = thav + theta
			thavn = thavn + 1
			// RSiena's check covers every free parameter of theta, the rates and the rate-effect coefficients included (a behavior rate
			// effect can send a rate to infinity; the simulation of one period then needs ever more ministeps and the fit appears to hang)
			SaomCheckThetaBound(select(theta, !coevfixed), 50)

			if (nit >= 2) {
				ac = J(1, ptot, -1)
				for (k=1; k<=ptot; k++) {
					if (prod0[k] > 1e-12) ac[k] = prod1[k] / prod0[k]
				}
				// as RSiena, over the free parameters only
				maxacor = -99
				for (k=1; k<=ptot; k++) if (!coevfixed[k] & ac[k] > maxacor) maxacor = ac[k]
				minacor = 1
				for (k=1; k<=ptot; k++) if (!coevfixed[k] & ac[k] > -1 & ac[k] < minacor) minacor = ac[k]
			}

			if (nit >= n2maximum[subphase]) break
			if (nit >= n2minimum[subphase] & maxacor < 1e-10) break
			if (nit >= 50 & minacor < -0.8 & reprun < 4) break
		}

		if (restart) break
		if (nit >= n2maximum[subphase] | maxacor < 1e-10 | reprun >= 4) break
		}

		if (restart) break
		theta = thav / thavn
		gain = gain * reduceg
	}
	if (!restart) break
	printf("{txt}{p 0 2 2}note: during phase 2 the simulated behavior nearly stopped changing (the estimates had overshot); the estimation was started again from phase 1.{p_end}\n")
	}

	fit.thetaNet = theta[1..C.pNet]
	fit.thetaBeh = theta[(C.pNet+1)..p]
	fit.ratesNet = theta[(p+1)..(p+P)]
	fit.ratesNetActor = fit.ratesNet
	fit.ratesBeh = theta[(p+P+1)..(p+2*P)]
	fit.rateCov = (nrcT > 0 ? theta[(p+2*P+1)..ptot] : J(1, 0, 0))
	fit.rateCovTarget = (nrcT > 0 ? colsum(C.targetRC) : J(1, 0, 0))

	// --- Phase 3: convergence check and sandwich covariance
	SaomCoevSimMany(C, M, Mbeh, theta, K3, 1, Zphase3, Zsco3, Zp3, Sp3)

	m3 = mean(Zphase3)
	S3 = variance(Zphase3)
	fit.tconv = J(1, ptot, 0)
	for (k=1; k<=ptot; k++) if (S3[k,k] > 1e-10) fit.tconv[k] = m3[k] / sqrt(S3[k,k])
	if (max(coevfixed) == 0) fit.tconvMax = sqrt(max((m3 * invsym(S3) * m3', 0)))
	else fit.tconvMax = SaomTconvMaxFree(m3, S3, coevfixed)

	// t-ratios on RSiena's scale (the matching entries of tconv)
	fit.tratioNet = fit.tconv[1..C.pNet]
	fit.tratioBeh = fit.tconv[(C.pNet+1)..p]
	fit.rateNetTratios = fit.tconv[(p+1)..(p+P)]
	fit.rateBehTratios = fit.tconv[(p+P+1)..(p+2*P)]
	fit.rateCovTratio = (nrcT > 0 ? fit.tconv[(p+2*P+1)..ptot] : J(1, 0, 0))

	Dhat3 = SaomJacobianPerPeriod(Zp3, Sp3, cols(Zp3) / ptot, ptot)
	SaomDerivativeRule(Dhat3)
	SaomStoreScoreInputs(Dhat3, S3, m3, userfixc, theta, Zp3, Sp3)
	// a fixed effect gets no standard error (0; RSiena: NA)
	for (k=1; k<=ptot; k++) {
		if (coevfixed[k]) {
			Dhat3[k,.] = J(1, ptot, 0)
			Dhat3[.,k] = J(ptot, 1, 0)
			Dhat3[k,k] = 1
			S3[k,.] = J(1, ptot, 0)
			S3[.,k] = J(ptot, 1, 0)
		}
	}
	Dinv3 = luinv(Dhat3)
	fit.Vfull = Dinv3 * S3 * Dinv3'
	SaomCheckCovarianceFinite(fit.Vfull)
	fit.V = fit.Vfull[1..p, 1..p]
	fit.ratesNetSE = sqrt(diagonal(fit.Vfull)[(p+1)..(p+P)])'
	fit.ratesBehSE = sqrt(diagonal(fit.Vfull)[(p+P+1)..(p+2*P)])'
	fit.rateCovSE = (nrcT > 0 ? sqrt(diagonal(fit.Vfull)[(p+2*P+1)..ptot])' : J(1, 0, 0))

	// pairwise (B) symmetric types: report each period's network rate on RSiena's scale, as the
	// network-only symmetric fits do (SaomSymRateToRSiena()); the behavior rates are unchanged
	if (C.symtype >= 1 & C.symtype <= 3) {
		for (pd=1; pd<=P; pd++) {
			m1 = C.npresentPd[pd] - 1
			rho = fit.ratesNet[pd]
			d = 1 / (2 * sqrt(rho * m1))
			fit.ratesNet[pd] = sqrt(rho / m1)
			fit.ratesNetSE[pd] = fit.ratesNetSE[pd] * d
			fit.Vfull[p+pd, .] = fit.Vfull[p+pd, .] :* d
			fit.Vfull[., p+pd] = fit.Vfull[., p+pd] :* d
		}
	}

	if (hasbehsim) SaomBehSimSync(M, *Behwaves[1])
	if (C.use_batch) SaomBatchCleanup()
	if (C.use_native) SaomNativeCleanupFrame()

	return(fit)
}

/* ===================================================================
   SaomEstimateRMCoev: the two-wave case, a thin wrapper around
   SaomEstimateRMCoevMulti() (one period). Same arguments and result
   fields as before; rateNet/rateBeh are now ESTIMATED, with standard
   errors (rateNetSE/rateBehSE).
   =================================================================== */
struct SaomCoevFit {
	real rowvector thetaNet
	real rowvector thetaBeh
	real scalar rateNet
	real scalar rateBeh
	real scalar rateNetSE
	real scalar rateBehSE
	real rowvector tratioNet
	real rowvector tratioBeh
	real scalar rateNetTratio
	real scalar rateBehTratio
	real rowvector tconv		// RSiena convergence t-ratios: effects, network rate, behavior rate
	real scalar tconvMax
	real matrix V		// joint (pNet+pBeh) x (pNet+pBeh) covariance
	real matrix Vfull
	real scalar rateNetActor	// the network rate on nwsaom's per-actor scale (see SaomCoevMultiFit.ratesNetActor)
}

struct SaomCoevFit scalar SaomEstimateRMCoev(
	class SaomGraph scalar Gobs_start, class SaomGraph scalar Gobs_end, class SaomModel scalar M,
	real colvector Behobs_start_values, real colvector Behobs_end_values,
	real scalar behminval, real scalar behmaxval, class SaomBehaviorModel scalar Mbeh,
	real rowvector theta0Net, real rowvector theta0Beh,
	real scalar K0, real scalar K3, real scalar firstg, | real colvector present,
	real matrix missMaskNet, real colvector missMaskBeh, real rowvector fntype, real scalar symtype) {

	struct SaomCoevFit scalar fit
	struct SaomCoevMultiFit scalar mf
	pointer(class SaomGraph scalar) rowvector Gw
	pointer(real colvector) rowvector Bw
	pointer(real matrix) rowvector mnp
	pointer(real colvector) rowvector mbp

	Gw = (&Gobs_start, &Gobs_end)
	Bw = (&Behobs_start_values, &Behobs_end_values)
	if (args() >= 17) {
		// network endowment/creation: present and the masks are placeholders when not really used
		mnp = J(1, 0, NULL)
		mbp = J(1, 0, NULL)
		if (rows(missMaskNet) > 0) {
			mnp = (&missMaskNet)
			mbp = (&missMaskBeh)
		}
		mf = SaomEstimateRMCoevMulti(Gw, M, Bw, behminval, behmaxval, Mbeh, theta0Net, theta0Beh, K0, K3, firstg, (present, present), mnp, mbp, fntype, (args() >= 18 ? symtype : 0))
	}
	else if (args() == 16) {
		mnp = (&missMaskNet)
		mbp = (&missMaskBeh)
		mf = SaomEstimateRMCoevMulti(Gw, M, Bw, behminval, behmaxval, Mbeh, theta0Net, theta0Beh, K0, K3, firstg, (present, present), mnp, mbp)
	}
	else if (args() >= 14) {
		mf = SaomEstimateRMCoevMulti(Gw, M, Bw, behminval, behmaxval, Mbeh, theta0Net, theta0Beh, K0, K3, firstg, (present, present))
	}
	else {
		mf = SaomEstimateRMCoevMulti(Gw, M, Bw, behminval, behmaxval, Mbeh, theta0Net, theta0Beh, K0, K3, firstg)
	}

	fit.thetaNet = mf.thetaNet
	fit.thetaBeh = mf.thetaBeh
	fit.rateNet = mf.ratesNet[1]
	fit.rateNetActor = mf.ratesNetActor[1]
	fit.rateBeh = mf.ratesBeh[1]
	fit.rateNetSE = mf.ratesNetSE[1]
	fit.rateBehSE = mf.ratesBehSE[1]
	fit.tratioNet = mf.tratioNet
	fit.tratioBeh = mf.tratioBeh
	fit.rateNetTratio = mf.rateNetTratios[1]
	fit.rateBehTratio = mf.rateBehTratios[1]
	fit.tconv = mf.tconv
	fit.tconvMax = mf.tconvMax
	fit.V = mf.V
	fit.Vfull = mf.Vfull
	return(fit)
}

/* ===================================================================
   Native (C) backend dispatch (harmonisation unit 6, the development notes
   "Native (C) backend"). Mirrors unw_ergm.do's own ErgmNativeAvailable()/
   ErgmNativePluginPath()/ErgmNativeSetup() pattern exactly, but for
   `native/saom_sim.c` (a wholly separate plugin file/program name/frame
   name from nwergm's own - see saom_sim.c's own header and this
   project's coordination note - never shares state with the concurrent
   nwergm session's own native work).

   SCOPE (harmonisation unit 10, extended from unit 6's original
   3-term set; further extended to add isolatenet/outiso, see the
   dedicated roadmap entry): covers all 15 network terms unw_saom.do
   currently implements - outdegree, reciprocity, nodematch, nodecov,
   nodeicov, nodeocov, indegpopularity, outactivity, outpopularity,
   inactivity, transtrip, cycle3, simcov, isolatenet, outiso
   (native/saom_sim.c's own termcode dispatch was extended in lockstep -
   see its own header comment). Extended after a
   direct RSiena speed benchmark found the pure-Mata fallback 400x+
   slower than real RSiena for ANY model using a non-native term - see
   the development notes' own account. A model using a term OUTSIDE this
   set (a future, not-yet-natively-ported effect) is simply not eligible
   - SaomNativeSetup() returns cfg.eligible=0 and the caller falls back
   to the pure-Mata SaomSimulateInterval()/SaomSimulateIntervalCounted(),
   never a silent partial fallback mid-run.
   =================================================================== */

/*
	TWO genuinely different lookup strategies are needed (harmonisation
	2026-09-02, the development notes - see unw_ergm.do's own
	ErgmNativePluginPath() for the full account), tried in order:
	 (1) `findfile()` on the platform-specific basename alone - what
	     actually finds the plugin after a real `net install`, which
	     flattens every package "f" line into
	     PLUS/<firstletter-of-basename>/<basename>, discarding any
	     declared subdirectory entirely. Distinct per-platform basenames
	     (macOS and Windows used to share the bare "saom_sim.plugin"
	     name; only Unix had its own "_unix" suffix) are exactly what
	     let this same flat PLUS folder hold all three platforms'
	     binaries at once without collision.
	 (2) a manually-constructed path relative to nwsaom.ado's own
	     directory, `lib/plugins/<os>/<name>' - unreachable after a real
	     net install (per (1) above) but still needed for a raw git
	     checkout (`adopath ++ <repo-root>`): `findfile()` does not
	     search subdirectories of a plain adopath entry, so the nested
	     lib/plugins/<os>/ layout the repo itself uses is invisible to
	     strategy (1) alone.
*/
string scalar SaomNativePluginFilename(){
	string scalar os

	os = st_global("c(os)")
	// console Stata on macOS reports c(os) = "Unix"; c(machine_type) still starts with "Mac"
	if (os == "Unix" & substr(st_global("c(machine_type)"), 1, 3) == "Mac") os = "MacOSX"
	if (os == "Windows") return("saom_sim_windows.plugin")
	if (os == "Unix") return("saom_sim_unix.plugin")
	return("saom_sim_macos.plugin")
}

string scalar SaomNativePluginSubdir(){
	string scalar os

	os = st_global("c(os)")
	// console Stata on macOS reports c(os) = "Unix"; c(machine_type) still starts with "Mac"
	if (os == "Unix" & substr(st_global("c(machine_type)"), 1, 3) == "Mac") os = "MacOSX"
	if (os == "Windows") return("windows")
	if (os == "Unix") return("unix")
	return("macos")
}

/* Lookup order (changed 2026-09-30): the plugin that sits next to the
   nwsaom.ado actually being run (a git checkout's lib/plugins/<os>/)
   comes FIRST, findfile() on the flat basename (a net install) second.
   The old order let a stale `net install`ed copy in PLUS shadow a
   checkout's freshly built plugin, so a checkout silently ran an old
   binary - for co-evolution, one too old for unconditional estimation,
   which then fell back to the pure-Mata simulator (minutes instead of
   seconds). After a real net install there is no lib/plugins/ next to
   nwsaom.ado, so the findfile() branch is what applies there. */
string scalar SaomNativePluginPath(){
	string scalar fname, found, full, dir, fn, cand
	pointer(string scalar) scalar ovr

	// testing/benchmarking hook: a Mata external string
	// __nwsaom_saom_plugin, when set, names the plugin file to use
	ovr = findexternal("__nwsaom_saom_plugin")
	if (ovr != NULL) if (*ovr != "") return(*ovr)

	fname = SaomNativePluginFilename()
	full = findfile("nwsaom.ado")
	if (full != "") {
		pathsplit(full, dir, fn)
		cand = pathjoin(pathjoin(dir, "lib"),
			pathjoin("plugins", pathjoin(SaomNativePluginSubdir(), fname)))
		if (fileexists(cand)) return(cand)
	}
	found = findfile(fname)
	return(found)
}

/* Returns 0 (never errors) on any platform where lib/plugins/saom_sim.plugin
   was not built - currently macOS only (arm64+x86_64 universal, native/Makefile's
   `make macos-saom_sim`); Windows/Linux users transparently get the
   existing, fully-functional Mata backend instead. */
real scalar SaomNativeAvailable(){
	string scalar p

	// debugging/testing switch: global NWSAOM_NONATIVE = 1 forces the Mata engine
	if (strtoreal(st_global("NWSAOM_NONATIVE")) == 1) return(0)
	p = SaomNativePluginPath()
	if (p == "") return(0)
	return(fileexists(p))
}

/* Populates termcodes/attridx/p1/attrmat from M's own term NAMES (the
   Stata-side dispatch in nwsaom.ado always registers these under
   exactly these names - see its own addterm() calls) - never re-derives
   eligibility from anything else. eligible=0 the moment any UNRECOGNIZED
   term name is found; still finishes building the arrays for the terms
   scanned so far, but the caller must check `eligible` before ever
   using them (matching ErgmNativeSetup()'s own "populate as a side
   effect, caller checks the return value first" contract).

   Harmonisation unit 10 ("learn lessons that help for all other
   effects", after a direct RSiena speed benchmark found the pure-Mata
   fallback 400x+ slower than real RSiena for ANY model using a
   non-native term - the development notes): extended from the original
   3-term set to all 13 terms unw_saom.do currently implements -
   native/saom_sim.c's own termcode dispatch was extended in lockstep
   (see its own header comment). Every term needing an attribute array
   gets its OWN column in `attrmat` (not deduplicated even if two terms
   happen to share the same underlying covariate) - simple over
   maximally compact, matching `MAXATTR`'s own generous cap in the C
   plugin. */
/* changing dyadic covariates (RSiena varDyadCovar): the n attribute columns of the matrix (column i = row i) are time-varying: column nextattr + i holds
   row i of the period matrices, one frame column per period */
void SaomDycTVCfg(struct SaomNativeConfig scalar cfg, class SaomTermData scalar td, real scalar nextattr) {
	real scalar n, P, i, pd
	real matrix blk
	n = rows(td.edgecovmat)
	P = cols(td.edgecovpd) / n
	for (i=1; i<=n; i++) {
		blk = J(n, P, 0)
		for (pd=1; pd<=P; pd++) blk[., pd] = td.edgecovpd[i, ((pd-1)*n+1)..(pd*n)]'
		cfg.tvcol = (cfg.tvcol, nextattr + i)
		cfg.tvmat = (cols(cfg.tvmat)==0 ? blk : (cfg.tvmat, blk))
	}
}
struct SaomNativeConfig scalar SaomNativeSetup(class SaomModel scalar M){
	struct SaomNativeConfig scalar cfg
	class SaomTermData scalar tdt
	real scalar needv80
	real scalar t, nextattr, subA, subB, subC, si, hassimcov, needv9, needv10, needv12, needv13, needv14, needv15, needv16, needv22, needv23, needv24, needv29, needv30, needv31, needv32, needv33, needv34, needv39, needv40, needv41, needv45, needv46, needv49
	string scalar nm, nmb
	string rowvector nms

	hassimcov = 0
	needv13 = 0
	needv14 = 0
	needv15 = 0
	needv16 = 0
	needv22 = 0
	needv23 = 0
	needv24 = 0
	needv29 = 0
	needv30 = 0
	needv31 = 0
	needv32 = 0
	needv33 = 0
	needv34 = 0
	needv39 = 0
	needv40 = 0
	needv41 = 0
	needv45 = 0
	needv46 = 0
	needv80 = 0
	needv49 = 0
	needv9 = 0
	needv10 = 0
	needv12 = 0
	cfg.needv11 = 0
	cfg.whynot = ""
	cfg.fntype = J(1, M.nterms, 0)
	cfg.structpairs = J(0, 2, 0)
	cfg.termcodes = J(1, M.nterms, 0)
	cfg.attridx = J(1, M.nterms, 0)
	cfg.p1 = J(1, M.nterms, 0)
	cfg.attrmat = J(0, 0, 0)	// built up column by column below, one per attribute-needing term
	cfg.tvcol = J(1, 0, 0)
	cfg.tvmat = J(0, 0, 0)
	cfg.eligible = 1
	nextattr = 0

	for (t=1; t<=M.nterms; t++) {
		nm = M.names[t]
		nmb = nm
		if (_saom_covsplit_base(nm) != "") {
			// the endowment/creation terms of a covariate effect: the base effect gated by the direction of the change
			nmb = _saom_covsplit_base(nm)
			cfg.needv11 = 1
			needv14 = 1
		}
		if (substr(nm, 1, 4) == "nat_" | substr(nm, 1, 5) == "natb_") {
			tdt = *M.td[t]
			cfg.termcodes[t] = tdt.levels[1]
			cfg.p1[t] = tdt.decay
			if (tdt.levels[2] == 2) {
				// protocol 80: two-mode, the mirror map of the events travels as an attribute column; the plugin finds the live behavior itself
				cfg.termcodes[t] = cfg.termcodes[t] + 5000
				nextattr++
				cfg.attridx[t] = nextattr
				cfg.attrmat = (cols(cfg.attrmat)==0 ? tdt.levels[4..rows(tdt.levels)] : (cfg.attrmat, tdt.levels[4..rows(tdt.levels)]))
				needv80 = 1
			}
			else if (tdt.levels[2] != 0) {
				cfg.termcodes[t] = cfg.termcodes[t] + 1000
				cfg.attridx[t] = 0
			}
			else if (rows(tdt.edgecovmat) > 0) {
				// protocol 49: the dyadic matrix as n attribute columns (column i = row i)
				cfg.attridx[t] = nextattr + 1
				cfg.attrmat = (cols(cfg.attrmat)==0 ? tdt.edgecovmat' : (cfg.attrmat, tdt.edgecovmat'))
				if (cols(tdt.edgecovpd) > 0) SaomDycTVCfg(cfg, tdt, nextattr)
				nextattr = nextattr + rows(tdt.edgecovmat)
				needv49 = 1
			}
			else {
				nextattr++
				cfg.attridx[t] = nextattr
				cfg.attrmat = (cols(cfg.attrmat)==0 ? tdt.attr : (cfg.attrmat, tdt.attr))
				if (rows(tdt.attrpd) > 0) {
					cfg.tvcol = (cfg.tvcol, nextattr)
					cfg.tvmat = (cols(cfg.tvmat)==0 ? tdt.attrpd : (cfg.tvmat, tdt.attrpd))
				}
			}
			needv46 = 1
		}
		else if (substr(nm, 1, 3) == "bv_") {
			cfg.termcodes[t] = _saom_bvcode(substr(nm, 4, .)) + 1000
			tdt = *M.td[t]
			cfg.attridx[t] = 0
			cfg.p1[t] = tdt.decay
			needv45 = 1
		}
		else if (nm == "outdegree") cfg.termcodes[t] = 1
		// protocol 11: the endowment/creation terms are outdegree or
		// reciprocity gated by their function type (cfg.fntype, set by the
		// estimator from its own fntype list)
		else if (nm == "transtiesendow" | nm == "transtiescreation") {
			cfg.termcodes[t] = 27
			cfg.needv11 = 1
			needv14 = 1
		}
		else if (nm == "cycle4endow" | nm == "cycle4creation") {
			cfg.termcodes[t] = 21
			cfg.needv11 = 1
			needv14 = 1
		}
		else if (nm == "transtripendow" | nm == "transtripcreation" | nm == "cycle3endow" | nm == "cycle3creation" | ///
			nm == "transmedtripendow" | nm == "transmedtripcreation" | nm == "transrectripendow" | nm == "transrectripcreation") {
			cfg.termcodes[t] = (substr(nm, 1, 9) == "transtrip" ? 11 : (substr(nm, 1, 6) == "cycle3" ? 12 : (substr(nm, 1, 12) == "transmedtrip" ? 23 : 16)))
			cfg.needv11 = 1
			needv14 = 1
		}
		else if (nm == "absdiffx" | nm == "egoxaltx") {
			cfg.termcodes[t] = (nm == "absdiffx" ? 42 : 43)
			tdt = *M.td[t]
			nextattr++
			cfg.attridx[t] = nextattr
			cfg.attrmat = (cols(cfg.attrmat)==0 ? tdt.attr : (cfg.attrmat, tdt.attr))
			if (rows(tdt.attrpd) > 0) {
				cfg.tvcol = (cfg.tvcol, nextattr)
				cfg.tvmat = (cols(cfg.tvmat)==0 ? tdt.attrpd : (cfg.tvmat, tdt.attrpd))
			}
			needv16 = 1
			if (_saom_cov_masked(tdt, nm, rows(tdt.attr))) {
				// protocol 24: missing covariate values - the mask rides in the next attribute slot
				cfg.termcodes[t] = cfg.termcodes[t] + 100
				nextattr++
				cfg.attrmat = (cfg.attrmat, tdt.levels)
				needv24 = 1
			}
		}
		else if (nm == "diffx" | nm == "higher" | nm == "egosqx" | nm == "altsqx" | nm == "samexrecip" | nm == "simrecipx") {
			cfg.termcodes[t] = (nm == "diffx" ? 48 : (nm == "higher" ? 49 : (nm == "egosqx" ? 50 : (nm == "altsqx" ? 51 : (nm == "samexrecip" ? 52 : 53)))))
			tdt = *M.td[t]
			nextattr++
			cfg.attridx[t] = nextattr
			if (nm == "simrecipx") {
				cfg.attrmat = (cols(cfg.attrmat)==0 ? tdt.attr / tdt.decay : (cfg.attrmat, tdt.attr / tdt.decay))
				cfg.p1[t] = tdt.center
			}
			else cfg.attrmat = (cols(cfg.attrmat)==0 ? tdt.attr : (cfg.attrmat, tdt.attr))
			if (rows(tdt.attrpd) > 0) {
				cfg.tvcol = (cfg.tvcol, nextattr)
				cfg.tvmat = (cols(cfg.tvmat)==0 ? tdt.attrpd : (cfg.tvmat, tdt.attrpd))
			}
			needv23 = 1
			if (_saom_cov_masked(tdt, nm, rows(tdt.attr))) {
				cfg.termcodes[t] = cfg.termcodes[t] + 100
				nextattr++
				cfg.attrmat = (cfg.attrmat, tdt.levels)
				needv24 = 1
			}
		}
		else if (nm == "samextranstrip" | nm == "diffxtranstrip" | nm == "simxtranstrip" | nm == "homxtranstrip" | nm == "samexoutact" | nm == "diffxoutact" | nm == "samexreciact" | nm == "diffxreciact" | nm == "homxoutact" | nm == "altxoutact" | nm == "inpopx" | nm == "outpopx" | nm == "inactx" | nm == "outactx" | nm == "samexinpop" | nm == "diffxinpop") {
			cfg.termcodes[t] = 165 + (nm == "samextranstrip" ? 0 : (nm == "diffxtranstrip" ? 1 : (nm == "simxtranstrip" ? 2 : (nm == "homxtranstrip" ? 3 : (nm == "samexoutact" ? 4 : (nm == "diffxoutact" ? 5 : (nm == "samexreciact" ? 6 : (nm == "diffxreciact" ? 7 : (nm == "homxoutact" ? 8 : (nm == "altxoutact" ? 9 : (nm == "inpopx" ? 10 : (nm == "outpopx" ? 11 : (nm == "inactx" ? 12 : (nm == "outactx" ? 13 : (nm == "samexinpop" ? 14 : 15)))))))))))))))
			tdt = *M.td[t]
			nextattr++
			cfg.attridx[t] = nextattr
			cfg.attrmat = (cols(cfg.attrmat)==0 ? tdt.attr : (cfg.attrmat, tdt.attr))
			if (rows(tdt.attrpd) > 0) {
				cfg.tvcol = (cfg.tvcol, nextattr)
				cfg.tvmat = (cols(cfg.tvmat)==0 ? tdt.attrpd : (cfg.tvmat, tdt.attrpd))
			}
			if (nm == "simxtranstrip") cfg.p1[t] = tdt.center
			needv39 = 1
		}
		else if (nm == "inpopc" | nm == "outpopc" | nm == "outactc" | nm == "inactc" | nm == "degplus" | nm == "degplusc" | nm == "avdeg" | nm == "transtriads") {
			cfg.termcodes[t] = 181 + (nm == "inpopc" ? 0 : (nm == "outpopc" ? 1 : (nm == "outactc" ? 2 : (nm == "inactc" ? 3 : (nm == "degplus" ? 4 : (nm == "degplusc" ? 5 : (nm == "avdeg" ? 6 : 7)))))))
			tdt = *M.td[t]
			cfg.p1[t] = tdt.decay
			needv40 = 1
		}
		else if (nm == "egoplusaltsqx" | nm == "diffsqx" | nm == "egodiffx" | nm == "althigheregox" | nm == "unequalx" | nm == "egolthresholdx" | nm == "egorthresholdx" | nm == "altlthresholdx" | nm == "altrthresholdx" | nm == "degabsdiffx" | nm == "degposdiffx" | nm == "degnegdiffx") {
			cfg.termcodes[t] = 189 + (nm == "egoplusaltsqx" ? 0 : (nm == "diffsqx" ? 1 : (nm == "egodiffx" ? 2 : (nm == "althigheregox" ? 3 : (nm == "unequalx" ? 4 : (nm == "egolthresholdx" ? 5 : (nm == "egorthresholdx" ? 6 : (nm == "altlthresholdx" ? 7 : (nm == "altrthresholdx" ? 8 : (nm == "degabsdiffx" ? 9 : (nm == "degposdiffx" ? 10 : 11)))))))))))
			tdt = *M.td[t]
			nextattr++
			cfg.attridx[t] = nextattr
			cfg.attrmat = (cols(cfg.attrmat)==0 ? tdt.attr : (cfg.attrmat, tdt.attr))
			if (rows(tdt.attrpd) > 0) {
				cfg.tvcol = (cfg.tvcol, nextattr)
				cfg.tvmat = (cols(cfg.tvmat)==0 ? tdt.attrpd : (cfg.tvmat, tdt.attrpd))
			}
			cfg.p1[t] = tdt.decay
			needv41 = 1
		}
		else if (nm == "dyadcov" | nm == "dyadcovrecip") {
			// protocol 15: the n x n matrix goes to the plugin as n attribute columns (column i = row i)
			cfg.termcodes[t] = (nm == "dyadcov" ? 40 : 41)
			tdt = *M.td[t]
			cfg.attridx[t] = nextattr + 1
			cfg.attrmat = (cols(cfg.attrmat)==0 ? tdt.edgecovmat' : (cfg.attrmat, tdt.edgecovmat'))
			if (cols(tdt.edgecovpd) > 0) SaomDycTVCfg(cfg, tdt, nextattr)
			nextattr = nextattr + rows(tdt.edgecovmat)
			needv15 = 1
		}
		else if (nm == "balanceendow" | nm == "balancecreation") {
			cfg.termcodes[t] = 28
			tdt = *M.td[t]
			cfg.p1[t] = tdt.decay
			cfg.needv11 = 1
			needv14 = 1
		}
		else if (nm == "gwespendow" | nm == "gwespcreation") {
			cfg.termcodes[t] = 26
			tdt = *M.td[t]
			cfg.p1[t] = tdt.decay
			cfg.needv11 = 1
			needv14 = 1
		}
		else if (nm == "outdegreeendow" | nm == "outdegreecreation") {
			cfg.termcodes[t] = 1
			cfg.needv11 = 1
		}
		else if (nm == "reciprocityendow" | nm == "reciprocitycreation") {
			cfg.termcodes[t] = 2
			cfg.needv11 = 1
		}
		else if (nm == "reciprocity") cfg.termcodes[t] = 2
		else if (nmb == "nodematch") {
			cfg.termcodes[t] = 3
			tdt = *M.td[t]
			nextattr++
			cfg.attridx[t] = nextattr
			cfg.attrmat = (cols(cfg.attrmat)==0 ? tdt.attr : (cfg.attrmat, tdt.attr))
			if (rows(tdt.attrpd) > 0) {
				cfg.tvcol = (cfg.tvcol, nextattr)
				cfg.tvmat = (cols(cfg.tvmat)==0 ? tdt.attrpd : (cfg.tvmat, tdt.attrpd))
			}
			if (_saom_cov_masked(tdt, nm, rows(tdt.attr))) {
				// protocol 13: missing covariate values - the mask rides in the next attribute slot
				cfg.termcodes[t] = 35
				nextattr++
				cfg.attrmat = (cfg.attrmat, tdt.levels)
				needv13 = 1
			}
		}
		else if (nmb == "nodecov") {
			cfg.termcodes[t] = 4
			tdt = *M.td[t]
			nextattr++
			cfg.attridx[t] = nextattr
			cfg.attrmat = (cols(cfg.attrmat)==0 ? tdt.attr : (cfg.attrmat, tdt.attr))
			if (rows(tdt.attrpd) > 0) {
				cfg.tvcol = (cfg.tvcol, nextattr)
				cfg.tvmat = (cols(cfg.tvmat)==0 ? tdt.attrpd : (cfg.tvmat, tdt.attrpd))
			}
			if (_saom_cov_masked(tdt, nm, rows(tdt.attr))) {
				// protocol 13: missing covariate values - the mask rides in the next attribute slot
				cfg.termcodes[t] = 36
				nextattr++
				cfg.attrmat = (cfg.attrmat, tdt.levels)
				needv13 = 1
			}
		}
		else if (nmb == "nodeicov") {
			cfg.termcodes[t] = 5
			tdt = *M.td[t]
			nextattr++
			cfg.attridx[t] = nextattr
			cfg.attrmat = (cols(cfg.attrmat)==0 ? tdt.attr : (cfg.attrmat, tdt.attr))
			if (rows(tdt.attrpd) > 0) {
				cfg.tvcol = (cfg.tvcol, nextattr)
				cfg.tvmat = (cols(cfg.tvmat)==0 ? tdt.attrpd : (cfg.tvmat, tdt.attrpd))
			}
			if (_saom_cov_masked(tdt, nm, rows(tdt.attr))) {
				// protocol 13: missing covariate values - the mask rides in the next attribute slot
				cfg.termcodes[t] = 37
				nextattr++
				cfg.attrmat = (cfg.attrmat, tdt.levels)
				needv13 = 1
			}
		}
		else if (nmb == "nodeocov") {
			cfg.termcodes[t] = 6
			tdt = *M.td[t]
			nextattr++
			cfg.attridx[t] = nextattr
			cfg.attrmat = (cols(cfg.attrmat)==0 ? tdt.attr : (cfg.attrmat, tdt.attr))
			if (rows(tdt.attrpd) > 0) {
				cfg.tvcol = (cfg.tvcol, nextattr)
				cfg.tvmat = (cols(cfg.tvmat)==0 ? tdt.attrpd : (cfg.tvmat, tdt.attrpd))
			}
			if (_saom_cov_masked(tdt, nm, rows(tdt.attr))) {
				// protocol 13: missing covariate values - the mask rides in the next attribute slot
				cfg.termcodes[t] = 38
				nextattr++
				cfg.attrmat = (cfg.attrmat, tdt.levels)
				needv13 = 1
			}
		}
		else if (_saom_degfun_code(nm) > 0) {
			// protocol 30: RSiena's functions of the outdegree with their parameter c; protocol 31: the reciprocated-degree effects
			cfg.termcodes[t] = _saom_degfun_code(nm)
			tdt = *M.td[t]
			cfg.p1[t] = tdt.decay
			needv30 = 1
			if (cfg.termcodes[t] >= 59) needv31 = 1
			if (cfg.termcodes[t] >= 63) needv32 = 1
			if (cfg.termcodes[t] >= 66) needv33 = 1
		}
		else if (_saom_degsplit_code(nm) > 0) {
			// endowment / creation roles of the degree effects: the base effect's plugin code, gated by cfg.fntype
			cfg.termcodes[t] = _saom_degsplit_code(nm)
			cfg.needv11 = 1
			needv14 = 1
			if (cfg.termcodes[t] >= 44) needv22 = 1
			needv29 = 1
		}
		else if (nm == "indegpopularity") cfg.termcodes[t] = 7
		else if (nm == "inpop") {
			cfg.termcodes[t] = 44
			needv22 = 1
		}
		else if (nm == "outpoplin") {
			cfg.termcodes[t] = 45
			needv22 = 1
		}
		else if (nm == "inactlin") {
			cfg.termcodes[t] = 46
			needv22 = 1
		}
		else if (nm == "outactsqrt") {
			cfg.termcodes[t] = 47
			needv22 = 1
		}
		else if (nm == "outactivity") cfg.termcodes[t] = 8
		else if (nm == "outpopularity") cfg.termcodes[t] = 9
		else if (nm == "inactivity") cfg.termcodes[t] = 10
		else if (nm == "transtrip") cfg.termcodes[t] = 11
		else if (nm == "cycle3") cfg.termcodes[t] = 12
		else if (nmb == "simcov") {
			// protocol 9: the plugin gets x / range and the similarity
			// mean, d = 1 - |a_i - a_j| - p1
			cfg.termcodes[t] = 13
			tdt = *M.td[t]
			nextattr++
			cfg.attridx[t] = nextattr
			cfg.attrmat = (cols(cfg.attrmat)==0 ? tdt.attr / tdt.decay : (cfg.attrmat, tdt.attr / tdt.decay))
			if (rows(tdt.attrpd) > 0) {
				cfg.tvcol = (cfg.tvcol, nextattr)
				cfg.tvmat = (cols(cfg.tvmat)==0 ? tdt.attrpd / tdt.decay : (cfg.tvmat, tdt.attrpd / tdt.decay))
			}
			cfg.p1[t] = _saom_center0(tdt)
			hassimcov = 1
			if (_saom_cov_masked(tdt, nm, rows(tdt.attr))) {
				cfg.termcodes[t] = 39
				nextattr++
				cfg.attrmat = (cfg.attrmat, tdt.levels)
				needv13 = 1
			}
		}
		else if (nm == "behegox" | nm == "behaltx" | nm == "behegoplusalt") {
			// protocol 34: the dependent behavior as the covariate; p1 = its overall mean, the plugin supplies the live behavior values
			cfg.termcodes[t] = (nm == "behegox" ? 73 : (nm == "behaltx" ? 74 : 75))
			tdt = *M.td[t]
			cfg.p1[t] = tdt.center
			needv34 = 1
		}
		else if (nm == "behsim") {
			// TERMCODE_BEHSIM (native/saom_sim.c): the plugin supplies the
			// behavior values itself (its own live behavior array), so no
			// attribute column; p1 carries the similarity mean, the range
			// comes from the behavior block of the wire protocol.
			cfg.termcodes[t] = 31
			tdt = *M.td[t]
			cfg.p1[t] = tdt.center
		}
		else if (nm == "isolatenet") cfg.termcodes[t] = 14
		else if (nm == "outiso") cfg.termcodes[t] = 15
		else if (nm == "transrectrip") cfg.termcodes[t] = 16
		else if (nm == "outoutass") cfg.termcodes[t] = 17
		else if (nm == "ininass") cfg.termcodes[t] = 18
		else if (nm == "outinass") cfg.termcodes[t] = 19
		else if (nm == "inoutass") cfg.termcodes[t] = 20
		else if (nm == "cycle4") cfg.termcodes[t] = 21
		else if (nm == "transmedtrip") cfg.termcodes[t] = 23
		else if (nm == "antiiniso") cfg.termcodes[t] = 24
		else if (nm == "antiiniso2") cfg.termcodes[t] = 25
		else if (nm == "in3plus") cfg.termcodes[t] = 29
		else if (nm == "antiiso" | nm == "isolatepop") {
			// protocol 9 (2026-10-01; before, these two ran in Mata)
			cfg.termcodes[t] = (nm == "antiiso" ? 32 : 33)
			needv9 = 1
		}
		else if (nm == "gwesp") {
			cfg.termcodes[t] = 26
			tdt = *M.td[t]
			cfg.p1[t] = tdt.decay
		}
		else if (nm == "transties") cfg.termcodes[t] = 27
		else if (nm == "balance") {
			cfg.termcodes[t] = 28
			tdt = *M.td[t]
			cfg.p1[t] = tdt.decay
		}
		else if (nm == "interact") {
			// TERMCODE_INTERACT2 (native/saom_sim.c's own #define comment
			// has the full design account): attridx/p1 are REPURPOSED here
			// to carry the two component effects' own 1-based TERM-INSTANCE
			// indices (into this SAME model's own termcodes[]/attridx[]/p1[]
			// arrays), not an attrmat column index/decay value - resolved by
			// NAME (td.sptype's own "nameA|nameB", see
			// stat_saom_interact()'s own header comment) against every
			// OTHER already-registered term in this model. Requires both
			// component names to already be registered as their own
			// main-effect terms BEFORE the interaction term itself -
			// enforced at the Stata/Mata layer (nwsaom.ado always adds an
			// interact()'s own two components first) - eligible=0 (falls
			// back to the fully-certified Mata path) if either name cannot
			// be found, rather than ever guessing.
			tdt = *M.td[t]
			nms = tokens(tdt.sptype, "|")
			if (cols(nms) > 3) {
				// three-way interact(): TERMCODE_INTERACT3 (protocol 11),
				// components A in attridx, B and C in p1 = B + 1000*C
				subA = 0
				subB = 0
				subC = 0
				if (rows(tdt.levels) >= 6) {
					subA = tdt.levels[4]
					subB = tdt.levels[5]
					subC = tdt.levels[6]
				}
				if (subA == 0 | subB == 0 | subC == 0) {
					cfg.eligible = 0
					if (cfg.whynot == "") cfg.whynot = "three-way interact() registered before 2026-10-01"
				}
				else {
					cfg.termcodes[t] = 34
					cfg.attridx[t] = subA
					cfg.p1[t] = subB + 1000 * subC
					cfg.needv11 = 1
					needv12 = 1
				}
			}
			else {
				subA = 0
				subB = 0
				// component instances recorded by SaomBuildInteractTd()
				// (td.levels = decays, then instance indices)
				if (rows(tdt.levels) >= 4) {
					subA = tdt.levels[3]
					subB = tdt.levels[4]
				}
				else {
					for (si=1; si<=M.nterms; si++) {
						if (si == t) continue
						if (M.names[si] == nms[1] & subA == 0) subA = si
						if (M.names[si] == nms[3] & subB == 0) subB = si
					}
				}
				if (subA == 0 | subB == 0) {
					cfg.eligible = 0
					if (cfg.whynot == "") cfg.whynot = "interact() component not found"
				}
				else {
					cfg.termcodes[t] = 30
					cfg.attridx[t] = subA
					cfg.p1[t] = subB
					// the withdrawal sign of an interaction is right from
					// protocol 10 on
					needv10 = 1
					needv12 = 1
				}
			}
		}
		else {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "effect " + nm
		}
	}
	// the plugin's fixed limits (native/saom_sim.c MAXTERMS 32, MAXATTR 24
	// with one slot kept for behsim); larger models run in Mata
	// the plugin's limits (native/saom_sim.c MAXTERMS 256, MAXATTR 128 with
	// one slot kept for behsim; protocol 11, before: 32 and 24)
	// (protocol 15: MAXATTR 1024 - a dyadic covariate takes one array per actor, so dyadcov() works natively up to about 1000 actors)
	if (M.nterms > 256 | cols(cfg.attrmat) > 1023) {
		cfg.eligible = 0
		if (cfg.whynot == "") cfg.whynot = "more than 256 effects or 1023 covariate arrays (a dyadic covariate takes one array per actor)"
	}
	if (M.nterms > 32 | cols(cfg.attrmat) > 23) cfg.needv11 = 1
	if (cfg.eligible & cfg.needv11) {
		if (SaomNativePluginVersion() < 11) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 11 (endowment/creation, three-way interact(), or a large model)"
		}
	}
	// protocol 12: RSiena's interaction statistic with ego effects
	// (NetworkInteractionEffect::egoStatistic()) and the degree effects'
	// tie statistics
	if (cfg.eligible & needv12) {
		if (SaomNativePluginVersion() < 12) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 12 (interact())"
		}
	}
	if (cfg.eligible & needv34) {
		if (SaomNativePluginVersion() < 34) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 34 (egoX/altX of the dependent behavior)"
		}
	}
	if (cfg.eligible & needv33) {
		if (SaomNativePluginVersion() < 33) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 33 (gwesp variants, nbrDist2)"
		}
	}
	if (cfg.eligible & needv32) {
		if (SaomNativePluginVersion() < 32) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 32 (gwdsp, betweenness)"
		}
	}
	if (cfg.eligible & needv31) {
		if (SaomNativePluginVersion() < 31) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 31 (reciPop, reciAct)"
		}
	}
	if (cfg.eligible & needv30) {
		if (SaomNativePluginVersion() < 30) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 30 (outTrunc, outMore, outThreshold, outInv, outSqInv)"
		}
	}
	if (cfg.eligible & needv29) {
		if (SaomNativePluginVersion() < 29) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 29 (endowment/creation of the degree effects)"
		}
	}
	if (cfg.eligible & needv24) {
		if (SaomNativePluginVersion() < 24) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 24 (missing values in the covariate variants)"
		}
	}
	if (cfg.eligible & needv49) {
		if (SaomNativePluginVersion() < 49) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 49 (network effects of a dyadic covariate)"
		}
	}
	if (cfg.eligible & needv80) {
		if (SaomNativePluginVersion() < 80) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 80 (two-mode networks with the behavior as covariate of crossXOutAct / avGroupEgoX / totGroupEgoX)"
		}
	}
	if (cfg.eligible & needv46) {
		if (SaomNativePluginVersion() < 46) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 46 (native-only network effects)"
		}
	}
	if (cfg.eligible & needv45) {
		if (SaomNativePluginVersion() < 45) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 45 (network effects with the behavior as covariate)"
		}
	}
	if (cfg.eligible & needv41) {
		if (SaomNativePluginVersion() < 41) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 41 (covariate threshold / contrast effects)"
		}
	}
	if (cfg.eligible & needv40) {
		if (SaomNativePluginVersion() < 40) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 40 (centred / combined degree effects, avDeg, transTriads)"
		}
	}
	if (cfg.eligible & needv39) {
		if (SaomNativePluginVersion() < 39) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 39 (covariate x triad/popularity/activity effects)"
		}
	}
	if (cfg.eligible & needv23) {
		if (SaomNativePluginVersion() < 23) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 23 (diffx, higher, egosqx, altsqx, samexrecip, simrecipx)"
		}
	}
	if (cfg.eligible & needv22) {
		if (SaomNativePluginVersion() < 22) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 22 (inpop, outpop, inact, outactsqrt)"
		}
	}
	if (cfg.eligible & needv16) {
		if (SaomNativePluginVersion() < 16) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 16 (absdiffx, egoxaltx)"
		}
	}
	if (cfg.eligible & needv15) {
		if (SaomNativePluginVersion() < 15) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 15 (dyadic covariates)"
		}
	}
	if (cfg.eligible & needv14) {
		if (SaomNativePluginVersion() < 14) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 14 (endowment/creation of transTies)"
		}
	}
	if (cfg.eligible & needv13) {
		if (SaomNativePluginVersion() < 13) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 13 (missing covariate values)"
		}
	}
	// before protocol 9 the limits were 16 terms and 7 attribute arrays
	if (cfg.eligible & needv10) {
		if (SaomNativePluginVersion() < 10) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 10 (interact())"
		}
	}
	if (cfg.eligible & (M.nterms > 16 | cols(cfg.attrmat) > 7 | hassimcov | needv9)) {
		if (SaomNativePluginVersion() < 9) {
			cfg.eligible = 0
			if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 9 (simx(), antiiso, isolatepop, or more than 16 effects)"
		}
	}
	// protocol 157: network effects with behavior 2, 3, ... as the covariate (term code + 100000 times the slot selector)
	for (t=1; t<=M.nterms; t++) {
		nextattr = _saom_dynsel(M, t)
		if (nextattr > 0) {
			cfg.termcodes[t] = cfg.termcodes[t] + 100000 * nextattr
			if (cfg.eligible & SaomNativePluginVersion() < 157) {
				cfg.eligible = 0
				if (cfg.whynot == "") cfg.whynot = "plugin older than protocol 157 (network effects of a later behavior)"
			}
		}
	}
	return(cfg)
}

/* Behavior-side counterpart to SaomNativeSetup() (harmonisation unit
   26) - ALL four v1 behavior effects (linear/quadratic/avalt/avsim)
   have native coverage from the start (native/saom_sim.c's own
   TERMCODE_BEH_* dispatch), unlike the network side's own gradual
   13-of-many rollout, since there are only ever four of them.

   Harmonisation unit 28: endowment/creation-type terms (fntype!=0,
   SaomBehaviorModel::full_change()'s own header comment) are NOT
   natively covered - the C plugin's own saom_beh_change_term()
   dispatch has no concept of direction-gating by type, so a term with
   fntype!=0 unconditionally flips cfg.eligible=0 regardless of its own
   NAME already being recognized, forcing the fully-certified Mata
   fallback for the WHOLE model (never a silent partial/wrong native
   run that would ignore the gating). */
struct SaomBehaviorNativeConfig scalar SaomBehaviorNativeSetup(class SaomBehaviorModel scalar Mbeh){
	struct SaomBehaviorNativeConfig scalar cfg
	real scalar t
	string scalar nm

	cfg.termcodes = J(1, Mbeh.nterms, 0)
	cfg.fntype = J(1, Mbeh.nterms, 0)
	cfg.eligible = 1
	cfg.needv35 = 0
	cfg.needv154 = 0
	cfg.needv36 = 0
	cfg.needv43 = 0
	cfg.needv169 = 0
	for (t=1; t<=Mbeh.nterms; t++) {
		nm = Mbeh.names[t]
		// protocol 11: endowment/creation terms are the eval term gated by
		// the direction of the change (the caller checks the version)
		cfg.fntype[t] = Mbeh.fntype[t]
		if (strpos(nm, "_endow")) nm = subinstr(nm, "_endow", "")
		if (strpos(nm, "_creation")) nm = subinstr(nm, "_creation", "")
		if (nm == "linear") cfg.termcodes[t] = 101
		else if (nm == "quadratic") {
			cfg.termcodes[t] = 102
			cfg.needv154 = 1
		}
		else if (nm == "avalt") cfg.termcodes[t] = 103
		else if (nm == "avsim") cfg.termcodes[t] = 104
		else if (substr(nm, 1, 3) == "bn_") {
			cfg.termcodes[t] = strtoreal(substr(substr(nm, 4, .), 1, strpos(substr(nm, 4, .), "_") - 1))
			if (cfg.fntype[t] != 0) cfg.eligible = 0
			cfg.needv43 = 1
			if (cfg.termcodes[t] >= 5000000) cfg.needv169 = 1
		}
		else if (_sb_bsparse(nm)[1] >= 0) {
			cfg.termcodes[t] = 300 + 16 * _sb_bsparse(nm)[1] + _sb_bsparse(nm)[2] - 1
			if (cfg.fntype[t] != 0) cfg.eligible = 0
			cfg.needv43 = 1
		}
		else if (substr(nm, 1, 6) == "effcov" & strtoreal(substr(nm, 7, .)) >= 1 & strtoreal(substr(nm, 7, .)) <= 8) {
			cfg.termcodes[t] = 124 + strtoreal(substr(nm, 7, .))
			if (cfg.fntype[t] != 0) cfg.eligible = 0
			cfg.needv36 = 1
		}
		else if (_sb_xaltparse(nm)[1] >= 0) {
			cfg.termcodes[t] = 133 + 8 * _sb_xaltparse(nm)[1] + _sb_xaltparse(nm)[2] - 1
			if (cfg.fntype[t] != 0) cfg.eligible = 0
			cfg.needv36 = 1
		}
		else if (_sb_newcode(nm) > 0) {
			cfg.termcodes[t] = _sb_newcode(nm)
			if (cfg.fntype[t] != 0) cfg.eligible = 0
			cfg.needv35 = 1
			if (cfg.termcodes[t] >= 820) cfg.needv43 = 1
		}
		else cfg.eligible = 0
	}
	return(cfg)
}

/*
   Native counterpart to SaomSimulateIntervalCounted() - same contract
   (mutates G in place to the simulated end-of-interval network, returns
   total ministep opportunities, accepted-change count and, from plugin
   protocol 5, the end-vs-start distance `netdist')
   - but the entire simulation loop runs inside ONE `plugin call` to
   native/saom_sim.c, never crossing
   the Mata/native boundary per ministep (see saom_sim.c's own header
   and the development notes' "Native backend" section). Callers
   MUST check cfg.eligible (from SaomNativeSetup()) first - this
   function does not re-derive eligibility itself, matching
   ErgmNativeSampleCore()'s own established contract.

   Frame/wire-protocol details (dedicated frame, v1/v2 edge-list
   columns, attribute columns, argstr layout) directly mirror
   ErgmNativeSampleCore() (unw_ergm.do) - same pattern, independent
   frame name ("__saom_native", never "__ergm_native") and independent
   plugin program name ("saomnativesim", never "ergmnativemcmc") so the
   two initiatives' native calls cannot collide even if both run in the
   same Stata session.
*/
/* _SaomFrameLayoutOK(): whether the current frame (__saom_native) has
   exactly the variables a native call needs, in order: v1 v2 a1..aK
   [vbeh] [mv1 mv2 missbeh] [present]. The names are compared, not only
   the count: a coev frame and a network frame can have the same number
   of variables. */
real scalar _SaomFrameLayoutOK(real scalar nattr, real scalar beh, real scalar hasmiss, real scalar haspres, | real scalar hasst, real scalar nrc) {
	string rowvector want
	real scalar i
	want = ("v1", "v2")
	for (i=1; i<=nattr; i++) want = want, "a" + strofreal(i)
	if (beh) want = want, "vbeh"
	if (hasmiss) want = want, ("mv1", "mv2", "missbeh")
	if (haspres) want = want, "present"
	if (args() >= 5) if (hasst) want = want, ("st_i", "st_j")
	if (args() >= 6) for (i=1; i<=nrc; i++) want = want, "rc" + strofreal(i)
	if (st_nvar() != cols(want)) return(0)
	for (i=1; i<=cols(want); i++) if (st_varname(i) != want[i]) return(0)
	return(1)
}

/* SaomTrailer11(): the protocol-11 model trailer of the plugin's wire
   string (native/saom_sim.c parse_model_trailer11()): endowment/creation
   codes of the network and behavior terms, and the structural dyads.
   Older plugins ignore it (the model is then not sent to them: see the
   version checks in the estimators). */
string scalar SaomTrailer11(struct SaomNativeConfig scalar cfg, real scalar nterms, real rowvector behfntype, | real scalar inframe) {
	string scalar s
	real rowvector fn
	real scalar i, hasfn

	fn = J(1, nterms, 0)
	if (cols(cfg.fntype) == nterms) fn = cfg.fntype
	hasfn = any(fn :!= 0)
	if (cols(behfntype) > 0) hasfn = hasfn | any(behfntype :!= 0)
	if (hasfn) {
		s = " 1"
		for (i=1; i<=nterms; i++) s = s + " " + strofreal(fn[i])
		for (i=1; i<=cols(behfntype); i++) s = s + " " + strofreal(behfntype[i])
	}
	else s = " 0"
	if (args() >= 4) if (inframe & rows(cfg.structpairs) > 0) {
		// protocol 20: many structural dyads travel in the batch frame (the argument string is limited)
		return(s + " " + strofreal(-rows(cfg.structpairs)))
	}
	s = s + " " + strofreal(rows(cfg.structpairs))
	for (i=1; i<=rows(cfg.structpairs); i++) s = s + " " + strofreal(cfg.structpairs[i,1]) + " " + strofreal(cfg.structpairs[i,2])
	return(s)
}

struct SaomCountedResult scalar SaomSimulateIntervalNative(class SaomGraph scalar G, class SaomModel scalar M,
	struct SaomNativeConfig scalar cfg, real rowvector theta, real scalar rate, real scalar rebuild_g,
	real scalar want_score, | real matrix missDyads, real colvector present, real scalar symtype,
	real matrix ratecovattr, real rowvector ratecoef, real scalar condtarget){

	struct SaomCountedResult scalar res
	real matrix ties, newties
	real scalar n, nties, nattr, i, k, rngseed, nties_out, __junk, neededrows, neededvars, hasmiss, nmissdyads, haspresentNet, symtypearg, hasratecov, iscondnat, hasst, rcdata
	string scalar origframe, argstr, cmd, attrvarlist
	string rowvector attrvarnames

	// symtype (undirected/symmetric relations, native-first): a 10th,
	// backward-compatible optional trailing arg, matching missDyads'/
	// present's own established "args()-gated, every pre-existing caller
	// omits it" convention in this same function - see native/saom_sim.c's
	// own header comment on the wire-protocol field this feeds.
	symtypearg = (args() >= 10) ? symtype : 0

	// ratecov (covariate-dependent rate, native-first per direct
	// instruction): TWO more trailing args, 11th/12th. CONTENT-based
	// gating (rows(ratecovattr)>0), not arg-count-based - this file's own
	// established, hard-learned fix for the identical class of bug
	// symtype's own header comment already documents (a later caller
	// needing to reach a MORE-trailing argument, without genuinely
	// wanting this one, would otherwise still have to supply SOME
	// placeholder for ratecovattr/ratecoef to get there - args()>=12
	// alone would wrongly read as hasratecov=true for that caller too).
	// hasratecov = number of ratecov() variables (columns of ratecovattr)
	hasratecov = (args() >= 12) ? (rows(ratecovattr) > 0 ? cols(ratecovattr) : 0) : 0

	n = G.n
	ties = G.all_ties()
	nties = rows(ties)
	nattr = cols(cfg.attrmat)

	// harmonisation unit 35 (missing data, native port) - see
	// native/saom_sim.c's own "MISSING DATA" header section for the
	// full wire-protocol/masking account. `missDyads' is OPTIONAL and
	// backward-compatible (every pre-existing caller omits it) - a
	// PRE-COMPUTED sparse (i,j) dyad list (SaomMaskToDyadList(),
	// computed ONCE per fit by the caller, NOT the raw n x n mask -
	// see that function's own header comment for the real performance
	// bug this avoids: converting the mask to a sparse list on EVERY
	// one of the hundreds-to-thousands of native calls a single fit
	// makes completely erased the native speed advantage). `hasmiss'
	// is CONTENT-based (rows(missDyads)>0), not arg-count-based - a
	// real, corrected bug: since a composition-change-only caller must
	// still supply an EMPTY missDyads placeholder to reach the trailing
	// `present' argument, an arg-count check ("was missDyads passed at
	// all") would incorrectly report hasmiss=true for that fit too,
	// corrupting the __saom_native frame's own column layout (see
	// SaomMaskToDyadList()'s own header comment for the sibling
	// performance bug this same investigation found in this area).
	if (args() >= 8) nmissdyads = rows(missDyads)
	else nmissdyads = 0
	hasmiss = (nmissdyads > 0)

	// harmonisation unit 33 (composition change, native port) - see
	// native/saom_sim.c's own "COMPOSITION CHANGE" header section.
	// `present' is OPTIONAL, only reachable alongside `missDyads' (Mata's
	// own optional-argument ordering rule) - a composition-change-only
	// caller passes an empty missDyads placeholder (J(0,2,0)) to reach
	// it, matching this file's own established convention for the
	// reverse case (a missing-data-only caller already passes an
	// all-present placeholder to the ESTIMATOR's own present parameter).
	haspresentNet = 0
	if (args() >= 9) haspresentNet = (rows(present) > 0)

	// worst case: the simulated network densifies up to the full
	// directed dyad space (n*(n-1)) before the interval ends - the frame
	// must have enough rows for whatever nties_out the plugin returns,
	// not just the STARTING tie count (matches ErgmNativeSampleCore()'s
	// own identical "size for the full dyad space" defensiveness in
	// unw_ergm.do).
	// many structural dyads (a two-mode network) travel in two variables after present, not in the option string, which Stata limits
	hasst = (rows(cfg.structpairs) > 40)
	if (hasst) hasst = (SaomNativePluginVersion() >= 155)
	neededrows = max((n, nties, n*(n-1), rows(cfg.structpairs), 1))
	// many ratecov() values travel in K variables after the structural dyads, not in the option string, which Stata limits
	rcdata = 0
	if (hasratecov > 0 & n * hasratecov > 200) rcdata = (SaomNativePluginVersion() >= 156)
	neededvars = 2 + nattr + (hasmiss ? 3 : 0) + (haspresentNet ? 1 : 0) + (hasst ? 2 : 0) + (rcdata ? hasratecov : 0)

	origframe = st_framecurrent()
	stata("capture frame create __saom_native")
	st_framecurrent("__saom_native")

	// harmonisation unit 12 (performance pass, see the development notes'
	// "Native backend performance" entry): this frame is now REUSED across
	// every call within one SaomEstimateRM() run instead of being dropped
	// and recreated on EVERY plugin call - a direct controlled A/B
	// (unit 11) found frame create/drop overhead, not the ministep loop
	// itself, dominates wall time at realistic Robbins-Monro call volumes
	// (hundreds to low thousands of calls per fit, all sharing the same
	// `n`). The common case after the first call: `st_nvar()` already
	// matches `neededvars` and `st_nobs()` already covers `neededrows`, so
	// st_addvar()/st_addobs() below are both skipped entirely. Only
	// rebuilt from scratch if the existing frame's own variable count
	// doesn't match what THIS call needs (a different model/n reusing the
	// same frame name across separate fits in one Stata session, or a
	// stray __saom_native left by an interrupted prior run) - never
	// silently reused with a stale/mismatched layout. SaomEstimateRM()
	// drops this frame once, via SaomNativeCleanupFrame(), after its own
	// last native call - not here, not per call.
	if (st_nvar() > 0 & !_SaomFrameLayoutOK(nattr, 0, hasmiss, haspresentNet, hasst, (rcdata ? hasratecov : 0))) {
		st_framecurrent(origframe)
		stata("frame drop __saom_native")
		stata("frame create __saom_native")
		st_framecurrent("__saom_native")
	}

	attrvarlist = ""
	attrvarnames = J(1, nattr, "")
	for (i=1; i<=nattr; i++) attrvarnames[i] = "a" + strofreal(i)

	if (st_nvar() == 0) {
		__junk = st_addvar("double", "v1")
		__junk = st_addvar("double", "v2")
		for (i=1; i<=nattr; i++) __junk = st_addvar("double", attrvarnames[i])
		if (hasmiss) {
			__junk = st_addvar("double", "mv1")
			__junk = st_addvar("double", "mv2")
			__junk = st_addvar("double", "missbeh")
		}
		if (haspresentNet) __junk = st_addvar("double", "present")
		if (hasst) __junk = st_addvar("double", ("st_i", "st_j"))
		for (k=1; k<=(rcdata ? hasratecov : 0); k++) __junk = st_addvar("double", "rc" + strofreal(k))
	}
	for (i=1; i<=nattr; i++) attrvarlist = attrvarlist + " " + attrvarnames[i]

	if (st_nobs() < neededrows) st_addobs(neededrows - st_nobs())

	for (i=1; i<=nattr; i++) st_store((1::n), attrvarnames[i], cfg.attrmat[1::n, i])
	if (nties > 0) st_store((1::nties), ("v1","v2"), ties)
	// harmonisation unit 35 - see native/saom_sim.c's own "MISSING DATA"
	// header section. `missbeh' is always written all-zero here (this
	// wrapper is network-only, never behavior-aware) - the shared
	// masking-graph machinery on the C side always reads it, harmlessly,
	// whenever hasmiss=1.
	if (hasmiss) {
		if (nmissdyads > 0) st_store((1::nmissdyads), ("mv1","mv2"), missDyads)
		st_store((1::n), "missbeh", J(n, 1, 0))
	}
	// harmonisation unit 33 (composition change, native port) - see
	// native/saom_sim.c's own "COMPOSITION CHANGE" header section.
	if (haspresentNet) st_store((1::n), "present", present)
	if (hasst) st_store((1::rows(cfg.structpairs)), ("st_i", "st_j"), cfg.structpairs)
	for (k=1; k<=(rcdata ? hasratecov : 0); k++) st_store((1::n), "rc" + strofreal(k), ratecovattr[., k])

	rngseed = floor(runiform(1,1) * 2147483647)

	argstr = strofreal(n) + " " + strofreal(G.directed) + " " + strofreal(nties) + " " +
		strofreal(rate, "%25.17g") + " " + strofreal(rngseed, "%12.0f") + " " + strofreal(nattr) + " " + strofreal(M.nterms)
	for (i=1; i<=M.nterms; i++) {
		argstr = argstr + " " + strofreal(cfg.termcodes[i]) + " " + strofreal(cfg.attridx[i]) + " " + strofreal(cfg.p1[i], "%25.17g")
	}
	for (i=1; i<=M.nterms; i++) argstr = argstr + " " + strofreal(theta[i], "%25.17g")
	argstr = argstr + " " + strofreal(want_score)		// harmonisation unit 16 - trailing field, see native/saom_sim.c's own stata_call() parsing
	argstr = argstr + " 0"		// harmonisation unit 26: nbehterms=0 - the network-only wire-protocol footprint is now "no further fields at all"; see SaomSimulateIntervalCoevNative() below for the co-evolution counterpart that supplies real behavior fields here
	// condmode/targetChange: conditional simulation when `condtarget' (13th
	// argument) is given and >= 0 (SaomEstimateNet()'s conditional
	// estimation), the unit interval otherwise
	iscondnat = 0
	if (args() >= 13) iscondnat = (condtarget < . & condtarget >= 0)
	if (iscondnat) argstr = argstr + " 1 " + strofreal(condtarget, "%12.0f")
	else argstr = argstr + " 0 0"
	argstr = argstr + " " + strofreal(hasmiss) + " " + strofreal(nmissdyads)		// harmonisation unit 35 - see native/saom_sim.c's own "MISSING DATA" header section
	argstr = argstr + " " + strofreal(haspresentNet)		// harmonisation unit 33 (native port) - see native/saom_sim.c's own "COMPOSITION CHANGE" header section
	argstr = argstr + " " + strofreal(symtypearg)		// undirected/symmetric relations (native-first) - see native/saom_sim.c's own header comment on this field
	argstr = argstr + " " + strofreal(rcdata ? -hasratecov : hasratecov)		// ratecov (native-first) - see native/saom_sim.c's own header comment on this field; -K: the values are in the data
	if (hasratecov) {
		// K covariates: K x n values (variable by variable), then K
		// coefficients; K = 1 is the protocol-7 layout unchanged
		if (!rcdata) for (k=1; k<=hasratecov; k++) {
			for (i=1; i<=n; i++) argstr = argstr + " " + strofreal(ratecovattr[i,k], "%25.17g")
		}
		for (k=1; k<=hasratecov; k++) argstr = argstr + " " + strofreal(ratecoef[k], "%25.17g")
	}
	argstr = argstr + SaomTrailer11(cfg, M.nterms, J(1, 0, 0), hasst)

	// see ErgmNativeSampleCore()'s own header comment for why `capture`
	// here is correct (an already-defined plugin program cannot be
	// redefined within the same session) rather than masking a genuine
	// failure - a bad path/corrupt plugin still surfaces at `plugin call`.
	stata("capture program saomnativesim, plugin using(" + char(34) + SaomNativePluginPath() + char(34) + ")")

	cmd = "plugin call saomnativesim v1 v2" + attrvarlist + (hasmiss ? " mv1 mv2 missbeh" : "") + (haspresentNet ? " present" : "") + (hasst ? " st_i st_j" : "")
	for (k=1; k<=(rcdata ? hasratecov : 0); k++) cmd = cmd + " rc" + strofreal(k)
	cmd = cmd + ", " + char(34) + argstr + char(34)
	stata(cmd)

	nties_out = st_numscalar("__saom_native_nties_out")
	res.steps = st_numscalar("__saom_native_steps")
	res.nchanges = st_numscalar("__saom_native_nchanges")
	res.netdist = st_numscalar("__saom_native_netdist")		// protocol >= 5 (network-only models too)
	res.t = st_numscalar("__saom_native_condtime")

	// harmonisation unit 14: the plugin now ALSO returns the full
	// statistic vector directly (saom_stat_term(), native/saom_sim.c),
	// computed on the SAME final graph state the edge list below
	// reflects - so SaomEstimateRM()'s own native path can use res.stat
	// in place of a second M.full_statistic(Gwork) pass (see that
	// function's own header comment for the measured cost this avoids).
	res.stat = J(1, M.nterms, 0)
	for (i=1; i<=M.nterms; i++) res.stat[i] = st_numscalar("__saom_native_stat" + strofreal(i))

	// harmonisation unit 16: phase 1's own score-function derivative
	// estimator (mirrors SaomSimulateIntervalScored()'s own construction
	// exactly, computed natively - see that Mata function's own header
	// comment for the score derivation this ports).
	if (want_score) {
		res.score = J(1, M.nterms, 0)
		for (i=1; i<=M.nterms; i++) res.score[i] = st_numscalar("__saom_native_score" + strofreal(i))
	}
	if (hasratecov) {
		res.rcscore = J(1, hasratecov, 0)
		for (k=1; k<=hasratecov; k++) res.rcscore[k] = st_numscalar("__saom_native_rcscore" + strofreal(k))
	}

	// harmonisation unit 15 (performance pass, see the development notes'
	// own "Native backend performance" entry): `G' was read-only above
	// (only G.n/G.all_ties()/G.directed) - reconstructing it into the
	// FINAL simulated network is only needed by callers that actually
	// inspect G afterward (the test suite's own equivalence checks).
	// SaomEstimateRM()'s own native-path calls stopped needing this the
	// moment unit 14 gave them `res.stat' directly - profiling found
	// SaomCopyGraph() plus this same toggle()-per-tie reconstruction
	// loop, run BEFORE and AFTER every one of hundreds-to-thousands of
	// calls per fit, was itself a real, avoidable cost once the ONLY
	// reason for the round trip (getting a final G to hand to
	// M.full_statistic()) no longer applies. `rebuild_g=0' skips BOTH
	// the newties read-back and the toggle() loop entirely, leaving G
	// completely untouched - which is exactly what lets
	// SaomEstimateRM() pass its own `Gobs_start' directly instead of a
	// fresh SaomCopyGraph() copy (G is never mutated in this mode, so
	// the caller's own object stays pristine for the next iteration).
	if (rebuild_g) {
		if (nties_out > 0) newties = st_data((1::nties_out), ("v1","v2"))
		else newties = J(0, 2, 0)
		G.init(n, 1)
		for (i=1; i<=rows(newties); i++) G.toggle(newties[i,1], newties[i,2])
	}

	st_framecurrent(origframe)

	return(res)
}

/* ===================================================================
   SaomSimulateCondTimeNative: native (C) counterpart to
   SaomSimulateConditionalTime() above (see there): same frame/argstr
   contract as SaomSimulateIntervalNative(), rate 1, and
   `condmode=1'/`targetChange' select native/saom_sim.c's conditional
   stopping rule. Not used by the estimators; certified against the Mata
   version in cscripts/test_nwsaom_native.do.
   =================================================================== */
real scalar SaomSimulateCondTimeNative(class SaomGraph scalar G, class SaomGraph scalar Gstart,
	class SaomModel scalar M, struct SaomNativeConfig scalar cfg, real rowvector theta, real scalar targetChange) {

	real matrix ties
	real scalar n, nties, nattr, i, rngseed, neededrows, neededvars, __junk, condtime
	string scalar origframe, argstr, cmd, attrvarlist
	string rowvector attrvarnames

	n = G.n
	ties = Gstart.all_ties()
	nties = rows(ties)
	nattr = cols(cfg.attrmat)

	neededrows = max((n, nties, n*(n-1), 1))
	neededvars = 2 + nattr

	origframe = st_framecurrent()
	stata("capture frame create __saom_native")
	st_framecurrent("__saom_native")

	if (st_nvar() > 0 & !_SaomFrameLayoutOK(nattr, 0, 0, 0)) {
		st_framecurrent(origframe)
		stata("frame drop __saom_native")
		stata("frame create __saom_native")
		st_framecurrent("__saom_native")
	}

	attrvarlist = ""
	attrvarnames = J(1, nattr, "")
	for (i=1; i<=nattr; i++) attrvarnames[i] = "a" + strofreal(i)

	if (st_nvar() == 0) {
		__junk = st_addvar("double", "v1")
		__junk = st_addvar("double", "v2")
		for (i=1; i<=nattr; i++) __junk = st_addvar("double", attrvarnames[i])
	}
	for (i=1; i<=nattr; i++) attrvarlist = attrvarlist + " " + attrvarnames[i]

	if (st_nobs() < neededrows) st_addobs(neededrows - st_nobs())

	for (i=1; i<=nattr; i++) st_store((1::n), attrvarnames[i], cfg.attrmat[1::n, i])
	if (nties > 0) st_store((1::nties), ("v1","v2"), ties)

	rngseed = floor(runiform(1,1) * 2147483647)

	// rate=1 (the verified reference rate, NOT a fitted value),
	// want_score=0, nbehterms=0, condmode=1 - see this function's own
	// header comment.
	argstr = strofreal(n) + " " + strofreal(G.directed) + " " + strofreal(nties) + " " +
		strofreal(1) + " " + strofreal(rngseed, "%12.0f") + " " + strofreal(nattr) + " " + strofreal(M.nterms)
	for (i=1; i<=M.nterms; i++) {
		argstr = argstr + " " + strofreal(cfg.termcodes[i]) + " " + strofreal(cfg.attridx[i]) + " " + strofreal(cfg.p1[i], "%25.17g")
	}
	for (i=1; i<=M.nterms; i++) argstr = argstr + " " + strofreal(theta[i], "%25.17g")
	argstr = argstr + " 0"		// want_score=0
	argstr = argstr + " 0"		// nbehterms=0
	argstr = argstr + " 1 " + strofreal(targetChange, "%25.17g")		// condmode=1, targetChange
	argstr = argstr + " 0 0"		// hasmiss=0/nmissdyads=0: conditional mode supports neither missing data nor the fields below, but the wire protocol's trailing fields are a fixed contract every caller supplies
	argstr = argstr + " 0"		// haspresentNet=0
	argstr = argstr + " 0"		// symtype=0
	argstr = argstr + " 0"		// hasratecov=0

	stata("capture program saomnativesim, plugin using(" + char(34) + SaomNativePluginPath() + char(34) + ")")

	cmd = "plugin call saomnativesim v1 v2" + attrvarlist + ", " + char(34) + argstr + char(34)
	stata(cmd)

	condtime = st_numscalar("__saom_native_condtime")

	st_framecurrent(origframe)

	return(condtime)
}

/*
   Native counterpart to SaomSimulateIntervalCoevScored() (harmonisation
   unit 26) - same wire-protocol/frame contract as
   SaomSimulateIntervalNative() above (v1/v2 edge-list columns,
   attribute columns, dedicated __saom_native frame - see that
   function's own header comment), extended with ONE further column
   (behavior values, right after the last attribute column) and the
   trailing "nbehterms [behtermcode]*nbehterms [thetaBeh]*nbehterms
   rateBeh behminval behmaxval behSimMean behOverallMean" wire fields
   native/saom_sim.c's own stata_call() parses after `want_score' -
   ALWAYS want_score=1 here (unlike the network-only function's own
   optional flag), since every phase of SaomEstimateRMCoev()/
   SaomEstimateRMCoevMulti() needs both scoreNet and scoreBeh. Callers
   MUST check BOTH cfg.eligible (network terms) AND cfgBeh.eligible
   (behavior terms) first - this function does not re-derive either.

   `res.stat'/`res.statBeh' (harmonisation unit 31, per explicit user
   direction "yes, look into it" after co-evolution's own ~3.2x-slower-
   than-RSiena gap was profiled and root-caused to EXACTLY this: every
   phase-1/2/3 iteration was paying a full, pure-Mata M.full_statistic()
   + Mbeh.full_statistic() re-derivation on top of the already-fast
   native ministep simulation - the SAME cost class unit 14 already
   eliminated for the network-only path, just never extended here when
   co-evolution was built). native/saom_sim.c's own stata_call()
   ALREADY computed and wrote back both `__saom_native_stat%d' and
   `__saom_native_statbeh%d' unconditionally (harmonisation unit 14/26
   - verified directly by reading that file, not assumed) - this was
   purely a Mata-side gap, nothing needed on the C side at all. `G'/
   `Beh' are the SAME final graph/behavior-values written back either
   way; `rebuild_g' (new parameter, same explicit caller-controlled
   convention as SaomSimulateIntervalNative()'s own identical flag,
   harmonisation unit 15) skips the edge-list-toggle reconstruction
   loop entirely when the caller only needs `res.stat'/`res.statBeh'
   (every current SaomEstimateRMCoev()/SaomEstimateRMCoevMulti() call
   site) - `Beh.values' is always written back regardless (needed by
   every caller, a separate, already-cheap st_data() read, not the
   toggle loop this flag controls).
*/
struct SaomCoevScoredResult scalar SaomSimulateIntervalCoevNative(
	class SaomGraph scalar G, class SaomModel scalar M, struct SaomNativeConfig scalar cfg, real rowvector theta,
	class SaomBehavior scalar Beh, class SaomBehaviorModel scalar Mbeh, struct SaomBehaviorNativeConfig scalar cfgBeh,
	real rowvector thetaBeh, real scalar rateNet, real scalar rateBeh, real scalar rebuild_g,
	| real matrix missDyads, real colvector missMaskBeh, real colvector present, real scalar symtype){

	struct SaomCoevScoredResult scalar res
	real matrix ties, newties
	real scalar n, nties, nattr, i, rngseed, nties_out, __junk, neededrows, neededvars, pBeh, hasmiss, nmissdyads, haspresentNet, hasst
	string scalar origframe, argstr, cmd, attrvarlist, behvarname

	n = G.n
	ties = G.all_ties()
	nties = rows(ties)
	nattr = cols(cfg.attrmat)
	pBeh = Mbeh.nparam()

	// harmonisation unit 35 (missing data, native port) - same design
	// as SaomSimulateIntervalNative()'s own identical parameter (see
	// SaomMaskToDyadList()'s own header comment for why `missDyads' is
	// a PRE-COMPUTED sparse dyad list, not the raw n x n mask); see
	// native/saom_sim.c's own "MISSING DATA" header section. Both
	// `missDyads'/`missMaskBeh' are required TOGETHER when supplied
	// (Mata's own optional-argument ordering rule) - a network-only
	// missing-data fit still passes an all-zero missMaskBeh, matching
	// the SAME "never branch at the call site" convention
	// nwsaom.ado/unw_saom.do already use elsewhere for this unit.
	// `hasmiss' is CONTENT-based (nmissdyads>0 OR missMaskBeh has any
	// masked actor), not arg-count-based - see
	// SaomSimulateIntervalNative()'s own identical fix for the real bug
	// this corrects (a composition-change-only caller must still supply
	// EMPTY missDyads/missMaskBeh placeholders to reach the trailing
	// `present' argument). Checking BOTH missDyads and missMaskBeh's
	// own content (not just one) correctly covers a missnet()-only fit,
	// a missbeh()-only fit (nmissdyads==0 but missMaskBeh has real
	// content), and both together.
	if (args() >= 12) nmissdyads = rows(missDyads)
	else nmissdyads = 0
	hasmiss = 0
	if (args() >= 13) hasmiss = (nmissdyads > 0) | (max(missMaskBeh) > 0)

	// harmonisation unit 33 (composition change, native port) - see
	// SaomSimulateIntervalNative()'s own identical parameter and
	// native/saom_sim.c's own "COMPOSITION CHANGE" header section.
	// `present' is only reachable alongside `missDyads'/`missMaskBeh'
	// (Mata's own optional-argument ordering rule).
	haspresentNet = 0
	if (args() >= 14) haspresentNet = (rows(present) > 0)

	// many structural dyads travel in two variables after present (see SaomSimulateIntervalNative())
	hasst = (rows(cfg.structpairs) > 40)
	if (hasst) hasst = (SaomNativePluginVersion() >= 155)
	neededrows = max((n, nties, n*(n-1), rows(cfg.structpairs), 1))
	neededvars = 3 + nattr + (hasmiss ? 3 : 0) + (haspresentNet ? 1 : 0) + (hasst ? 2 : 0)		// v1, v2, behavior column, + attributes (one more than SaomSimulateIntervalNative()'s own neededvars - see this function's own header comment)

	origframe = st_framecurrent()
	stata("capture frame create __saom_native")
	st_framecurrent("__saom_native")

	if (st_nvar() > 0 & !_SaomFrameLayoutOK(nattr, 1, hasmiss, haspresentNet, hasst)) {
		st_framecurrent(origframe)
		stata("frame drop __saom_native")
		stata("frame create __saom_native")
		st_framecurrent("__saom_native")
	}

	attrvarlist = ""
	if (st_nvar() == 0) {
		__junk = st_addvar("double", "v1")
		__junk = st_addvar("double", "v2")
		for (i=1; i<=nattr; i++) __junk = st_addvar("double", "a" + strofreal(i))
		__junk = st_addvar("double", "vbeh")
		if (hasmiss) {
			__junk = st_addvar("double", "mv1")
			__junk = st_addvar("double", "mv2")
			__junk = st_addvar("double", "missbeh")
		}
		if (haspresentNet) __junk = st_addvar("double", "present")
		if (hasst) __junk = st_addvar("double", ("st_i", "st_j"))
	}
	for (i=1; i<=nattr; i++) attrvarlist = attrvarlist + " a" + strofreal(i)
	behvarname = "vbeh"

	if (st_nobs() < neededrows) st_addobs(neededrows - st_nobs())

	for (i=1; i<=nattr; i++) st_store((1::n), "a" + strofreal(i), cfg.attrmat[1::n, i])
	if (nties > 0) st_store((1::nties), ("v1","v2"), ties)
	st_store((1::n), behvarname, Beh.values)
	// harmonisation unit 35 - see native/saom_sim.c's own "MISSING DATA"
	// header section.
	if (hasmiss) {
		if (nmissdyads > 0) st_store((1::nmissdyads), ("mv1","mv2"), missDyads)
		st_store((1::n), "missbeh", missMaskBeh)
	}
	// harmonisation unit 33 (composition change, native port).
	if (haspresentNet) st_store((1::n), "present", present)
	if (hasst) st_store((1::rows(cfg.structpairs)), ("st_i", "st_j"), cfg.structpairs)

	rngseed = floor(runiform(1,1) * 2147483647)

	argstr = strofreal(n) + " " + strofreal(G.directed) + " " + strofreal(nties) + " " +
		strofreal(rateNet, "%25.17g") + " " + strofreal(rngseed, "%12.0f") + " " + strofreal(nattr) + " " + strofreal(M.nterms)
	for (i=1; i<=M.nterms; i++) {
		argstr = argstr + " " + strofreal(cfg.termcodes[i]) + " " + strofreal(cfg.attridx[i]) + " " + strofreal(cfg.p1[i], "%25.17g")
	}
	for (i=1; i<=M.nterms; i++) argstr = argstr + " " + strofreal(theta[i], "%25.17g")
	argstr = argstr + " 1"		// want_score - always 1, see this function's own header comment
	argstr = argstr + " " + strofreal(pBeh)
	for (i=1; i<=pBeh; i++) argstr = argstr + " " + strofreal(cfgBeh.termcodes[i])
	for (i=1; i<=pBeh; i++) argstr = argstr + " " + strofreal(thetaBeh[i], "%25.17g")
	argstr = argstr + " " + strofreal(rateBeh, "%25.17g") + " " + strofreal(Beh.minval, "%25.17g") + " " + strofreal(Beh.maxval, "%25.17g") +
		" " + strofreal(Beh.simMean, "%25.17g") + " " + strofreal(Beh.overallMean, "%25.17g")
	argstr = argstr + " 0 0"		// harmonisation unit 30: condmode=0/targetChange=0 - conditional mode is not used by the estimators
	argstr = argstr + " " + strofreal(hasmiss) + " " + strofreal(nmissdyads)		// harmonisation unit 35 - see native/saom_sim.c's own "MISSING DATA" header section
	argstr = argstr + " " + strofreal(haspresentNet)		// harmonisation unit 33 (native port) - see native/saom_sim.c's own "COMPOSITION CHANGE" header section
	argstr = argstr + " " + strofreal(args() >= 15 ? symtype : 0)		// non-directed relation: the model type (0 directed), as in SaomSimulateIntervalNative()
	argstr = argstr + " 0"		// ratecov (native-first): hasratecov=0 - ratecov() is rejected together with co-evolution at the .ado layer (v1 scope), same FIXED-trailer contract
	argstr = argstr + SaomTrailer11(cfg, M.nterms, (cols(cfgBeh.fntype) == Mbeh.nterms ? cfgBeh.fntype : J(1, Mbeh.nterms, 0)), hasst)

	stata("capture program saomnativesim, plugin using(" + char(34) + SaomNativePluginPath() + char(34) + ")")

	cmd = "plugin call saomnativesim v1 v2" + attrvarlist + " " + behvarname + (hasmiss ? " mv1 mv2 missbeh" : "") + (haspresentNet ? " present" : "") + (hasst ? " st_i st_j" : "") + ", " + char(34) + argstr + char(34)
	stata(cmd)

	nties_out = st_numscalar("__saom_native_nties_out")
	res.steps = st_numscalar("__saom_native_steps")
	res.nchangesNet = st_numscalar("__saom_native_nchanges")
	res.nchangesBeh = st_numscalar("__saom_native_nchangesbeh")

	res.scoreNet = J(1, M.nterms, 0)
	for (i=1; i<=M.nterms; i++) res.scoreNet[i] = st_numscalar("__saom_native_score" + strofreal(i))
	res.scoreBeh = J(1, pBeh, 0)
	for (i=1; i<=pBeh; i++) res.scoreBeh[i] = st_numscalar("__saom_native_scorebeh" + strofreal(i))

	// harmonisation unit 31 - see this function's own header comment.
	res.stat = J(1, M.nterms, 0)
	for (i=1; i<=M.nterms; i++) res.stat[i] = st_numscalar("__saom_native_stat" + strofreal(i))
	res.statBeh = J(1, pBeh, 0)
	for (i=1; i<=pBeh; i++) res.statBeh[i] = st_numscalar("__saom_native_statbeh" + strofreal(i))
	// unconditional co-evolution estimation (plugin protocol version 2)
	res.stepsNet = st_numscalar("__saom_native_stepsnet")
	res.stepsBeh = st_numscalar("__saom_native_stepsbeh")
	res.netdist = st_numscalar("__saom_native_netdist")
	res.statBehLag = J(1, pBeh, 0)
	for (i=1; i<=pBeh; i++) res.statBehLag[i] = st_numscalar("__saom_native_statbehlag" + strofreal(i))

	if (rebuild_g) {
		if (nties_out > 0) newties = st_data((1::nties_out), ("v1","v2"))
		else newties = J(0, 2, 0)
		G.init(n, 1)
		for (i=1; i<=rows(newties); i++) G.toggle(newties[i,1], newties[i,2])
	}

	Beh.values = st_data((1::n), behvarname)

	st_framecurrent(origframe)

	return(res)
}

/* RSiena's coCovar(centered = TRUE) (sienaDataCreate.r): a constant
   covariate is stored minus its mean, missing values imputed by it (0
   after centring). SaomCovPrep(): one variable, its mean in `m';
   SaomCovPrepMat(): every column. */
real colvector SaomCovPrep(real colvector x, real scalar center, real scalar m) {
	real colvector y
	real scalar i
	m = mean(select(x, x :< .))
	y = x
	for (i=1; i<=rows(y); i++) if (y[i] >= .) y[i] = m
	if (center) y = y :- m
	return(y)
}
real matrix SaomCovPrepMat(real matrix X, real scalar center) {
	real matrix Y
	real scalar k, m
	Y = X
	for (k=1; k<=cols(X); k++) Y[., k] = SaomCovPrep(X[., k], center, m)
	return(Y)
}

/* RSiena's effect names (getEffects() effectName) of the effects of a fit,
   in e(b) order, "|"-separated: covariate effects with their variable
   ("alcohol1 ego", "same smoke1"), interactions joined by " x ",
   endowment/creation marked, behavior effects with the behavior's name. */
string scalar _SaomRSLabel1(string scalar term, string scalar coef, real scalar symmetric, real scalar decay) {
	string scalar v, u2, _kb
	real scalar u, _isend, l
	u = strpos(coef, "_")
	v = (u ? substr(coef, u + 1, .) : "")
	if (substr(term, 1, 4) == "nat_" | substr(term, 1, 5) == "natb_") return(substr(term, strpos(term, "_") + 1, .) + " " + (substr(term, 1, 5) == "natb_" ? "(behavior)" : v))
	if (term == "outdegree") return(symmetric ? "degree (density)" : "outdegree (density)")
	if (term == "cycle4sqrt") return("cycles (sqrt)")
	if (term == "gwespfb") return("GWESP I -> K <- J (" + strofreal(round(100 * decay)) + ")")
	if (term == "gwespbf") return("GWESP I <- K -> J (" + strofreal(round(100 * decay)) + ")")
	if (term == "gwespbb") return("GWESP I <- K <- J (" + strofreal(round(100 * decay)) + ")")
	if (term == "gwesprr") return("GWESP I <-> K <-> J (" + strofreal(round(100 * decay)) + ")")
	if (term == "nbrdist2") return("number of actors at distance 2")
	if (term == "nbrdist2twice") return("number of actors at distance 2 (twice)")
	if (term == "gwdspff") return("GWDSP I -> K -> J (" + strofreal(round(100 * decay)) + ")")
	if (term == "gwdspfb") return("GWDSP I -> K <- J (" + strofreal(round(100 * decay)) + ")")
	if (term == "between") return("betweenness")
	if (term == "recipop") return("reciprocal degree - popularity")
	if (term == "recipopsqrt") return("reciprocal degree - popularity (sqrt)")
	if (term == "reciact") return("reciprocal degree - activity")
	if (term == "reciactsqrt") return("reciprocal degree - activity (sqrt)")
	if (term == "outtrunc") return("outdegree-trunc(" + strofreal(decay) + ")")
	if (term == "outmore") return("outdegree more(" + strofreal(decay) + ")")
	if (term == "outthreshold") return("out-threshold(" + strofreal(decay) + ")")
	if (term == "outinv") return("1/(outdegree + " + strofreal(decay) + ")")
	if (term == "outsqinv") return("1/(outdegree+ " + strofreal(decay) + ")(outdegree+1+ " + strofreal(decay) + ")")
	if (term == "outdegreeendow") return("outdegree (density) [endowment]")
	if (term == "outdegreecreation") return("outdegree (density) [creation]")
	if (term == "reciprocity") return("reciprocity")
	if (term == "reciprocityendow") return("reciprocity [endowment]")
	if (term == "reciprocitycreation") return("reciprocity [creation]")
	if (_saom_degsplit_code(term) > 0) {
		l = strlen(term)
		if (l > 5) if (substr(term, l - 4, .) == "endow") return(_SaomRSLabel1(substr(term, 1, l - 5), coef, symmetric, decay) + " [endowment]")
		return(_SaomRSLabel1(substr(term, 1, l - 8), coef, symmetric, decay) + " [creation]")
	}
	if (term == "transtiesendow") return("transitive ties [endowment]")
	if (term == "transtiescreation") return("transitive ties [creation]")
	if (term == "samextranstrip") return(v + " same x transitive triplets")
	if (term == "diffxtranstrip") return(v + " diff x transitive triplets")
	if (term == "simxtranstrip") return(v + " similarity x transitive triplets")
	if (term == "homxtranstrip") return(v + " homogeneous x transitive triplets")
	if (term == "samexoutact") return(v + " outdegree activity to same x")
	if (term == "diffxoutact") return(v + " outdegree activity to different x")
	if (term == "samexreciact") return(v + " reciprocated activity to same x")
	if (term == "diffxreciact") return(v + " reciprocated activity to different x")
	if (term == "homxoutact") return(v + " outdegree activity to homogeneous x")
	if (term == "altxoutact") return(v + " outdegree activity weighted by alter x")
	if (term == "inpopx") return(v + " indegree popularity weighted by x")
	if (term == "outpopx") return(v + " outdegree popularity weighted by x")
	if (term == "inactx") return(v + " indegree activity weighted by x")
	if (term == "outactx") return(v + " outdegree activity weighted by x")
	if (term == "samexinpop") return(v + " indegree popularity from same x")
	if (term == "diffxinpop") return(v + " indegree popularity from different x")
	if (term == "inpopc") return("indegree popularity (centred)")
	if (term == "outpopc") return("outdegree popularity (centred)")
	if (term == "outactc") return("outdegree activity (centred)")
	if (term == "inactc") return("indegree activity (centred)")
	if (term == "degplus") return("degree activity + popularity")
	if (term == "degplusc") return("degree activity + popularity (centred)")
	if (term == "avdeg") return("average degree")
	if (term == "transtriads") return("transitive triads")
	if (term == "egoplusaltsqx") return(v + " sq. ego and alt")
	if (term == "diffsqx") return(v + " diff. squared")
	if (term == "egodiffx") return(v + " ego * difference")
	if (term == "althigheregox") return(v + " sign(alt - ego)")
	if (term == "unequalx") return(v + " unequal")
	if (term == "egolthresholdx") return(v + " left threshold ego")
	if (term == "egorthresholdx") return(v + " right threshold ego")
	if (term == "altlthresholdx") return(v + " left threshold alter")
	if (term == "altrthresholdx") return(v + " right threshold alter")
	if (term == "degabsdiffx") return(v + " abs. (outdegree - x)")
	if (term == "degposdiffx") return(v + " pos. (outdegree - x)")
	if (term == "degnegdiffx") return(v + " neg. (x - outdegree)")
	if (term == "absdiffx") return(v + " abs. difference")
	if (term == "diffx") return(v + " difference")
	if (term == "higher") return(v + " higher")
	if (term == "egosqx") return(v + " ego squared")
	if (term == "altsqx") return(v + " alter squared")
	if (term == "samexrecip") return(v + " same x reciprocity")
	if (term == "simrecipx") return(v + " similarity x reciprocity")
	if (term == "egoxaltx") return(v + " ego x alter")
	if (term == "dyadcov") return(v)
	if (term == "dyadcovrecip") return(v + " x reciprocity")
	if (term == "transtripendow") return("transitive triplets [endowment]")
	if (term == "transtripcreation") return("transitive triplets [creation]")
	if (term == "cycle3endow") return("3-cycles [endowment]")
	if (term == "cycle3creation") return("3-cycles [creation]")
	if (term == "transmedtripendow") return("transitive mediated triplets [endowment]")
	if (term == "transmedtripcreation") return("transitive mediated triplets [creation]")
	if (term == "transrectripendow") return("transitive recipr. triplets [endowment]")
	if (term == "transrectripcreation") return("transitive recipr. triplets [creation]")
	if (term == "balanceendow") return("balance [endowment]")
	if (term == "balancecreation") return("balance [creation]")
	if (term == "cycle4endow") return("4 cycles (1) [endowment]")
	if (term == "cycle4creation") return("4 cycles (1) [creation]")
	if (term == "gwespendow") return("GWESP I -> K -> J (" + strofreal(round(100 * decay)) + ") [endowment]")
	if (term == "gwespcreation") return("GWESP I -> K -> J (" + strofreal(round(100 * decay)) + ") [creation]")
	if (_saom_covsplit_base(term) != "") {
		_isend = (substr(term, strlen(term) - 4, .) == "endow")
		_kb = _saom_covsplit_base(term)
		u2 = (_kb == "nodematch" ? "same " + v : (_kb == "nodeicov" ? v + " alter" : (_kb == "nodeocov" ? v + " ego" : (_kb == "nodecov" ? v + " ego and alt" : v + " similarity"))))
		return(u2 + (_isend ? " [endowment]" : " [creation]"))
	}
	if (term == "nodematch") return("same " + v)
	if (term == "nodeicov") return(v + " alter")
	if (term == "nodeocov") return(v + " ego")
	if (term == "nodecov") return(v + " ego and alt")
	if (term == "simcov") return(v + " similarity")
	if (term == "transtrip") return("transitive triplets")
	if (term == "transmedtrip") return("transitive mediated triplets")
	if (term == "transrectrip") return("transitive recipr. triplets")
	if (term == "cycle3") return("3-cycles")
	if (term == "cycle4") return("4 cycles (1)")
	if (term == "transties") return("transitive ties")
	if (term == "balance") return("balance")
	if (term == "gwesp") return("GWESP I -> K -> J (" + strofreal(round(100 * decay)) + ")")
	if (term == "indegpopularity") return("indegree - popularity (sqrt)")
	if (term == "inpop") return("indegree - popularity")
	if (term == "outpoplin") return("outdegree - popularity")
	if (term == "inactlin") return("indegree - activity")
	if (term == "outactsqrt") return("outdegree - activity (sqrt)")
	if (term == "outpopularity") return("outdegree - popularity (sqrt)")
	if (term == "outactivity") return("outdegree - activity")
	if (term == "inactivity") return("indegree - activity (sqrt)")
	if (term == "isolatenet") return("network-isolate")
	if (term == "outiso") return("out-isolate")
	if (term == "antiiso") return("anti isolates")
	if (term == "antiiniso") return("anti in-isolates")
	if (term == "antiiniso2") return("anti in-near-isolates")
	if (term == "in3plus") return("indegree at least 3")
	if (term == "isolatepop") return("isolate - popularity")
	if (term == "outoutass") return("out-out degree^(1/1) assortativity")
	if (term == "outinass") return("out-in degree^(1/1) assortativity")
	if (term == "inoutass") return("in-out degree^(1/1) assortativity")
	if (term == "ininass") return("in-in degree^(1/1) assortativity")
	return(coef)
}

string scalar SaomRSienaLabels(class SaomModel scalar M, real scalar symmetric, string scalar behname, | pointer(class SaomBehaviorModel scalar) scalar Mbp) {
	string rowvector lab, nms
	string scalar out, nm, base, l
	real scalar t, ci, k, idx, pass, isego
	class SaomTermData scalar tdt

	lab = J(1, M.nterms, "")
	ci = 0
	for (t=1; t<=M.nterms; t++) {
		tdt = *M.td[t]
		if (M.names[t] == "behsim") lab[t] = behname + " similarity"
		else if (M.names[t] == "behegox") lab[t] = behname + " ego"
		else if (M.names[t] == "behaltx") lab[t] = behname + " alter"
		else if (M.names[t] == "behegoplusalt") lab[t] = behname + " ego + alter"
		else if (M.names[t] != "interact") lab[t] = _SaomRSLabel1(M.names[t], M.coefnames[ci + 1], symmetric, tdt.decay)
		ci = ci + M.npar[t]
	}
	// interactions: the components' labels joined by " x ", RSiena's ego
	// effects (interactionType "ego") first
	for (t=1; t<=M.nterms; t++) {
		if (M.names[t] != "interact") continue
		tdt = *M.td[t]
		nms = tokens(tdt.sptype, "|")
		l = ""
		for (pass=1; pass<=2; pass++) {
			for (k=1; k<=(cols(nms)+1)/2; k++) {
				isego = anyof(("nodeocov", "inactivity", "isolatenet", "antiiso", "antiiniso", "antiiniso2", "inplus3", "isolatepop"), nms[2*k-1])
				if ((pass == 1) != isego) continue
				idx = (rows(tdt.levels) >= (cols(nms)+1)/2 * 2 ? tdt.levels[(cols(nms)+1)/2 + k] : 0)
				l = l + (l != "" ? " x " : "") + (idx > 0 ? lab[idx] : nms[2*k-1])
			}
		}
		lab[t] = l
	}
	out = invtokens(lab, "|")
	if (args() >= 4) {
		for (t=1; t<=(*Mbp).nterms; t++) {
			nm = (*Mbp).names[t]
			base = subinstr(subinstr(nm, "_endow", ""), "_creation", "")
			if (base == "linear") l = behname + " linear shape"
			else if (base == "quadratic") l = behname + " quadratic shape"
			else if (base == "avalt") l = behname + " average alter"
			else if (base == "avsim") l = behname + " average similarity"
			else l = behname + " " + _sb_label(base)
			if ((*Mbp).fntype[t] == 1) l = l + " [endowment]"
			if ((*Mbp).fntype[t] == 2) l = l + " [creation]"
			out = out + "|" + l
		}
	}
	return(out)
}

/* estat gof (nwsaom_estat.ado): one simulated period of the fitted model,
   in the plugin when it covers the model (2026-10-01; before, co-evolution
   gof always ran in Mata, and network gof ignored endowment/creation,
   structural(), ratecov() and present()). Model details persisted by
   nwsaom.ado: __nwsaom_last_fntype, __nwsaom_last_struct,
   __nwsaom_last_present. Returns 1 if the plugin ran it. */
transmorphic _SaomGofExt(string scalar nm, transmorphic dflt) {
	pointer scalar p
	p = findexternal(nm)
	if (p == NULL) return(dflt)
	return(*p)
}

/* Presence in the simulations after the fit (estat simulate, gof, mems): __nwsaom_last_presmat (n x periods) holds the actors
   active at the START of every period (RSiena's activeStart rule of the fit; with joinat()/leaveat() the start-of-period
   activity); __nwsaom_last_present is the column of the period being simulated, read by SaomGofSimNet()/SaomGofSimCoev().
   Both are empty when the fit had no composition change. */
void SaomSimPresSet(real scalar pd) {
	external real matrix __nwsaom_last_present
	real matrix pm
	pm = _SaomGofExt("__nwsaom_last_presmat", J(0, 0, 0))
	if (rows(pm) == 0) return
	if (pd < 1 | pd > cols(pm)) return
	__nwsaom_last_present = pm[., pd]
}
/* nwsaom, after the fit's data are set up: haspres = the fit has composition change (present(), joinat()/leaveat(); after groups() only
   when given by the user), timed = joinat()/leaveat() without groups() (start-of-period activity __nwsaom_compstart); otherwise the
   activity at the waves where the periods start (__nwsaom_presentmat, n x waves) */
void SaomLastPresSet(real scalar haspres, real scalar timed) {
	external real matrix __nwsaom_last_presmat, __nwsaom_last_present
	real matrix pm
	if (!haspres) {
		__nwsaom_last_presmat = J(0, 0, 0)
		__nwsaom_last_present = J(0, 1, 0)
		return
	}
	if (timed) __nwsaom_last_presmat = *findexternal("__nwsaom_compstart")
	else {
		pm = *findexternal("__nwsaom_presentmat")
		__nwsaom_last_presmat = pm[., 1..(cols(pm) - 1)]
	}
	__nwsaom_last_present = __nwsaom_last_presmat[., 1]
}
/* the equation name <first wave>_to_<last wave>; Stata names have at most 32 characters, so long wave names are cut to 14 each */
string scalar SaomDepName(string scalar a, string scalar b) {
	if (ustrlen(a + "_to_" + b) <= 32) return(a + "_to_" + b)
	return(usubstr(a, 1, 14) + "_to_" + usubstr(b, 1, 14))
}
/* back to period 1 (after group postestimation, which subsets the presence to one group) */
void SaomSimPresReset() {
	external real matrix __nwsaom_last_present
	real matrix pm
	pm = _SaomGofExt("__nwsaom_last_presmat", J(0, 0, 0))
	if (rows(pm) == 0) __nwsaom_last_present = J(0, 1, 0)
	else __nwsaom_last_present = pm[., 1]
}

/* The fit identifier: nwsaom posts e(fitid) and keeps the same number here; a later nwsaom call invalidates it as soon as
   it starts to replace the Mata model of the last fit. estat (and nwsaom bayes) refuse when e(fitid) and the number kept here
   differ, for example after estimates restore of an earlier fit or after a refused nwsaom call. The identifier is the clock
   time in milliseconds plus a counter, so that estimates saved in another session never match by chance; no random numbers. */
real scalar SaomFitIdNew() {
	external real scalar __nwsaom_fitid, __nwsaom_fitseq
	if (rows(__nwsaom_fitseq) == 0) __nwsaom_fitseq = 0
	if (__nwsaom_fitseq >= .) __nwsaom_fitseq = 0
	__nwsaom_fitseq = mod(__nwsaom_fitseq + 1, 1000)
	__nwsaom_fitid = clock(c("current_date") + " " + c("current_time"), "DMYhms") + __nwsaom_fitseq
	return(__nwsaom_fitid)
}
void SaomFitIdInvalidate() {
	external real scalar __nwsaom_fitid
	__nwsaom_fitid = .
}
real scalar SaomFitIdIs(real scalar id) {
	pointer scalar p
	p = findexternal("__nwsaom_fitid")
	if (p == NULL) return(0)
	if (rows(*p) != 1 | cols(*p) != 1) return(0)
	if (*p >= .) return(0)
	return(*p == id)
}

/* Score-type tests (estat score): the phase-3 inputs of RSiena's ScoreTest(): the derivative matrix dfra, the covariance msf and the
   mean deviation fra of the statistics at the final estimate, with the flags of the parameters fixed by the user (the tested ones). */
void SaomStoreScoreInputs(real matrix D, real matrix S, real rowvector m, real rowvector fixedflag, real rowvector par, real matrix Zp, real matrix Sp) {
	external real matrix __nwsaom_score_D, __nwsaom_score_S, __nwsaom_score_Zp, __nwsaom_score_Sp
	external real rowvector __nwsaom_score_m, __nwsaom_score_fix, __nwsaom_score_par
	__nwsaom_score_D = D
	__nwsaom_score_S = S
	__nwsaom_score_m = m
	__nwsaom_score_fix = fixedflag
	__nwsaom_score_par = par
	__nwsaom_score_Zp = Zp
	__nwsaom_score_Sp = Sp
}

/* RSiena's EvaluateTestStatistic() (R/Sienatest.r) for the generalised score test (maxlike = FALSE). test, redundant: 1 x n 0/1.
   Returns (c, oneSided) and fills cov. */
real rowvector SaomScoreEval(real matrix D, real matrix S, real rowvector m, real rowvector test, real rowvector redundant) {
	real colvector it, if_
	real matrix d11, d21, id11, rg, sigma11, sigma12, sigma22, sigma21, v2, v6, v9, vav
	real colvector z1, z2, ov
	real scalar cvalue, oneSided
	it = selectindex(test')
	if_ = selectindex(!(test :| redundant)')
	d11 = D[if_, if_]
	d21 = D[it, if_]
	id11 = luinv(d11)
	if (hasmissing(id11)) return((., .))
	rg = d21 * id11
	sigma11 = S[if_, if_]
	sigma12 = S[if_, it]
	sigma22 = S[it, it]
	sigma21 = sigma12'
	z1 = m[if_]'
	z2 = m[it]'
	ov = z2 - rg * z1
	v2 = sigma21 - rg * sigma11
	v6 = v2 * id11' * d21'
	v9 = sigma22 - rg * sigma12 - v6
	vav = luinv(v9)
	if (hasmissing(vav)) return((., .))
	cvalue = ov' * vav * ov
	if (cvalue < 0) cvalue = 0
	oneSided = 0
	if (cols(it) == 1 | rows(it) == 1) if (length(it) == 1) {
		if (vav[1,1] > 0) oneSided = -ov[1] * sqrt(vav[1,1])
	}
	return((cvalue, oneSided))
}

/* estat score: joint test, tests of each tested parameter separately, one-step estimates. Results go to Stata matrices
   __nwsaom_score_res (tested x 2: c, oneSided), scalars __nwsaom_score_c, and matrix __nwsaom_score_onestep (1 x n). */
void SaomScoreRun(real rowvector test) {
	external real matrix __nwsaom_score_D, __nwsaom_score_S
	external real rowvector __nwsaom_score_m, __nwsaom_score_fix, __nwsaom_score_par
	real rowvector redundant, tt, joint, one, os
	real matrix res, D2
	real scalar k, n, j
	n = cols(__nwsaom_score_par)
	redundant = (__nwsaom_score_fix :& !test)
	joint = SaomScoreEval(__nwsaom_score_D, __nwsaom_score_S, __nwsaom_score_m, test, redundant)
	st_numscalar("__nwsaom_score_c", joint[1])
	st_numscalar("__nwsaom_score_df", sum(test))
	res = J(sum(test), 2, .)
	j = 0
	for (k=1; k<=n; k++) {
		if (test[k]) {
			j++
			tt = J(1, n, 0)
			tt[k] = 1
			one = SaomScoreEval(__nwsaom_score_D, __nwsaom_score_S, __nwsaom_score_m, tt, redundant :| (test :& !tt))
			res[j, .] = one
		}
	}
	st_matrix("__nwsaom_score_res", res)
	D2 = luinv(__nwsaom_score_D)
	os = (-D2 * __nwsaom_score_m')'
	st_matrix("__nwsaom_score_onestep", __nwsaom_score_par + os)
	st_numscalar("__nwsaom_score_oneS", (sum(test) == 1 ? joint[2] : 0))
}

/* estat timetest (RSiena's sienaTimeTest): a score-type test of the hypothesis that each effect has the same parameter in every period.
   The model is augmented by one dummy parameter per effect and period 2..P (the effect is theta + delta_period in that period);
   under the null all deltas are 0. The statistics of the dummy (j, q) are the period-q deviations of statistic j, and the augmented
   derivative matrix is made of the per-period derivative matrices D_q = cov(Z_q, S_q): d z_k / d delta_(j,q) = D_q[k,j],
   d z_(k,p) / d theta_j = D_p[k,j], d z_(k,p) / d delta_(j,q) = 1(p = q) D_q[k,j].
   Results in Stata matrices: __nwsaom_tt_joint (c, df), __nwsaom_tt_effect (neff x 2), __nwsaom_tt_indiv (ndummies x 3: c, onestep delta,
   period), and the effect indices in __nwsaom_tt_eff. effects: 1 x ptot 0/1 of the effects to test. */
void SaomTimeTestRun(real scalar nper, real rowvector effects, real scalar neffpar, real scalar fixrates, | real matrix grp) {
	external real matrix __nwsaom_score_Zp, __nwsaom_score_Sp
	external real rowvector __nwsaom_score_fix, __nwsaom_score_par
	real matrix Zq2, Dq2
	real scalar ptot, K, q, j, k, i, ne, nd, N, idx, r
	real matrix Dq, Ztot, Daug, Saug, Zaug, Zq, Sq, Dsum, D2, res, effres
	real rowvector maug, eff, test, redundant, ev, jt, one, dq, os, tt
	real colvector dumq, dumj, keep

	ptot = cols(__nwsaom_score_par)
	K = rows(__nwsaom_score_Zp)
	eff = select((1..ptot), effects :& !__nwsaom_score_fix)
	ne = cols(eff)
	nd = ne * (nper - 1)
	N = ptot + nd
	Ztot = J(K, ptot, 0)
	Dsum = J(ptot, ptot, 0)
	Daug = J(N, N, 0)
	Zaug = J(K, N, 0)
	dumq = J(nd, 1, 0)
	dumj = J(nd, 1, 0)
	for (q=1; q<=nper; q++) {
		Zq = __nwsaom_score_Zp[., ((q-1)*ptot+1)..(q*ptot)]
		Sq = __nwsaom_score_Sp[., ((q-1)*ptot+1)..(q*ptot)]
		Ztot = Ztot + Zq
		Dq = ((Zq :- mean(Zq))' * (Sq :- mean(Sq))) / K
		Dsum = Dsum + Dq
		Zq2 = Zq
		Dq2 = Dq
		if (q >= 2) {
			for (j=1; j<=ne; j++) {
				idx = ptot + (j-1)*(nper-1) + (q-1)
				dumq[idx - ptot] = q
				dumj[idx - ptot] = eff[j]
				Zaug[., idx] = Zq2[., eff[j]]
				// rows: total statistics k, columns: dummy (j, q) = D_q[k, eff j]
				Daug[1..ptot, idx] = Dq[., eff[j]]
				// rows: the dummy statistics of period q (k, q), columns: theta_l and dummy (j, q)
				for (k=1; k<=ne; k++) {
					i = ptot + (k-1)*(nper-1) + (q-1)
					Daug[i, 1..ptot] = Dq2[eff[k], .]
					Daug[i, idx] = Dq2[eff[k], eff[j]]
				}
			}
		}
	}
	Zaug[., 1..ptot] = Ztot
	Daug[1..ptot, 1..ptot] = Dsum
	maug = mean(Zaug)
	Saug = variance(Zaug)
	test = (J(1, ptot, 0), J(1, nd, 1))
	redundant = (__nwsaom_score_fix, J(1, nd, 0))
	if (fixrates & neffpar < ptot) redundant[(neffpar+1)..ptot] = J(1, ptot - neffpar, 1)
	jt = SaomScoreEval(Daug, Saug, maug, test, redundant)
	st_matrix("__nwsaom_tt_joint", (jt[1], nd))
	// effect-wise: all dummies of one effect, the other dummies left out
	effres = J(ne, 2, .)
	for (j=1; j<=ne; j++) {
		tt = J(1, N, 0)
		for (q=2; q<=nper; q++) tt[ptot + (j-1)*(nper-1) + (q-1)] = 1
		one = SaomScoreEval(Daug, Saug, maug, tt, redundant :| (test :& !tt))
		effres[j, .] = (one[1], nper - 1)
	}
	st_matrix("__nwsaom_tt_effect", effres)
	// individual dummies
	res = J(nd, 3, .)
	for (i=1; i<=nd; i++) {
		tt = J(1, N, 0)
		tt[ptot + i] = 1
		one = SaomScoreEval(Daug, Saug, maug, tt, redundant :| (test :& !tt))
		res[i, 1] = one[1]
		res[i, 3] = dumq[i]
	}
	keep = (fixrates & neffpar < ptot ? ((1..neffpar), (ptot+1)..N) : (1..N))
	os = J(1, N, 0)
	os[keep] = (-luinv(Daug[keep, keep]) * maug[keep]')'
	for (i=1; i<=nd; i++) res[i, 2] = os[ptot + i]
	st_matrix("__nwsaom_tt_indiv", res)
	// several groups (RSiena's GroupTest): per group the partial score test of the dummies of its periods, the other dummies left out; the first group
	// contains the reference period, so it gets the transformed test of the sum of the dummies of every effect
	if (args() >= 5) if (cols(grp) == nper) for (r=1; r<=rows(grp); r++) {
		real matrix gres, AA, A1, Dg, Sg
		real rowvector mg, tg
		real scalar g, G2, nn, jj, qq
		real rowvector gp
		gp = grp[r, .]
		real colvector nullidx
		G2 = max(gp)
		gres = J(G2, 2, .)
		for (g=2; g<=G2; g++) {
			tt = J(1, N, 0)
			for (j=1; j<=ne; j++) for (qq=2; qq<=nper; qq++) if (gp[qq] == g) tt[ptot + (j-1)*(nper-1) + (qq-1)] = 1
			one = SaomScoreEval(Daug, Saug, maug, tt, redundant :| (test :& !tt))
			gres[g, .] = (one[1], sum(tt))
		}
		nullidx = selectindex(!redundant[1..ptot])'
		nn = rows(nullidx)
		A1 = J(nn, N, 0)
		for (jj=1; jj<=nn; jj++) A1[jj, nullidx[jj]] = 1
		AA = A1 \ J(ne, N, 0)
		for (j=1; j<=ne; j++) for (qq=2; qq<=nper; qq++) AA[nn + j, ptot + (j-1)*(nper-1) + (qq-1)] = 1
		Dg = AA * Daug * AA'
		Sg = AA * Saug * AA'
		mg = (AA * maug')'
		tg = (J(1, nn, 0), J(1, ne, 1))
		one = SaomScoreEval(Dg, Sg, mg, tg, J(1, nn + ne, 0))
		gres[1, .] = (one[1], ne)
		st_matrix((r == 1 ? "__nwsaom_tt_group" : "__nwsaom_tt_periodtest"), gres)
	}
	st_matrix("__nwsaom_tt_eff", eff)
	st_matrix("__nwsaom_tt_onestep", __nwsaom_score_par + os[1..ptot])
}

/* estat importance (RSiena's sienaRI(), R/sienaRI.r): for every inter-wave period the change contributions of every ego i and alternative j on the
   START network of the period come from the plugin (CONTRIBK); the choice distribution of ego i is exp(theta' c_ij) / sum_j exp(theta' c_ij); the
   importance of effect k for ego i is the L1 distance between that distribution and the one with theta_k set to 0, the relative importance its
   share among the effects, averaged over the egos. Also the semi-standardised estimates theta_k * sigma_k (sigma: the within-ego standard
   deviation of the contributions) and the certainty R_H = 1 - entropy / log(choices). Results in Stata matrices __nwsaom_imp_*. */
/* one period of the importance calculation. Cm[k] is the (actors x choices) matrix of the change contributions of effect k; a choice that is
   not available (a structural dyad, a behavior step beyond the range) is missing. Returns the expected relative importance (eRI), the
   expected importance (eI) and the sigma of every effect, and the certainty R_H. As RSiena's expectedRelativeImportance(): the choices of an
   actor are those available for every effect, an actor with fewer than two does not count. */
void SaomImpPeriod(pointer(real matrix) rowvector Cm, real rowvector theta, real colvector eRI, real colvector eI, real colvector sg, real scalar rh) {
	real scalar K, n, nc, i, k, nvalid, mx, ent
	real matrix X, RIm, SIG, Lw
	real rowvector ok, sel, u, p, th, pk
	real colvector cert, valid
	K = cols(theta)
	n = rows(*Cm[1])
	nc = cols(*Cm[1])
	RIm = J(K, n, .)
	SIG = J(K, n, .)
	cert = J(n, 1, .)
	nvalid = 0
	for (i=1; i<=n; i++) {
		ok = J(1, nc, 1)
		for (k=1; k<=K; k++) ok = ok :* ((*Cm[k])[i, .] :< .)
		if (sum(ok) < 2) continue
		nvalid++
		sel = selectindex(ok)
		X = J(K, cols(sel), 0)
		for (k=1; k<=K; k++) X[k, .] = (*Cm[k])[i, sel]
		u = theta * X
		mx = max(u)
		p = exp(u :- mx)
		p = p / sum(p)
		for (k=1; k<=K; k++) {
			th = theta
			th[k] = 0
			pk = exp(th * X :- max(th * X))
			pk = pk / sum(pk)
			RIm[k, i] = sum(abs(p :- pk))
			SIG[k, i] = sqrt(variance(X[k, .]'))
		}
		ent = -sum(p :* ln(p :+ (p :== 0)))
		cert[i] = 1 - ent / ln(cols(sel))
	}
	valid = selectindex(colsum(RIm :< .)' :> 0)
	RIm = RIm[., valid]
	SIG = SIG[., valid]
	Lw = RIm :/ colsum(RIm)
	eRI = rowsum(Lw) / nvalid
	eI = rowsum(RIm) / nvalid
	sg = sqrt(rowsum(SIG :^ 2) / nvalid)
	rh = mean(cert[valid])
}

void SaomImportanceRun(pointer(class SaomGraph scalar) rowvector Gstart, real scalar P, class SaomModel scalar M, real rowvector theta) {
	class SaomBehaviorModel scalar Md
	Md = SaomBehaviorModel()
	SaomImportanceCore(Gstart, P, M, theta, Md, J(1, 0, NULL), 0, 0, J(1, 0, 0), 0)
}
void SaomImportanceRunB(pointer(class SaomGraph scalar) rowvector Gstart, real scalar P, class SaomModel scalar M, real rowvector theta,
	class SaomBehaviorModel scalar Mbeh, pointer(real colvector) rowvector Behwaves, real scalar behmin, real scalar behmax, real rowvector thetab) {
	SaomImportanceCore(Gstart, P, M, theta, Mbeh, Behwaves, behmin, behmax, thetab, 1)
}
void SaomImportanceCore(pointer(class SaomGraph scalar) rowvector Gstart, real scalar P, class SaomModel scalar M, real rowvector theta,
	class SaomBehaviorModel scalar Mbeh, pointer(real colvector) rowvector Behwaves, real scalar behmin, real scalar behmax, real rowvector thetab, real scalar coev) {
	struct SaomNativeConfig scalar cfg
	struct SaomBehaviorNativeConfig scalar cfgB
	pointer(real matrix) rowvector Cm, Cb
	real matrix expRI, expI, sigmas, st0, X0, mk, mkw, expRIb, expIb, sigmasb
	real rowvector RH, RHb
	real colvector eRI, eI, sg
	real scalar n, K, Kb, w, k, junk, ver, rh, overallMean
	real colvector allb
	pointer(real matrix) rowvector noev
	string scalar origframe

	n = (*Gstart[1]).n
	st0 = _SaomGofExt("__nwsaom_last_struct", J(0, 0, 0))
	K = cols(theta)
	if (K != M.nterms) {
		errprintf("{p 0 2 2}estat importance: the coefficient vector does not match the model.{p_end}\n")
		exit(198)
	}
	cfg = SaomNativeSetup(M)
	ver = SaomNativePluginVersion()
	if (!cfg.eligible | !SaomNativeAvailable() | ver < (coev ? 66 : 63)) {
		errprintf("estat importance needs the native plugin (version " + (coev ? "66" : "63") + " or later) and a model the plugin covers.\n")
		exit(198)
	}
	Kb = 0
	if (coev) {
		cfgB = SaomBehaviorNativeSetup(Mbeh)
		if (!cfgB.eligible | any(cfgB.fntype :!= 0)) {
			errprintf("{p 0 2 2}estat importance is not available with a behavior effect that has no native implementation or with endowment/creation effects.{p_end}\n")
			exit(198)
		}
		Kb = Mbeh.nterms
		if (cols(thetab) != Kb) {
			errprintf("{p 0 2 2}estat importance: the behavior coefficients do not match the model.{p_end}\n")
			exit(198)
		}
		allb = *Behwaves[1]
		for (w=2; w<=cols(Behwaves); w++) allb = allb \ *Behwaves[w]
		overallMean = SaomBehCentre(allb)
		noev = J(1, P, NULL)
		SaomBatchSetup(Gstart, P, cfg, cfgB.termcodes, Behwaves, behmin, behmax, Mbeh.simMean, overallMean, 0, J(0, 3, 0), J(n, P, 0), 0, J(n, P, 1), cfgB.fntype, 0, J(0, 0, 0), noev)
	}
	else SaomBatchSetup(Gstart, P, cfg, J(1,0,0), J(1,0,NULL), 0, 0, 0, 0, 0, J(0,3,0), J(n,P,0), 0, J(n,P,1))
	origframe = st_framecurrent()
	stata("capture frame drop __saom_contrib")
	stata("frame create __saom_contrib")
	st_framecurrent("__saom_contrib")
	st_addobs(n)
	junk = st_addvar("double", "c" :+ strofreal(1..n))
	stata("capture program saomnativesim, plugin using(" + char(34) + SaomNativePluginPath() + char(34) + ")")
	expRI = J(K, P, .)
	expI = J(K, P, .)
	sigmas = J(K, P, .)
	RH = J(1, P, .)
	expRIb = J(Kb, P, .)
	expIb = J(Kb, P, .)
	sigmasb = J(Kb, P, .)
	RHb = J(1, P, .)
	mk = J(0, 0, 0)
	if (rows(st0) > 0) {
		mk = (st0 :!= 0)
		_diag(mk, 0)
		mk = (mk :== 0)		// 1 = the choice is available
	}
	for (w=1; w<=P; w++) {
		Cm = J(1, K, NULL)
		mkw = (SaomStructOn() ? SaomStructAvail(w, n, mk) : mk)
		for (k=1; k<=K; k++) {
			stata("plugin call saomnativesim " + invtokens("c" :+ strofreal(1..n)) + ", " + char(34) + "CONTRIBK|" + strofreal(w) + " " + strofreal(k) + char(34))
			X0 = st_data((1::n), (1..n))
			if (rows(mkw) > 0) X0 = X0 :/ mkw
			Cm[k] = &(X0 :+ 0)
		}
		SaomImpPeriod(Cm, theta, eRI, eI, sg, rh)
		expRI[., w] = eRI
		expI[., w] = eI
		sigmas[., w] = sg
		RH[w] = rh
		for (k=1; k<=K; k++) Cm[k] = NULL
		if (coev) {
			Cb = J(1, Kb, NULL)
			for (k=1; k<=Kb; k++) {
				stata("plugin call saomnativesim c1 c2, " + char(34) + "CONTRIBB|" + strofreal(w) + " " + strofreal(k) + char(34))
				X0 = st_data((1::n), (1, 2))
				X0 = (X0[., 1], J(n, 1, 0), X0[., 2])
				Cb[k] = &(X0 :+ 0)
			}
			SaomImpPeriod(Cb, thetab, eRI, eI, sg, rh)
			expRIb[., w] = eRI
			expIb[., w] = eI
			sigmasb[., w] = sg
			RHb[w] = rh
			for (k=1; k<=Kb; k++) Cb[k] = NULL
		}
	}
	st_framecurrent(origframe)
	stata("capture frame drop __saom_contrib")
	stata("plugin call saomnativesim, " + char(34) + "BATCHCLEAN|" + char(34))
	st_matrix("__nwsaom_imp_RI", expRI)
	st_matrix("__nwsaom_imp_I", expI)
	st_matrix("__nwsaom_imp_sigmas", sigmas)
	st_matrix("__nwsaom_imp_sigma", sqrt(rowsum(sigmas :^ 2) / P))
	st_matrix("__nwsaom_imp_RH", RH)
	if (coev) {
		st_matrix("__nwsaom_impb_RI", expRIb)
		st_matrix("__nwsaom_impb_I", expIb)
		st_matrix("__nwsaom_impb_sigmas", sigmasb)
		st_matrix("__nwsaom_impb_sigma", sqrt(rowsum(sigmasb :^ 2) / P))
		st_matrix("__nwsaom_impb_RH", RHb)
	}
}

/* estat simulate: summary statistics of one simulated (or observed) network, row (., period, ties, mutual dyads, transitive triples, behavior mean) */
real rowvector SaomSimSummary(real matrix A, real scalar pd, real scalar behmean) {
	real matrix B
	B = A :!= 0
	_diag(B, 0)
	return((., pd, sum(B), sum(B :* B') / 2, sum((B * B) :* B), behmean))
}

real scalar SaomGofSimNet(class SaomGraph scalar G, class SaomModel scalar M,
	real rowvector theta, real scalar rate, real scalar symtype,
	real matrix rcattr, real rowvector rccoef) {

	struct SaomNativeConfig scalar cfg
	struct SaomCountedResult scalar r
	real rowvector fn
	real matrix st
	real colvector pr
	real scalar native, hasfn, hasst, haspr

	fn = _SaomGofExt("__nwsaom_last_fntype", J(1, 0, 0))
	st = _SaomGofExt("__nwsaom_last_struct", J(0, 0, 0))
	pr = _SaomGofExt("__nwsaom_last_present", J(0, 1, 0))
	if (rows(pr) != G.n) pr = J(0, 1, 0)
	if (cols(fn) != M.nterms) fn = J(1, M.nterms, 0)
	hasfn = any(fn :!= 0)
	hasst = (rows(st) > 0)
	haspr = (rows(pr) > 0)
	cfg = SaomNativeSetup(M)
	native = cfg.eligible & SaomNativeAvailable()
	if (native & (hasfn | hasst | cols(rccoef) > 1)) native = (SaomNativePluginVersion() >= 11)
	if (native) {
		if (hasfn) cfg.fntype = fn
		if (hasst) cfg.structpairs = SaomMaskToDyadList(st :== 1)
		SaomStructSend1(G.n)
		SaomUpDownSend1((args() >= 3 ? symtype : 0))
		if (rows(rcattr) > 0) r = SaomSimulateIntervalNative(G, M, cfg, theta, rate, 1, 0, J(0, 2, 0), (haspr ? pr : J(0, 1, 0)), symtype, rcattr, rccoef)
		else r = SaomSimulateIntervalNative(G, M, cfg, theta, rate, 1, 0, J(0, 2, 0), (haspr ? pr : J(0, 1, 0)), symtype)
		return(1)
	}
	if (SaomStructOn()) {
		errprintf("{p 0 2 2}estat gof/simulate with structural zeros and ones needs the native plugin of this release (no Mata implementation).{p_end}\n")
		exit(198)
	}
	if (symtype != 0) {
		errprintf("{p 0 2 2}estat gof needs the native (C) simulator for a non-directed fit.{p_end}\n")
		exit(498)
	}
	if (rows(rcattr) > 0) r = SaomSimIntCountedRateCov(G, M, theta, rate, rcattr, rccoef, (haspr ? pr : J(G.n, 1, 1)), fn)
	else r = SaomSimulateIntervalCounted(G, M, theta, rate, (haspr ? pr : J(G.n, 1, 1)), fn, (hasst ? st : J(0, 0, 0)))
	return(0)
}

real scalar SaomGofSimCoev(class SaomGraph scalar G, class SaomModel scalar M, real rowvector thetaNet,
	class SaomBehavior scalar Beh, class SaomBehaviorModel scalar Mbeh, real rowvector thetaBeh,
	real scalar rateNet, real scalar rateBeh, | real scalar symtype) {

	struct SaomNativeConfig scalar cfg
	struct SaomBehaviorNativeConfig scalar cfgBeh
	struct SaomCoevScoredResult scalar r
	struct SaomCoevResult scalar rm
	real scalar native, st
	real colvector pr

	cfg = SaomNativeSetup(M)
	cfgBeh = SaomBehaviorNativeSetup(Mbeh)
	native = cfg.eligible & cfgBeh.eligible & SaomNativeAvailable()
	if (native) native = (SaomNativePluginVersion() >= (cfgBeh.needv154 ? 154 : (any(cfgBeh.fntype :!= 0) ? 12 : 3)))
	// composition change: the actors active at the start of the simulated period (SaomSimPresSet())
	pr = _SaomGofExt("__nwsaom_last_present", J(0, 1, 0))
	if (rows(pr) != G.n) pr = J(0, 1, 0)
	if (native) {
		SaomStructSend1(G.n)
		SaomUpDownSend1((args() >= 4 ? symtype : 0))
		// a non-directed relation: the model type of the fit (placeholders for the missing-data arguments)
		st = 0
		if (args() >= 9) st = symtype
		if (st != 0 | rows(pr) > 0) {
			r = SaomSimulateIntervalCoevNative(G, M, cfg, thetaNet, Beh, Mbeh, cfgBeh, thetaBeh, rateNet, rateBeh, 1, J(0, 2, 0), J(G.n, 1, 0), pr, st)
			return(1)
		}
		r = SaomSimulateIntervalCoevNative(G, M, cfg, thetaNet, Beh, Mbeh, cfgBeh, thetaBeh, rateNet, rateBeh, 1)
		return(1)
	}
	if (SaomStructOn()) {
		errprintf("{p 0 2 2}estat gof/simulate with structural zeros and ones needs the native plugin of this release (no Mata implementation).{p_end}\n")
		exit(198)
	}
	if (args() >= 9) if (symtype != 0) {
		errprintf("{p 0 2 2}estat gof/simulate needs the native (C) simulator for a non-directed fit.{p_end}\n")
		exit(498)
	}
	rm = SaomSimulateIntervalCoev(G, M, thetaNet, Beh, Mbeh, thetaBeh, rateNet, rateBeh)
	return(0)
}

/* SaomNativePluginVersion(): the saom_sim plugin's protocol version
   (native/saom_sim.c's SAOM_NATIVE_VERSION), obtained from one trivial
   probe call (2 actors, rate 0, so no ministep runs). 0 when the plugin is
   missing or predates the version scalar. The co-evolution estimators need
   version >= 3 (per-variable ministep counts, network distance, behsim, lagged behavior statistics,
   centered avAlt); with an older binary they use the Mata simulator. The
   network-only estimator needs version >= 5 for the network distance of
   a network-only model and for its batch path; with an older binary it
   reads the simulated network back and counts the distance in Mata. */
real scalar SaomNativePluginVersion(){
	external string scalar __saom_ver_path
	external real scalar __saom_ver_val
	string scalar origframe, pth
	real scalar v, __junk

	if (!SaomNativeAvailable()) return(0)
	// cached per plugin path: the probe below is a plugin CALL, which re-initialises the plugin's single-call state
	// (it resets the behsim range, for one), so it must never run between a batch setup and the batch runs
	pth = SaomNativePluginPath()
	if (rows(__saom_ver_path) == 1 & rows(__saom_ver_val) == 1) if (__saom_ver_path == pth) return(__saom_ver_val)
	origframe = st_framecurrent()
	stata("capture frame drop __saom_native_probe")
	stata("frame create __saom_native_probe")
	st_framecurrent("__saom_native_probe")
	st_addobs(2)
	__junk = st_addvar("double", ("v1", "v2"))
	stata("capture scalar drop __saom_native_version")
	stata("capture program saomnativesim, plugin using(" + char(34) + SaomNativePluginPath() + char(34) + ")")
	// n directed nties rate seed nattr nterms [tc ai p1] theta want_score
	// nbehterms condmode target hasmiss nmiss haspresent symtype hasratecov
	stata("capture plugin call saomnativesim v1 v2, " + char(34) + "2 1 0 0 1 0 1 1 0 0 0 0 0 0 0 0 0 0 0 0" + char(34))
	st_framecurrent(origframe)
	stata("capture frame drop __saom_native_probe")
	v = st_numscalar("__saom_native_version")
	if (rows(v) == 0) return(0)
	if (v == .) return(0)
	__saom_ver_path = pth
	__saom_ver_val = v
	return(v)
}

/* Stata rejects plugin-call options longer than a few thousand characters
   ("too many options" / "options too long"). A long BATCHSETUP string is cut
   at spaces: every piece after the first is sent in its own short
   BATCHARG| call (the plugin buffers them) and the first piece is returned
   for the BATCHSETUP call itself, to which the plugin appends the buffer. */
string scalar SaomSendTail(string scalar s)
{
	string scalar head, piece
	real scalar cut
	if (strlen(s) <= 2500) return(s)
	if (SaomNativePluginVersion() < 153) return(s)		// an older plugin does not know BATCHARG
	cut = 2500
	while (cut > 1 & substr(s, cut, 1) != " ") cut--
	if (cut <= 1) cut = 2500
	head = substr(s, 1, cut - 1)
	s = substr(s, cut, .)		// the cut space starts the next piece
	while (strlen(s) > 0) {
		cut = min((strlen(s), 2500))
		if (cut < strlen(s)) while (cut > 1 & substr(s, cut + 1, 1) != " ") cut--
		if (cut <= 1) cut = min((strlen(s), 2500))
		piece = substr(s, 1, cut)
		stata("plugin call saomnativesim, " + char(34) + "BATCHARG|" + piece + char(34))
		s = substr(s, cut + 1, .)
	}
	return(head)
}

/* ===================================================================
   Batch simulation (plugin protocol >= 4, 2026-10-01): the estimator
   hands the plugin every period's starting data ONCE
   (SaomBatchSetup()), then asks for K independent simulations at a time
   (SaomBatchRun()); the plugin runs them on worker threads. Replicate k,
   period pd draws from its own random stream seeded from (seed, k, pd),
   with `seed' drawn from Stata's RNG once per SaomBatchRun() call, so a
   given `set seed' gives the same result whatever the number of threads.

   SaomCores(): threads to use - the Mata external __nwsaom_cores (set
   by nwsaom.ado's cores() option), 0 or unset = all physical cores.
   =================================================================== */
real scalar SaomCores(){
	pointer(real scalar) scalar p
	real matrix v
	// 1.5.2: read from the Stata scalar __nwsaom_ncores (set with the external): findexternal() slows down with the
	// number of Mata globals (0.4 ms after a fit with 200 actors), and this runs once per Robbins-Monro step
	v = st_numscalar("__nwsaom_ncores")
	if (rows(v) == 1 & cols(v) == 1) if (v < .) return(v > 0 ? v : 0)
	p = findexternal("__nwsaom_cores")
	if (p == NULL) return(0)
	if (*p == .) return(0)
	return(*p)
}

void SaomBatchSetup(pointer(class SaomGraph scalar) rowvector Gwaves, real scalar P,
	struct SaomNativeConfig scalar cfg, real rowvector behtermcodes,
	pointer(real colvector) rowvector Behwaves, real scalar behmin, real scalar behmax,
	real scalar simMean, real scalar overallMean, real scalar hasmiss, real matrix missDyadsPd,
	real matrix missBehPd, real scalar haspresent, real matrix presentPd,
	| real rowvector behfntype, real scalar symtype, real matrix rcattr, pointer(real matrix) rowvector compEv) {

	real matrix E, t, EV, attrmat
	real scalar k
	real scalar n, pd, nattr, nbeh, nrows, i, junk, sframe, ntv, grpcol, hasms
	real matrix bsm
	string rowvector names
	string scalar origframe, argstr

	n = (*Gwaves[1]).n
	E = J(0, 3, 0)
	for (pd=1; pd<=P; pd++) {
		t = (*Gwaves[pd]).all_ties()
		if (rows(t) > 0) E = E \ (J(rows(t), 1, pd), t)
	}
	nattr = cols(cfg.attrmat)
	grpcol = 0
	attrmat = cfg.attrmat
	if (SaomGroupsMode()) {
		// protocol 141: the group of every actor is one more attribute column (the last one)
		attrmat = (rows(attrmat) > 0 ? attrmat : J(n, 0, 0)), SaomGroupsId()
		nattr = nattr + 1
		grpcol = nattr
	}
	nbeh = cols(behtermcodes)
	EV = J(0, 4, 0)
	if (args() >= 18) for (pd=1; pd<=P; pd++) if (compEv[pd] != NULL) if (rows(*compEv[pd]) > 0) EV = EV \ (J(rows(*compEv[pd]), 1, pd), *compEv[pd])
	nrows = max((rows(E), n, rows(missDyadsPd), rows(cfg.structpairs), rows(EV), 1))

	names = ("e_pd", "e_i", "e_j")
	for (i=1; i<=nattr; i++) names = names, "a" + strofreal(i)
	if (nbeh > 0) for (pd=1; pd<=P; pd++) names = names, "b" + strofreal(pd)
	if (hasmiss) {
		names = names, ("m_pd", "m_i", "m_j")
		if (nbeh > 0) for (pd=1; pd<=P; pd++) names = names, "mb" + strofreal(pd)
	}
	if (haspresent) for (pd=1; pd<=P; pd++) names = names, "pr" + strofreal(pd)
	bsm = SaomBehStartMiss()
	hasms = (nbeh > 0 & hasmiss & cols(bsm) == P)
	ntv = cols(cfg.tvcol)
	for (k=1; k<=ntv; k++) for (pd=1; pd<=P; pd++) names = names, "tv" + strofreal(k) + "_" + strofreal(pd)
	sframe = (rows(cfg.structpairs) > 40)
	if (sframe) names = names, ("st_i", "st_j")
	if (rows(EV) > 0) names = names, ("ev_p", "ev_t", "ev_a", "ev_k")
	if (hasms) for (pd=1; pd<=P; pd++) names = names, "ms" + strofreal(pd)
	names = names, SaomBehDyNames(n)

	origframe = st_framecurrent()
	stata("capture frame drop __saom_batch")
	stata("frame create __saom_batch")
	st_framecurrent("__saom_batch")
	st_addobs(nrows)
	junk = st_addvar("double", names)
	SaomBehDyStore(n)
	if (rows(E) > 0) st_store((1::rows(E)), ("e_pd", "e_i", "e_j"), E)
	for (i=1; i<=nattr; i++) st_store((1::n), "a" + strofreal(i), attrmat[1::n, i])
	if (nbeh > 0) for (pd=1; pd<=P; pd++) st_store((1::n), "b" + strofreal(pd), *Behwaves[pd])
	if (hasmiss) {
		if (rows(missDyadsPd) > 0) st_store((1::rows(missDyadsPd)), ("m_pd", "m_i", "m_j"), missDyadsPd)
		if (nbeh > 0) for (pd=1; pd<=P; pd++) st_store((1::n), "mb" + strofreal(pd), missBehPd[., pd])
	}
	if (haspresent) for (pd=1; pd<=P; pd++) st_store((1::n), "pr" + strofreal(pd), presentPd[., pd])
	for (k=1; k<=ntv; k++) for (pd=1; pd<=P; pd++) st_store((1::n), "tv" + strofreal(k) + "_" + strofreal(pd), cfg.tvmat[., (k-1)*P + pd])
	if (sframe) st_store((1::rows(cfg.structpairs)), ("st_i", "st_j"), cfg.structpairs)
	if (rows(EV) > 0) st_store((1::rows(EV)), ("ev_p", "ev_t", "ev_a", "ev_k"), EV)
	if (hasms) for (pd=1; pd<=P; pd++) st_store((1::n), "ms" + strofreal(pd), bsm[., pd])

	argstr = "BATCHSETUP" + SaomBatchSlotTag() + "|" + strofreal(n) + " " + strofreal(P) + " " + strofreal(nattr) + " " + strofreal(cols(cfg.termcodes))
	for (i=1; i<=cols(cfg.termcodes); i++) argstr = argstr + " " + strofreal(cfg.termcodes[i]) + " " + strofreal(cfg.attridx[i]) + " " + strofreal(cfg.p1[i], "%25.17g")
	argstr = argstr + " " + strofreal(nbeh)
	for (i=1; i<=nbeh; i++) argstr = argstr + " " + strofreal(behtermcodes[i])
	argstr = argstr + " " + strofreal(behmin, "%25.17g") + " " + strofreal(behmax, "%25.17g") + " " + strofreal(simMean, "%25.17g") + " " + strofreal(overallMean, "%25.17g")
	argstr = argstr + " " + strofreal(hasmiss) + " " + strofreal(haspresent) + " " + strofreal(rows(E)) + " " + strofreal(rows(missDyadsPd))
	// protocol 11 trailer: model trailer, symtype, ratecov() covariates
	argstr = argstr + SaomTrailer11(cfg, cols(cfg.termcodes), (args() >= 15 ? behfntype : J(1, nbeh, 0)), sframe)
	argstr = argstr + " " + strofreal(args() >= 16 ? symtype : 0)
	if (args() >= 17 & rows(rcattr) > 0) {
		argstr = argstr + " " + strofreal(cols(rcattr))
		for (k=1; k<=cols(rcattr); k++) for (i=1; i<=n; i++) argstr = argstr + " " + strofreal(rcattr[i,k], "%25.17g")
	}
	else argstr = argstr + " 0"
	// protocol 21: no extra behaviors (MB trailer), then the attributes that vary by period
	argstr = argstr + " 0 " + strofreal(ntv)
	for (k=1; k<=ntv; k++) argstr = argstr + " " + strofreal(cfg.tvcol[k])
	argstr = argstr + " " + strofreal(rows(EV))		// protocol 27: composition-change events (in the frame's last four columns)
	argstr = argstr + SaomBehCovTrailer(n)
	argstr = argstr + SaomBehDyTrailer(n)
	argstr = argstr + SaomSRTrailer() + SaomBehVarTrailer() + SaomRCTVTrailer() + SaomBRTrailer()
	if (grpcol > 0 | hasms) argstr = argstr + " " + strofreal(grpcol) + (grpcol > 0 ? SaomGroupsTrailer(P) + SaomGroupsBehTrailer(P) : "")
	if (hasms) argstr = argstr + " 1"

	stata("capture program saomnativesim, plugin using(" + char(34) + SaomNativePluginPath() + char(34) + ")")
	if (strtoreal(st_global("NWSAOM_TRACE")) == 4) printf("TRACE BATCHSETUP argument string: %f characters\n", strlen(argstr))
	argstr = SaomSendTail(argstr)
	stata("plugin call saomnativesim " + invtokens(names) + ", " + char(34) + argstr + char(34))
	st_framecurrent(origframe)
	stata("capture frame drop __saom_batch")
}

/* K replicates at the given parameters. condmode=0: K x (2*(pNet+pBeh)
   + 6*P) - summed statistics (network, then lagged behavior), summed
   scores, then per period (netdist, behdist, stepsNet, stepsBeh,
   nchanges, nchangesBeh). condmode=1: K x P conditional times (rates
   must be 1 and `targets' the per-period target distances). condmode=2:
   conditional simulation (rates 1, `targets' the distances) with the
   condmode-0 output plus a 7th per-period column, the time. */
real matrix SaomBatchRun(real scalar P, real scalar pNet, real scalar pBeh,
	real rowvector thetaNet, real rowvector thetaBeh, real rowvector ratesNet,
	real rowvector ratesBeh, real rowvector targets, real scalar K,
	real scalar want_score, real scalar condmode, | real rowvector ratecoef, real scalar perper, real scalar wantint) {

	real scalar W, i, seed, junk, nrc, doper, dowint
	string rowvector names
	string scalar origframe, argstr
	real matrix out

	// protocol 11: with ratecov(), per covariate the summed statistic and
	// score in 2 more columns
	nrc = (args() >= 12 ? cols(ratecoef) : 0)
	doper = (args() >= 13 ? (perper != 0 & condmode != 1) : 0)
	dowint = (args() >= 14 ? (wantint != 0 & condmode != 1) : 0)
	W = (condmode == 1) ? P : 2*(pNet + pBeh) + (condmode == 2 ? 7 : 6)*P + 2*nrc + doper * P * (2*(pNet + pBeh) + 2*nrc) + dowint * 2 * P
	names = J(1, W, "")
	for (i=1; i<=W; i++) names[i] = "o" + strofreal(i)
	origframe = st_framecurrent()
	// phase 2 calls this once per Robbins-Monro step: only touch the
	// frame when it is missing or too small
	if (!st_frameexists("__saom_batch_out")) stata("frame create __saom_batch_out")
	st_framecurrent("__saom_batch_out")
	if (st_nvar() < W) for (i=st_nvar()+1; i<=W; i++) junk = st_addvar("double", names[i])
	if (st_nobs() < K) st_addobs(K - st_nobs())

	seed = floor(runiform(1,1) * 2147483647)
	argstr = "BATCHRUN|" + strofreal(K) + " " + strofreal(seed, "%12.0f") + " " + strofreal(SaomCores()) + " " + strofreal(want_score) + " " + strofreal(condmode)
	// one vectorised strofreal() per block: the same text as the element-wise loops (blanks are separators for the plugin)
	if (pNet > 0) argstr = argstr + " " + invtokens(strofreal(thetaNet[1..pNet], "%25.17g"))
	if (pBeh > 0) argstr = argstr + " " + invtokens(strofreal(thetaBeh[1..pBeh], "%25.17g"))
	argstr = argstr + " " + invtokens(strofreal(ratesNet[1..P], "%25.17g"))
	argstr = argstr + " " + invtokens(strofreal((cols(ratesBeh) ? ratesBeh[1..P] : J(1, P, 0)), "%25.17g"))
	argstr = argstr + " " + invtokens(strofreal((cols(targets) ? targets[1..P] : J(1, P, 0)), "%25.17g"))
	if (nrc > 0) argstr = argstr + " " + invtokens(strofreal(ratecoef[1..nrc], "%25.17g"))
	if (doper | dowint) argstr = argstr + " " + strofreal(doper)
	if (dowint) argstr = argstr + " 1"

	stata("plugin call saomnativesim " + invtokens(names) + ", " + char(34) + argstr + char(34))
	out = st_data((1::K), names)
	st_framecurrent(origframe)
	SaomStepCapCheck()
	return(out)
}

/* protocol 72: the values of the rate covariates at the START of every period (RCSTART of the plugin): n x (P * (nrc + nbrc)) */
real matrix SaomRCStart(real scalar P, real scalar n, real scalar nrc, real scalar nbrc) {
	real scalar W, i, junk
	string rowvector names
	string scalar origframe
	real matrix out
	W = P * (nrc + nbrc)
	names = J(1, W, "")
	for (i=1; i<=W; i++) names[i] = "o" + strofreal(i)
	origframe = st_framecurrent()
	if (!st_frameexists("__saom_batch_out")) stata("frame create __saom_batch_out")
	st_framecurrent("__saom_batch_out")
	if (st_nvar() < W) for (i=st_nvar()+1; i<=W; i++) junk = st_addvar("double", names[i])
	if (st_nobs() < n) st_addobs(n - st_nobs())
	stata("plugin call saomnativesim " + invtokens(names) + ", " + char(34) + "RCSTART|" + char(34))
	out = st_data((1::n), names)
	st_framecurrent(origframe)
	return(out)
}

void SaomBatchCleanup(){
	stata("capture plugin call saomnativesim, " + char(34) + "BATCHCLEAN|" + char(34))
	stata("capture frame drop __saom_batch_out")
}

/* Drops the persistent __saom_native frame (harmonisation unit 12 -
   see SaomSimulateIntervalNative()'s own header comment for why it is
   no longer dropped/recreated on every call). SaomEstimateRM() calls
   this exactly once, after its own last native call, so nothing lingers
   in the user's Stata session once a fit finishes. Safe to call even
   when the frame was never created (use_native was false the whole run,
   or the native path was never actually reached) - `capture` swallows
   the "frame does not exist" case exactly as the old per-call drop
   already did. */
void SaomNativeCleanupFrame() {
	stata("capture frame drop __saom_native")
}

/* ===================================================================
   SEVERAL CO-EVOLVING BEHAVIORS (network + nb >= 2 behaviors; protocol 19 of the plugin).

   Design (the development notes): every behavior has its own SaomBehaviorModel (so every
   per-behavior function above is reused unchanged), its own rate per period and its own constants. The behaviors
   interact only through the network (avalt/avsim read the network; behsim reads behavior 1). The single-behavior
   estimator SaomEstimateRMCoevMulti() is untouched; this one is built on SaomRMCore().

   Internal parameter order: (network effects, behavior 1 effects, ..., behavior nb effects, network rates (P),
   behavior 1 rates (P), ..., behavior nb rates (P)).
   Not in this version: composition change, missing data, non-directed networks, ratecov().
   =================================================================== */

struct SaomMBResult {
	real rowvector scoreNet		// 1 x pNet
	real rowvector scoreBeh		// 1 x pBehTot (behaviors concatenated)
	real scalar stepsNet, nchangesNet
	real rowvector stepsBeh, nchangesBeh	// 1 x nb
}

/* the scored joint simulator for one network and nb behaviors; the network branch is the one of
   SaomSimulateIntervalCoevScored(), the behavior branch its 3-alternative logic for the behavior drawn by rate */
struct SaomMBResult scalar SaomSimulateIntervalCoevMB(class SaomGraph scalar G, class SaomModel scalar M,
	real rowvector thetaNet, pointer(class SaomBehavior scalar) rowvector Behs,
	pointer(class SaomBehaviorModel scalar) rowvector Mbehs, real rowvector thetaBeh, real rowvector off,
	real scalar rateNet, real rowvector ratesBeh, | real colvector present) {

	real colvector presentIdx
	real scalar npres
	struct SaomMBResult scalar res
	class SaomBehavior scalar Beh
	class SaomBehaviorModel scalar Mbeh
	real matrix chgmat
	real rowvector u, ebar, chosen_chg, chgDown, chgUp, thB
	real scalar t, n, pNet, nb, b, pB, i, j, maxu, denom, draw, draw2, cum, choice, cur, uDown, uUp, diff
	real scalar totalRateNet, grandRate, rem, hasbehsim

	n = G.n
	nb = cols(Behs)
	pNet = M.nparam()
	res.scoreNet = J(1, pNet, 0)
	res.scoreBeh = J(1, off[nb+1] - 1, 0)
	res.stepsNet = 0
	res.nchangesNet = 0
	res.stepsBeh = J(1, nb, 0)
	res.nchangesBeh = J(1, nb, 0)
	hasbehsim = SaomHasBehSim(M)
	if (hasbehsim) SaomBehSimSync(M, (*Behs[1]).values)
	// composition change: only the present actors act (alters stay unrestricted, as RSiena)
	npres = n
	presentIdx = (1::n)
	if (args() >= 10) {
		presentIdx = select((1::n), present :!= 0)
		npres = rows(presentIdx)
	}
	totalRateNet = npres * rateNet
	grandRate = totalRateNet + npres * sum(ratesBeh)

	t = 0
	while (t < 1) {
		t = t - ln(runiform(1,1)) / grandRate
		if (t >= 1) break
		draw = runiform(1,1) * grandRate
		if (draw <= totalRateNet) {
			// --- network ministep, scored ---
			i = presentIdx[ceil(runiform(1,1) * npres)]
			chgmat = J(n, pNet, 0)
			u = J(1, n, 0)
			maxu = 0
			for (j=1; j<=n; j++) {
				if (j == i) continue
				chgmat[j,.] = M.full_change(G, i, j)
				u[j] = thetaNet * chgmat[j,.]'
				if (u[j] > maxu) maxu = u[j]
			}
			denom = exp(0 - maxu)
			for (j=1; j<=n; j++) {
				if (j == i) continue
				denom = denom + exp(u[j] - maxu)
			}
			ebar = J(1, pNet, 0)
			for (j=1; j<=n; j++) {
				if (j == i) continue
				ebar = ebar + (exp(u[j]-maxu)/denom) * chgmat[j,.]
			}
			draw2 = runiform(1,1) * denom
			cum = exp(0 - maxu)
			choice = 0
			chosen_chg = J(1, pNet, 0)
			if (draw2 > cum) {
				for (j=1; j<=n; j++) {
					if (j == i) continue
					cum = cum + exp(u[j] - maxu)
					choice = j
					if (draw2 <= cum) break
				}
				chosen_chg = chgmat[choice, .]
			}
			res.scoreNet = res.scoreNet + (chosen_chg - ebar)
			if (choice != 0) {
				G.toggle(i, choice)
				res.nchangesNet = res.nchangesNet + 1
			}
			res.stepsNet = res.stepsNet + 1
		}
		else {
			// --- behavior ministep: the behavior in proportion to its rate ---
			rem = draw - totalRateNet
			b = nb
			for (j=1; j<=nb; j++) {
				if (rem <= npres * ratesBeh[j]) {
					b = j
					break
				}
				rem = rem - npres * ratesBeh[j]
			}
			Beh = *Behs[b]
			Mbeh = *Mbehs[b]
			pB = Mbeh.nparam()
			thB = thetaBeh[off[b]..(off[b]+pB-1)]
			i = presentIdx[ceil(runiform(1,1) * npres)]
			cur = Beh.value(i)

			uDown = .
			chgDown = J(1, pB, 0)
			if (cur > Beh.minval) {
				chgDown = Mbeh.full_change(Beh, G, i, -1)
				uDown = thB * chgDown'
			}
			uUp = .
			chgUp = J(1, pB, 0)
			if (cur < Beh.maxval) {
				chgUp = Mbeh.full_change(Beh, G, i, 1)
				uUp = thB * chgUp'
			}
			maxu = 0
			if (uDown != . & uDown > maxu) maxu = uDown
			if (uUp != . & uUp > maxu) maxu = uUp
			denom = exp(0 - maxu)
			if (uDown != .) denom = denom + exp(uDown - maxu)
			if (uUp != .) denom = denom + exp(uUp - maxu)
			ebar = J(1, pB, 0)
			if (uDown != .) ebar = ebar + (exp(uDown-maxu)/denom) * chgDown
			if (uUp != .) ebar = ebar + (exp(uUp-maxu)/denom) * chgUp
			draw2 = runiform(1,1) * denom
			diff = 0
			chosen_chg = J(1, pB, 0)
			if (uDown != . & draw2 <= exp(uDown - maxu)) {
				diff = -1
				chosen_chg = chgDown
				(*Behs[b]).setvalue(i, cur - 1)
			}
			else {
				if (uDown != .) draw2 = draw2 - exp(uDown - maxu)
				if (draw2 > exp(0 - maxu)) {
					diff = 1
					chosen_chg = chgUp
					(*Behs[b]).setvalue(i, cur + 1)
				}
			}
			res.scoreBeh[off[b]..(off[b]+pB-1)] = res.scoreBeh[off[b]..(off[b]+pB-1)] + (chosen_chg - ebar)
			if (diff != 0) {
				res.nchangesBeh[b] = res.nchangesBeh[b] + 1
				if (b == 1 & hasbehsim) SaomBehSimSetValue(M, i, (*Behs[1]).value(i))
			}
			res.stepsBeh[b] = res.stepsBeh[b] + 1
		}
	}
	return(res)
}

/* BATCHSETUP for the plugin (protocol 19) with several behaviors: behavior 1 in the legacy fields, behaviors
   2..nb in the trailer; no missing data, composition change, symmetric networks or ratecov(). `codes', `fnt' are the
   native term codes / endowment-creation codes of all behaviors concatenated, `pB' the number of terms of each. */
void SaomBatchSetupMB(pointer(class SaomGraph scalar) rowvector Gwaves, real scalar P,
	struct SaomNativeConfig scalar cfg, real rowvector codes, real rowvector fnt, real rowvector pB,
	pointer(real colvector) matrix Bw, real rowvector bmin, real rowvector bmax, real rowvector bsim,
	real rowvector bover, | real scalar hastimed, real matrix presentPd, pointer(real matrix) rowvector compEv,
	real matrix omPd, real matrix smPd, real scalar symtype) {

	real matrix E, t, EV, attrmat
	real scalar n, pd, nattr, nb, b, nrows, i, junk, o, k, sframe, haspres, ntv, grpcol
	real rowvector off
	string rowvector names
	string scalar origframe, argstr

	n = (*Gwaves[1]).n
	nb = cols(pB)
	off = (1, 1 :+ runningsum(pB))
	E = J(0, 3, 0)
	for (pd=1; pd<=P; pd++) {
		t = (*Gwaves[pd]).all_ties()
		if (rows(t) > 0) E = E \ (J(rows(t), 1, pd), t)
	}
	nattr = cols(cfg.attrmat)
	grpcol = 0
	attrmat = cfg.attrmat
	if (SaomGroupsMode()) {
		// protocol 141: the group of every actor is one more attribute column (the last one)
		attrmat = (rows(attrmat) > 0 ? attrmat : J(n, 0, 0)), SaomGroupsId()
		nattr = nattr + 1
		grpcol = nattr
	}
	haspres = (args() >= 13 ? hastimed : 0) | grpcol > 0
	EV = J(0, 4, 0)
	if (hastimed) for (pd=1; pd<=P; pd++) if (cols(compEv) >= pd) if (compEv[pd] != NULL) if (rows(*compEv[pd]) > 0) EV = EV \ (J(rows(*compEv[pd]), 1, pd), *compEv[pd])
	nrows = max((rows(E), n, rows(cfg.structpairs), rows(EV), 1))

	names = ("e_pd", "e_i", "e_j")
	for (i=1; i<=nattr; i++) names = names, "a" + strofreal(i)
	for (pd=1; pd<=P; pd++) names = names, "b" + strofreal(pd)
	if (haspres) for (pd=1; pd<=P; pd++) names = names, "pr" + strofreal(pd)
	for (b=2; b<=nb; b++) for (pd=1; pd<=P; pd++) names = names, "x" + strofreal(b) + "_" + strofreal(pd)
	ntv = cols(cfg.tvcol)
	for (k=1; k<=ntv; k++) for (pd=1; pd<=P; pd++) names = names, "tv" + strofreal(k) + "_" + strofreal(pd)
	sframe = (rows(cfg.structpairs) > 40)
	if (sframe) names = names, ("st_i", "st_j")
	if (rows(EV) > 0) names = names, ("ev_p", "ev_t", "ev_a", "ev_k")
	names = names, SaomBehDyNames(n)

	origframe = st_framecurrent()
	stata("capture frame drop __saom_batch")
	stata("frame create __saom_batch")
	st_framecurrent("__saom_batch")
	st_addobs(nrows)
	junk = st_addvar("double", names)
	SaomBehDyStore(n)
	if (rows(E) > 0) st_store((1::rows(E)), ("e_pd", "e_i", "e_j"), E)
	for (i=1; i<=nattr; i++) st_store((1::n), "a" + strofreal(i), attrmat[1::n, i])
	for (pd=1; pd<=P; pd++) st_store((1::n), "b" + strofreal(pd), *Bw[1,pd])
	if (haspres) for (pd=1; pd<=P; pd++) st_store((1::n), "pr" + strofreal(pd), presentPd[., pd])
	if (rows(EV) > 0) st_store((1::rows(EV)), ("ev_p", "ev_t", "ev_a", "ev_k"), EV)
	for (b=2; b<=nb; b++) for (pd=1; pd<=P; pd++) st_store((1::n), "x" + strofreal(b) + "_" + strofreal(pd), *Bw[b,pd])
	for (k=1; k<=ntv; k++) for (pd=1; pd<=P; pd++) st_store((1::n), "tv" + strofreal(k) + "_" + strofreal(pd), cfg.tvmat[., (k-1)*P + pd])
	if (sframe) st_store((1::rows(cfg.structpairs)), ("st_i", "st_j"), cfg.structpairs)

	argstr = "BATCHSETUP" + SaomBatchSlotTag() + "|" + strofreal(n) + " " + strofreal(P) + " " + strofreal(nattr) + " " + strofreal(cols(cfg.termcodes))
	for (i=1; i<=cols(cfg.termcodes); i++) argstr = argstr + " " + strofreal(cfg.termcodes[i]) + " " + strofreal(cfg.attridx[i]) + " " + strofreal(cfg.p1[i], "%25.17g")
	argstr = argstr + " " + strofreal(pB[1])
	for (k=off[1]; k<off[2]; k++) argstr = argstr + " " + strofreal(codes[k])
	argstr = argstr + " " + strofreal(bmin[1], "%25.17g") + " " + strofreal(bmax[1], "%25.17g") + " " + strofreal(bsim[1], "%25.17g") + " " + strofreal(bover[1], "%25.17g")
	argstr = argstr + " 0 " + strofreal(haspres) + " " + strofreal(rows(E)) + " 0"
	argstr = argstr + SaomTrailer11(cfg, cols(cfg.termcodes), fnt[off[1]..(off[2]-1)], sframe)
	argstr = argstr + " " + strofreal(args() >= 17 ? symtype : 0) + " 0"
	argstr = argstr + " " + strofreal(nb - 1)
	for (b=2; b<=nb; b++) {
		argstr = argstr + " " + strofreal(pB[b])
		for (k=off[b]; k<off[b+1]; k++) argstr = argstr + " " + strofreal(codes[k])
		argstr = argstr + " " + strofreal(bmin[b], "%25.17g") + " " + strofreal(bmax[b], "%25.17g") + " " + strofreal(bsim[b], "%25.17g") + " " + strofreal(bover[b], "%25.17g")
		for (k=off[b]; k<off[b+1]; k++) argstr = argstr + " " + strofreal(fnt[k])
	}
	argstr = argstr + " " + strofreal(ntv)
	for (k=1; k<=ntv; k++) argstr = argstr + " " + strofreal(cfg.tvcol[k])
	argstr = argstr + " " + strofreal(rows(EV))		// protocol 21: time-varying attributes; protocol 27: composition-change events
	argstr = argstr + SaomBehCovTrailer(n)
	argstr = argstr + SaomBehDyTrailer(n)
	if (grpcol > 0) {
		// the trailers the single-behavior setup has before the group fields (structural rate effects, variance, changing rate covariates, behavior rate effects: none),
		// the group constants of the network terms and of behavior 1, then (after the missing-data flag) the constants of behaviors 2.. per period
		argstr = argstr + " 0 0 0 0 0 " + strofreal(grpcol) + SaomGroupsTrailer(P) + SaomGroupsBehTrailer(P) + " 0 1"
		for (b=2; b<=nb; b++) {
			for (pd=1; pd<=P; pd++) argstr = argstr + " " + strofreal(omPd[b,pd], "%25.17g")
			for (pd=1; pd<=P; pd++) argstr = argstr + " " + strofreal(smPd[b,pd], "%25.17g")
		}
	}

	stata("capture program saomnativesim, plugin using(" + char(34) + SaomNativePluginPath() + char(34) + ")")
	stata("plugin call saomnativesim " + invtokens(names) + ", " + char(34) + argstr + char(34))
	st_framecurrent(origframe)
	stata("capture frame drop __saom_batch")
}

/* the plugin abandons a simulated period of more than max(1000000, 500 n) ministeps when rate effects drive the total rate to infinity
   (native/saom_sim.c, saom_stepcap_hit) and sets the scalar; a plugin without the guard never sets it */
void SaomStepCapCheck() {
	if (st_numscalar("__saom_native_stepcap") == 1) {
		st_numscalar("__saom_native_stepcap", 0)
		errprintf("{p 0 2 2}SAOM simulation: a simulated period needed more than 1000000 ministeps. A rate effect has sent the total rate towards infinity, so the estimates have diverged (RSiena stops such a fit with its thetaBound error). Try other starting values (theta0()), fewer rate effects, or a narrower model.{p_end}\n")
		exit(498)
	}
}

/* K replicates (BATCHRUN) for nb behaviors. Columns: summed statistics (network, behaviors' lagged), summed
   scores, per period 6 columns (netdist behdist1 stepsNet stepsBeh1 nchanges nchangesBeh1), the per-period
   statistics and scores when doper, then per period and behavior 2.. (behdist, stepsBeh, nchangesBeh). */
real matrix SaomBatchRunMB(real scalar P, real scalar pNet, real rowvector pB, real rowvector thetaNet,
	real rowvector thetaBeh, real rowvector ratesNet, real matrix ratesBeh, real scalar K,
	real scalar want_score, real scalar doper) {

	real scalar W, i, seed, junk, nb, pBehTot, b
	string rowvector names
	string scalar origframe, argstr
	real matrix out

	nb = cols(pB)
	pBehTot = sum(pB)
	W = 2*(pNet + pBehTot) + 6*P + (doper ? P * 2*(pNet + pBehTot) : 0) + 3*(nb-1)*P
	names = J(1, W, "")
	for (i=1; i<=W; i++) names[i] = "o" + strofreal(i)
	origframe = st_framecurrent()
	if (!st_frameexists("__saom_batch_out")) stata("frame create __saom_batch_out")
	st_framecurrent("__saom_batch_out")
	if (st_nvar() < W) for (i=st_nvar()+1; i<=W; i++) junk = st_addvar("double", names[i])
	if (st_nobs() < K) st_addobs(K - st_nobs())

	seed = floor(runiform(1,1) * 2147483647)
	argstr = "BATCHRUN|" + strofreal(K) + " " + strofreal(seed, "%12.0f") + " " + strofreal(SaomCores()) + " " + strofreal(want_score) + " 0"
	for (i=1; i<=pNet; i++) argstr = argstr + " " + strofreal(thetaNet[i], "%25.17g")
	for (i=1; i<=pB[1]; i++) argstr = argstr + " " + strofreal(thetaBeh[i], "%25.17g")
	for (i=1; i<=P; i++) argstr = argstr + " " + strofreal(ratesNet[i], "%25.17g")
	for (i=1; i<=P; i++) argstr = argstr + " " + strofreal(ratesBeh[1,i], "%25.17g")
	for (i=1; i<=P; i++) argstr = argstr + " 0"
	argstr = argstr + " " + strofreal(doper ? 1 : 0)
	if (nb > 1) {
		for (i=pB[1]+1; i<=pBehTot; i++) argstr = argstr + " " + strofreal(thetaBeh[i], "%25.17g")
		for (b=2; b<=nb; b++) for (i=1; i<=P; i++) argstr = argstr + " " + strofreal(ratesBeh[b,i], "%25.17g")
	}

	stata("plugin call saomnativesim " + invtokens(names) + ", " + char(34) + argstr + char(34))
	out = st_data((1::K), names)
	st_framecurrent(origframe)
	SaomStepCapCheck()
	return(out)
}

struct SaomMBCtx {
	pointer(class SaomGraph scalar) rowvector Gwaves
	pointer(class SaomModel scalar) scalar Mp
	pointer(class SaomBehaviorModel scalar) rowvector Mbehs
	pointer(real colvector) matrix Behwaves		// nb x (P+1)
	struct SaomNativeConfig scalar cfg
	real rowvector codes, fnt, pB, off		// native codes / fn types of all behavior terms, terms per behavior, offsets (nb+1)
	real rowvector behmin, behmax, simMean, overallMean
	real scalar nb, P, n, pNet, pBehTot, p, ptot, use_native
	real scalar hastv				// time-varying covariates in the network model
	real matrix target				// P x p
	real rowvector targetRateNet			// 1 x P
	real matrix targetRateBeh			// nb x P
	real scalar wantper
	real matrix Zper, Sper
	real scalar hastimed				// composition change at fractional times (joinat()/leaveat())
	real matrix presentPd				// n x P: active at the start of the period
	real rowvector npresentPd			// time-integrated number of active actors
	pointer(real matrix) rowvector compEv
	real matrix overallMeanPd, simMeanPd		// nb x P: the constants of the behaviors of the group of each period (several groups), else the pooled ones
	real scalar haspres				// present(): actors active at the start of a period only
	real scalar symtype				// non-directed network: the model type (0 directed)
	real rowvector fntype				// network endowment/creation: the role of every network term (empty: none)
}

/* one period of the several-behaviors model with composition change at fractional times (see SaomCoevPeriodTimed()) */
void SaomMBPeriodTimed(struct SaomMBCtx scalar C, real rowvector thetaNet, real rowvector thetaBeh, real scalar rateNet,
	real rowvector ratesBehPd, real scalar pd, pointer(class SaomBehavior scalar) rowvector Behs,
	class SaomGraph scalar Gwork, struct SaomMBResult scalar sres) {

	struct SaomMBResult scalar seg
	real colvector act
	real matrix ev
	real scalar t, s, tend, d, j, b

	ev = *C.compEv[pd]
	act = (C.presentPd[., pd] :!= 0)
	sres.scoreNet = J(1, C.pNet, 0)
	sres.scoreBeh = J(1, C.pBehTot, 0)
	sres.stepsNet = 0
	sres.nchangesNet = 0
	sres.stepsBeh = J(1, C.nb, 0)
	sres.nchangesBeh = J(1, C.nb, 0)
	t = 0
	for (s=1; s<=rows(ev)+1; s++) {
		tend = (s <= rows(ev) ? ev[s,1] : 1)
		d = tend - t
		if (d > 1e-12) {
			seg = SaomSimulateIntervalCoevMB(Gwork, *C.Mp, thetaNet, Behs, C.Mbehs, thetaBeh, C.off, rateNet*d, ratesBehPd*d, act)
			sres.scoreNet = sres.scoreNet + seg.scoreNet
			sres.scoreBeh = sres.scoreBeh + seg.scoreBeh
			sres.stepsNet = sres.stepsNet + seg.stepsNet
			sres.nchangesNet = sres.nchangesNet + seg.nchangesNet
			sres.stepsBeh = sres.stepsBeh + seg.stepsBeh
			sres.nchangesBeh = sres.nchangesBeh + seg.nchangesBeh
		}
		if (s <= rows(ev)) SaomTimedApply(Gwork, *C.Gwaves[pd], ev[s,2], ev[s,3], act)
		t = tend
	}
	if (rows(ev) > 0) {
		for (j=1; j<=C.n; j++) if (!act[j]) {
			SaomTimedApply(Gwork, *C.Gwaves[pd], j, 3, act)
			for (b=1; b<=C.nb; b++) (*Behs[b]).setvalue(j, (*C.Behwaves[b,pd])[j])
		}
	}
}

/* one replicate through the Mata engine: deviations and scores (1 x ptot) and, per period, the same (P x ptot) */
void SaomMBReplicate(struct SaomMBCtx scalar C, real rowvector par, real scalar want_score,
	real rowvector dev, real rowvector sco, real matrix devp, real matrix scop) {

	struct SaomMBResult scalar sres
	class SaomGraph scalar Gwork
	pointer(class SaomBehavior scalar) rowvector Behs
	class SaomBehavior scalar Bl
	real rowvector thetaNet, thetaBeh, ratesNet, ratesB, simstat, statB, stb
	real matrix ratesBeh
	real scalar pd, b, p, P, nb, i, dist, bd, hasbehsim
	real colvector zero

	p = C.p
	P = C.P
	nb = C.nb
	thetaNet = par[1..C.pNet]
	thetaBeh = par[(C.pNet+1)..p]
	ratesNet = par[(p+1)..(p+P)]
	ratesBeh = rowshape(par[(p+P+1)..C.ptot], nb)
	dev = J(1, C.ptot, 0)
	sco = J(1, C.ptot, 0)
	devp = J(P, C.ptot, 0)
	scop = J(P, C.ptot, 0)
	zero = J(C.n, 1, 0)
	hasbehsim = SaomHasBehSim(*C.Mp)
	for (pd=1; pd<=P; pd++) {
		if (C.hastv) SaomTVSync(*C.Mp, pd)
		SaomBehCovPd(pd)
		Gwork = SaomGraph()
		SaomCopyGraph(*C.Gwaves[pd], Gwork)
		Behs = J(1, nb, NULL)
		for (b=1; b<=nb; b++) {
			Behs[b] = &(SaomBehavior())
			(*Behs[b]).init(*C.Behwaves[b,pd], C.behmin[b], C.behmax[b], C.overallMean[b], C.simMean[b])
		}
		if (C.hastimed) SaomMBPeriodTimed(C, thetaNet, thetaBeh, ratesNet[pd], ratesBeh[., pd]', pd, Behs, Gwork, sres)
		else sres = SaomSimulateIntervalCoevMB(Gwork, *C.Mp, thetaNet, Behs, C.Mbehs, thetaBeh, C.off, ratesNet[pd], ratesBeh[., pd]')
		if (hasbehsim) SaomBehSimSync(*C.Mp, *C.Behwaves[1,pd])		// lagged: the behsim statistic uses the starting behavior
		simstat = (*C.Mp).full_statistic(Gwork)
		for (b=1; b<=nb; b++) {
			stb = SaomCoevStatBeh(*Behs[b], *C.Gwaves[pd], *C.Mbehs[b], zero)
			stb = SaomBehaviorPatchEndowCreation(*C.Mbehs[b], (J(1, 0, 0), stb), 0, *C.Behwaves[b,pd], (*Behs[b]).values, C.Gwaves[pd], C.overallMean[b], zero)
			simstat = (simstat, stb)
		}
		devp[pd, 1..p] = simstat - C.target[pd, .]
		devp[pd, p + pd] = SaomCountDiffering(*C.Gwaves[pd], Gwork) - C.targetRateNet[pd]
		for (b=1; b<=nb; b++) {
			bd = sum(abs((*Behs[b]).values - *C.Behwaves[b,pd]))
			devp[pd, p + P + (b-1)*P + pd] = bd - C.targetRateBeh[b,pd]
		}
		if (want_score) {
			scop[pd, 1..p] = (sres.scoreNet, sres.scoreBeh)
			scop[pd, p + pd] = sres.stepsNet / ratesNet[pd] - C.npresentPd[pd]
			for (b=1; b<=nb; b++) scop[pd, p + P + (b-1)*P + pd] = sres.stepsBeh[b] / ratesBeh[b,pd] - C.npresentPd[pd]
		}
		dev = dev + devp[pd,.]
		sco = sco + scop[pd,.]
	}
}

/* SaomRMCore() callback: K replicates at `par'; Z, S K x ptot; Zp, Sp K x (P*ptot) (period pd in columns (pd-1)*ptot+1..pd*ptot) */
void SaomMBSimManyCB(struct SaomMBCtx scalar C, real rowvector par, real scalar K, real scalar want_score,
	real matrix Z, real matrix S, | real matrix Zp, real matrix Sp) {

	real matrix out, devp, scop, ratesBeh
	real rowvector dev, sco, thetaBeh, ratesNet
	real scalar k, pd, b, p, P, nb, doper, o6, blk, base, bx, baseX, nrm, ie
	real rowvector idx, ic

	p = C.p
	P = C.P
	nb = C.nb
	doper = (args() >= 8)
	Z = J(K, C.ptot, 0)
	S = J(K, C.ptot, 0)
	if (doper) {
		Zp = J(K, P * C.ptot, 0)
		Sp = J(K, P * C.ptot, 0)
	}
	if (C.use_native) {
		thetaBeh = par[(C.pNet+1)..p]
		ratesNet = par[(p+1)..(p+P)]
		ratesBeh = rowshape(par[(p+P+1)..C.ptot], nb)
		doper = doper & want_score
		out = SaomBatchRunMB(P, C.pNet, C.pB, par[1..C.pNet], thetaBeh, ratesNet, ratesBeh, K, want_score, doper)
		Z[., 1..p] = out[., 1..p] :- colsum(C.target)
		if (want_score) S[., 1..p] = out[., (p+1)..(2*p)]
		baseX = 2*p + 6*P + (doper ? P * 2*p : 0)
		idx = (1..p)
		for (pd=1; pd<=P; pd++) {
			o6 = 2*p + 6*(pd-1)
			Z[., p + pd] = out[., o6+1] :- C.targetRateNet[pd]
			if (want_score) S[., p + pd] = out[., o6+3] / ratesNet[pd] :- C.npresentPd[pd]
			Z[., p + P + pd] = out[., o6+2] :- C.targetRateBeh[1,pd]
			if (want_score) S[., p + P + pd] = out[., o6+4] / ratesBeh[1,pd] :- C.npresentPd[pd]
			for (b=2; b<=nb; b++) {
				bx = baseX + 3*((b-2)*P + (pd-1))
				Z[., p + P + (b-1)*P + pd] = out[., bx+1] :- C.targetRateBeh[b,pd]
				if (want_score) S[., p + P + (b-1)*P + pd] = out[., bx+2] / ratesBeh[b,pd] :- C.npresentPd[pd]
			}
			if (doper) {
				blk = (pd-1) * C.ptot
				base = 2*p + 6*P + 2*p*(pd-1)
				ic = blk :+ idx
				Zp[., ic] = out[., base :+ idx] :- C.target[pd, .]
				Sp[., ic] = out[., (base + p) :+ idx]
				Zp[., blk + p + pd] = Z[., p + pd]
				Sp[., blk + p + pd] = S[., p + pd]
				for (b=1; b<=nb; b++) {
					Zp[., blk + p + P + (b-1)*P + pd] = Z[., p + P + (b-1)*P + pd]
					Sp[., blk + p + P + (b-1)*P + pd] = S[., p + P + (b-1)*P + pd]
				}
			}
		}
		return
	}
	for (k=1; k<=K; k++) {
		SaomMBReplicate(C, par, want_score, dev, sco, devp, scop)
		Z[k,.] = dev
		S[k,.] = sco
		if (doper) {
			Zp[k,.] = rowshape(devp, 1)
			Sp[k,.] = rowshape(scop, 1)
		}
	}
}

struct SaomCoevMBFit {
	real rowvector thetaNet
	real rowvector thetaBeh		// behaviors concatenated
	real rowvector ratesNet		// 1 x P
	real matrix ratesBeh		// nb x P
	real rowvector ratesNetSE
	real matrix ratesBehSE
	real rowvector tratioNet
	real rowvector tratioBeh
	real rowvector rateNetTratios
	real matrix rateBehTratios
	real rowvector tconv		// 1 x ptot
	real scalar tconvMax
	real matrix V			// effects only
	real matrix Vfull
	real rowvector fixed		// 1 x ptot
	real matrix theta_path
}

struct SaomMBCtx scalar SaomMBInit(
	pointer(class SaomGraph scalar) rowvector Gwaves, class SaomModel scalar M,
	pointer(real colvector) matrix Behwaves, real rowvector behmin, real rowvector behmax,
	real rowvector simMean, real rowvector overallMean,
	pointer(class SaomBehaviorModel scalar) rowvector Mbehs,
	real rowvector ratesNet0out, real rowvector ratesBeh0out) {

	struct SaomMBCtx scalar C
	struct SaomBehaviorNativeConfig scalar cb
	class SaomBehavior scalar Bend
	class SaomGraph scalar Gend
	real rowvector ratesNet0, stb
	real matrix ratesBeh0, pm
	real colvector zero
	real scalar pd, b, p, why_ok, anyneed35, anyneed36, anyneed43, anyneed154
	string scalar why

	SaomBehCovFillDyn(Behwaves, overallMean)
	C.Gwaves = Gwaves
	C.Mp = &M
	C.Mbehs = Mbehs
	C.Behwaves = Behwaves
	C.nb = rows(Behwaves)
	C.P = cols(Gwaves) - 1
	C.n = (*Gwaves[1]).n
	C.pNet = M.nparam()
	C.pB = J(1, C.nb, 0)
	for (b=1; b<=C.nb; b++) C.pB[b] = (*Mbehs[b]).nparam()
	C.pBehTot = sum(C.pB)
	C.off = (1, 1 :+ runningsum(C.pB))
	C.p = C.pNet + C.pBehTot
	C.ptot = C.p + C.P + C.nb * C.P
	C.behmin = behmin
	C.behmax = behmax
	C.simMean = simMean
	C.overallMean = overallMean
	C.wantper = 0
	zero = J(C.n, 1, 0)
	C.presentPd = J(C.n, C.P, 1)
	C.npresentPd = J(1, C.P, C.n)
	C.compEv = J(1, C.P, NULL)
	C.hastimed = SaomTimedLoad(C.n, C.P, C.presentPd, C.compEv, C.npresentPd)
	C.haspres = C.hastimed
	if (!C.hastimed & !SaomGroupsMode()) {
		// present(): the actors active at the start of every period (as one behavior)
		pm = _SaomGofExt("__nwsaom_last_presmat", J(0, 0, 0))
		if (rows(pm) == C.n & cols(pm) == C.P) {
			C.presentPd = (pm :!= 0)
			C.npresentPd = colsum(C.presentPd)
			C.haspres = 1
		}
	}
	C.symtype = _SaomGofExt("__ns_mbsym", 0)
	C.fntype = _SaomGofExt("__nwsaom_last_fntype", J(1, 0, 0))
	if (cols(C.fntype) != M.nterms | !any(C.fntype :!= 0)) C.fntype = J(1, 0, 0)
	C.hastv = SaomModelHasTV(M)
	C.overallMeanPd = overallMean' * J(1, C.P, 1)
	C.simMeanPd = simMean' * J(1, C.P, 1)
	if (SaomGroupsMode() & SaomHasDynB(M)) {
		errprintf("{p 0 2 2}nwsaom: network effects of a later behavior (behsim, behegox, behaltx, behegoplusalt, netbeh: in the effect list of behavior 2, 3, ...) are not available with groups().{p_end}\n")
		exit(198)
	}
	if (SaomGroupsMode()) {
		// several groups: the actors of the group of the period are present, the others rest; the constants of every behavior are those of the group of the period
		if (!C.hastimed) {
			C.presentPd = (*findexternal("__nwsaom_presentmat"))[., 1..C.P]
			C.npresentPd = colsum(C.presentPd :!= 0)
		}
		for (b=1; b<=C.nb; b++) if (rows(SaomGroupsBehGet(b)) > 0) {
			C.overallMeanPd[b, .] = SaomGroupsBehPd(1, b)
			C.simMeanPd[b, .] = SaomGroupsBehPd(2, b)
		}
		SaomGroupsRegister(M)
	}

	// native dispatch: every term on every side natively covered, and a plugin that knows several behaviors
	C.cfg = SaomNativeSetup(M)
	SaomCfgStruct(C.cfg)
	if (cols(C.fntype) > 0) C.cfg.fntype = C.fntype
	C.codes = J(1, 0, 0)
	C.fnt = J(1, 0, 0)
	why_ok = C.cfg.eligible
	anyneed35 = 0
	anyneed36 = 0
	anyneed43 = 0
	anyneed154 = 0
	for (b=1; b<=C.nb; b++) {
		cb = SaomBehaviorNativeSetup(*Mbehs[b])
		anyneed154 = anyneed154 | cb.needv154
		anyneed35 = anyneed35 | cb.needv35
		anyneed36 = anyneed36 | cb.needv36
		anyneed43 = anyneed43 | cb.needv43
		why_ok = why_ok & cb.eligible
		C.codes = (C.codes, cb.termcodes)
		C.fnt = (C.fnt, cb.fntype)
	}
	C.use_native = why_ok & SaomNativeAvailable()
	if (C.use_native & SaomGroupsMode()) C.use_native = (SaomNativePluginVersion() >= 152)
	if (C.use_native) C.use_native = (SaomNativePluginVersion() >= (C.hastimed ? 27 : 19) & (!anyneed35 | SaomNativePluginVersion() >= 35) & (!anyneed36 | SaomNativePluginVersion() >= 38) & (!anyneed43 | SaomNativePluginVersion() >= 44) & (!anyneed154 | SaomNativePluginVersion() >= 154))
	why = ""
	if (!SaomNativeAvailable()) why = "no native plugin for this platform"
	else if (!C.cfg.eligible) why = C.cfg.whynot
	else if (!why_ok) why = "a behavior effect without a native implementation"
	else why = "native plugin too old for several behaviors"
	SaomSetEngine(C.use_native, why)
	if (!C.use_native & SaomHasDynB(M)) {
		errprintf("{p 0 2 2}nwsaom: network effects of a later behavior need the native plugin of this release (update nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)); there is no Mata implementation.{p_end}\n")
		exit(198)
	}
	if (cols(C.fntype) > 0 & SaomStructOn()) {
		errprintf("{p 0 2 2}nwsaom: several behaviors with network endowment/creation effects are not yet available together with structural zeros and ones (the codes 10 and 11).{p_end}\n")
		exit(198)
	}
	if (!C.use_native & ((C.haspres & !C.hastimed & !SaomGroupsMode()) | C.symtype != 0 | cols(C.fntype) > 0)) {
		errprintf("{p 0 2 2}nwsaom: several behaviors with present(), a non-directed network or network endowment/creation effects need the native plugin of this release (update nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)); there is no Mata implementation.{p_end}\n")
		exit(198)
	}
	if (SaomGroupsMode() & !C.use_native) {
		errprintf("{p 0 2 2}nwsaom: several behaviors with groups() need the native plugin of this release (update nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)); there is no Mata implementation.{p_end}\n")
		exit(198)
	}

	// targets per period: end network statistics, each behavior's end statistics on the START network (lagged)
	p = C.p
	C.target = J(C.P, p, 0)
	C.targetRateNet = J(1, C.P, 0)
	C.targetRateBeh = J(C.nb, C.P, 0)
	ratesNet0 = J(1, C.P, 0)
	ratesBeh0 = J(C.nb, C.P, 0)
	for (pd=1; pd<=C.P; pd++) {
		Gend = *Gwaves[pd+1]
		if (C.hastv) SaomTVSync(M, pd)
		SaomGroupsSync(M, pd)
		SaomBehCovPd(pd)
		if (SaomHasBehSim(M)) {
			SaomBehSimSync(M, *Behwaves[1,pd])		// lagged: starting behavior
			SaomBehSimSyncMB(M, Behwaves, pd)
		}
		C.target[pd, 1..C.pNet] = M.full_statistic(Gend)
		for (b=1; b<=C.nb; b++) {
			Bend = SaomBehavior()
			Bend.init(*Behwaves[b,pd+1], behmin[b], behmax[b], C.overallMeanPd[b,pd], C.simMeanPd[b,pd])
			stb = SaomCoevStatBeh(Bend, *Gwaves[pd], *Mbehs[b], zero)
			stb = SaomBehaviorPatchEndowCreation(*Mbehs[b], (J(1, 0, 0), stb), 0, *Behwaves[b,pd], *Behwaves[b,pd+1], Gwaves[pd], overallMean[b], zero)
			C.target[pd, (C.pNet + C.off[b])..(C.pNet + C.off[b+1] - 1)] = stb
			C.targetRateBeh[b,pd] = sum(abs(*Behwaves[b,pd+1] - *Behwaves[b,pd]))
			ratesBeh0[b,pd] = SaomBehaviorRateStart(*Behwaves[b,pd], *Behwaves[b,pd+1])
		}
		C.targetRateNet[pd] = SaomCountDiffering(*Gwaves[pd], Gend)
		if (cols(C.fntype) > 0) C.target[pd, 1..C.pNet] = SaomNetworkPatchEndowCreation(M, C.fntype, C.target[pd, 1..C.pNet], *Gwaves[pd], Gend)
		if (SaomStructOn()) SaomStructMBPd(C, M, pd)
		ratesNet0[pd] = SaomRateStart(C.npresentPd[pd], C.targetRateNet[pd])
	}

	SaomStructNeedBatch(C.use_native)
	if (C.use_native) SaomBatchSetupMB(Gwaves, C.P, C.cfg, C.codes, C.fnt, C.pB, Behwaves, behmin, behmax, simMean, overallMean, C.haspres, C.presentPd, C.compEv, C.overallMeanPd, C.simMeanPd, C.symtype)
	if (SaomStructOn()) SaomStructSend(C.P, C.n)
	if (C.use_native) SaomUpDownApplyMB(Gwaves, C.P, C.symtype, C.haspres, Behwaves)
	ratesNet0out = ratesNet0
	ratesBeh0out = rowshape(ratesBeh0, 1)
	return(C)
}

struct SaomCoevMBFit scalar SaomEstimateRMCoevMB(
	pointer(class SaomGraph scalar) rowvector Gwaves, class SaomModel scalar M,
	pointer(real colvector) matrix Behwaves, real rowvector behmin, real rowvector behmax,
	real rowvector simMean, real rowvector overallMean,
	pointer(class SaomBehaviorModel scalar) rowvector Mbehs,
	real rowvector theta0Net, real rowvector theta0Beh,
	real scalar K0, real scalar K3, real scalar firstg) {

	struct SaomCoevMBFit scalar fit
	struct SaomMBCtx scalar C
	struct SaomNetFit scalar nf
	real rowvector par0, israte, ratesNet0, ratesBeh0
	real scalar p, ptot

	C = SaomMBInit(Gwaves, M, Behwaves, behmin, behmax, simMean, overallMean, Mbehs, ratesNet0, ratesBeh0)
	p = C.p
	ptot = C.ptot
	par0 = (theta0Net, theta0Beh, ratesNet0, ratesBeh0)
	israte = (J(1, p, 0), J(1, C.P + C.nb * C.P, 1))
	nf = SaomRMCore(C, &SaomMBSimManyCB(), par0, p, israte, 1 :- israte, K0, K3, firstg)
	if (C.use_native) SaomBatchCleanup()

	fit.thetaNet = nf.par[1..C.pNet]
	fit.thetaBeh = nf.par[(C.pNet+1)..p]
	fit.ratesNet = nf.par[(p+1)..(p+C.P)]
	fit.ratesBeh = rowshape(nf.par[(p+C.P+1)..ptot], C.nb)
	fit.Vfull = nf.Vfull
	fit.V = nf.Vfull[1..p, 1..p]
	fit.ratesNetSE = sqrt(diagonal(nf.Vfull)[(p+1)..(p+C.P)])'
	fit.ratesBehSE = rowshape(sqrt(diagonal(nf.Vfull)[(p+C.P+1)..ptot])', C.nb)
	fit.tratioNet = nf.tratio[1..C.pNet]
	fit.tratioBeh = nf.tratio[(C.pNet+1)..p]
	fit.rateNetTratios = nf.tratio[(p+1)..(p+C.P)]
	fit.rateBehTratios = rowshape(nf.tratio[(p+C.P+1)..ptot], C.nb)
	fit.tconv = nf.tconv
	fit.tconvMax = nf.tconvMax
	fit.fixed = nf.rmfixed
	fit.theta_path = nf.theta_path
	// pairwise non-directed types: the network rates on RSiena's scale, as with one behavior (the behavior rates are unchanged)
	if (C.symtype >= 1 & C.symtype <= 3) {
		real scalar pd, m1, rho, d
		for (pd=1; pd<=C.P; pd++) {
			m1 = C.npresentPd[pd] - 1
			rho = fit.ratesNet[pd]
			d = 1 / (2 * sqrt(rho * m1))
			fit.ratesNet[pd] = sqrt(rho / m1)
			fit.ratesNetSE[pd] = fit.ratesNetSE[pd] * d
			fit.Vfull[p+pd, .] = fit.Vfull[p+pd, .] :* d
			fit.Vfull[., p+pd] = fit.Vfull[., p+pd] :* d
		}
	}
	return(fit)
}
/* postestimation of a fit with several behaviors (estat gof, estat simulate): the context of the last fit (the batch is set up with its model) */
struct SaomMBCtx scalar SaomMBLastCtx() {
	external pointer(class SaomGraph scalar) rowvector __ns_mbGw
	external pointer(real colvector) matrix __ns_mbBw
	external real rowvector __ns_mbmin, __ns_mbmax, __ns_mbsim, __ns_mbover
	external pointer(class SaomBehaviorModel scalar) rowvector __ns_mbMb
	external class SaomModel scalar __nwsaom_last_M
	real rowvector r0, rb0
	return(SaomMBInit(__ns_mbGw, __nwsaom_last_M, __ns_mbBw, __ns_mbmin, __ns_mbmax, __ns_mbsim, __ns_mbover, __ns_mbMb, r0, rb0))
}
/* one simulation of period pd of a model with several behaviors (native only; the batch set up by SaomMBInit()) at par = (thetaNet, thetaBeh,
   ratesNet (1 x P), ratesBeh (nb x P, by rows)); returns the ties of the final network (m x 2) and the final behaviors (n x nb) */
void SaomMBSimFinal(struct SaomMBCtx scalar C, real rowvector par, real scalar pd, real matrix ties, real matrix behs) {
	real scalar i, b, p, P, nb, seed, junk, W, nt
	real rowvector thetaBeh, ratesNet
	real matrix ratesBeh
	string rowvector names
	string scalar origframe, argstr

	if (!C.use_native) {
		errprintf("{p 0 2 2}nwsaom: the postestimation of a fit with several behaviors needs the native plugin of this release (update nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)); there is no Mata implementation.{p_end}\n")
		exit(198)
	}
	if (SaomNativePluginVersion() < 158) {
		errprintf("{p 0 2 2}nwsaom: the postestimation of a fit with several behaviors needs a newer native plugin (update nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)).{p_end}\n")
		exit(198)
	}
	p = C.p
	P = C.P
	nb = C.nb
	thetaBeh = par[(C.pNet+1)..p]
	ratesNet = par[(p+1)..(p+P)]
	// pairwise non-directed types: e(rates) is on RSiena's scale, the simulation uses the per-actor rates
	if (C.symtype >= 1 & C.symtype <= 3) ratesNet = ratesNet:^2 :* (C.npresentPd :- 1)
	ratesBeh = rowshape(par[(p+P+1)..C.ptot], nb)
	W = 2 + nb
	names = J(1, W, "")
	for (i=1; i<=W; i++) names[i] = "f" + strofreal(i)
	origframe = st_framecurrent()
	if (!st_frameexists("__saom_batch_fin")) stata("frame create __saom_batch_fin")
	st_framecurrent("__saom_batch_fin")
	if (st_nvar() < W) for (i=st_nvar()+1; i<=W; i++) junk = st_addvar("double", names[i])
	if (st_nobs() < max((C.n * (C.n - 1), C.n, 1))) st_addobs(max((C.n * (C.n - 1), C.n, 1)) - st_nobs())
	seed = floor(runiform(1,1) * 2147483647)
	argstr = "BATCHRUN|1 " + strofreal(seed, "%12.0f") + " 1 0 0"
	for (i=1; i<=C.pNet; i++) argstr = argstr + " " + strofreal(par[i], "%25.17g")
	for (i=1; i<=C.pB[1]; i++) argstr = argstr + " " + strofreal(thetaBeh[i], "%25.17g")
	for (i=1; i<=P; i++) argstr = argstr + " " + strofreal(ratesNet[i], "%25.17g")
	for (i=1; i<=P; i++) argstr = argstr + " " + strofreal(ratesBeh[1,i], "%25.17g")
	for (i=1; i<=P; i++) argstr = argstr + " 0"
	argstr = argstr + " 0"
	if (nb > 1) {
		for (i=C.pB[1]+1; i<=C.pBehTot; i++) argstr = argstr + " " + strofreal(thetaBeh[i], "%25.17g")
		for (b=2; b<=nb; b++) for (i=1; i<=P; i++) argstr = argstr + " " + strofreal(ratesBeh[b,i], "%25.17g")
	}
	argstr = argstr + " 0 " + strofreal(pd)
	stata("plugin call saomnativesim " + invtokens(names) + ", " + char(34) + argstr + char(34))
	nt = st_numscalar("__saom_native_finalties")
	ties = (nt > 0 ? st_data((1::nt), names[1..2]) : J(0, 2, 0))
	behs = st_data((1::C.n), names[3..W])
	st_framecurrent(origframe)
	SaomStepCapCheck()
}
/* estat importance after a fit with several behaviors (RSiena's sienaRI() for every dependent variable): the network effects and the
   effects of each behavior, on the start network and start behaviors of every period. theta = e(b). Results in the Stata matrices
   __nwsaom_imp_* (network) and __nwsaom_impb_* (the behavior effects of all behaviors stacked; certainty: one row per behavior) */
void SaomImportanceMB(real rowvector theta) {
	struct SaomMBCtx scalar C
	pointer(real matrix) rowvector Cm
	real matrix expRI, expI, sigmas, X0, expRIb, expIb, sigmasb, RHb
	real rowvector RH, thb
	real colvector eRI, eI, sg
	real scalar n, K, P, w, k, b, junk, rh, o
	string scalar origframe

	C = SaomMBLastCtx()
	if (!C.use_native | SaomNativePluginVersion() < 159) {
		if (C.use_native) SaomBatchCleanup()
		errprintf("{p 0 2 2}estat importance after a fit with several behaviors needs the native plugin of this release (update nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)).{p_end}\n")
		exit(198)
	}
	if (any(C.fnt :!= 0) | any(_SaomGofExt("__nwsaom_last_fntype", J(1, 0, 0)) :!= 0)) {
		SaomBatchCleanup()
		errprintf("{p 0 2 2}estat importance is not available with endowment/creation effects (as in RSiena's sienaRI).{p_end}\n")
		exit(198)
	}
	n = C.n
	K = C.pNet
	P = C.P
	origframe = st_framecurrent()
	stata("capture frame drop __saom_contrib")
	stata("frame create __saom_contrib")
	st_framecurrent("__saom_contrib")
	st_addobs(n)
	junk = st_addvar("double", "c" :+ strofreal(1..n))
	expRI = expI = sigmas = J(K, P, .)
	RH = J(1, P, .)
	expRIb = expIb = sigmasb = J(C.pBehTot, P, .)
	RHb = J(C.nb, P, .)
	for (w=1; w<=P; w++) {
		Cm = J(1, K, NULL)
		for (k=1; k<=K; k++) {
			stata("plugin call saomnativesim " + invtokens("c" :+ strofreal(1..n)) + ", " + char(34) + "CONTRIBK|" + strofreal(w) + " " + strofreal(k) + char(34))
			X0 = st_data((1::n), (1..n))
			Cm[k] = &(X0 :+ 0)
		}
		SaomImpPeriod(Cm, theta[1..K], eRI, eI, sg, rh)
		expRI[., w] = eRI
		expI[., w] = eI
		sigmas[., w] = sg
		RH[w] = rh
		for (b=1; b<=C.nb; b++) {
			Cm = J(1, C.pB[b], NULL)
			o = C.off[b] - 1
			for (k=1; k<=C.pB[b]; k++) {
				stata("plugin call saomnativesim c1 c2, " + char(34) + "CONTRIBB|" + strofreal(w) + " " + strofreal(k) + " " + strofreal(b) + char(34))
				X0 = st_data((1::n), (1, 2))
				X0 = (X0[., 1], J(n, 1, 0), X0[., 2])
				Cm[k] = &(X0 :+ 0)
			}
			thb = theta[(K + o + 1)..(K + o + C.pB[b])]
			SaomImpPeriod(Cm, thb, eRI, eI, sg, rh)
			expRIb[(o+1)..(o+C.pB[b]), w] = eRI
			expIb[(o+1)..(o+C.pB[b]), w] = eI
			sigmasb[(o+1)..(o+C.pB[b]), w] = sg
			RHb[b, w] = rh
		}
	}
	st_framecurrent(origframe)
	stata("capture frame drop __saom_contrib")
	SaomBatchCleanup()
	st_matrix("__nwsaom_imp_RI", expRI)
	st_matrix("__nwsaom_imp_I", expI)
	st_matrix("__nwsaom_imp_sigmas", sigmas)
	st_matrix("__nwsaom_imp_sigma", sqrt(rowsum(sigmas :^ 2) / P))
	st_matrix("__nwsaom_imp_RH", RH)
	st_matrix("__nwsaom_impb_RI", expRIb)
	st_matrix("__nwsaom_impb_I", expIb)
	st_matrix("__nwsaom_impb_sigmas", sigmasb)
	st_matrix("__nwsaom_impb_sigma", sqrt(rowsum(sigmasb :^ 2) / P))
	st_matrix("__nwsaom_impb_RH", RHb)
	st_matrix("__nwsaom_impb_pb", C.pB)
}

/* the dense adjacency matrix of n actors from a tie list */
real matrix SaomTiesDense(real matrix ties, real scalar n) {
	real matrix A
	real scalar k
	A = J(n, n, 0)
	for (k=1; k<=rows(ties); k++) A[ties[k,1], ties[k,2]] = 1
	return(A)
}
/* estat simulate after a fit with several behaviors: nsim replicates of every period (each from its observed start wave);
   the Stata matrices simname (nsim*P rows: sim, period, ties, mutual, transitive, the behavior means) and obsname (P rows);
   with stub: the networks stub_<s>_p<pd> and the behavior variables stub_<s>_p<pd>_<name> (names checked by the caller) */
void SaomMBSimStudy(real scalar nsim, real scalar P, real rowvector par, string scalar simname, string scalar obsname,
	string scalar stub, string scalar bnames, string scalar repl) {
	struct SaomMBCtx scalar C
	real matrix S, O, ties, behs, D
	real scalar s, pd, row, b, vi
	string rowvector bn
	string scalar nm

	C = SaomMBLastCtx()
	bn = tokens(bnames)
	S = J(nsim * P, 5 + C.nb, .)
	O = J(P, 5 + C.nb, .)
	for (pd=1; pd<=P; pd++) {
		behs = J(1, C.nb, .)
		for (b=1; b<=C.nb; b++) behs[b] = mean(*C.Behwaves[b, pd+1])
		O[pd, .] = (SaomSimSummary((*C.Gwaves[pd+1]).to_dense(), pd, .)[1..5], behs)
	}
	row = 0
	for (s=1; s<=nsim; s++) {
		for (pd=1; pd<=P; pd++) {
			row++
			SaomMBSimFinal(C, par, pd, ties, behs)
			D = SaomTiesDense(ties, C.n)
			S[row, .] = (s, SaomSimSummary(D, pd, .)[2..5], mean(behs))
			if (stub != "") {
				nm = stub + "_" + strofreal(s) + "_p" + strofreal(pd)
				st_matrix("__nwsaom_sim_mat", D)
				stata("nwset, mat(__nwsaom_sim_mat) directed name(" + nm + ") nooutput " + repl)
				for (b=1; b<=C.nb; b++) {
					vi = _st_varindex(nm + "_" + bn[b])
					if (vi >= .) vi = st_addvar("double", nm + "_" + bn[b])
					st_store(., vi, J(st_nobs(), 1, .))
					st_store((1::C.n), vi, behs[., b])
				}
			}
		}
	}
	if (C.use_native) SaomBatchCleanup()
	st_matrix(simname, S)
	st_matrix(obsname, O)
	stata("capture matrix drop __nwsaom_sim_mat")
}


/* ===================================================================
   RSiena's behavior effects of the network position and of the alters (priorities 3 and 4 of the development notes), copied from the C++ of
   IndegreeEffect, OutdegreeEffect, ReciprocalDegreeBehaviorEffect, IsolateEffect, AverageAlterEffect, MaxAlterEffect, AverageReciprocatedAlterEffect and
   SimilarityEffect. The behavior values are centred by the overall mean in the statistics (currentValues) and in the alter sums (centeredValue()).
   RSiena quirks copied: the alter-popularity contribution of avAltPop/totAltPop adds the popularity sum to the plain alter sum and ignores the difference;
   in the alter-popularity counts of SimilarityEffect an equal alter is added to the HIGHER count (lnumberAlterEqualPop is never incremented).
   =================================================================== */
real scalar _sb_c(class SaomBehavior scalar Beh, real scalar j) return(Beh.values[j] - Beh.overallMean)
real rowvector stat_saom_bdeg(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar kind) {
	real scalar i, tot, w
	tot = 0
	for (i=1; i<=G.n; i++) {
		if (kind == 1) w = G.din[i]
		else if (kind == 2) w = G.dout[i]
		else if (kind == 3) w = _saom_recdeg(G, i)
		else if (kind == 4) w = (G.din[i] == 0)
		else w = (G.dout[i] == 0)
		tot = tot + _sb_c(Beh, i) * w
	}
	return(tot)
}
real scalar change_saom_bdeg(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff, real scalar kind) {
	real scalar w
	if (kind == 1) w = G.din[i]
	else if (kind == 2) w = G.dout[i]
	else if (kind == 3) w = _saom_recdeg(G, i)
	else if (kind == 4) w = (G.din[i] == 0)
	else w = (G.dout[i] == 0)
	return(diff * w)
}
real rowvector stat_saom_indeg(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bdeg(Beh, G, 1))
real scalar change_saom_indeg(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bdeg(Beh, G, i, diff, 1))
real rowvector stat_saom_outdeg(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bdeg(Beh, G, 2))
real scalar change_saom_outdeg(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bdeg(Beh, G, i, diff, 2))
real rowvector stat_saom_recipdeg(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bdeg(Beh, G, 3))
real scalar change_saom_recipdeg(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bdeg(Beh, G, i, diff, 3))
real rowvector stat_saom_isolate(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bdeg(Beh, G, 4))
real scalar change_saom_isolate(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bdeg(Beh, G, i, diff, 4))
real rowvector stat_saom_outisolate(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bdeg(Beh, G, 5))
real scalar change_saom_outisolate(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bdeg(Beh, G, i, diff, 5))

/* totAlt (divide = 0), avAltPop / totAltPop (alterPop = 1) */
real rowvector stat_saom_balter(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar divide, real scalar pop) {
	real scalar i, k, s, nb, tot
	real rowvector nbr
	tot = 0
	for (i=1; i<=G.n; i++) {
		nbr = G.neighbors_out(i)
		nb = cols(nbr)
		if (nb == 0) continue
		s = 0
		for (k=1; k<=nb; k++) s = s + _sb_c(Beh, nbr[k]) * (pop ? G.din[nbr[k]] : 1)
		s = s * _sb_c(Beh, i)
		if (divide) s = s / nb
		tot = tot + s
	}
	return(tot)
}
real scalar change_saom_balter(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff, real scalar divide, real scalar pop) {
	real scalar k, nb, ch, tota, popsum
	real rowvector nbr
	nbr = G.neighbors_out(i)
	nb = cols(nbr)
	tota = 0
	for (k=1; k<=nb; k++) tota = tota + _sb_c(Beh, nbr[k])
	ch = tota
	if (nb > 0) {
		if (pop) {
			popsum = 0
			for (k=1; k<=nb; k++) popsum = popsum + _sb_c(Beh, nbr[k]) * G.din[nbr[k]]
			ch = ch + popsum
		}
		else ch = diff * tota
		if (divide) ch = ch / nb
	}
	return(ch)
}
real rowvector stat_saom_totalt(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_balter(Beh, G, 0, 0))
real scalar change_saom_totalt(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_balter(Beh, G, i, diff, 0, 0))
real rowvector stat_saom_avaltpop(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_balter(Beh, G, 1, 1))
real scalar change_saom_avaltpop(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_balter(Beh, G, i, diff, 1, 1))
real rowvector stat_saom_totaltpop(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_balter(Beh, G, 0, 1))
real scalar change_saom_totaltpop(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_balter(Beh, G, i, diff, 0, 1))

/* maxAlt (minim = 0) / minAlt (minim = 1) */
real rowvector stat_saom_bmaxalt(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar minim) {
	real scalar i, k, m, tot, v
	real rowvector nbr
	tot = 0
	for (i=1; i<=G.n; i++) {
		nbr = G.neighbors_out(i)
		if (cols(nbr) == 0) continue
		m = (minim ? 1000 : -1000)
		for (k=1; k<=cols(nbr); k++) {
			v = _sb_c(Beh, nbr[k])
			if (minim ? v < m : v > m) m = v
		}
		tot = tot + m * _sb_c(Beh, i)
	}
	return(tot)
}
real scalar change_saom_bmaxalt(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff, real scalar minim) {
	real scalar k, m, v
	real rowvector nbr
	nbr = G.neighbors_out(i)
	if (cols(nbr) == 0 | diff == 0) return(0)
	m = (minim ? 1000 : -1000)
	for (k=1; k<=cols(nbr); k++) {
		v = _sb_c(Beh, nbr[k])
		if (minim ? v < m : v > m) m = v
	}
	return(m * diff)
}
real rowvector stat_saom_maxalt(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bmaxalt(Beh, G, 0))
real scalar change_saom_maxalt(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bmaxalt(Beh, G, i, diff, 0))
real rowvector stat_saom_minalt(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bmaxalt(Beh, G, 1))
real scalar change_saom_minalt(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bmaxalt(Beh, G, i, diff, 1))

/* avRecAlt (divide = 1) / totRecAlt: the reciprocated alters */
real scalar _sb_recalts(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar cnt) {
	real rowvector nbr
	real scalar k, s
	nbr = G.neighbors_out(i)
	s = 0
	cnt = 0
	for (k=1; k<=cols(nbr); k++) {
		if (G.has_edge(nbr[k], i)) {
			s = s + _sb_c(Beh, nbr[k])
			cnt++
		}
	}
	return(s)
}
real rowvector stat_saom_brecalt(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar divide) {
	real scalar i, s, cnt, tot
	tot = 0
	for (i=1; i<=G.n; i++) {
		s = _sb_recalts(Beh, G, i, cnt)
		if (cnt > 0) {
			s = s * _sb_c(Beh, i)
			if (divide) s = s / cnt
			tot = tot + s
		}
	}
	return(tot)
}
real scalar change_saom_brecalt(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff, real scalar divide) {
	real scalar s, cnt, ch
	s = _sb_recalts(Beh, G, i, cnt)
	ch = 0
	if (cnt > 0) {
		ch = diff * s
		if (divide) ch = ch / cnt
	}
	return(ch)
}
real rowvector stat_saom_avrecalt(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_brecalt(Beh, G, 1))
real scalar change_saom_avrecalt(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_brecalt(Beh, G, i, diff, 1))
real rowvector stat_saom_totrecalt(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_brecalt(Beh, G, 0))
real scalar change_saom_totrecalt(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_brecalt(Beh, G, i, diff, 0))

/* RSiena SimilarityEffect(average, alterPopularity, egoPopularity, hi, lo); flags in the 5-vector fl */
real rowvector stat_saom_bsim(class SaomBehavior scalar Beh, class SaomGraph scalar G, real rowvector fl) {
	real scalar i, k, nb, tot, st, dif, cnt, totc
	real rowvector nbr
	tot = 0
	for (i=1; i<=G.n; i++) {
		nbr = G.neighbors_out(i)
		nb = cols(nbr)
		st = 0
		cnt = 0
		totc = 0
		for (k=1; k<=nb; k++) {
			dif = _sb_c(Beh, nbr[k]) - _sb_c(Beh, i)
			if (fl[2]) dif = dif * G.din[nbr[k]]
			if (fl[4]) if (dif > 0) st = st + dif
			if (fl[5]) if (dif < 0) st = st - dif
			cnt++
			if (fl[2]) totc = totc + G.din[nbr[k]]
		}
		if (!fl[2]) totc = cnt
		st = totc - st / Beh.range
		if (fl[4] & fl[5]) st = st - totc * Beh.simMean
		if (fl[1] & cnt > 0) st = st / cnt
		if (fl[3]) st = st * G.din[i]
		tot = tot + st
	}
	return(tot)
}
real scalar change_saom_bsim(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff, real rowvector fl) {
	real scalar k, nb, nh, nl, ne, nhp, nlp, nep, vego, vj, tc, ch
	real rowvector nbr
	nbr = G.neighbors_out(i)
	nb = cols(nbr)
	if (nb == 0) return(0)
	nh = 0
	nl = 0
	ne = 0
	nhp = 0
	nlp = 0
	nep = 0
	vego = Beh.values[i]
	for (k=1; k<=nb; k++) {
		vj = Beh.values[nbr[k]]
		if (vj > vego) {
			nh++
			nhp = nhp + G.din[nbr[k]]
		}
		else if (vj < vego) {
			nl++
			nlp = nlp + G.din[nbr[k]]
		}
		else {
			ne++
			nhp = nhp + G.din[nbr[k]]		// RSiena: the equal alters are added to the HIGHER popularity count
		}
	}
	tc = 0
	if (fl[2]) {
		if (diff > 0) {
			if (fl[4]) tc = tc + nhp
			if (fl[5]) tc = tc - nep - nlp
		}
		else if (diff < 0) {
			if (fl[4]) tc = tc - nhp - nep
			if (fl[5]) tc = tc + nlp
		}
	}
	else {
		if (diff > 0) {
			if (fl[4]) tc = tc + nh
			if (fl[5]) tc = tc - ne - nl
		}
		else if (diff < 0) {
			if (fl[4]) tc = tc - nh - ne
			if (fl[5]) tc = tc + nl
		}
	}
	ch = tc / Beh.range
	if (fl[1]) ch = ch / nb
	else if (fl[4] & fl[5]) ch = ch - nb * Beh.simMean
	if (fl[3]) ch = ch * G.din[i]
	return(ch)
}
real rowvector stat_saom_totsim(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bsim(Beh, G, (0,0,0,1,1)))
real scalar change_saom_totsim(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bsim(Beh, G, i, diff, (0,0,0,1,1)))
real rowvector stat_saom_avatthigher(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bsim(Beh, G, (1,0,0,1,0)))
real scalar change_saom_avatthigher(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bsim(Beh, G, i, diff, (1,0,0,1,0)))
real rowvector stat_saom_avattlower(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bsim(Beh, G, (1,0,0,0,1)))
real scalar change_saom_avattlower(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bsim(Beh, G, i, diff, (1,0,0,0,1)))
real rowvector stat_saom_totatthigher(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bsim(Beh, G, (0,0,0,1,0)))
real scalar change_saom_totatthigher(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bsim(Beh, G, i, diff, (0,0,0,1,0)))
real rowvector stat_saom_totattlower(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bsim(Beh, G, (0,0,0,0,1)))
real scalar change_saom_totattlower(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bsim(Beh, G, i, diff, (0,0,0,0,1)))
real rowvector stat_saom_avsimpopalt(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bsim(Beh, G, (1,1,0,1,1)))
real scalar change_saom_avsimpopalt(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bsim(Beh, G, i, diff, (1,1,0,1,1)))
real rowvector stat_saom_totsimpopalt(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bsim(Beh, G, (0,1,0,1,1)))
real scalar change_saom_totsimpopalt(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bsim(Beh, G, i, diff, (0,1,0,1,1)))
real rowvector stat_saom_avsimpopego(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bsim(Beh, G, (1,0,1,1,1)))
real scalar change_saom_avsimpopego(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bsim(Beh, G, i, diff, (1,0,1,1,1)))

/* protocol 36: effFrom. The covariates live in the global matrix __saom_behcov (n x ncov, centred, set by nwsaom.ado);
   term effcovJ is RSiena's MainCovariateEffect on covariate column J: contribution diff * x_i, statistic z_i * x_i */
real rowvector stat_saom_effcov(class SaomBehavior scalar Beh, real scalar j) {
	external real matrix __saom_behcov
	external real rowvector __saom_behcovoff, __saom_behcovper
	external real scalar __saom_behcov_pd
	real scalar col
	// one vector product instead of a loop of 810+ calls (each call costs about 20 ms in a joint model)
	col = __saom_behcovoff[j] + (__saom_behcovper[j] > 1 ? __saom_behcov_pd - 1 : 0)
	return(quadcross(Beh.values[1::Beh.n] :- Beh.overallMean, __saom_behcov[1::Beh.n, col]))
}
real scalar change_saom_effcov(class SaomBehavior scalar Beh, real scalar i, real scalar diff, real scalar j) {
	external real matrix __saom_behcov
	return(diff * _sb_cv(i, j))
}
/* covariates of the behavior covariate effects: names[j] is the label, vlists[j] the variable list (one variable = constant,
   nper variables = changing, period p takes the p-th); centred by the mean of all its values (RSiena); stored in
   __saom_behcov (n x columns), __saom_behcovoff / __saom_behcovper (first column and number of periods per covariate),
   __saom_behcovnames; __saom_behcov_pd is the period the Mata terms read (SaomBehCovPd()) */
void SaomBehCovInit() {
	external real matrix __saom_behcov
	external real rowvector __saom_behcovmean
	external real rowvector __saom_behcovoff, __saom_behcovper
	external real scalar __saom_behcov_pd
	external string rowvector __saom_behcovnames
	external real rowvector __saom_behcovdyn
	__saom_behcov = J(st_nobs(), 0, 0)
	__saom_behcovdyn = J(1, 0, 0)
	__saom_behcovnames = J(1, 0, "")
	__saom_behcovoff = J(1, 0, 0)
	__saom_behcovper = J(1, 0, 1)
	__saom_behcovmean = J(1, 0, 0)
	__saom_behcov_pd = 1
}
void SaomBehCovAdd(string scalar name, string scalar vlist, real scalar nper) {
	external real matrix __saom_behcov
	external real rowvector __saom_behcovoff, __saom_behcovper
	external string rowvector __saom_behcovnames
	external real rowvector __saom_behcovmean
	external real rowvector __saom_behcovdyn
	real matrix X
	string rowvector vv
	vv = tokens(vlist)
	if (cols(vv) > 1) vv = vv[1..nper]
	X = st_data(., vv)
	X = editmissing(X, mean(vec(X)))
	__saom_behcovmean = (__saom_behcovmean, mean(vec(X)))
	__saom_behcovnames = (__saom_behcovnames, name)
	__saom_behcovoff = (__saom_behcovoff, cols(__saom_behcov) + 1)
	__saom_behcovper = (__saom_behcovper, cols(vv))
	__saom_behcov = (__saom_behcov, X :- mean(vec(X)))
	__saom_behcovdyn = (__saom_behcovdyn, 0)
}
/* protocol 53: another co-evolving behavior (number bidx >= 2 in behavior()) as the covariate of the behavior-1 effects: a slot with a placeholder; the values
   (centred wave values of that behavior, period p = the period's start wave) are filled by SaomBehCovFillDyn() once the estimator knows the waves */
void SaomBehCovAddDyn(string scalar name, real scalar bidx, real scalar nper) {
	external real matrix __saom_behcov
	external real rowvector __saom_behcovoff, __saom_behcovper
	external string rowvector __saom_behcovnames
	external real rowvector __saom_behcovmean
	external real rowvector __saom_behcovdyn
	__saom_behcovmean = (__saom_behcovmean, 0)
	__saom_behcovnames = (__saom_behcovnames, name)
	__saom_behcovoff = (__saom_behcovoff, cols(__saom_behcov) + 1)
	__saom_behcovper = (__saom_behcovper, nper)
	__saom_behcov = (__saom_behcov, J(rows(__saom_behcov), nper, 0))
	__saom_behcovdyn = (__saom_behcovdyn, bidx)
}
void SaomBehCovFillDyn(pointer(real colvector) matrix Behwaves, real rowvector overallMean) {
	external real matrix __saom_behcov
	external real rowvector __saom_behcovoff, __saom_behcovper, __saom_behcovmean, __saom_behcovdyn
	real scalar j, pd, b
	if (findexternal("__saom_behcovdyn") == NULL) return
	for (j=1; j<=cols(__saom_behcovdyn); j++) {
		b = __saom_behcovdyn[j]
		if (b < 1) continue
		if (b > rows(Behwaves)) {
			errprintf("nwsaom: behx()/behfrom() name the covariate beh" + strofreal(b) + ", but behavior() has only " + strofreal(rows(Behwaves)) + " behaviors.\n")
			exit(198)
		}
		for (pd=1; pd<=__saom_behcovper[j]; pd++) __saom_behcov[., __saom_behcovoff[j] + pd - 1] = *Behwaves[b, pd] :- overallMean[b]
		__saom_behcovmean[j] = overallMean[b]
	}
}
void SaomBehCovPd(real scalar pd) {
	external real scalar __saom_behcov_pd
	if (findexternal("__saom_behcov_pd") != NULL) __saom_behcov_pd = pd
}
real scalar _sb_cv(real scalar i, real scalar j) {
	external real matrix __saom_behcov
	external real rowvector __saom_behcovoff, __saom_behcovper
	external real scalar __saom_behcov_pd
	return(__saom_behcov[i, __saom_behcovoff[j] + (__saom_behcovper[j] > 1 ? __saom_behcov_pd - 1 : 0)])
}
void SaomBehCovRename(class SaomBehaviorModel scalar Mbeh, string rowvector vars) {
	external string rowvector __saom_behdynames
	real scalar j, t, v, q
	string rowvector fam
	fam = _sb_bsfamilies()
	for (t=1; t<=Mbeh.nterms; t++) {
		if (_sb_buparse(substr(Mbeh.coefnames[t], 5, .))[1] >= 0) {
			Mbeh.coefnames[t] = "beh_" + _sb_buname(substr(Mbeh.coefnames[t], 5, .))
			continue
		}
		if (_sb_shparse(substr(Mbeh.coefnames[t], 5, .))[1] >= 0) {
			Mbeh.coefnames[t] = "beh_" + _sb_shname(substr(Mbeh.coefnames[t], 5, .))
			continue
		}
		if (_sb_brparse(substr(Mbeh.coefnames[t], 5, .))[1] >= 0) {
			Mbeh.coefnames[t] = "beh_" + _sb_brfamilies()[mod(_sb_brparse(substr(Mbeh.coefnames[t], 5, .))[1], 10) + 1] + (_sb_brparse(substr(Mbeh.coefnames[t], 5, .))[1] < 10 & anyof((0, 2, 8), _sb_brparse(substr(Mbeh.coefnames[t], 5, .))[1]) ? "_p1" : "") + "_" + __saom_behdynames[_sb_brparse(substr(Mbeh.coefnames[t], 5, .))[2]]
			continue
		}
		q = _sb_bsparse(substr(Mbeh.coefnames[t], 5, .))[1]
		if (q >= 0) Mbeh.coefnames[t] = "beh_" + fam[q + 1] + "_" + vars[_sb_bsparse(substr(Mbeh.coefnames[t], 5, .))[2]]
	}
	string rowvector pf, lab
	pf = ("effcov", "avxalt", "avsamexalt", "totxalt", "totsamexalt")
	lab = ("from", "avxalt", "avsamexalt", "totxalt", "totsamexalt")
	for (j=1; j<=cols(vars); j++) for (t=1; t<=Mbeh.nterms; t++) for (v=1; v<=5; v++) if (Mbeh.coefnames[t] == "beh_" + pf[v] + strofreal(j)) Mbeh.coefnames[t] = "beh_" + lab[v] + "_" + vars[j]
}
/* protocol 37: avXAlt / avSameXAlt / totXAlt / totSameXAlt (RSiena AltersCovariateAverageEffect) on covariate column j of __saom_behcov:
   contribution diff * T_i, statistic z_i * T_i, T_i = average (av) or sum (tot) over i's out-alters of the centred covariate (X)
   or of the indicator "same covariate value as ego" (SameX), 0 without out-ties */
real scalar _sb_xaltT(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar j, real scalar v) {
	external real matrix __saom_behcov
	real scalar k, t, nb, a
	real rowvector al
	al = G.neighbors_out(i)
	nb = cols(al)
	if (nb == 0) return(0)
	t = 0
	for (k=1; k<=nb; k++) {
		a = al[k]
		if (v == 1 | v == 3) t = t + (abs(_sb_cv(a, j) - _sb_cv(i, j)) < 1e-6)
		else t = t + _sb_cv(a, j)
	}
	return(v <= 1 ? t / nb : t)
}
real rowvector stat_saom_xalt(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar j, real scalar v) {
	real scalar i, tot
	tot = 0
	for (i=1; i<=Beh.n; i++) tot = tot + _sb_c(Beh, i) * _sb_xaltT(Beh, G, i, j, v)
	return(tot)
}
real scalar change_saom_xalt(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff, real scalar j, real scalar v) {
	return(diff * _sb_xaltT(Beh, G, i, j, v))
}
real rowvector stat_saom_avxalt1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 1, 0))
real scalar change_saom_avxalt1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 1, 0))
real rowvector stat_saom_avxalt2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 2, 0))
real scalar change_saom_avxalt2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 2, 0))
real rowvector stat_saom_avxalt3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 3, 0))
real scalar change_saom_avxalt3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 3, 0))
real rowvector stat_saom_avxalt4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 4, 0))
real scalar change_saom_avxalt4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 4, 0))
real rowvector stat_saom_avxalt5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 5, 0))
real scalar change_saom_avxalt5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 5, 0))
real rowvector stat_saom_avxalt6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 6, 0))
real scalar change_saom_avxalt6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 6, 0))
real rowvector stat_saom_avxalt7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 7, 0))
real scalar change_saom_avxalt7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 7, 0))
real rowvector stat_saom_avxalt8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 8, 0))
real scalar change_saom_avxalt8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 8, 0))
real rowvector stat_saom_avsamexalt1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 1, 1))
real scalar change_saom_avsamexalt1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 1, 1))
real rowvector stat_saom_avsamexalt2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 2, 1))
real scalar change_saom_avsamexalt2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 2, 1))
real rowvector stat_saom_avsamexalt3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 3, 1))
real scalar change_saom_avsamexalt3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 3, 1))
real rowvector stat_saom_avsamexalt4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 4, 1))
real scalar change_saom_avsamexalt4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 4, 1))
real rowvector stat_saom_avsamexalt5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 5, 1))
real scalar change_saom_avsamexalt5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 5, 1))
real rowvector stat_saom_avsamexalt6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 6, 1))
real scalar change_saom_avsamexalt6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 6, 1))
real rowvector stat_saom_avsamexalt7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 7, 1))
real scalar change_saom_avsamexalt7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 7, 1))
real rowvector stat_saom_avsamexalt8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 8, 1))
real scalar change_saom_avsamexalt8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 8, 1))
real rowvector stat_saom_totxalt1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 1, 2))
real scalar change_saom_totxalt1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 1, 2))
real rowvector stat_saom_totxalt2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 2, 2))
real scalar change_saom_totxalt2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 2, 2))
real rowvector stat_saom_totxalt3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 3, 2))
real scalar change_saom_totxalt3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 3, 2))
real rowvector stat_saom_totxalt4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 4, 2))
real scalar change_saom_totxalt4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 4, 2))
real rowvector stat_saom_totxalt5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 5, 2))
real scalar change_saom_totxalt5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 5, 2))
real rowvector stat_saom_totxalt6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 6, 2))
real scalar change_saom_totxalt6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 6, 2))
real rowvector stat_saom_totxalt7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 7, 2))
real scalar change_saom_totxalt7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 7, 2))
real rowvector stat_saom_totxalt8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 8, 2))
real scalar change_saom_totxalt8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 8, 2))
real rowvector stat_saom_totsamexalt1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 1, 3))
real scalar change_saom_totsamexalt1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 1, 3))
real rowvector stat_saom_totsamexalt2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 2, 3))
real scalar change_saom_totsamexalt2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 2, 3))
real rowvector stat_saom_totsamexalt3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 3, 3))
real scalar change_saom_totsamexalt3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 3, 3))
real rowvector stat_saom_totsamexalt4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 4, 3))
real scalar change_saom_totsamexalt4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 4, 3))
real rowvector stat_saom_totsamexalt5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 5, 3))
real scalar change_saom_totsamexalt5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 5, 3))
real rowvector stat_saom_totsamexalt6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 6, 3))
real scalar change_saom_totsamexalt6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 6, 3))
real rowvector stat_saom_totsamexalt7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 7, 3))
real scalar change_saom_totsamexalt7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 7, 3))
real rowvector stat_saom_totsamexalt8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_xalt(Beh, G, 8, 3))
real scalar change_saom_totsamexalt8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_xalt(Beh, G, i, diff, 8, 3))
/* term name "avxalt3" etc. -> (variant 0..3, slot 1..8), or (-1, 0) */
real rowvector _sb_xaltparse(string scalar nm) {
	string rowvector pf
	real scalar v, sl
	pf = ("avxalt", "avsamexalt", "totxalt", "totsamexalt")
	for (v=1; v<=4; v++) {
		if (substr(nm, 1, strlen(pf[v])) == pf[v]) {
			sl = strtoreal(substr(nm, strlen(pf[v]) + 1, .))
			if (sl >= 1 & sl <= 8 & sl == floor(sl)) return((v - 1, sl))
		}
	}
	return((-1, 0))
}
string scalar SaomBehCovTrailer(real scalar n) {
	external real matrix __saom_behcov
	external real rowvector __saom_behcovoff, __saom_behcovper, __saom_behcovmean
	external real rowvector __saom_behcovdyn
	string scalar out
	real scalar j, i, q
	if (findexternal("__saom_behcov") == NULL) return(" 0")
	if (rows(__saom_behcov) != n | cols(__saom_behcovoff) == 0) return(" 0")
	out = " " + strofreal(cols(__saom_behcovoff))
	for (j=1; j<=cols(__saom_behcovoff); j++) {
		out = out + " " + strofreal(__saom_behcovper[j])
		for (q=0; q<__saom_behcovper[j]; q++) for (i=1; i<=n; i++) out = out + " " + strofreal(__saom_behcov[i, __saom_behcovoff[j] + q], "%25.17g")
		out = out + " " + strofreal(__saom_behcovmean[j], "%25.17g")
	}
	for (j=1; j<=cols(__saom_behcovoff); j++) out = out + " " + strofreal(findexternal("__saom_behcovdyn") == NULL ? 0 : max((__saom_behcovdyn[j] - 1, 0)))
	return(out)
}
real rowvector stat_saom_effcov1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_effcov(Beh, 1))
real scalar change_saom_effcov1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_effcov(Beh, i, diff, 1))
real rowvector stat_saom_effcov2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_effcov(Beh, 2))
real scalar change_saom_effcov2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_effcov(Beh, i, diff, 2))
real rowvector stat_saom_effcov3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_effcov(Beh, 3))
real scalar change_saom_effcov3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_effcov(Beh, i, diff, 3))
real rowvector stat_saom_effcov4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_effcov(Beh, 4))
real scalar change_saom_effcov4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_effcov(Beh, i, diff, 4))
real rowvector stat_saom_effcov5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_effcov(Beh, 5))
real scalar change_saom_effcov5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_effcov(Beh, i, diff, 5))
real rowvector stat_saom_effcov6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_effcov(Beh, 6))
real scalar change_saom_effcov6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_effcov(Beh, i, diff, 6))
real rowvector stat_saom_effcov7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_effcov(Beh, 7))
real scalar change_saom_effcov7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_effcov(Beh, i, diff, 7))
real rowvector stat_saom_effcov8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_effcov(Beh, 8))
real scalar change_saom_effcov8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_effcov(Beh, i, diff, 8))

/* protocol 43: behavior effects of the network x a covariate (RSiena avXInAlt ... degNegContrX; see bs_T() in native/saom_sim.c). NATIVE ONLY:
   Mata evaluates the observed statistic. bs<f>_<slot> = family f on covariate slot `slot'. */
real colvector _sb_bsalters(class SaomGraph scalar G, real scalar i, real scalar set) {
	real rowvector nb
	real colvector out
	real scalar m
	if (set == 1) return(G.neighbors_in(i)')
	nb = G.neighbors_out(i)
	if (set == 0) return(nb')
	out = J(0, 1, 0)
	for (m=1; m<=cols(nb); m++) if (G.has_edge(nb[m], i)) out = out \ nb[m]
	return(out)
}
real scalar _sb_bsT(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar f, real scalar sl, real scalar i) {
	external real rowvector __saom_behcovmean
	real colvector al
	real scalar kindX, kindSame, kindZS, kindZX, div, set, m, j, nalt, t, same, best, c
	kindX = (f <= 3)
	kindSame = (f >= 4 & f <= 7)
	kindZS = (f >= 8 & f <= 11)
	kindZX = (f == 12)
	div = (f == 0 | f == 2 | f == 4 | f == 6 | f == 8 | f == 10 | f == 12)
	set = (f <= 1 | f == 4 | f == 5) ? 1 : ((f == 2 | f == 3 | f == 6 | f == 7 | f == 10 | f == 11) ? 2 : 0)
	al = _sb_bsalters(G, i, (f == 15 | f == 16) ? 0 : set)
	if (f == 15 | f == 16) {
		if (rows(al) == 0) return(0)
		best = _sb_cv(al[1], sl)
		for (m=2; m<=rows(al); m++) {
			c = _sb_cv(al[m], sl)
			if (f == 15 ? c < best : c > best) best = c
		}
		return(best)
	}
	nalt = 0
	t = 0
	for (m=1; m<=rows(al); m++) {
		j = al[m]
		same = (abs(_sb_cv(j, sl) - _sb_cv(i, sl)) < 1e-6)
		if (kindX) {
			t = t + _sb_cv(j, sl)
			nalt = nalt + 1
		}
		else if (kindSame) {
			t = t + same
			nalt = nalt + 1
		}
		else if (kindZS) {
			if (same) {
				t = t + _sb_c(Beh, j)
				nalt = nalt + 1
			}
		}
		else if (kindZX) {
			t = t + _sb_c(Beh, j) * _sb_cv(j, sl)
			nalt = nalt + 1
		}
	}
	if (nalt == 0) return(0)
	return(div ? t / nalt : t)
}
real scalar _sb_bsego(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar f, real scalar sl, real scalar i) {
	real rowvector nb
	real scalar st, m, j, xi, c, deg
	if (f >= 17) {
		xi = _sb_cv(i, sl)
		deg = cols(G.neighbors_out(i))
		c = 0
		if (f == 17 | f == 18) if (deg > xi) c = deg - xi
		if (f == 17 | f == 19) if (deg < xi) c = xi - deg
		return(_sb_c(Beh, i) * c)
	}
	if (f == 13 | f == 14) {
		nb = G.neighbors_out(i)
		st = 0
		for (m=1; m<=cols(nb); m++) {
			j = nb[m]
			st = st + (1 - abs(Beh.values[i] - Beh.values[j]) / Beh.range - Beh.simMean) * _sb_cv(j, sl)
		}
		if (f == 13 & cols(nb) > 0) st = st / cols(nb)
		return(st)
	}
	return(_sb_c(Beh, i) * _sb_bsT(Beh, G, f, sl, i))
}
real rowvector stat_saom_bs(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar f, real scalar sl) {
	real scalar i, tot
	tot = 0
	for (i=1; i<=Beh.n; i++) tot = tot + _sb_bsego(Beh, G, f, sl, i)
	return(tot)
}
real scalar change_saom_bs(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) {
	errprintf("{p 0 2 2}nwsaom: this behavior effect needs a newer native plugin (update nwcommands and nwsaom, or compile the plugin on this computer with: nwinstall, buildplugin(nwsaom)); there is no Mata implementation of its simulation.{p_end}\n")
	exit(198)
	return(0)
}
real rowvector stat_saom_bs0_1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 0, 1))
real scalar change_saom_bs0_1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs0_2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 0, 2))
real scalar change_saom_bs0_2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs0_3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 0, 3))
real scalar change_saom_bs0_3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs0_4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 0, 4))
real scalar change_saom_bs0_4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs0_5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 0, 5))
real scalar change_saom_bs0_5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs0_6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 0, 6))
real scalar change_saom_bs0_6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs0_7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 0, 7))
real scalar change_saom_bs0_7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs0_8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 0, 8))
real scalar change_saom_bs0_8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs1_1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 1, 1))
real scalar change_saom_bs1_1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs1_2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 1, 2))
real scalar change_saom_bs1_2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs1_3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 1, 3))
real scalar change_saom_bs1_3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs1_4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 1, 4))
real scalar change_saom_bs1_4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs1_5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 1, 5))
real scalar change_saom_bs1_5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs1_6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 1, 6))
real scalar change_saom_bs1_6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs1_7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 1, 7))
real scalar change_saom_bs1_7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs1_8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 1, 8))
real scalar change_saom_bs1_8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs2_1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 2, 1))
real scalar change_saom_bs2_1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs2_2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 2, 2))
real scalar change_saom_bs2_2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs2_3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 2, 3))
real scalar change_saom_bs2_3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs2_4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 2, 4))
real scalar change_saom_bs2_4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs2_5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 2, 5))
real scalar change_saom_bs2_5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs2_6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 2, 6))
real scalar change_saom_bs2_6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs2_7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 2, 7))
real scalar change_saom_bs2_7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs2_8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 2, 8))
real scalar change_saom_bs2_8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs3_1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 3, 1))
real scalar change_saom_bs3_1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs3_2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 3, 2))
real scalar change_saom_bs3_2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs3_3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 3, 3))
real scalar change_saom_bs3_3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs3_4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 3, 4))
real scalar change_saom_bs3_4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs3_5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 3, 5))
real scalar change_saom_bs3_5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs3_6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 3, 6))
real scalar change_saom_bs3_6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs3_7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 3, 7))
real scalar change_saom_bs3_7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs3_8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 3, 8))
real scalar change_saom_bs3_8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs4_1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 4, 1))
real scalar change_saom_bs4_1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs4_2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 4, 2))
real scalar change_saom_bs4_2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs4_3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 4, 3))
real scalar change_saom_bs4_3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs4_4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 4, 4))
real scalar change_saom_bs4_4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs4_5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 4, 5))
real scalar change_saom_bs4_5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs4_6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 4, 6))
real scalar change_saom_bs4_6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs4_7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 4, 7))
real scalar change_saom_bs4_7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs4_8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 4, 8))
real scalar change_saom_bs4_8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs5_1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 5, 1))
real scalar change_saom_bs5_1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs5_2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 5, 2))
real scalar change_saom_bs5_2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs5_3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 5, 3))
real scalar change_saom_bs5_3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs5_4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 5, 4))
real scalar change_saom_bs5_4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs5_5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 5, 5))
real scalar change_saom_bs5_5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs5_6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 5, 6))
real scalar change_saom_bs5_6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs5_7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 5, 7))
real scalar change_saom_bs5_7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs5_8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 5, 8))
real scalar change_saom_bs5_8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs6_1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 6, 1))
real scalar change_saom_bs6_1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs6_2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 6, 2))
real scalar change_saom_bs6_2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs6_3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 6, 3))
real scalar change_saom_bs6_3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs6_4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 6, 4))
real scalar change_saom_bs6_4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs6_5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 6, 5))
real scalar change_saom_bs6_5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs6_6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 6, 6))
real scalar change_saom_bs6_6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs6_7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 6, 7))
real scalar change_saom_bs6_7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs6_8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 6, 8))
real scalar change_saom_bs6_8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs7_1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 7, 1))
real scalar change_saom_bs7_1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs7_2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 7, 2))
real scalar change_saom_bs7_2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs7_3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 7, 3))
real scalar change_saom_bs7_3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs7_4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 7, 4))
real scalar change_saom_bs7_4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs7_5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 7, 5))
real scalar change_saom_bs7_5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs7_6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 7, 6))
real scalar change_saom_bs7_6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs7_7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 7, 7))
real scalar change_saom_bs7_7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs7_8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 7, 8))
real scalar change_saom_bs7_8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs8_1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 8, 1))
real scalar change_saom_bs8_1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs8_2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 8, 2))
real scalar change_saom_bs8_2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs8_3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 8, 3))
real scalar change_saom_bs8_3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs8_4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 8, 4))
real scalar change_saom_bs8_4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs8_5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 8, 5))
real scalar change_saom_bs8_5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs8_6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 8, 6))
real scalar change_saom_bs8_6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs8_7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 8, 7))
real scalar change_saom_bs8_7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs8_8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 8, 8))
real scalar change_saom_bs8_8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs9_1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 9, 1))
real scalar change_saom_bs9_1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs9_2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 9, 2))
real scalar change_saom_bs9_2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs9_3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 9, 3))
real scalar change_saom_bs9_3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs9_4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 9, 4))
real scalar change_saom_bs9_4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs9_5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 9, 5))
real scalar change_saom_bs9_5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs9_6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 9, 6))
real scalar change_saom_bs9_6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs9_7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 9, 7))
real scalar change_saom_bs9_7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs9_8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 9, 8))
real scalar change_saom_bs9_8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs10_1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 10, 1))
real scalar change_saom_bs10_1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs10_2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 10, 2))
real scalar change_saom_bs10_2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs10_3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 10, 3))
real scalar change_saom_bs10_3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs10_4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 10, 4))
real scalar change_saom_bs10_4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs10_5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 10, 5))
real scalar change_saom_bs10_5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs10_6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 10, 6))
real scalar change_saom_bs10_6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs10_7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 10, 7))
real scalar change_saom_bs10_7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs10_8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 10, 8))
real scalar change_saom_bs10_8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs11_1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 11, 1))
real scalar change_saom_bs11_1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs11_2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 11, 2))
real scalar change_saom_bs11_2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs11_3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 11, 3))
real scalar change_saom_bs11_3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs11_4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 11, 4))
real scalar change_saom_bs11_4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs11_5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 11, 5))
real scalar change_saom_bs11_5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs11_6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 11, 6))
real scalar change_saom_bs11_6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs11_7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 11, 7))
real scalar change_saom_bs11_7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs11_8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 11, 8))
real scalar change_saom_bs11_8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs12_1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 12, 1))
real scalar change_saom_bs12_1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs12_2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 12, 2))
real scalar change_saom_bs12_2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs12_3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 12, 3))
real scalar change_saom_bs12_3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs12_4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 12, 4))
real scalar change_saom_bs12_4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs12_5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 12, 5))
real scalar change_saom_bs12_5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs12_6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 12, 6))
real scalar change_saom_bs12_6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs12_7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 12, 7))
real scalar change_saom_bs12_7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs12_8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 12, 8))
real scalar change_saom_bs12_8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs13_1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 13, 1))
real scalar change_saom_bs13_1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs13_2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 13, 2))
real scalar change_saom_bs13_2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs13_3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 13, 3))
real scalar change_saom_bs13_3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs13_4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 13, 4))
real scalar change_saom_bs13_4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs13_5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 13, 5))
real scalar change_saom_bs13_5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs13_6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 13, 6))
real scalar change_saom_bs13_6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs13_7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 13, 7))
real scalar change_saom_bs13_7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs13_8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 13, 8))
real scalar change_saom_bs13_8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs14_1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 14, 1))
real scalar change_saom_bs14_1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs14_2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 14, 2))
real scalar change_saom_bs14_2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs14_3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 14, 3))
real scalar change_saom_bs14_3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs14_4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 14, 4))
real scalar change_saom_bs14_4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs14_5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 14, 5))
real scalar change_saom_bs14_5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs14_6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 14, 6))
real scalar change_saom_bs14_6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs14_7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 14, 7))
real scalar change_saom_bs14_7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs14_8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 14, 8))
real scalar change_saom_bs14_8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs15_1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 15, 1))
real scalar change_saom_bs15_1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs15_2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 15, 2))
real scalar change_saom_bs15_2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs15_3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 15, 3))
real scalar change_saom_bs15_3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs15_4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 15, 4))
real scalar change_saom_bs15_4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs15_5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 15, 5))
real scalar change_saom_bs15_5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs15_6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 15, 6))
real scalar change_saom_bs15_6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs15_7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 15, 7))
real scalar change_saom_bs15_7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs15_8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 15, 8))
real scalar change_saom_bs15_8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs16_1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 16, 1))
real scalar change_saom_bs16_1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs16_2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 16, 2))
real scalar change_saom_bs16_2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs16_3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 16, 3))
real scalar change_saom_bs16_3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs16_4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 16, 4))
real scalar change_saom_bs16_4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs16_5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 16, 5))
real scalar change_saom_bs16_5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs16_6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 16, 6))
real scalar change_saom_bs16_6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs16_7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 16, 7))
real scalar change_saom_bs16_7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs16_8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 16, 8))
real scalar change_saom_bs16_8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs17_1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 17, 1))
real scalar change_saom_bs17_1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs17_2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 17, 2))
real scalar change_saom_bs17_2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs17_3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 17, 3))
real scalar change_saom_bs17_3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs17_4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 17, 4))
real scalar change_saom_bs17_4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs17_5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 17, 5))
real scalar change_saom_bs17_5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs17_6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 17, 6))
real scalar change_saom_bs17_6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs17_7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 17, 7))
real scalar change_saom_bs17_7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs17_8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 17, 8))
real scalar change_saom_bs17_8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs18_1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 18, 1))
real scalar change_saom_bs18_1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs18_2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 18, 2))
real scalar change_saom_bs18_2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs18_3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 18, 3))
real scalar change_saom_bs18_3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs18_4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 18, 4))
real scalar change_saom_bs18_4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs18_5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 18, 5))
real scalar change_saom_bs18_5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs18_6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 18, 6))
real scalar change_saom_bs18_6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs18_7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 18, 7))
real scalar change_saom_bs18_7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs18_8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 18, 8))
real scalar change_saom_bs18_8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs19_1(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 19, 1))
real scalar change_saom_bs19_1(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs19_2(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 19, 2))
real scalar change_saom_bs19_2(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs19_3(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 19, 3))
real scalar change_saom_bs19_3(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs19_4(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 19, 4))
real scalar change_saom_bs19_4(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs19_5(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 19, 5))
real scalar change_saom_bs19_5(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs19_6(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 19, 6))
real scalar change_saom_bs19_6(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs19_7(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 19, 7))
real scalar change_saom_bs19_7(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_bs19_8(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bs(Beh, G, 19, 8))
real scalar change_saom_bs19_8(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
string rowvector _sb_bsfamilies() {
	return(("avxinalt", "totxinalt", "avxrecalt", "totxrecalt", "avsamexinalt", "totsamexinalt", "avsamexrecalt", "totsamexrecalt", "avaltsamex", "totaltsamex", "avrecaltsamex", "totrecaltsamex", "avaltaltx", "avsimaltx", "totsimaltx", "minxalt", "maxxalt", "degabscontrx", "degposcontrx", "degnegcontrx", "avxaltdist2", "totxaltdist2", "avtxaltdist2", "totaxaltdist2", "avxinaltdist2", "totxinaltdist2", "avtxinaltdist2", "totaxinaltdist2", "avsimegox", "totsimegox", "avaltegox", "totaltegox"))
}
/* "bs12_3" -> (12, 3), else (-1, 0) */
real rowvector _sb_bsparse(string scalar nm) {
	real scalar u, f, sl
	if (substr(nm, 1, 2) != "bs") return((-1, 0))
	u = strpos(nm, "_")
	if (u == 0) return((-1, 0))
	f = strtoreal(substr(nm, 3, u - 3))
	sl = strtoreal(substr(nm, u + 1, .))
	if (f >= 0 & f < 32 & sl >= 1 & sl <= 8 & f == floor(f) & sl == floor(sl)) return((f, sl))
	return((-1, 0))
}

/* protocol 44: behavior effects of the network without a covariate (avinsim ... totinalt, see beh_bq_ego_stat() in native/saom_sim.c). NATIVE ONLY. */
real scalar _sb_bqego(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar f, real scalar i) {
	real colvector al
	real scalar m, j, st, nb, avg, pop, t, zi, ts
	zi = _sb_c(Beh, i)
	st = 0
	nb = 0
	if (f <= 7) {
		avg = (mod(f, 2) == 0)
		pop = (f == 2 | f == 3 | f == 6 | f == 7)
		al = _sb_bsalters(G, i, (f <= 3) ? 1 : 2)
		for (m=1; m<=rows(al); m++) {
			j = al[m]
			ts = 1 - abs(Beh.values[i] - Beh.values[j]) / Beh.range - Beh.simMean
			if (pop) ts = ts * cols(G.neighbors_in(j))
			st = st + ts
			nb = nb + 1
		}
		if (avg & nb > 0) st = st / nb
		return(st)
	}
	if (f <= 9) {
		al = _sb_bsalters(G, i, 0)
		if (rows(al) == 0) return(0)
		t = 0
		for (m=1; m<=rows(al); m++) t = t + cols(G.neighbors_in(al[m]))
		if (f == 8) t = t / rows(al)
		return(zi * t)
	}
	al = _sb_bsalters(G, i, 1)
	if (rows(al) == 0) return(0)
	for (m=1; m<=rows(al); m++) st = st + _sb_c(Beh, al[m])
	st = st * zi
	if (f == 10) st = st / rows(al)
	return(st)
}
real rowvector stat_saom_bq(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar f) {
	real scalar i, tot
	tot = 0
	for (i=1; i<=Beh.n; i++) tot = tot + _sb_bqego(Beh, G, f, i)
	return(tot)
}
real rowvector stat_saom_avinsim(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bq(Beh, G, 0))
real scalar change_saom_avinsim(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_totinsim(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bq(Beh, G, 1))
real scalar change_saom_totinsim(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_avinsimpopalt(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bq(Beh, G, 2))
real scalar change_saom_avinsimpopalt(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_totinsimpopalt(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bq(Beh, G, 3))
real scalar change_saom_totinsimpopalt(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_avsimrecip(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bq(Beh, G, 4))
real scalar change_saom_avsimrecip(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_totsimrecip(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bq(Beh, G, 5))
real scalar change_saom_totsimrecip(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_avsimrecpop(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bq(Beh, G, 6))
real scalar change_saom_avsimrecpop(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_totsimrecpop(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bq(Beh, G, 7))
real scalar change_saom_totsimrecpop(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_popalt(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bq(Beh, G, 8))
real scalar change_saom_popalt(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_totpopalt(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bq(Beh, G, 9))
real scalar change_saom_totpopalt(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_avinalt(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bq(Beh, G, 10))
real scalar change_saom_avinalt(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
real rowvector stat_saom_totinalt(class SaomBehavior scalar Beh, class SaomGraph scalar G) return(stat_saom_bq(Beh, G, 11))
real scalar change_saom_totinalt(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar i, real scalar diff) return(change_saom_bs(Beh, G, i, diff))
string rowvector _sb_bqtokens() return(("avinsim", "totinsim", "avinsimpopalt", "totinsimpopalt", "avsimrecip", "totsimrecip", "avsimrecpop", "totsimrecpop", "popalt", "totpopalt", "avinalt", "totinalt"))

/* protocol 47: the generic bridge for native-only BEHAVIOR terms: bn_<code>_<slot>. The observed statistic comes from the plugin (BEHSTAT); the term name is
   made known to the statistic function through the external string __sb_cur_name that SaomBehaviorModel::full_statistic() sets. */
real scalar SaomNativeBehStat(class SaomBehavior scalar Beh, class SaomGraph scalar G, real scalar code, real scalar sl, | real matrix Wd) {
	real matrix E
	real rowvector nb
	real scalar i, m, ne, n, junk
	string scalar origframe
	n = G.n
	E = J(0, 2, 0)
	for (i=1; i<=n; i++) {
		nb = G.neighbors_out(i)
		for (m=1; m<=cols(nb); m++) E = E \ (i, nb[m])
	}
	ne = rows(E)
	origframe = st_framecurrent()
	stata("capture frame drop __saom_behstat")
	stata("frame create __saom_behstat")
	st_framecurrent("__saom_behstat")
	st_addobs(max((ne, n, 1)))
	junk = st_addvar("double", ("ev1", "ev2", "bb", "cc"))
	if (args() >= 5) if (rows(Wd) == n) {
		for (i=1; i<=n; i++) junk = st_addvar("double", "dd" + strofreal(i))
	}
	if (ne > 0) st_store((1::ne), ("ev1", "ev2"), E)
	st_store((1::n), "bb", Beh.values)
	if (args() >= 5) if (rows(Wd) == n | rows(Wd) == 2*n) for (i=1; i<=n; i++) st_store((1::rows(Wd)), "dd" + strofreal(i), Wd[., i])
	for (i=1; i<=n; i++) st_store(i, "cc", (sl > 0 ? _sb_cv(i, sl) : 0))
	stata("capture program saomnativesim, plugin using(" + char(34) + SaomNativePluginPath() + char(34) + ")")
	stata("plugin call saomnativesim ev1 ev2 bb cc " + (args() >= 5 ? ((rows(Wd) == n | rows(Wd) == 2*n) ? invtokens("dd" :+ strofreal(1..n)) : "") : "") + ", " + char(34) + "BEHSTAT|" + strofreal(n) + " " + strofreal(ne) + " " + strofreal(code) + " " + strofreal(Beh.range, "%25.17g") + " " + strofreal(Beh.simMean, "%25.17g") + " " + strofreal(Beh.overallMean, "%25.17g") + " " + strofreal(args() >= 5 ? (rows(Wd) == n) : 0) + SaomBehVarTrailer() + char(34))
	st_framecurrent(origframe)
	stata("capture frame drop __saom_behstat")
	return(st_numscalar("__saom_behstat_val"))
}
real rowvector stat_saom_bn(class SaomBehavior scalar Beh, class SaomGraph scalar G) {
	external string scalar __sb_cur_name
	string scalar nm
	real scalar u
	nm = substr(__sb_cur_name, 4, .)
	u = strpos(nm, "_")
	real scalar code, d
	external real matrix __saom_behdy
	external real scalar __saom_behcov_pd
	code = strtoreal(substr(nm, 1, u - 1))
	if (code >= 840 & code < 1000) {
		d = mod(code - 840, 8)
		return(SaomNativeBehStat(Beh, G, code, 0, SaomBehDyBlock(d + 1, (findexternal("__saom_behcov_pd") == NULL ? 1 : __saom_behcov_pd), Beh.n)))
	}
	return(SaomNativeBehStat(Beh, G, code, strtoreal(substr(nm, u + 1, .))))
}

string rowvector _sb_bnqtokens() return(("avaltdist2", "totaltdist2", "avtaltdist2", "totaaltdist2", "avinaltdist2", "totinaltdist2", "avtinaltdist2", "totainaltdist2"))
real scalar _sb_bnqcode(string scalar nm) {
	real scalar k
	string rowvector tk
	tk = _sb_bnqtokens()
	for (k=1; k<=cols(tk); k++) if (tk[k] == nm) return(832 + k - 1)
	return(0)
}
/* protocol 48 / 57: dyadic covariates of the behavior effects (avAltW ... totSimW): __saom_behdy = n x (n * sum of the slots' period counts), the (centred) n x n
   matrices side by side, slot by slot; __saom_behdyper[slot] = 1 for a constant covariate, the number of periods for a changing one (tvbehw) */
void SaomBehDyInit() {
	external real matrix __saom_behdy
	external string rowvector __saom_behdynames
	external real rowvector __saom_behdyper
	__saom_behdy = J(0, 0, 0)
	__saom_behdynames = J(1, 0, "")
	__saom_behdyper = J(1, 0, 0)
}
void SaomBehDyAdd(string scalar name, string scalar matname, real scalar center) {
	external real matrix __saom_behdy
	external string rowvector __saom_behdynames
	external real rowvector __saom_behdyper
	real matrix W
	real scalar m
	W = SaomDyadPrep(st_matrix(matname), center, m)
	__saom_behdy = (cols(__saom_behdy) == 0 ? W : (__saom_behdy, W))
	__saom_behdynames = (__saom_behdynames, name)
	__saom_behdyper = (__saom_behdyper, 1)
}
/* a changing dyadic covariate: the matrices stem1 .. stemP, centred by the overall mean (RSiena varDyadCovar) */
void SaomBehDyAddTV(string scalar name, string scalar stem, real scalar P, real scalar center) {
	external real matrix __saom_behdy
	external string rowvector __saom_behdynames
	external real rowvector __saom_behdyper
	external real scalar __saom_behcov_pd
	real matrix W, X, ok
	real scalar m, pd, i, n
	if (__saom_behcov_pd >= .) __saom_behcov_pd = 1
	n = rows(st_matrix(stem + "1"))
	W = SaomDycTVPrep(stem, P, n, 0, m)
	if (center) {
		for (pd=1; pd<=P; pd++) {
			X = st_matrix(stem + strofreal(pd))
			ok = (X :< .)
			for (i=1; i<=n; i++) ok[i,i] = 0
			W[., ((pd-1)*n+1)..(pd*n)] = (editmissing(W[., ((pd-1)*n+1)..(pd*n)], 0) :- m) :* ok
		}
	}
	__saom_behdy = (cols(__saom_behdy) == 0 ? W : (__saom_behdy, W))
	__saom_behdynames = (__saom_behdynames, name)
	__saom_behdyper = (__saom_behdyper, P)
}
real scalar SaomBehDyNP() {
	external real rowvector __saom_behdyper
	if (findexternal("__saom_behdyper") == NULL) return(1)
	if (cols(__saom_behdyper) == 0) return(1)
	return(max(__saom_behdyper))
}
real scalar SaomBehDySlots() {
	external real rowvector __saom_behdyper
	if (findexternal("__saom_behdyper") == NULL) return(0)
	return(cols(__saom_behdyper))
}
/* the n x n matrix of slot d (1-based) in period pd */
real matrix SaomBehDyBlock(real scalar d, real scalar pd, real scalar n) {
	external real matrix __saom_behdy
	external real rowvector __saom_behdyper
	real scalar off, q
	off = (d > 1 ? sum(__saom_behdyper[1..(d-1)]) : 0)
	q = (__saom_behdyper[d] > 1 ? min((max((pd, 1)), __saom_behdyper[d])) : 1)
	return(__saom_behdy[., ((off + q - 1) * n + 1)..((off + q) * n)])
}
string scalar SaomBehDyTrailer(real scalar n) {
	external real matrix __saom_behdy
	if (findexternal("__saom_behdy") == NULL) return(" 0")
	if (cols(__saom_behdy) == 0 | rows(__saom_behdy) != n) return(" 0")
	return(" " + strofreal(SaomBehDySlots()) + " " + strofreal(SaomBehDyNP()))
}
/* the frame columns of the dyadic covariates: dy<k>_<q n + j> holds column j of covariate k in period q (read by the plugin after the last other column) */
string rowvector SaomBehDyNames(real scalar n) {
	external real matrix __saom_behdy
	string rowvector nm
	real scalar k, j, q
	nm = J(1, 0, "")
	if (findexternal("__saom_behdy") == NULL) return(nm)
	if (cols(__saom_behdy) == 0 | rows(__saom_behdy) != n) return(nm)
	for (k=1; k<=SaomBehDySlots(); k++) for (q=1; q<=SaomBehDyNP(); q++) for (j=1; j<=n; j++) nm = nm, ("dy" + strofreal(k) + "_" + strofreal((q-1)*n + j))
	return(nm)
}
void SaomBehDyStore(real scalar n) {
	external real matrix __saom_behdy
	real scalar k, q
	string rowvector nm
	if (findexternal("__saom_behdy") == NULL) return
	if (cols(__saom_behdy) == 0 | rows(__saom_behdy) != n) return
	nm = SaomBehDyNames(n)
	for (k=1; k<=SaomBehDySlots(); k++) for (q=1; q<=SaomBehDyNP(); q++) st_store((1::n), nm[(((k-1)*SaomBehDyNP() + q - 1) * n + 1)..(((k-1)*SaomBehDyNP() + q) * n)], SaomBehDyBlock(k, q, n))
}
/* netbeh(): (p1, scale) of a network effect with the dependent behavior as the covariate: the similarity effects carry the behavior's similarity mean and 1/range (RSiena) */
real rowvector SaomNbSim(string scalar eff, real scalar xparam, class SaomBehaviorModel scalar Mbeh, pointer(real colvector) rowvector Behwaves, real scalar rng) {
	if (findexternal("__nwsaom_tm_isactor") != NULL) {
		if (!anyof(("altindist2", "totindist2", "simegoindist2", "sameegoindist2", "samexcycle4", "egosqx", "behegox", "crossxoutact", "avgroupegox", "totgroupegox"), eff)) {
			errprintf("nwsaom: netbeh(" + eff + ") is not available for a two-mode network (available: egosqx altindist2 totindist2 simegoindist2 sameegoindist2 samexcycle4 crossxoutact avgroupegox totgroupegox; behegox).\n")
			exit(198)
		}
	}
	if (eff == "totgroupegox") return((0, 1))		// RSiena: the contribution is the group mean times the number of actors (the parameter is not a count of events)
	if (!anyof(("simdist2", "simegodist2", "simegoindist2", "simrecipx", "simxtranstrip"), eff)) return((xparam, 1))
	if (rng <= 0) {
		errprintf("nwsaom: netbeh(" + eff + "): the behavior variable does not vary.\n")
		exit(198)
	}
	Mbeh.setsimmean(saom_similarity_mean(Behwaves, rng))
	return((Mbeh.simMean, 1 / rng))
}
/* protocol 60: the pooled (population) variance of the first dependent behavior over the waves 1 .. W-1 (RSiena BehaviorLongitudinalData::variance()), appended to the batch / BEHSTAT strings */
string scalar SaomBehVarTrailer() {
	external pointer(real colvector) rowvector __nwsaom_last_Behwaves
	real colvector all
	real scalar w
	if (findexternal("__nwsaom_last_Behwaves") == NULL) return(" 0")
	if (cols(__nwsaom_last_Behwaves) < 2) return(" 0")
	all = *__nwsaom_last_Behwaves[1]
	for (w=2; w<=cols(__nwsaom_last_Behwaves)-1; w++) all = all \ *__nwsaom_last_Behwaves[w]
	return(" " + strofreal(mean(all :^ 2) - mean(all)^2, "%25.17g"))
}
string rowvector _sb_brfamilies() return(("avaltw", "totaltw", "avinaltw", "totinaltw", "avwalt", "totwalt", "avwinalt", "totwinalt", "avsimw", "totsimw"))
/* protocol 51: behavior shape effects. Tokens "sh<f>_<par>" (f 0..7) -> bn_<2000 + 100 f + par>_0 */
/* protocol 55: more behavior-network effects. Tokens "bu<f>_<par>" (f 0..13) -> bn_<2800 + 100 f + par>_0 */
string rowvector _sb_bufamilies() return(("indegAvGroup", "indegTotGroup", "avAlt_cc", "totAlt_cc", "avInAltDist2_nc", "totInAltDist2_nc", "avTInAltDist2_nc", "totAInAltDist2_nc", "avInSimDist2", "totInSimDist2", "totGwdspFFAlt", "totGwdspFBAlt", "totGwdspFFAlt_nc", "totGwdspFBAlt_nc", "varAlt", "avSimVarAlt", "behDenseTriads", "simDenseTriads"))
real rowvector _sb_buparse(string scalar nm) {
	real scalar u, f, d
	if (substr(nm, 1, 2) != "bu") return((-1, 0))
	u = strpos(nm, "_")
	if (u == 0) return((-1, 0))
	f = strtoreal(substr(nm, 3, u - 3))
	d = strtoreal(substr(nm, u + 1, .))
	if (f >= 0 & f < 18 & d >= 0 & d < 100 & f == floor(f) & d == floor(d)) return((f, d))
	return((-1, 0))
}
string scalar _sb_buname(string scalar nm) {
	real rowvector q
	q = _sb_buparse(nm)
	if (q[1] < 0) return(nm)
	if (q[1] == 0 | q[1] == 1 | (q[1] >= 10 & q[1] < 14) | q[1] >= 16) return(_sb_bufamilies()[q[1] + 1] + "(" + strofreal(q[2]) + ")")
	return(_sb_bufamilies()[q[1] + 1])
}
string rowvector _sb_shfamilies() return(("quad_cc", "quad_nc", "constant", "threshold", "simAllNear", "simAllFar", "avGroup", "totGroup"))
real rowvector _sb_shparse(string scalar nm) {
	real scalar u, f, d
	if (substr(nm, 1, 2) != "sh") return((-1, 0))
	u = strpos(nm, "_")
	if (u == 0) return((-1, 0))
	f = strtoreal(substr(nm, 3, u - 3))
	d = strtoreal(substr(nm, u + 1, .))
	if (f >= 0 & f < 8 & d >= 0 & d < 100 & f == floor(f) & d == floor(d)) return((f, d))
	return((-1, 0))
}
string scalar _sb_shname(string scalar nm) {
	real rowvector q
	q = _sb_shparse(nm)
	if (q[1] < 0) return(nm)
	if (q[1] <= 2) return(_sb_shfamilies()[q[1] + 1])
	return(_sb_shfamilies()[q[1] + 1] + "(" + strofreal(q[2]) + ")")
}
/* "br8_2" -> (8, 2), else (-1, 0) */
real rowvector _sb_brparse(string scalar nm) {
	real scalar u, f, d
	if (substr(nm, 1, 2) != "br") return((-1, 0))
	u = strpos(nm, "_")
	if (u == 0) return((-1, 0))
	f = strtoreal(substr(nm, 3, u - 3))
	d = strtoreal(substr(nm, u + 1, .))
	if (f >= 0 & f < 20 & d >= 1 & d <= 8 & f == floor(f) & d == floor(d)) return((f, d))
	return((-1, 0))
}

/* the new behavior effects by token: names understood by SaomMBAddTerms() / nwsaom's beheff() */
string scalar _sb_label(string scalar base) {
	external string rowvector __saom_behcovnames
	external string rowvector __saom_behdynames
	real scalar j
	if (_sb_buparse(base)[1] >= 0) return(_sb_buname(base))
	if (_sb_shparse(base)[1] >= 0) return(_sb_shname(base))
	if (_sb_brparse(base)[1] >= 0) {
		return(_sb_brfamilies()[mod(_sb_brparse(base)[1], 10) + 1] + (_sb_brparse(base)[1] < 10 & anyof((0, 2, 8), _sb_brparse(base)[1]) ? " (parameter 1)" : "") + (cols(__saom_behdynames) >= _sb_brparse(base)[2] ? " " + __saom_behdynames[_sb_brparse(base)[2]] : ""))
	}
	if (_sb_bsparse(base)[1] >= 0) {
		j = _sb_bsparse(base)[2]
		return(_sb_bsfamilies()[_sb_bsparse(base)[1] + 1] + (findexternal("__saom_behcovnames") != NULL ? " " + __saom_behcovnames[j] : ""))
	}
	if (_sb_xaltparse(base)[1] >= 0) {
		j = _sb_xaltparse(base)[2]
		return((("avXAlt", "avSameXAlt", "totXAlt", "totSameXAlt"))[_sb_xaltparse(base)[1] + 1] + (findexternal("__saom_behcovnames") != NULL ? " " + __saom_behcovnames[j] : ""))
	}
	if (substr(base, 1, 6) == "effcov") {
		j = strtoreal(substr(base, 7, .))
		if (findexternal("__saom_behcovnames") != NULL) if (j >= 1 & j <= cols(__saom_behcovnames)) return("effFrom " + __saom_behcovnames[j])
		return("effFrom covariate " + strofreal(j))
	}
	if (base == "avinsim") return("average in-similarity")
	if (base == "totinsim") return("total in-similarity")
	if (base == "avinsimpopalt") return("ave. in-sim. x popularity alter")
	if (base == "totinsimpopalt") return("tot. in-sim. x popularity alter")
	if (base == "avsimrecip") return("average similarity x reciprocity")
	if (base == "totsimrecip") return("total similarity x reciprocity")
	if (base == "avsimrecpop") return("ave. sim. x reciprocity x popularity alter")
	if (base == "totsimrecpop") return("tot. sim. x reciprocity x popularity alter")
	if (base == "popalt") return("average popularity alter")
	if (base == "totpopalt") return("total popularity alter")
	if (base == "avinalt") return("average in-alter")
	if (base == "totinalt") return("total in-alter")
	if (base == "avaltdist2") return("average alter at distance 2")
	if (base == "totaltdist2") return("total alter at distance 2")
	if (base == "avtaltdist2") return("average alter at distance 2 (ego average)")
	if (base == "totaaltdist2") return("total alter at distance 2 (alter average)")
	if (base == "avinaltdist2") return("average in-alter at distance 2")
	if (base == "totinaltdist2") return("total in-alter at distance 2")
	if (base == "avtinaltdist2") return("average in-alter at distance 2 (ego average)")
	if (base == "totainaltdist2") return("total in-alter at distance 2 (alter average)")
	if (base == "indeg") return("indegree")
	if (base == "outdeg") return("outdegree")
	if (base == "recipdeg") return("reciprocated degree")
	if (base == "isolate") return("in-isolate")
	if (base == "outisolate") return("out-isolate")
	if (base == "totalt") return("total alter")
	if (base == "avaltpop") return("ave. alter x pop. alter")
	if (base == "totaltpop") return("total alter x pop. alter")
	if (base == "maxalt") return("max. alter")
	if (base == "minalt") return("min. alter")
	if (base == "avrecalt") return("average rec. alters")
	if (base == "totrecalt") return("total rec. alters")
	if (base == "totsim") return("total similarity")
	if (base == "avatthigher") return("average attraction higher")
	if (base == "avattlower") return("average attraction lower")
	if (base == "totatthigher") return("total attraction higher")
	if (base == "totattlower") return("total attraction lower")
	if (base == "avsimpopalt") return("ave. sim. x popularity alter")
	if (base == "totsimpopalt") return("tot. sim. x popularity alter")
	if (base == "avsimpopego") return("ave. sim. x popularity ego")
	return(base)
}
string rowvector _sb_newtokens() {
	return(("indeg","outdeg","recipdeg","isolate","outisolate","totalt","avaltpop","totaltpop","maxalt","minalt","avrecalt","totrecalt","totsim","avatthigher","avattlower","totatthigher","totattlower","avsimpopalt","totsimpopalt","avsimpopego"))
}
real scalar _sb_newcode(string scalar nm) {
	real scalar k
	string rowvector tk
	tk = _sb_newtokens()
	for (k=1; k<=cols(tk); k++) if (tk[k] == nm) return(104 + k)
	tk = _sb_bqtokens()
	for (k=1; k<=cols(tk); k++) if (tk[k] == nm) return(820 + k - 1)
	return(0)
}

/* adds the terms named in `effects' (space-separated: linear quadratic avalt avsim, each also with the suffix endow /
   creation as linearendow, ...; an endow/creation pair is added as the two gated terms) to a behavior model; the
   coefficient names get the prefix `pre' (e.g. "beh_alc_"). Returns the effect list as it was added ("linearendow
   linearcreation quadratic ..."). */
string scalar SaomMBAddTerms(class SaomBehaviorModel scalar Mbeh, string scalar effects, string scalar pre) {
	string rowvector tk
	string scalar nm, out
	real scalar i

	tk = tokens(effects)
	out = ""
	for (i=1; i<=cols(tk); i++) {
		nm = tk[i]
		if (strpos(nm, "#")) {
			// RSiena's interaction of two or three behavior effects (linear, quadratic, avalt, avsim)
			string rowvector pp
			real scalar q, kb, icode
			real rowvector ik
			string scalar ilab
			pp = tokens(subinstr(nm, "#", " "))
			if (cols(pp) < 2 | cols(pp) > 3) {
				errprintf("nwsaom: an interaction of behavior effects joins two or three of linear quadratic avalt avsim with # (%s).\n", nm)
				exit(198)
			}
			ik = J(1, cols(pp), 0)
			ilab = ""
			for (q=1; q<=cols(pp); q++) {
				kb = (pp[q] == "linear") + 2 * (pp[q] == "quadratic") + 3 * (pp[q] == "avalt") + 4 * (pp[q] == "avsim")
				if (kb == 0) {
					errprintf("nwsaom: an interaction of behavior effects joins linear, quadratic, avalt or avsim (%s).\n", pp[q])
					exit(198)
				}
				ik[q] = kb
				ilab = ilab + (q > 1 ? "_x_" : "") + pp[q]
			}
			icode = (cols(ik) == 2 ? 5000000 + 100 * ik[1] + ik[2] : 6000000 + 10000 * ik[1] + 100 * ik[2] + ik[3])
			Mbeh.addterm("bn_" + strofreal(icode) + "_0", &stat_saom_bn(), &change_saom_bs0_1(), pre + ilab)
		}
		else if (nm == "linear") Mbeh.addterm("linear", &stat_saom_linear(), &change_saom_linear(), pre + "linear")
		else if (nm == "quadratic") Mbeh.addterm("quadratic", &stat_saom_quadratic(), &change_saom_quadratic(), pre + "quadratic")
		else if (nm == "avalt") Mbeh.addterm("avalt", &stat_saom_avalt(), &change_saom_avalt(), pre + "avalt")
		else if (nm == "avsim") Mbeh.addterm("avsim", &stat_saom_avsim(), &change_saom_avsim(), pre + "avsim")
		else if (nm == "linearendow") {
			Mbeh.addterm("linear_endow", &stat_saom_linear(), &change_saom_linear(), pre + "linear_endow", 1)
			Mbeh.addterm("linear_creation", &stat_saom_linear(), &change_saom_linear(), pre + "linear_creation", 2)
		}
		else if (nm == "quadraticendow") {
			Mbeh.addterm("quadratic_endow", &stat_saom_quadratic(), &change_saom_quadratic(), pre + "quadratic_endow", 1)
			Mbeh.addterm("quadratic_creation", &stat_saom_quadratic(), &change_saom_quadratic(), pre + "quadratic_creation", 2)
		}
		else if (nm == "avaltendow") {
			Mbeh.addterm("avalt_endow", &stat_saom_avalt(), &change_saom_avalt(), pre + "avalt_endow", 1)
			Mbeh.addterm("avalt_creation", &stat_saom_avalt(), &change_saom_avalt(), pre + "avalt_creation", 2)
		}
		else if (nm == "avsimendow") {
			Mbeh.addterm("avsim_endow", &stat_saom_avsim(), &change_saom_avsim(), pre + "avsim_endow", 1)
			Mbeh.addterm("avsim_creation", &stat_saom_avsim(), &change_saom_avsim(), pre + "avsim_creation", 2)
		}
		else if (nm == "indeg") Mbeh.addterm("indeg", &stat_saom_indeg(), &change_saom_indeg(), pre + "indeg")
		else if (nm == "outdeg") Mbeh.addterm("outdeg", &stat_saom_outdeg(), &change_saom_outdeg(), pre + "outdeg")
		else if (nm == "recipdeg") Mbeh.addterm("recipdeg", &stat_saom_recipdeg(), &change_saom_recipdeg(), pre + "recipdeg")
		else if (nm == "isolate") Mbeh.addterm("isolate", &stat_saom_isolate(), &change_saom_isolate(), pre + "isolate")
		else if (nm == "outisolate") Mbeh.addterm("outisolate", &stat_saom_outisolate(), &change_saom_outisolate(), pre + "outisolate")
		else if (nm == "totalt") Mbeh.addterm("totalt", &stat_saom_totalt(), &change_saom_totalt(), pre + "totalt")
		else if (nm == "avaltpop") Mbeh.addterm("avaltpop", &stat_saom_avaltpop(), &change_saom_avaltpop(), pre + "avaltpop")
		else if (nm == "totaltpop") Mbeh.addterm("totaltpop", &stat_saom_totaltpop(), &change_saom_totaltpop(), pre + "totaltpop")
		else if (nm == "maxalt") Mbeh.addterm("maxalt", &stat_saom_maxalt(), &change_saom_maxalt(), pre + "maxalt")
		else if (nm == "minalt") Mbeh.addterm("minalt", &stat_saom_minalt(), &change_saom_minalt(), pre + "minalt")
		else if (nm == "avrecalt") Mbeh.addterm("avrecalt", &stat_saom_avrecalt(), &change_saom_avrecalt(), pre + "avrecalt")
		else if (nm == "totrecalt") Mbeh.addterm("totrecalt", &stat_saom_totrecalt(), &change_saom_totrecalt(), pre + "totrecalt")
		else if (nm == "totsim") Mbeh.addterm("totsim", &stat_saom_totsim(), &change_saom_totsim(), pre + "totsim")
		else if (nm == "avatthigher") Mbeh.addterm("avatthigher", &stat_saom_avatthigher(), &change_saom_avatthigher(), pre + "avatthigher")
		else if (nm == "avattlower") Mbeh.addterm("avattlower", &stat_saom_avattlower(), &change_saom_avattlower(), pre + "avattlower")
		else if (nm == "totatthigher") Mbeh.addterm("totatthigher", &stat_saom_totatthigher(), &change_saom_totatthigher(), pre + "totatthigher")
		else if (nm == "totattlower") Mbeh.addterm("totattlower", &stat_saom_totattlower(), &change_saom_totattlower(), pre + "totattlower")
		else if (nm == "avsimpopalt") Mbeh.addterm("avsimpopalt", &stat_saom_avsimpopalt(), &change_saom_avsimpopalt(), pre + "avsimpopalt")
		else if (nm == "totsimpopalt") Mbeh.addterm("totsimpopalt", &stat_saom_totsimpopalt(), &change_saom_totsimpopalt(), pre + "totsimpopalt")
		else if (nm == "avsimpopego") Mbeh.addterm("avsimpopego", &stat_saom_avsimpopego(), &change_saom_avsimpopego(), pre + "avsimpopego")
		else if (nm == "effcov1") Mbeh.addterm("effcov1", &stat_saom_effcov1(), &change_saom_effcov1(), pre + "effcov1")
		else if (nm == "effcov2") Mbeh.addterm("effcov2", &stat_saom_effcov2(), &change_saom_effcov2(), pre + "effcov2")
		else if (nm == "effcov3") Mbeh.addterm("effcov3", &stat_saom_effcov3(), &change_saom_effcov3(), pre + "effcov3")
		else if (nm == "effcov4") Mbeh.addterm("effcov4", &stat_saom_effcov4(), &change_saom_effcov4(), pre + "effcov4")
		else if (nm == "effcov5") Mbeh.addterm("effcov5", &stat_saom_effcov5(), &change_saom_effcov5(), pre + "effcov5")
		else if (nm == "effcov6") Mbeh.addterm("effcov6", &stat_saom_effcov6(), &change_saom_effcov6(), pre + "effcov6")
		else if (nm == "effcov7") Mbeh.addterm("effcov7", &stat_saom_effcov7(), &change_saom_effcov7(), pre + "effcov7")
		else if (nm == "effcov8") Mbeh.addterm("effcov8", &stat_saom_effcov8(), &change_saom_effcov8(), pre + "effcov8")
		else if (nm == "avxalt1") Mbeh.addterm("avxalt1", &stat_saom_avxalt1(), &change_saom_avxalt1(), pre + "avxalt1")
		else if (nm == "avxalt2") Mbeh.addterm("avxalt2", &stat_saom_avxalt2(), &change_saom_avxalt2(), pre + "avxalt2")
		else if (nm == "avxalt3") Mbeh.addterm("avxalt3", &stat_saom_avxalt3(), &change_saom_avxalt3(), pre + "avxalt3")
		else if (nm == "avxalt4") Mbeh.addterm("avxalt4", &stat_saom_avxalt4(), &change_saom_avxalt4(), pre + "avxalt4")
		else if (nm == "avxalt5") Mbeh.addterm("avxalt5", &stat_saom_avxalt5(), &change_saom_avxalt5(), pre + "avxalt5")
		else if (nm == "avxalt6") Mbeh.addterm("avxalt6", &stat_saom_avxalt6(), &change_saom_avxalt6(), pre + "avxalt6")
		else if (nm == "avxalt7") Mbeh.addterm("avxalt7", &stat_saom_avxalt7(), &change_saom_avxalt7(), pre + "avxalt7")
		else if (nm == "avxalt8") Mbeh.addterm("avxalt8", &stat_saom_avxalt8(), &change_saom_avxalt8(), pre + "avxalt8")
		else if (nm == "avsamexalt1") Mbeh.addterm("avsamexalt1", &stat_saom_avsamexalt1(), &change_saom_avsamexalt1(), pre + "avsamexalt1")
		else if (nm == "avsamexalt2") Mbeh.addterm("avsamexalt2", &stat_saom_avsamexalt2(), &change_saom_avsamexalt2(), pre + "avsamexalt2")
		else if (nm == "avsamexalt3") Mbeh.addterm("avsamexalt3", &stat_saom_avsamexalt3(), &change_saom_avsamexalt3(), pre + "avsamexalt3")
		else if (nm == "avsamexalt4") Mbeh.addterm("avsamexalt4", &stat_saom_avsamexalt4(), &change_saom_avsamexalt4(), pre + "avsamexalt4")
		else if (nm == "avsamexalt5") Mbeh.addterm("avsamexalt5", &stat_saom_avsamexalt5(), &change_saom_avsamexalt5(), pre + "avsamexalt5")
		else if (nm == "avsamexalt6") Mbeh.addterm("avsamexalt6", &stat_saom_avsamexalt6(), &change_saom_avsamexalt6(), pre + "avsamexalt6")
		else if (nm == "avsamexalt7") Mbeh.addterm("avsamexalt7", &stat_saom_avsamexalt7(), &change_saom_avsamexalt7(), pre + "avsamexalt7")
		else if (nm == "avsamexalt8") Mbeh.addterm("avsamexalt8", &stat_saom_avsamexalt8(), &change_saom_avsamexalt8(), pre + "avsamexalt8")
		else if (nm == "totxalt1") Mbeh.addterm("totxalt1", &stat_saom_totxalt1(), &change_saom_totxalt1(), pre + "totxalt1")
		else if (nm == "totxalt2") Mbeh.addterm("totxalt2", &stat_saom_totxalt2(), &change_saom_totxalt2(), pre + "totxalt2")
		else if (nm == "totxalt3") Mbeh.addterm("totxalt3", &stat_saom_totxalt3(), &change_saom_totxalt3(), pre + "totxalt3")
		else if (nm == "totxalt4") Mbeh.addterm("totxalt4", &stat_saom_totxalt4(), &change_saom_totxalt4(), pre + "totxalt4")
		else if (nm == "totxalt5") Mbeh.addterm("totxalt5", &stat_saom_totxalt5(), &change_saom_totxalt5(), pre + "totxalt5")
		else if (nm == "totxalt6") Mbeh.addterm("totxalt6", &stat_saom_totxalt6(), &change_saom_totxalt6(), pre + "totxalt6")
		else if (nm == "totxalt7") Mbeh.addterm("totxalt7", &stat_saom_totxalt7(), &change_saom_totxalt7(), pre + "totxalt7")
		else if (nm == "totxalt8") Mbeh.addterm("totxalt8", &stat_saom_totxalt8(), &change_saom_totxalt8(), pre + "totxalt8")
		else if (nm == "totsamexalt1") Mbeh.addterm("totsamexalt1", &stat_saom_totsamexalt1(), &change_saom_totsamexalt1(), pre + "totsamexalt1")
		else if (nm == "totsamexalt2") Mbeh.addterm("totsamexalt2", &stat_saom_totsamexalt2(), &change_saom_totsamexalt2(), pre + "totsamexalt2")
		else if (nm == "totsamexalt3") Mbeh.addterm("totsamexalt3", &stat_saom_totsamexalt3(), &change_saom_totsamexalt3(), pre + "totsamexalt3")
		else if (nm == "totsamexalt4") Mbeh.addterm("totsamexalt4", &stat_saom_totsamexalt4(), &change_saom_totsamexalt4(), pre + "totsamexalt4")
		else if (nm == "totsamexalt5") Mbeh.addterm("totsamexalt5", &stat_saom_totsamexalt5(), &change_saom_totsamexalt5(), pre + "totsamexalt5")
		else if (nm == "totsamexalt6") Mbeh.addterm("totsamexalt6", &stat_saom_totsamexalt6(), &change_saom_totsamexalt6(), pre + "totsamexalt6")
		else if (nm == "totsamexalt7") Mbeh.addterm("totsamexalt7", &stat_saom_totsamexalt7(), &change_saom_totsamexalt7(), pre + "totsamexalt7")
		else if (nm == "totsamexalt8") Mbeh.addterm("totsamexalt8", &stat_saom_totsamexalt8(), &change_saom_totsamexalt8(), pre + "totsamexalt8")
		else if (_sb_buparse(nm)[1] >= 0) Mbeh.addterm("bn_" + strofreal(2800 + 100 * _sb_buparse(nm)[1] + _sb_buparse(nm)[2]) + "_0", &stat_saom_bn(), &change_saom_bs0_1(), pre + nm)
		else if (_sb_shparse(nm)[1] >= 0) Mbeh.addterm("bn_" + strofreal(2000 + 100 * _sb_shparse(nm)[1] + _sb_shparse(nm)[2]) + "_0", &stat_saom_bn(), &change_saom_bs0_1(), pre + nm)
		else if (_sb_brparse(nm)[1] >= 0) Mbeh.addterm("bn_" + strofreal(840 + 80 * (_sb_brparse(nm)[1] >= 10) + 8 * mod(_sb_brparse(nm)[1], 10) + _sb_brparse(nm)[2] - 1) + "_0", &stat_saom_bn(), &change_saom_bs0_1(), pre + nm)
		else if (_sb_bnqcode(nm) > 0) Mbeh.addterm("bn_" + strofreal(_sb_bnqcode(nm)) + "_0", &stat_saom_bn(), &change_saom_bs0_1(), pre + nm)
		else if (_sb_bsparse(nm)[1] >= 20) Mbeh.addterm("bn_" + strofreal(300 + 16 * _sb_bsparse(nm)[1] + _sb_bsparse(nm)[2] - 1) + "_" + strofreal(_sb_bsparse(nm)[2]), &stat_saom_bn(), &change_saom_bs0_1(), pre + nm)
		else if (nm == "bs0_1") Mbeh.addterm("bs0_1", &stat_saom_bs0_1(), &change_saom_bs0_1(), pre + "bs0_1")
		else if (nm == "bs0_2") Mbeh.addterm("bs0_2", &stat_saom_bs0_2(), &change_saom_bs0_2(), pre + "bs0_2")
		else if (nm == "bs0_3") Mbeh.addterm("bs0_3", &stat_saom_bs0_3(), &change_saom_bs0_3(), pre + "bs0_3")
		else if (nm == "bs0_4") Mbeh.addterm("bs0_4", &stat_saom_bs0_4(), &change_saom_bs0_4(), pre + "bs0_4")
		else if (nm == "bs0_5") Mbeh.addterm("bs0_5", &stat_saom_bs0_5(), &change_saom_bs0_5(), pre + "bs0_5")
		else if (nm == "bs0_6") Mbeh.addterm("bs0_6", &stat_saom_bs0_6(), &change_saom_bs0_6(), pre + "bs0_6")
		else if (nm == "bs0_7") Mbeh.addterm("bs0_7", &stat_saom_bs0_7(), &change_saom_bs0_7(), pre + "bs0_7")
		else if (nm == "bs0_8") Mbeh.addterm("bs0_8", &stat_saom_bs0_8(), &change_saom_bs0_8(), pre + "bs0_8")
		else if (nm == "bs1_1") Mbeh.addterm("bs1_1", &stat_saom_bs1_1(), &change_saom_bs1_1(), pre + "bs1_1")
		else if (nm == "bs1_2") Mbeh.addterm("bs1_2", &stat_saom_bs1_2(), &change_saom_bs1_2(), pre + "bs1_2")
		else if (nm == "bs1_3") Mbeh.addterm("bs1_3", &stat_saom_bs1_3(), &change_saom_bs1_3(), pre + "bs1_3")
		else if (nm == "bs1_4") Mbeh.addterm("bs1_4", &stat_saom_bs1_4(), &change_saom_bs1_4(), pre + "bs1_4")
		else if (nm == "bs1_5") Mbeh.addterm("bs1_5", &stat_saom_bs1_5(), &change_saom_bs1_5(), pre + "bs1_5")
		else if (nm == "bs1_6") Mbeh.addterm("bs1_6", &stat_saom_bs1_6(), &change_saom_bs1_6(), pre + "bs1_6")
		else if (nm == "bs1_7") Mbeh.addterm("bs1_7", &stat_saom_bs1_7(), &change_saom_bs1_7(), pre + "bs1_7")
		else if (nm == "bs1_8") Mbeh.addterm("bs1_8", &stat_saom_bs1_8(), &change_saom_bs1_8(), pre + "bs1_8")
		else if (nm == "bs2_1") Mbeh.addterm("bs2_1", &stat_saom_bs2_1(), &change_saom_bs2_1(), pre + "bs2_1")
		else if (nm == "bs2_2") Mbeh.addterm("bs2_2", &stat_saom_bs2_2(), &change_saom_bs2_2(), pre + "bs2_2")
		else if (nm == "bs2_3") Mbeh.addterm("bs2_3", &stat_saom_bs2_3(), &change_saom_bs2_3(), pre + "bs2_3")
		else if (nm == "bs2_4") Mbeh.addterm("bs2_4", &stat_saom_bs2_4(), &change_saom_bs2_4(), pre + "bs2_4")
		else if (nm == "bs2_5") Mbeh.addterm("bs2_5", &stat_saom_bs2_5(), &change_saom_bs2_5(), pre + "bs2_5")
		else if (nm == "bs2_6") Mbeh.addterm("bs2_6", &stat_saom_bs2_6(), &change_saom_bs2_6(), pre + "bs2_6")
		else if (nm == "bs2_7") Mbeh.addterm("bs2_7", &stat_saom_bs2_7(), &change_saom_bs2_7(), pre + "bs2_7")
		else if (nm == "bs2_8") Mbeh.addterm("bs2_8", &stat_saom_bs2_8(), &change_saom_bs2_8(), pre + "bs2_8")
		else if (nm == "bs3_1") Mbeh.addterm("bs3_1", &stat_saom_bs3_1(), &change_saom_bs3_1(), pre + "bs3_1")
		else if (nm == "bs3_2") Mbeh.addterm("bs3_2", &stat_saom_bs3_2(), &change_saom_bs3_2(), pre + "bs3_2")
		else if (nm == "bs3_3") Mbeh.addterm("bs3_3", &stat_saom_bs3_3(), &change_saom_bs3_3(), pre + "bs3_3")
		else if (nm == "bs3_4") Mbeh.addterm("bs3_4", &stat_saom_bs3_4(), &change_saom_bs3_4(), pre + "bs3_4")
		else if (nm == "bs3_5") Mbeh.addterm("bs3_5", &stat_saom_bs3_5(), &change_saom_bs3_5(), pre + "bs3_5")
		else if (nm == "bs3_6") Mbeh.addterm("bs3_6", &stat_saom_bs3_6(), &change_saom_bs3_6(), pre + "bs3_6")
		else if (nm == "bs3_7") Mbeh.addterm("bs3_7", &stat_saom_bs3_7(), &change_saom_bs3_7(), pre + "bs3_7")
		else if (nm == "bs3_8") Mbeh.addterm("bs3_8", &stat_saom_bs3_8(), &change_saom_bs3_8(), pre + "bs3_8")
		else if (nm == "bs4_1") Mbeh.addterm("bs4_1", &stat_saom_bs4_1(), &change_saom_bs4_1(), pre + "bs4_1")
		else if (nm == "bs4_2") Mbeh.addterm("bs4_2", &stat_saom_bs4_2(), &change_saom_bs4_2(), pre + "bs4_2")
		else if (nm == "bs4_3") Mbeh.addterm("bs4_3", &stat_saom_bs4_3(), &change_saom_bs4_3(), pre + "bs4_3")
		else if (nm == "bs4_4") Mbeh.addterm("bs4_4", &stat_saom_bs4_4(), &change_saom_bs4_4(), pre + "bs4_4")
		else if (nm == "bs4_5") Mbeh.addterm("bs4_5", &stat_saom_bs4_5(), &change_saom_bs4_5(), pre + "bs4_5")
		else if (nm == "bs4_6") Mbeh.addterm("bs4_6", &stat_saom_bs4_6(), &change_saom_bs4_6(), pre + "bs4_6")
		else if (nm == "bs4_7") Mbeh.addterm("bs4_7", &stat_saom_bs4_7(), &change_saom_bs4_7(), pre + "bs4_7")
		else if (nm == "bs4_8") Mbeh.addterm("bs4_8", &stat_saom_bs4_8(), &change_saom_bs4_8(), pre + "bs4_8")
		else if (nm == "bs5_1") Mbeh.addterm("bs5_1", &stat_saom_bs5_1(), &change_saom_bs5_1(), pre + "bs5_1")
		else if (nm == "bs5_2") Mbeh.addterm("bs5_2", &stat_saom_bs5_2(), &change_saom_bs5_2(), pre + "bs5_2")
		else if (nm == "bs5_3") Mbeh.addterm("bs5_3", &stat_saom_bs5_3(), &change_saom_bs5_3(), pre + "bs5_3")
		else if (nm == "bs5_4") Mbeh.addterm("bs5_4", &stat_saom_bs5_4(), &change_saom_bs5_4(), pre + "bs5_4")
		else if (nm == "bs5_5") Mbeh.addterm("bs5_5", &stat_saom_bs5_5(), &change_saom_bs5_5(), pre + "bs5_5")
		else if (nm == "bs5_6") Mbeh.addterm("bs5_6", &stat_saom_bs5_6(), &change_saom_bs5_6(), pre + "bs5_6")
		else if (nm == "bs5_7") Mbeh.addterm("bs5_7", &stat_saom_bs5_7(), &change_saom_bs5_7(), pre + "bs5_7")
		else if (nm == "bs5_8") Mbeh.addterm("bs5_8", &stat_saom_bs5_8(), &change_saom_bs5_8(), pre + "bs5_8")
		else if (nm == "bs6_1") Mbeh.addterm("bs6_1", &stat_saom_bs6_1(), &change_saom_bs6_1(), pre + "bs6_1")
		else if (nm == "bs6_2") Mbeh.addterm("bs6_2", &stat_saom_bs6_2(), &change_saom_bs6_2(), pre + "bs6_2")
		else if (nm == "bs6_3") Mbeh.addterm("bs6_3", &stat_saom_bs6_3(), &change_saom_bs6_3(), pre + "bs6_3")
		else if (nm == "bs6_4") Mbeh.addterm("bs6_4", &stat_saom_bs6_4(), &change_saom_bs6_4(), pre + "bs6_4")
		else if (nm == "bs6_5") Mbeh.addterm("bs6_5", &stat_saom_bs6_5(), &change_saom_bs6_5(), pre + "bs6_5")
		else if (nm == "bs6_6") Mbeh.addterm("bs6_6", &stat_saom_bs6_6(), &change_saom_bs6_6(), pre + "bs6_6")
		else if (nm == "bs6_7") Mbeh.addterm("bs6_7", &stat_saom_bs6_7(), &change_saom_bs6_7(), pre + "bs6_7")
		else if (nm == "bs6_8") Mbeh.addterm("bs6_8", &stat_saom_bs6_8(), &change_saom_bs6_8(), pre + "bs6_8")
		else if (nm == "bs7_1") Mbeh.addterm("bs7_1", &stat_saom_bs7_1(), &change_saom_bs7_1(), pre + "bs7_1")
		else if (nm == "bs7_2") Mbeh.addterm("bs7_2", &stat_saom_bs7_2(), &change_saom_bs7_2(), pre + "bs7_2")
		else if (nm == "bs7_3") Mbeh.addterm("bs7_3", &stat_saom_bs7_3(), &change_saom_bs7_3(), pre + "bs7_3")
		else if (nm == "bs7_4") Mbeh.addterm("bs7_4", &stat_saom_bs7_4(), &change_saom_bs7_4(), pre + "bs7_4")
		else if (nm == "bs7_5") Mbeh.addterm("bs7_5", &stat_saom_bs7_5(), &change_saom_bs7_5(), pre + "bs7_5")
		else if (nm == "bs7_6") Mbeh.addterm("bs7_6", &stat_saom_bs7_6(), &change_saom_bs7_6(), pre + "bs7_6")
		else if (nm == "bs7_7") Mbeh.addterm("bs7_7", &stat_saom_bs7_7(), &change_saom_bs7_7(), pre + "bs7_7")
		else if (nm == "bs7_8") Mbeh.addterm("bs7_8", &stat_saom_bs7_8(), &change_saom_bs7_8(), pre + "bs7_8")
		else if (nm == "bs8_1") Mbeh.addterm("bs8_1", &stat_saom_bs8_1(), &change_saom_bs8_1(), pre + "bs8_1")
		else if (nm == "bs8_2") Mbeh.addterm("bs8_2", &stat_saom_bs8_2(), &change_saom_bs8_2(), pre + "bs8_2")
		else if (nm == "bs8_3") Mbeh.addterm("bs8_3", &stat_saom_bs8_3(), &change_saom_bs8_3(), pre + "bs8_3")
		else if (nm == "bs8_4") Mbeh.addterm("bs8_4", &stat_saom_bs8_4(), &change_saom_bs8_4(), pre + "bs8_4")
		else if (nm == "bs8_5") Mbeh.addterm("bs8_5", &stat_saom_bs8_5(), &change_saom_bs8_5(), pre + "bs8_5")
		else if (nm == "bs8_6") Mbeh.addterm("bs8_6", &stat_saom_bs8_6(), &change_saom_bs8_6(), pre + "bs8_6")
		else if (nm == "bs8_7") Mbeh.addterm("bs8_7", &stat_saom_bs8_7(), &change_saom_bs8_7(), pre + "bs8_7")
		else if (nm == "bs8_8") Mbeh.addterm("bs8_8", &stat_saom_bs8_8(), &change_saom_bs8_8(), pre + "bs8_8")
		else if (nm == "bs9_1") Mbeh.addterm("bs9_1", &stat_saom_bs9_1(), &change_saom_bs9_1(), pre + "bs9_1")
		else if (nm == "bs9_2") Mbeh.addterm("bs9_2", &stat_saom_bs9_2(), &change_saom_bs9_2(), pre + "bs9_2")
		else if (nm == "bs9_3") Mbeh.addterm("bs9_3", &stat_saom_bs9_3(), &change_saom_bs9_3(), pre + "bs9_3")
		else if (nm == "bs9_4") Mbeh.addterm("bs9_4", &stat_saom_bs9_4(), &change_saom_bs9_4(), pre + "bs9_4")
		else if (nm == "bs9_5") Mbeh.addterm("bs9_5", &stat_saom_bs9_5(), &change_saom_bs9_5(), pre + "bs9_5")
		else if (nm == "bs9_6") Mbeh.addterm("bs9_6", &stat_saom_bs9_6(), &change_saom_bs9_6(), pre + "bs9_6")
		else if (nm == "bs9_7") Mbeh.addterm("bs9_7", &stat_saom_bs9_7(), &change_saom_bs9_7(), pre + "bs9_7")
		else if (nm == "bs9_8") Mbeh.addterm("bs9_8", &stat_saom_bs9_8(), &change_saom_bs9_8(), pre + "bs9_8")
		else if (nm == "bs10_1") Mbeh.addterm("bs10_1", &stat_saom_bs10_1(), &change_saom_bs10_1(), pre + "bs10_1")
		else if (nm == "bs10_2") Mbeh.addterm("bs10_2", &stat_saom_bs10_2(), &change_saom_bs10_2(), pre + "bs10_2")
		else if (nm == "bs10_3") Mbeh.addterm("bs10_3", &stat_saom_bs10_3(), &change_saom_bs10_3(), pre + "bs10_3")
		else if (nm == "bs10_4") Mbeh.addterm("bs10_4", &stat_saom_bs10_4(), &change_saom_bs10_4(), pre + "bs10_4")
		else if (nm == "bs10_5") Mbeh.addterm("bs10_5", &stat_saom_bs10_5(), &change_saom_bs10_5(), pre + "bs10_5")
		else if (nm == "bs10_6") Mbeh.addterm("bs10_6", &stat_saom_bs10_6(), &change_saom_bs10_6(), pre + "bs10_6")
		else if (nm == "bs10_7") Mbeh.addterm("bs10_7", &stat_saom_bs10_7(), &change_saom_bs10_7(), pre + "bs10_7")
		else if (nm == "bs10_8") Mbeh.addterm("bs10_8", &stat_saom_bs10_8(), &change_saom_bs10_8(), pre + "bs10_8")
		else if (nm == "bs11_1") Mbeh.addterm("bs11_1", &stat_saom_bs11_1(), &change_saom_bs11_1(), pre + "bs11_1")
		else if (nm == "bs11_2") Mbeh.addterm("bs11_2", &stat_saom_bs11_2(), &change_saom_bs11_2(), pre + "bs11_2")
		else if (nm == "bs11_3") Mbeh.addterm("bs11_3", &stat_saom_bs11_3(), &change_saom_bs11_3(), pre + "bs11_3")
		else if (nm == "bs11_4") Mbeh.addterm("bs11_4", &stat_saom_bs11_4(), &change_saom_bs11_4(), pre + "bs11_4")
		else if (nm == "bs11_5") Mbeh.addterm("bs11_5", &stat_saom_bs11_5(), &change_saom_bs11_5(), pre + "bs11_5")
		else if (nm == "bs11_6") Mbeh.addterm("bs11_6", &stat_saom_bs11_6(), &change_saom_bs11_6(), pre + "bs11_6")
		else if (nm == "bs11_7") Mbeh.addterm("bs11_7", &stat_saom_bs11_7(), &change_saom_bs11_7(), pre + "bs11_7")
		else if (nm == "bs11_8") Mbeh.addterm("bs11_8", &stat_saom_bs11_8(), &change_saom_bs11_8(), pre + "bs11_8")
		else if (nm == "bs12_1") Mbeh.addterm("bs12_1", &stat_saom_bs12_1(), &change_saom_bs12_1(), pre + "bs12_1")
		else if (nm == "bs12_2") Mbeh.addterm("bs12_2", &stat_saom_bs12_2(), &change_saom_bs12_2(), pre + "bs12_2")
		else if (nm == "bs12_3") Mbeh.addterm("bs12_3", &stat_saom_bs12_3(), &change_saom_bs12_3(), pre + "bs12_3")
		else if (nm == "bs12_4") Mbeh.addterm("bs12_4", &stat_saom_bs12_4(), &change_saom_bs12_4(), pre + "bs12_4")
		else if (nm == "bs12_5") Mbeh.addterm("bs12_5", &stat_saom_bs12_5(), &change_saom_bs12_5(), pre + "bs12_5")
		else if (nm == "bs12_6") Mbeh.addterm("bs12_6", &stat_saom_bs12_6(), &change_saom_bs12_6(), pre + "bs12_6")
		else if (nm == "bs12_7") Mbeh.addterm("bs12_7", &stat_saom_bs12_7(), &change_saom_bs12_7(), pre + "bs12_7")
		else if (nm == "bs12_8") Mbeh.addterm("bs12_8", &stat_saom_bs12_8(), &change_saom_bs12_8(), pre + "bs12_8")
		else if (nm == "bs13_1") Mbeh.addterm("bs13_1", &stat_saom_bs13_1(), &change_saom_bs13_1(), pre + "bs13_1")
		else if (nm == "bs13_2") Mbeh.addterm("bs13_2", &stat_saom_bs13_2(), &change_saom_bs13_2(), pre + "bs13_2")
		else if (nm == "bs13_3") Mbeh.addterm("bs13_3", &stat_saom_bs13_3(), &change_saom_bs13_3(), pre + "bs13_3")
		else if (nm == "bs13_4") Mbeh.addterm("bs13_4", &stat_saom_bs13_4(), &change_saom_bs13_4(), pre + "bs13_4")
		else if (nm == "bs13_5") Mbeh.addterm("bs13_5", &stat_saom_bs13_5(), &change_saom_bs13_5(), pre + "bs13_5")
		else if (nm == "bs13_6") Mbeh.addterm("bs13_6", &stat_saom_bs13_6(), &change_saom_bs13_6(), pre + "bs13_6")
		else if (nm == "bs13_7") Mbeh.addterm("bs13_7", &stat_saom_bs13_7(), &change_saom_bs13_7(), pre + "bs13_7")
		else if (nm == "bs13_8") Mbeh.addterm("bs13_8", &stat_saom_bs13_8(), &change_saom_bs13_8(), pre + "bs13_8")
		else if (nm == "bs14_1") Mbeh.addterm("bs14_1", &stat_saom_bs14_1(), &change_saom_bs14_1(), pre + "bs14_1")
		else if (nm == "bs14_2") Mbeh.addterm("bs14_2", &stat_saom_bs14_2(), &change_saom_bs14_2(), pre + "bs14_2")
		else if (nm == "bs14_3") Mbeh.addterm("bs14_3", &stat_saom_bs14_3(), &change_saom_bs14_3(), pre + "bs14_3")
		else if (nm == "bs14_4") Mbeh.addterm("bs14_4", &stat_saom_bs14_4(), &change_saom_bs14_4(), pre + "bs14_4")
		else if (nm == "bs14_5") Mbeh.addterm("bs14_5", &stat_saom_bs14_5(), &change_saom_bs14_5(), pre + "bs14_5")
		else if (nm == "bs14_6") Mbeh.addterm("bs14_6", &stat_saom_bs14_6(), &change_saom_bs14_6(), pre + "bs14_6")
		else if (nm == "bs14_7") Mbeh.addterm("bs14_7", &stat_saom_bs14_7(), &change_saom_bs14_7(), pre + "bs14_7")
		else if (nm == "bs14_8") Mbeh.addterm("bs14_8", &stat_saom_bs14_8(), &change_saom_bs14_8(), pre + "bs14_8")
		else if (nm == "bs15_1") Mbeh.addterm("bs15_1", &stat_saom_bs15_1(), &change_saom_bs15_1(), pre + "bs15_1")
		else if (nm == "bs15_2") Mbeh.addterm("bs15_2", &stat_saom_bs15_2(), &change_saom_bs15_2(), pre + "bs15_2")
		else if (nm == "bs15_3") Mbeh.addterm("bs15_3", &stat_saom_bs15_3(), &change_saom_bs15_3(), pre + "bs15_3")
		else if (nm == "bs15_4") Mbeh.addterm("bs15_4", &stat_saom_bs15_4(), &change_saom_bs15_4(), pre + "bs15_4")
		else if (nm == "bs15_5") Mbeh.addterm("bs15_5", &stat_saom_bs15_5(), &change_saom_bs15_5(), pre + "bs15_5")
		else if (nm == "bs15_6") Mbeh.addterm("bs15_6", &stat_saom_bs15_6(), &change_saom_bs15_6(), pre + "bs15_6")
		else if (nm == "bs15_7") Mbeh.addterm("bs15_7", &stat_saom_bs15_7(), &change_saom_bs15_7(), pre + "bs15_7")
		else if (nm == "bs15_8") Mbeh.addterm("bs15_8", &stat_saom_bs15_8(), &change_saom_bs15_8(), pre + "bs15_8")
		else if (nm == "bs16_1") Mbeh.addterm("bs16_1", &stat_saom_bs16_1(), &change_saom_bs16_1(), pre + "bs16_1")
		else if (nm == "bs16_2") Mbeh.addterm("bs16_2", &stat_saom_bs16_2(), &change_saom_bs16_2(), pre + "bs16_2")
		else if (nm == "bs16_3") Mbeh.addterm("bs16_3", &stat_saom_bs16_3(), &change_saom_bs16_3(), pre + "bs16_3")
		else if (nm == "bs16_4") Mbeh.addterm("bs16_4", &stat_saom_bs16_4(), &change_saom_bs16_4(), pre + "bs16_4")
		else if (nm == "bs16_5") Mbeh.addterm("bs16_5", &stat_saom_bs16_5(), &change_saom_bs16_5(), pre + "bs16_5")
		else if (nm == "bs16_6") Mbeh.addterm("bs16_6", &stat_saom_bs16_6(), &change_saom_bs16_6(), pre + "bs16_6")
		else if (nm == "bs16_7") Mbeh.addterm("bs16_7", &stat_saom_bs16_7(), &change_saom_bs16_7(), pre + "bs16_7")
		else if (nm == "bs16_8") Mbeh.addterm("bs16_8", &stat_saom_bs16_8(), &change_saom_bs16_8(), pre + "bs16_8")
		else if (nm == "bs17_1") Mbeh.addterm("bs17_1", &stat_saom_bs17_1(), &change_saom_bs17_1(), pre + "bs17_1")
		else if (nm == "bs17_2") Mbeh.addterm("bs17_2", &stat_saom_bs17_2(), &change_saom_bs17_2(), pre + "bs17_2")
		else if (nm == "bs17_3") Mbeh.addterm("bs17_3", &stat_saom_bs17_3(), &change_saom_bs17_3(), pre + "bs17_3")
		else if (nm == "bs17_4") Mbeh.addterm("bs17_4", &stat_saom_bs17_4(), &change_saom_bs17_4(), pre + "bs17_4")
		else if (nm == "bs17_5") Mbeh.addterm("bs17_5", &stat_saom_bs17_5(), &change_saom_bs17_5(), pre + "bs17_5")
		else if (nm == "bs17_6") Mbeh.addterm("bs17_6", &stat_saom_bs17_6(), &change_saom_bs17_6(), pre + "bs17_6")
		else if (nm == "bs17_7") Mbeh.addterm("bs17_7", &stat_saom_bs17_7(), &change_saom_bs17_7(), pre + "bs17_7")
		else if (nm == "bs17_8") Mbeh.addterm("bs17_8", &stat_saom_bs17_8(), &change_saom_bs17_8(), pre + "bs17_8")
		else if (nm == "bs18_1") Mbeh.addterm("bs18_1", &stat_saom_bs18_1(), &change_saom_bs18_1(), pre + "bs18_1")
		else if (nm == "bs18_2") Mbeh.addterm("bs18_2", &stat_saom_bs18_2(), &change_saom_bs18_2(), pre + "bs18_2")
		else if (nm == "bs18_3") Mbeh.addterm("bs18_3", &stat_saom_bs18_3(), &change_saom_bs18_3(), pre + "bs18_3")
		else if (nm == "bs18_4") Mbeh.addterm("bs18_4", &stat_saom_bs18_4(), &change_saom_bs18_4(), pre + "bs18_4")
		else if (nm == "bs18_5") Mbeh.addterm("bs18_5", &stat_saom_bs18_5(), &change_saom_bs18_5(), pre + "bs18_5")
		else if (nm == "bs18_6") Mbeh.addterm("bs18_6", &stat_saom_bs18_6(), &change_saom_bs18_6(), pre + "bs18_6")
		else if (nm == "bs18_7") Mbeh.addterm("bs18_7", &stat_saom_bs18_7(), &change_saom_bs18_7(), pre + "bs18_7")
		else if (nm == "bs18_8") Mbeh.addterm("bs18_8", &stat_saom_bs18_8(), &change_saom_bs18_8(), pre + "bs18_8")
		else if (nm == "bs19_1") Mbeh.addterm("bs19_1", &stat_saom_bs19_1(), &change_saom_bs19_1(), pre + "bs19_1")
		else if (nm == "bs19_2") Mbeh.addterm("bs19_2", &stat_saom_bs19_2(), &change_saom_bs19_2(), pre + "bs19_2")
		else if (nm == "bs19_3") Mbeh.addterm("bs19_3", &stat_saom_bs19_3(), &change_saom_bs19_3(), pre + "bs19_3")
		else if (nm == "bs19_4") Mbeh.addterm("bs19_4", &stat_saom_bs19_4(), &change_saom_bs19_4(), pre + "bs19_4")
		else if (nm == "bs19_5") Mbeh.addterm("bs19_5", &stat_saom_bs19_5(), &change_saom_bs19_5(), pre + "bs19_5")
		else if (nm == "bs19_6") Mbeh.addterm("bs19_6", &stat_saom_bs19_6(), &change_saom_bs19_6(), pre + "bs19_6")
		else if (nm == "bs19_7") Mbeh.addterm("bs19_7", &stat_saom_bs19_7(), &change_saom_bs19_7(), pre + "bs19_7")
		else if (nm == "bs19_8") Mbeh.addterm("bs19_8", &stat_saom_bs19_8(), &change_saom_bs19_8(), pre + "bs19_8")
		else if (nm == "avinsim") Mbeh.addterm("avinsim", &stat_saom_avinsim(), &change_saom_avinsim(), pre + "avinsim")
		else if (nm == "totinsim") Mbeh.addterm("totinsim", &stat_saom_totinsim(), &change_saom_totinsim(), pre + "totinsim")
		else if (nm == "avinsimpopalt") Mbeh.addterm("avinsimpopalt", &stat_saom_avinsimpopalt(), &change_saom_avinsimpopalt(), pre + "avinsimpopalt")
		else if (nm == "totinsimpopalt") Mbeh.addterm("totinsimpopalt", &stat_saom_totinsimpopalt(), &change_saom_totinsimpopalt(), pre + "totinsimpopalt")
		else if (nm == "avsimrecip") Mbeh.addterm("avsimrecip", &stat_saom_avsimrecip(), &change_saom_avsimrecip(), pre + "avsimrecip")
		else if (nm == "totsimrecip") Mbeh.addterm("totsimrecip", &stat_saom_totsimrecip(), &change_saom_totsimrecip(), pre + "totsimrecip")
		else if (nm == "avsimrecpop") Mbeh.addterm("avsimrecpop", &stat_saom_avsimrecpop(), &change_saom_avsimrecpop(), pre + "avsimrecpop")
		else if (nm == "totsimrecpop") Mbeh.addterm("totsimrecpop", &stat_saom_totsimrecpop(), &change_saom_totsimrecpop(), pre + "totsimrecpop")
		else if (nm == "popalt") Mbeh.addterm("popalt", &stat_saom_popalt(), &change_saom_popalt(), pre + "popalt")
		else if (nm == "totpopalt") Mbeh.addterm("totpopalt", &stat_saom_totpopalt(), &change_saom_totpopalt(), pre + "totpopalt")
		else if (nm == "avinalt") Mbeh.addterm("avinalt", &stat_saom_avinalt(), &change_saom_avinalt(), pre + "avinalt")
		else if (nm == "totinalt") Mbeh.addterm("totinalt", &stat_saom_totinalt(), &change_saom_totinalt(), pre + "totinalt")
		else if (substr(nm, strlen(nm) - 7, .) == "creation") continue		// the partner of an endow term, added with it
		else {
			errprintf("nwsaom: unknown behavior effect '" + nm + "'\n")
			exit(198)
		}
		out = out + (out == "" ? "" : " ") + nm
	}
	return(out)
}

/* renames the coefficients of a behavior model built with the plain prefix "beh_" to "beh_<name>_" */
void SaomMBRenameCoefs(class SaomBehaviorModel scalar Mbeh, string scalar name) {
	real scalar t
	for (t=1; t<=Mbeh.nterms; t++) Mbeh.coefnames[t] = "beh_" + name + "_" + substr(Mbeh.coefnames[t], 5, .)
}

/* pooled constants of one behavior from its wave vectors */
real rowvector SaomMBConstants(pointer(real colvector) rowvector Bw) {
	real colvector all
	real scalar w
	all = *Bw[1]
	for (w=2; w<=cols(Bw); w++) all = all \ *Bw[w]
	return((min(all), max(all), mean(all)))
}


/* all wave vectors of one behavior, stacked */
/* Behavior centring constant. RSiena (BehaviorLongitudinalData::calculateProperties) centres every behavior effect by the MEAN OF THE
   WAVE MEANS of the OBSERVED values; with complete data this is the pooled mean, with missbeh() it is not (the pooled mean of the imputed
   values differs). The data-preparation layer stores the observed value with SaomBehSetCentre(obsmean, Behwaves), keyed by the number of
   values and the pooled mean of the (imputed) waves it belongs to; SaomBehCentre(pooled) returns it for exactly that data and the pooled
   mean otherwise (direct Mata use, other data). */
real scalar SaomBehObsMean(pointer(real colvector) rowvector Bw, pointer(real colvector) rowvector Miss) {
	real scalar w, s, k
	real colvector x
	s = 0
	k = 0
	for (w=1; w<=cols(Bw); w++) {
		x = select(*Bw[w], *Miss[w] :== 0)
		if (rows(x) > 0) {
			s = s + mean(x)
			k++
		}
	}
	return(k > 0 ? s / k : .)
}
void SaomBehSetCentre(real scalar obsmean, pointer(real colvector) rowvector Bw) {
	external real rowvector __nwsaom_behcentre
	real colvector pooled
	pooled = SaomMBPooled(Bw)
	__nwsaom_behcentre = (obsmean < . ? (rows(pooled), mean(pooled), obsmean) : J(1, 0, .))
}
real scalar SaomBehCentre(real colvector pooled) {
	external real rowvector __nwsaom_behcentre
	pointer(real rowvector) scalar pc
	pc = findexternal("__nwsaom_behcentre")
	if (pc != NULL) {
		if (cols(*pc) == 3) {
			if ((*pc)[1] == rows(pooled) & abs((*pc)[2] - mean(pooled)) < 1e-12) return((*pc)[3])
		}
	}
	return(mean(pooled))
}

real colvector SaomMBPooled(pointer(real colvector) rowvector Bw) {
	real colvector all
	real scalar w
	all = *Bw[1]
	for (w=2; w<=cols(Bw); w++) all = all \ *Bw[w]
	return(all)
}

/* the coefficient names / RSiena effect names of all behaviors (the network's are in M) */
string scalar SaomMBCoefNames(pointer(class SaomBehaviorModel scalar) rowvector Mbehs) {
	string scalar out
	real scalar b
	out = ""
	for (b=1; b<=cols(Mbehs); b++) out = out + (out == "" ? "" : " ") + invtokens((*Mbehs[b]).coefnames)
	return(out)
}

/* several behaviors: the labels of the network effects of behaviors 2, 3, ... (RSiena: "smk similarity", "smk ego", "absDiffX smk") */
string scalar SaomMBNetLabels(class SaomModel scalar M, string scalar lab, string rowvector names) {
	string rowvector l
	real scalar t, ci, b
	string scalar nm
	pointer(class SaomTermData scalar) scalar ptd
	l = tokens(lab, "|")
	l = select(l, l :!= "|")
	ci = 0
	for (t=1; t<=M.nterms; t++) {
		nm = M.names[t]
		if (_saom_isdynname(nm) & ci + 1 <= cols(l)) {
			ptd = M.td[t]
			b = (*ptd).dynb
			if (b > 1 & b < . & b <= cols(names)) {
				if (nm == "behsim") l[ci + 1] = names[b] + " similarity"
				else if (nm == "behegox") l[ci + 1] = names[b] + " ego"
				else if (nm == "behaltx") l[ci + 1] = names[b] + " alter"
				else if (nm == "behegoplusalt") l[ci + 1] = names[b] + " ego + alter"
				else l[ci + 1] = substr(nm, strpos(nm, "_") + 1, .) + " " + names[b]
			}
		}
		ci = ci + M.npar[t]
	}
	return(invtokens(l, "|"))
}
/* the statistic (ch = 0) or change (ch = 1) function of the netbeh effect e with the behavior as covariate */
pointer(real rowvector function) scalar _saom_bvfn(string scalar e, real scalar ch) {
	if (e == "samex") return(ch ? &change_saom_bv_samex() : &stat_saom_bv_samex())
	if (e == "diffx") return(ch ? &change_saom_bv_diffx() : &stat_saom_bv_diffx())
	if (e == "higher") return(ch ? &change_saom_bv_higher() : &stat_saom_bv_higher())
	if (e == "egosqx") return(ch ? &change_saom_bv_egosqx() : &stat_saom_bv_egosqx())
	if (e == "altsqx") return(ch ? &change_saom_bv_altsqx() : &stat_saom_bv_altsqx())
	if (e == "samexrecip") return(ch ? &change_saom_bv_samexrecip() : &stat_saom_bv_samexrecip())
	if (e == "absdiffx") return(ch ? &change_saom_bv_absdiffx() : &stat_saom_bv_absdiffx())
	if (e == "egoxaltx") return(ch ? &change_saom_bv_egoxaltx() : &stat_saom_bv_egoxaltx())
	if (e == "samextranstrip") return(ch ? &change_saom_bv_samextranstrip() : &stat_saom_bv_samextranstrip())
	if (e == "diffxtranstrip") return(ch ? &change_saom_bv_diffxtranstrip() : &stat_saom_bv_diffxtranstrip())
	if (e == "homxtranstrip") return(ch ? &change_saom_bv_homxtranstrip() : &stat_saom_bv_homxtranstrip())
	if (e == "samexoutact") return(ch ? &change_saom_bv_samexoutact() : &stat_saom_bv_samexoutact())
	if (e == "diffxoutact") return(ch ? &change_saom_bv_diffxoutact() : &stat_saom_bv_diffxoutact())
	if (e == "samexreciact") return(ch ? &change_saom_bv_samexreciact() : &stat_saom_bv_samexreciact())
	if (e == "diffxreciact") return(ch ? &change_saom_bv_diffxreciact() : &stat_saom_bv_diffxreciact())
	if (e == "homxoutact") return(ch ? &change_saom_bv_homxoutact() : &stat_saom_bv_homxoutact())
	if (e == "altxoutact") return(ch ? &change_saom_bv_altxoutact() : &stat_saom_bv_altxoutact())
	if (e == "inpopx") return(ch ? &change_saom_bv_inpopx() : &stat_saom_bv_inpopx())
	if (e == "outpopx") return(ch ? &change_saom_bv_outpopx() : &stat_saom_bv_outpopx())
	if (e == "inactx") return(ch ? &change_saom_bv_inactx() : &stat_saom_bv_inactx())
	if (e == "outactx") return(ch ? &change_saom_bv_outactx() : &stat_saom_bv_outactx())
	if (e == "samexinpop") return(ch ? &change_saom_bv_samexinpop() : &stat_saom_bv_samexinpop())
	if (e == "diffxinpop") return(ch ? &change_saom_bv_diffxinpop() : &stat_saom_bv_diffxinpop())
	if (e == "egoplusaltsqx") return(ch ? &change_saom_bv_egoplusaltsqx() : &stat_saom_bv_egoplusaltsqx())
	if (e == "diffsqx") return(ch ? &change_saom_bv_diffsqx() : &stat_saom_bv_diffsqx())
	if (e == "egodiffx") return(ch ? &change_saom_bv_egodiffx() : &stat_saom_bv_egodiffx())
	if (e == "althigheregox") return(ch ? &change_saom_bv_althigheregox() : &stat_saom_bv_althigheregox())
	if (e == "unequalx") return(ch ? &change_saom_bv_unequalx() : &stat_saom_bv_unequalx())
	if (e == "egolthresholdx") return(ch ? &change_saom_bv_egolthresholdx() : &stat_saom_bv_egolthresholdx())
	if (e == "egorthresholdx") return(ch ? &change_saom_bv_egorthresholdx() : &stat_saom_bv_egorthresholdx())
	if (e == "altlthresholdx") return(ch ? &change_saom_bv_altlthresholdx() : &stat_saom_bv_altlthresholdx())
	if (e == "altrthresholdx") return(ch ? &change_saom_bv_altrthresholdx() : &stat_saom_bv_altrthresholdx())
	if (e == "degabsdiffx") return(ch ? &change_saom_bv_degabsdiffx() : &stat_saom_bv_degabsdiffx())
	if (e == "degposdiffx") return(ch ? &change_saom_bv_degposdiffx() : &stat_saom_bv_degposdiffx())
	if (e == "degnegdiffx") return(ch ? &change_saom_bv_degnegdiffx() : &stat_saom_bv_degnegdiffx())
	return(NULL)
}
/* one network term with behavior b (>= 2) as the covariate; each call has its own term data */
void _SaomMBNetAdd(class SaomModel scalar M, string scalar nm, string scalar coef, real colvector attr, real scalar center, real scalar decay,
	real scalar b, | real colvector levels) {
	class SaomTermData scalar td
	td = SaomTermData()
	td.attr = attr
	td.center = center
	td.decay = decay
	td.dynb = b
	if (args() >= 8) {
		td.levels = levels
		M.addterm(nm, 1, &stat_saom_nat(), &change_saom_nat(), td, coef)
	}
	else if (nm == "behsim") M.addterm(nm, 1, &stat_saom_behsim(), &change_saom_behsim(), td, coef)
	else if (nm == "behegox") M.addterm(nm, 1, &stat_saom_behegox(), &change_saom_behegox(), td, coef)
	else if (nm == "behaltx") M.addterm(nm, 1, &stat_saom_behaltx(), &change_saom_behaltx(), td, coef)
	else if (nm == "behegoplusalt") M.addterm(nm, 1, &stat_saom_behegoplusalt(), &change_saom_behegoplusalt(), td, coef)
	else M.addterm(nm, 1, _saom_bvfn(substr(nm, 4, .), 0), _saom_bvfn(substr(nm, 4, .), 1), td, coef)
}
/* several behaviors: the network effects of behavior b (>= 2) given in its effect list (behsim behegox behaltx behegoplusalt netbeh:<effect>);
   Bw its wave vectors, ovm its overall mean (the centring of the behavior effects), xparam/covthr the options xparam() and covthreshold().
   Returns the coefficient names. */
string scalar SaomMBNetTerms(class SaomModel scalar M, real scalar b, string scalar name, string scalar effects,
	pointer(real colvector) rowvector Bw, class SaomBehaviorModel scalar Mb, real scalar ovm, real scalar xparam, real scalar covthr) {
	string rowvector tk, nbn, nbok
	real rowvector nbc, ps
	string scalar e, out, coef
	real scalar i, rng, k

	nbok = ("samex", "diffx", "higher", "egosqx", "altsqx", "samexrecip", "absdiffx", "egoxaltx", "samextranstrip", "diffxtranstrip", "homxtranstrip", "samexoutact", "diffxoutact", "samexreciact", "diffxreciact", "homxoutact", "altxoutact", "inpopx", "outpopx", "inactx", "outactx", "samexinpop", "diffxinpop", "egoplusaltsqx", "diffsqx", "egodiffx", "althigheregox", "unequalx", "egolthresholdx", "egorthresholdx", "altlthresholdx", "altrthresholdx", "degabsdiffx", "degposdiffx", "degnegdiffx")
	nbn = ("crossxoutact", "outxmore", "indties", "transtripx", "jumpxtranstrip", "altdist2", "totdist2", "sameegodist2", "altindist2", "totindist2", "sameegoindist2", "homxtransrectrip", "samextransrectrip", "diffxtransrectrip", "egoxaltxrecip", "samexcycle4", "sameinxcycle4", "avgroupegox", "totgroupegox", "simdist2", "simegodist2", "simegoindist2", "simrecipx", "simxtranstrip")
	nbc = (220, 222, 223, 224, 225, 226, 227, 230, 231, 232, 234, 235, 236, 237, 238, 239, 240, 241, 242, 228, 229, 233, 53, 167)
	tk = tokens(effects)
	out = ""
	rng = max(SaomMBPooled(Bw)) - min(SaomMBPooled(Bw))
	for (i=1; i<=cols(tk); i++) {
		e = tk[i]
		if (substr(e, 1, 7) == "netbeh:") e = substr(e, 8, .)
		if (rng <= 0) {
			errprintf("{p 0 2 2}nwsaom: behavior %s of behavior(): %s needs a behavior that varies.{p_end}\n", name, tk[i])
			exit(198)
		}
		if (e == "behsim") {
			coef = "behsim_" + name
			_SaomMBNetAdd(M, e, coef, *Bw[1], saom_similarity_mean(Bw, rng), rng, b)
		}
		else if (anyof(("behegox", "behaltx", "behegoplusalt"), e)) {
			coef = e + "_" + name
			_SaomMBNetAdd(M, e, coef, *Bw[1], ovm, 0, b)
		}
		else if (anyof(nbok, e)) {
			coef = "bv_" + e + "_" + name
			_SaomMBNetAdd(M, "bv_" + e, coef, *Bw[1], ovm, covthr, b)
		}
		else if (anyof(nbn, e)) {
			if (findexternal("__nwsaom_tm_isactor") != NULL) {
				errprintf("{p 0 2 2}nwsaom: netbeh:%s of a later behavior is not available for a two-mode network.{p_end}\n", e)
				exit(198)
			}
			k = selectindex(nbn :== e)
			ps = SaomNbSim(e, xparam, Mb, Bw, rng)
			coef = "natb_" + e + "_" + name
			_SaomMBNetAdd(M, "natb_" + e, coef, *Bw[1], ovm, ps[1], b, (nbc[k] \ 1 \ ps[2]))
		}
		else {
			errprintf("{p 0 2 2}nwsaom: behavior %s of behavior(): %s is not a network effect of a behavior; available: behsim behegox behaltx behegoplusalt netbeh:{it:effect} with {it:effect} one of %s %s.{p_end}\n", name, tk[i], invtokens(nbok), invtokens(nbn))
			exit(198)
		}
		out = out + (out == "" ? "" : " ") + coef
	}
	st_local("__ns_p", strofreal(M.nparam()))		// the caller (nwsaom.ado) counts the network parameters in this local
	return(out)
}

string scalar SaomMBLabels(class SaomModel scalar M, real scalar symmetric, string scalar namestr,
	pointer(class SaomBehaviorModel scalar) rowvector Mbehs) {
	string scalar out, nm, base, l
	string rowvector names
	real scalar b, t

	names = tokens(namestr)
	out = SaomMBNetLabels(M, SaomRSienaLabels(M, symmetric, names[1]), names)
	for (b=1; b<=cols(Mbehs); b++) {
		for (t=1; t<=(*Mbehs[b]).nterms; t++) {
			nm = (*Mbehs[b]).names[t]
			base = subinstr(subinstr(nm, "_endow", ""), "_creation", "")
			if (base == "linear") l = names[b] + " linear shape"
			else if (base == "quadratic") l = names[b] + " quadratic shape"
			else if (base == "avalt") l = names[b] + " average alter"
			else if (base == "avsim") l = names[b] + " average similarity"
			else l = names[b] + " " + _sb_label(base)
			if ((*Mbehs[b]).fntype[t] == 1) l = l + " [endowment]"
			if ((*Mbehs[b]).fntype[t] == 2) l = l + " [creation]"
			out = out + "|" + l
		}
	}
	return(out)
}



/* testing aid: K replicates at `theta' (internal order) with the native batch engine and with the Mata engine;
   prints, per parameter, the mean and sd of the statistics (deviation + target) and of the scores for both. */
void SaomMBEngineCheck(pointer(class SaomGraph scalar) rowvector Gwaves, class SaomModel scalar M,
	pointer(real colvector) matrix Behwaves, real rowvector behmin, real rowvector behmax,
	real rowvector simMean, real rowvector overallMean,
	pointer(class SaomBehaviorModel scalar) rowvector Mbehs, real rowvector theta, real scalar K) {

	struct SaomMBCtx scalar C
	real rowvector r0, rb0, tsum
	real matrix Zn, Sn, Zm, Sm
	real scalar j

	C = SaomMBInit(Gwaves, M, Behwaves, behmin, behmax, simMean, overallMean, Mbehs, r0, rb0)
	if (!C.use_native) {
		errprintf("SaomMBEngineCheck: the native engine is not available\n")
		exit(198)
	}
	SaomMBSimManyCB(C, theta, K, 1, Zn, Sn)
	SaomBatchCleanup()
	C.use_native = 0
	SaomMBSimManyCB(C, theta, K, 1, Zm, Sm)
	tsum = colsum(C.target)
	printf("{p 0 2 2}engine check, K=%f replicates: mean (sd) of the statistic [native | Mata], mean of the score{p_end}\n", K)
	for (j=1; j<=C.ptot; j++) {
		printf("  par %2.0f  stat %9.3f (%7.3f) | %9.3f (%7.3f)   score %9.3f | %9.3f   target %9.3f\n", j,
			mean(Zn[.,j]), sqrt(variance(Zn[.,j])), mean(Zm[.,j]), sqrt(variance(Zm[.,j])), mean(Sn[.,j]), mean(Sm[.,j]), tsum[j])
	}
}

/* ownx() / instructeq averages (were in nwsaom.ado; Mata functions of an ado-file are private to that file, so _nwsaom_nx.ado cannot see them) */
/* ownx(): accumulate the number of ties and of reciprocated out-ties of one wave (for the averages over all waves) */
void __nwsaom_dg_acc(class SaomGraph scalar G) {
	external real scalar __nwsaom_dg_ties, __nwsaom_dg_rec
	real matrix e
	real scalar k, r
	e = G.all_ties()
	__nwsaom_dg_ties = __nwsaom_dg_ties + rows(e)
	r = 0
	for (k=1; k<=rows(e); k++) r = r + G.has_edge(e[k,2], e[k,1])
	__nwsaom_dg_rec = __nwsaom_dg_rec + r
}
/* inStructEq: RSiena calcStructmeanGroup(), the sums over the waves 1 .. W-1 (2 * outdegree * (n - 1 - outdegree) and n * (n - 1) * (n - 2)) */
void __nwsaom_sm_acc(class SaomGraph scalar G) {
	external real scalar __nwsaom_dg_sma, __nwsaom_dg_smb
	real scalar i, d, n
	n = G.n
	for (i=1; i<=n; i++) {
		d = G.dout[i]
		__nwsaom_dg_sma = __nwsaom_dg_sma + 2 * d * (n - 1 - d)
	}
	__nwsaom_dg_smb = __nwsaom_dg_smb + n * (n - 1) * (n - 2)
}
/* the bridges of nwsaom.ado and the multiplex fit (Mata functions of an ado-file are private to that file; nwsaom_multinet.ado / nwsaom_multiplex.ado / _nwsaom_nx.ado need them) */
/* two-mode: the ties actor -> event only (the network is stored symmetrically over all nodes) */
void __nwsaom_bridge_twomode(pointer(class nw_def scalar) scalar netobj,
	class SaomGraph scalar G, real rowvector isactor){
	real scalar i, k
	real matrix nb

	for (i=1; i<=G.n; i++) {
		if (!isactor[i]) continue
		nb = netobj->neighbors(i)
		for (k=1; k<=rows(nb); k++) {
			if (!isactor[nb[k]]) G.toggle(i, nb[k])
		}
	}
}

// Used by _nwsaom_libcheck.ado: touching the core class raises r(3021) when the installed core and this library do not match.
void __nwsaom_libcheck_use(pointer(class nw_def scalar) scalar netobj) {
	real scalar k
	k = netobj->get_nodes()
}
void __nwsaom_libcheck() {
	class nw_def scalar d
	d = nw_def()
	__nwsaom_libcheck_use(&d)
}
/* SaomDataMiss: the dyads of a wave network whose value is missing, as a 0/1 n x n matrix with zero diagonal; for a
   two-mode network (tm = 1) only the actor -> event dyads count (actormode = the mode of the actors). */
real matrix SaomDataMiss(pointer(class nw_def scalar) scalar netobj, real scalar tm, real scalar actormode) {
	pointer(real matrix) scalar M
	real matrix miss
	real colvector isactor
	real scalar n

	n = netobj->get_nodes()
	// a large network without missing values: do not build the n x n matrix for nothing (the count includes the
	// blanked diagonal of a network without self-loops)
	if (netobj->get_missing_edges() == 0) return(J(n, n, 0))
	if (n > 5000 & netobj->get_missing_edges() <= n) return(J(n, n, 0))
	M = netobj->get_matrix()
	miss = ((*M) :>= .)
	_diag(miss, 0)
	if (tm) {
		isactor = vec(netobj->get_modes() :== strofreal(actormode))
		miss = miss :* (isactor * (1 :- isactor)')
	}
	return(miss)
}

void __nwsaom_bridge_from_netobj(pointer(class nw_def scalar) scalar netobj,
	class SaomGraph scalar G){
	real scalar i, k
	real matrix nb

	for (i=1; i<=G.n; i++) {
		nb = netobj->neighbors(i)
		for (k=1; k<=rows(nb); k++) {
			G.toggle(i, nb[k])
		}
	}
}
void __nwsaom_mp_fit_and_post(
	pointer(class nw_def scalar) scalar netobj1a, pointer(class nw_def scalar) scalar netobj1b,
	pointer(class nw_def scalar) scalar netobj2a, pointer(class nw_def scalar) scalar netobj2b,
	real scalar n, real rowvector theta01, real rowvector theta02,
	real scalar K0, real scalar K3, real scalar firstg,
	real scalar wantcrprod, real scalar wantcrprodb,
	string scalar bname, string scalar Vname, string scalar rate1name, string scalar rate2name,
	string scalar ncoefname) {

	class SaomGraph scalar G1a, G1b, G2a, G2b
	class SaomModel scalar M1, M2
	class SaomTermData scalar td1a, td1b, td1c, td2a, td2b, td2c
	struct SaomCoevNetNetFit scalar fit

	G1a = SaomGraph()
	G1a.init(n, 1)
	__nwsaom_bridge_from_netobj(netobj1a, G1a)
	G1b = SaomGraph()
	G1b.init(n, 1)
	__nwsaom_bridge_from_netobj(netobj1b, G1b)
	G2a = SaomGraph()
	G2a.init(n, 1)
	__nwsaom_bridge_from_netobj(netobj2a, G2a)
	G2b = SaomGraph()
	G2b.init(n, 1)
	__nwsaom_bridge_from_netobj(netobj2b, G2b)

	M1 = SaomModel()
	M1.init()
	td1a = SaomTermData()
	M1.addterm("outdegree", 1, &sn_stat_edges(), &sn_change_edges(), td1a, ("outdegree"))
	td1b = SaomTermData()
	M1.addterm("reciprocity", 1, &sn_stat_mutual(), &sn_change_mutual(), td1b, ("reciprocity"))
	// crprod (Stage 2): net1's own effect list gets a term reading net2's
	// CURRENT tie state - td1c.xnet itself is left NULL here; it is
	// re-pointed at whichever G2 working copy is "live" for a given
	// simulation replicate by SaomEstimateRMCoevNetNet() itself (see that
	// function's own "crprod" re-pointing loops), not set once here,
	// since G2a/G2b (the OBSERVED start/end networks) are never what a
	// ministep actually reads mid-simulation.
	if (wantcrprod) {
		td1c = SaomTermData()
		M1.addterm("crprod", 1, &stat_crprod(), &change_crprod(), td1c, ("crprod"))
	}

	M2 = SaomModel()
	M2.init()
	td2a = SaomTermData()
	M2.addterm("outdegree", 1, &sn_stat_edges(), &sn_change_edges(), td2a, ("outdegree"))
	td2b = SaomTermData()
	M2.addterm("reciprocity", 1, &sn_stat_mutual(), &sn_change_mutual(), td2b, ("reciprocity"))
	if (wantcrprodb) {
		td2c = SaomTermData()
		M2.addterm("crprod", 1, &stat_crprod(), &change_crprod(), td2c, ("crprod"))
	}

	fit = SaomEstimateRMCoevNetNet(G1a, G1b, M1, G2a, G2b, M2, theta01, theta02, K0, K3, firstg)

	st_matrix(bname, (fit.theta1, fit.theta2))
	st_matrix(Vname, fit.V)
	st_numscalar(rate1name, fit.rate1)
	st_numscalar(rate2name, fit.rate2)
	st_numscalar(rate1name + "_se", fit.rate1SE)
	st_numscalar(rate2name + "_se", fit.rate2SE)
	st_numscalar(rate1name + "_tconvmax", fit.tconvMax)
	st_matrix(rate1name + "_tconv", fit.tconv)
	// Coefficient names built here (not hardcoded in nwsaom_multiplex's
	// own Stata code) since the column count/order now varies with
	// wantcrprod/wantcrprodb - posted as one space-separated string
	// Stata reads back into `matrix colnames', the same "Mata decides,
	// Stata just applies" split this file's own single-network dispatch
	// already uses elsewhere for variable-length coefficient lists.
	st_global(ncoefname, invtokens(("net1_" :+ M1.coefnames, "net2_" :+ M2.coefnames)))
}

/* posterior summaries of a draws frame written by SaomBayesRun(): the first Kp columns (effects and rates) -> matrices
   __nwsaom_bayes_mean (1 x Kp), _sd, _V (covariance of the first K), _q (3 x Kp: lower, median, upper limit of the equal-tailed interval), _ess (1 x Kp) */
void SaomBayesSummary(string scalar frname, real scalar K, real scalar Kp, real scalar level)
{
	real matrix D, Q
	real colvector x, ac, so
	real rowvector mn, sd, ess
	real scalar j, N, lag, rho, s, a, b, lo, hi, qq, alpha
	string scalar origframe

	origframe = st_framecurrent()
	st_framecurrent(frname)
	D = st_data(., (1..Kp))
	st_framecurrent(origframe)
	N = rows(D)
	mn = mean(D)
	sd = sqrt(diagonal(variance(D))')
	Q = J(3, Kp, .)
	ess = J(1, Kp, .)
	alpha = (1 - level / 100) / 2
	for (j=1; j<=Kp; j++) {
		so = sort(D[., j], 1)
		for (qq=1; qq<=3; qq++) {
			b = (qq == 1 ? alpha : (qq == 2 ? 0.5 : 1 - alpha)) * (N - 1) + 1
			lo = floor(b)
			hi = min((lo + 1, N))
			Q[qq, j] = so[lo] + (b - lo) * (so[hi] - so[lo])
		}
		x = D[., j] :- mn[j]
		s = sum(x:^2)
		if (s <= 0 | N < 10) continue
		/* effective sample size: sum of the autocorrelations up to the first non-positive pair (Geyer) */
		rho = 0
		for (lag=1; lag<N-2; lag=lag+2) {
			a = sum(x[1..N-lag] :* x[1+lag..N]) / s
			b = sum(x[1..N-lag-1] :* x[2+lag..N]) / s
			if (a + b <= 0) break
			rho = rho + a + b
		}
		ess[j] = N / max((1, 1 + 2 * rho))
	}
	st_matrix("__nwsaom_bayes_mean", mn)
	st_matrix("__nwsaom_bayes_sd", sd)
	st_matrix("__nwsaom_bayes_V", variance(D[., 1..K]))
	st_matrix("__nwsaom_bayes_q", Q)
	st_matrix("__nwsaom_bayes_ess", ess)
}


/* nwsaom bayes / nwsaom ..., ml: set up the plugin's resident model (the starting networks and behaviors of the periods) and the input frame of
   the sampler: columns 1-3 the end ties (period, i, j), columns 4-6 the end behavior (period, actor, value); nextra further columns follow.
   Returns the number of end-tie rows nE and of end-behavior rows nBE and the number of rows the frame needs (at least nrowsmin). */
void SaomChainPrepare(pointer(class SaomGraph scalar) rowvector Gall, real scalar P, class SaomModel scalar M, real scalar coev,
	class SaomBehaviorModel scalar Mbeh, pointer(real colvector) rowvector Behwaves, real scalar behmin, real scalar behmax,
	string scalar frname, string rowvector extranames, real scalar nrowsmin, real scalar nE, real scalar nBE)
{
	struct SaomNativeConfig scalar cfg
	struct SaomBehaviorNativeConfig scalar cfgB
	pointer(class SaomGraph scalar) rowvector Gstart
	pointer(real matrix) rowvector noev
	real matrix E, BE, t
	real colvector allb
	real scalar n, pd, w, junk, nrows, overallMean, i
	string scalar origframe
	string rowvector vn

	n = (*Gall[1]).n
	cfg = SaomNativeSetup(M)
	if (!cfg.eligible | !SaomNativeAvailable() | SaomNativePluginVersion() < 140) {
		errprintf("{p 0 2 2}this estimator needs the native plugin (a current build) and a model the plugin covers.{p_end}\n")
		exit(198)
	}
	Gstart = J(1, P, NULL)
	for (pd=1; pd<=P; pd++) Gstart[pd] = Gall[pd]
	BE = J(0, 3, 0)
	if (coev) {
		cfgB = SaomBehaviorNativeSetup(Mbeh)
		if (!cfgB.eligible | any(cfgB.fntype :!= 0)) {
			errprintf("{p 0 2 2}the behavior effects of this model are not available here (no native implementation, or endowment/creation effects).{p_end}\n")
			exit(198)
		}
		allb = *Behwaves[1]
		for (w=2; w<=cols(Behwaves); w++) allb = allb \ *Behwaves[w]
		overallMean = SaomBehCentre(allb)
		noev = J(1, P, NULL)
		SaomBatchSetup(Gstart, P, cfg, cfgB.termcodes, Behwaves, behmin, behmax, Mbeh.simMean, overallMean, 0, J(0, 3, 0), J(n, P, 0), 0, J(n, P, 1), cfgB.fntype, 0, J(0, 0, 0), noev)
		for (pd=1; pd<=P; pd++) BE = BE \ (J(n, 1, pd), (1::n), *Behwaves[pd+1])
	}
	else SaomBatchSetup(Gstart, P, cfg, J(1,0,0), J(1,0,NULL), 0, 0, 0, 0, 0, J(0,3,0), J(n,P,0), 0, J(n,P,1))
	E = J(0, 3, 0)
	for (pd=1; pd<=P; pd++) {
		t = (*Gall[pd+1]).all_ties()
		if (rows(t) > 0) E = E \ (J(rows(t), 1, pd), t[., 1..2])
	}
	nE = rows(E)
	nBE = rows(BE)
	nrows = max((nE, nBE, nrowsmin, 1))
	origframe = st_framecurrent()
	stata("capture frame drop " + frname)
	stata("frame create " + frname)
	st_framecurrent(frname)
	st_addobs(nrows)
	vn = ("e_pd", "e_i", "e_j", "b_pd", "b_i", "b_z", extranames)
	junk = st_addvar("double", vn)
	if (nE > 0) st_store((1::nE), ("e_pd", "e_i", "e_j"), E)
	if (nBE > 0) st_store((1::nBE), ("b_pd", "b_i", "b_z"), BE)
	st_framecurrent(origframe)
}

/* nwsaom bayes: the Bayesian sampler of the plugin (BAYESRUN). theta holds the network effects, then the behavior effects; rho0 and the rate arguments
   the network rates of the periods, then the behavior rates. The draws are stored in frame frname; returns their number. */
real scalar SaomBayesRun(pointer(class SaomGraph scalar) rowvector Gall, real scalar P, class SaomModel scalar M, real scalar coev,
	class SaomBehaviorModel scalar Mbeh, pointer(real colvector) rowvector Behwaves, real scalar behmin, real scalar behmax,
	real rowvector theta, real matrix Vprop, real rowvector rho0, real rowvector pmean, real rowvector psd,
	real rowvector ratepm, real rowvector ratepsd, real scalar pshape, real scalar prate, real rowvector rsd,
	real scalar nprewarm, real scalar nwarm, real scalar nmain, real scalar nrunmh, real scalar nimprove, real scalar nmh,
	real scalar nsampconst, real scalar nsamprates, real scalar seed, real scalar mult, real scalar targetmh, real scalar ratemode, real scalar geo,
	string scalar frname, string rowvector names)
{
	real matrix draws
	real scalar KT, NR, K, Kb, nout, nsave, nE, nBE, i, junk
	string scalar origframe, argstr
	string rowvector vn

	KT = cols(theta)
	NR = cols(rho0)
	Kb = (coev ? Mbeh.nparam() : 0)
	K = KT - Kb
	if (K != M.nparam()) {
		errprintf("{p 0 2 2}nwsaom bayes: the coefficient vector does not match the model.{p_end}\n")
		exit(198)
	}
	nsave = nmain
	nout = KT + NR + 2
	vn = "o" :+ strofreal(1..nout)
	SaomChainPrepare(Gall, P, M, coev, Mbeh, Behwaves, behmin, behmax, "__saom_bayes", vn, nsave, nE, nBE)
	argstr = "BAYESRUN|" + strofreal(nE) + " " + strofreal(nBE) + " " + strofreal(nprewarm) + " " + strofreal(nwarm) + " " + strofreal(nmain) + " " + strofreal(nrunmh) + " " + strofreal(nimprove) + " " + strofreal(nmh) + " " + strofreal(nsampconst) + " " + strofreal(nsamprates)
	argstr = argstr + " " + strofreal(seed, "%20.0f") + " " + strofreal(mult, "%20.10g") + " " + strofreal(targetmh, "%20.10g") + " " + strofreal(ratemode) + " " + strofreal(geo, "%20.10g")
	argstr = argstr + " " + strofreal(K) + " " + strofreal(Kb) + " " + strofreal(P)
	argstr = argstr + " " + invtokens(strofreal(theta, "%25.17g"))
	argstr = argstr + " " + invtokens(strofreal(pmean, "%25.17g"))
	argstr = argstr + " " + invtokens(strofreal(psd, "%25.17g"))
	argstr = argstr + " " + invtokens(strofreal(rho0, "%25.17g"))
	argstr = argstr + " " + invtokens(strofreal(ratepm, "%25.17g"))
	argstr = argstr + " " + invtokens(strofreal(ratepsd, "%25.17g"))
	argstr = argstr + " " + invtokens(J(1, NR, strofreal(pshape, "%25.17g")))
	argstr = argstr + " " + invtokens(J(1, NR, strofreal(prate, "%25.17g")))
	argstr = argstr + " " + invtokens(strofreal(rsd, "%25.17g"))
	for (i=1; i<=KT; i++) argstr = argstr + " " + invtokens(strofreal(Vprop[i, .], "%25.17g"))
	origframe = st_framecurrent()
	st_framecurrent("__saom_bayes")
	stata("capture program saomnativesim, plugin using(" + char(34) + SaomNativePluginPath() + char(34) + ")")
	stata("plugin call saomnativesim " + invtokens(st_varname(1..st_nvar())) + ", " + char(34) + argstr + char(34))
	nsave = st_numscalar("__saom_bayes_nsave")
	draws = (nsave > 0 ? st_data((1::nsave), (7..6+nout)) : J(0, nout, .))
	st_framecurrent(origframe)
	stata("capture frame drop __saom_bayes")
	stata("plugin call saomnativesim, " + char(34) + "BATCHCLEAN|" + char(34))
	stata("capture frame drop " + frname)
	stata("frame create " + frname)
	st_framecurrent(frname)
	st_addobs(rows(draws))
	junk = st_addvar("double", names)
	if (rows(draws) > 0) st_store((1::rows(draws)), names, draws)
	st_framecurrent(origframe)
	return(rows(draws))
}

/* nwsaom ..., ml: maximum likelihood estimation by the plugin (MLRUN) for the model of the last nwsaom fit. Returns a (KT+NR) x (3+KT+NR) matrix:
   the estimates (effects, then the rates of the periods: network, then behavior), the convergence t-ratios, the covariance matrix, the mean score of phase 3. */
real matrix SaomMLRun(pointer(class SaomGraph scalar) rowvector Gall, real scalar P, class SaomModel scalar M, real scalar coev,
	class SaomBehaviorModel scalar Mbeh, pointer(real colvector) rowvector Behwaves, real scalar behmin, real scalar behmax,
	real rowvector theta, real rowvector rho0, real scalar n1, real scalar nsub, real scalar n2start, real scalar n3,
	real scalar nmh, real scalar seed, real scalar mult, real scalar gain, real scalar geo)
{
	real matrix out
	real scalar KT, NR, KP, K, Kb, nE, nBE
	string scalar origframe, argstr
	string rowvector vn

	KT = cols(theta)
	NR = cols(rho0)
	KP = KT + NR
	Kb = (coev ? Mbeh.nparam() : 0)
	K = KT - Kb
	if (K != M.nparam()) {
		errprintf("nwsaom ml: the coefficient vector does not match the model.\n")
		exit(198)
	}
	vn = ("est", "tconv", "c" :+ strofreal(1..KP), "score")
	SaomChainPrepare(Gall, P, M, coev, Mbeh, Behwaves, behmin, behmax, "__saom_ml", vn, KP, nE, nBE)
	argstr = "MLRUN|" + strofreal(nE) + " " + strofreal(nBE) + " " + strofreal(n1) + " " + strofreal(nsub) + " " + strofreal(n2start) + " " + strofreal(n3) + " " + strofreal(nmh)
	argstr = argstr + " " + strofreal(seed, "%20.0f") + " " + strofreal(mult, "%20.10g") + " " + strofreal(gain, "%20.10g") + " " + strofreal(geo, "%20.10g") + " " + strofreal(K) + " " + strofreal(Kb) + " " + strofreal(P)
	argstr = argstr + " " + invtokens(strofreal(theta, "%25.17g")) + " " + invtokens(strofreal(rho0, "%25.17g"))
	origframe = st_framecurrent()
	st_framecurrent("__saom_ml")
	stata("capture program saomnativesim, plugin using(" + char(34) + SaomNativePluginPath() + char(34) + ")")
	stata("plugin call saomnativesim " + invtokens(st_varname(1..st_nvar())) + ", " + char(34) + argstr + char(34))
	out = st_data((1::KP), (7..9+KP))
	st_framecurrent(origframe)
	stata("capture frame drop __saom_ml")
	stata("plugin call saomnativesim, " + char(34) + "BATCHCLEAN|" + char(34))
	return(out)
}
/* the co-evolving behavior of a fit with groups restricted to group h in place (waves s+1..s+nW of the virtual chain, the actors of the group, the group's simMean,
   the rows of the behavior covariates); SaomGroupsBehEnd() puts the originals back */
void SaomGroupsBehBegin(real scalar h, real scalar s, real scalar nW) {
	external pointer(real colvector) rowvector __nwsaom_last_Behwaves
	external class SaomBehaviorModel scalar __nwsaom_last_Mbeh
	external transmorphic matrix __nwsaom_sub_Bw, __nwsaom_sub_Bsm, __nwsaom_sub_Bcov
	external real matrix __saom_behcov
	real colvector idx
	real matrix b
	pointer(real colvector) rowvector nb
	real scalar q
	idx = selectindex(SaomGroupsKept("groupid") :== h)
	__nwsaom_sub_Bw = __nwsaom_last_Behwaves
	__nwsaom_sub_Bsm = __nwsaom_last_Mbeh.simMean
	nb = J(1, nW, NULL)
	for (q=1; q<=nW; q++) nb[q] = &((*__nwsaom_last_Behwaves[s + q])[idx])
	__nwsaom_last_Behwaves = nb
	b = SaomGroupsKept("gbeh")
	if (rows(b) >= 2) __nwsaom_last_Mbeh.setsimmean(b[2, h])
	__nwsaom_sub_Bcov = __saom_behcov
	if (rows(__saom_behcov) == rows(SaomGroupsKept("groupid"))) __saom_behcov = __saom_behcov[idx, .]
}
void SaomGroupsBehEnd() {
	external pointer(real colvector) rowvector __nwsaom_last_Behwaves
	external class SaomBehaviorModel scalar __nwsaom_last_Mbeh
	external transmorphic matrix __nwsaom_sub_Bw, __nwsaom_sub_Bsm, __nwsaom_sub_Bcov
	external real matrix __saom_behcov
	if (findexternal("__nwsaom_sub_Bw") == NULL) return
	__nwsaom_last_Behwaves = __nwsaom_sub_Bw
	__nwsaom_last_Mbeh.setsimmean(__nwsaom_sub_Bsm)
	__saom_behcov = __nwsaom_sub_Bcov
	rmexternal("__nwsaom_sub_Bw")
	rmexternal("__nwsaom_sub_Bsm")
	rmexternal("__nwsaom_sub_Bcov")
}

/* the rate covariates (pooled-mean centred, as in the fit) of the actors of group h */
real matrix SaomGroupsRateCov(string scalar vars, real scalar center, real scalar h) {
	real colvector code
	code = SaomGroupsKept("groupid")
	return(SaomCovPrepMat(st_data(1::rows(code), vars), center)[selectindex(code :== h), .])
}
/* start-of-period presence of the actors of group h in its period pd, for the simulator (the activeStart rule of the fit) */
void SaomGroupsPresSet(real scalar h, real scalar pd) {
	external real matrix __nwsaom_last_present
	external real matrix __nwsaom_presentmat
	real colvector code, nw
	real scalar s, q
	code = SaomGroupsKept("groupid")
	nw = SaomGroupsKept("groupw")
	s = 0
	for (q=1; q<h; q++) s = s + rowsum(nw[q, .] :> 0) - 1
	__nwsaom_last_present = __nwsaom_presentmat[selectindex(code :== h), s + pd]
}
/* 3 x G: for every group the average degree over all its waves (RSiena's NetworkLongitudinalData::calculateProperties(), a property of the data object of the group), the average
   reciprocal degree, and RSiena's structmean (calcStructmean() of the group: sums over its waves 1 .. W-1); from the glued waves __nwsaom_last_Gwaves */
real matrix SaomGroupsNetConst(real colvector code, real colvector nw) {
	external pointer(class SaomGraph scalar) rowvector __nwsaom_last_Gwaves
	real matrix res, t
	real colvector d
	real scalar G, h, q, s, n, ties, rec, sma, smb, k, i
	G = rows(nw)
	res = J(3, G, 0)
	s = 0
	for (h=1; h<=G; h++) {
		n = sum(code :== h)
		ties = 0
		rec = 0
		sma = 0
		smb = 0
		for (q=1; q<=nw[h]; q++) {
			t = (*__nwsaom_last_Gwaves[s + q]).all_ties()
			if (rows(t) > 0) t = select(t, code[t[., 1]] :== h)
			ties = ties + rows(t)
			for (k=1; k<=rows(t); k++) rec = rec + (*__nwsaom_last_Gwaves[s + q]).has_edge(t[k, 2], t[k, 1])
			if (q < nw[h]) {
				d = J(rows(code), 1, 0)
				for (k=1; k<=rows(t); k++) d[t[k, 1]] = d[t[k, 1]] + 1
				d = select(d, code :== h)
				sma = sma + sum(2 :* d :* (n - 1 :- d))
				smb = smb + n * (n - 1) * (n - 2)
			}
		}
		res[1, h] = ties / (n * nw[h])
		res[2, h] = rec / (n * nw[h])
		res[3, h] = (smb > 0 ? sma / smb : 0)
		s = s + nw[h] - 1
	}
	return(res)
}
/* 1 when the term is an own-network effect of ownx()/instructeq (RegDg: name nat_<effect>, a dummy column that carries the data constants in its first three rows) */
real scalar SaomGroupsIsDg(pointer(class SaomTermData scalar) scalar tdp, string scalar nm) {
	if (substr(nm, 1, 4) != "nat_" | strpos(substr(nm, 5, .), "_") > 0) return(0)
	if (rows((*tdp).levels) != 2 | cols((*tdp).attr) != 1) return(0)
	if (rows((*tdp).attr) < 4) return(0)
	return(all((*tdp).attr[4::rows((*tdp).attr)] :== 0) & (*tdp).levels[1] >= 260 & (*tdp).levels[2] == 0)
}
/* joinat()/leaveat() in groups: the times are on the time scale of the waves of the actor's own group (wave c of the group = time c). Sets the presence
   at the original waves (__nwsaom_presentmat, n x W; entries of waves a group does not use stay 1) and stores the events of the virtual periods in
   __ns_gtev (virtual period, time in the period, actor, 1 join / 2 leave); SaomGroupsTimedApply() turns them into the externals the estimators read. */
void SaomGroupsTimed(real scalar W, string scalar jv, string scalar lv) {
	real colvector code, nw, join, leave, idx
	real matrix wl, pmo, ev
	pointer(real matrix) scalar pp, pe
	real scalar n, G, h, s, i, c, j, l, per, tm, Wh
	code = SaomGroupsId()
	nw = SaomGroupsNW()
	wl = SaomGroupsWL()
	n = rows(code)
	G = rows(nw)
	join = (jv != "" ? st_data(1::n, jv) : J(n, 1, .))
	leave = (lv != "" ? st_data(1::n, lv) : J(n, 1, .))
	pmo = J(n, W, 1)
	ev = J(0, 4, 0)
	s = 0
	for (h=1; h<=G; h++) {
		Wh = nw[h]
		idx = selectindex(code :== h)
		for (c=1; c<=rows(idx); c++) {
			i = idx[c]
			j = (join[i] >= . ? 1 : join[i])
			l = (leave[i] >= . ? Wh : leave[i])
			if (j < 1 | l > Wh | j > l) {
				errprintf("{p 0 2 2}joinat()/leaveat(): actor %g has the times %g and %g; they must satisfy 1 <= joinat <= leaveat <= %g (the number of waves of its group){p_end}\n", i, j, l, Wh)
				exit(198)
			}
			if (ceil(j) > trunc(l)) {
				errprintf("{p 0 2 2}joinat()/leaveat(): actor %g (times %g and %g) is not active at any observation of its group; RSiena requires every interval to contain a wave{p_end}\n", i, j, l)
				exit(198)
			}
			for (per=1; per<=Wh; per++) pmo[i, wl[h, per]] = (ceil(j) <= per & per <= trunc(l))
			if (j > 1) {
				per = trunc(j)
				tm = j - per
				if (tm > 1e-10) ev = ev \ (s + per, tm, i, 1)
			}
			if (l < Wh) {
				per = trunc(l)
				tm = l - per
				if (tm > 1e-10) ev = ev \ (s + per, tm, i, 2)
			}
		}
		s = s + Wh - 1
	}
	if (rows(ev) > 0) ev = sort(ev, (1, 2))
	rmexternal("__nwsaom_presentmat")
	pp = crexternal("__nwsaom_presentmat")
	*pp = pmo
	rmexternal("__ns_gtev")
	pe = crexternal("__ns_gtev")
	*pe = ev
}
void SaomGroupsTimedApply() {
	pointer(real matrix) scalar pp, pc, pe, pg
	pp = findexternal("__nwsaom_presentmat")
	pg = findexternal("__ns_gtev")
	rmexternal("__nwsaom_compstart")
	rmexternal("__nwsaom_compev")
	pc = crexternal("__nwsaom_compstart")
	*pc = (*pp)[., 1..(cols(*pp) - 1)]
	pe = crexternal("__nwsaom_compev")
	*pe = (pg == NULL ? J(0, 4, 0) : *pg)
	rmexternal("__ns_gtev")
}
end
do unw_saom_struct.do
