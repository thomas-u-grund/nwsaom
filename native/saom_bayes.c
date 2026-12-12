/*
 * Copyright (C) 2026 Thomas U. Grund
 * This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
 * nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
 * Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
 * that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
 * or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
 */
/* ===================================================================
   saom_bayes.c -- the chain machinery shared by the Bayesian sampler (nwsaom bayes) and the maximum likelihood
   estimator (nwsaom, ml; saom_ml.c). #included by saom_sim.c (just before stata_call()), so it is compiled into the same
   plugin and uses its model_t / graph_t / effect evaluators directly.

   Model: one directed one-mode network and optionally one co-evolving behavior, a constant rate per period and variable,
   the objective-function effects the plugin evaluates. Between two waves the unobserved sequence of ministeps
   c = ((k_1,i_1,j_1),...,(k_R,i_R,j_R)) has the density (Snijders, Koskinen & Schweinberger 2010, eq. 15-16; for two
   dependent variables the rate of the variable of every ministep enters)
       pi(c | theta, rho) = exp(-n sum_w rho_w) / R! * prod_r rho_{w_r} p_{w_r,i_r}(j_r | state before ministep r; theta).
   A ministep is a network ministep (k=0: actor i considers the tie to j; j = i: no change, "diagonal") or a behavior
   ministep (k=1: actor i changes its behavior by d = j in {-1,0,+1}; d = 0: diagonal).

   The Metropolis-Hastings steps on the chain are RSiena's maximum-likelihood chain moves (insert / cancel a diagonal
   ministep, permute, insert-permute and delete-permute of a consecutive cancelling pair; probabilities 0.05, 0.05, 0.2, 0.3, 0.3,
   the rest are the missing-data moves of RSiena, which do nothing without missing data), written from the description in the
   Siena algorithms document (chapters 9, 10); the acceptance probabilities were derived from the proposal densities
   and checked against exact enumeration. The Bayesian schedule follows multiSiena's multi_siena for one group.
   =================================================================== */

#ifndef SAOM_BAYES_C_INCLUDED
#define SAOM_BAYES_C_INCLUDED

typedef struct {
	long R, cap;
	int *ei, *ej;
	signed char *ek;		/* 0 network ministep, 1 behavior ministep */
	double *lp;			/* log p of the choice of each ministep under the current effects (without the rate) */
	size_t *off;			/* offset of the change statistics of each ministep in the cache */
} bchain_t;

typedef struct {
	graph_t g[MAXNETS];		/* the network of every dependent network variable (one for a single network) */
	double *bv, *behc;		/* the behavior (1..n) and the centred behavior; NULL without a behavior */
	double bom;			/* the overall mean of the behavior of this period (RSiena keeps it per group: protocol 417) */
} bstate_t;

/* missing data (protocol 350): per period the options (network dyads, behavior actors) missing at the start and at the end of the period. The start
   values of the options missing at the start are part of the chain (RSiena's prior: independent, the observed distribution of the start wave); the
   end values of the options missing at the end are free. sd: the current departure of the imputed start value from the one in the data (network 0/1,
   behavior difference); sbase: the imputed start value in the data. */
typedef struct {
	long ns, ne;
	int *sk, *si, *sj, *ek, *ei, *ej;
	long *ekey;
	int *sd;
	double *sbase;
} bmisp_t;
#define BMISS_FOFF 512
#define BMISS_FN 1024
static bmisp_t g_miss[64];
static int g_miss_on = 0;
static double g_miss_dens[MAXNETS][64];
static double *g_miss_freq[64];
static void miss_free(void) {
	int pd;
	for (pd = 0; pd < 64; pd++) {
		free(g_miss[pd].sk); free(g_miss[pd].si); free(g_miss[pd].sj); free(g_miss[pd].ek); free(g_miss[pd].ei); free(g_miss[pd].ej); free(g_miss[pd].ekey); free(g_miss[pd].sd); free(g_miss[pd].sbase);
		memset(&g_miss[pd], 0, sizeof(bmisp_t));
		free(g_miss_freq[pd]); g_miss_freq[pd] = NULL;
	}
	g_miss_on = 0;
}

typedef struct {
	const model_t *M;		/* the model of the first network (behavior terms, actor count) */
	int nnet, useavail;		/* number of dependent networks (several: nwsaom multinet); alternatives restricted (allowOnly, constraints between networks) */
	const model_t *Mn[MAXNETS];	/* the model of network w */
	const model_t *Mp[MAXNETS];	/* ... in the period set by bset_period() (the per-period copy that carries the allowOnly flag) */
	long Kn[MAXNETS], koff[MAXNETS], kst[MAXNETS];	/* effects of network w, their offset in the coefficient vector, the stride of its rows in the cache (Kn, +1 with useavail) */
	long n, K, Kb, KT, nper, nvar;	/* network effects (all networks), behavior effects, their sum, periods, dependent variables (networks, then the behavior) */
	simparams_t Pn[MAXNETS];
	double *availbuf;
	const double *lastav;		/* the availability of the alternatives of the last beval_net() call (NULL: all) */
	double *tt, *c3, *chg, *u;
	unsigned char *ijx;
	double chgD[MAXBEHTERMS], chgU[MAXBEHTERMS];
	int hasD, hasU;
	double *attrs[MAXNETS][MAXATTR + 2];
	rng_t rng;
	bchain_t *ch;
	double *rho;			/* rate of variable w in period pd: rho[w * nper + pd] */
	double *c0;			/* current permutation length per period (RSiena: 20, bounded by 2 and 40, adaptive) */
	int adaptc0;
	bstate_t *st;			/* a persistent state per period at position ppos (the state before ministep ppos) */
	long *ppos;
	int *pvalid;
	double *cache;			/* change statistics of every ministep */
	size_t cachecap;
	int *tei, *tej;			/* work buffers */
	signed char *tek;
	double *tlp;
	long tcap;
	long *hk;
	int *hv, *nxt;
	long hcap;
	long *pl;
	long plcap;
	double *zend;			/* behavior at the end of each period, zend[pd * n + (i-1)] */
	double geo;			/* msb of an inserted pair: truncated geometric offset with this ratio (0: uniform, RSiena) */
	bmisp_t *mp;			/* missing data per period (NULL: none) */
	int twomode;			/* a two-mode network (protocol 351): the egos are the actors (egos[0..ne-1]) and the alternatives of an actor are the events (availability) */
	long ne;			/* the number of egos of the network variables (n, or the number of actors of a two-mode network) */
	int *egos;
	/* protocol 380 (joint estimation of several groups, RSiena sienaGroupCreate): in the glued chain of virtual waves only the actors of the
	   group of a period act and have alternatives in it; ego choice, the number of actors in the rate density and the alternatives follow the group */
	int grp;			/* 1: groups */
	long *pna, **pact;		/* per period: the number of actors of its group and their indices (ascending) */
	const double *gv;		/* the group code of every actor (1..n) */
	/* protocol 490 (structural zeros and ones, RSiena's codes 10 and 11, in the maximum likelihood and Bayesian chain): the dyads fixed in a period are not among the
	   alternatives (the availability of the cache) and an actor with no free alternative has rate 0 (RSiena: NetworkVariable::canMakeChange()): the egos of the network
	   ministeps of period pd are eact[pd][0..enea[pd]-1] (set only when some actor of some period cannot act; behavior ministeps keep all n actors) */
	int pel;
	long *enea, **eact;
} bctx_t;

/* protocol 380: the group code of the group that acts in each period, sent by CHAINGRP|P g_1 ... g_P before BAYESRUN / MLRUN; consumed by bctx_open() */
static long *b_grp_req = NULL;
static long b_grp_nreq = 0;
/* protocol 480: groups with a two-mode network: an event (a node with no free alternative) is never an ego of the chain */
/* the egos of a two-mode chain are drawn from the list of all actors, except with groups (then from the actors of the period's group) */
#define B_TMEGO(B) ((B)->twomode && !(B)->grp)
#define GRP_NOEGO(M, a, n) ((M)->nstruct > 0 && (M)->struct_off && (M)->struct_off[(a) + 1] - (M)->struct_off[(a)] >= (n) - 1)
static long bna(const bctx_t *B, long pd) { return B->grp ? B->pna[pd] : B->n; }

static double b_unif(bctx_t *B) {
	double u = rng_unif(&B->rng);
	return u > 0.0 ? u : 1e-300;
}
static double b_norm(bctx_t *B) {
	double u1 = b_unif(B), u2 = rng_unif(&B->rng);
	return sqrt(-2.0 * log(u1)) * cos(6.283185307179586 * u2);
}
static double b_gamma(bctx_t *B, double a) {		/* Gamma(a, 1), Marsaglia-Tsang */
	double d, c, x, v, u;
	if (a < 1.0) return b_gamma(B, a + 1.0) * pow(b_unif(B), 1.0 / a);
	d = a - 1.0 / 3.0;
	c = 1.0 / sqrt(9.0 * d);
	for (;;) {
		do { x = b_norm(B); v = 1.0 + c * x; } while (v <= 0.0);
		v = v * v * v;
		u = b_unif(B);
		if (u < 1.0 - 0.0331 * x * x * x * x) return d * v;
		if (log(u) < 0.5 * x * x + d * (1.0 - v + log(v))) return d * v;
	}
}
static long b_randint(bctx_t *B, long m) {		/* 0 .. m-1 */
	long v = (long)(rng_unif(&B->rng) * (double)m);
	return v >= m ? m - 1 : v;
}

static long bego(bctx_t *B, long pd) { return B->grp ? B->pact[pd][b_randint(B, B->pna[pd])] : 1 + b_randint(B, B->n); }
/* the number of egos / a random ego of a ministep of dependent variable k (0 .. nnet-1 networks, then the behavior) in period pd */
static long bnev(const bctx_t *B, long pd, int k) { return B_TMEGO(B) ? B->ne : (B->pel && k < B->nnet ? B->enea[pd] : bna(B, pd)); }
static long begov(bctx_t *B, long pd, int k) {
	if (B_TMEGO(B)) return B->egos[b_randint(B, B->ne)];
	if (B->pel && k < B->nnet) return B->eact[pd][b_randint(B, B->enea[pd])];
	return bego(B, pd);
}

static void bchain_ensure(bchain_t *c, long need) {
	if (need <= c->cap) return;
	c->cap = c->cap ? c->cap * 2 : 64;
	if (c->cap < need) c->cap = need;
	c->ei = (int *)realloc(c->ei, (size_t)c->cap * sizeof(int));
	c->ej = (int *)realloc(c->ej, (size_t)c->cap * sizeof(int));
	c->ek = (signed char *)realloc(c->ek, (size_t)c->cap * sizeof(signed char));
	c->lp = (double *)realloc(c->lp, (size_t)c->cap * sizeof(double));
	c->off = (size_t *)realloc(c->off, (size_t)c->cap * sizeof(size_t));
}
static void bwork_ensure(bctx_t *B, long need) {
	if (need <= B->tcap) return;
	B->tcap = B->tcap ? B->tcap * 2 : 128;
	if (B->tcap < need) B->tcap = need;
	B->tei = (int *)realloc(B->tei, (size_t)B->tcap * sizeof(int));
	B->tej = (int *)realloc(B->tej, (size_t)B->tcap * sizeof(int));
	B->tek = (signed char *)realloc(B->tek, (size_t)B->tcap * sizeof(signed char));
	B->tlp = (double *)realloc(B->tlp, (size_t)B->tcap * sizeof(double));
	B->nxt = (int *)realloc(B->nxt, (size_t)B->tcap * sizeof(int));
}

static double bne(const bctx_t *B, long w) { return (double)(w < B->nnet ? B->ne : B->n); }		/* the number of egos of dependent variable w */
static double bnep(const bctx_t *B, long pd, long w) { return B->grp ? (double)bna(B, pd) : ((B->pel && w < B->nnet) ? (double)B->enea[pd] : bne(B, w)); }		/* the number of egos of variable w in period pd */
static int b_isdiag(const bctx_t *B, int k, long i, long j) { return k < B->nnet ? (i == j) : (j == 0); }
static double bsumrho(const bctx_t *B, long pd) { long w; double s = 0.0; for (w = 0; w < B->nvar; w++) s += B->rho[w * B->nper + pd]; return s; }
static batch_state_t *bbs(const bctx_t *B, int net) { return B->nnet > 1 ? &batch_states[net] : batch_cur; }

/* ---- evaluation of the choice probabilities ------------------------------------------ */
static int b_nnet_req = 1;		/* MNBAYESRUN / MNMLRUN: the number of dependent networks of the next run */
static batch_state_t *bbs_n(int nnet, int net) { return nnet > 1 ? &batch_states[net] : batch_cur; }
static void bset_period(bctx_t *B, long pd) {
	const model_t *M = B->M;
	long k;
	int jc, net;
	for (net = 0; net < B->nnet; net++) {
		batch_state_t *bs = bbs(B, net);
		const period_t *PDn = &bs->per[pd];
		const model_t *Mn = B->Mn[net];
		B->Mp[net] = bs->Mpd ? &bs->Mpd[pd] : Mn;
		for (k = 0; k < Mn->nattr; k++) B->attrs[net][k] = PDn->xattr[k] ? PDn->xattr[k] : Mn->attrs[k];
		B->attrs[net][Mn->nattr] = NULL;
		B->attrs[net][Mn->nattr + 1] = NULL;
	}
	{
		const period_t *PD = &bbs(B, 0)->per[pd];
		for (jc = 0; jc < SAOM_NBCOV; jc++) saom_tl_cov[jc] = PD->bcov[jc];
		for (jc = 0; jc < 8; jc++) saom_tl_bdy[jc] = PD->bdy[jc];
		saom_tl_beh0 = PD->beh0;
	}
	saom_tl_behscale = (M->behrange > 0.0) ? 1.0 / M->behrange : 1.0;
	saom_tl_behvar = B->Mp[0]->behVariance;		/* per group with groups() */
	saom_tl_g0 = NULL;
	if (B->nnet > 1) saom_behsim_range = (M->behrange > 0.0) ? M->behrange : 1.0;
}

/* the alternatives of `actor' in network `net' in the state st: NULL when every alternative is allowed, else B->availbuf (1 allowed, 0 not): RSiena's constraints
   between two networks (higher, disjoint, atLeastOne) and allowOnly (uponly / downonly) of the period, as simulate_period_mn() applies them */
static const double *bavail(bctx_t *B, bstate_t *st, int net, long actor) {
	const model_t *M = B->Mp[net];
	long n = B->n, j;
	int cs = 0, co = 0, dis = 0, alo = 0, o = 0, con = 0;
	int tmego = 0;
	if (!B->useavail) return NULL;
	tmego = ((B->twomode || M->sflag) && M->nstruct > 0 && M->struct_off && M->struct_off[actor + 1] > M->struct_off[actor]);		/* a two-mode network, or the fixed dyads of the codes 10 and 11 (protocol 490) */
	if (B->nnet == 2 && (mn_con01 | mn_con10)) { o = 1 - net; cs = (net == 0) ? mn_con01 : mn_con10; co = (net == 0) ? mn_con10 : mn_con01; dis = (cs | co) & 2; alo = (cs | co) & 4; con = 1; }
	if (!con && !M->updown && !tmego && !B->grp) return NULL;
	for (j = 1; j <= n; j++) B->availbuf[j] = tmego ? 0.0 : 1.0;
	if (tmego) { long q; for (q = M->fr_off[actor]; q < M->fr_off[actor + 1]; q++) B->availbuf[M->fr_j[q]] = 1.0; }
	for (j = 1; j <= n; j++) {
		int tie, ok = 1;
		if (j == actor) continue;
		if (B->grp && B->gv[j] != B->gv[actor]) { B->availbuf[j] = 0.0; continue; }	/* groups: only the other actors of the ego's own group are alternatives */
		tie = has_edge(&st->g[net], actor, j) != 0;
		if (con) {
			int to = has_edge(&st->g[o], actor, j) != 0;
			if (tie) { if ((cs & 1) && to) ok = 0; if (alo && !to) ok = 0; }
			else { if ((co & 1) && !to) ok = 0; if (dis && to) ok = 0; }
		}
		if (M->updown && ((M->updown == 1 && tie) || (M->updown == 2 && !tie))) ok = 0;
		if (!ok) B->availbuf[j] = 0.0;
	}
	return B->availbuf;
}

/* log of the normalising sum over all alternatives of a network ministep of `actor' (the diagonal has utility 0); fills B->u, B->chg */
static double beval_net(bctx_t *B, bstate_t *st, int net, long actor) {
	const model_t *M = B->Mp[net];
	long n = B->n, j;
	double maxu, s;
	const double *av;
	if (B->nnet > 1) {
		saom_tl_xg = &st->g[(net + 1) % B->nnet];
		B->attrs[net][M->nattr] = (st->bv && M->has_behsim) ? st->bv : NULL;
		B->attrs[net][M->nattr + 1] = st->bv ? st->behc : NULL;
	}
	else if (st->bv) { B->attrs[net][M->nattr] = st->bv; B->attrs[net][M->nattr + 1] = st->behc; }
	av = bavail(B, st, net, actor);
	B->lastav = av;
	if (M->need_transtrip) { memset(B->tt, 0, (size_t)(n + 1) * sizeof(double)); batch_otp_plus_osp(&st->g[net], actor, B->tt); }
	if (M->need_cycle3) { memset(B->c3, 0, (size_t)(n + 1) * sizeof(double)); batch_otp_reverse(&st->g[net], actor, B->c3); }
	maxu = eval_network_alternatives(M, &B->Pn[net], &st->g[net], B->attrs[net], actor, av, B->tt, B->c3, B->chg, B->u, B->ijx);
	s = exp(-maxu);
	for (j = 1; j <= n; j++) { if (j == actor) continue; if (av && av[j] == 0.0) continue; s += exp(B->u[j] - maxu); }
	return maxu + log(s);
}
/* the behavior alternatives of `actor': fills B->chgD/chgU/hasD/hasU and returns log(1 + exp(uD) + exp(uU)) (available alternatives), uD/uU in *uD, *uU */
static double beval_beh(bctx_t *B, bstate_t *st, long actor, double *uD, double *uU) {
	const model_t *M = B->Mp[0];		/* the model of the period: the behavior constants (mean, similarity mean, variance) are per group */
	double cur = st->bv[actor], maxu = 0.0, s;
	long k;
	B->hasD = (cur > M->behminval) && B->Mp[0]->behud != 1; B->hasU = (cur < M->behmaxval) && B->Mp[0]->behud != 2;		/* allowOnly of the behavior in this period */
	*uD = 0.0; *uU = 0.0;
	if (B->nnet > 1) {
		if (B->hasD) { mn_beh_change_all(st->g, st->bv, M, actor, -1.0, B->chgD); for (k = 0; k < B->Kb; k++) *uD += B->Pn[0].thetaBeh[k] * B->chgD[k]; }
		else for (k = 0; k < B->Kb; k++) B->chgD[k] = 0.0;
		if (B->hasU) { mn_beh_change_all(st->g, st->bv, M, actor, 1.0, B->chgU); for (k = 0; k < B->Kb; k++) *uU += B->Pn[0].thetaBeh[k] * B->chgU[k]; }
		else for (k = 0; k < B->Kb; k++) B->chgU[k] = 0.0;
	}
	else {
		if (B->hasD) for (k = 0; k < B->Kb; k++) { B->chgD[k] = saom_beh_change_term(&st->g[0], st->bv, M->behtermcodes[k], M->behOverallMean, M->behrange, M->behSimMean, actor, -1.0); *uD += B->Pn[0].thetaBeh[k] * B->chgD[k]; }
		else for (k = 0; k < B->Kb; k++) B->chgD[k] = 0.0;
		if (B->hasU) for (k = 0; k < B->Kb; k++) { B->chgU[k] = saom_beh_change_term(&st->g[0], st->bv, M->behtermcodes[k], M->behOverallMean, M->behrange, M->behSimMean, actor, 1.0); *uU += B->Pn[0].thetaBeh[k] * B->chgU[k]; }
		else for (k = 0; k < B->Kb; k++) B->chgU[k] = 0.0;
	}
	if (B->hasD && *uD > maxu) maxu = *uD;
	if (B->hasU && *uU > maxu) maxu = *uU;
	s = exp(-maxu);
	if (B->hasD) s += exp(*uD - maxu);
	if (B->hasU) s += exp(*uU - maxu);
	return maxu + log(s);
}
static int bstep_valid(bctx_t *B, bstate_t *st, int k, long i, long j) {
	if (k < B->nnet) {
		const double *av;
		if (i == j || !B->useavail) return 1;
		av = bavail(B, st, k, i);
		return av == NULL || av[j] != 0.0;
	}
	if (j == 0) return 1;
	return j < 0 ? (st->bv[i] > B->M->behminval && B->Mp[0]->behud != 1) : (st->bv[i] < B->M->behmaxval && B->Mp[0]->behud != 2);
}
/* log probability of the choice of a ministep (the step must be valid) */
static double bstep_lp(bctx_t *B, bstate_t *st, int k, long i, long j) {
	if (k < B->nnet) {
		double lz = beval_net(B, st, k, i);
		return (j == i ? 0.0 : B->u[j]) - lz;
	}
	else {
		double uD, uU, lz = beval_beh(B, st, i, &uD, &uU);
		return (j == 0 ? 0.0 : (j < 0 ? uD : uU)) - lz;
	}
}

/* ---- the persistent state of a period -------------------------------------------------- */
static void bapply(bctx_t *B, bstate_t *st, int k, long i, long j) {		/* toggling / adding is its own inverse for the network; sign via j for the behavior */
	if (k < B->nnet) { if (i != j) { toggle(&st->g[k], i, j); if (B->Pn[k].symtype == 4) toggle(&st->g[k], j, i); } }		/* a non-directed network (the forcing model of RSiena, modelType 2): the chosen tie changes in both directions */
	else if (j != 0) { st->bv[i] += (double)j; st->behc[i] = st->bv[i] - st->bom; }
}
static void bunapply(bctx_t *B, bstate_t *st, int k, long i, long j) { if (k < B->nnet) bapply(B, st, k, i, j); else bapply(B, st, k, i, -j); }

static void bbuild_state(bctx_t *B, long pd, bstate_t *st) {
	const period_t *PD = &bbs(B, 0)->per[pd];
	long r, n = B->n;
	int net;
	for (net = 0; net < B->nnet; net++) {
		const period_t *PDn = &bbs(B, net)->per[pd];
		graph_init(&st->g[net], n, B->nnet > 1 ? 1 : B->M->need_adj, PDn->nties);
		if (B->grp) st->g[net].grpn = B->Mp[net]->grpn;		/* groups: the statistics that contain the number of actors use the size of the actor's group */
		for (r = 0; r < PDn->nties; r++) toggle(&st->g[net], PDn->ti[r], PDn->tj[r]);
	}
	st->bom = bbs(B, 0)->Mpd ? bbs(B, 0)->Mpd[pd].behOverallMean : B->M->behOverallMean;
	if (B->Kb > 0) {
		st->bv = (double *)malloc((size_t)(n + 1) * sizeof(double));
		st->behc = (double *)calloc((size_t)(n + 1), sizeof(double));
		memcpy(st->bv, PD->beh0, (size_t)(n + 1) * sizeof(double));
		for (r = 1; r <= n; r++) st->behc[r] = st->bv[r] - st->bom;
	}
	else { st->bv = NULL; st->behc = NULL; }
	if (B->mp) {		/* the current imputed start values of the options missing at the start */
		const bmisp_t *m = &B->mp[pd];
		for (r = 0; r < m->ns; r++) {
			if (!m->sd[r]) continue;
			if (m->sk[r] < B->nnet) toggle(&st->g[m->sk[r]], m->si[r], m->sj[r]);
			else if (st->bv) { st->bv[m->si[r]] += (double)m->sd[r]; st->behc[m->si[r]] = st->bv[m->si[r]] - st->bom; }
		}
	}
}
static void bfree_state(bctx_t *B, bstate_t *st) { int net; for (net = 0; net < B->nnet; net++) graph_free(&st->g[net]); free(st->bv); free(st->behc); st->bv = st->behc = NULL; }
/* the persistent state of period pd, moved to the state before ministep pos */
static bstate_t *bgoto(bctx_t *B, long pd, long pos) {
	bchain_t *c = &B->ch[pd];
	bstate_t *st = &B->st[pd];
	long r;
	bset_period(B, pd);
	if (!B->pvalid[pd] || (pos < B->ppos[pd] && B->ppos[pd] - pos > pos)) {
		if (B->pvalid[pd]) bfree_state(B, st);
		bbuild_state(B, pd, st);
		B->ppos[pd] = 0;
		B->pvalid[pd] = 1;
	}
	if (pos > B->ppos[pd]) { for (r = B->ppos[pd]; r < pos; r++) bapply(B, st, c->ek[r], c->ei[r], c->ej[r]); }
	else { for (r = B->ppos[pd] - 1; r >= pos; r--) bunapply(B, st, c->ek[r], c->ei[r], c->ej[r]); }
	B->ppos[pd] = pos;
	return st;
}
static void binvalidate(bctx_t *B, long pd) {
	if (B->pvalid[pd]) { bfree_state(B, &B->st[pd]); B->pvalid[pd] = 0; }
}

/* ---- chain moves --------------------------------------------------------------- */
typedef struct { double tried[9], acc[9]; } bmoves_t;	/* 0 diagonal insert, 1 diagonal cancel, 2 permute, 3 insert-permute, 4 delete-permute, 5 insert / 6 delete a ministep of an option missing at the end, 7 insert / 8 delete a ministep with a change of the missing start value */

/* the option of a ministep (for the consecutive cancelling pairs and the permuted blocks): a network tie (i,j), the behavior of an actor; -1 for a network diagonal */
static long bkey(const bctx_t *B, int k, long i, long j) {
	if (k < B->nnet) return (i == j) ? -1 : (long)k * (B->n + 1) * (B->n + 1) + i * (B->n + 1) + j;
	return (long)B->nnet * (B->n + 1) * (B->n + 1) + i;
}

/* the next ministep of the same option for every ministep (-1: none); returns the number of consecutive cancelling pairs: a non-diagonal
   ministep whose next ministep of the option exists, is not the next ministep of the chain and (behavior) changes the behavior the other way */
static long bccp(bctx_t *B, const signed char *ek, const int *ei, const int *ej, long R, int collect) {
	long cap = 16, r, cnt = 0;
	while (cap < 2 * (R + 1)) cap *= 2;
	if (cap > B->hcap) {
		B->hcap = cap;
		B->hk = (long *)realloc(B->hk, (size_t)cap * sizeof(long));
		B->hv = (int *)realloc(B->hv, (size_t)cap * sizeof(int));
	}
	{ long q; for (q = 0; q < cap; q++) B->hk[q] = -1; }
	if (collect && 2 * (R + 1) > B->plcap) { B->plcap = 2 * (R + 1) + 64; B->pl = (long *)realloc(B->pl, (size_t)B->plcap * sizeof(long)); }
	for (r = R - 1; r >= 0; r--) {
		long key = bkey(B, ek[r], ei[r], ej[r]), h;
		B->nxt[r] = -1;
		if (key < 0) continue;
		h = (key * 2654435761L) & (cap - 1);
		while (B->hk[h] != -1 && B->hk[h] != key) h = (h + 1) & (cap - 1);
		if (B->hk[h] == key) B->nxt[r] = B->hv[h];
		B->hk[h] = key; B->hv[h] = (int)r;
		if (!b_isdiag(B, ek[r], ei[r], ej[r]) && B->nxt[r] >= 0 && B->nxt[r] != r + 1 && (ek[r] < B->nnet || ej[r] == -ej[B->nxt[r]])) {
			if (collect) { B->pl[2 * cnt] = r; B->pl[2 * cnt + 1] = B->nxt[r]; }
			cnt++;
		}
	}
	return cnt;
}

/* RSiena's rule for the length of a permuted block: if two ministeps of the same option occur in the block, only the ministeps before the first
   repeated one are permuted */
static long btrunc(const bctx_t *B, const signed char *ek, const int *ei, const int *ej, long start, long len, long c) {
	long a, b;
	for (b = 1; b < len; b++) {
		long kb = bkey(B, ek[start + b], ei[start + b], ej[start + b]);
		if (kb < 0) continue;
		for (a = 0; a < b; a++) if (bkey(B, ek[start + a], ei[start + a], ej[start + a]) == kb) return (c < b - 1) ? c : b - 1;
	}
	return c;
}
static void bshuffle(bctx_t *B, int *a, long c) {		/* random permutation of 0..c-1 into a */
	long i;
	for (i = 0; i < c; i++) a[i] = (int)i;
	for (i = c - 1; i > 0; i--) { long j = b_randint(B, i + 1); int t = a[i]; a[i] = a[j]; a[j] = t; }
}
static void bc0update(bctx_t *B, long pd, long cused, int accept) {
	double c0 = B->c0[pd];
	if (!B->adaptc0 || cused != (long)c0) return;
	c0 += accept ? 0.5 : -0.5;
	if (c0 > 40.0) c0 = 40.0;
	if (c0 < 2.0) c0 = 2.0;
	B->c0[pd] = c0;
}
/* offset o in 1..CL of the second ministep of an inserted pair: uniform (RSiena) or truncated geometric; *lw = -log(probability of o) */
static long bpickoffset(bctx_t *B, long CL, double *lw) {
	double g = B->geo;
	if (g <= 0.0 || g >= 1.0 || CL <= 1) { *lw = log((double)CL); return 1 + b_randint(B, CL); }
	{
		double gc = pow(g, (double)CL), u = b_unif(B), W = (1.0 - gc) / (1.0 - g);
		long o = 1 + (long)floor(log(1.0 - u * (1.0 - gc)) / log(g));
		if (o > CL) o = CL;
		if (o < 1) o = 1;
		*lw = log(W) - (double)(o - 1) * log(g);
		return o;
	}
}
static double blwoffset(const bctx_t *B, long CL, long o) {		/* -log(probability of offset o) */
	double g = B->geo;
	if (g <= 0.0 || g >= 1.0 || CL <= 1) return log((double)CL);
	return log((1.0 - pow(g, (double)CL)) / (1.0 - g)) - (double)(o - 1) * log(g);
}
static int bpickvar(bctx_t *B, long pd) {		/* the dependent variable of a proposed ministep, in proportion to the rates */
	long w;
	double u, cum = 0.0;
	if (B->nvar == 1) return 0;
	u = rng_unif(&B->rng) * bsumrho(B, pd);
	for (w = 0; w < B->nvar - 1; w++) { cum += B->rho[w * B->nper + pd]; if (u < cum) return (int)w; }
	return (int)(B->nvar - 1);
}

static void bmove_diag(bctx_t *B, long pd, bmoves_t *mv, int insert) {
	bchain_t *c = &B->ch[pd];
	long R = c->R, D = 0, r;
	double srho = bsumrho(B, pd);
	for (r = 0; r < R; r++) if (b_isdiag(B, c->ek[r], c->ei[r], c->ej[r])) D++;
	if (insert) {
		long g = b_randint(B, R + 1), i;
		int k;
		bstate_t *st;
		double lp, la;
		if (B->pel) { k = bpickvar(B, pd); i = begov(B, pd, k); }		/* the egos depend on the variable (protocol 490) */
		else { i = begov(B, pd, 0); k = bpickvar(B, pd); }
		st = bgoto(B, pd, g);
		lp = bstep_lp(B, st, k, i, k < B->nnet ? i : 0);
		la = lp + log((double)bnev(B, pd, k)) + log(srho) - log((double)(D + 1));
		mv->tried[0] += 1.0;
		if (log(b_unif(B)) < la) {
			bchain_ensure(c, R + 1);
			memmove(c->ei + g + 1, c->ei + g, (size_t)(R - g) * sizeof(int));
			memmove(c->ej + g + 1, c->ej + g, (size_t)(R - g) * sizeof(int));
			memmove(c->ek + g + 1, c->ek + g, (size_t)(R - g) * sizeof(signed char));
			memmove(c->lp + g + 1, c->lp + g, (size_t)(R - g) * sizeof(double));
			c->ei[g] = (int)i; c->ej[g] = (int)(k < B->nnet ? i : 0); c->ek[g] = (signed char)k; c->lp[g] = lp;
			c->R = R + 1;
			mv->acc[0] += 1.0;
		}
	}
	else if (D > 0) {
		long t = b_randint(B, D), q = -1;
		double la;
		for (r = 0; r < R; r++) if (b_isdiag(B, c->ek[r], c->ei[r], c->ej[r])) { if (t-- == 0) { q = r; break; } }
		la = -c->lp[q] - log((double)bnev(B, pd, c->ek[q])) - log(srho) + log((double)D);
		mv->tried[1] += 1.0;
		if (log(b_unif(B)) < la) {
			memmove(c->ei + q, c->ei + q + 1, (size_t)(R - q - 1) * sizeof(int));
			memmove(c->ej + q, c->ej + q + 1, (size_t)(R - q - 1) * sizeof(int));
			memmove(c->ek + q, c->ek + q + 1, (size_t)(R - q - 1) * sizeof(signed char));
			memmove(c->lp + q, c->lp + q + 1, (size_t)(R - q - 1) * sizeof(double));
			c->R = R - 1;
			if (B->ppos[pd] > q) B->ppos[pd] -= 1;
			mv->acc[1] += 1.0;
		}
	}
}

/* permute c consecutive ministeps starting at a random one (RSiena's MH Permute) */
static void bmove_permute(bctx_t *B, long pd, bmoves_t *mv) {
	bchain_t *c = &B->ch[pd];
	long R = c->R, msa, cc, s;
	long c0i = (long)B->c0[pd];
	int perm[64];
	bstate_t *st;
	double dl = 0.0;
	if (R < 2) return;
	msa = b_randint(B, R);
	cc = R - msa;
	if (cc > c0i) cc = c0i;
	if (cc > 40) cc = 40;
	if (cc < 2) return;
	bshuffle(B, perm, cc);
	bwork_ensure(B, R + 4);
	st = bgoto(B, pd, msa);
	for (s = 0; s < cc; s++) {
		long src = msa + perm[s];
		int k = c->ek[src], a = c->ei[src], b = c->ej[src];
		double l;
		if (!bstep_valid(B, st, k, a, b)) { binvalidate(B, pd); return; }
		l = bstep_lp(B, st, k, a, b);
		B->tlp[s] = l; B->tei[s] = a; B->tej[s] = b; B->tek[s] = (signed char)k;
		dl += l - c->lp[msa + s];
		bapply(B, st, k, a, b);
	}
	B->ppos[pd] = msa + cc;			/* the same set of ministeps has been applied */
	mv->tried[2] += 1.0;
	if (log(b_unif(B)) < dl) {
		for (s = 0; s < cc; s++) { c->ei[msa + s] = B->tei[s]; c->ej[msa + s] = B->tej[s]; c->ek[msa + s] = B->tek[s]; c->lp[msa + s] = B->tlp[s]; }
		mv->acc[2] += 1.0;
		bc0update(B, pd, cc, 1);
	}
	else bc0update(B, pd, cc, 0);
}

/* insert a pair of ministeps of one option before a random ministep msa and before msb (msb after msa, no ministep of the option in between),
   and permute the ministeps after msa (RSiena's MH InsPermute) */
static void bmove_insperm(bctx_t *B, long pd, bmoves_t *mv) {
	bchain_t *c = &B->ch[pd];
	long R = c->R, n = B->n, na = bna(B, pd), msa, i0, j0 = 0, msd, CL, msb, TL, cc, rl, s, h, Kp;
	long c0i = (long)B->c0[pd];
	int perm[64], k0;
	bstate_t *st;
	double lz, uu, acc, lpX1, lpX2, dl, la, rho = 0.0, srho = bsumrho(B, pd), lwoff = 0.0;
	if (R < 1 || na < 2) return;
	msa = b_randint(B, R);
	k0 = bpickvar(B, pd);
	i0 = begov(B, pd, k0);
	if (k0 == c->ek[msa] && i0 == c->ei[msa]) return;
	rho = B->rho[k0 * B->nper + pd];
	st = bgoto(B, pd, msa);
	uu = b_unif(B); acc = 0.0;
	if (k0 < B->nnet) {
		lz = beval_net(B, st, k0, i0);
		for (h = 1; h <= n; h++) {
			double p;
			if (h != i0 && B->lastav && B->lastav[h] == 0.0) continue;
			p = (h == i0) ? exp(-lz) : exp(B->u[h] - lz);
			acc += p;
			if (uu <= acc) { j0 = h; break; }
		}
		if (j0 == 0 || j0 == i0) return;			/* diagonal (or rounding): no proposal */
		lpX1 = B->u[j0] - lz;
	}
	else {
		double uD, uU, p0;
		lz = beval_beh(B, st, i0, &uD, &uU);
		p0 = exp(-lz);
		if (uu <= p0) return;
		if (B->hasD && uu <= p0 + exp(uD - lz)) { j0 = -1; lpX1 = uD - lz; }
		else if (B->hasU) { j0 = 1; lpX1 = uU - lz; }
		else return;
	}
	/* msd: the first ministep after msa of the option (or the end of the chain) */
	msd = R;
	for (s = msa + 1; s < R; s++) if (bkey(B, c->ek[s], c->ei[s], c->ej[s]) == bkey(B, k0, i0, j0)) { msd = s; break; }
	CL = msd - msa;
	{ double lwo; msb = msa + bpickoffset(B, CL, &lwo); lwoff = lwo; }
	TL = msb - msa;
	cc = (TL < c0i) ? TL : c0i;
	if (cc > 40) cc = 40;
	rl = (TL <= c0i) ? TL : cc + 1;
	cc = btrunc(B, c->ek, c->ei, c->ej, msa, rl, cc);
	if (cc >= 2) bshuffle(B, perm, cc);
	else cc = (cc < 1) ? 0 : 1;
	bwork_ensure(B, R + 4);
	/* the proposed chain */
	memcpy(B->tei, c->ei, (size_t)msa * sizeof(int)); memcpy(B->tej, c->ej, (size_t)msa * sizeof(int)); memcpy(B->tek, c->ek, (size_t)msa * sizeof(signed char));
	B->tei[msa] = (int)i0; B->tej[msa] = (int)j0; B->tek[msa] = (signed char)k0;
	for (s = 0; s < TL; s++) {
		long src = (s < cc && cc >= 2) ? perm[s] : s;
		B->tei[msa + 1 + s] = c->ei[msa + src]; B->tej[msa + 1 + s] = c->ej[msa + src]; B->tek[msa + 1 + s] = c->ek[msa + src];
	}
	B->tei[msb + 1] = (int)i0; B->tej[msb + 1] = (int)(k0 < B->nnet ? j0 : -j0); B->tek[msb + 1] = (signed char)k0;
	memcpy(B->tei + msb + 2, c->ei + msb, (size_t)(R - msb) * sizeof(int)); memcpy(B->tej + msb + 2, c->ej + msb, (size_t)(R - msb) * sizeof(int));
	memcpy(B->tek + msb + 2, c->ek + msb, (size_t)(R - msb) * sizeof(signed char));
	/* the new log probabilities of the changed block */
	B->tlp[0] = lpX1;
	bapply(B, st, k0, i0, j0);
	dl = 0.0;
	for (s = 0; s < TL; s++) {
		int a = B->tei[msa + 1 + s], b = B->tej[msa + 1 + s], k = B->tek[msa + 1 + s];
		double l;
		if (!bstep_valid(B, st, k, a, b)) { binvalidate(B, pd); return; }
		l = bstep_lp(B, st, k, a, b);
		B->tlp[1 + s] = l;
		dl += l - c->lp[msa + s];
		bapply(B, st, k, a, b);
	}
	{
		long j2 = (k0 < B->nnet ? j0 : -j0);
		if (!bstep_valid(B, st, k0, i0, j2)) { binvalidate(B, pd); return; }
		lpX2 = bstep_lp(B, st, k0, i0, j2);
	}
	B->tlp[TL + 1] = lpX2;
	dl += lpX2;
	/* back to the state before ministep msb of the original chain: undo the first inserted ministep (the others have been applied in the original chain's order) */
	bunapply(B, st, k0, i0, j0);
	B->ppos[pd] = msb;
	Kp = bccp(B, B->tek, B->tei, B->tej, R + 2, 0);
	if (Kp < 1) Kp = 1;
	la = dl + log(rho) + log(srho) + log((double)bnev(B, pd, k0)) + log((double)R) + lwoff - log((double)(R + 1)) - log((double)(R + 2)) - log((double)Kp);
	mv->tried[3] += 1.0;
	if (log(b_unif(B)) < la) {
		bchain_ensure(c, R + 2);
		memmove(c->lp + msb + 2, c->lp + msb, (size_t)(R - msb) * sizeof(double));
		memcpy(c->lp + msa, B->tlp, (size_t)(TL + 2) * sizeof(double));
		memcpy(c->ei, B->tei, (size_t)(R + 2) * sizeof(int));
		memcpy(c->ej, B->tej, (size_t)(R + 2) * sizeof(int));
		memcpy(c->ek, B->tek, (size_t)(R + 2) * sizeof(signed char));
		c->R = R + 2;
		binvalidate(B, pd);
		mv->acc[3] += 1.0;
		bc0update(B, pd, (TL < c0i ? TL : c0i), 1);
	}
	else bc0update(B, pd, (TL < c0i ? TL : c0i), 0);
}

/* delete a consecutive cancelling pair msa, msb and permute the ministeps in between (RSiena's MH DelPermute) */
static void bmove_delperm(bctx_t *B, long pd, bmoves_t *mv) {
	bchain_t *c = &B->ch[pd];
	long R = c->R, K, t, msa, msb, m, cc, rl, s, msd, CL, Rc, i0, j0;
	long c0i = (long)B->c0[pd];
	int perm[64], k0;
	bstate_t *st;
	double dl, la, rho, srho = bsumrho(B, pd);
	if (R < 3) return;
	bwork_ensure(B, R + 4);
	K = bccp(B, c->ek, c->ei, c->ej, R, 1);
	if (K == 0) return;
	t = b_randint(B, K);
	msa = B->pl[2 * t]; msb = B->pl[2 * t + 1];
	k0 = c->ek[msa]; i0 = c->ei[msa]; j0 = c->ej[msa];
	rho = B->rho[k0 * B->nper + pd];
	m = msb - msa - 1;
	cc = (m < c0i) ? m : c0i;
	if (cc > 40) cc = 40;
	rl = (m <= c0i) ? m : cc + 1;
	cc = btrunc(B, c->ek, c->ei, c->ej, msa + 1, rl, cc);
	if (cc >= 2) bshuffle(B, perm, cc);
	else cc = (cc < 1) ? 0 : 1;
	for (s = 0; s < m; s++) {
		long src = (s < cc && cc >= 2) ? perm[s] : s;
		B->tei[s] = c->ei[msa + 1 + src]; B->tej[s] = c->ej[msa + 1 + src]; B->tek[s] = c->ek[msa + 1 + src];
	}
	if (B->tek[0] == k0 && B->tei[0] == i0) return;			/* the inverse proposal (insertion) would not be possible */
	st = bgoto(B, pd, msa);
	dl = 0.0;
	for (s = 0; s < m; s++) {
		double l;
		if (!bstep_valid(B, st, B->tek[s], B->tei[s], B->tej[s])) { binvalidate(B, pd); return; }
		l = bstep_lp(B, st, B->tek[s], B->tei[s], B->tej[s]);
		B->tlp[s] = l;
		dl += l - c->lp[msa + 1 + s];
		bapply(B, st, B->tek[s], B->tei[s], B->tej[s]);
	}
	bapply(B, st, k0, i0, j0);			/* the state before ministep msb of the current chain */
	B->ppos[pd] = msb;
	/* ChoiceLength of the inverse proposal: the first ministep of the option after msb */
	msd = R;
	{ long key0 = bkey(B, k0, i0, j0); for (s = msb + 1; s < R; s++) if (bkey(B, c->ek[s], c->ei[s], c->ej[s]) == key0) { msd = s; break; } }
	CL = (msd - 2) - msa;
	Rc = R - 2;
	if (CL < 1) CL = 1;
	/* the inverse insertion has Delta = lp(X2) - dl */
	la = -(c->lp[msb] - dl) - log(rho) - log(srho) - log((double)bnev(B, pd, k0)) - log((double)Rc) - blwoffset(B, CL, m) + log((double)(Rc + 1)) + log((double)(Rc + 2)) + log((double)K);
	mv->tried[4] += 1.0;
	if (log(b_unif(B)) < la) {
		for (s = 0; s < m; s++) { c->ei[msa + s] = B->tei[s]; c->ej[msa + s] = B->tej[s]; c->ek[msa + s] = B->tek[s]; c->lp[msa + s] = B->tlp[s]; }
		memmove(c->ei + msb - 1, c->ei + msb + 1, (size_t)(R - msb - 1) * sizeof(int));
		memmove(c->ej + msb - 1, c->ej + msb + 1, (size_t)(R - msb - 1) * sizeof(int));
		memmove(c->ek + msb - 1, c->ek + msb + 1, (size_t)(R - msb - 1) * sizeof(signed char));
		memmove(c->lp + msb - 1, c->lp + msb + 1, (size_t)(R - msb - 1) * sizeof(double));
		c->R = R - 2;
		binvalidate(B, pd);
		mv->acc[4] += 1.0;
		bc0update(B, pd, (m < c0i ? m : c0i), 1);
	}
	else bc0update(B, pd, (m < c0i ? m : c0i), 0);
}


/* ---- moves for missing data (protocol 350) ------------------------------------------------------------------------------------
   Target per period: pi(y0mis, c) ~ P0(y0mis) pi(c | y0), c a chain from the start state (observed, plus the imputed values y0mis of the options missing at
   the start) to a state that agrees with the data at the end except in the options missing at the end. P0: independent, the observed distribution of the
   start wave (RSiena: Bernoulli with the observed density; behavior: the observed frequencies of the values). Four moves (the acceptance probabilities are
   derived from the proposal densities and checked by exact enumeration, dev/saom_ml_exact_miss.R):
     insert / delete a ministep of an option missing at the end anywhere in the chain (the end value is free);
     insert / delete a ministep of an option missing at the start anywhere in the chain together with the change of its start value that keeps the later
     states (RSiena's insert-missing / delete-missing). */
static long bmkey(const bctx_t *B, int k, long i, long j) { return (k >= B->nnet && j == 0) ? -1 : bkey(B, k, i, j); }		/* the option of a ministep; a diagonal behavior ministep has none */
static int bmiss_inE(const bmisp_t *m, long key) {
	long lo = 0, hi = m->ne - 1;
	while (lo <= hi) { long mid = (lo + hi) / 2; if (m->ekey[mid] == key) return 1; if (m->ekey[mid] < key) lo = mid + 1; else hi = mid - 1; }
	return 0;
}
static double bmiss_prior(const bctx_t *B, long pd, int k, double v) {
	if (k < B->nnet) { double d = g_miss_dens[k][pd]; return (v > 0.5) ? d : 1.0 - d; }
	{ long ix = (long)floor(v + 0.5) + BMISS_FOFF; if (ix < 0 || ix >= BMISS_FN || !g_miss_freq[pd]) return 0.0; return g_miss_freq[pd][ix]; }
}
static double bmiss_curval(const bctx_t *B, const bmisp_t *m, long o) { return m->sk[o] < B->nnet ? (double)(((int)m->sbase[o]) ^ (m->sd[o] & 1)) : m->sbase[o] + (double)m->sd[o]; }

static void bmove_endins(bctx_t *B, long pd, bmoves_t *mv) {
	bchain_t *c = &B->ch[pd];
	const bmisp_t *m;
	long R = c->R, nE, o, g, r, mE = 0;
	int k, i, j;
	bstate_t *st;
	double lpn, dl = 0.0, la;
	if (!B->mp) return;
	m = &B->mp[pd]; nE = m->ne;
	if (nE <= 0) return;
	o = b_randint(B, nE); g = b_randint(B, R + 1);
	k = m->ek[o]; i = m->ei[o]; j = m->ej[o];
	if (k >= B->nnet) j = (rng_unif(&B->rng) < 0.5) ? -1 : 1;
	st = bgoto(B, pd, g);
	if (!bstep_valid(B, st, k, i, j)) return;
	lpn = bstep_lp(B, st, k, i, j);
	bwork_ensure(B, R + 4);
	bapply(B, st, k, i, j);
	for (r = g; r < R; r++) {
		double l;
		if (!bstep_valid(B, st, c->ek[r], c->ei[r], c->ej[r])) { binvalidate(B, pd); return; }
		l = bstep_lp(B, st, c->ek[r], c->ei[r], c->ej[r]);
		B->tlp[r - g] = l; dl += l - c->lp[r];
		bapply(B, st, c->ek[r], c->ei[r], c->ej[r]);
	}
	for (r = 0; r < R; r++) { long key = bmkey(B, c->ek[r], c->ei[r], c->ej[r]); if (key >= 0 && bmiss_inE(m, key)) mE++; }
	la = log(B->rho[(long)k * B->nper + pd]) + lpn + dl + log((double)nE) + (k >= B->nnet ? log(2.0) : 0.0) - log((double)(mE + 1));
	mv->tried[5] += 1.0;
	if (log(b_unif(B)) < la) {
		bchain_ensure(c, R + 1);
		memmove(c->ei + g + 1, c->ei + g, (size_t)(R - g) * sizeof(int));
		memmove(c->ej + g + 1, c->ej + g, (size_t)(R - g) * sizeof(int));
		memmove(c->ek + g + 1, c->ek + g, (size_t)(R - g) * sizeof(signed char));
		memmove(c->lp + g + 1, c->lp + g, (size_t)(R - g) * sizeof(double));
		c->ei[g] = i; c->ej[g] = j; c->ek[g] = (signed char)k; c->lp[g] = lpn;
		for (r = g; r < R; r++) c->lp[r + 1] = B->tlp[r - g];
		c->R = R + 1;
		mv->acc[5] += 1.0;
	}
	binvalidate(B, pd);
}
static void bmove_enddel(bctx_t *B, long pd, bmoves_t *mv) {
	bchain_t *c = &B->ch[pd];
	const bmisp_t *m;
	long R = c->R, nE, mE = 0, t, q = -1, r;
	int k;
	bstate_t *st;
	double dl = 0.0, la;
	if (!B->mp) return;
	m = &B->mp[pd]; nE = m->ne;
	if (nE <= 0 || R < 1) return;
	for (r = 0; r < R; r++) { long key = bmkey(B, c->ek[r], c->ei[r], c->ej[r]); if (key >= 0 && bmiss_inE(m, key)) mE++; }
	if (mE == 0) return;
	t = b_randint(B, mE);
	for (r = 0; r < R; r++) { long key = bmkey(B, c->ek[r], c->ei[r], c->ej[r]); if (key >= 0 && bmiss_inE(m, key)) { if (t-- == 0) { q = r; break; } } }
	k = c->ek[q];
	bwork_ensure(B, R + 4);
	st = bgoto(B, pd, q);
	for (r = q + 1; r < R; r++) {
		double l;
		if (!bstep_valid(B, st, c->ek[r], c->ei[r], c->ej[r])) { binvalidate(B, pd); return; }
		l = bstep_lp(B, st, c->ek[r], c->ei[r], c->ej[r]);
		B->tlp[r - q - 1] = l; dl += l - c->lp[r];
		bapply(B, st, c->ek[r], c->ei[r], c->ej[r]);
	}
	la = -log(B->rho[(long)k * B->nper + pd]) - c->lp[q] + dl - log((double)nE) - (k >= B->nnet ? log(2.0) : 0.0) + log((double)mE);
	mv->tried[6] += 1.0;
	if (log(b_unif(B)) < la) {
		memmove(c->ei + q, c->ei + q + 1, (size_t)(R - q - 1) * sizeof(int));
		memmove(c->ej + q, c->ej + q + 1, (size_t)(R - q - 1) * sizeof(int));
		memmove(c->ek + q, c->ek + q + 1, (size_t)(R - q - 1) * sizeof(signed char));
		memmove(c->lp + q, c->lp + q + 1, (size_t)(R - q - 1) * sizeof(double));
		for (r = q + 1; r < R; r++) c->lp[r - 1] = B->tlp[r - q - 1];
		c->R = R - 1;
		mv->acc[6] += 1.0;
	}
	binvalidate(B, pd);
}
/* insert (ins = 1) or delete a ministep of an option o missing at the start, with the change of its start value */
static void bmove_startmove(bctx_t *B, long pd, bmoves_t *mv, int ins) {
	bchain_t *c = &B->ch[pd];
	bmisp_t *m;
	long R = c->R, nS, o, g = 0, q = -1, mo = 0, r, t;
	int k, i, j, save, nsd, isbeh;
	bstate_t *st;
	double dl = 0.0, la, vold, vnew, p0o, p0n, lpn = 0.0, rho, lo, hi;
	nsd = 0;
	long key;
	if (!B->mp) return;
	m = &B->mp[pd]; nS = m->ns;
	if (nS <= 0) return;
	o = b_randint(B, nS);
	k = m->sk[o]; i = m->si[o]; j = m->sj[o];
	isbeh = (k >= B->nnet);
	key = bkey(B, k, i, j);
	for (r = 0; r < R; r++) if (bmkey(B, c->ek[r], c->ei[r], c->ej[r]) == key) mo++;
	save = m->sd[o];
	vold = bmiss_curval(B, m, o);
	if (ins) {
		g = b_randint(B, R + 1);
		if (isbeh) j = (rng_unif(&B->rng) < 0.5) ? -1 : 1;
		if (isbeh) { vnew = vold - (double)j; nsd = save - j; } else { vnew = 1.0 - vold; nsd = save ^ 1; }
	}
	else {
		if (mo == 0) return;
		t = b_randint(B, mo);
		for (r = 0; r < R; r++) if (bmkey(B, c->ek[r], c->ei[r], c->ej[r]) == key) { if (t-- == 0) { q = r; break; } }
		if (isbeh) { vnew = vold + (double)c->ej[q]; nsd = save + c->ej[q]; } else { vnew = 1.0 - vold; nsd = save ^ 1; }
		j = c->ej[q];
	}
	if (isbeh) { lo = B->M->behminval; hi = B->M->behmaxval; if (vnew < lo || vnew > hi) return; }
	p0o = bmiss_prior(B, pd, k, vold); p0n = bmiss_prior(B, pd, k, vnew);
	if (p0n <= 0.0 || p0o <= 0.0) return;
	bwork_ensure(B, R + 4);
	m->sd[o] = nsd;
	binvalidate(B, pd);
	st = bgoto(B, pd, 0);
	{
		long stop = ins ? g : q;
		for (r = 0; r < stop; r++) {
			double l;
			if (!bstep_valid(B, st, c->ek[r], c->ei[r], c->ej[r])) { m->sd[o] = save; binvalidate(B, pd); return; }
			l = bstep_lp(B, st, c->ek[r], c->ei[r], c->ej[r]);
			B->tlp[r] = l; dl += l - c->lp[r];
			bapply(B, st, c->ek[r], c->ei[r], c->ej[r]);
		}
	}
	rho = B->rho[(long)k * B->nper + pd];
	if (ins) {
		if (!bstep_valid(B, st, k, i, j)) { m->sd[o] = save; binvalidate(B, pd); return; }
		lpn = bstep_lp(B, st, k, i, j);
		la = log(p0n) - log(p0o) + log(rho) + lpn + dl - log((double)(mo + 1)) + (isbeh ? log(2.0) : 0.0);
		mv->tried[7] += 1.0;
		if (log(b_unif(B)) < la) {
			bchain_ensure(c, R + 1);
			memmove(c->ei + g + 1, c->ei + g, (size_t)(R - g) * sizeof(int));
			memmove(c->ej + g + 1, c->ej + g, (size_t)(R - g) * sizeof(int));
			memmove(c->ek + g + 1, c->ek + g, (size_t)(R - g) * sizeof(signed char));
			memmove(c->lp + g + 1, c->lp + g, (size_t)(R - g) * sizeof(double));
			c->ei[g] = i; c->ej[g] = j; c->ek[g] = (signed char)k; c->lp[g] = lpn;
			for (r = 0; r < g; r++) c->lp[r] = B->tlp[r];
			c->R = R + 1;
			mv->acc[7] += 1.0;
		}
		else m->sd[o] = save;
	}
	else {
		la = log(p0n) - log(p0o) - log(rho) - c->lp[q] + dl + log((double)mo) - (isbeh ? log(2.0) : 0.0);
		mv->tried[8] += 1.0;
		if (log(b_unif(B)) < la) {
			for (r = 0; r < q; r++) c->lp[r] = B->tlp[r];
			memmove(c->ei + q, c->ei + q + 1, (size_t)(R - q - 1) * sizeof(int));
			memmove(c->ej + q, c->ej + q + 1, (size_t)(R - q - 1) * sizeof(int));
			memmove(c->ek + q, c->ek + q + 1, (size_t)(R - q - 1) * sizeof(signed char));
			memmove(c->lp + q, c->lp + q + 1, (size_t)(R - q - 1) * sizeof(double));
			c->R = R - 1;
			mv->acc[8] += 1.0;
		}
		else m->sd[o] = save;
	}
	binvalidate(B, pd);
}

/* one Metropolis-Hastings step on the chain of period pd: RSiena's mixture (0.05 insert diagonal, 0.05 cancel diagonal, 0.2 permute,
   0.3 insert-permute, 0.3 delete-permute, 0.1 moves for missing data = nothing here) */
static void bmh_step(bctx_t *B, long pd, bmoves_t *mv) {
	double u = rng_unif(&B->rng);
	if (u < 0.05) bmove_diag(B, pd, mv, 1);
	else if (u < 0.10) bmove_diag(B, pd, mv, 0);
	else if (u < 0.30) bmove_permute(B, pd, mv);
	else if (u < 0.60) bmove_insperm(B, pd, mv);
	else if (u < 0.90) bmove_delperm(B, pd, mv);
	else if (B->mp) {		/* the 0.1 of RSiena's mixture that belongs to the missing-data moves (nothing without missing data) */
		if (u < 0.925) bmove_endins(B, pd, mv);
		else if (u < 0.95) bmove_enddel(B, pd, mv);
		else if (u < 0.975) bmove_startmove(B, pd, mv, 1);
		else bmove_startmove(B, pd, mv, 0);
	}
}


/* ---- the effects: cache of the change statistics and the log-likelihood given the chains ---------- */
/* network ministep: n alternatives x K statistics (the diagonal 0); behavior ministep: down (Kb), up (Kb), available down, available up */
static int bcache_build(bctx_t *B) {
	long pd, r, h, k, n = B->n, Kb = B->Kb, stride = n + 1;
	size_t tot = 0;
	for (pd = 0; pd < B->nper; pd++) {
		bchain_t *c = &B->ch[pd];
		for (r = 0; r < c->R; r++) { c->off[r] = tot; tot += (c->ek[r] < B->nnet) ? (size_t)n * (size_t)B->kst[c->ek[r]] : (size_t)(2 * Kb + 2); }
	}
	if (tot > B->cachecap) {
		double *nc = (double *)realloc(B->cache, tot * sizeof(double));
		if (!nc) return 0;
		B->cache = nc; B->cachecap = tot;
	}
	for (pd = 0; pd < B->nper; pd++) {
		bchain_t *c = &B->ch[pd];
		bstate_t *st = bgoto(B, pd, 0);
		for (r = 0; r < c->R; r++) {
			long a = c->ei[r];
			double *dst = B->cache + c->off[r];
			if (c->ek[r] < B->nnet) {
				int w = c->ek[r];
				long K = B->Kn[w], ks = B->kst[w];
				(void)beval_net(B, st, w, a);
				for (h = 1; h <= n; h++) {
					for (k = 0; k < K; k++) dst[(h - 1) * ks + k] = (h == a) ? 0.0 : B->chg[k * stride + h];
					if (B->useavail) dst[(h - 1) * ks + K] = (h == a || !B->lastav || B->lastav[h] != 0.0) ? 1.0 : 0.0;
				}
			}
			else {
				double uD, uU;
				(void)beval_beh(B, st, a, &uD, &uU);
				for (k = 0; k < Kb; k++) { dst[k] = B->chgD[k]; dst[Kb + k] = B->chgU[k]; }
				dst[2 * Kb] = B->hasD; dst[2 * Kb + 1] = B->hasU;
			}
			bapply(B, st, c->ek[r], c->ei[r], c->ej[r]);
		}
		B->ppos[pd] = c->R;
	}
	return 1;
}
/* log-likelihood of the chains given the effects th (the effects of the networks one after the other, then Kb behavior effects) */
static double bcache_ll(bctx_t *B, const double *th, int storelp) {
	long pd, r, h, k, n = B->n, K = B->K, Kb = B->Kb;
	double ll = 0.0;
	const double *thB = th + K;
	for (pd = 0; pd < B->nper; pd++) {
		bchain_t *c = &B->ch[pd];
		for (r = 0; r < c->R; r++) {
			const double *src = B->cache + c->off[r];
			double lp;
			if (c->ek[r] < B->nnet) {
				int w = c->ek[r];
				long Kw = B->Kn[w], ks = B->kst[w];
				const double *thw = th + B->koff[w];
				double mx = -1e300, s = 0.0, uj;
				for (h = 0; h < n; h++) {
					double u = 0.0;
					if (B->useavail && src[h * ks + Kw] == 0.0) { B->u[h + 1] = -1e300; continue; }
					for (k = 0; k < Kw; k++) u += thw[k] * src[h * ks + k];
					B->u[h + 1] = u;
					if (u > mx) mx = u;
				}
				for (h = 1; h <= n; h++) if (B->u[h] > -1e299) s += exp(B->u[h] - mx);
				uj = B->u[c->ej[r]];
				lp = uj - (mx + log(s));
			}
			else {
				double uD = 0.0, uU = 0.0, mx = 0.0, s, uj;
				int hd = src[2 * Kb] != 0.0, hu = src[2 * Kb + 1] != 0.0;
				for (k = 0; k < Kb; k++) { uD += thB[k] * src[k]; uU += thB[k] * src[Kb + k]; }
				if (hd && uD > mx) mx = uD;
				if (hu && uU > mx) mx = uU;
				s = exp(-mx);
				if (hd) s += exp(uD - mx);
				if (hu) s += exp(uU - mx);
				uj = (c->ej[r] == 0) ? 0.0 : (c->ej[r] < 0 ? uD : uU);
				lp = uj - (mx + log(s));
			}
			if (storelp) c->lp[r] = lp;
			ll += lp;
		}
	}
	return ll;
}

static int bchol(const double *A, double *L, long K) {
	long i, j, k;
	for (i = 0; i < K; i++) for (j = 0; j < K; j++) L[i * K + j] = 0.0;
	for (i = 0; i < K; i++) {
		for (j = 0; j <= i; j++) {
			double s = A[i * K + j];
			for (k = 0; k < j; k++) s -= L[i * K + k] * L[j * K + k];
			if (i == j) { if (s <= 1e-14) return 0; L[i * K + i] = sqrt(s); }
			else L[i * K + j] = s / L[j * K + j];
		}
	}
	return 1;
}

/* ---- common setup: scratch buffers, the minimal chains, the steps per batch, pre-burn-in ------------------- */
/* The end ties are in the current frame's columns 1-3 (period, i, j; rows 1..nend), the end behavior in columns 4-6 (period, actor, value; rows 1..nbend). */
static int bchain_repair(bctx_t *B, long pd);
static int bctx_open(bctx_t *B, int nnet, long nend, long nbend, unsigned long long seed, const double *th0, const double *rho0, double mult, long nmhfix, long *nmpd) {
	const model_t *M = &bbs(B, 0)->M;
	long n = M->n, Kb = (M->nbehterms > 0) ? M->nbehterms : 0, nper = bbs(B, 0)->P, pd, i, k, K = 0;
	long ***ei_end, ***ej_end, **nend_pd;
	int net;
	bmoves_t mv;
	memset(B, 0, sizeof(*B));
	B->nnet = nnet;
	B->mp = g_miss_on ? g_miss : NULL;
	B->useavail = 0;
	for (net = 0; net < nnet; net++) {
		batch_state_t *bs = bbs(B, net);
		B->Mn[net] = &bs->M;
		B->Kn[net] = bs->M.nterms; B->koff[net] = K; K += B->Kn[net];
		if (bs->Mpd) for (pd = 0; pd < nper; pd++) if (bs->Mpd[pd].updown || (bs->Mpd[pd].sflag && bs->Mpd[pd].nstruct > 0)) B->useavail = 1;
		if (bs->M.updown) B->useavail = 1;
	}
	if (nnet == 2 && (mn_con01 | mn_con10)) B->useavail = 1;
	if (b_grp_req && M->grpcol > 0 && b_grp_nreq == nper) {		/* protocol 380: groups */
		long a;
		B->grp = 1; B->useavail = 1;
		B->gv = bbs(B, 0)->attrmem[M->grpcol - 1];
		B->pna = (long *)calloc((size_t)nper, sizeof(long)); B->pact = (long **)calloc((size_t)nper, sizeof(long *));
		for (pd = 0; pd < nper; pd++) {
			long cnt = 0;
			for (a = 1; a <= n; a++) if (B->gv[a] == (double)b_grp_req[pd] && !GRP_NOEGO(M, a, n)) cnt++;
			B->pna[pd] = cnt;
			B->pact[pd] = (long *)calloc((size_t)(cnt > 0 ? cnt : 1), sizeof(long));
			cnt = 0;
			for (a = 1; a <= n; a++) if (B->gv[a] == (double)b_grp_req[pd] && !GRP_NOEGO(M, a, n)) B->pact[pd][cnt++] = a;
		}
	}
	free(b_grp_req); b_grp_req = NULL; b_grp_nreq = 0;
	for (net = 0; net < nnet; net++) B->kst[net] = B->Kn[net] + (B->useavail ? 1 : 0);
	B->M = M; B->n = n; B->K = K; B->Kb = Kb; B->KT = K + Kb; B->nper = nper; B->nvar = nnet + (Kb > 0 ? 1 : 0);
	rng_seed(&B->rng, seed);
	B->ne = n;
	if (nnet == 1 && Kb == 0 && M->nstruct > 0 && M->struct_off) {		/* a two-mode network: the senders (actors) are the egos */
		long nsd = 0;
		B->egos = (int *)malloc((size_t)(n + 1) * sizeof(int));
		for (i = 1; i <= n; i++) if (M->struct_off[i + 1] - M->struct_off[i] < n - 1) B->egos[nsd++] = (int)i;
		if (nsd > 0 && nsd < n) { B->twomode = 1; B->ne = nsd; B->useavail = 1; for (net = 0; net < nnet; net++) B->kst[net] = B->Kn[net] + 1; }
		else { free(B->egos); B->egos = NULL; }
	}
	if (!B->twomode && !B->grp && nnet == 1 && bbs(B, 0)->Mpd) {		/* protocol 490: actors without a free alternative in a period cannot act */
		batch_state_t *bs = bbs(B, 0);
		unsigned char *eligf = (unsigned char *)calloc((size_t)(n + 2), 1);
		long *idx = (long *)malloc((size_t)(n + 1) * sizeof(long)), *cn = (long *)calloc((size_t)nper, sizeof(long));
		int anyfrozen = 0;
		for (pd = 0; pd < nper; pd++) {
			const model_t *Mq = &bs->Mpd[pd];
			cn[pd] = (Mq->sflag && Mq->nstruct > 0) ? saom_sf_elig(Mq, n, NULL, eligf, idx) : n;
			if (cn[pd] < n) anyfrozen = 1;
		}
		if (anyfrozen) {
			B->pel = 1;
			B->enea = (long *)calloc((size_t)nper, sizeof(long)); B->eact = (long **)calloc((size_t)nper, sizeof(long *));
			for (pd = 0; pd < nper; pd++) {
				const model_t *Mq = &bs->Mpd[pd];
				long cnt = 0;
				B->eact[pd] = (long *)calloc((size_t)(n + 1), sizeof(long));
				if (Mq->sflag && Mq->nstruct > 0) { (void)saom_sf_elig(Mq, n, NULL, eligf, idx); for (i = 1; i <= n; i++) if (eligf[i]) B->eact[pd][cnt++] = i; }
				else for (i = 1; i <= n; i++) B->eact[pd][cnt++] = i;
				B->enea[pd] = cnt;
				if (cnt < 1) { free(eligf); free(idx); free(cn); return -1; }
			}
		}
		free(eligf); free(idx); free(cn);
	}
	{
		long Kmax = 1, nt = 0, nc = 0;
		for (net = 0; net < nnet; net++) { if (B->Kn[net] > Kmax) Kmax = B->Kn[net]; if (B->Mn[net]->need_transtrip) nt = 1; if (B->Mn[net]->need_cycle3) nc = 1; }
		B->tt = nt ? (double *)calloc((size_t)(n + 1), sizeof(double)) : NULL;
		B->c3 = nc ? (double *)calloc((size_t)(n + 1), sizeof(double)) : NULL;
		B->chg = (double *)calloc((size_t)(n + 1) * (size_t)Kmax, sizeof(double));
	}
	B->availbuf = (double *)calloc((size_t)(n + 1), sizeof(double));
	B->u = (double *)calloc((size_t)(n + 1), sizeof(double));
	B->ijx = (unsigned char *)malloc((size_t)(n + 1));
	B->ch = (bchain_t *)calloc((size_t)nper, sizeof(bchain_t));
	B->rho = (double *)calloc((size_t)(nper * B->nvar), sizeof(double));
	B->c0 = (double *)calloc((size_t)nper, sizeof(double));
	B->st = (bstate_t *)calloc((size_t)nper, sizeof(bstate_t));
	B->ppos = (long *)calloc((size_t)nper, sizeof(long));
	B->pvalid = (int *)calloc((size_t)nper, sizeof(int));
	B->zend = (double *)calloc((size_t)(nper * n), sizeof(double));
	B->adaptc0 = 1;
	if (B->mp) {
		for (pd = 0; pd < nper && pd < 64; pd++) {
			bmisp_t *m = &B->mp[pd];
			long q;
			for (q = 0; q < m->ns; q++) { m->sd[q] = 0; if (m->sk[q] >= 1000) m->sk[q] = nnet; }
			for (q = 0; q < m->ne; q++) if (m->ek[q] >= 1000) m->ek[q] = nnet;
			free(m->ekey);
			m->ekey = (long *)malloc((size_t)(m->ne > 0 ? m->ne : 1) * sizeof(long));
			for (q = 0; q < m->ne; q++) m->ekey[q] = bkey(B, m->ek[q], m->ei[q], m->ej[q]);
			for (q = 1; q < m->ne; q++) { long key = m->ekey[q], z = q - 1; while (z >= 0 && m->ekey[z] > key) { m->ekey[z + 1] = m->ekey[z]; z--; } m->ekey[z + 1] = key; }
		}
	}
	for (net = 0; net < nnet; net++) {
		for (k = 0; k < B->Kn[net]; k++) B->Pn[net].theta[k] = th0[B->koff[net] + k];
		B->Pn[net].symtype = bbs(B, net)->symtype;
	}
	for (k = 0; k < Kb; k++) B->Pn[0].thetaBeh[k] = th0[K + k];
	for (pd = 0; pd < nper * B->nvar; pd++) B->rho[pd] = rho0[pd];
	for (pd = 0; pd < nper; pd++) B->c0[pd] = 20.0;
	nend_pd = (long **)calloc((size_t)nnet, sizeof(long *));
	ei_end = (long ***)calloc((size_t)nnet, sizeof(long **)); ej_end = (long ***)calloc((size_t)nnet, sizeof(long **));
	for (net = 0; net < nnet; net++) {
		nend_pd[net] = (long *)calloc((size_t)nper, sizeof(long));
		ei_end[net] = (long **)calloc((size_t)nper, sizeof(long *)); ej_end[net] = (long **)calloc((size_t)nper, sizeof(long *));
	}
	for (i = 1; i <= nend; i++) {
		ST_double a, b, c;
		long p, nt;
		SF_vdata(1, (ST_int)i, &a); SF_vdata(2, (ST_int)i, &b); SF_vdata(3, (ST_int)i, &c);
		nt = (long)a / 1000; p = ((long)a) % 1000 - 1;
		if (nt < 0 || nt >= nnet || p < 0 || p >= nper) continue;
		ei_end[nt][p] = (long *)realloc(ei_end[nt][p], (size_t)(nend_pd[nt][p] + 1) * sizeof(long));
		ej_end[nt][p] = (long *)realloc(ej_end[nt][p], (size_t)(nend_pd[nt][p] + 1) * sizeof(long));
		ei_end[nt][p][nend_pd[nt][p]] = (long)b; ej_end[nt][p][nend_pd[nt][p]] = (long)c; nend_pd[nt][p]++;
	}
	for (i = 1; i <= nbend; i++) {
		ST_double a, b, c;
		long p, ac;
		SF_vdata(4, (ST_int)i, &a); SF_vdata(5, (ST_int)i, &b); SF_vdata(6, (ST_int)i, &c);
		p = (long)a - 1; ac = (long)b;
		if (p < 0 || p >= nper || ac < 1 || ac > n) continue;
		B->zend[p * n + (ac - 1)] = (double)c;
	}
	for (pd = 0; pd < nper; pd++) {
		const period_t *PD0 = &bbs(B, 0)->per[pd];
		bchain_t *c = &B->ch[pd];
		long r, m;
		c->R = 0;
		for (net = 0; net < nnet; net++) {
			const period_t *PD = &bbs(B, net)->per[pd];
			graph_t gs, ge;
			graph_init(&gs, n, 1, PD->nties); graph_init(&ge, n, 1, nend_pd[net][pd]);
			for (r = 0; r < PD->nties; r++) toggle(&gs, PD->ti[r], PD->tj[r]);
			for (r = 0; r < nend_pd[net][pd]; r++) toggle(&ge, ei_end[net][pd][r], ej_end[net][pd][r]);
			bchain_ensure(c, c->R + PD->nties + nend_pd[net][pd] + 16);
			for (r = 0; r < PD->nties; r++) if ((B->Pn[net].symtype != 4 || PD->ti[r] < PD->tj[r]) && !has_edge(&ge, PD->ti[r], PD->tj[r])) { c->ei[c->R] = (int)PD->ti[r]; c->ej[c->R] = (int)PD->tj[r]; c->ek[c->R] = (signed char)net; c->R++; }
			for (r = 0; r < nend_pd[net][pd]; r++) if ((B->Pn[net].symtype != 4 || ei_end[net][pd][r] < ej_end[net][pd][r]) && !has_edge(&gs, ei_end[net][pd][r], ej_end[net][pd][r])) { c->ei[c->R] = (int)ei_end[net][pd][r]; c->ej[c->R] = (int)ej_end[net][pd][r]; c->ek[c->R] = (signed char)net; c->R++; }
			graph_free(&gs); graph_free(&ge);
		}
		if (Kb > 0) {
			long a;
			for (a = 1; a <= n; a++) {
				long dz = (long)floor(B->zend[pd * n + (a - 1)] - PD0->beh0[a] + 0.5), q, sg = dz > 0 ? 1 : -1;
				bchain_ensure(c, c->R + labs(dz) + 1);
				for (q = 0; q < labs(dz); q++) { c->ei[c->R] = (int)a; c->ej[c->R] = (int)sg; c->ek[c->R] = (signed char)nnet; c->R++; }
			}
		}
		for (r = c->R - 1; r > 0; r--) {
			m = b_randint(B, r + 1);
			{ int t1 = c->ei[r], t2 = c->ej[r]; signed char t3 = c->ek[r]; c->ei[r] = c->ei[m]; c->ej[r] = c->ej[m]; c->ek[r] = c->ek[m]; c->ei[m] = t1; c->ej[m] = t2; c->ek[m] = t3; }
		}
		bwork_ensure(B, c->R + 16);
		/* the number of Metropolis-Hastings steps per batch: mult times the observed distance (RSiena), rounded to hundreds when above 100 */
		nmpd[pd] = nmhfix > 0 ? nmhfix : (long)floor(mult * (double)c->R);
		if (nmpd[pd] > 100) nmpd[pd] = (long)(floor((double)nmpd[pd] / 100.0 + 0.5) * 100.0);
		if (nmpd[pd] < 1) nmpd[pd] = 1;
	}
	for (net = 0; net < nnet; net++) {
		for (pd = 0; pd < nper; pd++) { free(ei_end[net][pd]); free(ej_end[net][pd]); }
		free(ei_end[net]); free(ej_end[net]); free(nend_pd[net]);
	}
	free(ei_end); free(ej_end); free(nend_pd);
	if (B->useavail) {		/* the shuffled chain may break a constraint: put the ministeps in an admissible order */
		for (pd = 0; pd < nper; pd++) if (!bchain_repair(B, pd)) return -1;
	}
	if (!bcache_build(B)) return 0;
	(void)bcache_ll(B, th0, 1);
	memset(&mv, 0, sizeof(mv));
	/* pre-burn-in (RSiena's preburnin(): insert diagonal ministeps, then pairs, until 50 rejections each) */
	for (pd = 0; pd < nper; pd++) {
		long rej = 0, guard = 0;
		double save = B->c0[pd];
		while (rej < 50 && guard++ < 20000) { double a0 = mv.acc[0]; bmove_diag(B, pd, &mv, 1); if (mv.acc[0] == a0) rej++; }
		rej = 0; guard = 0; B->c0[pd] = 1.0; B->adaptc0 = 0;
		while (rej < 50 && guard++ < 20000) { double a3 = mv.acc[3]; bmove_insperm(B, pd, &mv); if (mv.acc[3] == a3) rej++; }
		B->c0[pd] = save; B->adaptc0 = 1;
	}
	if (!bcache_build(B)) return 0;
	(void)bcache_ll(B, th0, 1);
	return 1;
}
/* put the ministeps of period pd into an order in which every one is allowed (constraints between networks, allowOnly): repeatedly the first admissible one of the rest; 0 if none exists */
static int bchain_repair(bctx_t *B, long pd) {
	bchain_t *c = &B->ch[pd];
	long R = c->R, done, q, r;
	bstate_t *st;
	int *ni = (int *)malloc((size_t)(R + 1) * sizeof(int)), *nj = (int *)malloc((size_t)(R + 1) * sizeof(int));
	signed char *nk = (signed char *)malloc((size_t)(R + 1));
	char *used = (char *)calloc((size_t)(R + 1), 1);
	int ok = 1;
	bset_period(B, pd);
	if (B->pvalid[pd]) { bfree_state(B, &B->st[pd]); B->pvalid[pd] = 0; }
	bbuild_state(B, pd, &B->st[pd]);
	B->pvalid[pd] = 1; B->ppos[pd] = 0;
	st = &B->st[pd];
	for (done = 0; done < R; done++) {
		long pick = -1;
		for (q = 0; q < R; q++) { if (used[q]) continue; if (bstep_valid(B, st, c->ek[q], c->ei[q], c->ej[q])) { pick = q; break; } }
		if (pick < 0) { ok = 0; break; }
		used[pick] = 1;
		ni[done] = c->ei[pick]; nj[done] = c->ej[pick]; nk[done] = c->ek[pick];
		bapply(B, st, c->ek[pick], c->ei[pick], c->ej[pick]);
	}
	if (ok) for (r = 0; r < R; r++) { c->ei[r] = ni[r]; c->ej[r] = nj[r]; c->ek[r] = nk[r]; }
	binvalidate(B, pd);
	free(ni); free(nj); free(nk); free(used);
	return ok;
}
static void bctx_close(bctx_t *B) {
	long pd;
	for (pd = 0; pd < B->nper; pd++) { binvalidate(B, pd); free(B->ch[pd].ei); free(B->ch[pd].ej); free(B->ch[pd].ek); free(B->ch[pd].lp); free(B->ch[pd].off); }
	free(B->ch); free(B->rho); free(B->c0); free(B->st); free(B->ppos); free(B->pvalid); free(B->cache); free(B->tei); free(B->tej); free(B->tek); free(B->tlp); free(B->pl); free(B->hk); free(B->hv); free(B->nxt); free(B->zend);
	free(B->egos); free(B->tt); free(B->c3); free(B->chg); free(B->u); free(B->ijx); free(B->availbuf);
	if (B->pact) { for (pd = 0; pd < B->nper; pd++) free(B->pact[pd]); free(B->pact); }
	if (B->eact) { for (pd = 0; pd < B->nper; pd++) free(B->eact[pd]); free(B->eact); }
	free(B->enea);
	free(B->pna);
}


/* MISSSET|<rows>: the missing data of the chain machinery (protocol 350). The frame has the columns kind, period, a, b, c, d:
   0 / 1  option missing at the start / end of the period: network a, tie (b, c); for kind 0 d is the imputed start value (0/1)
   2 / 3  behavior of actor a missing at the start / end; for kind 2 d is the imputed start value
   4      observed density of the start wave of network a: b          5  observed frequency b of the behavior value a at the start wave */
static ST_retcode miss_set_cmd(char *arg) {
	long nrows = (long)atof(arg), r;
	miss_free();
	if (nrows <= 0) return 0;
	if ((long)SF_nvars() < 6 || (long)SF_nobs() < nrows) { SF_error("saom_miss: frame too small\n"); return 198; }
	for (r = 1; r <= nrows; r++) {
		ST_double kd, pdd, a, b, c, d;
		long kind, pd;
		bmisp_t *m;
		SF_vdata(1, (ST_int)r, &kd); SF_vdata(2, (ST_int)r, &pdd); SF_vdata(3, (ST_int)r, &a); SF_vdata(4, (ST_int)r, &b); SF_vdata(5, (ST_int)r, &c); SF_vdata(6, (ST_int)r, &d);
		kind = (long)kd; pd = (long)pdd - 1;
		if (pd < 0 || pd >= 64) continue;
		m = &g_miss[pd];
		if (kind == 0 || kind == 2) {
			m->sk = (int *)realloc(m->sk, (size_t)(m->ns + 1) * sizeof(int)); m->si = (int *)realloc(m->si, (size_t)(m->ns + 1) * sizeof(int)); m->sj = (int *)realloc(m->sj, (size_t)(m->ns + 1) * sizeof(int));
			m->sd = (int *)realloc(m->sd, (size_t)(m->ns + 1) * sizeof(int)); m->sbase = (double *)realloc(m->sbase, (size_t)(m->ns + 1) * sizeof(double));
			if (kind == 0) { m->sk[m->ns] = (int)a; m->si[m->ns] = (int)b; m->sj[m->ns] = (int)c; }
			else { m->sk[m->ns] = 1000; m->si[m->ns] = (int)a; m->sj[m->ns] = 0; }
			m->sd[m->ns] = 0; m->sbase[m->ns] = d; m->ns++;
		}
		else if (kind == 1 || kind == 3) {
			m->ek = (int *)realloc(m->ek, (size_t)(m->ne + 1) * sizeof(int)); m->ei = (int *)realloc(m->ei, (size_t)(m->ne + 1) * sizeof(int)); m->ej = (int *)realloc(m->ej, (size_t)(m->ne + 1) * sizeof(int));
			if (kind == 1) { m->ek[m->ne] = (int)a; m->ei[m->ne] = (int)b; m->ej[m->ne] = (int)c; }
			else { m->ek[m->ne] = 1000; m->ei[m->ne] = (int)a; m->ej[m->ne] = 0; }
			m->ne++;
		}
		else if (kind == 4) { if ((int)a >= 0 && (int)a < MAXNETS) g_miss_dens[(int)a][pd] = b; }
		else if (kind == 5) {
			long ix = (long)floor(a + 0.5) + BMISS_FOFF;
			if (!g_miss_freq[pd]) g_miss_freq[pd] = (double *)calloc(BMISS_FN, sizeof(double));
			if (ix >= 0 && ix < BMISS_FN) g_miss_freq[pd][ix] = b;
		}
	}
	g_miss_on = 1;
	return 0;
}
/* the model is within the scope of the chain machinery */
static int bmodel_ok(int nnet, const char *who) {
	long pd;
	int net;
	char msg[400];
	for (net = 0; net < nnet; net++) {
		batch_state_t *bs = (nnet > 1) ? &batch_states[net] : batch_cur;
		const model_t *M = &bs->M;
		if (!bs->ready) { sprintf(msg, "%s: no resident model (BATCHSETUP first)\n", who); SF_error(msg); return 0; }
		if (M->nbeh > 1 || M->has_start || (M->nstruct > 0 && (nnet > 1 || M->nbehterms > 0)) || bs->nrc > 0 || (bs->symtype != 0 && !(bs->symtype == 4 && nnet == 1)) || M->hasfntype || M->sflag) {
			sprintf(msg, "%s: the model is outside the scope (directed one-mode networks, or one non-directed network of the forcing model type, with at most one behavior; no structural, rate-covariate or endowment/creation terms)\n", who);
			SF_error(msg); return 0;
		}
		if (bs->P > 64 || M->nterms > 60 || M->nbehterms > 60) { SF_error("too many periods or effects\n"); return 0; }
		for (pd = 0; pd < bs->P; pd++) if (bs->per[pd].hasmiss || bs->per[pd].haspresent) { sprintf(msg, "%s: missing data / composition change are not supported\n", who); SF_error(msg); return 0; }
		if (net > 0 && (bs->M.nbehterms > 0 || bs->P != batch_states[0].P || bs->M.n != batch_states[0].M.n)) { sprintf(msg, "%s: the further networks must have the same actors and periods and no behavior terms of their own\n", who); SF_error(msg); return 0; }
	}
	return 1;
}

static void bsettheta(bctx_t *B, const double *th) {
	long k;
	int net;
	for (net = 0; net < B->nnet; net++) for (k = 0; k < B->Kn[net]; k++) B->Pn[net].theta[k] = th[B->koff[net] + k];
	for (k = 0; k < B->Kb; k++) B->Pn[0].thetaBeh[k] = th[B->K + k];
}
/* the number of ministeps of dependent variable w in period pd */
static double bcountw(const bctx_t *B, long pd, long w) {
	const bchain_t *c = &B->ch[pd];
	long r;
	double nb = 0.0;
	for (r = 0; r < c->R; r++) if (c->ek[r] == w) nb += 1.0;
	return nb;
}

/* ---- the Bayesian sampler: batches, improveMH, the schedule of multi_siena -------------------- */
typedef struct {
	long KT, nper, NR;
	double *th, *thp, *Sig, *L, *z, *pmean, *psd;
	double scaleEta, scaleRate, scale0;
	double *rsd, *rpm, *rps, *gshape, *grate;
	int ratemode;			/* 0 Metropolis with a normal prior (multi_siena), 1 Gibbs with a gamma prior, 2 fixed */
	long nsampconst, nsamprates;
	long *nmpd;
	double llcur;
	double sumRateAcc, sumEtaAcc, nRateProp, nEtaProp;	/* acceptances of the main run */
} bst_t;

static double bnormlp(double x, double m, double sd) { return -0.5 * (x - m) * (x - m) / (sd * sd); }

/* one proposal for the rates of all periods and variables (multi_siena's sampleVaryingParameters); returns the acceptance probability */
static double brate_prop(bctx_t *B, bst_t *S, int change, int *accepted) {
	long pd, w, q, n;
	double la = 0.0, newr[128];
	*accepted = 0;
	for (w = 0; w < B->nvar; w++) for (pd = 0; pd < B->nper; pd++) {
		double Rw = bcountw(B, pd, w);
		q = w * B->nper + pd;
		n = bna(B, pd);
		{
			double r0 = B->rho[q], r1 = r0 + sqrt(S->scaleRate) * S->rsd[q] * b_norm(B);
			if (r1 < 0.01) r1 = r0;
			newr[q] = r1;
			la += (-bnep(B, pd, w) * r1 + Rw * log(r1)) - (-bnep(B, pd, w) * r0 + Rw * log(r0));
			if (S->rps[q] > 0.0) la += bnormlp(r1, S->rpm[q], S->rps[q]) - bnormlp(r0, S->rpm[q], S->rps[q]);
		}
	}
	if (change) {
		if (log(b_unif(B)) < la) { for (q = 0; q < S->NR; q++) B->rho[q] = newr[q]; *accepted = 1; }
		else (void)b_unif(B);
	}
	{ double lq = la > 0.0 ? 0.0 : (la < -100.0 ? -100.0 : la); return exp(lq); }
}
/* one proposal for the effects (sampleConstantParameters); the cache and S->llcur must be current */
static double beta_prop(bctx_t *B, bst_t *S, int change, int *accepted) {
	long k, K = S->KT;
	double lprin = 0.0, lpri = 0.0, llnew, la, sc = sqrt(S->scaleEta);
	*accepted = 0;
	for (k = 0; k < K; k++) S->z[k] = b_norm(B);
	for (k = 0; k < K; k++) { double s2 = 0.0; long q; for (q = 0; q <= k; q++) s2 += S->L[k * K + q] * S->z[q]; S->thp[k] = S->th[k] + sc * s2; }
	for (k = 0; k < K; k++) if (S->psd[k] > 0.0) { lpri += bnormlp(S->th[k], S->pmean[k], S->psd[k]); lprin += bnormlp(S->thp[k], S->pmean[k], S->psd[k]); }
	llnew = bcache_ll(B, S->thp, 0);
	la = llnew + lprin - S->llcur - lpri;
	if (change) {
		if (log(b_unif(B)) < la) {
			memcpy(S->th, S->thp, (size_t)K * sizeof(double));
			S->llcur = llnew; *accepted = 1;
			bsettheta(B, S->th);
			(void)bcache_ll(B, S->th, 1);
		}
		else (void)b_unif(B);
	}
	{ double lq = la > 0.0 ? 0.0 : (la < -100.0 ? -100.0 : la); return exp(lq); }
}

/* one batch: Metropolis-Hastings steps on the chains, then the proposals for the rates and the effects */
static double b_prof[4];
static int bbatch(bctx_t *B, bst_t *S, bmoves_t *mv, int change, double *prate, double *peta) {
	long pd, q, i, w;
	int acc, anyacc = 0;
	double tt0 = (double)clock();
	for (pd = 0; pd < S->nper; pd++) for (q = 0; q < S->nmpd[pd]; q++) bmh_step(B, pd, mv);
	b_prof[0] += (double)clock() - tt0; tt0 = (double)clock();
	if (!bcache_build(B)) return -1;
	b_prof[1] += (double)clock() - tt0;
	S->llcur = bcache_ll(B, S->th, 0);
	*prate = 0.0; *peta = 0.0;
	if (S->ratemode == 0) {
		*prate = brate_prop(B, S, change, &acc); anyacc += acc; if (change) { S->nRateProp += 1.0; S->sumRateAcc += acc; }
		for (i = 0; i < S->nsamprates; i++) { (void)brate_prop(B, S, change, &acc); anyacc += acc; }
	}
	else if (S->ratemode == 1 && change) {
		for (w = 0; w < B->nvar; w++) for (pd = 0; pd < B->nper; pd++) {
			q = w * B->nper + pd;
			B->rho[q] = b_gamma(B, S->gshape[q] + bcountw(B, pd, w)) / (S->grate[q] + bnep(B, pd, w));
		}
	}
	for (i = 0; i < S->nsampconst; i++) { *peta = beta_prop(B, S, change, &acc); anyacc += acc; if (change) { S->nEtaProp += 1.0; S->sumEtaAcc += acc; } }
	return anyacc;
}

/* multi_siena's improveMH: tune the scale factors with batches that do not change the parameters */
static int bimprove(bctx_t *B, bst_t *S, bmoves_t *mv, long totruns, double target) {
	double desired = target * (double)totruns, tol = (double)totruns / 20.0, actual[3], prev[3] = {0, 0, 0}, mult[3];
	int nearGoal[3] = {0, 0, 0}, farg[3] = {1, 1, 1}, past[3] = {0, 0, 0};
	long iter = 0, b, j;
	if (totruns <= 0) return 0;
	for (;;) {
		iter++;
		actual[0] = actual[1] = actual[2] = 0.0;
		for (b = 1; b <= totruns; b++) {
			double pr, pe;
			if (bbatch(B, S, mv, 0, &pr, &pe) < 0) return -1;
			actual[0] += pr;
			if (b % 2 == 0) actual[1] += pe; else actual[2] += pe;
		}
		if (S->ratemode != 0) actual[0] = desired;
		for (j = 0; j < 3; j++) {
			double farm;
			if (nearGoal[j]) actual[j] = (actual[j] + prev[j]) / 2.0;
			if (fabs(actual[j] - desired) < tol) nearGoal[j] = 1;
			if (fabs(actual[j] - desired) < 2.0 * tol) farg[j] = 0;
			farm = actual[j] > desired ? 2.0 : 0.5;
			if (actual[j] > 5.0 * desired) farm = 5.0;
			if (5.0 * actual[j] < desired) farm = 0.2;
			prev[j] = actual[j];
			if (fabs(actual[j] - desired) <= tol) past[j]++;
			mult[j] = farg[j] ? farm : 1.0 + (actual[j] - desired) / sqrt(sqrt((double)iter) * desired * ((double)totruns - desired));
			if (mult[j] < 0.1) mult[j] = 0.1;
			if (mult[j] > 10.0) mult[j] = 10.0;
		}
		S->scaleRate *= mult[0]; S->scale0 *= mult[1]; S->scaleEta *= mult[2];
		if ((past[0] >= 2 && past[1] >= 2 && past[2] >= 2) || iter == 20) break;
		if (S->scaleRate < 1e-15 || S->scaleEta < 1e-15) break;
	}
	return (int)iter;
}

static ST_retcode bayes_run(char *arg) {
	bctx_t B;
	bst_t S;
	const model_t *M;
	int nnet;
	long n, K, Kb, KT, nper, NR, nvar, pd, i, k, it, nend, nbend, nprewarm, nwarm, nmain, nrunmh, nimprove, nmhfix, nsampconst, nsamprates, nsave = 0, nout, batch, w;
	unsigned long long seed;
	double mult, targetmh, *rho0, t0, sumR = 0.0, accepts_earlier = 10.0, geo;
	bmoves_t mv;
	char *tok;
	int ratemode;
	long nmpd[64];

	nnet = b_nnet_req; b_nnet_req = 1;
	if (!batch_cur->ready) { SF_error("saom_bayes: no resident model (BATCHSETUP first)\n"); return 198; }
	if (!bmodel_ok(nnet, "saom_bayes")) return 198;
	M = &bbs_n(nnet, 0)->M;
	n = M->n; K = 0; for (k = 0; k < nnet; k++) K += bbs_n(nnet, (int)k)->M.nterms;
	Kb = M->nbehterms > 0 ? M->nbehterms : 0; KT = K + Kb; nper = bbs_n(nnet, 0)->P; nvar = nnet + (Kb > 0 ? 1 : 0); NR = nper * nvar;
	memset(&S, 0, sizeof(S));
	tok = strtok(arg, " \t");
	if (!tok) return 198;
	nend = (long)atof(tok);
	nbend = next_long();
	nprewarm = next_long(); nwarm = next_long(); nmain = next_long(); nrunmh = next_long(); nimprove = next_long(); nmhfix = next_long();
	nsampconst = next_long(); nsamprates = next_long();
	seed = (unsigned long long)next_double(); mult = next_double(); targetmh = next_double(); ratemode = (int)next_long(); geo = next_double();
	if (next_long() != K || next_long() != Kb || next_long() != nper) { SF_error("saom_bayes: dimension mismatch\n"); return 198; }
	S.KT = KT; S.nper = nper; S.NR = NR; S.ratemode = ratemode; S.nsampconst = nsampconst; S.nsamprates = nsamprates;
	S.th = (double *)calloc((size_t)KT, sizeof(double)); S.thp = (double *)calloc((size_t)KT, sizeof(double));
	S.pmean = (double *)calloc((size_t)KT, sizeof(double)); S.psd = (double *)calloc((size_t)KT, sizeof(double));
	S.Sig = (double *)calloc((size_t)(KT * KT), sizeof(double)); S.L = (double *)calloc((size_t)(KT * KT), sizeof(double)); S.z = (double *)calloc((size_t)KT, sizeof(double));
	S.rsd = (double *)calloc((size_t)NR, sizeof(double)); S.rpm = (double *)calloc((size_t)NR, sizeof(double)); S.rps = (double *)calloc((size_t)NR, sizeof(double));
	S.gshape = (double *)calloc((size_t)NR, sizeof(double)); S.grate = (double *)calloc((size_t)NR, sizeof(double));
	S.nmpd = nmpd;
	rho0 = (double *)calloc((size_t)NR, sizeof(double));
	for (k = 0; k < KT; k++) S.th[k] = next_double();
	for (k = 0; k < KT; k++) S.pmean[k] = next_double();
	for (k = 0; k < KT; k++) S.psd[k] = next_double();
	for (pd = 0; pd < NR; pd++) rho0[pd] = next_double();
	for (pd = 0; pd < NR; pd++) S.rpm[pd] = next_double();
	for (pd = 0; pd < NR; pd++) S.rps[pd] = next_double();
	for (pd = 0; pd < NR; pd++) S.gshape[pd] = next_double();
	for (pd = 0; pd < NR; pd++) S.grate[pd] = next_double();
	for (pd = 0; pd < NR; pd++) S.rsd[pd] = next_double();
	for (k = 0; k < KT * KT; k++) S.Sig[k] = next_double();
	if (wire_parse_error) { SF_error("saom_bayes: argument string too short\n"); return 198; }
	if (nrunmh < 1) nrunmh = 1;
	nout = KT + NR + 2;
	if ((long)SF_nvars() < 6 + nout || (long)SF_nobs() < (nmain > nend ? (nmain > nbend ? nmain : nbend) : (nend > nbend ? nend : nbend))) { SF_error("saom_bayes: frame too small\n"); return 198; }
	{ int orc = bctx_open(&B, nnet, nend, nbend, seed, S.th, rho0, mult, nmhfix, nmpd);
	  if (orc < 0) { SF_error("saom_bayes: no admissible order of the observed changes under the constraints between the networks\n"); return 198; }
	  if (!orc) { SF_error("saom_bayes: out of memory\n"); return 198; } }
	B.geo = geo;
	t0 = (double)clock() / (double)CLOCKS_PER_SEC;
	S.scaleEta = 2.38 * 2.38 / (double)(KT > 0 ? KT : 1); S.scale0 = S.scaleEta; S.scaleRate = 2.38 * 2.38 / (double)(KT + NR);
	if (!bchol(S.Sig, S.L, KT)) { for (k = 0; k < KT * KT; k++) S.Sig[k] = (k % (KT + 1) == 0) ? 0.01 : 0.0; bchol(S.Sig, S.L, KT); }
	S.llcur = bcache_ll(&B, S.th, 1);
	memset(&mv, 0, sizeof(mv));
	{
		long iters_improve1 = 0, iters_improve2 = 0;
		/* pre-warming */
		for (it = 1; it <= nprewarm; it++) {
			double accepts = 0.0, pr, pe;
			for (batch = 0; batch < nrunmh; batch++) { int a = bbatch(&B, &S, &mv, 1, &pr, &pe); if (a < 0) { SF_error("saom_bayes: out of memory\n"); return 198; } accepts += a; }
			if ((accepts > accepts_earlier ? accepts : accepts_earlier) <= 0.0) break;
			accepts_earlier = accepts;
		}
		iters_improve1 = bimprove(&B, &S, &mv, nimprove, targetmh);
		for (it = 1; it <= nwarm; it++) {
			double pr, pe;
			for (batch = 0; batch < nrunmh; batch++) { if (bbatch(&B, &S, &mv, 1, &pr, &pe) < 0) { SF_error("saom_bayes: out of memory\n"); return 198; } }
		}
		iters_improve2 = bimprove(&B, &S, &mv, nimprove, targetmh);
		B.adaptc0 = 0;			/* the permutation lengths are kept fixed in the main run */
		memset(&mv, 0, sizeof(mv));
		S.nRateProp = S.sumRateAcc = S.nEtaProp = S.sumEtaAcc = 0.0;
		for (it = 1; it <= nmain; it++) {
			double sr = 0.0, pr, pe;
			for (batch = 0; batch < nrunmh; batch++) {
				if (bbatch(&B, &S, &mv, 1, &pr, &pe) < 0) { SF_error("saom_bayes: out of memory\n"); return 198; }
			}
			nsave++;
			for (k = 0; k < KT; k++) SF_vstore((ST_int)(7 + k), (ST_int)nsave, S.th[k]);
			for (w = 0; w < nvar; w++) for (pd = 0; pd < nper; pd++) SF_vstore((ST_int)(7 + KT + w * nper + pd), (ST_int)nsave, B.rho[w * nper + pd]);
			for (pd = 0; pd < nper; pd++) sr += (double)B.ch[pd].R;
			SF_vstore((ST_int)(7 + KT + NR), (ST_int)nsave, sr);
			SF_vstore((ST_int)(7 + KT + NR + 1), (ST_int)nsave, S.llcur);
			sumR += sr;
		}
		SF_scal_save("__saom_bayes_improve1", (ST_double)iters_improve1);
		SF_scal_save("__saom_bayes_improve2", (ST_double)iters_improve2);
	}
	SF_scal_save("__saom_bayes_prof_steps", b_prof[0] / (double)CLOCKS_PER_SEC);
	SF_scal_save("__saom_bayes_prof_cache", b_prof[1] / (double)CLOCKS_PER_SEC);
	SF_scal_save("__saom_bayes_nsave", (ST_double)nsave);
	SF_scal_save("__saom_bayes_acc_rates", S.nRateProp > 0 ? S.sumRateAcc / S.nRateProp : 0.0);
	SF_scal_save("__saom_bayes_acc_theta", S.nEtaProp > 0 ? S.sumEtaAcc / S.nEtaProp : 0.0);
	SF_scal_save("__saom_bayes_scale_eta", S.scaleEta);
	SF_scal_save("__saom_bayes_scale_rate", S.scaleRate);
	SF_scal_save("__saom_bayes_acc_diag", mv.tried[0] + mv.tried[1] > 0 ? (mv.acc[0] + mv.acc[1]) / (mv.tried[0] + mv.tried[1]) : 0.0);
	SF_scal_save("__saom_bayes_acc_permute", mv.tried[2] > 0 ? mv.acc[2] / mv.tried[2] : 0.0);
	SF_scal_save("__saom_bayes_acc_insperm", mv.tried[3] > 0 ? mv.acc[3] / mv.tried[3] : 0.0);
	SF_scal_save("__saom_bayes_acc_delperm", mv.tried[4] > 0 ? mv.acc[4] / mv.tried[4] : 0.0);
	SF_scal_save("__saom_bayes_c0", B.c0[0]);
	SF_scal_save("__saom_bayes_meanR", nsave > 0 ? sumR / (double)nsave : 0.0);
	SF_scal_save("__saom_bayes_secs", (double)clock() / (double)CLOCKS_PER_SEC - t0);
	bctx_close(&B);
	free(S.th); free(S.thp); free(S.pmean); free(S.psd); free(S.Sig); free(S.L); free(S.z); free(S.rsd); free(S.rpm); free(S.rps); free(S.gshape); free(S.grate);
	free(rho0);
	(void)i; (void)n;
	return 0;
}

#endif
