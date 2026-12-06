/*
 * Copyright (C) 2026 Thomas U. Grund
 * This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
 * nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
 * Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
 * that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
 * or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
 */
/* ===================================================================
   saom_bayesh.c -- hierarchical Bayesian analysis of several groups (protocol 381): the model of multiSiena's multi_siena (Snijders, Koskinen and
   Ripley; Koskinen and Snijders 2023). #included by saom_sim.c after saom_ml.c; uses the chain machinery of saom_bayes.c (one directed network,
   no behavior).

   Group g (g = 1..G, Pg periods each, as RSiena requires the same number of waves) has the varying parameter vector v_g = (basic rates of its
   periods, randomly varying effects); the other effects (eta) are the same in every group. The groups are drawn from a normal distribution,
       v_g ~ N(mu, Sigma),   Sigma ~ inverse Wishart(df, df * priorSigma),   mu | Sigma ~ N(priorMu, Sigma / kappa)  (kappa = 0: flat),
   eta has a flat or a normal prior. Every iteration (a "batch", multi_siena's MCMCcycle): Metropolis-Hastings steps on the chain of ministeps
   of every period (the effects and rate of the period's group), then a Metropolis step for v_g of every group (random walk, group-specific
   scale factor), a Metropolis step for eta (all groups), and the Gibbs step for Sigma and mu.
   =================================================================== */

#ifndef SAOM_BAYESH_C_INCLUDED
#define SAOM_BAYESH_C_INCLUDED

/* the log-likelihood of the chain of period pd given the effects th (one network; the cache of change statistics must be current); storelp: keep the log probabilities of the ministeps */
static double bh_ll_pd(bctx_t *B, long pd, const double *th, int storelp) {
	bchain_t *c = &B->ch[pd];
	long r, h, k, n = B->n, Kw = B->Kn[0], ks = B->kst[0];
	double ll = 0.0;
	for (r = 0; r < c->R; r++) {
		const double *src = B->cache + c->off[r];
		double mx = -1e300, s = 0.0, lp;
		for (h = 0; h < n; h++) {
			double u = 0.0;
			if (B->useavail && src[h * ks + Kw] == 0.0) { B->u[h + 1] = -1e300; continue; }
			for (k = 0; k < Kw; k++) u += th[k] * src[h * ks + k];
			B->u[h + 1] = u;
			if (u > mx) mx = u;
		}
		for (h = 1; h <= n; h++) if (B->u[h] > -1e299) s += exp(B->u[h] - mx);
		lp = B->u[c->ej[r]] - (mx + log(s));
		if (storelp) c->lp[r] = lp;
		ll += lp;
	}
	return ll;
}

typedef struct {
	long K, Ke, Kr, G, Pg, p1, nper;
	int *rnd;			/* effect k randomly varying (1) or constant (0) */
	long *pos;			/* position of effect k in v_g (after the rates) or in eta */
	long *pgrp, *pq;		/* group (0-based) and period number within the group of every period */
	double *eta, *v, *mu, *Sig, *SigInv, *Lsig;	/* v: G x p1 */
	double *propL, *propEL;	/* Cholesky factors of the proposal covariance matrices (p1 x p1, Ke x Ke) */
	double *scaleG, scaleEta;
	double *peMean, *peSd;		/* normal prior of eta (sd 0: flat) */
	double *priorMu, *priorSig, priorDf, priorKappa;
	double *thb, *vnew, *zz;
	double *llg;			/* log-likelihood of every group at the current values */
	double *aprob;			/* acceptance probabilities of the last batch: G groups, then eta */
	double sumAcc[64], nProp[64];
} bh_t;

static void bh_th(const bh_t *S, const double *eta, const double *vg, double *th) {
	long k;
	for (k = 0; k < S->K; k++) th[k] = S->rnd[k] ? vg[S->Pg + S->pos[k]] : eta[S->pos[k]];
}
/* the log-likelihood of group g (its chains, the Poisson part of the rates) for the varying vector vg and the effects eta; storelp: keep the log probabilities */
static double bh_llgroup(bctx_t *B, bh_t *S, long g, const double *eta, const double *vg, int storelp) {
	long pd;
	double ll = 0.0;
	bh_th(S, eta, vg, S->thb);
	for (pd = 0; pd < S->nper; pd++) {
		double rho;
		if (S->pgrp[pd] != g) continue;
		rho = vg[S->pq[pd]];
		ll += bh_ll_pd(B, pd, S->thb, storelp) - (double)bna(B, pd) * rho + bcountw(B, pd, 0) * log(rho);
	}
	return ll;
}
static double bh_normlogdens(const bh_t *S, const double *x) {		/* -0.5 (x - mu)' Sigma^-1 (x - mu) */
	long i, j, p = S->p1;
	double q = 0.0;
	for (i = 0; i < p; i++) { double a = 0.0; for (j = 0; j < p; j++) a += S->SigInv[i * p + j] * (x[j] - S->mu[j]); q += (x[i] - S->mu[i]) * a; }
	return -0.5 * q;
}
/* set the chain's own effects and rate of every period of group g (the Metropolis-Hastings steps on the chains use them) */
static void bh_setgroup(bctx_t *B, bh_t *S, long g) {
	long pd;
	for (pd = 0; pd < S->nper; pd++) if (S->pgrp[pd] == g) B->rho[pd] = S->v[g * S->p1 + S->pq[pd]];
}
static int bh_invert(const double *A, long p, double *Ainv) { return bml_inverse(A, p, Ainv); }
static int bh_updatesigma(bh_t *S) {
	long i, j, p = S->p1;
	if (!bh_invert(S->Sig, p, S->SigInv)) return 0;
	for (i = 0; i < p; i++) for (j = 0; j < p; j++) S->SigInv[i * p + j] = 0.5 * (S->SigInv[i * p + j] + S->SigInv[j * p + i]);
	return 1;
}
/* one draw from the inverse Wishart distribution with nu degrees of freedom and scale matrix Sc (mean Sc / (nu - p - 1)) into out */
static int bh_invwishart(bctx_t *B, long p, double nu, const double *Sc, double *out) {
	double *Si = (double *)calloc((size_t)(p * p), sizeof(double)), *L = (double *)calloc((size_t)(p * p), sizeof(double)), *A = (double *)calloc((size_t)(p * p), sizeof(double)), *LA = (double *)calloc((size_t)(p * p), sizeof(double)), *W = (double *)calloc((size_t)(p * p), sizeof(double));
	long i, j, k;
	int ok = bml_inverse(Sc, p, Si) && bchol(Si, L, p);
	if (ok) {
		for (i = 0; i < p; i++) {
			A[i * p + i] = sqrt(2.0 * b_gamma(B, 0.5 * (nu - (double)i)));
			for (j = 0; j < i; j++) A[i * p + j] = b_norm(B);
		}
		for (i = 0; i < p; i++) for (j = 0; j < p; j++) { double s = 0.0; for (k = 0; k < p; k++) s += L[i * p + k] * A[k * p + j]; LA[i * p + j] = s; }
		for (i = 0; i < p; i++) for (j = 0; j < p; j++) { double s = 0.0; for (k = 0; k < p; k++) s += LA[i * p + k] * LA[j * p + k]; W[i * p + j] = s; }
		ok = bml_inverse(W, p, out);
	}
	free(Si); free(L); free(A); free(LA); free(W);
	return ok;
}
/* the Gibbs step for Sigma and mu given the group vectors (multi_siena's sampleMuSigma) */
static void bh_gibbs(bctx_t *B, bh_t *S) {
	long g, i, j, p = S->p1, G = S->G;
	double *vbar = (double *)calloc((size_t)p, sizeof(double)), *Q = (double *)calloc((size_t)(p * p), sizeof(double)), *Sc = (double *)calloc((size_t)(p * p), sizeof(double)), *Sn = (double *)calloc((size_t)(p * p), sizeof(double)), *L = (double *)calloc((size_t)(p * p), sizeof(double)), *z = (double *)calloc((size_t)p, sizeof(double)), *mm = (double *)calloc((size_t)p, sizeof(double));
	double kap = S->priorKappa, wfac;
	for (g = 0; g < G; g++) for (i = 0; i < p; i++) vbar[i] += S->v[g * p + i] / (double)G;
	for (g = 0; g < G; g++) for (i = 0; i < p; i++) for (j = 0; j < p; j++) Q[i * p + j] += (S->v[g * p + i] - vbar[i]) * (S->v[g * p + j] - vbar[j]);
	for (i = 0; i < p * p; i++) Sc[i] = S->priorDf * S->priorSig[i] + Q[i];
	if (kap > 0.0) { double f = kap * (double)G / (kap + (double)G); for (i = 0; i < p; i++) for (j = 0; j < p; j++) Sc[i * p + j] += f * (vbar[i] - S->priorMu[i]) * (vbar[j] - S->priorMu[j]); }
	if (bh_invwishart(B, p, S->priorDf + (double)G, Sc, Sn)) {
		for (i = 0; i < p * p; i++) S->Sig[i] = Sn[i];
		for (i = 0; i < p; i++) for (j = 0; j < i; j++) { double m = 0.5 * (S->Sig[i * p + j] + S->Sig[j * p + i]); S->Sig[i * p + j] = m; S->Sig[j * p + i] = m; }
		if (bchol(S->Sig, S->Lsig, p) && bh_updatesigma(S)) {
			wfac = 1.0 / (kap + (double)G);
			for (i = 0; i < p; i++) {
				z[i] = b_norm(B);
				mm[i] = ((double)G / (kap + (double)G)) * vbar[i] + (kap > 0.0 ? (kap / (kap + (double)G)) * S->priorMu[i] : 0.0);
			}
			for (i = 0; i < p; i++) { double s = 0.0; for (j = 0; j <= i; j++) s += S->Lsig[i * p + j] * z[j]; S->mu[i] = mm[i] + sqrt(wfac) * s; }
		}
	}
	free(vbar); free(Q); free(Sc); free(Sn); free(L); free(z); free(mm);
}

static int bh_batch(bctx_t *B, bh_t *S, bmoves_t *mv, int change, const long *nmpd, long nsampvar, long nsampconst) {
	long pd, g, q, k, it, p = S->p1, G = S->G, Ke = S->Ke;
	int anyacc = 0;
	for (g = 0; g < G; g++) {			/* the chain moves of every period use the effects and the rate of its group */
		bh_th(S, S->eta, S->v + g * p, S->thb);
		for (k = 0; k < S->K; k++) B->Pn[0].theta[k] = S->thb[k];
		for (pd = 0; pd < S->nper; pd++) if (S->pgrp[pd] == g) {
			B->rho[pd] = S->v[g * p + S->pq[pd]];
			for (q = 0; q < nmpd[pd]; q++) bmh_step(B, pd, mv);
		}
	}
	if (!bcache_build(B)) return -1;
	for (g = 0; g < G; g++) S->llg[g] = bh_llgroup(B, S, g, S->eta, S->v + g * p, 0);
	for (it = 0; it < nsampvar; it++) {
		for (g = 0; g < G; g++) {
			double *vg = S->v + g * p, la, sc = sqrt(S->scaleG[g]), llnew;
			int bad = 0;
			for (k = 0; k < p; k++) S->zz[k] = b_norm(B);
			for (k = 0; k < p; k++) { double s = 0.0; long l; for (l = 0; l <= k; l++) s += S->propL[k * p + l] * S->zz[l]; S->vnew[k] = vg[k] + sc * s; }
			for (k = 0; k < S->Pg; k++) if (S->vnew[k] < 0.01) bad = 1;
			if (bad) { S->aprob[g] = 0.0; (void)b_unif(B); continue; }
			llnew = bh_llgroup(B, S, g, S->eta, S->vnew, 0);
			la = llnew + bh_normlogdens(S, S->vnew) - S->llg[g] - bh_normlogdens(S, vg);
			S->aprob[g] = exp(la > 0.0 ? 0.0 : (la < -100.0 ? -100.0 : la));
			if (change && log(b_unif(B)) < la) {
				memcpy(vg, S->vnew, (size_t)p * sizeof(double));
				S->llg[g] = llnew; anyacc = 1;
				S->sumAcc[g] += 1.0;
				(void)bh_llgroup(B, S, g, S->eta, vg, 1);			/* keep the log probabilities of the ministeps of this group's chains */
			}
			else if (change) (void)0;
			else (void)b_unif(B);
			if (change) S->nProp[g] += 1.0;
		}
	}
	for (it = 0; it < nsampconst; it++) {
		if (Ke > 0) {
			double *en = (double *)malloc((size_t)Ke * sizeof(double)), llo = 0.0, lln = 0.0, lpo = 0.0, lpn = 0.0, la, sc = sqrt(S->scaleEta);
			for (k = 0; k < Ke; k++) S->zz[k] = b_norm(B);
			for (k = 0; k < Ke; k++) { double s = 0.0; long l; for (l = 0; l <= k; l++) s += S->propEL[k * Ke + l] * S->zz[l]; en[k] = S->eta[k] + sc * s; }
			for (g = 0; g < G; g++) { llo += S->llg[g]; lln += bh_llgroup(B, S, g, en, S->v + g * p, 0); }
			for (k = 0; k < Ke; k++) if (S->peSd[k] > 0.0) { lpo += bnormlp(S->eta[k], S->peMean[k], S->peSd[k]); lpn += bnormlp(en[k], S->peMean[k], S->peSd[k]); }
			la = lln + lpn - llo - lpo;
			S->aprob[G] = exp(la > 0.0 ? 0.0 : (la < -100.0 ? -100.0 : la));
			if (change && log(b_unif(B)) < la) {
				memcpy(S->eta, en, (size_t)Ke * sizeof(double)); anyacc = 1; S->sumAcc[G] += 1.0;
				for (g = 0; g < G; g++) S->llg[g] = bh_llgroup(B, S, g, S->eta, S->v + g * p, 1);
			}
			else if (!change) (void)b_unif(B);
			if (change) S->nProp[G] += 1.0;
			free(en);
		}
	}
	if (change && G > 1) bh_gibbs(B, S);
	return anyacc;
}

/* multi_siena's improveMH: scale factors of the group proposals and of the proposal of eta */
static int bh_improve(bctx_t *B, bh_t *S, bmoves_t *mv, const long *nmpd, long nsampvar, long nsampconst, long totruns, double target) {
	long NG = S->G + 1, iter = 0, b, j;
	double desired = target * (double)totruns, tol = (double)totruns / 20.0, actual[64], prev[64], mult[64];
	int nearGoal[64], farg[64], past[64];
	if (totruns <= 0) return 0;
	for (j = 0; j < NG; j++) { prev[j] = 0.0; nearGoal[j] = 0; farg[j] = 1; past[j] = 0; }
	for (;;) {
		iter++;
		for (j = 0; j < NG; j++) actual[j] = 0.0;
		for (b = 1; b <= totruns; b++) {
			if (bh_batch(B, S, mv, 0, nmpd, nsampvar, nsampconst) < 0) return -1;
			for (j = 0; j < NG; j++) actual[j] += S->aprob[j];
		}
		if (S->Ke == 0) actual[S->G] = desired;
		for (j = 0; j < NG; j++) {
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
		for (j = 0; j < S->G; j++) S->scaleG[j] *= mult[j];
		S->scaleEta *= mult[S->G];
		{ int done = 1; for (j = 0; j < NG; j++) if (past[j] < 2) done = 0; if (done || iter == 20) break; }
		for (j = 0; j < S->G; j++) if (S->scaleG[j] < 1e-15) return (int)iter;
	}
	return (int)iter;
}

/* BAYESHRUN|nend nbend nprewarm nwarm nmain nrunmh nimprove nmh nsampvar nsampconst seed mult targetmh geo  K Ke Kr G Pg
              rnd[K] pos[K]  theta0[K]  rho0[nper] (period order)  peMean[Ke] peSd[Ke]  priorMu[p1] priorSig[p1^2] priorDf priorKappa  propCov[p1^2]  propEta[Ke^2]
   output (frame columns 7 ...): eta[Ke], mu[p1], Sigma (lower triangle by rows, p1 (p1 + 1) / 2), v of the groups (G x p1, group by group), nchain, loglik */
static ST_retcode bayesh_run(char *arg) {
	bctx_t B;
	bh_t S;
	bmoves_t mv;
	const model_t *M;
	char *tok;
	long n, K, Ke, Kr, G, Pg, p1, nper, pd, g, i, j, k, it, batch, nend, nbend, nprewarm, nwarm, nmain, nrunmh, nimprove, nmhfix, nsampvar, nsampconst, nout, nsave = 0, nq;
	unsigned long long seed;
	double mult, targetmh, geo, *th0, *rho0, *propCov, *propEta, t0, accepts_earlier = 10.0, sumR = 0.0;
	long nmpd[64], *grpcopy, ngc = 0;
	if (b_nnet_req != 1) { b_nnet_req = 1; SF_error("saom_bayesh: one network only\n"); return 198; }
	if (!batch_cur->ready) { SF_error("saom_bayesh: no resident model (BATCHSETUP first)\n"); return 198; }
	if (!bmodel_ok(1, "saom_bayesh")) return 198;
	M = &batch_cur->M;
	n = M->n;
	if (M->nbehterms > 0 || M->grpcol <= 0 || !b_grp_req) { SF_error("saom_bayesh: one network without behavior in a model with groups (CHAINGRP first)\n"); return 198; }
	nper = batch_cur->P;
	K = M->nterms;
	memset(&S, 0, sizeof(S));
	tok = strtok(arg, " \t");
	if (!tok) return 198;
	nend = (long)atof(tok);
	nbend = next_long();
	nprewarm = next_long(); nwarm = next_long(); nmain = next_long(); nrunmh = next_long(); nimprove = next_long(); nmhfix = next_long(); nsampvar = next_long(); nsampconst = next_long();
	seed = (unsigned long long)next_double(); mult = next_double(); targetmh = next_double(); geo = next_double();
	if (next_long() != K) { SF_error("saom_bayesh: dimension mismatch\n"); return 198; }
	Ke = next_long(); Kr = next_long(); G = next_long(); Pg = next_long();
	p1 = Pg + Kr;
	if (Ke + Kr != K || G < 2 || G * Pg != nper || b_grp_nreq != nper || p1 > 40 || G > 60) { SF_error("saom_bayesh: bad dimensions (the groups need the same number of periods)\n"); return 198; }
	S.K = K; S.Ke = Ke; S.Kr = Kr; S.G = G; S.Pg = Pg; S.p1 = p1; S.nper = nper;
	S.rnd = (int *)calloc((size_t)K, sizeof(int)); S.pos = (long *)calloc((size_t)K, sizeof(long));
	S.pgrp = (long *)calloc((size_t)nper, sizeof(long)); S.pq = (long *)calloc((size_t)nper, sizeof(long));
	grpcopy = (long *)malloc((size_t)nper * sizeof(long));
	for (pd = 0; pd < nper; pd++) grpcopy[pd] = b_grp_req[pd];
	ngc = nper;
	{
		long cnt[64];
		for (g = 0; g < 64; g++) cnt[g] = 0;
		for (pd = 0; pd < nper; pd++) {
			long gg = grpcopy[pd] - 1;
			if (gg < 0 || gg >= G) { SF_error("saom_bayesh: bad group code\n"); return 198; }
			S.pgrp[pd] = gg; S.pq[pd] = cnt[gg]++;
		}
		for (g = 0; g < G; g++) if (cnt[g] != Pg) { SF_error("saom_bayesh: the groups need the same number of periods\n"); return 198; }
	}
	for (k = 0; k < K; k++) S.rnd[k] = (int)next_long();
	for (k = 0; k < K; k++) S.pos[k] = next_long();
	th0 = (double *)calloc((size_t)K, sizeof(double)); rho0 = (double *)calloc((size_t)nper, sizeof(double));
	for (k = 0; k < K; k++) th0[k] = next_double();
	for (pd = 0; pd < nper; pd++) rho0[pd] = next_double();
	S.peMean = (double *)calloc((size_t)(Ke > 0 ? Ke : 1), sizeof(double)); S.peSd = (double *)calloc((size_t)(Ke > 0 ? Ke : 1), sizeof(double));
	for (k = 0; k < Ke; k++) S.peMean[k] = next_double();
	for (k = 0; k < Ke; k++) S.peSd[k] = next_double();
	S.priorMu = (double *)calloc((size_t)p1, sizeof(double)); S.priorSig = (double *)calloc((size_t)(p1 * p1), sizeof(double));
	for (k = 0; k < p1; k++) S.priorMu[k] = next_double();
	for (k = 0; k < p1 * p1; k++) S.priorSig[k] = next_double();
	S.priorDf = next_double(); S.priorKappa = next_double();
	propCov = (double *)calloc((size_t)(p1 * p1), sizeof(double)); propEta = (double *)calloc((size_t)(Ke * Ke > 0 ? Ke * Ke : 1), sizeof(double));
	for (k = 0; k < p1 * p1; k++) propCov[k] = next_double();
	for (k = 0; k < Ke * Ke; k++) propEta[k] = next_double();
	if (wire_parse_error) { SF_error("saom_bayesh: argument string too short\n"); return 198; }
	if (nrunmh < 1) nrunmh = 1;
	nout = Ke + p1 + p1 * (p1 + 1) / 2 + G * p1 + 2;
	if ((long)SF_nvars() < 6 + nout || (long)SF_nobs() < (nmain > nend ? (nmain > nbend ? nmain : nbend) : (nend > nbend ? nend : nbend))) { SF_error("saom_bayesh: frame too small\n"); return 198; }
	S.eta = (double *)calloc((size_t)(Ke > 0 ? Ke : 1), sizeof(double)); S.v = (double *)calloc((size_t)(G * p1), sizeof(double));
	S.mu = (double *)calloc((size_t)p1, sizeof(double)); S.Sig = (double *)calloc((size_t)(p1 * p1), sizeof(double)); S.SigInv = (double *)calloc((size_t)(p1 * p1), sizeof(double)); S.Lsig = (double *)calloc((size_t)(p1 * p1), sizeof(double));
	S.propL = (double *)calloc((size_t)(p1 * p1), sizeof(double)); S.propEL = (double *)calloc((size_t)(Ke * Ke > 0 ? Ke * Ke : 1), sizeof(double));
	S.scaleG = (double *)calloc((size_t)G, sizeof(double)); S.thb = (double *)calloc((size_t)K, sizeof(double)); S.vnew = (double *)calloc((size_t)p1, sizeof(double)); S.zz = (double *)calloc((size_t)(p1 > Ke ? p1 : (Ke > 0 ? Ke : 1)), sizeof(double));
	S.llg = (double *)calloc((size_t)G, sizeof(double)); S.aprob = (double *)calloc((size_t)(G + 1), sizeof(double));
	for (k = 0; k < K; k++) if (!S.rnd[k]) S.eta[S.pos[k]] = th0[k];
	for (g = 0; g < G; g++) {
		for (pd = 0; pd < nper; pd++) if (S.pgrp[pd] == g) S.v[g * p1 + S.pq[pd]] = rho0[pd];
		for (k = 0; k < K; k++) if (S.rnd[k]) S.v[g * p1 + Pg + S.pos[k]] = th0[k];
	}
	for (i = 0; i < p1; i++) { for (g = 0; g < G; g++) S.mu[i] += S.v[g * p1 + i] / (double)G; }
	for (i = 0; i < p1 * p1; i++) S.Sig[i] = S.priorSig[i];
	if (!bchol(S.Sig, S.Lsig, p1) || !bh_updatesigma(&S)) { for (i = 0; i < p1 * p1; i++) S.Sig[i] = (i % (p1 + 1) == 0) ? 1.0 : 0.0; bchol(S.Sig, S.Lsig, p1); bh_updatesigma(&S); }
	if (!bchol(propCov, S.propL, p1)) { for (i = 0; i < p1 * p1; i++) propCov[i] = (i % (p1 + 1) == 0) ? 0.1 : 0.0; bchol(propCov, S.propL, p1); }
	if (Ke > 0 && !bchol(propEta, S.propEL, Ke)) { for (i = 0; i < Ke * Ke; i++) propEta[i] = (i % (Ke + 1) == 0) ? 0.01 : 0.0; bchol(propEta, S.propEL, Ke); }
	{ int orc = bctx_open(&B, 1, nend, nbend, seed, th0, rho0, mult, nmhfix, nmpd);
	  if (orc < 0) { SF_error("saom_bayesh: no admissible order of the observed changes\n"); return 198; }
	  if (!orc) { SF_error("saom_bayesh: out of memory\n"); return 198; } }
	B.geo = geo;
	for (g = 0; g < G; g++) S.scaleG[g] = 2.38 * 2.38 / (double)p1;
	S.scaleEta = Ke > 0 ? 2.38 * 2.38 / (double)Ke : 1.0;
	t0 = (double)clock() / (double)CLOCKS_PER_SEC;
	memset(&mv, 0, sizeof(mv));
	for (g = 0; g < G; g++) { bh_setgroup(&B, &S, g); (void)bh_llgroup(&B, &S, g, S.eta, S.v + g * p1, 1); }
	{
		long imp1 = 0, imp2 = 0;
		for (it = 1; it <= nprewarm; it++) {			/* pre-warming */
			double accepts = 0.0;
			for (batch = 0; batch < nrunmh; batch++) { int a = bh_batch(&B, &S, &mv, 1, nmpd, nsampvar, nsampconst); if (a < 0) { SF_error("saom_bayesh: out of memory\n"); return 198; } accepts += a; }
			if ((accepts > accepts_earlier ? accepts : accepts_earlier) <= 0.0) break;
			accepts_earlier = accepts;
		}
		imp1 = bh_improve(&B, &S, &mv, nmpd, nsampvar, nsampconst, nimprove, targetmh);
		for (it = 1; it <= nwarm; it++) for (batch = 0; batch < nrunmh; batch++) if (bh_batch(&B, &S, &mv, 1, nmpd, nsampvar, nsampconst) < 0) { SF_error("saom_bayesh: out of memory\n"); return 198; }
		imp2 = bh_improve(&B, &S, &mv, nmpd, nsampvar, nsampconst, nimprove, targetmh);
		B.adaptc0 = 0;
		memset(&mv, 0, sizeof(mv));
		for (j = 0; j < 64; j++) { S.sumAcc[j] = 0.0; S.nProp[j] = 0.0; }
		for (it = 1; it <= nmain; it++) {
			double sr = 0.0;
			long col;
			for (batch = 0; batch < nrunmh; batch++) if (bh_batch(&B, &S, &mv, 1, nmpd, nsampvar, nsampconst) < 0) { SF_error("saom_bayesh: out of memory\n"); return 198; }
			nsave++;
			col = 7;
			for (k = 0; k < Ke; k++) SF_vstore((ST_int)col++, (ST_int)nsave, S.eta[k]);
			for (i = 0; i < p1; i++) SF_vstore((ST_int)col++, (ST_int)nsave, S.mu[i]);
			for (i = 0; i < p1; i++) for (j = 0; j <= i; j++) SF_vstore((ST_int)col++, (ST_int)nsave, S.Sig[i * p1 + j]);
			for (g = 0; g < G; g++) for (i = 0; i < p1; i++) SF_vstore((ST_int)col++, (ST_int)nsave, S.v[g * p1 + i]);
			for (pd = 0; pd < nper; pd++) sr += (double)B.ch[pd].R;
			SF_vstore((ST_int)col++, (ST_int)nsave, sr);
			{ double tl = 0.0; for (g = 0; g < G; g++) tl += S.llg[g]; SF_vstore((ST_int)col++, (ST_int)nsave, tl); }
			sumR += sr;
		}
		SF_scal_save("__saom_bayes_improve1", (ST_double)imp1);
		SF_scal_save("__saom_bayes_improve2", (ST_double)imp2);
	}
	nq = 0; for (g = 0; g < G; g++) if (S.nProp[g] > 0) nq++;
	{ double sa = 0.0, np = 0.0; for (g = 0; g < G; g++) { sa += S.sumAcc[g]; np += S.nProp[g]; } SF_scal_save("__saom_bayes_acc_groups", np > 0 ? sa / np : 0.0); }
	SF_scal_save("__saom_bayes_acc_theta", S.nProp[G] > 0 ? S.sumAcc[G] / S.nProp[G] : 0.0);
	SF_scal_save("__saom_bayes_nsave", (ST_double)nsave);
	SF_scal_save("__saom_bayes_acc_diag", mv.tried[0] + mv.tried[1] > 0 ? (mv.acc[0] + mv.acc[1]) / (mv.tried[0] + mv.tried[1]) : 0.0);
	SF_scal_save("__saom_bayes_acc_permute", mv.tried[2] > 0 ? mv.acc[2] / mv.tried[2] : 0.0);
	SF_scal_save("__saom_bayes_acc_insperm", mv.tried[3] > 0 ? mv.acc[3] / mv.tried[3] : 0.0);
	SF_scal_save("__saom_bayes_acc_delperm", mv.tried[4] > 0 ? mv.acc[4] / mv.tried[4] : 0.0);
	SF_scal_save("__saom_bayes_meanR", nsave > 0 ? sumR / (double)nsave : 0.0);
	SF_scal_save("__saom_bayes_secs", (double)clock() / (double)CLOCKS_PER_SEC - t0);
	SF_scal_save("__saom_bayes_scale_eta", S.scaleEta);
	bctx_close(&B);
	free(S.rnd); free(S.pos); free(S.pgrp); free(S.pq); free(grpcopy); free(th0); free(rho0); free(S.peMean); free(S.peSd); free(S.priorMu); free(S.priorSig);
	free(propCov); free(propEta); free(S.eta); free(S.v); free(S.mu); free(S.Sig); free(S.SigInv); free(S.Lsig); free(S.propL); free(S.propEL); free(S.scaleG); free(S.thb); free(S.vnew); free(S.zz); free(S.llg); free(S.aprob);
	(void)n; (void)ngc; (void)nq;
	return 0;
}

#endif
