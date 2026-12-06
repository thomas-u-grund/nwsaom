/*
 * Copyright (C) 2026 Thomas U. Grund
 * This file is part of nwsaom, a Stata package derived from the R package 'RSiena' (Ripley, R. M., Snijders, T. A. B., Boda, Z., Voros, A., Preciado, P. and contributors; GPL-2 | GPL-3).
 * nwsaom is free software: you can redistribute it and/or modify it under the terms of the GNU General
 * Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
 * that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
 * or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
 */
/* ===================================================================
   saom_ml.c -- maximum likelihood estimation of a SAOM (nwsaom, option ml): the Robbins-Monro algorithm on the score
   function of the augmented data (the chain of ministeps), as RSiena's siena07(maxlike = TRUE) (Snijders, Koskinen &
   Schweinberger 2010; Siena algorithms, chapters 10 and 11). #included by saom_sim.c after saom_bayes.c, which provides the
   chain machinery (moves, cache of change statistics).

   Complete-data score for the objective-function effects: sum over ministeps of (statistic change of the chosen option -
   expected change under the choice probabilities); for a rate: R/rho - n (R = number of ministeps of the period, n actors).
   The complete-data information is the sum of the variances of the change statistic under the choice probabilities (R/rho^2 for
   a rate); the estimated information matrix is its mean minus the covariance matrix of the scores (Louis).
   Phase 1 estimates that information at the start values, phase 2 (nsub subphases of n2start*2.52^(k-1) iterations, gain
   halved every subphase) updates theta <- theta + gain * information^-1 * score after every iteration and averages theta over the
   last subphase, phase 3 (n3 iterations at the final values) gives the covariance matrix (mean information - covariance of
   the scores)^-1 and the convergence t-ratios (mean score / its standard deviation). The chain continues from iteration to iteration.
   =================================================================== */

#ifndef SAOM_ML_C_INCLUDED
#define SAOM_ML_C_INCLUDED

/* solve A x = b for a positive definite A (n x n, row major) by Cholesky; returns 0 if A is not positive definite */
static int bml_solve(const double *A, long n, const double *b, double *x) {
	double *L = (double *)malloc((size_t)(n * n) * sizeof(double)), *y = (double *)malloc((size_t)n * sizeof(double));
	long i, j;
	int ok = bchol(A, L, n);
	if (ok) {
		for (i = 0; i < n; i++) { double s = b[i]; for (j = 0; j < i; j++) s -= L[i * n + j] * y[j]; y[i] = s / L[i * n + i]; }
		for (i = n - 1; i >= 0; i--) { double s = y[i]; for (j = i + 1; j < n; j++) s -= L[j * n + i] * x[j]; x[i] = s / L[i * n + i]; }
	}
	free(L); free(y);
	return ok;
}
static int bml_inverse(const double *A, long n, double *Ainv) {
	long i, j;
	double *e = (double *)calloc((size_t)n, sizeof(double)), *x = (double *)calloc((size_t)n, sizeof(double));
	int ok = 1;
	for (j = 0; j < n && ok; j++) {
		e[j] = 1.0;
		ok = bml_solve(A, n, e, x);
		e[j] = 0.0;
		for (i = 0; i < n; i++) Ainv[i * n + j] = x[i];
	}
	free(e); free(x);
	return ok;
}

/* the score S (the KT effects, then the rates: one per period for the network, then one per period for the behavior) and the complete-data
   information H ((KT+NR)^2) of the current chains at (th, rho); the cache of change statistics must be current */
static void bml_score(bctx_t *B, const double *th, double *S, double *H) {
	long pd, r, h, k, l, n = B->n, K = B->K, Kb = B->Kb, KT = B->KT, NR = B->nper * B->nvar, KP = KT + NR;
	double *E = (double *)calloc((size_t)KT, sizeof(double)), *EE = (double *)calloc((size_t)(KT * KT), sizeof(double)), *w = (double *)calloc((size_t)(n + 3), sizeof(double));
	double cnt[MAXNETS + 1];
	const double *thB = th + K;
	for (k = 0; k < KP; k++) S[k] = 0.0;
	for (k = 0; k < KP * KP; k++) H[k] = 0.0;
	for (pd = 0; pd < B->nper; pd++) {
		bchain_t *c = &B->ch[pd];
		for (h = 0; h <= MAXNETS; h++) cnt[h] = 0.0;
		for (r = 0; r < c->R; r++) {
			const double *src = B->cache + c->off[r];
			cnt[c->ek[r]] += 1.0;
			if (c->ek[r] < B->nnet) {
				int wv = c->ek[r];
				long Kw = B->Kn[wv], ks = B->kst[wv], o = B->koff[wv];
				const double *thw = th + o;
				double mx = -1e300, Z = 0.0;
				for (h = 0; h < n; h++) {
					double u = 0.0;
					if (B->useavail && src[h * ks + Kw] == 0.0) { w[h] = -1e300; continue; }
					for (k = 0; k < Kw; k++) u += thw[k] * src[h * ks + k];
					w[h] = u;
					if (u > mx) mx = u;
				}
				for (h = 0; h < n; h++) { w[h] = (w[h] > -1e299) ? exp(w[h] - mx) : 0.0; Z += w[h]; }
				for (k = 0; k < Kw; k++) E[k] = 0.0;
				for (k = 0; k < Kw * Kw; k++) EE[k] = 0.0;
				for (h = 0; h < n; h++) {
					double p = w[h] / Z;
					const double *ch = src + h * ks;
					for (k = 0; k < Kw; k++) {
						double pk = p * ch[k];
						if (pk == 0.0) continue;
						E[k] += pk;
						for (l = 0; l <= k; l++) EE[k * Kw + l] += pk * ch[l];
					}
				}
				{
					const double *cj = src + (size_t)(c->ej[r] - 1) * (size_t)ks;
					for (k = 0; k < Kw; k++) S[o + k] += cj[k] - E[k];
				}
				for (k = 0; k < Kw; k++) for (l = 0; l <= k; l++) H[(o + k) * KP + o + l] += EE[k * Kw + l] - E[k] * E[l];
			}
			else {
				double uD = 0.0, uU = 0.0, mx = 0.0, Z, pD = 0.0, pU = 0.0, p0;
				int hd = src[2 * Kb] != 0.0, hu = src[2 * Kb + 1] != 0.0;
				for (k = 0; k < Kb; k++) { uD += thB[k] * src[k]; uU += thB[k] * src[Kb + k]; }
				if (hd && uD > mx) mx = uD;
				if (hu && uU > mx) mx = uU;
				p0 = exp(-mx); Z = p0;
				if (hd) { pD = exp(uD - mx); Z += pD; }
				if (hu) { pU = exp(uU - mx); Z += pU; }
				pD /= Z; pU /= Z;
				for (k = 0; k < Kb; k++) {
					double ek = pD * src[k] + pU * src[Kb + k];
					double chosen = (c->ej[r] < 0) ? src[k] : (c->ej[r] > 0 ? src[Kb + k] : 0.0);
					S[K + k] += chosen - ek;
					for (l = 0; l <= k; l++) {
						double eel = pD * src[k] * src[l] + pU * src[Kb + k] * src[Kb + l];
						double el = pD * src[l] + pU * src[Kb + l];
						H[(K + k) * KP + (K + l)] += eel - ek * el;
					}
				}
			}
		}
		for (h = 0; h < B->nvar; h++) {
			long q = KT + h * B->nper + pd;
			S[q] = cnt[h] / B->rho[h * B->nper + pd] - (double)bna(B, pd);
			H[q * KP + q] = cnt[h] / (B->rho[h * B->nper + pd] * B->rho[h * B->nper + pd]);
		}
	}
	for (k = 0; k < KP; k++) for (l = k + 1; l < KP; l++) H[k * KP + l] = H[l * KP + k];
	free(E); free(EE); free(w);
}

typedef struct {
	long N;
	double *sS, *sSS, *sH, *sTh;
} bml_acc_t;
static void bml_acc_init(bml_acc_t *A, long KP) {
	A->N = 0;
	A->sS = (double *)calloc((size_t)KP, sizeof(double)); A->sSS = (double *)calloc((size_t)(KP * KP), sizeof(double));
	A->sH = (double *)calloc((size_t)(KP * KP), sizeof(double)); A->sTh = (double *)calloc((size_t)KP, sizeof(double));
}
static void bml_acc_reset(bml_acc_t *A, long KP) {
	A->N = 0;
	memset(A->sS, 0, (size_t)KP * sizeof(double)); memset(A->sSS, 0, (size_t)(KP * KP) * sizeof(double));
	memset(A->sH, 0, (size_t)(KP * KP) * sizeof(double)); memset(A->sTh, 0, (size_t)KP * sizeof(double));
}
static void bml_acc_free(bml_acc_t *A) { free(A->sS); free(A->sSS); free(A->sH); free(A->sTh); }
static void bml_acc_add(bml_acc_t *A, long KP, const double *S, const double *H, const double *x) {
	long k, l;
	A->N++;
	for (k = 0; k < KP; k++) {
		A->sS[k] += S[k]; A->sTh[k] += x[k];
		for (l = 0; l < KP; l++) { A->sSS[k * KP + l] += S[k] * S[l]; A->sH[k * KP + l] += H[k * KP + l]; }
	}
}
/* information estimate = mean complete information - covariance of the scores; returns 1 if positive definite */
static int bml_info(const bml_acc_t *A, long KP, double *I, double *Hbar, double *Cov) {
	long k, l;
	double nn = (double)A->N;
	for (k = 0; k < KP; k++) for (l = 0; l < KP; l++) {
		double m = (A->sSS[k * KP + l] - A->sS[k] * A->sS[l] / nn) / (nn - 1.0);
		Cov[k * KP + l] = m;
		Hbar[k * KP + l] = A->sH[k * KP + l] / nn;
		I[k * KP + l] = Hbar[k * KP + l] - m;
	}
	{ double *L = (double *)malloc((size_t)(KP * KP) * sizeof(double)); int ok = bchol(I, L, KP); free(L); return ok; }
}

static ST_retcode ml_run(char *arg) {
	bctx_t B;
	const model_t *M;
	int nnet;
	long n, K, Kb, KT, nper, NR, KP, pd, k, l, it, nend, nbend, n1, nsub, n2start, n3, nmhfix, sub, nb, nvar;
	unsigned long long seed;
	double mult, gain, geo, t0, *th, *rho0, *S, *H, *I, *Hbar, *Cov, *step, *thavg, *tconv, *cov;
	long nmpd[64];
	bml_acc_t A;
	bmoves_t mv;
	int okinfo, okfinal;
	char *tok;
	nnet = b_nnet_req; b_nnet_req = 1;
	if (!batch_cur->ready) { SF_error("saom_ml: no resident model (BATCHSETUP first)\n"); return 198; }
	if (!bmodel_ok(nnet, "saom_ml")) return 198;
	M = &bbs_n(nnet, 0)->M;
	n = M->n; K = 0; for (k = 0; k < nnet; k++) K += bbs_n(nnet, (int)k)->M.nterms;
	Kb = M->nbehterms > 0 ? M->nbehterms : 0; KT = K + Kb; nper = bbs_n(nnet, 0)->P; nvar = nnet + (Kb > 0 ? 1 : 0); NR = nper * nvar; KP = KT + NR;
	tok = strtok(arg, " \t");
	if (!tok) return 198;
	nend = (long)atof(tok);
	nbend = next_long();
	n1 = next_long(); nsub = next_long(); n2start = next_long(); n3 = next_long(); nmhfix = next_long();
	seed = (unsigned long long)next_double(); mult = next_double(); gain = next_double(); geo = next_double();
	if (next_long() != K || next_long() != Kb || next_long() != nper) { SF_error("saom_ml: dimension mismatch\n"); return 198; }
	th = (double *)calloc((size_t)KP, sizeof(double)); rho0 = (double *)calloc((size_t)NR, sizeof(double));
	for (k = 0; k < KT; k++) th[k] = next_double();
	for (pd = 0; pd < NR; pd++) { rho0[pd] = next_double(); th[KT + pd] = rho0[pd]; }
	if (wire_parse_error) { SF_error("saom_ml: argument string too short\n"); return 198; }
	if ((long)SF_nvars() < 6 + 3 + KP || (long)SF_nobs() < (KP > nend ? (KP > nbend ? KP : nbend) : (nend > nbend ? nend : nbend))) { SF_error("saom_ml: frame too small\n"); return 198; }
	{ int orc = bctx_open(&B, nnet, nend, nbend, seed, th, rho0, mult, nmhfix, nmpd);
	  if (orc < 0) { SF_error("saom_ml: no admissible order of the observed changes under the constraints between the networks\n"); return 198; }
	  if (!orc) { SF_error("saom_ml: out of memory\n"); return 198; } }
	B.geo = geo;
	S = (double *)calloc((size_t)KP, sizeof(double)); H = (double *)calloc((size_t)(KP * KP), sizeof(double));
	I = (double *)calloc((size_t)(KP * KP), sizeof(double)); Hbar = (double *)calloc((size_t)(KP * KP), sizeof(double)); Cov = (double *)calloc((size_t)(KP * KP), sizeof(double));
	step = (double *)calloc((size_t)KP, sizeof(double)); thavg = (double *)calloc((size_t)KP, sizeof(double));
	tconv = (double *)calloc((size_t)KP, sizeof(double)); cov = (double *)calloc((size_t)(KP * KP), sizeof(double));
	bml_acc_init(&A, KP);
	memset(&mv, 0, sizeof(mv));
	t0 = (double)clock() / (double)CLOCKS_PER_SEC;
#define ML_ITER() do { \
		for (pd = 0; pd < nper; pd++) for (nb = 0; nb < nmpd[pd]; nb++) bmh_step(&B, pd, &mv); \
		if (!bcache_build(&B)) { SF_error("saom_ml: out of memory\n"); return 198; } \
		bml_score(&B, th, S, H); \
	} while (0)
#define ML_SET() do { \
		bsettheta(&B, th); \
		for (pd = 0; pd < NR; pd++) B.rho[pd] = th[KT + pd]; \
		(void)bcache_ll(&B, th, 1); \
	} while (0)
	/* burn-in and phase 1 */
	for (it = 0; it < 20; it++) ML_ITER();
	for (it = 0; it < n1; it++) { ML_ITER(); bml_acc_add(&A, KP, S, H, th); }
	okinfo = bml_info(&A, KP, I, Hbar, Cov);
	if (!okinfo) { memcpy(I, Hbar, (size_t)(KP * KP) * sizeof(double)); for (k = 0; k < KP * KP; k++) I[k] *= 0.5; }
	/* phase 2 */
	{
		double len = (double)n2start;
		for (sub = 1; sub <= nsub; sub++) {
			long n2 = (long)(len + 0.5);
			double a = gain / pow(2.0, (double)(sub - 1));
			bml_acc_reset(&A, KP);
			for (it = 0; it < n2; it++) {
				ML_ITER();
				bml_acc_add(&A, KP, S, H, th);
				if (!bml_solve(I, KP, S, step)) for (k = 0; k < KP; k++) step[k] = S[k] / (I[k * KP + k] > 1e-8 ? I[k * KP + k] : 1.0);
				for (k = 0; k < KP; k++) {
					double d = a * step[k];
					if (d > 1.0) d = 1.0;
					if (d < -1.0) d = -1.0;
					if (k >= KT && fabs(d) > 0.3 * th[k]) d = (d > 0 ? 0.3 : -0.3) * th[k];
					th[k] += d;
				}
				for (pd = 0; pd < NR; pd++) if (th[KT + pd] < 0.01) th[KT + pd] = 0.01;
				ML_SET();
			}
			{ /* the averaged values start the next subphase; the information is refreshed from this subphase */
				double nn = (double)A.N;
				for (k = 0; k < KP; k++) thavg[k] = A.sTh[k] / nn;
				if (bml_info(&A, KP, I, Hbar, Cov)) okinfo = 1;
				else { memcpy(I, Hbar, (size_t)(KP * KP) * sizeof(double)); for (k = 0; k < KP * KP; k++) I[k] *= 0.5; }
				for (k = 0; k < KP; k++) th[k] = thavg[k];
				ML_SET();
			}
			len *= 2.52;
		}
	}
	/* phase 3 */
	for (it = 0; it < 10; it++) ML_ITER();
	bml_acc_reset(&A, KP);
	for (it = 0; it < n3; it++) { ML_ITER(); bml_acc_add(&A, KP, S, H, th); }
	okfinal = bml_info(&A, KP, I, Hbar, Cov);
	for (k = 0; k < KP; k++) {
		double nn = (double)A.N, m = A.sS[k] / nn, sd = sqrt(Cov[k * KP + k]);
		tconv[k] = sd > 0.0 ? m / sd : 0.0;
	}
	if (okfinal) okfinal = bml_inverse(I, KP, cov);
	if (!okfinal) { /* not positive definite: fall back on the inverse of the complete-data information */
		if (!bml_inverse(Hbar, KP, cov)) for (k = 0; k < KP * KP; k++) cov[k] = SV_missval;
	}
	for (k = 0; k < KP; k++) {
		SF_vstore(7, (ST_int)(k + 1), th[k]);
		SF_vstore(8, (ST_int)(k + 1), tconv[k]);
		for (l = 0; l < KP; l++) SF_vstore((ST_int)(9 + l), (ST_int)(k + 1), cov[k * KP + l]);
		SF_vstore((ST_int)(9 + KP), (ST_int)(k + 1), A.sS[k] / (double)A.N);
	}
	SF_scal_save("__saom_ml_okinfo", (ST_double)okfinal);
	SF_scal_save("__saom_ml_secs", (double)clock() / (double)CLOCKS_PER_SEC - t0);
	{ double sr = 0.0; for (pd = 0; pd < nper; pd++) sr += (double)B.ch[pd].R; SF_scal_save("__saom_ml_meanR", sr); }
	(void)n;
	bml_acc_free(&A);
	bctx_close(&B);
	free(th); free(rho0); free(S); free(H); free(I); free(Hbar); free(Cov); free(step); free(thavg); free(tconv); free(cov);
	return 0;
}

#endif
