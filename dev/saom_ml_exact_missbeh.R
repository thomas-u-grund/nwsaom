# Exact observed-data score of a 3-actor network + behavior (levels 0..2) model, two periods, with MISSING data: network dyad (1,2) missing at the start,
# (2,3) missing at the end of period 1 (= start of period 2); behavior of actor 1 missing in wave 1, of actor 2 in wave 2; wave 3 complete. The start values of missing entries follow RSiena's prior
# (network: Bernoulli with the observed density ties / (n*n - missing); behavior: the observed frequencies of the values among the non-missing actors).
# Rscript dev/saom_ml_exact_missbeh.R : the mean complete-data score of nwsaom's chain (e(ml_score)) must equal it.
n <- 3
mE <- 3.1133333   # the centring constant of the network effect behegox (fitted Glasgow data used by the test)
m <- 13 / 9       # the overall mean of the imputed behavior values (the centring of the behavior effects)
dyi <- as.matrix(expand.grid(i = 1:n, j = 1:n)); dyi <- dyi[dyi[, 1] != dyi[, 2], ]
nd <- nrow(dyi); NS <- 2^nd; NZ <- 3^n; S <- NS * NZ
kof <- function(i, j) which(dyi[, 1] == i & dyi[, 2] == j)
toA <- function(s) { A <- matrix(0, n, n); A[dyi] <- bitwAnd(bitwShiftR(s, 0:(nd - 1)), 1); A }
toZ <- function(c) { z <- numeric(n); for (i in 1:n) { z[i] <- c %% 3; c <- c %/% 3 }; z }
idxZ <- function(z) sum(z * 3^(0:(n - 1)))
A <- list(rbind(c(0,0,0), c(0,0,1), c(0,0,0)), rbind(c(0,1,1), c(1,0,1), c(0,0,0)), rbind(c(0,0,1), c(1,0,1), c(0,1,0)))
M <- list(rbind(c(0,1,0), c(0,0,0), c(0,0,0)), rbind(c(0,0,0), c(0,0,1), c(0,0,0)), matrix(0, 3, 3))
Z <- list(c(NA, 1, 2), c(1, NA, 2), c(1, 2, 2))
if (Sys.getenv("NONET") == "1") M <- list(matrix(0, 3, 3), matrix(0, 3, 3), matrix(0, 3, 3))
if (Sys.getenv("NOBS") == "1") Z[[1]][1] <- 1
if (Sys.getenv("NOBE") == "1") Z[[2]][2] <- 1
off <- row(A[[1]]) != col(A[[1]])
Pmat <- function(th, rho) {
	Pm <- matrix(0, S, S); srho <- sum(rho)
	for (c in 0:(NZ - 1)) { z <- toZ(c)
		for (s in 0:(NS - 1)) { Ao <- toA(s); from <- s + NS * c + 1
			for (i in 1:n) {
				u <- numeric(n)
				for (j in 1:n) if (j != i) { sg <- if (Ao[i, j] == 1) -1 else 1; u[j] <- th[1] * sg + th[2] * sg * Ao[j, i] + th[3] * sg * (z[i] - mE) }
				p <- exp(u) / sum(exp(u))
				for (j in 1:n) { to <- if (j == i) from else bitwXor(s, 2^(kof(i, j) - 1)) + NS * c + 1; Pm[from, to] <- Pm[from, to] + (rho[1] / srho) * p[j] / n }
				od <- sum(Ao[i, ]); avg <- if (od > 0) sum(Ao[i, ] * z) / od - m else 0
				cand <- c(); ub <- c()
				for (d in c(-1, 0, 1)) { if (z[i] + d < 0 || z[i] + d > 2) next
					ch <- if (d == 0) 0 else th[4] * d + th[5] * (2 * (z[i] - m) + d) * d + th[6] * d * avg
					cand <- c(cand, d); ub <- c(ub, ch) }
				pb <- exp(ub) / sum(exp(ub))
				for (q in seq_along(cand)) { z2v <- z; z2v[i] <- z[i] + cand[q]; to <- s + NS * idxZ(z2v) + 1; Pm[from, to] <- Pm[from, to] + (rho[2] / srho) * pb[q] / n }
			} } }
	Pm
}
sets <- lapply(1:2, function(p) {
	A1 <- A[[p]]; M1 <- M[[p]]; z1 <- Z[[p]]; A2 <- A[[p + 1]]; M2 <- M[[p + 1]]; z2 <- Z[[p + 1]]
	dens <- sum(A1[M1 == 0 & off]) / (n * n - sum(M1))
	fr <- table(factor(z1[!is.na(z1)], levels = 0:2)) / sum(!is.na(z1))
	cat("period", p, "prior density", dens, " freq", fr, "\n")
	w0 <- numeric(S); e0 <- logical(S)
	for (c in 0:(NZ - 1)) { z <- toZ(c)
		for (s in 0:(NS - 1)) { Ao <- toA(s)
			okA1 <- all(Ao[M1 == 0 & off] == A1[M1 == 0 & off]); okz1 <- all(z[!is.na(z1)] == z1[!is.na(z1)])
			if (okA1 && okz1) w0[s + NS * c + 1] <- prod(ifelse(Ao[M1 == 1] == 1, dens, 1 - dens)) * prod(fr[z[is.na(z1)] + 1])
			e0[s + NS * c + 1] <- all(Ao[M2 == 0 & off] == A2[M2 == 0 & off]) && all(z[!is.na(z2)] == z2[!is.na(z2)])
		} }
	list(w0 = w0, e0 = e0)
})
logL <- function(th, rN, rB) {
	tot <- 0
	for (p in 1:2) {
		Pm <- Pmat(th, c(rN[p], rB[p])); v <- sets[[p]]$w0; lam <- n * (rN[p] + rB[p]); L <- 0
		for (R in 0:150) { L <- L + exp(-lam + R * log(lam) - lgamma(R + 1)) * sum(v[sets[[p]]$e0]); v <- as.vector(v %*% Pm) }
		tot <- tot + log(L)
	}
	tot
}
th0 <- c(-0.8, 0.5, 0.3, 0.4, -0.3, 0.6); rN <- c(3, 3); rB <- c(2, 2); h <- 1e-4
g <- numeric(10)
for (k in 1:6) { a <- th0; b <- th0; a[k] <- a[k] + h; b[k] <- b[k] - h; g[k] <- (logL(a, rN, rB) - logL(b, rN, rB)) / (2 * h) }
for (k in 1:2) { a <- rN; b <- rN; a[k] <- a[k] + h; b[k] <- b[k] - h; g[6 + k] <- (logL(th0, a, rB) - logL(th0, b, rB)) / (2 * h) }
for (k in 1:2) { a <- rB; b <- rB; a[k] <- a[k] + h; b[k] <- b[k] - h; g[8 + k] <- (logL(th0, rN, a) - logL(th0, rN, b)) / (2 * h) }
cat("EXACT score (outdegree, reciprocity, egoX, linear, quadratic, avAlt, rates net, rates beh):", paste(round(g, 5), collapse = " "), "\n")
