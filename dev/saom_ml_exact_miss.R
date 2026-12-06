# Exact observed-data log-likelihood and score of a one-network model (outdegree, reciprocity) on 3 actors with MISSING tie values, one period,
# by the uniformised series. Missing at the start: dyads (1,2), (3,1); missing at the end: (1,2), (2,3). The start values of missing dyads follow
# RSiena's prior: independent Bernoulli with the observed density of the start wave (ties / (n*n - number missing), as NetworkLongitudinalData::
# calculateProperties); the end values are free. Rscript dev/saom_ml_exact_miss.R
# Output: the score of the observed-data likelihood at theta = (-1, .8), rate 3: nwsaom's mean complete-data score (e(ml_score)) must equal it.
n <- 3
dyi <- as.matrix(expand.grid(i = 1:n, j = 1:n)); dyi <- dyi[dyi[, 1] != dyi[, 2], ]
nd <- nrow(dyi); S <- 2^nd
kof <- function(i, j) which(dyi[, 1] == i & dyi[, 2] == j)
toA <- function(s) { A <- matrix(0, n, n); A[dyi] <- bitwAnd(bitwShiftR(s, 0:(nd - 1)), 1); A }
A1 <- rbind(c(0,0,0), c(0,0,1), c(0,0,0)); M1 <- rbind(c(0,1,0), c(0,0,0), c(1,0,0))
A2 <- rbind(c(0,0,1), c(1,0,0), c(1,0,0)); M2 <- rbind(c(0,1,0), c(0,0,1), c(0,0,0))
dens <- sum(A1[M1 == 0 & row(A1) != col(A1)]) / (n * n - sum(M1))
cat("prior density", dens, "\n")
states <- lapply(0:(S - 1), toA)
ok1 <- sapply(states, function(A) all(A[M1 == 0 & row(A) != col(A)] == A1[M1 == 0 & row(A) != col(A)]))
ok2 <- sapply(states, function(A) all(A[M2 == 0 & row(A) != col(A)] == A2[M2 == 0 & row(A) != col(A)]))
w0 <- sapply(states, function(A) prod(ifelse(A[M1 == 1] == 1, dens, 1 - dens))) * ok1
Pm <- function(th) {
	P <- matrix(0, S, S)
	for (s in 0:(S - 1)) { A <- states[[s + 1]]
		for (i in 1:n) {
			u <- rep(-Inf, n); u[i] <- 0
			for (j in 1:n) if (j != i) { sg <- if (A[i, j] == 1) -1 else 1; u[j] <- th[1] * sg + th[2] * sg * A[j, i] }
			p <- exp(u) / sum(exp(u))
			for (j in 1:n) { t <- if (j == i) s else bitwXor(s, 2^(kof(i, j) - 1)); P[s + 1, t + 1] <- P[s + 1, t + 1] + p[j] / n }
		}
	}
	P
}
loglik <- function(par) {
	P <- Pm(par[1:2]); lam <- n * par[3]; v <- w0; acc <- 0
	for (R in 0:300) { acc <- acc + exp(-lam + R * log(lam) - lgamma(R + 1)) * sum(v[ok2]); v <- as.vector(v %*% P) }
	log(acc)
}
par0 <- c(-1, 0.8, 3); g <- numeric(3)
for (k in 1:3) { e <- rep(0, 3); h <- 1e-4; e[k] <- h; g[k] <- (loglik(par0 + e) - loglik(par0 - e)) / (2 * h) }
cat("EXACT loglik", loglik(par0), "\n")
cat("EXACT score (outdegree, reciprocity, rate):", paste(round(g, 4), collapse = " "), "\n")
