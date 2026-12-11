# Exact observed-data score of a two-mode model (outdegree, outactivity) with 3 actors and 3 events, one period, MISSING tie values, by the uniformised series.
# Only the actors act. Missing at the start: cells (1,2), (3,3); missing at the end: (2,1), (3,3). The start values of the cells missing at the start follow
# RSiena's prior: independent Bernoulli with the observed density of the start wave, ties / (senders * receivers - senders - missing) as in
# NetworkLongitudinalData::calculateProperties() for a two-mode network; the end values are free. Rscript dev/saom_ml_exact_tmmiss.R
na <- 3; ne <- 3; nd <- na * ne; S <- 2^nd
toX <- function(s) matrix(bitwAnd(bitwShiftR(s, 0:(nd - 1)), 1), na, ne)
X1 <- rbind(c(1,0,0), c(0,1,1), c(0,0,0)); X2 <- rbind(c(1,1,0), c(0,1,0), c(1,0,1))
M1 <- rbind(c(0,1,0), c(0,0,0), c(0,0,1)); M2 <- rbind(c(0,0,0), c(1,0,0), c(0,0,1))
dens <- sum(X1[M1 == 0]) / (na * ne - na - sum(M1))
cat("prior density", dens, "\n")
states <- lapply(0:(S - 1), toX)
ok1 <- sapply(states, function(X) all(X[M1 == 0] == X1[M1 == 0]))
ok2 <- sapply(states, function(X) all(X[M2 == 0] == X2[M2 == 0]))
w0 <- sapply(states, function(X) prod(ifelse(X[M1 == 1] == 1, dens, 1 - dens))) * ok1
Pm <- function(th) {
	P <- matrix(0, S, S)
	for (s in 0:(S - 1)) { X <- states[[s + 1]]
		for (i in 1:na) {
			d <- sum(X[i, ]); u <- numeric(ne)
			for (j in 1:ne) { sg <- if (X[i, j] == 1) -1 else 1; u[j] <- th[1] * sg + th[2] * (if (X[i, j] == 1) -(2 * d - 1) else (2 * d + 1)) }
			p <- exp(c(0, u)) / sum(exp(c(0, u)))
			P[s + 1, s + 1] <- P[s + 1, s + 1] + p[1] / na
			for (j in 1:ne) { t <- bitwXor(s, 2^((j - 1) * na + (i - 1))); P[s + 1, t + 1] <- P[s + 1, t + 1] + p[j + 1] / na }
		} }
	P
}
loglik <- function(par) {
	P <- Pm(par[1:2]); lam <- na * par[3]; v <- w0; acc <- 0
	for (R in 0:300) { acc <- acc + exp(-lam + R * log(lam) - lgamma(R + 1)) * sum(v[ok2]); v <- as.vector(v %*% P) }
	log(acc)
}
par0 <- c(-0.7, 0.2, 2.5); g <- numeric(3)
for (k in 1:3) { e <- rep(0, 3); h <- 1e-4; e[k] <- h; g[k] <- (loglik(par0 + e) - loglik(par0 - e)) / (2 * h) }
cat("EXACT loglik", loglik(par0), "\n")
cat("EXACT score (outdegree, outactivity, rate):", paste(round(g, 4), collapse = " "), "\n")
