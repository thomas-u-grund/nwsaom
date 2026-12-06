# Exact observed-data score of a two-mode model (outdegree, outactivity = squared outdegree) with 3 actors and 3 events, one period, by the uniformised series.
# Only the actors act (rate rho each); an actor chooses among the events. The mean complete-data score of nwsaom's chain (e(ml_score)) must equal it.
na <- 3; ne <- 3; nd <- na * ne; S <- 2^nd
toX <- function(s) matrix(bitwAnd(bitwShiftR(s, 0:(nd - 1)), 1), na, ne)
idx <- function(X) sum(as.vector(X) * 2^(0:(nd - 1)))
X1 <- rbind(c(1,0,0), c(0,1,1), c(0,0,0)); X2 <- rbind(c(1,1,0), c(0,1,0), c(1,0,1))
Pm <- function(th) {
	P <- matrix(0, S, S)
	for (s in 0:(S - 1)) { X <- toX(s)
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
	P <- Pm(par[1:2]); lam <- na * par[3]; v <- numeric(S); v[idx(X1) + 1] <- 1; e0 <- idx(X2) + 1; acc <- 0
	for (R in 0:300) { acc <- acc + exp(-lam + R * log(lam) - lgamma(R + 1)) * v[e0]; v <- as.vector(v %*% P) }
	log(acc)
}
par0 <- c(-0.7, 0.2, 2.5); g <- numeric(3)
for (k in 1:3) { e <- rep(0, 3); h <- 1e-4; e[k] <- h; g[k] <- (loglik(par0 + e) - loglik(par0 - e)) / (2 * h) }
cat("EXACT score (outdegree, outactivity, rate):", paste(round(g, 4), collapse = " "), "\n")

# expected number of ministeps of the chain given the observed start and end (Bayes chain length): sum_R R Pois(R; lam) P^R(s0, e0) / sum_R Pois(R; lam) P^R(s0, e0)
P <- Pm(par0[1:2]); lam <- na * par0[3]; v <- numeric(S); v[idx(X1) + 1] <- 1; e0 <- idx(X2) + 1; num <- 0; den <- 0
for (R in 0:300) { w <- exp(-lam + R * log(lam) - lgamma(R + 1)) * v[e0]; num <- num + R * w; den <- den + w; v <- as.vector(v %*% P) }
cat("EXACT mean number of ministeps:", round(num / den, 4), "\n")
