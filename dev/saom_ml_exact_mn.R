# Exact observed-data log-likelihood and score of a model with two co-evolving networks X, Z on 3 actors (the data of dev/saom_bayes_exact_mn.R), by the
# uniformised series, and its numerical gradient at fixed effects and rates: the mean complete-data score of nwsaom's chain (e(ml_score)) must equal it.
# Rscript dev/saom_ml_exact_mn.R ; env CON=1: constraint X >= Z; UD=1: allowOnly.  Order: X effects (outdegree, reciprocity, crprod), Z effects (outdegree, reciprocity),
# rates of X (periods 1, 2), rates of Z (periods 1, 2).
n <- 3; con <- Sys.getenv("CON", "0") == "1"; ud <- Sys.getenv("UD", "0") == "1"
dyi <- as.matrix(expand.grid(i = 1:n, j = 1:n)); dyi <- dyi[dyi[, 1] != dyi[, 2], ]
nd <- nrow(dyi); S <- 2^(2 * nd)
kof <- function(i, j) which(dyi[, 1] == i & dyi[, 2] == j)
toAB <- function(s) { b <- bitwAnd(bitwShiftR(s, 0:(2 * nd - 1)), 1); A <- matrix(0, n, n); B <- matrix(0, n, n); A[dyi] <- b[1:nd]; B[dyi] <- b[(nd + 1):(2 * nd)]; list(A = A, B = B) }
idx <- function(A, B) sum(c(A[dyi], B[dyi]) * 2^(0:(2 * nd - 1)))
X <- list(rbind(c(0,1,0), c(0,0,1), c(0,0,0)), rbind(c(0,1,1), c(1,0,1), c(0,0,0)), rbind(c(0,0,1), c(1,0,1), c(0,1,0)))
Z <- list(rbind(c(0,0,0), c(0,0,1), c(0,0,0)), rbind(c(0,1,0), c(0,0,1), c(0,0,0)), rbind(c(0,0,0), c(1,0,1), c(0,0,0)))
if (con) Z <- list(rbind(c(0,0,0), c(0,0,1), c(0,0,0)), rbind(c(0,1,0), c(0,0,1), c(0,0,0)), rbind(c(0,0,1), c(0,0,1), c(0,0,0)))
flag <- function(M0, M1) { if (!ud) return(0); if (all(M1 >= M0) && any(M1 > M0)) 1 else if (all(M1 <= M0) && any(M1 < M0)) 2 else 0 }
states <- lapply(0:(S - 1), toAB)
mkP <- function(fx, fz, thX, thZ, rhoX, rhoZ) {
	Pm <- matrix(0, S, S)
	for (s in 0:(S - 1)) {
		A <- states[[s + 1]]$A; B <- states[[s + 1]]$B
		if (con && any(B > A)) next
		for (net in 1:2) for (i in 1:n) {
			M <- if (net == 1) A else B; O <- if (net == 1) B else A
			fl <- if (net == 1) fx else fz
			u <- rep(-Inf, n); u[i] <- 0
			for (j in 1:n) if (j != i) {
				sg <- if (M[i, j] == 1) -1 else 1
				ok <- TRUE
				if (con) { if (net == 1 && M[i, j] == 1 && O[i, j] == 1) ok <- FALSE; if (net == 2 && M[i, j] == 0 && O[i, j] == 0) ok <- FALSE }
				if (fl == 1 && M[i, j] == 1) ok <- FALSE
				if (fl == 2 && M[i, j] == 0) ok <- FALSE
				if (!ok) next
				u[j] <- if (net == 1) thX[1] * sg + thX[2] * sg * M[j, i] + thX[3] * sg * O[i, j] else thZ[1] * sg + thZ[2] * sg * M[j, i]
			}
			p <- exp(u) / sum(exp(u)); rho <- if (net == 1) rhoX else rhoZ
			for (j in 1:n) if (p[j] > 0) {
				t <- if (j == i) s else bitwXor(s, 2^((kof(i, j) - 1) + (net - 1) * nd))
				Pm[s + 1, t + 1] <- Pm[s + 1, t + 1] + (rho / (rhoX + rhoZ)) * p[j] / n
			}
		}
	}
	Pm
}
loglik <- function(par) {
	thX <- par[1:3]; thZ <- par[4:5]; rX <- par[6:7]; rZ <- par[8:9]; tot <- 0
	for (p in 1:2) {
		Pm <- mkP(flag(X[[p]], X[[p + 1]]), flag(Z[[p]], Z[[p + 1]]), thX, thZ, rX[p], rZ[p])
		v <- numeric(S); v[idx(X[[p]], Z[[p]]) + 1] <- 1; e0 <- idx(X[[p + 1]], Z[[p + 1]]) + 1; lam <- n * (rX[p] + rZ[p]); acc <- 0
		for (R in 0:400) { acc <- acc + exp(-lam + R * log(lam) - lgamma(R + 1)) * v[e0]; v <- as.vector(v %*% Pm) }
		tot <- tot + log(acc)
	}
	tot
}
par0 <- c(-1, 0.8, 1.2, -0.5, 0.6, 2.5, 2.5, 1.5, 1.5)
cat("EXACT loglik", loglik(par0), "\n")
g <- numeric(9)
for (k in 1:9) { e <- rep(0, 9); h <- 1e-4 * max(1, abs(par0[k])); e[k] <- h; g[k] <- (loglik(par0 + e) - loglik(par0 - e)) / (2 * h) }
cat("EXACT score:", paste(round(g, 4), collapse = " "), " (constraint", con, ", allowOnly", ud, ")\n")
