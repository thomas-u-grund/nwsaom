# Exact expected number of ministeps between observed waves of a model with two co-evolving networks X, Z on 3 actors (4096 states), by the matrix power series
# of the one-ministep transition matrix, for fixed effects and rates. Rscript dev/saom_bayes_exact_mn.R   ; env CON=1: constraint X >= Z (every tie of Z is a tie of X)
n <- 3; con <- Sys.getenv("CON", "0") == "1"
thX <- c(-1, 0.8, 1.2); thZ <- c(-0.5, 0.6); rhoX <- 2.5; rhoZ <- 1.5     # X: outdegree, reciprocity, crprod (Z); Z: outdegree, reciprocity
dyi <- as.matrix(expand.grid(i = 1:n, j = 1:n)); dyi <- dyi[dyi[, 1] != dyi[, 2], ]
nd <- nrow(dyi); S <- 2^(2 * nd)
kof <- function(i, j) which(dyi[, 1] == i & dyi[, 2] == j)
toAB <- function(s) { b <- bitwAnd(bitwShiftR(s, 0:(2 * nd - 1)), 1); A <- matrix(0, n, n); B <- matrix(0, n, n); A[dyi] <- b[1:nd]; B[dyi] <- b[(nd + 1):(2 * nd)]; list(A = A, B = B) }
idx <- function(A, B) sum(c(A[dyi], B[dyi]) * 2^(0:(2 * nd - 1)))
X <- list(rbind(c(0,1,0), c(0,0,1), c(0,0,0)), rbind(c(0,1,1), c(1,0,1), c(0,0,0)), rbind(c(0,0,1), c(1,0,1), c(0,1,0)))
Z <- list(rbind(c(0,0,0), c(0,0,1), c(0,0,0)), rbind(c(0,1,0), c(0,0,1), c(0,0,0)), rbind(c(0,0,0), c(1,0,1), c(0,0,0)))
if (con) Z <- list(rbind(c(0,0,0), c(0,0,1), c(0,0,0)), rbind(c(0,1,0), c(0,0,1), c(0,0,0)), rbind(c(0,0,1), c(0,0,1), c(0,0,0)))
if (con) for (w in 1:3) stopifnot(all(X[[w]] >= Z[[w]]))
ud <- Sys.getenv("UD", "0") == "1"     # RSiena's allowOnly: a network that only gains (loses) ties in a period only gains (loses) in the simulation
flag <- function(M0, M1) { if (!ud) return(0); if (all(M1 >= M0) && any(M1 > M0)) 1 else if (all(M1 <= M0) && any(M1 < M0)) 2 else 0 }
mkP <- function(fx, fz) {
	Pm <- matrix(0, S, S)
	for (s in 0:(S - 1)) {
		ab <- toAB(s); A <- ab$A; B <- ab$B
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
rtot <- n * (rhoX + rhoZ)
tot <- 0
for (ab in list(c(1, 2), c(2, 3))) {
	Pm <- mkP(flag(X[[ab[1]]], X[[ab[2]]]), flag(Z[[ab[1]]], Z[[ab[2]]]))
	v <- numeric(S); v[idx(X[[ab[1]]], Z[[ab[1]]]) + 1] <- 1; e0 <- idx(X[[ab[2]]], Z[[ab[2]]]) + 1; lam <- rtot; num <- den <- 0
	for (R in 0:400) { w <- exp(-lam + R * log(lam) - lgamma(R + 1)) * v[e0]; num <- num + R * w; den <- den + w; v <- as.vector(v %*% Pm) }
	tot <- tot + num / den
}
cat("EXACT E[R] total", tot, " (constraint", con, ", allowOnly", ud, ")\n")
for (w in 1:3) { cat("X", w, ":", as.vector(t(X[[w]])), "\nZ", w, ":", as.vector(t(Z[[w]])), "\n") }
