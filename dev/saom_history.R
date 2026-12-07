# Relational history (nwsaom `history historystatic`, docs/HISTORY_EFFECTS.md) against RSiena: X(creation) of a changing dyadic
# covariate (varDyadCovar, centered = FALSE) holding the period-start memory matrix M_m, s50 three waves. The memory is computed here
# independently of nwsaom: for period m (start wave m), M_m[i,j] = 0 if i->j is present at wave m; exp(-lambda * ((m - L) - 0.5)) if it
# is absent at wave m and L < m is the last wave with the tie; 0 if never tied (and the diagonal).
# Usage: Rscript dev/saom_history.R  (env LAMBDAS = "0 1", SEEDS = "1 2 3", COND = "TRUE")
# Output lines "RHIST lambda <l> cond <c> seed <s> : targets ... est ... se ..." (estimates: rate1 rate2 density recip history).
# The Stata side: dev/saom_history.do.
library(RSiena)
w <- list(s501, s502, s503)
memory <- function(lambda) {
	n <- nrow(w[[1]]); W <- length(w)
	Lw <- matrix(0, n, n)
	out <- array(0, dim = c(n, n, W - 1))
	for (m in 1:(W - 1)) {
		x <- w[[m]]
		M <- ifelse(x == 1, 0, ifelse(Lw > 0, exp(-lambda * ((m - Lw) - 0.5)), 0))
		diag(M) <- 0
		out[, , m] <- M
		Lw[x == 1] <- m
	}
	out
}
lambdas <- as.numeric(strsplit(Sys.getenv("LAMBDAS", "0 1"), " ")[[1]])
seeds <- as.numeric(strsplit(Sys.getenv("SEEDS", "1 2 3"), " ")[[1]])
cond <- as.logical(Sys.getenv("COND", "TRUE"))
net <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
for (lam in lambdas) {
	hist <- varDyadCovar(memory(lam), centered = FALSE)
	d <- sienaDataCreate(net, hist)
	e <- includeEffects(getEffects(d), recip)
	e <- includeEffects(e, X, interaction1 = "hist", type = "creation")
	for (sd in seeds) {
		ans <- try(siena07(sienaAlgorithmCreate(projname = NULL, seed = sd, n3 = 1000, cond = cond), data = d, effects = e, batch = TRUE, silent = TRUE), silent = TRUE)
		if (inherits(ans, "try-error")) {
			a0 <- siena07(sienaAlgorithmCreate(projname = NULL, seed = sd, nsub = 0, n3 = 10, cond = cond), data = d, effects = e, batch = TRUE, silent = TRUE)
			cat(sprintf("RHIST lambda %g cond %s seed %d : targets %s FAILED %s", lam, cond, sd, paste(round(a0$targets, 4), collapse = " "), ans))
			next
		}
		cat(sprintf("RHIST lambda %g cond %s seed %d : targets %s est %s se %s tconvmax %.3f\n", lam, cond, sd,
			paste(round(ans$targets, 4), collapse = " "), paste(round(c(ans$rate, ans$theta), 4), collapse = " "),
			paste(round(c(ans$vrate, sqrt(diag(ans$covtheta))), 4), collapse = " "), ans$tconv.max))
	}
}
