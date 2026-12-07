# historygwesp (nwsaom `historygwesp(#alpha) historystatic`, docs/HISTORY_EFFECTS.md) against RSiena: with a large alpha the GWESP weight of
# the memory 2-paths i -M-> h -x-> j is linear, sum_h M_ih x_hj, which is RSiena's WXX(creation) of a changing dyadic covariate
# (varDyadCovar, centered = FALSE) holding the period-start memory matrix M_m (computed here as in dev/saom_history.R), s50 three waves.
# Usage: Rscript dev/saom_historygwesp.R  (env LAMBDAS = "0 1", SEEDS = "1 2 3", COND = "TRUE", WITHX = "0": also X(creation) of M)
# Output lines "RHGW lambda <l> cond <c> withx <0|1> seed <s> : targets ... est ... se ..." (estimates: rate1 rate2 density recip [X] WXX).
# The Stata side: dev/saom_historygwesp.do.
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
withx <- Sys.getenv("WITHX", "0") == "1"
net <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
for (lam in lambdas) {
	hist <- varDyadCovar(memory(lam), centered = FALSE)
	d <- sienaDataCreate(net, hist)
	e <- includeEffects(getEffects(d), recip)
	if (withx) e <- includeEffects(e, X, interaction1 = "hist", type = "creation")
	e <- includeEffects(e, WXX, interaction1 = "hist", type = "creation")
	for (sd in seeds) {
		ans <- try(siena07(sienaAlgorithmCreate(projname = NULL, seed = sd, n3 = 1000, cond = cond), data = d, effects = e, batch = TRUE, silent = TRUE), silent = TRUE)
		if (inherits(ans, "try-error")) {
			a0 <- siena07(sienaAlgorithmCreate(projname = NULL, seed = sd, nsub = 0, n3 = 10, cond = cond), data = d, effects = e, batch = TRUE, silent = TRUE)
			cat(sprintf("RHGW lambda %g cond %s withx %d seed %d : targets %s FAILED %s", lam, cond, withx, sd, paste(round(a0$targets, 4), collapse = " "), ans))
			next
		}
		cat(sprintf("RHGW lambda %g cond %s withx %d seed %d : targets %s est %s se %s tconvmax %.3f\n", lam, cond, withx, sd,
			paste(round(ans$targets, 4), collapse = " "), paste(round(c(ans$rate, ans$theta), 4), collapse = " "),
			paste(round(c(ans$vrate, sqrt(diag(ans$covtheta))), 4), collapse = " "), ans$tconv.max))
	}
}
