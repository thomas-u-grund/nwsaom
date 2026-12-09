# RSiena 1.6.14: GMoM statistics egoX_gmm and simX_gmm with the co-evolving behavior as the covariate, for a NON-DIRECTED network
# (s50 symmetrised by max(x_ij, x_ji), first 30 actors, dev/saom_gmm_sym_w1..3.csv; behavior s50a first 30 actors, dev/saom_gmm_symbeh_a.csv; forcing model).
# Rscript dev/saom_gmm_symbeh.R   (from the repository root; prints the targets and the estimates of 5 seeds)
library(RSiena)
n <- 30
w <- lapply(1:3, function(k) as.matrix(read.csv(sprintf("dev/saom_gmm_sym_w%d.csv", k))))
net <- sienaDependent(array(unlist(w), c(n, n, 3)), allowOnly = FALSE)
beh <- sienaDependent(s50a[1:n, 1:3], type = "behavior")
dat <- sienaDataCreate(net, beh)
runit <- function(seed) {
	eff <- includeEffects(getEffects(dat), transTriads, name = "net", verbose = FALSE)
	eff <- includeGMoMStatistics(eff, include = TRUE, depvar = "net", covar1 = "beh", verbose = FALSE, character = TRUE, "egoX_gmm", "simX_gmm")
	alg <- sienaAlgorithmCreate(projname = NULL, gmm = TRUE, cond = FALSE, n3 = 1000, seed = seed, nsub = 4, useStdInits = FALSE, modelType = c(net = 2))
	ans <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
	list(theta = ans$theta[!ans$gmmEffects], se = sqrt(diag(ans$covtheta)), tmax = ans$tconv.max, targets = ans$targets)
}
res <- lapply(1:5, function(sd) runit(100 + sd))
cat("targets (net rates, outdegree, transTriads, egoX_gmm, simX_gmm, beh rates, linear, quad; summed over periods):", round(res[[1]]$targets, 4), "\n")
th <- t(sapply(res, function(r) r$theta)); se <- t(sapply(res, function(r) r$se))
cat("theta (net rates 1-2, beh rates 1-2, outdegree, transTriads, linear, quad), mean over 5 seeds:\n"); print(round(colMeans(th), 3))
cat("se, mean:\n"); print(round(colMeans(se), 3))
cat("max tconv:", round(sapply(res, function(r) r$tmax), 3), "\n")
