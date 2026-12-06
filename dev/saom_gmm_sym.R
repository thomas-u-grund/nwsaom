# RSiena 1.6.14: GMoM statistics egoX_gmm and simX_gmm of a constant covariate for a NON-DIRECTED network (s50 symmetrised by max(x_ij, x_ji), first 30 actors, forcing model, modelType 2)
# Rscript dev/saom_gmm_sym.R   (from the repository root; writes dev/saom_gmm_sym_w{1,2,3}.csv, prints the targets and the estimates of 6 seeds)
library(RSiena)
n <- 30
w <- lapply(list(s501[1:n, 1:n], s502[1:n, 1:n], s503[1:n, 1:n]), function(m) pmax(m, t(m)))
for (k in 1:3) write.csv(w[[k]], sprintf("dev/saom_gmm_sym_w%d.csv", k), row.names = FALSE)
net <- sienaDependent(array(unlist(w), c(n, n, 3)), type = "oneMode", allowOnly = FALSE)
cv <- coCovar(s50a[1:n, 1])
dat <- sienaDataCreate(net, cv)
runit <- function(stats, seed) {
	eff <- includeEffects(getEffects(dat), transTriads, verbose = FALSE)
	eff <- includeGMoMStatistics(eff, include = TRUE, depvar = "net", covar1 = "cv", verbose = FALSE, character = TRUE, stats)
	alg <- sienaAlgorithmCreate(projname = NULL, gmm = TRUE, cond = FALSE, n3 = 1000, seed = seed, nsub = 4, useStdInits = FALSE, modelType = c(net = 2))
	ans <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
	list(theta = ans$theta[!ans$gmmEffects], se = sqrt(diag(ans$covtheta)), tmax = ans$tconv.max, targets = ans$targets)
}
for (st in list(c("egoX_gmm", "simX_gmm"), c("egoX_gmm"))) {
	cat("GMoM statistics:", st, "\n")
	res <- lapply(1:6, function(sd) runit(st, 100 + sd))
	cat("targets (rate1 rate2 density transTriads, then gmm; summed over periods):", round(res[[1]]$targets, 4), "\n")
	th <- t(sapply(res, function(r) r$theta)); se <- t(sapply(res, function(r) r$se))
	cat("theta (rate1 rate2 outdegree transTriads), mean over 6 seeds:\n"); print(round(colMeans(th), 3))
	cat("theta sd:\n"); print(round(apply(th, 2, sd), 3))
	cat("se, mean:\n"); print(round(colMeans(se), 3))
	cat("max tconv:", round(sapply(res, function(r) r$tmax), 3), "\n")
}
