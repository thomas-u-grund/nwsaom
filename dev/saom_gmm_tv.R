# RSiena 1.6.14: GMoM statistics egoX_gmm and simX_gmm of a changing covariate (s50, waves 1-3, first 30 actors; covariate = s50a, the drinking values)
# Rscript dev/saom_gmm_tv.R   (from the repository root; writes dev/saom_gmm_tv.csv, prints the targets and the estimates of 5 seeds)
library(RSiena)
n <- 30
arr <- array(0, c(n, n, 3)); for (k in 1:3) arr[, , k] <- list(s501, s502, s503)[[k]][1:n, 1:n]
net <- sienaDependent(arr)
write.csv(data.frame(vc1 = s50a[1:n, 1], vc2 = s50a[1:n, 2], vc3 = s50a[1:n, 3]), "dev/saom_gmm_tv.csv", row.names = FALSE)
vc <- varCovar(s50a[1:n, ])
dat <- sienaDataCreate(net, vc)
runit <- function(stats, seed) {
	eff <- getEffects(dat)
	eff <- includeEffects(eff, recip, transTrip, verbose = FALSE)
	eff <- includeGMoMStatistics(eff, include = TRUE, depvar = "net", covar1 = "vc", verbose = FALSE, character = TRUE, stats)
	alg <- sienaAlgorithmCreate(projname = NULL, gmm = TRUE, cond = FALSE, n3 = 1000, seed = seed, nsub = 4, useStdInits = FALSE)
	ans <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
	list(theta = ans$theta[!ans$gmmEffects], se = sqrt(diag(ans$covtheta)), tmax = ans$tconv.max, targets = ans$targets)
}
for (st in list(c("egoX_gmm"), c("simX_gmm"), c("egoX_gmm", "simX_gmm"))) {
	cat("GMoM statistics:", st, "\n")
	res <- lapply(1:5, function(sd) runit(st, 100 + sd))
	cat("targets (regular targets then gmm, summed over periods):", round(res[[1]]$targets, 4), "\n")
	th <- t(sapply(res, function(r) r$theta)); se <- t(sapply(res, function(r) r$se))
	cat("theta (rate1 rate2 outdegree recip transTrip), mean over 5 seeds:\n"); print(round(colMeans(th), 3))
	cat("se, mean:\n"); print(round(colMeans(se), 3))
	cat("max tconv:", round(sapply(res, function(r) r$tmax), 3), "\n")
}
