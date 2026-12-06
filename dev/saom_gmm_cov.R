# RSiena 1.6.14: GMoM statistics egoX_gmm and simX_gmm of a constant covariate (s50, waves 1-3, first 30 actors)
# Rscript dev/saom_gmm_cov.R   (from the repository root; writes dev/saom_gmm_cov.csv, prints the targets and the estimates of 5 seeds)
library(RSiena)
n <- 30
w <- list(s501[1:n, 1:n], s502[1:n, 1:n], s503[1:n, 1:n])
arr <- array(0, c(n, n, 3)); for (k in 1:3) arr[, , k] <- w[[k]]
net <- sienaDependent(arr)
cv <- coCovar(s50a[1:n, 1])
write.csv(data.frame(cv = s50a[1:n, 1]), "dev/saom_gmm_cov.csv", row.names = FALSE)
dat <- sienaDataCreate(net, cv)
runit <- function(stats, seed) {
	eff <- getEffects(dat)
	eff <- includeEffects(eff, recip, transTrip, verbose = FALSE)
	eff <- includeGMoMStatistics(eff, include = TRUE, depvar = "net", covar1 = "cv", verbose = FALSE, character = TRUE, stats)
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
