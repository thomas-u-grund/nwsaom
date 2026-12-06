# RSiena 1.6.14: GMoM statistics of a second network (crprod_gmm, from_gmm, to_gmm) of the network 'net' on 'adv'
# (s50 friendship, first 30 actors, and the second network dev/saom_mn_b1..3.csv, first 30 actors; waves 1-3, unconditional).
# Rscript dev/saom_gmm_mn.R   (from the repository root; prints the targets and the estimates of 5 seeds)
library(RSiena)
n <- 30
A <- list(s501, s502, s503)
B <- lapply(1:3, function(w) as.matrix(read.csv(sprintf("dev/saom_mn_b%d.csv", w)))[1:n, 1:n])
net <- sienaDependent(array(unlist(lapply(A, function(m) m[1:n, 1:n])), c(n, n, 3)))
adv <- sienaDependent(array(unlist(B), c(n, n, 3)))
dat <- sienaDataCreate(net, adv)
runit <- function(stats, seed) {
	eff <- getEffects(dat)
	eff <- includeEffects(eff, recip, transTrip, name = "net", verbose = FALSE)
	eff <- includeEffects(eff, recip, name = "adv", verbose = FALSE)
	eff <- includeGMoMStatistics(eff, include = TRUE, depvar = "net", covar1 = "adv", verbose = FALSE, character = TRUE, stats)
	alg <- sienaAlgorithmCreate(projname = NULL, gmm = TRUE, cond = FALSE, n3 = 1000, seed = seed, nsub = 4, useStdInits = FALSE)
	ans <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
	list(theta = ans$theta[!ans$gmmEffects], se = sqrt(diag(ans$covtheta)), tmax = ans$tconv.max, targets = ans$targets)
}
for (st in list(c("crprod_gmm"), c("from_gmm"), c("to_gmm"), c("crprod_gmm", "from_gmm", "to_gmm"))) {
	cat("GMoM statistics:", st, "\n")
	res <- lapply(1:5, function(sd) runit(st, 100 + sd))
	cat("targets (regular targets then gmm, summed over periods):", round(res[[1]]$targets, 4), "\n")
	th <- t(sapply(res, function(r) r$theta)); se <- t(sapply(res, function(r) r$se))
	cat("theta (rate1 rate2 rate3 rate4 [net,adv periods] then net: outdegree recip transTrip, adv: outdegree recip), mean over 5 seeds:\n"); print(round(colMeans(th), 3))
	cat("se, mean:\n"); print(round(colMeans(se), 3))
	cat("max tconv:", round(sapply(res, function(r) r$tmax), 3), "\n")
}
