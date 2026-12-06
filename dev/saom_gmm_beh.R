# RSiena 1.6.14: GMoM statistics of a co-evolving behavior (siena07(gmm = TRUE)); s50 (50 actors, 3 waves) with the drinking behavior s50a.
# Rscript dev/saom_gmm_beh.R   (from the repository root; writes dev/saom_gmm_beh_w{1,2,3}.csv and dev/saom_gmm_beh_a.csv, prints the targets and the estimates of 3 seeds per statistic set)
library(RSiena)
for (k in 1:3) write.csv(get(paste0("s50", k))[1:50, 1:50], sprintf("dev/saom_gmm_beh_w%d.csv", k), row.names = FALSE)
write.csv(data.frame(a1 = s50a[, 1], a2 = s50a[, 2], a3 = s50a[, 3]), "dev/saom_gmm_beh_a.csv", row.names = FALSE)
friendship <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
drinking <- sienaDependent(s50a, type = "behavior")
dat <- sienaDataCreate(friendship, drinking)
runit <- function(netstats, behstats, seed) {
	eff <- getEffects(dat)
	eff <- includeEffects(eff, transTrip, verbose = FALSE)
	eff <- includeEffects(eff, avAlt, name = "drinking", interaction1 = "friendship", verbose = FALSE)
	if (length(netstats)) eff <- includeGMoMStatistics(eff, include = TRUE, depvar = "friendship", covar1 = "drinking", verbose = FALSE, character = TRUE, netstats)
	if (length(behstats)) eff <- includeGMoMStatistics(eff, include = TRUE, depvar = "drinking", covar1 = "friendship", verbose = FALSE, character = TRUE, behstats)
	alg <- sienaAlgorithmCreate(projname = NULL, gmm = TRUE, cond = FALSE, n3 = 1000, seed = seed, nsub = 4, useStdInits = FALSE)
	ans <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
	list(theta = ans$theta[!ans$gmmEffects], se = sqrt(diag(ans$covtheta)), tmax = ans$tconv.max, targets = ans$targets, names = ans$effects$effectName)
}
sets <- list(list(c("egoX_gmm"), c("avAlt_gmm")), list(c("simX_gmm"), c("avSim_gmm")), list(character(0), c("totAlt_gmm", "maxAlt_gmm", "minAlt_gmm")))
for (st in sets) {
	cat("GMoM statistics: network", st[[1]], "| behavior", st[[2]], "\n")
	res <- lapply(1:3, function(sd) runit(st[[1]], st[[2]], 100 + sd))
	cat("effects:", res[[1]]$names, "\n")
	cat("targets (summed over periods):", round(res[[1]]$targets, 4), "\n")
	th <- t(sapply(res, function(r) r$theta)); se <- t(sapply(res, function(r) r$se))
	cat("theta, mean over 3 seeds:\n"); print(round(colMeans(th), 3))
	cat("se, mean:\n"); print(round(colMeans(se), 3))
	cat("max tconv:", round(sapply(res, function(r) r$tmax), 3), "\n")
}
