# RSiena 1.6.14: GMoM statistics of the SECOND co-evolving behavior (s50, 50 actors, 3 waves; drinking s50a is the first, smoking s50s the second behavior).
# Rscript dev/saom_gmm_beh2.R   (from the repository root; writes dev/saom_gmm_beh_s.csv, prints the targets and the estimates of 3 seeds per statistic set)
library(RSiena)
write.csv(data.frame(s1 = s50s[, 1], s2 = s50s[, 2], s3 = s50s[, 3]), "dev/saom_gmm_beh_s.csv", row.names = FALSE)
friendship <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
drinking <- sienaDependent(s50a, type = "behavior")
smoking <- sienaDependent(s50s, type = "behavior")
dat <- sienaDataCreate(friendship, drinking, smoking)
runit <- function(behstats, seed) {
	eff <- getEffects(dat)
	eff <- includeEffects(eff, transTrip, verbose = FALSE)
	eff <- includeEffects(eff, avAlt, name = "drinking", interaction1 = "friendship", verbose = FALSE)
	eff <- includeEffects(eff, avAlt, name = "smoking", interaction1 = "friendship", verbose = FALSE)
	eff <- includeGMoMStatistics(eff, include = TRUE, depvar = "smoking", covar1 = "friendship", verbose = FALSE, character = TRUE, behstats)
	alg <- sienaAlgorithmCreate(projname = NULL, gmm = TRUE, cond = FALSE, n3 = 1000, seed = seed, nsub = 4, useStdInits = FALSE)
	ans <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
	list(theta = ans$theta[!ans$gmmEffects], se = sqrt(diag(ans$covtheta)), tmax = ans$tconv.max, targets = ans$targets, names = ans$effects$effectName)
}
for (st in list(c("avAlt_gmm"), c("avSim_gmm"), c("totAlt_gmm", "maxAlt_gmm", "minAlt_gmm"))) {
	cat("GMoM statistics: smoking", st, "\n")
	res <- lapply(1:3, function(sd) runit(st, 100 + sd))
	cat("effects:", res[[1]]$names, "\n")
	cat("targets (summed over periods):", round(res[[1]]$targets, 4), "\n")
	th <- t(sapply(res, function(r) r$theta)); se <- t(sapply(res, function(r) r$se))
	cat("theta, mean over 3 seeds:\n"); print(round(colMeans(th), 3))
	cat("se, mean:\n"); print(round(colMeans(se), 3))
	cat("max tconv:", round(sapply(res, function(r) r$tmax), 3), "\n")
}
