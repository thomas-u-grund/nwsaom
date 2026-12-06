# RSiena 1.6.14: GMoM with a co-evolving behavior and groups (two groups of 25 actors of s50; data of dev/saom_gmm_groups.R and dev/saom_gmm_beh_a.csv)
# Rscript dev/saom_gmm_groupsbeh.R   (from the repository root; prints targets and estimates for 5 seeds)
library(RSiena)
n <- 50
w <- lapply(1:3, function(k) as.matrix(read.csv(sprintf("dev/saom_gmm_groups_w%d.csv", k))))
a <- as.matrix(read.csv("dev/saom_gmm_beh_a.csv"))
grp <- c(rep(1, 25), rep(2, 25))
gdat <- function(idx) {
	friendship <- sienaDependent(array(unlist(lapply(w, function(m) m[idx, idx])), c(length(idx), length(idx), 3)), allowOnly = FALSE)
	drinking <- sienaDependent(a[idx, ], type = "behavior", allowOnly = FALSE)
	sienaDataCreate(friendship, drinking)
}
dat <- sienaGroupCreate(list(gdat(which(grp == 1)), gdat(which(grp == 2))))
runit <- function(seed) {
	eff <- includeEffects(getEffects(dat), transTrip, verbose = FALSE)
	eff <- includeEffects(eff, avAlt, name = "drinking", interaction1 = "friendship", verbose = FALSE)
	eff <- includeGMoMStatistics(eff, include = TRUE, depvar = "friendship", covar1 = "drinking", verbose = FALSE, character = TRUE, c("egoX_gmm"))
	eff <- includeGMoMStatistics(eff, include = TRUE, depvar = "drinking", covar1 = "friendship", verbose = FALSE, character = TRUE, c("avAlt_gmm"))
	alg <- sienaAlgorithmCreate(projname = NULL, gmm = TRUE, cond = FALSE, n3 = 1000, seed = seed, nsub = 4, useStdInits = FALSE)
	ans <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
	list(theta = ans$theta[!ans$gmmEffects], tmax = ans$tconv.max, targets = ans$targets, names = ans$effects$effectName[!ans$gmmEffects])
}
res <- lapply(1:5, function(sd) runit(100 + sd))
cat("effects:", res[[1]]$names, "\n")
cat("targets:", round(res[[1]]$targets, 4), "\n")
th <- t(sapply(res, function(r) r$theta))
cat("theta mean:\n"); print(round(colMeans(th), 3)); cat("sd:\n"); print(round(apply(th, 2, sd), 3))
cat("max tconv:", round(sapply(res, function(r) r$tmax), 3), "\n")
