# RSiena 1.6.14: GMoM statistics egoX_gmm and simX_gmm with a continuous dependent variable as the covariate (SDE model).
# Data: dev/saom_cont_{w1,w2,w3,z}.csv (see dev/saom_continuous.R); model: outdegree and reciprocity of the network, the continuous behavior with its feedback and intercept.
# Rscript dev/saom_gmm_cont.R   (from the repository root; prints the targets and the estimates of 5 seeds)
suppressMessages(library(RSiena))
x1 <- as.matrix(read.csv("dev/saom_cont_w1.csv")); x2 <- as.matrix(read.csv("dev/saom_cont_w2.csv")); x3 <- as.matrix(read.csv("dev/saom_cont_w3.csv")); n <- nrow(x1)
zz <- as.matrix(read.csv("dev/saom_cont_z.csv"))
fr <- sienaDependent(array(c(x1, x2, x3), c(n, n, 3)), allowOnly = FALSE)
z <- sienaDependent(zz, type = "continuous")
dat <- sienaDataCreate(fr, z)
runit <- function(seed) {
	eff <- includeEffects(getEffects(dat), recip, name = "fr", verbose = FALSE)
	eff <- includeGMoMStatistics(eff, include = TRUE, depvar = "fr", covar1 = "z", verbose = FALSE, character = TRUE, "egoX_gmm", "simX_gmm")
	alg <- sienaAlgorithmCreate(projname = NULL, gmm = TRUE, cond = FALSE, n3 = 1000, seed = seed, nsub = 4, useStdInits = FALSE)
	ans <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
	list(theta = ans$theta[!ans$gmmEffects], se = sqrt(diag(ans$covtheta)), tmax = ans$tconv.max, targets = ans$targets)
}
res <- lapply(1:5, function(sd) runit(100 + sd))
cat("targets (rates, outdegree, reciprocity, egoX_gmm, simX_gmm, feedback, intercept, scale 1-2; summed over periods):", round(res[[1]]$targets, 4), "\n")
th <- t(sapply(res, function(r) r$theta)); se <- t(sapply(res, function(r) r$se))
cat("theta (rates 1-2, outdegree, reciprocity, feedback, intercept, scale 1-2), mean over 5 seeds:\n"); print(round(colMeans(th), 3))
cat("theta sd:\n"); print(round(apply(th, 2, sd), 3))
cat("se, mean:\n"); print(round(colMeans(se), 3))
cat("max tconv:", round(sapply(res, function(r) r$tmax), 3), "\n")
