# RSiena 1.6.14: GMoM statistics egoX_gmm and simX_gmm of a changing covariate for a NON-DIRECTED network (forcing model; networks of dev/saom_gmm_sym_w*.csv, covariate dev/saom_gmm_tv.csv)
# Rscript dev/saom_gmm_tv_sym.R   (from the repository root; prints the estimates of 5 seeds)
library(RSiena)
n <- 30
w <- lapply(1:3, function(k) as.matrix(read.csv(sprintf("dev/saom_gmm_sym_w%d.csv", k))))
net <- sienaDependent(array(unlist(w), c(n, n, 3)), type = "oneMode", allowOnly = FALSE)
tv <- read.csv("dev/saom_gmm_tv.csv")
vc <- varCovar(as.matrix(tv[, 1:3]))
dat <- sienaDataCreate(net, vc)
runit <- function(stats, seed) {
	eff <- includeEffects(getEffects(dat), transTriads, verbose = FALSE)
	eff <- includeGMoMStatistics(eff, include = TRUE, depvar = "net", covar1 = "vc", verbose = FALSE, character = TRUE, stats)
	alg <- sienaAlgorithmCreate(projname = NULL, gmm = TRUE, cond = FALSE, n3 = 1000, seed = seed, nsub = 4, useStdInits = FALSE, modelType = c(net = 2))
	ans <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
	list(theta = ans$theta[!ans$gmmEffects], tmax = ans$tconv.max)
}
for (st in list(c("egoX_gmm", "simX_gmm"))) {
	cat("GMoM statistics:", st, "\n")
	res <- lapply(1:5, function(sd) runit(st, 100 + sd))
	th <- t(sapply(res, function(r) r$theta))
	cat("theta (rate1 rate2 outdegree transTriads), mean over 5 seeds:\n"); print(round(colMeans(th), 3))
	cat("max tconv:", round(sapply(res, function(r) r$tmax), 3), "\n")
}
