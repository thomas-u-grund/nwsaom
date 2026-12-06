# RSiena 1.6.14: GMoM (siena07(gmm = TRUE)) with missing network data, for nwsaom's gmm() with missnet()
# Rscript dev/saom_gmm_miss.R   (from the repository root; writes dev/saom_gmm_miss_w{1,2,3}.csv and _m{1,2,3}.csv, prints targets and estimates for 5 seeds)
library(RSiena)
n <- 30
w <- list(s501[1:n, 1:n], s502[1:n, 1:n], s503[1:n, 1:n])
set.seed(4711)
msk <- lapply(1:3, function(k) { m <- matrix(0, n, n); m[sample(n * n, 45)] <- 1; m[2, ] <- m[2, ] * 0 + (k == 2); diag(m) <- 0; m })
for (k in 1:3) {
	x <- w[[k]]; x[msk[[k]] == 1] <- NA
	w[[k]] <- x
	y <- x; y[is.na(y)] <- 0
	write.csv(y, sprintf("dev/saom_gmm_miss_w%d.csv", k), row.names = FALSE)
	write.csv(msk[[k]], sprintf("dev/saom_gmm_miss_m%d.csv", k), row.names = FALSE)
}
net <- sienaDependent(array(unlist(w), c(n, n, 3)))
dat <- sienaDataCreate(net)
stats <- c("newrecip", "realrecip", "realtrans", "agreetrans")
runit <- function(stats, seed) {
	eff <- includeEffects(getEffects(dat), recip, transTrip, verbose = FALSE)
	eff <- includeGMoMStatistics(eff, include = TRUE, depvar = "net", verbose = FALSE, character = TRUE, stats)
	alg <- sienaAlgorithmCreate(projname = NULL, gmm = TRUE, cond = FALSE, n3 = 1000, seed = seed, nsub = 4, useStdInits = FALSE)
	ans <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
	list(theta = ans$theta[!ans$gmmEffects], se = sqrt(diag(ans$covtheta)), tmax = ans$tconv.max, targets = ans$targets)
}
res <- lapply(1:5, function(sd) runit(stats, 100 + sd))
cat("targets (net: rate1 rate2 outdegree recip transTrip then gmm):\n"); print(round(res[[1]]$targets, 4))
th <- t(sapply(res, function(r) r$theta))
cat("theta mean over 5 seeds:\n"); print(round(colMeans(th), 3))
cat("theta sd:\n"); print(round(apply(th, 2, sd), 3))
cat("se mean:\n"); print(round(colMeans(t(sapply(res, function(r) r$se))), 3))
cat("max tconv:", round(sapply(res, function(r) r$tmax), 3), "\n")
