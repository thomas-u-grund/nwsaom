# RSiena 1.6.14: generalized method of moments (siena07(gmm = TRUE)) on s50 (waves 1-3, first 30 actors), for nwsaom's gmm() option
# Rscript dev/saom_gmm.R   (run from the repository root; writes dev/saom_gmm_w1.csv ... w3.csv and prints the estimates for 5 seeds)
library(RSiena)
n <- 30
w <- list(s501[1:n, 1:n], s502[1:n, 1:n], s503[1:n, 1:n])
for (k in 1:3) write.csv(w[[k]], sprintf("dev/saom_gmm_w%d.csv", k), row.names = FALSE)
arr <- array(0, c(n, n, 3)); for (k in 1:3) arr[, , k] <- w[[k]]
net <- sienaDependent(arr)
dat <- sienaDataCreate(net)
runit <- function(stats, seed) {
	eff <- getEffects(dat)
	eff <- includeEffects(eff, recip, transTrip, verbose = FALSE)
	eff <- includeGMoMStatistics(eff, include = TRUE, depvar = "net", verbose = FALSE, character = TRUE, stats)
	alg <- sienaAlgorithmCreate(projname = NULL, gmm = TRUE, cond = FALSE, n3 = 1000, seed = seed, nsub = 4, useStdInits = FALSE)
	ans <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
	list(theta = ans$theta[!ans$gmmEffects], se = sqrt(diag(ans$covtheta)), tconv = ans$tconv, tmax = ans$tconv.max)
}
sets <- list(c("newrecip", "realtrans"), c("newrecip", "realrecip", "realtrans", "agreetrans"))
# usual Method of Moments for comparison
eff0 <- includeEffects(getEffects(dat), recip, transTrip, verbose = FALSE)
r0 <- siena07(sienaAlgorithmCreate(projname = NULL, cond = FALSE, n3 = 1000, seed = 7), data = dat, effects = eff0, batch = TRUE, silent = TRUE)
cat("plain MoM theta:", round(r0$theta, 3), " se:", round(sqrt(diag(r0$covtheta)), 3), "\n")
for (st in sets) {
	cat("GMoM statistics:", st, "\n")
	res <- lapply(1:5, function(sd) runit(st, 100 + sd))
	th <- t(sapply(res, function(r) r$theta)); se <- t(sapply(res, function(r) r$se))
	cat("theta (rate1 rate2 outdegree recip transTrip), mean over 5 seeds:\n"); print(round(colMeans(th), 3))
	cat("theta, sd over seeds:\n"); print(round(apply(th, 2, sd), 3))
	cat("se, mean:\n"); print(round(colMeans(se), 3))
	cat("max tconv:", round(sapply(res, function(r) r$tmax), 3), "\n")
}
