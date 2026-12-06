# RSiena 1.6.14: GMoM (siena07(gmm = TRUE)) with groups (sienaGroupCreate), for nwsaom's gmm() with groups()
# Rscript dev/saom_gmm_groups.R   (from the repository root; writes dev/saom_gmm_groups_w{1,2,3}.csv with the group variable in dev/saom_gmm_groups_g.csv, prints targets and estimates for 5 seeds)
library(RSiena)
n <- 50
w <- list(s501[1:n, 1:n], s502[1:n, 1:n], s503[1:n, 1:n])
grp <- c(rep(1, 25), rep(2, 25))
for (k in 1:3) { x <- w[[k]]; x[outer(grp, grp, "!=")] <- 0; w[[k]] <- x; write.csv(x, sprintf("dev/saom_gmm_groups_w%d.csv", k), row.names = FALSE) }
write.csv(data.frame(group = grp), "dev/saom_gmm_groups_g.csv", row.names = FALSE)
gdat <- function(idx) { net <- sienaDependent(array(unlist(lapply(w, function(m) m[idx, idx])), c(length(idx), length(idx), 3)), allowOnly = FALSE); sienaDataCreate(net) }
dat <- sienaGroupCreate(list(gdat(which(grp == 1)), gdat(which(grp == 2))))
stats <- c("newrecip", "realrecip", "realtrans", "agreetrans")
runit <- function(stats, seed) {
	eff <- includeEffects(getEffects(dat), recip, transTrip, verbose = FALSE)
	eff <- includeGMoMStatistics(eff, include = TRUE, depvar = "net", verbose = FALSE, character = TRUE, stats)
	alg <- sienaAlgorithmCreate(projname = NULL, gmm = TRUE, cond = FALSE, n3 = 1000, seed = seed, nsub = 4, useStdInits = FALSE)
	ans <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
	list(theta = ans$theta[!ans$gmmEffects], se = sqrt(diag(ans$covtheta)), tmax = ans$tconv.max, targets = ans$targets)
}
res <- lapply(1:5, function(sd) runit(stats, 100 + sd))
cat("targets:\n"); print(round(res[[1]]$targets, 4))
th <- t(sapply(res, function(r) r$theta))
cat("theta mean over 5 seeds (rates of the four periods, outdegree recip transTrip):\n"); print(round(colMeans(th), 3))
cat("theta sd:\n"); print(round(apply(th, 2, sd), 3))
cat("se mean:\n"); print(round(colMeans(t(sapply(res, function(r) r$se))), 3))
cat("max tconv:", round(sapply(res, function(r) r$tmax), 3), "\n")
