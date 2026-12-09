# RSiena 1.6.14: the wiener effect of a continuous dependent variable (getEffects(..., onePeriodSde = TRUE)): one period (two waves), the Wiener parameter g is
# estimated and the scale parameter is fixed at 1. Data: the first two waves of dev/saom_cont_{w1,w2,z}.csv (see dev/saom_continuous.R); model: outdegree and
# reciprocity of the network, the continuous variable with feedback, intercept and wiener. Also the default model (scale parameter estimated, g = 1) for comparison.
# Rscript dev/saom_wiener.R   (from the repository root; prints the targets and the estimates of 5 seeds)
suppressMessages(library(RSiena))
x1 <- as.matrix(read.csv("dev/saom_cont_w1.csv")); x2 <- as.matrix(read.csv("dev/saom_cont_w2.csv")); n <- nrow(x1)
zz <- as.matrix(read.csv("dev/saom_cont_z.csv"))[, 1:2]
fr <- sienaDependent(array(c(x1, x2), c(n, n, 2)), allowOnly = FALSE)
z <- sienaDependent(zz, type = "continuous")
dat <- sienaDataCreate(fr, z)
runit <- function(seed, wiener) {
	eff <- getEffects(dat, onePeriodSde = wiener)
	eff <- includeEffects(eff, recip, name = "fr", verbose = FALSE)
	alg <- sienaAlgorithmCreate(projname = NULL, cond = FALSE, n3 = 1000, seed = seed, nsub = 4, useStdInits = FALSE)
	ans <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
	list(theta = ans$theta, se = sqrt(diag(ans$covtheta)), tmax = ans$tconv.max, targets = ans$targets, names = ans$effects$effectName[ans$effects$include])
}
for (w in c(TRUE, FALSE)) {
	cat("== onePeriodSde =", w, "\n")
	res <- lapply(1:5, function(sd) runit(100 + sd, w))
	cat("effects:", res[[1]]$names, "\n")
	cat("targets:", round(res[[1]]$targets, 4), "\n")
	th <- t(sapply(res, function(r) r$theta)); se <- t(sapply(res, function(r) r$se))
	cat("theta, mean over 5 seeds:\n"); print(round(colMeans(th), 3))
	cat("theta sd:\n"); print(round(apply(th, 2, sd), 3))
	cat("se, mean:\n"); print(round(colMeans(se), 3))
	cat("max tconv:", round(sapply(res, function(r) r$tmax), 3), "\n")
}
