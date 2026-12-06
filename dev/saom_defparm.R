# RSiena 1.6.14: effects included WITHOUT a parameter take getEffects()$parm (gwesp 69, outTrunc/outMore/outThreshold/outInv/outSqInv 1, avDeg 2);
# observed statistics (siena07 targets, summed over the two periods) on s50 waves 1-3, first 30 actors, for nwsaom's bare gwesp, outtrunc, ... options
# Rscript dev/saom_defparm.R   (run from the repository root)
library(RSiena)
n <- 30
w <- list(s501[1:n, 1:n], s502[1:n, 1:n], s503[1:n, 1:n])
arr <- array(0, c(n, n, 3)); for (k in 1:3) arr[, , k] <- w[[k]]
dat <- sienaDataCreate(sienaDependent(arr))
effs <- c("gwespFF", "gwespFB", "gwespBF", "gwespBB", "gwespRR", "gwdspFF", "gwdspFB", "outTrunc", "outMore", "outThreshold", "outInv", "outSqInv", "avDeg")
for (e in effs) {
	eff <- getEffects(dat)
	eff <- includeEffects(eff, recip, verbose = FALSE)
	eff <- eval(parse(text = sprintf("includeEffects(eff, %s, verbose = FALSE)", e)))
	d <- as.data.frame(eff)
	parm <- d$parm[d$include & d$shortName == e]
	alg <- sienaAlgorithmCreate(projname = NULL, cond = FALSE, n3 = 20, nsub = 1, seed = 1, useStdInits = FALSE)
	ans <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
	cat(sprintf("TARGET %s parm %g: %s\n", e, parm, paste(round(ans$targets, 4), collapse = " ")))
}
