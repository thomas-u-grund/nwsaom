# RSiena 1.6.14: a one-mode network F (30 actors), a two-mode network B (30 actors x 12 events) and a behavior of the ACTORS (node set A), 3 waves.
# Data: dev/saom_mn2m_F1..3.csv, dev/saom_mn2m_B1..3.csv (saom_rsiena_mn2m.R), dev/saom_mn2m_bh.csv (written here once).
# Environment: TARGETS=1 prints the observed statistics only; else estimates for seeds 1:SEEDS (default 2). MODEL = a (default) or b.
suppressMessages(library(RSiena))
nA <- 30; nE <- 12
if (!file.exists("dev/saom_mn2m_bh.csv")) {
	set.seed(99)
	z <- sample(2:4, nA, replace = TRUE); out <- z
	for (w in 2:3) { z <- pmin(5, pmax(1, z + sample(c(-1, 0, 0, 1), nA, replace = TRUE))); out <- cbind(out, z) }
	write.table(out, "dev/saom_mn2m_bh.csv", sep = ",", row.names = FALSE, col.names = FALSE)
}
Fm <- lapply(1:3, function(w) as.matrix(read.csv(sprintf("dev/saom_mn2m_F%d.csv", w), header = FALSE)))
Bm <- lapply(1:3, function(w) as.matrix(read.csv(sprintf("dev/saom_mn2m_B%d.csv", w), header = FALSE)))
bh <- as.matrix(read.csv("dev/saom_mn2m_bh.csv", header = FALSE))
Fd <- sienaDependent(array(unlist(Fm), dim = c(nA, nA, 3)), nodeSet = "A")
Bd <- sienaDependent(array(unlist(Bm), dim = c(nA, nE, 3)), type = "bipartite", nodeSet = c("A", "E"))
bA <- sienaDependent(bh, type = "behavior", nodeSet = "A")
d <- sienaDataCreate(Fd = Fd, Bd = Bd, bA = bA, nodeSets = list(A = sienaNodeSet(nA, "A"), E = sienaNodeSet(nE, "E")))
e <- getEffects(d)
e <- includeEffects(e, recip, name = "Fd")
mod <- Sys.getenv("MODEL", "a")
if (mod != "n") {
e <- includeEffects(e, avAlt, name = "bA", interaction1 = "Fd")
e <- includeEffects(e, outdeg, name = "bA", interaction1 = "Bd")
e <- includeEffects(e, egoX, name = "Bd", interaction1 = "bA")
}
if (!(mod %in% c("s", "n"))) e <- includeEffects(e, inPopSqrt, outAct, name = "Bd")
if (mod != "n") e <- includeEffects(e, egoX, name = "Fd", interaction1 = "bA")
if (mod == "b") e <- includeEffects(e, popAlt, name = "bA", interaction1 = "Bd")
if (mod == "c") e <- includeEffects(e, totPopAlt, outIsolate, name = "bA", interaction1 = "Bd")
nseed <- as.integer(Sys.getenv("SEEDS", "2"))
if (Sys.getenv("TARGETS", "0") == "1") {
	ans <- siena07(sienaAlgorithmCreate(projname = NULL, seed = 1, n3 = 50, nsub = 0, cond = FALSE), data = d, effects = e, batch = TRUE, silent = TRUE)
	cat("RSIENA names", paste(ans$effects$effectName[ans$effects$include], collapse = " | "), "\n"); cat("RSIENA targets", round(ans$targets, 4), "\n")
} else for (sd in 1:nseed) {
	ans <- siena07(sienaAlgorithmCreate(projname = NULL, seed = sd, n3 = 1000, nsub = 4, cond = FALSE), data = d, effects = e, batch = TRUE, silent = TRUE)
	cat("RSIENA names", paste(ans$effects$shortName[ans$effects$include], ans$effects$name[ans$effects$include], sep = "@", collapse = " "), "\n"); cat("RSIENA seed", sd, "targets", round(ans$targets, 3), "\n est", round(c(ans$rate, ans$theta), 3), "\n se", round(sqrt(diag(ans$covtheta)), 3), "\n")
}
# sameWXClosure of the two-mode network Bd with the behavior bA as the covariate (nwsaom multinet cross1(samewxclosure:behavior)):
# Rscript with SWX=1: target and the mean of five seeds
if (Sys.getenv("SWX", "0") == "1") {
	e <- includeEffects(getEffects(d), recip, name = "Fd")
	e <- includeEffects(e, outAct, name = "Bd", include = FALSE)
	e <- includeEffects(e, "sameWXClosure", name = "Bd", interaction1 = "Fd", interaction2 = "bA", character = TRUE)
	e <- includeEffects(e, linear, quad, name = "bA")
	ans <- siena07(sienaAlgorithmCreate(projname = NULL, seed = 1, n3 = 50, nsub = 0, cond = FALSE), data = d, effects = e, batch = TRUE, silent = TRUE)
	cat("RSIENA sameWXClosure targets", round(ans$targets, 4), "\n")
	res <- sapply(1:5, function(sd) { a <- siena07(sienaAlgorithmCreate(projname = NULL, seed = sd, n3 = 1000, nsub = 4, cond = FALSE, useStdInits = FALSE), data = d, effects = e, batch = TRUE, silent = TRUE); c(a$theta, a$se) })
	k <- nrow(res) / 2; cat("mean theta", round(rowMeans(res)[1:k], 4), "\nmean se", round(rowMeans(res)[(k + 1):(2 * k)], 4), "\n")
}
