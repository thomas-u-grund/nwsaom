# RSiena reference for estat gof after nwsaom multinet with a two-mode member AND a behavior of the actors: sienaGOF BehaviorDistribution, OutdegreeDistribution and
# IndegreeDistribution of the two-mode member, and the mean simulated behavior (data dev/saom_gof_mn2m_B*.csv, saom_mn2m_F*.csv, saom_mn2m_bh.csv). Rscript dev/saom_gof_mn2m_beh.R
suppressMessages(library(RSiena))
nA <- 30; nE <- 12
Fm <- lapply(1:3, function(w) as.matrix(read.csv(sprintf("dev/saom_mn2m_F%d.csv", w), header = FALSE)))
Bm <- lapply(1:3, function(w) as.matrix(read.csv(sprintf("dev/saom_gof_mn2m_B%d.csv", w), header = FALSE)))
bh <- as.matrix(read.csv("dev/saom_mn2m_bh.csv", header = FALSE))
Fd <- sienaDependent(array(unlist(Fm), dim = c(nA, nA, 3)), nodeSet = "A")
Bd <- sienaDependent(array(unlist(Bm), dim = c(nA, nE, 3)), type = "bipartite", nodeSet = c("A", "E"))
bA <- sienaDependent(bh, type = "behavior", nodeSet = "A")
d <- sienaDataCreate(Fd = Fd, Bd = Bd, bA = bA, nodeSets = list(A = sienaNodeSet(nA, "A"), E = sienaNodeSet(nE, "E")))
e <- getEffects(d)
e <- includeEffects(e, recip, name = "Fd")
e <- includeEffects(e, avAlt, name = "bA", interaction1 = "Fd")
e <- includeEffects(e, outdeg, name = "bA", interaction1 = "Bd")
for (sd in 1:as.integer(Sys.getenv("SEEDS", "3"))) {
	r <- siena07(sienaAlgorithmCreate(projname = NULL, seed = sd, n3 = 1000, nsub = 4, cond = FALSE), data = d, effects = e, batch = TRUE, verbose = FALSE, silent = TRUE, returnDeps = TRUE)
	cat("SEED", sd, "THETA", round(r$theta, 3), "\n")
	f <- sienaGOF(r, BehaviorDistribution, varName = "bA", verbose = FALSE, join = TRUE, levls = 1:5, cumulative = FALSE)
	cat("GOF", sd, "bA BD mhd =", round(f[[1]]$ObservedTestStat, 3), "p =", round(f[[1]]$p, 3), "\n")
	for (v in c("Bd", "Fd")) for (st in c("OD", "ID")) {
		f <- if (st == "OD") sienaGOF(r, OutdegreeDistribution, varName = v, verbose = FALSE, join = TRUE, levls = 0:15, cumulative = FALSE) else sienaGOF(r, IndegreeDistribution, varName = v, verbose = FALSE, join = TRUE, levls = 0:15, cumulative = FALSE)
		cat("GOF", sd, v, st, "mhd =", round(f[[1]]$ObservedTestStat, 3), "p =", round(f[[1]]$p, 3), "\n")
	}
	for (pd in 1:2) cat("SIMBEH", sd, "period", pd, round(mean(sapply(r$sims, function(s) mean(s[[1]]$bA[[pd]]))), 3), "obs", round(mean(bh[, pd + 1]), 3), "\n")
}
