# RSiena reference for estat gof / estat simulate after nwsaom multinet with a TWO-MODE member: sienaGOF OutdegreeDistribution / IndegreeDistribution on both
# members (Bd two-mode 30 x 12, Fd one-mode 30 x 30; data dev/saom_mn2m_B*.csv, F*.csv), and the mean simulated end ties. Rscript dev/saom_gof_mn2m.R
# TriadCensus on the bipartite network fails in RSiena 1.6.14 itself (mat + t(mat) non-conformable), so no triad statistic is offered for the two-mode member.
suppressMessages(library(RSiena))
nA <- 30; nE <- 12
# RSiena quirk (sparseMatrixExtraction0): the OBSERVED matrix of sienaGOF has diag(x) <- 0 also for a rectangular bipartite matrix, so the ties (i, i) of the
# actor-by-event matrix are dropped from the observed statistic (not from the simulated ones). nwsaom does not copy this; the data used here have no ties (i, i), i = 1..12
# (written once as dev/saom_gof_mn2m_B1..3.csv, the same files are read by cscripts/test_nwsaom_mn_estat2mode.do), so that the statistic is the same.
for (w in 1:3) if (!file.exists(sprintf("dev/saom_gof_mn2m_B%d.csv", w))) {
	x <- as.matrix(read.csv(sprintf("dev/saom_mn2m_B%d.csv", w), header = FALSE)); x[cbind(1:12, 1:12)] <- 0
	write.table(x, sprintf("dev/saom_gof_mn2m_B%d.csv", w), sep = ",", row.names = FALSE, col.names = FALSE)
}
Bm <- lapply(1:3, function(w) as.matrix(read.csv(sprintf("dev/saom_gof_mn2m_B%d.csv", w), header = FALSE)))
Fm <- lapply(1:3, function(w) as.matrix(read.csv(sprintf("dev/saom_mn2m_F%d.csv", w), header = FALSE)))
Fd <- sienaDependent(array(unlist(Fm), dim = c(nA, nA, 3)), nodeSet = "A")
Bd <- sienaDependent(array(unlist(Bm), dim = c(nA, nE, 3)), type = "bipartite", nodeSet = c("A", "E"))
d <- sienaDataCreate(Fd = Fd, Bd = Bd, nodeSets = list(A = sienaNodeSet(nA, "A"), E = sienaNodeSet(nE, "E")))
e <- getEffects(d)
e <- includeEffects(e, recip, name = "Fd")
nseed <- as.integer(Sys.getenv("SEEDS", "3"))
for (sd in 1:nseed) {
	al <- sienaAlgorithmCreate(projname = NULL, seed = sd, n3 = 1000, nsub = 4, cond = FALSE)
	r <- siena07(al, data = d, effects = e, batch = TRUE, verbose = FALSE, silent = TRUE, returnDeps = TRUE)
	cat("SEED", sd, "THETA", round(r$theta, 3), "\n")
	for (v in c("Bd", "Fd")) for (st in c("OD", "ID")) {
		# the statistic as nwsaom's estat gof defines it: the non-cumulative degree distribution at 0..15 (nwsaom maxdeg(15)); RSiena's default is the cumulative one at 0:8
		lv <- if (Sys.getenv("RSDEFAULT", "0") == "1") 0:8 else 0:15; cu <- Sys.getenv("RSDEFAULT", "0") == "1"
		f <- if (st == "OD") sienaGOF(r, OutdegreeDistribution, varName = v, verbose = FALSE, join = TRUE, levls = lv, cumulative = cu) else sienaGOF(r, IndegreeDistribution, varName = v, verbose = FALSE, join = TRUE, levls = lv, cumulative = cu)
		cat("GOF", sd, v, st, "mhd =", round(f[[1]]$ObservedTestStat, 3), "p =", round(f[[1]]$p, 3), "\n")
	}
	# mean simulated end ties per member and period vs observed (the simulated networks of returnDeps are edge lists)
	obs <- list(Bd = Bm, Fd = Fm)
	for (v in c("Bd", "Fd")) for (pd in 1:2) {
		tie <- sapply(r$sims, function(s) nrow(s[[1]][[v]][[pd]]))
		cat("SIMTIES", sd, v, "period", pd, round(mean(tie), 2), "obs", sum(obs[[v]][[pd + 1]]), "\n")
	}
}
