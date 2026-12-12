# RSiena 1.6.14: a one-mode network F (30 actors, node set A), a two-mode network B (30 actors x 12 events, node sets A and E) and a behavior of the EVENTS
# (sienaDependent(type = "behavior", nodeSet = "E")), 3 waves. Data: dev/saom_mn2m_F1..3.csv, dev/saom_mn2m_B1..3.csv (saom_rsiena_mn2m.R),
# dev/saom_mn2m_eb.csv (the behavior of the 12 events, values 1 to 4, written here once).
# Environment: TARGETS=1 prints the observed statistics only; else estimates for seeds 1:SEEDS (default 3). MODEL = a (default: altX, linear, quad) | b (adds altSqX).
suppressMessages(library(RSiena))
nA <- 30; nE <- 12
if (!file.exists("dev/saom_mn2m_eb.csv")) {
	set.seed(77)
	z <- sample(1:4, nE, replace = TRUE); out <- z
	for (w in 2:3) { z <- pmin(4, pmax(1, z + sample(c(-1, 0, 0, 1), nE, replace = TRUE))); out <- cbind(out, z) }
	write.table(out, "dev/saom_mn2m_eb.csv", sep = ",", row.names = FALSE, col.names = FALSE)
}
Fm <- lapply(1:3, function(w) as.matrix(read.csv(sprintf("dev/saom_mn2m_F%d.csv", w), header = FALSE)))
Bm <- lapply(1:3, function(w) as.matrix(read.csv(sprintf("dev/saom_mn2m_B%d.csv", w), header = FALSE)))
eb <- as.matrix(read.csv("dev/saom_mn2m_eb.csv", header = FALSE))
# MISS=1 (both networks) or MISS=2 (the one-mode network only; nwsaom multinet takes missing ties of a one-mode network only): missing ties in waves 2 and 3 (cells with (7 i + 3 j) mod 40 = 0 of B and (5 i + 11 j) mod 37 = 0 of F; the same rule in dev/saom_rsiena_mn2m_evbeh.do)
if (Sys.getenv("MISS", "0") != "0") for (w in 2:3) {
	for (i in 1:nA) { for (j in 1:nE) if (Sys.getenv("MISS") == "1" && (7 * i + 3 * j) %% 40 == 0) Bm[[w]][i, j] <- NA
		for (j in 1:nA) if (i != j && (5 * i + 11 * j) %% 37 == 0) Fm[[w]][i, j] <- NA }
}
cat("missing cells per wave: B", sapply(Bm, function(m) sum(is.na(m))), " F", sapply(Fm, function(m) sum(is.na(m))), "\n")
Fd <- sienaDependent(array(unlist(Fm), dim = c(nA, nA, 3)), nodeSet = "A")
Bd <- sienaDependent(array(unlist(Bm), dim = c(nA, nE, 3)), type = "bipartite", nodeSet = c("A", "E"))
bE <- sienaDependent(eb, type = "behavior", nodeSet = "E")
d <- sienaDataCreate(Fd = Fd, Bd = Bd, bE = bE, nodeSets = list(A = sienaNodeSet(nA, "A"), E = sienaNodeSet(nE, "E")))
e <- getEffects(d)
e <- includeEffects(e, recip, name = "Fd")
e <- includeEffects(e, altX, name = "Bd", interaction1 = "bE")
if (Sys.getenv("MODEL", "a") == "b") e <- includeEffects(e, altSqX, name = "Bd", interaction1 = "bE")
e <- includeEffects(e, linear, quad, name = "bE")
nseed <- as.integer(Sys.getenv("SEEDS", "3"))
if (Sys.getenv("TARGETS", "0") == "1") {
	ans <- siena07(sienaAlgorithmCreate(projname = NULL, seed = 1, n3 = 50, nsub = 0, cond = FALSE), data = d, effects = e, batch = TRUE, silent = TRUE)
	cat("RSIENA names", paste(ans$effects$effectName[ans$effects$include], collapse = " | "), "\n"); cat("RSIENA targets", round(ans$targets, 4), "\n")
} else for (sd in 1:nseed) {
	ans <- siena07(sienaAlgorithmCreate(projname = NULL, seed = sd, n3 = 1000, nsub = 4, cond = FALSE), data = d, effects = e, batch = TRUE, silent = TRUE)
	cat("RSIENA names", paste(ans$effects$shortName[ans$effects$include], ans$effects$name[ans$effects$include], sep = "@", collapse = " "), "\n")
	cat("RSIENA seed", sd, "theta", round(ans$theta, 3), "se", round(ans$se, 3), "tmax", round(ans$tmax, 3), "\n")
}
