# RSiena 1.6.14 for nwsaom multinet with missing tie values, composition change and structural codes in a TWO-MODE and in a NON-DIRECTED member
# (cscripts/test_nwsaom_mn2mode.do). Data of dev/saom_mn2m_B*.csv (two-mode, 30 actors x 12 events), dev/saom_mn2m_F*.csv (directed one-mode on the
# actors), dev/saom_mn1m_S*.csv (non-directed one-mode on the actors); the variants with holes are written once to dev/saom_mnx_*.csv ("." = missing).
# Usage: CASE=bf|bs|fs|ss  FEAT=miss|comp|struct  MODEL=mom|ml  TARGETS=1 (observed statistics only)  SEEDS=3   Rscript dev/saom_mn2m_miss.R
suppressMessages(library(RSiena))
nA <- 30; nE <- 12
rd <- function(f) as.matrix(read.csv(f, header = FALSE, na.strings = "."))
if (!file.exists("dev/saom_mnx_B1.csv")) {
	set.seed(9001)
	for (w in 1:3) {
		B <- rd(sprintf("dev/saom_mn2m_B%d.csv", w)); F <- rd(sprintf("dev/saom_mn2m_F%d.csv", w)); S <- rd(sprintf("dev/saom_mn1m_S%d.csv", w))
		B[sample(length(B), 18)] <- NA
		F[sample(which(row(F) != col(F)), 40)] <- NA
		k <- sample(which(upper.tri(S)), 20); S[k] <- NA; S[t(upper.tri(S)) & is.na(t(S))] <- NA; S[lower.tri(S)] <- t(S)[lower.tri(S)]
		write.table(B, sprintf("dev/saom_mnx_B%d.csv", w), sep = ",", row.names = FALSE, col.names = FALSE, na = ".")
		write.table(F, sprintf("dev/saom_mnx_F%d.csv", w), sep = ",", row.names = FALSE, col.names = FALSE, na = ".")
		write.table(S, sprintf("dev/saom_mnx_S%d.csv", w), sep = ",", row.names = FALSE, col.names = FALSE, na = ".")
	}
	# composition: joining and leaving times (RSiena: 1 = first wave ... 3 = last, fractions inside a period), 5 joiners and 5 leavers among the actors
	cm <- cbind(join = rep(1, nA), leave = rep(3, nA))
	cm[1:4, 1] <- c(1.4, 1.7, 2.3, 2.6); cm[5:8, 2] <- c(1.3, 1.8, 2.2, 2.7); cm[9, ] <- c(1.5, 2.5)
	write.table(cm, "dev/saom_mnx_comp.csv", sep = ",", row.names = FALSE, col.names = FALSE)
	# whole-wave composition change (present()): 4 actors join at wave 2, 3 at wave 3, 3 leave after wave 1, 3 after wave 2
	ci <- cbind(join = rep(1, nA), leave = rep(3, nA)); ci[1:4, 1] <- 2; ci[5:7, 1] <- 3; ci[8:10, 2] <- 1; ci[11:13, 2] <- 2
	write.table(ci, "dev/saom_mnx_compint.csv", sep = ",", row.names = FALSE, col.names = FALSE)
}
case <- Sys.getenv("CASE", "bf"); feat <- Sys.getenv("FEAT", "miss"); model <- Sys.getenv("MODEL", "mom")
nseed <- as.integer(Sys.getenv("SEEDS", "3")); targets <- Sys.getenv("TARGETS", "0") == "1"
pre <- if (feat == "miss") "mnx" else "mnx"
mk <- function(f, ns) {
	arr <- array(unlist(lapply(1:3, function(w) rd(sprintf(f, w)))), dim = c(nrow(rd(sprintf(f, 1))), ncol(rd(sprintf(f, 1))), 3))
	if (feat != "miss") arr[is.na(arr)] <- 0	# composition / structural runs: complete data unless FEAT=missstruct
	arr
}
nets <- list(); nsets <- list(A = sienaNodeSet(nA, "A"))
n1 <- substr(case, 1, 1); n2 <- substr(case, 2, 2)
fileOf <- function(ch) switch(ch, b = "dev/saom_mnx_B%d.csv", f = "dev/saom_mnx_F%d.csv", s = "dev/saom_mnx_S%d.csv")
a1 <- mk(fileOf(n1)); a2 <- mk(fileOf(n2))
if (n1 == "b") { X1 <- sienaDependent(a1, type = "bipartite", nodeSet = c("A", "E")); nsets$E <- sienaNodeSet(nE, "E") } else X1 <- sienaDependent(a1, nodeSet = "A")
X2 <- sienaDependent(a2, nodeSet = "A")
parts <- if (n1 == "b") list(X2 = X2, X1 = X1) else list(X1 = X1, X2 = X2)
if (feat %in% c("comp", "pres")) {
	cm <- as.matrix(read.csv(if (feat == "comp") "dev/saom_mnx_comp.csv" else "dev/saom_mnx_compint.csv", header = FALSE))
	if (Sys.getenv("COMPV") == "L") cm[, 1] <- 1
	if (Sys.getenv("COMPV") == "J") cm[, 2] <- 3
	parts$cc <- sienaCompositionChange(lapply(1:nA, function(i) c(cm[i, 1], cm[i, 2])), option = 1, nodeSet = "A")
}
d <- do.call(sienaDataCreate, c(parts, list(nodeSets = nsets)))
ef <- getEffects(d)
if (n1 == "b" && Sys.getenv("EFFB") != "density") { ef <- includeEffects(ef, inPopSqrt, outAct, name = "X1") }
if (n2 == "f") ef <- includeEffects(ef, recip, name = "X2")
if (n1 == "f") ef <- includeEffects(ef, recip, name = "X1")
ml <- (model == "ml")
if (targets) {
	ans <- siena07(sienaAlgorithmCreate(projname = NULL, seed = 1, n3 = 50, nsub = 0, cond = FALSE, maxlike = FALSE), data = d, effects = ef, batch = TRUE, silent = TRUE)
	cat("RSIENA targets", case, feat, ":", round(ans$targets, 4), "\n")
} else {
	th <- NULL
	for (sd in 1:nseed) {
		al <- sienaAlgorithmCreate(projname = NULL, seed = 100 + sd, n3 = if (ml) 600 else 1000, nsub = 4, cond = FALSE, maxlike = ml, silent = TRUE)
		ans <- siena07(al, data = d, effects = ef, batch = TRUE, silent = TRUE, returnDeps = FALSE)
		th <- rbind(th, ans$theta)
		cat("RSIENA", case, feat, model, "seed", sd, ":", round(ans$theta, 3), "\n")
	}
	cat("RSIENA MEAN", case, feat, model, ":", round(colMeans(th), 3), "\n")
	cat("theta order:", paste(ef$effectName[ef$include], collapse = " | "), "\n")
}
cat("effects:", paste(ef$effectName[ef$include], collapse = " | "), "\n")
