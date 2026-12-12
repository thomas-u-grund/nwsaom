# groups() with a two-mode network: RSiena 1.6.14 reference. Two groups of bipartite data (25 actors x 10 events and 20 x 8, three
# waves each), generated from known parameters with RSiena, written to dev/saom_gtm_*.csv; then sienaGroupCreate + siena07 (unconditional,
# 3 seeds) prints the targets (observed statistics, summed over all periods of both groups) and the estimates.
# Run from the repository root: Rscript dev/saom_rsiena_groups_tm.R
library(RSiena)
set.seed(20261212)
dims <- list(c(25, 10), c(20, 8))
truth <- list(density = -2.6, inPopSqrt = 0.5, outAct = 0.03, cycle4 = 0.10, egoX = 0.4, altX = 0.3)
mk <- function(g) {
	na <- dims[[g]][1]; ne <- dims[[g]][2]
	A <- sienaNodeSet(na, nodeSetName = "A"); B <- sienaNodeSet(ne, nodeSetName = "B")
	list(na = na, ne = ne, A = A, B = B, ega = rnorm(na), altb = rnorm(ne))
}
G <- lapply(1:2, mk)
simfrom <- function(g, x, rate) {
	d <- G[[g]]
	dep1 <- sienaDependent(array(c(x, x), dim = c(d$na, d$ne, 2)), type = "bipartite", nodeSet = c("A", "B"), allowOnly = FALSE)
	cv1 <- coCovar(d$ega, nodeSet = "A"); cv2 <- coCovar(d$altb, nodeSet = "B")
	d1 <- sienaDataCreate(dep1, cv1, cv2, nodeSets = list(d$A, d$B))
	e1 <- getEffects(d1)
	e1 <- includeEffects(e1, inPopSqrt, outAct, cycle4)
	e1 <- includeEffects(e1, egoX, interaction1 = "cv1"); e1 <- includeEffects(e1, altX, interaction1 = "cv2")
	e1$initialValue[e1$shortName == "Rate"] <- rate
	for (nm in names(truth)) e1$initialValue[e1$shortName == nm & e1$type == "eval"] <- truth[[nm]]
	alg <- sienaAlgorithmCreate(projname = NULL, seed = sample(1e6, 1), cond = FALSE, nsub = 0, n3 = 2, simOnly = TRUE)
	ans <- siena07(alg, data = d1, effects = e1, batch = TRUE, silent = TRUE, returnDeps = TRUE)
	m <- matrix(0, d$na, d$ne); el <- ans$sims[[1]][[1]][[1]][[1]]; m[el[, 1:2, drop = FALSE]] <- 1
	m
}
W <- list()
for (g in 1:2) {
	d <- G[[g]]
	x1 <- matrix(rbinom(d$na * d$ne, 1, 0.15), d$na, d$ne)
	x2 <- simfrom(g, x1, 4); x3 <- simfrom(g, x2, 3)
	W[[g]] <- list(x1, x2, x3)
	for (k in 1:3) write.table(W[[g]][[k]], sprintf("dev/saom_gtm_g%d_w%d.csv", g, k), sep = ",", row.names = FALSE, col.names = FALSE)
	write.table(d$ega, sprintf("dev/saom_gtm_g%d_ega.csv", g), row.names = FALSE, col.names = FALSE)
	write.table(d$altb, sprintf("dev/saom_gtm_g%d_altb.csv", g), row.names = FALSE, col.names = FALSE)
	cat("group", g, "edges:", sapply(W[[g]], sum), "changes:", sum(abs(W[[g]][[1]] - W[[g]][[2]])), sum(abs(W[[g]][[2]] - W[[g]][[3]])), "\n")
}
mkdat <- function(g) {
	d <- G[[g]]
	dep <- sienaDependent(array(unlist(W[[g]]), dim = c(d$na, d$ne, 3)), type = "bipartite", nodeSet = c("A", "B"))
	cv1 <- coCovar(d$ega, nodeSet = "A"); cv2 <- coCovar(d$altb, nodeSet = "B")
	sienaDataCreate(dep, cv1, cv2, nodeSets = list(d$A, d$B))
}
dat <- sienaGroupCreate(list(mkdat(1), mkdat(2)))
# feature sets (RSiena effects added to the density): base, ctr (centred degree effects: the averages belong to the group's data object),
# misc (outIso antiInIso and the squared covariates)
setup <- function(set) {
	eff <- getEffects(dat)
	if (set == "base") { eff <- includeEffects(eff, inPopSqrt, outAct, cycle4); eff <- includeEffects(eff, egoX, interaction1 = "cv1"); eff <- includeEffects(eff, altX, interaction1 = "cv2") }
	if (set == "ctr") { eff <- includeEffects(eff, inPop.c, outAct.c); eff <- includeEffects(eff, egoX, interaction1 = "cv1"); eff <- includeEffects(eff, altX, interaction1 = "cv2") }
	if (set == "misc") { eff <- includeEffects(eff, outIso, antiInIso, in3Plus); eff <- includeEffects(eff, egoSqX, interaction1 = "cv1"); eff <- includeEffects(eff, altSqX, interaction1 = "cv2") }
	eff
}
nseed <- as.integer(Sys.getenv("NSEED", "10"))
for (set in strsplit(Sys.getenv("SETS", "base,ctr,misc"), ",")[[1]]) for (cond in c(FALSE, TRUE)) {
	if (cond && set != "base") next
	eff <- setup(set)
	res <- NULL; tg <- NULL
	for (s in 1:nseed) {
		alg <- sienaAlgorithmCreate(projname = NULL, cond = cond, seed = s, n3 = 2000, nsub = 4)
		a <- siena07(alg, data = dat, effects = eff, batch = TRUE, verbose = FALSE, silent = TRUE, returnDeps = FALSE)
		ef <- a$effects[a$effects$include, ]
		th <- data.frame(seed = s, name = ef$effectName, theta = a$theta, se = sqrt(diag(a$covtheta)))
		if (a$cconditional) th <- rbind(data.frame(seed = s, name = paste("rate", seq_along(a$rate)), theta = a$rate, se = sqrt(a$vrate)), th)
		res <- rbind(res, th)
		if (s == 1) tg <- data.frame(name = ef$effectName[ef$type != "rate"], target = tail(a$targets, sum(ef$type != "rate")))
	}
	write.csv(res, sprintf("dev/saom_rsiena_groups_tm_%s_cond%d.csv", set, as.integer(cond)), row.names = FALSE)
	if (!cond) write.csv(tg, sprintf("dev/saom_rsiena_groups_tm_%s_targets.csv", set), row.names = FALSE)
	cat(set, cond, "done; mean theta:", paste(round(tapply(res$theta, res$name, mean), 3), collapse = " "), "\n")
}
