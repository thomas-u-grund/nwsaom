# RSiena 1.6.14: a co-evolving behavior of the EVENTS of a two-mode network (sienaDependent(type = "behavior", nodeSet = "B")). The 40 x 20, three-wave network of
# dev/saom_rsiena_twomode_sim.R; RSiena simulates the behavior of the 20 events (values 1 to 4) from known parameters together with the network (wave 1 given),
# writes it to dev/saom_tmB_beh.csv and re-estimates the model (Method of Moments, unconditional): density, outdegree-activity?, altX of the behavior on the network;
# linear and quadratic shape of the behavior. Prints RSiena's targets and the estimates of NSEED seeds for nwsaom (dev/saom_tmB_beh.do, cscripts/test_nwsaom_tmbeh.do).
suppressMessages(library(RSiena))
set.seed(21)
W <- lapply(1:3, function(w) as.matrix(read.csv(sprintf("dev/saom_twomode_w%d.csv", w))))
A <- sienaNodeSet(40, nodeSetName = "A"); B <- sienaNodeSet(20, nodeSetName = "B")
b1 <- sample(1:4, 20, TRUE)
truth <- list(net = c(density = -2.0, altX = 0.35, cycle4 = 0.06), beh = c(linear = 0.2, quad = -0.15), rate = c(netrate = 4, behrate = 2.5))
simstep <- function(x, z) {
	dep <- sienaDependent(array(c(x, x), dim = c(40, 20, 2)), type = "bipartite", nodeSet = c("A", "B"), allowOnly = FALSE)
	beh <- sienaDependent(cbind(z, z), type = "behavior", nodeSet = "B", allowOnly = FALSE)
	d <- sienaDataCreate(dep, beh, nodeSets = list(A, B))
	e <- getEffects(d)
	e <- includeEffects(e, altX, interaction1 = "beh", name = "dep"); e <- includeEffects(e, cycle4, name = "dep"); e <- includeEffects(e, quad, name = "beh")
	e$initialValue[e$shortName == "Rate" & e$name == "dep"] <- truth$rate[1]; e$initialValue[e$shortName == "Rate" & e$name == "beh"] <- truth$rate[2]
	e$initialValue[e$shortName == "density" & e$type == "eval"] <- truth$net[1]; e$initialValue[e$shortName == "altX" & e$type == "eval"] <- truth$net[2]
	e$initialValue[e$shortName == "cycle4" & e$type == "eval"] <- truth$net[3]
	e$initialValue[e$shortName == "linear" & e$type == "eval"] <- truth$beh[1]; e$initialValue[e$shortName == "quad" & e$type == "eval"] <- truth$beh[2]
	alg <- sienaAlgorithmCreate(projname = NULL, seed = sample(1e6, 1), cond = FALSE, nsub = 0, n3 = 2, simOnly = TRUE)
	ans <- siena07(alg, data = d, effects = e, batch = TRUE, silent = TRUE, returnDeps = TRUE)
	m <- matrix(0, 40, 20); el <- ans$sims[[1]][[1]][[1]][[1]]; m[el[, 1:2, drop = FALSE]] <- 1
	list(m, as.vector(ans$sims[[1]][[1]][[2]][[1]]))
}
x <- W[[1]]; z <- b1; ZZ <- list(b1); XX <- list(x)
for (k in 2:3) { r <- simstep(XX[[k - 1]], ZZ[[k - 1]]); XX[[k]] <- r[[1]]; ZZ[[k]] <- r[[2]] }
Z <- do.call(cbind, ZZ); X <- XX
write.csv(data.frame(z1 = Z[, 1], z2 = Z[, 2], z3 = Z[, 3]), "dev/saom_tmB_beh.csv", row.names = FALSE)
for (k in 1:3) write.csv(X[[k]], sprintf("dev/saom_tmB_w%d.csv", k), row.names = FALSE)
cat("ties:", sapply(X, sum), " beh changes:", sum(abs(Z[, 2] - Z[, 1])), sum(abs(Z[, 3] - Z[, 2])), " beh means:", colMeans(Z), "\n")
dep <- sienaDependent(array(unlist(X), dim = c(40, 20, 3)), type = "bipartite", nodeSet = c("A", "B"))
beh <- sienaDependent(Z, type = "behavior", nodeSet = "B")
dat <- sienaDataCreate(dep, beh, nodeSets = list(A, B))
e <- getEffects(dat)
e <- includeEffects(e, altX, interaction1 = "beh", name = "dep"); e <- includeEffects(e, cycle4, name = "dep"); e <- includeEffects(e, quad, name = "beh")
for (ml in c(FALSE, TRUE)) for (sd in 1:as.integer(Sys.getenv("NSEED", "3"))) {
	alg <- if (ml) sienaAlgorithmCreate(projname = NULL, seed = sd, maxlike = TRUE, n3 = 1000, nsub = 4, n2start = 100, cond = FALSE)
	else sienaAlgorithmCreate(projname = NULL, seed = sd, n3 = 2000, nsub = 4, cond = FALSE)
	ans <- try(siena07(alg, data = dat, effects = e, batch = TRUE, silent = TRUE, verbose = FALSE), silent = TRUE)
	if (inherits(ans, "try-error")) { cat(if (ml) "ML" else "MoM", "seed", sd, "failed:", conditionMessage(attr(ans, "condition")), "\n"); next }
	if (!ml && sd == 1) cat("targets:", paste(round(ans$targets, 3), collapse = " "), "\n")
	cat(if (ml) "ML" else "MoM", "seed", sd, "theta:", paste(round(ans$theta, 3), collapse = " "), " se:", paste(round(ans$se, 3), collapse = " "), " tmax", round(ans$tmax, 3), "\n")
}
cat("effects:", paste(ans$effects$effectName, collapse = " | "), "\n")
