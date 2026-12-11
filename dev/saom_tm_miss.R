# RSiena 1.6.14 with MISSING tie values in a two-mode (bipartite) network: the 40 x 20, three-wave data of dev/saom_rsiena_twomode_sim.R with 25 / 30 / 20 tie
# values set to NA (set.seed(5)); Method of Moments and maximum likelihood. Writes the data with missing values (dev/saom_tm_miss_w*.csv, "." = missing) and
# prints the targets and the estimates of NSEED seeds for nwsaom (dev/saom_tm_miss.do, cscripts/test_nwsaom_tmmiss.do).
suppressMessages(library(RSiena))
set.seed(5)
w <- lapply(1:3, function(k) as.matrix(read.csv(sprintf("dev/saom_twomode_w%d.csv", k))))
nm <- c(25, 30, 20)
for (k in 1:3) w[[k]][sample(length(w[[k]]), nm[k])] <- NA
for (k in 1:3) write.table(w[[k]], sprintf("dev/saom_tm_miss_w%d.csv", k), sep = ",", row.names = FALSE, col.names = paste0("v", 1:20), na = ".")
A <- sienaNodeSet(40, nodeSetName = "A"); B <- sienaNodeSet(20, nodeSetName = "B")
dep <- sienaDependent(array(unlist(w), dim = c(40, 20, 3)), type = "bipartite", nodeSet = c("A", "B"))
dat <- sienaDataCreate(dep, nodeSets = list(A, B))
eff <- includeEffects(getEffects(dat), inPopSqrt, outAct, cycle4)
for (ml in c(FALSE, TRUE)) for (s in 1:as.integer(Sys.getenv("NSEED", "3"))) {
	al <- if (ml) sienaAlgorithmCreate(projname = NULL, seed = s, maxlike = TRUE, n3 = 1000, nsub = 4, n2start = 100, cond = FALSE)
	      else sienaAlgorithmCreate(projname = NULL, seed = s, n3 = 2000, nsub = 4, cond = FALSE)
	ans <- try(siena07(al, data = dat, effects = eff, batch = TRUE, silent = TRUE, verbose = FALSE), silent = TRUE)
	if (inherits(ans, "try-error")) { cat(if (ml) "ML" else "MoM", "seed", s, "failed\n"); next }
	if (!ml && s == 1) cat("targets:", paste(round(ans$targets, 3), collapse = " "), "\n")
	cat(if (ml) "ML" else "MoM", "seed", s, "theta:", paste(round(ans$theta, 3), collapse = " "), " se:", paste(round(ans$se, 3), collapse = " "), " tmax", round(ans$tmax, 3), "\n")
}
cat("effects:", paste(ans$effects$effectName, collapse = " | "), "\n")
