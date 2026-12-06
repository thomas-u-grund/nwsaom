# RSiena 1.6.14 maximum likelihood (siena07 maxlike = TRUE) with MISSING data: Glasgow s501 -> s502 (50 actors, one period) and the drinking behavior s50a
# (waves 1 and 2), with 4% of the tie values and 4 behavior values per wave set to NA (set.seed(7)); network: outdegree, reciprocity, transTrip; behavior:
# linear, quadratic, avAlt. Writes the data with missing values (dev/saom_ml_miss_*.csv, "." = missing) for the nwsaom run and prints the estimates of NSEED seeds.
suppressMessages(library(RSiena))
data(s501); data(s502); data(s50a)
set.seed(7)
n <- 50
w1 <- s501; w2 <- s502
off <- which(row(w1) != col(w1))
w1[sample(off, round(0.04 * length(off)))] <- NA
w2[sample(off, round(0.04 * length(off)))] <- NA
b <- s50a[, 1:2]; b[sample(n, 4), 1] <- NA; b[sample(n, 4), 2] <- NA
write.table(w1, "dev/saom_ml_miss_w1.csv", sep = ",", row.names = FALSE, col.names = paste0("v", 1:n), na = ".")
write.table(w2, "dev/saom_ml_miss_w2.csv", sep = ",", row.names = FALSE, col.names = paste0("v", 1:n), na = ".")
write.table(b, "dev/saom_ml_miss_beh.csv", sep = ",", row.names = FALSE, col.names = c("b1", "b2"), na = ".")
cat("missing ties:", sum(is.na(w1)), sum(is.na(w2)), " missing behavior:", sum(is.na(b[, 1])), sum(is.na(b[, 2])), "\n")
net <- sienaDependent(array(c(w1, w2), c(n, n, 2)), allowOnly = FALSE)
beh <- sienaDependent(b, type = "behavior", allowOnly = FALSE)
for (wb in c(FALSE, TRUE)) {
	d <- if (wb) sienaDataCreate(net, beh) else sienaDataCreate(net)
	ef <- includeEffects(getEffects(d), recip, transTrip)
	if (wb) ef <- includeEffects(ef, avAlt, name = "beh", interaction1 = "net")
	for (s in 1:as.integer(Sys.getenv("NSEED", "2"))) {
		al <- sienaAlgorithmCreate(projname = NULL, seed = 20 + s, maxlike = TRUE, n3 = 1000, nsub = 4, n2start = 100, cond = FALSE)
		r <- siena07(al, data = d, effects = ef, batch = TRUE, verbose = FALSE, silent = TRUE)
		cat("ML", if (wb) "network+behavior" else "network", "seed", s, "theta:", paste(round(r$theta, 3), collapse = " "), " se:", paste(round(r$se, 3), collapse = " "), " tmax", round(r$tmax, 3), "\n")
	}
	cat("effects:", paste(ef$effectName[ef$include], collapse = " | "), "\n")
}
