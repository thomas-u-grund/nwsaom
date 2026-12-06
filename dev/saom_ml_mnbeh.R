# RSiena 1.6.14 maximum likelihood (siena07 maxlike = TRUE) for two dependent networks and a behavior: the first 30 actors of s50 (friendship 'net',
# alcohol 'beh') and the second network of dev/saom_mn_b*.csv ('adv'); net: outdegree, reciprocity; adv: outdegree, reciprocity; behavior: linear, quadratic,
# avAlt of net. Writes dev/saom_ml_mnbeh_{net1,net2,beh}_w<k>.csv once (the data nwsaom reads). Rscript dev/saom_ml_mnbeh.R  (NSEED seeds, default 2)
suppressMessages(library(RSiena))
idx <- 1:30
Bm <- lapply(1:3, function(w) as.matrix(read.csv(sprintf("dev/saom_mn_b%d.csv", w)))[idx, idx])
A <- lapply(list(s501, s502, s503), function(m) m[idx, idx])
Z <- s50a[idx, 1:3]
if (!file.exists("dev/saom_ml_mnbeh_net1_w1.csv")) {
	for (w in 1:3) {
		write.csv(A[[w]], sprintf("dev/saom_ml_mnbeh_net1_w%d.csv", w), row.names = FALSE)
		write.csv(Bm[[w]], sprintf("dev/saom_ml_mnbeh_net2_w%d.csv", w), row.names = FALSE)
	}
	write.csv(data.frame(a1 = Z[, 1], a2 = Z[, 2], a3 = Z[, 3]), "dev/saom_ml_mnbeh_beh.csv", row.names = FALSE)
}
net <- sienaDependent(array(unlist(A), dim = c(30, 30, 3)))
adv <- sienaDependent(array(unlist(Bm), dim = c(30, 30, 3)))
beh <- sienaDependent(Z, type = "behavior")
d <- sienaDataCreate(net, adv, beh)
ef <- getEffects(d)
ef <- includeEffects(ef, recip, name = "net"); ef <- includeEffects(ef, recip, name = "adv")
ef <- includeEffects(ef, avAlt, name = "beh", interaction1 = "net")
nseed <- as.integer(Sys.getenv("NSEED", "2"))
for (s in 1:nseed) {
	al <- sienaAlgorithmCreate(projname = NULL, seed = 100 + s, maxlike = TRUE, n3 = 1500, nsub = 3, n2start = 100, cond = FALSE)
	r <- siena07(al, data = d, effects = ef, batch = TRUE, verbose = FALSE, silent = TRUE)
	cat("ML seed", s, "theta:", paste(round(r$theta, 3), collapse = " "), " se:", paste(round(r$se, 3), collapse = " "), " tmax", round(r$tmax, 3), "\n")
}
cat("effects:", paste(ef$effectName[ef$include], collapse = " | "), "\n")
