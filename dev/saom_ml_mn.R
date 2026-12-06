# RSiena 1.6.14 maximum likelihood (siena07 maxlike = TRUE) for two dependent networks: s50 friendship (net) + the second network of
# dev/saom_mn_b*.csv (adv), outdegree + reciprocity for both and the cross-network effect crprod of adv on net.
# Rscript dev/saom_ml_mn.R   (run from the package directory). Prints the estimates and standard errors of NSEED runs.
suppressMessages(library(RSiena))
nseed <- as.integer(Sys.getenv("NSEED", "3"))
Bm <- lapply(1:3, function(w) as.matrix(read.csv(sprintf("dev/saom_mn_b%d.csv", w))))
net <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
adv <- sienaDependent(array(unlist(Bm), dim = c(50, 50, 3)))
d <- sienaDataCreate(net, adv)
ef <- getEffects(d)
ef <- includeEffects(ef, crprod, name = "net", interaction1 = "adv")
print(ef)
res <- list(); ses <- list()
for (s in 1:nseed) {
	al <- sienaAlgorithmCreate(projname = NULL, seed = 100 + s, maxlike = TRUE, n3 = 1500, nsub = 4, n2start = 100, cond = FALSE)
	r <- siena07(al, data = d, effects = ef, batch = TRUE, verbose = FALSE)
	cat("seed", s, "theta:", paste(round(r$theta, 3), collapse = " "), " se:", paste(round(r$se, 3), collapse = " "), " tmax", round(r$tmax, 3), "\n")
	res[[s]] <- r$theta; ses[[s]] <- r$se
}
cat("effects:", paste(ef$effectName[ef$include], collapse = " | "), "\n")
cat("MEAN theta:", paste(round(rowMeans(do.call(cbind, res)), 3), collapse = " "), "\n")
cat("MEAN se:", paste(round(rowMeans(do.call(cbind, ses)), 3), collapse = " "), "\n")
