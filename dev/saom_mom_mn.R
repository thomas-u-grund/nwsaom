# RSiena 1.6.14 Method of Moments on the same two-network model as dev/saom_ml_mn.R (compare MoM, ML and Bayes of crprod).
suppressMessages(library(RSiena))
Bm <- lapply(1:3, function(w) as.matrix(read.csv(sprintf("dev/saom_mn_b%d.csv", w))))
net <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
adv <- sienaDependent(array(unlist(Bm), dim = c(50, 50, 3)))
d <- sienaDataCreate(net, adv)
ef <- getEffects(d)
ef <- includeEffects(ef, crprod, name = "net", interaction1 = "adv")
for (s in 1:2) {
	r <- siena07(sienaAlgorithmCreate(projname = NULL, seed = s, n3 = 1000, cond = FALSE), data = d, effects = ef, batch = TRUE, verbose = FALSE)
	cat("MoM seed", s, "theta:", paste(round(r$theta, 3), collapse = " "), " se:", paste(round(r$se, 3), collapse = " "), " tmax", round(r$tmax, 3), "\n")
}
cat("effects:", paste(ef$effectName[ef$include], collapse = " | "), "\n")
