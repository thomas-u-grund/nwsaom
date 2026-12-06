# RSiena 1.6.14 maximum likelihood (siena07 maxlike = TRUE) on the allowOnly data of dev/saom_allowonly.R (30 actors, one period, creations only; behavior increases only).
# WITHBEH=1 adds the behavior with avAlt. Prints estimates of NSEED seeds (RSiena applies allowOnly by default; the density is only weakly identified).
suppressMessages(library(RSiena))
a1 <- as.matrix(read.csv("dev/saom_allowonly_w1.csv")); a2 <- as.matrix(read.csv("dev/saom_allowonly_w2.csv")); bb <- read.csv("dev/saom_allowonly_beh.csv")
n <- 30; wb <- Sys.getenv("WITHBEH", "0") == "1"
net <- sienaDependent(array(c(a1, a2), c(n, n, 2)))
if (wb) { beh <- sienaDependent(cbind(bb$b1, bb$b2), type = "behavior"); d <- sienaDataCreate(net, beh) } else d <- sienaDataCreate(net)
ef <- includeEffects(getEffects(d), recip, transTrip)
if (wb) ef <- includeEffects(ef, avAlt, name = "beh", interaction1 = "net")
for (s in 1:as.integer(Sys.getenv("NSEED", "3"))) {
	al <- sienaAlgorithmCreate(projname = NULL, seed = 10 + s, maxlike = TRUE, n3 = 2000, nsub = 3, n2start = 100, cond = FALSE)
	r <- siena07(al, data = d, effects = ef, batch = TRUE, verbose = FALSE, silent = TRUE)
	cat("ML seed", s, "theta:", paste(round(r$theta, 3), collapse = " "), " se:", paste(round(r$se, 3), collapse = " "), " tmax", round(r$tmax, 3), "\n")
}
cat("effects:", paste(ef$effectName[ef$include], collapse = " | "), "\n")
