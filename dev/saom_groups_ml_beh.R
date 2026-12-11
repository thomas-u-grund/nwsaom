# Reference for ml with groups() and a co-evolving behavior: RSiena siena07(maxlike = TRUE) on three groups cut out of the s50 data (actors 1-15, 16-35, 36-50),
# model outdegree + reciprocity + transTrip, behavior alc (linear, quadratic, avAlt, egoX, altX of the network effects; same data as dev/saom_rsiena_groups.R, feature coev).
# Usage: Rscript dev/saom_groups_ml_beh.R <outdir> [seeds] [n3]    writes <outdir>/rsiena_mlbeh.csv (seed, name, theta, se)
suppressMessages(library(RSiena))
args <- commandArgs(TRUE); out <- args[1]; nseed <- if (length(args) >= 2) as.integer(args[2]) else 5; n3 <- if (length(args) >= 3) as.integer(args[3]) else 1000
dir.create(out, showWarnings = FALSE, recursive = TRUE)
grp <- c(rep(1, 15), rep(2, 20), rep(3, 15))
waves <- lapply(list(s501, s502, s503), function(m) { m[outer(grp, grp, "!=")] <- 0; m })
mk <- function(g) {
  i <- which(grp == g)
  net <- sienaDependent(array(unlist(lapply(waves, function(m) m[i, i])), dim = c(length(i), length(i), 3)), allowOnly = FALSE)
  alc <- sienaDependent(as.matrix(s50a[i, 1:3]), type = "behavior", allowOnly = FALSE)
  sienaDataCreate(net, alc)
}
gd <- sienaGroupCreate(lapply(1:3, mk))
eff <- getEffects(gd)
eff <- includeEffects(eff, transTrip)
eff <- includeEffects(eff, egoX, altX, interaction1 = "alc")
eff <- includeEffects(eff, avAlt, name = "alc", interaction1 = "net")
res <- NULL
for (s in 1:nseed) {
  alg <- sienaAlgorithmCreate(projname = NULL, maxlike = TRUE, cond = FALSE, seed = s, nsub = 4, n3 = n3, useStdInits = FALSE, mult = 5)
  a <- siena07(alg, data = gd, effects = eff, batch = TRUE, silent = TRUE, returnDeps = FALSE)
  ef <- a$effects[a$effects$include, ]
  res <- rbind(res, data.frame(seed = s, name = ef$effectName, theta = a$theta, se = sqrt(diag(a$covtheta)), tmax = a$tconv.max))
}
write.csv(res, file.path(out, "rsiena_mlbeh.csv"), row.names = FALSE)
