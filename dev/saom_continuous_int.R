# nwsaom: the interaction of two effects of the continuous behavior (zeffects(avalt indeg avalt#indeg), RSiena's contUnspInt), reference run with RSiena 1.6.14.
# Data: dev/saom_cont_{w1,w2,w3,z}.csv (see dev/saom_continuous.R). Prints the targets (avAlt 28.7438, indeg 205.7742, interaction 167.4802) and the mean of five seeds.
suppressMessages(library(RSiena))
setwd(if (file.exists("dev/saom_continuous_int.R")) "." else "..")
X <- lapply(1:3, function(k) as.matrix(read.csv(sprintf("dev/saom_cont_w%d.csv", k)))); n <- 30
zz <- read.csv("dev/saom_cont_z.csv")
fr <- sienaDependent(array(unlist(X), c(n, n, 3)), allowOnly = FALSE)
z <- sienaDependent(as.matrix(zz), type = "continuous")
d <- sienaDataCreate(fr, z)
eff <- getEffects(d)
eff <- includeEffects(eff, recip, name = "fr")
eff <- includeEffects(eff, avAlt, indeg, name = "z", interaction1 = "fr")
eff <- includeInteraction(eff, avAlt, indeg, name = "z", interaction1 = c("fr", "fr"))
res <- list()
for (sd in 1:5) {
  alg <- sienaAlgorithmCreate(projname = NULL, seed = sd, n3 = 1000, nsub = 4, cond = FALSE, useStdInits = FALSE)
  ans <- siena07(alg, data = d, effects = eff, batch = TRUE, silent = TRUE, returnDeps = FALSE)
  res[[sd]] <- c(ans$theta, ans$se)
}
cat("targets:", round(ans$targets, 4), "\n")
m <- do.call(rbind, res); k <- length(ans$theta)
cat("effects:", paste(ans$effects$shortName[ans$effects$include], collapse = ","), "\n")
cat("mean theta:", round(colMeans(m)[1:k], 4), "\nmean se:", round(colMeans(m)[(k + 1):(2 * k)], 4), "\n")
