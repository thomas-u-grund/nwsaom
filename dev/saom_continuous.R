# nwsaom: RSiena's continuous behavior dependent variable (sienaDependent(type = "continuous")), reference run with RSiena 1.6.14.
# Data: 30 actors, 3 waves (2 periods), a directed network and a continuous behavior z. Written to dev/saom_cont_{w1,w2,w3,z}.csv.
# Usage: Rscript dev/saom_continuous.R [datagen|fit]   (default: generate data when missing, then fit with 5 seeds)
suppressMessages(library(RSiena))
args <- commandArgs(TRUE)
setwd(if (file.exists("dev/saom_continuous.R")) "." else "..")
if (!file.exists("dev/saom_cont_w1.csv")) {
  set.seed(20261206)
  n <- 30
  z1 <- rnorm(n)
  x1 <- matrix(0, n, n)
  for (i in 1:n) for (j in 1:n) if (i != j) x1[i, j] <- rbinom(1, 1, plogis(-1.8 + 0.8 * (1 - abs(z1[i] - z1[j]))))
  step <- function(x, z, dz, nch) {
    for (s in 1:nch) { i <- sample(n, 1); j <- sample(setdiff(1:n, i), 1)
      p <- plogis(-0.5 + 0.8 * (1 - abs(z[i] - z[j])) + 1.0 * x[j, i] - 1.0 * x[i, j])
      if (runif(1) < p) x[i, j] <- 1 - x[i, j] }
    x }
  x2 <- step(x1, z1, 0, 120)
  av <- function(x, z) ifelse(rowSums(x) > 0, as.vector(x %*% z) / pmax(rowSums(x), 1), z)
  z2 <- 0.55 * z1 + 0.7 * av(x1, z1) + rnorm(n, 0, 0.35)
  x3 <- step(x2, z2, 0, 120)
  z3 <- 0.55 * z2 + 0.7 * av(x2, z2) + rnorm(n, 0, 0.35)
  write.csv(x1, "dev/saom_cont_w1.csv", row.names = FALSE)
  write.csv(x2, "dev/saom_cont_w2.csv", row.names = FALSE)
  write.csv(x3, "dev/saom_cont_w3.csv", row.names = FALSE)
  write.csv(data.frame(z1 = z1, z2 = z2, z3 = z3), "dev/saom_cont_z.csv", row.names = FALSE)
}
x1 <- as.matrix(read.csv("dev/saom_cont_w1.csv")); x2 <- as.matrix(read.csv("dev/saom_cont_w2.csv")); x3 <- as.matrix(read.csv("dev/saom_cont_w3.csv"))
zz <- read.csv("dev/saom_cont_z.csv")
n <- nrow(x1)
fr <- sienaDependent(array(c(x1, x2, x3), c(n, n, 3)), allowOnly = FALSE)
z <- sienaDependent(as.matrix(zz), type = "continuous")
d <- sienaDataCreate(fr, z)
eff <- getEffects(d)
eff <- includeEffects(eff, recip, name = "fr")
eff <- includeEffects(eff, simX, interaction1 = "z", name = "fr")
eff <- includeEffects(eff, avAlt, name = "z", interaction1 = "fr")
print(eff)
alg <- sienaAlgorithmCreate(projname = "cont", seed = 1, n3 = 1000, nsub = 4, cond = FALSE, useStdInits = FALSE)
res <- list()
for (sd in 1:5) {
  alg$randomSeed <- sd
  ans <- siena07(alg, data = d, effects = eff, batch = TRUE, silent = TRUE, returnDeps = FALSE)
  cat("seed", sd, "theta:", round(ans$theta, 4), "se:", round(ans$se, 4), "tmax", round(ans$tconv.max, 3), "\n")
  res[[sd]] <- c(ans$theta, ans$se)
}
cat("effects:", paste(ans$effects$effectName[ans$effects$include], collapse = " | "), "\n")
m <- do.call(rbind, res)
cat("mean theta:", round(colMeans(m)[1:length(ans$theta)], 4), "\n")
cat("mean se:", round(colMeans(m)[(length(ans$theta) + 1):ncol(m)], 4), "\n")
