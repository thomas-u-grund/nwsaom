# nwsaom: network effects of a continuous dependent variable (effects(netbeh:<name>) of nwsaom continuous), reference run with RSiena 1.6.14.
# Data: dev/saom_cont_{w1,w2,w3,z}.csv (see dev/saom_continuous.R); dev/saom_cont_zr.csv is z rounded to halves (ties for the same/hom effects).
# Part 1: the target statistic of every effect on its own beside density and reciprocity (summed over the two periods), for z and for z rounded;
#         the effects that make siena07 stop with a C++ exception are caught (homXOutAct2 aborts R and is left out).
# Part 2: two fits of five seeds (means of the coefficients and of the standard errors).
# Usage: Rscript dev/saom_continuous_net.R [targets|fits]
suppressMessages(library(RSiena))
args <- commandArgs(TRUE); what <- if (length(args)) args[1] else "targets"
setwd(if (file.exists("dev/saom_continuous_net.R")) "." else "..")
x1 <- as.matrix(read.csv("dev/saom_cont_w1.csv")); x2 <- as.matrix(read.csv("dev/saom_cont_w2.csv")); x3 <- as.matrix(read.csv("dev/saom_cont_w3.csv"))
n <- nrow(x1)
if (!file.exists("dev/saom_cont_zr.csv")) { zz <- read.csv("dev/saom_cont_z.csv"); write.csv(round(zz * 2) / 2, "dev/saom_cont_zr.csv", row.names = FALSE) }
mk <- function(zfile) {
  zz <- read.csv(zfile)
  fr <- sienaDependent(array(c(x1, x2, x3), c(n, n, 3)), allowOnly = FALSE)
  z <- sienaDependent(as.matrix(zz), type = "continuous")
  sienaDataCreate(fr, z)
}
if (what == "targets") {
  effs <- if (Sys.getenv("ONLY") != "") strsplit(Sys.getenv("ONLY"), ",")[[1]] else c("altSqX", "altLThresholdX", "altRThresholdX", "egoSqX", "egoLThresholdX", "egoRThresholdX", "degAbsDiffX", "degPosDiffX", "degNegDiffX",
    "diffX", "absDiffX", "diffSqX", "egoDiffX", "altHigherEgoX", "higher", "egoPlusAltSqX", "simRecipX", "simXTransTrip", "sameX", "unequalX", "sameXRecip",
    "sameXOutAct", "diffXOutAct", "crossXOutAct", "homXOutAct", "altXOutAct", "sameXReciAct", "diffXReciAct", "transTripX", "homXTransTrip", "jumpXTransTrip",
    "homXTransRecTrip", "sameXCycle4", "sameInXCycle4", "egoXaltX", "egoXaltXRecip",
    # siena07 stops with a C++ exception, or its statistic is not reproduced by nwsaom:
    "outXMore", "inPopX", "outPopX", "inActX", "outActX", "sameXInPop", "diffXInPop", "altDist2", "totDist2", "simDist2", "simEgoDist2", "sameEgoDist2",
    "altInDist2", "totInDist2", "simEgoInDist2", "sameEgoInDist2", "sameXTransTrip", "diffXTransTrip", "sameXTransRecTrip", "diffXTransRecTrip", "IndTies",
    "avGroupEgoX", "totGroupEgoX")
  for (zfile in c("dev/saom_cont_z.csv", "dev/saom_cont_zr.csv")) {
    d <- mk(zfile)
    for (sn in effs) {
      eff <- getEffects(d); eff <- includeEffects(eff, recip, name = "fr")
      eff <- do.call(includeEffects, list(eff, sn, name = "fr", interaction1 = "z", character = TRUE))
      alg <- sienaAlgorithmCreate(projname = NULL, seed = 1, n3 = 50, nsub = 0, cond = FALSE, useStdInits = FALSE)
      ans <- try(siena07(alg, data = d, effects = eff, batch = TRUE, silent = TRUE, returnDeps = FALSE), silent = TRUE)
      if (inherits(ans, "try-error")) cat(zfile, sn, "ERROR\n")
      else cat(zfile, sn, signif(ans$targets[5], 10), "\n")   # 1-2 rates, 3 density, 4 recip, 5 the effect
    }
  }
} else {
  d <- mk("dev/saom_cont_z.csv")
  for (set in list(c("egoSqX", "absDiffX"), c("egoXaltX", "altXOutAct"))) {
    eff <- getEffects(d); eff <- includeEffects(eff, recip, name = "fr")
    for (sn in set) eff <- do.call(includeEffects, list(eff, sn, name = "fr", interaction1 = "z", character = TRUE))
    eff <- includeEffects(eff, avAlt, name = "z", interaction1 = "fr")
    alg <- sienaAlgorithmCreate(projname = NULL, seed = 1, n3 = 1000, nsub = 4, cond = FALSE, useStdInits = FALSE)
    res <- list()
    for (sd in 1:5) { alg$randomSeed <- sd
      ans <- siena07(alg, data = d, effects = eff, batch = TRUE, silent = TRUE, returnDeps = FALSE)
      res[[sd]] <- c(ans$theta, ans$se) }
    m <- do.call(rbind, res); k <- length(ans$theta)
    cat("effects:", paste(ans$effects$shortName[ans$effects$include], collapse = ","), "\n")
    cat("mean theta:", round(colMeans(m)[1:k], 4), "\n"); cat("mean se:", round(colMeans(m)[(k + 1):(2 * k)], 4), "\n")
  }
}
