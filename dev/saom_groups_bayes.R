# Reference for ml and bayes with groups(): five groups of ten actors cut out of RSiena's s50 (waves 1-3), model outdegree + reciprocity + transitive triplets.
# Part 1: RSiena siena07(maxlike = TRUE) on the group object (joint maximum likelihood).
# Part 2: multiSiena's multi_siena (the sienaBayes of Snijders, Koskinen and Ripley): fixed effects, hierarchical rates (RANDOM = none)
#         or randomly varying outdegree and reciprocity (RANDOM = 1).
# Usage: Rscript dev/saom_groups_bayes.R <outdir> <part: ml | bayes0 | bayes1> [seed]   (multiSiena library in env MSLIB)
args <- commandArgs(TRUE); out <- args[1]; part <- args[2]; seed <- if (length(args) >= 3) as.integer(args[3]) else 1
dir.create(out, showWarnings = FALSE, recursive = TRUE)
suppressMessages(library(RSiena))
ml <- Sys.getenv("MSLIB"); if (nzchar(ml)) .libPaths(c(ml, .libPaths()))
grp <- rep(1:5, each = 10)
waves <- lapply(list(s501, s502, s503), function(m) { m[outer(grp, grp, "!=")] <- 0; m })
for (w in 1:3) write.table(waves[[w]], file.path(out, paste0("w", w, ".csv")), row.names = FALSE, col.names = FALSE, sep = ",")
write.csv(data.frame(group = grp), file.path(out, "actors.csv"), row.names = FALSE)
mk <- function(g) { i <- which(grp == g); arr <- array(unlist(lapply(waves, function(m) m[i, i])), dim = c(10, 10, 3)); sienaDataCreate(sienaDependent(arr, allowOnly = FALSE)) }
gd <- sienaGroupCreate(lapply(1:5, mk))
if (part == "ml") {
  eff <- getEffects(gd); eff <- includeEffects(eff, recip, transTrip)
  alg <- sienaAlgorithmCreate(projname = NULL, maxlike = TRUE, cond = FALSE, seed = seed, nsub = 4, n3 = 1000, useStdInits = FALSE, mult = 5)
  ans <- siena07(alg, data = gd, effects = eff, batch = TRUE, silent = TRUE, returnDeps = FALSE)
  print(ans)
  res <- data.frame(name = ans$effects$effectName[ans$effects$include], theta = ans$theta, se = ans$se)
  write.csv(res, file.path(out, paste0("ml_seed", seed, ".csv")), row.names = FALSE)
} else {
  suppressMessages(library(multiSiena))
  eff <- make_specification(gd)
  rnd <- (part == "bayes1")
  eff <- set_effect(eff, density, random = rnd)
  eff <- set_effect(eff, recip, random = rnd)
  eff <- set_effect(eff, transTrip)
  alg_ml <- set_algorithm_saom(prML = 2, seed = seed)
  alg_mcmc <- set_algorithm_mcmc(nprewarm = 20, nwarm = 50, nmain = as.integer(Sys.getenv("NMAIN", "400")), nrunMHBatches = 20, initgainGroupwise = 0)
  z <- multi_siena(gd, eff, control_algo = alg_ml, control_mcmc = alg_mcmc, silentstart = TRUE)
  print(z)
  th <- z$ThinParameters[(z$nwarm + 1):(z$nwarm + z$nmain), , , drop = FALSE]
  saveRDS(z, file.path(out, paste0(part, "_seed", seed, ".rds")))
  cat("posterior mean of the group parameters (mean over groups):\n"); print(round(apply(th, 3, mean), 4))
  if (rnd) { cat("posterior means of mu:\n"); print(round(colMeans(z$ThinPosteriorMu[(z$nwarm+1):(z$nwarm+z$nmain), , drop = FALSE]), 4)) }
  cat("posterior means of eta:\n"); print(round(colMeans(z$ThinPosteriorEta[(z$nwarm+1):(z$nwarm+z$nmain), , drop = FALSE]), 4))
}
