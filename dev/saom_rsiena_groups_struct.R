# Reference for groups() together with structural zeros and ones (RSiena codes 10 and 11), RSiena 1.6.14.
# Two groups cut out of the s50 data (actors 1-25 and 26-50), codes inside the groups only, different sets per wave and group.
# Usage: Rscript dev/saom_rsiena_groups_struct.R <outdir> <task> [seeds] [cond 0/1] [n3]
# tasks: data     write the stacked coded waves (w1.csv .. w3.csv, 50 x 50, block-diagonal) and the group variable (grp.csv)
#        targets  siena07 nsub = 0: the targets (summed over the periods of both groups) of the standard effect list and the observed distances of the 4 periods
#        sim      fixed parameters, convergence t-ratios (mean/sd of the simulated deviations) over `seeds` seeds
#        est      estimation with `seeds` seeds: effects, rates
suppressMessages(library(RSiena))
args <- commandArgs(TRUE)
out <- args[1]; task <- args[2]
nseed <- if (length(args) >= 3) as.integer(args[3]) else 3
cnd <- if (length(args) >= 4) as.logical(as.integer(args[4])) else FALSE
n3 <- if (length(args) >= 5) as.integer(args[5]) else 1000
dir.create(out, showWarnings = FALSE, recursive = TRUE)
n <- 50; grp <- c(rep(1, 25), rep(2, 25))
base <- lapply(list(s501, s502, s503), function(m) { m[is.na(m)] <- 0; m })
set.seed(20261212)
w <- base
for (k in 1:3) { m <- w[[k]]; m[outer(grp, grp, "!=")] <- 0; w[[k]] <- m }
# random structural dyads inside the groups, independent per wave (probability .04), value 10 or 11
for (k in 1:3) {
  m <- w[[k]]
  d <- which(row(diag(n)) != col(diag(n)) & outer(grp, grp, "=="), arr.ind = TRUE)
  pick <- sample(nrow(d), round(0.04 * nrow(d)))
  m[d[pick, ]] <- sample(c(10, 11), length(pick), replace = TRUE)
  w[[k]] <- m
}
# designed cases: a dyad structural at one wave only, one that changes from 10 to 11, and frozen egos (actor 3 in group 1 at wave 2, actor 40 in group 2 at waves 1-3)
w[[1]][1, 2] <- 10; w[[2]][3, 4] <- 10; w[[1]][5, 6] <- 10; w[[2]][5, 6] <- 11; w[[3]][7, 8] <- 10
w[[2]][27, 28] <- 10; w[[3]][27, 28] <- 11; w[[1]][30, 31] <- 11; w[[2]][30, 31] <- 11
for (b in 1:25) if (b != 3) w[[2]][3, b] <- 10
for (k in 1:3) for (b in 26:50) if (b != 40) w[[k]][40, b] <- 10 + (w[[k]][40, b] == 1)
if (Sys.getenv('NOSTRUCT') == '1') for (k in 1:3) { m <- w[[k]]; m[m == 10] <- 0; m[m == 11] <- 1; w[[k]] <- m }   # the same data without the codes (check of the harness)
for (k in 1:3) { diag(w[[k]]) <- 0; write.table(w[[k]], file.path(out, sprintf("w%d.csv", k)), row.names = FALSE, col.names = FALSE, sep = ",") }
write.table(grp, file.path(out, "grp.csv"), row.names = FALSE, col.names = FALSE)
if (task == 'data') quit()
mk <- function(g) {
  i <- which(grp == g)
  arr <- array(unlist(lapply(1:3, function(k) w[[k]][i, i])), dim = c(length(i), length(i), 3))
  sienaDataCreate(sienaDependent(arr, allowOnly = FALSE))
}
gd <- sienaGroupCreate(list(mk(1), mk(2)))
eff <- getEffects(gd)
eff <- includeEffects(eff, recip, transTrip, cycle3, inPopSqrt, outAct)
if (task == 'targets') {
  ans <- siena07(sienaAlgorithmCreate(projname = NULL, seed = 1, n3 = 10, nsub = 0, cond = FALSE), data = gd, effects = eff, batch = TRUE, silent = TRUE)
  ef <- ans$effects[ans$effects$include, ]
  for (k in seq_along(ans$targets)) cat("TARGET", gsub(" ", "_", ef$effectName[k]), round(ans$targets[k], 6), "\n")
  for (g in 1:2) cat("DISTANCE group", g, attr(gd[[g]]$depvars[[1]], 'distance'), "\n")
  for (g in 1:2) { print(attr(gd[[g]]$depvars[[1]], 'distance')) }
}
if (task == 'sim') {
  th <- c(density = -1.7, recip = 0.6, inPopSqrt = 0.25, outAct = -0.067, transTrip = 0.4, cycle3 = 0.02)
  for (s in names(th)) eff$initialValue[eff$shortName == s] <- th[s]
  eff$initialValue[eff$shortName == 'Rate'] <- 4
  eff$fix[eff$include] <- TRUE
  res <- NULL
  for (s in 1:nseed) {
    ans <- siena07(sienaAlgorithmCreate(projname = NULL, seed = 100 + s, n3 = n3, nsub = 0, cond = cnd, simOnly = TRUE), data = gd, effects = eff, batch = TRUE, silent = TRUE)
    res <- rbind(res, colMeans(ans$sf) / apply(ans$sf, 2, sd))
  }
  cat("SIMCOLS", gsub(" ", "_", eff$effectName[eff$include]), "\n")
  print(round(res, 3)); cat("MEAN", round(colMeans(res), 3), "\n"); cat("SE", round(apply(res, 2, sd) / sqrt(nrow(res)), 3), "\n")
}
if (task == 'est') {
  res <- NULL
  for (s in 1:nseed) {
    ans <- siena07(sienaAlgorithmCreate(projname = NULL, seed = 200 + s, n3 = 2000, nsub = 4, cond = cnd), data = gd, effects = eff, batch = TRUE, silent = TRUE)
    ans <- siena07(sienaAlgorithmCreate(projname = NULL, seed = 300 + s, n3 = 2000, nsub = 1, cond = cnd), data = gd, effects = eff, prevAns = ans, batch = TRUE, silent = TRUE)
    res <- rbind(res, c(ans$theta, ans$tconv.max))
  }
  ef <- eff[eff$include & !(cnd & eff$type == 'rate'), ]
  colnames(res) <- c(ef$shortName, "tconv.max")
  write.csv(res, file.path(out, paste0("rsiena_groups_struct_cond", as.integer(cnd), ".csv")), row.names = FALSE)
  cat("ESTCOLS", gsub(" ", "_", ef$effectName), "tconv.max\n")
  print(round(res, 3)); cat("MEAN", round(colMeans(res), 3), "\n"); cat("SE", round(apply(res, 2, sd) / sqrt(nrow(res)), 3), "\n")
}
