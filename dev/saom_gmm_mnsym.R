# RSiena 1.6.14: GMoM statistics of a second network (from_gmm, to_gmm, crprod_gmm) when the dependent network is NON-DIRECTED or TWO-MODE.
# Part 1 (sym): the non-directed s50 (symmetrised by max(x_ij, x_ji), first 30 actors, dev/saom_gmm_sym_w1..3.csv, forcing model) with (a) the directed second network
#   dev/saom_mn_b1..3.csv, (b) the same second network symmetrised (dev/saom_gmm_mnsym_b1..3.csv).
# Part 2 (two-mode): a bipartite network 30 x 15 on the actors A and events B (dev/saom_gmm_tm_t1..3.csv) with a directed network on A (dev/saom_gmm_tm_o1..3.csv);
#   to_gmm of the two-mode network on the one-mode network. (RSiena offers from_gmm of the one-mode network on the two-mode one as well; both statistics are 253.)
# (the network model of part 1 is the density only: nwsaom's multinet effect transtrip of a non-directed network is not RSiena's transTriads)
# Rscript dev/saom_gmm_mnsym.R [sym|tm]   (from the repository root; prints the targets and the estimates of 5 seeds)
library(RSiena)
what <- commandArgs(TRUE); what <- if (length(what)) what[1] else "sym"
n <- 30
rd <- function(f) as.matrix(read.csv(f))
if (what == "sym") {
  A <- lapply(1:3, function(k) rd(sprintf("dev/saom_gmm_sym_w%d.csv", k)))
  B <- lapply(1:3, function(k) rd(sprintf("dev/saom_mn_b%d.csv", k))[1:n, 1:n])
  Bs <- lapply(B, function(m) { m <- pmax(m, t(m)); diag(m) <- 0; m })
  for (k in 1:3) write.csv(Bs[[k]], sprintf("dev/saom_gmm_mnsym_b%d.csv", k), row.names = FALSE)
  net <- sienaDependent(array(unlist(A), c(n, n, 3)), allowOnly = FALSE)
  cases <- list(
    list(label = "sym net, directed second net", adv = sienaDependent(array(unlist(B), c(n, n, 3))), mt = c(net = 2, adv = 1), advrecip = TRUE),
    list(label = "sym net, symmetric second net", adv = sienaDependent(array(unlist(Bs), c(n, n, 3)), allowOnly = FALSE), mt = c(net = 2, adv = 2), advrecip = FALSE))
  for (cs in cases) {
    dat <- sienaDataCreate(net, adv = cs$adv)
    for (st in list(c("crprod_gmm"), c("from_gmm"), c("to_gmm"))) {
      cat("==", cs$label, ":", st, "\n")
      res <- lapply(1:5, function(sd) {
        eff <- getEffects(dat)
        if (cs$advrecip) eff <- includeEffects(eff, recip, name = "adv", verbose = FALSE)
        eff <- includeGMoMStatistics(eff, include = TRUE, depvar = "net", covar1 = "adv", verbose = FALSE, character = TRUE, st)
        alg <- sienaAlgorithmCreate(projname = NULL, gmm = TRUE, cond = FALSE, n3 = 1000, seed = 100 + sd, nsub = 4, useStdInits = FALSE, modelType = cs$mt)
        ans <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
        list(theta = ans$theta[!ans$gmmEffects], se = sqrt(diag(ans$covtheta)), tmax = ans$tconv.max, targets = ans$targets)
      })
      cat("targets (regular targets then gmm, summed over periods):", round(res[[1]]$targets, 4), "\n")
      th <- t(sapply(res, function(r) r$theta)); se <- t(sapply(res, function(r) r$se))
      cat("theta, mean over 5 seeds:\n"); print(round(colMeans(th), 3)); cat("se, mean:\n"); print(round(colMeans(se), 3))
      cat("max tconv:", round(sapply(res, function(r) r$tmax), 3), "\n")
    }
  }
} else {
  T <- lapply(1:3, function(k) rd(sprintf("dev/saom_gmm_tm_t%d.csv", k))); O <- lapply(1:3, function(k) rd(sprintf("dev/saom_gmm_tm_o%d.csv", k)))
  ns <- sienaNodeSet(n, "A"); ms <- sienaNodeSet(15, "B")
  one <- sienaDependent(array(unlist(O), c(n, n, 3)), nodeSet = "A", allowOnly = FALSE)
  two <- sienaDependent(array(unlist(T), c(n, 15, 3)), "bipartite", nodeSet = c("A", "B"), allowOnly = FALSE)
  dat <- sienaDataCreate(one, two, nodeSets = list(ns, ms))
  cat("== two-mode net on a one-mode net: to_gmm\n")
  res <- lapply(1:5, function(sd) {
    eff <- getEffects(dat)
    eff <- includeEffects(eff, recip, name = "one", verbose = FALSE)
    eff <- includeGMoMStatistics(eff, include = TRUE, depvar = "two", covar1 = "one", verbose = FALSE, character = TRUE, "to_gmm")
    alg <- sienaAlgorithmCreate(projname = NULL, gmm = TRUE, cond = FALSE, n3 = 1000, seed = 100 + sd, nsub = 4, useStdInits = FALSE)
    ans <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
    list(theta = ans$theta[!ans$gmmEffects], se = sqrt(diag(ans$covtheta)), tmax = ans$tconv.max, targets = ans$targets)
  })
  cat("targets (regular targets then gmm, summed over periods):", round(res[[1]]$targets, 4), "\n")
  th <- t(sapply(res, function(r) r$theta)); se <- t(sapply(res, function(r) r$se))
  cat("theta, mean over 5 seeds:\n"); print(round(colMeans(th), 3)); cat("se, mean:\n"); print(round(colMeans(se), 3))
  cat("max tconv:", round(sapply(res, function(r) r$tmax), 3), "\n")
}
