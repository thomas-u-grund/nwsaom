# Unconditional estimation with structural codes when whole rows are structural (actors that cannot act in a period), changing codes
# and missing ties: the reference for cscripts/test_nwsaom_structural_uncond.do (the bug fixed 2026-12-08: the rate score's compensator
# counted every active actor instead of those that can act, so the rate derivative was biased and the rates did not converge).
# Data: s50 (three waves); classrooms 1-25 / 26-50 at wave 1, 20-25 move to class 2 and 26-28 to class 1 at wave 2, 20-22 move back at
# wave 3 (cross-class dyads 10); actors 41-50 are not in the grade at wave 1 and actors 1-6 not at wave 3 (their rows and columns 10);
# the out-ties of actors 12 and 33 are missing at wave 2 (-9 in the csv, NA in RSiena).
# Usage: Rscript dev/saom_struct_uncond.R <outdir> data|est   (env SEEDS = "1 2 3", N3 = 1000)
#   data: writes <outdir>/saom_struct_uncond_w1.csv .. _w3.csv;  est: lines "RSU seed <s> : targets ... est rate1 rate2 theta ... se ..."
suppressMessages(library(RSiena))
args <- commandArgs(TRUE); out <- args[1]; task <- args[2]
n <- 50
w <- lapply(list(s501, s502, s503), function(m) { m[is.na(m)] <- 0; m })
cls <- list(c(rep(1, 25), rep(2, 25)), NULL, NULL)
cls[[2]] <- cls[[1]]; cls[[2]][20:25] <- 2; cls[[2]][26:28] <- 1
cls[[3]] <- cls[[2]]; cls[[3]][20:22] <- 1
absent <- list(41:50, integer(0), 1:6)
for (k in 1:3) {
  m <- w[[k]]
  m[outer(cls[[k]], cls[[k]], "!=")] <- 10
  m[absent[[k]], ] <- 10; m[, absent[[k]]] <- 10
  diag(m) <- 0
  w[[k]] <- m
}
w[[2]][c(12, 33), ] <- NA; diag(w[[2]]) <- 0
if (task == "data") {
  for (k in 1:3) { m <- w[[k]]; m[is.na(m)] <- -9; write.csv(m, file.path(out, sprintf("saom_struct_uncond_w%d.csv", k)), row.names = FALSE) }
  quit()
}
seeds <- as.numeric(strsplit(Sys.getenv("SEEDS", "1 2 3"), " ")[[1]])
n3 <- as.numeric(Sys.getenv("N3", "1000"))
d <- sienaDataCreate(net = sienaDependent(array(unlist(w), dim = c(n, n, 3)), allowOnly = FALSE))
e <- includeEffects(getEffects(d), recip, transTrip)
for (sd in seeds) {
  ans <- siena07(sienaAlgorithmCreate(projname = NULL, seed = sd, n3 = n3, cond = FALSE), data = d, effects = e, batch = TRUE, silent = TRUE)
  cat(sprintf("RSU seed %d : targets %s est %s se %s tconvmax %.3f\n", sd, paste(round(ans$targets, 4), collapse = " "),
    paste(round(c(ans$rate, ans$theta), 4), collapse = " "), paste(round(c(ans$vrate, sqrt(diag(ans$covtheta))), 4), collapse = " "), ans$tconv.max))
}
