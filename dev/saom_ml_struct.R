# Maximum likelihood with structural zeros and ones (RSiena codes 10 and 11), RSiena 1.6.14 reference for nwsaom ml / nwsaom bayes.
# Usage: Rscript dev/saom_ml_struct.R <variant> <task> [nseed] [n3]
# variants: blocks (s50; cross-class dyads of the two classes 1-25 / 26-50 coded 10 in all waves, 24 within-class dyads that are ties in all waves coded 11),
#           frozen (s50; actors 1-4 have every out-dyad coded 10 in all waves, actors 5-8 all but three; the other actors free),
#           changing (as blocks, plus a dyad coded 10 at wave 1 only and one coded 10 at wave 2 only, both observed 0 at the other waves: sets that change)
# tasks: data (write dev/saom_ml_struct_<variant>_w1.csv .. w3.csv, the coded waves)
#        est (ML with `nseed` seeds, prints theta, se, rates; n3 phase-3 iterations)
suppressMessages(library(RSiena))
args <- commandArgs(TRUE)
variant <- args[1]; task <- args[2]
nseed <- if (length(args) >= 3) as.integer(args[3]) else 3
n3 <- if (length(args) >= 4) as.integer(args[4]) else 1000
n <- 50
w <- lapply(list(s501, s502, s503), function(m) { m[is.na(m)] <- 0; diag(m) <- 0; m })
set.seed(20261213)
cls <- c(rep(1, 25), rep(2, 25))
if (variant %in% c('blocks', 'changing')) {
  # 24 within-class dyads that are a tie in all waves (made so where necessary), coded 11 in all waves
  cand <- which(outer(cls, cls, "==") & row(diag(n)) != col(diag(n)), arr.ind = TRUE)
  allone <- cand[w[[1]][cand] == 1 & w[[2]][cand] == 1 & w[[3]][cand] == 1, , drop = FALSE]
  pick <- allone[seq_len(min(nrow(allone), 12)), , drop = FALSE]
  rest <- cand[sample(nrow(cand), 12), , drop = FALSE]
  ones <- rbind(pick, rest)
  for (k in 1:3) { m <- w[[k]]; m[outer(cls, cls, "!=")] <- 10; m[ones] <- 11; diag(m) <- 0; w[[k]] <- m }
  if (variant == 'changing') {
    # (1,2) and (3,4) are within class 1: structural zero at one wave only, observed 0 at the others
    w[[1]][1, 2] <- 10; w[[2]][1, 2] <- 0; w[[3]][1, 2] <- 0
    w[[2]][3, 4] <- 10; w[[1]][3, 4] <- 0; w[[3]][3, 4] <- 0
    # a dyad that is structural one at wave 1 and 2 (observed ties) and free (a tie) at wave 3
    w[[1]][5, 6] <- 11; w[[2]][5, 6] <- 11; w[[3]][5, 6] <- 1
  }
}
if (variant == 'frozen') {
  for (k in 1:3) {
    m <- w[[k]]
    for (a in 1:4) for (b in 1:n) if (a != b) m[a, b] <- 10
    for (a in 5:8) { free <- c(a + 10, a + 11, a + 12); for (b in setdiff(1:n, c(a, free))) m[a, b] <- 10 }
    w[[k]] <- m
  }
}
if (task == 'data') {
  for (k in 1:3) write.table(w[[k]], sprintf("dev/saom_ml_struct_%s_w%d.csv", variant, k), row.names = FALSE, col.names = FALSE, sep = ",")
  quit()
}
net <- sienaDependent(array(unlist(w), c(n, n, 3)))
d <- sienaDataCreate(net)
ef <- includeEffects(getEffects(d), recip, transTrip)
for (s in 1:nseed) {
  al <- sienaAlgorithmCreate(projname = NULL, seed = 100 + s, maxlike = TRUE, cond = FALSE, n3 = n3)
  r <- siena07(al, data = d, effects = ef, batch = TRUE, verbose = FALSE, silent = TRUE)
  cat("ML seed", s, "theta:", paste(round(r$theta, 3), collapse = " "), " se:", paste(round(r$se, 3), collapse = " "), " tmax", round(r$tmax, 3), "\n")
}
cat("effects:", paste(ef$effectName[ef$include], collapse = " | "), "\n")
