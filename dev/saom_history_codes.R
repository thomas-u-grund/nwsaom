# Relational history with structural codes 10/11 (docs/HISTORY_EFFECTS.md, "History with structural codes"): nwsaom's
# `history historystatic` against RSiena's X(creation) of the period-start memory matrix, on s50 (three waves) with two "classrooms"
# that change across the waves (cross-class dyads coded 10) and a few structural ones (11).
# The memory is computed here independently of nwsaom: a dyad coded 10 counts as not tied, 11 as tied; for period m (start wave m)
# M_m[i,j] = 0 if i->j is tied at wave m; exp(-lambda * ((m - L) - 0.5)) if it is not and L < m is the last wave with the tie; else 0.
# Usage: Rscript dev/saom_history_codes.R <outdir> data|est   (env LAMBDAS = "0 1", SEEDS = "1 2 3", COND = "TRUE", N3 = 1000)
#   data: writes <outdir>/saom_history_codes_w1.csv .. _w3.csv (the coded waves, read by dev/saom_history_codes.do and the cscript)
#   est : RHISTC lines "lambda <l> cond <c> seed <s> : targets ... est ... se ..." (estimates: rate1 rate2 density recip history)
suppressMessages(library(RSiena))
args <- commandArgs(TRUE)
out <- args[1]; task <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
n <- 50
base <- lapply(list(s501, s502, s503), function(m) { m[is.na(m)] <- 0; m })
# classrooms: 1..25 and 26..50 at wave 1; 20..25 move to class 2 and 26..28 to class 1 at wave 2; 20..22 move back and 45..50 move
# to class 1 at wave 3
cls <- list(c(rep(1, 25), rep(2, 25)), NULL, NULL)
cls[[2]] <- cls[[1]]; cls[[2]][20:25] <- 2; cls[[2]][26:28] <- 1
cls[[3]] <- cls[[2]]; cls[[3]][20:22] <- 1; cls[[3]][45:50] <- 1
w <- base
for (k in 1:3) {
  m <- w[[k]]
  m[outer(cls[[k]], cls[[k]], "!=")] <- 10
  # structural ones: the first six within-class ties of egos 1..10 (wave 2) / 11..18 (wave 3) / 30..40 (wave 1)
  eg <- list(30:40, 1:10, 11:18)[[k]]
  t <- which(m == 1, arr.ind = TRUE)
  t <- t[t[, 1] %in% eg, , drop = FALSE]
  t <- t[order(t[, 1], t[, 2]), , drop = FALSE][1:6, ]
  m[t] <- 11
  w[[k]] <- m
}
if (task == "data") {
  for (k in 1:3) write.csv(w[[k]], file.path(out, sprintf("saom_history_codes_w%d.csv", k)), row.names = FALSE)
  cat("codes per wave (10 / 11):", sapply(w, function(m) sum(m == 10)), "/", sapply(w, function(m) sum(m == 11)), "\n")
  quit()
}
memory <- function(lambda) {
  W <- length(w)
  Lw <- matrix(0, n, n)
  res <- array(0, dim = c(n, n, W - 1))
  for (m in 1:(W - 1)) {
    x <- (w[[m]] == 1) | (w[[m]] == 11)
    M <- ifelse(x, 0, ifelse(Lw > 0, exp(-lambda * ((m - Lw) - 0.5)), 0))
    diag(M) <- 0
    res[, , m] <- M
    Lw[x] <- m
  }
  res
}
lambdas <- as.numeric(strsplit(Sys.getenv("LAMBDAS", "0 1"), " ")[[1]])
seeds <- as.numeric(strsplit(Sys.getenv("SEEDS", "1 2 3"), " ")[[1]])
cond <- as.logical(Sys.getenv("COND", "TRUE"))
n3 <- as.numeric(Sys.getenv("N3", "1000"))
net <- sienaDependent(array(unlist(w), dim = c(n, n, 3)))
for (lam in lambdas) {
  hist <- varDyadCovar(memory(lam), centered = FALSE)
  d <- sienaDataCreate(net, hist)
  e <- includeEffects(getEffects(d), recip)
  e <- includeEffects(e, X, interaction1 = "hist", type = "creation")
  for (sd in seeds) {
    ans <- siena07(sienaAlgorithmCreate(projname = NULL, seed = sd, n3 = n3, cond = cond), data = d, effects = e, batch = TRUE, silent = TRUE)
    cat(sprintf("RHISTC lambda %g cond %s seed %d : targets %s est %s se %s tconvmax %.3f\n", lam, cond, sd,
      paste(round(ans$targets, 4), collapse = " "), paste(round(c(ans$rate, ans$theta), 4), collapse = " "),
      paste(round(c(ans$vrate, sqrt(diag(ans$covtheta))), 4), collapse = " "), ans$tconv.max))
  }
}
