# Relational history with groups() (docs/HISTORY_EFFECTS.md, "History with groups()"): nwsaom's `history historystatic` with groups()
# against RSiena's sienaGroupCreate() of one sienaData object per group, each with X(creation) of its own period-start memory matrix
# (varDyadCovar, centered = FALSE). Data: s50 (three waves) cut into three groups of 15, 20 and 15 actors (actors 1-15, 16-35, 36-50; the
# ties between the groups removed), as dev/saom_rsiena_groups.R. The memory of a group is computed here from its own waves only:
# M_m[i,j] = 0 if i->j is tied at wave m; exp(-lambda * ((m - L) - 0.5)) if it is not and L < m is the last wave with the tie; else 0.
# Usage: Rscript dev/saom_history_groups.R   (env LAMBDAS = "0 1", SEEDS = "1 2 3", COND = "TRUE", N3 = 1000)
# Output lines "RHISTG lambda <l> cond <c> seed <s> : targets ... est ... se ..." (estimates: the six rates, density, recip, history).
# The Stata side: dev/saom_history_groups.do.
suppressMessages(library(RSiena))
grp <- c(rep(1, 15), rep(2, 20), rep(3, 15))
w <- lapply(list(s501, s502, s503), function(m) { m[is.na(m)] <- 0; m })
memory <- function(ws, lambda) {
  n <- nrow(ws[[1]]); W <- length(ws)
  Lw <- matrix(0, n, n)
  res <- array(0, dim = c(n, n, W - 1))
  for (m in 1:(W - 1)) {
    x <- ws[[m]] == 1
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
for (lam in lambdas) {
  dl <- lapply(1:3, function(g) {
    a <- which(grp == g)
    ws <- lapply(w, function(m) m[a, a])
    net <- sienaDependent(array(unlist(ws), dim = c(length(a), length(a), 3)), allowOnly = FALSE)
    hist <- varDyadCovar(memory(ws, lam), centered = FALSE)
    sienaDataCreate(net, hist)
  })
  d <- sienaGroupCreate(dl)
  e <- includeEffects(getEffects(d), recip)
  e <- includeEffects(e, X, interaction1 = "hist", type = "creation")
  for (sd in seeds) {
    ans <- siena07(sienaAlgorithmCreate(projname = NULL, seed = sd, n3 = n3, cond = cond), data = d, effects = e, batch = TRUE, silent = TRUE)
    cat(sprintf("RHISTG lambda %g cond %s seed %d : targets %s est %s se %s tconvmax %.3f\n", lam, cond, sd,
      paste(round(ans$targets, 4), collapse = " "), paste(round(c(ans$rate, ans$theta), 4), collapse = " "),
      paste(round(c(ans$vrate, sqrt(diag(ans$covtheta))), 4), collapse = " "), ans$tconv.max))
  }
}
