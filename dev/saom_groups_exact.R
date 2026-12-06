# Exact expected number of ministeps (and exact ML score) for two groups of three and four actors, one period each,
# model: outdegree + reciprocity, rate rho per group. Two periods of two groups; the chain of a period has the
# distribution of the Poisson-number-of-ministeps path from the start network to the end network.
# Usage: Rscript dev/saom_groups_exact.R   (prints E[R] of each group and the log-likelihood derivative wrt theta)
th <- c(-1, 1); rho <- c(3, 4)
groups <- list(
  list(n=3, W1=rbind(c(0,1,0),c(0,0,1),c(0,0,0)), W2=rbind(c(0,0,0),c(1,0,1),c(1,0,0))),
  list(n=4, W1=rbind(c(0,1,0,0),c(0,0,1,0),c(1,0,0,0),c(0,0,0,0)), W2=rbind(c(0,1,0,1),c(1,0,0,0),c(1,0,0,0),c(0,0,1,0))))
exactg <- function(G, th, rho) {
  n <- G$n; dyi <- as.matrix(expand.grid(i=1:n, j=1:n)); dyi <- dyi[dyi[,1]!=dyi[,2],]
  nd <- nrow(dyi); S <- 2^nd
  kof <- function(i,j) which(dyi[,1]==i & dyi[,2]==j)
  bits <- function(s) bitwAnd(bitwShiftR(s, 0:(nd-1)), 1)
  toA <- function(s){A <- matrix(0,n,n); A[dyi] <- bits(s); A}
  idx <- function(A) sum(A[dyi]*2^(0:(nd-1)))
  Pm <- matrix(0,S,S)
  for (s in 0:(S-1)) { A <- toA(s)
    for (i in 1:n) { u <- numeric(n)
      for (j in 1:n) if (j != i) { sg <- if (A[i,j]==1) -1 else 1; u[j] <- th[1]*sg + th[2]*sg*A[j,i] }
      p <- exp(u)/sum(exp(u))
      for (j in 1:n) { t <- if (j==i) s else bitwXor(s, 2^(kof(i,j)-1)); Pm[s+1,t+1] <- Pm[s+1,t+1] + p[j]/n } } }
  v <- numeric(S); v[idx(G$W1)+1] <- 1; e0 <- idx(G$W2)+1; lam <- n*rho; num <- den <- 0
  for (R in 0:400) { w <- exp(-lam + R*log(lam) - lgamma(R+1)) * v[e0]; num <- num + R*w; den <- den + w; v <- as.vector(v %*% Pm) }
  num/den
}
tot <- 0
for (g in 1:2) { e <- exactg(groups[[g]], th, rep(rho[g],1)); cat("group", g, "E[R] =", e, "\n"); tot <- tot + e }
cat("EXACT total", tot, "\n")

# exact observed-data log-likelihood (sum over the two groups) and its numerical gradient: the mean complete-data score of the ML chain must equal it
# parameters: outdegree, reciprocity, rate of group 1, rate of group 2
loglikg <- function(G, th, rho) {
  n <- G$n; dyi <- as.matrix(expand.grid(i=1:n, j=1:n)); dyi <- dyi[dyi[,1]!=dyi[,2],]
  nd <- nrow(dyi); S <- 2^nd
  kof <- function(i,j) which(dyi[,1]==i & dyi[,2]==j)
  bits <- function(s) bitwAnd(bitwShiftR(s, 0:(nd-1)), 1)
  toA <- function(s){A <- matrix(0,n,n); A[dyi] <- bits(s); A}
  idx <- function(A) sum(A[dyi]*2^(0:(nd-1)))
  Pm <- matrix(0,S,S)
  for (s in 0:(S-1)) { A <- toA(s)
    for (i in 1:n) { u <- numeric(n)
      for (j in 1:n) if (j != i) { sg <- if (A[i,j]==1) -1 else 1; u[j] <- th[1]*sg + th[2]*sg*A[j,i] }
      p <- exp(u)/sum(exp(u))
      for (j in 1:n) { t <- if (j==i) s else bitwXor(s, 2^(kof(i,j)-1)); Pm[s+1,t+1] <- Pm[s+1,t+1] + p[j]/n } } }
  v <- numeric(S); v[idx(G$W1)+1] <- 1; e0 <- idx(G$W2)+1; lam <- n*rho; acc <- 0
  for (R in 0:400) { acc <- acc + exp(-lam + R*log(lam) - lgamma(R+1)) * v[e0]; v <- as.vector(v %*% Pm) }
  log(acc)
}
ll <- function(par) loglikg(groups[[1]], par[1:2], par[3]) + loglikg(groups[[2]], par[1:2], par[4])
par0 <- c(-1, 1, 3, 4); gr <- numeric(4)
for (k in 1:4) { e <- rep(0, 4); h <- 1e-4 * max(1, abs(par0[k])); e[k] <- h; gr[k] <- (ll(par0 + e) - ll(par0 - e)) / (2*h) }
cat("EXACT loglik", ll(par0), "\nEXACT score:", paste(round(gr, 4), collapse = " "), "\n")
