# RSiena 1.6.14: sienaAlgorithmCreate(Offset = c(net = v)): a fixed offset (1) in the alter's confirmation of a non-directed network of modelType 3, and
# (2) in the universal setting steps of the settings model. Rscript dev/saom_offset.R (from the repository root); writes dev/saom_offset_sym_w{1,2}.csv.
suppressMessages(library(RSiena))
set.seed(77); n <- 30
u1 <- matrix(0,n,n); u1[upper.tri(u1)] <- rbinom(n*(n-1)/2,1,.15); u1 <- u1 + t(u1)
flip <- matrix(0,n,n); flip[upper.tri(flip)] <- rbinom(n*(n-1)/2,1,.10); flip <- flip + t(flip)
u2 <- abs(u1 - flip)
write.csv(u1, "dev/saom_offset_sym_w1.csv", row.names=FALSE); write.csv(u2, "dev/saom_offset_sym_w2.csv", row.names=FALSE)
net <- sienaDependent(array(c(u1,u2), c(n,n,2)))
d <- sienaDataCreate(net); ef <- getEffects(d)
for (off in c(0, 1.5, -1.5)) {
  rates <- numeric(0)
  res <- sapply(1:5, function(s) { al <- sienaAlgorithmCreate(projname=NULL, seed=900+s, n3=2000, nsub=4, modelType=c(net=3), Offset=c(net=off))
    r <- siena07(al, data=d, effects=ef, batch=TRUE, verbose=FALSE, silent=TRUE); rates <<- c(rates, r$rate[[1]]); as.numeric(r$theta) })
  res <- matrix(res, nrow=1)
  cat("REF symmetric modelType 3 offset", off, " mean theta (outdegree):", paste(round(rowMeans(res),3), collapse=" "), " mean rate:", round(mean(rates),3), "\n")
}
# settings model: the Offset has no effect there (simulated statistics with fixed parameters for offsets 0, 50, -50)
f <- RSiena:::describeTheSetting
body(f) <- parse(text = sub("1:seq_len\\(dtsn\\)", "seq_along(dtsn)", paste(deparse(body(f)), collapse = "\n")))[[1]]
assignInNamespace("describeTheSetting", f, "RSiena")
net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
ds <- RSiena:::createSettings(sienaDataCreate(net), "net")
e <- getEffects(ds)
e <- includeEffects(e, recip, name = "net")
e$initialValue[e$include] <- c(2.2, 4.6, -1.3, 1.6)[seq_len(sum(e$include))]
for (off in c(0, 50, -50)) {
  a <- sienaAlgorithmCreate(projname = NULL, seed = 1, n3 = 300, nsub = 0, cond = FALSE, simOnly = TRUE, Offset = c(net = off))
  r <- siena07(a, data = ds, effects = e, batch = TRUE, silent = TRUE, returnDeps = FALSE)
  cat("REF settings offset", off, " mean simulated deviations:", paste(round(colMeans(r$sf), 3), collapse = " "), "\n")
}
