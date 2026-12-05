# RSiena reference for allowOnly in a non-directed network (modelType 2 forcing, 3 confirmation 'agree'...): the network only gains ties.
# Rscript dev/saom_allowonly_sym.R  (RSiena 1.6.14). Writes dev/saom_aosym_w{1,2}.csv; prints the mean estimates of five seeds per model type.
suppressMessages(library(RSiena))
set.seed(31); n <- 30
u1 <- matrix(0,n,n); u1[upper.tri(u1)] <- rbinom(n*(n-1)/2,1,.12); u1 <- u1 + t(u1)
g <- matrix(0,n,n); g[upper.tri(g)] <- rbinom(n*(n-1)/2,1,.06); g <- g + t(g)
u2 <- pmax(u1, g)
write.csv(u1, "dev/saom_aosym_w1.csv", row.names=FALSE); write.csv(u2, "dev/saom_aosym_w2.csv", row.names=FALSE)
for (mt in c(2, 6)) {
  net <- sienaDependent(array(c(u1,u2), c(n,n,2)))
  d <- sienaDataCreate(net); ef <- getEffects(d)
  ef <- includeEffects(ef, transTriads)
  res <- sapply(1:5, function(s) { al <- sienaAlgorithmCreate(projname=NULL, seed=500+s, n3=3000, nsub=4, modelType=c(net=mt))
    r <- siena07(al, data=d, effects=ef, batch=TRUE, verbose=FALSE); r$theta })
  cat("REF modelType", mt, ":", paste(ef$effectName[ef$include], collapse=" | "), "\n")
  res <- matrix(res, nrow=1); cat("REF mean theta:", paste(round(rowMeans(res),3), collapse=" "), "\n")
}
