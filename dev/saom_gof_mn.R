# RSiena reference for estat gof after nwsaom multinet: sienaGOF of both networks (data of dev/saom_allowonly_mn.R). Rscript dev/saom_gof_mn.R
suppressMessages(library(RSiena))
rd <- function(nm) as.matrix(read.csv(sprintf("dev/saom_aomn_%s.csv", nm)))
x1 <- rd("x1"); x2 <- rd("x2"); z1 <- rd("z1"); z2 <- rd("z2"); n <- 30
X <- sienaDependent(array(c(x1,x2), c(n,n,2))); Z <- sienaDependent(array(c(z1,z2), c(n,n,2)))
d <- sienaDataCreate(X, Z); ef <- getEffects(d)
al <- sienaAlgorithmCreate(projname=NULL, seed=11, n3=2000, nsub=4)
r <- siena07(al, data=d, effects=ef, batch=TRUE, verbose=FALSE, returnDeps=TRUE)
for (v in c("X","Z")) for (st in c("OD","ID","GD")) {
  f <- switch(st, OD=sienaGOF(r, OutdegreeDistribution, varName=v, verbose=FALSE), ID=sienaGOF(r, IndegreeDistribution, varName=v, verbose=FALSE), GD=sienaGOF(r, GeodesicDistribution, varName=v, verbose=FALSE))
  cat("GOF", v, st, "p =", round(f[[1]]$p, 3), "\n")
}
