# RSiena reference for estat gof after a two-mode fit: sienaGOF OutdegreeDistribution / IndegreeDistribution on dev/saom_twomode_w{1,2}.csv (40 actors x 20 events). Rscript dev/saom_gof_twomode.R
suppressMessages(library(RSiena))
rd <- function(k) { m <- as.matrix(read.csv(sprintf("dev/saom_twomode_w%d.csv", k))); dimnames(m) <- NULL; m }
x1 <- rd(1); x2 <- rd(2)
A <- sienaNodeSet(40, nodeSetName="A"); B <- sienaNodeSet(20, nodeSetName="B")
dep <- sienaDependent(array(c(x1,x2), dim=c(40,20,2)), type="bipartite", nodeSet=c("A","B"))
d <- sienaDataCreate(dep, nodeSets=list(A,B)); ef <- getEffects(d); ef <- includeEffects(ef, inPopSqrt, cycle4)
al <- sienaAlgorithmCreate(projname=NULL, seed=3, n3=2000, nsub=4)
r <- siena07(al, data=d, effects=ef, batch=TRUE, verbose=FALSE, returnDeps=TRUE)
cat("THETA", round(r$theta,3), "\n")
for (st in c("OD","ID")) {
  f <- if (st=="OD") sienaGOF(r, OutdegreeDistribution, varName="dep", verbose=FALSE) else sienaGOF(r, IndegreeDistribution, varName="dep", verbose=FALSE)
  cat("GOF", st, "p =", round(f[[1]]$p, 3), "\n")
}
