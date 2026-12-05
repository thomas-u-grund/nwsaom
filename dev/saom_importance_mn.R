# RSiena reference for estat importance after nwsaom multinet: sienaRI of both networks at fixed coefficients (the nwsaom estimates of dev/saom_constraints.R data).
# Rscript dev/saom_importance_mn.R  (RSiena 1.6.14)
suppressMessages(library(RSiena))
rd <- function(nm) as.matrix(read.csv(sprintf("dev/saom_constr_%s.csv", nm)))
f1<-rd("f1");f2<-rd("f2");b1<-rd("b1");b2<-rd("b2"); n<-30
fr <- sienaDependent(array(c(f1,f2),c(n,n,2))); bf <- sienaDependent(array(c(b1,b2),c(n,n,2)))
d <- sienaDataCreate(fr, bf); ef <- getEffects(d)
al <- sienaAlgorithmCreate(projname=NULL, seed=1, n3=3000, nsub=4)
r <- siena07(al, data=d, effects=ef, batch=TRUE, verbose=FALSE, returnDeps=FALSE)
cat("THETA", round(r$theta,3), "\n")
ri <- RSiena:::sienaRI(d, ans=r)
for (nm in names(ri$RIActors)) cat("RI", nm, round(rowMeans(sapply(ri$RIActors[[nm]], function(x) x)),3), "\n")
print(ri$expectedRI)
print(ri)
