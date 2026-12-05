# RSiena reference: constraints between networks together with a co-evolving behavior (friends higher than best friends; behavior linear + quadratic).
# Rscript dev/saom_constraints_beh.R  (RSiena 1.6.14); uses dev/saom_constr_*.csv from dev/saom_constraints.R; writes dev/saom_constr_bh{1,2}.csv.
suppressMessages(library(RSiena))
rd <- function(nm) as.matrix(read.csv(sprintf("dev/saom_constr_%s.csv", nm)))
f1<-rd("f1");f2<-rd("f2");b1<-rd("b1");b2<-rd("b2"); n<-30
set.seed(9); h1 <- sample(1:4, n, TRUE); h2 <- pmin(4, pmax(1, h1 + sample(c(-1,0,0,1), n, TRUE)))
write.csv(data.frame(h=h1), "dev/saom_constr_bh1.csv", row.names=FALSE); write.csv(data.frame(h=h2), "dev/saom_constr_bh2.csv", row.names=FALSE)
fr <- sienaDependent(array(c(f1,f2),c(n,n,2))); bf <- sienaDependent(array(c(b1,b2),c(n,n,2)))
bh <- sienaDependent(cbind(h1,h2), type="behavior")
d <- sienaDataCreate(fr, bf, bh); ef <- getEffects(d)
ef <- includeEffects(ef, recip, name="fr"); ef <- includeEffects(ef, recip, name="bf")
res <- sapply(1:5, function(s) { al <- sienaAlgorithmCreate(projname=NULL, seed=400+s, n3=3000, nsub=4)
  r <- siena07(al, data=d, effects=ef, batch=TRUE, verbose=FALSE); r$theta })
cat("REF effects:", paste(ef$effectName[ef$include], collapse=" | "), "\n")
cat("REF mean theta:", paste(round(rowMeans(res),3), collapse=" "), "\n")
