# RSiena 1.6.14: behModelType = 2 (boundary-absorbing behavior model). Rscript dev/saom_behabs.R (from the repository root).
# Writes dev/saom_behabs_{w1,w2,beh}.csv; prints the mean estimates of five seeds for behModelType 1 and 2 of one behavior (A) and for two behaviors.
suppressMessages(library(RSiena))
set.seed(123); n <- 40
mk <- function(p) { m <- matrix(rbinom(n*n,1,p),n); diag(m) <- 0; m }
w1 <- mk(.12); fl <- mk(.06); w2 <- w1; w2[fl==1] <- 1 - w2[fl==1]; diag(w2) <- 0
a1 <- sample(1:4, n, TRUE, prob = c(.4, .2, .2, .2)); a2 <- pmin(4, pmax(1, a1 + sample(c(-1,0,0,1), n, TRUE)))
s1 <- sample(1:3, n, TRUE); s2 <- pmin(3, pmax(1, s1 + sample(c(-1,0,1), n, TRUE)))
write.csv(w1,"dev/saom_behabs_w1.csv",row.names=FALSE); write.csv(w2,"dev/saom_behabs_w2.csv",row.names=FALSE)
write.csv(data.frame(a1=a1,a2=a2,s1=s1,s2=s2),"dev/saom_behabs_beh.csv",row.names=FALSE)
net <- sienaDependent(array(c(w1,w2), c(n,n,2))); A <- sienaDependent(cbind(a1,a2), type="behavior"); S <- sienaDependent(cbind(s1,s2), type="behavior")
run <- function(d, ef, bmt, label) {
  res <- sapply(1:5, function(s) { al <- sienaAlgorithmCreate(projname=NULL, seed=300+s, n3=2500, nsub=4, behModelType=bmt)
    r <- siena07(al, data=d, effects=ef, batch=TRUE, verbose=FALSE, silent=TRUE); c(r$rate, r$theta) })
  res <- matrix(res, ncol=5)
  cat("REF", label, ":", paste(round(rowMeans(res),3), collapse=" "), "\n")
}
# (A) one behavior
d <- sienaDataCreate(net, A); ef <- getEffects(d); ef <- includeEffects(ef, recip, name="net"); ef <- includeEffects(ef, avAlt, name="A", interaction1="net")
cat("REF A effects: rates, ", paste(ef$effectName[ef$include & ef$type != "rate"], collapse=" | "), "\n")
run(d, ef, c(A=1), "A behModelType 1")
run(d, ef, c(A=2), "A behModelType 2")
# (B) two behaviors
d <- sienaDataCreate(net, A, S); ef <- getEffects(d); ef <- includeEffects(ef, recip, name="net")
ef <- includeEffects(ef, avAlt, name="A", interaction1="net"); ef <- includeEffects(ef, quad, name="S", include=FALSE); ef <- includeEffects(ef, avAlt, name="S", interaction1="net")
cat("REF B effects: rates, ", paste(ef$effectName[ef$include & ef$type != "rate"], collapse=" | "), "\n")
run(d, ef, c(A=1, S=1), "B (A=1, S=1)")
run(d, ef, c(A=2, S=1), "B (A=2, S=1)")
run(d, ef, c(A=1, S=2), "B (A=1, S=2)")
run(d, ef, c(A=2, S=2), "B (A=2, S=2)")
