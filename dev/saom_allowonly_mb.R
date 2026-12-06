# RSiena reference for allowOnly with two behaviors: network gains and losses, behavior 1 both directions, behavior 2 only increases.
# Rscript dev/saom_allowonly_mb.R (RSiena 1.6.14). Writes dev/saom_aomb_{w1,w2,a1,a2,s1,s2}.csv
suppressMessages(library(RSiena))
set.seed(77); n <- 30
mk <- function(p) { m <- matrix(rbinom(n*n,1,p),n); diag(m) <- 0; m }
w1 <- mk(.15); fl <- mk(.07); w2 <- w1; w2[fl==1] <- 1 - w2[fl==1]; diag(w2) <- 0
a1 <- sample(1:4, n, TRUE); a2 <- pmin(4, pmax(1, a1 + sample(c(-1,0,0,1), n, TRUE)))
s1 <- sample(1:5, n, TRUE); s2 <- pmin(5, s1 + rbinom(n, 1, .6))
write.csv(w1,"dev/saom_aomb_w1.csv",row.names=FALSE); write.csv(w2,"dev/saom_aomb_w2.csv",row.names=FALSE)
write.csv(data.frame(a1=a1,a2=a2,s1=s1,s2=s2),"dev/saom_aomb_beh.csv",row.names=FALSE)
net <- sienaDependent(array(c(w1,w2), c(n,n,2))); A <- sienaDependent(cbind(a1,a2), type="behavior"); S <- sienaDependent(cbind(s1,s2), type="behavior")
d <- sienaDataCreate(net, A, S); ef <- getEffects(d)
ef <- includeEffects(ef, recip, name="net"); ef <- includeEffects(ef, quad, name="S", include=FALSE); ef <- includeEffects(ef, avAlt, name="S", interaction1="net")
res <- sapply(1:5, function(s) { al <- sienaAlgorithmCreate(projname=NULL, seed=700+s, n3=3000, nsub=4)
  r <- siena07(al, data=d, effects=ef, batch=TRUE, verbose=FALSE); r$theta })
cat("REF effects:", paste(ef$effectName[ef$include], collapse=" | "), "\n")
res <- matrix(res, ncol=5); cat("REF mean theta:", paste(round(rowMeans(res),3), collapse=" "), "\n")
