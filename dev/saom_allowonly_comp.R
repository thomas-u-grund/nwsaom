# RSiena reference for allowOnly with composition change: 30 actors, actors 26-30 join after wave 1, the network only gains ties.
# Rscript dev/saom_allowonly_comp.R (RSiena 1.6.14). Writes dev/saom_aoc_w{1,2}.csv and dev/saom_aoc_node.csv (joinat)
suppressMessages(library(RSiena))
set.seed(52); n <- 30
mk <- function(p) { m <- matrix(rbinom(n*n,1,p),n); diag(m) <- 0; m }
w1 <- mk(.14); w1[26:30,] <- 0; w1[,26:30] <- 0
w2 <- w1; g <- mk(.06); w2[g==1] <- 1; diag(w2) <- 0
write.csv(w1,"dev/saom_aoc_w1.csv",row.names=FALSE); write.csv(w2,"dev/saom_aoc_w2.csv",row.names=FALSE)
write.csv(data.frame(id=1:30, joinat=c(rep(NA,25),rep(1.5,5)), leaveat=2),"dev/saom_aoc_node.csv",row.names=FALSE,na="")
net <- sienaDependent(array(c(w1,w2), c(n,n,2)))
comp <- sienaCompositionChange(c(rep(list(c(1,2)),25), rep(list(c(1.5,2)),5)))
d <- sienaDataCreate(net, comp)
ef <- getEffects(d); ef <- includeEffects(ef, recip)
res <- sapply(1:5, function(s) { al <- sienaAlgorithmCreate(projname=NULL, seed=800+s, n3=3000, nsub=4)
  r <- siena07(al, data=d, effects=ef, batch=TRUE, verbose=FALSE); r$theta })
cat("REF uponly attr:", attr(d$depvars$net, "uponly"), "\n")
cat("REF effects:", paste(ef$effectName[ef$include], collapse=" | "), "\n")
cat("REF mean theta:", paste(round(rowMeans(matrix(res,ncol=5)),3), collapse=" "), "\n")
