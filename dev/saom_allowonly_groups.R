# RSiena reference for allowOnly with two groups: group 1 only gains ties in its period, group 2 gains and loses ties.
# Rscript dev/saom_allowonly_groups.R (RSiena 1.6.14). Writes dev/saom_aog_w{1,2}.csv (stacked 60 x 60, block diagonal) and dev/saom_aog_actors.csv
suppressMessages(library(RSiena))
set.seed(31); n <- 30
mk <- function(p) { m <- matrix(rbinom(n*n,1,p),n); diag(m) <- 0; m }
a1 <- mk(.12); a2 <- a1; a2[mk(.08)==1] <- 1; diag(a2) <- 0
b1 <- mk(.15); fl <- mk(.07); b2 <- b1; b2[fl==1] <- 1 - b2[fl==1]; diag(b2) <- 0
bd <- function(x, y) { m <- matrix(0, 2*n, 2*n); m[1:n,1:n] <- x; m[(n+1):(2*n),(n+1):(2*n)] <- y; m }
write.csv(bd(a1,b1), "dev/saom_aog_w1.csv", row.names=FALSE); write.csv(bd(a2,b2), "dev/saom_aog_w2.csv", row.names=FALSE)
write.csv(data.frame(group=rep(1:2, each=n)), "dev/saom_aog_actors.csv", row.names=FALSE)
mkd <- function(x, y) { net <- sienaDependent(array(c(x,y), c(n,n,2))); sienaDataCreate(net) }
g <- sienaGroupCreate(list(mkd(a1,a2), mkd(b1,b2)))
ef <- getEffects(g); ef <- includeEffects(ef, recip)
res <- sapply(1:5, function(s) { al <- sienaAlgorithmCreate(projname=NULL, seed=900+s, n3=3000, nsub=4)
  r <- siena07(al, data=g, effects=ef, batch=TRUE, verbose=FALSE); r$theta })
cat("REF effects:", paste(ef$effectName[ef$include], collapse=" | "), "\n")
cat("REF mean theta:", paste(round(rowMeans(res),3), collapse=" "), "\n")
