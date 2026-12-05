# RSiena reference for allowOnly in a two-network model: network X only gains ties, network Z gains and loses ties (independent networks).
# Rscript dev/saom_allowonly_mn.R   (RSiena 1.6.14). Writes dev/saom_aomn_{x1,x2,z1,z2}.csv, prints the mean estimates of five seeds.
suppressMessages(library(RSiena))
set.seed(4242); n <- 30
mk <- function(p) { m <- matrix(rbinom(n*n,1,p),n); diag(m) <- 0; m }
x1 <- mk(.1); x2 <- x1; a <- mk(.08); x2[a==1 & x1==0] <- 1; diag(x2) <- 0
z1 <- mk(.15); fl <- mk(.08); z2 <- z1; z2[fl==1] <- 1 - z2[fl==1]; diag(z2) <- 0
for (nm in c("x1","x2","z1","z2")) write.csv(get(nm), sprintf("dev/saom_aomn_%s.csv", nm), row.names=FALSE)
X <- sienaDependent(array(c(x1,x2), c(n,n,2))); Z <- sienaDependent(array(c(z1,z2), c(n,n,2)))
d <- sienaDataCreate(X, Z)
ef <- getEffects(d)
res <- sapply(1:5, function(s) {
  al <- sienaAlgorithmCreate(projname=NULL, seed=300+s, n3=3000, nsub=4)
  r <- siena07(al, data=d, effects=ef, batch=TRUE, verbose=FALSE); r$theta })
cat("REF effects:", paste(ef$effectName[ef$include], collapse=" | "), "\n")
cat("REF mean theta:", paste(round(rowMeans(res),3), collapse=" "), "\n")
