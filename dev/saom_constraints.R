# RSiena reference for nwsaom's constraints between networks (higher / disjoint / atLeastOne, detected from the data by sienaDataCreate).
# Rscript dev/saom_constraints.R   (RSiena 1.6.14). Writes dev/saom_constr_{f,b}{1,2}.csv and prints the mean estimates of five seeds.
suppressMessages(library(RSiena))
set.seed(777); n <- 30
mk <- function(p) { m <- matrix(rbinom(n*n,1,p),n); diag(m) <- 0; m }
f1 <- mk(.18)
flip <- mk(.07); f2 <- f1; f2[flip==1] <- 1 - f2[flip==1]; diag(f2) <- 0                 # friends: gains and losses
b1 <- f1 * mk(.5)
new <- mk(.15); b2 <- f2 * pmax(b1, new); diag(b2) <- 0                                 # best friends: always a subset of friends
stopifnot(all(f1 >= b1), all(f2 >= b2), any(f2 > f1), any(f2 < f1), any(b2 > b1), any(b2 < b1))
for (nm in c("f1","f2","b1","b2")) write.csv(get(nm), sprintf("dev/saom_constr_%s.csv", nm), row.names=FALSE)
fr <- sienaDependent(array(c(f1,f2), c(n,n,2))); bf <- sienaDependent(array(c(b1,b2), c(n,n,2)))
d <- sienaDataCreate(fr, bf)
cat("higher flags:", paste(attr(d,"higher"), collapse=" "), "(fr,fr | bf,fr | fr,bf | bf,bf)\n")
ef <- getEffects(d)
res <- sapply(1:5, function(s) {
  al <- sienaAlgorithmCreate(projname=NULL, seed=200+s, n3=3000, nsub=4)
  r <- siena07(al, data=d, effects=ef, batch=TRUE, verbose=FALSE); r$theta })
cat("REF effects:", paste(ef$effectName[ef$include], collapse=" | "), "\n")
cat("REF mean theta:", paste(round(rowMeans(res),3), collapse=" "), "\n")
