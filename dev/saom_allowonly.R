# RSiena reference for nwsaom's allowOnly (uponly / downonly): data are written to dev/saom_allowonly_*.csv, the fits are printed as REF lines.
# Rscript dev/saom_allowonly.R   (RSiena 1.6.14)
suppressMessages(library(RSiena))
set.seed(20261205); n <- 30
a1 <- matrix(rbinom(n*n,1,.1),n); diag(a1) <- 0
a2 <- a1; add <- matrix(rbinom(n*n,1,.08),n); a2[add==1 & a1==0] <- 1; diag(a2) <- 0     # creations only
b1 <- sample(1:4, n, TRUE); b2 <- pmin(b1 + rbinom(n,1,.35), 5)                          # increases only
write.csv(a1, "dev/saom_allowonly_w1.csv", row.names=FALSE); write.csv(a2, "dev/saom_allowonly_w2.csv", row.names=FALSE)
write.csv(data.frame(b1=b1, b2=b2), "dev/saom_allowonly_beh.csv", row.names=FALSE)
fit <- function(seed, withbeh) {
  net <- sienaDependent(array(c(a1,a2), c(n,n,2)))
  if (withbeh) { beh <- sienaDependent(cbind(b1,b2), type="behavior"); d <- sienaDataCreate(net, beh) } else d <- sienaDataCreate(net)
  ef <- includeEffects(getEffects(d), recip, transTrip)
  if (withbeh) ef <- includeEffects(ef, avAlt, name="beh", interaction1="net")
  al <- sienaAlgorithmCreate(projname=NULL, seed=seed, n3=3000, nsub=4)
  r <- siena07(al, data=d, effects=ef, batch=TRUE, verbose=FALSE)
  attr(r$theta,'nm') <- paste(r$effects$effectName[r$effects$include], collapse=' | ')
  r$theta
}
for (wb in c(FALSE, TRUE)) {
  x1 <- fit(101, wb); cat("REF names:", attr(x1,'nm'), "\n")
  th <- sapply(1:5, function(s) { x <- fit(100+s, wb); c(x) })
  cat("REF withbeh", wb, ": mean theta", paste(round(rowMeans(as.matrix(th)),3), collapse=" "), "\n")
}
