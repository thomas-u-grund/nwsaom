suppressMessages(library(RSiena))
set.seed(5)
n <- 30; m <- 12
mk <- function(prev=NULL){ if(is.null(prev)) x <- matrix(rbinom(n*m,1,.25),n,m) else {x <- prev; f <- matrix(rbinom(n*m,1,.12),n,m); x <- abs(x-f)}; x }
a1 <- mk(); a2 <- mk(a1); a3 <- mk(a2)
cov1 <- coCovar(sample(1:3,n,TRUE))
beh <- sienaDependent(matrix(sample(1:3,n*3,TRUE),n,3), type="behavior")
nsA <- sienaNodeSet(n,"A"); nsB <- sienaNodeSet(m,"B")
tm <- sienaDependent(array(c(a1,a2,a3),dim=c(n,m,3)), type="bipartite", nodeSet=c("A","B"))
cv <- coCovar(sample(1:3,n,TRUE), nodeSet="A")
dat <- sienaDataCreate(tm, cv, nodeSets=list(nsA,nsB))
try1 <- function(lab, expr) { r <- try(expr, silent=TRUE); cat(sprintf("%-34s", lab), if(inherits(r,"try-error")) paste("ERROR:", substr(gsub("\n"," ",as.character(r)),1,100)) else "ran", "\n") }
alg <- sienaAlgorithmCreate(projname=NULL, n3=50, nsub=1, seed=1, silent=TRUE)
try1("inPop_ego two-mode", { e <- includeEffects(getEffects(dat), inPop_ego); siena07(alg, data=dat, effects=e, batch=TRUE, verbose=FALSE, silent=TRUE) })
try1("sameXOutAct two-mode", { e <- includeEffects(getEffects(dat), sameXOutAct, interaction1="cv"); siena07(alg, data=dat, effects=e, batch=TRUE, verbose=FALSE, silent=TRUE) })
try1("diffXOutAct two-mode", { e <- includeEffects(getEffects(dat), diffXOutAct, interaction1="cv"); siena07(alg, data=dat, effects=e, batch=TRUE, verbose=FALSE, silent=TRUE) })
try1("inRateInv two-mode", { e <- getEffects(dat); e <- includeEffects(e, inRateInv, type="rate"); siena07(alg, data=dat, effects=e, batch=TRUE, verbose=FALSE, silent=TRUE) })
