# Default parameters of RSiena 1.6.14 effects: every effect with a non-zero getEffects()$parm
library(RSiena)
cat("RSiena", as.character(packageVersion("RSiena")), "\n")
set.seed(1)
n <- 30
nt <- array(rbinom(n*n*3,1,.1),c(n,n,3)); for(i in 1:3) diag(nt[,,i]) <- 0
f <- sienaDataCreate(
  sienaNet(nt),
  sienaNet(matrix(sample(1:3,n*3,TRUE),n,3), type="behavior"),
  varCovar(matrix(rnorm(n*2),n,2)), coCovar(rnorm(n)),
  coDyadCovar(matrix(rnorm(n*n),n,n)))
nodes <- list(a=sienaNodeSet(20,nodeSetName="a"), b=sienaNodeSet(10,nodeSetName="b"))
f2 <- sienaDataCreate(sienaNet(array(rbinom(20*10*3,1,.2),c(20,10,3)), "bipartite", nodeSet=c("a","b")), nodeSets=nodes)
show <- function(d, lab) {
  cat("\n==", lab, "\n")
  e <- getEffects(d)
  x <- data.frame(name=e$name, shortName=e$shortName, type=e$type, parm=e$parm, effectName=e$effectName, stringsAsFactors=FALSE)
  x <- x[x$parm != 0,]
  x <- x[!duplicated(paste(x$name,x$shortName,x$type,x$parm)),]
  x$name <- substr(x$name,1,3)
  cat(sprintf('%-4s %-22s %-10s %-6s %s\n', x$name, x$shortName, x$type, x$parm, x$effectName), sep='')
}
show(f, "one-mode network, behavior, covariates")
show(f2, "two-mode")
