# groups() with a two-mode network, maximum likelihood: siena07(maxlike = TRUE) on the data of dev/saom_rsiena_groups_tm.R (run that first).
# Prints the estimates of the base effects for 5 seeds. Run from the repository root: Rscript dev/saom_rsiena_groups_tm_ml.R
library(RSiena)
dims <- list(c(25, 10), c(20, 8))
rd <- function(f) as.matrix(read.csv(f, header = FALSE))
rv <- function(f) as.numeric(read.csv(f, header = FALSE)[, 1])
mkdat <- function(g) {
	na <- dims[[g]][1]; ne <- dims[[g]][2]
	A <- sienaNodeSet(na, nodeSetName = "A"); B <- sienaNodeSet(ne, nodeSetName = "B")
	W <- lapply(1:3, function(k) rd(sprintf("dev/saom_gtm_g%d_w%d.csv", g, k)))
	dep <- sienaDependent(array(unlist(W), dim = c(na, ne, 3)), type = "bipartite", nodeSet = c("A", "B"))
	cv1 <- coCovar(rv(sprintf("dev/saom_gtm_g%d_ega.csv", g)), nodeSet = "A"); cv2 <- coCovar(rv(sprintf("dev/saom_gtm_g%d_altb.csv", g)), nodeSet = "B")
	sienaDataCreate(dep, cv1, cv2, nodeSets = list(A, B))
}
dat <- sienaGroupCreate(list(mkdat(1), mkdat(2)))
eff <- getEffects(dat)
eff <- includeEffects(eff, inPopSqrt, outAct, cycle4)
eff <- includeEffects(eff, egoX, interaction1 = "cv1"); eff <- includeEffects(eff, altX, interaction1 = "cv2")
res <- NULL
for (s in 1:5) {
	alg <- sienaAlgorithmCreate(projname = NULL, seed = s, maxlike = TRUE, cond = FALSE, nsub = 4, n3 = 1000)
	a <- try(siena07(alg, data = dat, effects = eff, batch = TRUE, verbose = FALSE, silent = TRUE), silent = TRUE)
	if (inherits(a, "try-error")) { cat("seed", s, "failed\n"); next }
	ef <- a$effects[a$effects$include, ]
	res <- rbind(res, data.frame(seed = s, name = ef$effectName, theta = a$theta, se = sqrt(diag(a$covtheta))))
	cat("seed", s, ":", paste(round(a$theta, 3), collapse = " "), "\n")
}
write.csv(res, "dev/saom_rsiena_groups_tm_ml.csv", row.names = FALSE)
print(round(tapply(res$theta, res$name, mean), 3))
