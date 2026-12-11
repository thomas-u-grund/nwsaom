# RSiena 1.6.14 for the data of cscripts/test_nwsaom_mnmiss.do: two networks of 40 actors, three waves; modes miss (missing ties), comp (present), timed (joinat/leaveat),
# mb (two networks and a behavior with missing ties and behavior values). Method of Moments for all, maximum likelihood for miss and mb.
# Usage: Rscript dev/saom_mn_missing_comp.R <mode> <nrep>   (run in the repository root)
suppressMessages(library(RSiena))
a <- commandArgs(TRUE); mode <- a[1]; nrep <- as.integer(a[2])
rd <- function(f) { m <- as.matrix(read.table(sprintf("dev/saom_mn%s_%s.txt", mode, f), na.strings = ".")); dimnames(m) <- NULL; m }
n <- if (mode == "mb") 30 else 40
A <- array(0, c(n, n, 3)); B <- array(0, c(n, n, 3))
for (w in 1:3) { A[, , w] <- rd(paste0("A", w)); B[, , w] <- rd(paste0("B", w)) }
net <- sienaDependent(A); adv <- sienaDependent(B)
if (mode == "mb") {
	bh <- rd("beh"); bhv <- sienaDependent(bh, type = "behavior"); d <- sienaDataCreate(net, adv, bhv)
	ef <- getEffects(d); ef <- includeEffects(ef, recip, name = "net"); ef <- includeEffects(ef, recip, name = "adv"); ef <- includeEffects(ef, avAlt, name = "bhv", interaction1 = "net")
} else if (mode == "miss") { d <- sienaDataCreate(net, adv); ef <- getEffects(d)
} else {
	cm <- as.matrix(read.table(sprintf("dev/saom_mn%s_comp.txt", mode)))
	cc <- sienaCompositionChange(lapply(1:n, function(i) c(cm[i, 4], cm[i, 5])))
	d <- sienaDataCreate(net, adv, cc); ef <- getEffects(d)
}
for (ml in if (mode %in% c("miss", "mb")) c(FALSE, TRUE) else FALSE) {
	th <- NULL
	for (r in 1:nrep) {
		al <- sienaAlgorithmCreate(projname = NULL, maxlike = ml, cond = FALSE, n3 = if (ml) 600 else 1000, nsub = 4, seed = 100 + r, silent = TRUE)
		res <- siena07(al, data = d, effects = ef, batch = TRUE, silent = TRUE, returnDeps = FALSE)
		th <- rbind(th, res$theta)
	}
	cat(mode, if (ml) "ML" else "MoM", "theta mean:", round(colMeans(th), 3), "\n")
}
cat("effects:", paste(ef$effectName[ef$include], collapse = " | "), "\n")
