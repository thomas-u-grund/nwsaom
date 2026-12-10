# nwsaom rmoptions(): RSiena (1.6.14) with the algorithm controls of sienaAlgorithmCreate, s50 data, outdegree + reciprocity + transTrip,
# conditional estimation (as nwsaom's default), mean of 3 seeds. Data written to dev/saom_rmopts_w*.csv. Run from the repository root.
suppressMessages(library(RSiena))
for (k in 1:3) write.table(get(paste0("s50", k)), paste0("dev/saom_rmopts_w", k, ".csv"), sep = ",", row.names = FALSE, col.names = FALSE, na = "")
d <- sienaDataCreate(sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3))))
eff <- includeEffects(getEffects(d), recip, transTrip)
run <- function(lab, ...) {
  res <- NULL
  for (sd in 1:3) {
    a <- sienaAlgorithmCreate(projname = NULL, seed = sd, silent = TRUE, ...)
    ans <- siena07(a, data = d, effects = eff, batch = TRUE, verbose = FALSE, silent = TRUE)
    res <- rbind(res, ans$theta[ans$effects$type == "eval"])
  }
  cat(sprintf("%-22s", lab), round(colMeans(res), 3), "\n")
}
run("default")
run("nsub=2 reduceg=0.4", nsub = 2, reduceg = 0.4)
run("n2start=80 nsub=3", n2start = 80, nsub = 3)
run("truncation=2", truncation = 2)
run("doubleAveraging=1", doubleAveraging = 1)
run("diagonalize=0", diagonalize = 0)
run("diagonalize=0.6", diagonalize = 0.6)
