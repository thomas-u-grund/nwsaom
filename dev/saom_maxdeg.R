# RSiena reference: MaxDegree (sienaAlgorithmCreate(MaxDegree = c(fr = 5))), s50 waves 1-2 (data dev/saom_bi_w{1,2}.csv from dev/saom_behint.R).
# Rscript dev/saom_maxdeg.R (RSiena 1.6.14); mean of five seeds, conditional estimation (rates not in theta)
suppressMessages(library(RSiena))
w1 <- as.matrix(read.csv("dev/saom_bi_w1.csv")); w2 <- as.matrix(read.csv("dev/saom_bi_w2.csv"))
cat("max outdegree w1, w2:", max(rowSums(w1)), max(rowSums(w2)), "\n")
fr <- sienaDependent(array(c(w1,w2), c(50,50,2))); d <- sienaDataCreate(fr)
ef <- getEffects(d); ef <- includeEffects(ef, recip)
for (md in c(NA, 5)) {
  res <- sapply(1:5, function(s) { al <- if (is.na(md)) sienaAlgorithmCreate(projname=NULL, seed=600+s, n3=3000, nsub=4) else sienaAlgorithmCreate(projname=NULL, seed=600+s, n3=3000, nsub=4, MaxDegree=c(fr=md))
    r <- siena07(al, data=d, effects=ef, batch=TRUE, verbose=FALSE); r$theta })
  cat("REF maxdegree", md, "mean theta:", paste(round(rowMeans(res),3), collapse=" "), "\n")
}
