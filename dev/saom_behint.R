# RSiena reference: interaction of behavior effects (includeInteraction on behavior effects) in a single-network co-evolution model.
# Rscript dev/saom_behint.R  (RSiena 1.6.14); data: s50 (3 waves) with alcohol; writes dev/saom_bi_w{1,2,3}.csv and dev/saom_bi_a.csv
suppressMessages(library(RSiena))
data(s501); data(s502); data(s503); data(s50a)
for (w in 1:3) write.csv(get(paste0("s50", w)), sprintf("dev/saom_bi_w%d.csv", w), row.names=FALSE)
write.csv(as.data.frame(s50a), "dev/saom_bi_a.csv", row.names=FALSE)
fr <- sienaDependent(array(c(s501,s502,s503), c(50,50,3)))
al <- sienaDependent(s50a, type="behavior")
d <- sienaDataCreate(fr, al)
# linear x avAlt is not run (it equals the avAlt main effect: collinear): it equals the avAlt main effect (collinear)
run <- function(a, b, i1, tag, main) {
  ef <- getEffects(d); ef <- includeEffects(ef, recip, name="fr")
  ef <- eval(bquote(includeEffects(ef, .(as.name(main)), name="al", interaction1="fr")))
  ef <- eval(bquote(includeInteraction(ef, .(as.name(a)), .(as.name(b)), name="al", interaction1=i1)))
  res <- sapply(1:5, function(s) { alg <- sienaAlgorithmCreate(projname=NULL, seed=500+s, n3=3000, nsub=4)
    r <- siena07(alg, data=d, effects=ef, batch=TRUE, verbose=FALSE, returnDeps=FALSE); r$theta })
  cat("REF", tag, "effects:", paste(ef$effectName[ef$include], collapse=" | "), "\n")
  cat("REF", tag, "mean theta:", paste(round(rowMeans(res),3), collapse=" "), "\n")
}
run("quad","avAlt",c("","fr"),"quad x avAlt","avAlt")
