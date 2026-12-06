# RSiena 1.6.14 reference for estat gof / simulate / importance after nwsaom multinet with a co-evolving behavior (data of dev/saom_rsiena_mnbeh.R: s50 friendship 'net',
# the second network 'adv' dev/saom_mn_b{1,2,3}.csv, alcohol 'beh'). The model is simulated at FIXED parameters (the numbers below are an nwsaom fit of
# test_nwsaom_estatx.do): effects net / adv outdegree + reciprocity, beh linear + quadratic + avAlt(net) + avAlt(adv). Rscript dev/saom_estat_mnbeh.R
suppressMessages(library(RSiena))
Bm <- lapply(1:3, function(w) as.matrix(read.csv(sprintf("dev/saom_mn_b%d.csv", w))))
net <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
adv <- sienaDependent(array(unlist(Bm), dim = c(50, 50, 3)))
beh <- sienaDependent(s50a, type = "behavior")
d <- sienaDataCreate(net, adv, beh)
e <- getEffects(d)
e <- includeEffects(e, recip, name = "net"); e <- includeEffects(e, recip, name = "adv")
e <- includeEffects(e, avAlt, name = "beh", interaction1 = "net"); e <- includeEffects(e, avAlt, name = "beh", interaction1 = "adv")
inc <- which(e$include)
nm <- e$name[inc]; sn <- e$shortName[inc]; tp <- e$type[inc]; i1 <- e$interaction1[inc]
th <- numeric(length(inc))
rates <- list(net = c(8.607, 7.962), adv = c(6.116, 1.439), beh = c(0.616 / 100, 3.784))
for (v in names(rates)) th[nm == v & tp == "rate"] <- rates[[v]]
set <- function(v, s, val, i = "") th[nm == v & sn == s & tp != "rate" & (i == "" | i1 == i)] <<- val
set("net", "density", -0.0236); set("net", "recip", 0.8455); set("adv", "density", -0.6885); set("adv", "recip", -0.6409)
set("beh", "linear", 0.1787); set("beh", "quad", 0.5005); set("beh", "avAlt", 4.4109, "net"); set("beh", "avAlt", -1.5409, "adv")
e$initialValue[inc] <- th
a <- sienaAlgorithmCreate(projname = NULL, seed = 1, n3 = 1000, nsub = 0, simOnly = TRUE, cond = FALSE)
r <- siena07(a, data = d, effects = e, batch = TRUE, silent = TRUE, returnDeps = TRUE)
st <- function(v, per) sapply(r$sims, function(s) { x <- s[[1]][[v]][[per]]; M <- matrix(0, 50, 50); M[cbind(x[, 1], x[, 2])] <- 1
  c(sum(M), sum(M * t(M)) / 2) })
for (v in c("net", "adv")) for (per in 1:2) cat("SIM", v, per, "ties/mutual", round(rowMeans(st(v, per)), 1), "\n")
for (per in 1:2) cat("SIM beh mean period", per, round(mean(sapply(r$sims, function(s) mean(s[[1]]$beh[[per]]))), 3), "\n")
for (v in c("net", "adv")) for (s in c("OD", "ID")) {
  f <- if (s == "OD") sienaGOF(r, OutdegreeDistribution, varName = v, verbose = FALSE) else sienaGOF(r, IndegreeDistribution, varName = v, verbose = FALSE)
  cat("GOF", v, s, "p =", round(f[[1]]$p, 3), "\n")
}
f <- sienaGOF(r, BehaviorDistribution, varName = "beh", verbose = FALSE); cat("GOF beh p =", round(f[[1]]$p, 3), "\n")
ri <- RSiena:::sienaRI(d, ans = r)
print(ri, printSigma = TRUE)
print(ri)
