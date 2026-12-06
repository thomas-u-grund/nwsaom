# RSiena 1.6.14 reference for estat simulate / estat gof after nwsaom continuous (data dev/saom_cont_*.csv, model of dev/saom_continuous.R) at RSiena's mean estimates:
# network rates 1.41 / 2.03, outdegree 0.243, reciprocity 0.379, simX(z) 1.94, feedback -1.683, intercept 1.254, avAlt 2.24, scale parameters 0.2275 / 0.2386.
# Rscript dev/saom_estat_cont.R
suppressMessages(library(RSiena))
x1 <- as.matrix(read.csv("dev/saom_cont_w1.csv")); x2 <- as.matrix(read.csv("dev/saom_cont_w2.csv")); x3 <- as.matrix(read.csv("dev/saom_cont_w3.csv"))
zz <- read.csv("dev/saom_cont_z.csv")
n <- nrow(x1)
fr <- sienaDependent(array(c(x1, x2, x3), c(n, n, 3)), allowOnly = FALSE)
z <- sienaDependent(as.matrix(zz), type = "continuous")
d <- sienaDataCreate(fr, z)
eff <- getEffects(d)
eff <- includeEffects(eff, recip, name = "fr")
eff <- includeEffects(eff, simX, interaction1 = "z", name = "fr")
eff <- includeEffects(eff, avAlt, name = "z", interaction1 = "fr")
inc <- which(eff$include)
cat(paste(eff$name[inc], eff$shortName[inc], eff$type[inc], sep = ":"), "\n")
th <- numeric(length(inc))
nm <- eff$name[inc]; sn <- eff$shortName[inc]; tp <- eff$type[inc]
th[nm == "fr" & tp == "rate"] <- c(1.41, 2.03)
th[nm == "fr" & sn == "density"] <- 0.243; th[nm == "fr" & sn == "recip"] <- 0.379; th[nm == "fr" & sn == "simX"] <- 1.94
th[nm == "z" & sn == "feedback"] <- -1.683; th[nm == "z" & sn == "totAlt" | (nm == "z" & sn == "avAlt")] <- 2.24
th[nm == "sde" & tp == "rate"] <- c(0.2275, 0.2386)
th[nm == "z" & sn == "feedback"] <- -1.683
th[nm == "z" & tp == "eval" & sn != "feedback" & sn != "avAlt"] <- 1.254
print(cbind(nm, sn, tp, th))
eff$initialValue[inc] <- th
a <- sienaAlgorithmCreate(projname = NULL, seed = 1, n3 = 1000, nsub = 0, simOnly = TRUE, cond = FALSE, useStdInits = FALSE)
r <- siena07(a, data = d, effects = eff, batch = TRUE, silent = TRUE, returnDeps = TRUE)
st <- function(per) sapply(r$sims, function(s) { x <- s[[1]]$fr[[per]]; M <- matrix(0, n, n); M[cbind(x[, 1], x[, 2])] <- 1
  zv <- s[[1]]$z[[per]]; c(sum(M), sum(M * t(M)) / 2, mean(zv), sd(zv)) })
for (per in 1:2) cat("SIM", per, "ties/mutual/mean z/sd z", round(rowMeans(st(per)), 3), "\n")
cat("observed end:", sum(x2), sum(x2 * t(x2)) / 2, round(mean(zz$z2), 3), round(sd(zz$z2), 3), "|", sum(x3), sum(x3 * t(x3)) / 2, round(mean(zz$z3), 3), round(sd(zz$z3), 3), "\n")
for (s in c("OD", "ID")) {
  f <- if (s == "OD") sienaGOF(r, OutdegreeDistribution, varName = "fr", verbose = FALSE) else sienaGOF(r, IndegreeDistribution, varName = "fr", verbose = FALSE)
  cat("GOF", s, "p =", round(f[[1]]$p, 3), "\n")
}
