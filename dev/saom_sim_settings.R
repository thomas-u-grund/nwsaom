# RSiena reference for estat simulate / estat gof after the settings model: RSiena 1.6.14 simulates the settings model at fixed parameters
# (the estimates of nwsaom on dev/saom_settings_w{1,2}.csv: rates 2.21 / 4.61, density -1.26, reciprocity 1.62) and reports the mean number of ties, mutual
# dyads and transitive triples of the simulated end networks. Rscript dev/saom_sim_settings.R
suppressMessages(library(RSiena))
f <- RSiena:::describeTheSetting
body(f) <- parse(text = sub("1:seq_len\\(dtsn\\)", "seq_along(dtsn)", paste(deparse(body(f)), collapse = "\n")))[[1]]
assignInNamespace("describeTheSetting", f, "RSiena")
w1 <- as.matrix(read.csv("dev/saom_settings_w1.csv", header = FALSE)); w2 <- as.matrix(read.csv("dev/saom_settings_w2.csv", header = FALSE))
net <- sienaDependent(array(c(w1, w2), dim = c(50, 50, 2)))
d <- RSiena:::createSettings(sienaDataCreate(net), "net")
e <- getEffects(d)
e <- includeEffects(e, recip, name = "net")
print(data.frame(n = e$effectName, sn = e$shortName, tp = e$type, inc = e$include)[e$include, ])
inc <- which(e$include)
tp <- e$type[inc]; sn <- e$shortName[inc]
iv <- numeric(length(inc))
iv[tp == "rate"] <- c(2.21, 4.61)
iv[sn == "density"] <- -1.26
iv[sn == "recip"] <- 1.62
e$initialValue[inc] <- iv
a <- sienaAlgorithmCreate(projname = NULL, seed = 1, n3 = 1000, nsub = 0, simOnly = TRUE, cond = FALSE)
r <- siena07(a, data = d, effects = e, batch = TRUE, silent = TRUE, returnDeps = TRUE)
st <- sapply(r$sims, function(s) { m <- as.matrix(Matrix::Matrix(0, 50, 50)); x <- s[[1]]$net[[1]]
  M <- matrix(0, 50, 50); M[cbind(x[, 1], x[, 2])] <- 1; c(sum(M), sum(M * t(M)) / 2, sum((M %*% M) * M)) })
cat("ties mutual transtrip (mean, sd):\n"); print(round(cbind(rowMeans(st), apply(st, 1, sd)), 2))
cat("observed end network:", sum(w2), sum(w2 * t(w2)) / 2, sum((w2 %*% w2) * w2), "\n")
# sienaGOF on the same settings fit (estimated by RSiena itself, 3 seeds: the p-values are Monte Carlo noisy)
a2 <- sienaAlgorithmCreate(projname = NULL, seed = 2, n3 = 1000, nsub = 4, cond = FALSE, diagonalize = 0.5)
e2 <- getEffects(d); e2 <- includeEffects(e2, recip, name = "net")
r2 <- siena07(a2, data = d, effects = e2, batch = TRUE, silent = TRUE, returnDeps = TRUE)
cat("RSiena estimates:", round(r2$theta, 3), "\n")
cat("GOF outdegree p =", round(sienaGOF(r2, OutdegreeDistribution, varName = "net", verbose = FALSE)[[1]]$p, 3), "\n")
cat("GOF indegree p =", round(sienaGOF(r2, IndegreeDistribution, varName = "net", verbose = FALSE)[[1]]$p, 3), "\n")
cat("GOF triad p =", round(sienaGOF(r2, TriadCensus, varName = "net", verbose = FALSE)[[1]]$p, 3), "\n")
