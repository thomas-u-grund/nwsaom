# RSiena 1.6.14 settings model: reference run (data s50, waves 1-2), written for the nwsaom settings-model design.
# RSiena 1.6.14's getEffects() fails on a settings data object (describeTheSetting(): rownames(dts) <- 1:seq_len(dtsn) with a
# vector dtsn); the function is patched below in memory (display only, no statistic changes).
suppressMessages(library(RSiena))
f <- RSiena:::describeTheSetting
body(f) <- parse(text = sub("1:seq_len\\(dtsn\\)", "seq_along(dtsn)", paste(deparse(body(f)), collapse = "\n")))[[1]]
assignInNamespace("describeTheSetting", f, "RSiena")
write.table(s501, "dev/saom_settings_w1.csv", sep = ",", row.names = FALSE, col.names = FALSE)
write.table(s502, "dev/saom_settings_w2.csv", sep = ",", row.names = FALSE, col.names = FALSE)
net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
d <- RSiena:::createSettings(sienaDataCreate(net), "net")
e <- getEffects(d)
e <- includeEffects(e, recip, name = "net")
out <- NULL
for (s in 1:3) {
  a <- sienaAlgorithmCreate(projname = NULL, seed = s, n3 = 500, nsub = 3, cond = FALSE, diagonalize = 0.5)
  r <- siena07(a, data = d, effects = e, batch = TRUE, silent = TRUE, returnDeps = FALSE)
  out <- rbind(out, r$theta)
}
print(round(out, 3)); print(round(colMeans(out), 3))
