# Does RSiena 1.6.14 offer sienaRI (relative importance of effects) for a settings-model fit? Rscript dev/saom_settings_ri.R
suppressMessages(library(RSiena))
f <- RSiena:::describeTheSetting
body(f) <- parse(text = sub("1:seq_len\\(dtsn\\)", "seq_along(dtsn)", paste(deparse(body(f)), collapse = "\n")))[[1]]
assignInNamespace("describeTheSetting", f, "RSiena")
net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
ds <- RSiena:::createSettings(sienaDataCreate(net), "net")
e <- getEffects(ds); e <- includeEffects(e, recip, name = "net")
a <- sienaAlgorithmCreate(projname = NULL, seed = 1, n3 = 300, nsub = 3, cond = FALSE, diagonalize = 0.5)
ans <- siena07(a, data = ds, effects = e, batch = TRUE, silent = TRUE, returnDeps = FALSE)
cat("theta:", round(ans$theta, 3), "\n")
r <- try(RSiena:::sienaRI(ds, ans), silent = TRUE)
if (inherits(r, "try-error")) cat("sienaRI ERROR:", conditionMessage(attr(r, "condition")), "\n") else {
  cat("sienaRI ran\n")
  print(r)
}
