# RSiena 1.6.14 settings model, all parameters fixed (rates 2.3, 4.6, density -1.27, reciprocity 1.6, one setting effect at the value in vals):
# the mean simulated deviations (statistic minus target) of phase 3, three seeds averaged; written for cscripts/test_nwsaom_settings.do.
# RSiena's getEffects() fails on settings data in 1.6.14: describeTheSetting is patched in memory (display only).
suppressMessages(library(RSiena))
f <- RSiena:::describeTheSetting
body(f) <- parse(text = sub("1:seq_len\\(dtsn\\)", "seq_along(dtsn)", paste(deparse(body(f)), collapse = "\n")))[[1]]
assignInNamespace("describeTheSetting", f, "RSiena")
net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
d <- RSiena:::createSettings(sienaDataCreate(net), "net")
vals <- c(settingSizeAct=0.02, settingSizeActSqrt=0.08, settingSizeActLog=0.15, settingSizeActInv=0.3, settingOppAct=0.02, settingOppActSqrt=0.08, settingOppActLog=0.15, settingLogCreationAct=0.2, settingOppActD=0.02, settingOppActSqrtD=0.08, settingOppActLogD=0.15, settingLogCreationActD=0.2)
effs <- c("settingSizeAct","settingSizeActSqrt","settingSizeActLog","settingSizeActInv","settingOppAct","settingOppActSqrt","settingOppActLog","settingLogCreationAct","settingOppActD","settingOppActSqrtD","settingOppActLogD","settingLogCreationActD")
for (ef in effs) {
  e <- getEffects(d)
  e <- includeEffects(e, recip, name = "net")
  e <- eval(bquote(includeEffects(e, .(as.name(ef)), name = "net")))
  e$initialValue[e$include & e$shortName == "Rate" & e$setting == "universal"] <- 2.3
  e$initialValue[e$include & e$shortName == "Rate" & e$setting == "primary"] <- 4.6
  e$initialValue[e$include & e$shortName == "density"] <- -1.27
  e$initialValue[e$include & e$shortName == "recip"] <- 1.6
  e$initialValue[e$include & e$shortName == ef] <- vals[[ef]]
  e$fix[e$include] <- TRUE
  tc <- NULL; sfm <- NULL; tg <- NULL
  for (s in 1:3) {
    a <- sienaAlgorithmCreate(projname = NULL, seed = s, n3 = 1000, nsub = 0, cond = FALSE, simOnly = TRUE)
    r <- siena07(a, data = d, effects = e, batch = TRUE, silent = TRUE, returnDeps = FALSE)
    sfm <- rbind(sfm, colMeans(r$sf)); tg <- r$targets
  }
  cat("=====", ef, "\n")
  cat("targets ", round(tg, 3), "\n")
  cat("meandev ", round(colMeans(sfm), 3), "\n")
  cat("sdev    ", round(apply(r$sf, 2, sd), 3), "\n")
}
