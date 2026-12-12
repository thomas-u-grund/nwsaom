# Groups + changing dyadic covariates: RSiena 1.6.14 sienaGroupCreate() with a varDyadCovar in each group (X, XRecip, WWX, XWX), s50 cut into three groups
# (actors 1-15, 16-35, 36-50, block-diagonal wave matrices), period matrices with a different mean in every group and period.
# Usage: Rscript dev/saom_rsiena_groups_tvdyad.R <outdir> [cond 0/1] [seeds] [effect: X XRecip WWX XWX ...]
# ML=1: maximum likelihood (siena07 maxlike = TRUE, n3 = 1000), the file name then has _ml before the extension
# Writes <outdir>/saom_groups_tvdyad_w1..w3.csv, _actors.csv (group), _dv1.csv _dv2.csv (50 x 50, block-diagonal, the matrices of periods 1 and 2) and rsiena_<effect>_cond<c>.csv
# (estimates per seed) and targets_<effect>.csv (siena07 targets of the first seed's data, the sum over all periods of all groups)
library(RSiena)
args <- commandArgs(TRUE)
out <- args[1]; cond <- if (length(args) >= 2) as.logical(as.integer(args[2])) else FALSE
nseed <- if (length(args) >= 3) as.integer(args[3]) else 3
ef <- if (length(args) >= 4) args[4] else 'X'
dir.create(out, showWarnings = FALSE, recursive = TRUE)
grp <- c(rep(1, 15), rep(2, 20), rep(3, 15))
same <- outer(grp, grp, "==")
blk <- function(m) { m[!same] <- 0; m }
waves <- lapply(list(s501, s502, s503), blk)
set.seed(7)
mk <- function(shift) { m <- matrix(0, 50, 50)
  for (h in 1:3) { i <- which(grp == h); m[i, i] <- matrix(sample(0:2, length(i)^2, replace = TRUE, prob = c(0.6 - 0.1 * shift[h], 0.25, 0.15 + 0.1 * shift[h])), length(i)) }
  diag(m) <- 0; m }
D <- list(mk(c(0, 1, 2)), mk(c(2, 0, 1)))
for (w in 1:3) write.table(waves[[w]], file.path(out, paste0("saom_groups_tvdyad_w", w, ".csv")), row.names = FALSE, col.names = FALSE, sep = ",")
for (p in 1:2) write.table(D[[p]], file.path(out, paste0("saom_groups_tvdyad_dv", p, ".csv")), row.names = FALSE, col.names = FALSE, sep = ",")
write.csv(data.frame(group = grp), file.path(out, "saom_groups_tvdyad_actors.csv"), row.names = FALSE)
mkg <- function(g) { i <- which(grp == g)
  net <- sienaDependent(array(unlist(lapply(1:3, function(w) waves[[w]][i, i])), dim = c(length(i), length(i), 3)), allowOnly = FALSE)
  dv <- varDyadCovar(array(unlist(lapply(1:2, function(p) D[[p]][i, i])), dim = c(length(i), length(i), 2)))
  sienaDataCreate(net, dv) }
gd <- sienaGroupCreate(lapply(1:3, mkg))
eff <- getEffects(gd)
eff <- includeEffects(eff, recip, transTrip)
eff <- eval(parse(text = sprintf("includeEffects(eff, %s, interaction1 = 'dv')", ef)))
res <- NULL; tg <- NULL
for (s in 1:nseed) {
  alg <- if (Sys.getenv('ML') == '1') sienaAlgorithmCreate(projname = NULL, maxlike = TRUE, seed = s, n3 = 1000, nsub = 4, mult = 5)
         else sienaAlgorithmCreate(projname = NULL, cond = cond, seed = s, n3 = 2000, nsub = 4, firstg = 0.2)
  a <- siena07(alg, data = gd, effects = eff, batch = TRUE, verbose = FALSE, silent = TRUE, returnDeps = FALSE)
  e <- a$effects[a$effects$include, ]
  th <- data.frame(seed = s, name = e$effectName, theta = a$theta, se = sqrt(diag(a$covtheta)))
  res <- rbind(res, th)
  if (s == 1) tg <- data.frame(name = e$effectName, target = a$targets)
}
write.csv(res, file.path(out, sprintf("saom_groups_tvdyad_rsiena_%s_%s.csv", ef, if (Sys.getenv("ML") == "1") "ml" else paste0("cond", as.integer(cond)))), row.names = FALSE)
if (Sys.getenv('ML') != '1') write.csv(tg, file.path(out, sprintf("saom_groups_tvdyad_targets_%s%s.csv", ef, if (Sys.getenv("ML") == "1") "_ml" else "")), row.names = FALSE)
print(aggregate(cbind(theta, se) ~ name, res, mean)); print(tg)
