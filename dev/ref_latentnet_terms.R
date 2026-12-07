# Design matrices of the ergm covariate terms as latentnet 2.12.0 builds them (ergmMPLE(output = "array")$predictor, NA set to 0, the upper triangle copied to the
# lower for an undirected network), for test_nwlsm_terms. One csv per case (dev/ref/terms_<case>.csv: one column per coefficient named as latentnet names it, one row per dyad
# (i, j), j fastest), the node variables (dev/ref/terms_nodes_dir.csv, terms_nodes_und.csv), the networks and the matrices.
# Run from the repository root: Rscript dev/ref_latentnet_terms.R
suppressMessages({library(latentnet); library(network); library(ergm)})
out <- "dev/ref"
set.seed(2026); n <- 14
mk <- function(dir) {
  A <- matrix(rbinom(n * n, 1, 0.3), n, n); diag(A) <- 0
  if (!dir) { A[lower.tri(A, TRUE)] <- 0; A <- A + t(A) }
  nt <- network(A, directed = dir)
  nt %v% "num" <- sample(c(0.5, 1, 1.5, 2, 3.5, 4), n, TRUE)
  nt %v% "fac" <- sample(c("a", "b", "c"), n, TRUE)
  nt %v% "grp" <- sample(c(0, 1), n, TRUE)
  nt
}
nets <- list(dir = mk(TRUE), und = mk(FALSE))
M3 <- matrix(c(1, 2, 3, 4, 5, 6, 7, 8, 9), 3, 3) + 0.5
mm <- matrix(round(rnorm(n * n), 2), n, n)
refd <- network(matrix(rbinom(n * n, 1, 0.5), n, n) * (1 - diag(n)), directed = TRUE)
refu <- local({ B <- matrix(rbinom(n * n, 1, 0.5), n, n); B[lower.tri(B, TRUE)] <- 0; network(B + t(B), directed = FALSE) })
for (k in names(nets)) {
  nt <- nets[[k]]
  el <- as.matrix(nt, matrix.type = "edgelist"); write.csv(data.frame(from = el[, 1], to = el[, 2]), file.path(out, paste0("terms_net_", k, ".csv")), row.names = FALSE)
  write.csv(data.frame(num = nt %v% "num", fac = nt %v% "fac", grp = nt %v% "grp"), file.path(out, paste0("terms_nodes_", k, ".csv")), row.names = FALSE)
}
write.csv(M3, file.path(out, "terms_M3.csv"), row.names = FALSE); write.csv(mm, file.path(out, "terms_mm.csv"), row.names = FALSE)
for (k in c("d", "u")) { r <- if (k == "d") refd else refu; el <- as.matrix(r, matrix.type = "edgelist"); write.csv(data.frame(from = el[, 1], to = el[, 2]), file.path(out, paste0("terms_ref", k, ".csv")), row.names = FALSE) }
# case, network, R term (as in the formula), Stata options, rename (latentnet name prefix -> nwlsm prefix)
cs <- rbind(
 c("nf",      "dir", 'nodefactor("fac")',                                  "nodefactor(fac)", ""),
 c("nif",     "dir", 'nodeifactor("fac")',                                 "nodeifactor(fac)", ""),
 c("nof",     "dir", 'nodeofactor("fac")',                                 "nodeofactor(fac)", ""),
 c("nfnum",   "dir", 'nodefactor("num")',                                  "nodefactor(num)", ""),
 c("nflev",   "dir", 'nodefactor("fac", levels = c("c", "a"))',            "nodefactor(fac) levels(fac: c a)", ""),
 c("nfall",   "dir", 'nodefactor("fac", levels = NULL)',                   "nodefactor(fac) levels(fac: a b c)", ""),
 c("nmd",     "dir", 'nodematch("fac", diff = TRUE)',                      "nodematchdiff(fac)", ""),
 c("nmdlev",  "dir", 'nodematch("fac", diff = TRUE, levels = c("b", "c"))', "nodematchdiff(fac) levels(fac: b c)", ""),
 c("nmlev",   "dir", 'nodematch("fac", levels = c("a", "b"))',             "nodematch(fac) levels(fac: a b)", ""),
 c("nmkeep",  "dir", 'nodematch("fac", levels = 2:3)',                     "nodematch(fac) keep(fac: 2 3)", ""),
 c("nmnum",   "dir", 'nodematch("grp")',                                   "nodematch(grp)", ""),
 c("pow2",    "dir", 'absdiff("num", pow = 2)',                            "absdiff(num) abspow(2)", ""),
 c("pow05",   "dir", 'absdiff("num", pow = 0.5)',                          "absdiff(num) abspow(0.5)", ""),
 c("adc",     "dir", 'absdiffcat("num")',                                  "absdiffcat(num)", ""),
 c("adckeep", "dir", 'absdiffcat("num", levels = c(1, 3))',                "absdiffcat(num) keep(num: 1 3)", ""),
 c("attr",    "dir", 'attrcov("fac", M3)',                                 "attrcov(fac M3)", ""),
 c("diff",    "dir", 'diff("num")',                                        "diff(num)", ""),
 c("diffht",  "dir", 'diff("num", dir = "h-t")',                           "diff(num) diffdir(h-t)", ""),
 c("diffabs", "dir", 'diff("num", sign.action = "abs")',                   "diff(num) diffsign(abs)", ""),
 c("diffpos", "dir", 'diff("num", sign.action = "posonly")',               "diff(num) diffsign(posonly)", ""),
 c("diffneg", "dir", 'diff("num", sign.action = "negonly")',               "diff(num) diffsign(negonly)", ""),
 c("small",   "dir", 'smalldiff("num", 1.5)',                              "smalldiff(num) smallcutoff(1.5)", ""),
 c("small0",  "dir", 'smalldiff("num", 0)',                                "smalldiff(num) smallcutoff(0)", ""),
 c("mix",     "dir", 'nodemix("fac")',                                     "nodemix(fac)", ""),
 c("mixlev",  "dir", 'nodemix("fac", levels = c("a", "b"))',               "nodemix(fac) levels(fac: a b)", ""),
 c("mixall",  "dir", 'nodemix("grp")',                                     "nodemix(grp)", ""),
 c("ham",     "dir", 'hamming(refd)',                                      "hamming(refd)", ""),
 c("many",    "dir", 'nodefactor("fac") + nodematch("fac", diff = TRUE) + absdiff("num") + diff("num") + nodemix("fac")', "nodefactor(fac) nodematchdiff(fac) absdiff(num) diff(num) nodemix(fac)", ""),
 c("sc",      "dir", 'sendercov("fac")',                                   "nodeofactor(fac)", "sendercov=nodeofactor"),
 c("rc",      "dir", 'receivercov("fac")',                                 "nodeifactor(fac)", "receivercov=nodeifactor"),
 c("scc",     "dir", 'socialitycov("fac")',                                "nodefactor(fac)", "socialitycov=nodefactor"),
 c("scn",     "dir", 'sendercov("num", force.factor = TRUE)',              "nodeofactor(num)", "sendercov=nodeofactor"),
 c("rcn",     "dir", 'receivercov("num", force.factor = TRUE)',            "nodeifactor(num)", "receivercov=nodeifactor"),
 c("scu",     "und", 'socialitycov("fac")',                                "nodefactor(fac)", "socialitycov=nodefactor"),
 c("unf",     "und", 'nodefactor("fac")',                                  "nodefactor(fac)", ""),
 c("unfnum",  "und", 'nodefactor("num")',                                  "nodefactor(num)", ""),
 c("unmd",    "und", 'nodematch("fac", diff = TRUE)',                      "nodematchdiff(fac)", ""),
 c("unmlev",  "und", 'nodematch("fac", levels = c("a", "c"))',             "nodematch(fac) levels(fac: a c)", ""),
 c("upow",    "und", 'absdiff("num", pow = 2)',                            "absdiff(num) abspow(2)", ""),
 c("uadc",    "und", 'absdiffcat("num")',                                  "absdiffcat(num)", ""),
 c("uattr",   "und", 'attrcov("fac", M3)',                                 "attrcov(fac M3)", ""),
 c("udiff",   "und", 'diff("num")',                                        "diff(num)", ""),
 c("usmall",  "und", 'smalldiff("num", 1)',                                "smalldiff(num) smallcutoff(1)", ""),
 c("umix",    "und", 'nodemix("fac")',                                     "nodemix(fac)", ""),
 c("umixlev", "und", 'nodemix("fac", levels = c("b", "c"))',               "nodemix(fac) levels(fac: b c)", ""),
 c("uham",    "und", 'hamming(refu)',                                      "hamming(refu)", ""),
 c("udyad",   "und", 'dyadcov(mm)',                                        "dyadcov(mm)", ""))
colnames(cs) <- c("case", "net", "rterm", "stata", "rename")
write.csv(cs, file.path(out, "terms_cases.csv"), row.names = FALSE)
for (i in seq_len(nrow(cs))) {
  nt <- nets[[cs[i, "net"]]]
  f <- as.formula(paste("nt ~ euclidean(d = 2) +", cs[i, "rterm"]))
  m <- suppressWarnings(latentnet:::ergmm.get.model(f, response = NULL, family = "Bernoulli", fam.par = NULL, prior = ergmm.prior()))
  cn <- m$model$coef.names; keep <- cn != "(Intercept)"
  X <- sapply(m$model$X[keep], function(x) as.numeric(as.vector(t(x))))
  colnames(X) <- cn[keep]
  Xs <- apply(X, 2, function(v) format(v, digits = 17, trim = TRUE, scientific = FALSE))
  if (is.null(dim(Xs))) Xs <- matrix(Xs, ncol = ncol(X), dimnames = list(NULL, colnames(X)))
  write.table(Xs, file.path(out, paste0("terms_", cs[i, "case"], ".csv")), row.names = FALSE, sep = ",", quote = FALSE)
  cat(cs[i, "case"], ":", cn[keep], "\n")
}
# ergm refuses a node attribute with missing values (the Stata call must refuse it too)
nt <- nets$dir; nt %v% "m" <- c(NA, rep(1, n - 1))
msg <- tryCatch({ ergmMPLE(nt ~ nodefactor("m"), output = "array"); "no error" }, error = function(e) conditionMessage(e))
writeLines(msg, file.path(out, "terms_missing_error.txt")); cat(msg, "\n")
