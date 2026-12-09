# Design matrices of further ergm / latentnet terms as latentnet 2.12.0 builds them, for test_nwlsm_terms2: the observed-state terms (asymmetric, dyadcov for a directed
# network, b1nodematch, b2nodematch), mm, the fixed sender / receiver / sociality, the two-mode terms (b1cov, b2cov, b1factor, b2factor, b1sociality, b2sociality) and the
# node terms on a two-mode network. For the two-mode network the reference is ergmMPLE() of ergm: latentnet cannot fit covariates of a two-mode network (see below). Same layout as dev/ref_latentnet_terms.R (one csv per case in dev/ref/terms2_<case>.csv: the columns of the term, one row per dyad
# (i, j), j fastest; for an undirected network the upper triangle copied to the lower). The networks and node variables of the one-mode cases are those of terms.R.
# Run from the repository root (after dev/ref_latentnet_terms.R): Rscript dev/ref_latentnet_terms2.R
suppressMessages({library(latentnet); library(network); library(ergm)})
out <- "dev/ref"
n <- 14
mkn <- function(k) {
  el <- read.csv(file.path(out, paste0("terms_net_", k, ".csv"))); nd <- read.csv(file.path(out, paste0("terms_nodes_", k, ".csv")))
  A <- matrix(0, n, n); for (r in seq_len(nrow(el))) { A[el$from[r], el$to[r]] <- 1; if (k == "und") A[el$to[r], el$from[r]] <- 1 }
  nt <- network(A, directed = (k == "dir")); for (v in names(nd)) set.vertex.attribute(nt, v, nd[[v]]); nt
}
nets <- list(dir = mkn("dir"), und = mkn("und"))
# a two-mode network: 6 + 8 actors
set.seed(77); n1 <- 6; n2 <- 8; nb <- n1 + n2
B <- matrix(rbinom(n1 * n2, 1, 0.4), n1, n2)
write.csv(B, file.path(out, "terms2_bip_B.csv"), row.names = FALSE)
bn <- data.frame(num = c(sample(c(1, 2, 3.5, 5), n1, TRUE), sample(c(2, 4, 6.5, 9, 12), n2, TRUE)),
                 fac = c(sample(c("a", "b", "c"), n1, TRUE), sample(c("b", "c", "d"), n2, TRUE)), grp = sample(c(0, 1), nb, TRUE))
write.csv(bn, file.path(out, "terms2_nodes_bip.csv"), row.names = FALSE)
nt <- network(B, bipartite = n1, directed = FALSE); for (v in names(bn)) set.vertex.attribute(nt, v, bn[[v]]); nets$bip <- nt
M3 <- as.matrix(read.csv(file.path(out, "terms_M3.csv"))); mm <- as.matrix(read.csv(file.path(out, "terms_mm.csv")))
# case, network, R term, Stata options
cs <- rbind(
 c("asym",    "dir", 'asymmetric',                                   "asymmetric"),
 c("dycd",    "dir", 'dyadcov(mm)',                                  "dyadcov(mm)"),
 c("mmd",     "dir", 'mm("fac")',                                    "mm(fac)"),
 c("mmdg",    "dir", 'mm("grp")',                                    "mm(grp)"),
 c("fsd",     "dir", 'sender',                                       "fixsender"),
 c("frd",     "dir", 'receiver',                                     "fixreceiver"),
 c("fsdn",    "dir", 'sender(nodes = c(2, 5, 9))',                   "fixsender nodes(2 5 9)"),
 c("frdn",    "dir", 'receiver(nodes = c(1, 3))',                    "fixreceiver nodes(1 3)"),
 c("fsou",    "und", 'sociality',                                    "fixsociality"),
 c("fsoun",   "und", 'sociality(nodes = c(2, 4, 6))',                "fixsociality nodes(2 4 6)"),
 c("mmu",     "und", 'mm("fac")',                                    "mm(fac)"),
 c("mmug",    "und", 'mm("grp")',                                    "mm(grp)"),
 c("b1c",     "bip", 'b1cov("num")',                                 "b1cov(num)"),
 c("b2c",     "bip", 'b2cov("num")',                                 "b2cov(num)"),
 c("b1f",     "bip", 'b1factor("fac")',                              "b1factor(fac)"),
 c("b2f",     "bip", 'b2factor("fac")',                              "b2factor(fac)"),
 c("b1fn",    "bip", 'b1factor("num")',                              "b1factor(num)"),
 c("b1flev",  "bip", 'b1factor("fac", levels = c("a", "c"))',        "b1factor(fac) levels(fac: a c)"),
 c("b2fall",  "bip", 'b2factor("fac", levels = NULL)',               "b2factor(fac) levels(fac: b c d)"),
 c("b1m",     "bip", 'b1nodematch("grp")',                           "b1nodematch(grp)"),
 c("b2m",     "bip", 'b2nodematch("grp")',                           "b2nodematch(grp)"),
 c("b1md",    "bip", 'b1nodematch("fac", diff = TRUE)',              "b1nodematchdiff(fac)"),
 c("b2md",    "bip", 'b2nodematch("fac", diff = TRUE)',              "b2nodematchdiff(fac)"),
 c("b1mlev",  "bip", 'b1nodematch("fac", levels = c("a", "b"))',     "b1nodematch(fac) levels(fac: a b)"),
 c("b1so",    "bip", 'b1sociality',                                  "b1sociality"),
 c("b2so",    "bip", 'b2sociality',                                  "b2sociality"),
 c("b1son",   "bip", 'b1sociality(nodes = c(2, 3, 6))',              "b1sociality nodes(2 3 6)"),
 c("b2son",   "bip", 'b2sociality(nodes = c(2, 3, 8))',              "b2sociality nodes(2 3 8)"),
 c("bnc",     "bip", 'nodecov("num")',                               "nodecov(num)"),
 c("bnf",     "bip", 'nodefactor("fac")',                            "nodefactor(fac)"),
 c("bnm",     "bip", 'nodematch("grp")',                             "nodematch(grp)"),
 c("bnmd",    "bip", 'nodematch("fac", diff = TRUE)',                "nodematchdiff(fac)"),
 c("bad",     "bip", 'absdiff("num")',                               "absdiff(num)"),
 c("badp",    "bip", 'absdiff("num", pow = 2)',                      "absdiff(num) abspow(2)"),
 c("badc",    "bip", 'absdiffcat("num")',                            "absdiffcat(num)"),
 c("bdf",     "bip", 'diff("num")',                                  "diff(num)"),
 c("bdfa",    "bip", 'diff("num", sign.action = "abs")',             "diff(num) diffsign(abs)"),
 c("bsm",     "bip", 'smalldiff("num", 3)',                          "smalldiff(num) smallcutoff(3)"))
colnames(cs) <- c("case", "net", "rterm", "stata")
write.csv(cs, file.path(out, "terms2_cases.csv"), row.names = FALSE)
for (i in seq_len(nrow(cs))) {
  nt <- nets[[cs[i, "net"]]]
  f <- as.formula(paste("nt ~ euclidean(d = 2) +", cs[i, "rterm"]))
  if (cs[i, "net"] == "bip") {
    # latentnet 2.12.0 corrupts the covariates of a two-mode network (the lower triangle of the n1 x n2 matrix is overwritten by its transpose before the matrix is
    # augmented; ergmm() then stops with NA/NaN/Inf in the foreign call), so the reference is the design of ergm itself, ergmMPLE(), placed in both triangles
    P <- suppressWarnings(ergmMPLE(as.formula(paste("nt ~", cs[i, "rterm"])), output = "array")$predictor)
    cn <- dimnames(P)[[3]]; keep <- rep(TRUE, length(cn))
    X <- sapply(seq_along(cn), function(k) { x <- matrix(0, nb, nb); x[1:n1, (n1 + 1):nb] <- P[, , k]; x[(n1 + 1):nb, 1:n1] <- t(P[, , k]); as.numeric(as.vector(t(x))) })
    colnames(X) <- cn
  } else {
  m <- suppressWarnings(latentnet:::ergmm.get.model(f, response = NULL, family = "Bernoulli", fam.par = NULL, prior = ergmm.prior()))
  cn <- m$model$coef.names; keep <- cn != "(Intercept)"
  X <- sapply(m$model$X[keep], function(x) as.numeric(as.vector(t(x))))
  colnames(X) <- cn[keep]
  }
  Xs <- apply(X, 2, function(v) format(v, digits = 17, trim = TRUE, scientific = FALSE))
  Xs[Xs == "NA"] <- "0"   # cells that are not dyads (within a mode, the diagonal) are not compared
  if (is.null(dim(Xs))) Xs <- matrix(Xs, ncol = ncol(X), dimnames = list(NULL, colnames(X)))
  colnames(Xs) <- gsub("[^A-Za-z0-9_]", "_", colnames(Xs))   # the names as nwlsm writes them
  write.table(Xs, file.path(out, paste0("terms2_", cs[i, "case"], ".csv")), row.names = FALSE, sep = ",", quote = FALSE)
  cat(cs[i, "case"], ":", dim(X), ":", cn[keep], "\n")
}
