# Reference BIC of latentnet (bic.ergmm) for the valued families and the bilinear model, for the validation of estat bic.
# Run from the root of the repository after dev/ref_latentnet.R (it reads the value matrices <name>_y.csv written there):  Rscript dev/ref_latentnet_bic_fam.R
suppressMessages({library(latentnet); library(network)})
out <- "dev/ref"; ctl <- ergmm.control(burnin = 20000, sample.size = 4000, interval = 20)
rd <- function(f) as.matrix(read.csv(file.path(out, f)))
done <- function(name, f, net) {
  b <- suppressMessages(bic.ergmm(f)); b0 <- suppressMessages(bic.ergmm(f, eff.obs = "dyads"))
  write.csv(data.frame(Y = b$Y, Z = b$Z, sender = b$sender, receiver = b$receiver, overall = b$overall, overall_dyads = b0$overall, p = f$model$p, edges = network.edgecount(net)),
            file.path(out, paste0(name, "_bic.csv")), row.names = FALSE)
  write.csv(f$mkl$Z, file.path(out, paste0(name, "_bicZ.csv")), row.names = FALSE)
  mp <- list(beta = f$mkl$beta); for (e in c("sender", "receiver", "sociality")) if (!is.null(f$mkl[[e]])) mp[[e]] <- f$mkl[[e]]
  mx <- max(lengths(mp)); write.csv(as.data.frame(lapply(mp, function(v) c(v, rep(NA, mx - length(v))))), file.path(out, paste0(name, "_bicpar.csv")), row.names = FALSE)
  cat(name, unlist(b), "p =", f$model$p, "edges =", network.edgecount(net), "\n")
}
fam1 <- function(name, dir, formula_str, family, fam.par = NULL, seed, hasx = FALSE) {
  Y <- rd(paste0(name, "_y.csv")); net <- network(Y, directed = dir, matrix.type = "adjacency", ignore.eval = FALSE, names.eval = "w")
  if (hasx) set.vertex.attribute(net, "x", rd(paste0(name, "_x.csv"))[, 1])
  set.seed(seed); f <- ergmm(as.formula(formula_str), response = "w", family = family, fam.par = fam.par, control = ctl); done(name, f, net)
}
fam1("pois30", TRUE, 'net ~ euclidean(d = 2) + absdiff("x")', "Poisson", seed = 101, hasx = TRUE)
fam1("pois30s", FALSE, 'net ~ euclidean(d = 2) + rsociality', "Poisson", seed = 111)
fam1("bin30", TRUE, 'net ~ euclidean(d = 2) + rsender + rreceiver + absdiff("x")', "binomial", fam.par = list(trials = 6), seed = 121, hasx = TRUE)
fam1("bin25m", FALSE, 'net ~ euclidean(d = 2)', "binomial", fam.par = list(trials = rd("bin25m_tr.csv")), seed = 131)
fam1("gau30", TRUE, 'net ~ euclidean(d = 2) + absdiff("x")', "normal", fam.par = list(prior.var = 1, prior.var.df = 3), seed = 141, hasx = TRUE)
fam1("gau30s", FALSE, 'net ~ euclidean(d = 2) + rsociality', "normal", fam.par = list(prior.var = 0.5, prior.var.df = 4), seed = 151)
# bilinear, undirected, n = 40 (same data as bil40 in dev/ref_latentnet.R)
set.seed(23); n <- 40; z <- matrix(rnorm(n * 2, 0, 1), n, 2)
eta <- 0.2 + z %*% t(z) * 0.5; A <- matrix(rbinom(n * n, 1, plogis(eta)), n, n); A[lower.tri(A, TRUE)] <- 0; A <- A + t(A)
netd <- network(A, directed = FALSE); set.seed(61); f <- ergmm(netd ~ bilinear(d = 2), control = ctl); done("bil40", f, netd)
