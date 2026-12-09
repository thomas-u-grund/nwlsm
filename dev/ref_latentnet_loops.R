# Fits with self-loops against latentnet (test_nwlsm_loops): networks of 36 actors with self-loops, ergmm with three chains each. Terms: loops, loopcov, loopfactor, and the
# covariate terms that have values on the diagonal (sendercov, receivercov, socialitycov, latentcov), with and without sender / receiver / sociality effects and the bilinear term.
# Run from the repository root: Rscript dev/ref_latentnet_loops.R [case]   (without an argument all four cases; the cases d, u, b, e can run as separate processes, each writing
# dev/ref/loops_latentnet_<case>.csv; the last line concatenates the files that exist into loops_latentnet.csv, so run it once more with the argument none after the processes)
suppressMessages({library(latentnet); library(network)})
out <- "dev/ref"
ctl <- ergmm.control(burnin = 20000, sample.size = 4000, interval = 20)
set.seed(6161); n <- 36
fac <- sample(c("a", "b", "c"), n, TRUE); x <- round(rnorm(n), 2); z <- round(runif(n, 0, 3), 1)
Z <- matrix(rnorm(n * 2, 0, 1.1), n, 2); D <- as.matrix(dist(Z))
Mx <- matrix(round(rnorm(n * n), 2), n, n)
se <- rnorm(n, 0, 0.5); re <- rnorm(n, 0, 0.5)
eta <- 0.1 + 0.5 * outer(x, rep(1, n)) + 0.2 * outer(rep(1, n), z) + 0.3 * Mx - D + outer(se, re, "+")
eta <- eta + diag(0.8 + 0.6 * x - 0.7 * (fac == "b"), n, n)           # the loops: their own intercept, a covariate and a factor
Y <- matrix(rbinom(n * n, 1, plogis(eta)), n, n)
nd <- network(Y, directed = TRUE, loops = TRUE)
U <- Y; U[lower.tri(U)] <- 0; U <- U + t(U) - diag(diag(Y), n, n)
eta2 <- 0.2 + 0.4 * outer(x, x, "+") + 0.25 * Mx - D; eta2 <- eta2 + diag(0.9 - 0.5 * (fac == "c"), n, n)
Y2 <- matrix(rbinom(n * n, 1, plogis(eta2)), n, n); Y2[lower.tri(Y2)] <- 0; Y2 <- Y2 + t(Y2) - diag(diag(Y2), n, n)
nu <- network(Y2, directed = FALSE, loops = TRUE)
Mxu <- Mx; Mxu[lower.tri(Mxu)] <- t(Mxu)[lower.tri(Mxu)]
for (g in c("nd", "nu")) { nt <- get(g); nt %v% "fac" <- fac; nt %v% "x" <- x; nt %v% "z" <- z; assign(g, nt) }
for (k in c("d", "u")) { nt <- if (k == "d") nd else nu; el <- as.matrix(nt, matrix.type = "edgelist"); write.csv(data.frame(from = el[, 1], to = el[, 2]), file.path(out, paste0("loops_net_", k, ".csv")), row.names = FALSE) }
write.csv(data.frame(fac = fac, x = x, z = z), file.path(out, "loops_nodes.csv"), row.names = FALSE)
write.csv(Mx, file.path(out, "loops_mx.csv"), row.names = FALSE); write.csv(Mxu, file.path(out, "loops_mxu.csv"), row.names = FALSE)
cases <- list(
  d = quote(nd ~ euclidean(d = 2) + loops + loopcov("x") + sendercov("x") + receivercov("z") + latentcov(Mx)),
  u = quote(nu ~ euclidean(d = 2) + loops + loopfactor("fac") + socialitycov("x")),
  # the bilinear term with self-loops (bilinear(d = 2) + loops + loopcov("x")) did not finish in ergmm in 10 minutes of CPU; it is covered by test_nwlsm_check_loops
  e = quote(nd ~ euclidean2(d = 2) + loops + socialitycov("fac")))
arg <- commandArgs(TRUE); todo <- if (length(arg)) arg else names(cases)
for (cn in todo) { rows <- NULL; for (ch in 1:3) {
  set.seed(900 + ch + 10 * match(cn, names(cases))); f <- ergmm(eval(cases[[cn]]), control = if (cn == "b") ergmm.control(burnin = 8000, sample.size = 2000, interval = 10) else ctl)
  b <- f$sample$beta
  rows <- rbind(rows, data.frame(case = cn, chain = ch, name = f$model$coef.names, mean = colMeans(b), sd = apply(b, 2, sd)),
                data.frame(case = cn, chain = ch, name = "llk", mean = mean(f$sample$lpY), sd = sd(f$sample$lpY)))
}
write.csv(rows, file.path(out, paste0("loops_latentnet_", cn, ".csv")), row.names = FALSE); print(aggregate(mean ~ case + name, rows, mean)) }
write.csv(do.call(rbind, lapply(names(cases), function(k) if (file.exists(file.path(out, paste0("loops_latentnet_", k, ".csv")))) read.csv(file.path(out, paste0("loops_latentnet_", k, ".csv"))))), file.path(out, "loops_latentnet.csv"), row.names = FALSE)
