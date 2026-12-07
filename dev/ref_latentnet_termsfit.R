# Two fits with the new covariate terms against latentnet (test_nwlsm_terms_fit): a directed and an undirected network of 40 actors from a latent space model with node effects;
# ergmm with three chains each. Run from the repository root: Rscript dev/ref_latentnet_termsfit.R
suppressMessages({library(latentnet); library(network)})
out <- "dev/ref"
ctl <- ergmm.control(burnin = 20000, sample.size = 4000, interval = 20)
set.seed(4141); n <- 40
fac <- sample(c("a", "b", "c"), n, TRUE); num <- round(runif(n, 0, 4), 1)
Z <- matrix(rnorm(n * 2, 0, 1.2), n, 2); D <- as.matrix(dist(Z))
f1 <- outer(fac == "b", rep(1, n)) * 0.6 + outer(fac == "c", rep(1, n)) * (-0.5)          # sender level effects
same <- outer(fac, fac, "==") * 1
eta <- 0.3 + f1 + 0.9 * same - 0.15 * abs(outer(num, num, "-"))^2 + 0.2 * outer(num, num, "-") - D
Y <- matrix(rbinom(n * n, 1, plogis(eta)), n, n); diag(Y) <- 0
nd <- network(Y, directed = TRUE); nd %v% "fac" <- fac; nd %v% "num" <- num
U <- Y; U[lower.tri(U, TRUE)] <- 0; U <- U + t(U)
etau <- 0.2 + 0.5 * (outer(fac == "b", rep(1, n)) + t(outer(fac == "b", rep(1, n)))) + 0.8 * same - 0.4 * (abs(outer(num, num, "-")) <= 1) - D
Yu <- matrix(rbinom(n * n, 1, plogis(etau)), n, n); Yu[lower.tri(Yu, TRUE)] <- 0; Yu <- Yu + t(Yu)
nu <- network(Yu, directed = FALSE); nu %v% "fac" <- fac; nu %v% "num" <- num
for (k in c("d", "u")) { nt <- if (k == "d") nd else nu; el <- as.matrix(nt, matrix.type = "edgelist"); write.csv(data.frame(from = el[, 1], to = el[, 2]), file.path(out, paste0("termsfit_net_", k, ".csv")), row.names = FALSE) }
write.csv(data.frame(fac = fac, num = num), file.path(out, "termsfit_nodes.csv"), row.names = FALSE)
cases <- list(d = quote(nd ~ euclidean(d = 2) + nodeofactor("fac") + nodematch("fac", diff = TRUE) + absdiff("num", pow = 2) + diff("num")),
              u = quote(nu ~ euclidean(d = 2) + nodefactor("fac") + nodematch("fac") + smalldiff("num", 1)))
rows <- NULL
for (cn in names(cases)) for (ch in 1:3) {
  set.seed(500 + ch + 10 * match(cn, names(cases))); f <- ergmm(eval(cases[[cn]]), control = ctl)
  b <- f$sample$beta
  rows <- rbind(rows, data.frame(case = cn, chain = ch, name = f$model$coef.names, mean = colMeans(b), sd = apply(b, 2, sd)),
                data.frame(case = cn, chain = ch, name = "llk", mean = mean(f$sample$lpY), sd = sd(f$sample$lpY)))
}
write.csv(rows, file.path(out, "termsfit_latentnet.csv"), row.names = FALSE)
print(aggregate(mean ~ case + name, rows, mean))
