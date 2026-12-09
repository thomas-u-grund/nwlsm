# Two fits with the further terms against latentnet (test_nwlsm_terms2_fit): a directed and an undirected network of 40 actors; ergmm with three chains each.
# Run from the repository root: Rscript dev/ref_latentnet_termsfit2.R
suppressMessages({library(latentnet); library(network)})
out <- "dev/ref"
ctl <- ergmm.control(burnin = 20000, sample.size = 4000, interval = 20)
set.seed(5151); n <- 40
fac <- sample(c("a", "b", "c"), n, TRUE); grp <- sample(c(0, 1), n, TRUE)
Z <- matrix(rnorm(n * 2, 0, 1.2), n, 2); D <- as.matrix(dist(Z))
Mx <- matrix(round(rnorm(n * n), 2), n, n)
eta <- 0.2 + 0.7 * outer(grp == 1, grp == 0, "&") + 0.4 * outer(grp == 1, grp == 1, "&") + 0.5 * Mx - D
Y <- matrix(rbinom(n * n, 1, plogis(eta)), n, n); diag(Y) <- 0
nd <- network(Y, directed = TRUE); nd %v% "fac" <- fac; nd %v% "grp" <- grp
U <- Y; U[lower.tri(U, TRUE)] <- 0; U <- U + t(U)
nu <- network(U, directed = FALSE); nu %v% "fac" <- fac; nu %v% "grp" <- grp
for (k in c("d", "u")) { nt <- if (k == "d") nd else nu; el <- as.matrix(nt, matrix.type = "edgelist"); write.csv(data.frame(from = el[, 1], to = el[, 2]), file.path(out, paste0("termsfit2_net_", k, ".csv")), row.names = FALSE) }
write.csv(data.frame(fac = fac, grp = grp), file.path(out, "termsfit2_nodes.csv"), row.names = FALSE)
write.csv(Mx, file.path(out, "termsfit2_mx.csv"), row.names = FALSE)
cases <- list(d = quote(nd ~ euclidean(d = 2) + asymmetric + dyadcov(Mx) + mm("grp") + sender(nodes = c(2, 3))),
              u = quote(nu ~ euclidean(d = 2) + mm("fac") + sociality(nodes = c(2, 3, 4))))
rows <- NULL
for (cn in names(cases)) for (ch in 1:3) {
  set.seed(700 + ch + 10 * match(cn, names(cases))); f <- ergmm(eval(cases[[cn]]), control = ctl)
  b <- f$sample$beta
  rows <- rbind(rows, data.frame(case = cn, chain = ch, name = f$model$coef.names, mean = colMeans(b), sd = apply(b, 2, sd)),
                data.frame(case = cn, chain = ch, name = "llk", mean = mean(f$sample$lpY), sd = sd(f$sample$lpY)))
}
write.csv(rows, file.path(out, "termsfit2_latentnet.csv"), row.names = FALSE)
print(aggregate(mean ~ case + name, rows, mean))
