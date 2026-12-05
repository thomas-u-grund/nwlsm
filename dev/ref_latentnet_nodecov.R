# Reference for nwlsm nodecov/nodeocov/nodeicov/nodematch: latentnet ergmm with the ergm terms of the same names. Run: Rscript dev/ref_latentnet_nodecov.R
suppressMessages({library(latentnet); library(network)})
out <- "dev/ref"; ctl <- ergmm.control(burnin = 20000, sample.size = 4000, interval = 20)
set.seed(11); n <- 30; z <- matrix(rnorm(n * 2), n, 2); x <- rnorm(n); g <- rbinom(n, 1, .4)
D <- as.matrix(dist(z))
mk <- function(dir) {
  eta <- 0.5 + 0.6 * outer(x, rep(1, n)) - 0.5 * outer(rep(1, n), x) + 0.8 * outer(g, g, "==") - D
  if (!dir) eta <- 0.5 + 0.4 * outer(x, x, "+") + 0.8 * outer(g, g, "==") - D
  A <- matrix(rbinom(n * n, 1, plogis(eta)), n, n); diag(A) <- 0
  if (!dir) { A[lower.tri(A, TRUE)] <- 0; A <- A + t(A) }
  net <- network(A, directed = dir); set.vertex.attribute(net, "x", x); set.vertex.attribute(net, "g", g); net
}
save <- function(name, f, net) {
  el <- as.matrix(net, matrix.type = "edgelist"); write.csv(data.frame(from = el[, 1], to = el[, 2]), file.path(out, paste0(name, "_edges.csv")), row.names = FALSE)
  b <- f$sample$beta; write.csv(data.frame(mean = colMeans(b), sd = apply(b, 2, sd)), file.path(out, paste0(name, "_beta.csv")))
}
set.seed(12); nd <- mk(TRUE); f <- ergmm(nd ~ euclidean(d = 2) + nodeocov("x") + nodeicov("x") + nodematch("g"), control = ctl); save("ncov_dir", f, nd)
set.seed(13); nu <- mk(FALSE); f <- ergmm(nu ~ euclidean(d = 2) + nodecov("x") + nodematch("g"), control = ctl); save("ncov_und", f, nu)
write.csv(data.frame(x = x, g = g), file.path(out, "ncov_x.csv"), row.names = FALSE)
print(read.csv(file.path(out, "ncov_dir_beta.csv"))); print(read.csv(file.path(out, "ncov_und_beta.csv")))
