# Planted network with 8 clusters (n = 120) and the classification of latentnet 2.12.0 (euclidean(d = 2, G = 8)) for test_nwlsm_clusters_g8.
# Run from the repository root: Rscript dev/ref_latentnet_g8.R
suppressMessages({library(latentnet); library(network)})
out <- "dev/ref"
set.seed(8008); n <- 120; G <- 8; truth <- rep(1:G, each = n / G)
ang <- 2 * pi * (0:(G - 1)) / G; ctr <- 7 * cbind(cos(ang), sin(ang))
z <- ctr[truth, ] + matrix(rnorm(n * 2, 0, 0.6), n, 2)
eta <- 3 - as.matrix(dist(z)); A <- matrix(rbinom(n * n, 1, plogis(eta)), n, n); A[lower.tri(A, TRUE)] <- 0; A <- A + t(A)
net <- network(A, directed = FALSE)
el <- as.matrix(net, matrix.type = "edgelist"); write.csv(data.frame(from = el[, 1], to = el[, 2]), file.path(out, "g8_edges.csv"), row.names = FALSE)
write.csv(data.frame(truth = truth), file.path(out, "g8_truth.csv"), row.names = FALSE)
ari <- function(a, b) { t <- table(a, b); n <- sum(t); sij <- sum(choose(t, 2)); sa <- sum(choose(rowSums(t), 2)); sb <- sum(choose(colSums(t), 2)); ex <- sa * sb / choose(n, 2); (sij - ex) / ((sa + sb) / 2 - ex) }
res <- NULL
for (s in 1:3) {
  set.seed(80 + s); f <- ergmm(net ~ euclidean(d = 2, G = G), control = ergmm.control(burnin = 20000, sample.size = 4000, interval = 20))
  # classification: hierarchical clustering (average linkage, 8 groups) of the co-membership frequencies over the draws, which is free of label switching
  Kd <- f$sample$Z.K; co <- matrix(0, n, n)
  for (r in seq(1, nrow(Kd), by = 4)) co <- co + outer(Kd[r, ], Kd[r, ], "==")
  co <- co / length(seq(1, nrow(Kd), by = 4)); cls <- cutree(hclust(as.dist(1 - co), "average"), G)
  res <- rbind(res, data.frame(seed = s, ari_truth_mkl = ari(truth, cls), intercept = mean(f$sample$beta[, 1]), llk = mean(f$sample$lpY)))
  if (s == 1) write.csv(data.frame(class = cls), file.path(out, "g8_class.csv"), row.names = FALSE)
  write.csv(res, file.path(out, "g8_latentnet.csv"), row.names = FALSE)
}
print(res)
