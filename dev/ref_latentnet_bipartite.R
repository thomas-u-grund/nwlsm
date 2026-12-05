# Reference for the two-mode latent space model of nwlsm: latentnet ergmm on a bipartite network (all actors of both modes get a position; the dyads within a mode
# do not exist). latentnet does not accept edge covariates for a bipartite network, so the reference is the model with an intercept.
# Run: Rscript dev/ref_latentnet_bipartite.R   Writes dev/ref/bip_*.csv
suppressMessages({library(latentnet); library(network)})
out <- "dev/ref"; ctl <- ergmm.control(burnin = 20000, sample.size = 4000, interval = 20)
set.seed(31); n1 <- 14; n2 <- 10; n <- n1 + n2
z <- matrix(rnorm(n * 2), n, 2); D <- as.matrix(dist(z))[1:n1, (n1 + 1):n]
B <- matrix(rbinom(n1 * n2, 1, plogis(1.2 - D)), n1, n2)
write.csv(B, file.path(out, "bip_B.csv"), row.names = FALSE)
net <- network(B, bipartite = n1, directed = FALSE)
set.seed(32); f <- ergmm(net ~ euclidean(d = 2), control = ctl)
b <- f$sample$beta; write.csv(data.frame(mean = colMeans(b), sd = apply(b, 2, sd)), file.path(out, "bip_beta.csv"))
write.csv(f$mkl$Z, file.path(out, "bip_mklZ.csv"), row.names = FALSE)
bb <- suppressMessages(bic.ergmm(f)); bd <- suppressMessages(bic.ergmm(f, eff.obs = "dyads"))
write.csv(data.frame(y = bb$Y, z = bb$Z, sender = 0, receiver = 0, overall = bb$overall, overall_dyads = bd$overall, p = f$model$p, edges = network.edgecount(net), dyads = network.dyadcount(net)), file.path(out, "bip_bic.csv"), row.names = FALSE)
D2 <- matrix(0, n, n); for (s in seq_len(dim(f$sample$Z)[1])) D2 <- D2 + as.matrix(dist(f$sample$Z[s, , ])); write.csv(D2 / dim(f$sample$Z)[1], file.path(out, "bip_meandist.csv"), row.names = FALSE)
write.csv(data.frame(llk_mean = mean(f$sample$lpY), llk_sd = sd(f$sample$lpY)), file.path(out, "bip_llk.csv"), row.names = FALSE)
print(read.csv(file.path(out, "bip_beta.csv"))); print(read.csv(file.path(out, "bip_bic.csv")))
