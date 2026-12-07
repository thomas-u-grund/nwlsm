# Reference results of latentnet 2.12.0 for the cluster hyperparameters of nwlsm (test_nwlsm_clprior): the network of dev/ref/clu45_edges.csv,
# euclidean(d = 2, G = 3, ...) with four settings of var, var.df, mean.var, pK and their multipliers, three chains each.
# Run from the repository root: Rscript dev/ref_latentnet_clprior.R
suppressMessages({library(latentnet); library(network)})
out <- "dev/ref"
el <- read.csv(file.path(out, "clu45_edges.csv")); n <- 45
A <- matrix(0, n, n); A[cbind(el$from, el$to)] <- 1; A <- pmax(A, t(A)); net <- network(A, directed = FALSE)
ctl <- ergmm.control(burnin = 20000, sample.size = 4000, interval = 20)
cases <- list(
  default = quote(net ~ euclidean(d = 2, G = 3)),
  zv      = quote(net ~ euclidean(d = 2, G = 3, var = 0.4, var.df = 25)),
  mv      = quote(net ~ euclidean(d = 2, G = 3, mean.var = 0.3, pK = 6)),
  mul     = quote(net ~ euclidean(d = 2, G = 3, var.mul = 0.5, var.df.mul = 4, mean.var.mul = 1, pK.mul = 3)))
rows <- NULL; pri <- NULL
for (cn in names(cases)) for (ch in 1:3) {
  set.seed(1000 * match(cn, names(cases)) + ch)
  f <- ergmm(eval(cases[[cn]]), control = ctl)
  S <- f$sample
  v <- t(apply(S$Z.var, 1, sort)); l <- t(apply(S$Z.pK, 1, sort))
  spread <- apply(S$Z, 1, function(z) mean(rowSums(sweep(z, 2, colMeans(z))^2)))
  st <- c(intercept = mean(S$beta[, 1]), llk = mean(S$lpY), v1 = mean(v[, 1]), v2 = mean(v[, 2]), v3 = mean(v[, 3]), l1 = mean(l[, 1]), l2 = mean(l[, 2]), l3 = mean(l[, 3]), spread = mean(spread))
  sdv <- c(intercept = sd(S$beta[, 1]), llk = sd(S$lpY), v1 = sd(v[, 1]), v2 = sd(v[, 2]), v3 = sd(v[, 3]), l1 = sd(l[, 1]), l2 = sd(l[, 2]), l3 = sd(l[, 3]), spread = sd(spread))
  rows <- rbind(rows, data.frame(case = cn, chain = ch, stat = names(st), mean = as.numeric(st), sd = as.numeric(sdv)))
  if (ch == 1) { pr <- unlist(f$prior[c("Z.var", "Z.var.df", "Z.mean.var", "Z.pK")]); cat(cn, ":", pr, "\n"); pri <- rbind(pri, data.frame(case = cn, t(pr))) }
}
write.csv(rows, file.path(out, "clprior_latentnet.csv"), row.names = FALSE)
write.csv(pri, file.path(out, "clprior_latentnet_prior.csv"), row.names = FALSE)
