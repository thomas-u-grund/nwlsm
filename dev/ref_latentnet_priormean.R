# Per-coefficient prior: latentnet 2.12.0 ergmm(~euclidean(d=2)+edgecov(AD), prior=ergmm.prior(beta.mean, beta.var, adjust.beta.var=FALSE)), three chains.
# Uses the undirected network of dev/ref_latentnet_euclidean2.R (files eu2_und_*). Run from the repository root.
suppressMessages({library(latentnet); library(network)})
out <- "dev/ref"
el <- read.csv(file.path(out, "eu2_und_edges.csv")); x <- read.csv(file.path(out, "eu2_und_x.csv"))$x
n <- 36; Y <- matrix(0, n, n); Y[cbind(el$from, el$to)] <- 1; Y <- pmax(Y, t(Y))
nt <- network(Y, directed = FALSE); AD <- abs(outer(x, x, "-"))
ctl <- ergmm.control(burnin = 20000, sample.size = 4000, interval = 20)
pri <- ergmm.prior(beta.mean = c(1.5, 0.2), beta.var = c(0.5, 0.3), adjust.beta.var = FALSE)
rows <- NULL
for (ch in 1:3) {
  set.seed(500 + ch)
  f <- ergmm(nt ~ euclidean(d = 2) + edgecov(AD), prior = pri, control = ctl, tofit = "mcmc")
  b <- f$sample$beta
  rows <- rbind(rows, data.frame(chain = ch, name = c("b1", "b2", "llk"), mean = c(colMeans(b), mean(f$sample$lpY)), sd = c(apply(b, 2, sd), sd(f$sample$lpY))))
}
write.csv(rows, file.path(out, "pm_post.csv"), row.names = FALSE)
print(aggregate(mean ~ name, rows, mean))
