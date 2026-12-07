# Squared Euclidean distance latent space: latentnet 2.12.0 ergmm(~euclidean2(d = 2)) on a simulated directed network (n = 40) and an undirected network with a covariate (n = 36),
# three chains each, plus the maximum likelihood fit. Run from the repository root: Rscript dev/ref_latentnet_euclidean2.R
suppressMessages({library(latentnet); library(network)})
out <- "dev/ref"
ctl <- ergmm.control(burnin = 20000, sample.size = 4000, interval = 20)
sim <- function(n, dir, x = NULL) {
  Z <- matrix(rnorm(n * 2), n, 2); D2 <- as.matrix(dist(Z))^2
  eta <- 1.2 - 0.5 * D2 + if (is.null(x)) 0 else 0.4 * abs(outer(x, x, "-"))
  Y <- matrix(rbinom(n * n, 1, plogis(eta)), n, n); diag(Y) <- 0
  if (!dir) { Y[lower.tri(Y, TRUE)] <- 0; Y <- Y + t(Y) }
  network(Y, directed = dir)
}
run <- function(case, nt, form, x = NULL) {
  el <- as.matrix(nt, matrix.type = "edgelist"); write.csv(data.frame(from = el[, 1], to = el[, 2]), file.path(out, paste0("eu2_", case, "_edges.csv")), row.names = FALSE)
  if (!is.null(x)) write.csv(data.frame(x = x), file.path(out, paste0("eu2_", case, "_x.csv")), row.names = FALSE)
  n <- network.size(nt); rows <- NULL; Pm <- matrix(0, n, n); Dm <- matrix(0, n, n)
  for (ch in 1:3) {
    set.seed(300 + ch); f <- ergmm(form, control = ctl, tofit = c("mcmc", "mkl", "mle"))
    b <- f$sample$beta
    rows <- rbind(rows, data.frame(chain = ch, name = c(f$model$coef.names, "llk"), mean = c(colMeans(b), mean(f$sample$lpY)), sd = c(apply(b, 2, sd), sd(f$sample$lpY))))
    idx <- seq(1, dim(f$sample$Z)[1], length.out = 400)
    for (s in idx) {
      zs <- f$sample$Z[s, , ]; d2 <- as.matrix(dist(zs))^2; eta <- b[s, 1] - d2
      if (length(f$model$coef.names) > 1) { eta <- eta + b[s, 2] * abs(outer(x, x, "-")) }
      Pm <- Pm + plogis(eta) / (3 * length(idx)); Dm <- Dm + d2 / (3 * length(idx))
    }
    if (ch == 1) write.csv(data.frame(lpY = f$mle$lpY, beta = t(f$mle$beta)), file.path(out, paste0("eu2_", case, "_mle.csv")), row.names = FALSE)
  }
  write.csv(rows, file.path(out, paste0("eu2_", case, "_post.csv")), row.names = FALSE)
  write.csv(Pm, file.path(out, paste0("eu2_", case, "_P.csv")), row.names = FALSE); write.csv(Dm, file.path(out, paste0("eu2_", case, "_D.csv")), row.names = FALSE)
  print(aggregate(mean ~ name, rows, mean))
}
set.seed(2121)
nd <- sim(40, TRUE); run("dir", nd, nd ~ euclidean2(d = 2))
x <- round(runif(36, 0, 3), 2); nu <- sim(36, FALSE, x); nu %v% "x" <- x
run("und", nu, nu ~ euclidean2(d = 2) + absdiff("x"), x)
