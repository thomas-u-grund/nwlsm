# Reference for nwlsm, mle: latentnet ergmm(tofit = "mle") on the undirected and the directed network of dev/ref (ncov_*_edges.csv). Writes dev/ref/mle_*.csv (log likelihood and intercept of the MLE).
suppressMessages({library(latentnet); library(network)})
out <- "dev/ref"; n <- 30
for (case in c("und", "dir")) {
  el <- read.csv(file.path(out, paste0("ncov_", case, "_edges.csv")))
  net <- network.initialize(n, directed = case == "dir"); add.edges(net, el[[1]], el[[2]])
  best <- NULL
  for (sd in 1:8) { set.seed(sd); f <- ergmm(net ~ euclidean(d = 2), tofit = "mle"); if (is.null(best) || f$mle$lpY > best$mle$lpY) best <- f }
  write.csv(data.frame(lpY = best$mle$lpY, intercept = best$mle$beta[1]), file.path(out, paste0("mle_", case, ".csv")), row.names = FALSE)
  print(c(case, best$mle$lpY, best$mle$beta[1]))
}
