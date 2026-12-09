# density and meandeg of latentnet 2.12.0 (they replace the intercept) against nwlsm: Rscript dev/ref_latentnet_density.R [case]; cases dd (directed, density), um (undirected, meandeg), du (undirected, density), dm (directed, meandeg)
# Writes dev/ref/dens_net_{d,u}.csv, dev/ref/dens_latentnet_<case>.csv; the last line joins the existing case files into dens_latentnet.csv.
suppressMessages(library(latentnet))
out <- "dev/ref"; set.seed(20261209); n <- 30
Z <- matrix(rnorm(n * 2), n, 2); D <- as.matrix(dist(Z))
pd <- plogis(1.5 - D); A <- matrix(rbinom(n * n, 1, pd), n, n); diag(A) <- 0
Au <- A; Au[lower.tri(Au)] <- t(Au)[lower.tri(Au)]
nd <- as.network(A, directed = TRUE); nu <- as.network(Au, directed = FALSE)
for (k in c("d", "u")) { nt <- if (k == "d") nd else nu; el <- as.matrix(nt, matrix.type = "edgelist"); write.csv(data.frame(from = el[, 1], to = el[, 2]), file.path(out, paste0("dens_net_", k, ".csv")), row.names = FALSE) }
cases <- list(dd = quote(nd ~ euclidean(d = 2) + density), um = quote(nu ~ euclidean(d = 2) + meandeg),
              du = quote(nu ~ euclidean(d = 2) + density), dm = quote(nd ~ euclidean(d = 2) + meandeg))
arg <- commandArgs(TRUE); todo <- if (length(arg)) arg else names(cases)
ctl <- ergmm.control(burnin = 20000, sample.size = 4000, interval = 20)
for (cn in todo) { rows <- NULL; for (ch in 1:3) {
  set.seed(500 + ch + 10 * match(cn, names(cases))); f <- ergmm(eval(cases[[cn]]), control = ctl); b <- f$sample$beta
  rows <- rbind(rows, data.frame(case = cn, chain = ch, name = f$model$coef.names, mean = colMeans(b), sd = apply(b, 2, sd)),
                data.frame(case = cn, chain = ch, name = "llk", mean = mean(f$sample$lpY), sd = sd(f$sample$lpY)))
}
write.csv(rows, file.path(out, paste0("dens_latentnet_", cn, ".csv")), row.names = FALSE); print(aggregate(mean ~ case + name, rows, mean)) }
fs <- file.path(out, paste0("dens_latentnet_", names(cases), ".csv")); fs <- fs[file.exists(fs)]
write.csv(do.call(rbind, lapply(fs, read.csv)), file.path(out, "dens_latentnet.csv"), row.names = FALSE)
