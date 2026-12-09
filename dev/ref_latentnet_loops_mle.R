# Maximum likelihood of nwlsm with self-loop dyads against latentnet's ergmm(tofit = "mle"), the networks of ref_latentnet_loops.R (run that script first): Rscript dev/ref_latentnet_loops_mle.R
# Best of 10 starts. Writes dev/ref/loops_mle.csv (case, name, value; name llk = log likelihood).
suppressMessages({library(latentnet); library(network)})
out <- "dev/ref"; n <- 36
nodes <- read.csv(file.path(out, "loops_nodes.csv")); Mx <- as.matrix(read.csv(file.path(out, "loops_mx.csv"))); Mxu <- as.matrix(read.csv(file.path(out, "loops_mxu.csv")))
mk <- function(k, dir) { el <- read.csv(file.path(out, paste0("loops_net_", k, ".csv"))); nt <- network.initialize(n, directed = dir, loops = TRUE); add.edges(nt, el[[1]], el[[2]])
  nt %v% "fac" <- nodes$fac; nt %v% "x" <- nodes$x; nt %v% "z" <- nodes$z; nt }
nd <- mk("d", TRUE); nu <- mk("u", FALSE)
cases <- list(d = quote(nd ~ euclidean(d = 2) + loops + loopcov("x") + sendercov("x") + receivercov("z") + latentcov(Mx)),
              u = quote(nu ~ euclidean(d = 2) + loops + loopfactor("fac") + socialitycov("x")),
              b = quote(nu ~ bilinear(d = 2) + loops + loopcov("x")),
              e = quote(nd ~ euclidean2(d = 2) + loops + socialitycov("fac")))
rows <- NULL
for (cn in names(cases)) { best <- NULL
  for (sd in 1:10) { set.seed(sd); f <- try(ergmm(eval(cases[[cn]]), tofit = "mle"), silent = TRUE); if (inherits(f, "try-error")) next
    if (is.null(best) || f$mle$lpY > best$mle$lpY) best <- f }
  rows <- rbind(rows, data.frame(case = cn, name = c(best$model$coef.names, "llk"), value = c(best$mle$beta, best$mle$lpY))); print(tail(rows, length(best$mle$beta) + 1)) }
write.csv(rows, file.path(out, "loops_mle.csv"), row.names = FALSE)
