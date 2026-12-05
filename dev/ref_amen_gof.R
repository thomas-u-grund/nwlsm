# Reference values of amen::gofstats() for the check of estat gof, gof(amen): Rscript dev/ref_amen_gof.R (needs amen; reads the value matrices of dev/ref_latentnet.R)
suppressMessages(library(amen)); out <- "dev/ref"
rd <- function(f) as.matrix(read.csv(file.path(out, f)))
one <- function(name, Y) { diag(Y) <- NA; g <- gofstats(Y); write.csv(data.frame(stat = names(g), value = as.numeric(g)), file.path(out, paste0("amen_gof_", name, ".csv")), row.names = FALSE); cat(name, round(g, 6), "\n") }
for (nm in c("pois30", "bin30", "gau30", "pois30s", "gau30s", "bin25m")) { Y <- rd(paste0(nm, "_y.csv")); dimnames(Y) <- NULL; one(nm, Y) }
# a binary directed network (Sampson monks) with 7 dyads not observed
el <- read.csv(file.path(out, "sampson_d2_edges.csv")); n <- 18; A <- matrix(0, n, n); for (k in seq_len(nrow(el))) A[el$from[k], el$to[k]] <- 1
miss <- rbind(c(2, 5), c(5, 2), c(3, 9), c(10, 11), c(14, 1), c(7, 16), c(16, 7))
write.csv(data.frame(i = miss[, 1], j = miss[, 2]), file.path(out, "amen_gof_sampmiss_missing.csv"), row.names = FALSE)
A[miss] <- NA; one("sampmiss", A)
