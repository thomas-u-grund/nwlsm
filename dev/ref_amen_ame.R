# Reference for nwame: amen::ame() on simulated networks (n = 30). Writes dev/ref/ameref_<case>_{y,xr,xc,xd,beta,vc,uvpm,apm,bpm,ypm}.csv.
# Run: R_LIBS_USER=... Rscript dev/ref_amen_ame.R   (a few minutes)
suppressMessages(library(amen)); out <- "dev/ref"
n <- 30; set.seed(2026)
xr <- rnorm(n); xc <- rnorm(n); xd <- matrix(rnorm(n * n), n, n)
a <- rnorm(n, 0, .6); b <- rnorm(n, 0, .5); U <- matrix(rnorm(n * 2), n, 2) * .6; V <- matrix(rnorm(n * 2), n, 2) * .6
ez <- function(R, int) int + .5 * outer(xr, rep(1, n)) - .4 * outer(rep(1, n), xc) + .3 * xd + outer(a, b, "+") + (if (R > 0) U[, 1:R, drop = FALSE] %*% t(V[, 1:R, drop = FALSE]) else 0)
simcorr <- function(m, rho, s = 1) { e <- matrix(rnorm(n * n), n, n); m + s * (((sqrt(1 + rho) + sqrt(1 - rho)) / 2) * e + ((sqrt(1 + rho) - sqrt(1 - rho)) / 2) * t(e)) }
Zn <- simcorr(ez(2, .5), .4); Yn <- Zn; diag(Yn) <- NA
Zb <- simcorr(ez(1, -.3), .5); Yb <- 1 * (Zb > 0); diag(Yb) <- NA
Zo <- simcorr(ez(0, 0), .3); qs <- quantile(Zo[row(Zo) != col(Zo)], c(.35, .7, .9)); Yo <- 1 + (Zo > qs[1]) + (Zo > qs[2]) + (Zo > qs[3]); diag(Yo) <- NA
Zc <- simcorr(ez(0, -1), .2); Yc <- 1 * (Zc > 0); diag(Yc) <- NA
for (i in 1:n) { j <- which(Yc[i, ] == 1); if (length(j) > 5) Yc[i, j[order(-Zc[i, j])][-(1:5)]] <- 0 }
Zf <- simcorr(ez(0, -1), .2); Yf <- matrix(0, n, n); for (i in 1:n) { zi <- Zf[i, ]; zi[i] <- -Inf; top <- order(-zi)[1:4]; top <- top[zi[top] > 0]; Yf[i, top] <- rank(zi[top]) }; diag(Yf) <- NA
Zr <- simcorr(ez(0, 0), .2); Yr <- matrix(0, n, n); for (i in 1:n) { zi <- Zr[i, ]; zi[i] <- -Inf; top <- order(-zi)[1:5]; Yr[i, top] <- rank(zi[top]) }; diag(Yr) <- NA
Xd <- array(xd, c(n, n, 1)); dimnames(Xd)[[3]] <- "xd"
dump <- function(name, Y, fit, Xdy = TRUE) {
  write.csv(Y, file.path(out, paste0("ameref_", name, "_y.csv")), row.names = FALSE, na = "")
  write.csv(fit$BETA, file.path(out, paste0("ameref_", name, "_beta.csv")), row.names = FALSE)
  write.csv(fit$VC, file.path(out, paste0("ameref_", name, "_vc.csv")), row.names = FALSE)
  write.csv(fit$UVPM, file.path(out, paste0("ameref_", name, "_uvpm.csv")), row.names = FALSE)
  write.csv(fit$APM, file.path(out, paste0("ameref_", name, "_apm.csv")), row.names = FALSE)
  write.csv(fit$BPM, file.path(out, paste0("ameref_", name, "_bpm.csv")), row.names = FALSE)
  write.csv(fit$YPM, file.path(out, paste0("ameref_", name, "_ypm.csv")), row.names = FALSE, na = "")
}
write.csv(data.frame(xr = xr, xc = xc), file.path(out, "ameref_xrc.csv"), row.names = FALSE); write.csv(xd, file.path(out, "ameref_xd.csv"), row.names = FALSE)
run <- function(name, Y, fam, R = 0, ...) { cat(name, "\n"); fit <- ame(Y, Xdyad = Xd, Xrow = cbind(xr), Xcol = cbind(xc), family = fam, R = R, nscan = 30000, burn = 3000, odens = 25, seed = 1, plot = FALSE, print = FALSE, gof = FALSE, ...); dump(name, Y, fit) }
args <- commandArgs(TRUE)
if (length(args) == 0 || args[1] == "main") {
run("nrm0", Yn, "nrm", 0); run("nrm2", Yn, "nrm", 2); run("bin0", Yb, "bin", 0); run("bin1", Yb, "bin", 1)
run("ord0", Yo, "ord", 0); run("cbin0", Yc, "cbin", 0, odmax = 5); run("frn0", Yf, "frn", 0, odmax = 4); run("rrl0", Yr, "rrl", 0)
}
if (length(args) == 0 || args[1] == "extra") {
# missing dyads, and the tobit family
# normal family: amen fills a missing cell by a draw that ignores the observed partner value of the dyad (rZ_nrm_fc), which is exact only if both values of a dyad are missing: pairs of cells here
set.seed(77); Ynm <- Yn; up <- which(row(Ynm) < col(Ynm)); mp <- sample(up, 30); Ynm[mp] <- NA
mi <- arrayInd(mp, dim(Ynm)); Ynm[cbind(mi[, 2], mi[, 1])] <- NA
Ybm <- Yb; Ybm[sample(which(row(Ybm) != col(Ybm)), 60)] <- NA
Zt <- simcorr(ez(0, 0.3), .3, .8); Yt <- pmax(Zt, 0); diag(Yt) <- NA
run("nrmna", Ynm, "nrm", 0); run("binna", Ybm, "bin", 0)
# amen 1.4.5 fails for family = "tob" (the initial values use && on a vector, an error in R >= 4.3): the same function with & instead
fx <- deparse(amen::ame); fx <- gsub("!is.na(Z) && Z < 0", "!is.na(Z) & Z < 0", fx, fixed = TRUE)
ame_fixed <- eval(parse(text = fx), envir = asNamespace("amen")); environment(ame_fixed) <- asNamespace("amen")
ame <- ame_fixed
run("tob0", Yt, "tob", 0)
}
