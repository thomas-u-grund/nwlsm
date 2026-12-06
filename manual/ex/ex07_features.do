* Features added in version 1.1: prior options, maximum likelihood, the amen fit statistics, node covariate effects, cross-validation
clear all
set linesize 90
set scheme s1network
nwwebuse zachary, nwclear
log using out/feat_prior.txt, text replace
nwlsm zachary_bin, dim(2) betavar(4) zvar(0.5) zdf(10) seed(12)
log close
log using out/feat_gofamen.txt, text replace
nwlsm zachary_bin, dim(2) seed(12)
estat gof, gof(amen) nsim(100) seed(1)
log close
nwwebuse lazega, nwclear
log using out/feat_nodecov.txt, text replace
nwlsm lazega_fr, dim(2) nodecov(seniority) nodematch(gender) seed(12)
log close
log using out/feat_mle.txt, text replace
nwlsm lazega_fr, dim(2) mle seed(12)
log close
log using out/feat_cv.txt, text replace
nwlsmselect lazega_fr, clusters(0 2) absdiff(seniority) seed(12) cv(5)
log close
