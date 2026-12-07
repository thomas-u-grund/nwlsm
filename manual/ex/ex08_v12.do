* Features added in version 1.2: prior mean and variance of coefficients, cluster hyperparameters, more than six clusters, covariate terms of ergm, squared Euclidean distance, nwame with no observed dyad
clear all
set linesize 90
set scheme s1network
nwwebuse zachary, nwclear
log using out/v12_priormean.txt, text replace
nwlsm zachary_bin, dim(2) priormean(_cons 3) priorvar(_cons 0.04) seed(12)
matrix list e(prior_beta)
log close
nwwebuse lazega, nwclear
log using out/v12_priorvar.txt, text replace
nwlsm lazega_fr, dim(2) absdiff(seniority) priormean(absdiff_seniority -0.05) priorvar(absdiff_seniority 0.0004) noadjustvar seed(12)
matrix list e(prior_beta)
log close
nwwebuse sampson, nwclear
nwgen choice3 = samplk3 > 0
log using out/v12_clprior.txt, text replace
quietly nwlsm choice3, dim(2) clusters(3) nsample(200) burnin(500) seed(12)
display "defaults: scale " e(prior_scale) ", df " e(prior_df) ", var of means " e(prior_clmeanvar) ", Dirichlet " e(prior_clpk)
quietly nwlsm choice3, dim(2) clusters(3) zvar(0.5) nsample(200) burnin(500) seed(12)
display "zvar(0.5) only: scale " e(prior_scale) ", df " e(prior_df) ", var of means " e(prior_clmeanvar) ", Dirichlet " e(prior_clpk)
nwlsm choice3, dim(2) clusters(3) clmeanvar(4) clpk(6) zvar(0.5) zdf(10) seed(12)
display "prior variance of the cluster means: " e(prior_clmeanvar)
display "Dirichlet parameter: " e(prior_clpk)
display "scale and degrees of freedom of the variance of the clusters: " e(prior_scale) " " e(prior_df)
log close
* eight planted clusters: 96 actors, 12 in each, centres on a circle
clear all
set seed 2026
mata:
n = 96; G = 8
cl = ceil((1::n) / 12)
ang = 2 * pi() * (cl :- 1) / G
Z = 3 * cos(ang), 3 * sin(ang)
Z = Z + rnormal(n, 2, 0, 0.35)
D = sqrt(rowsum(Z:^2) * J(1, n, 1) + J(n, 1, 1) * rowsum(Z:^2)' - 2 * Z * Z')
Pr = invlogit(1.5 :- D)
Y = (runiform(n, n) :< Pr)
Y = Y :* (1 :- I(n))
Y = (Y + Y') :> 0
st_matrix("Y8", Y)
st_matrix("CL8", cl)
end
nwset, mat(Y8) undirected name(g8)
clear
set obs 96
gen cluster = ceil(_n / 12)
log using out/v12_g8.txt, text replace
nwlsm g8, dim(2) clusters(8) chains(2) nsample(2000) burnin(5000) seed(12)
estat clusters, generate(c8) nolist
set linesize 100
tabulate cluster c8_class
log close
nwwebuse lazega, nwclear
log using out/v12_terms_names.txt, text replace
nwlsm lazega_fr, dim(2) nodefactor(office) nodematchdiff(gender) nsample(1000) burnin(2000) seed(12)
log close
log using out/v12_terms_levels.txt, text replace
nwlsm lazega_fr, dim(2) nodefactor(office) nodematch(gender) levels(office: Hartford Providence | gender: woman) nsample(1000) burnin(2000) seed(12)
nwlsm lazega_fr, dim(2) nodefactor(office) keep(office: 3) nsample(1000) burnin(2000) seed(12)
log close
log using out/v12_terms_more.txt, text replace
nwlsm lazega_fr, dim(2) nodemix(gender) absdiff(seniority) abspow(0.5) smalldiff(age) smallcutoff(5) diff(seniority) diffsign(abs) nsample(1000) burnin(2000) seed(12)
log close
log using out/v12_terms_hamming.txt, text replace
nwlsm lazega_fr, dim(2) hamming(lazega_adv) nsample(1000) burnin(2000) seed(12)
log close
nwwebuse zachary, nwclear
log using out/v12_euclid2.txt, text replace
nwlsm zachary_bin, dim(2) euclidean2 seed(12)
display "latent term: " e(latent)
estat bic
nwlsm zachary_bin, dim(2) euclidean2 mle seed(12)
log close
clear all
log using out/v12_ame416.txt, text replace
mata: M = J(6, 6, .)
nwset, mat(M) directed valued name(empty)
capture noisily nwame empty, family(nrm)
display "return code: " _rc
log close
