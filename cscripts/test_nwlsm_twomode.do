* Two-mode latent space model (latentnet's bipartite case, reference dev/ref/bip_*.csv from dev/ref_latentnet_bipartite.R): all actors of both modes have a position,
* only the dyads between the modes are observations. Posterior mean of the intercept within 1 posterior sd of latentnet's, mean log likelihood within 1 sd,
* the ties part of the BIC within 3 and the overall BIC within 6 percent (the positions part depends on the MKL optimum of one short run; effective observations: the ties), and the guards.
do cscripts/nwlsm_testlib.do
local ref "$LSM_REPO/dev/ref"
preserve
import delimited "`ref'/bip_beta.csv", clear varnames(1) asdouble
mkmat mean sd, matrix(RB)
import delimited "`ref'/bip_llk.csv", clear varnames(1) asdouble
mkmat llk_mean llk_sd, matrix(RL)
import delimited "`ref'/bip_bic.csv", clear varnames(1) asdouble
mkmat y z overall, matrix(RBIC)
import delimited "`ref'/bip_B.csv", clear varnames(1) asdouble
mkmat *, matrix(BB)
clear
svmat double BB
nwset BB*, name(bip) bipartite
restore
quietly nwlsm bip, dim(2) nsample(1500) burnin(3000) seed(11)
assert e(twomode) == "yes"
assert e(N_nodes) == 24 & e(N_mode1) + e(N_mode2) == 24 & e(N) == 140
matrix b = e(b)
di "intercept: nwlsm " b[1, 1] "  latentnet " RB[1, 1] " (sd " RB[1, 2] ")"
assert abs(b[1, 1] - RB[1, 1]) < RB[1, 2]
di "log likelihood: nwlsm " e(ll_mean) "  latentnet " RL[1, 1]
assert abs(e(ll_mean) - RL[1, 1]) < RL[1, 2]
quietly estat bic
di "BIC Y " r(bic_y) " (" RBIC[1, 1] ")  Z " r(bic_z) " (" RBIC[1, 2] ")  overall " r(bic) " (" RBIC[1, 3] ")"
assert abs(r(bic_y) / RBIC[1, 1] - 1) < 0.03
assert abs(r(bic) / RBIC[1, 3] - 1) < 0.06
* the guards
capture estat gof
assert _rc == 198
capture nwlsm bip, sender
assert _rc == 198
capture nwlsm bip, nodeocov(x)
assert _rc == 198
* an edge covariate given as a two-mode network of the same shape
quietly nwlsm bip, edgecov(bip) nsample(300) burnin(500) seed(2)
assert e(N) == 140
* a one-mode network is untouched
lsmt_mknet net_one, edges("`ref'/ncov_und_edges.csv") n(30) dir(0)
quietly nwlsm net_one, nsample(200) burnin(300) seed(2)
assert "`e(twomode)'" == ""
display "PASS test_nwlsm_twomode"
