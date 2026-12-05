* estat waic / estat dic and estat impute. The mean deviance of the draws recomputed from the stored positions and effects equals -2 times the mean log likelihood
* the sampler reports (e(ll_mean)) in every family and for sender/receiver, sociality and bilinear fits: this checks the layout of the draws and the log densities.
* WAIC/DIC have no counterpart in latentnet; sanity: p_waic > 0, WAIC close to -2 lppd + 2 p_waic, p_dic > 0.
do cscripts/nwlsm_testlib.do
local ref "$LSM_REPO/dev/ref"
lsmt_mkvnet pw, y("`ref'/pois30_y.csv") dir(1)
lsmt_mkvnet gw, y("`ref'/gau30_y.csv") dir(1)
lsmt_mkvnet bw, y("`ref'/bin30_y.csv") dir(1)
local k 0
foreach c in "pw, family(poisson)" "gw, family(normal)" "bw, family(binomial) trials(6)" "pw, family(poisson) sender receiver" "pw, family(poisson) bilinear" "pw, family(poisson) sociality" {
	quietly nwlsm `c' dim(2) nsample(300) burnin(300) seed(5)
	quietly estat waic, nsim(300)
	local dbar = r(dic) - r(p_dic)
	di as text "`c': mean deviance " %10.4f `dbar' "  -2 e(ll_mean) " %10.4f -2 * e(ll_mean) "  WAIC " %9.2f r(waic) "  p_waic " %7.2f r(p_waic)
	assert abs(`dbar' + 2 * e(ll_mean)) < 1e-3 * abs(2 * e(ll_mean)) + 1e-6
	assert r(p_waic) > 0 & r(p_dic) > 0
	assert abs(r(waic) - (-2 * r(lppd) + 2 * r(p_waic))) < 1e-8
}
* imputation: a binary network with unobserved dyads
lsmt_mknet sm, edges("`ref'/sampson_d2_edges.csv") n(18) dir(1)
preserve
nwtomata sm, mat(MM)
mata: M = MM; M[2, 5] = .; M[5, 2] = .; M[3, 9] = .; st_matrix("MS", M)
clear
svmat double MS
nwset MS*, name(smm) directed
restore
quietly nwlsm smm, dim(2) nsample(300) burnin(300) seed(3)
estat impute, generate(smi)
assert r(N_imputed) == 3
nwtomata smi, mat(IM)
mata: M = IM; P = st_matrix("e(P)"); printf("%g %g %g %g nmiss=%g\n", M[2,5], P[2,5], M[3,9], P[3,9], sum(M :>= .)); assert(abs(M[2, 5] - P[2, 5]) < 1e-12 & abs(M[3, 9] - P[3, 9]) < 1e-12 & sum(M :>= .) == 18)
estat impute, generate(smi2) draw seed(7)
nwtomata smi2, mat(IM2)
mata: M = IM2; assert(M[2, 5] == 0 | M[2, 5] == 1)
capture estat impute, generate(smi)
assert _rc == 110
display "PASS test_nwlsm_waic_impute"
