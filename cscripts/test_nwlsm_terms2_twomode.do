* Terms of a two-mode network (b1cov, b2cov, b2factor, b1sociality with nodes()) in a fit, and the error paths of the further terms. latentnet 2.12.0 cannot fit covariates of a
* two-mode network (its fixed covariates are corrupted for a bipartite network), so there is no R fit to compare with: the coefficients are recovered from a network simulated
* from the model (each within 3.5 posterior standard deviations of the true value (not the intercept, which depends on the spread of the latent positions); 40 + 40 actors, small latent positions), and the design matrices equal ergm's (test_nwlsm_terms2).
do cscripts/nwlsm_testlib.do
set seed 8675309
local n1 40
local n2 40
local n = `n1' + `n2'
clear
set obs `n'
gen double x = rnormal()
gen double w = rnormal()
gen str1 f = word("a b c", 1 + floor(3 * runiform()))
mata:
mata set matastrict off
n1 = 40; n2 = 40
x = st_data(., "x"); w = st_data(., "w"); sf = st_sdata(., "f")
Z = rnormal(n1 + n2, 2, 0, 0.5)
B = J(n1, n2, 0)
for (i = 1; i <= n1; i++) for (j = 1; j <= n2; j++) {
	eta = -0.4 + 1.0 * x[i] - 0.8 * w[n1 + j] + 0.9 * (sf[n1 + j] == "b") - sqrt(sum((Z[i, .] - Z[n1 + j, .]) :^ 2)) + 1.2 * (i == 2)
	B[i, j] = (runiform(1, 1) < invlogit(eta))
}
st_matrix("BT", B')
end
preserve
clear
svmat double BT
nwset BT*, name(simbip) bipartite
restore
quietly nwlsm simbip, b1cov(x) b2cov(w) b2factor(f) b1sociality nodes(2 3) dim(2) nsample(3000) burnin(4000) chains(2) threads(2) seed(11)
matrix b = e(b)
matrix V = e(V)
local nms "`e(covariates)'"
di "`nms'"
local truth "b1cov_x 1.0 b2cov_w -0.8 b2factor_f_b 0.9 b1sociality2 1.2"
local nfail 0
forvalues q = 1(2)7 {
	local nm : word `q' of `truth'
	local tv : word `=`q' + 1' of `truth'
	local k : list posof "`nm'" in nms
	assert `k' > 0
	local z = abs(b[1, `k'] - `tv') / sqrt(V[`k', `k'])
	di as text %-16s "`nm'" " estimate " %7.3f b[1, `k'] "  truth " %6.2f `tv' "  z = " %5.2f `z'
	if `z' > 3.5 local ++nfail
}
assert `nfail' == 0
* error paths
local f "nsample(20) burnin(20) pilot(1) plen(10)"
capture nwlsm simbip, mm(f) `f'
assert _rc == 198
capture nwlsm simbip, asymmetric `f'
assert _rc == 198
capture nwlsm simbip, nodemix(f) `f'
assert _rc == 198
lsmt_mknet one_d, edges("$LSM_REPO/dev/ref/terms_net_dir.csv") n(14) dir(1)
lsmt_mknet one_u, edges("$LSM_REPO/dev/ref/terms_net_und.csv") n(14) dir(0)
capture nwlsm one_d, b1cov(x) `f'
assert _rc == 198
capture nwlsm one_u, asymmetric `f'
assert _rc == 198
capture nwlsm one_u, fixsender `f'
assert _rc == 198
capture nwlsm one_d, fixsociality `f'
assert _rc == 198
capture nwlsm one_d, nodes(2 3) `f'
assert _rc == 198
capture nwlsm one_d, fixsender nodes(0 3) `f'
assert _rc == 198
capture nwlsm one_d, fixsender nodes(2 99) `f'
assert _rc == 198
capture nwlsm one_d, nosuchoption `f'
assert _rc == 198
display "PASS test_nwlsm_terms2_twomode"
