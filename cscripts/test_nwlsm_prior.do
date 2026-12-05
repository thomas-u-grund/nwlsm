* prior options betavar(), zvar(), zdf(): defaults reproduce the earlier fit exactly (same seed), a tight prior on the intercept pulls it to 0, a tight prior on the variance of the positions shrinks the positions
do cscripts/nwlsm_testlib.do
local ref "$LSM_REPO/dev/ref"
lsmt_mknet pn, edges("`ref'/ncov_dir_edges.csv") n(30) dir(1)
quietly nwlsm pn, nsample(400) burnin(400) seed(9)
matrix b0 = e(b)
scalar s0 = e(sigma2_mean)
quietly nwlsm pn, nsample(400) burnin(400) seed(9) betavar(9) zvar(-1) zdf(-1)
matrix b1 = e(b)
assert abs(b0[1, 1] - b1[1, 1]) < 1e-12
quietly nwlsm pn, nsample(400) burnin(400) seed(9) betavar(0.001)
matrix b2 = e(b)
di "intercept: default " b0[1, 1] "  betavar(0.001) " b2[1, 1]
assert abs(b2[1, 1]) < 0.2 * abs(b0[1, 1])
quietly nwlsm pn, nsample(400) burnin(400) seed(9) zvar(0.01) zdf(200)
di "variance of positions: default " s0 "  zvar(0.01) zdf(200) " e(sigma2_mean)
assert e(sigma2_mean) < s0 / 2
capture nwlsm pn, betavar(-1)
assert _rc == 198
display "PASS test_nwlsm_prior"
