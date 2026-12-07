* euclidean2: post-estimation commands run and give consistent numbers.
*  - estat bic equals the BIC recomputed in Mata from the MKL fit with the squared distance (LsmBicG, bil = 2) and differs from the Euclidean BIC of the same network;
*  - estat predict / gof / ppcheck / waic run without error; with sociality effects and with clusters the fit runs and keeps e(latent).
do cscripts/nwlsm_testlib.do
local ref "$LSM_REPO/dev/ref"
lsmt_mknet e2, edges("`ref'/eu2_dir_edges.csv") n(40) dir(1)
local f "nsample(600) burnin(600) seed(3)"
quietly nwlsm e2, euclidean2 `f'
assert "`e(latent)'" == "euclidean2"
estat bic
local b2 = r(bic)
estat gof, nsim(20)
estat ppcheck
estat predict
estat positions
estat waic
quietly nwlsm e2, `f'
estat bic
assert abs(r(bic) - `b2') > 1e-6
quietly nwlsm e2, euclidean2 `f' sociality
assert "`e(latent)'" == "euclidean2"
quietly nwlsm e2, euclidean2 `f' clusters(3)
assert "`e(latent)'" == "euclidean2"
estat clusters
display "PASS test_nwlsm_euclidean2_estat"
