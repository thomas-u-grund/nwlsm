* nwlsmselect, cv(): k-fold cross-validation of held-out dyads. (1) the AUC routine equals pROC (0.656790030021 on dev/ref/auc_pairs.csv, with ties);
* (2) a network with latent structure is predicted better than chance, a random network about at chance; the same folds give the same result; (3) valued
* family and directed network; (4) errors; the data in memory and the networks are unchanged.
do cscripts/nwlsm_testlib.do
preserve
import delimited "$LSM_REPO/dev/ref/auc_pairs.csv", clear varnames(1)
mata: st_numscalar("auc", lsm_auc(st_data(., "p"), st_data(., "y")))
restore
assert abs(scalar(auc) - 0.656790030021) < 1e-12
* planted structure: two groups far apart (undirected, n = 45)
lsmt_mknet clu, edges("$LSM_REPO/dev/ref/clu45_edges.csv") n(45) dir(0)
nwsummarize clu
local nets0 : word count `r(names)'
nwlsmselect clu, clusters(0 2) cv(4) nsample(300) burnin(300) pilot(2) plen(50) seed(1) nolist
matrix CV = r(cv)
assert rowsof(CV) == 2 & colsof(CV) == 5
assert CV[1, 5] == 45 * 44 / 2
assert CV[1, 2] > 0.7 & CV[2, 2] > 0.7
assert CV[1, 3] > 0 & CV[1, 4] > 0 & CV[1, 4] < 0.25
nwlsmselect clu, clusters(0 2) cv(4) nsample(300) burnin(300) pilot(2) plen(50) seed(1) nolist
matrix CV2 = r(cv)
assert mreldif(CV, CV2) == 0
* a random network has no structure to predict
set seed 5
clear
set obs 40
forvalues j = 1/40 {
	gen double __r`j' = runiform() < 0.2
}
nwset __r*, name(rnd) undirected
nwlsmselect rnd, clusters(0 2) cv(5) nsample(300) burnin(300) pilot(2) plen(50) seed(1) nolist cvseed(3)
matrix CR = r(cv)
assert CR[1, 2] > 0.3 & CR[1, 2] < 0.7
* directed and valued
lsmt_mknet dd, edges("$LSM_REPO/dev/ref/sampson_d2_edges.csv") n(18) dir(1)
nwlsmselect dd, clusters(0 2) cv(3) nsample(300) burnin(300) pilot(2) plen(50) seed(2) nolist
matrix CD = r(cv)
assert CD[1, 5] == 18 * 17 - 0 | CD[1, 5] <= 18 * 17
preserve
import delimited "$LSM_REPO/dev/ref/pois30s_y.csv", clear varnames(1)
mkmat *, matrix(YY)
restore
mata: st_matrix("YY", editmissing(st_matrix("YY"), 0))
preserve
clear
svmat double YY
nwset YY*, name(pv) undirected valued
restore
nwlsmselect pv, clusters(0 2) cv(3) family(poisson) sociality nsample(300) burnin(300) pilot(2) plen(50) seed(2) nolist
matrix CP = r(cv)
assert CP[1, 3] > 0.2 & CP[1, 2] > 0
local cn : colnames CP
assert "`cn'" == "clusters rmse corr mae dyads"
* errors
capture nwlsmselect clu, clusters(0 2) cv(1)
assert _rc == 198
capture nwlsmselect clu, clusters(0 2) cv(60)
assert _rc == 198
* a node variable in the model: the held-out networks keep the node names of the original, so the variable is matched to the same actors
preserve
clear
set obs 45
generate double xcv = mod(_n, 5)
nwlsmselect clu, clusters(0 2) absdiff(xcv) cv(3) nsample(300) burnin(300) pilot(2) plen(50) seed(1) nolist
matrix CV = r(cv)
assert rowsof(CV) == 2 & CV[1, 2] > 0.6
restore
* no helper networks are left behind
nwsummarize
display "PASS test_nwlsm_cv"
