* Agreement with latentnet for nodecov(), nodeocov(), nodeicov() and nodematch(): reference dev/ref/ncov_*.csv (dev/ref_latentnet_nodecov.R),
* a directed network (nodeocov + nodeicov + nodematch) and an undirected one (nodecov + nodematch), n = 30, d = 2. Four seeds each; the
* average posterior mean of every coefficient lies within 0.5 posterior standard deviations of latentnet's.
do cscripts/nwlsm_testlib.do
local ref "$LSM_REPO/dev/ref"
preserve
import delimited "`ref'/ncov_x.csv", clear varnames(1)
tempfile covs
save `covs'
restore
foreach case in dir und {
	local d = cond("`case'" == "dir", 1, 0)
	lsmt_mknet net_`case', edges("`ref'/ncov_`case'_edges.csv") n(30) dir(`d')
	preserve
	import delimited "`ref'/ncov_`case'_beta.csv", clear varnames(1)
	mkmat mean sd, matrix(RB)
	restore
	preserve
	use `covs', clear
	local opt = cond("`case'" == "dir", "nodeocov(x) nodeicov(x) nodematch(g)", "nodecov(x) nodematch(g)")
	local K = rowsof(RB)
	matrix SB = J(4, `K', .)
	forvalues s = 1/4 {
		quietly nwlsm net_`case', dim(2) `opt' seed(`=2000 + `s'')
		matrix bb = e(b)
		forvalues k = 1/`K' {
			matrix SB[`s', `k'] = bb[1, `k']
		}
	}
	restore
	forvalues k = 1/`K' {
		mata: st_numscalar("avg", mean(st_matrix("SB")[., `k']))
		local dif = abs(scalar(avg) - RB[`k', 1]) / RB[`k', 2]
		di as text "`case' coefficient `k': nwlsm " %7.3f scalar(avg) "  latentnet " %7.3f RB[`k', 1] "  difference in sd " %5.2f `dif'
		assert `dif' < 0.5
	}
}
display "PASS test_nwlsm_nodecov_latentnet"
