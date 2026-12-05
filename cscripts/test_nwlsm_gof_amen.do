* estat gof, gof(amen): the summary statistics of the R package amen (gofstats: sd.rowmean, sd.colmean, dyad.dep, cycle.dep, trans.dep). The observed values equal
* amen::gofstats() for the value matrices of dev/ref (reference dev/ref/amen_gof_*.csv, dev/ref_amen_gof.R), also with dyads that were not observed; the simulated
* networks of an undirected model are symmetric (dyad.dep 1); a well specified model is not rejected.
do cscripts/nwlsm_testlib.do
local fast "dim(2) nsample(200) burnin(200) pilot(2) plen(50) seed(3)"
capture program drop lsmt_amen
program lsmt_amen
	syntax name(name=case), DIR(integer) [FAMOPT(string) XOPT(string) MISSING]
	local ref "$LSM_REPO/dev/ref"
	preserve
	import delimited "`ref'/amen_gof_`case'.csv", clear varnames(1) asdouble
	mkmat value, matrix(RV)
	if "`missing'" == "" {
		import delimited "`ref'/`case'_y.csv", clear varnames(1) asdouble
		mkmat *, matrix(YY)
	}
	else {
		import delimited "`ref'/amen_gof_`case'_missing.csv", clear varnames(1)
		mkmat i j, matrix(MS)
		import delimited "`ref'/sampson_d2_edges.csv", clear varnames(1)
		mata: lsmt_edges(18, 1)
		matrix YY = __lsmt_A
		forvalues r = 1/`=rowsof(MS)' {
			matrix YY[MS[`r', 1], MS[`r', 2]] = .
		}
	}
	restore
	preserve
	clear
	svmat double YY
	if "`missing'" == "" nwset YY*, name(net_`case') `=cond(`dir', "directed", "undirected")' valued
	else nwset YY*, name(net_`case') directed
	restore
	quietly nwlsm net_`case', `famopt' `xopt' dim(2) nsample(200) burnin(200) pilot(2) plen(50) seed(3)
	estat gof, gof(amen) nsim(30) seed(1)
	matrix G = r(gof_amen)
	assert rowsof(G) == 5
	forvalues k = 1/5 {
		di "  `case' `k': nwlsm " %12.9f G[`k', 1] "  amen " %12.9f RV[`k', 1]
		assert abs(G[`k', 1] - RV[`k', 1]) < 1e-9
	}
	di as result "PASS amen statistics `case'"
end
lsmt_amen pois30, dir(1) famopt("family(poisson)")
lsmt_amen bin30, dir(1) famopt("family(binomial) trials(6)")
lsmt_amen gau30, dir(1) famopt("family(normal)")
lsmt_amen pois30s, dir(0) famopt("family(poisson)")
lsmt_amen gau30s, dir(0) famopt("family(normal)")
lsmt_amen sampmiss, dir(1) missing
* undirected: every simulated network is symmetric
quietly nwlsm net_pois30s, family(poisson) `fast'
quietly estat gof, gof(amen) nsim(30) seed(2)
matrix G = r(gof_amen)
assert abs(G[3, 2] - 1) < 1e-9 & abs(G[3, 4] - 1) < 1e-9
assert abs(G[1, 1] - G[2, 1]) < 1e-12
* a model that generated the data is not rejected: Poisson with the absdiff covariate (dev/ref/pois30_x.csv)
preserve
import delimited "$LSM_REPO/dev/ref/pois30_x.csv", clear varnames(1)
quietly nwlsm net_pois30, family(poisson) absdiff(x) dim(2) nsample(400) burnin(400) pilot(2) plen(50) seed(5)
quietly estat gof, gof(amen) nsim(100) seed(4)
matrix G = r(gof_amen)
forvalues k = 1/5 {
	assert G[`k', 5] > 0.02
}
restore
* abbreviation and combination with other statistics
quietly estat gof, gof(idegree amen) nsim(10) seed(1)
matrix G = r(gof_amen)
assert rowsof(G) == 5
capture estat gof, gof(amenx)
assert _rc == 198
display "PASS test_nwlsm_gof_amen"
