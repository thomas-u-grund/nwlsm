* nwlsmhier: simulation recovery. Four networks whose influence coefficients differ around a common mean (0.6); the hierarchical estimate shrinks the separate fits toward the common mean.
do cscripts/nwlsm_testlib.do
do cscripts/nwlsm_infl_sim.do
local b2s "0.3 0.5 0.7 0.9"
local j 0
tempfile all
foreach b2 of local b2s {
	local ++j
	lsmi_sim, n(40) dir(1) d(2) a0(1.5) b0(0.5) b1(0.6) b2(`b2') b3(-0.4) s2(0.25) g(8) wt(0) seed(`=40+`j'') zsd(2.5)
	nwset __a*, name(hn`j') directed replace
	gen int grp = `j'
	rename (y ylag x) (y ylag x)
	if `j' > 1 {
		append using `all'
	}
	save `all', replace
}
use `all', clear
quietly nwlsmhier hn1 hn2 hn3 hn4, group(grp) influence(y ylag x) neighbors(8) dim(2) nsample(1500) burnin(500) interval(2) seed(3)
matrix M = e(mu_table)
matrix U = e(beta_unpooled)
matrix H = e(beta_hier)
matrix list M
matrix list U
matrix list H
assert e(J) == 4 & e(accept) > 0.05
local ci = colnumb(H, "influence")
* mean of the influence coefficient across networks recovered, and the partially pooled estimates lie between the separate fits and the common mean
assert abs(M[`ci', 1] - 0.6) < 0.35
forvalues j = 1/4 {
	local u = U[`j', `ci']
	local h = H[`j', `ci']
	assert abs(`h' - M[`ci', 1]) <= abs(`u' - M[`ci', 1]) + 0.05
}
assert H[4, `ci'] > H[1, `ci']
di as result "PASS nwlsmhier: simulation recovery and shrinkage"
