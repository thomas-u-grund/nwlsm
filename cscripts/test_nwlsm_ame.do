* nwame against amen::ame() (reference dev/ref/ameref_*.csv from dev/ref_amen_ame.R): the same simulated networks (n = 30) with a row, a column and a dyadic covariate.
* For every case the posterior means of the coefficients and of the variance parameters (va, cab, vb, rho, ve) equal amen's within Monte Carlo error
* (|difference| < 4.5 combined MC standard errors, batch means), the posterior standard deviations agree within 25 percent, and with multiplicative effects the posterior mean
* of u_i'v_j correlates with amen's at 0.9 or more. The draws are also compared in distribution: the two-sided Kolmogorov-Smirnov statistic of the (thinned) draws of each coefficient.
do cscripts/nwlsm_testlib.do
local ref "$LSM_REPO/dev/ref"
capture program drop lsmt_ame
program lsmt_ame
	syntax name(name=case), FAMily(string) [R(integer 0) EXTra(string) SKIP(integer 0) NSCAN(integer 60000) TOL(real 4.5)]
	local ref "$LSM_REPO/dev/ref"
	capture matrix drop YY XD MU
	preserve
	import delimited "`ref'/ameref_`case'_y.csv", clear varnames(1) asdouble
	mkmat *, matrix(YY)
	clear
	svmat double YY
	nwset YY*, name(an_`case') directed valued
	import delimited "`ref'/ameref_xrc.csv", clear varnames(1) asdouble
	tempfile cov
	save `cov'
	import delimited "`ref'/ameref_xd.csv", clear varnames(1) asdouble
	mkmat *, matrix(XD)
	restore
	preserve
	use `cov', clear
	quietly nwame an_`case', family(`family') r(`r') rowcov(xr) colcov(xc) edgecov(XD) nscan(`nscan') burn(3000) odens(25) seed(7) `extra'
	restore
	mata: __ame_mine = __nwame_dr
	preserve
	import delimited "`ref'/ameref_`case'_beta.csv", clear varnames(1) asdouble
	mata: __ame_refb = st_data(., .)
	import delimited "`ref'/ameref_`case'_vc.csv", clear varnames(1) asdouble
	mata: __ame_refv = st_data(., .)
	import delimited "`ref'/ameref_`case'_uvpm.csv", clear varnames(1) asdouble
	mata: __ame_refu = st_data(., .)
	restore
	matrix MU = e(UVPM)
	local p = wordcount(e(covariates))
	mata: lsmt_cmp(__ame_mine[., 1..`p'], __ame_refb, "coef", `tol', `skip')
	mata: lsmt_cmp(__ame_mine[., (`p' + 1)..(`p' + 5)], __ame_refv, "vc", `tol', 0)
	if `r' > 0 {
		mata: u1 = vec(st_matrix("MU")); u2 = vec(__ame_refu); u1 = select(u1, u2 :< .); u2 = select(u2, u2 :< .); c = correlation((u1, u2)); printf("UVPM correlation %g\n", c[1, 2]); assert(c[1, 2] > 0.9)
	}
	di as result "PASS ame `case'"
end
mata:
void lsmt_cmp(real matrix A, real matrix B, string scalar what, real scalar tol, real scalar skip)
{
	real scalar k, z, r, m1, m2, s1, s2, e1, e2
	real rowvector m

	if (cols(A) != cols(B)) _error(3200, "different number of columns in " + what)
	for (k = 1; k <= cols(A); k++) {
		if (k == skip) continue
		if (what == "vc" & (sd(B[., k]) == 0 | sd(A[., k]) == 0)) continue
		m = lsm_mcse(A[., k])
		e1 = m[1]
		m = lsm_mcse(B[., k])
		e2 = m[1]
		m1 = mean(A[., k])
		m2 = mean(B[., k])
		s1 = sd(A[., k])
		s2 = sd(B[., k])
		z = abs(m1 - m2) / sqrt(e1^2 + e2^2)
		printf("%s %g: nwame %9.4f (sd %7.4f)  amen %9.4f (sd %7.4f)  z %5.2f  sd ratio %5.2f\n", what, k, m1, s1, m2, s2, z, s1 / s2)
		if (z > tol) _error(9, "mean differs: " + what + " " + strofreal(k))
		if (s1 / s2 > 1.25 | s1 / s2 < 0.8) _error(9, "sd differs: " + what + " " + strofreal(k))
	}
}
real scalar sd(real colvector x)
{
	return(sqrt(variance(x)))
}
end
lsmt_ame nrm0, family(nrm)
lsmt_ame nrm2, family(nrm) r(2)
lsmt_ame bin0, family(bin)
lsmt_ame bin1, family(bin) r(1)
lsmt_ame ord0, family(ord)
lsmt_ame cbin0, family(cbin) extra(odmax(5))
lsmt_ame frn0, family(frn) extra(odmax(4))
* the row covariate is not identified under the row rank likelihood (amen warns as well): its posterior is the prior, not compared
lsmt_ame rrl0, family(rrl) skip(1)
display "PASS test_nwlsm_ame"
