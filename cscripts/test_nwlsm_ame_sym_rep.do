* nwame: symmetric networks (symmetric) and replicated networks (several networks, ame_rep) against amen (references dev/ref/ameref_{sym,rep}*.csv from dev/ref_amen_ame.R).
* Posterior means and standard deviations of the coefficients and variance parameters agree within Monte Carlo error, the draws agree in distribution (Kolmogorov-Smirnov), and the
* posterior mean of the multiplicative term correlates with amen's at 0.9 or more.
do cscripts/nwlsm_testlib.do
do cscripts/nwlsm_amelib.do
capture program drop lsmt_amex
program lsmt_amex
	syntax name(name=case), FAMily(string) KIND(string) [R(integer 0) EXTra(string) SKIP(integer 0) VCSKIP(integer 0) NSCAN(integer 60000) TOL(real 4.5)]
	local ref "$LSM_REPO/dev/ref"
	local n 30
	capture matrix drop YY XD MU
	preserve
	import delimited "`ref'/ameref_`case'_y.csv", clear varnames(1) asdouble
	mkmat *, matrix(YY)
	local nrep = rowsof(YY) / `n'
	local nets
	forvalues t = 1/`nrep' {
		mata: st_matrix("Y`t'", st_matrix("YY")[(`t' - 1) * `n' + 1..`t' * `n', .])
		clear
		svmat double Y`t'
		if "`kind'" == "sym" nwset Y`t'*, name(am_`case'`t') undirected valued replace
		else nwset Y`t'*, name(am_`case'`t') directed valued replace
		local nets `nets' am_`case'`t'
		import delimited "`ref'/ameref_`case'_y.csv", clear varnames(1) asdouble
	}
	import delimited "`ref'/ameref_xrc.csv", clear varnames(1) asdouble
	tempfile cov
	save `cov'
	if "`kind'" == "sym" {
		import delimited "`ref'/ameref_xds.csv", clear varnames(1) asdouble
		mkmat *, matrix(XD)
	}
	else {
		import delimited "`ref'/ameref_xdt.csv", clear varnames(1) asdouble
		mkmat *, matrix(XDT)
		forvalues t = 1/`nrep' {
			mata: st_matrix("XD`t'", st_matrix("XDT")[(`t' - 1) * `n' + 1..`t' * `n', .])
			clear
			svmat double XD`t'
			nwset XD`t'*, name(xdt`t') directed valued replace
		}
	}
	restore
	preserve
	use `cov', clear
	if "`kind'" == "sym" quietly nwame `nets', family(`family') r(`r') symmetric rowcov(xr) edgecov(XD) nscan(`nscan') burn(3000) odens(25) seed(7) `extra'
	else quietly nwame `nets', family(`family') r(`r') rowcov(xr) colcov(xc) tvedgecov(xdt) nscan(`nscan') burn(3000) odens(25) seed(7) `extra'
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
	if "`kind'" == "sym" {
		* amen: va (= Sab11) and ve; nwame stores Sab11, Sab12, Sab22, rho, s2
		mata: lsmt_cmp(__ame_mine[., (`p' + 1)], __ame_refv[., 1], "vc", `tol', 0)
		if "`family'" == "nrm" mata: lsmt_cmp(__ame_mine[., (`p' + 5)], __ame_refv[., 2], "vc", `tol', 0)
	}
	else mata: lsmt_cmp(__ame_mine[., (`p' + 1)..(`p' + 5)], __ame_refv, "vc", `tol', `vcskip')
	if `r' > 0 {
		mata: u1 = vec(st_matrix("MU")); u2 = vec(__ame_refu); u1 = select(u1, u2 :< .); u2 = select(u2, u2 :< .); c = correlation((u1, u2)); printf("UVPM correlation %g\n", c[1, 2]); assert(c[1, 2] > 0.9)
	}
	di as result "PASS ame `case'"
end
lsmt_amex symbin0, family(bin) kind(sym)
lsmt_amex symbin1, family(bin) kind(sym) r(1)
lsmt_amex symnrm0, family(nrm) kind(sym)
lsmt_amex symnrm2, family(nrm) kind(sym) r(2)
lsmt_amex repnrm1, family(nrm) kind(rep) r(1)
lsmt_amex repbin0, family(bin) kind(rep)
lsmt_amex repbin1, family(bin) kind(rep) r(1)
lsmt_amex repord0, family(ord) kind(rep)
* frn and cbin with every row full: intercept and row covariate are only weakly identified and the amen chain itself does not mix (a second amen run with another seed gives intercept 1.15 (sd 0.64) and row 0.06 (sd 0.52), the first 0.91 (0.54) and 0.07 (0.39)); they are skipped
lsmt_amex repfrn0, family(frn) kind(rep) extra(odmax(4)) skip(2) vcskip(1)
lsmt_amex repcbin0, family(cbin) kind(rep) extra(odmax(5)) skip(2) vcskip(1)
lsmt_amex reprrl0, family(rrl) kind(rep) skip(1)
display "PASS test_nwlsm_ame_sym_rep"
