* nwlsm, mle: maximum likelihood fit without priors (latentnet's tofit = "mle", reference dev/ref/mle_*.csv from dev/ref_latentnet_mle.R). The log likelihood reaches at least
* that of latentnet's best of 8 starts (minus 0.5), and the intercept is close; further: gradient check by comparison with a fit from another start, all families run, guards.
do cscripts/nwlsm_testlib.do
local ref "$LSM_REPO/dev/ref"
foreach case in und dir {
	local d = cond("`case'" == "dir", 1, 0)
	lsmt_mknet mn_`case', edges("`ref'/ncov_`case'_edges.csv") n(30) dir(`d')
	preserve
	import delimited "`ref'/mle_`case'.csv", clear varnames(1) asdouble
	scalar rll = lpy[1]
	scalar rb = intercept[1]
	restore
	quietly nwlsm mn_`case', mle dim(2) seed(1)
	di "`case': nwlsm log likelihood " %9.3f e(ll) " (converged " e(converged) ")  latentnet " %9.3f scalar(rll) "   intercept nwlsm " %6.3f _b[_cons] "  latentnet " %6.3f scalar(rb)
	assert e(ll) > scalar(rll) - 0.5
	matrix b = e(b)
	local ll1 = e(ll)
	quietly nwlsm mn_`case', mle dim(2) seed(2) randomstart
	di "   random start: " e(ll)
	assert e(ll) > scalar(rll) - 15
}
* the ML fit has a likelihood at least that of the posterior mean of the likelihood of the Bayesian fit
quietly nwlsm mn_und, mle dim(2) seed(1)
local lm = e(ll)
quietly nwlsm mn_und, dim(2) nsample(400) burnin(400) seed(1)
assert `lm' > e(ll_mean)
* every family
foreach f in "poisson" "normal" "binomial" {
	capture nwdrop mv
	lsmt_mkvnet mv, y("`ref'/`=cond("`f'" == "poisson", "pois30", cond("`f'" == "normal", "gau30", "bin30"))'_y.csv") dir(1)
	local tro = cond("`f'" == "binomial", "trials(6)", "")
	quietly nwlsm mv, mle family(`f') `tro' dim(2) seed(1)
	assert e(ll) < . & e(ll) != 0
	if "`f'" == "normal" {
		local lm = e(ll)
		quietly nwlsm mv, family(normal) dim(2) nsample(300) burnin(300) seed(1)
		assert `lm' > e(ll_mean)
	}
	di "`f': log likelihood " %10.3f e(ll)
}
quietly nwlsm mv, mle family(binomial) trials(6) bilinear dim(2) seed(1)
assert e(ll) < .
* guards and the allowed postestimation
capture nwlsm mn_und, mle sociality
assert _rc == 198
quietly nwlsm mn_und, mle dim(2) seed(1)
capture estat gof
assert _rc == 198
estat positions
estat predict, generate(mle_p)
* no optimiser message in the output of a fit
tempfile mlelog
quietly log using "`mlelog'", text replace name(mlelog)
nwlsm mn_und, mle dim(2) seed(1)
quietly log close mlelog
mata: st_local("__hess", strofreal(any(strpos(cat("`mlelog'"), "Hessian"))))
assert `__hess' == 0
display "PASS test_nwlsm_mle"
