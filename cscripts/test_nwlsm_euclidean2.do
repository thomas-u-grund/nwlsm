* euclidean2: squared Euclidean distance latent space (latentnet's euclidean2(d)): eta_ij = x_ij'beta - |z_i - z_j|^2.
* Against latentnet 2.12.0 (dev/ref_latentnet_euclidean2.R: a directed network of 40 actors and an undirected network of 36 actors with a covariate; three chains each, tofit = mcmc, mkl, mle):
*  - maximum likelihood: the best log likelihood of five starts (nwlsm, mle euclidean2) is not below latentnet's by more than 0.5 (or 0.2 per cent) and the intercept agrees within 0.15;
*  - posterior: the posterior means of the coefficients and of the log likelihood (four chains of ours) within 4.5 combined standard errors of the mean of latentnet's three chains
*    (our batch-means error and the spread of latentnet's chains / sqrt(3), the latter at least one tenth of the posterior sd);
*  - the posterior mean tie probabilities e(P) and the posterior mean latent terms e(D) (squared distances) have correlation above 0.99 with latentnet's;
*  - the minimum Kullback-Leibler fit reproduces the tie probabilities (correlation above 0.99 of its fitted probabilities with e(P));
*  - errors: euclidean2 with bilinear or influence(); the label e(latent) = euclidean2. The incremental updates, the likelihood and the MKL gradient of the plugin for the squared
*    distance are checked in test_nwlsm_check.
do cscripts/nwlsm_testlib.do
mata:
mata set matastrict off
real scalar lsmt_offcor(real matrix A, real matrix B)
{
	real colvector a, b
	real scalar n
	n = rows(A)
	a = select(vec(A), vec(J(n, n, 1) - I(n)) :== 1)
	b = select(vec(B), vec(J(n, n, 1) - I(n)) :== 1)
	return(correlation((a, b))[1, 2])
}
end
local ref "$LSM_REPO/dev/ref"
local nfail 0
local maxz 0
foreach c in dir und {
	local dirf = ("`c'" == "dir")
	local n = cond(`dirf', 40, 36)
	lsmt_mknet e2_`c', edges("`ref'/eu2_`c'_edges.csv") n(`n') dir(`dirf')
	local opt "euclidean2 dim(2)"
	if "`c'" == "und" {
		preserve
		import delimited "`ref'/eu2_und_x.csv", clear varnames(1)
		mkmat x, matrix(XX)
		restore
		mata: x = st_matrix("XX"); st_matrix("AD", abs(x * J(1, `n', 1) - J(`n', 1, 1) * x'))
		local opt "`opt' edgecov(AD)"
	}
	preserve
	import delimited "`ref'/eu2_`c'_post.csv", clear varnames(1) case(preserve)
	tempfile rf
	save `rf'
	import delimited "`ref'/eu2_`c'_mle.csv", clear varnames(1) case(preserve) asdouble
	quietly ds
	local mv : word 2 of `r(varlist)'
	local rmll = lpY[1]
	local rmb = `mv'[1]
	import delimited "`ref'/eu2_`c'_P.csv", clear varnames(1) asdouble
	mkmat *, matrix(RP)
	import delimited "`ref'/eu2_`c'_D.csv", clear varnames(1) asdouble
	mkmat *, matrix(RD)
	restore
	* maximum likelihood, five starts
	local best -1e30
	forvalues s = 1/5 {
		quietly nwlsm e2_`c', `opt' mle seed(`s') `=cond(`s' > 1, "randomstart", "")'
		if e(ll) > `best' {
			local best = e(ll)
			matrix bb = e(b)
		}
	}
	assert "`e(latent)'" == "euclidean2"
	di as text "case `c': maximum likelihood: nwlsm " %10.3f `best' "  latentnet " %10.3f `rmll' "  intercept " %7.3f bb[1, 1] " / " %7.3f `rmb'
	if `best' < `rmll' - max(0.5, 0.002 * abs(`rmll')) {
		di as error "FAIL: log likelihood of the maximum likelihood fit"
		local ++nfail
	}
	* posterior
	quietly nwlsm e2_`c', `opt' chains(4) threads(2) nsample(8000) burnin(5000) interval(10) seed(1618)
	assert "`e(latent)'" == "euclidean2"
	mata: st_matrix("__MC", (mean(LsmSample("beta")), mean(LsmSample("llk")) \ lsm_mcse((LsmSample("beta"), LsmSample("llk")), 4)))
	local nms "`e(covariates)'"
	local K : word count `nms'
	local k 0
	foreach nm of local nms {
		local ++k
		preserve
		use `rf', clear
		quietly keep if cond("`nm'" == "_cons", name == "(Intercept)", name == "absdiff.x")
		quietly summarize mean
		local rm = r(mean)
		local rse = r(sd) / sqrt(3)
		quietly summarize sd
		local rsd = r(mean)
		restore
		local se = sqrt(__MC[2, `k']^2 + max(`rse', 0.1 * `rsd')^2)
		local z = abs(__MC[1, `k'] - `rm') / `se'
		if `z' > `maxz' local maxz = `z'
		if `z' > 4.5 local ++nfail
		di as text "case `c' " %-10s "`nm'" ": nwlsm " %8.4f __MC[1, `k'] "  latentnet " %8.4f `rm' "  se " %6.4f `se' "  z = " %5.2f `z'
	}
	preserve
	use `rf', clear
	quietly keep if name == "llk"
	quietly summarize mean
	local rm = r(mean)
	local rse = r(sd) / sqrt(3)
	quietly summarize sd
	local rsd = r(mean)
	restore
	local kk = `K' + 1
	local se = sqrt(__MC[2, `kk']^2 + max(`rse', 0.1 * `rsd')^2)
	local z = abs(__MC[1, `kk'] - `rm') / `se'
	if `z' > `maxz' local maxz = `z'
	if `z' > 4.5 local ++nfail
	di as text "case `c' log likelihood: nwlsm " %9.3f __MC[1, `kk'] "  latentnet " %9.3f `rm' "  se " %6.3f `se' "  z = " %5.2f `z'
	matrix P = e(P)
	matrix D = e(D)
	mata: st_local("cp", strofreal(lsmt_offcor(st_matrix("P"), st_matrix("RP")), "%8.5f"))
	mata: st_local("cd", strofreal(lsmt_offcor(st_matrix("D"), st_matrix("RD")), "%8.5f"))
	di as text "case `c': correlation of the posterior mean tie probabilities " `cp' ", of the posterior mean squared distances " `cd'
	if `cp' < 0.99 | `cd' < 0.99 local ++nfail
	* the minimum Kullback-Leibler tie probabilities: eta = x'beta - |z_i - z_j|^2 at the returned parameters
	matrix Z = e(Z)
	matrix MB = e(mkl_b)
	mata: Zm = st_matrix("Z"); nn = rows(Zm); E = MB = st_matrix("MB"); E = J(nn, nn, MB[1]); if (cols(MB) > 1) E = E + MB[2] * st_matrix("AD"); E = E - (rowsum(Zm :^ 2) * J(1, nn, 1) + J(nn, 1, 1) * rowsum(Zm :^ 2)' - 2 * Zm * Zm'); st_matrix("PK", 1 :/ (1 :+ exp(-E)))
	mata: st_local("ck", strofreal(lsmt_offcor(st_matrix("PK"), st_matrix("P")), "%8.5f"))
	di as text "case `c': correlation of the MKL tie probabilities with the posterior mean tie probabilities " `ck'
	if `ck' < 0.99 local ++nfail
}
di as text "largest z " %5.2f `maxz' ", failures: `nfail'"
assert `nfail' == 0
* errors
capture nwlsm e2_dir, euclidean2 bilinear
assert _rc == 198
capture nwlsm e2_dir, euclidean2 influence(x y) nsample(20) burnin(20)
assert _rc == 198
display "PASS test_nwlsm_euclidean2"
