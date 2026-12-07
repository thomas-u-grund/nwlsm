* Cluster hyperparameters of clusters(G): zvar(), zdf() (cluster variances), clmeanvar(), clpk() and the multipliers zvarmul(), zdfmul(), clmeanvarmul(), clpkmul().
* Mapping to latentnet's euclidean(d, G, ...): zvar = var, zdf = var.df, clmeanvar = mean.var, clpk = pK, zvarmul = var.mul, zdfmul = var.df.mul,
* clmeanvarmul = mean.var.mul, clpkmul = pK.mul. Checks:
*  1. the prior values nwlsm uses (e(prior_scale), e(prior_df), e(prior_clmeanvar), e(prior_clpk)) equal those of latentnet's ergmm for four settings (dev/ref/clprior_latentnet_prior.csv);
*  2. the defaults written out as multipliers reproduce the default fit exactly (same seed), without clusters zvarmul()/zdfmul() act on the positions' variance;
*  3. posterior means over the four settings agree with latentnet (three chains each, dev/ref_latentnet_clprior.R): the intercept, the mean log likelihood, the sorted cluster
*     variances and mixing proportions and the spread of the positions, within 4.5 combined standard errors (our batch-means error and the spread of the three R chains,
*     the latter at least one tenth of the posterior sd);
*  4. the options change the fit (a tight setting moves the cluster variances), and errors.
do cscripts/nwlsm_testlib.do
local ref "$LSM_REPO/dev/ref"
lsmt_mknet net45, edges("`ref'/clu45_edges.csv") n(45) dir(0)
preserve
import delimited "`ref'/clprior_latentnet_prior.csv", clear varnames(1)
quietly ds, has(type numeric)
mkmat `r(varlist)', matrix(RP)
local pcases default zv mv mul
restore
local opt_default
local opt_zv "zvar(0.4) zdf(25)"
local opt_mv "clmeanvar(0.3) clpk(6)"
local opt_mul "zvarmul(0.5) zdfmul(4) clmeanvarmul(1) clpkmul(3)"
* 1. prior values
local k 0
foreach c in default zv mv mul {
	local ++k
	quietly nwlsm net45, clusters(3) nsample(100) burnin(100) seed(1) `opt_`c''
	local ok 1
	local j 0
	foreach p in scale df clmeanvar clpk {
		local ++j
		local mine = e(prior_`p')   // the macro holds seven digits
		local rr = RP[`k', `j']
		if abs(`mine' - `rr') > 1e-6 * max(1, abs(`rr')) local ok 0
		di as text "case `c' prior_`p': nwlsm " %10.6f `mine' "  latentnet " %10.6f `rr'
	}
	assert `ok'
}
* 2. defaults written as multipliers
quietly nwlsm net45, clusters(3) nsample(300) burnin(300) seed(5)
matrix b0 = e(b)
matrix t0 = e(vsummary)
quietly nwlsm net45, clusters(3) nsample(300) burnin(300) seed(5) zvarmul(0.125) zdfmul(1) clmeanvarmul(2) clpkmul(1)
assert mreldif(b0, e(b)) == 0
assert mreldif(t0, e(vsummary)) == 0
* an explicit value equal to the default (n = 45, G = 3, d = 2: scale 1.875, mean variance 11.25, pK sqrt(15))
quietly nwlsm net45, clusters(3) nsample(300) burnin(300) seed(5) zvar(1.875) clmeanvar(11.25) clpk(`=sqrt(15)') zdf(`=sqrt(15)')
assert mreldif(b0, e(b)) == 0
* without clusters, zvarmul()/zdfmul() set the prior of the variance of the positions
quietly nwlsm net45, nsample(300) burnin(300) seed(5)
matrix b1 = e(b)
scalar ps0 = e(prior_scale)
quietly nwlsm net45, nsample(300) burnin(300) seed(5) zvarmul(0.125) zdfmul(1)
assert mreldif(b1, e(b)) == 0
quietly nwlsm net45, nsample(300) burnin(300) seed(5) zvarmul(0.5) zdfmul(2)
assert abs(e(prior_scale) - 4 * ps0) < 1e-9
* 3. posterior means against latentnet
mata:
mata set matastrict off
real colvector lsmt_clstats(real scalar ch, | string scalar dummy)
{
	real matrix B, S2, L, Z
	real colvector llk
	real scalar S, n, i, d
	real colvector sp, x
	real matrix M, SE

	B = LsmSample("beta"); S2 = LsmSample("s2"); L = LsmSample("lambda"); Z = LsmSample("Z"); llk = LsmSample("llk")
	S = rows(B); n = cols(Z) / 2
	sp = J(S, 1, 0)
	for (i = 1; i <= S; i++) {
		S2[i, .] = sort(S2[i, .]', 1)'
		L[i, .] = sort(L[i, .]', 1)'
		x = colshape(Z[i, .], 2)
		x = x :- mean(x)
		sp[i] = mean(rowsum(x :^ 2))
	}
	M = (B[., 1], llk, S2, L, sp)
	SE = lsm_mcse(M, ch)
	st_matrix("__MS", (mean(M) \ SE \ sqrt(diagonal(variance(M)))'))
	return(1)
}
end
preserve
import delimited "`ref'/clprior_latentnet.csv", clear varnames(1)
tempfile rf
save `rf'
restore
local stats intercept llk v1 v2 v3 l1 l2 l3 spread
local nfail 0
local maxz 0
foreach c in default zv mv mul {
	quietly nwlsm net45, clusters(3) nsample(8000) burnin(5000) interval(10) chains(4) threads(2) seed(31415) `opt_`c''
	mata: lsmt_clstats(4)
	local j 0
	foreach s of local stats {
		local ++j
		preserve
		use `rf', clear
		quietly keep if case == "`c'" & stat == "`s'"
		quietly summarize mean
		local rm = r(mean)
		local rse = r(sd) / sqrt(3)
		quietly summarize sd
		local rsd = r(mean)
		restore
		local se = sqrt(__MS[2, `j']^2 + max(`rse', 0.1 * `rsd')^2)
		local z = abs(__MS[1, `j'] - `rm') / `se'
		if `z' > `maxz' local maxz = `z'
		if `z' > 4.5 local ++nfail
		di as text "case `c' `s': nwlsm " %9.4f __MS[1, `j'] "  latentnet " %9.4f `rm' "  se " %7.4f `se' "  z = " %5.2f `z'
	}
}
di as text "largest z " %5.2f `maxz' ", comparisons failed: `nfail'"
assert `nfail' == 0
* 4. the options act: a tight prior on the cluster variances moves them
quietly nwlsm net45, clusters(3) nsample(400) burnin(400) seed(5)
matrix VV = e(vsummary)
scalar v0 = VV[1, 1]
quietly nwlsm net45, clusters(3) nsample(400) burnin(400) seed(5) zvar(0.05) zdf(400)
matrix VV = e(vsummary)
assert VV[1, 1] < v0 / 2
* errors
foreach o in "zvarmul(0)" "zdfmul(-2)" "clmeanvar(0)" "clpkmul(0)" {
	capture nwlsm net45, clusters(3) nsample(50) burnin(50) `o'
	assert _rc == 198
}
capture nwlsm net45, nsample(50) burnin(50) clpk(3)
assert _rc == 198
capture nwlsm net45, nsample(50) burnin(50) clmeanvarmul(3)
assert _rc == 198
display "PASS test_nwlsm_clprior"
