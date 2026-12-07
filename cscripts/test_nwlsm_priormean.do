* priormean() / priorvar() / noadjustvar: per-coefficient prior of latentnet's ergmm.prior (beta.mean, beta.var, adjust.beta.var).
*  - default: no option gives the same posterior as before (checked against release 1.1.1 by the regression harness); priormean(_cons 0) is the default and gives the identical fit;
*  - a very tight prior (variance 1e-6) at a mean m pins the coefficient: the posterior mean equals m within 1e-3 and its sd is about 1e-3;
*  - the stored prior e(prior_beta) holds means and variances; the variance of a covariate is divided by its mean square unless noadjustvar;
*  - a normal prior of mean 1.5 and variance 0.5 on the intercept against latentnet (dev/ref_latentnet_priormean.R) within 4.5 combined standard errors;
*  - errors: unknown coefficient, odd number of tokens, non-positive variance, with mle.
do cscripts/nwlsm_testlib.do
local ref "$LSM_REPO/dev/ref"
lsmt_mknet pm, edges("`ref'/eu2_und_edges.csv") n(36) dir(0)
preserve
import delimited "`ref'/eu2_und_x.csv", clear varnames(1)
mkmat x, matrix(XX)
restore
mata: x = st_matrix("XX"); st_matrix("AD", abs(x * J(1, 36, 1) - J(36, 1, 1) * x'))
local o "edgecov(AD) nsample(1500) burnin(1000) seed(5)"
quietly nwlsm pm, `o'
matrix b0 = e(b)
quietly nwlsm pm, `o' priormean(_cons 0)
matrix b1 = e(b)
assert mreldif(b0, b1) == 0
* tight prior
quietly nwlsm pm, `o' priormean(_cons 2 edgecov_AD -1) priorvar(_cons 1e-6 edgecov_AD 1e-6) noadjustvar
matrix bt = e(b)
assert abs(bt[1,1] - 2) < 1e-3 & abs(bt[1,2] + 1) < 1e-3
matrix PB = e(prior_beta)
assert PB[1,1] == 2 & PB[2,1] == 1e-6 & PB[1,2] == -1 & PB[2,2] == 1e-6
* adjustment of the variance
quietly nwlsm pm, `o' priorvar(edgecov_AD 3)
matrix PA = e(prior_beta)
quietly nwlsm pm, `o' priorvar(edgecov_AD 3) noadjustvar
matrix PN = e(prior_beta)
assert PN[2,2] == 3 & PN[2,1] == 9
assert PA[2,2] != 3
* chains: prior mean works with chains and the intercept shifts toward the prior
quietly nwlsm pm, `o' priormean(_cons 6) priorvar(_cons 0.01) noadjustvar
matrix bs = e(b)
assert bs[1,1] > b0[1,1] + 1
* against latentnet: four chains of ours, three of latentnet's, normal priors N(1.5, 0.5) and N(0.2, 0.3) with adjust.beta.var = FALSE
quietly nwlsm pm, edgecov(AD) priormean(_cons 1.5 edgecov_AD 0.2) priorvar(_cons 0.5 edgecov_AD 0.3) noadjustvar chains(4) threads(2) nsample(8000) burnin(5000) interval(10) seed(77)
mata: st_matrix("__MC", (mean(LsmSample("beta")), mean(LsmSample("llk")) \ lsm_mcse((LsmSample("beta"), LsmSample("llk")), 4)))
preserve
import delimited "`ref'/pm_post.csv", clear varnames(1) case(preserve)
tempfile rf
save `rf'
restore
local maxz 0
local k 0
foreach nm in b1 b2 llk {
	local ++k
	preserve
	use `rf', clear
	quietly keep if name == "`nm'"
	quietly summarize mean
	local rm = r(mean)
	local rse = r(sd) / sqrt(3)
	quietly summarize sd
	local rsd = r(mean)
	restore
	local se = sqrt(__MC[2, `k']^2 + max(`rse', 0.1 * `rsd')^2)
	local z = abs(__MC[1, `k'] - `rm') / `se'
	if `z' > `maxz' local maxz = `z'
	di as text "`nm': nwlsm " %9.4f __MC[1, `k'] "  latentnet " %9.4f `rm' "  se " %6.4f `se' "  z = " %5.2f `z'
}
di as text "largest z " %5.2f `maxz'
assert `maxz' < 4.5
* errors
capture nwlsm pm, `o' priormean(nothere 1)
assert _rc == 198
capture nwlsm pm, `o' priormean(_cons)
assert _rc == 198
capture nwlsm pm, `o' priorvar(_cons -1)
assert _rc == 198
capture nwlsm pm, `o' mle priormean(_cons 1)
assert _rc == 198
capture nwlsm pm, `o' noadjustvar
assert _rc == 198
display "PASS test_nwlsm_priormean"
