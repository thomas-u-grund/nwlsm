* density and meandeg (latentnet: they replace the intercept) against ergmm (dev/ref_latentnet_density.R, 30 actors, three chains each):
*  dd: directed density, du: undirected density, dm: directed meandeg, um: undirected meandeg.
* The posterior mean of the coefficient within 4.5 combined standard errors of the mean of the three latentnet chains; the coefficient equals the intercept times the number of dyads (density) or the
* actors / 2 (undirected meandeg) or the actors (directed meandeg); error paths.
do cscripts/nwlsm_testlib.do
local ref "$LSM_REPO/dev/ref"
lsmt_mknet dn_d, edges("`ref'/dens_net_d.csv") n(30) dir(1)
lsmt_mknet dn_u, edges("`ref'/dens_net_u.csv") n(30) dir(0)
preserve
import delimited "`ref'/dens_latentnet.csv", clear varnames(1) case(preserve)
tempfile rf
save `rf'
restore
local n_dd dn_d
local n_du dn_u
local n_dm dn_d
local n_um dn_u
local o_dd density
local o_du density
local o_dm meandeg
local o_um meandeg
local f_dd = 30 * 29
local f_du = 30 * 29 / 2
local f_dm = 30
local f_um = 30 / 2
local nfail 0
foreach c in dd du dm um {
	quietly nwlsm `n_`c'', `o_`c'' chains(4) threads(2) nsample(8000) burnin(5000) interval(10) seed(2718)
	assert "`e(intercept)'" == "`o_`c''"
	assert "`: colnames e(b)'" == "`o_`c''"
	matrix S = e(summary)
	preserve
	use `rf', clear
	quietly keep if case == "`c'" & name == "`o_`c''"
	assert _N == 3
	quietly summarize mean
	local rm = r(mean)
	local rse = r(sd) / sqrt(3)
	quietly summarize sd
	local rsd = r(mean)
	restore
	local se = sqrt(S[1, 3]^2 + max(`rse', 0.1 * `rsd')^2)
	local z = abs(S[1, 1] - `rm') / `se'
	di as text "case `c' `o_`c'': nwlsm " %9.3f S[1, 1] "  latentnet " %9.3f `rm' "  se " %7.3f `se' "  z = " %5.2f `z'
	if `z' > 4.5 local ++nfail
	* the same fit with the intercept: coefficient = intercept times the factor
	quietly nwlsm `n_`c'', chains(4) threads(2) nsample(8000) burnin(5000) interval(10) seed(2718)
	matrix S0 = e(summary)
	assert abs(S[1, 1] - `f_`c'' * S0[1, 1]) < 1e-6 * abs(S[1, 1])
	assert abs(S[1, 2] - `f_`c'' * S0[1, 2]) < 1e-6 * abs(S[1, 2])
}
assert `nfail' == 0
local f "nsample(20) burnin(20) pilot(1) plen(10)"
capture nwlsm dn_d, density meandeg `f'
assert _rc == 198
capture nwlsm dn_d, density mle `f'
assert _rc == 198
capture nwlsm dn_d, meandeg priormean(_cons 1) `f'
assert _rc == 198
display "PASS test_nwlsm_density"
