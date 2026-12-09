* Self-loop dyads against latentnet's ergmm (dev/ref_latentnet_loops.R, three chains each, 36 actors with self-loops):
*  d: directed, euclidean:  loops loopcov(x) nodeocov(x) nodeicov(z) edgecov(Mx)  = loops + loopcov("x") + sendercov("x") + receivercov("z") + latentcov(Mx)
*  u: undirected:           loops loopfactor(fac) nodecov(x)                      = loops + loopfactor("fac") + socialitycov("x")
* (the bilinear term with self-loops is checked exactly in test_nwlsm_check_loops; ergmm did not finish that fit)
*  e: directed, euclidean2: loops nodefactor(fac) euclidean2                      = euclidean2(d=2) + loops + socialitycov("fac")
* Criterion as in test_nwlsm_terms_fit: the posterior mean of every coefficient and of the log likelihood (four chains of ours) within 4.5 combined standard errors of the mean of
* the three latentnet chains. Then the guards (a network without self-loops, influence(), estat gof and bic) and the default (without a loop option the diagonal is ignored).
do cscripts/nwlsm_testlib.do
capture program drop lsmt_mkloop
program lsmt_mkloop
	syntax name(name=nm), EDGES(string) N(integer) DIR(integer)
	preserve
	import delimited `"`edges'"', clear varnames(1)
	mata: lsmt_edges(`n', `dir')
	restore
	preserve
	clear
	set obs `n'
	forvalues j = 1/`n' {
		quietly gen double __a`j' = .
	}
	mata: st_store(., ., st_matrix("__lsmt_A"))
	if `dir' nwset __a*, name(`nm') directed selfloop
	else nwset __a*, name(`nm') undirected selfloop
	restore
	capture matrix drop __lsmt_A
end
local ref "$LSM_REPO/dev/ref"
lsmt_mkloop lp_d, edges("`ref'/loops_net_d.csv") n(36) dir(1)
lsmt_mkloop lp_u, edges("`ref'/loops_net_u.csv") n(36) dir(0)
preserve
import delimited "`ref'/loops_mx.csv", clear varnames(1) asdouble
mkmat *, matrix(Mx)
restore
preserve
import delimited "`ref'/loops_latentnet.csv", clear varnames(1) case(preserve)
tempfile rf
save `rf'
restore
import delimited "`ref'/loops_nodes.csv", clear varnames(1)
* case: network, options, then the latentnet names of the coefficients in the order of e(covariates) of nwlsm
local o_d "loops loopcov(x) nodeocov(x) nodeicov(z) edgecov(Mx)"
local r_d "(Intercept) latentcov.Mx sendercov.x receivercov.z loops loopcov.x"
local o_u "loops loopfactor(fac) nodecov(x)"
local r_u "(Intercept) socialitycov.x loops loopfactor.fac.b loopfactor.fac.c"
local o_e "euclidean2 loops nodefactor(fac)"
local r_e "(Intercept) socialitycov.fac.b socialitycov.fac.c loops"
local n_d lp_d
local n_u lp_u
local n_e lp_d
local nfail 0
local maxz 0
foreach c in d u e {
	quietly nwlsm `n_`c'', `o_`c'' chains(4) threads(2) nsample(8000) burnin(5000) interval(10) seed(3141)
	assert "`e(loops)'" == "yes"
	local nms "`e(covariates)'"
	local K : word count `nms'
	local KR : word count `r_`c''
	if `K' != `KR' {
		di as error "case `c': nwlsm has `K' coefficients (`nms'), expected `KR'"
		local ++nfail
		continue
	}
	mata: st_matrix("__MC", (mean(LsmSample("beta")), mean(LsmSample("llk")) \ lsm_mcse((LsmSample("beta"), LsmSample("llk")), 4)))
	forvalues k = 1/`K' {
		local nm : word `k' of `nms'
		local rn : word `k' of `r_`c''
		preserve
		use `rf', clear
		quietly keep if case == "`c'" & name == "`rn'"
		quietly count
		if r(N) != 3 {
			di as error "case `c': latentnet has no coefficient `rn' (rows: `r(N)')"
			local ++nfail
			restore
			continue
		}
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
		di as text "case `c' " %-22s "`nm'" ": nwlsm " %8.4f __MC[1, `k'] "  latentnet " %8.4f `rm' "  se " %6.4f `se' "  z = " %5.2f `z'
	}
	preserve
	use `rf', clear
	quietly keep if case == "`c'" & name == "llk"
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
	di as text "case `c' " %-22s "log likelihood" ": nwlsm " %8.2f __MC[1, `kk'] "  latentnet " %8.2f `rm' "  se " %6.3f `se' "  z = " %5.2f `z'
}
di as text "largest z " %5.2f `maxz' ", comparisons failed: `nfail'"
assert `nfail' == 0
* the observed dyads: directed n * n, undirected n (n + 1) / 2
quietly nwlsm lp_d, loops nsample(20) burnin(20) pilot(1) plen(10) seed(1)
assert e(N) == 36 * 36
quietly nwlsm lp_u, loopdyads nsample(20) burnin(20) pilot(1) plen(10) seed(1)
assert e(N) == 36 * 37 / 2
* without a loop option the diagonal is ignored
quietly nwlsm lp_d, nsample(20) burnin(20) pilot(1) plen(10) seed(1)
assert e(N) == 36 * 35 & "`e(loops)'" == ""
* guards
local f "nsample(20) burnin(20) pilot(1) plen(10)"
capture nwlsm lp_d, loops influence(x) `f'
assert _rc == 198
capture nwlsm lp_d, loopcov(nosuch) `f'
assert _rc == 111
capture nwlsm lp_d, loopcov(fac) `f'
assert _rc == 109
quietly nwlsm lp_d, loops `f'
capture estat gof
assert _rc == 198
capture estat bic
assert _rc == 198
lsmt_mknet noloop, edges("`ref'/terms_net_dir.csv") n(14) dir(1)
capture nwlsm noloop, loops `f'
assert _rc == 198
display "PASS test_nwlsm_loops"
