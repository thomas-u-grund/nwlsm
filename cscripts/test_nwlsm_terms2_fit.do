* Two fits with the further ergm terms against latentnet's ergmm (dev/ref_latentnet_termsfit2.R, three chains each, 40 actors):
*  directed:   asymmetric dyadcov(Mx) mm(grp) fixsender nodes(2 3)  = ergmm(~euclidean(d=2) + asymmetric + dyadcov(Mx) + mm("grp") + sender(nodes=c(2,3)))
*  undirected: mm(fac) fixsociality nodes(2 3 4)                      = ergmm(~euclidean(d=2) + mm("fac") + sociality(nodes=c(2,3,4)))
* Criterion: the posterior mean of every coefficient and of the log likelihood (four chains of ours) within 4.5 combined standard errors of the mean of the three latentnet chains
* (our batch-means error and the spread of the latentnet chains / sqrt(3), the latter at least one tenth of the posterior sd).
do cscripts/nwlsm_testlib.do
mata:
mata set matastrict off
string colvector lsmt_cleanvec(string colvector v)
{
	string colvector r
	real scalar k
	r = v
	for (k = 1; k <= rows(v); k++) r[k] = lsm_cleanname(v[k])
	return(r)
}
end
local ref "$LSM_REPO/dev/ref"
lsmt_mknet tf_d, edges("`ref'/termsfit2_net_d.csv") n(40) dir(1)
lsmt_mknet tf_u, edges("`ref'/termsfit2_net_u.csv") n(40) dir(0)
preserve
import delimited "`ref'/termsfit2_latentnet.csv", clear varnames(1) case(preserve)
tempfile rf
save `rf'
restore
preserve
import delimited "`ref'/termsfit2_mx.csv", clear varnames(1) asdouble
mkmat *, matrix(Mx)
restore
import delimited "`ref'/termsfit2_nodes.csv", clear varnames(1)
local o_d "asymmetric dyadcov(Mx) mm(grp) fixsender nodes(2 3)"
local o_u "mm(fac) fixsociality nodes(2 3 4)"
local nfail 0
local maxz 0
foreach c in d u {
	quietly nwlsm tf_`c', `o_`c'' chains(4) threads(2) nsample(8000) burnin(5000) interval(10) seed(2718)
	local nms "`e(covariates)'"
	mata: st_matrix("__MC", (mean(LsmSample("beta")), mean(LsmSample("llk")) \ lsm_mcse((LsmSample("beta"), LsmSample("llk")), 4)))
	local K : word count `nms'
	local k 0
	foreach nm of local nms {
		local ++k
		* latentnet's name of this column
		local rname "`nm'"
		if "`nm'" == "_cons" local rname "(Intercept)"
		preserve
		use `rf', clear
		quietly gen str60 clean = name
		mata: st_sstore(., "clean", lsmt_cleanvec(st_sdata(., "name")))
		quietly keep if case == "`c'" & (clean == "`=cond("`nm'" == "_cons", "_Intercept_", "`nm'")'" | (name == "llk" & "`nm'" == "llk"))
		quietly count
		if r(N) != 3 {
			di as error "case `c': latentnet has no coefficient `nm' (rows: `r(N)')"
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
		di as text "case `c' " %-26s "`nm'" ": nwlsm " %8.4f __MC[1, `k'] "  latentnet " %8.4f `rm' "  se " %6.4f `se' "  z = " %5.2f `z'
	}
	* log likelihood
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
	di as text "case `c' " %-26s "log likelihood" ": nwlsm " %8.2f __MC[1, `kk'] "  latentnet " %8.2f `rm' "  se " %6.3f `se' "  z = " %5.2f `z'
}
di as text "largest z " %5.2f `maxz' ", comparisons failed: `nfail'"
assert `nfail' == 0
display "PASS test_nwlsm_terms2_fit"
