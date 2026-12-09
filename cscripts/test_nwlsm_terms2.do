* More ergm terms: asymmetric, dyadcov() for a directed network (three columns), mm(), fixsender, fixreceiver and fixsociality (with fixnodes()), the terms of a two-mode
* network (b1cov(), b2cov(), b1factor(), b2factor(), b1nodematch(), b1nodematchdiff(), b2nodematch(), b2nodematchdiff(), b1sociality, b2sociality) and the node terms
* (nodecov(), nodefactor(), nodematch(), absdiff(), diff() ...) on a two-mode network.
* The stacked design matrix of the call is compared with the design latentnet builds (dev/ref_latentnet_terms2.R): names (after replacing every character other than
* letters, digits and underscore by an underscore, done in the reference script), order and every value on the dyads, tolerance 0. Then error paths.
do cscripts/nwlsm_testlib.do
local ref "$LSM_REPO/dev/ref"
local n 14
local n1 6
lsmt_mknet tn_dir, edges("`ref'/terms_net_dir.csv") n(`n') dir(1)
lsmt_mknet tn_und, edges("`ref'/terms_net_und.csv") n(`n') dir(0)
preserve
import delimited "`ref'/terms_mm.csv", clear varnames(1) asdouble
mkmat *, matrix(mm)
import delimited "`ref'/terms2_bip_B.csv", clear varnames(1) asdouble
mkmat *, matrix(BB)
matrix BT = BB'
clear
svmat double BT
* nwset takes the variables as the first mode: the 6 rows of B (the first mode in R) are the variables
nwset BT*, name(tn_bip) bipartite
import delimited "`ref'/terms2_cases.csv", clear varnames(1) case(preserve) stringcols(_all)
local nc = _N
forvalues i = 1/`nc' {
	local c_`i' = case[`i']
	local net_`i' = net[`i']
	local st_`i' = stata[`i']
}
restore
local nfail 0
local ncases 0
forvalues i = 1/`nc' {
	local case `c_`i''
	local net `net_`i''
	preserve
	if "`net'" == "bip" import delimited "`ref'/terms2_nodes_bip.csv", clear varnames(1)
	else import delimited "`ref'/terms_nodes_`net'.csv", clear varnames(1)
	capture quietly nwlsm tn_`net', `st_`i'' nsample(20) burnin(20) interval(1) pilot(1) plen(10) seed(1) dim(2)
	if _rc {
		di as error "case `case': nwlsm failed with r(" _rc ")"
		local ++nfail
		restore
		continue
	}
	local mine "`e(covariates)'"
	local mine : subinstr local mine "_cons" "", all
	local mine = trim("`mine'")
	mata: Xg = __nwlsm_gX
	import delimited "`ref'/terms2_`case'.csv", clear varnames(1) case(preserve) asdouble
	quietly ds
	local rvars `r(varlist)'
	mkmat `rvars', matrix(RX)
	file open hh using "`ref'/terms2_`case'.csv", read text
	file read hh hline
	file close hh
	mata: st_local("hline", subinstr(subinstr(st_local("hline"), char(34), "", .), ",", " ", .))
	local rn2
	foreach v of local hline {
		local rn2 `rn2' `v'
	}
	restore
	local K : word count `rn2'
	local ok 1
	if "`mine'" != "`rn2'" {
		local ok 0
		di as error "case `case': names  nwlsm [`mine']  latentnet [`rn2']"
	}
	else {
		* the cells that are dyads: off the diagonal, and for a two-mode network between the modes
		if "`net'" == "bip" mata: DY = (J(`n', `n', 1) - I(`n')); DY[1..`n1', 1..`n1'] = J(`n1', `n1', 0); DY[(`n1' + 1)..`n', (`n1' + 1)..`n'] = J(`n' - `n1', `n' - `n1', 0)
		else mata: DY = J(`n', `n', 1) - I(`n')
		forvalues k = 1/`K' {
			mata: st_local("d", strofreal(max(abs(Xg[((`k' - 1) * `n' + 1)..(`k' * `n'), .] - rowshape(st_matrix("RX")[., `k'], `n')) :* DY)))
			if `d' > 0 {
				local ok 0
				di as error "case `case': column `k' differs by `d'"
			}
		}
	}
	local ++ncases
	di as text "case " %-8s "`case'" " (`net', " %2.0f `K' " columns): " cond(`ok', "identical to latentnet", "DIFFERENT")
	if !`ok' local ++nfail
}
di as text "`ncases' cases compared, `nfail' different"
assert `ncases' == `nc' & `nfail' == 0
display "PASS test_nwlsm_terms2"
