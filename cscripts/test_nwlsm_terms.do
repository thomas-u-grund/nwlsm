* ergm covariate terms: nodefactor(), nodeifactor(), nodeofactor(), nodematchdiff(), nodematch() with levels()/keep(), nodemix(), absdiffcat(), absdiff() with abspow(), diff()
* (diffdir(), diffsign()), smalldiff() (smallcutoff()), attrcov(), dyadcov() (undirected), hamming(), and the force.factor behaviour of latentnet's sendercov, receivercov and
* socialitycov for factor variables (nodeofactor, nodeifactor, nodefactor).
* The stacked design matrix of the call (the covariate blocks the sampler receives) is compared with the design latentnet builds (ergmMPLE(output = "array")$predictor with NA
* set to 0, the upper triangle copied to the lower for undirected networks; dev/ref_latentnet_terms.R): names (after replacing every character other than letters, digits and
* underscore by an underscore), order and every off-diagonal value, tolerance 0 (1e-15 for a fractional power), for 47 cases on a directed and an undirected network of 14 actors with a numeric, a string and
* a binary node variable. The diagonal is not a dyad. ergm refuses an attribute with missing values and so does nwlsm. Then error paths.
do cscripts/nwlsm_testlib.do
local ref "$LSM_REPO/dev/ref"
local n 14
lsmt_mknet tn_dir, edges("`ref'/terms_net_dir.csv") n(`n') dir(1)
lsmt_mknet tn_und, edges("`ref'/terms_net_und.csv") n(`n') dir(0)
lsmt_mknet refd, edges("`ref'/terms_refd.csv") n(`n') dir(1)
lsmt_mknet refu, edges("`ref'/terms_refu.csv") n(`n') dir(0)
preserve
import delimited "`ref'/terms_M3.csv", clear varnames(1) asdouble
mkmat *, matrix(M3)
import delimited "`ref'/terms_mm.csv", clear varnames(1) asdouble
mkmat *, matrix(mm)
import delimited "`ref'/terms_cases.csv", clear varnames(1) case(preserve) stringcols(_all)
local nc = _N
forvalues i = 1/`nc' {
	local c_`i' = case[`i']
	local net_`i' = net[`i']
	local st_`i' = stata[`i']
	local rn_`i' = rename[`i']
}
restore
local nfail 0
local ncases 0
forvalues i = 1/`nc' {
	local case `c_`i''
	local net `net_`i''
	preserve
	import delimited "`ref'/terms_nodes_`net'.csv", clear varnames(1)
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
	import delimited "`ref'/terms_`case'.csv", clear varnames(1) case(preserve) asdouble
	quietly ds
	local rvars `r(varlist)'
	mkmat `rvars', matrix(RX)
	* the names of latentnet from the header line of the file, as nwlsm writes names (every other character an underscore), with the renamed prefix
	file open hh using "`ref'/terms_`case'.csv", read text
	file read hh hline
	file close hh
	mata: st_local("hline", subinstr(subinstr(st_local("hline"), char(34), "", .), ",", " ", .))
	local rn2
	foreach v of local hline {
		if "`rn_`i''" != "" {
			local from = substr("`rn_`i''", 1, strpos("`rn_`i''", "=") - 1)
			local to = substr("`rn_`i''", strpos("`rn_`i''", "=") + 1, .)
			local v = subinstr("`v'", "`from'", "`to'", 1)
		}
		mata: st_local("v", lsm_cleanname("`v'"))
		local rn2 `rn2' `v'
	}
	restore
	local K : word count `rn2'
	local ok 1
	* tolerance 0; only a fractional power may differ in the last bit (pow() of the C library against R's own)
	local tol = cond("`case'" == "pow05", 1e-15, 0)
	if "`case'" == "many" {
		* the columns are in the order of the options, not of the formula: compare by name
		local nm : word count `mine'
		if `nm' != `K' local ok 0
		forvalues k = 1/`K' {
			local nmk : word `k' of `rn2'
			local pos : list posof "`nmk'" in mine
			if `pos' == 0 local ok 0
			else {
				mata: st_local("d", strofreal(max(abs(Xg[((`pos' - 1) * `n' + 1)..(`pos' * `n'), .] - rowshape(st_matrix("RX")[., `k'], `n')) :* (1 :- I(`n')))))
				if `d' > `tol' local ok 0
			}
		}
	}
	else {
		if "`mine'" != "`rn2'" local ok 0
		if `ok' {
			forvalues k = 1/`K' {
				mata: st_local("d", strofreal(max(abs(Xg[((`k' - 1) * `n' + 1)..(`k' * `n'), .] - rowshape(st_matrix("RX")[., `k'], `n')) :* (1 :- I(`n')))))
				if `d' > `tol' local ok 0
			}
		}
		else di as error "case `case': names  nwlsm [`mine']  latentnet [`rn2']"
	}
	local ++ncases
	di as text "case " %-8s "`case'" " (`net', " %2.0f `K' " columns): " cond(`ok', "identical to latentnet", "DIFFERENT")
	if !`ok' local ++nfail
}
di as text "`ncases' cases compared, `nfail' different"
assert `ncases' == `nc' & `nfail' == 0
* ergm refuses a node attribute with missing values; so does nwlsm
preserve
import delimited "`ref'/terms_nodes_dir.csv", clear varnames(1)
replace num = . in 3
foreach o in "nodefactor(num)" "absdiffcat(num)" "diff(num)" "smalldiff(num) smallcutoff(1)" "absdiff(num) abspow(2)" {
	capture nwlsm tn_dir, `o' nsample(20) burnin(20) pilot(1) plen(10)
	assert _rc == 416
}
replace fac = "" in 3
foreach o in "nodefactor(fac)" "nodemix(fac)" "nodematchdiff(fac)" {
	capture nwlsm tn_dir, `o' nsample(20) burnin(20) pilot(1) plen(10)
	assert _rc == 416
}
restore
* error paths
preserve
import delimited "`ref'/terms_nodes_dir.csv", clear varnames(1)
local f "nsample(20) burnin(20) pilot(1) plen(10)"
capture nwlsm tn_und, nodeifactor(fac) `f'
assert _rc == 198
capture nwlsm tn_und, nodeofactor(fac) `f'
assert _rc == 198
capture nwlsm tn_dir, diff(fac) `f'
assert _rc == 109
capture nwlsm tn_dir, absdiffcat(fac) `f'
assert _rc == 109
capture nwlsm tn_dir, nodefactor(fac) levels(fac: zz) `f'
assert _rc == 198
capture nwlsm tn_dir, nodefactor(fac) keep(fac: 7) `f'
assert _rc == 198
capture nwlsm tn_dir, nodefactor(nosuch) `f'
assert _rc == 111
capture nwlsm tn_dir, attrcov(fac M3 grp) `f'
assert _rc == 198
matrix BAD = J(2, 2, 1)
capture nwlsm tn_dir, attrcov(fac BAD) `f'
assert _rc == 198
* dyadcov() for a directed network (three columns) is available since the further terms of ergm (test_nwlsm_terms2)
capture nwlsm tn_dir, dyadcov(nosuchmatrix) `f'
assert _rc == 198
capture nwlsm tn_und, smalldiff(num) `f'
assert _rc == 198
capture nwlsm tn_und, abspow(2) `f'
assert _rc == 198
capture nwlsm tn_und, diff(num) diffdir(x) `f'
assert _rc == 198
capture nwlsm tn_und, diff(num) diffsign(x) `f'
assert _rc == 198
capture nwlsm tn_und, hamming(tn_dir) hamming(nosuchnet) `f'
assert _rc == 198
drop in 1
capture nwlsm tn_dir, nodefactor(fac) `f'
assert _rc == 198
restore
display "PASS test_nwlsm_terms"
