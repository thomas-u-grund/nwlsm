* nodecov(), nodeocov(), nodeicov(), nodematch(): node covariate main effects (latentnet / ergm terms of the same names).
* Each equals the fit with the corresponding edge covariate matrix (same seed, identical draws); errors for undirected nodeocov/nodeicov,
* non-numeric variables (not nodematch), missing values and a wrong number of observations.
do cscripts/nwlsm_testlib.do
set seed 31
clear
set obs 16
forvalues j = 1/16 {
	gen double __a`j' = runiform() < 0.3
}
gen double age = 20 + floor(runiform() * 30)
gen byte grp = 1 + (runiform() < .4)
gen str3 team = cond(runiform() < .5, "red", "blue")
local fast "dim(2) nsample(300) burnin(300) pilot(2) plen(50) seed(5)"
foreach dir in directed undirected {
	preserve
	nwset __a*, name(g_`dir') `dir'
	restore
	mata: x = st_data(., "age"); n = 16
	mata: st_matrix("M_cov", x * J(1, n, 1) + J(n, 1, 1) * x')
	mata: st_matrix("M_o", x * J(1, n, 1))
	mata: st_matrix("M_i", J(n, 1, 1) * x')
	mata: g = st_data(., "grp"); st_matrix("M_m", g * J(1, n, 1) :== J(n, 1, 1) * g')
	mata: t = st_sdata(., "team"); T = J(n, n, 0); for (i = 1; i <= n; i++) for (j = 1; j <= n; j++) T[i, j] = (t[i] == t[j]); st_matrix("M_t", T)
	quietly nwlsm g_`dir', edgecov(M_cov) `fast'
	matrix b0 = e(b)
	quietly nwlsm g_`dir', nodecov(age) `fast'
	assert mreldif(b0, e(b)) == 0
	assert "`: colnames e(b)'" == "_cons nodecov_age"
	quietly nwlsm g_`dir', edgecov(M_m) `fast'
	matrix b0 = e(b)
	quietly nwlsm g_`dir', nodematch(grp) `fast'
	assert mreldif(b0, e(b)) == 0
	quietly nwlsm g_`dir', edgecov(M_t) `fast'
	matrix b0 = e(b)
	quietly nwlsm g_`dir', nodematch(team) `fast'
	assert mreldif(b0, e(b)) == 0
	if "`dir'" == "directed" {
		quietly nwlsm g_`dir', edgecov(M_o) `fast'
		matrix b0 = e(b)
		quietly nwlsm g_`dir', nodeocov(age) `fast'
		assert mreldif(b0, e(b)) == 0
		quietly nwlsm g_`dir', edgecov(M_i) `fast'
		matrix b0 = e(b)
		quietly nwlsm g_`dir', nodeicov(age) `fast'
		assert mreldif(b0, e(b)) == 0
		quietly nwlsm g_`dir', nodeocov(age) nodeicov(age) nodematch(grp) `fast'
		assert "`: colnames e(b)'" == "_cons nodeocov_age nodeicov_age nodematch_grp"
	}
	else {
		capture nwlsm g_`dir', nodeocov(age) `fast'
		assert _rc == 198
		capture nwlsm g_`dir', nodeicov(age) `fast'
		assert _rc == 198
	}
	capture nwlsm g_`dir', nodecov(team) `fast'
	assert _rc == 109
	capture nwlsm g_`dir', nodecov(nosuchvar) `fast'
	assert _rc == 111
}
replace age = . in 3
capture nwlsm g_directed, nodecov(age) `fast'
assert _rc == 416
replace age = 30 in 3
drop in 1
capture nwlsm g_directed, nodecov(age) `fast'
assert _rc == 198
display "PASS test_nwlsm_nodecov"
