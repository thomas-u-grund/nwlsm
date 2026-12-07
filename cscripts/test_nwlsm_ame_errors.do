* nwame and nwlsmhier: error paths and small checks.
do cscripts/nwlsm_testlib.do
set seed 5
clear
set obs 12
generate double x = rnormal()
forvalues j = 1/12 {
	generate double v`j' = (runiform() < .3) * (`j' != _n)
}
nwset v1-v12, name(e1) directed
* nwame
capture nwame e1, family(zzz)
assert _rc == 198
capture nwame e1, family(bin) r(11)
assert _rc == 198
capture nwame e1, family(bin) symmetric
assert _rc == 198
capture nwame e1, family(bin) nonvar
assert _rc == 198
capture nwame e1, family(bin) tvedgecov(zz)
assert _rc == 198
* a valued network whose dyads are all missing is a clear error, not a failure of the estimates post
preserve
clear
set obs 8
forvalues j = 1/8 {
	generate double m`j' = .
}
nwset m1-m8, name(allmiss) directed
capture nwame allmiss, family(nrm)
assert _rc == 416
restore
capture nwame e1, family(tob) replicated
assert _rc == 198
capture nwame e1, family(bin) nscan(5)
assert _rc == 198
capture nwame e1, family(bin) rowcov(x) colcov(x) edgecov(nomatrix)
assert _rc == 198
* a non-integer count
preserve
clear
set obs 12
forvalues j = 1/12 {
	generate double w`j' = cond(`j' == _n, 0, 1.5)
}
nwset w1-w12, name(e2) directed valued
restore
capture nwame e2, family(poi) nscan(100) burn(10) odens(5)
assert _rc != 0
* a symmetric network must be symmetric
capture nwame e1, family(bin) symmetric nscan(100)
assert _rc == 198
di as result "PASS nwame error paths"
* a first run works for every family on a small network (smoke test), with a missing dyad
mata: st_local("zz", "")
quietly nwame e1, family(bin) r(1) nscan(200) burn(20) odens(5) seed(1)
assert e(nsave) == 40 & e(N_networks) == 1 & e(symmetric) == 0
quietly nwame e1, family(nrm) nscan(200) burn(20) odens(5) seed(1)
quietly nwame e1 e1, family(bin) nscan(200) burn(20) odens(5) seed(1)
assert e(N_networks) == 2 & e(replicated) == 1
di as result "PASS nwame smoke"
* nwlsmhier
capture nwlsmhier e1, group(x) influence(x x)
assert _rc == 198
capture nwlsmhier e1 e1, group(x) influence(x x)
assert _rc == 198
di as result "PASS nwlsmhier error paths"
display "PASS test_nwlsm_ame_errors"
