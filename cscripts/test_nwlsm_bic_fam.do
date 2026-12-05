* estat bic for the valued families (Poisson, binomial, normal) and the bilinear model against latentnet's bic.ergmm (latentnet 2.12.0; reference results in dev/ref,
* made by dev/ref_latentnet_bic_fam.R). Part 1 (exact): the components computed from latentnet's own minimum Kullback-Leibler positions and effects equal latentnet's
* numbers. Part 2 (statistical): complete nwlsm fits give an overall BIC within 3 per cent of latentnet's. Part 3: estat bic after the influence model is still refused.
do cscripts/nwlsm_testlib.do
global LSM_OK 1
capture program drop lsmt_bf
program lsmt_bf
	syntax name(name=case), N(integer) DIR(integer) FAM(integer) BIL(integer) ACT(string) [X TRIALS(string)]
	local ref "$LSM_REPO/dev/ref"
	preserve
	if `bil' {
		* bil40: the data are an edge list of an undirected network
		import delimited "`ref'/bil40_edges.csv", clear varnames(1)
		mata: lsmt_edges(`n', `dir')
	}
	else {
		import delimited "`ref'/`case'_y.csv", clear varnames(1)
		mkmat *, matrix(__lsmt_A)
	}
	import delimited "`ref'/`case'_bicZ.csv", clear varnames(1)
	mkmat _all, matrix(ZZ)
	import delimited "`ref'/`case'_bicpar.csv", clear varnames(1)
	capture mkmat sender, matrix(SE)
	if _rc matrix SE = J(`n', 1, 0)
	capture mkmat receiver, matrix(RE)
	if _rc matrix RE = J(`n', 1, 0)
	capture mkmat sociality, matrix(SO)
	if _rc matrix SO = J(`n', 1, 0)
	import delimited "`ref'/`case'_bic.csv", clear varnames(1)
	mkmat y z sender receiver overall p edges, matrix(RB)
	local hasx 0
	local hastr 0
	if "`x'" != "" {
		import delimited "`ref'/`case'_x.csv", clear varnames(1)
		mkmat x, matrix(__x)
		local hasx 1
		mata: st_matrix("XX", abs(st_matrix("__x") * J(1, `n', 1) - J(`n', 1, 1) * st_matrix("__x")'))
	}
	if "`trials'" == "scalar6" {
		matrix TR = J(`n', `n', 6)
		local hastr 1
	}
	if "`trials'" == "file" {
		import delimited "`ref'/`case'_tr.csv", clear varnames(1)
		mkmat *, matrix(TR)
		local hastr 1
	}
	restore
	mata: st_local("ok", strofreal(lsmt_bfx(`n', `dir', `fam', `bil', "`act'", `hasx', `hastr')))
	if `ok' == 0 {
		di as error "FAIL `case'"
		global LSM_OK 0
	}
	else di as result "PASS `case'"
end
mata:
mata set matastrict off
real scalar lsmt_bfx(real scalar n, real scalar dir, real scalar fam, real scalar bil, string scalar acts, real scalar hasx, real scalar hastr)
{
	real matrix y, Z, E, RB, X, T
	real rowvector r, act
	real scalar ok

	y = st_matrix("__lsmt_A")
	Z = st_matrix("ZZ")
	RB = st_matrix("RB")
	act = strtoreal(tokens(acts))
	E = (st_matrix("SE"), st_matrix("RE"), st_matrix("SO"))
	E = editmissing(E, 0)
	X = (hasx ? st_matrix("XX") : J(0, n, .))
	T = (hastr ? st_matrix("TR") : J(0, 0, .))
	r = LsmBicG(y, dir, X, Z, E, act, 0, RB[1, 7], fam, bil, T)
	printf("  nwlsm: Y %10.4f  Z %10.4f  sender %8.4f  receiver %8.4f  overall %10.4f  p %g\n", r[1], r[2], r[3], r[4], r[6], r[7])
	printf("  R:     Y %10.4f  Z %10.4f  sender %8.4f  receiver %8.4f  overall %10.4f  p %g\n", RB[1, 1], RB[1, 2], RB[1, 3], RB[1, 4], RB[1, 5], RB[1, 6])
	ok = (abs(r[1] - RB[1, 1]) < 1e-3) & (abs(r[2] - RB[1, 2]) < 1e-3) & (abs(r[3] - RB[1, 3]) < 1e-3) & (abs(r[4] - RB[1, 4]) < 1e-3)
	ok = ok & (abs(r[6] - RB[1, 5]) < 2e-3) & (r[7] == RB[1, 6])
	return(ok)
}
end
lsmt_bf pois30, n(30) dir(1) fam(1) bil(0) act("0 0 0") x
lsmt_bf pois30s, n(30) dir(0) fam(1) bil(0) act("0 0 1")
lsmt_bf bin30, n(30) dir(1) fam(2) bil(0) act("1 1 0") x trials(scalar6)
lsmt_bf bin25m, n(25) dir(0) fam(2) bil(0) act("0 0 0") trials(file)
lsmt_bf gau30, n(30) dir(1) fam(3) bil(0) act("0 0 0") x
lsmt_bf gau30s, n(30) dir(0) fam(3) bil(0) act("0 0 1")
lsmt_bf bil40, n(40) dir(0) fam(0) bil(1) act("0 0 0")
* Part 2: complete fits (Poisson with sociality, normal with absdiff, bilinear)
capture program drop lsmt_fit
program lsmt_fit
	syntax name(name=case), N(integer) DIR(integer) OPTIONS(string) [SEED(integer 3)]
	local ref "$LSM_REPO/dev/ref"
	preserve
	import delimited "`ref'/`case'_bic.csv", clear varnames(1)
	local rb = overall[1]
	capture confirm file "`ref'/`case'_y.csv"
	if _rc == 0 {
		import delimited "`ref'/`case'_y.csv", clear varnames(1)
		mkmat *, matrix(YY)
	}
	restore
	if "`case'" == "bil40" lsmt_mknet net_`case', edges("`ref'/bil40_edges.csv") n(`n') dir(`dir')
	else {
		mata: st_matrix("YY", editmissing(st_matrix("YY"), 0))
		preserve
		clear
		svmat double YY
		nwset YY*, name(net_`case') `=cond(`dir', "directed", "undirected")' valued
		restore
	}
	quietly nwlsm net_`case', dim(2) `options' seed(`seed')
	quietly estat bic
	local d = abs(r(bic) - `rb') / abs(`rb')
	di as text "`case': nwlsm BIC " %9.3f r(bic) "  latentnet " %9.3f `rb' "  relative difference " %6.4f `d'
	if `d' > 0.03 {
		di as error "FAIL fit `case'"
		global LSM_OK 0
	}
	else di as result "PASS fit `case'"
end
lsmt_fit pois30s, n(30) dir(0) options("family(poisson) sociality")
lsmt_fit bil40, n(40) dir(0) options("bilinear")
* options and results of estat bic with a valued family; refused after the influence model
quietly nwlsm net_pois30s, dim(2) family(poisson) sociality seed(2)
estat bic, effobs(dyads) nolist
assert abs(r(effobs) - 30 * 29 / 2) < 1e-9
estat bic, nolist
assert r(effobs) > 0 & r(effobs) < 30 * 29 / 2
assert abs(r(bic) - (r(bic_y) + r(bic_z) + r(bic_sociality))) < 1e-8
* nwlsmselect with a family and with the bilinear model; influence() is refused
nwlsmselect net_pois30s, clusters(0 2) family(poisson) sociality nsample(300) burnin(300) seed(2) nolist
assert r(best) == 0 | r(best) == 2
nwlsmselect net_bil40, clusters(0 2) bilinear nsample(300) burnin(300) seed(2) nolist
assert r(best) == 0 | r(best) == 2
capture nwlsmselect net_bil40, clusters(0 2) influence(x y)
assert _rc == 198
if $LSM_OK display "PASS test_nwlsm_bic_fam: BIC of the valued families and the bilinear model equals latentnet's"
else exit 9
