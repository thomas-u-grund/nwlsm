* Self-loop dyads: estat waic / dic equal the likelihood the sampler reports (the mean deviance of estat dic = -2 times the mean log likelihood of the draws, with and without loops),
* the refusals (nwlsmselect, estat gof | ppcheck | bic | impute | influence), and mle with self-loops (the likelihood of the fit recomputed from e(P) and the network, the analytic gradient against finite differences, and the log likelihood not below that of ergmm(tofit = "mle"), dev/ref_latentnet_loops_mle.R; the likelihood of latent positions is not bounded, so the optimum found by different starts differs).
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
import delimited "`ref'/loops_nodes.csv", clear varnames(1)
local f "nsample(400) burnin(600) pilot(2) plen(100) seed(5)"
foreach spec in "lp_d, loops loopcov(x) nodeocov(x)" "lp_u, bilinear loopdyads sociality" "lp_d, euclidean2 loops sender receiver" "lp_d, nodeocov(x)" {
	quietly nwlsm `spec' `f'
	quietly estat waic, nsim(100000)
	local dbar = r(dic) - r(p_dic)
	di as text "`spec': mean deviance " %10.4f `dbar' "  -2 mean log likelihood " %10.4f -2 * e(ll_mean) "  N dyads " r(N_dyads) "  e(N) " e(N)
	assert abs(`dbar' + 2 * e(ll_mean)) < 1e-6 * abs(`dbar')
	assert r(N_dyads) == e(N)
	assert r(waic) < . & r(p_waic) > 0
}
quietly nwlsm lp_d, loops `f'
foreach c in gof ppcheck bic impute influence {
	capture estat `c'
	assert _rc == 198
}
capture nwlsmselect lp_d, loops clusters(0 2)
assert _rc == 198
capture nwlsmselect lp_d, loopcov(x) clusters(0 2)
assert _rc == 198
capture nwlsmselect lp_d, nodeocov(x) clusters(0 2) nolist
assert _rc != 198
* mle: gradient of the objective against finite differences (directed and undirected, three latent terms, three families, with and without loops)
mata:
mata set matastrict off
real scalar fdcheck(real scalar dir, real scalar bil, real scalar fam, real scalar lp)
{
	real scalar n, d, K, k, h, ll, llp, llm, ok, rel
	real matrix y, X, T, H
	real rowvector th, g, g2, gn, gt
	external __nwlsm_loops
	rseed(7 + dir + 2 * bil + 4 * fam + 8 * lp)
	__nwlsm_loops = lp
	n = 9; d = 2; K = 3
	X = rnormal(2 * n, n, 0, 1)
	T = J(n, n, 5)
	y = (runiform(n, n) :< 0.4)
	if (fam == 1) y = floor(3 * runiform(n, n))
	if (fam == 2) y = floor(6 * runiform(n, n))
	if (!dir) y = uppertriangle(y, 0) + uppertriangle(y, 0)' + diag(diagonal(y))
	y[2, 3] = .
	if (dir == 0) y[3, 2] = .
	th = 0.2, 0.3, -0.2, rnormal(1, n * d, 0, 0.7)
	g = .; H = .; gt = .
	lsm_mle_eval(1, th, y, dir, X, d, fam, T, bil, ll, g, H)
	gn = J(1, cols(th), 0)
	h = 1e-6
	for (k = 1; k <= cols(th); k++) {
		g2 = th; g2[k] = th[k] + h
		lsm_mle_eval(0, g2, y, dir, X, d, fam, T, bil, llp, gt, H)
		g2[k] = th[k] - h
		lsm_mle_eval(0, g2, y, dir, X, d, fam, T, bil, llm, gt, H)
		gn[k] = (llp - llm) / (2 * h)
	}
	rel = max(abs(g - gn)) / max((1, max(abs(gn))))
	return(rel)
}
end
local worst 0
foreach dir in 0 1 {
	foreach bil in 0 1 2 {
		foreach fam in 0 1 2 {
			foreach lp in 0 1 {
				mata: st_local("rel", strofreal(fdcheck(`dir', `bil', `fam', `lp')))
				if `rel' > `worst' local worst = `rel'
				if `rel' > 1e-5 di as error "gradient: dir `dir' bil `bil' fam `fam' loops `lp': relative difference `rel'"
			}
		}
	}
}
di as text "largest relative difference of the gradient: " %9.2e `worst'
assert `worst' < 1e-5
* mle fits
local o_d "loops loopcov(x) nodeocov(x) nodeicov(z) edgecov(Mx)"
local o_u "loops loopfactor(fac) nodecov(x)"
local o_b "bilinear loops loopcov(x)"
local o_e "euclidean2 loops nodefactor(fac)"
local n_d lp_d
local n_u lp_u
local n_b lp_u
local n_e lp_d
local dir_d 1
local dir_u 0
local dir_b 0
local dir_e 1
preserve
import delimited "`ref'/loops_mx.csv", clear varnames(1) asdouble
mkmat *, matrix(Mx)
restore
preserve
import delimited "`ref'/loops_mle.csv", clear varnames(1) case(preserve)
tempfile rf
save `rf'
restore
foreach c in d u b e {
	preserve
	import delimited "`ref'/loops_net_`=cond("`c'" == "d" | "`c'" == "e", "d", "u")'.csv", clear varnames(1)
	mata: lsmt_edges(36, `dir_`c'')
	restore
	matrix Y0 = __lsmt_A
	local best .
	forvalues s = 1/20 {
		quietly nwlsm `n_`c'', `o_`c'' mle seed(`s') `=cond(`s' > 1, "randomstart", "")'
		if (e(converged) == 1 | "`c'" == "b") & (e(ll) > `best' | `best' == .) {
			local best = e(ll)
			matrix PP = e(P)
		}
	}
	* (the likelihood of the bilinear term with self-loops does not reach a maximum in these data, as latent positions can separate the ties: its positions diverge, the fitted probabilities saturate, and only the gradient test above covers it)
	assert `best' < .
	* the likelihood recomputed from the fitted probabilities (diagonal included for the loops; undirected: upper triangle)
	mata: P = st_matrix("PP"); Y = st_matrix("Y0"); L = editmissing(Y :* ln(P), 0) + editmissing((1 :- Y) :* ln(1 :- P), 0); st_numscalar("__llr", `=cond(`dir_`c'', "sum(L)", "sum(uppertriangle(L, 0)) + trace(L)")')
	preserve
	use `rf', clear
	quietly keep if case == "`c'" & name == "llk"
	local rl = value[1]
	restore
	di as text "case `c': log likelihood nwlsm " %10.4f `best' "  recomputed " %10.4f scalar(__llr) "  latentnet " %10.4f `rl'
	if "`c'" != "b" assert abs(`best' - scalar(__llr)) < 1e-5 * abs(`best')
	if "`c'" != "b" assert `best' >= `rl' - 0.01
}
quietly nwlsm lp_d, loops mle
assert "`e(loops)'" == "yes" & e(N) == 36 * 36
capture estat impute
assert _rc == 198
display "PASS test_nwlsm_loops_post"
