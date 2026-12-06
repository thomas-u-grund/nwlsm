* nwame, Poisson family (no counterpart in R: amen has no count family). Model: y_ij ~ Poisson(exp z_ij), z_ij = x_ij'beta + a_i + b_j + u_i'v_j + e_ij, as the normal family for z.
* (1) brute force: a tiny network (5 actors, intercept only, no sender, receiver or dyad terms): the exact posterior of (beta, s2) by numerical integration of every cell's Poisson-lognormal
*     likelihood on a grid, with the same priors as the sampler; the posterior means and sds of the sampler agree within Monte Carlo error.
* (2) recovery: 40 actors, covariates, sender and receiver effects, dyad correlation: coefficients and variance parameters within 3 posterior sd of the truth.
do cscripts/nwlsm_testlib.do
mata:
mata set matastrict off
n = 5
rseed(2024)
Z = 0.5 :+ sqrt(0.6) * rnormal(n, n, 0, 1)
Y = J(n, n, .)
for (i = 1; i <= n; i++) for (j = 1; j <= n; j++) if (i != j) Y[i, j] = rpoisson(1, 1, exp(Z[i, j]))
st_matrix("PY", Y)
// grid posterior
v = select(vec(Y), vec(Y) :< .)
nobs = rows(v)
g = nobs * variance(ln(v :+ 1))
iV0 = n^2 / g + n^2 / g^2
V0 = 1 / iV0 + sqrt(g) - g / n^2
yv = sort(uniqrows(v), 1)
cnt = J(rows(yv), 1, 0)
for (k = 1; k <= rows(yv); k++) cnt[k] = sum(v :== yv[k])
bg = rangen(-12, 12, 481)
sg = exp(rangen(ln(0.01), ln(80), 500))
lp = J(rows(bg), rows(sg), .)
for (b = 1; b <= rows(bg); b++) for (s = 1; s <= rows(sg); s++) {
	sd = sqrt(sg[s])
	zg = bg[b] :+ sd * rangen(-8, 8, 3001)
	w = normalden(zg, bg[b], sd)
	dz = zg[2] - zg[1]
	ll = 0
	for (k = 1; k <= rows(yv); k++) ll = ll + cnt[k] * ln(sum(exp(yv[k] * zg - exp(zg) :- lngamma(yv[k] + 1)) :* w) * dz)
	lp[b, s] = ll - 0.5 * bg[b]^2 / V0 - 0.5 * ln(sg[s]) - 1 / (2 * sg[s])		// density s2^-3/2 exp(-1/(2 s2)) times the Jacobian s2 of the log grid
}
lp = lp :- max(lp)
w = exp(lp)
w = w / sum(w)
Eb = sum(w :* (bg * J(1, rows(sg), 1)))
Es = sum(w :* (J(rows(bg), 1, 1) * sg'))
Sb = sqrt(sum(w :* (bg * J(1, rows(sg), 1)) :^ 2) - Eb^2)
Ss = sqrt(sum(w :* (J(rows(bg), 1, 1) * sg') :^ 2) - Es^2)
st_numscalar("Eb", Eb); st_numscalar("Es", Es); st_numscalar("Sb", Sb); st_numscalar("Ss", Ss)
end
preserve
clear
svmat double PY
nwset PY*, name(pois5) directed valued
restore
quietly nwame pois5, family(poi) norvar nocvar nodcor nscan(200000) burn(5000) odens(5) seed(3)
mata: D = __nwame_dr; mc1 = lsm_mcse(D[., 1]); mc2 = lsm_mcse(D[., 6])
mata: printf("beta:  sampler %7.4f (mcse %6.4f, sd %6.4f)   exact %7.4f (sd %6.4f)\n", mean(D[., 1]), mc1[1], sqrt(variance(D[., 1])), st_numscalar("Eb"), st_numscalar("Sb"))
mata: printf("s2:    sampler %7.4f (mcse %6.4f, sd %6.4f)   exact %7.4f (sd %6.4f)\n", mean(D[., 6]), mc2[1], sqrt(variance(D[., 6])), st_numscalar("Es"), st_numscalar("Ss"))
mata: assert(abs(mean(D[., 1]) - st_numscalar("Eb")) < 4.5 * mc1[1] + 0.005)
mata: assert(abs(mean(D[., 6]) - st_numscalar("Es")) < 4.5 * mc2[1] + 0.005)
mata: assert(abs(sqrt(variance(D[., 1])) / st_numscalar("Sb") - 1) < 0.1)
mata: assert(abs(sqrt(variance(D[., 6])) / st_numscalar("Ss") - 1) < 0.1)
di as result "PASS Poisson: posterior of (beta, s2) equals the grid posterior"
* recovery
set seed 99
clear
quietly set obs 40
gen double xr = rnormal()
gen double xc = rnormal()
mata: n = 40; xr = st_data(., "xr"); xc = st_data(., "xc"); a = rnormal(n, 1, 0, .5); b = rnormal(n, 1, 0, .5); rho = .4; c = (sqrt(1 + rho) + sqrt(1 - rho)) / 2; d = (sqrt(1 + rho) - sqrt(1 - rho)) / 2; e = rnormal(n, n, 0, 1); ///
	Z = 0.2 :+ 0.5 * xr * J(1, n, 1) :- 0.4 * J(n, 1, 1) * xc' :+ a * J(1, n, 1) :+ J(n, 1, 1) * b' :+ 0.5 * (c * e + d * e'); Y = J(n, n, .); for (i = 1; i <= n; i++) for (j = 1; j <= n; j++) if (i != j) Y[i, j] = rpoisson(1, 1, exp(Z[i, j])); st_matrix("PY2", Y)
preserve
clear
svmat double PY2
nwset PY2*, name(pois40) directed valued
restore
quietly nwame pois40, family(poi) rowcov(xr) colcov(xc) nscan(30000) burn(3000) odens(25) seed(5)
matrix TT = e(coeftable)
matrix VV = e(vc)
local truth "0.2 0.5 -0.4"
forvalues k = 1/3 {
	local tv : word `k' of `truth'
	di "Poisson coefficient `k': " %7.3f TT[`k', 1] " (sd " %6.3f TT[`k', 2] ")  true " `tv'
	assert abs(TT[`k', 1] - `tv') < 3 * TT[`k', 2]
}
di "va " %6.3f VV[1, 1] " (true 0.25)  vb " %6.3f VV[3, 1] " (true 0.25)  rho " %6.3f VV[4, 1] " (true 0.4)  ve " %6.3f VV[5, 1] " (true 0.25)"
assert abs(VV[1, 1] - 0.25) < 3 * VV[1, 2]
assert abs(VV[3, 1] - 0.25) < 3 * VV[3, 2]
assert abs(VV[4, 1] - 0.4) < 3 * VV[4, 2]
assert abs(VV[5, 1] - 0.25) < 3 * VV[5, 2]
di as result "PASS Poisson: recovery of coefficients and variance parameters"
display "PASS test_nwlsm_ame_poisson"
