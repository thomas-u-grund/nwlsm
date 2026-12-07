* clusters() above 6: label correction by the assignment algorithm (lsm_assign) for more than 6 clusters; up to 6 the enumeration of all permutations is unchanged.
*  1. lsm_assign() finds the optimal assignment (same value as the best of all G! permutations for random 5 x 5 and 6 x 6 matrices; planted permutation, ties, 12 x 12);
*  2. a planted network with eight clusters (n = 120, dev/ref/g8_*, made by dev/ref_latentnet_g8.R): the classification of clusters(8) has adjusted Rand index
*     at least 0.9 with the planted clusters and within 0.05 of latentnet's (minimum Kullback-Leibler classification of ergmm(~euclidean(d=2, G=8))), the label-corrected
*     draws agree with the classification (mean agreement at least 0.9), the intercept agrees with latentnet within 4 combined standard errors;
*  3. clusters(12) runs; clusters(13) is an error.
do cscripts/nwlsm_testlib.do
mata:
mata set matastrict off
real scalar lsmt_ari(real colvector a, real colvector b)
{
	real matrix T
	real scalar n, i, sij, sa, sb, ex, mx
	real colvector ua, ub

	ua = uniqrows(a)
	ub = uniqrows(b)
	T = J(rows(ua), rows(ub), 0)
	for (i = 1; i <= rows(a); i++) T[selectindex(ua :== a[i]), selectindex(ub :== b[i])] = T[selectindex(ua :== a[i]), selectindex(ub :== b[i])] + 1
	n = rows(a)
	sij = sum(T :* (T :- 1) / 2)
	sa = sum(rowsum(T) :* (rowsum(T) :- 1) / 2)
	sb = sum(colsum(T)' :* (colsum(T)' :- 1) / 2)
	ex = sa * sb / (n * (n - 1) / 2)
	mx = (sa + sb) / 2
	if (mx == ex) return(1)
	return((sij - ex) / (mx - ex))
}
real scalar lsmt_assign_check()
{
	real scalar t, G, a, bad, best, v
	real matrix W, P
	real rowvector p
	rseed(2718)
	bad = 0
	for (t = 1; t <= 40; t++) {
		G = (t <= 20 ? 5 : 6)
		W = floor(runiform(G, G) * 20)
		p = lsm_assign(W)
		if (sort(p', 1)' != (1..G)) bad++
		v = 0
		for (a = 1; a <= G; a++) v = v + W[a, p[a]]
		P = lsm_perms(G)
		best = -1
		for (a = 1; a <= rows(P); a++) best = max((best, sum(diagonal(W[., P[a, .]]))))
		if (v != best) bad++
	}
	// planted permutation: a large value on a random permutation, noise elsewhere (8 and 12 columns, three repetitions)
	for (t = 1; t <= 6; t++) {
		G = (t <= 3 ? 8 : 12)
		W = floor(runiform(G, G) * 5)
		p = order(runiform(G, 1), 1)'
		for (a = 1; a <= G; a++) W[a, p[a]] = 1000
		if (lsm_assign(W) != p) bad++
	}
	// all entries equal: any permutation is optimal, the result is a permutation
	p = lsm_assign(J(9, 9, 3))
	if (sort(p', 1)' != (1..9)) bad++
	return(bad)
}
real scalar lsmt_agree(real matrix Kd, real colvector cl)
{
	return(mean(mean((Kd :== J(rows(Kd), 1, 1) * cl')')'))
}
end
mata: st_local("bad", strofreal(lsmt_assign_check()))
di "assignment problems solved wrongly: `bad'"
assert `bad' == 0
local ref "$LSM_REPO/dev/ref"
lsmt_mknet g8, edges("`ref'/g8_edges.csv") n(120) dir(0)
preserve
import delimited "`ref'/g8_truth.csv", clear varnames(1)
mkmat truth, matrix(TR)
import delimited "`ref'/g8_class.csv", clear varnames(1)
mkmat class, matrix(LC)
import delimited "`ref'/g8_latentnet.csv", clear varnames(1)
mkmat intercept, matrix(RI)
mkmat ari_truth_mkl, matrix(RA)
restore
mata: st_local("rari", strofreal(lsmt_ari(st_matrix("LC"), st_matrix("TR")), "%7.4f"))
di "latentnet: ARI of its classification with the planted clusters " `rari'
matrix MI = J(3, 1, .)
forvalues s = 1/3 {
	quietly nwlsm g8, clusters(8) nsample(2000) burnin(5000) interval(10) seed(`=900 + `s'') chains(2) threads(2)
	matrix CL = e(class)
	matrix Q = e(Q)
	matrix bb = e(b)
	matrix MI[`s', 1] = bb[1, 1]
	mata: st_local("ari", strofreal(lsmt_ari(st_matrix("CL"), st_matrix("TR")), "%7.4f"))
	mata: st_local("ari2", strofreal(lsmt_ari(st_matrix("CL"), st_matrix("LC")), "%7.4f"))
	mata: st_local("ag", strofreal(lsmt_agree(LsmSample("class"), st_matrix("CL")), "%7.4f"))
	mata: st_local("rs", strofreal(max(abs(rowsum(st_matrix("Q")) :- 1)), "%12.3e"))
	di as text "seed `s': ARI with the planted clusters " `ari' "  with latentnet " `ari2' "  draw agreement " `ag' "  max |row sum - 1| " `rs'
	assert `ari' >= 0.9 & `ari' >= `rari' - 0.05
	assert `ari2' >= 0.9
	assert `ag' >= 0.9
	assert `rs' < 1e-9
	assert e(clusters) == 8
}
mata: st_local("avg", strofreal(mean(st_matrix("MI"))))
mata: st_local("ravg", strofreal(mean(st_matrix("RI"))))
mata: st_local("sdm", strofreal(sqrt(variance(st_matrix("MI")))))
mata: st_local("sdr", strofreal(sqrt(variance(st_matrix("RI")))))
local se = sqrt((`sdm'^2 + `sdr'^2) / 3)
local z = abs(`avg' - `ravg') / max(`se', 0.02)
di as text "intercept: nwlsm " %8.4f `avg' "  latentnet " %8.4f `ravg' "  z = " %5.2f `z'
assert `z' < 4
* more clusters than the planted ones, and the maximum
quietly nwlsm g8, clusters(12) nsample(400) burnin(1000) seed(5)
assert e(clusters) == 12
matrix Q = e(Q)
assert colsof(Q) == 12
capture nwlsm g8, clusters(13)
assert _rc == 198
display "PASS test_nwlsm_clusters_g8"
