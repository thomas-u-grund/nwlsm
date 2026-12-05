* The hierarchical step of nwlsmhier (LsmHier) against the exact posterior of a normal-normal hierarchical model computed by numerical integration.
* Single-network "posteriors" are exact normal draws N(m_j, s_j^2) under the prior N(0, obvar); the likelihood of network j is then proportional to N(beta | m_j'', s_j''^2),
* 1/s_j''^2 = 1/s_j^2 - 1/obvar, m_j'' = s_j''^2 m_j / s_j^2. P = 1 coefficient, J = 5 networks. The posterior mean of mu, of tau and of beta_1 from the sampler
* equal the grid values (mu on a grid, tau2 on a grid, conjugate in beta_j) within Monte Carlo error.
do cscripts/nwlsm_testlib.do
mata:
mata set matastrict off
J = 5; S = 4000; obvar = 100; ta = 2; tb = 1
m = (0.9, 0.4, 0.7, 0.1, 0.5)'
s = (0.25, 0.30, 0.20, 0.35, 0.25)'
rseed(11)
DD = J(0, 1, .)
for (j = 1; j <= J; j++) DD = DD \ rnormal(S, 1, m[j], s[j])
LsmHier(DD, J, S, obvar, ta, tb, 20000, 1000, 20, 3, "HM", "HT", "HB", "HS", "HACC")
// exact: likelihood of beta_j: N(m2_j, v2_j)
v2 = 1 :/ (1 :/ s:^2 :- 1 / obvar)
m2 = v2 :* m :/ s:^2
// marginal over beta_j given (mu, tau2): y_j ~ N(mu, tau2 + v2_j); posterior over (mu, tau2) on a grid; mu ~ N(0, obvar), tau2 ~ IG(ta, tb)
mus = rangen(-1, 2.5, 701)
t2 = rangen(0.0005, 3, 1500)
lp = J(rows(mus), rows(t2), .)
for (b = 1; b <= rows(t2); b++) {
	vt = t2[b] :+ v2
	for (a = 1; a <= rows(mus); a++) {
		lp[a, b] = -0.5 * sum((m2 :- mus[a]) :^ 2 :/ vt :+ ln(vt)) - 0.5 * mus[a]^2 / obvar - (ta + 1) * ln(t2[b]) - tb / t2[b]
	}
}
lp = lp :- max(lp)
w = exp(lp)
w = w / sum(w)
Emu = sum(w :* (mus * J(1, rows(t2), 1)))
Etau = sum(w :* (J(rows(mus), 1, 1) * sqrt(t2')))
Emu2 = sum(w :* (mus * J(1, rows(t2), 1)):^2)
// E[beta_1 | y] = E[ (y1/v1 + mu/tau2) / (1/v1 + 1/tau2) ]
Eb1 = sum(w :* ((m2[1] / v2[1] :+ (mus * J(1, rows(t2), 1)) :/ (J(rows(mus), 1, 1) * t2')) :/ (1 / v2[1] :+ 1 :/ (J(rows(mus), 1, 1) * t2'))))
MU = st_matrix("HM")
TA = st_matrix("HT")
BM = st_matrix("HB")
printf("mu:   sampler %7.4f (mcse %6.4f)  exact %7.4f\n", MU[1, 1], MU[1, 3], Emu)
printf("tau:  sampler %7.4f (mcse %6.4f)  exact %7.4f\n", TA[1, 1], TA[1, 3], Etau)
printf("beta1: sampler %7.4f                exact %7.4f\n", BM[1, 1], Eb1)
printf("acceptance rate %5.3f\n", st_numscalar("HACC"))
assert(abs(MU[1, 1] - Emu) < 5 * MU[1, 3] + 0.01)
assert(abs(TA[1, 1] - Etau) < 5 * TA[1, 3] + 0.01)
assert(abs(BM[1, 1] - Eb1) < 0.02)
end
display "PASS test_nwlsm_hier_unit"
