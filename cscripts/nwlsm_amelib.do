* Shared by the nwame tests: comparison of two sets of draws (means within Monte Carlo error, spread, Kolmogorov-Smirnov distance).
mata:
void lsmt_cmp(real matrix A, real matrix B, string scalar what, real scalar tol, real scalar skip)
{
	real scalar k, z, r, m1, m2, s1, s2, e1, e2, ks, ksl, sdl
	real rowvector m

	if (cols(A) != cols(B)) _error(3200, "different number of columns in " + what)
	for (k = 1; k <= cols(A); k++) {
		if (k == skip) continue
		if (what == "vc" & (sd(B[., k]) == 0 | sd(A[., k]) == 0)) continue
		m = lsm_mcse(A[., k])
		e1 = m[1]
		m = lsm_mcse(B[., k])
		e2 = m[1]
		m1 = mean(A[., k])
		m2 = mean(B[., k])
		s1 = sd(A[., k])
		s2 = sd(B[., k])
		z = abs(m1 - m2) / sqrt(e1^2 + e2^2)
		printf("%s %g: nwame %9.4f (sd %7.4f)  amen %9.4f (sd %7.4f)  z %5.2f  sd ratio %5.2f\n", what, k, m1, s1, m2, s2, z, s1 / s2)
		if (z > tol) _error(9, "mean differs: " + what + " " + strofreal(k))
		ks = lsmt_ks(A[., k], B[., k])
		// the draws are autocorrelated: the Kolmogorov-Smirnov distance is compared with its sampling spread for the effective sample sizes (variance / MC variance of the mean) of the two sets
		ksl = max((0.06, 2.0 * sqrt(e1^2 / s1^2 + e2^2 / s2^2)))
		printf("   Kolmogorov-Smirnov distance of the draws: %5.3f (limit %5.3f)\n", ks, ksl)
		if (ks > ksl) _error(9, "distribution differs: " + what + " " + strofreal(k))
		// the standard deviation of autocorrelated draws is itself uncertain: relative error about sqrt(1 / (2 ESS)) for each set
		sdl = max((0.25, 2.5 * sqrt(0.5 * e1^2 / s1^2 + 0.5 * e2^2 / s2^2)))
		if (abs(s1 / s2 - 1) > sdl) _error(9, "sd differs: " + what + " " + strofreal(k))
	}
}
real scalar lsmt_ks(real colvector x, real colvector y)
{
	real colvector xs, ys, p
	real scalar i, j, n1, n2, d, v

	xs = sort(x, 1)
	ys = sort(y, 1)
	n1 = rows(xs)
	n2 = rows(ys)
	d = 0
	p = sort(xs \ ys, 1)
	for (i = 1; i <= rows(p); i = i + 5) {
		v = p[i]
		d = max((d, abs(sum(xs :<= v) / n1 - sum(ys :<= v) / n2)))
	}
	return(d)
}

real scalar sd(real colvector x)
{
	return(sqrt(variance(x)))
}
end
