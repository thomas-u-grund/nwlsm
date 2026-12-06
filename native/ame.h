/*
	ame.h: the additive and multiplicative effects (AME) sampler of nwame, the model of the R package amen (Hoff 2005, 2015; Hoff, Fosdick, Volfovsky, Stovel 2013):

		z_ij = x_ij' beta + a_i + b_j + u_i' v_j + e_ij,   (a_i, b_j) ~ N(0, Sab),  (u_i, v_i) ~ N(0, Suv),  (e_ij, e_ji) ~ N(0, s2 [1 rho; rho 1]),

	the observed y_ij a function of the latent z_ij (families: normal, tobit, binary probit, ordinal rank likelihood, censored binary, fixed rank nomination, row rank likelihood).
	A Gibbs sampler with the full conditional distributions and the priors of amen::ame (version 1.4): the latent values by truncated normal draws given the partner z_ji,
	(beta, a, b) jointly from one Gaussian (all dyads, whitened by the dyad covariance), the multiplicative effects column by column (amen's rUV_fc), Sab, Suv inverse Wishart,
	s2 inverse gamma, rho by a Metropolis step on a truncated normal proposal (amen's rrho_mh). The diagonal cells are augmented as in amen (z_ii ~ N(eta_ii, s2 (1 + rho))).
	Included by lsm_sim.c (it uses the generators and Rng defined there); command code 30 of the plugin.

	Input block (v1, rows 1..L; doubles):
	  h[0] protocol, 1 n, 2 fam (0 nrm, 1 bin, 2 ord, 3 cbin, 4 frn, 5 rrl, 6 tob, 7 poisson), 19 reserved, 20 T (replicated networks), 21 symmetric, 22 replicated-networks mode (amen ame_rep priors and updates), 23 reserved, 3 R, 4 p, 5 rvar, 6 cvar, 7 dcor, 8 nscan, 9 burn, 10 odens, 11 seed, 12 nu0, 13 s20, 14 asp,
	  15 eta0, 16 kappa0, 17 ymx (rank columns of YL), 18 K (number of ordinal classes, ord only), 19 nthin-reserved (0)
	  then: iV0 (p*p), m0 (p), Sab0 (4), Suv0 ((2R)^2), start: s2, rho, Sab (4), Suv ((2R)^2), beta (p), a (n), b (n), U (nR, by row), V (nR),
	  Z (n n, by row), Y (n n; value for observed cells, NaN-coded as -1e300 for missing), ymiss not separate, odmax (n), odobs (n), YL (n * ymx; 1-based column index, 0 = none),
	  X (p blocks of n n, by row).
	Output (v2): nsave draws of (beta p, Sab11, Sab12, Sab22, rho, s2), then APS (n), BPS (n), UVPS (n n), YPS (n n) (sums over the saved draws),
	then the final state Z (n n), U (nR), V (nR), a (n), b (n).
*/
#ifndef AME_H
#define AME_H

#define AME_NA (-1e300)
#define AME_ISNA(v) ((v) <= -1e299)
static double ame_phi(double x) { return 0.5 * erfc(-x * 0.70710678118654752440); }
/* Wichura's AS241 (PPND16) */
static double ame_qnorm(double p) {
	double q, r, val;
	if (p <= 0.0) return -1e300;
	if (p >= 1.0) return 1e300;
	q = p - 0.5;
	if (fabs(q) <= 0.425) {
		r = 0.180625 - q * q;
		val = q * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r + 67265.770927008700853) * r + 45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r + 133.14166789178437745) * r + 3.387132872796366608)
			/ (((((((r * 5226.495278852545925 + 28729.085735721942674) * r + 39307.89580009271061) * r + 21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r + 42.313330701600911252) * r + 1.0);
		return val;
	}
	r = q < 0 ? p : 1.0 - p;
	r = sqrt(-log(r));
	if (r <= 5.0) {
		r -= 1.6;
		val = (((((((r * 7.7454501427834140764e-4 + 0.0227238449892691845833) * r + 0.24178072517745061177) * r + 1.27045825245236838258) * r + 3.64784832476320460504) * r + 5.7694972214606914055) * r + 4.6303378461565452959) * r + 1.42343711074968357734)
			/ (((((((r * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r + 0.0151986665636164571966) * r + 0.14810397642748007459) * r + 0.68976733498510000455) * r + 1.6763848301838038494) * r + 2.05319162663775882187) * r + 1.0);
	} else {
		r -= 5.0;
		val = (((((((r * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * r + 0.0012426609473880784386) * r + 0.026532189526576123093) * r + 0.29656057182850489123) * r + 1.7848265399172913358) * r + 5.4637849111641143699) * r + 6.6579046435011037772)
			/ (((((((r * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * r + 1.8463183175100546818e-5) * r + 7.868691311456132591e-4) * r + 0.0148753612908506148525) * r + 0.13692988092273580531) * r + 0.59983220655588793769) * r + 1.0);
	}
	return q < 0.0 ? -val : val;
}

/* a draw from N(mu, sd^2) truncated to (lb, ub) (lb, ub may be +-1e300 for infinite) */
static double ame_rtn(Rng *r, double mu, double sd, double lb, double ub) {
	double a = lb <= -1e299 ? -1e300 : (lb - mu) / sd, b = ub >= 1e299 ? 1e300 : (ub - mu) / sd, u, x, p1, p2;
	if (a <= -1e299 && b >= 1e299) return mu + sd * rnorm(r);
	if (a > b) { x = 0.5 * (a + b); return mu + sd * x; }
	if (a > 0.0) { /* upper tail: work with the survival function */
		p1 = ame_phi(-a); p2 = b >= 1e299 ? 0.0 : ame_phi(-b);
		if (p1 - p2 < 1e-300) return mu + sd * a;
		u = p2 + (p1 - p2) * runif(r);
		x = -ame_qnorm(u);
		if (x < a) x = a;
		if (x > b) x = b;
	} else {
		p1 = a <= -1e299 ? 0.0 : ame_phi(a); p2 = b >= 1e299 ? 1.0 : ame_phi(b);
		if (p2 - p1 < 1e-300) return mu + sd * (a <= -1e299 ? b : a);
		u = p1 + (p2 - p1) * runif(r);
		x = ame_qnorm(u);
		if (x < a) x = a;
		if (x > b) x = b;
	}
	return mu + sd * x;
}

/* ---- small dense linear algebra (row-major) ---- */
static int ame_chol(double *A, int q) { /* in place: lower triangle L, A = L L'; returns 0 if not positive definite */
	int i, j, k;
	for (i = 0; i < q; i++) {
		for (j = 0; j <= i; j++) {
			double v = A[(size_t)i * q + j];
			for (k = 0; k < j; k++) v -= A[(size_t)i * q + k] * A[(size_t)j * q + k];
			if (i == j) { if (v <= 1e-300) return 0; A[(size_t)i * q + i] = sqrt(v); }
			else A[(size_t)i * q + j] = v / A[(size_t)j * q + j];
		}
		for (j = i + 1; j < q; j++) A[(size_t)i * q + j] = 0.0;
	}
	return 1;
}
static void ame_lsolve(const double *L, int q, double *x) { int i, k; for (i = 0; i < q; i++) { double v = x[i]; for (k = 0; k < i; k++) v -= L[(size_t)i * q + k] * x[k]; x[i] = v / L[(size_t)i * q + i]; } }
static void ame_ltsolve(const double *L, int q, double *x) { int i, k; for (i = q - 1; i >= 0; i--) { double v = x[i]; for (k = i + 1; k < q; k++) v -= L[(size_t)k * q + i] * x[k]; x[i] = v / L[(size_t)i * q + i]; } }
/* inverse of a symmetric positive definite matrix: out = A^-1 (A is destroyed); returns 0 if A is not positive definite */
static int ame_spdinv(double *A, int q, double *out) {
	int i, j;
	if (!ame_chol(A, q)) return 0;
	for (j = 0; j < q; j++) {
		for (i = 0; i < q; i++) out[(size_t)i * q + j] = (i == j) ? 1.0 : 0.0;
	}
	{ double *col = malloc(sizeof(double) * q); if (!col) return 0;
	for (j = 0; j < q; j++) { for (i = 0; i < q; i++) col[i] = out[(size_t)i * q + j]; ame_lsolve(A, q, col); ame_ltsolve(A, q, col); for (i = 0; i < q; i++) out[(size_t)i * q + j] = col[i]; }
	free(col); }
	return 1;
}
/* inverse Wishart draw: S ~ IW(Psi, nu) i.e. S^-1 ~ Wishart(Psi^-1, nu) (the convention of amen: solve(rwish(solve(Psi), nu))) ; out q x q */
static int ame_riwish(Rng *r, const double *Psi, double nu, int q, double *out) {
	double *P = malloc(sizeof(double) * q * q), *Pi = malloc(sizeof(double) * q * q), *Lp = malloc(sizeof(double) * q * q), *Am = malloc(sizeof(double) * q * q), *T = malloc(sizeof(double) * q * q), *W = malloc(sizeof(double) * q * q);
	int i, j, k, ok = 1;
	if (!P || !Pi || !Lp || !Am || !T || !W) { free(P); free(Pi); free(Lp); free(Am); free(T); free(W); return 0; }
	memcpy(P, Psi, sizeof(double) * q * q);
	if (!ame_spdinv(P, q, Pi)) ok = 0; /* Pi = Psi^-1 */
	if (ok) { memcpy(Lp, Pi, sizeof(double) * q * q); if (!ame_chol(Lp, q)) ok = 0; }
	if (ok) {
		for (i = 0; i < q; i++) for (j = 0; j < q; j++) Am[(size_t)i * q + j] = 0.0;
		for (i = 0; i < q; i++) { Am[(size_t)i * q + i] = sqrt(2.0 * rgamma(r, 0.5 * (nu - i))); for (j = 0; j < i; j++) Am[(size_t)i * q + j] = rnorm(r); }
		/* W = (Lp Am)(Lp Am)' */
		for (i = 0; i < q; i++) for (j = 0; j < q; j++) { double v = 0; for (k = 0; k <= j; k++) v += Lp[(size_t)i * q + k] * 0; T[(size_t)i * q + j] = v; }
		for (i = 0; i < q; i++) for (j = 0; j < q; j++) { double v = 0; for (k = 0; k < q; k++) v += Lp[(size_t)i * q + k] * Am[(size_t)k * q + j]; T[(size_t)i * q + j] = v; }
		for (i = 0; i < q; i++) for (j = 0; j < q; j++) { double v = 0; for (k = 0; k < q; k++) v += T[(size_t)i * q + k] * T[(size_t)j * q + k]; W[(size_t)i * q + j] = v; }
		if (!ame_spdinv(W, q, out)) ok = 0;
	}
	free(P); free(Pi); free(Lp); free(Am); free(T); free(W);
	return ok;
}

/* symmetric 2 x 2 square root of the inverse of [[1, rho], [rho, 1]] * s2 : returns (g, d) with the matrix [[g, d], [d, g]] = Se^(-1/2) */
static void ame_ihalf(double rho, double s2, double *g, double *d) {
	/* eigenvalues of Se: s2 (1 + rho) (vector (1,1)/sqrt2), s2 (1 - rho) (vector (1,-1)/sqrt2) */
	double e1 = 1.0 / sqrt(s2 * (1.0 + rho)), e2 = 1.0 / sqrt(s2 * (1.0 - rho));
	*g = 0.5 * (e1 + e2); *d = 0.5 * (e1 - e2);
}

typedef struct {
	int n, fam, R, p, rvar, cvar, dcor, ymx, K, T, sym, rep, shrink;
	double nu0, s20, asp, eta0, kappa0;
	double *iV0, *m0, Sab0[4], *Suv0;
	double *X, *Y, *odmax, *odobs, *YL, *uYv;
	/* state */
	double *Z, *beta, *a, *b, *U, *V, Sab[4], *Suv, s2, rho;
} Ame;

#define AME_HASS2(m) ((m)->fam == 0 || (m)->fam == 6 || (m)->fam == 7)
#define AME_S2(m) (AME_HASS2(m) ? (m)->s2 : 1.0)
#define AX(m, k, i, j) ((m)->X[((size_t)(k) * (m)->n + (i)) * (m)->n + (j)])

/* the view of replicate t: shares the parameters, points at the t-th slice of the data */
static Ame ame_view(const Ame *m, int t) {
	Ame v = *m; size_t nn = (size_t)m->n * m->n;
	v.Z = m->Z + nn * t; v.Y = m->Y + nn * t; v.X = m->X + nn * m->p * t; v.odobs = m->odobs + (size_t)m->n * t;
	v.YL = m->ymx > 0 ? m->YL + (size_t)m->n * m->ymx * t : m->YL;
	return v;
}

static void ame_ez(const Ame *m, double *EZ) {
	int n = m->n, i, j, k, r;
	for (i = 0; i < n; i++) for (j = 0; j < n; j++) {
		double v = m->a[i] + m->b[j];
		for (k = 0; k < m->p; k++) v += m->beta[k] * AX(m, k, i, j);
		for (r = 0; r < m->R; r++) v += m->U[(size_t)i * m->R + r] * m->V[(size_t)j * m->R + r];
		EZ[(size_t)i * n + j] = v;
	}
}

/* one conditional update of the latent cell (i, j) given its partner, truncated to (lb, ub) */
static void ame_cell(Ame *m, Rng *rg, const double *EZ, int i, int j, double lb, double ub, double sd) {
	size_t ij = (size_t)i * m->n + j, ji = (size_t)j * m->n + i;
	double mu = EZ[ij] + m->rho * (m->Z[ji] - EZ[ji]);
	m->Z[ij] = ame_rtn(rg, mu, sd, lb, ub);
}

/* class labels of the cells: bin 0/1/-1(NA), ord 1..K/-1(NA), frn, rrl: 0 (not ranked), 1..ymx ranks, -1 NA; cbin 0/1/-1. lab[ij] */
static int ame_lab(const Ame *m, size_t ij) {
	double y = m->Y[ij];
	if (AME_ISNA(y)) return -1;
	return (int)(y + 0.5);
}

static void ame_sweep_class(Ame *m, Rng *rg, const double *EZ, const int *lab, int w, const double *lbv, const double *ubv, double sd) {
	/* lbv/ubv indexed by row (n) */
	int n = m->n, i, j, tri;
	for (tri = 0; tri < 2; tri++) {
		for (i = 0; i < n; i++) for (j = 0; j < n; j++) {
			if (i == j) continue;
			if ((tri == 0 && j < i) || (tri == 1 && j > i)) continue;
			if (lab[(size_t)i * n + j] != w) continue;
			ame_cell(m, rg, EZ, i, j, lbv ? lbv[i] : -1e300, ubv ? ubv[i] : 1e300, sd);
		}
	}
}

static void ame_update_Z(Ame *m, Rng *rg, const double *EZ) {
	int n = m->n, i, j, w, nl, *lab = malloc(sizeof(int) * (size_t)n * n);
	double sd = sqrt(AME_S2(m) * (1.0 - m->rho * m->rho));
	double *lbv = malloc(sizeof(double) * n), *ubv = malloc(sizeof(double) * n);
	if (!lab || !lbv || !ubv) { free(lab); free(lbv); free(ubv); return; }
	for (i = 0; i < n; i++) for (j = 0; j < n; j++) lab[(size_t)i * n + j] = (m->fam >= 1 && m->fam <= 5) ? ame_lab(m, (size_t)i * n + j) : 0;
	if (m->fam == 7) { /* Poisson: y_ij ~ Poisson(exp z_ij), a Metropolis step (independence proposal from a Laplace approximation) per cell */
		int tri;
		for (tri = 0; tri < 2; tri++) for (i = 0; i < n; i++) for (j = 0; j < n; j++) {
			size_t ij = (size_t)i * n + j, ji = (size_t)j * n + i;
			double mu, v, y, z, zs, f1, f2, tau, zp, lf, lfp, lq, lqp;
			int it;
			if (i == j) continue;
			if ((tri == 0 && j < i) || (tri == 1 && j > i)) continue;
			mu = EZ[ij] + m->rho * (m->Z[ji] - EZ[ji]);
			if (AME_ISNA(m->Y[ij])) { m->Z[ij] = mu + sd * rnorm(rg); continue; }
			y = m->Y[ij]; v = sd * sd; z = m->Z[ij]; zs = mu;
			/* the proposal does not depend on the current value: the mode of the (concave) log density found from a fixed start */
			for (it = 0; it < 60; it++) { double ez = exp(zs > 30 ? 30 : zs), stp; f1 = y - ez - (zs - mu) / v; f2 = -ez - 1.0 / v; stp = f1 / f2; if (stp > 5) stp = 5; if (stp < -5) stp = -5; zs -= stp; if (fabs(stp) < 1e-9) break; }
			f2 = -exp(zs) - 1.0 / v; tau = sqrt(1.3 / (-f2));
			zp = zs + tau * rnorm(rg);
			lf = y * z - exp(z > 30 ? 30 : z) - 0.5 * (z - mu) * (z - mu) / v;
			lfp = y * zp - exp(zp > 30 ? 30 : zp) - 0.5 * (zp - mu) * (zp - mu) / v;
			lq = -0.5 * (z - zs) * (z - zs) / (tau * tau); lqp = -0.5 * (zp - zs) * (zp - zs) / (tau * tau);
			if (log(runif(rg)) < lfp - lf + lq - lqp) m->Z[ij] = zp;
		}
	}
	else if (m->fam == 0 || m->fam == 6) { /* normal / tobit */
		if (m->fam == 6) {
			/* censored cells (y <= 0): truncated to (-inf, 0) */
			for (i = 0; i < n; i++) for (j = 0; j < n; j++) { size_t ij = (size_t)i * n + j; lab[ij] = (i != j && !AME_ISNA(m->Y[ij]) && m->Y[ij] <= 0.0) ? 0 : (AME_ISNA(m->Y[ij]) ? -1 : 1); }
			for (i = 0; i < n; i++) { lbv[i] = -1e300; ubv[i] = 0.0; }
			ame_sweep_class(m, rg, EZ, lab, 0, lbv, ubv, sd);
		}
		/* missing cells: conditional normal */
		for (i = 0; i < n; i++) { lbv[i] = -1e300; ubv[i] = 1e300; }
		for (i = 0; i < n; i++) for (j = 0; j < n; j++) { size_t ij = (size_t)i * n + j; lab[ij] = AME_ISNA(m->Y[ij]) ? -1 : 1; }
		ame_sweep_class(m, rg, EZ, lab, -1, lbv, ubv, sd);
	}
	else if (m->fam == 1) { /* binary probit */
		for (i = 0; i < n; i++) { lbv[i] = -1e300; ubv[i] = 1e300; }
		ame_sweep_class(m, rg, EZ, lab, -1, lbv, ubv, sd);
		for (i = 0; i < n; i++) { lbv[i] = -1e300; ubv[i] = 0.0; }
		ame_sweep_class(m, rg, EZ, lab, 0, lbv, ubv, sd);
		for (i = 0; i < n; i++) { lbv[i] = 0.0; ubv[i] = 1e300; }
		ame_sweep_class(m, rg, EZ, lab, 1, lbv, ubv, sd);
	}
	else if (m->fam == 2) { /* ordinal rank likelihood: classes 1..K; bounds from the neighbouring classes */
		int K = m->K, *ord = malloc(sizeof(int) * (K + 1)), t;
		for (i = 0; i < n; i++) { lbv[i] = -1e300; ubv[i] = 1e300; }
		if (ord) {
			for (t = 0; t <= K; t++) ord[t] = t == 0 ? -1 : t;
			for (t = K; t > 0; t--) { int u = (int)(runif(rg) * (t + 1)); int tmp = ord[t]; ord[t] = ord[u]; ord[u] = tmp; }
			for (t = 0; t <= K; t++) {
				double lo = -1e300, hi = 1e300;
				w = ord[t];
				if (w == -1) { ame_sweep_class(m, rg, EZ, lab, -1, lbv, ubv, sd); continue; }
				for (i = 0; i < n; i++) for (j = 0; j < n; j++) if (i != j) {
					int l = lab[(size_t)i * n + j];
					if (l == w - 1 && m->Z[(size_t)i * n + j] > lo) lo = m->Z[(size_t)i * n + j];
					if (l == w + 1 && m->Z[(size_t)i * n + j] < hi) hi = m->Z[(size_t)i * n + j];
				}
				for (i = 0; i < n; i++) { lbv[i] = lo; ubv[i] = hi; }
				ame_sweep_class(m, rg, EZ, lab, w, lbv, ubv, sd);
			}
			free(ord);
		}
	}
	else if (m->fam == 3) { /* censored binary */
		int yv;
		for (yv = 0; yv < 2; yv++) {
			for (i = 0; i < n; i++) {
				double mx = -1e300, mn = 1e300;
				for (j = 0; j < n; j++) if (i != j) {
					int l = lab[(size_t)i * n + j];
					if (l == 0 && m->Z[(size_t)i * n + j] > mx) mx = m->Z[(size_t)i * n + j];
					if (l == 1 && m->Z[(size_t)i * n + j] < mn) mn = m->Z[(size_t)i * n + j];
				}
				if (yv == 1) { lbv[i] = mx > 0.0 ? mx : 0.0; ubv[i] = 1e300; }
				else { lbv[i] = -1e300; ubv[i] = m->odobs[i] < m->odmax[i] ? 0.0 : mn; }
			}
			ame_sweep_class(m, rg, EZ, lab, yv, yv == 1 ? lbv : NULL, yv == 1 ? NULL : ubv, sd);
		}
		for (i = 0; i < n; i++) { lbv[i] = -1e300; ubv[i] = 1e300; }
		ame_sweep_class(m, rg, EZ, lab, -1, lbv, ubv, sd);
	}
	else { /* 4 fixed rank nomination, 5 row rank likelihood */
		int ymx = m->ymx, *cls = malloc(sizeof(int) * (ymx + 2)), t;
		if (cls) {
			nl = ymx + 2;
			for (t = 0; t < nl; t++) cls[t] = t - 1;
			for (t = nl - 1; t > 0; t--) { int u = (int)(runif(rg) * (t + 1)); int tmp = cls[t]; cls[t] = cls[u]; cls[u] = tmp; }
			/* rrl: the classes are visited in the order -1, 0, 1, ... as in amen */
			if (m->fam == 5) for (t = 0; t < nl; t++) cls[t] = t - 1;
			for (t = 0; t < nl; t++) {
				int y = cls[t];
				for (i = 0; i < n; i++) {
					double lb, ub;
					if (y <= 0) lb = -1e300;
					else if (y == 1) {
						double mx = -1e300;
						for (j = 0; j < n; j++) if (i != j && lab[(size_t)i * n + j] == 0 && m->Z[(size_t)i * n + j] > mx) mx = m->Z[(size_t)i * n + j];
						lb = (m->fam == 4 && mx < 0.0) ? 0.0 : mx;
					}
					else { int c = (int)m->YL[(size_t)i * ymx + (y - 2)]; lb = c > 0 ? m->Z[(size_t)i * n + (c - 1)] : -1e300; }
					if (y == -1) ub = 1e300;
					else if (y >= 0 && y < ymx) { int c = (int)m->YL[(size_t)i * ymx + y]; ub = c > 0 ? m->Z[(size_t)i * n + (c - 1)] : 1e300; }
					else ub = 1e300;
					if (y == 0 && m->fam == 4 && m->odobs[i] < m->odmax[i]) ub = 0.0;
					lbv[i] = lb; ubv[i] = ub;
				}
				ame_sweep_class(m, rg, EZ, lab, y, lbv, ubv, sd);
			}
			free(cls);
		}
	}
	/* the diagonal is augmented: z_ii ~ N(eta_ii, s2 (1 + rho)) */
	for (i = 0; i < n; i++) m->Z[(size_t)i * n + i] = EZ[(size_t)i * n + i] + sqrt(AME_S2(m) * (1.0 + m->rho)) * rnorm(rg);
	free(lab); free(lbv); free(ubv);
}

/* s2 | rest (normal, tobit, Poisson): scaled inverse chi-squared as amen::rs2_fc (one network) or rs2_rep_fc (replicated networks: pairs only); EZ: T slices of n x n */
static void ame_update_s2(Ame *m, Rng *rg, const double *EZ) {
	int n = m->n, i, j, t; double g, d, ss = 0.0, cnt = 0.0; size_t nn = (size_t)n * n;
	ame_ihalf(m->rho, 1.0, &g, &d);
	for (t = 0; t < m->T; t++) {
		const double *Zt = m->Z + nn * t, *Et = EZ + nn * t;
		for (i = 0; i < n; i++) for (j = i + 1; j < n; j++) {
			double e1 = Zt[(size_t)i * n + j] - Et[(size_t)i * n + j], e2 = Zt[(size_t)j * n + i] - Et[(size_t)j * n + i];
			double w1 = g * e1 + d * e2, w2 = d * e1 + g * e2;
			ss += w1 * w1 + w2 * w2; cnt += 2.0;
		}
		if (!m->rep) for (i = 0; i < n; i++) { double e = (Zt[(size_t)i * n + i] - Et[(size_t)i * n + i]) / sqrt(1.0 + m->rho); ss += e * e; cnt += 1.0; }
	}
	m->s2 = (ss + m->nu0 * m->s20) / 2.0 / rgamma(rg, (cnt + m->nu0) / 2.0);
}

static void ame_update_rho(Ame *m, Rng *rg, const double *EZ) {
	int n = m->n, i, j, t; double s2 = AME_HASS2(m) ? m->s2 : 1.0, sd = sqrt(s2), s11 = 0, s22 = 0, s12 = 0, emcp, emss, cr, sr, rho1, lhr, mm, rho = m->rho, a, b, u, pl, ph;
	long cnt = 0; size_t nn = (size_t)n * n;
	double mean1 = 0, mean2 = 0;
	for (t = 0; t < m->T; t++) {
		const double *Zt = m->Z + nn * t, *Et = EZ + nn * t;
		for (i = 0; i < n; i++) for (j = i + 1; j < n; j++) {
			double e1 = (Zt[(size_t)i * n + j] - Et[(size_t)i * n + j]) / sd, e2 = (Zt[(size_t)j * n + i] - Et[(size_t)j * n + i]) / sd;
			s11 += e1 * e1; s22 += e2 * e2; s12 += e1 * e2; mean1 += e1; mean2 += e2; cnt++;
		}
	}
	mm = (double)cnt;
	emcp = s12; emss = s11 + s22;
	{ double c1 = s11 - mean1 * mean1 / mm, c2 = s22 - mean2 * mean2 / mm, c12 = s12 - mean1 * mean2 / mm; cr = c12 / sqrt(c1 * c2); }
	sr = 2.0 * (1.0 - cr * cr) / sqrt(mm);
	a = ame_phi((-1.0 - rho) / sr); b = ame_phi((1.0 - rho) / sr);
	u = a + (b - a) * runif(rg);
	rho1 = rho + sr * ame_qnorm(u);
	if (!(rho1 > -1.0 && rho1 < 1.0)) return;
	pl = -0.5 * (mm * log(1.0 - rho1 * rho1) + (emss - 2.0 * rho1 * emcp) / (1.0 - rho1 * rho1));
	ph = -0.5 * (mm * log(1.0 - rho * rho) + (emss - 2.0 * rho * emcp) / (1.0 - rho * rho));
	lhr = pl - ph + m->asp * ((-0.5 * log(1.0 - rho1 * rho1)) - (-0.5 * log(1.0 - rho * rho)));
	if (log(runif(rg)) < lhr) rho = rho1;
	m->rho = fabs(rho) > 0.995 ? (rho < 0 ? -0.995 : 0.995) : rho;
}

/* (beta, a, b) | Z - UV: one Gaussian over all dyads (and the augmented diagonal) */
static int ame_update_bab(Ame *m, Rng *rg) {
	int n = m->n, p = m->p, na = m->rvar ? n : 0, nb = m->cvar ? n : 0, q = p + na + nb, i, j, k, s, t, tt;
	double s2 = AME_S2(m), rho = m->rho;
	double Si11 = 1.0 / (s2 * (1.0 - rho * rho)), Si12 = -rho * Si11, sd1 = 1.0 / (s2 * (1.0 + rho));
	double *Q = calloc((size_t)q * q, sizeof(double)), *l = calloc(q, sizeof(double)), *zr = malloc(sizeof(double) * q);
	int *idx = malloc(sizeof(int) * (p + 4)); double *v1 = malloc(sizeof(double) * (p + 4)), *v2 = malloc(sizeof(double) * (p + 4));
	double P[4], dtm;
	if (!Q || !l || !zr || !idx || !v1 || !v2) { free(Q); free(l); free(zr); free(idx); free(v1); free(v2); return 0; }
	/* prior */
	for (s = 0; s < p; s++) for (t = 0; t < p; t++) Q[(size_t)s * q + t] += m->iV0[(size_t)s * p + t];
	for (s = 0; s < p; s++) { double v = 0; for (t = 0; t < p; t++) v += m->iV0[(size_t)s * p + t] * m->m0[t]; l[s] += v; }
	if (m->rvar && m->cvar) {
		dtm = m->Sab[0] * m->Sab[3] - m->Sab[1] * m->Sab[1];
		P[0] = m->Sab[3] / dtm; P[1] = -m->Sab[1] / dtm; P[3] = m->Sab[0] / dtm;
		for (i = 0; i < n; i++) { Q[(size_t)(p + i) * q + (p + i)] += P[0]; Q[(size_t)(p + n + i) * q + (p + n + i)] += P[3]; Q[(size_t)(p + i) * q + (p + n + i)] += P[1]; Q[(size_t)(p + n + i) * q + (p + i)] += P[1]; }
	} else if (m->rvar) { for (i = 0; i < n; i++) Q[(size_t)(p + i) * q + (p + i)] += 1.0 / m->Sab[0]; }
	else if (m->cvar) { for (i = 0; i < n; i++) Q[(size_t)(p + i) * q + (p + i)] += 1.0 / m->Sab[3]; }
	for (tt = 0; tt < m->T; tt++) {
	Ame vw = ame_view(m, tt); Ame *mv = &vw;
	/* data: off-diagonal pairs */
	for (i = 0; i < n; i++) for (j = i + 1; j < n; j++) {
		int ne = 0; double y1, y2, uv1 = 0, uv2 = 0; int r;
		for (r = 0; r < m->R; r++) { uv1 += m->U[(size_t)i * m->R + r] * m->V[(size_t)j * m->R + r]; uv2 += m->U[(size_t)j * m->R + r] * m->V[(size_t)i * m->R + r]; }
		y1 = mv->Z[(size_t)i * n + j] - uv1; y2 = mv->Z[(size_t)j * n + i] - uv2;
		for (k = 0; k < p; k++) { idx[ne] = k; v1[ne] = AX(mv, k, i, j); v2[ne] = AX(mv, k, j, i); ne++; }
		if (m->rvar) { idx[ne] = p + i; v1[ne] = 1.0; v2[ne] = 0.0; ne++; idx[ne] = p + j; v1[ne] = 0.0; v2[ne] = 1.0; ne++; }
		if (m->cvar) { idx[ne] = p + na + j; v1[ne] = 1.0; v2[ne] = 0.0; ne++; idx[ne] = p + na + i; v1[ne] = 0.0; v2[ne] = 1.0; ne++; }
		for (s = 0; s < ne; s++) {
			l[idx[s]] += (Si11 * v1[s] + Si12 * v2[s]) * y1 + (Si12 * v1[s] + Si11 * v2[s]) * y2;
			for (t = 0; t < ne; t++) Q[(size_t)idx[s] * q + idx[t]] += Si11 * (v1[s] * v1[t] + v2[s] * v2[t]) + Si12 * (v1[s] * v2[t] + v2[s] * v1[t]);
		}
	}
	/* data: the augmented diagonal */
	for (i = 0; i < n; i++) {
		int ne = 0, r; double y = mv->Z[(size_t)i * n + i];
		for (r = 0; r < m->R; r++) y -= m->U[(size_t)i * m->R + r] * m->V[(size_t)i * m->R + r];
		for (k = 0; k < p; k++) { idx[ne] = k; v1[ne] = AX(mv, k, i, i); ne++; }
		if (m->rvar) { idx[ne] = p + i; v1[ne] = 1.0; ne++; }
		if (m->cvar) { idx[ne] = p + na + i; v1[ne] = 1.0; ne++; }
		for (s = 0; s < ne; s++) { l[idx[s]] += sd1 * v1[s] * y; for (t = 0; t < ne; t++) Q[(size_t)idx[s] * q + idx[t]] += sd1 * v1[s] * v1[t]; }
	}
	}
	if (!ame_chol(Q, q)) { free(Q); free(l); free(zr); free(idx); free(v1); free(v2); return 0; }
	memcpy(zr, l, sizeof(double) * q);
	ame_lsolve(Q, q, zr);
	for (s = 0; s < q; s++) zr[s] += rnorm(rg);
	ame_ltsolve(Q, q, zr);
	for (k = 0; k < p; k++) m->beta[k] = zr[k];
	for (i = 0; i < n; i++) { m->a[i] = m->rvar ? zr[p + i] : 0.0; m->b[i] = m->cvar ? zr[p + na + i] : 0.0; }
	free(Q); free(l); free(zr); free(idx); free(v1); free(v2);
	return 1;
}

static void ame_update_Sab(Ame *m, Rng *rg) {
	int n = m->n, i; double ss11 = 0, ss12 = 0, ss22 = 0;
	for (i = 0; i < n; i++) { ss11 += m->a[i] * m->a[i]; ss12 += m->a[i] * m->b[i]; ss22 += m->b[i] * m->b[i]; }
	if (m->rvar && m->cvar) {
		double Psi[4], out[4];
		Psi[0] = m->eta0 * m->Sab0[0] + ss11; Psi[1] = Psi[2] = m->eta0 * m->Sab0[1] + ss12; Psi[3] = m->eta0 * m->Sab0[3] + ss22;
		if (ame_riwish(rg, Psi, m->eta0 + n, 2, out)) { m->Sab[0] = out[0]; m->Sab[1] = m->Sab[2] = out[1]; m->Sab[3] = out[3]; }
	}
	else if (m->rvar) m->Sab[0] = ((1.0 + ss11) / 2.0) / rgamma(rg, (1.0 + n) / 2.0);
	else if (m->cvar) m->Sab[3] = ((1.0 + ss22) / 2.0) / rgamma(rg, (1.0 + n) / 2.0);
}

static void ame_update_Suv(Ame *m, Rng *rg) {
	int n = m->n, R = m->R, q = 2 * R, i, s, t; double *Psi = malloc(sizeof(double) * q * q), *out = malloc(sizeof(double) * q * q), *w = malloc(sizeof(double) * q);
	if (!Psi || !out || !w) { free(Psi); free(out); free(w); return; }
	for (s = 0; s < q; s++) for (t = 0; t < q; t++) Psi[(size_t)s * q + t] = m->kappa0 * m->Suv0[(size_t)s * q + t];
	for (i = 0; i < n; i++) {
		for (s = 0; s < R; s++) { w[s] = m->U[(size_t)i * R + s]; w[R + s] = m->V[(size_t)i * R + s]; }
		for (s = 0; s < q; s++) for (t = 0; t < q; t++) Psi[(size_t)s * q + t] += w[s] * w[t];
	}
	if (ame_riwish(rg, Psi, m->kappa0 + n, q, out)) memcpy(m->Suv, out, sizeof(double) * q * q);
	free(Psi); free(out); free(w);
}

/* conditional mean of coordinate c of (u_i, v_i) given the others: b0 = Suv[c, -c] Suv[-c,-c]^-1, v0 = Suv[c,c] - b0 Suv[-c,c]; returns 0 on failure */
static int ame_cond(const double *Suv, int q, int c, double *b0, double *v0) {
	int s, t, k = 0; double *A = malloc(sizeof(double) * (q - 1) * (q - 1) + 1), *Ai = malloc(sizeof(double) * (q - 1) * (q - 1) + 1), *sc = malloc(sizeof(double) * q);
	if (!A || !Ai || !sc) { free(A); free(Ai); free(sc); return 0; }
	if (q == 1) { *v0 = Suv[0]; free(A); free(Ai); free(sc); return 1; }
	for (s = 0; s < q; s++) { if (s == c) continue; sc[k++] = Suv[(size_t)c * q + s]; }
	{ int i2 = 0; for (s = 0; s < q; s++) { int j2 = 0; if (s == c) continue; for (t = 0; t < q; t++) { if (t == c) continue; A[(size_t)i2 * (q - 1) + j2] = Suv[(size_t)s * q + t]; j2++; } i2++; } }
	if (!ame_spdinv(A, q - 1, Ai)) { free(A); free(Ai); free(sc); return 0; }
	{ double acc = 0; for (s = 0; s < q - 1; s++) { double v = 0; for (t = 0; t < q - 1; t++) v += sc[t] * Ai[(size_t)t * (q - 1) + s]; b0[s] = v; acc += v * sc[s]; } *v0 = Suv[(size_t)c * q + c] - acc; }
	free(A); free(Ai); free(sc);
	return 1;
}

static int ame_update_UV(Ame *m, Rng *rg) {
	int n = m->n, R = m->R, q = 2 * R, i, j, r, s, k, tt; double g, d, s2 = AME_S2(m), Tn = (double)m->T;
	double *E = malloc(sizeof(double) * (size_t)n * n), *Es = malloc(sizeof(double) * (size_t)n * n), *b0 = malloc(sizeof(double) * (q > 1 ? q : 1)), *m0 = malloc(sizeof(double) * n), *Esv = malloc(sizeof(double) * n), *e = malloc(sizeof(double) * n), *xr = malloc(sizeof(double) * n);
	int *ord = malloc(sizeof(int) * R);
	if (!E || !Es || !b0 || !m0 || !Esv || !e || !xr || !ord) { free(E); free(Es); free(b0); free(m0); free(Esv); free(e); free(xr); free(ord); return 0; }
	ame_ihalf(m->rho, s2, &g, &d);
	/* E = Z - (X beta + a + b) */
	for (i = 0; i < n * n; i++) E[i] = 0.0;
	for (tt = 0; tt < m->T; tt++) {
		Ame vw = ame_view(m, tt); Ame *mv = &vw;
		for (i = 0; i < n; i++) for (j = 0; j < n; j++) { double v = mv->Z[(size_t)i * n + j] - m->a[i] - m->b[j]; for (k = 0; k < m->p; k++) v -= m->beta[k] * AX(mv, k, i, j); E[(size_t)i * n + j] += v; }
	}
	for (r = 0; r < R; r++) ord[r] = r;
	for (r = R - 1; r > 0; r--) { int u = (int)(runif(rg) * (r + 1)); int tmp = ord[r]; ord[r] = ord[u]; ord[u] = tmp; }
	for (s = 0; s < R; s++) {
		double v0, a, c, ssv, ssu, sev;
		r = ord[s];
		/* Er = E - sum_{k != r} u_k v_k'; Es = (g^2 + d^2) Er + 2 g d Er' */
		for (i = 0; i < n; i++) for (j = 0; j < n; j++) { double v = E[(size_t)i * n + j]; for (k = 0; k < R; k++) if (k != r) v -= Tn * m->U[(size_t)i * R + k] * m->V[(size_t)j * R + k]; Es[(size_t)i * n + j] = v; }
		/* symmetrise */
		for (i = 0; i < n; i++) for (j = i; j < n; j++) { double x1 = Es[(size_t)i * n + j], x2 = Es[(size_t)j * n + i]; Es[(size_t)i * n + j] = (g * g + d * d) * x1 + 2 * g * d * x2; Es[(size_t)j * n + i] = (g * g + d * d) * x2 + 2 * g * d * x1; }
		/* u_r | v_r: coordinate r of (u, v) given the other 2R - 1 coordinates (U[, -r], V) */
		if (!ame_cond(m->Suv, q, r, b0, &v0)) { free(E); free(Es); free(b0); free(m0); free(Esv); free(e); free(xr); free(ord); return 0; }
		for (i = 0; i < n; i++) {
			double v = 0; int cc = 0;
			for (k = 0; k < q; k++) { double val; if (k == r) continue; val = k < R ? m->U[(size_t)i * R + k] : m->V[(size_t)i * R + (k - R)]; v += b0[cc] * val; cc++; }
			m0[i] = v;
		}
		for (j = 0; j < n; j++) xr[j] = m->V[(size_t)j * R + r];
		ssv = 0; for (j = 0; j < n; j++) ssv += xr[j] * xr[j]; if (ssv < 1e-6) ssv = 1e-6;
		a = Tn * (g * g + d * d) * ssv + 1.0 / v0;
		c = -2.0 * Tn * g * d / (a * a + a * 2.0 * Tn * g * d * ssv);
		for (i = 0; i < n; i++) { double v = 0; for (j = 0; j < n; j++) v += Es[(size_t)i * n + j] * xr[j]; Esv[i] = v; }
		{ double sm = 0; for (i = 0; i < n; i++) sm += (Esv[i] + m0[i] / v0) * xr[i]; sev = sm; }
		for (i = 0; i < n; i++) e[i] = rnorm(rg);
		{ double ah = sqrt(1.0 / a), bh = (sqrt(1.0 / a + ssv * c) - sqrt(1.0 / a)) / ssv, se = 0; for (i = 0; i < n; i++) se += xr[i] * e[i];
		  for (i = 0; i < n; i++) m->U[(size_t)i * R + r] = Esv[i] / a + c * xr[i] * sev + m0[i] / (a * v0) + ah * e[i] + bh * xr[i] * se; }
		/* v_r | u_r (with the new u_r) */
		if (!ame_cond(m->Suv, q, R + r, b0, &v0)) { free(E); free(Es); free(b0); free(m0); free(Esv); free(e); free(xr); free(ord); return 0; }
		for (i = 0; i < n; i++) {
			double v = 0; int cc = 0;
			for (k = 0; k < q; k++) { double val; if (k == R + r) continue; val = k < R ? m->U[(size_t)i * R + k] : m->V[(size_t)i * R + (k - R)]; v += b0[cc] * val; cc++; }
			m0[i] = v;
		}
		for (i = 0; i < n; i++) xr[i] = m->U[(size_t)i * R + r];
		ssu = 0; for (i = 0; i < n; i++) ssu += xr[i] * xr[i]; if (ssu < 1e-6) ssu = 1e-6;
		a = Tn * (g * g + d * d) * ssu + 1.0 / v0;
		c = -2.0 * Tn * g * d / (a * a + a * 2.0 * Tn * g * d * ssu);
		for (j = 0; j < n; j++) { double v = 0; for (i = 0; i < n; i++) v += Es[(size_t)i * n + j] * xr[i]; Esv[j] = v; }
		{ double sm = 0; for (j = 0; j < n; j++) sm += (Esv[j] + m0[j] / v0) * xr[j]; sev = sm; }
		for (j = 0; j < n; j++) e[j] = rnorm(rg);
		{ double ah = sqrt(1.0 / a), bh = (sqrt(1.0 / a + ssu * c) - sqrt(1.0 / a)) / ssu, se = 0; for (j = 0; j < n; j++) se += xr[j] * e[j];
		  for (j = 0; j < n; j++) m->V[(size_t)j * R + r] = Esv[j] / a + c * xr[j] * sev + m0[j] / (a * v0) + ah * e[j] + bh * xr[j] * se; }
	}
	free(E); free(Es); free(b0); free(m0); free(Esv); free(e); free(xr); free(ord);
	return 1;
}

/* symmetric networks: amen's rUV_sym_fc. E: n x n symmetric residual (without the multiplicative term), s2 the error variance of the average; V = U diag(L) */
static int ame_update_UVsym(Ame *m, Rng *rg, const double *E, double s2) {
	int n = m->n, R = m->R, i, j, r, k, rr, it;
	double *Ld = malloc(sizeof(double) * R), *ivU = malloc(sizeof(double) * R), *UU = malloc(sizeof(double) * R * R), *Q = malloc(sizeof(double) * R * R), *Qi = malloc(sizeof(double) * R * R), *Lc = malloc(sizeof(double) * R * R), *l = malloc(sizeof(double) * R), *z = malloc(sizeof(double) * R), *Er = malloc(sizeof(double) * (size_t)n * n);
	int *perm = malloc(sizeof(int) * n);
	if (!Ld || !ivU || !UU || !Q || !Qi || !Lc || !l || !z || !Er || !perm) { free(Ld); free(ivU); free(UU); free(Q); free(Qi); free(Lc); free(l); free(z); free(Er); free(perm); return 0; }
	for (r = 0; r < R; r++) { double u1 = m->U[r], v1 = m->V[r]; Ld[r] = (u1 != 0.0 && isfinite(v1 / u1)) ? v1 / u1 : 1.0; }
	for (r = 0; r < R; r++) { double ss = 0; for (i = 0; i < n; i++) ss += m->U[(size_t)i * R + r] * m->U[(size_t)i * R + r]; ivU[r] = rgamma(rg, (2.0 + n) / 2.0) / ((1.0 + ss) / 2.0); }
	for (r = 0; r < R; r++) for (k = 0; k < R; k++) { double v = 0; for (i = 0; i < n; i++) v += m->U[(size_t)i * R + r] * m->U[(size_t)i * R + k]; UU[(size_t)r * R + k] = v; }
	for (i = 0; i < n; i++) perm[i] = i;
	for (i = n - 1; i > 0; i--) { int u = (int)(runif(rg) * (i + 1)); int tmp = perm[i]; perm[i] = perm[u]; perm[u] = tmp; }
	for (it = 0; it < 4 * n; it++) {
		int ii = perm[it % n]; double *Ui = m->U + (size_t)ii * R;
		for (r = 0; r < R; r++) { double v = 0; for (j = 0; j < n; j++) v += m->U[(size_t)j * R + r] * E[(size_t)ii * n + j]; l[r] = Ld[r] * (v - Ui[r] * E[(size_t)ii * n + ii]) / s2; }
		for (r = 0; r < R; r++) for (k = 0; k < R; k++) Q[(size_t)r * R + k] = (r == k ? ivU[r] : 0.0) + Ld[r] * Ld[k] * (UU[(size_t)r * R + k] - Ui[r] * Ui[k]) / s2;
		if (!ame_spdinv(Q, R, Qi)) { free(Ld); free(ivU); free(UU); free(Q); free(Qi); free(Lc); free(l); free(z); free(Er); free(perm); return 0; }
		memcpy(Lc, Qi, sizeof(double) * R * R);
		if (!ame_chol(Lc, R)) { free(Ld); free(ivU); free(UU); free(Q); free(Qi); free(Lc); free(l); free(z); free(Er); free(perm); return 0; }
		for (r = 0; r < R; r++) z[r] = rnorm(rg);
		for (r = 0; r < R; r++) { double v = 0; for (k = 0; k < R; k++) v += Qi[(size_t)r * R + k] * l[k]; for (k = 0; k <= r; k++) v += Lc[(size_t)r * R + k] * z[k]; z[r] = v; }
		/* update UU: remove the old row, add the new */
		for (r = 0; r < R; r++) for (k = 0; k < R; k++) UU[(size_t)r * R + k] += z[r] * z[k] - Ui[r] * Ui[k];
		for (r = 0; r < R; r++) Ui[r] = z[r];
	}
	for (r = 0; r < R; r++) {
		double lsum = 0, qsum = 0, iq;
		for (i = 0; i < n; i++) for (j = 0; j < n; j++) { double v = E[(size_t)i * n + j]; for (rr = 0; rr < R; rr++) if (rr != r) v -= m->U[(size_t)i * R + rr] * Ld[rr] * m->U[(size_t)j * R + rr]; Er[(size_t)i * n + j] = v; }
		for (i = 0; i < n; i++) for (j = i + 1; j < n; j++) { double uu = m->U[(size_t)i * R + r] * m->U[(size_t)j * R + r]; lsum += Er[(size_t)i * n + j] * uu; qsum += uu * uu; }
		lsum /= s2; iq = 1.0 / (1.0 + qsum / s2);
		Ld[r] = iq * lsum + sqrt(iq) * rnorm(rg);
	}
	for (i = 0; i < n; i++) for (r = 0; r < R; r++) m->V[(size_t)i * R + r] = m->U[(size_t)i * R + r] * Ld[r];
	free(Ld); free(ivU); free(UU); free(Q); free(Qi); free(Lc); free(l); free(z); free(Er); free(perm);
	return 1;
}

/* simulated network for the posterior predictive mean (amen's simY_* functions): out n x n, NaN-coded (AME_NA) where the diagonal or the observed network has no value */
static double ame_rpois(Rng *rg, double lam) {
	if (lam < 30.0) { double L = exp(-lam), p = 1.0; int k = 0; do { k++; p *= runif(rg); } while (p > L); return (double)(k - 1); }
	{ double x = floor(lam + sqrt(lam) * rnorm(rg) + 0.5); return x < 0 ? 0.0 : x; }
}
static int ame_cmpd(const void *x, const void *y) { double a = *(const double *)x, b = *(const double *)y; return a < b ? -1 : (a > b ? 1 : 0); }
static void ame_simY(Ame *m, Rng *rg, const double *EZ, double *out, const double *cuts, int ncut, const double *uY) {
	int n = m->n, i, j; double c, d, s2 = AME_S2(m), rho = m->rho;
	double *ZS = malloc(sizeof(double) * (size_t)n * n), *EC = malloc(sizeof(double) * (size_t)n * n);
	if (!ZS || !EC) { free(ZS); free(EC); return; }
	c = (sqrt(1.0 + rho) + sqrt(1.0 - rho)) / 2.0; d = (sqrt(1.0 + rho) - sqrt(1.0 - rho)) / 2.0;
	for (i = 0; i < n * n; i++) EC[i] = rnorm(rg);
	for (i = 0; i < n; i++) for (j = 0; j < n; j++) ZS[(size_t)i * n + j] = EZ[(size_t)i * n + j] + sqrt(s2) * (c * EC[(size_t)i * n + j] + d * EC[(size_t)j * n + i]);
	for (i = 0; i < n * n; i++) out[i] = 0.0;
	if (m->fam == 0) for (i = 0; i < n * n; i++) out[i] = ZS[i];
	else if (m->fam == 6) for (i = 0; i < n * n; i++) out[i] = ZS[i] <= 0.0 ? 0.0 : ZS[i];
	else if (m->fam == 7) for (i = 0; i < n * n; i++) out[i] = ame_rpois(rg, exp(ZS[i] > 30.0 ? 30.0 : ZS[i]));
	else if (m->fam == 1) for (i = 0; i < n * n; i++) out[i] = ZS[i] > 0.0 ? 1.0 : 0.0;
	else if (m->fam == 2) {
		for (i = 0; i < n * n; i++) { int w; double y = uY[ncut]; for (w = 0; w < ncut; w++) if (ZS[i] <= cuts[w]) { y = uY[w]; break; } out[i] = y; }
	}
	else { /* cbin, frn, rrl: per row */
		double *zi = malloc(sizeof(double) * n); int *oi = malloc(sizeof(int) * n);
		if (zi && oi) for (i = 0; i < n; i++) {
			for (j = 0; j < n; j++) { zi[j] = (j == i || AME_ISNA(m->Y[(size_t)i * n + j])) ? -1e300 : ZS[(size_t)i * n + j]; oi[j] = j; }
			if (m->fam == 5) {
				int od = (int)(m->odobs[i] + 0.5), rk;
				/* the od largest values get ranks od .. 1 */
				for (rk = 0; rk < od; rk++) { int best = -1; double bv = -1e301; for (j = 0; j < n; j++) if (oi[j] >= 0 && zi[j] > bv) { bv = zi[j]; best = j; } if (best >= 0) { out[(size_t)i * n + best] = (double)(od - rk); oi[best] = -1; } }
			} else {
				int om = (int)(m->odmax[i] + 0.5), rk, nsel = 0;
				for (rk = 0; rk < om; rk++) { int best = -1; double bv = -1e301; for (j = 0; j < n; j++) if (oi[j] >= 0 && zi[j] > bv && zi[j] > 0.0) { bv = zi[j]; best = j; } if (best >= 0) { out[(size_t)i * n + best] = (double)(om - rk); oi[best] = -1; nsel++; } }
				if (m->fam == 3) for (j = 0; j < n; j++) if (out[(size_t)i * n + j] > 0.0) out[(size_t)i * n + j] = 1.0;
				if (m->fam == 4) { /* dense ranks of the selected values (as simY_frn) */
					/* ranks: the selected cells hold om, om-1, ...; re-rank to 1 .. nsel in increasing order */
					for (j = 0; j < n; j++) if (out[(size_t)i * n + j] > 0.0) out[(size_t)i * n + j] = out[(size_t)i * n + j] - (om - nsel);
				}
			}
		}
		free(zi); free(oi);
	}
	for (i = 0; i < n; i++) out[(size_t)i * n + i] = AME_NA;
	for (i = 0; i < n * n; i++) if (AME_ISNA(m->Y[i])) out[i] = AME_NA;
	free(ZS); free(EC);
}

static int run_ame(long L) {
	long pos = 0, idx; double h[24]; int k, n, p, R, fam, ok = 1, i, j, q, T, tt; long nscan, burn, odens, s, nsave, nrow_out = 0; uint64_t seed; Rng rg; Ame m; ST_double v;
	double *EZ = NULL, *Ys = NULL, *APS = NULL, *BPS = NULL, *UVPS = NULL, *YPS = NULL, *draws = NULL, *cuts = NULL, *uY = NULL, *Eb = NULL;
	int ncut = 0;
	size_t nn;
	memset(&m, 0, sizeof(m));
	if (L < 24) return 198;
	for (k = 0; k < 24; k++) { SF_vdata(1, (ST_int)(k + 1), &v); h[k] = v; }
	if ((int)h[0] != LSM_PROTOCOL) return 198;
	n = (int)h[1]; fam = (int)h[2]; R = (int)h[3]; p = (int)h[4]; T = (int)h[20];
	if (n < 3 || fam < 0 || fam > 7 || R < 0 || R > 10 || p < 0 || T < 1) return 198;
	nn = (size_t)n * n;
	m.n = n; m.fam = fam; m.R = R; m.p = p; m.rvar = (int)h[5]; m.cvar = (int)h[6]; m.dcor = (int)h[7]; m.T = T; m.sym = (int)h[21]; m.rep = (int)h[22];
	nscan = (long)h[8]; burn = (long)h[9]; odens = (long)h[10]; seed = (uint64_t)h[11];
	m.nu0 = h[12]; m.s20 = h[13]; m.asp = h[14]; m.eta0 = h[15]; m.kappa0 = h[16]; m.ymx = (int)h[17]; m.K = (int)h[18];
	if (nscan < 1 || burn < 0 || odens < 1) return 198;
	q = 2 * R;
	m.iV0 = malloc(sizeof(double) * (size_t)(p * p + 1)); m.m0 = malloc(sizeof(double) * (p + 1)); m.Suv0 = malloc(sizeof(double) * (size_t)(q * q + 1)); m.Suv = malloc(sizeof(double) * (size_t)(q * q + 1));
	m.beta = malloc(sizeof(double) * (p + 1)); m.a = malloc(sizeof(double) * n); m.b = malloc(sizeof(double) * n); m.U = malloc(sizeof(double) * (size_t)(n * R + 1)); m.V = malloc(sizeof(double) * (size_t)(n * R + 1));
	m.Z = malloc(sizeof(double) * nn * T); m.Y = malloc(sizeof(double) * nn * T); m.odmax = malloc(sizeof(double) * n); m.odobs = malloc(sizeof(double) * n * T);
	m.uYv = malloc(sizeof(double) * (m.K + 1));
	m.YL = malloc(sizeof(double) * (size_t)(n * (m.ymx > 0 ? m.ymx : 1)) * T); m.X = malloc(sizeof(double) * nn * (size_t)(p > 0 ? p : 1) * T);
	if (!m.iV0 || !m.m0 || !m.Suv0 || !m.Suv || !m.beta || !m.a || !m.b || !m.U || !m.V || !m.Z || !m.Y || !m.odmax || !m.odobs || !m.YL || !m.X || !m.uYv) ok = 0;
	pos = 24;
#define RD(dst, cnt) for (idx = 0; idx < (long)(cnt); idx++) { SF_vdata(1, (ST_int)(++pos), &v); (dst)[idx] = v; }
	if (ok) {
		RD(m.iV0, p * p); RD(m.m0, p); RD(m.Sab0, 4); RD(m.Suv0, q * q);
		{ double t[2]; RD(t, 2); m.s2 = t[0]; m.rho = t[1]; }
		RD(m.Sab, 4); RD(m.Suv, q * q); RD(m.beta, p); RD(m.a, n); RD(m.b, n); RD(m.U, n * R); RD(m.V, n * R); RD(m.Z, (long)nn * T); RD(m.Y, (long)nn * T); RD(m.odmax, n); RD(m.odobs, (long)n * T);
		RD(m.YL, (long)n * m.ymx * T); RD(m.uYv, m.K); RD(m.X, (long)nn * p * T);
		if (pos > L) ok = 0;
	}
	if (ok) {
		nsave = (burn + nscan) / odens - burn / odens;
		if (fam == 2) { /* cut points of the simulated ordinal network: cumulative class frequencies of the observed values */
			int K = m.K; double *fr = calloc(K + 1, sizeof(double)), tot = 0; cuts = malloc(sizeof(double) * (K + 1)); uY = malloc(sizeof(double) * (K + 1)); if (uY) memcpy(uY, m.uYv, sizeof(double) * K);
			if (fr && cuts && uY) { for (tt = 0; tt < T; tt++) for (i = 0; i < n; i++) for (j = 0; j < n; j++) if (i != j && !AME_ISNA(m.Y[nn * tt + (size_t)i * n + j])) { int c = (int)(m.Y[nn * tt + (size_t)i * n + j] + 0.5); if (c >= 1 && c <= K) { fr[c - 1] += 1.0; tot += 1.0; } }
				ncut = K - 1; { double cum = 0; for (i = 0; i < K; i++) { cum += fr[i] / tot; if (i < ncut) cuts[i] = cum; } } }
			free(fr);
		}
		EZ = malloc(sizeof(double) * nn * T); Ys = malloc(sizeof(double) * nn); APS = calloc(n, sizeof(double)); BPS = calloc(n, sizeof(double)); UVPS = calloc(nn, sizeof(double)); YPS = calloc(nn * T, sizeof(double)); Eb = malloc(sizeof(double) * nn);
		draws = malloc(sizeof(double) * (size_t)(nsave > 0 ? nsave : 1) * (size_t)(p + 5));
		if (!EZ || !Ys || !APS || !BPS || !UVPS || !YPS || !draws || !Eb) ok = 0;
	}
	if (ok) {
		long ns = 0; rng_seed(&rg, seed);
		for (s = 1; s <= burn + nscan; s++) {
			for (tt = 0; tt < T; tt++) { Ame vw = ame_view(&m, tt); ame_ez(&vw, EZ + nn * tt); }
			for (tt = 0; tt < T; tt++) { Ame vw = ame_view(&m, tt); ame_update_Z(&vw, &rg, EZ + nn * tt); }
			if (AME_HASS2(&m)) ame_update_s2(&m, &rg, EZ);
			if (m.dcor) ame_update_rho(&m, &rg, EZ);
			if (m.sym) { double r1 = 1.0 - 1.0 / sqrt((double)s); m.rho = r1 < 0.9999 ? r1 : 0.9999; }
			if (!ame_update_bab(&m, &rg)) { ok = 0; break; }
			if (m.sym) for (i = 0; i < n; i++) { double mv = 0.5 * (m.a[i] + m.b[i]); m.a[i] = mv; m.b[i] = mv; }
			if (m.R > 0) {
				if (m.sym) {
					/* E: average over the replicates of Z - (X beta + a + b), symmetrised */
					for (i = 0; i < (int)nn; i++) Eb[i] = 0.0;
					for (tt = 0; tt < T; tt++) { Ame vw = ame_view(&m, tt); for (i = 0; i < n; i++) for (j = 0; j < n; j++) { double e = vw.Z[(size_t)i * n + j] - m.a[i] - m.b[j]; for (k = 0; k < p; k++) e -= m.beta[k] * AX(&vw, k, i, j); Eb[(size_t)i * n + j] += e / T; } }
					for (i = 0; i < n; i++) for (j = i; j < n; j++) { double e = 0.5 * (Eb[(size_t)i * n + j] + Eb[(size_t)j * n + i]); Eb[(size_t)i * n + j] = e; Eb[(size_t)j * n + i] = e; }
					if (!ame_update_UVsym(&m, &rg, Eb, AME_S2(&m) / T)) { ok = 0; break; }
				} else {
					if (m.rep && !(s > 0.5 * burn)) { for (i = 0; i < q * q; i++) m.Suv[i] = (i / q == i % q) ? (double)n : 0.0; }
					else ame_update_Suv(&m, &rg);
					if (!ame_update_UV(&m, &rg)) { ok = 0; break; }
				}
			}
			if (m.sym) { if (m.rvar) { m.Sab[0] = m.Sab[3] = ((1.0 + 0.0) / 2.0); { double ss = 0; for (i = 0; i < n; i++) ss += m.a[i] * m.a[i]; m.Sab[0] = m.Sab[3] = ((1.0 + ss) / 2.0) / rgamma(&rg, (1.0 + n) / 2.0); } m.Sab[1] = m.Sab[2] = 0.999 * m.Sab[0]; } }
			else if (m.rvar || m.cvar) ame_update_Sab(&m, &rg);
			if (s % odens == 0 && s > burn) {
				double *dr = draws + ns * (p + 5);
				for (k = 0; k < p; k++) dr[k] = m.beta[k];
				dr[p] = m.Sab[0]; dr[p + 1] = m.Sab[1]; dr[p + 2] = m.Sab[3]; dr[p + 3] = m.rho; dr[p + 4] = m.s2;
				for (i = 0; i < n; i++) { APS[i] += m.a[i]; BPS[i] += m.b[i]; }
				for (i = 0; i < n; i++) for (j = 0; j < n; j++) { double uv = 0; int r; for (r = 0; r < R; r++) uv += m.U[(size_t)i * R + r] * m.V[(size_t)j * R + r]; UVPS[(size_t)i * n + j] += uv; }
				for (tt = 0; tt < T; tt++) {
					Ame vw = ame_view(&m, tt); double *E1 = EZ + nn * tt;
					ame_ez(&vw, E1);
					if (m.sym) for (i = 0; i < n; i++) for (j = i + 1; j < n; j++) { double e = 0.5 * (E1[(size_t)i * n + j] + E1[(size_t)j * n + i]); E1[(size_t)i * n + j] = e; E1[(size_t)j * n + i] = e; }
					if (fam == 2 && ncut > 0) {
						/* quantiles of the simulated latent matrix (type 7) at the cumulative frequencies */
						int t2 = 0; double *zs = malloc(sizeof(double) * nn), *qv = malloc(sizeof(double) * ncut), *ec = malloc(sizeof(double) * nn);
						if (zs && qv && ec) {
							double c = (sqrt(1.0 + m.rho) + sqrt(1.0 - m.rho)) / 2.0, d = (sqrt(1.0 + m.rho) - sqrt(1.0 - m.rho)) / 2.0;
							for (i = 0; i < (int)nn; i++) ec[i] = rnorm(&rg);
							for (i = 0; i < n; i++) for (j = 0; j < n; j++) if (i != j) zs[t2++] = E1[(size_t)i * n + j] + c * ec[(size_t)i * n + j] + d * ec[(size_t)j * n + i];
							qsort(zs, t2, sizeof(double), ame_cmpd);
							for (i = 0; i < ncut; i++) { double hh = (t2 - 1) * cuts[i], fl = floor(hh); int lo = (int)fl, hi = lo + 1 < t2 ? lo + 1 : lo; qv[i] = zs[lo] + (hh - fl) * (zs[hi] - zs[lo]); }
							for (i = 0; i < n; i++) for (j = 0; j < n; j++) { size_t ij = (size_t)i * n + j; double zz = E1[ij] + c * ec[ij] + d * ec[(size_t)j * n + i]; int w; double y = uY[ncut]; for (w = 0; w < ncut; w++) if (zz <= qv[w]) { y = uY[w]; break; } Ys[ij] = y; }
							for (i = 0; i < n; i++) Ys[(size_t)i * n + i] = AME_NA;
							for (i = 0; i < (int)nn; i++) if (AME_ISNA(vw.Y[i])) Ys[i] = AME_NA;
						}
						free(zs); free(qv); free(ec);
					}
					else ame_simY(&vw, &rg, E1, Ys, cuts, ncut, uY);
					if (m.sym) for (i = 0; i < n; i++) for (j = i + 1; j < n; j++) Ys[(size_t)j * n + i] = Ys[(size_t)i * n + j];
					for (i = 0; i < (int)nn; i++) if (!AME_ISNA(Ys[i])) YPS[nn * tt + i] += Ys[i];
				}
				ns++;
			}
		}
		if (ok) {
			long o = 0;
			for (idx = 0; idx < ns * (p + 5); idx++) SF_vstore(2, (ST_int)(++o), draws[idx]);
			for (i = 0; i < n; i++) SF_vstore(2, (ST_int)(++o), APS[i]);
			for (i = 0; i < n; i++) SF_vstore(2, (ST_int)(++o), BPS[i]);
			for (idx = 0; idx < (long)nn; idx++) SF_vstore(2, (ST_int)(++o), UVPS[idx]);
			for (idx = 0; idx < (long)(nn * T); idx++) SF_vstore(2, (ST_int)(++o), YPS[idx]);
			for (idx = 0; idx < (long)(nn * T); idx++) SF_vstore(2, (ST_int)(++o), m.Z[idx]);
			for (idx = 0; idx < (long)n * R; idx++) SF_vstore(2, (ST_int)(++o), m.U[idx]);
			for (idx = 0; idx < (long)n * R; idx++) SF_vstore(2, (ST_int)(++o), m.V[idx]);
			nrow_out = o;
		}
	}
	(void)nrow_out;
	free(m.iV0); free(m.m0); free(m.Suv0); free(m.Suv); free(m.beta); free(m.a); free(m.b); free(m.U); free(m.V); free(m.Z); free(m.Y); free(m.odmax); free(m.odobs); free(m.YL); free(m.X); free(m.uYv);
	free(EZ); free(Ys); free(APS); free(BPS); free(UVPS); free(YPS); free(draws); free(cuts); free(uY); free(Eb);
	return ok ? 0 : 909;
}
#endif
