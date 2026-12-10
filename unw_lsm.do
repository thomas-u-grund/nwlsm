/*
 * Copyright (C) 2026 Thomas U. Grund
 * This file is part of nwlsm, a Stata package for latent space models for networks. It follows the latent space
 * model of Hoff, Raftery and Handcock (2002) as implemented in the R package latentnet (Krivitsky and Handcock) and
 * is written independently.
 * nwlsm is free software: you can redistribute it and/or modify it under the terms of the GNU General
 * Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
 * that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
 * or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
 */
/*
	unw_lsm.do -- Mata glue of nwlsm (built into lib/lnwlsm.mlib). The sampler runs in the compiled plugin native/lsm_sim.c;
	Mata prepares the data and the start values (classical multidimensional scaling of the geodesic distances, a logit for the
	coefficients), writes the model into the plugin's frame, and summarises the posterior sample (coefficients, mean distances,
	Procrustes-aligned positions). There is no Mata fallback: without a plugin the command stops (r(601), r(3495)).
*/
capture mata: mata drop LsmPlatform()
capture mata: mata drop LsmPluginFilename()
capture mata: mata drop LsmPluginPath()
capture mata: mata drop LsmNativeAvailable()
capture mata: mata drop LSM_PROTOCOL_NEEDED()
capture mata: mata drop LsmNat()
capture mata: mata drop lsm_geodesic()
capture mata: mata drop lsm_mds()
capture mata: mata drop lsm_start()
capture mata: mata drop LsmGof()
capture mata: mata drop LsmTraceMat()
capture mata: mata drop LsmPPCheck()
capture mata: mata drop lsm_gofsum()
capture mata: mata drop lsm_vstart()
capture mata: mata drop lsm_checkvalues()
capture mata: mata drop lsm_priorvar()
capture mata: mata drop lsm_mcse()
capture mata: mata drop lsm_rhat()
capture mata: mata drop lsm_perms()
capture mata: mata drop lsm_assign()
capture mata: mata drop lsm_relabel()
capture mata: mata drop lsm_procR()
capture mata: mata drop lsm_procrustes()
capture mata: mata drop lsm_ymat()
capture mata: mata drop lsm_node_covs()
capture mata: mata drop lsm_terms()
capture mata: mata drop lsm_optfor()
capture mata: mata drop lsm_sym()
capture mata: mata drop lsm_hamming()
capture mata: mata drop lsm_cleanname()
capture mata: mata drop lsm_priorspec()
capture mata: mata drop lsm_numstr()
capture mata: mata drop lsm_match_str()
capture mata: mata drop lsm_bip_full()
capture mata: mata drop lsm_bip_mask()
capture mata: mata drop LsmFit()
capture mata: mata drop LsmCheck()
capture mata: mata drop LsmSample()
capture mata: mata drop LsmSaveDraws()
capture mata: mata drop lsm_ess()
capture mata: mata drop lsm_geweke()
capture mata: mata drop lsm_spec0()
capture mata: mata drop LsmGewekeZ()
capture mata: mata drop LsmDiag()
capture mata: mata drop lsm_vartable()
capture mata: mata drop LsmCheckMKL()
capture mata: mata drop LsmCheckInfl()
capture mata: mata drop lsm_ztrans()
capture mata: mata drop LsmPlotPrep()
capture mata: mata drop LsmPlotStore()
capture mata: mata drop LsmPlotDraws()
capture mata: mata drop LsmPlotDrawStore()
capture mata: mata drop LsmBic()
capture mata: mata drop LsmWaic()
capture mata: mata drop LsmAme()
capture mata: mata drop LsmHier()
capture mata: mata drop lsm_sumtab()
capture mata: mata drop LsmAmeSummary()
capture mata: mata drop lsm_ame_asym()
capture mata: mata drop lsm_ame_symeig()
capture mata: mata drop lsm_rankavg()
capture mata: mata drop lsm_zscores()
capture mata: mata drop cov2()
capture mata: mata drop lsm_quantile()
capture mata: mata drop LsmMle()
capture mata: mata drop lsm_mle_eval()
capture mata: mata drop lsm_hasloops()
capture mata: mata drop lsm_impute()
capture mata: mata drop LsmBicFit()
capture mata: mata drop LsmBicG()
capture mata: mata drop LsmCvSetup()
capture mata: mata drop LsmCvHide()
capture mata: mata drop LsmCvStore()
capture mata: mata drop LsmCvMetrics()
capture mata: mata drop lsm_auc()
capture mata: mata drop lsm_condmle_fam()
capture mata: mata drop lsm_condmle()
capture mata: mata drop lsm_kmeans()
capture mata: mata drop lsm_em_vii()

mata:
mata set matastrict off

string scalar LsmPlatform()
{
	string scalar os

	os = st_global("c(os)")
	if (os == "Windows") return("windows")
	if (os == "MacOSX") return("macos")
	if (substr(st_global("c(machine_type)"), 1, 3) == "Mac") return("macos")
	return("unix")
}

string scalar LsmPluginFilename() return("lsm_sim_" + LsmPlatform() + ".plugin")

// (1) findfile() on the file name alone (after a net install), (2) lib/plugins/<os>/ next to nwlsm.ado (a checkout)
string scalar LsmPluginPath()
{
	string scalar fname, found, full, dir, fn

	fname = LsmPluginFilename()
	found = findfile(fname)
	if (found != "") return(found)
	full = findfile("nwlsm.ado")
	if (full == "") return("")
	pathsplit(full, dir, fn)
	return(pathjoin(pathjoin(dir, "lib"), pathjoin("plugins", pathjoin(LsmPlatform(), fname))))
}

real scalar LsmNativeAvailable()
{
	string scalar p

	p = LsmPluginPath()
	if (p == "") return(0)
	return(fileexists(p))
}

real scalar LSM_PROTOCOL_NEEDED() return(9)

class LsmNat {
	real scalar isopen, L
	string scalar origframe
	void open()
	void close()
	void setup()
	real colvector call()
	void append()
}

void LsmNat::open()
{
	external __nwlsm_loops
	string scalar p, fname, q
	real scalar rc, rcl, ver, cap

	isopen = 0
	fname = LsmPluginFilename()
	p = LsmPluginPath()
	if (p == "" | !fileexists(p)) {
		errprintf("{p 0 0 2}nwlsm: the compiled plugin {bf:%s} was not found. nwlsm fits every model with this plugin and has no Mata fallback; reinstall the package with {bf:net install nwlsm, replace}. To build the plugin on this computer run {bf:nwinstall, buildplugin(nwlsm)} (it needs a C compiler: gcc and make on Linux). Restart Stata afterwards. See https://nwcommands.org/nwlsm/install/#if-the-plugin-does-not-work-on-your-computer{p_end}\n", fname)
		exit(601)
	}
	origframe = st_framecurrent()
	stata("capture frame drop __nwlsm_native")
	stata("frame create __nwlsm_native")
	st_framecurrent("__nwlsm_native")
	isopen = 1
	st_addobs(4)
	(void) st_addvar("double", "v1")
	(void) st_addvar("double", "v2")
	q = char(34)
	stata("capture program drop lsmnative")
	rcl = _stata("program lsmnative, plugin using(" + q + p + q + ")", 1)
	if (rcl == 110) rcl = 0	// already defined: the plugin stays loaded in this session
	rc = rcl
	if (rcl == 0) rc = _stata("plugin call lsmnative v1 v2, " + q + "99 0" + q, 1)
	ver = .
	if (rc == 0) ver = st_data(1, 2)
	if (rc != 0 | ver != LSM_PROTOCOL_NEEDED()) {
		close()
		if (rcl != 0) {
			(void) _stata("program lsmnative, plugin using(" + q + p + q + ")")
			errprintf("{p 0 0 2}nwlsm: the compiled plugin {bf:%s} could not be loaded by Stata (r(%g); Stata's message is shown above). It was probably built for a different system or needs a newer system library. To build the plugin on this computer run {bf:nwinstall, buildplugin(nwlsm)} (it needs a C compiler: gcc and make on Linux). Restart Stata afterwards. See https://nwcommands.org/nwlsm/install/#if-the-plugin-does-not-work-on-your-computer{p_end}\n", fname, rcl)
		}
		else errprintf("{p 0 0 2}nwlsm: the installed plugin {bf:%s} does not match this version of nwlsm. Reinstall the package with {bf:net install nwlsm, replace}. To build the plugin on this computer run {bf:nwinstall, buildplugin(nwlsm)} (it needs a C compiler: gcc and make on Linux). Restart Stata afterwards. See https://nwcommands.org/nwlsm/install/#if-the-plugin-does-not-work-on-your-computer{p_end}\n", fname)
		exit(3495)
	}
	if (rows(__nwlsm_loops) == 1 & cols(__nwlsm_loops) == 1) {
		if (__nwlsm_loops == 1) {
			cap = .
			rc = _stata("plugin call lsmnative v1 v2, " + q + "98 0" + q, 1)
			if (rc == 0) cap = st_data(1, 2)
			if (rc != 0 | cap != 1) {
				close()
				errprintf("{p 0 0 2}nwlsm: the installed plugin {bf:%s} does not know self-loop dyads (loops, loopcov(), loopfactor(), loopdyads). Install the current version of the package with {bf:net install nwlsm, replace}.{p_end}\n", fname)
				exit(3495)
			}
		}
	}
}

void LsmNat::close()
{
	if (isopen) {
		st_framecurrent(origframe)
		stata("capture frame drop __nwlsm_native")
		isopen = 0
	}
}

// writes more numbers behind the model block (read by the goodness-of-fit call)
void LsmNat::append(real colvector v)
{
	if (L + rows(v) > st_nobs()) st_addobs(L + rows(v) - st_nobs())
	st_store((L + 1::L + rows(v)), 1, v)
}

// y: n x n (0/1, missing = .), X: (nc*n) x n, the covariate matrices stacked, d: dimension, prior: (scale, df, s2 start),
// pvar, pm (the prior means of the coefficients, default 0), b0: 1 x K, Z0: n x d, flags: (sender, receiver, sociality, bilinear), eprior: 3 x 3 (scale, df, start variance of the effects),
// E0: n x 3 start values of the effects
void LsmNat::setup(real matrix y, real scalar directed, real matrix X, real scalar d, real rowvector prior,
		real rowvector pvar, real rowvector b0, real matrix Z0, real rowvector flags, real matrix eprior, real matrix E0, real rowvector cl, | real rowvector fm, real matrix tr, real matrix io, real rowvector isv, real rowvector pm)
{
	external __nwlsm_loops
	real scalar n, nc, k, ion, p, loops
	real colvector blob, yb

	n = rows(y)
	nc = rows(X) / n
	if (args() < 13) fm = (0, 0, 0, 0)
	if (args() < 17) pm = J(1, nc + 1, 0)
	if (args() < 14) tr = J(0, 0, .)
	if (args() < 16) {
		io = J(0, 0, .)
		isv = J(1, 6, 0)
	}
	ion = (rows(io) > 0)
	p = ion ? cols(io) - 2 : 0
	// y block: binary: 0 / 1 / -1 (missing); valued families: the values (0 for missing), the observed indicators, the trials (binomial)
	if (fm[1] == 0) yb = vec(editmissing(y, -1)')
	else {
		yb = vec(editmissing(y, 0)') \ vec((y :< .)')
		if (fm[1] == 2) yb = yb \ vec(tr')
	}
	loops = 0
	if (rows(__nwlsm_loops) == 1 & cols(__nwlsm_loops) == 1 & !ion) loops = (__nwlsm_loops == 1)
	blob = (LSM_PROTOCOL_NEEDED() \ n \ directed \ nc \ d \ (flags[1] + 2 * flags[2] + 4 * flags[3] + 8 * loops) \ flags[4] \ cl[1] \ cl[2] \ cl[3] \ cl[4] \ cl[5] \ fm[1] \ fm[2] \ fm[3] \ fm[4] \ ion \ (ion ? isv[1] : 0) \ (ion ? isv[2] : 0) \ p) \ prior' \ pvar' \ pm' \ b0' \ vec(Z0') \ vec(eprior') \ vec(E0) \ yb
	if (nc > 0) {
		for (k = 1; k <= nc; k++) blob = blob \ vec(editmissing(X[((k - 1) * n + 1)..(k * n), .], 0)')
	}
	// influence model: prior variance of the coefficients, inverse gamma (a, b) of the error variance, start of the error variance, start of the coefficients (p + 1),
	// outcome, lagged outcome, the p regressors (by column)
	if (ion) blob = blob \ isv[3]' \ isv[4]' \ isv[5]' \ isv[6]' \ isv[7..(7 + p)]' \ io[., 1] \ io[., 2] \ vec(io[., 3..(2 + p)])
	L = rows(blob)
	if (L > st_nobs()) st_addobs(L - st_nobs())
	st_store((1::L), 1, blob)
}

real colvector LsmNat::call(string scalar arg, real scalar nrows)
{
	real scalar need

	need = max((L, nrows, 4))
	if (need > st_nobs()) st_addobs(need - st_nobs())
	stata("plugin call lsmnative v1 v2, " + char(34) + arg + char(34))
	return(st_data((1::nrows), 2))
}

// shortest-path distances (hops) of the symmetrised network; unreachable pairs get the largest finite distance + 1
real matrix lsm_geodesic(real matrix y)
{
	real scalar n, k, mx
	real matrix A, D, T

	n = rows(y)
	A = (editmissing(y, 0) :!= 0)
	A = A :| A'
	D = J(n, n, .)
	D = D :+ 0
	D = (A :* 1) :+ (!A :* 1e9)
	_diag(D, 0)
	for (k = 1; k <= n; k++) {
		T = D[., k] * J(1, n, 1) + J(n, 1, 1) * D[k, .]
		D = D :* (D :<= T) :+ T :* (D :> T)
	}
	mx = max(select(vec(D), vec(D) :< 1e8))
	D = D :* (D :< 1e8) :+ (D :>= 1e8) :* (mx + 1)
	_diag(D, 0)
	return(D)
}

// classical multidimensional scaling: n x d coordinates
real matrix lsm_mds(real matrix D, real scalar d)
{
	real scalar n, k
	real matrix B, J, V
	real rowvector lam

	n = rows(D)
	J = I(n) :- 1 / n
	B = -0.5 * J * (D :* D) * J
	B = (B + B') / 2
	symeigensystem(B, V, lam)
	for (k = 1; k <= d; k++) lam[k] = max((lam[k], 1e-6))
	return(V[., 1..d] :* sqrt(lam[1..d]))
}

// start values: positions (n x d) and coefficients (1 x K) of a logit with the MDS distance as offset
void lsm_start(real matrix y, real scalar dir, real matrix X, real scalar d, real scalar random, real scalar seed,
	real matrix Z0, real rowvector b0, real scalar bil)
{
	real scalar n, nc, k, it, m, i, j
	real matrix Dm, M, XX, S
	real colvector off, yy, bb, p, w, g, keep, r, sd
	real scalar c

	n = rows(y)
	nc = rows(X) / n
	if (random) {
		S = rseed()
		rseed(seed)
		Z0 = rnormal(n, d, 0, 1)
		rseed(S)
		Z0 = Z0 :- mean(Z0)
	}
	else {
		Dm = lsm_geodesic(y)
		Z0 = lsm_mds(Dm, d)
		if (min(diagonal(variance(Z0))) < 1e-8) {
			S = rseed(); rseed(seed); Z0 = Z0 + rnormal(n, d, 0, 0.1); rseed(S)
		}
	}
	// dyads
	keep = (y :< .)
	_diag(keep, 0)
	if (!dir) keep = uppertriangle(keep, 0)
	m = sum(keep)
	r = selectindex(vec(keep))
	yy = vec(y)[r]
	XX = J(m, 1, 1)
	for (k = 1; k <= nc; k++) XX = XX, vec(X[((k - 1) * n + 1)..(k * n), .])[r]
	Dm = J(n, n, 0)
	for (k = 1; k <= d; k++) Dm = Dm + (Z0[., k] * J(1, n, 1) - J(n, 1, 1) * Z0[., k]') :^ 2
	if (bil == 1) {
		Dm = Z0 * Z0'
		off = vec(Dm)[r]
	}
	else if (bil == 2) {
		// squared distances: rescale the classical scaling positions so that the squared distances are about the size of the distances they came from
		c = sqrt(sum(sqrt(Dm)) / max((sum(Dm), 1e-12)))
		Z0 = Z0 * c
		off = -vec(Dm * c^2)[r]
	}
	else off = -vec(sqrt(Dm))[r]
	bb = J(nc + 1, 1, 0)
	for (it = 1; it <= 30; it++) {
		p = 1 :/ (1 :+ exp(-(XX * bb + off)))
		w = p :* (1 :- p) :+ 1e-9
		g = cross(XX, yy - p) - bb * 1e-3
		M = cross(XX, w, XX) + I(nc + 1) * 1e-3
		bb = bb + cholsolve(M, g)
		bb = rowmax((rowmin((bb, J(nc + 1, 1, 8))), J(nc + 1, 1, -8)))
		if (max(abs(cholsolve(M, g))) < 1e-8) break
	}
	b0 = bb'
}

// start values for a valued network (family 1 Poisson, 2 binomial, 3 normal): positions by classical scaling of a dissimilarity made from the
// symmetrised values (high values = close), coefficients by a few iterations of the GLM of the family with the distance as offset; the start
// of the dispersion (normal family) is the residual variance.
void lsm_vstart(real matrix y, real scalar dir, real matrix X, real scalar d, real scalar random, real scalar seed,
	real matrix Z0, real rowvector b0, real scalar bil, real scalar fam, real matrix tr, real scalar disp0)
{
	real scalar n, nc, k, it, m, mx, mn, p0
	real matrix Dm, M, XX, S, ym
	real colvector off, yy, bb, p, w, g, keep, r, c, tt, eta, mu, res

	n = rows(y)
	nc = rows(X) / n
	if (random) {
		S = rseed()
		rseed(seed)
		Z0 = rnormal(n, d, 0, 1)
		rseed(S)
		Z0 = Z0 :- mean(Z0)
	}
	else {
		ym = editmissing(y, 0)
		if (fam == 2) ym = ym :/ (tr :+ (tr :== 0))
		ym = (ym + ym') / 2
		mx = max(ym)
		mn = min(ym)
		Dm = 1 :+ 2 * (mx :- ym) / (mx - mn + 1e-9)
		_diag(Dm, 0)
		Z0 = lsm_mds(Dm, d)
		if (min(diagonal(variance(Z0))) < 1e-8) {
			S = rseed(); rseed(seed); Z0 = Z0 + rnormal(n, d, 0, 0.1); rseed(S)
		}
	}
	keep = (y :< .)
	_diag(keep, 0)
	if (!dir) keep = uppertriangle(keep, 0)
	m = sum(keep)
	r = selectindex(vec(keep))
	yy = vec(y)[r]
	tt = fam == 2 ? vec(tr)[r] : J(m, 1, 1)
	XX = J(m, 1, 1)
	for (k = 1; k <= nc; k++) XX = XX, vec(X[((k - 1) * n + 1)..(k * n), .])[r]
	Dm = J(n, n, 0)
	for (k = 1; k <= d; k++) Dm = Dm + (Z0[., k] * J(1, n, 1) - J(n, 1, 1) * Z0[., k]') :^ 2
	if (bil == 1) {
		Dm = Z0 * Z0'
		off = vec(Dm)[r]
	}
	else if (bil == 2) {
		// squared distances: rescale the classical scaling positions so that the squared distances are about the size of the distances they came from
		c = sqrt(sum(sqrt(Dm)) / max((sum(Dm), 1e-12)))
		Z0 = Z0 * c
		off = -vec(Dm * c^2)[r]
	}
	else off = -vec(sqrt(Dm))[r]
	bb = J(nc + 1, 1, 0)
	if (fam == 1) bb[1] = ln(max((mean(yy), 0.05)))
	if (fam == 2) {
		p0 = min((max((mean(yy :/ tt), 0.02)), 0.98))
		bb[1] = ln(p0 / (1 - p0))
	}
	for (it = 1; it <= 40; it++) {
		eta = XX * bb + off
		if (fam == 1) {
			eta = rowmax((rowmin((eta, J(m, 1, 12))), J(m, 1, -12)))
			mu = exp(eta)
			w = mu :+ 1e-9
			g = cross(XX, yy - mu) - bb * 1e-3
		}
		else if (fam == 2) {
			p = 1 :/ (1 :+ exp(-eta))
			w = tt :* p :* (1 :- p) :+ 1e-9
			g = cross(XX, yy - tt :* p) - bb * 1e-3
		}
		else {
			w = J(m, 1, 1)
			g = cross(XX, yy - eta) - bb * 1e-3
		}
		M = cross(XX, w, XX) + I(nc + 1) * 1e-3
		bb = bb + cholsolve(M, g)
		bb = rowmax((rowmin((bb, J(nc + 1, 1, 8))), J(nc + 1, 1, -8)))
		if (max(abs(cholsolve(M, g))) < 1e-8) break
	}
	b0 = bb'
	disp0 = 1
	if (fam == 3) {
		res = yy - XX * bb - off
		disp0 = max((variance(res), 1e-3))
	}
}

// checks the values (and trials) of a valued family on the observed dyads; returns 0 if fine, else a code: 1 negative or non-integer value, 2 value above the trials, 3 non-finite value
real scalar lsm_checkvalues(real matrix y, real scalar dir, real scalar fam, real matrix tr)
{
	real scalar n, i, j

	n = rows(y)
	for (i = 1; i <= n; i++) for (j = 1; j <= n; j++) {
		if (i == j | (!dir & j < i) | y[i, j] >= .) continue
		if (fam == 3) continue
		if (y[i, j] < 0 | y[i, j] != floor(y[i, j])) return(1)
		if (fam == 2) {
			if (tr[i, j] >= . | tr[i, j] < 1 | tr[i, j] != floor(tr[i, j])) return(4)
			if (y[i, j] > tr[i, j]) return(2)
		}
	}
	return(0)
}

// prior variances: 9 for the intercept; 9 / (mean square of the covariate over the dyads) for a covariate (latentnet's adjust.beta.var)
real rowvector lsm_priorvar(real matrix X, real scalar n, real scalar dir, real scalar basevar)
{
	real scalar nc, k
	real matrix Xk, keep
	real rowvector pv

	nc = rows(X) / n
	pv = J(1, nc + 1, basevar)
	keep = J(n, n, 1)
	_diag(keep, 0)
	if (!dir) keep = uppertriangle(keep, 0)
	for (k = 1; k <= nc; k++) {
		Xk = X[((k - 1) * n + 1)..(k * n), .]
		pv[k + 1] = basevar / (sum(keep :* Xk :^ 2) / sum(keep))
	}
	return(pv)
}

// Monte Carlo standard error of the mean of each column (batch means, batches of about sqrt(S) draws). With C > 1 chains (stored one
// after the other) the standard error of the pooled mean combines the standard errors of the chains.
real rowvector lsm_mcse(real matrix x, | real scalar C)
{
	real scalar S, b, nb, k, c, Sc
	real matrix bm
	real rowvector v

	if (args() < 2) C = 1
	S = rows(x)
	if (C > 1) {
		Sc = S / C
		v = J(1, cols(x), 0)
		for (c = 1; c <= C; c++) v = v + lsm_mcse(x[((c - 1) * Sc + 1)..(c * Sc), .], 1) :^ 2
		return(sqrt(v) / C)
	}
	b = max((1, floor(sqrt(S))))
	nb = floor(S / b)
	if (nb < 2) return(sqrt(diagonal(variance(x))' / S))
	bm = J(nb, cols(x), .)
	for (k = 1; k <= nb; k++) bm[k, .] = mean(x[((k - 1) * b + 1)..(k * b), .])
	return(sqrt(diagonal(variance(bm))' / nb))
}

// Gelman-Rubin potential scale reduction factor of each column; the C chains are stored one after the other
real rowvector lsm_rhat(real matrix x, real scalar C)
{
	real scalar Sc, c, k
	real matrix cm, cv
	real rowvector W, Bn, V

	Sc = rows(x) / C
	cm = J(C, cols(x), .)
	cv = J(C, cols(x), .)
	for (c = 1; c <= C; c++) {
		cm[c, .] = mean(x[((c - 1) * Sc + 1)..(c * Sc), .])
		cv[c, .] = diagonal(variance(x[((c - 1) * Sc + 1)..(c * Sc), .]))'
	}
	W = mean(cv)
	Bn = diagonal(variance(cm))'
	V = (Sc - 1) / Sc :* W + Bn
	return(sqrt(V :/ (W :+ (W :== 0) * 1e-300)))
}

// Procrustes (rotation and reflection, no scaling) of Z onto Ref, both centred: the orthogonal matrix R that makes Z * R closest to Ref
real matrix lsm_procR(real matrix Z, real matrix Ref)
{
	real matrix M, U, Vt
	real rowvector s

	M = cross(Z, Ref)
	svd(M, U, s, Vt)
	return(U * Vt)
}

real matrix lsm_procrustes(real matrix Z, real matrix Ref)
{
	return(Z * lsm_procR(Z, Ref))
}

// all permutations of 1..G, one per row
real matrix lsm_perms(real scalar G)
{
	real matrix P, Q
	real scalar k

	if (G == 1) return(1)
	Q = lsm_perms(G - 1)
	P = J(0, G, .)
	for (k = 1; k <= G; k++) {
		P = P \ ((k > 1 ? Q[., 1..(k - 1)] : J(rows(Q), 0, .)), J(rows(Q), 1, G), (k <= G - 1 ? Q[., k..(G - 1)] : J(rows(Q), 0, .)))
	}
	return(P)
}

// Linear assignment (Hungarian algorithm, O(G^3)): the permutation p (a row vector) that maximises sum_a W[a, p[a]] for a square matrix W.
real rowvector lsm_assign(real matrix W)
{
	real scalar n, i, j, i0, j0, j1, jj, delta, cur
	real colvector u, v, p, way, minv, used, C0
	real matrix C
	real rowvector res

	n = rows(W)
	C = max(W) :- W
	u = J(n + 1, 1, 0); v = J(n + 1, 1, 0); p = J(n + 1, 1, 0); way = J(n + 1, 1, 0)
	for (i = 1; i <= n; i++) {
		p[1] = i
		j0 = 0
		minv = J(n + 1, 1, .)
		used = J(n + 1, 1, 0)
		do {
			used[j0 + 1] = 1
			i0 = p[j0 + 1]
			delta = .
			j1 = 0
			for (j = 1; j <= n; j++) {
				if (used[j + 1]) continue
				cur = C[i0, j] - u[i0 + 1] - v[j + 1]
				if (cur < minv[j + 1]) {
					minv[j + 1] = cur
					way[j + 1] = j0
				}
				if (minv[j + 1] < delta) {
					delta = minv[j + 1]
					j1 = j
				}
			}
			for (j = 0; j <= n; j++) {
				if (used[j + 1]) {
					u[p[j + 1] + 1] = u[p[j + 1] + 1] + delta
					v[j + 1] = v[j + 1] - delta
				}
				else minv[j + 1] = minv[j + 1] - delta
			}
			j0 = j1
		} while (p[j0 + 1] != 0)
		do {
			j1 = way[j0 + 1]
			p[j0 + 1] = p[j1 + 1]
			j0 = j1
		} while (j0 != 0)
	}
	res = J(1, n, .)
	for (j = 1; j <= n; j++) res[p[j + 1]] = j
	return(res)
}

// Label correction of the cluster memberships (rows: draws, columns: actors, labels 1..G). The labels of each draw are permuted to agree as
// well as possible with a reference membership matrix, first the one-hot memberships of draw `start`, then (3 rounds) the posterior
// membership probabilities found so far. PI[it, g] = the corrected label of the label g in draw it; Q = n x G posterior membership probabilities.
void lsm_relabel(real matrix Kd, real scalar G, real scalar start, real matrix PI, real matrix Q)
{
	real scalar n, S, rep, it, a, best
	real matrix perms, Qref, M, Qn
	real colvector vM, sc
	real rowvector kr

	n = cols(Kd)
	S = rows(Kd)
	// up to 6 clusters all G! permutations are scored (the results of earlier versions); for more the best permutation is found by the assignment algorithm
	if (G <= 6) perms = lsm_perms(G)
	Qref = ((Kd[start, .]' * J(1, G, 1)) :== (J(n, 1, 1) * (1..G))) :* 1
	PI = J(S, G, .)
	Q = Qref
	for (rep = 1; rep <= 3; rep++) {
		Qn = J(n, G, 0)
		for (it = 1; it <= S; it++) {
			M = ((Kd[it, .]' * J(1, G, 1)) :== (J(n, 1, 1) * (1..G)))' * Qref
			if (G > 6) PI[it, .] = lsm_assign(M)
			else {
				vM = vec(M)
				sc = J(rows(perms), 1, 0)
				for (a = 1; a <= G; a++) sc = sc + vM[(perms[., a] :- 1) * G :+ a]
				best = selectindex(sc :== max(sc))[1]
				PI[it, .] = perms[best, .]
			}
			kr = PI[it, Kd[it, .]]
			Qn = Qn + ((kr' * J(1, G, 1)) :== (J(n, 1, 1) * (1..G)))
		}
		Qref = Qn / S
		Q = Qref
	}
}



// n x n tie matrix of a network object's matrix: 0/1, missing stays missing, self-loops are ignored later
real matrix lsm_ymat(real matrix a)
{
	real matrix y

	y = (editmissing(a, 0) :!= 0) :/ (a :< .)
	return(y)
}

// one numeric variable per actor -> |x_i - x_j| matrix
real matrix lsm_node_covs(string scalar var, real scalar n)
{
	real colvector v

	v = st_data(., var)
	return(abs(v * J(1, n, 1) - J(n, 1, 1) * v'))
}

// ergm covariate terms ------------------------------------------------------------------------------------------------------------
// the part of an option list "var: a b | var2: x" that belongs to var (tokens), empty if none
string rowvector lsm_optfor(string scalar spec, string scalar var)
{
	string rowvector parts, res
	string scalar p, nm
	real scalar k, c

	res = J(1, 0, "")
	if (strtrim(spec) == "") return(res)
	parts = tokens(spec, "|")
	for (k = 1; k <= cols(parts); k++) {
		p = strtrim(parts[k])
		if (p == "|" | p == "") continue
		c = strpos(p, ":")
		if (c == 0) continue
		nm = strtrim(substr(p, 1, c - 1))
		if (nm == var) return(tokens(substr(p, c + 1, .)))
	}
	return(res)
}

// priormean() / priorvar(): "name value name value ..." with the names of the coefficients (a trailing * matches every name that starts so); a row vector with the
// value of each coefficient, missing for the coefficients not listed. kind is the option name, for the message.
real rowvector lsm_priorspec(string scalar spec, string scalar names, string scalar kind)
{
	string rowvector tk, nm
	real rowvector res
	real scalar k, j, v, hit, L

	nm = tokens(names)
	res = J(1, cols(nm), .)
	tk = tokens(spec)
	if (cols(tk) == 0) return(res)
	if (mod(cols(tk), 2) | cols(tk) == 0) {
		errprintf("%s(): give pairs of a coefficient name and a number, for example %s(_cons 1)\n", kind, kind)
		exit(198)
	}
	for (k = 1; k <= cols(tk); k = k + 2) {
		v = strtoreal(tk[k + 1])
		if (v >= .) {
			errprintf("%s(): %s is not a number\n", kind, tk[k + 1])
			exit(198)
		}
		if (kind == "priorvar" & v <= 0) {
			errprintf("priorvar(): the variances must be positive\n")
			exit(198)
		}
		hit = 0
		L = strlen(tk[k])
		for (j = 1; j <= cols(nm); j++) {
			if (tk[k] == nm[j] | (substr(tk[k], L, 1) == "*" & substr(nm[j], 1, L - 1) == substr(tk[k], 1, L - 1))) {
				res[j] = v
				hit = 1
			}
		}
		if (!hit) {
			errprintf("%s(): the model has no coefficient %s (coefficients: %s)\n", kind, tk[k], names)
			exit(198)
		}
	}
	return(res)
}

// a label as a part of a coefficient name: every character other than letters, digits and underscore becomes an underscore
string scalar lsm_cleanname(string scalar s)
{
	real scalar k
	string scalar r, ch

	r = ""
	for (k = 1; k <= strlen(s); k++) {
		ch = substr(s, k, 1)
		r = r + (regexm(ch, "^[A-Za-z0-9_]$") ? ch : "_")
	}
	return(r)
}

// a number as R's as.character() writes it (leading zero, 15 significant digits)
string colvector lsm_numstr(real colvector x)
{
	string colvector s
	real scalar k

	s = strtrim(strofreal(x, "%21.15g"))
	for (k = 1; k <= rows(s); k++) {
		if (substr(s[k], 1, 1) == ".") s[k] = "0" + s[k]
		else if (substr(s[k], 1, 2) == "-.") s[k] = "-0" + substr(s[k], 2, .)
	}
	return(s)
}

// upper triangle copied to the lower, zero diagonal (what latentnet does with an ergm term of an undirected network)
real matrix lsm_sym(real matrix B)
{
	real matrix U

	U = B :* (J(rows(B), cols(B), 1) - lowertriangle(J(rows(B), cols(B), 1)))
	return(U + U')
}

// ergm's hamming term: the change score of a tie is +1 where the reference has no tie and -1 where it has one
real matrix lsm_hamming(real matrix R, real scalar dir)
{
	real matrix B

	B = 1 :- 2 :* (editmissing(R, 0) :!= 0)
	_diag(B, 0)
	return(dir ? B : lsm_sym(B))
}

// Appends the covariate matrices of one ergm term for the node variable `var` to __nwlsm_X and returns the coefficient names in the local __newnames.
// kind: nodefactor, nodeifactor, nodeofactor, nodematchdiff, nodematchlev, nodemix, absdiffcat, absdiffpow, diff, smalldiff, attrcov
// levs, keep: the options of this variable (values of the levels, positions in the sorted levels); par: pow, direction (0 t-h, 1 h-t) or cutoff; aux: matrix name (attrcov); sign: diff sign.action
void lsm_terms(string scalar kind, string scalar var, real scalar dir, string scalar levs, string scalar keep, real scalar par, string scalar aux, string scalar sign)
{
	external __nwlsm_X
	real scalar n, L, l, l2, k, isstr, lo, ndl
	real colvector x, idx, v, v2, ul, dv, sel, uvals
	string colvector sx, lab
	string rowvector lt, kt, nms
	string scalar nm, pfx
	real matrix B, M, Dm

	n = st_nobs()
	isstr = st_isstrvar(var)
	nms = J(1, 0, "")
	lt = lsm_optfor(levs, var)
	kt = lsm_optfor(keep, var)
	if (isstr) {
		sx = st_sdata(., var)
		ul = J(0, 1, .)
		lab = uniqrows(sx)
		idx = J(n, 1, .)
		for (k = 1; k <= n; k++) idx[k] = selectindex(lab :== sx[k])[1]
	}
	else {
		x = st_data(., var)
		ul = uniqrows(x)
		lab = lsm_numstr(ul)
		idx = J(n, 1, .)
		for (k = 1; k <= n; k++) idx[k] = selectindex(ul :== x[k])[1]
	}
	if (kind == "absdiffcat") {
		// the distinct positive absolute differences are the levels
		Dm = abs(x * J(1, n, 1) - J(n, 1, 1) * x')
		dv = uniqrows(vec(Dm))
		dv = select(dv, dv :> 0)
		ul = dv
		lab = lsm_numstr(dv)
	}
	L = rows(lab)
	// the selected levels
	if (cols(kt) > 0) {
		sel = strtoreal(kt)'
		if (any(sel :>= .) | any(sel :< 1) | any(sel :> L) | any(sel :!= floor(sel))) {
			errprintf("keep(): the positions for {bf:%s} must be integers between 1 and %g (the number of levels)\n", var, L)
			exit(198)
		}
	}
	else if (cols(lt) > 0) {
		sel = J(cols(lt), 1, .)
		for (k = 1; k <= cols(lt); k++) {
			if (isstr & kind != "absdiffcat") lo = selectindex(lab :== lt[k])
			else lo = selectindex(abs(ul :- strtoreal(lt[k])) :< 1e-12)
			if (length(lo) == 0) {
				errprintf("levels(): {bf:%s} has no level %s\n", var, lt[k])
				exit(198)
			}
			sel[k] = lo[1]
		}
	}
	else if (anyof(("nodefactor", "nodeifactor", "nodeofactor"), kind)) sel = (L > 1 ? (2::L) : J(0, 1, .))
	else sel = (1::L)
	pfx = kind
	if (kind == "nodematchdiff") pfx = "nodematch"
	if (kind == "absdiffcat") pfx = "absdiff"
	if (anyof(("nodefactor", "nodeifactor", "nodeofactor"), kind)) {
		for (k = 1; k <= rows(sel); k++) {
			v = (idx :== sel[k])
			if (kind == "nodefactor") B = v * J(1, n, 1) + J(n, 1, 1) * v'
			else if (kind == "nodeofactor") B = v * J(1, n, 1)
			else B = J(n, 1, 1) * v'
			if (st_numscalar("__lsm_ld") != 1) _diag(B, 0)
			__nwlsm_X = __nwlsm_X \ (dir ? B : lsm_sym(B))
			nms = nms, (pfx + "_" + var + "_" + lsm_cleanname(lab[sel[k]]))
		}
	}
	else if (kind == "nodematchdiff") {
		for (k = 1; k <= rows(sel); k++) {
			v = (idx :== sel[k])
			B = v * v'
			_diag(B, 0)
			__nwlsm_X = __nwlsm_X \ (dir ? B : lsm_sym(B))
			nms = nms, (pfx + "_" + var + "_" + lsm_cleanname(lab[sel[k]]))
		}
	}
	else if (kind == "nodematchlev") {
		B = J(n, n, 0)
		for (k = 1; k <= rows(sel); k++) {
			v = (idx :== sel[k])
			B = B + v * v'
		}
		_diag(B, 0)
		__nwlsm_X = __nwlsm_X \ (dir ? B : lsm_sym(B))
		nms = nms, ("nodematch_" + var)
	}
	else if (kind == "nodemix" | kind == "mm") {
		// ergm: cells (tail level, head level) over the selected levels, the first cell dropped; directed: head level outer, tail level inner;
		// undirected: unordered pairs, the larger level outer. A given set of levels is used for both.
		ndl = rows(sel)
		lo = 0
		for (l2 = 1; l2 <= ndl; l2++) {
			for (l = 1; l <= (dir ? ndl : l2); l++) {
				lo++
				if (lo == 1) continue
				v = (idx :== sel[l]); v2 = (idx :== sel[l2])
				B = v * v2'
				if (!dir & l != l2) B = B + v2 * v'
				_diag(B, 0)
				__nwlsm_X = __nwlsm_X \ (dir ? B : lsm_sym(B))
				nms = nms, (kind == "mm" ? "mm_" + var + "_" + lsm_cleanname(lab[sel[l]]) + "_" + var + "_" + lsm_cleanname(lab[sel[l2]]) + "_" : "mix_" + var + "_" + lsm_cleanname(lab[sel[l]]) + "_" + lsm_cleanname(lab[sel[l2]]))
			}
		}
	}
	else if (kind == "absdiffcat") {
		for (k = 1; k <= rows(sel); k++) {
			B = (abs(Dm :- ul[sel[k]]) :< 1e-12)
			_diag(B, 0)
			__nwlsm_X = __nwlsm_X \ (dir ? B : lsm_sym(B))
			nms = nms, (pfx + "_" + var + "_" + lsm_cleanname(lab[sel[k]]))
		}
	}
	else if (kind == "absdiffpow") {
		B = abs(x * J(1, n, 1) - J(n, 1, 1) * x') :^ par
		_diag(B, 0)
		__nwlsm_X = __nwlsm_X \ (dir ? B : lsm_sym(B))
		nms = nms, ("absdiff" + lsm_cleanname(lsm_numstr(par)) + "_" + var)
	}
	else if (kind == "diff") {
		B = x * J(1, n, 1) - J(n, 1, 1) * x'
		if (par == 1) B = -B
		if (sign == "abs") B = abs(B)
		else if (sign == "posonly") B = B :* (B :> 0)
		else if (sign == "negonly") B = B :* (B :< 0)
		_diag(B, 0)
		__nwlsm_X = __nwlsm_X \ (dir ? B : lsm_sym(B))
		nm = (par == 1 ? "h_t" : "t_h")
		if (sign == "abs") nms = nms, ("diff_abs_" + var)
		else if (sign == "posonly" | sign == "negonly") nms = nms, ("diff_" + sign + "_" + nm + "_" + var)
		else nms = nms, ("diff_" + nm + "_" + var)
	}
	else if (kind == "smalldiff") {
		B = (abs(x * J(1, n, 1) - J(n, 1, 1) * x') :<= par)
		_diag(B, 0)
		__nwlsm_X = __nwlsm_X \ (dir ? B : lsm_sym(B))
		nms = nms, ("smalldiff_" + var + lsm_cleanname(lsm_numstr(par)))
	}
	else if (kind == "attrcov") {
		M = st_matrix(aux)
		if (rows(M) != L | cols(M) != L) {
			errprintf("attrcov(): the matrix {bf:%s} must have one row and column for each of the %g levels of {bf:%s}\n", aux, L, var)
			exit(198)
		}
		B = J(n, n, 0)
		for (k = 1; k <= n; k++) B[k, .] = M[idx[k], idx']
		_diag(B, 0)
		__nwlsm_X = __nwlsm_X \ (dir ? B : lsm_sym(B))
		nms = nms, ("attrcov_" + var)
	}
	st_local("__newnames", invtokens(nms))
}

// levels of the variable `var` over the observations in rows (their sorted distinct values): labels, numeric values (empty for a string variable), and for each row of
// rows the position of its level
void lsm_levsub(string scalar var, real colvector rg, string colvector lab, real colvector ul, real colvector idx)
{
	real colvector x
	string colvector sx
	real scalar k

	idx = J(rows(rg), 1, .)
	if (st_isstrvar(var)) {
		sx = st_sdata(rg, var)
		ul = J(0, 1, .)
		lab = uniqrows(sx)
		for (k = 1; k <= rows(sx); k++) idx[k] = selectindex(lab :== sx[k])[1]
	}
	else {
		x = st_data(rg, var)
		ul = uniqrows(x)
		lab = lsm_numstr(ul)
		for (k = 1; k <= rows(x); k++) idx[k] = selectindex(ul :== x[k])[1]
	}
}

// the positions of the selected levels: keep() (positions), levels() (values) or, as ergm's default, all levels (all but the first when defdrop)
real colvector lsm_levpick(string colvector lab, real colvector ul, string scalar var, string scalar levs, string scalar keep, real scalar defdrop, string scalar tname)
{
	string rowvector lt, kt
	real colvector sel, lo
	real scalar k, L, isstr

	L = rows(lab)
	isstr = (rows(ul) == 0)
	lt = lsm_optfor(levs, var)
	kt = lsm_optfor(keep, var)
	if (cols(kt) > 0) {
		sel = strtoreal(kt)'
		if (any(sel :>= .) | any(sel :< 1) | any(sel :> L) | any(sel :!= floor(sel))) {
			errprintf("keep(): the positions for {bf:%s} must be integers between 1 and %g (the number of levels)\n", var, L)
			exit(198)
		}
		return(sel)
	}
	if (cols(lt) > 0) {
		sel = J(cols(lt), 1, .)
		for (k = 1; k <= cols(lt); k++) {
			if (isstr) lo = selectindex(lab :== lt[k])
			else lo = selectindex(abs(ul :- strtoreal(lt[k])) :< 1e-12)
			if (length(lo) == 0) {
				errprintf("levels(): {bf:%s} has no level %s\n", var, lt[k])
				exit(198)
			}
			sel[k] = lo[1]
		}
		return(sel)
	}
	if (defdrop) return(L > 1 ? (2::L) : J(0, 1, .))
	return(1::L)
}

// the actors named by nodes() (positions 1..m, as ergm's nodes argument), default all but the first
real colvector lsm_nodelist(string scalar spec, real scalar m, string scalar tname)
{
	real colvector nd

	if (strtrim(spec) == "") return(m > 1 ? (2::m) : J(0, 1, .))
	nd = strtoreal(tokens(spec))'
	if (any(nd :>= .) | any(nd :< 1) | any(nd :> m) | any(nd :!= floor(nd))) {
		errprintf("%s: fixnodes() must list actors between 1 and %g\n", tname, m)
		exit(198)
	}
	return(nd)
}

// More ergm terms. Appends the covariate matrices to __nwlsm_X and returns the names in the local __newnames.
// kind: asymmetric, dyadcov_dir (aux: the matrix), fixsender, fixreceiver, fixsociality, b1cov, b2cov, b1factor, b2factor, b1nodematch, b1nodematchdiff, b2nodematch,
// b2nodematchdiff, b1sociality, b2sociality; n1: actors of the first mode (two-mode kinds); aux: the matrix name (dyadcov_dir) or the actors of nodes() (the others).
// The terms that read the ties (asymmetric, dyadcov for a directed network, b1nodematch, b2nodematch) take them from the network as latentnet does (ergmMPLE).
void lsm_terms2(string scalar kind, string scalar var, real scalar dir, real scalar n1, string scalar levs, string scalar keep, string scalar aux)
{
	external __nwlsm_X, __nwlsm_y
	real scalar n, n2, k, kk
	real colvector rg, idx, ul, sel, nd, v, x
	string colvector lab
	string rowvector nms
	real matrix Y, B, M, E, Xu, R, Mat, M1, Ui, Lo

	n = st_nobs()
	n2 = n - n1
	nms = J(1, 0, "")
	Y = (editmissing(__nwlsm_y, 0) :!= 0)
	_diag(Y, 0)
	if (kind == "asymmetric") {
		B = 1 :- 2 :* Y'
		_diag(B, 0)
		__nwlsm_X = __nwlsm_X \ B
		nms = "asymmetric"
	}
	else if (kind == "dyadcov_dir") {
		// ergm: three columns, mutual, utri and ltri, with x the upper triangle of the matrix and r = the reverse tie
		Mat = st_matrix(aux)
		Xu = lsm_sym(Mat)
		R = Y'
		Ui = J(n, n, 1) - lowertriangle(J(n, n, 1))
		Lo = lowertriangle(J(n, n, 1)) - I(n)
		B = R :* Xu; _diag(B, 0)
		__nwlsm_X = __nwlsm_X \ B
		B = (Ui :* (-R) + Lo :* (1 :- R)) :* Xu; _diag(B, 0)
		__nwlsm_X = __nwlsm_X \ B
		B = (Ui :* (1 :- R) + Lo :* (-R)) :* Xu; _diag(B, 0)
		__nwlsm_X = __nwlsm_X \ B
		nms = ("dyadcov_" + aux + "_mutual", "dyadcov_" + aux + "_utri", "dyadcov_" + aux + "_ltri")
	}
	else if (kind == "loops") {
		__nwlsm_X = __nwlsm_X \ I(n)
		nms = "loops"
	}
	else if (kind == "loopcov") {
		x = st_data(., var)
		__nwlsm_X = __nwlsm_X \ diag(x)
		nms = ("loopcov_" + var)
	}
	else if (kind == "loopfactor") {
		rg = (1::n)
		lsm_levsub(var, rg, lab, ul, idx)
		sel = lsm_levpick(lab, ul, var, levs, keep, 1, kind)
		for (k = 1; k <= rows(sel); k++) {
			__nwlsm_X = __nwlsm_X \ diag(idx :== sel[k])
			nms = nms, ("loopfactor_" + var + "_" + lsm_cleanname(lab[sel[k]]))
		}
	}
	else if (kind == "fixsender" | kind == "fixreceiver" | kind == "fixsociality") {
		nd = lsm_nodelist(aux, n, kind)
		for (k = 1; k <= rows(nd); k++) {
			v = J(n, 1, 0); v[nd[k]] = 1
			if (kind == "fixsender") B = v * J(1, n, 1)
			else if (kind == "fixreceiver") B = J(n, 1, 1) * v'
			else B = v * J(1, n, 1) + J(n, 1, 1) * v'
			_diag(B, 0)
			__nwlsm_X = __nwlsm_X \ B
			nms = nms, ((kind == "fixsender" ? "sender" : (kind == "fixreceiver" ? "receiver" : "sociality")) + strofreal(nd[k]))
		}
	}
	else if (kind == "b1sociality" | kind == "b2sociality") {
		nd = lsm_nodelist(aux, (kind == "b1sociality" ? n1 : n2), kind)
		for (k = 1; k <= rows(nd); k++) {
			if (kind == "b1sociality") {
				v = J(n1, 1, 0); v[nd[k]] = 1
				M = v * J(1, n2, 1)
				nms = nms, ("b1sociality" + strofreal(nd[k]))
			}
			else {
				v = J(n2, 1, 0); v[nd[k]] = 1
				M = J(n1, 1, 1) * v'
				nms = nms, ("b2sociality" + strofreal(n1 + nd[k]))
			}
			__nwlsm_X = __nwlsm_X \ lsm_bip_full(M, n1, 0)
		}
	}
	else if (kind == "b1cov" | kind == "b2cov") {
		if (kind == "b1cov") {
			x = st_data((1::n1), var)
			M = x * J(1, n2, 1)
		}
		else {
			x = st_data(((n1 + 1)::n), var)
			M = J(n1, 1, 1) * x'
		}
		__nwlsm_X = __nwlsm_X \ lsm_bip_full(M, n1, 0)
		nms = (kind + "_" + var)
	}
	else if (kind == "b1factor" | kind == "b2factor") {
		rg = (kind == "b1factor" ? (1::n1) : ((n1 + 1)::n))
		lsm_levsub(var, rg, lab, ul, idx)
		sel = lsm_levpick(lab, ul, var, levs, keep, 1, kind)
		for (k = 1; k <= rows(sel); k++) {
			v = (idx :== sel[k])
			M = (kind == "b1factor" ? v * J(1, n2, 1) : J(n1, 1, 1) * v')
			__nwlsm_X = __nwlsm_X \ lsm_bip_full(M, n1, 0)
			nms = nms, (kind + "_" + var + "_" + lsm_cleanname(lab[sel[k]]))
		}
	}
	else if (kind == "b1nodematch" | kind == "b1nodematchdiff" | kind == "b2nodematch" | kind == "b2nodematchdiff") {
		rg = (substr(kind, 1, 2) == "b1" ? (1::n1) : ((n1 + 1)::n))
		M1 = Y[1..n1, (n1 + 1)..n]
		lsm_levsub(var, rg, lab, ul, idx)
		sel = lsm_levpick(lab, ul, var, levs, keep, 0, kind)
		if (strpos(kind, "diff")) {
			for (k = 1; k <= rows(sel); k++) {
				v = (idx :== sel[k])
				E = v * v'
				_diag(E, 0)
				M = (substr(kind, 1, 2) == "b1" ? E * M1 : M1 * E)
				__nwlsm_X = __nwlsm_X \ lsm_bip_full(M, n1, 0)
				nms = nms, (substr(kind, 1, 11) + "_" + var + "_" + lsm_cleanname(lab[sel[k]]))
			}
		}
		else {
			E = J(rows(idx), rows(idx), 0)
			for (k = 1; k <= rows(sel); k++) {
				v = (idx :== sel[k])
				E = E + v * v'
			}
			_diag(E, 0)
			M = (substr(kind, 1, 2) == "b1" ? E * M1 : M1 * E)
			__nwlsm_X = __nwlsm_X \ lsm_bip_full(M, n1, 0)
			nms = (substr(kind, 1, 11) + "_" + var)
		}
	}
	st_local("__newnames", invtokens(nms))
}

// self-loops: sets the diagonal of the covariate blocks to 0 except for those of edgecov(), nodecov(), nodeocov(), nodeicov(), nodefactor(), nodeifactor() and nodeofactor() (latentnet's
// latentcov, socialitycov, sendercov and receivercov have values on the diagonal; the ergm terms that latentnet imports have 0). names: the names of the blocks (without _cons)
void lsm_loopdiag(string scalar names)
{
	external __nwlsm_X
	string rowvector nm, keepp
	real scalar n, K, k, j, keepit
	real matrix B

	nm = tokens(names)
	keepp = ("edgecov_", "nodecov_", "nodeocov_", "nodeicov_", "nodefactor_", "nodeifactor_", "nodeofactor_")
	n = cols(__nwlsm_X)
	K = rows(__nwlsm_X) / n
	for (k = 1; k <= K; k++) {
		keepit = 0
		for (j = 1; j <= cols(keepp); j++) if (substr(nm[k], 1, strlen(keepp[j])) == keepp[j]) keepit = 1
		if (keepit) continue
		B = __nwlsm_X[((k - 1) * n + 1)..(k * n), .]
		_diag(B, 0)
		__nwlsm_X[((k - 1) * n + 1)..(k * n), .] = B
	}
}

// the n x n matrix (n = n1 + n2) of a two-mode network B (n1 x n2): B between the modes (symmetric), fill within the modes and on the diagonal
real matrix lsm_bip_full(real matrix B, real scalar n1, real scalar fill)
{
	real scalar n2, n
	real matrix Y

	n2 = cols(B)
	n = n1 + n2
	Y = J(n, n, fill)
	Y[1..n1, (n1 + 1)..n] = B
	Y[(n1 + 1)..n, 1..n1] = B'
	return(Y)
}

// the n x n matrix of a two-mode network with the cells within a mode (and the diagonal) set to fill
real matrix lsm_bip_mask(real matrix Yf, real scalar n1, real scalar fill)
{
	real scalar n
	real matrix Y

	n = rows(Yf)
	Y = Yf
	Y[1..n1, 1..n1] = J(n1, n1, fill)
	Y[(n1 + 1)..n, (n1 + 1)..n] = J(n - n1, n - n1, fill)
	return(Y)
}

// 1 where two actors have the same string value (nodematch on a string variable)
real matrix lsm_match_str(string colvector v)
{
	real scalar i, j, n
	real matrix M

	n = rows(v)
	M = J(n, n, 0)
	for (i = 1; i <= n; i++) {
		for (j = 1; j <= n; j++) M[i, j] = (v[i] == v[j])
	}
	return(M)
}

// effective sample size of a series (Geyer's initial monotone positive sequence)
real scalar lsm_ess(real colvector x)
{
	real scalar S, m, k, g0, gam, prev, sumg, G
	real colvector xc

	S = rows(x)
	xc = x :- mean(x)
	g0 = cross(xc, xc) / S
	if (g0 <= 0) return(S)
	sumg = 0
	prev = .
	for (k = 0; k < S - 2; k = k + 2) {
		G = (cross(xc[1..(S - k)], xc[(k + 1)..S]) + cross(xc[1..(S - k - 1)], xc[(k + 2)..S])) / S
		if (G <= 0) break
		if (prev < . & G > prev) G = prev
		prev = G
		sumg = sumg + G
	}
	// sum over pairs from lag 0: tau = -g0 + 2 sum_m (g_2m + g_2m+1)
	gam = (-g0 + 2 * sumg) / g0
	if (gam < 1 / S) gam = 1 / S
	return(min((S, S / gam)))
}

// Spectral density at frequency zero of a series as coda::spectrum0.ar(): an autoregression fitted by the Yule-Walker equations (Levinson-Durbin
// recursion, as R's ar()) with the order chosen by AIC among 0..min(n - 1, floor(10 log10 n)); spec = var.pred / (1 - sum(ar))^2.
// A series whose residuals from a linear trend have standard deviation below 1.5e-8 gets 0, as in coda.
real scalar lsm_spec0(real colvector y)
{
	real scalar n, p, k, m, tm, b, sd, ord, sumar, vp, kk, acc, j
	real colvector x, r, v, aic, t, res, a, anew
	real matrix A

	n = rows(y)
	t = (1::n)
	tm = (n + 1) / 2
	res = y :- mean(y)
	b = cross(t :- tm, res) / cross(t :- tm, t :- tm)
	res = res - b * (t :- tm)
	sd = sqrt(cross(res, res) / (n - 1))
	if (sd < 1.5e-8) return(0)
	p = min((n - 1, floor(10 * log10(n))))
	if (p < 1) return(.)
	x = y :- mean(y)
	r = J(p + 1, 1, 0)
	for (k = 0; k <= p; k++) r[k + 1] = cross(x[1..(n - k)], x[(k + 1)..n]) / n
	if (r[1] == 0) return(0)
	v = J(p + 1, 1, .)
	aic = J(p + 1, 1, .)
	A = J(p, p, 0)
	a = J(p, 1, 0)
	v[1] = r[1]
	aic[1] = n * log(v[1]) + 2
	for (m = 1; m <= p; m++) {
		acc = r[m + 1]
		for (j = 1; j < m; j++) acc = acc - a[j] * r[m - j + 1]
		kk = acc / v[m]
		anew = a
		for (j = 1; j < m; j++) anew[j] = a[j] - kk * a[m - j]
		anew[m] = kk
		a = anew
		A[m, .] = a'
		v[m + 1] = v[m] * (1 - kk^2)
		aic[m + 1] = n * log(v[m + 1]) + 2 * m + 2
	}
	ord = 0
	for (k = 1; k <= p; k++) if (aic[k + 1] < aic[ord + 1]) ord = k
	sumar = ord > 0 ? sum(A[ord, 1..ord]) : 0
	vp = v[ord + 1] * n / (n - (ord + 1))
	return(vp / (1 - sumar)^2)
}

// Geweke z-score as coda::geweke.diag(x, frac1 = 0.1, frac2 = 0.5) for one series: z = (mean1 - mean2) / sqrt(spec1 / n1 + spec2 / n2)
// with the first 10% and the last 50% of the draws (the same index arithmetic as coda's window()) and the spectral density at frequency
// zero of each segment from lsm_spec0(). Missing when the denominator is 0 (a series that does not move; coda returns NaN).
real scalar lsm_geweke(real colvector x)
{
	real scalar S, s2, e1, v
	real colvector a, b

	S = rows(x)
	e1 = ceil(1 + 0.1 * (S - 1))
	s2 = floor(S - 0.5 * (S - 1))
	if (e1 < 3 | S - s2 + 1 < 3) return(.)
	a = x[1..e1]
	b = x[s2..S]
	v = lsm_spec0(a) / rows(a) + lsm_spec0(b) / rows(b)
	if (v == . | v <= 0) return(.)
	return((mean(a) - mean(b)) / sqrt(v))
}

// Geweke z of every column of a draws matrix (C chains stored one after the other): a C x columns matrix, one z per chain and column
real matrix LsmGewekeZ(real matrix x, | real scalar C)
{
	real scalar k, c, Sc
	real matrix Z

	if (args() < 2) C = 1
	Sc = rows(x) / C
	Z = J(C, cols(x), .)
	for (k = 1; k <= cols(x); k++) {
		for (c = 1; c <= C; c++) Z[c, k] = lsm_geweke(x[((c - 1) * Sc + 1)..(c * Sc), k])
	}
	return(Z)
}

// diagnostics of the columns of a draws matrix (C chains stored one after the other): (ESS, Geweke z, mean, sd, Gelman-Rubin R) per column.
// ESS: sum over the chains; Geweke z: the value of the largest absolute size over the chains (see LsmGewekeZ() for all of them);
// R: missing for one chain.
real matrix LsmDiag(real matrix x, | real scalar C)
{
	real scalar k, c, Sc, z
	real matrix R
	real colvector xc

	if (args() < 2) C = 1
	Sc = rows(x) / C
	R = J(cols(x), 5, .)
	for (k = 1; k <= cols(x); k++) {
		R[k, 1] = 0
		for (c = 1; c <= C; c++) {
			xc = x[((c - 1) * Sc + 1)..(c * Sc), k]
			R[k, 1] = R[k, 1] + lsm_ess(xc)
			z = lsm_geweke(xc)
			if (z < . & (R[k, 2] >= . | abs(z) > abs(R[k, 2]))) R[k, 2] = z
		}
		R[k, 3] = mean(x[., k])
		R[k, 4] = sqrt(variance(x[., k]))
		if (C > 1) R[k, 5] = lsm_rhat(x[., k], C)
	}
	return(R)
}

// summary of a variance parameter: mean, sd, mcse, 2.5%, 97.5%
real rowvector lsm_vartable(real colvector v, | real scalar C)
{
	real colvector srt
	real scalar S

	if (args() < 2) C = 1
	S = rows(v)
	srt = sort(v, 1)
	return((mean(v), sqrt(variance(v)), lsm_mcse(v, C), srt[max((1, ceil(0.025 * S)))], srt[min((S, floor(0.975 * S) + 1))]))
}

// centre the positions and rotate them to their principal axes (a rigid motion; positions are identified up to such motions only)
real matrix lsm_ztrans(real matrix Z, real scalar bil)
{
	real matrix Zc, V, U, Vt
	real rowvector sv

	// the bilinear model is not invariant to translations: positions are only rotated or reflected there
	Zc = bil ? Z : Z :- mean(Z)
	if (cols(Zc) > 1) {
		svd(Zc, U, sv, Vt)
		Zc = Zc * Vt'
	}
	return(Zc)
}

/*
	LsmFit: runs the chain and stores the summary. The posterior sample stays in the Mata externals __nwlsm_beta (S x K), __nwlsm_llk,
	__nwlsm_s2 (S x 1), __nwlsm_ev (S x 3: variances of the sender, receiver and sociality effects), __nwlsm_Z (S x n d, by actor then
	dimension), __nwlsm_E (S x 3 n: the effects, by type then actor), __nwlsm_D (mean latent term) and __nwlsm_P (mean tie probabilities).
	opt = (sender, receiver, sociality, bilinear, var_s, df_s, var_r, df_r, var_o, df_o, mklstarts); nm = the names of the Stata matrices to fill:
	B V T D MKLZ A P MB ZM ME VT ES ER EO (means of the draws, covariance, coefficient table, mean distances, MKL positions, tuning,
	variance table, effects (n x 2: mean, sd), mean tie probabilities, MKL coefficients, mean of aligned draws, MKL effects).
	The order of nm: B V T D MKLZ ACC P MB ZM ME VT ES ER EO.
*/
void LsmFit(real matrix y, real scalar dir, real matrix X, real scalar d, real scalar nsample, real scalar burnin,
	real scalar interval, real scalar seed, real scalar pilot, real scalar plen, real scalar random,
	real rowvector opt, string rowvector nm, | real matrix tr, real matrix io)
{
	external __nwlsm_pr, __nwlsm_pm, __nwlsm_pv
	class LsmNat scalar N
	real scalar fam, disp0, n, nc, K, S, Sc, C, G, ng, k, it, rows_, off, nd, matok, na, t, i, g2, bi, hasio, q, s20
	real rowvector prior, pvar, b0, flags, mb, act, cl, isv, pr, pm
	real matrix Ob, Wm, PR, Bj
	real colvector Os2, Ol, bols, ores
	real matrix Z0, DispD, beta, Zs, Dbar, Zm, Za, Zr, T, EP, Pm, VT, Es, Ev, Eall, EPrior, E0, Em, S2, RH, Mu, Lam, Kd, PI, Q, S2r, Lr, Kr, MUa, R, Zi
	real colvector res, llk, srt, shift, cls
	string scalar Dn
	string rowvector vn

	n = rows(y)
	nc = rows(X) / n
	K = nc + 1
	C = opt[12]
	G = opt[14]
	ng = max((G, 1))
	Sc = ceil(nsample / C)
	S = Sc * C
	nd = n * d
	flags = opt[1..4]
	act = opt[1..3]
	na = sum(act)
	pvar = lsm_priorvar(X, n, dir, (rows(__nwlsm_pr) == 0 ? 9 : __nwlsm_pr[1]))
	// per-coefficient prior (priormean(), priorvar(), noadjustvar): __nwlsm_pm: means (missing: 0); __nwlsm_pv: base variances (missing: the default) and, last, 1 to scale them by the mean square of the covariate
	pm = J(1, K, 0)
	if (cols(__nwlsm_pm) == K) pm = editmissing(__nwlsm_pm, 0)
	if (cols(__nwlsm_pv) == K + 1) {
		for (k = 1; k <= K; k++) {
			if (__nwlsm_pv[k] < .) pvar[k] = (__nwlsm_pv[K + 1] ? pvar[k] * __nwlsm_pv[k] / (rows(__nwlsm_pr) == 0 ? 9 : __nwlsm_pr[1]) : __nwlsm_pv[k])
		}
	}
	prior = (0.125 * n^(2 / d), sqrt(n), 0.125 * n^(2 / d))
	cl = J(1, 5, 0)
	if (G > 0) cl = (G, 0.125 * (n / G)^(2 / d), sqrt(n / G), 2 * 0.125 * n^(2 / d), sqrt(n / G))
	if (rows(__nwlsm_pr) > 0) {
		// __nwlsm_pr = (betavar, zvar, zdf, zvarmul, zdfmul, clmeanvarmul, clpkmul, clmeanvar, clpk); -1 / missing: the default
		pr = __nwlsm_pr, J(1, max((0, 9 - cols(__nwlsm_pr))), -1)
		if (G == 0) {
			// latentnet: Z.var = var.mul n^(2/d) and Z.var.df = var.df.mul sqrt(n) unless given
			if (pr[2] > 0) prior[1] = pr[2]
			else if (pr[4] > 0) prior[1] = pr[4] * n^(2 / d)
			if (pr[3] > 0) prior[2] = pr[3]
			else if (pr[5] > 0) prior[2] = pr[5] * sqrt(n)
		}
		else {
			// with clusters the same options act on the cluster variances (latentnet's var, var.df), mean.var = mean.var.mul var G^(2/d), pK = pK.mul sqrt(n/G)
			if (pr[2] > 0) cl[2] = pr[2]
			else if (pr[4] > 0) cl[2] = pr[4] * (n / G)^(2 / d)
			if (pr[3] > 0) cl[3] = pr[3]
			else if (pr[5] > 0) cl[3] = pr[5] * sqrt(n / G)
			if (pr[8] > 0) cl[4] = pr[8]
			else if (pr[2] > 0 | pr[4] > 0) cl[4] = (pr[6] > 0 ? pr[6] : 2) * cl[2] * G^(2 / d)
			else if (pr[6] > 0) cl[4] = pr[6] * 0.125 * n^(2 / d)
			if (pr[9] > 0) cl[5] = pr[9]
			else if (pr[7] > 0) cl[5] = pr[7] * sqrt(n / G)
		}
	}
	EPrior = (opt[5], opt[6], opt[5] \ opt[7], opt[8], opt[7] \ opt[9], opt[10], opt[9])
	E0 = J(n, 3, 0)
	if (args() < 14) tr = J(0, 0, .)
	fam = (args() >= 14 ? opt[15] : 0)
	disp0 = 1
	if (fam == 0) lsm_start(y, dir, X, d, random, seed, Z0, b0, flags[4])
	else lsm_vstart(y, dir, X, d, random, seed, Z0, b0, flags[4], fam, tr, disp0)
	if (args() < 15) io = J(0, 0, .)
	hasio = (rows(io) > 0)
	q = 0
	isv = J(1, 6, 0)
	if (hasio) {
		// start: least squares of the outcome on the regressors without influence; influence effect 0
		q = cols(io) - 1
		bols = invsym(cross(io[., 3..cols(io)], io[., 3..cols(io)])) * cross(io[., 3..cols(io)], io[., 1])
		ores = io[., 1] - io[., 3..cols(io)] * bols
		s20 = max((cross(ores, ores) / max((n - q + 1, 1)), 1e-4))
		isv = (opt[18], opt[19], opt[20], opt[21], opt[22], s20, bols', 0)
	}
	N.open()
	N.setup(y, dir, X, d, prior, pvar, b0, Z0, flags, EPrior, E0, cl, (fam, (fam == 3 ? opt[16] : 0), (fam == 3 ? opt[17] : 0), (fam == 3 ? disp0 : 0)), tr, io, isv, pm)
	rows_ = 2 * K + 8 + S * K + S + S + S * ng + 3 * S + S * nd + na * S * n + (G > 0 ? S * G * d + S * G + S * n : 0) + 2 * n * n + nd + K + na * n + 3 + (hasio ? S * q + 2 * S + n * n + 3 * n : 0)
	res = N.call(sprintf("10 %f %f %f %f %f %f %f %f %f %f %f %f %f %f", N.L, seed, burnin, interval, Sc, pilot, plen, 0.6, 0.6, 0.234, 0.6, opt[11], C, opt[13]), rows_)
	N.close()
	if (hasmissing(res)) {
		errprintf("nwlsm: the sampler returned missing values\n")
		exit(498)
	}
	off = 2 * K + 8
	beta = colshape(res[(off + 1)..(off + S * K)], K)
	off = off + S * K
	llk = res[(off + 1)..(off + S)]
	off = off + S
	DispD = res[(off + 1)..(off + S)]
	off = off + S
	S2 = colshape(res[(off + 1)..(off + S * ng)], ng)
	off = off + S * ng
	Ev = colshape(res[(off + 1)..(off + 3 * S)]', S)'
	off = off + 3 * S
	Zs = colshape(res[(off + 1)..(off + S * nd)], nd)
	off = off + S * nd
	Eall = J(S, 3 * n, 0)
	for (t = 1; t <= 3; t++) {
		if (act[t]) {
			Eall[., ((t - 1) * n + 1)..(t * n)] = colshape(res[(off + 1)..(off + S * n)], n)
			off = off + S * n
		}
	}
	if (G > 0) {
		Mu = colshape(res[(off + 1)..(off + S * G * d)], G * d)
		off = off + S * G * d
		Lam = colshape(res[(off + 1)..(off + S * G)], G)
		off = off + S * G
		Kd = colshape(res[(off + 1)..(off + S * n)], n)
		off = off + S * n
	}
	Dbar = colshape(res[(off + 1)..(off + n * n)], n)
	off = off + n * n
	Pm = colshape(res[(off + 1)..(off + n * n)], n)
	off = off + n * n
	Zm = colshape(res[(off + 1)..(off + nd)]', d)
	off = off + nd
	mb = res[(off + 1)..(off + K)]'
	off = off + K
	Em = J(n, 3, 0)
	for (t = 1; t <= 3; t++) {
		if (act[t]) {
			Em[., t] = res[(off + 1)..(off + n)]
			off = off + n
		}
	}
	st_local("__mklstart", strofreal(res[off + 1]))
	st_local("__mkliter", strofreal(res[off + 2]))
	st_local("__mklobj", strofreal(res[off + 3], "%18.10g"))
	bi = res[off + 1]
	off = off + 3
	if (hasio) {
		Ob = colshape(res[(off + 1)..(off + S * q)], q)
		off = off + S * q
		Os2 = res[(off + 1)..(off + S)]
		off = off + S
		Ol = res[(off + 1)..(off + S)]
		off = off + S
		Wm = colshape(res[(off + 1)..(off + n * n)], n)
		off = off + n * n
		PR = io[., 1], res[(off + 1)..(off + n)], res[(off + n + 1)..(off + 2 * n)], res[(off + 2 * n + 1)..(off + 3 * n)]
		off = off + 3 * n
	}
	// MKL: intercept absorbs the means of the effects (sociality enters twice), the positions are centred
	shift = 0
	if (act[1]) {
		shift = shift + mean(Em[., 1])
		Em[., 1] = Em[., 1] :- mean(Em[., 1])
	}
	if (act[2]) {
		shift = shift + mean(Em[., 2])
		Em[., 2] = Em[., 2] :- mean(Em[., 2])
	}
	if (act[3]) {
		shift = shift + 2 * mean(Em[., 3])
		Em[., 3] = Em[., 3] :- mean(Em[., 3])
	}
	mb[1] = mb[1] + shift
	Zm = lsm_ztrans(Zm, flags[4] == 1)
	// label correction of the clusters
	if (G > 0) {
		lsm_relabel(Kd, G, bi, PI, Q)
		S2r = J(S, G, .)
		Lr = J(S, G, .)
		for (it = 1; it <= S; it++) {
			for (g2 = 1; g2 <= G; g2++) {
				S2r[it, PI[it, g2]] = S2[it, g2]
				Lr[it, PI[it, g2]] = Lam[it, g2]
			}
			Kd[it, .] = PI[it, Kd[it, .]]
		}
		S2 = S2r
		Lam = Lr
	}
	// summary of the coefficients
	Bj = hasio ? (beta, Ob) : beta
	T = J(K + q, 5, .)
	T[., 1] = mean(Bj)'
	T[., 2] = sqrt(diagonal(variance(Bj)))
	T[., 3] = lsm_mcse(Bj, C)'
	for (k = 1; k <= K + q; k++) {
		srt = sort(Bj[., k], 1)
		T[k, 4] = srt[max((1, ceil(0.025 * S)))]
		T[k, 5] = srt[min((S, floor(0.975 * S) + 1))]
	}
	st_matrix(nm[1], mean(Bj))
	st_matrix(nm[2], variance(Bj))
	st_matrix(nm[3], T)
	// variance parameters: sigma2 of the positions (one per cluster with clusters), then the active effects
	VT = J(0, 5, .)
	for (k = 1; k <= ng; k++) VT = VT \ lsm_vartable(S2[., k], C)
	for (t = 1; t <= 3; t++) if (act[t]) VT = VT \ lsm_vartable(Ev[., t], C)
	if (fam == 3) VT = VT \ lsm_vartable(DispD, C)
	if (hasio) VT = VT \ lsm_vartable(Os2, C)
	st_matrix(nm[11], VT)
	// Gelman-Rubin statistics (several chains): coefficients, log likelihood, variance parameters
	if (C > 1) {
		RH = lsm_rhat(Bj, C)' \ lsm_rhat(llk, C)
		for (k = 1; k <= ng; k++) RH = RH \ lsm_rhat(S2[., k], C)
		for (t = 1; t <= 3; t++) if (act[t]) RH = RH \ lsm_rhat(Ev[., t], C)
		if (fam == 3) RH = RH \ lsm_rhat(DispD, C)
		if (hasio) RH = RH \ lsm_rhat(Os2, C)
		st_matrix(nm[15], RH)
	}
	// positions: the mean of the draws, each aligned (rotation, reflection) to the MKL positions; the cluster means follow the same rotations
	Zr = Zm
	Za = J(n, d, 0)
	MUa = J(G, d, 0)
	for (it = 1; it <= S; it++) {
		Zi = colshape(Zs[it, .], d)
		if (flags[4] != 1) {
			if (G > 0) {
				Mu[it, .] = vec((colshape(Mu[it, .], d) :- mean(Zi))')'
			}
			Zi = Zi :- mean(Zi)
		}
		R = lsm_procR(Zi, Zr)
		Za = Za + Zi * R
		if (G > 0) {
			Zi = colshape(Mu[it, .], d) * R
			for (g2 = 1; g2 <= G; g2++) MUa[PI[it, g2], .] = MUa[PI[it, g2], .] + Zi[g2, .] / S
		}
	}
	Za = Za / S
	// effects: posterior mean and sd
	matok = (n <= c("max_matdim"))
	for (t = 1; t <= 3; t++) {
		if (act[t]) {
			Es = (mean(Eall[., ((t - 1) * n + 1)..(t * n)])', sqrt(diagonal(variance(Eall[., ((t - 1) * n + 1)..(t * n)]))))
			if (matok) st_matrix(nm[11 + t], Es)
		}
	}
	if (matok) {
		st_matrix(nm[4], Dbar)
		st_matrix(nm[5], Zm)
		st_matrix(nm[7], Pm)
		st_matrix(nm[9], Za)
		st_matrix(nm[10], Em)
		if (G > 0) st_matrix(nm[16], Q)
		if (hasio) {
			st_matrix(nm[20], Wm)
			st_matrix(nm[21], PR)
		}
	}
	if (G > 0) {
		// hard classification: the most probable cluster (ties: the lower number)
		st_matrix(nm[17], MUa)
		st_matrix(nm[18], (mean(Lam)', sqrt(diagonal(variance(Lam)))))
		if (matok) {
			cls = J(n, 1, .)
			for (i = 1; i <= n; i++) cls[i] = selectindex(Q[i, .] :== max(Q[i, .]))[1]
			st_matrix(nm[19], cls)
		}
	}
	st_matrix(nm[8], mb)
	st_matrix(nm[6], (res[1..(K + 1)]', res[(K + 2)..(K + 4)]' \ res[(K + 5)..(2 * K + 5)]', res[(2 * K + 6)..(2 * K + 8)]'))
	st_local("__matok", strofreal(matok))
	st_local("__llk", strofreal(mean(llk), "%18.10g"))
	st_local("__llksd", strofreal(sqrt(variance(llk)), "%18.10g"))
	st_local("__s2", strofreal(mean(S2[., 1]), "%18.10g"))
	st_local("__s2sd", strofreal(sqrt(variance(S2[., 1])), "%18.10g"))
	st_local("__nsample_total", strofreal(S))
	if (hasio) {
		st_local("__pb2", strofreal(mean(Ob[., q] :> 0), "%18.10g"))
		st_local("__ollk", strofreal(mean(Ol), "%18.10g"))
		st_local("__ollksd", strofreal(sqrt(variance(Ol)), "%18.10g"))
	}
	st_local("__priorscale", strofreal(G > 0 ? cl[2] : prior[1], "%18.10g"))
	st_local("__priordf", strofreal(G > 0 ? cl[3] : prior[2], "%18.10g"))
	st_local("__priorcmv", strofreal(cl[4], "%18.10g"))
	st_local("__priorpk", strofreal(cl[5], "%18.10g"))
	st_matrix(nm[4] + "_pv", pvar)
	if (cols(nm) >= 22) st_matrix(nm[22], (pm \ pvar))
	st_matrix(nm[4] + "_b0", b0)
	external __nwlsm_beta, __nwlsm_llk, __nwlsm_s2, __nwlsm_Z, __nwlsm_D, __nwlsm_ZA, __nwlsm_ev, __nwlsm_E, __nwlsm_P, __nwlsm_MZ, __nwlsm_C, __nwlsm_K, __nwlsm_lam, __nwlsm_disp, __nwlsm_fam
	__nwlsm_disp = DispD
	__nwlsm_fam = fam
	external __nwlsm_ob, __nwlsm_os2, __nwlsm_ol, __nwlsm_io
	__nwlsm_ob = (hasio ? Ob : J(S, 0, .))
	__nwlsm_os2 = (hasio ? Os2 : J(S, 0, .))
	__nwlsm_ol = (hasio ? Ol : J(0, 0, .))
	__nwlsm_io = io
	external __nwlsm_gY, __nwlsm_gX, __nwlsm_gT, __nwlsm_gm
	__nwlsm_gY = y
	__nwlsm_gX = X
	__nwlsm_gT = tr
	__nwlsm_gm = (dir, d, flags[1], flags[2], flags[3], flags[4], fam)
	__nwlsm_beta = beta
	__nwlsm_llk = llk
	__nwlsm_s2 = S2
	__nwlsm_Z = Zs
	__nwlsm_D = Dbar
	__nwlsm_ZA = Za
	__nwlsm_ev = Ev
	__nwlsm_E = Eall
	__nwlsm_P = Pm
	__nwlsm_MZ = Zm
	__nwlsm_C = C
	__nwlsm_K = (G > 0 ? Kd : J(0, 0, .))
	__nwlsm_lam = (G > 0 ? Lam : J(0, 0, .))
}

// the posterior sample kept in Mata by the last fit: LsmSample("beta"), "llk", "s2", "ev", "E", "Z" (one row per draw), "D", "P", "Zalign", "mkl"
transmorphic matrix LsmSample(string scalar what)
{
	external __nwlsm_beta, __nwlsm_llk, __nwlsm_s2, __nwlsm_Z, __nwlsm_D, __nwlsm_ZA, __nwlsm_ev, __nwlsm_E, __nwlsm_P, __nwlsm_MZ, __nwlsm_C, __nwlsm_K, __nwlsm_lam, __nwlsm_disp, __nwlsm_fam

	external __nwlsm_ob, __nwlsm_os2, __nwlsm_ol, __nwlsm_io
	if (what == "ob") return(__nwlsm_ob)
	if (what == "os2") return(__nwlsm_os2)
	if (what == "ollk") return(__nwlsm_ol)
	if (what == "io") return(__nwlsm_io)
	if (what == "disp") return(__nwlsm_disp)
	if (what == "family") return(__nwlsm_fam)
	if (what == "chains") return(__nwlsm_C)
	if (what == "class") return(__nwlsm_K)
	if (what == "lambda") return(__nwlsm_lam)
	if (what == "beta") return(__nwlsm_beta)
	if (what == "llk") return(__nwlsm_llk)
	if (what == "s2") return(__nwlsm_s2)
	if (what == "ev") return(__nwlsm_ev)
	if (what == "E") return(__nwlsm_E)
	if (what == "Z") return(__nwlsm_Z)
	if (what == "D") return(__nwlsm_D)
	if (what == "P") return(__nwlsm_P)
	if (what == "Zalign") return(__nwlsm_ZA)
	if (what == "mkl") return(__nwlsm_MZ)
	errprintf("LsmSample(): unknown item\n")
	exit(198)
}

// writes the draws of the coefficients, the log likelihood and the variances into the (empty) current dataset
void LsmSaveDraws(string rowvector names, real rowvector act, | string rowvector onames)
{
	real scalar k, S
	string scalar vn
	string rowvector vnn
	external __nwlsm_beta, __nwlsm_llk, __nwlsm_s2, __nwlsm_ev

	S = rows(__nwlsm_beta)
	st_addobs(S)
	for (k = 1; k <= cols(__nwlsm_beta); k++) {
		vn = (names[k] == "_cons" ? "beta_cons" : names[k])
		(void) st_addvar("double", vn)
		st_store(., vn, __nwlsm_beta[., k])
	}
	(void) st_addvar("double", "loglik")
	st_store(., "loglik", __nwlsm_llk)
	if (cols(__nwlsm_s2) == 1) {
		(void) st_addvar("double", "sigma2")
		st_store(., "sigma2", __nwlsm_s2)
	}
	else {
		for (k = 1; k <= cols(__nwlsm_s2); k++) {
			(void) st_addvar("double", "sigma2_" + strofreal(k))
			st_store(., "sigma2_" + strofreal(k), __nwlsm_s2[., k])
		}
		external __nwlsm_lam
		for (k = 1; k <= cols(__nwlsm_lam); k++) {
			(void) st_addvar("double", "lambda_" + strofreal(k))
			st_store(., "lambda_" + strofreal(k), __nwlsm_lam[., k])
		}
	}
	vnn = ("sender_var", "receiver_var", "sociality_var")
	for (k = 1; k <= 3; k++) {
		if (act[k]) {
			(void) st_addvar("double", vnn[k])
			st_store(., vnn[k], __nwlsm_ev[., k])
		}
	}
	external __nwlsm_disp, __nwlsm_fam
	if (__nwlsm_fam == 3) {
		(void) st_addvar("double", "dispersion")
		st_store(., "dispersion", __nwlsm_disp)
	}
	if (args() >= 3 & cols(LsmSample("ob")) > 0) {
		for (k = 1; k <= cols(onames); k++) {
			(void) st_addvar("double", "out_" + onames[k])
			st_store(., "out_" + onames[k], LsmSample("ob")[., k])
		}
		(void) st_addvar("double", "sigma2_y")
		st_store(., "sigma2_y", LsmSample("os2"))
		(void) st_addvar("double", "loglik_outcome")
		st_store(., "loglik_outcome", LsmSample("ollk"))
	}
}

// summary matrix of one statistic: obs, min, mean, max, MC p-value (as latentnet: 2 min(P(sim <= obs), P(sim >= obs)), at most 1); rows: cells
real matrix lsm_gofsum(real rowvector obs, real matrix sim)
{
	real matrix R
	real scalar k, ns

	ns = rows(sim)
	R = J(cols(obs), 5, .)
	for (k = 1; k <= cols(obs); k++) {
		R[k, 1] = obs[k]
		R[k, 2] = min(sim[., k])
		R[k, 3] = mean(sim[., k])
		R[k, 4] = max(sim[., k])
		R[k, 5] = min((1, 2 * min((mean(sim[., k] :<= obs[k]), mean(sim[., k] :>= obs[k])))))
	}
	return(R)
}

// Goodness of fit: nsim networks simulated from posterior draws (evenly spaced over the stored draws), the statistics of the groups in mask
// (bits: 1 degree or in-degree, 2 out-degree, 4 edgewise shared partners, 8 dyadwise shared partners, 16 geodesic distances, 32 model statistics,
// 64 tie values, 128 the summary statistics of amen) for the observed and the simulated networks. Fills the Stata matrices <nm>_<group> (cells x 5: observed, min, mean, max, MC p-value)
// and <nm>_q_<group> (cells x 6: observed share, min, 25%, median, 75%, max of the share over the simulations).
void LsmGof(real scalar nsim, real scalar seed, real scalar mask, real scalar threads, real scalar M, string scalar nm, | real scalar usenet, real scalar thr)
{
	class LsmNat scalar N
	real scalar n, nc, K, d, dir, fam, S, na, k, t, RW, m, ncut, j, off, w, g
	real matrix Dr, E, out, Sm, Q, X, y, tr
	real rowvector flags, act, w7, idx, cuts, ob
	real colvector yv, res, srt
	external __nwlsm_beta, __nwlsm_Z, __nwlsm_E, __nwlsm_disp, __nwlsm_gY, __nwlsm_gX, __nwlsm_gT, __nwlsm_gm
	string rowvector grp

	y = __nwlsm_gY
	X = __nwlsm_gX
	tr = __nwlsm_gT
	n = rows(y)
	nc = rows(X) / n
	K = nc + 1
	dir = __nwlsm_gm[1]
	d = __nwlsm_gm[2]
	flags = __nwlsm_gm[3..6]
	fam = __nwlsm_gm[7]
	act = flags[1..3]
	na = sum(act)
	S = rows(__nwlsm_beta)
	if (nsim > S) nsim = S
	idx = (nsim == 1 ? 1 : round(1 :+ (0..(nsim - 1)) * (S - 1) / (nsim - 1)))
	Dr = __nwlsm_beta[idx', .], __nwlsm_Z[idx', .]
	for (t = 1; t <= 3; t++) if (act[t]) Dr = Dr, __nwlsm_E[idx', ((t - 1) * n + 1)..(t * n)]
	Dr = Dr, (fam == 3 ? __nwlsm_disp[idx'] : J(nsim, 1, 0))
	cuts = J(1, 0, .)
	ncut = 0
	if (fam == 3 & mod(floor(mask / 64), 2) == 1) {
		// off-diagonal values of the observed network (undirected: each tie once)
		yv = J(0, 1, .)
		for (j = 1; j <= n; j++) {
			if (dir) yv = yv \ select(y[j, .]', (y[j, .]' :< .) :& ((1::n) :!= j))
			else if (j < n) yv = yv \ select(y[j, (j + 1)..n]', y[j, (j + 1)..n]' :< .)
		}
		srt = sort(yv, 1)
		cuts = J(1, 9, .)
		for (k = 1; k <= 9; k++) cuts[k] = srt[max((1, ceil(k * rows(srt) / 10)))]
		ncut = 9
	}
	N.open()
	N.setup(y, dir, X, d, (1, 1, 1), J(1, K, 9), J(1, K, 0), J(n, d, 0), flags, (1, 1, 1 \ 1, 1, 1 \ 1, 1, 1), J(n, 3, 0), J(1, 5, 0), (fam, 1, 1, (fam == 3 ? 1 : 0)), tr)
	N.append(cuts' \ vec(Dr'))
	w7 = J(1, 8, 0)
	if (mod(floor(mask / 1), 2) == 1) w7[1] = n
	if (mod(floor(mask / 2), 2) == 1) w7[2] = n
	if (mod(floor(mask / 4), 2) == 1) w7[3] = n - 1
	if (mod(floor(mask / 8), 2) == 1) w7[4] = n - 1
	if (mod(floor(mask / 16), 2) == 1) w7[5] = n
	if (mod(floor(mask / 32), 2) == 1) w7[6] = 1 + nc
	if (mod(floor(mask / 64), 2) == 1) w7[7] = (fam == 3 ? ncut + 1 : M + 1)
	if (mod(floor(mask / 128), 2) == 1) w7[8] = 5
	RW = sum(w7)
	if (args() < 8) {
		usenet = (fam != 3)
		thr = 0
	}
	res = N.call(sprintf("20 %f %f %f %f %f %f %f %f %s", N.L, nsim, seed, threads, mask, M, ncut, usenet, strofreal(thr, "%20.15g")), (nsim + 1) * RW)
	N.close()
	if (hasmissing(res)) {
		errprintf("nwlsm: the simulation returned missing values\n")
		exit(498)
	}
	out = colshape(res, RW)
	grp = ("deg", "odeg", "esp", "dsp", "dist", "model", "val", "amen")
	if (dir) grp[1] = "ideg"
	off = 0
	for (g = 1; g <= 8; g++) {
		w = w7[g]
		if (w == 0) continue
		ob = out[1, (off + 1)..(off + w)]
		Sm = out[2..(nsim + 1), (off + 1)..(off + w)]
		st_matrix(nm + "_" + grp[g], lsm_gofsum(ob, Sm))
		if (g != 6 & g != 8) {
			Q = Sm :/ (rowsum(Sm) :+ (rowsum(Sm) :== 0))
			ob = ob / max((sum(ob), 1))
			Q = Q'
			Q = ob', rowmin(Q), J(w, 1, .), J(w, 1, .), J(w, 1, .), rowmax(Q)
			for (k = 1; k <= w; k++) {
				srt = sort(Sm[., k] :/ (rowsum(Sm) :+ (rowsum(Sm) :== 0)), 1)
				Q[k, 3] = srt[max((1, ceil(0.25 * nsim)))]
				Q[k, 4] = srt[max((1, ceil(0.5 * nsim)))]
				Q[k, 5] = srt[max((1, ceil(0.75 * nsim)))]
			}
			st_matrix(nm + "_q_" + grp[g], Q)
		}
		off = off + w
	}
	st_numscalar(nm + "_nsim", nsim)
}

// Posterior predictive check of the expected values: observed dyads (undirected: each once) sorted by the posterior mean prediction and cut into
// G groups of about equal size: (dyads, mean predicted, mean observed) per group in tn; summary in sn: (dyads, Brier score or RMSE, AUC or correlation,
// mean log loss or mean absolute error).
void LsmPPCheck(real scalar G, string scalar tn, string scalar sn)
{
	external __nwlsm_P, __nwlsm_gY, __nwlsm_gm
	real matrix Y, P
	real colvector yv, pv, ord, r1, r0
	real scalar n, dir, fam, i, j, g, lo, hi, m, ng, auc, n1, n0, t, br
	real matrix T

	Y = __nwlsm_gY
	P = __nwlsm_P
	n = rows(Y)
	dir = __nwlsm_gm[1]
	fam = __nwlsm_gm[7]
	yv = J(0, 1, .)
	pv = J(0, 1, .)
	for (i = 1; i <= n; i++) for (j = 1; j <= n; j++) {
		if (i == j | (!dir & j < i) | Y[i, j] >= .) continue
		yv = yv \ Y[i, j]
		pv = pv \ P[i, j]
	}
	m = rows(yv)
	ord = order(pv, 1)
	yv = yv[ord]
	pv = pv[ord]
	ng = min((G, m))
	T = J(ng, 3, .)
	for (g = 1; g <= ng; g++) {
		lo = floor((g - 1) * m / ng) + 1
		hi = floor(g * m / ng)
		T[g, .] = (hi - lo + 1, mean(pv[lo..hi]), mean(yv[lo..hi]))
	}
	st_matrix(tn, T)
	if (fam == 0) {
		br = mean((yv - pv) :^ 2)
		// AUC by ranks (ties get mid ranks)
		r1 = J(m, 1, .)
		i = 1
		while (i <= m) {
			j = i
			while (j < m) {
				if (pv[j + 1] != pv[i]) break
				j++
			}
			r1[i..j] = J(j - i + 1, 1, (i + j) / 2)
			i = j + 1
		}
		n1 = sum(yv :== 1)
		n0 = m - n1
		auc = .
		if (n1 > 0 & n0 > 0) auc = (sum(select(r1, yv :== 1)) - n1 * (n1 + 1) / 2) / (n1 * n0)
		st_matrix(sn, (m, br, auc, -mean(yv :* ln(pv :+ (pv :== 0) * 1e-300) + (1 :- yv) :* ln(1 :- pv :+ (pv :== 1) * 1e-300))))
	}
	else {
		auc = .
		if (variance(yv)[1, 1] > 0 & variance(pv)[1, 1] > 0) auc = correlation((yv, pv))[1, 2]
		st_matrix(sn, (m, sqrt(mean((yv - pv) :^ 2)), auc, mean(abs(yv - pv))))
	}
}

// the draws of the coefficients, the log likelihood and the variance parameters (columns in the order of the rows of estat mcmcdiag), chains one after the other
real matrix LsmTraceMat(real rowvector act)
{
	external __nwlsm_beta, __nwlsm_llk, __nwlsm_s2, __nwlsm_ev, __nwlsm_disp, __nwlsm_fam, __nwlsm_ob, __nwlsm_os2
	real matrix M
	real scalar t

	M = (__nwlsm_beta, __nwlsm_ob, __nwlsm_llk, __nwlsm_s2)
	for (t = 1; t <= 3; t++) if (act[t]) M = (M, __nwlsm_ev[., t])
	if (__nwlsm_fam == 3) M = (M, __nwlsm_disp)
	if (cols(__nwlsm_os2) > 0) M = (M, __nwlsm_os2)
	return(M)
}

// test helper: the plugin's log likelihood and log prior of Z at (beta, Z, s2), and its incremental log-likelihood change
// if actor i moves to znew. Returns (loglik, logprior_Z, dll, dll_effect), the last for the effect of type t (0 = none) of actor i
// changing by delta. E: n x 3 start values of the effects; opt as for LsmFit.
real rowvector LsmCheck(real matrix y, real scalar dir, real matrix X, real scalar d, real rowvector beta, real matrix Z,
	real scalar s2, real scalar i, real rowvector znew, real rowvector opt, real matrix E, real scalar t, real scalar delta, | real rowvector fm, real matrix tr)
{
	class LsmNat scalar N
	real colvector r1, r2, r3
	real rowvector prior, pvar
	real matrix EPrior
	real scalar n

	n = rows(y)
	pvar = lsm_priorvar(X, n, dir, 9)
	prior = (1, 1, s2)
	EPrior = (opt[5], opt[6], opt[5] \ opt[7], opt[8], opt[7] \ opt[9], opt[10], opt[9])
	N.open()
	if (args() < 14) fm = (0, 0, 0, 0)
	if (args() < 15) tr = J(0, 0, .)
	N.setup(y, dir, X, d, prior, pvar, beta, Z, opt[1..4], EPrior, E, J(1, 5, 0), fm, tr)
	r1 = N.call(sprintf("1 %f", N.L), 2)
	r2 = N.call(sprintf("2 %f %f ", N.L, i) + invtokens(strofreal(znew, "%20.15g")), 1)
	r3 = 0
	if (t > 0) r3 = N.call(sprintf("3 %f %f %f %s", N.L, t - 1, i, strofreal(delta, "%20.15g")), 1)
	N.close()
	return((r1', r2, r3))
}

// test helper (influence model): outcome log likelihood at the state, the weighted means m_k, then the change of the outcome log likelihood
// when actor i moves to znew by the incremental update, by full recomputation of the moved state, and by the plugin's state after the move
real rowvector LsmCheckInfl(real matrix y, real scalar dir, real matrix X, real scalar d, real rowvector beta, real matrix Z, real scalar s2,
	real matrix io, real rowvector isv, real scalar i, real rowvector znew)
{
	class LsmNat scalar N
	real colvector r1, r2
	real rowvector pvar
	real matrix EPrior
	real scalar n

	n = rows(y)
	pvar = lsm_priorvar(X, n, dir, 9)
	EPrior = (1, 3, 1 \ 1, 3, 1 \ 1, 3, 1)
	N.open()
	N.setup(y, dir, X, d, (1, 1, s2), pvar, beta, Z, (0, 0, 0, 0), EPrior, J(n, 3, 0), J(1, 5, 0), (0, 0, 0, 0), J(0, 0, .), io, isv)
	r1 = N.call(sprintf("5 %f", N.L), n + 1)
	r2 = N.call(sprintf("6 %f %f ", N.L, i) + invtokens(strofreal(znew, "%20.15g")), 3)
	N.close()
	return((r1', r2'))
}

// test helper: objective of the MKL optimisation at the state (target = 0.9 for a tie, 0.15 for none), the analytic gradient and a
// central-difference gradient. Returns (f, analytic' , numeric') as a row vector.
real rowvector LsmCheckMKL(real matrix y, real scalar dir, real matrix X, real scalar d, real rowvector beta, real matrix Z,
	real rowvector opt, real matrix E, | real rowvector fm, real matrix tr)
{
	class LsmNat scalar N
	real colvector r
	real rowvector prior, pvar
	real matrix EPrior
	real scalar n, P

	n = rows(y)
	pvar = lsm_priorvar(X, n, dir, 9)
	prior = (1, 1, 1)
	EPrior = (opt[5], opt[6], opt[5] \ opt[7], opt[8], opt[7] \ opt[9], opt[10], opt[9])
	P = n * d + cols(beta) + n * (opt[1] + opt[2] + opt[3])
	N.open()
	if (args() < 9) fm = (0, 0, 0, 0)
	if (args() < 10) tr = J(0, 0, .)
	N.setup(y, dir, X, d, prior, pvar, beta, Z, opt[1..4], EPrior, E, J(1, 5, 0), fm, tr)
	r = N.call(sprintf("4 %f", N.L), 1 + 2 * P)
	N.close()
	return(r')
}

// plot data for nwlsmplot: node rows (x, y, colour group, weight, label) and edge rows (x1, y1, x2, y2) kept in externals until LsmPlotStore()
void LsmPlotPrep(string scalar Aname, string scalar Zname, real scalar d1, real scalar d2, real scalar dir, string scalar color, string scalar clsmat,
	string scalar sizevar, string scalar sizemat, string scalar label, real scalar edges, | real scalar arrows)
{
	real matrix A, Z, ed, pd
	real colvector w, cg
	real scalar n, i, j, gap, len, f
	string colvector lb
	external __nwlsm_pd, __nwlsm_ed, __nwlsm_lb

	A = st_matrix(Aname)
	Z = st_matrix(Zname)
	n = rows(Z)
	w = J(n, 1, 1)
	if (sizevar != "") w = st_data(., sizevar)
	if (sizemat != "") w = st_matrix(sizemat)[., 1]
	if (sizevar != "" | sizemat != "") {
		// marker area proportional to a positive weight: shift to a positive range
		w = w :- min(w)
		w = w :+ 0.15 * max((max(w), 1e-6)) :+ 1e-6
	}
	cg = J(n, 1, 1)
	if (color != "") cg = st_data(., color)
	if (clsmat != "") cg = st_matrix(clsmat)[., 1]
	lb = J(n, 1, "")
	if (label != "") lb = st_sdata(., label)
	pd = (Z[., d1], Z[., d2], cg, w)
	ed = J(0, 4, .)
	if (args() < 12) arrows = 0
	// arrows end at the border of the marker: shortened by 2.5 per cent of the larger range of the two axes
	gap = arrows ? 0.025 * max((max(Z[., d1]) - min(Z[., d1]), max(Z[., d2]) - min(Z[., d2]))) : 0
	if (edges) {
		for (i = 1; i <= n; i++) for (j = 1; j <= n; j++) {
			if (i == j) continue
			if (!dir & j < i) continue
			if (A[i, j] < . & A[i, j] != 0) {
				len = sqrt((Z[j, d1] - Z[i, d1])^2 + (Z[j, d2] - Z[i, d2])^2)
				f = (gap > 0 & len > 2 * gap) ? (len - gap) / len : 1
				ed = ed \ (Z[i, d1], Z[i, d2], Z[i, d1] + f * (Z[j, d1] - Z[i, d1]), Z[i, d2] + f * (Z[j, d2] - Z[i, d2]))
			}
		}
	}
	__nwlsm_pd = pd
	__nwlsm_ed = ed
	__nwlsm_lb = lb
}

void LsmPlotStore()
{
	real scalar n, m
	external __nwlsm_pd, __nwlsm_ed, __nwlsm_lb

	n = rows(__nwlsm_pd)
	m = rows(__nwlsm_ed)
	st_store((1::n), ("x", "y", "cg", "w"), __nwlsm_pd)
	st_sstore((1::n), "lb", __nwlsm_lb)
	if (m > 0) st_store((n + 1::n + m), ("ex1", "ey1", "ex2", "ey2"), __nwlsm_ed)
}

// cloud of posterior draws for nwlsmplot, draws(#): the draws kept by the last fit (Mata external), centred (not for bilinear fits) and rotated or reflected to the
// minimum Kullback-Leibler positions as in LsmFit; # evenly spaced draws are kept. Returns the number of draws, or -1 when the draws in memory are not those of
// the fit in e() (the mean of the aligned draws must equal e(Zmean)), 0 when no draws are in memory.
real scalar LsmPlotDraws(string scalar Zname, string scalar Zmname, real scalar d1, real scalar d2, real scalar nuse, real scalar bil)
{
	real matrix Zr, Zm, Zi, Za, out
	real scalar S, n, d, it, k
	real colvector idx
	external __nwlsm_Z, __nwlsm_pdr

	Zr = st_matrix(Zname)
	Zm = st_matrix(Zmname)
	n = rows(Zr)
	d = cols(Zr)
	S = rows(__nwlsm_Z)
	if (S == 0) return(0)
	if (cols(__nwlsm_Z) != n * d) return(-1)
	Za = J(n, d, 0)
	idx = (nuse >= S ? (1::S) : round(1 :+ (0::(nuse - 1)) :* ((S - 1) / max((nuse - 1, 1)))))
	out = J(0, 3, .)
	k = 1
	for (it = 1; it <= S; it++) {
		Zi = colshape(__nwlsm_Z[it, .], d)
		if (!bil) Zi = Zi :- mean(Zi)
		Zi = Zi * lsm_procR(Zi, Zr)
		Za = Za + Zi
		if (k <= rows(idx)) if (idx[k] == it) {
			out = out \ (Zi[., d1], Zi[., d2], (1::n))
			k++
			// the same draw may be asked for twice when # is close to the number of draws
			while (k <= rows(idx)) {
				if (idx[k] != it) break
				k++
			}
		}
	}
	Za = Za / S
	if (max(abs(Za - Zm)) > 1e-6) return(-1)
	__nwlsm_pdr = out
	return(rows(out) / n)
}

void LsmPlotDrawStore(real scalar first)
{
	external __nwlsm_pdr

	st_store((first::first + rows(__nwlsm_pdr) - 1), ("dx", "dy", "da"), __nwlsm_pdr)
}

// ---- BIC of the latent position model as latentnet's bic.ergmm (latentnet 2.12.0) ----
// log-likelihood of the Bernoulli tie model at the maximum over the coefficients for fixed positions and effects (Newton with step halving);
// y: n x n, X: stacked covariates (n nc x n), off: n x n offset (minus the distance plus the effects). Returns (lpY, beta).
real rowvector lsm_condmle(real matrix y, real scalar dir, real matrix X, real matrix off)
{
	real scalar n, nc, K, i, j, m, k, it, ll, ll1, st, ok
	real colvector yv, ov, eta, p, beta, g, nb, ho
	real matrix Xd, H

	n = rows(y)
	nc = rows(X) / n
	K = nc + 1
	yv = J(0, 1, .)
	ov = J(0, 1, .)
	Xd = J(0, K, .)
	for (i = 1; i <= n; i++) for (j = 1; j <= n; j++) {
		if (i == j | (!dir & j < i) | y[i, j] >= .) continue
		yv = yv \ y[i, j]
		ov = ov \ off[i, j]
		Xd = Xd \ (1, (nc > 0 ? X[i :+ n * (0..(nc - 1)), j]' : J(1, 0, .)))
	}
	m = rows(yv)
	beta = J(K, 1, 0)
	eta = ov
	ll = sum(yv :* eta - (eta :* (eta :> 0) + ln(1 :+ exp(-abs(eta)))))
	for (it = 1; it <= 100; it++) {
		p = 1 :/ (1 :+ exp(-eta))
		g = cross(Xd, yv - p)
		H = cross(Xd, p :* (1 :- p), Xd)
		ho = cholinv(H + 1e-12 * I(K)) * g
		st = 1
		ok = 0
		for (k = 1; k <= 30; k++) {
			nb = beta + st * ho
			eta = ov + Xd * nb
			ll1 = sum(yv :* eta - (eta :* (eta :> 0) + ln(1 :+ exp(-abs(eta)))))
			if (ll1 >= ll - 1e-12) {
				ok = 1
				break
			}
			st = st / 2
		}
		if (!ok) break
		beta = nb
		if (abs(ll1 - ll) < 1e-12 * (1 + abs(ll))) {
			ll = ll1
			break
		}
		ll = ll1
	}
	return((ll, beta'))
}

// log-likelihood at the maximum over the coefficients (and the dispersion of the normal family) for fixed positions and effects, for the families
// Bernoulli (fam 0), Poisson (1), binomial (2, trials T) and normal (3); y: n x n, X: stacked covariates (n nc x n), off: n x n offset.
// Returns (lpY, beta, [dispersion]). Newton with step halving as lsm_condmle(); normal: least squares and the maximum likelihood variance.
real rowvector lsm_condmle_fam(real matrix y, real scalar dir, real matrix X, real matrix off, real scalar fam, real matrix T)
{
	real scalar n, nc, K, i, j, m, k, it, ll, ll1, st, ok, s2
	real colvector yv, ov, tv, eta, p, beta, g, nb, ho, mu, w
	real matrix Xd, H

	if (fam == 0) return(lsm_condmle(y, dir, X, off))
	n = rows(y)
	nc = rows(X) / n
	K = nc + 1
	yv = J(0, 1, .)
	ov = J(0, 1, .)
	tv = J(0, 1, .)
	Xd = J(0, K, .)
	for (i = 1; i <= n; i++) for (j = 1; j <= n; j++) {
		if (i == j | (!dir & j < i) | y[i, j] >= .) continue
		yv = yv \ y[i, j]
		ov = ov \ off[i, j]
		if (fam == 2) tv = tv \ T[i, j]
		Xd = Xd \ (1, (nc > 0 ? X[i :+ n * (0..(nc - 1)), j]' : J(1, 0, .)))
	}
	m = rows(yv)
	if (fam == 3) {
		beta = cholinv(cross(Xd, Xd) + 1e-12 * I(K)) * cross(Xd, yv - ov)
		mu = ov + Xd * beta
		s2 = sum((yv - mu) :^ 2) / m
		ll = -0.5 * m * (ln(2 * pi() * s2) + 1)
		return((ll, beta', s2))
	}
	beta = J(K, 1, 0)
	eta = ov
	if (fam == 1) ll = sum(yv :* eta - exp(eta) - lngamma(yv :+ 1))
	else ll = sum(lngamma(tv :+ 1) - lngamma(yv :+ 1) - lngamma(tv - yv :+ 1) + yv :* eta - tv :* (eta :* (eta :> 0) + ln(1 :+ exp(-abs(eta)))))
	for (it = 1; it <= 200; it++) {
		if (fam == 1) {
			mu = exp(eta)
			g = cross(Xd, yv - mu)
			w = mu
		}
		else {
			p = 1 :/ (1 :+ exp(-eta))
			g = cross(Xd, yv - tv :* p)
			w = tv :* p :* (1 :- p)
		}
		H = cross(Xd, w, Xd)
		ho = cholinv(H + 1e-12 * I(K)) * g
		st = 1
		ok = 0
		for (k = 1; k <= 40; k++) {
			nb = beta + st * ho
			eta = ov + Xd * nb
			if (fam == 1) ll1 = sum(yv :* eta - exp(eta) - lngamma(yv :+ 1))
			else ll1 = sum(lngamma(tv :+ 1) - lngamma(yv :+ 1) - lngamma(tv - yv :+ 1) + yv :* eta - tv :* (eta :* (eta :> 0) + ln(1 :+ exp(-abs(eta)))))
			if (ll1 >= ll - 1e-12) {
				ok = 1
				break
			}
			st = st / 2
		}
		if (!ok) break
		beta = nb
		if (abs(ll1 - ll) < 1e-12 * (1 + abs(ll))) {
			ll = ll1
			break
		}
		ll = ll1
	}
	return((ll, beta'))
}

// ---- k-fold cross-validation of held-out dyads (nwlsmselect, cv()) ----
// area under the ROC curve of the scores p for the binary outcomes y (mid-ranks for ties); missing if there is no tie or no non-tie
real scalar lsm_auc(real colvector p, real colvector y)
{
	real scalar m, i, j, n1, n0, sr
	real colvector o, rk, ps

	m = rows(p)
	n1 = sum(y :== 1)
	n0 = m - n1
	if (n1 == 0 | n0 == 0) return(.)
	o = order(p, 1)
	ps = p[o]
	rk = J(m, 1, .)
	i = 1
	while (i <= m) {
		j = i
		while (j < m) {
			if (ps[j + 1] != ps[i]) break
			j++
		}
		rk[i..j] = J(j - i + 1, 1, (i + j) / 2)
		i = j + 1
	}
	sr = sum(rk[invorder(o)] :* (y :== 1))
	return((sr - n1 * (n1 + 1) / 2) / (n1 * n0))
}

// the matrix A of the network (missing diagonal ok) is stored; every observed dyad (undirected: pair) gets a random fold 1..K
void LsmCvSetup(string scalar mname, real scalar dir, real scalar K, real scalar seed)
{
	external __nwlsm_cvA, __nwlsm_cvF, __nwlsm_cvP
	real scalar n, i, j, m, k
	real matrix idx
	real colvector u, o, fold
	transmorphic rs

	__nwlsm_cvA = st_matrix(mname)
	n = rows(__nwlsm_cvA)
	idx = J(0, 2, .)
	for (i = 1; i <= n; i++) for (j = 1; j <= n; j++) {
		if (i == j | (!dir & j < i) | __nwlsm_cvA[i, j] >= .) continue
		idx = idx \ (i, j)
	}
	m = rows(idx)
	rs = rngstate()
	rseed(seed)
	u = runiform(m, 1)
	rngstate(rs)
	o = order(u, 1)
	fold = J(m, 1, .)
	fold[o] = mod((1::m) :- 1, K) :+ 1
	__nwlsm_cvF = J(n, n, 0)
	for (k = 1; k <= m; k++) {
		__nwlsm_cvF[idx[k, 1], idx[k, 2]] = fold[k]
		if (!dir) __nwlsm_cvF[idx[k, 2], idx[k, 1]] = fold[k]
	}
	__nwlsm_cvP = J(n, n, .)
}

// the matrix of the network without the dyads of fold f (missing instead), copied to the Stata matrix mname
void LsmCvHide(real scalar f, string scalar mname)
{
	external __nwlsm_cvA, __nwlsm_cvF
	real matrix B

	B = __nwlsm_cvA
	B = B :/ (__nwlsm_cvF :!= f)
	st_matrix(mname, B)
}

// the predictions of the fit (Stata matrix mname, the posterior mean P) for the dyads of fold f
void LsmCvStore(real scalar f, string scalar mname)
{
	external __nwlsm_cvF, __nwlsm_cvP
	real matrix P

	P = st_matrix(mname)
	__nwlsm_cvP = editmissing(__nwlsm_cvP, 0) :* (__nwlsm_cvF :!= f) :+ P :* (__nwlsm_cvF :== f)
}

// score of all held-out dyads: binary (fam 0): AUC, mean log loss, Brier score; valued: RMSE, correlation, MAE; and the number of dyads
real rowvector LsmCvMetrics(real scalar fam, real scalar dir)
{
	external __nwlsm_cvA, __nwlsm_cvF, __nwlsm_cvP
	real colvector y, p
	real matrix M
	real scalar eps

	M = (dir ? (__nwlsm_cvF :> 0) : (uppertriangle(__nwlsm_cvF, 0) :> 0))
	y = select(vec(__nwlsm_cvA), vec(M))
	p = select(vec(__nwlsm_cvP), vec(M))
	if (fam == 0) {
		eps = 1e-12
		p = rowmin((rowmax((p, J(rows(p), 1, eps))), J(rows(p), 1, 1 - eps)))
		return((lsm_auc(p, y), -mean(y :* ln(p) + (1 :- y) :* ln(1 :- p)), mean((y - p) :^ 2), rows(y)))
	}
	return((sqrt(mean((y - p) :^ 2)), (sum((y :- mean(y)) :^ 2) > 0 & sum((p :- mean(p)) :^ 2) > 0 ? correlation((y, p))[1, 2] : .), mean(abs(y - p)), rows(y)))
}

// k-means (Lloyd, nstart random starts from data points); returns the cluster of every row, the centres, the within sums of squares
void lsm_kmeans(real matrix Z, real scalar G, real scalar nstart, real colvector cl, real matrix C, real colvector wss)
{
	real scalar n, d, s, it, g, best, i
	real colvector cl0, cl1, wss1, idx, w
	real matrix C1, DM

	n = rows(Z)
	d = cols(Z)
	best = .
	for (s = 1; s <= nstart; s++) {
		idx = order(runiform(n, 1), 1)[1::G]
		C1 = Z[idx, .]
		cl1 = J(n, 1, 0)
		for (it = 1; it <= 100; it++) {
			DM = J(n, G, 0)
			for (g = 1; g <= G; g++) DM[., g] = rowsum((Z :- C1[g, .]) :^ 2)
			cl0 = cl1
			cl1 = J(n, 1, .)
			for (i = 1; i <= n; i++) {
				minindex(DM[i, .], 1, w, idx)
				cl1[i] = w[1]
			}
			if (all(cl1 :== cl0)) break
			for (g = 1; g <= G; g++) if (any(cl1 :== g)) C1[g, .] = mean(select(Z, cl1 :== g))
		}
		wss1 = J(G, 1, 0)
		for (g = 1; g <= G; g++) wss1[g] = sum((select(Z, cl1 :== g) :- C1[g, .]) :^ 2)
		if (best >= . | sum(wss1) < best) {
			best = sum(wss1)
			cl = cl1
			C = C1
			wss = wss1
		}
	}
}

// EM for a mixture of G spherical normals with their own variances (latentnet's mbc.VII.EM); returns the log likelihood (missing if the fit failed)
real scalar lsm_em_vii(real matrix Z, real scalar G)
{
	real scalar n, d, att, it, g, dm, llk, tol, ok
	real colvector pK, v, cl, wss, sz, tot, pK1, v1
	real matrix mu, pz, lg, mu1
	transmorphic rs

	n = rows(Z)
	d = cols(Z)
	tol = sqrt(epsilon(1))
	rs = rngstate()
	rseed(20261119)
	llk = .
	for (att = 1; att <= 15; att++) {
		if (G > 1) {
			lsm_kmeans(Z, G, 15, cl, mu, wss)
			sz = J(G, 1, 0)
			for (g = 1; g <= G; g++) sz[g] = sum(cl :== g)
			pK = sz / n
			v = wss :/ (sz + (sz :== 0))
			for (g = 1; g <= G; g++) if (v[g] <= tol) v[g] = sum((Z :- mean(Z)) :^ 2) / (n - d)
		}
		else {
			mu = mean(Z)
			pK = 1
			v = sum((Z :- mean(Z)) :^ 2) / (n - d)
		}
		ok = 1
		for (it = 1; it <= 200; it++) {
			lg = J(n, G, .)
			for (g = 1; g <= G; g++) lg[., g] = ln(pK[g] + (pK[g] == 0) * 1e-300) :- 0.5 * d * ln(2 * pi() * v[g]) :- rowsum((Z :- mu[g, .]) :^ 2) / (2 * v[g])
			tot = rowmax(lg)
			pz = exp(lg :- tot)
			pz = pz :/ rowsum(pz)
			pK1 = mean(pz)'
			mu1 = J(G, d, 0)
			v1 = J(G, 1, 0)
			for (g = 1; g <= G; g++) {
				mu1[g, .] = colsum(pz[., g] :* Z) / sum(pz[., g])
				v1[g] = sum(pz[., g] :* rowsum((Z :- mu1[g, .]) :^ 2) / d) / sum(pz[., g])
			}
			if (hasmissing(mu1) | hasmissing(v1) | min(v1) <= 0) {
				ok = 0
				break
			}
			dm = max((mean(abs(pK1 - pK)) / mean(abs(pK)), mean(abs(vec(mu1 - mu))) / max((mean(abs(vec(mu))), 1e-300)), mean(abs(v1 - v)) / mean(abs(v))))
			pK = pK1
			mu = mu1
			v = v1
			if (dm < tol) break
		}
		if (!ok) continue
		if (max(v) / min(v) > 1 / sqrt(epsilon(1))) continue
		lg = J(n, G, .)
		for (g = 1; g <= G; g++) lg[., g] = ln(pK[g]) :- 0.5 * d * ln(2 * pi() * v[g]) :- rowsum((Z :- mu[g, .]) :^ 2) / (2 * v[g])
		tot = rowmax(lg)
		llk = sum(tot + ln(rowsum(exp(lg :- tot))))
		break
	}
	rngstate(rs)
	return(llk)
}

// BIC components of latentnet for the positions Z (n x d), effects E (n x 3: sender, receiver, sociality), G clusters (0: none), eff the effective
// number of observations; returns (Y, Z, sender, receiver, sociality, overall, p, lpY, G used)
real rowvector LsmBic(real matrix y, real scalar dir, real matrix X, real matrix Z, real matrix E, real rowvector act, real scalar G, real scalar eff)
{
	return(LsmBicG(y, dir, X, Z, E, act, G, eff, 0, 0, J(0, 0, .)))
}

// the same for the families (fam 0 to 3, trials T) and the bilinear model (bil = 1: the offset is the inner product z_i'z_j, not minus the distance)
real rowvector LsmBicG(real matrix y, real scalar dir, real matrix X, real matrix Z, real matrix E, real rowvector act, real scalar G, real scalar eff, real scalar fam, real scalar bil, real matrix T)
{
	real scalar n, d, i, j, p, lpY, Gs, llk, s2, bY, bZ, t
	real matrix off
	real rowvector out, r

	n = rows(y)
	d = cols(Z)
	off = J(n, n, 0)
	for (i = 1; i <= n; i++) for (j = 1; j <= n; j++) {
		if (i == j) continue
		off[i, j] = (bil == 1 ? sum(Z[i, .] :* Z[j, .]) : (bil == 2 ? -sum((Z[i, .] - Z[j, .]) :^ 2) : -sqrt(sum((Z[i, .] - Z[j, .]) :^ 2))))
		if (act[1]) off[i, j] = off[i, j] + E[i, 1]
		if (act[2]) off[i, j] = off[i, j] + E[j, 2]
		if (act[3]) off[i, j] = off[i, j] + E[i, 3] + E[j, 3]
	}
	r = lsm_condmle_fam(y, dir, X, off, fam, T)
	lpY = r[1]
	p = cols(r) - 1 - (fam == 3)
	bY = -2 * lpY + p * ln(eff)
	Gs = G
	if (G > 0) {
		llk = .
		while (llk >= . & Gs > 0) {
			llk = lsm_em_vii(Z, Gs)
			if (llk >= .) Gs--
		}
		if (Gs < G) errprintf("nwlsm: bad clustering, treating %g clusters as empty\n", G - Gs)
		bZ = -2 * llk + (Gs - 1 + d * Gs + Gs) * ln(n)
	}
	else {
		s2 = sum(Z :^ 2) / n
		bZ = n * d * ln(2 * pi() * s2) + n + ln(n * d)
	}
	out = (bY, bZ, 0, 0, 0)
	for (t = 1; t <= 3; t++) if (act[t]) {
		s2 = sum(E[., t] :^ 2) / n
		out[2 + t] = n * (ln(2 * pi() * s2) + 1) + ln(n)
	}
	return((out, sum(out), p, lpY, Gs))
}

// BIC of the last fit (positions: the MKL positions; effects E: n x 3 as e(mkl_effects)); eff: effective number of observations (0: the number of ties)
real rowvector LsmBicFit(real matrix E, real scalar G, real scalar eff)
{
	external __nwlsm_gY, __nwlsm_gX, __nwlsm_gT, __nwlsm_gm, __nwlsm_MZ
	real matrix y, A
	real scalar dir, n, fam

	y = __nwlsm_gY
	n = rows(y)
	dir = __nwlsm_gm[1]
	fam = __nwlsm_gm[7]
	if (eff <= 0) {
		A = (fam == 0 ? (y :== 1) : ((y :!= 0) :* (y :< .))) :* (J(n, n, 1) - I(n))
		eff = (dir ? sum(A) : sum(lowertriangle(A, 0)))
	}
	return((LsmBicG(y, dir, __nwlsm_gX, __nwlsm_MZ, E, __nwlsm_gm[3..5], G, eff, fam, __nwlsm_gm[6], __nwlsm_gT), eff))
}

// WAIC and DIC of the last fit from the stored draws (nsim draws, evenly spaced). Returns (lppd, p_waic, waic, dic, p_dic, number of dyads, draws used).
// WAIC = -2 (lppd - p_waic) with the log pointwise predictive density of the observed dyads (undirected: each tie once) and the posterior variance of the log likelihood
// as penalty (Gelman, Hwang and Vehtari 2014). DIC = mean deviance + p_dic, p_dic = var(deviance) / 2 (Gelman et al. 2004), which does not need posterior mean positions.
real rowvector LsmWaic(real scalar nsim)
{
	external __nwlsm_beta, __nwlsm_Z, __nwlsm_E, __nwlsm_disp, __nwlsm_gY, __nwlsm_gX, __nwlsm_gT, __nwlsm_gm
	real matrix y, X, tr, LL, off
	real colvector idx, tot, ll1, mx, lse
	real scalar lp, n, nc, d, dir, fam, S, s, i, j, m, k, bil, eta, sg, dist, T, y0, dd, ns
	real rowvector act, bt, z, zj, rowoff

	lp = lsm_hasloops()
	y = __nwlsm_gY
	X = __nwlsm_gX
	tr = __nwlsm_gT
	n = rows(y)
	nc = rows(X) / n
	d = __nwlsm_gm[2]
	dir = __nwlsm_gm[1]
	act = __nwlsm_gm[3..5]
	bil = __nwlsm_gm[6]
	fam = __nwlsm_gm[7]
	S = rows(__nwlsm_beta)
	ns = (nsim > S | nsim < 2 ? S : nsim)
	idx = round(1 :+ (0..(ns - 1))' * (S - 1) / (ns - 1))
	// observed dyads
	m = 0
	for (i = 1; i <= n; i++) for (j = 1; j <= n; j++) {
		if ((i == j & !lp) | (!dir & j < i) | y[i, j] >= .) continue
		m++
	}
	LL = J(ns, m, .)
	for (s = 1; s <= ns; s++) {
		bt = __nwlsm_beta[idx[s], .]
		k = 0
		for (i = 1; i <= n; i++) for (j = 1; j <= n; j++) {
			if ((i == j & !lp) | (!dir & j < i) | y[i, j] >= .) continue
			k++
			z = __nwlsm_Z[idx[s], ((i - 1) * d + 1)..(i * d)]
			zj = __nwlsm_Z[idx[s], ((j - 1) * d + 1)..(j * d)]
			eta = bt[1] + (nc > 0 ? sum(bt[2..(nc + 1)] :* X[i :+ n * (0..(nc - 1)), j]') : 0)
			eta = eta + (bil == 1 ? sum(z :* zj) : (bil == 2 ? -sum((z - zj) :^ 2) : -sqrt(sum((z - zj) :^ 2))))
			if (act[1]) eta = eta + __nwlsm_E[idx[s], i]
			if (act[2]) eta = eta + __nwlsm_E[idx[s], n + j]
			if (act[3]) eta = eta + __nwlsm_E[idx[s], 2 * n + i] + __nwlsm_E[idx[s], 2 * n + j]
			y0 = y[i, j]
			if (fam == 0) LL[s, k] = (y0 == 1 ? eta : 0) - (eta > 0 ? eta + log1p(exp(-eta)) : log1p(exp(eta)))
			else if (fam == 1) LL[s, k] = y0 * eta - exp(eta) - lngamma(y0 + 1)
			else if (fam == 2) {
				T = tr[i, j]
				LL[s, k] = y0 * eta - T * (eta > 0 ? eta + log1p(exp(-eta)) : log1p(exp(eta))) + lngamma(T + 1) - lngamma(y0 + 1) - lngamma(T - y0 + 1)
			}
			else {
				dd = __nwlsm_disp[idx[s]]
				LL[s, k] = -0.5 * (y0 - eta) ^ 2 / dd - 0.5 * ln(dd) - 0.5 * ln(2 * pi())
			}
		}
	}
	mx = colmax(LL)'
	lse = J(m, 1, .)
	for (k = 1; k <= m; k++) lse[k] = mx[k] + ln(mean(exp(LL[., k] :- mx[k]))) 
	tot = rowsum(LL)
	real scalar lppd, pw, dbar, pd
	lppd = sum(lse)
	pw = 0
	for (k = 1; k <= m; k++) pw = pw + variance(LL[., k])
	dbar = -2 * mean(tot)
	pd = 2 * variance(tot)
	return((lppd, pw, -2 * (lppd - pw), dbar + pd, pd, m, ns))
}

// fills the missing off-diagonal cells of the Stata matrix yname with the cells of pname (or, with draw, Bernoulli draws with these probabilities); returns the number of dyads filled (undirected: each once)
real scalar lsm_impute(string scalar yname, string scalar pname, real scalar dir, real scalar draw)
{
	real matrix Y, P
	real scalar n, i, j, c, v

	Y = st_matrix(yname)
	P = st_matrix(pname)
	n = rows(Y)
	c = 0
	for (i = 1; i <= n; i++) for (j = (dir ? 1 : i + 1); j <= n; j++) {
		if (i == j | Y[i, j] < .) continue
		v = (draw ? (runiform(1, 1) < P[i, j]) : P[i, j])
		Y[i, j] = v
		if (!dir) Y[j, i] = v
		c++
	}
	st_matrix(yname, Y)
	return(c)
}

// maximum likelihood fit of the latent space model without priors: the coefficients and the positions that maximise the log likelihood of the observed dyads
// (BFGS from the classical scaling start; normal family: the dispersion is profiled out). Returns (beta, loglik, dispersion, iterations, converged); the positions
// (centred) in Z, the fitted expected values (n x n) in P.
// 1 when the last fit treats the dyads (i, i) as observations (the external __nwlsm_loops that nwlsm sets before every fit)
real scalar lsm_hasloops()
{
	external __nwlsm_loops
	return(length(__nwlsm_loops) == 1 ? (__nwlsm_loops == 1) : 0)
}

void lsm_mle_eval(real scalar todo, real rowvector th, real matrix y0, real scalar dir, real matrix X, real scalar d, real scalar fam, real matrix T, real scalar bil, real scalar ll, real rowvector g, real matrix H)
{
	real scalar n, nc, K, k, i, j, m, s2
	real matrix Z, Eta, Dm, R, W, M, S, G, Xk, Mu, y
	real colvector b

	y = y0
	n = rows(y)
	nc = rows(X) / n
	K = nc + 1
	b = th[1..K]'
	Z = colshape(th[(K + 1)..(K + n * d)], d)
	Eta = J(n, n, b[1])
	for (k = 1; k <= nc; k++) Eta = Eta + b[k + 1] * X[((k - 1) * n + 1)..(k * n), .]
	if (bil == 1) {
		Dm = J(n, n, 1)
		Eta = Eta + Z * Z'
	}
	else if (bil == 2) {
		Dm = rowsum(Z :^ 2) * J(1, n, 1) + J(n, 1, 1) * rowsum(Z :^ 2)' - 2 * Z * Z'
		Eta = Eta - Dm
	}
	else {
		Dm = sqrt(rowsum(Z :^ 2) * J(1, n, 1) + J(n, 1, 1) * rowsum(Z :^ 2)' - 2 * Z * Z')
		Eta = Eta - Dm
	}
	M = (y :< .) :* (J(n, n, 1) - (lsm_hasloops() ? J(n, n, 0) : I(n)))
	if (!dir) M = M :* (uppertriangle(J(n, n, 1), lsm_hasloops()) - (lsm_hasloops() ? J(n, n, 0) : I(n)))
	m = sum(M)
	y = editmissing(y, 0)
	if (fam == 0) {
		Mu = 1 :/ (1 :+ exp(-Eta))
		R = M :* (y - Mu)
		ll = sum(M :* (y :* Eta - (Eta :* (Eta :> 0) + ln(1 :+ exp(-abs(Eta))))))
	}
	else if (fam == 1) {
		Mu = exp(Eta)
		R = M :* (y - Mu)
		ll = sum(M :* (y :* Eta - Mu - lngamma(y :+ 1)))
	}
	else if (fam == 2) {
		Mu = T :/ (1 :+ exp(-Eta))
		R = M :* (y - Mu)
		ll = sum(M :* (y :* Eta - T :* (Eta :* (Eta :> 0) + ln(1 :+ exp(-abs(Eta)))) + lngamma(T :+ 1) - lngamma(y :+ 1) - lngamma(T - y :+ 1)))
	}
	else {
		Mu = Eta
		s2 = sum(M :* (y - Eta) :^ 2) / m
		R = M :* (y - Eta) / s2
		ll = -0.5 * m * (ln(2 * pi() * s2) + 1)
	}
	if (ll >= . | abs(ll) > 1e300 | hasmissing(R) | max(abs(R)) > 1e300) {
		ll = .
		return
	}
	if (todo >= 1) {
		g = J(1, K + n * d, 0)
		g[1] = sum(R)
		for (k = 1; k <= nc; k++) g[k + 1] = sum(R :* X[((k - 1) * n + 1)..(k * n), .])
		S = R + R'
		if (bil == 1) G = S * Z
		else if (bil == 2) G = -2 * (rowsum(S) * J(1, d, 1) :* Z - S * Z)
		else {
			W = S :/ (Dm + I(n))
			W = W - diag(diagonal(W))
			G = -(rowsum(W) * J(1, d, 1) :* Z - W * Z)
		}
		g[(K + 1)..(K + n * d)] = vec(G')'
	}
}

void LsmMle(real matrix y, real scalar dir, real matrix X, real scalar d, real scalar random, real scalar seed, real scalar fam, real matrix T, real scalar bil)
{
	external __nwlsm_mle, __nwlsm_mleZ, __nwlsm_mleP
	transmorphic S
	real matrix Z0, tr, Eta, Z
	real rowvector b0, th, thf
	real scalar n, nc, K, disp0, k, m, s2, ok, ll, rc
	real matrix M
	real rowvector gg

	n = rows(y)
	nc = rows(X) / n
	K = nc + 1
	tr = T
	disp0 = 1
	if (fam == 0) lsm_start(y, dir, X, d, random, seed, Z0, b0, bil)
	else lsm_vstart(y, dir, X, d, random, seed, Z0, b0, bil, fam, tr, disp0)
	th = b0, vec(Z0')'
	S = optimize_init()
	optimize_init_evaluator(S, &lsm_mle_eval())
	optimize_init_evaluatortype(S, "d1")
	optimize_init_technique(S, "bfgs")
	optimize_init_which(S, "max")
	optimize_init_params(S, th)
	optimize_init_argument(S, 1, y)
	optimize_init_argument(S, 2, dir)
	optimize_init_argument(S, 3, X)
	optimize_init_argument(S, 4, d)
	optimize_init_argument(S, 5, fam)
	optimize_init_argument(S, 6, tr)
	optimize_init_argument(S, 7, bil)
	optimize_init_conv_maxiter(S, 2000)
	optimize_init_tracelevel(S, "none")
	optimize_init_conv_warning(S, "off")
	rc = _optimize(S)
	thf = optimize_result_params(S)
	ll = optimize_result_value(S)
	// a line search that cannot improve any more (error 430) at a point with a vanishing gradient is the optimum to the precision of the arithmetic
	gg = optimize_result_gradient(S)
	ok = (rc == 0 & optimize_result_converged(S)) | (max(abs(gg)) < 1e-4 * max((1, abs(ll))))
	Z = colshape(thf[(K + 1)..(K + n * d)], d)
	Z = Z :- mean(Z)
	Eta = J(n, n, thf[1])
	for (k = 1; k <= nc; k++) Eta = Eta + thf[k + 1] * X[((k - 1) * n + 1)..(k * n), .]
	if (bil == 1) Eta = Eta + Z * Z'
	else if (bil == 2) Eta = Eta - (rowsum(Z :^ 2) * J(1, n, 1) + J(n, 1, 1) * rowsum(Z :^ 2)' - 2 * Z * Z')
	else Eta = Eta - sqrt(rowsum(Z :^ 2) * J(1, n, 1) + J(n, 1, 1) * rowsum(Z :^ 2)' - 2 * Z * Z' + 1e-300 * (J(n, n, 1)))
	M = (y :< .) :* (J(n, n, 1) - (lsm_hasloops() ? J(n, n, 0) : I(n)))
	if (!dir) M = M :* (uppertriangle(J(n, n, 1), lsm_hasloops()) - (lsm_hasloops() ? J(n, n, 0) : I(n)))
	m = sum(M)
	s2 = (fam == 3 ? sum(M :* (editmissing(y, 0) - Eta) :^ 2) / m : 0)
	__nwlsm_mle = (thf[1..K], ll, s2, optimize_result_iterations(S), ok)
	__nwlsm_mleZ = Z
	if (fam == 0) __nwlsm_mleP = 1 :/ (1 :+ exp(-Eta))
	else if (fam == 1) __nwlsm_mleP = exp(Eta)
	else if (fam == 2) __nwlsm_mleP = tr :/ (1 :+ exp(-Eta))
	else __nwlsm_mleP = Eta
}

// sample quantile (R's type 7) of a column vector
real scalar lsm_quantile(real colvector x, real scalar pr)
{
	real colvector sx
	real scalar h, f, lo, hi

	sx = sort(x, 1)
	h = (rows(sx) - 1) * pr + 1
	lo = floor(h)
	hi = min((lo + 1, rows(sx)))
	f = h - lo
	return(sx[lo] + f * (sx[hi] - sx[lo]))
}

// sample covariance of two column vectors
real scalar cov2(real colvector x, real colvector y)
{
	return(quadcross(x :- mean(x), y :- mean(y)) / (rows(x) - 1))
}

// average ranks of a column vector (missing stay missing)
real colvector lsm_rankavg(real colvector v)
{
	real colvector r, ok, o, sv
	real scalar m, i, j, k

	r = J(rows(v), 1, .)
	ok = selectindex(v :< .)
	if (rows(ok) == 0) return(r)
	sv = v[ok]
	o = order(sv, 1)
	m = rows(sv)
	i = 1
	while (i <= m) {
		j = i
		while (j < m) {
			if (sv[o[j + 1]] == sv[o[i]]) j++
			else break
		}
		for (k = i; k <= j; k++) r[ok[o[k]]] = (i + j) / 2
		i = j + 1
	}
	return(r)
}

// amen's zscores(): qnorm(rank / (1 + number of observed values))
real colvector lsm_zscores(real colvector v)
{
	return(invnormal(lsm_rankavg(v) :/ (1 + sum(v :< .))))
}

// nwame: the additive and multiplicative effects model of amen::ame / ame_rep (see native/ame.h). Y0: T networks of n x n stacked (missing = .), X: for every network p blocks of n x n (the intercept is the first block when hasint),
// fam: 0 nrm, 1 bin, 2 ord, 3 cbin, 4 frn, 5 rrl, 6 tob, 7 poisson; pr = (nu0, s20, asp, eta0, kappa0, g) with -1 for the amen defaults, sab0/suv0: 0 x 0 for the defaults.
// rep = 1: replicated networks (ame_rep priors and updates); sym = 1: symmetric network (the first npr covariates after the intercept are the row, the next npr the column covariates, averaged in the output).
// nm: the names of the Stata matrices to fill: draws (unused), APM, BPM, UVPM, YPM (T n x n), EZ-slot (Zend, T n x n), U, V, nsave, the data used, the ordinal values
void LsmAme(real matrix Y0, real matrix X, real scalar fam, real scalar R, real scalar rvar, real scalar cvar, real scalar dcor, real scalar nscan, real scalar burn,
	real scalar odens, real scalar seed, real colvector odmaxin, real rowvector pr, real scalar hasint, real matrix sab0in, real matrix suv0in, string rowvector nm,
	real scalar T, real scalar sym, real scalar rep, real scalar npr)
{
	external __nwame_dr
	class LsmNat scalar N
	real scalar n, p, i, j, k, l, t, ymx, K, g, nu0, s20, asp, eta0, kappa0, q, nsave, nout, ymode, ybar, mu, vscale, vdfmlt, dn, s2, rho, mx, mn, nexp, isn, peff
	real matrix Y, Yt, Z, Zt, XX, mX, iV0, V0, YL, YLt, E, Sab0, Suv0, ZA, PHAT, YB, Ep, Sab, Suv, U, V, DD, res2, Vt, ZZ, tmp, uYm, Yall, Zall, Xt, ODOBS, YLall, Dd
	real colvector odmax, odobs, o, v, a, b, beta, uY, blob, res, sv, ib, vd, ordr, rk, cnt
	real rowvector cm
	string scalar nme

	n = cols(Y0)
	if (rows(Y0) != n * T) _error(3200, "nwame: the networks must be n x n")
	p = rows(X) / (n * T)
	isn = (fam == 0 | fam == 6 | fam == 7)
	Yall = J(0, n, .)
	ODOBS = J(n, T, 0)
	for (t = 1; t <= T; t++) {
		Yt = Y0[((t - 1) * n + 1)..(t * n), .]
		for (i = 1; i <= n; i++) Yt[i, i] = .
		if (fam == 1 | fam == 3) Yt = (editmissing(Yt, 0) :> 0) :/ (Yt :< .)
		ODOBS[., t] = rowsum((editmissing(Yt, 0) :> 0) :* (Yt :< .))
		Yall = Yall \ Yt
	}
	odobs = vec(ODOBS)
	odmax = (rows(odmaxin) == n ? odmaxin : J(n, 1, max(ODOBS)))
	ymx = 0
	YLall = J(0, 1, .)
	K = 0
	uY = J(1, 1, 0)
	if (fam == 4 | fam == 5) {
		ymx = max(ODOBS)
		YLall = J(0, max((ymx, 1)), .)
		for (t = 1; t <= T; t++) {
			YLt = J(n, max((ymx, 1)), 0)
			for (i = 1; i <= n; i++) {
				v = Yall[(t - 1) * n + i, .]'
				ordr = selectindex((v :< .) :& (v :> 0))
				if (rows(ordr) > 0) {
					o = order((v[ordr], runiform(rows(ordr), 1)), (1, 2))
					rk = J(rows(ordr), 1, .)
					rk[o] = (1::rows(ordr))
					for (k = 1; k <= rows(ordr); k++) {
						Yall[(t - 1) * n + i, ordr[k]] = rk[k]
						YLt[i, rk[k]] = ordr[k]
					}
				}
			}
			YLall = YLall \ YLt
		}
	}
	if (fam == 2) {
		v = sort(select(vec(Yall), vec(Yall) :< .), 1)
		uY = v[1]
		for (k = 2; k <= rows(v); k++) if (v[k] != uY[rows(uY)]) uY = uY \ v[k]
		K = rows(uY)
		for (i = 1; i <= rows(Yall); i++) for (j = 1; j <= n; j++) {
			if (Yall[i, j] < .) {
				for (k = 1; k <= K; k++) if (uY[k] == Yall[i, j]) {
					Yall[i, j] = k
					break
				}
			}
		}
	}
	if (fam == 7) {
		if (any(select(vec(Yall), vec(Yall) :< .) :< 0) | any(select(vec(Yall), vec(Yall) :< .) :!= floor(select(vec(Yall), vec(Yall) :< .)))) _error(3200, "nwame: the Poisson family needs non-negative integer counts")
	}
	// priors
	nu0 = (pr[1] > 0 ? pr[1] : 1)
	s20 = (pr[2] > 0 ? pr[2] : 1)
	asp = (pr[3] >= 0 ? pr[3] : 1)
	q = 2 * R
	nexp = sum(Yall :< .)
	if (isn) {
		if (fam == 7) v = ln(select(vec(Yall), vec(Yall) :< .) :+ 1)
		else v = select(vec(Yall), vec(Yall) :< .)
		g = (pr[6] > 0 ? pr[6] : nexp * variance(v) * (fam == 6 ? 4 : 1))
		Sab0 = I(2)
		Suv0 = I(max((q, 1)))
		eta0 = 4
		kappa0 = 2 + q
	}
	else {
		ymode = .
		v = select(vec(Yall), vec(Yall) :< .)
		uYm = sort(v, 1)
		// the most frequent value (the first of equal frequencies)
		{
			real scalar bestc, c, tt
			bestc = 0
			tt = 1
			while (tt <= rows(uYm)) {
				c = 1
				while (tt + c <= rows(uYm)) {
					if (uYm[tt + c] == uYm[tt]) c++
					else break
				}
				if (c > bestc) {
					bestc = c
					ymode = uYm[tt]
				}
				tt = tt + c
			}
		}
		YB = (Yall :!= ymode) :/ (Yall :< .)
		ybar = mean(select(vec(YB), vec(YB) :< .))
		mu = invnormal(ybar)
		Ep = (YB :- ybar) :/ normalden(invnormal(ybar))
		for (t = 1; t <= T; t++) for (i = 1; i <= n; i++) Ep[(t - 1) * n + i, i] = 0
		a = J(n, 1, 0)
		b = J(n, 1, 0)
		for (i = 1; i <= n; i++) {
			v = vec(Ep[(i :+ n * (0::(T - 1))), .])
			a[i] = (any(v :< .) ? mean(select(v, v :< .)) : 0)
			v = vec(Ep[., i])
			b[i] = (any(v :< .) ? mean(select(v, v :< .)) : 0)
		}
		vscale = 0.5 * (variance(a) + variance(b))
		PHAT = normal(mu :+ a * J(1, n, 1) + J(n, 1, 1) * b')
		vdfmlt = 0.25 / mean(vec(PHAT :* (1 :- PHAT)))
		Sab0 = (rows(sab0in) == 2 ? sab0in : I(2) * vscale)
		Suv0 = (rows(suv0in) == q & q > 0 ? suv0in : I(max((q, 1))) * vscale)
		eta0 = (pr[4] > 0 ? pr[4] : round(4 * vdfmlt))
		kappa0 = (pr[5] > 0 ? pr[5] : round((q + 2) * vdfmlt))
		g = (pr[6] > 0 ? pr[6] : nexp)
	}
	if (rows(sab0in) == 2) Sab0 = sab0in
	if (rep) {
		// ame_rep: fixed priors Sab ~ IW(I, 4 + n), Suv ~ IW(I, n + R + 2), beta ~ N(0, (mean XX / n^2)^-1)
		Sab0 = I(2) / 4
		eta0 = 4
		Suv0 = I(max((q, 1))) / (R + 2)
		kappa0 = R + 2
	}
	// design summaries (all n^2 cells, as amen's precomputeX)
	iV0 = J(0, 0, .)
	XX = J(p, p, 0)
	for (t = 1; t <= T; t++) {
		mX = J(n * n, p, 0)
		for (k = 1; k <= p; k++) mX[., k] = vec(X[(((t - 1) * p + k - 1) * n + 1)..(((t - 1) * p + k) * n), .]')
		XX = XX + cross(mX, mX) / T
	}
	if (p > 0) {
		if (rep) iV0 = XX / n^2
		else {
			iV0 = XX / g + diag(diagonal(XX)) / g^2
			if (hasint) {
				V0 = invsym(iV0)
				V0[1, 1] = V0[1, 1] + sqrt(g) - g / n^2
				iV0 = invsym(V0)
			}
		}
	}
	// start values, network by network
	Zall = J(0, n, .)
	for (t = 1; t <= T; t++) {
		Y = Yall[((t - 1) * n + 1)..(t * n), .]
		odobs = ODOBS[., t]
		Z = J(n, n, .)
		if (fam == 0) Z = Y
		else if (fam == 7) Z = ln(Y :+ 1)
		else if (fam == 6) {
			Z = Y
			v = select(vec(Y), (vec(Y) :< .) :& (vec(Y) :> 0))
			dn = sqrt(variance(v))
			for (i = 1; i <= n; i++) for (j = 1; j <= n; j++) if (Y[i, j] < . & Y[i, j] <= 0 & i != j) Z[i, j] = invnormal(runiform(1, 1) * 0.5) * 2 * dn
		}
		else if (fam == 1) {
			Z = colshape(lsm_zscores(vec(Y')), n)
			mx = -1e300
			mn = 1e300
			for (i = 1; i <= n; i++) for (j = 1; j <= n; j++) {
				if (Y[i, j] == 0 & Z[i, j] > mx) mx = Z[i, j]
				if (Y[i, j] == 1 & Z[i, j] < mn) mn = Z[i, j]
			}
			Z = Z :- 0.5 * (mx + mn)
		}
		else if (fam == 2) Z = colshape(lsm_zscores(vec(Y')), n)
		else if (fam == 5) {
			for (i = 1; i <= n; i++) Z[i, .] = lsm_zscores(Y[i, .]')'
		}
		else { // 3, 4
			for (i = 1; i <= n; i++) {
				v = lsm_zscores(Y[i, .]')
				ordr = selectindex((Y[i, .]' :< .) :& (Y[i, .]' :> 0))
				if (rows(ordr) > 0) {
					if (min(v[ordr]) < 0) v[ordr] = v[ordr] :- min(v[ordr]) :+ 0.001
				}
				if (rows(ordr) < odmax[i]) {
					ib = selectindex((Y[i, .]' :< .) :& (Y[i, .]' :== 0))
					if (rows(ib) > 0) if (max(v[ib]) > 0) v[ib] = v[ib] :- max(v[ib]) :- 0.001
				}
				Z[i, .] = v'
			}
		}
		mu = mean(select(vec(Z), vec(Z) :< .))
		a = J(n, 1, 0)
		b = J(n, 1, 0)
		for (i = 1; i <= n; i++) {
			v = Z[i, .]'
			a[i] = (any(v :< .) ? mean(select(v, v :< .)) : 0)
			v = Z[., i]
			b[i] = (any(v :< .) ? mean(select(v, v :< .)) : 0)
		}
		ZA = mu :+ a * J(1, n, 1) + J(n, 1, 1) * b'
		for (i = 1; i <= n; i++) for (j = 1; j <= n; j++) if (Z[i, j] >= .) Z[i, j] = ZA[i, j]
		Zall = Zall \ Z
	}
	if (!rep) {
		// one network: amen's start values from the regression of Z on the design
		Z = Zall
		beta = J(p, 1, 0)
		if (p > 0) beta = invsym(XX + I(p)) * cross(mX, vec(Z'))
		E = Z
		for (k = 1; k <= p; k++) E = E - beta[k] * X[((k - 1) * n + 1)..(k * n), .]
		a = rowsum(E) / n * rvar
		b = colsum(E)' / n * cvar
		Sab = J(2, 2, 0)
		if (rvar & cvar) Sab = (variance(a), cov2(a, b) \ cov2(a, b), variance(b))
		else if (rvar) Sab[1, 1] = variance(a)
		else if (cvar) Sab[2, 2] = variance(b)
		if (rvar == 0) Sab[1, 1] = 1
		if (cvar == 0) Sab[2, 2] = 1
		Sab = Sab + 1e-6 * I(2)
		E = E - a * J(1, n, 1) - J(n, 1, 1) * b'
		s2 = 1
		if (isn) s2 = mean(vec(E :^ 2))
		rho = 0
		if (dcor) {
			real colvector eu, el
			eu = J(0, 1, .)
			el = J(0, 1, .)
			for (i = 1; i <= n; i++) for (j = i + 1; j <= n; j++) {
				eu = eu \ E[i, j]
				el = el \ E[j, i]
			}
			rho = max((-0.9, min((0.9, cov2(eu, el) / sqrt(variance(eu) * variance(el))))))
		}
		U = J(n, R, 0)
		V = J(n, R, 0)
		if (R > 0) {
			Vt = J(0, 0, .)
			sv = J(0, 1, .)
			svd(E, ZZ, sv, Vt)
			for (k = 1; k <= R; k++) {
				U[., k] = ZZ[., k] * sqrt(sv[k])
				V[., k] = Vt[k, .]' * sqrt(sv[k])
			}
		}
	}
	else {
		// ame_rep: beta = 0, the row and column means of the last network, s2 = 1, rho = 0, U = V = 0
		beta = J(p, 1, 0)
		Z = Zall[((T - 1) * n + 1)..(T * n), .]
		a = rowsum(Z) / n * rvar
		b = colsum(Z)' / n * cvar
		Sab = J(2, 2, 0)
		if (rvar & cvar) Sab = (variance(a), cov2(a, b) \ cov2(a, b), variance(b))
		else if (rvar) Sab[1, 1] = variance(a)
		else if (cvar) Sab[2, 2] = variance(b)
		if (rvar == 0) Sab[1, 1] = 1
		if (cvar == 0) Sab[2, 2] = 1
		Sab = Sab + 1e-6 * I(2)
		s2 = 1
		rho = 0
		U = J(n, R, 0)
		V = J(n, R, 0)
	}
	Suv = I(max((q, 1)))
	if (sym & R > 0 & !rep) {
		// the first R eigenvalues (in absolute value) of the symmetric residual start the model: V = U diag(+-1) as amen's svd start
	}
	// the block for the plugin
	blob = (LSM_PROTOCOL_NEEDED() \ n \ fam \ R \ p \ rvar \ cvar \ dcor \ nscan \ burn \ odens \ seed \ nu0 \ s20 \ asp \ eta0 \ kappa0 \ ymx \ K \ 0 \ T \ sym \ rep \ 0)
	if (p > 0) blob = blob \ vec(iV0') \ J(p, 1, 0)
	blob = blob \ vec(Sab0') \ (q > 0 ? vec(Suv0') : J(0, 1, .)) \ s2 \ rho \ vec(Sab') \ (q > 0 ? vec(Suv') : J(0, 1, .)) \ beta \ a \ b \ (R > 0 ? vec(U') \ vec(V') : J(0, 1, .))
	for (t = 1; t <= T; t++) blob = blob \ vec(Zall[((t - 1) * n + 1)..(t * n), .]')
	for (t = 1; t <= T; t++) blob = blob \ vec(editmissing(Yall[((t - 1) * n + 1)..(t * n), .], -1e300)')
	blob = blob \ odmax \ vec(ODOBS)
	if (ymx > 0) for (t = 1; t <= T; t++) blob = blob \ vec(YLall[((t - 1) * n + 1)..(t * n), .]')
	if (K > 0) blob = blob \ uY
	for (t = 1; t <= T; t++) for (k = 1; k <= p; k++) blob = blob \ vec(X[(((t - 1) * p + k - 1) * n + 1)..(((t - 1) * p + k) * n), .]')
	nsave = floor((burn + nscan) / odens) - floor(burn / odens)
	nout = nsave * (p + 5) + 2 * n + n * n + 2 * T * n * n + 2 * n * R
	N.open()
	N.L = 0
	N.append(blob)
	N.L = rows(blob)
	res = N.call("30 " + strofreal(rows(blob), "%20.0f"), nout)
	N.close()
	if (hasmissing(res)) {
		errprintf("nwame: the sampler failed (not enough memory, or the plugin does not match the package)\n")
		exit(498)
	}
	l = 0
	Dd = colshape(res[(l + 1)..(l + nsave * (p + 5))]', p + 5)
	l = l + nsave * (p + 5)
	peff = p
	if (sym & npr > 0) {
		// the coefficient of a node covariate is the average of its row and column coefficient (amen)
		real matrix Dn
		peff = p - npr
		Dn = Dd[., 1..hasint]
		Dn = Dn, (Dd[., (hasint + 1)..(hasint + npr)] + Dd[., (hasint + npr + 1)..(hasint + 2 * npr)]) / 2
		if (p > hasint + 2 * npr) Dn = Dn, Dd[., (hasint + 2 * npr + 1)..p]
		Dd = Dn, Dd[., (p + 1)..(p + 5)]
	}
	__nwame_dr = Dd
	st_numscalar(nm[12], peff)
	st_matrix(nm[2], res[(l + 1)..(l + n)] / nsave)
	l = l + n
	st_matrix(nm[3], res[(l + 1)..(l + n)] / nsave)
	l = l + n
	st_matrix(nm[4], colshape(res[(l + 1)..(l + n * n)]', n) / nsave)
	l = l + n * n
	tmp = colshape(res[(l + 1)..(l + T * n * n)]', n) / nsave
	for (t = 1; t <= T; t++) for (i = 1; i <= n; i++) tmp[(t - 1) * n + i, i] = .
	st_matrix(nm[5], tmp)
	l = l + T * n * n
	st_matrix(nm[6], colshape(res[(l + 1)..(l + T * n * n)]', n))
	l = l + T * n * n
	if (R > 0) {
		st_matrix(nm[7], colshape(res[(l + 1)..(l + n * R)]', R))
		l = l + n * R
		st_matrix(nm[8], colshape(res[(l + 1)..(l + n * R)]', R))
	}
	st_numscalar(nm[9], nsave)
	st_matrix(nm[10], Yall)
	st_matrix(nm[11], (K > 0 ? uY : J(1, 1, 0)))
}

// 1 if the n x n networks stacked in Y are not symmetric (observed dyads only)
real scalar lsm_ame_asym(real matrix Y, real scalar n)
{
	real scalar t, i, j

	for (t = 1; t <= rows(Y) / n; t++) for (i = 1; i <= n; i++) for (j = i + 1; j <= n; j++) {
		if (Y[(t - 1) * n + i, j] < . & Y[(t - 1) * n + j, i] < .) if (Y[(t - 1) * n + i, j] != Y[(t - 1) * n + j, i]) return(1)
	}
	return(0)
}

// the R eigenvectors and eigenvalues of the largest absolute eigenvalue of the symmetric matrix M (amen: U and L of a symmetric fit)
void lsm_ame_symeig(real matrix M, real scalar R, string scalar nu, string scalar nl)
{
	real matrix EV
	real rowvector ev
	real colvector o

	symeigensystem(0.5 * (M + M'), EV, ev)
	o = order(-abs(ev'), 1)
	o = o[1..R]
	st_matrix(nu, EV[., o'])
	st_matrix(nl, ev[o'])
}

// summaries of the draws of nwame: DR = nsave x (p + 5); B (1 x p means), V (p x p covariance), T (p x 5: mean, sd, mcse, 2.5%, 97.5%), VCm (5 x 5 for va cab vb rho ve), BETA (draws of beta), VC (draws of the variance parameters)
void LsmAmeSummary(real scalar p, string scalar B, string scalar V, string scalar T, string scalar VCm)
{
	external __nwame_dr
	real matrix D, Dc, TT, Dv
	real scalar k, S
	real rowvector mc

	D = __nwame_dr
	S = rows(D)
	if (p > 0) {
		Dc = D[., 1..p]
		st_matrix(B, mean(Dc))
		st_matrix(V, variance(Dc))
		mc = lsm_mcse(Dc)
		TT = J(p, 5, .)
		for (k = 1; k <= p; k++) {
			TT[k, 1] = mean(Dc[., k])
			TT[k, 2] = sqrt(variance(Dc[., k]))
			TT[k, 3] = mc[k]
			TT[k, 4] = lsm_quantile(Dc[., k], 0.025)
			TT[k, 5] = lsm_quantile(Dc[., k], 0.975)
		}
		st_matrix(T, TT)
	}
	else {
		st_matrix(B, J(1, 1, 0))
		st_matrix(V, J(1, 1, 0))
		st_matrix(T, J(1, 5, .))
	}
	Dv = D[., (p + 1)..(p + 5)]
	// Sab12 is stored as the covariance cab; the columns are va, cab, vb, rho, ve
	mc = lsm_mcse(Dv)
	TT = J(5, 5, .)
	for (k = 1; k <= 5; k++) {
		TT[k, 1] = mean(Dv[., k])
		TT[k, 2] = sqrt(variance(Dv[., k]))
		TT[k, 3] = mc[k]
		TT[k, 4] = lsm_quantile(Dv[., k], 0.025)
		TT[k, 5] = lsm_quantile(Dv[., k], 0.975)
	}
	st_matrix(VCm, TT)
}

// mean, sd, Monte Carlo s.e., 2.5% and 97.5% quantiles of each column
real matrix lsm_sumtab(real matrix D)
{
	real matrix T
	real rowvector mc
	real scalar k

	T = J(cols(D), 5, .)
	mc = lsm_mcse(D)
	for (k = 1; k <= cols(D); k++) {
		T[k, 1] = mean(D[., k])
		T[k, 2] = sqrt(variance(D[., k]))
		T[k, 3] = mc[k]
		T[k, 4] = lsm_quantile(D[., k], 0.025)
		T[k, 5] = lsm_quantile(D[., k], 0.975)
	}
	return(T)
}

// Hierarchical model for the outcome coefficients of J networks (nwlsmhier): beta_j ~ N(mu, diag(tau2)), mu_k ~ N(0, obvar), tau2_k ~ inverse gamma (ta, tb).
// DD: (J S) x P, the posterior draws of the P outcome coefficients of network j in rows (j - 1) S + 1 .. j S, each from the single-network fit with the prior N(0, obvar I).
// The conditional posterior of beta_j given (mu, tau2) is the posterior of the single fit reweighted by N(beta | mu, tau2) / N(beta | 0, obvar): independence Metropolis steps
// whose proposals are the stored draws of the network (nprop per sweep), then Gibbs steps for mu and tau2. Results: MU (iters x P), TAU2 (iters x P), BM (J x P posterior means of beta_j),
// BS (J x P posterior sds), the acceptance rate.
void LsmHier(real matrix DD, real scalar J, real scalar S, real scalar obvar, real scalar ta, real scalar tb, real scalar iters, real scalar burn, real scalar nprop, real scalar seed,
	string scalar nmu, string scalar ntau, string scalar nbm, string scalar nbs, string scalar nacc)
{
	external __hier_mu, __hier_tau
	real scalar P, it, j, k, q, cur, prop, lwc, lwp, base, acc, tot, prec, ns
	real matrix B, MU, TAU, SB, SB2
	real colvector idx
	real rowvector mu, tau2, bc, bp

	P = cols(DD)
	rseed(seed)
	idx = ceil(runiform(J, 1) * S)
	mu = J(1, P, 0)
	tau2 = J(1, P, 1)
	B = J(J, P, 0)
	MU = J(iters, P, .)
	TAU = J(iters, P, .)
	SB = J(J, P, 0)
	SB2 = J(J, P, 0)
	acc = 0
	tot = 0
	ns = 0
	for (it = 1; it <= iters + burn; it++) {
		for (j = 1; j <= J; j++) {
			base = (j - 1) * S
			cur = idx[j]
			bc = DD[base + cur, .]
			lwc = -0.5 * sum((bc :- mu) :^ 2 :/ tau2 :+ ln(tau2)) + 0.5 * sum(bc :^ 2) / obvar
			for (q = 1; q <= nprop; q++) {
				prop = ceil(runiform(1, 1) * S)
				bp = DD[base + prop, .]
				lwp = -0.5 * sum((bp :- mu) :^ 2 :/ tau2 :+ ln(tau2)) + 0.5 * sum(bp :^ 2) / obvar
				tot++
				if (ln(runiform(1, 1)) < lwp - lwc) {
					cur = prop
					bc = bp
					lwc = lwp
					acc++
				}
			}
			idx[j] = cur
			B[j, .] = bc
		}
		for (k = 1; k <= P; k++) {
			prec = J / tau2[k] + 1 / obvar
			mu[k] = sum(B[., k]) / tau2[k] / prec + rnormal(1, 1, 0, 1) / sqrt(prec)
			tau2[k] = 1 / rgamma(1, 1, ta + J / 2, 1 / (tb + 0.5 * sum((B[., k] :- mu[k]) :^ 2)))
		}
		if (it > burn) {
			MU[it - burn, .] = mu
			TAU[it - burn, .] = tau2
			SB = SB + B
			SB2 = SB2 + B :^ 2
			ns++
		}
	}
	__hier_mu = MU
	__hier_tau = sqrt(TAU)
	st_matrix(nmu, lsm_sumtab(MU))
	st_matrix(ntau, lsm_sumtab(sqrt(TAU)))
	st_matrix(nbm, SB / ns)
	st_matrix(nbs, sqrt(SB2 / ns - (SB / ns) :^ 2))
	st_numscalar(nacc, acc / tot)
}

end
