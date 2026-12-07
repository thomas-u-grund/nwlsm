*! version 1.2.0  07dec2026 nwlsmhier
* Copyright (C) 2026 Thomas U. Grund. Part of nwlsm; GNU GPL-3 (see LICENSE).
* nwlsmhier: hierarchical model for the social influence model of several networks (no counterpart in R). The coefficients of the outcome equation of network j have the
* distribution N(mu, diag(tau2)) across the networks; every network has its own latent space and its own error variance.
capture program drop nwlsmhier
program nwlsmhier, eclass
	version 14
	_nwlsm_libcheck
	syntax anything(name=netnames) , GROUP(varname numeric) INFluence(varlist) [HITer(integer 4000) HBURn(integer 500) HPRoposals(integer 20) TAUPrior(numlist min=2 max=2 >0) ///
		HSEED(integer 1) OBVar(real 100) SAVEDraws(string) *]
	set more off
	local J : word count `netnames'
	if `J' < 2 {
		di as error "nwlsmhier needs at least two networks"
		exit 198
	}
	if strpos(`"`options'"', "savedraws(") | strpos(`"`options'"', "chains(") {
		di as error "savedraws() and chains() are not available here"
		exit 198
	}
	if "`tauprior'" == "" local tauprior "2 1"
	local ta : word 1 of `tauprior'
	local tb : word 2 of `tauprior'
	quietly levelsof `group', local(glev)
	local ng : word count `glev'
	if `ng' != `J' {
		di as error "group() has `ng' values but `J' networks are listed"
		exit 198
	}
	local S 0
	local P 0
	tempname T0
	local j 0
	foreach net of local netnames {
		local ++j
		local g : word `j' of `glev'
		tempfile dr`j'
		preserve
		quietly keep if `group' == `g'
		capture noisily quietly nwlsm `net', influence(`influence') obvar(`obvar') savedraws(`"`dr`j''"') `options'
		local rc = _rc
		if `rc' {
			restore
			exit `rc'
		}
		matrix `T0' = e(b)
		local nj = e(N_nodes)
		matrix b_unp`j' = e(b)
		if `j' == 1 {
			local outnames : colnames e(b)
		}
		restore
		* the draws of the outcome coefficients
		preserve
		quietly use `"`dr`j''"', clear
		unab ov : out_*
		if `j' == 1 {
			local P : word count `ov'
			local ovnames `ov'
			mata: __hier_all = J(0, `P', .)
		}
		mata: __hier_all = __hier_all \ st_data(., "`ov'")
		if `j' == 1 local S = _N
		else if _N != `S' {
			restore
			di as error "the networks give different numbers of draws"
			mata: mata drop __hier_all
			exit 498
		}
		restore
	}
	tempname MUT TAUT BM BS ACC
	mata: LsmHier(__hier_all, `J', `S', `obvar', `ta', `tb', `hiter', `hburn', `hproposals', `hseed', "`MUT'", "`TAUT'", "`BM'", "`BS'", "`ACC'")
	mata: mata drop __hier_all
	local names
	foreach v of local ovnames {
		local names `names' `=subinstr("`v'", "out_", "", 1)'
	}
	* unpooled posterior means of the outcome coefficients, in the order of the draws
	tempname UNP
	matrix `UNP' = J(`J', `P', .)
	forvalues j = 1/`J' {
		local k 0
		foreach nme of local names {
			local ++k
			local nm2 = cond("`nme'" == "cons", "_cons", "`nme'")
			local cn = colnumb(b_unp`j', "outcome:`nm2'")
			if `cn' < . matrix `UNP'[`j', `k'] = b_unp`j'[1, `cn']
		}
		matrix drop b_unp`j'
	}
	tempname Bm Vm
	mata: st_matrix("`Bm'", st_matrix("`MUT'")[., 1]')
	mata: st_matrix("`Vm'", variance(__hier_mu))
	matrix colnames `Bm' = `names'
	matrix rownames `Vm' = `names'
	matrix colnames `Vm' = `names'
	ereturn post `Bm' `Vm'
	matrix colnames `MUT' = mean sd mcse lower95 upper95
	matrix rownames `MUT' = `names'
	matrix colnames `TAUT' = mean sd mcse lower95 upper95
	matrix rownames `TAUT' = `names'
	matrix colnames `BM' = `names'
	matrix colnames `BS' = `names'
	matrix colnames `UNP' = `names'
	ereturn matrix mu_table = `MUT'
	ereturn matrix tau_table = `TAUT'
	ereturn matrix beta_hier = `BM'
	ereturn matrix beta_hier_sd = `BS'
	ereturn matrix beta_unpooled = `UNP'
	ereturn scalar J = `J'
	ereturn scalar S = `S'
	ereturn scalar accept = scalar(`ACC')
	ereturn local cmd "nwlsmhier"
	ereturn local networks "`netnames'"
	ereturn local title "Hierarchical latent space model for social influence"
	di
	di as text "{hline 78}"
	di as text e(title) as text "  (no counterpart in R)"
	di as text "Networks: " as result `J' as text _col(30) "Draws per network: " as result `S' as text _col(60) "Acceptance: " as result %5.3f e(accept)
	di as text "{hline 78}"
	di as text _col(1) "Mean over the networks (mu)" _col(32) "Mean" _col(42) "Sd" _col(50) "MC s.e." _col(60) "Lower 95%" _col(71) "Upper 95%"
	matrix `T0' = e(mu_table)
	local k 0
	foreach nme of local names {
		local ++k
		di as text %-28s abbrev("`nme'", 28) as result _col(28) %9.4f e(mu_table)[`k', 1] _col(38) %9.4f e(mu_table)[`k', 2] _col(48) %9.4f e(mu_table)[`k', 3] _col(58) %9.4f e(mu_table)[`k', 4] _col(69) %9.4f e(mu_table)[`k', 5]
	}
	di as text "{hline 78}"
	di as text "Standard deviation between the networks (tau)"
	local k 0
	foreach nme of local names {
		local ++k
		di as text %-28s abbrev("`nme'", 28) as result _col(28) %9.4f e(tau_table)[`k', 1] _col(38) %9.4f e(tau_table)[`k', 2] _col(48) %9.4f e(tau_table)[`k', 3] _col(58) %9.4f e(tau_table)[`k', 4] _col(69) %9.4f e(tau_table)[`k', 5]
	}
	di as text "{hline 78}"
	di as text "{p 0 0 2}Coefficients of the networks, partially pooled: {bf:e(beta_hier)} (posterior sd {bf:e(beta_hier_sd)}); separate fits: {bf:e(beta_unpooled)}.{p_end}"
end
