*! version 1.1.1  06dec2026 nwame
* Copyright (C) 2026 Thomas U. Grund. Part of nwlsm; GNU GPL-3 (see LICENSE).
* nwame: additive and multiplicative effects model of the R package amen (ame()): sender and receiver effects, multiplicative effects u_i'v_j,
* correlation within dyads; families nrm, tob, bin, ord, cbin, frn, rrl, poi (Poisson, no counterpart in amen); symmetric networks and replicated networks (ame_rep). The sampler is in the plugin of nwlsm (native/ame.h).
capture program drop nwame
program nwame, eclass
	version 14
	_nwlsm_libcheck
	syntax anything(name=netnames) , FAMily(string) [R(integer 0) NORvar NOCvar NODcor NOCOnstant SYMmetric NONVar REPlicated EDGEcov(string) TVEdgecov(string) ROWcov(varlist numeric) COLcov(varlist numeric) ///
		ODMax(integer -1) SAVEDraws(string) NSCan(integer 10000) BURn(integer 500) ODens(integer 25) SEED(integer 1) NU0(real -1) S20(real -1) ASP(integer -1) ETA0(real -1) KAPpa0(real -1) G(real -1)]
	set more off
	local nreps : word count `netnames'
	local netname : word 1 of `netnames'
	_nwsyntax `netname', max(1)
	if "`is2mode'" == "true" {
		di as error "nwame fits one-mode networks."
		exit 198
	}
	local n = `nodes'
	local fam = lower("`family'")
	local code = cond("`fam'" == "nrm", 0, cond("`fam'" == "bin", 1, cond("`fam'" == "ord", 2, cond("`fam'" == "cbin", 3, cond("`fam'" == "frn", 4, cond("`fam'" == "rrl", 5, cond("`fam'" == "tob", 6, cond("`fam'" == "poi", 7, -1))))))))
	if `code' < 0 {
		di as error "family() must be nrm, tob, bin, ord, cbin, frn, rrl or poi"
		exit 198
	}
	if `r' < 0 | `r' > 10 {
		di as error "r() must be between 0 and 10"
		exit 198
	}
	if `nscan' < 10 | `burn' < 0 | `odens' < 1 | `nscan' < `odens' {
		di as error "nscan() must be at least 10 and at least odens(); burn() must not be negative"
		exit 198
	}
	if `n' < 4 {
		di as error "the network needs at least 4 actors"
		exit 198
	}
	local rep = (`nreps' > 1 | "`replicated'" != "")
	local sym = ("`symmetric'" != "")
	if `sym' & "`colcov'" != "" {
		di as error "colcov() cannot be combined with symmetric: the row covariates act on both sides"
		exit 198
	}
	if `sym' & "`fam'" == "rrl" {
		di as error "symmetric needs a family other than rrl (amen)"
		exit 198
	}
	if "`tvedgecov'" != "" & `nreps' == 1 {
		di as error "tvedgecov() needs more than one network"
		exit 198
	}
	if `rep' & "`fam'" == "tob" {
		di as error "the tobit family is not available for replicated networks (amen)"
		exit 198
	}
	local rvar = ("`norvar'" == "")
	local cvar = ("`nocvar'" == "")
	local dcor = ("`nodcor'" == "")
	if "`fam'" == "rrl" local rvar 0
	if `sym' {
		local rvar = ("`nonvar'" == "")
		local cvar = `rvar'
		local dcor 0
	}
	else if "`nonvar'" != "" {
		di as error "nonvar needs the symmetric option"
		exit 198
	}
	if `dcor' & "`directed'" != "true" & !`sym' {
		di as text "(note: the network is undirected; nwame treats it as a directed network with a symmetric matrix and no dyad correlation; use the option symmetric for the symmetric model of amen)"
		local dcor 0
	}
	local hasint = ("`noconstant'" == "" & !inlist("`fam'", "rrl", "ord"))
	* the networks, one below the other
	mata: __nwame_y = J(0, `n', .)
	local k 0
	foreach net of local netnames {
		local ++k
		capture _nwsyntax `net', max(1) other(__nt`k')
		if _rc | "`__nt`k'is2mode'" == "true" | `__nt`k'nodes' != `n' {
			capture mata: mata drop __nwame_y
			di as error "{p 0 0 2}all networks must be one-mode networks of the same `n' actors ({bf:`net'}).{p_end}"
			exit 198
		}
		mata: __nwame_y = __nwame_y \ *(`__nt`k'netobj'->get_matrix())
	}
	mata: st_local("__nobs", strofreal(sum(__nwame_y :< .) - sum(diagonal(__nwame_y[1..`n', .]) :< .)))
	if `__nobs' < 2 {
		capture mata: mata drop __nwame_y
		di as error "the network has no observed ties (all dyads are missing)"
		exit 416
	}
	if `sym' {
		mata: st_local("__asym", strofreal(lsm_ame_asym(__nwame_y, `n')))
		if `__asym' {
			capture mata: mata drop __nwame_y
			di as error "symmetric: the network is not symmetric"
			exit 198
		}
	}
	* the design: constant blocks, then the blocks that change with the network
	mata: __nwame_xc = J(0, `n', .)
	local names
	if `hasint' {
		mata: __nwame_xc = __nwame_xc \ J(`n', `n', 1)
		local names _cons
	}
	if "`rowcov'`colcov'" != "" {
		if _N != `n' {
			capture mata: mata drop __nwame_y __nwame_xc
			di as error "{p 0 0 2}rowcov() and colcov() need one observation per actor in the current dataset, in the order of the actors of {bf:`netname'} (the dataset has `=_N' observations, the network `n' actors).{p_end}"
			exit 198
		}
		_nwrowalign `netname'
	}
	local npr 0
	foreach v of local rowcov {
		mata: st_local("__hm", strofreal(hasmissing(st_data(., "`v'"))))
		if `__hm' {
			capture mata: mata drop __nwame_y __nwame_xc
			di as error "rowcov(): `v' has missing values"
			exit 416
		}
		mata: __nwame_xc = __nwame_xc \ (st_data(., "`v'") * J(1, `n', 1))
		local names `names' `v'_row
		local ++npr
	}
	if `sym' {
		foreach v of local rowcov {
			mata: __nwame_xc = __nwame_xc \ (J(`n', 1, 1) * st_data(., "`v'")')
			local names `names' `v'_col
		}
	}
	foreach v of local colcov {
		mata: st_local("__hm", strofreal(hasmissing(st_data(., "`v'"))))
		if `__hm' {
			capture mata: mata drop __nwame_y __nwame_xc
			di as error "colcov(): `v' has missing values"
			exit 416
		}
		mata: __nwame_xc = __nwame_xc \ (J(`n', 1, 1) * st_data(., "`v'")')
		local names `names' `v'_col
	}
	local dnames
	foreach c of local edgecov {
		capture _nwsyntax `c', max(1) other(__ec)
		if !_rc {
			if "`__ecis2mode'" == "true" | `__ecnodes' != `n' {
				capture mata: mata drop __nwame_y __nwame_xc
				di as error "{p 0 0 2}the edge covariate {bf:`c'} must be a one-mode network of the same `n' actors as {bf:`netname'}.{p_end}"
				exit 198
			}
			mata: __nwame_xc = __nwame_xc \ editmissing(*(`__ecnetobj'->get_matrix()), 0)
		}
		else {
			capture confirm matrix `c'
			if _rc {
				capture mata: mata drop __nwame_y __nwame_xc
				di as error "{p 0 0 2}edgecov(): {bf:`c'} is neither a network nor a Stata matrix.{p_end}"
				exit 198
			}
			if rowsof(`c') != `n' | colsof(`c') != `n' {
				capture mata: mata drop __nwame_y __nwame_xc
				di as error "{p 0 0 2}the matrix {bf:`c'} must have `n' rows and columns.{p_end}"
				exit 198
			}
			mata: __nwame_xc = __nwame_xc \ editmissing(st_matrix("`c'"), 0)
		}
		local names `names' edgecov_`c'
	}
	local ntv : word count `tvedgecov'
	foreach c of local tvedgecov {
		local names `names' edgecov_`c'
	}
	local pc : word count `names'
	local p = `pc'
	mata: __nwame_x = J(0, `n', .)
	forvalues t = 1/`nreps' {
		mata: __nwame_x = __nwame_x \ __nwame_xc
		foreach c of local tvedgecov {
			capture _nwsyntax `c'`t', max(1) other(__tv)
			if _rc | "`__tvis2mode'" == "true" | `__tvnodes' != `n' {
				capture mata: mata drop __nwame_y __nwame_x __nwame_xc
				di as error "{p 0 0 2}tvedgecov(): the network {bf:`c'`t'} was not found or has not `n' actors.{p_end}"
				exit 198
			}
			mata: __nwame_x = __nwame_x \ editmissing(*(`__tvnetobj'->get_matrix()), 0)
		}
	}
	capture mata: mata drop __nwame_xc
	tempname DR APM BPM UVM YPM ZEND UM VM NS YUSED UYV PEFF
	local nm "`DR' `APM' `BPM' `UVM' `YPM' `ZEND' `UM' `VM' `NS' `YUSED' `UYV' `PEFF'"
	local odm = `odmax'
	mata: __nwame_od = J(0, 1, .)
	if `odm' > 0 mata: __nwame_od = J(`n', 1, `odm')
	capture noisily mata: LsmAme(__nwame_y, __nwame_x, `code', `r', `rvar', `cvar', `dcor', `nscan', `burn', `odens', `seed', __nwame_od, ///
		(`nu0', `s20', `asp', `eta0', `kappa0', `g'), `hasint', J(0, 0, .), J(0, 0, .), tokens("`nm'"), `nreps', `sym', `rep', `npr')
	local rc = _rc
	capture mata: mata drop __nwame_y __nwame_x __nwame_od
	if `rc' exit `rc'
	* node names of a symmetric model
	if `sym' & `npr' > 0 {
		local nn
		local k 0
		foreach nme of local names {
			local ++k
			if `k' > `hasint' + `npr' & `k' <= `hasint' + 2 * `npr' continue
			local nme = subinstr("`nme'", "_row", "_node", .)
			local nn `nn' `nme'
		}
		local names `nn'
		local p = `p' - `npr'
	}
	* summaries of the draws
	tempname B V T VCm
	mata: LsmAmeSummary(`p', "`B'", "`V'", "`T'", "`VCm'")
	local nsave = scalar(`NS')
	local allnames `names'
	if `p' > 0 {
		matrix colnames `B' = `allnames'
		matrix rownames `V' = `allnames'
		matrix colnames `V' = `allnames'
		matrix rownames `T' = `allnames'
	}
	matrix colnames `T' = mean sd mcse lower95 upper95
	matrix rownames `VCm' = va cab vb rho ve
	matrix colnames `VCm' = mean sd mcse lower95 upper95
	local nobs = `nreps' * `n' * (`n' - 1)
	if `p' > 0 ereturn post `B' `V', obs(`nobs')
	else {
		tempname B0 V0
		matrix `B0' = 0
		matrix `V0' = 0
		matrix colnames `B0' = _none
		matrix rownames `V0' = _none
		matrix colnames `V0' = _none
		ereturn post `B0' `V0', obs(`nobs')
	}
	ereturn local cmd "nwame"
	ereturn local network "`netnames'"
	ereturn local family "`fam'"
	ereturn local covariates "`names'"
	ereturn local title "Additive and multiplicative effects model (amen), `fam' family"
	ereturn local rvar = cond(`rvar', "yes", "no")
	ereturn scalar N_nodes = `n'
	ereturn scalar R = `r'
	ereturn scalar nscan = `nscan'
	ereturn scalar burn = `burn'
	ereturn scalar odens = `odens'
	ereturn scalar nsave = `nsave'
	ereturn scalar seed = `seed'
	ereturn scalar dcor = `dcor'
	ereturn scalar N_networks = `nreps'
	ereturn scalar symmetric = `sym'
	ereturn scalar replicated = `rep'
	ereturn matrix coeftable = `T'
	ereturn matrix vc = `VCm'
	tempname Mx
	matrix `Mx' = `APM'
	ereturn matrix APM = `Mx'
	matrix `Mx' = `BPM'
	ereturn matrix BPM = `Mx'
	matrix `Mx' = `UVM'
	ereturn matrix UVPM = `Mx'
	matrix `Mx' = `YPM'
	ereturn matrix YPM = `Mx'
	if `r' > 0 & !`sym' {
		matrix `Mx' = `UM'
		ereturn matrix Ufac = `Mx'
		matrix `Mx' = `VM'
		ereturn matrix Vfac = `Mx'
	}
	if `r' > 0 & `sym' {
		tempname EU EL
		mata: lsm_ame_symeig(st_matrix("e(UVPM)"), `r', "`EU'", "`EL'")
		ereturn matrix Ufac = `EU'
		ereturn matrix Lval = `EL'
	}
	if `"`savedraws'"' != "" {
		preserve
		clear
		mata: st_addobs(rows(__nwame_dr))
		local vn `allnames' va cab vb rho ve
		local k 0
		foreach v of local vn {
			local ++k
			local v2 = subinstr("`v'", "_cons", "cons", .)
			quietly mata: st_store(., st_addvar("double", "`v2'"), __nwame_dr[., `k'])
		}
		quietly save `"`savedraws'"', replace
		restore
	}
	* output
	di
	di as text "{hline 78}"
	di as text e(title)
	di as text "Network: " as result "`netname'" as text cond(`nreps' > 1, " and `=`nreps'-1' more", "") as text " (`n' actors)" _col(46) as text "Multiplicative dimensions: " as result `r'
	di as text "Draws: " as result `nsave' as text "  (scans " as result `nscan' as text ", burn-in " as result `burn' as text ", every " as result `odens' as text ")" _col(60) as text "Seed: " as result `seed'
	di as text "{hline 78}"
	di as text _col(1) "Regression coefficients" _col(30) "Mean" _col(40) "Sd" _col(48) "MC s.e." _col(58) "Lower 95%" _col(69) "Upper 95%"
	di as text "{hline 78}"
	local k 0
	foreach nme of local allnames {
		local ++k
		matrix `T' = e(coeftable)
		di as text %-28s abbrev("`nme'", 28) as result _col(26) %9.4f e(coeftable)[`k', 1] _col(36) %9.4f e(coeftable)[`k', 2] _col(46) %9.4f e(coeftable)[`k', 3] _col(56) %9.4f e(coeftable)[`k', 4] _col(67) %9.4f e(coeftable)[`k', 5]
	}
	if `p' == 0 di as text "(no regression coefficients)"
	di as text "{hline 78}"
	di as text "Variance parameters"
	local k 0
	foreach nme in "var of sender effects (va)" "cov(sender, receiver) (cab)" "var of receiver effects (vb)" "within-dyad correlation (rho)" "residual variance (ve)" {
		local ++k
		if `k' == 4 & !`dcor' continue
		if `sym' & `k' == 1 local nme "var of node effects (va)"
		if `sym' & inlist(`k', 2, 3) continue
		if `k' == 5 & !inlist("`fam'", "nrm", "tob", "poi") continue
		if !`sym' & `k' <= 3 & ((`k' == 1 & !`rvar') | (`k' == 3 & !`cvar') | (`k' == 2 & !(`rvar' & `cvar'))) continue
		di as text %-28s "`nme'" as result _col(26) %9.4f e(vc)[`k', 1] _col(36) %9.4f e(vc)[`k', 2] _col(46) %9.4f e(vc)[`k', 3] _col(56) %9.4f e(vc)[`k', 4] _col(67) %9.4f e(vc)[`k', 5]
	}
	di as text "{hline 78}"
	di as text "{p 0 0 2}Posterior means of the sender and receiver effects: e(APM), e(BPM); of the multiplicative term u_i'v_j: e(UVPM); of the simulated network: e(YPM); draws: Mata matrix {bf:__nwame_dr} and the {bf:savedraws()} file. The multiplicative effects are identified up to rotation: use e(UVPM).{p_end}"
end
