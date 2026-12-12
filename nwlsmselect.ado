*! version 1.3.2  12dec2026 nwlsmselect
* Copyright (C) 2026 Thomas U. Grund. Part of nwlsm; GNU GPL-3 (see LICENSE).

capture program drop nwlsmselect
program nwlsmselect, rclass
	version 14
	syntax anything(name=netname) [, CLUsters(numlist integer >=0 <=12) EFFobs(string) CV(integer 0) CVSeed(integer 1) REFit NOList GRAPH GNAME(string) GOPts(string asis) *]
	_nwlsm_libcheck
	if "`clusters'" == "" local clusters "0 2 3 4"
	local clusters : list uniq clusters
	if `: word count `clusters'' < 2 {
		di as error "clusters() needs at least two values (0 stands for no clusters)"
		exit 198
	}
	foreach g of local clusters {
		if `g' == 1 {
			di as error "clusters() may contain 0 (no clusters) and 2 to 12, not 1"
			exit 198
		}
	}
	if strpos(`"`options'"', "influence(") {
		di as error "option influence() cannot be used with nwlsmselect"
		exit 198
	}
	if regexm(`"`options'"', "(^|[ ,])(loops|loopdyads|loopcov\(|loopfactor\()") {
		di as error "{p 0 0 2}nwlsmselect is not available for a model with self-loop dyads (loops, loopcov(), loopfactor(), loopdyads).{p_end}"
		exit 198
	}
	if `cv' != 0 & (`cv' < 2 | `cv' > 50) {
		di as error "cv() must be between 2 and 50 folds"
		exit 198
	}
	local nm : word count `clusters'
	tempname T CVT
	matrix `T' = J(`nm', 8, .)
	local i 0
	foreach g of local clusters {
		local ++i
		if `g' == 0 quietly nwlsm `netname', `options'
		else quietly nwlsm `netname', `options' clusters(`g')
		if "`effobs'" == "" quietly estat bic, nolist
		else quietly estat bic, effobs(`effobs') nolist
		matrix `T'[`i', 1] = `g'
		matrix `T'[`i', 2] = r(bic)
		matrix `T'[`i', 3] = r(bic_y)
		matrix `T'[`i', 4] = r(bic_z)
		matrix `T'[`i', 5] = r(bic_sender) + r(bic_receiver) + r(bic_sociality)
		matrix `T'[`i', 6] = e(ll_mean)
		matrix `T'[`i', 7] = r(clusters_used)
	}
	* differences to the smallest BIC, the order by BIC
	local bi 1
	forvalues i = 2/`nm' {
		if `T'[`i', 2] < `T'[`bi', 2] local bi `i'
	}
	forvalues i = 1/`nm' {
		matrix `T'[`i', 8] = `T'[`i', 2] - `T'[`bi', 2]
	}
	matrix colnames `T' = clusters BIC BIC_Y BIC_Z BIC_effects loglik used delta
	local bestG = `T'[`bi', 1]
	if "`nolist'" == "" {
		di
		di as text "{p 0 2 2}Selection of the number of latent clusters by BIC (as latentnet's bic.ergmm), network {bf:`netname'}{p_end}"
		di as text "{hline 72}"
		di as text %10s "Clusters" %12s "BIC" %12s "BIC (Y)" %12s "BIC (Z)" %12s "Mean loglik" %12s "BIC - min"
		di as text "{hline 72}"
		local done " "
		forvalues k = 1/`nm' {
			local r 0
			forvalues i = 1/`nm' {
				if strpos("`done'", " `i' ") == 0 {
					if `r' == 0 local r `i'
					else if `T'[`i', 2] < `T'[`r', 2] local r `i'
				}
			}
			local done "`done'`r' "
			di as result %10.0f `T'[`r', 1] %12.3f `T'[`r', 2] %12.3f `T'[`r', 3] %12.3f `T'[`r', 4] %12.3f `T'[`r', 6] %12.3f `T'[`r', 8] as text cond(`r' == `bi', "  <- best", "")
		}
		di as text "{hline 72}"
		di as text "{p 0 0 2}Sorted by BIC, smaller is better; 0 clusters is the model without clusters. The BIC compares fits to the same network with the same options.{p_end}"
	}
	* k-fold cross-validation: the observed dyads are cut into cv() random folds; every fold is hidden in turn (missing, left out of the likelihood), the model is fitted
	* to the rest and the posterior mean tie probability (or expected value) of the hidden dyads is compared with the observed values; the same folds for every number of clusters
	if `cv' > 0 {
		tempname CA PP
		quietly nwtomata `netname', mat(__nwlsm_cvmat)
		mata: st_matrix("`CA'", __nwlsm_cvmat)
		capture mata: mata drop __nwlsm_cvmat
		_nwsyntax `netname', max(1)
		if "`is2mode'" == "true" {
			di as error "{p 0 0 2}cv() is not available for the two-mode network {bf:`netname'}.{p_end}"
			exit 198
		}
		local cvdir = ("`directed'" == "true")
		// the held-out network gets the node names of the original, so that node variables are matched to the same actors
		mata: __nwlsm_cvnm = `netobj'->get_nodenames()
		mata: st_local("cvvalued", strofreal(any((st_matrix("`CA'") :!= 0) :* (st_matrix("`CA'") :!= 1) :* (st_matrix("`CA'") :< .))))
		local fam 0
		if strpos(lower(`"`options'"'), "family(") local fam = !regexm(lower(`"`options'"'), "family\( *(bernoulli|binary) *\)")
		matrix `CVT' = J(`nm', 5, .)
		local i 0
		foreach g of local clusters {
			local ++i
			mata: LsmCvSetup("`CA'", `cvdir', `cv', `cvseed')
			forvalues f = 1/`cv' {
				mata: LsmCvHide(`f', "__nwlsm_cvB")
				preserve
				quietly {
					clear
					set obs `=rowsof(`CA')'
					forvalues j = 1/`=rowsof(`CA')' {
						gen double __cv`j' = .
					}
					mata: st_store(., ., st_matrix("__nwlsm_cvB"))
					nwset __cv*, name(__nwlsm_cvnet) nodenames(__nwlsm_cvnm) `=cond(`cvdir', "directed", "undirected")' `=cond(`fam' | `cvvalued', "valued", "")'
				}
				restore
				if `g' == 0 quietly nwlsm __nwlsm_cvnet, `options'
				else quietly nwlsm __nwlsm_cvnet, `options' clusters(`g')
				matrix `PP' = e(P)
				mata: LsmCvStore(`f', "`PP'")
				quietly nwdrop __nwlsm_cvnet
			}
			mata: st_matrix("__nwlsm_cvM", LsmCvMetrics(`fam', `cvdir'))
			matrix `CVT'[`i', 1] = `g'
			forvalues k = 1/4 {
				matrix `CVT'[`i', `k' + 1] = __nwlsm_cvM[1, `k']
			}
		}
		capture matrix drop __nwlsm_cvM __nwlsm_cvB
		capture mata: mata drop __nwlsm_cvA __nwlsm_cvF __nwlsm_cvP __nwlsm_cvnm
		if `fam' | `cvvalued' matrix colnames `CVT' = clusters rmse corr mae dyads
		else matrix colnames `CVT' = clusters auc logloss brier dyads
		if "`nolist'" == "" {
			di
			di as text "{p 0 2 2}`cv'-fold cross-validation of held-out dyads, network {bf:`netname'}{p_end}"
			di as text "{hline 62}"
			if `fam' | `cvvalued' di as text %10s "Clusters" %13s "RMSE" %13s "Correlation" %13s "MAE" %11s "Dyads"
			else di as text %10s "Clusters" %13s "AUC" %13s "Log loss" %13s "Brier" %11s "Dyads"
			di as text "{hline 62}"
			forvalues i = 1/`nm' {
				di as result %10.0f `CVT'[`i', 1] %13.4f `CVT'[`i', 2] %13.4f `CVT'[`i', 3] %13.4f `CVT'[`i', 4] %11.0f `CVT'[`i', 5]
			}
			di as text "{hline 62}"
			di as text "{p 0 0 2}Each fold of observed dyads is left out of the fit and predicted from the others. Higher AUC, lower log loss, Brier score and RMSE are better.{p_end}"
		}
	}
	if "`gname'" != "" | `"`gopts'"' != "" {
		if "`graph'" == "" {
			di as error "gname() and gopts() need the option graph"
			exit 198
		}
	}
	if "`graph'" != "" {
		* BIC and its parts against the number of clusters (0 = no clusters)
		preserve
		quietly {
			clear
			svmat double `T', names(col)
			sort clusters
			summarize BIC_effects, meanonly
			local haseff = (r(max) != 0 | r(min) != 0)
			local xl
			forvalues i = 1/`nm' {
				local v = clusters[`i']
				local xl `"`xl' `v'"'
			}
			if clusters[1] == 0 local xl : subinstr local xl " 0" `" 0 "none""', count(local junk)
		}
		local pl `"(connected BIC clusters, lcolor(black) mcolor(black) msymbol(O) lwidth(medthick)) (connected BIC_Y clusters, lcolor(navy) mcolor(navy) msymbol(D) lpattern(dash)) (connected BIC_Z clusters, lcolor(maroon) mcolor(maroon) msymbol(T) lpattern(dash))"'
		local lg `"1 "BIC" 2 "BIC of the ties (Y)" 3 "BIC of the positions (Z)""'
		if `haseff' {
			local pl `"`pl' (connected BIC_effects clusters, lcolor(forest_green) mcolor(forest_green) msymbol(S) lpattern(dash))"'
			local lg `"`lg' 4 "BIC of the random effects""'
		}
		local gtt `"title("BIC by number of latent clusters", color(black))"'
		if strpos(`"`gopts'"', "title(") local gtt
		twoway `pl', xlabel(`xl') xtitle("Number of clusters (none = no clusters)", color(black)) ytitle("BIC", color(black)) xline(`bestG', lpattern(shortdash) lcolor(gs10)) ///
			legend(order(`lg') position(6) rows(2) size(small)) `gtt' note("Dashed vertical line: smallest BIC (`bestG' clusters). Smaller is better.", size(vsmall)) ///
			`=cond("`gname'" != "", "name(`gname', replace)", "")' `gopts'
		restore
	}
	if "`refit'" != "" {
		if `bestG' == 0 quietly nwlsm `netname', `options'
		else quietly nwlsm `netname', `options' clusters(`bestG')
	}
	if `cv' > 0 return matrix cv = `CVT'
	return matrix table = `T'
	return scalar best = `bestG'
end

