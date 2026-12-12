# Changelog

## [1.3.2] - 2026-12-12

### Changed

- Wording only: the help file and the manual now say that `dyadcov()` takes a list of matrices (as `edgecov()` and `attrcov()` always did, the latter as pairs of a variable and a matrix), that each matrix of a directed network gives three columns, and that `edgecov()` takes a mixed list of networks and matrices. The dialog label of `dyadcov` says the same. No code changes.

## [1.3.1] - 2026-12-10

### Fixed

- The Linux plugin now loads on older Linux distributions (Ubuntu 18.04 and 20.04, Debian 10 and 11, RHEL 7 and 8, and later). The plugin of the previous release needed a newer system library (glibc 2.34) and failed to load on these systems. No change to the code or to any result; macOS and Windows plugins are unchanged.
- When the plugin is missing or cannot be loaded, the error now shows Stata's own message about the load failure and tells how to compile the plugin on your own computer (`nwinstall, buildplugin(nwlsm)`, which needs a C compiler; a link to the instructions on the website) instead of only asking for a reinstall.

## [1.3.0] - 2026-12-09

Closes the remaining gaps to latentnet's model terms and to ergm's dyad-independent terms. Uses the new plugin code for self-loop dyads (capability code 98; the protocol number stays 9, and a plugin that does not know self-loops is refused only when a loop option is used): the Linux and Windows plugins must be rebuilt by CI before a release.

### Results that change

None. Every call that worked gives the same results; the additions are options.

### Added

- **Self-loop dyads:** `loops`, `loopcov()`, `loopfactor()` and `loopdyads` (latentnet's `loops`, `loopcov`, `loopfactor`): the dyads (i, i) of a network with self-loops are observations in the sampler and the minimum Kullback-Leibler fit; with them `edgecov()`, `nodecov()`, `nodeocov()`, `nodeicov()`, `nodefactor()`, `nodeifactor()` and `nodeofactor()` have their values on the diagonal (latentnet's `latentcov`, `socialitycov`, `sendercov`, `receivercov`). Not available with them: `influence()`, `estat gof | ppcheck | bic | impute | influence`, `nwlsmselect`. Native code (`DYAD_J0`, `SKIP_DIAG` in `lsm_sim.c`); tests `test_nwlsm_check_loops` (likelihood, one-actor and one-effect updates, gradient equal the direct computation, 90 random states) and `test_nwlsm_loops` (four fits against ergmm with self-loops).
- **ergm terms:** `mm()`, `asymmetric`, `dyadcov()` for directed networks (three columns), `fixsender`, `fixreceiver`, `fixsociality` with `nodes()`; for two-mode networks `b1cov()`, `b2cov()`, `b1factor()`, `b2factor()`, `b1nodematch()`, `b1nodematchdiff()`, `b2nodematch()`, `b2nodematchdiff()`, `b1sociality`, `b2sociality`, and the node terms `nodecov()`, `nodefactor()`, `nodematch()`, `nodematchdiff()`, `absdiff()`, `absdiffcat()`, `diff()`, `smalldiff()` (refused before). The design matrices equal those of latentnet / ergm (`test_nwlsm_terms2`, 38 cases, tolerance 0); two fits against ergmm (`test_nwlsm_terms2_fit`); a two-mode fit recovers simulated coefficients (`test_nwlsm_terms2_twomode`; latentnet 2.12.0 cannot fit covariates of a two-mode network).
- **density and meandeg** (latentnet: they replace the intercept): the coefficient of the intercept multiplied by the number of dyads (density) or by n or n/2 (meandeg), with the same scaling of the prior as latentnet; named `density` / `meandeg` in `e(b)`, `e(intercept)`. Test `test_nwlsm_density` against ergmm (four fits, z < 0.4). With these, all 32 dyad-independent ergm terms are available.
- **Self-loop dyads with `mle`, `estat waic` and `estat dic`**: the diagonal enters the likelihood (test `test_nwlsm_loops_post`: gradient against finite differences in 36 settings, the likelihood recomputed from the fit, waic/dic mean deviance equal to the sampler's log likelihood, log likelihood not below ergmm's). `nwlsmselect` is refused with them, as are `estat gof | ppcheck | bic | impute | influence`.
- The dialog has a tab "More ergm terms" for the new options.
- Options with a digit in the name (`b1cov()` and the others) and `nodes()` are read from the rest of the options of the command.

## [1.2.2] - 2026-12-08

### Fixed
- Help files: source lines longer than 200 characters are broken (the help Viewer cuts text from about column 245, so options tables and paragraphs ran together); the text is unchanged. No change to the code.

## [1.2.1] - 2026-12-08

Patch release: `nwlsmselect` accepts up to 12 clusters; the dialog offers the new options.

### Results that change

None. Calls that stopped with an error under 1.2.0 (`nwlsmselect, clusters(7)` and above) now run.

### Added

- Dialog `nwlsm.dlg`: check box `euclidean2` (switches off and disables `bilinear`, and the other way round; the command line is refused with `influence()`), clusters spinner 0 to 12 (1 is refused), a tab "ergm terms" (`nodefactor()`, `nodeifactor()`, `nodeofactor()`, `nodematchdiff()`, `nodemix()`, `absdiffcat()`, `abspow()`, `diff()` with `diffdir()` and `diffsign()`, `smalldiff()` with `smallcutoff()`, `attrcov()`, `dyadcov()`, `hamming()`, `levels()`, `keep()`) and a tab "Priors and fit" (`betavar()`, `priormean()`, `priorvar()`, `noadjustvar`, `zvar()`, `zdf()`, `zvarmul()`, `zdfmul()`, `clmeanvar()`, `clpk()`, `clmeanvarmul()`, `clpkmul()`, `mle`). The dialog `nwlsmselect.dlg` offers 2 to 12 clusters. `tools/dlg_assembly_test.py` has nine cases for the new controls.

### Fixed

- `nwlsmselect`: `clusters()` accepted only numbers up to 6 (the `numlist` limit of the syntax line was not raised with `nwlsm`); it now accepts 0 and 2 to 12 as documented.
- Help of `nwlsmselect`: the syntax line names `cv()` and `cvseed()`.

## [1.2.0] - 2026-12-07

Minor release: closes gaps to latentnet (cluster hyperparameters, more than six clusters, the squared Euclidean distance term, per-coefficient priors) and adds the covariate terms of ergm. **Plugin protocol 9**: the Linux and Windows plugins must be rebuilt by CI (`build-plugins.yml`) and the plugin files of the release committed from the CI artifacts before tagging; the Mata library `lib/lnwlsm.mlib` is rebuilt with Stata 17 and requires plugin protocol 9 (the committed macOS plugin is still the protocol 8 build until CI replaces it: a protocol 8 plugin is refused with the message to reinstall). The core requirement stays 3.26.0 and the nwcommands Mata library is not touched, so no lockstep rebuild of the other model packages is needed.

### Results that change

One, and only for a call that gave no sensible result before: with `clusters()` the options `zvar()` and `zdf()` were accepted but ignored; they now act on the variances of the cluster positions (latentnet's `var` and `var.df` of `euclidean(d, G)`). Every other call that worked in 1.1.1 gives the same results for the same data and seed: a fixed-seed comparison of 13 models (binary, valued, directed, undirected, clusters, bilinear, chains, `mle`, priors; 35,275 stored numbers) between 1.1.1 and this release differs in no digit (`cscripts/regress_fits.do`, `cscripts/regress_compare.py`).

### Added

- **Cluster hyperparameters:** `clmeanvar()`, `clpk()` and the multipliers `zvarmul()`, `zdfmul()`, `clmeanvarmul()`, `clpkmul()` (latentnet's `var.mul`, `var.df.mul`, `mean.var`, `mean.var.mul`, `pK`, `pK.mul` of `euclidean(d, G)`); `zvar()` and `zdf()` work with `clusters()`. Prior values equal latentnet's for four settings; posterior means within Monte Carlo error. `e(prior_clmeanvar)`, `e(prior_clpk)`. Test `test_nwlsm_clprior`.
- **`clusters()` up to 12** (was 6): the labels of the draws are corrected by the assignment (Hungarian) algorithm when there are more than six clusters; up to six the enumeration of all permutations of earlier versions is kept, so those results do not change. Planted network of 120 actors with 8 clusters: adjusted Rand index with the planted clusters and with latentnet's classification, intercept against latentnet. Test `test_nwlsm_clusters_g8`. `nwlsmselect` accepts 2 to 12 clusters.
- **Covariate terms of ergm:** `nodefactor()`, `nodeifactor()`, `nodeofactor()`, `nodematchdiff()`, `nodemix()`, `absdiffcat()`, `absdiff(, abspow())`, `diff()`, `diffdir()`, `diffsign()`, `smalldiff()`, `attrcov()`, `dyadcov()` (undirected), `hamming()`, `nodematch()` with `levels()`/`keep()`. Design matrices equal latentnet's (as imported from ergm) exactly, names and order included, in 47 cases (tolerance 0; 1e-15 for the fractional power); two fits against `ergmm`. Not offered: `density`, `meandeg`, `asymmetric`, `dyadcov` for directed networks (it depends on the reverse tie), `mm` and the two-mode terms. Tests `test_nwlsm_terms`, `test_nwlsm_terms_fit`.
- **`euclidean2`:** squared Euclidean distance as the latent term (latentnet's `euclidean2(d)`); native sampler (latent type 2), maximum likelihood (`mle`), minimum Kullback-Leibler fit, `estat bic`, `estat waic`, `gof`, `ppcheck`, `predict`, sociality effects and clusters work as for the other latent terms (`test_nwlsm_euclidean2_estat`); it cannot be combined with `bilinear` or `influence()`. `e(latent)` is `euclidean2`. Against `ergmm(~euclidean2(d = 2))`: the maximum likelihood log likelihood and intercept agree to the printed digits, posterior means and log likelihood within 0.5 combined standard errors of latentnet's three chains (largest z 0.47, two networks), correlation of the tie probabilities 0.9998. Tests `test_nwlsm_euclidean2` and (likelihood, one-actor updates, MKL gradient of the plugin) `test_nwlsm_check`.
- **Prior mean and variance of single coefficients:** `priormean()`, `priorvar()`, `noadjustvar` (latentnet's `beta.mean`, `beta.var`, `adjust.beta.var`); `e(prior_beta)`. The default (mean 0, no list) is the previous behaviour. A prior of variance 1e-6 pins a coefficient at its mean; against latentnet with N(1.5, 0.5) and N(0.2, 0.3) priors the posterior means agree within 0.3 combined standard errors. Test `test_nwlsm_priormean`.
- Dev: `cscripts/regress_fits.do`, `cscripts/regress_compare.py` (fixed-seed before/after comparison), R references in `dev/`.

### Fixed

- **`nwame`:** a valued network with no observed dyad (all ties missing) stops with r(416) and a message instead of r(504) "estimates post: matrix has missing values".
- README status line.

## [1.1.1] - 2026-12-06

Patch release: two fixes. No result of a call that worked changes.

### Fixed

- **`nwlsmselect, cv()` with node variables:** with `absdiff()`, `nodecov()` and the other node variable options, the cross-validation stopped with "variable ... has missing values" because the held-out networks lost the node names of the original and the variables were matched to the wrong actors. They now keep the node names. Test `test_nwlsm_cv`.
- **`nwlsm, mle`:** the line "Hessian is not negative semidefinite" is no longer printed above the table of a fit; errors are still shown. Test `test_nwlsm_mle`.

## [1.1.0] - 2026-12-06

Minor release: two new commands (`nwame`, `nwlsmhier`), maximum likelihood fits, node covariate effects, two-mode networks, cross-validation and further model-selection and fit statistics. Plugin protocol 8: the Linux and Windows plugins are rebuilt by CI.

### Results that change

None. Every call that worked in 1.0.8 gives the same results; all additions are new commands or options. The core requirement stays 3.26.0.

### Added

- **Dialogs:** `nwame.dlg` and `nwlsmhier.dlg`, opened by two buttons ("Other models of the package") in the `nwlsm` dialog. Manual: new chapter on `nwame` and a section on `nwlsmhier`.

- **`nwlsmhier`:** hierarchical latent space model for social influence in several networks (coefficients of the outcome equation hierarchical across networks, partial pooling); no counterpart in R. Tests: `test_nwlsm_hier_unit` (exact grid posterior of the hierarchical step) and `test_nwlsm_hier` (simulation recovery, shrinkage).
- **`nwame`:** the additive and multiplicative effects model of the R package amen (`ame()`): sender and receiver effects, asymmetric multiplicative effects u_i'v_j, within-dyad correlation rho; families normal, tobit, binary (probit), ordinal, censored binary, fixed rank nomination and row rank likelihood; missing dyads. A new native Gibbs sampler (`native/ame.h`, plugin command 30, **plugin protocol 8**: Linux and Windows plugins need the CI rebuild). Test `test_nwlsm_ame`: posterior means and standard deviations of coefficients and variance parameters equal `amen::ame()` within Monte Carlo error for eight cases (nrm, nrm with r(2), bin, bin with r(1), ord, cbin, frn, rrl) and for symmetric networks (`symmetric`) and replicated networks (several networks listed, `tvedgecov()`) in `test_nwlsm_ame_sym_rep`. `nwame` also has a Poisson family (`family(poi)`; no counterpart in R: checked against the exact grid posterior of a five-actor network and by recovery, `test_nwlsm_ame_poisson`). Dialogs `nwame.dlg` and `nwlsmhier.dlg`; manual chapter 15 and a section on `nwlsmhier` in the influence chapter.
- **`nwlsm, mle`:** maximum likelihood fit of coefficients and positions without priors (latentnet's `tofit = "mle"`), all families and the bilinear model, analytic gradient. Test `test_nwlsm_mle` (log likelihood equals latentnet's: -200.403 vs -200.403 undirected, -494.211 vs -494.108 directed).
- **Prior options `betavar()`, `zvar()`, `zdf()`:** prior variance of the intercept and covariate coefficients, and scale and degrees of freedom of the prior of the variance of the positions (latentnet's `beta.var`, `Z.var`, `Z.var.df`); the defaults reproduce the earlier fits exactly (test `test_nwlsm_prior`). A prior mean of the coefficients is not offered (fixed at 0).
- **Two-mode latent space model:** `nwlsm` accepts a two-mode network (latentnet's bipartite case): both modes share one latent space, only the dyads between the modes are
  observations; edge covariates as two-mode networks or matrices, sociality, BIC and plots work; gof, ppcheck and cv are refused. Test `test_nwlsm_twomode` (intercept, mean log likelihood
  and BIC against latentnet).
- **`estat gof, gof(amen)`:** the summary statistics of amen's `gofstats()` (sd of the row means, sd of the column means, dyad dependence, cycle dependence, transitive
  dependence) for the observed and the simulated networks, in every family; computed in the plugin (**plugin protocol 7**: the Linux and Windows plugins must be rebuilt
  by CI before a release). Test `test_nwlsm_gof_amen` (the observed values equal `amen::gofstats()` for six value matrices and for a network with unobserved dyads).
- **`nwlsmselect, cv(#)`: k-fold cross-validation of held-out dyads** for every number of clusters (AUC, mean log loss and Brier score; for valued networks RMSE, correlation
  and MAE), stored in `r(cv)`; `cvseed()` sets the folds. Dialog field. Test `test_nwlsm_cv` (the AUC equals pROC's; folds reproducible).
- **`estat bic` and `nwlsmselect` for valued networks (Poisson, binomial, normal) and for the bilinear model**, as latentnet's `bic.ergmm()` (conditional maximum
  likelihood of the coefficients and, for the normal family, the variance; the number of tie-count observations is the number of non-zero dyads). The influence model
  has none. Tests `test_nwlsm_bic_fam` (all components equal latentnet's for seven fits; complete fits within 3 per cent; reference `dev/ref_latentnet_bic_fam.R`).
- **Node covariate effects:** `nodecov()` (x_i + x_j), `nodeocov()` (sender), `nodeicov()` (receiver) and `nodematch()` (1 when x_i = x_j; numeric or string
  variables), the ergm terms of the same names. Dialog field "Node effects". Tests `test_nwlsm_nodecov` (equals the matching `edgecov()` fit exactly; errors) and
  `test_nwlsm_nodecov_latentnet` (posterior means within 0.5 posterior sd of latentnet; reference `dev/ref_latentnet_nodecov.R`).

## [1.0.8] - 2026-12-01

A bug fix in `nwlsmplot` and the help files. No result changes.

### Fixed

- The examples in the help files run on their own: each help file's examples work from top to bottom in a new session,
  loading or creating the data they use.
- The help files end with the same sections in the same order: stored results, references, how to compile the plugin and
  rebuild the Mata library, manual, version, author and see also. Shorter help files point to the main one.
- `nwlsmplot` keeps backslashes in its options. A Windows path such as `export("C:\Users\me\plot.png")` was changed on
  the way and the export stopped with r(603); other option text with a backslash was changed too. A folder name with a
  space in `export()` stopped with r(198), also with forward slashes. Test `cscripts/test_nwlsm_plotpath.do`.


## [1.0.7] - 2026-11-29

### Fixed
- On data that were not in node order (after `sort` or `merge`), node variables were read or written row by row:
  `estat positions, generate()` put positions on the wrong rows, and plots could label or colour the wrong nodes. The
  rows are now matched to the nodes by name. Test `cscripts/test_nwlsm_rowalign.do`.

## [1.0.6] - 2026-11-22
- Fixed: heap overflow in the optimiser (`mkl_lbfgs`) for networks with fewer than 10 position coordinates (3 to 6 actors): could crash Stata (0xC0000374 on Windows) and may corrupt memory elsewhere. The work space of the L-BFGS memory (10 values) was carved from a block of 5 x P doubles, P being the number of coordinates, and overflowed for P < 10. Results for networks that did not crash are unchanged. The plugins of all platforms are rebuilt from the fixed source. New test `cscripts/test_nwlsm_small.do` (3 to 6 actors, directed and undirected, several seeds).
- Changed: the default number of threads (`threads(0)`) is now 4 threads for one chain and 2 threads per chain for several chains, at most one per processor core (it was one per core, all of them working inside the chain). The estimates are identical for every number of threads. A single chain with 200 or more actors is faster on computers with many logical cores (measured on Windows: 47.6 to 31.3 s at 200 actors, 154 to 125-133 s at 400 actors); no change was measured on macOS and Linux. The error text of `threads()` states the default. New test `cscripts/test_nwlsm_threads_default.do`.
- Added: a network with no ties, or with every possible tie (binary; for `family(poisson)` and `family(binomial)` all observed values 0; diagonal ignored, missing dyads left out), prints a warning that the data carry no information on the intercept and its estimate is determined by the prior. New stored result `e(degenerate)` (1 or 0). Estimates and error codes unchanged. Test in `cscripts/test_nwlsm_small.do`.

## [1.0.5] - 2026-11-21
- `estat mcmcdiag` printed means below -999.9999 (for example the log-likelihood) in scientific notation (-1.55e+03) since 1.0.3: fixed. The Mean and Sd columns now choose the number of decimals per value so that it fits the 9-character column (-1551.82); the table width is unchanged and all other cells are as before. The summary line of `nwlsm` no longer prints a posterior mean log likelihood of -10000 or below in scientific notation. Test `cscripts/test_nwlsm_mcmcdiag.do` (loglik row at 1, 4 and 8 chains).

Tested on macOS with Stata 17 BE: the six nwlsm tests `test_nwlsm_mcmcdiag` (with the new check for no scientific notation), `test_nwlsm_plots`, `test_nwlsm_errors`, `test_dlg_plots`, `test_nwlsm_edgecov` and `test_nwlsm_post`. On Linux (Ubuntu 22.04) and Windows 11 (both StataNow 19.5 MP): the same six tests and a by-hand check of `estat mcmcdiag`. Stata 18 not run.

## [1.0.4] - 2026-11-21
- `estat mcmcdiag`: the Geweke z is now computed as R does, as `geweke.diag(x, frac1 = 0.1, frac2 = 0.5)` of the package coda: z = (mean1 - mean2) / sqrt(s1/n1 + s2/n2) for the first 10 percent and the last 50 percent of the draws of a chain, with the spectral density at frequency zero of each part estimated as `spectrum0.ar()` does (autoregression by the Yule-Walker equations, order by AIC up to 10 log10(n), s = innovation variance / (1 - sum of the coefficients)^2). The printed z values change (1.0.3 used the autocorrelation time of the whole chain for both parts). Agreement with coda 0.19-4.1: 1e-10 or better on the chains of a four-chain fit and on simulated series.
- The Geweke z now equals `coda::geweke.diag()`. The flag and the verdict line of 1.0.3 are removed (`r(geweke_flag)` and `r(geweke_crit)` no longer exist; the Bonferroni limit is gone too) because the 1.96 limit is not a 5 percent test with several chains: in settled runs about 16 to 26 percent of the z values exceed it (48 settled fits with 4 and 8 chains; with one chain of 4000 draws 5 of 48), since the first 10 percent of a short chain are a few dozen draws and the autoregressive spectral density of such a part is noisy. The Geweke z is informational only: the footnote counts the z values above 1.96 of the k (parameters times chains), says that about 0.05 k are expected with long settled chains and more with short ones, and tells the user to read z with the trace plots and the effective sample sizes. New `r(geweke_nexceed)` and `r(geweke_z)` (chains by parameters); `r(geweke_max)` and `r(geweke_ntests)` as before. The table shows the z of largest size over the chains per row; with 2 to 8 chains a second table shows the z of every chain, as R prints it. A z is missing (coda: NaN) for a series that does not move and is left out of the counts. The warning for an effective sample size below 100 stays.
- Mata library rebuilt (Stata 17): `lsm_geweke()`, new `lsm_spec0()` and `LsmGewekeZ()`. Test `cscripts/test_nwlsm_mcmcdiag.do`: values of coda for fixed series, the counts and `r(geweke_z)`, a binomial band for one chain, no wrapped output at linesize 80.

Tested on macOS with Stata 17 BE: `test_nwlsm_mcmcdiag` (new), `test_nwlsm_plots`, `test_nwlsm_errors`, `test_dlg_plots`, `test_nwlsm_edgecov` and the dialog assembly test (12 of 12 cases). On Linux (Ubuntu 22.04) and Windows 11 (both StataNow 19.5 MP): the same tests (the dialog assembly test needs a GUI Stata and was run on the Mac only) and a by-hand check of `estat mcmcdiag`. Stata 18 not run.

## [1.0.3] - 2026-11-20
- `estat mcmcdiag`: the Geweke warning no longer raises false alarms with several chains. The printed z of a row is still the one of largest size over the chains; the warning compares the largest |z| of all rows with the two-sided 5 percent normal quantile with Bonferroni correction for the number of z values (parameters times chains, for example 2.87 for 3 parameters and 4 chains) instead of 2, and a warning is shown when the smallest effective sample size is below 100. The variance of the two segment means of the z uses the autocorrelation time of the whole chain (the effective sample size of a short first segment was estimated too high, so z was too large in settled multi-chain runs). New stored results `r(geweke_max)`, `r(geweke_crit)`, `r(geweke_ntests)`, `r(geweke_flag)`, `r(ess_min)`, `r(ess_flag)`.
- Output that wrapped at `linesize 80` fits now: the table of `estat mcmcdiag` (82 columns before, 74 with the Rhat column, 65 without; the Rhat header printed as "Rh/at"), the acceptance-rate line, the titles of `estat gof`, `estat ppcheck` (and its line of scores), `estat clusters` and `nwlsmselect`, and the summary line of `estat bic`.
- Mata library rebuilt (Stata 17): `lsm_geweke()`. Test `cscripts/test_nwlsm_mcmcdiag.do` (converged runs with 1, 4 and 8 chains are not flagged, a short run is, no wrapped output at linesize 80).

Tested on macOS with Stata 17 BE: the tests of the package including the new `test_nwlsm_mcmcdiag` and the dialog assembly test. On Linux (Ubuntu 22.04) and Windows 11 (both StataNow 19.5 MP): all test files pass. Stata 18 not run.

## [1.0.2] - 2026-11-20
- `edgecov()` with a network, or with a matrix that has a missing diagonal (as the matrix of a network from `nwtomata` has), no longer stops with "edge covariates must not have missing values" (r(416)): the diagonal of a one-mode matrix is not a dyad and is ignored (set to 0); missing values off the diagonal are still an error. Test `cscripts/test_nwlsm_edgecov.do`.

Tested on macOS with Stata 17 BE: dialog assembly test (12 cases), `test_dlg_plots`, `test_nwlsm_plots`, `test_nwlsm_errors`, `test_nwlsm_edgecov`. On Linux (Ubuntu 22.04) and Windows 11 (both StataNow 19.5 MP): `test_nwlsm_edgecov` (not skipped: the `lazega_fr` fit with `edgecov(lazega_adv)` and a missing diagonal ran with rc 0), `test_nwlsm_errors`, `test_nwlsm_plots` and `test_dlg_plots` pass; the dialog assembly test needs a GUI Stata and was run on the Mac only. Stata 18 on the Mac: not run.

## [1.0.1] - 2026-11-20
- Dialogs: `nwlsm_estat.dlg` has a field for the graph name (`name()`) of the graphs of `estat mcmcdiag`, `gof`, `ppcheck` and `influence`; `nwlsmselect.dlg` has a field for the graph options (`gopts()`).
- The dialog test `tools/dlg_assembly_test.py` checks the command that `nwlsmplot.dlg`, `nwlsm_estat.dlg` and `nwlsmselect.dlg` build; `cscripts/test_dlg_plots.do` runs the command lines of the graph options.

Tested on macOS with Stata 17 BE, on Linux (Ubuntu 22.04) and on Windows 11 (both StataNow 19.5 MP): dialog assembly test, `test_dlg_plots`, `test_nwlsm_plots` and `test_nwlsm_errors`. Stata 18 on the Mac: not run.

## [1.0.0] - 2026-11-20
- `nwlsmplot`: `color()` accepts a string variable (groups in alphabetical order, the strings in the legend); a `title()` or `subtitle()` you give is black like the default unless it carries its own `color()`; `noarrows` is recognised only as an option word (a file name such as `export(x_noarrows.png)` or a title text containing "noarrows" is left alone). Tests in `cscripts/test_nwlsm_plots.do`.
- Plots (`nwlsmplot`, `nwlsmselect, graph`, the graphs of `estat`): titles, subtitles, axis titles and legend titles are black by default (a twoway option still overrides). `nwlsmplot`: `label()` takes a numeric variable too (value labels, else the numbers); the legend of `color()` shows the value labels of the variable and its variable label as the legend title; `noarrows` works now (Stata read it as the negation of `arrows`; it is parsed as an option of its own); `arrowsize()`; dense networks (more than 400 ties) get lighter tie lines and smaller arrowheads by default; `colors()` (a colour list, or `gray`: gray values and filled/hollow marker symbols for black-and-white print). Tests in `cscripts/test_nwlsm_plots.do`.
- `nwlsmplot`: `labposition()` accepts `auto`, now the default: each label goes to the clock position around its marker with the fewest other markers and already placed labels under it (up to 150 actors; larger networks use position 1). A numeric `labposition()` works as before (`test_nwlsm_plots`).
- `nwlsmplot` draws with equal scale on both axes by default (one unit equally long on x and y; the range covers points, edges, draws, circles and cluster means with the same padding, `aspectratio()` follows the ranges), so that the variance circles of `circles` are round and distances are undistorted. `noequal` restores the square plot region with independent axis ranges. Test in `test_nwlsm_plots`.
- First stable release: the syntax, the stored results and the options are kept from here on within 1.x.
- `nwlsmplot`: new options `arrows` / `noarrows` (ties of directed networks as arrows from sender to receiver, the default for directed networks; shortened to the border of the marker), `clustermeans` and `circles` (posterior mean cluster means and circles with the square root of the posterior mean cluster variance as radius, as `plot.means` and `plot.vars` of latentnet's `plot.ergmm()`; fits with `clusters()`), `certainty` (with `clusters`: opacity of the markers by the largest posterior membership probability, four steps), `draws(#)` (a faint cloud of `#` evenly spaced posterior draws of the positions, centred and rotated or reflected to the minimum Kullback-Leibler positions; needs the draws still in memory from the last fit, checked against `e(Zmean)`), `labsize()`, `labposition()`, `noaxes`, `export(filename [, options])` (graph export; `saving()` works as a twoway option). Cluster colours of `clusters` now follow the cluster number.
- `nwlsmselect`: `graph`, `gname()`, `gopts()` plot the BIC and its parts (ties, positions, random effects) against the number of clusters.
- Dialogs: new `nwlsmselect.dlg` (opened from a button in `nwlsm.dlg`, as `nwlsm_estat.dlg` and `nwlsmplot.dlg`; the package has one menu entry in the core); the new options in `nwlsmplot.dlg`; `nwlsmselect.dlg` in `nwlsm.pkg`.
- Mata library rebuilt (Stata 17): `LsmPlotDraws()`, `LsmPlotDrawStore()`; `LsmPlotPrep()` takes an optional argument for the arrow shortening.
- Not added, compared with `plot.ergmm()`: pie markers (see `certainty`), density plots (`what("density")`), one-dimensional plots, 3-D plots, `Z.ref`, `zoom.on`, `cluster.col`.
- Tests: `test_nwlsm_plots` (every new option on an undirected and a directed fit, graphs exist, error paths, data in memory unchanged).

## [0.7.0] - 2026-11-19
- `estat bic`: the BIC of latentnet's `bic.ergmm()` for binary networks (Euclidean distance), computed at the minimum Kullback-Leibler positions and effects: ties given the positions (coefficients maximising the likelihood for those positions, penalty `p log(effective observations)`; `effobs(ties | dyads | actors)`), positions (normal likelihood without clusters; with `clusters()` the EM fit of a mixture of spherical normals with free variances and latentnet's penalty) and the random effects. `r(bic)` and its parts.
- `nwlsmselect`: fits the model for several numbers of clusters (`clusters(0 2 3 4)`, 0 = none), computes the BIC of each and lists the fits ranked by BIC; `refit` makes the best model the active one; results `r(table)`, `r(best)`. Help file `nwlsmselect.sthlp`.
- Agreement with latentnet 2.12.0: the BIC components computed from latentnet's own minimum Kullback-Leibler positions and effects are identical to latentnet's (ties part, effects parts, no-cluster positions part to 1e-3; Sampson monks, directed, and a planted-cluster network, undirected). In complete fits the overall BIC differs from latentnet's by at most 0.5 per cent (Sampson 382.2 against 382.7 without clusters, 373.8 against 372.6 with two and 337.7 against 336.8 with three clusters; planted-cluster network 833.8 against 833.6, 776.6 against 777.3, 654.1 against 656.9) and the ranking over the number of clusters is the same. Deviations (documented): our EM fit of the mixture can end in a better local maximum than latentnet's (planted-cluster network with four clusters: positions part 219.6 against 228.5 on latentnet's own positions); with sender and receiver effects the minimum Kullback-Leibler fit of the monk network has two local optima (sender and receiver effects of about 0.27 and 0.68 standard deviation, BIC about 398 to 402; or about 0.65 and 0.75, BIC about 440): latentnet 2.12.0 ends in the second in 3 of 12 seeds (BIC 455, 462 and 602 in the larger cases, 483 for seed 1) and nwlsm with one start in 3 of 8 seeds (442.8 for the seed of the reference); the first optimum has the higher objective, and 4 starts find it in all 16 seeds tried (2 starts: 14 of 16; 3: 15 of 16). Deliberate deviation from latentnet: `mklstarts()` now defaults to 4 when the model has `sender`, `receiver` or `sociality` (1 otherwise, results without effects unchanged); BIC with effects 396.9 to 399.5 against latentnet's 399.2; cost about 0.2 per cent on the monks (1.18 s) and on a directed network of 100 actors (29.4 s against 29.6 s) because the starts run in parallel. The BIC code itself is exact (see above), so the difference is the local optimum of the fit, not the BIC.
- `estat gof` for valued networks: `cutoff(#)` makes the structure statistics (degree, in- and out-degree, shared partners, geodesic distances) those of the network of the dyads whose value exceeds `#` (default 0 for the Poisson and binomial families, as before); after `family(normal)` they are available when `cutoff()` is given. Observed and simulated networks are cut alike.
- Persistent worker team for the passes over all dyads (updates of the coefficients, minimum Kullback-Leibler objective): the helper threads are created once per chain (or per fit) and sleep between passes instead of being created for every pass, so threads pay from networks of about 40 actors on (before: about 100). Results are unchanged for a fixed seed and identical for every `threads()`. n = 100 undirected network, one chain, 4 threads: 2.1 s against 2.5 s for 1000 draws.
- The plugin protocol is 6; the plugins for Linux and Windows must be rebuilt by CI (the macOS plugin is rebuilt).
- Dialogs: `bic`, `cutoff()` and the effective number of observations in `nwlsm_estat.dlg`.
- Help: worked example with the Lazega lawyers (`nwwebuse lazega`) in `nwlsm.sthlp`, `nwlsmselect.sthlp`.
- Tests: `test_nwlsm_bic` (against latentnet, `dev/ref_latentnet_bic.R`), `test_nwlsm_gof` (cutoff against an independent computation), `test_nwlsm_threads` (team: identical for 1, 2, 4, 8 threads and equal to the numbers of 0.6.0).
- Not implemented: the hierarchical influence model for several networks and the susceptibility indicator of Sweet and Adhikari 2020 (section 5, section 7), see TODO.md.

## [0.6.0] - 2026-11-19
- Latent space model for social influence (Sweet and Adhikari 2020, Psychometrika 85: 251-274), as an option of `nwlsm`: `influence(outcome lag [covariates])`, `neighbors(#)` (the G nearest actors in the latent space; default all), `weight(invdist | expdist)` (weights proportional to 1/distance as in the paper, or exp(-distance)), `obvar()` and `osigma()` (priors of the outcome coefficients and the error variance). The tie model and a Gaussian outcome model (outcome on a constant, the lagged outcome, other regressors and the distance-weighted mean of the others' lagged outcomes) are sampled jointly: Metropolis-Hastings steps for the positions with the change of the outcome log likelihood in the acceptance ratio (O(n) per move), Gibbs steps for the outcome coefficients and the error variance, all in the native plugin, with chains and threads (results identical for every `threads()`). It works with the covariates, random effects, clusters and families of the tie model; it cannot be combined with `bilinear`.
- Results: `e(b)`, `e(V)` (equations `network` and `outcome`), `e(summary)`, `e(rhat)`, `estat mcmcdiag` include the outcome coefficients; `sigma2_y` in `e(vsummary)`; `e(W)` (posterior mean weight matrix), `e(pred)`, `e(prob_positive)`, `savedraws()` with the outcome draws. `estat influence` (influence effect, probability of a positive effect, R-squared with and without the influence term, actors exerting most influence, `predict()`, `exposure()`, `exerted()`, `graph`); `nwlsmplot, size(influence)`.
- Deviations from the paper (documented in the help): the intercept of the tie model is estimated, not fixed at 2; the position variance has latentnet's prior; the outcome coefficients and the error variance are Gibbs steps instead of random-walk steps; default prior of the error variance inverse gamma(0.01, 0.01); tie covariates allowed; no hierarchical model for several networks and no susceptibility indicator.
- Dialogs: influence group in `nwlsm.dlg`, `influence` in `nwlsm_estat.dlg`, `size(influence)` in `nwlsmplot.dlg`.
- Tests: `test_nwlsm_infl_check` (outcome likelihood, weights and incremental updates against direct computation), `test_nwlsm_infl_rec_n50`, `_n100`, `_all` (simulation from the exact model, coverage of 95% intervals), `test_nwlsm_infl_nam` (against the exposure model with a fixed row-normalised weight matrix from `nwspmatrix` and `spregress`), `test_nwlsm_infl_post`.
- Validation (simulation from the exact model of the paper, 30 replications per scenario, 95% posterior intervals; ties by latent distance, outcome by the weighted lagged outcomes, true influence effect 1): n = 50, 10 nearest actors, inverse-distance weights: coverage of the influence effect 1.00, mean posterior mean 1.023 (sd over replications 0.35), coverage of the other outcome coefficients 0.93 to 1.00, error variance 0.97, correlation of true and estimated distances 0.92; n = 100: influence coverage 1.00, mean 1.016 (sd 0.17), others 0.93 to 0.97, distance correlation 0.97; n = 50, all other actors, exp(-distance) weights, undirected: influence coverage 0.90, mean 0.956 (sd 0.48: weak identification with all actors as neighbours). Against least squares with the fixed row-normalised observed network (`nwspmatrix`, `spregress`), 20 replications, n = 100: when the true weights are the observed network (b = 0.7) the fixed-network model gives 0.683 and the influence model 0.478 (same sign, attenuated because the latent-distance weights only approximate the observed network); when the weights depend on the latent positions (b = 1) the influence model gives 1.006 (rmse 0.11) and the fixed-network model 0.457 (rmse 0.57).
- The plugins for Linux and Windows must be rebuilt by CI (the macOS plugin is rebuilt).

## [0.5.0] - 2026-11-19
- Valued networks: `family(poisson | binomial | normal)` with `trials()` (number, network or matrix) for the binomial family and `dispvar()`, `dispdf()` (prior of the dispersion, defaults 1 and 3) for the normal family, for the Euclidean and bilinear terms with covariates, sender, receiver, sociality effects and clusters. Likelihoods, Metropolis updates, a Gibbs step for the dispersion and the minimum Kullback-Leibler fit (family-specific divergence of the posterior mean expected values; scaled by the posterior mean dispersion for the normal family) are in the native plugin. `e(P)` holds expected values; results `e(family)`, `e(trials)`, `e(dispvar)`, `e(dispdf)`; the dispersion is a row of `e(vsummary)`, `e(rhat)` and `savedraws()`. A valued network without `family()` is refused unless all ties equal 1.
- `estat gof`: goodness of fit as latentnet's `gof()` (degree, in- and out-degree, edgewise and dyadwise shared partners, geodesic distance, model statistics, distribution of values), simulating one network per selected posterior draw natively, independent of `threads()`; tables like nwergm's, `plot`, `r(gof_*)`. Deviation: latentnet 2.12.0 simulates undirected networks with too many ties, nwlsm draws one value per pair.
- `estat ppcheck`: calibration of the posterior mean predictions in groups, Brier score, AUC, log loss (binary) or RMSE, correlation, MAE (valued), `graph`.
- `estat mcmcdiag, graph`: trace plots by chain with the Gelman-Rubin statistic.
- Dialogs: family, trials and dispersion prior in `nwlsm.dlg`; gof, ppcheck and graph in `nwlsm_estat.dlg`.
- Tests: `test_nwlsm_valued` (latentnet agreement, Poisson, binomial, normal, directed and undirected), `test_nwlsm_check_valued`, `test_nwlsm_recovery_valued`, `test_nwlsm_valued_misc`, `test_nwlsm_gof` (against latentnet's gof statistics and distributions).
- The plugins for Linux and Windows must be rebuilt by CI (the macOS plugin is rebuilt).

## [0.4.0] - 2026-11-19
- `mklstarts()` now defaults to 1: the minimum Kullback-Leibler fit starts from the single closest draw, as in latentnet; several starts remain an option. The very weak ridge of the MKL fit is kept.
- Threads and chains, built into the plugin. `chains(#)` runs independent chains in parallel and pools their draws (`nsample()` is the total over all chains; each chain has its own burn-in and tuning; chain k has the seed `seed()` + 1000003 k; chains after the first start from over-dispersed positions). `estat mcmcdiag` shows the Gelman-Rubin statistic (also `e(rhat)`), effective sample sizes summed over the chains and the largest Geweke z. `threads(#)` (default: one per core) distributes the chains over threads; spare threads work inside a chain on the passes over all dyads (coefficient updates) and on the minimum Kullback-Leibler fit in networks of about 100 actors or more. Results for a given seed and `chains()` are identical for every `threads()` (`test_nwlsm_threads`). pthreads on macOS and Linux, `_beginthreadex` on Windows.
- Latent clusters: `clusters(G)` (G = 2 to 6), latentnet's mixture of spherical normals for the positions with its priors; memberships, cluster means, variances and mixing proportions are sampled by Gibbs steps; labels are corrected over the draws. Results `e(Q)`, `e(class)`, `e(cmeans)`, `e(lambda)`, one variance per cluster; `estat clusters`, `nwlsmplot, clusters`.
- Dialogs: `nwlsm.dlg`, `nwlsmplot.dlg`, `nwlsm_estat.dlg`.
- `savedraws()` also saves the variance of each cluster and the mixing proportions; `LsmSample()` returns `"class"`, `"lambda"` and `"chains"`.
- Tests: `test_nwlsm_clusters` (planted clusters, ARI against truth and latentnet, coefficients against latentnet), `test_nwlsm_threads`; the earlier tests were rerun with the new defaults. Run so far: Stata 17 BE on macOS only.
- Not implemented: valued networks (Poisson, binomial, Gaussian).

## [0.3.0] - 2026-11-19
- Random effects: `sender`, `receiver` (directed networks) and `sociality` (undirected and directed) with latentnet's priors (normal effects, scaled inverse chi-squared variance with scale 1 and 3 degrees of freedom; `sendervar()`, `senderdf()`, ... change them), random-walk Metropolis-Hastings updates of every effect with tuned step sizes and Gibbs updates of the variances, all in the native plugin. Results: `e(sender)`, `e(receiver)`, `e(sociality)`, `e(vsummary)`.
- Minimum Kullback-Leibler (MKL) positions are now the reported positions `e(Z)` (with `e(mkl_b)`, `e(mkl_effects)`), found in the plugin by a limited-memory BFGS maximisation of the likelihood of the posterior mean tie probabilities from the `mklstarts()` (default 5) draws closest to them. Deviations from latentnet: several starts, and a very weak ridge (1/1000 of the posterior precision) on positions and effects against runaway along flat directions. The mean of the draws aligned to the MKL positions is `e(Zmean)`; the posterior mean tie probabilities are `e(P)`.
- Bilinear latent term (`bilinear`, latentnet's `bilinear`).
- Post-estimation: `estat positions`, `estat mcmcdiag` (effective sample sizes and Geweke z-scores), `estat predict` (posterior mean tie probabilities as a valued network), and the plot command `nwlsmplot`.
- `savedraws()` now also saves the variance draws of the effects, and works with the intercept (it failed on the name `_cons` in 0.2.0).
- Tests run so far (Stata 17 BE on macOS only): `test_nwlsm_check` (likelihood, one-actor and one-effect updates, MKL gradient; 90 random states), `test_nwlsm_latentnet` (Sampson, random n = 40 with d = 2 and 3), `test_nwlsm_effects` (five models with sender, receiver, sociality, node covariate and bilinear terms against two latentnet chains each), `test_nwlsm_post`, `test_nwlsm_recovery`, `test_nwlsm_recovery_effects`, `test_nwlsm_errors`. Not run: Stata 18/19, Windows, Linux.
- Not implemented: latent clusters, valued networks.

## [0.2.0] - 2026-11-19
- First estimation command: `nwlsm netname, dim() edgecov() absdiff() nsample() burnin() interval() seed()` fits the Euclidean latent space model of latentnet (binary one-mode networks, undirected and directed) by MCMC in the native plugin `lsm_sim` (random-walk Metropolis-Hastings for the positions, one actor at a time, and for the coefficients; Gibbs update of the position variance; latentnet's default priors including the covariate-adjusted coefficient variance; step sizes tuned in pilot runs toward an acceptance rate of 0.234). Replay, `e()` results, posterior mean distance matrix `e(D)`, Procrustes-aligned mean positions `e(Z)`, `savedraws()`.
- Minimum Kullback-Leibler (MKL) positions of latentnet are NOT implemented yet; positions are the mean of the Procrustes-aligned draws.
- Not implemented in this version: sender/receiver effects, bilinear distance, clusters, valued networks, `estat`, plots.
- Run so far (Stata 17 BE on macOS only): `test_nwlsm_check` (log likelihood and one-actor update agree with a direct recomputation in 60 random states), `test_nwlsm_latentnet` (Sampson d = 2, random n = 40 with d = 2 and d = 3 against the latentnet reference), `test_nwlsm_recovery`, `test_nwlsm_errors`. Not run: Stata 18/19, Windows, Linux (the Linux and Windows plugins are built by the workflow in `.github/workflows`).

## [0.1.0] - 2026-11-19
- Repository created: version tooling, build workflow, help stub, design notes. No estimation command yet.
