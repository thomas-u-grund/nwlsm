# nwlsm

<!--version-->**Version 1.3.1** (released 10 December 2026)<!--/version-->

Latent space models for networks in Stata, fitted by MCMC in a native C plugin. Part of the [nwcommands](https://nwcommands.org) family of Stata packages for network analysis.

## What it does

`nwlsm` places the actors of a network in a low-dimensional latent space so that actors close to each other are likely to be tied. It follows the latent space model of Hoff, Raftery and Handcock (2002) as implemented in the R package `latentnet` (version 2.12.0, function `ergmm`). The positions, the coefficients and the variance parameters are drawn from their joint posterior by MCMC.

- Euclidean and bilinear latent space models for undirected and directed one-mode networks; two-mode networks with the ergm covariate terms.
- Binary ties, and valued ties (Poisson, binomial, normal: `family()`, `trials()`).
- Covariates and effects as in latentnet: `edgecov()`, `absdiff()`, `nodefactor()`, `nodematch()` and the other ergm terms, `sender`, `receiver`, `sociality`, `density`, `meandeg`; self-loop dyads (`loops`, `loopcov()`, `loopfactor()`).
- Latent clusters (`clusters()`), several chains with Gelman-Rubin diagnostics, threads, minimum Kullback-Leibler positions.
- Postestimation: `estat positions | mcmcdiag | clusters | predict | gof | ppcheck | bic`, `nwlsmselect` (number of clusters by BIC), plots (`nwlsmplot`) and dialogs (`db nwlsm`).
- Latent space model for social influence of Sweet and Adhikari (2020), an option of the same command: `influence()` fits the tie model and a linear model for an actor-level outcome whose regressors include distance-weighted lagged outcomes of the other actors, jointly; `estat influence` summarises the influence effect. `nwlsmhier` fits it to several networks with a hierarchical layer.
- `nwame` fits the additive and multiplicative effects model of the R package `amen`.

## Install

Install the core package first, then nwlsm (Stata 17 or later; Stata/BE is enough):

```stata
. net install nwcommands, from(https://nwcommands.org/net/) replace
. net install nwlsm, from(https://raw.githubusercontent.com/thomas-u-grund/nwlsm/main/) replace
```

`nwlsm` needs nwcommands (core) version 3.26.0 or later. `nwinstall, modelpkg(nwlsm)` installs it from within the core, and `nwinstall, everything` installs the core and all model packages. For a given release, point `from()` at its tag, for example `from(https://raw.githubusercontent.com/thomas-u-grund/nwlsm/vX.Y.Z/)` (the tags are listed under Releases). `nwlsm version` shows the package, core and plugin versions. The package ships compiled plugins for macOS, Linux and Windows, with the C source in `native/`; if a plugin or the Mata library does not load in your Stata, `nwinstall, buildplugin(nwlsm)` and `nwinstall, buildmata(nwlsm)` rebuild them.

## Example

Zachary's karate club (shipped with the core, loaded with `nwwebuse`): a two-dimensional Euclidean latent space model, two chains of 1,000 draws each after a burn-in of 5,000 sweeps.

```stata
. nwwebuse zachary, nwclear
. nwlsm zachary_bin, dim(2) nsample(2000) burnin(5000) interval(10) chains(2) seed(1)
. estat mcmcdiag
```

```
Latent space model (Euclidean distance; bernoulli family), posterior by MCMC
Network: zachary_bin (34 actors, undirected)       Latent dimensions: 2
Draws: 2000  burn-in: 5000  interval: 10           Seed: 1
Chains: 2 (1000 draws each, pooled)
Posterior mean log likelihood:  -171.186 (sd  7.900)
------------------------------------------------------------------------------
                              Mean        Sd   MC s.e.  Lower 95% Upper 95%
------------------------------------------------------------------------------
_cons                       0.9781    0.3592    0.0238     0.2863    1.7232
------------------------------------------------------------------------------
Variance parameters (posterior):
sigma2                      4.5187    1.4434    0.0856     2.3388    7.9381
------------------------------------------------------------------------------
Acceptance rate of the latent positions: 0.237
Gelman-Rubin statistic: largest value  1.009 (see estat mcmcdiag)
```

(Output shortened: the dashed rules at the top and the closing notes are left out.) `estat mcmcdiag` gives effective sample sizes, Geweke statistics and the Gelman-Rubin statistic (Rhat 1.004 to 1.009 here), `estat positions` the positions, and `nwlsmplot` draws them. The positions are identified up to rotation, reflection and translation only.

## Compared with latentnet

`nwlsm` covers all 32 dyad-independent covariate terms of latentnet (the ergm terms, including self-loop dyads, `density` and `meandeg`; as in latentnet, `density` and `meandeg` replace the intercept). The design matrices equal those of latentnet, and fits agree with `ergmm` on the test networks. It is not a full replacement. Limits: with self-loops `influence()`, `estat gof | ppcheck | bic | impute | influence` and `nwlsmselect` are not available. latentnet 2.12.0 cannot fit covariates of a two-mode network, so those fits are checked by recovering simulated coefficients instead. The influence model has no counterpart in latentnet; it is checked by simulation from the exact model and against the linear network autocorrelation model. The package is young: use it alongside latentnet where the result matters, and report what you find.

## Documentation

- Manual (PDF with the worked examples): `manual/nwlsm_manual.pdf` in this repository, and archived at Zenodo, <https://doi.org/10.5281/zenodo.24398243>.
- Help in Stata: `help nwlsm` once installed.
- Website: <https://nwcommands.org/nwlsm/> (what it is, install, tutorials, how to cite), [speed](https://nwcommands.org/nwlsm/speed/)
- Tutorials: <https://nwcommands.org/tutorials/nwlsm/>
- The nwcommands family of packages: <https://nwcommands.org> and the core repository <https://github.com/thomas-u-grund/nwcommands>.

## How to cite

See `CITATION.cff` (GitHub shows a "Cite this repository" box). Cite the manual by its all-versions DOI, <https://doi.org/10.5281/zenodo.24398243>, together with the package version printed by `nwlsm version`. For the influence model cite Sweet and Adhikari (2020), Psychometrika 85: 251-274.

## Tests

The tests are Stata do-files in `cscripts/`. Point `NWCORE` at a checkout or installed copy of the core package and run from the root of this repository:

    NWCORE=/path/to/nwcommands cscripts/run_tests.sh

Each test runs in its own Stata process (`-e`); the runner prints the number of `PASS` lines and any Stata error per test. Comparisons with R `latentnet` and `amen` are in `dev/`.

## Contributing and issues

Bug reports, questions and suggestions are welcome as [GitHub issues](https://github.com/thomas-u-grund/nwlsm/issues). Please include the output of `nwlsm version` and a small example that reproduces the problem.

## License and author

GNU General Public License, version 3 (see `LICENSE`; `NOTICE.md` says what the package is derived from). Author: Thomas U. Grund, RWTH Aachen University, <https://www.grund.co.uk>.
