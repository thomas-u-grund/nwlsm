{smcl}
{* *! version 1.3.1  10dec2026 author: Thomas Grund}{...}


{title:Title}

{p2colset 9 18 25 2}{...}
{p2col :nwame  {hline 2}}Additive and multiplicative effects models for networks (the model of the R package amen){p_end}
{p2colreset}{...}


{title:Syntax}

{p 8 16 2}
{cmd:nwame} {it:netname} [{it:netname2} {it:...}]{cmd:,} {opt fam:ily(string)} [{opt r(#)} {opt norvar} {opt nocvar} {opt nodcor} {opt nocon:stant} {opt sym:metric} {opt nonv:ar} {opt rep:licated}
{opt edge:cov(list)} {opt tve:dgecov(stems)} {opt row:cov(varlist)} {opt col:cov(varlist)} {opt odm:ax(#)} {opt nsc:an(#)} {opt bur:n(#)} {opt ode:ns(#)} {opt seed(#)} {opt save:draws(filename)}
{it:prior_options}]

{synoptset 22 tabbed}{...}
{synopthdr}
{synoptline}
{synopt :{opt fam:ily(string)}}the outcome family (required): {cmd:nrm} (normal), {cmd:tob} (tobit, values censored at 0), {cmd:bin} (binary, probit), {cmd:ord} (ordinal, rank likelihood), {cmd:cbin}
(binary, censored at a maximum out-degree), {cmd:frn} (fixed rank nomination), {cmd:rrl} (row rank likelihood), {cmd:poi} (counts, Poisson; no counterpart in R){p_end}
{synopt :{opt r(#)}}number of multiplicative dimensions, the u_i'v_j term; default {cmd:0}{p_end}
{synopt :{opt norvar}, {opt nocvar}}no sender (row) or no receiver (column) effects; {cmd:rrl} has no sender effects{p_end}
{synopt :{opt nodcor}}no correlation of the two values of a dyad{p_end}
{synopt :{opt nocon:stant}}no intercept; there is none for {cmd:ord} and {cmd:rrl}{p_end}
{synopt :{opt sym:metric}}the network is undirected (symmetric): one node effect, symmetric multiplicative effects, no dyad correlation (as {cmd:ame(symmetric = TRUE)}){p_end}
{synopt :{opt nonv:ar}}with {opt symmetric}: no node effects{p_end}
{synopt :{opt rep:licated}}use the model for replicated networks ({cmd:ame_rep()}) also for a single network; it is used automatically when several networks are listed{p_end}
{synopt :{opt tve:dgecov(stems)}}dyadic covariates that change with the network: the networks {it:stem}1, {it:stem}2, ... for the first, second, ... network listed{p_end}
{synopt :{opt edge:cov(list)}}dyadic covariates: networks of the same actors or Stata matrices with one row and one column per actor{p_end}
{synopt :{opt row:cov(varlist)}}numeric variables, one observation per actor in the order of the actors, that act on the sender side (x_i); {opt colcov()} on the receiver side (x_j){p_end}
{synopt :{opt odm:ax(#)}}{cmd:cbin}, {cmd:frn}: the maximum number of ties a row may send; default the largest observed out-degree{p_end}
{synopt :{opt nsc:an(#)}, {opt bur:n(#)}, {opt ode:ns(#)}}number of scans after the burn-in (default 10000), burn-in scans (default 500), and thinning: every {opt odens()} scan is kept (default
25){p_end}
{synopt :{opt seed(#)}}seed of the random numbers; default {cmd:1}{p_end}
{synopt :{opt save:draws(file)}}save the draws of the coefficients and the variance parameters as a data file{p_end}
{synopt :{opt nu0(#) s20(#)}}normal and tobit: inverse gamma prior of the error variance (defaults 1, 1){p_end}
{synopt :{opt eta0(#) kappa0(#) g(#) asp(0|1)}}degrees of freedom of the inverse Wishart priors of the covariance of the sender and receiver effects and of the multiplicative effects, scale of the
prior of the coefficients (g-prior), and the dyad-correlation prior (1: the density proportional to (1 - rho^2)^(-1/2), the default); defaults as in amen{p_end}
{synoptline}
{p2colreset}{...}


{title:Description}

{pstd}
{cmd:nwame} fits the additive and multiplicative effects model of Hoff (2005, 2015) and Hoff, Fosdick, Volfovsky and Stovel (2013) as implemented in the R package {it:amen} ({cmd:ame()}). A latent
value z_ij of the dyad (i, j) is the sum of
the linear predictor of the covariates, a sender effect a_i, a receiver effect b_j and a multiplicative term u_i'v_j with {opt r()} dimensions, plus an error; the two errors of a dyad (e_ij, e_ji)
have correlation rho.
The sender and receiver effects (a_i, b_i) have a joint normal distribution with covariance Sab, the multiplicative effects (u_i, v_i) have covariance Suv. The observed network is a function of the
latent values:
the values themselves (normal), the values above 0 (tobit), the sign of z_ij (binary probit), the rank order of all values (ordinal), the sign with at most {opt odmax()} ties in a row ({cmd:cbin}),
the ranks of at most {opt odmax()} nominations of a row ({cmd:frn})
and the ranks of the nominations within a row ({cmd:rrl}). The sender and the receiver effects of an actor are allowed to be correlated, so the model captures the in-degree and out-degree
heterogeneity, reciprocity and,
through u_i'v_j, stochastic equivalence and transitivity, without positions in a metric space (compare {help nwlsm}, which has a distance term).

{pstd}
{it:netname} is a one-mode network of the nwcommands family, directed (or undirected with {opt symmetric}), binary or valued (a value below or equal to 0 is no tie for the binary families; for the
rank families the values are the ranks, ties are broken at random). Dyads with a missing value are treated as not observed.
The diagonal is ignored. {cmd:nwame} is a Gibbs sampler written in C (the plugin of {help nwlsm}) with the full conditional distributions and the default priors of {cmd:amen::ame()} (version
1.4): truncated normal draws of the latent values given the partner value of the dyad,
one Gaussian draw of the coefficients and effects together, the multiplicative effects column by column, inverse Wishart draws of Sab and Suv, and a Metropolis step for rho. It reproduces {cmd:ame()}
up to Monte Carlo error: the
posterior means and standard deviations of the coefficients and of the variance parameters agree for the normal, binary, ordinal, censored binary, fixed rank nomination and row rank likelihood
families (with and without multiplicative effects and missing dyads), and the draws have the same distribution. The tobit family is checked by recovery of simulated values only: {cmd:ame()} keeps the
diagonal and the missing cells fixed at their start values under {cmd:tob}. For missing dyads of the normal family {cmd:ame()} draws the missing value without conditioning on the observed partner
value of the dyad; {cmd:nwame} conditions on it (the two agree when both values of a dyad are missing).

{pstd}
{it:Replicated networks.} If several networks of the same actors are listed they are fitted jointly (the model of {cmd:ame_rep()}): the sender and receiver effects, the multiplicative effects, the
coefficients, the dyad correlation and the error variance are shared, every network has its own latent values.
Row, column and edge covariates are the same for all networks; {opt tvedgecov()} gives a dyadic covariate for each network. The tobit family is not available. {cmd:ame_rep()} of {cmd:amen} 1.4.5 uses
the out-degrees of the first network for all networks in the families {cmd:cbin} and {cmd:frn}; {cmd:nwame} uses those of each network, so the two differ when the networks have rows with fewer than
{opt odmax()} ties. The replicated-networks and the symmetric model reproduce {cmd:ame_rep()} and {cmd:ame(symmetric = TRUE)} up to Monte Carlo error.

{pstd}
{it:Symmetric networks.} With {opt symmetric} the sender and receiver effects are one node effect and the multiplicative term is u_i' L u_j with a diagonal L; the dyad correlation is held near one
during the run, as in {cmd:ame(symmetric = TRUE)}.
The coefficient of a node covariate ({opt rowcov()}) is the average of its sender and receiver coefficient. The posterior mean of the multiplicative term is {cmd:e(UVPM)}; {cmd:e(Ufac)} and
{cmd:e(Lval)} are the eigenvectors and eigenvalues of largest absolute value.

{pstd}
{it:Poisson.} {cmd:family(poi)} models counts, y_ij ~ Poisson(exp z_ij), with the same linear predictor, effects and errors for z_ij (the error variance is estimated as for {cmd:nrm}). {cmd:amen} has
no count family: there is no counterpart in R. The sampler was checked against the exact posterior of a five-actor network
(numerical integration) and by recovering simulated parameters.

{title:Remarks}

{pstd}
Under {cmd:rrl} the covariates of the row (sender side) are not identified, only differences within a row matter; their posterior is the prior. The multiplicative effects are identified up to rotation
and reflection: use {cmd:e(UVPM)}, the posterior mean of u_i'v_j.
Run enough scans: a binary network of 30 actors takes about a second per thousand scans; the {cmd:MC s.e.} column is the Monte Carlo standard error of the posterior mean (batch means).


{title:Stored results}

{pstd}{cmd:nwame} stores the posterior means in {cmd:e(b)} and the posterior covariance in {cmd:e(V)} of the coefficients, and

{synoptset 20 tabbed}{...}
{synopt :{cmd:e(coeftable)}}mean, standard deviation, MC s.e., 2.5% and 97.5% quantiles of the coefficients{p_end}
{synopt :{cmd:e(vc)}}the same for the variance parameters va, cab, vb, rho and ve (ve only for {cmd:nrm} and {cmd:tob}){p_end}
{synopt :{cmd:e(APM)}, {cmd:e(BPM)}}posterior means of the sender and receiver effects{p_end}
{synopt :{cmd:e(UVPM)}}posterior mean of u_i'v_j{p_end}
{synopt :{cmd:e(YPM)}}posterior mean of networks simulated from the model (as {cmd:YPM} of amen){p_end}
{synopt :{cmd:e(Ufac)}, {cmd:e(Vfac)}}the last draw of the multiplicative effects{p_end}
{synopt :{cmd:e(nsave)}}number of draws kept{p_end}
{synopt :{cmd:e(N_networks)}, {cmd:e(symmetric)}, {cmd:e(replicated)}}number of networks; 1 if the model is symmetric; 1 if the replicated-networks model was used{p_end}
{p2colreset}{...}

{pstd}The draws are kept in the Mata matrix {cmd:__nwame_dr} (columns: the coefficients, Sab11, Sab12, Sab22, rho, ve) and saved with {opt savedraws()}.


{title:Example}

{phang2}{cmd:. nwwebuse sampson}{p_end}
{phang2}{cmd:. nwame sampson, family(bin) r(1) nscan(5000)}{p_end}


{title:References}

{p 4 8 2}Hoff, P. D. 2005. Bilinear mixed-effects models for dyadic data. {it:Journal of the American Statistical Association} 100: 286-295.{p_end}
{p 4 8 2}Hoff, P. D., B. Fosdick, A. Volfovsky and K. Stovel. 2013. Likelihoods for fixed rank nomination networks. {it:Network Science} 1: 253-277.{p_end}
{p 4 8 2}Hoff, P. D. 2015. Multilinear tensor regression for longitudinal relational data. {it:Annals of Applied Statistics} 9: 1169-1193.{p_end}


{title:Author}

{pstd}Thomas U. Grund, RWTH Aachen University. Part of the {help nwlsm} package.{p_end}

{hline}
{pstd}{it:nwlsm version 1.3.1, 10 December 2026}{p_end}{* nwversion}
