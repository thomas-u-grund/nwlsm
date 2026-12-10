{smcl}
{* *! version 1.3.1  10dec2026 author: Thomas Grund}{...}


{title:Title}

{p2colset 9 22 29 2}{...}
{p2col :nwlsmhier  {hline 2}}Hierarchical latent space model for social influence in several networks{p_end}
{p2colreset}{...}


{title:Syntax}

{p 8 16 2}
{cmd:nwlsmhier} {it:net1 net2} [{it:...}]{cmd:,} {opt group(varname)} {opt inf:luence(varlist)} [{opt hit:er(#)} {opt hbur:n(#)} {opt hpr:oposals(#)} {opt taup:rior(a b)} {opt hseed(#)}
{opt obv:ar(#)} {it:nwlsm_options}]

{pstd}
The variables of {opt influence()} (outcome, lagged outcome, covariates) are in one data set with one observation per actor of every network; {opt group()} says which network an observation belongs to
(the values in increasing order correspond to the networks in the order listed). All other options of {help nwlsm} (such as {opt dim()}, {opt neighbors()}, {opt nsample()}) apply to every network.


{title:Description}

{pstd}
{cmd:nwlsmhier} extends the social influence model of {help nwlsm} ({opt influence()}) to J networks (schools, villages, firms). Every network has its own latent space, ties and error variance. The
coefficients
of the outcome equation, including the influence effect, are hierarchical: beta_j ~ N(mu, diag(tau^2)) across the networks, with a vague normal prior for mu and an inverse gamma prior {opt tauprior()}
(default 2 1) for tau^2.
Networks with little information are shrunk toward the common mean (partial pooling).

{pstd}
There is no counterpart in R: the model is the design of this package. The estimation reuses the posterior draws of the separate fits: given mu and tau^2, the coefficients of network j are updated by
independence
Metropolis steps over the draws of network j, with the acceptance ratio N(beta | mu, tau^2) / N(beta | 0, {opt obvar()}), which removes the separate-fit prior exactly; mu and tau^2 are drawn from
their conjugate distributions.
A stored draw carries the positions and the error variance of its network along, so the layer acts on the joint posterior; the result is exact up to the Monte Carlo error of re-using a finite number
of draws (use many draws per network, {opt nsample()}, when the variation between the networks is small). The step is checked against the exact posterior of a normal hierarchical model (numerical
integration) and the command by simulation recovery.


{title:Stored results}

{synoptset 20 tabbed}{...}
{synopt :{cmd:e(b)}, {cmd:e(V)}}posterior mean and covariance of mu{p_end}
{synopt :{cmd:e(mu_table)}, {cmd:e(tau_table)}}mean, sd, MC s.e., 2.5% and 97.5% quantiles of mu and of tau{p_end}
{synopt :{cmd:e(beta_hier)}, {cmd:e(beta_hier_sd)}}partially pooled posterior mean and sd of the coefficients of every network (rows: networks){p_end}
{synopt :{cmd:e(beta_unpooled)}}posterior means of the separate fits{p_end}
{synopt :{cmd:e(accept)}}acceptance rate of the Metropolis steps{p_end}
{p2colreset}{...}


{title:Author}

{pstd}Thomas U. Grund, RWTH Aachen University. Part of the {help nwlsm} package.{p_end}

{hline}
{pstd}{it:nwlsm version 1.3.1, 10 December 2026}{p_end}{* nwversion}
