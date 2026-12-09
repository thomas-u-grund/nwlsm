# Zenodo record for the nwlsm manual

Metadata of the Zenodo record of the manual (all-versions DOI 10.5281/zenodo.24398243). For the series 1.3 the record gets a **new version**: open the record, choose *New version*, replace the PDF, set the version label "1.3" and the publication date, update the description below and publish. Nothing has been uploaded by the preparation of this file.

**Labelling.** The title and the citation of the manual contain no version number. The Zenodo version label is the series "X.Y" (here "1.3"; internal to Zenodo, not part of the citation), and the description says that the manual describes nwlsm X.Y.x. The PDF title page has one line saying which series it describes (`\manualseries`); the exact package version of the examples is `\pkgversion`. The citation uses the all-versions DOI (master RELEASING.md B.10). The software version is cited separately, as printed by `nwlsm version`.

**Patch releases.** The manual of the series 1.3 holds for 1.3.x; a patch release changes no documented option or number. A new Zenodo version only for 1.4 or 2.0 with changed documented behaviour (then change `\manualseries`).

## Metadata

**Title.** nwlsm: Latent space models for networks in Stata. Manual

**Version.** 1.3 (the series label, internal to Zenodo: the manual describes nwlsm 1.3.x; not part of the citation)

**Publication date.** The day of the upload.

**Resource type.** Publication, sub-type Software documentation (as the nwsaom and nwergm records).

**Creators.** Grund, Thomas U. (RWTH Aachen University), ORCID 0000-0001-6751-5429 (as on the other records; remove it in the form if the author does not want it).

**License.** Creative Commons Attribution 4.0 International (CC-BY-4.0), as the other manual records. The code stays under GPL-3.0-only.

**Access.** Open.

**Description** (plain text, one paragraph):

> This is the user manual and reference of nwlsm, series 1.3 (examples produced with version 1.3.0 and the nwcommands core 3.52.5), a Stata package for latent space models of networks: models in which every actor has a position in a latent space of one to ten dimensions and the probability of a tie depends on the distance between the positions (Euclidean model), on their squared distance or on their inner product (bilinear model). nwlsm builds on the nwcommands core package and follows the R package latentnet (Krivitsky and Handcock) in its model, priors, minimum Kullback-Leibler positions, latent clusters (2 to 12) and BIC, and the latent space model of Hoff, Raftery and Handcock; it adds the covariate terms of the R package ergm, the latent space model for social influence of Sweet and Adhikari, and nwame, the additive and multiplicative effects model of the R package amen. The posterior is sampled by MCMC in a compiled plugin, with parallel chains. The manual describes the installation, the model and its priors (including the prior mean and variance of single coefficients and the hyperparameters of the clusters), the data and the syntax, every option, worked examples (the karate club, Sampson's monks, the Lazega law firm, and simulated data) for covariates, the covariate terms of ergm, random sender, receiver and sociality effects, the bilinear term, the squared Euclidean distance, latent clusters and the choice of their number by BIC, valued networks (Poisson, binomial, normal) and social influence, additive and multiplicative effects models, post-estimation, diagnostics and goodness of fit, the plot options, the comparison of models, the validation against latentnet, ergm and amen and by simulation, and the limits of the package. nwlsm requires the nwcommands core package (version 3.26.0 or later) and Stata 17 or later and is meant for researchers who work in Stata. It is not a replacement for latentnet, which remains the reference implementation, and it is not affiliated with or endorsed by its authors. The software is free software under the GNU General Public License, version 3. The package and the manual were prepared with the help of an AI coding assistant working under the author's direction, as stated in the manual. Please cite this manual (all-versions DOI) and report the exact version printed by nwlsm version.

**Keywords.** Stata; nwcommands; nwlsm; latent space model; latent position model; social network analysis; Bayesian; MCMC; latent clusters; social influence; latentnet

**Language.** English

**Related identifiers.** (relation, identifier, type)

| Relation | Identifier | Type |
|---|---|---|
| Is supplement to | https://github.com/thomas-u-grund/nwlsm/releases/tag/v1.3.0 | URL |
| Is supplement to | https://github.com/thomas-u-grund/nwlsm | URL |
| Requires | https://github.com/thomas-u-grund/nwcommands | URL |
| Is related to (manual of the sibling package nwsaom) | 10.5281/zenodo.23623807 | DOI |
| Is related to (manual of the sibling package nwergm) | 10.5281/zenodo.23661331 | DOI |

The first identifier points to the GitHub release v1.3.0: confirm that this release is published before the upload (if the package has a later 1.0.x release by then the manual still holds; use the tag you want to point to). The two sibling links are optional.

**Other fields.** Funding: none. Communities: none.

## Steps for the owner

1. Read the PDF once (`manual/nwlsm_manual.pdf`); the new listings of the series 1.3 were produced with Stata 17 on macOS with version 1.3.0 of the package and core 3.52.5.
2. On zenodo.org open the record (all-versions DOI above), choose *New version*, upload the PDF, set the label "1.3" and the date, paste the description above and publish.
3. Commit the rebuilt PDF (`git add -f manual/nwlsm_manual.pdf`).
