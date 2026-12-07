* Fixed-seed regression harness (not a test): fits a set of models and writes the numbers (coefficients, summaries, variance parameters,
* log likelihood, MKL results, positions, tie probabilities) to the csv named by the environment variable REG_OUT.
* Run it from the root of a checkout, once with the old release and once with the new code, then compare the two files (cscripts/regress_compare.py).
do cscripts/nwlsm_testlib.do
local out : env REG_OUT
file open fh using `"`out'"', write text replace
capture program drop reg_dump
program reg_dump
	args fh case
	tempname M
	foreach m in b summary vsummary mkl_b Z P D {
		capture matrix `M' = e(`m')
		if _rc continue
		forvalues i = 1/`=rowsof(`M')' {
			forvalues j = 1/`=colsof(`M')' {
				file write `fh' "`case',`m',`i',`j'," %24.14e (`M'[`i', `j']) _n
			}
		}
	}
	foreach s in ll_mean ll_sd mkl_obj mkl_iter prior_scale prior_df ll {
		if e(`s') < . file write `fh' "`case',`s',0,0," %24.14e (e(`s')) _n
	}
end
local ref "$LSM_REPO/dev/ref"
lsmt_mknet pn, edges("`ref'/ncov_dir_edges.csv") n(30) dir(1)
lsmt_mknet un, edges("`ref'/clu45_edges.csv") n(45) dir(0)
lsmt_mkvnet pois, y("`ref'/pois30_y.csv") dir(0)
local o nsample(300) burnin(300) seed(11)
quietly nwlsm pn, `o'
reg_dump fh pn_plain
quietly nwlsm pn, `o' dim(3)
reg_dump fh pn_d3
quietly nwlsm pn, `o' sender receiver
reg_dump fh pn_sr
quietly nwlsm pn, `o' bilinear
reg_dump fh pn_bil
quietly nwlsm pn, `o' betavar(2) zvar(3) zdf(5)
reg_dump fh pn_prior
quietly nwlsm un, `o' sociality
reg_dump fh un_soc
quietly nwlsm un, `o' clusters(3)
reg_dump fh un_cl3
quietly nwlsm un, `o' clusters(2) bilinear
reg_dump fh un_cl2bil
quietly nwlsm un, `o' clusters(6) dim(3)
reg_dump fh un_cl6
quietly nwlsm un, nsample(400) burnin(300) seed(5) chains(2) threads(2)
reg_dump fh un_chains
quietly nwlsm pois, `o' family(poisson)
reg_dump fh pois_fit
quietly nwlsm pn, mle seed(3)
reg_dump fh pn_mle
quietly nwlsm un, `o' mle
reg_dump fh un_mle
file close fh
display "REG DONE"
