* Node variables are read from and written to the rows of their nodes, also when the data have been sorted
do cscripts/nwlsm_testlib.do

capture program drop _sorted
program _sorted
	set seed 11
	generate double _u = runiform()
	sort _u
	drop _u
end

nwwebuse lazega, nwclear
nwlsm lazega_fr, dim(2) seed(1) nsample(500) burnin(1000)
estat positions, generate(a) nolist
sort _nwnode
tempfile ref
quietly save "`ref'"

* write positions into sorted data
nwwebuse lazega, nwclear
nwlsm lazega_fr, dim(2) seed(1) nsample(500) burnin(1000)
_sorted
estat positions, generate(a) nolist
sort _nwnode
foreach v of varlist a1 a2 {
	rename `v' new_`v'
}
quietly merge 1:1 _nwnode using "`ref'", keepusing(a1 a2) assert(match) nogenerate
assert reldif(a1, new_a1) < 1e-6
assert reldif(a2, new_a2) < 1e-6
display "PASS estat positions, generate() on sorted data"

* a plot with node variables on sorted data, and the covariate checks
nwwebuse lazega, nwclear
nwlsm lazega_fr, dim(2) absdiff(age) seed(1) nsample(500) burnin(1000)
matrix b1 = e(b)
nwwebuse lazega, nwclear
_sorted
nwlsm lazega_fr, dim(2) absdiff(age) seed(1) nsample(500) burnin(1000)
matrix b2 = e(b)
assert mreldif(b1, b2) < 1e-8
display "PASS absdiff() on sorted data"
_sorted
nwlsmplot, color(office) size(seniority)
quietly count if _nwnode != "" in 1/71
assert r(N) == 71
_nwsyntax lazega_fr, max(1) other(o)
mata: st_local("first", `onetobj'->get_nodenames()[2])
assert _nwnode[2] == "`first'"
display "PASS nwlsmplot color() size() align the data"
