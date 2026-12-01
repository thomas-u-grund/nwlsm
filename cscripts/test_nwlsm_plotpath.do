* nwlsmplot keeps backslashes in its options (Windows paths). Up to 1.0.8 the helper that reads noarrows rebuilt the
* option string one character at a time, and a backslash swallowed what followed it: C:\Users\a.png became C:ssers...
capture program drop nwlsmplot
capture program drop _nwlsmplot_fixno
run nwlsmplot.ado

capture program drop lsmt_same
program lsmt_same
	_nwlsmplot_fixno `0'
	local got `"`r(cmd)'"'
	if `"`got'"' != `"$LSM_WANT"' {
		di as error `"FAIL: got `got'"'
		exit 9
	}
end

global LSM_WANT `", export("C:\Users\thoma\new folder\a.png") name(c1)"'
lsmt_same , export("C:\Users\thoma\new folder\a.png") name(c1)
global LSM_WANT `", export(C:\Users\thoma\b.png, width(600))"'
lsmt_same , export(C:\Users\thoma\b.png, width(600))
global LSM_WANT `", arrowsoff export("C:\x\noarrows\c.png")"'
lsmt_same , noarrows export("C:\x\noarrows\c.png")
global LSM_WANT `", title("a\b") arrowsoff"'
lsmt_same , title("a\b") noarrows
di "PASS test_nwlsm_plotpath"

* export() with a folder name that contains a space, quoted or not (r(198) up to 1.0.8)
do cscripts/nwlsm_testlib.do
lsmt_mknet und, edges("$LSM_REPO/dev/ref/clu45_edges.csv") n(45) dir(0)
quietly nwlsm und, dim(2) clusters(2) seed(3) nsample(400) burnin(500)
local out "$LSM_SCRATCH/out dir"
capture mkdir "`out'"
capture erase "`out'/s1.png"
capture erase "`out'/s2.png"
nwlsmplot, export("`out'/s1.png") name(sp1)
confirm file "`out'/s1.png"
nwlsmplot, export("`out'/s2.png", width(600)) name(sp2)
confirm file "`out'/s2.png"
erase "`out'/s1.png"
erase "`out'/s2.png"
di "PASS test_nwlsm_plotpath (folder with a space)"
