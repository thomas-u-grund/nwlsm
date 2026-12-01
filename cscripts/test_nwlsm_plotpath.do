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
