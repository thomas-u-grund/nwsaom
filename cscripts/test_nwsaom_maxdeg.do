cscript

* RSiena's MaxDegree (sienaAlgorithmCreate(MaxDegree = c(fr = 5)); s50 waves 1-2; dev/saom_maxdeg.R, mean of five seeds): density -2.214, reciprocity 2.46
* (without the limit -2.25, 2.472: the limit hardly binds in these data). Monte Carlo tolerance 0.3.
local nwcore : env NWCORE
if `"`nwcore'"' == "" {
	di as error "set the environment variable NWCORE to the directory of the nwcommands (core) package"
	exit 198
}
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
quietly do `"`nwcore'/unw_core.do"'
do unw_saom.do
nwclear
quietly forvalues w = 1/2 {
	import delimited "dev/saom_bi_w`w'.csv", clear
	nwset v1-v50, name(s`w') directed
}
nwsaom, waves(s1 s2) outdegree reciprocity maxdegree(5) seed(3)
assert abs(el(e(b), 1, 1) - (-2.214)) < 0.3 & abs(el(e(b), 1, 2) - 2.46) < 0.3
di "PASS maxdegree: estimates equal RSiena's within Monte Carlo error"
capture nwsaom, waves(s1 s2) outdegree reciprocity maxdegree(5) ml seed(3)
assert _rc == 198
capture nwsaom, waves(s1 s2) outdegree reciprocity maxdegree(-1) seed(3)
assert _rc == 198
di "PASS maxdegree: refusals"
