cscript

* estat gof after a two-mode fit: degree distributions of the actors-by-events network. Reference: sienaGOF in RSiena 1.6.14 on the same data
* (dev/saom_gof_twomode.R): outdegree p = 0.60, indegree p = 0.69 (both fit).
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
forvalues w = 1/2 {
	quietly import delimited "dev/saom_twomode_w`w'.csv", clear varnames(1)
	mkmat v1-v20, matrix(T`w')
}
clear
forvalues w = 1/2 {
	nwset, mat(T`w') bipartite name(tm`w') nooutput
}
quietly nwsaom, wave1(tm1) wave2(tm2) outdegree indegpopularity cycle4 k0(30) k3(150) seed(3)
estat gof, nsim(100) seed(5)
assert r(p_outdegree) > 0.05 & r(p_indegree) > 0.05
assert r(mhd_outdegree) < 1e4 & r(mhd_indegree) < 1e4
di "PASS estat gof after a two-mode fit: outdegree and indegree fit, as sienaGOF"
capture estat gof, nsim(10) stats(geodesic)
assert _rc == 198
di "PASS estat gof after a two-mode fit: geodesic is refused"
