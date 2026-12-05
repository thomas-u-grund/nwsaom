cscript

* RSiena's constraints between two dependent networks (higher, disjoint, atLeastOne; sienaDataCreate detects them from the data). Here the best-friends
* network is a subset of the friends network in both waves ("friends higher than best friends"). Reference: dev/saom_constraints.R (RSiena 1.6.14, mean of
* five seeds): rates 2.23 and 0.897; friends: density -0.39, reciprocity 0.023; best friends: density 0.523, reciprocity 1.096. Monte Carlo tolerance 0.4.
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
quietly foreach w in f1 f2 b1 b2 {
	import delimited "dev/saom_constr_`w'.csv", clear
	nwset v1-v30, name(`w') directed
}
nwsaom multinet, net1(f1 f2) net2(b1 b2) eff1(outdegree reciprocity) eff2(outdegree reciprocity) seed(3)
matrix b = e(b)
matrix list b
assert abs(b[1, 1] - (-0.39)) < 0.4
assert abs(b[1, 2] - 0.023) < 0.4
assert abs(b[1, 3] - 0.523) < 0.4
assert abs(b[1, 4] - 1.096) < 0.4
di "PASS constraints: friends higher than best friends, estimates equal RSiena's within Monte Carlo error"

quietly nwsaom multinet, net1(f1 f2) net2(b1 b2) eff1(outdegree reciprocity) eff2(outdegree reciprocity) seed(3) noconstraints
matrix b2 = e(b)
assert abs(b2[1, 3] - b[1, 3]) > 0.5
di "PASS noconstraints simulates without the constraint (a different estimate for the best-friends density)"

* with a co-evolving behavior (RSiena 1.6.14, dev/saom_constraints_beh.R, five seeds): friends density -0.387, reciprocity 0.023; best friends 0.517, 1.085; behavior linear -0.124, quadratic 0.108
nwclear
quietly foreach w in f1 f2 b1 b2 {
	import delimited "dev/saom_constr_`w'.csv", clear
	nwset v1-v30, name(`w') directed
}
import delimited "dev/saom_constr_bh1.csv", clear
rename h h1
quietly save "`c(tmpdir)'/__cb1.dta", replace
import delimited "dev/saom_constr_bh2.csv", clear
rename h h2
quietly merge 1:1 _n using "`c(tmpdir)'/__cb1.dta", nogen
nwsaom multinet, net1(f1 f2) net2(b1 b2) behavior(h1 h2) eff1(outdegree reciprocity) eff2(outdegree reciprocity) beheff1(linear quadratic) seed(3)
matrix bb = e(b)
matrix list bb
assert abs(bb[1, 1] - (-0.387)) < 0.45
assert abs(bb[1, 3] - 0.517) < 0.45
assert abs(bb[1, 4] - 1.085) < 0.45
assert abs(bb[1, 5] - (-0.124)) < 0.45
assert abs(bb[1, 6] - 0.108) < 0.45
di "PASS constraints with a co-evolving behavior: estimates equal RSiena's within Monte Carlo error"
