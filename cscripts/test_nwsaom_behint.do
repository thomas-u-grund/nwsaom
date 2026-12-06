cscript

* Interaction of behavior effects (RSiena's includeInteraction on behavior effects): beheff(quadratic#avalt) in a single-network co-evolution model.
* Reference: dev/saom_behint.R (RSiena 1.6.14, s50 with alcohol, mean of five seeds): friendship density -2.355, reciprocity 2.817; behavior linear 0.305,
* quadratic -0.519, avAlt 1.252, quadratic x avAlt 0.110. Monte Carlo tolerance 0.5.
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
quietly forvalues w = 1/3 {
	import delimited "dev/saom_bi_w`w'.csv", clear
	nwset v1-v50, name(s`w') directed
}
import delimited "dev/saom_bi_a.csv", clear
rename (v1 v2 v3) (a1 a2 a3)
nwsaom, waves(s1 s2 s3) outdegree reciprocity behavior(a1 a2 a3) linear quadratic avalt beheff(quadratic#avalt) seed(3)
matrix b = e(b)
matrix list b
local names : colnames b
di "`names'"
assert abs(b[1, `=colnumb(b, "outdegree")'] - (-2.355)) < 0.5
assert abs(b[1, `=colnumb(b, "reciprocity")'] - 2.817) < 0.5
assert abs(b[1, `=colnumb(b, "beh_linear")'] - 0.305) < 0.5
assert abs(b[1, `=colnumb(b, "beh_quadratic")'] - (-0.519)) < 0.5
assert abs(b[1, `=colnumb(b, "beh_avalt")'] - 1.252) < 0.5
assert abs(b[1, `=colnumb(b, "beh_quadratic_x_avalt")'] - 0.110) < 0.4
di "PASS behint: the estimates equal RSiena's (quadratic x avAlt interaction)"

* a three-way interaction fits natively, and the refusals
quietly nwsaom, waves(s1 s2 s3) outdegree reciprocity behavior(a1 a2 a3) linear quadratic beheff(linear#quadratic#avalt) seed(3) k3(30)
assert colsof(e(b)) == 5
assert e(tconv_max) < .
di "PASS behint: a three-way interaction runs"
capture nwsaom, waves(s1 s2 s3) outdegree reciprocity behavior(a1 a2 a3) linear quadratic beheff(linear#indeg) seed(3)
assert _rc == 198
capture nwsaom, waves(s1 s2 s3) outdegree reciprocity behavior(a1 a2 a3) linear quadratic beheff(linear#quadratic#avalt#avsim) seed(3)
assert _rc == 198
di "PASS behint: unsupported components are refused"
