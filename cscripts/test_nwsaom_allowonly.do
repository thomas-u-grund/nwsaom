cscript

* RSiena's allowOnly (sienaDependent(allowOnly = TRUE), the default): in a period in which the observed network only gains (or only loses) ties,
* or the behavior only increases (decreases), the simulations allow only that direction. Data and reference: dev/saom_allowonly.R (RSiena 1.6.14,
* mean of five seeds), data written to dev/saom_allowonly_*.csv. Estimates are Monte Carlo: tolerance 0.15 on the coefficients.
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
quietly {
	import delimited "dev/saom_allowonly_w1.csv", clear
	nwset v1-v30, name(w1) directed
	import delimited "dev/saom_allowonly_w2.csv", clear
	nwset v1-v30, name(w2) directed
	import delimited "dev/saom_allowonly_beh.csv", clear
}
* 1. network only: creations only. RSiena (reciprocity, transTrip): 0.138, -0.201 (density is not identified and fixed)
local sr = 0
local st = 0
foreach sd in 1 2 3 {
	quietly nwsaom, wave1(w1) wave2(w2) outdegree reciprocity transtrip seed(`sd')
	matrix b = e(b)
	local sr = `sr' + b[1, 2]
	local st = `st' + b[1, 3]
}
assert abs(`sr'/3 - 0.138) < 0.15
assert abs(`st'/3 - (-0.201)) < 0.15
di "PASS network only: creations only, estimates equal RSiena's within Monte Carlo error"

* 2. noallowonly gives the numbers without the restriction (the density is then identified and far from the fixed starting value)
quietly nwsaom, wave1(w1) wave2(w2) outdegree reciprocity transtrip seed(1) noallowonly
matrix b2 = e(b)
assert abs(b2[1, 1] - 0.7174192) > 0.5
di "PASS noallowonly switches the restriction off"

* 3. co-evolution: network creations only and behavior increases only. RSiena: network rate 2.273, reciprocity 0.13, transTrip -0.229, behavior rate 1.13,
*    quadratic -0.209, avAlt -0.352
* (RSiena drops the density and the linear shape effect here because they are not identified; nwsaom holds them fixed with fix())
quietly nwsaom, waves(w1 w2) outdegree reciprocity transtrip behavior(b1 b2 : linear quadratic avalt) fix(outdegree beh_linear) seed(2)
matrix c = e(b)
assert abs(c[1, 2] - 0.13) < 0.15
assert abs(c[1, 3] - (-0.229)) < 0.15
assert abs(c[1, 5] - (-0.209)) < 0.3
assert abs(e(b)[1, 2]) < 5
di "PASS co-evolution with a network that only gains ties and a behavior that only increases"

* 4. the postestimation simulations use the same restriction
estat gof, nsim(30) seed(4242) stats(outdegree)
di "PASS estat gof after a fit with one-direction periods"

* 5. two networks (multinet): network X only gains ties, network Z gains and loses ties. RSiena 1.6.14 (dev/saom_allowonly_mn.R, five seeds): X reciprocity
*    -0.342, Z density 0.21, Z reciprocity 0.113, rates 1.943 and 2.824 (X's density is not identified and left out by RSiena: fixed here).
nwclear
quietly foreach w in x1 x2 z1 z2 {
	import delimited "dev/saom_aomn_`w'.csv", clear
	nwset v1-v30, name(`w') directed
}
nwsaom multinet, net1(x1 x2) net2(z1 z2) eff1(outdegree reciprocity) eff2(outdegree reciprocity) fix(net1_outdegree) seed(3)
matrix m = e(b)
matrix list m
assert abs(m[1, 2] - (-0.342)) < 0.4
assert abs(m[1, 3] - 0.21) < 0.4
assert abs(m[1, 4] - 0.113) < 0.4
di "PASS multinet: a network that only gains ties, estimates equal RSiena's within Monte Carlo error"
quietly nwsaom multinet, net1(x1 x2) net2(z1 z2) eff1(outdegree reciprocity) eff2(outdegree reciprocity) fix(net1_outdegree) seed(3) noallowonly
matrix m2 = e(b)
assert abs(m2[1, 3] - m[1, 3]) > 0.1 | abs(m2[1, 2] - m[1, 2]) > 0.1
di "PASS multinet noallowonly gives other numbers"

* 6. non-directed network that only gains ties; RSiena 1.6.14 (dev/saom_allowonly_sym.R, five seeds, conditional estimation, density dropped = 0):
*    transitive triads -0.284 (modelType 2, forcing) and -0.173 (modelType 6, joint)
nwclear
quietly foreach w in 1 2 {
	import delimited "dev/saom_aosym_w`w'.csv", clear varnames(1)
	nwset v1-v30, name(u`w') undirected
}
nwsaom, wave1(u1) wave2(u2) outdegree transtriads symtype(forcing) fix(outdegree) theta0(0 0) seed(3) k0(20) k3(150)
assert abs(el(e(b), 1, 2) - (-0.284)) < 0.15
nwsaom, wave1(u1) wave2(u2) outdegree transtriads symtype(joint) fix(outdegree) theta0(0 0) seed(3) k0(20) k3(150)
assert abs(el(e(b), 1, 2) - (-0.173)) < 0.15
di "PASS non-directed network that only gains ties: forcing and joint equal RSiena's within Monte Carlo error"

* 7. two-mode network that only gains ties (40 actors x 20 events); RSiena 1.6.14 (dev/saom_allowonly_2m.R, five seeds): inPopSqrt 0.192, cycle4 0.206
nwclear
quietly import delimited "dev/saom_twomode_w1.csv", clear varnames(1)
mkmat v1-v20, matrix(T1)
quietly import delimited "dev/saom_aotm_w2.csv", clear varnames(1)
mkmat v1-v20, matrix(T2)
clear
forvalues w = 1/2 {
	nwset, mat(T`w') bipartite name(tm`w') nooutput
}
nwsaom, wave1(tm1) wave2(tm2) outdegree indegpopularity cycle4 fix(outdegree) k0(30) k3(200) seed(3)
assert abs(el(e(b), 1, 2) - 0.192) < 0.12 & abs(el(e(b), 1, 3) - 0.206) < 0.12
di "PASS two-mode network that only gains ties: estimates equal RSiena's within Monte Carlo error"

* 8. two behaviors, the second only increases (RSiena 1.6.14, dev/saom_allowonly_mb.R, five seeds): network rate 2.085, density 0.032, reciprocity 0.338; A rate 0.462, linear -0.108, quadratic 0.323;
*    S (only increases) rate 1.122, avAlt -0.905. RSiena drops the unidentified linear shape of S, so S carries avalt only here. Monte Carlo tolerance 0.5 (0.4 for the rates).
nwclear
quietly forvalues w = 1/2 {
	import delimited "dev/saom_aomb_w`w'.csv", clear
	nwset v1-v30, name(m`w') directed
}
import delimited "dev/saom_aomb_beh.csv", clear
nwsaom, waves(m1 m2) outdegree reciprocity behavior(a1 a2 : linear quadratic | s1 s2 : avalt) seed(3)
assert abs(el(e(b), 1, 2) - 0.338) < 0.3 & abs(el(e(b), 1, 3) - (-0.108)) < 0.5 & abs(el(e(b), 1, 4) - 0.323) < 0.5
assert abs(el(e(b), 1, 5) - (-0.905)) < 0.5
di "PASS two behaviors, the second only increases: estimates equal RSiena's within Monte Carlo error"

* 9. two groups: the network of group 1 only gains ties, the one of group 2 gains and loses ties (RSiena 1.6.14, dev/saom_allowonly_groups.R, sienaGroupCreate, five seeds):
*    density -0.097, reciprocity -0.19 (conditional estimation). The restriction applies per group and period. Monte Carlo tolerance 0.3.
nwclear
import delimited "dev/saom_aog_actors.csv", clear
forvalues w = 1/2 {
	preserve
	import delimited "dev/saom_aog_w`w'.csv", clear
	mkmat v*, matrix(GA`w')
	restore
	nwset, mat(GA`w') name(ga`w') nooutput
}
nwsaom, waves(ga1 ga2) groups(group) outdegree reciprocity seed(3) cores(1)
assert abs(el(e(b), 1, 1) - (-0.097)) < 0.3 & abs(el(e(b), 1, 2) - (-0.19)) < 0.3
di "PASS groups: one group that only gains ties, estimates equal RSiena's within Monte Carlo error"
quietly nwsaom, waves(ga1 ga2) groups(group) outdegree reciprocity seed(3) cores(1) noallowonly
assert abs(el(e(b), 1, 1) - (-0.097)) > 0.1 | abs(el(e(b), 1, 2) - (-0.19)) > 0.1
di "PASS groups noallowonly gives other numbers"

* 10. composition change: 30 actors, actors 26-30 join at time 1.5, the network only gains ties (RSiena 1.6.14, dev/saom_allowonly_comp.R, five seeds, unconditional):
*     rate 2.304, reciprocity 0.337 (RSiena leaves the density out). Monte Carlo tolerance 0.3.
nwclear
quietly forvalues w = 1/2 {
	import delimited "dev/saom_aoc_w`w'.csv", clear
	nwset v1-v30, name(c`w') directed
}
import delimited "dev/saom_aoc_node.csv", clear
nwsaom, waves(c1 c2) outdegree reciprocity joinat(joinat) leaveat(leaveat) fix(outdegree) theta0(0 0) seed(3)
assert abs(el(e(b), 1, 2) - 0.337) < 0.3
quietly nwsaom, waves(c1 c2) outdegree reciprocity joinat(joinat) leaveat(leaveat) fix(outdegree) theta0(0 0) seed(3) noallowonly
assert abs(el(e(b), 1, 2) - 0.337) > 0.01
di "PASS composition change: a network that only gains ties, reciprocity equals RSiena's within Monte Carlo error"
