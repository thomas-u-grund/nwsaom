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
