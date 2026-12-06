* RSiena's allowOnly in the maximum likelihood chain: a period in which the network only gains ties (the behavior only increases) is sampled in that direction only.
* Data: dev/saom_allowonly_*.csv (30 actors, one period). RSiena 1.6.14 siena07(maxlike = TRUE) (dev/saom_ml_allowonly.R, 3 seeds; RSiena drops the density and the
* linear shape effect, which are not identified): network only reciprocity 0.088, transTrip -0.117; with the behavior (avAlt) reciprocity 0.086, transTrip -0.117.
cscript
local nwcore : env NWCORE
if `"`nwcore'"' == "" {
	di as error "set the environment variable NWCORE to the directory of the nwcommands (core) package"
	exit 198
}
adopath ++ `"`nwcore'"'
adopath ++ `c(pwd)'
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
* 1. network only
quietly nwsaom, wave1(w1) wave2(w2) outdegree reciprocity transtrip seed(1)
nwsaom_ml, seed(1) n3(1500) nsub(3) notable
matrix b = e(b)
assert abs(b[1, 2] - 0.088) < .12
assert abs(b[1, 3] - (-0.117)) < .12
di "PASS ML with a network that only gains ties agrees with RSiena maxlike"
* 2. with a behavior that only increases
quietly nwsaom, waves(w1 w2) outdegree reciprocity transtrip behavior(b1 b2 : linear quadratic avalt) fix(outdegree beh_linear) seed(2)
nwsaom_ml, seed(2) n3(1500) nsub(3) notable
matrix b = e(b)
assert abs(b[1, 2] - 0.086) < .15
assert abs(b[1, 3] - (-0.117)) < .15
di "PASS ML with network gains only and behavior increases only agrees with RSiena maxlike"
* 3. noallowonly gives the chain of both directions (a different likelihood: the reciprocity estimate differs from RSiena's allowOnly value)
quietly nwsaom, wave1(w1) wave2(w2) outdegree reciprocity transtrip seed(1) noallowonly
nwsaom_ml, seed(1) n3(1500) nsub(3) notable
assert "`e(estimator)'" == "ml"
di "PASS noallowonly ML runs"
exit
