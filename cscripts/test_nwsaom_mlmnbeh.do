* nwsaom: maximum likelihood and Bayes for two co-evolving networks and a co-evolving behavior (nwsaom multinet with behavior()).
* RSiena 1.6.14 siena07(maxlike = TRUE), dev/saom_ml_mnbeh.R (first 30 actors of s50 + second network + alcohol; seeds 1): net outdegree -2.461, reciprocity 2.879,
* adv outdegree -1.041, reciprocity 0.698, behavior linear 0.188, quadratic -0.236, avAlt 0.348; rates 5.75 3.81 / 2.51 2.61 / 1.61 2.12 (se of the effects 0.1 to 0.4).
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
set linesize 120
nwclear
forvalues w = 1/3 {
	import delimited "dev/saom_ml_mnbeh_net1_w`w'.csv", clear varnames(1)
	mkmat v1-v30, matrix(MA`w')
	import delimited "dev/saom_ml_mnbeh_net2_w`w'.csv", clear varnames(1)
	mkmat v1-v30, matrix(MB`w')
}
import delimited "dev/saom_ml_mnbeh_beh.csv", clear varnames(1)
forvalues w = 1/3 {
	nwset, mat(MA`w') directed name(na`w') nooutput
	nwset, mat(MB`w') directed name(nb`w') nooutput
}
quietly nwsaom multinet, net1(na1 na2 na3) net2(nb1 nb2 nb3) behavior(a1 a2 a3) eff1(outdegree reciprocity) eff2(outdegree reciprocity) beheff1(linear quadratic avalt) seed(1)
matrix R = (-2.461, 2.879, -1.041, 0.698, .188, -.236, .348)
nwsaom_ml, seed(3) n3(1000) nsub(3) notable
matrix B = e(b)
forvalues k = 1/7 {
	assert abs(B[1,`k'] - R[1,`k']) < .35
}
assert rowsof(e(rates)) == 6 & colsof(e(rates)) == 2
assert abs(el(e(rates), 3, 1) - 1.61) < 1 & abs(el(e(rates), 1, 1) - 5.75) < 2.5
assert e(tconv_max_ml) < 0.5
di "PASS ML of two networks and a behavior agrees with RSiena maxlike"
quietly nwsaom multinet, net1(na1 na2 na3) net2(nb1 nb2 nb3) behavior(a1 a2 a3) eff1(outdegree reciprocity) eff2(outdegree reciprocity) beheff1(linear quadratic avalt) seed(1)
nwsaom bayes, seed(3) nprewarm(30) nwarm(60) nmain(250) notable
matrix B = e(b)
forvalues k = 1/7 {
	assert abs(B[1,`k'] - R[1,`k']) < .5
}
assert colsof(e(rates_beh)) == 2
assert e(has_behavior) == 1
di "PASS Bayes of two networks and a behavior agrees with RSiena maxlike"
exit
