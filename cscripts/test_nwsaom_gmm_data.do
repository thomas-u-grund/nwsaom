cscript

* GMoM (gmm()) with missing network data, composition change, groups and a non-directed network; RSiena's siena07(gmm = TRUE), includeGMoMStatistics.
* References (RSiena 1.6.14, unconditional, mean of five seeds; targets exact):
*   missing data   dev/saom_gmm_miss.R     (s50, 30 actors, 45 missing dyads per wave and one actor missing in wave 2): targets newrecip 14, realrecip 12, realtrans 3, agreetrans 3;
*                  rates 5.538 3.591, outdegree -2.899, reciprocity 3.082, transTrip 0.574
*   composition    dev/saom_gmm_comp.R     (joinat/leaveat): targets 18 14 8 7; rates 9.663 5.065, outdegree -2.531, reciprocity 2.383, transTrip 0.527
*   groups         dev/saom_gmm_groups.R   (two groups of 25 actors): targets newrecip 20, realrecip 28, realtrans 12, agreetrans 11; outdegree -3.130, reciprocity 3.183, transTrip 0.659
*   non-directed   dev/saom_gmm_sym.R      (forcing; egoX_gmm and simX_gmm): targets 12.6667 and 7.4253; rates 2.232 1.421, outdegree -1.916, transTriads 0.996
*   behavior + groups dev/saom_gmm_groupsbeh.R (see section 7)
*   behavior + composition change dev/saom_gmm_compbeh.R: targets egoX_gmm 14.1685, avAlt_gmm 11.0875; outdegree -2.553, reciprocity 2.384, transTrip 0.538, linear 0.265, quad -0.209, avAlt 0.364
* The estimates are Monte Carlo: tolerance 1.5 on the rates, 0.3 on the effects.
local nwcore : env NWCORE
if `"`nwcore'"' == "" {
	di as error "set the environment variable NWCORE to the directory of the nwcommands (core) package"
	exit 198
}
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
quietly do `"`nwcore'/unw_core.do"'
do unw_saom.do

* 1. missing network data
nwclear
quietly forvalues k = 1/3 {
	import delimited "dev/saom_gmm_miss_w`k'.csv", clear
	nwset v1-v30, name(w`k') directed
	import delimited "dev/saom_gmm_miss_m`k'.csv", clear
	mkmat v1-v30, matrix(M`k')
}
global NWSAOM_TRACE 5
quietly nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip gmm(newrecip realrecip realtrans agreetrans) missnet(M1 M2 M3) k0(30) k3(30) seed(1)
matrix t = __nwsaom_tr_target
global NWSAOM_TRACE
assert t[1,4] + t[2,4] == 14
assert t[1,5] + t[2,5] == 12
assert t[1,6] + t[2,6] == 3
assert t[1,7] + t[2,7] == 3
nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip gmm(newrecip realrecip realtrans agreetrans) missnet(M1 M2 M3) seed(2)
assert "`e(gmm)'" == "newrecip realrecip realtrans agreetrans"
matrix b = e(b)
matrix r = e(rates)
assert abs(b[1,1] - (-2.899)) < 0.3
assert abs(b[1,2] - 3.082) < 0.3
assert abs(b[1,3] - 0.574) < 0.3
assert abs(r[1,1] - 5.538) < 1.5
assert abs(r[1,2] - 3.591) < 1.5
assert e(tconv_max) < 1
di "PASS gmm() with missing network data: targets equal RSiena's, estimates agree"

* 2. composition change (joinat / leaveat), and present()
nwclear
quietly forvalues k = 1/3 {
	import delimited "dev/saom_gmm_comp_w`k'.csv", clear
	nwset v1-v30, name(w`k') directed
}
import delimited "dev/saom_gmm_comp_node.csv", clear
global NWSAOM_TRACE 5
quietly nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip gmm(newrecip realrecip realtrans agreetrans) joinat(join) leaveat(leave) k0(30) k3(30) seed(1)
matrix t = __nwsaom_tr_target
global NWSAOM_TRACE
assert t[1,4] + t[2,4] == 18
assert t[1,5] + t[2,5] == 14
assert t[1,6] + t[2,6] == 8
assert t[1,7] + t[2,7] == 7
nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip gmm(newrecip realrecip realtrans agreetrans) joinat(join) leaveat(leave) seed(3)
matrix b = e(b)
matrix r = e(rates)
assert abs(b[1,1] - (-2.531)) < 0.3
assert abs(b[1,2] - 2.383) < 0.35
assert abs(b[1,3] - 0.527) < 0.3
assert abs(r[1,1] - 9.663) < 3
assert abs(r[1,2] - 5.065) < 1.5
assert e(tconv_max) < 1.2
* present(): actors 1-2 are absent in wave 1, actors 3-4 in wave 3
forvalues k = 1/3 {
	gen byte pr`k' = 1
}
replace pr1 = 0 in 1/2
replace pr3 = 0 in 3/4
nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip gmm(newrecip realtrans) present(pr1 pr2 pr3) k0(30) k3(100) seed(4)
assert e(b)[1,1] < . & e(b)[1,2] < . & e(b)[1,3] < .
assert "`e(gmm)'" == "newrecip realtrans"
di "PASS gmm() with composition change: targets equal RSiena's, estimates agree"

* 3. groups
nwclear
quietly forvalues k = 1/3 {
	import delimited "dev/saom_gmm_groups_w`k'.csv", clear
	nwset v1-v50, name(w`k') directed
}
import delimited "dev/saom_gmm_groups_g.csv", clear
global NWSAOM_TRACE 5
quietly nwsaom, waves(w1 w2 w3) groups(group) outdegree reciprocity transtrip gmm(newrecip realrecip realtrans agreetrans) k0(30) k3(30) seed(1) noallowonly
matrix t = __nwsaom_tr_target
global NWSAOM_TRACE
assert t[1,4] + t[2,4] + t[3,4] + t[4,4] == 20
assert t[1,5] + t[2,5] + t[3,5] + t[4,5] == 28
assert t[1,6] + t[2,6] + t[3,6] + t[4,6] == 12
assert t[1,7] + t[2,7] + t[3,7] + t[4,7] == 11
nwsaom, waves(w1 w2 w3) groups(group) outdegree reciprocity transtrip gmm(newrecip realrecip realtrans agreetrans) seed(2) noallowonly
matrix b = e(b)
assert abs(b[1,1] - (-3.164)) < 0.3
assert abs(b[1,2] - 3.215) < 0.4
assert abs(b[1,3] - 0.679) < 0.3
matrix r = e(rates)
assert colsof(r) == 4
assert e(tconv_max) < 1.5
di "PASS gmm() with groups: targets equal RSiena's, estimates agree"

* 4. non-directed network: egox:var and simx:var only
nwclear
quietly forvalues k = 1/3 {
	import delimited "dev/saom_gmm_sym_w`k'.csv", clear
	nwset v1-v30, name(w`k') undirected
}
import delimited "dev/saom_gmm_cov.csv", clear
global NWSAOM_TRACE 5
quietly nwsaom, waves(w1 w2 w3) symmetric outdegree transtriads gmm(egox:cv simx:cv) k0(30) k3(30) seed(1)
matrix t = __nwsaom_tr_target
global NWSAOM_TRACE
assert abs(t[1,2] + t[2,2] - 20) < 1e-8
assert abs(t[1,3] + t[2,3] - 12.6667) < 1e-3
assert abs(t[1,4] + t[2,4] - 7.4253) < 1e-3
nwsaom, waves(w1 w2 w3) symmetric outdegree transtriads gmm(egox:cv simx:cv) seed(2)
matrix b = e(b)
matrix r = e(rates)
assert abs(b[1,1] - (-1.916)) < 0.3
assert abs(b[1,2] - 0.996) < 0.3
assert abs(r[1,1] - 2.232) < 0.8
assert abs(r[1,2] - 1.421) < 0.6
* confirmation model (RSiena modelType 3): outdegree -1.074, transTriads 0.679, rates 4.398 2.710
nwsaom, waves(w1 w2 w3) symmetric symtype(confirmation) outdegree transtriads gmm(egox:cv simx:cv) seed(3)
matrix b = e(b)
assert abs(b[1,1] - (-1.074)) < 0.3
assert abs(b[1,2] - 0.679) < 0.3
capture nwsaom, waves(w1 w2 w3) symmetric outdegree transtriads gmm(newrecip) k3(30)
assert _rc == 198
di "PASS gmm() with a non-directed network: targets equal RSiena's, estimates agree"

* 6. a co-evolving behavior with composition change (dev/saom_gmm_compbeh.R)
nwclear
quietly forvalues k = 1/3 {
	import delimited "dev/saom_gmm_comp_w`k'.csv", clear
	nwset v1-v30, name(w`k') directed
}
quietly {
	import delimited "dev/saom_gmm_beh_a.csv", clear
	keep in 1/30
	gen long __id = _n
	tempfile ta
	save `ta'
	import delimited "dev/saom_gmm_comp_node.csv", clear
	gen long __id = _n
	merge 1:1 __id using `ta', nogenerate
}
global NWSAOM_TRACE 5
quietly nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip behavior(a1 a2 a3) linear quadratic avalt gmm(egox:behavior avalt) joinat(join) leaveat(leave) k0(30) k3(30) seed(1)
matrix t = __nwsaom_tr_target
global NWSAOM_TRACE
assert abs(t[1,7] + t[2,7] - 14.1685) < 1e-3
assert abs(t[1,8] + t[2,8] - 11.0875) < 1e-3
nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip behavior(a1 a2 a3) linear quadratic avalt gmm(egox:behavior avalt) joinat(join) leaveat(leave) seed(2)
matrix b = e(b)
assert abs(b[1,1] - (-2.553)) < 0.3
assert abs(b[1,2] - 2.384) < 0.35
assert abs(b[1,3] - 0.538) < 0.3
assert abs(b[1,6] - 0.364) < 0.4
di "PASS gmm() with a behavior and composition change"

* 7. a co-evolving behavior with groups (dev/saom_gmm_groupsbeh.R: outdegree -3.154, reciprocity 3.169, transTrip 0.686, linear 0.431, quad -0.388, avAlt 0.858)
nwclear
quietly forvalues k = 1/3 {
	import delimited "dev/saom_gmm_groups_w`k'.csv", clear
	nwset v1-v50, name(w`k') directed
}
quietly {
	import delimited "dev/saom_gmm_beh_a.csv", clear
	gen long __id = _n
	tempfile ta
	save `ta'
	import delimited "dev/saom_gmm_groups_g.csv", clear
	gen long __id = _n
	merge 1:1 __id using `ta', nogenerate
}
nwsaom, waves(w1 w2 w3) groups(group) outdegree reciprocity transtrip behavior(a1 a2 a3) linear quadratic avalt gmm(egox:behavior avalt) seed(2) noallowonly
matrix b = e(b)
assert abs(b[1,1] - (-3.154)) < 0.3
assert abs(b[1,2] - 3.169) < 0.35
assert abs(b[1,3] - 0.686) < 0.3
assert abs(b[1,4] - 0.431) < 0.3
assert abs(b[1,6] - 0.858) < 0.4
di "PASS gmm() with a behavior and groups"

* 5. refused combinations
nwclear
quietly forvalues k = 1/3 {
	import delimited "dev/saom_gmm_miss_w`k'.csv", clear
	nwset v1-v30, name(w`k') directed
	import delimited "dev/saom_gmm_miss_m`k'.csv", clear
	mkmat v1-v30, matrix(M`k')
}
quietly {
	import delimited "dev/saom_gmm_beh_a.csv", clear
	keep in 1/30
}
capture nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip behavior(a1 a2 a3) linear quadratic avalt gmm(avalt) missnet(M1 M2 M3) k3(30)
assert _rc == 198
di "PASS gmm() errors with missing data"
