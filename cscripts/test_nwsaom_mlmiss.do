* nwsaom ..., ml and nwsaom bayes with missing data (missing tie values, missing behavior values).
* 1. exact check: with fixed effects and rate on 3 actors, one period, the mean complete-data score of the ML chain (the chain includes the imputed start
*    values of the dyads missing at the start and ministeps of the dyads missing at the end) equals the score of the observed-data likelihood
*    (R: dev/saom_ml_exact_miss.R, uniformised series; the start values of missing dyads follow RSiena's prior)
* 2. the same with a missing behavior value (dev/saom_ml_exact_missbeh.R)
* 3. nwsaom, ml and nwsaom bayes run on data with missing values; refusals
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
nwwebuse glasgow, nwclear
nwsaom, waves(glasgow1 glasgow2) outdegree reciprocity seed(1) k3(60)
mata:
mata set matastrict off
class SaomGraph scalar tb_graph(real matrix Wm) {
	class SaomGraph scalar Gt
	real scalar i, j
	Gt = SaomGraph()
	Gt.init(3, 1)
	for (i=1; i<=3; i++) for (j=1; j<=3; j++) if (Wm[i,j] != 0) Gt.toggle(i, j)
	return(Gt)
}
end
* wave 1: (2,3) = 1; (1,2), (3,1) missing (imputed 0).  wave 2: (1,3), (2,1), (3,1) = 1; (1,2), (2,3) missing (imputed by carrying forward)
mata:
__nwsaom_last_G1 = tb_graph((0,0,0\0,0,1\0,0,0))
__nwsaom_last_G2 = tb_graph((0,0,1\1,0,1\1,0,0))
__ns_missnet_w1 = (0,1,0\0,0,0\1,0,0)
__ns_missnet_w2 = (0,1,0\0,0,1\0,0,0)
end
program define setmiss, eclass
	ereturn local missnet "_nwdata"
end
setmiss
global NWSAOM_NOALLOWONLY 1
nwsaom_ml, theta0(-1 .8) rate0(3) nsub(0) n1(5) n3(150000) mult(10) seed(5) notable
global NWSAOM_NOALLOWONLY
matrix SC = e(ml_score)
* exact observed-data score at theta (-1, .8), rate 3: 2.0382 0.9745 0.2791 (dev/saom_ml_exact_miss.R)
matrix EX = (2.0382, 0.9745, 0.2791)
forvalues k = 1/3 {
	di "score " `k' ": chain " SC[1,`k'] "  exact " EX[1,`k']
	assert abs(SC[1,`k'] - EX[1,`k']) < 0.12
}
di "PASS nwsaom ml with missing tie values: the score of the augmented chain equals the exact score"

* --- 2. a network and a behavior with missing values (3 waves, 3 actors, behavior levels 0..2; dev/saom_ml_exact_missbeh.R)
nwwebuse glasgow, nwclear
nwsaom, waves(glasgow1 glasgow2 glasgow3) outdegree reciprocity behegox behavior(alcohol1 alcohol2 alcohol3) linear quadratic avalt k3(60) seed(1)
* network: (1,2) missing in wave 1, (2,3) missing in wave 2 (imputed by carrying forward); behavior: actor 1 missing in wave 1, actor 2 in wave 2
mata:
__nwsaom_last_G1 = tb_graph((0,0,0\0,0,1\0,0,0))
__nwsaom_last_G2 = tb_graph((0,1,1\1,0,1\0,0,0))
__nwsaom_last_G3 = tb_graph((0,0,1\1,0,1\0,1,0))
__ns_missnet_w1 = (0,1,0\0,0,0\0,0,0)
__ns_missnet_w2 = (0,0,0\0,0,1\0,0,0)
__ns_missnet_w3 = J(3, 3, 0)
__tb_z1 = (1\1\2)
__tb_z2 = (1\1\2)
__tb_z3 = (1\2\2)
__nwsaom_last_Behwaves = (&__tb_z1, &__tb_z2, &__tb_z3)
__nwsaom_beh_minval = 0
__nwsaom_beh_maxval = 2
__ns_missbeh_w1 = (1\0\0)
__ns_missbeh_w2 = (0\1\0)
__ns_missbeh_w3 = (0\0\0)
end
setmiss
global NWSAOM_NOALLOWONLY 1
nwsaom_ml, theta0(-0.8 0.5 0.3 0.4 -0.3 0.6) rate0(3 3 2 2) nsub(0) n1(5) n3(100000) mult(10) seed(5) notable
global NWSAOM_NOALLOWONLY
matrix SC = e(ml_score)
matrix EX = (4.74737, 1.56924, -7.93113, 0.66639, -0.44487, -0.17545, 0.26032, -0.3685, -0.08465, -0.30217)
forvalues k = 1/10 {
	di "score " `k' ": chain " SC[1,`k'] "  exact " EX[1,`k']
	assert abs(SC[1,`k'] - EX[1,`k']) < 0.15
}
di "PASS nwsaom ml with missing tie and behavior values: the score of the augmented chain equals the exact score"

* 3. ML on the 50-actor data with 98 missing ties per wave: RSiena 1.6.14 maxlike (dev/saom_ml_miss.R): -2.518 1.968 0.697, rate 5.645
nwclear
forvalues w = 1/2 {
	import delimited "dev/saom_ml_miss_w`w'.csv", clear varnames(1)
	mkmat v1-v50, matrix(G`w')
	nwset, mat(G`w') directed name(ms`w') nooutput
}
nwsaom, waves(ms1 ms2) outdegree reciprocity transtrip seed(1) k3(100) ml mloptions(seed(2) n1(30) nstart2(40) n3(300))
matrix B = e(b)
assert abs(B[1,1] - (-2.518)) < 0.3 & abs(B[1,2] - 1.968) < 0.5 & abs(B[1,3] - 0.697) < 0.25
di "PASS nwsaom ml on data with missing ties agrees with RSiena maxlike"
* refusals: non-forcing non-directed model type
capture nwsaom, waves(ms1 ms2) symmetric symtype(joint) outdegree ml
assert _rc == 198
di "PASS other non-directed model types are refused"
exit
