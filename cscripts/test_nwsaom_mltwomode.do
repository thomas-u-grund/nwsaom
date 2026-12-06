* nwsaom ..., ml and nwsaom bayes for a two-mode network (actors choose among events; only the actors act).
* 1. exact check: with fixed effects and rate on 3 actors and 3 events, the mean complete-data score of the ML chain equals the score of the
*    observed-data likelihood (R: dev/saom_ml_exact_twomode.R, uniformised series)
* 2. the Bayesian chain: the mean number of ministeps equals the exact expected number (dev/saom_bayes_exact_twomode.R)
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
matrix T1 = (1,0,0\0,1,1\0,0,0)
matrix T2 = (1,1,0\0,1,0\1,0,1)
nwset, mat(T1) bipartite name(tma) nooutput
nwset, mat(T2) bipartite name(tmb) nooutput
* the method of moments fit of such a small data set does not converge; it leaves the model (Mata objects) that nwsaom_ml needs, so e() is posted by hand
capture nwsaom, wave1(tma) wave2(tmb) outdegree outactivity k3(30) seed(1)
program define tmfake, eclass
	matrix b = (-.7, .2)
	matrix colnames b = outdegree outactivity
	matrix V = I(2) * .01
	matrix colnames V = outdegree outactivity
	matrix rownames V = outdegree outactivity
	matrix R = (2.5 \ .5)
	matrix colnames R = period1
	matrix rownames R = rate se
	ereturn post b V, obs(3)
	ereturn local cmd "nwsaom"
	ereturn scalar nwaves = 2
	ereturn scalar twomode = 1
	ereturn scalar has_behavior = 0
	ereturn matrix rates = R
end
tmfake
global NWSAOM_NOALLOWONLY 1
nwsaom_ml, theta0(-0.7 0.2) rate0(2.5) nsub(0) n1(5) n3(150000) mult(10) seed(5) notable
global NWSAOM_NOALLOWONLY
matrix SC = e(ml_score)
matrix EX = (1.4579, 1.2406, 0.2531)
forvalues k = 1/3 {
	di "score " `k' ": chain " SC[1,`k'] "  exact " EX[1,`k']
	assert abs(SC[1,`k'] - EX[1,`k']) < 0.12
}
di "PASS nwsaom ml with a two-mode network: the score of the augmented chain equals the exact score"

* 2. the mean chain length of the Bayes chain equals the exact expected number of ministeps (8.1327)
nwsaom bayes, nprewarm(0) nwarm(20) nmain(15000) nrunmh(3) nimprovemh(0) theta0(-0.7 0.2) rate0(2.5) fixrates nsampconst(0) seed(11) notable
di "mean chain length " e(mean_chain_length) "  exact 8.1327"
assert abs(e(mean_chain_length) - 8.1327) < 0.3
di "PASS nwsaom bayes with a two-mode network: the chain length equals the exact expectation"
exit
