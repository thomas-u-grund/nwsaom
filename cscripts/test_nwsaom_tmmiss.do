* nwsaom with MISSING ties in a two-mode network (Method of Moments, ml, bayes), RSiena 1.6.14 as the reference (dev/saom_tm_miss.R).
* 1. statistics: the observed statistics of the periods (missing dyads left out) equal RSiena's targets (496, 9997, 2191.798, 3846)
* 2. Method of Moments estimates agree with RSiena (40 x 20 actors/events, three waves, 25 / 30 / 20 missing cells)
* 3. a missnet() matrix (actors x events) gives the fit of the missing values of the data; refusals
* 4. refit, estat gof / simulate, describe run on such a fit
* 5. ml: the score of the augmented chain equals the exact score of the observed-data likelihood (3 actors, 3 events; dev/saom_ml_exact_tmmiss.R); ml
*    and bayes on the 40 x 20 data agree with RSiena's maxlike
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
	import delimited "dev/saom_tm_miss_w`w'.csv", clear varnames(1) case(preserve) numericcols(_all)
	mkmat v1-v20, matrix(T`w')
	nwset, mat(T`w') bipartite name(tm`w') nooutput
}

* 1. statistics
quietly nwsaom, waves(tm1 tm2 tm3) outdegree indegpopularity outactivity cycle4 k3(300) unconditional seed(1)
assert "`e(missnet)'" == "_nwdata" & e(twomode) == 1
mata: st_matrix("TG", SaomMaskedStatistic(__nwsaom_last_G2, __nwsaom_last_M, __ns_missmaskpd1) + SaomMaskedStatistic(__nwsaom_last_G3, __nwsaom_last_M, __ns_missmaskpd2))
* RSiena's targets in the order density, inPopSqrt, outAct, cycle4
assert TG[1,1] == 496 & abs(TG[1,2] - 2191.798) < 0.001 & TG[1,3] == 3846 & TG[1,4] == 9997
* the missing cells of the periods: the union of the two end waves (RSiena: 25 + 30 and 30 + 20, less the cells missing at both)
mata: st_matrix("MC", (sum(__ns_missmaskpd1), sum(__ns_missmaskpd2)))
assert MC[1,1] > 0 & MC[1,1] <= 55 & MC[1,2] > 0 & MC[1,2] <= 50
di "PASS the statistics of a two-mode network with missing ties equal RSiena's targets"

* 2. estimates (RSiena unconditional, 3 seeds, n3 2000: rates 4.76 3.19, density -2.4 to -2.7, cycle4 0.08 to 0.11, inPopSqrt 0.5 to 0.62, outAct 0.07 to 0.09; se 1.0 / 0.05 / 0.25 / 0.14)
matrix S = J(4, 6, .)
forvalues s = 1/4 {
	quietly nwsaom, waves(tm1 tm2 tm3) outdegree indegpopularity outactivity cycle4 k3(1000) unconditional seed(`s')
	matrix S[`s', 1] = el(e(b), 1, 1), el(e(b), 1, 2), el(e(b), 1, 3), el(e(b), 1, 4), el(e(rates), 1, 1), el(e(rates), 1, 2)
}
mata: st_matrix("MS", mean(st_matrix("S")))
matrix list MS
assert abs(MS[1,1] - (-2.6)) < 1.2 & abs(MS[1,2] - 0.58) < 0.3 & abs(MS[1,3] - 0.1) < 0.14 & abs(MS[1,4] - 0.09) < 0.045
assert abs(MS[1,5] - 4.77) < 0.5 & abs(MS[1,6] - 3.19) < 0.4
di "PASS Method of Moments with missing ties in a two-mode network agrees with RSiena"

* 3. missnet() as a matrix of actors x events
forvalues w = 1/3 {
	mata: st_matrix("MM`w'", (st_matrix("T`w'") :>= .))
}
quietly nwsaom, waves(tm1 tm2 tm3) outdegree indegpopularity outactivity cycle4 k3(300) unconditional seed(1)
matrix BA = e(b)
nwclear
forvalues w = 1/3 {
	import delimited "dev/saom_twomode_w`w'.csv", clear varnames(1) case(preserve) numericcols(_all)
	mkmat V1-V20, matrix(U`w')
	nwset, mat(U`w') bipartite name(um`w') nooutput
}
quietly nwsaom, waves(um1 um2 um3) outdegree indegpopularity outactivity cycle4 k3(300) unconditional seed(1) missnet(MM1 MM2 MM3)
assert mreldif(e(b), BA) < 1e-8
assert "`e(missnet)'" == "MM1 MM2 MM3"
* a n x n matrix is not what a two-mode network takes
matrix Z = J(60, 60, 0)
capture nwsaom, waves(um1 um2 um3) outdegree missnet(Z Z Z) k3(30)
assert _rc == 198
di "PASS missnet() takes actors x events matrices for a two-mode network"

* 4. postestimation
forvalues w = 1/3 {
	import delimited "dev/saom_tm_miss_w`w'.csv", clear varnames(1) case(preserve) numericcols(_all)
	mkmat v1-v20, matrix(T`w')
	nwset, mat(T`w') bipartite name(tm`w') nooutput
}
quietly nwsaom, waves(tm1 tm2 tm3) outdegree indegpopularity outactivity cycle4 k3(300) seed(1)
quietly nwsaom refit, seed(2)
quietly estat gof, nsim(10) seed(1)
quietly estat simulate, nsim(10) seed(1)
nwsaom describe, waves(tm1 tm2 tm3)
matrix MI = r(missing)
assert MI[1,1] == 25 & MI[2,1] == 30 & MI[3,1] == 20
di "PASS refit, estat gof / simulate and describe with missing ties in a two-mode network"

* 5. ml: the exact score (3 actors, 3 events, one period; cells (1,2), (3,3) missing at the start, (2,1), (3,3) at the end)
nwclear
matrix T1 = (1,.,0\0,1,1\0,0,.)
matrix T2 = (1,1,0\.,1,0\1,0,.)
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
	ereturn local missnet "_nwdata"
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
* exact observed-data score at theta (-0.7, 0.2), rate 2.5: 0.5732 -0.1257 -0.1553 (dev/saom_ml_exact_tmmiss.R); the prior of the missing start values
* is Bernoulli with the observed density ties / (senders * receivers - senders - missing) = 0.75, as in RSiena
matrix EX = (0.5732, -0.1257, -0.1553)
forvalues k = 1/3 {
	di "score " `k' ": chain " SC[1,`k'] "  exact " EX[1,`k']
	assert abs(SC[1,`k'] - EX[1,`k']) < 0.08
}
di "PASS nwsaom ml with missing ties in a two-mode network: the score of the augmented chain equals the exact score"

* ml and bayes on the 40 x 20 data (RSiena maxlike, 2 seeds: density -2.2, cycle4 0.09, inPopSqrt 0.51, outAct 0.034, rates 4.87 3.11; se 0.5 / 0.016 / 0.14 / 0.047)
nwclear
forvalues w = 1/3 {
	import delimited "dev/saom_tm_miss_w`w'.csv", clear varnames(1) case(preserve) numericcols(_all)
	mkmat v1-v20, matrix(T`w')
	nwset, mat(T`w') bipartite name(tm`w') nooutput
}
quietly nwsaom, waves(tm1 tm2 tm3) outdegree indegpopularity outactivity cycle4 k3(300) seed(1) ml mloptions(seed(2) n1(30) nstart2(60) n3(600))
matrix B = e(b)
assert abs(B[1,1] - (-2.25)) < 0.7 & abs(B[1,2] - 0.51) < 0.25 & abs(B[1,3] - 0.05) < 0.1 & abs(B[1,4] - 0.1) < 0.04
nwsaom bayes, nwarm(100) nmain(400) nprewarm(10) seed(3)
matrix BB = e(b)
assert abs(BB[1,1] - (-2.25)) < 1 & abs(BB[1,2] - 0.51) < 0.35 & abs(BB[1,4] - 0.1) < 0.06
di "PASS nwsaom ml and bayes with missing ties in a two-mode network agree with RSiena maxlike"
exit
