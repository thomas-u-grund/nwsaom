cscript

* RSiena's generalized method of moments (siena07(gmm = TRUE), includeGMoMStatistics): nwsaom, gmm(statistics). Data and reference: dev/saom_gmm.R
* (RSiena 1.6.14, s50 waves 1-3, first 30 actors, unconditional, mean of five seeds), data in dev/saom_gmm_w1.csv .. w3.csv.
* RSiena, gmm statistics newrecip realtrans:          rates 6.079 3.465, outdegree -2.749, reciprocity 2.642, transTrip 0.605 (se 1.371 0.836 0.217 0.332 0.125)
* RSiena, gmm statistics newrecip realrecip realtrans agreetrans: rates 6.096 3.440, outdegree -2.743, reciprocity 2.675, transTrip 0.582
* The observed statistics (RSiena's targets, summed over the two periods) are exact: newrecip 18, realrecip 14, persistrecip 34, realtrans 8, agreetrans 7.
* The estimates are Monte Carlo: tolerance 1 on the rates, 0.25 on the effects.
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
	forvalues k = 1/3 {
		import delimited "dev/saom_gmm_w`k'.csv", clear
		nwset v1-v30, name(w`k') directed
	}
}
* 0. the observed GMoM statistics equal RSiena's targets exactly
global NWSAOM_TRACE 5
quietly nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip gmm(newrecip realrecip realtrans agreetrans) k0(30) k3(30) seed(1)
matrix t = __nwsaom_tr_target
assert t[1,4] + t[2,4] == 18
assert t[1,5] + t[2,5] == 14
assert t[1,6] + t[2,6] == 8
assert t[1,7] + t[2,7] == 7
quietly nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip gmm(persistrecip newrecip) k0(30) k3(30) seed(1)
matrix t = __nwsaom_tr_target
assert t[1,4] + t[2,4] == 34
assert t[1,5] + t[2,5] == 18
global NWSAOM_TRACE
di "PASS the observed statistics equal RSiena's targets"

* 1. two extra statistics
nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip gmm(newrecip realtrans) seed(11)
assert "`e(gmm)'" == "newrecip realtrans"
matrix b = e(b)
assert colsof(b) == 3
assert abs(b[1,1] - (-2.749)) < 0.25
assert abs(b[1,2] - 2.642) < 0.25
assert abs(b[1,3] - 0.605) < 0.25
matrix r = e(rates)
assert abs(r[1,1] - 6.079) < 1.5
assert abs(r[1,2] - 3.465) < 1.5
assert e(tconv_max) < 1
di "PASS gmm(newrecip realtrans): estimates agree with RSiena within Monte Carlo error"

* 2. four extra statistics
nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip gmm(newrecip realrecip realtrans agreetrans) seed(12)
matrix b = e(b)
assert abs(b[1,1] - (-2.743)) < 0.25
assert abs(b[1,2] - 2.675) < 0.35
assert abs(b[1,3] - 0.582) < 0.25
assert e(tconv_max) < 1
matrix V = e(V)
assert V[1,1] > 0 & V[2,2] > 0 & V[3,3] > 0
assert abs(sqrt(V[2,2]) - 0.335) < 0.15
di "PASS gmm() with four statistics, standard errors close to RSiena's"

* 3. the plain fit is unchanged by the option being absent, and refused combinations
nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip seed(3)
assert "`e(gmm)'" == ""
capture nwsaom, waves(w1 w2 w3) outdegree reciprocity gmm(nonsense)
assert _rc == 198
capture nwsaom, wave1(w1) wave2(w2) outdegree reciprocity gmm(newrecip)
assert _rc == 198
capture nwsaom, waves(w1 w2 w3) outdegree reciprocity gmm(newrecip) fix(outdegree)
assert _rc == 198
di "PASS gmm() errors"

* 4. covariate statistics egox:var and simx:var (RSiena egoX_gmm, simX_gmm; dev/saom_gmm_cov.R, s50 first 30 actors, covariate = first column of s50a)
* RSiena targets (summed over the two periods): egoX_gmm 12.7333, simX_gmm 6.0937
* RSiena estimates, mean of five seeds, gmm egoX_gmm simX_gmm: rates 6.214 3.634, outdegree -2.751, reciprocity 2.690, transTrip 0.590 (se 0.212 0.329 0.125)
quietly import delimited "dev/saom_gmm_cov.csv", clear
global NWSAOM_TRACE 5
quietly nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip gmm(egox:cv simx:cv) k0(30) k3(30) seed(1)
matrix t = __nwsaom_tr_target
assert abs(t[1,4] + t[2,4] - 12.7333333) < 1e-5
assert abs(t[1,5] + t[2,5] - 6.0937) < 1e-3
global NWSAOM_TRACE
di "PASS the covariate statistics equal RSiena's targets"
nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip gmm(egox:cv simx:cv) seed(21)
assert "`e(gmm)'" == "egox:cv simx:cv"
matrix b = e(b)
assert abs(b[1,1] - (-2.751)) < 0.25
assert abs(b[1,2] - 2.690) < 0.35
assert abs(b[1,3] - 0.590) < 0.25
assert e(tconv_max) < 1
matrix V = e(V)
assert abs(sqrt(V[2,2]) - 0.329) < 0.15
nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip gmm(newrecip egox:cv) seed(22)
assert colsof(e(b)) == 3
capture nwsaom, waves(w1 w2 w3) outdegree reciprocity gmm(egox:nonesuch)
assert _rc != 0
capture nwsaom, waves(w1 w2 w3) outdegree reciprocity gmm(altx:cv)
assert _rc == 198
di "PASS gmm() with covariate statistics"
