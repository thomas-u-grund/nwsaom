cscript

* gmm() with a changing covariate, tvcov(): the statistics egox:name and simx:name (RSiena's egoX_gmm and simX_gmm of a varCovar) and a model with
* tvcov() effects under gmm. Data and reference: dev/saom_gmm_tv.R (RSiena 1.6.14, s50 waves 1-3, first 30 actors, covariate = the three drinking columns of s50a;
* RSiena reads a changing covariate's GMoM statistic one period ahead and, for the last period, past the end of its data, so its own targets differ between runs
* (23.4, 30.45 and 24.53 were seen for egoX_gmm); the estimates are compared, the statistic of the first period is computed by hand).
* RSiena, gmm egoX_gmm:           rates 6.338 3.580, outdegree -2.757, reciprocity 2.685, transTrip 0.596 (se 1.577 0.885 0.231 0.348 0.128), mean of five seeds
* RSiena, gmm simX_gmm:           rates 6.299 3.541, outdegree -2.741, reciprocity 2.664, transTrip 0.600
* RSiena, gmm egoX_gmm simX_gmm:  rates 6.285 3.604, outdegree -2.757, reciprocity 2.700, transTrip 0.588
* RSiena, non-directed (forcing model, dev/saom_gmm_tv_sym.R) egoX_gmm simX_gmm: rates 2.302 1.414, outdegree -1.923, transTriads 1.003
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

nwclear
quietly forvalues k = 1/3 {
	import delimited "dev/saom_gmm_w`k'.csv", clear
	nwset v1-v30, name(w`k') directed
}
quietly import delimited "dev/saom_gmm_tv.csv", clear

* 1. the observed statistic: the centred covariate of the START of the next period (period p reads the value of wave p+1, RSiena reads period + 1; the last
*    period uses the last value again) times the outdegree of the end network, summed over the actors
global NWSAOM_TRACE 5
quietly nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip tvcov(vc1 vc2 vc3) gmm(egox:vc) k0(30) k3(30) seed(1)
matrix t = __nwsaom_tr_target
global NWSAOM_TRACE
quietly nwgen __od2 = outdegree(w2)
quietly nwgen __od3 = outdegree(w3)
quietly {
	* the covariate is centred by the mean of its two used columns (vc1 vc2), RSiena's varCovar centring
	summarize vc1, meanonly
	local m = r(sum)
	summarize vc2, meanonly
	local m = (`m' + r(sum)) / (2 * _N)
	gen double __h1 = (vc2 - `m') * __od2
	gen double __h2 = (vc2 - `m') * __od3
	summarize __h1, meanonly
	local s1 = r(sum)
	summarize __h2, meanonly
	local s2 = r(sum)
}
di "target period 1: " t[1,4] ", by hand " `s1' "; period 2: " t[2,4] ", by hand (last value again) " `s2'
assert abs(t[1,4] - `s1') < 1e-6
assert abs(t[2,4] - `s2') < 1e-6
di "PASS the observed egoX statistic of a changing covariate: the covariate of the next period, the last value again in the last period"

* 2. estimates agree with RSiena
nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip tvcov(vc1 vc2 vc3) gmm(egox:vc) seed(31)
assert "`e(gmm)'" == "egox:vc"
matrix b = e(b)
matrix r = e(rates)
assert abs(b[1,1] - (-2.757)) < 0.3
assert abs(b[1,2] - 2.685) < 0.35
assert abs(b[1,3] - 0.596) < 0.3
assert abs(r[1,1] - 6.338) < 1.5
assert abs(r[1,2] - 3.580) < 1.5
assert e(tconv_max) < 1
di "PASS gmm(egox:vc) of a tvcov() covariate: estimates agree with RSiena within Monte Carlo error"

nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip tvcov(vc1 vc2 vc3) gmm(simx:vc) seed(32)
matrix b = e(b)
matrix r = e(rates)
assert abs(b[1,1] - (-2.741)) < 0.3
assert abs(b[1,2] - 2.664) < 0.35
assert abs(b[1,3] - 0.600) < 0.3
assert abs(r[1,1] - 6.299) < 1.5
assert e(tconv_max) < 1
di "PASS gmm(simx:vc) of a tvcov() covariate: estimates agree with RSiena within Monte Carlo error"

nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip tvcov(vc1 vc2 vc3) gmm(egox:vc simx:vc) seed(33)
matrix b = e(b)
assert abs(b[1,1] - (-2.757)) < 0.3
assert abs(b[1,2] - 2.700) < 0.35
assert abs(b[1,3] - 0.588) < 0.3
assert colsof(e(b)) == 3
di "PASS gmm() with both statistics of a changing covariate"

* 3. gmm() with tvcov() and no covariate statistic of it: the covariate is an ordinary effect of the model
nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip tvcov(vc1 vc2 vc3) nodeocov(vc) gmm(newrecip realtrans) seed(34)
assert colsof(e(b)) == 4
assert e(tconv_max) < 1.2
di "PASS gmm() with a changing covariate as a model effect"

* 4. errors
capture nwsaom, waves(w1 w2 w3) outdegree reciprocity gmm(egox:vc)
assert _rc != 0
capture nwsaom, waves(w1 w2 w3) outdegree reciprocity tvcov(vc1 vc2 vc3) gmm(altx:vc)
assert _rc == 198
di "PASS gmm() with tvcov(): errors"

* 5. groups(): the next period is the next period of the same group (the last period of each group takes its own covariate again)
nwclear
quietly forvalues k = 1/3 {
	import delimited "dev/saom_gmm_groups_w`k'.csv", clear
	nwset v1-v50, name(w`k') directed
}
quietly import delimited "dev/saom_gmm_groups_g.csv", clear
quietly gen double t1 = mod(_n * 3, 4)
quietly gen double t2 = mod(_n * 3 + (_n > 20), 4)
global NWSAOM_TRACE 5
quietly nwsaom, waves(w1 w2 w3) groups(group) outdegree reciprocity transtrip tvcov(t1 t2) gmm(egox:t) k0(30) k3(30) seed(1) noallowonly
matrix t = __nwsaom_tr_target
global NWSAOM_TRACE
* the glued chain evaluates a statistic over all actors: the block of the other group is held at its first wave (while group 1 moves) or at its last wave
* (while group 2 moves), a constant that the moment conditions do not feel (it is in the observed and in the simulated statistic alike)
quietly {
	nwgen __od1 = outdegree(w1)
	nwgen __od2 = outdegree(w2)
	nwgen __od3 = outdegree(w3)
	summarize t1, meanonly
	local m = r(sum)
	summarize t2, meanonly
	local m = (`m' + r(sum)) / (2 * _N)
	gen double __h1 = (t2 - `m') * __od1
	gen double __h2 = (t2 - `m') * __od2
	gen double __h3 = (t2 - `m') * __od3
	summarize __h2 if group == 1, meanonly
	local a1 = r(sum)
	summarize __h3 if group == 1, meanonly
	local a2 = r(sum)
	summarize __h2 if group == 2, meanonly
	local b1 = r(sum)
	summarize __h3 if group == 2, meanonly
	local b2 = r(sum)
	summarize __h1 if group == 2, meanonly
	local f2 = r(sum)
	summarize __h3 if group == 1, meanonly
	local f1 = r(sum)
}
di "targets " t[1,4] " " t[2,4] " " t[3,4] " " t[4,4] "; by hand " `a1' + `f2' " " `a2' + `f2' " " `b1' + `f1' " " `b2' + `f1'
assert abs(t[1,4] - (`a1' + `f2')) < 1e-6
assert abs(t[2,4] - (`a2' + `f2')) < 1e-6
assert abs(t[3,4] - (`b1' + `f1')) < 1e-6
assert abs(t[4,4] - (`b2' + `f1')) < 1e-6
di "PASS gmm(egox:t) with groups(): the statistic of a changing covariate"

* 6. a non-directed network (forcing model): the statistic is the covariate of the next period times the degree of the end network
nwclear
quietly forvalues k = 1/3 {
	import delimited "dev/saom_gmm_sym_w`k'.csv", clear
	nwset v1-v30, name(w`k') undirected
}
quietly import delimited "dev/saom_gmm_tv.csv", clear
global NWSAOM_TRACE 5
quietly nwsaom, waves(w1 w2 w3) symmetric outdegree transtriads tvcov(vc1 vc2 vc3) gmm(egox:vc) k0(30) k3(30) seed(1)
matrix t = __nwsaom_tr_target
global NWSAOM_TRACE
quietly {
	nwgen __d2 = degree(w2)
	nwgen __d3 = degree(w3)
	summarize vc1, meanonly
	local m = r(sum)
	summarize vc2, meanonly
	local m = (`m' + r(sum)) / (2 * _N)
	gen double __h2 = (vc2 - `m') * __d2
	gen double __h3 = (vc2 - `m') * __d3
	summarize __h2, meanonly
	local s1 = r(sum)
	summarize __h3, meanonly
	local s2 = r(sum)
}
di "sym targets " t[1,3] " " t[2,3] "; by hand " `s1' " " `s2'
assert abs(t[1,3] - `s1') < 1e-6
assert abs(t[2,3] - `s2') < 1e-6
nwsaom, waves(w1 w2 w3) symmetric outdegree transtriads tvcov(vc1 vc2 vc3) gmm(egox:vc simx:vc) seed(2)
assert "`e(gmm)'" == "egox:vc simx:vc"
matrix b = e(b)
matrix r = e(rates)
* RSiena 1.6.14 (dev/saom_gmm_tv_sym.R, mean of five seeds): rates 2.302 1.414, outdegree -1.923, transTriads 1.003
assert abs(b[1,1] - (-1.923)) < 0.35
assert abs(b[1,2] - 1.003) < 0.35
assert abs(r[1,1] - 2.302) < 1.2
assert e(tconv_max) < 1.5
di "PASS gmm() with a changing covariate in a non-directed network"
