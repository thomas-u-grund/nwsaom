cscript

* RSiena's generalized method of moments with a co-evolving behavior: nwsaom, gmm() with egox:behavior simx:behavior (egoX_gmm, simX_gmm of the dependent
* behavior) and avalt avsim totalt maxalt minalt (avAlt_gmm, avSim_gmm, totAlt_gmm, maxAlt_gmm, minAlt_gmm). Data and reference: dev/saom_gmm_beh.R
* (RSiena 1.6.14, s50 with the drinking behavior s50a, waves 1-3, unconditional, mean of three seeds).
* RSiena targets (summed over the two periods): egoX_gmm 49.0267, simX_gmm 20.7457, avAlt_gmm 44.9137, avSim_gmm 9.1813, totAlt_gmm 125.6236,
*   maxAlt_gmm 55.395, minAlt_gmm 35.4084 (the targets of the regular statistics: outdegree 238, reciprocity 160, transTrip 225; linear 11.6667,
*   quadratic 121.0711, avAlt 53.9086).
* RSiena estimates (outdegree reciprocity transTrip linear quadratic avAlt; rates network, behavior):
*   egoX_gmm + avAlt_gmm:           -2.643 2.435 0.607 0.454 -0.611 1.481; rates 6.508 5.241, 1.270 1.630
*   simX_gmm + avSim_gmm:           -2.648 2.440 0.611 0.426 -0.543 1.300; rates 6.342 5.344, 1.272 1.687
*   totAlt_gmm maxAlt_gmm minAlt_gmm: -2.641 2.452 0.606 0.459 -0.623 1.515; rates 6.406 5.258, 1.264 1.660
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
		import delimited "dev/saom_gmm_beh_w`k'.csv", clear
		nwset v1-v50, name(w`k') directed
	}
	import delimited "dev/saom_gmm_beh_a.csv", clear
}

* 0. the observed statistics equal RSiena's targets
global NWSAOM_TRACE 5
quietly nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip behavior(a1 a2 a3) linear quadratic avalt ///
	gmm(egox:behavior avalt) k0(30) k3(30) seed(1)
matrix t = __nwsaom_tr_target
assert abs(t[1,4] + t[2,4] - 49.0266667) < 1e-4
assert abs(t[1,1] + t[2,1] - 238) < 1e-6
assert abs(t[1,8] + t[2,8] - 44.9137) < 1e-3
quietly nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip behavior(a1 a2 a3) linear quadratic avalt ///
	gmm(simx:behavior avsim totalt maxalt minalt) k0(30) k3(30) seed(1)
matrix t = __nwsaom_tr_target
assert abs(t[1,4] + t[2,4] - 20.7457) < 1e-3
assert abs(t[1,8] + t[2,8] - 9.1813) < 1e-3
assert abs(t[1,9] + t[2,9] - 125.6236) < 1e-3
assert abs(t[1,10] + t[2,10] - 55.395) < 1e-3
assert abs(t[1,11] + t[2,11] - 35.4084) < 1e-3
global NWSAOM_TRACE
di "PASS the GMoM statistics of the behavior equal RSiena's targets"

* 1. estimates: egoX_gmm + avAlt_gmm
nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip behavior(a1 a2 a3) linear quadratic avalt ///
	gmm(egox:behavior avalt) seed(21)
assert "`e(gmm)'" == "egox:behavior avalt"
matrix b = e(b)
assert colsof(b) == 6
assert abs(b[1,1] - (-2.643)) < 0.3
assert abs(b[1,2] - 2.435) < 0.4
assert abs(b[1,3] - 0.607) < 0.25
assert abs(b[1,4] - 0.454) < 0.6
assert abs(b[1,5] - (-0.611)) < 0.7
assert abs(b[1,6] - 1.481) < 1.5
matrix r = e(rates)
assert abs(r[1,1] - 6.508) < 2 & abs(r[1,2] - 5.241) < 2
assert e(tconv_max) < 1
matrix V = e(V)
assert abs(sqrt(V[2,2]) - 0.205) < 0.1
di "PASS gmm(egox:behavior avalt)"

* 2. simX_gmm + avSim_gmm
nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip behavior(a1 a2 a3) linear quadratic avalt ///
	gmm(simx:behavior avsim) seed(22)
matrix b = e(b)
assert abs(b[1,1] - (-2.648)) < 0.3
assert abs(b[1,2] - 2.440) < 0.4
assert abs(b[1,3] - 0.611) < 0.25
assert abs(b[1,4] - 0.426) < 0.6
assert e(tconv_max) < 1
di "PASS gmm(simx:behavior avsim)"

* 3. totAlt_gmm maxAlt_gmm minAlt_gmm
nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip behavior(a1 a2 a3) linear quadratic avalt ///
	gmm(totalt maxalt minalt) seed(23)
matrix b = e(b)
assert abs(b[1,1] - (-2.641)) < 0.3
assert abs(b[1,2] - 2.452) < 0.4
assert abs(b[1,3] - 0.606) < 0.25
assert abs(b[1,4] - 0.459) < 0.6
assert e(tconv_max) < 1
di "PASS gmm(totalt maxalt minalt)"

* 4. combined with a network statistic and a covariate statistic; refused combinations
nwsaom, waves(w1 w2 w3) outdegree reciprocity transtrip behavior(a1 a2 a3) linear quadratic avalt ///
	gmm(newrecip avalt) seed(24)
assert colsof(e(b)) == 6
capture nwsaom, waves(w1 w2 w3) outdegree reciprocity gmm(avalt)
assert _rc == 198
capture nwsaom, waves(w1 w2 w3) outdegree reciprocity gmm(egox:behavior)
assert _rc == 198
di "PASS gmm() with a behavior: combinations and errors"
