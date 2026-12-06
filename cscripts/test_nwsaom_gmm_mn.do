cscript

* RSiena's generalized method of moments with a second dependent network: nwsaom multinet, gmm(crprod from to) (crprod_gmm, from_gmm, to_gmm).
* Data and reference: dev/saom_gmm_mn.R (RSiena 1.6.14, s50 friendship and the second network dev/saom_mn_b1..3.csv, first 30 actors, unconditional).
* RSiena targets (summed over the two periods): crprod_gmm 59, from_gmm 54, to_gmm 56.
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
		nwset v1-v30, name(fa`k') directed
		import delimited "dev/saom_mn_b`k'.csv", clear
		keep in 1/30
		keep v1-v30
		nwset v1-v30, name(fb`k') directed
	}
}
* 0. the observed statistics equal RSiena's targets exactly (the columns: net1 outdegree reciprocity transtrip crprod from to, net2 outdegree reciprocity)
global NWSAOM_TRACE 5
quietly nwsaom multinet, net1(fa1 fa2 fa3) net2(fb1 fb2 fb3) eff1(outdegree reciprocity transtrip) eff2(outdegree reciprocity) gmm(crprod from to) k0(30) k3(30) seed(1)
matrix t = __nwsaom_tr_target
assert colsof(t) == 8
assert t[1,1] + t[2,1] == 98
assert t[1,4] + t[2,4] == 59
assert t[1,5] + t[2,5] == 54
assert t[1,6] + t[2,6] == 56
global NWSAOM_TRACE
assert "`e(gmm)'" == "1:crprod 1:from 1:to"
assert colsof(e(b)) == 5 & colsof(e(target)) == 5
di "PASS the GMoM statistics of the second network equal RSiena's targets"

* 1. estimates (RSiena, mean of five seeds; RSiena's own phase 3 does not converge well for these statistics either, so the tolerances are wide)
*    from_gmm: net1 outdegree -2.726 reciprocity 2.630 transTrip 0.590, net2 outdegree -1.038 reciprocity 0.746; rates 6.773 3.381, 2.476 2.589
*    to_gmm:   -2.798 2.761 0.599, -1.027 0.730; rates 6.866 3.428, 2.503 2.572
*    crprod_gmm: -2.752 2.673 0.610, -1.001 0.674; rates 6.721 3.040, 2.423 2.770
foreach g in from to crprod {
	nwsaom multinet, net1(fa1 fa2 fa3) net2(fb1 fb2 fb3) eff1(outdegree reciprocity transtrip) eff2(outdegree reciprocity) gmm(`g') k3(300) seed(7)
	matrix b = e(b)
	assert colsof(b) == 5
	assert abs(b[1,1] - (-2.75)) < 0.45
	assert abs(b[1,2] - 2.68) < 0.6
	assert abs(b[1,3] - 0.60) < 0.3
	assert abs(b[1,4] - (-1.03)) < 0.3
	assert abs(b[1,5] - 0.73) < 0.5
	matrix r = e(rates)
	assert abs(r[1,1] - 6.7) < 3 & abs(r[1,2] - 3.3) < 2
	assert abs(r[2,1] - 2.5) < 1 & abs(r[2,2] - 2.6) < 1
	matrix V = e(V)
	assert V[1,1] > 0 & V[2,2] > 0
	di "PASS multinet gmm(`g')"
}

* 2. the statistics act on the second network too; refusals
nwsaom multinet, net1(fa1 fa2 fa3) net2(fb1 fb2 fb3) eff1(outdegree reciprocity transtrip) eff2(outdegree reciprocity) gmm(net2:from net1:to) k3(100) seed(8)
assert "`e(gmm)'" == "2:from 1:to"
capture nwsaom multinet, net1(fa1 fa2 fa3) net2(fb1 fb2 fb3) gmm(nonsense)
assert _rc == 198
capture nwsaom multinet, net1(fa1 fa2 fa3) net2(fb1 fb2 fb3) gmm(net3:from)
assert _rc == 198
capture nwsaom multinet, net1(fa1 fa2 fa3) net2(fb1 fb2 fb3) gmm(from) ml
assert _rc == 198
di "PASS multinet gmm() errors"
