cscript

* estat gof after nwsaom multinet (two one-mode networks, no behavior): outdegree, indegree and geodesic distributions of both networks. Reference:
* sienaGOF in RSiena 1.6.14 on the same data (dev/saom_gof_mn.R): outdegree and indegree of network X fit (p = 0.39, 0.38); here all statistics fit.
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
quietly foreach w in x1 x2 z1 z2 {
	import delimited "dev/saom_aomn_`w'.csv", clear
	nwset v1-v30, name(`w') directed
}
quietly nwsaom multinet, net1(x1 x2) net2(z1 z2) eff1(outdegree reciprocity) eff2(outdegree reciprocity) fix(net1_outdegree) seed(3) k0(10) k3(30)
estat gof, nsim(100) seed(5)
foreach n in 1 2 {
	foreach s in outdegree indegree geodesic {
		assert r(p_net`n'_`s') > 0.01 & r(p_net`n'_`s') <= 1
		assert r(mhd_net`n'_`s') >= 0 & r(mhd_net`n'_`s') < 1e6
	}
}
di "PASS estat gof after multinet: every statistic of both networks fits (as sienaGOF on the same data)"
capture estat gof, nsim(10) stats(triad)
assert _rc == 198
di "PASS estat gof after multinet: triad is refused"

* estat simulate after multinet: the simulated tie counts are close to the observed end networks, and generate() saves the networks
estat simulate, nsim(60) seed(2) generate(sm) replace
matrix S = r(sim)
matrix O = r(obs)
forvalues r = 1/2 {
	assert abs(S[`r', 1] - O[`r', 1]) < 0.35 * O[`r', 1] + 15
}
_nwsyntax sm_1_1_p1, max(1)
_nwsyntax sm_2_60_p1, max(1)
capture estat simulate, nsim(5) generate(sm)
assert _rc == 110
di "PASS estat simulate after multinet"

* estat importance after multinet: sigma of the change contributions equals RSiena 1.6.14's sienaRI (dev/saom_importance_mn.R) on the constraint data
nwclear
quietly foreach w in f1 f2 b1 b2 {
	import delimited "dev/saom_constr_`w'.csv", clear
	nwset v1-v30, name(`w') directed
}
quietly nwsaom multinet, net1(f1 f2) net2(b1 b2) eff1(outdegree reciprocity) eff2(outdegree reciprocity) seed(3)
estat importance
matrix s1 = r(sigma_net1)
matrix s2 = r(sigma_net2)
assert abs(s1[1, 1] - 0.7542) < 0.001 & abs(s1[2, 1] - 0.3924) < 0.001
assert abs(s2[1, 1] - 0.5785) < 0.001 & abs(s2[2, 1] - 0.2836) < 0.001
assert abs(r(ri_net1)[1, 1] + r(ri_net1)[2, 1] - 1) < 1e-6
di "PASS estat importance after multinet: sigma equals sienaRI"
