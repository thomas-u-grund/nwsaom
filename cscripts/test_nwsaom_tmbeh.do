* nwsaom: a co-evolving behavior of the SECOND node set (the events) of a two-mode network, as RSiena's sienaDependent(type = "behavior", nodeSet = <second node set>)
* (dev/saom_tmB_beh.R: 40 actors x 20 events, three waves, the behavior of the 20 events with the values 1 to 4; RSiena simulated it and estimated the model).
* 1. the observed statistics of the network effects equal RSiena's targets (density 87, cycle4 9.95, altX of the behavior 2)
* 2. Method of Moments estimates agree with RSiena (network rates 3.66 3.60, density -1.93, cycle4 -0.18, behavior altX 0.47, linear 0.43, quadratic -0.06)
* 3. the roles swap with actormode(1) on the transposed matrices
* 4. missing behavior values of the events; refusals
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
	import delimited "dev/saom_tmB_w`w'.csv", clear varnames(1) case(preserve) numericcols(_all)
	mkmat V1-V20, matrix(T`w')
}
import delimited "dev/saom_tmB_beh.csv", clear varnames(1) case(preserve) numericcols(_all)
mkmat z1 z2 z3, matrix(ZB)
mata: ZBm = st_matrix("ZB")
nwclear
clear
forvalues w = 1/3 {
	nwset, mat(T`w') bipartite name(tm`w') nooutput
	gen double zb`w' = .
}
* the behavior of the events: values in the rows of the events (mode 1), missing for the actors (mode 2)
mata: md = st_sdata(., "_nwmode"); ie = selectindex(md :== "1"); ia = selectindex(md :== "2"); st_store(ie, ("zb1", "zb2", "zb3"), ZBm)

* 1 and 2
matrix S = J(4, 7, .)
forvalues s = 1/4 {
	quietly nwsaom, waves(tm1 tm2 tm3) outdegree cycle4 behaltx behavior(zb1 zb2 zb3 : linear quadratic) k0(50) k3(1000) seed(`s')
	assert e(twomode) == 1 & e(has_behavior) == 1 & "`e(engine)'" == "native"
	forvalues j = 1/5 {
		matrix S[`s', `j'] = el(e(b), 1, `j')
	}
	matrix S[`s', 6] = el(e(rates), 1, 1)
	matrix S[`s', 7] = el(e(rates), 1, 2)
	if `s' == 1 {
		mata: SaomBehSimSync(__nwsaom_last_M, *__nwsaom_last_Behwaves[1]); st1 = __nwsaom_last_M.full_statistic(__nwsaom_last_G2)
		mata: SaomBehSimSync(__nwsaom_last_M, *__nwsaom_last_Behwaves[2]); st2 = __nwsaom_last_M.full_statistic(__nwsaom_last_G3)
		mata: st_matrix("TG", st1 + st2)
	}
}
matrix list TG
assert TG[1,1] == 87 & abs(TG[1,2] - 2) < 1e-6 & abs(TG[1,3] - 9.95) < 0.01
mata: st_matrix("MS", mean(st_matrix("S")))
matrix list MS
* RSiena (3 seeds): density -1.93 (se 0.17), cycle4 -0.18 (0.47), altX 0.47 (0.24), linear 0.43 (0.19), quadratic -0.06 (0.18)
assert abs(MS[1,6] - 3.66) < 0.7 & abs(MS[1,7] - 3.60) < 0.9
assert abs(MS[1,1] - (-1.93)) < 0.3 & abs(MS[1,2] - (-0.18)) < 0.7 & abs(MS[1,3] - 0.47) < 0.4 & abs(MS[1,4] - 0.43) < 0.3 & abs(MS[1,5] - (-0.06)) < 0.3
di "PASS a behavior of the events of a two-mode network: statistics equal RSiena's targets, estimates agree"

* 3 the transposed matrices with actormode(1): the same model
nwclear
clear
forvalues w = 1/3 {
	matrix U`w' = T`w''
	nwset, mat(U`w') bipartite name(tu`w') nooutput
	gen double zc`w' = .
}
mata: md = st_sdata(., "_nwmode"); ie = selectindex(md :== "2"); st_store(ie, ("zc1", "zc2", "zc3"), ZBm)
quietly nwsaom, waves(tu1 tu2 tu3) outdegree cycle4 behaltx behavior(zc1 zc2 zc3 : linear quadratic) actormode(1) k0(50) k3(1000) seed(1)
mata: SaomBehSimSync(__nwsaom_last_M, *__nwsaom_last_Behwaves[1]); st1 = __nwsaom_last_M.full_statistic(__nwsaom_last_G2)
mata: SaomBehSimSync(__nwsaom_last_M, *__nwsaom_last_Behwaves[2]); st2 = __nwsaom_last_M.full_statistic(__nwsaom_last_G3)
mata: st_matrix("TG2", st1 + st2)
assert TG2[1,1] == 87 & abs(TG2[1,2] - 2) < 1e-6 & abs(TG2[1,3] - 9.95) < 0.01
assert abs(el(e(b), 1, 1) - (-1.93)) < 0.4 & abs(el(e(b), 1, 3) - 0.47) < 0.5
di "PASS actormode(1): the roles swap"
* 4 a behavior of the events: ml, nwsaom bayes, estat gof and estat simulate stop with a message of their own (r(198))
assert e(behevents) == 1
capture nwsaom_ml
assert _rc == 198
capture nwsaom bayes, nprewarm(2) nwarm(2) nmain(5) nrunmh(1) seed(1) notable
assert _rc == 198
capture estat gof, stats(outdegree)
assert _rc == 198
capture estat simulate, nsim(2)
assert _rc == 198
capture noisily nwsaom, waves(tu1 tu2 tu3) outdegree cycle4 behaltx behavior(zc1 zc2 zc3 : linear quadratic) actormode(1) k0(10) k3(20) seed(1) ml
assert _rc == 198
* a fit without a behavior of the events keeps e(behevents) at 0 and the estat commands work
quietly nwsaom, waves(tu1 tu2 tu3) outdegree cycle4 k0(30) k3(100) seed(1)
assert e(behevents) == 0
quietly estat simulate, nsim(2) seed(1)
di "PASS a behavior of the events: ml, bayes, estat gof and estat simulate refuse it"
exit
