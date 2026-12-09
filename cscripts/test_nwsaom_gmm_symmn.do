cscript

* RSiena's generalized method of moments beyond the directed one-mode case: (1) gmm(crprod from to) of a second network when the dependent network is non-directed
* (sym1; the second network directed or non-directed) or two-mode (net1 a two-mode network, net2 a one-mode network on the actors); (2) gmm(egox:behavior simx:behavior)
* of a non-directed network with a co-evolving behavior.
* Data and reference: dev/saom_gmm_mnsym.R (sym, tm), dev/saom_gmm_symbeh.R (RSiena 1.6.14; outputs dev/saom_gmm_mnsym_R.out, dev/saom_gmm_tm_R.out, dev/saom_gmm_symbeh_R.out).
* RSiena's targets (summed over the periods): non-directed network with the directed second network crprod 67, from 66, to 85; with the non-directed second network 98, 176, 122;
* two-mode network on a one-mode network: to_gmm 253 (and from_gmm of the one-mode network on the two-mode one, 253); non-directed network with a behavior: egoX_gmm 41.7778, simX_gmm 6.3764.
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
	import delimited "dev/saom_gmm_sym_w`k'.csv", clear
	nwset v1-v30, name(s`k') undirected
	import delimited "dev/saom_gmm_mnsym_b`k'.csv", clear
	nwset v1-v30, name(u`k') undirected
	import delimited "dev/saom_mn_b`k'.csv", clear
	keep in 1/30
	keep v1-v30
	nwset v1-v30, name(d`k') directed
}

* 1. the observed statistics equal RSiena's targets (the columns: net1 outdegree, the statistic, net2 outdegree [reciprocity]; a non-directed outdegree counts every tie twice)
global NWSAOM_TRACE 5
foreach g in crprod from to {
	if "`g'" == "crprod" local w1 = 67
	if "`g'" == "from" local w1 = 66
	if "`g'" == "to" local w1 = 85
	if "`g'" == "crprod" local w2 = 98
	if "`g'" == "from" local w2 = 176
	if "`g'" == "to" local w2 = 122
	quietly nwsaom multinet, net1(s1 s2 s3) net2(d1 d2 d3) sym1 eff1(outdegree) eff2(outdegree reciprocity) gmm(`g') k0(30) k3(30) seed(1)
	matrix t = __nwsaom_tr_target
	assert t[1,1] + t[2,1] == 130 & t[1,2] + t[2,2] == `w1'
	quietly nwsaom multinet, net1(s1 s2 s3) net2(u1 u2 u3) sym1 sym2 eff1(outdegree) eff2(outdegree) gmm(`g') k0(30) k3(30) seed(1)
	matrix t = __nwsaom_tr_target
	assert t[1,1] + t[2,1] == 130 & t[1,2] + t[2,2] == `w2' & t[1,3] + t[2,3] == 322
}
global NWSAOM_TRACE
di "PASS gmm(crprod from to) of a non-directed network equals RSiena's targets (directed and non-directed second network)"

clear
forvalues w = 1/3 {
	import delimited using "dev/saom_gmm_tm_t`w'.csv", clear
	mkmat v*, matrix(__T`w')
	import delimited using "dev/saom_gmm_tm_o`w'.csv", clear
	mkmat v*, matrix(__O`w')
}
clear
forvalues w = 1/3 {
	nwset, mat(__T`w') bipartite name(nt`w') nooutput
	nwset, mat(__O`w') directed name(no`w') nooutput
}
global NWSAOM_TRACE 5
quietly nwsaom multinet, net1(nt1 nt2 nt3) net2(no1 no2 no3) eff1(outdegree) eff2(outdegree reciprocity) gmm(net1:to) k0(10) k3(10) seed(1) noallowonly noconstraints
matrix t = __nwsaom_tr_target
assert t[1,1] + t[2,1] == 202 & t[1,2] + t[2,2] == 253
quietly nwsaom multinet, net1(nt1 nt2 nt3) net2(no1 no2 no3) eff1(outdegree) eff2(outdegree reciprocity) gmm(net2:from) k0(10) k3(10) seed(1) noallowonly noconstraints
matrix t = __nwsaom_tr_target
assert t[1,1] + t[2,1] == 202 & t[1,4] + t[2,4] == 253
global NWSAOM_TRACE
di "PASS gmm(to) of a two-mode network (and from of the one-mode network on it) equals RSiena's targets"

nwclear
quietly {
	forvalues k = 1/3 {
		import delimited "dev/saom_gmm_sym_w`k'.csv", clear
		nwset v1-v30, name(s`k') undirected
	}
	import delimited "dev/saom_gmm_symbeh_a.csv", clear
}
global NWSAOM_TRACE 5
quietly nwsaom, waves(s1 s2 s3) symmetric outdegree transtriads behavior(a1 a2 a3) linear quadratic gmm(egox:behavior simx:behavior) k0(30) k3(30) seed(1)
matrix t = __nwsaom_tr_target
global NWSAOM_TRACE
assert abs(t[1,2] + t[2,2] - 20) < 1e-8
assert abs(t[1,3] + t[2,3] - 41.7778) < 1e-3
assert abs(t[1,4] + t[2,4] - 6.3764) < 1e-3
di "PASS gmm(egox:behavior simx:behavior) of a non-directed network equals RSiena's targets"

* 2. estimates (RSiena, mean of five seeds; tolerances wide, RSiena's own convergence for crprod and to is poor)
nwsaom, waves(s1 s2 s3) symmetric outdegree transtriads behavior(a1 a2 a3) linear quadratic gmm(egox:behavior simx:behavior) seed(5)
matrix b = e(b)
* R: outdegree -1.904 (se 0.179), transTriads 0.991 (0.213), linear 0.268 (0.161), quad -0.206 (0.112); net rates 2.472 1.443
assert abs(b[1,1] + 1.904) < 0.5 & abs(b[1,2] - 0.991) < 0.5 & abs(b[1,3] - 0.268) < 0.3 & abs(b[1,4] + 0.206) < 0.25
di "PASS estimates of the non-directed network with the behavior (egox:behavior simx:behavior) agree with RSiena"

nwclear
quietly forvalues k = 1/3 {
	import delimited "dev/saom_gmm_sym_w`k'.csv", clear
	nwset v1-v30, name(s`k') undirected
	import delimited "dev/saom_gmm_mnsym_b`k'.csv", clear
	nwset v1-v30, name(u`k') undirected
	import delimited "dev/saom_mn_b`k'.csv", clear
	keep in 1/30
	keep v1-v30
	nwset v1-v30, name(d`k') directed
}
* sym net, directed second net, from_gmm: R outdegree -1.473, adv outdegree -1.032, reciprocity 0.708; rates 1.957 1.314 | 2.491 2.598
nwsaom multinet, net1(s1 s2 s3) net2(d1 d2 d3) sym1 eff1(outdegree) eff2(outdegree reciprocity) gmm(from) seed(7)
matrix b = e(b)
assert abs(b[1,1] + 1.473) < 0.5 & abs(b[1,2] + 1.032) < 0.3 & abs(b[1,3] - 0.708) < 0.45
* sym net, symmetric second net, from_gmm: R outdegree -1.480, second outdegree -0.519; rates 1.879 1.273 | 1.660 1.775
nwsaom multinet, net1(s1 s2 s3) net2(u1 u2 u3) sym1 sym2 eff1(outdegree) eff2(outdegree) gmm(from) seed(7)
matrix b = e(b)
assert abs(b[1,1] + 1.48) < 0.5 & abs(b[1,2] + 0.519) < 0.3
di "PASS estimates of a non-directed network with gmm(from) of a second network agree with RSiena"

clear
forvalues w = 1/3 {
	import delimited using "dev/saom_gmm_tm_t`w'.csv", clear
	mkmat v*, matrix(__T`w')
	import delimited using "dev/saom_gmm_tm_o`w'.csv", clear
	mkmat v*, matrix(__O`w')
}
clear
forvalues w = 1/3 {
	nwset, mat(__T`w') bipartite name(nt`w') nooutput
	nwset, mat(__O`w') directed name(no`w') nooutput
}
* two-mode net on a one-mode net, to_gmm: R two density 1.249 (se 0.53), one reciprocity 0.527; rates one 0.907 0.940, two 0.886 0.889
nwsaom multinet, net1(nt1 nt2 nt3) net2(no1 no2 no3) eff1(outdegree) eff2(outdegree reciprocity) gmm(net1:to) seed(7) noallowonly noconstraints
matrix b = e(b)
matrix r = e(rates)
assert abs(b[1,1] - 1.249) < 0.9 & abs(b[1,3] - 0.527) < 0.5
assert abs(r[1,1] - 0.886) < 0.3 & abs(r[2,1] - 0.907) < 0.3
di "PASS estimates of a two-mode network with gmm(net1:to) agree with RSiena"

* 3. what RSiena cannot run reproducibly or nwsaom does not offer is refused
capture noisily nwsaom multinet, net1(s1 s2 s3) net2(d1 d2 d3) sym1 eff1(outdegree) eff2(outdegree) gmm(net3:from) k3(10)
assert _rc == 198
capture noisily nwsaom multinet, net1(s1 s2 s3) net2(d1 d2 d3) sym1 eff1(outdegree) eff2(outdegree) gmm(newrecip) k3(10)
assert _rc == 198
di "PASS refusals"
