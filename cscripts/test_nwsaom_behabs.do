cscript

* RSiena's behModelType = 2 (boundary-absorbing behavior model, BehaviorVariable::calculateProbabilities()): at a boundary of the range the direction that is
* not possible counts as a second no-change option. nwsaom: behmodeltype(2) (one value per behavior). Data and reference: dev/saom_behabs.R
* (RSiena 1.6.14, five seeds, n3 = 2500), output dev/saom_behabs_R.out; Monte Carlo tolerance 0.2.
*  one behavior A, behModelType 1: rates 2.526 / 0.667, outdegree 0.017, reciprocity 0.284, linear 0.425, quadratic -0.149, avalt -0.543
*  one behavior A, behModelType 2: rates 2.524 / 0.733, outdegree 0.018, reciprocity 0.285, linear 0.461, quadratic -0.312, avalt -0.546
*  two behaviors (A = 2, S = 2): rates 2.515 / 0.731 / 1.639 ... see the reference output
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
	import delimited "dev/saom_behabs_w1.csv", clear
	nwset v1-v40, name(w1) directed
	import delimited "dev/saom_behabs_w2.csv", clear
	nwset v1-v40, name(w2) directed
	import delimited "dev/saom_behabs_beh.csv", clear
}
* 1. one behavior
foreach t in 1 2 {
	local q = cond(`t' == 1, -0.149, -0.312)
	local br = cond(`t' == 1, 0.667, 0.733)
	local sq = 0
	local sb = 0
	foreach sd in 1 2 3 {
		quietly nwsaom, waves(w1 w2) outdegree reciprocity behavior(a1 a2) linear quadratic avalt behmodeltype(`t') seed(`sd')
		matrix b = e(b)
		local sq = `sq' + b[1, colnumb(b, "beh_quadratic")]
		matrix rb = e(rates_beh)
		local sb = `sb' + rb[1, 1]
	}
	di "behmodeltype `t': quadratic " `sq'/3 " (RSiena `q'), behavior rate " `sb'/3 " (RSiena `br')"
	assert abs(`sq'/3 - `q') < 0.2
	assert abs(`sb'/3 - `br') < 0.2
}
di "PASS behmodeltype(1) and (2) for one behavior equal RSiena's within Monte Carlo error"

* 2. the default is behmodeltype(1): the same numbers as before
quietly nwsaom, waves(w1 w2) outdegree reciprocity behavior(a1 a2) linear quadratic avalt seed(5)
matrix b0 = e(b)
quietly nwsaom, waves(w1 w2) outdegree reciprocity behavior(a1 a2) linear quadratic avalt behmodeltype(1) seed(5)
matrix b1 = e(b)
assert mreldif(b0, b1) == 0
quietly nwsaom, waves(w1 w2) outdegree reciprocity behavior(a1 a2) linear quadratic avalt behmodeltype(2) seed(5)
matrix b2 = e(b)
assert mreldif(b0, b2) > 0.01
assert e(behabs) == 1
di "PASS behmodeltype(1) is the default, (2) changes the numbers"

* 3. two behaviors, one value each
local sq = 0
local ss = 0
foreach sd in 1 2 3 {
	quietly nwsaom, waves(w1 w2) outdegree reciprocity behavior(a1 a2 : linear quadratic avalt | s1 s2 : linear avalt) behmodeltype(2 2) seed(`sd')
	matrix b = e(b)
	local sq = `sq' + b[1, colnumb(b, "beh_a_quadratic")]
	local ss = `ss' + b[1, colnumb(b, "beh_s_avalt")]
}
* RSiena (A = 2, S = 2): A quadratic -0.316, S avalt 0.249; with S = 1 the S avalt is 0.372
assert abs(`sq'/3 - (-0.316)) < 0.2
assert abs(`ss'/3 - 0.249) < 0.1
assert e(behabs) == 3
quietly nwsaom, waves(w1 w2) outdegree reciprocity behavior(a1 a2 : linear quadratic avalt | s1 s2 : linear avalt) behmodeltype(1 2) seed(1)
assert e(behabs) == 2
di "PASS behmodeltype() for two behaviors"

* 4. estat simulate uses the model of the fit: the simulated behavior mean at the fitted values differs from the one with the standard model at the same values
capture program drop _t_noabs
program define _t_noabs, eclass
	ereturn scalar behabs = .
end
foreach spec in "a1 a2" "a1 a2 : linear quadratic avalt | s1 s2 : linear avalt" {
	quietly nwsaom, waves(w1 w2) outdegree reciprocity behavior(`spec') `=cond(strpos("`spec'", "|") > 0, "", "linear quadratic avalt")' behmodeltype(`=cond(strpos("`spec'", "|") > 0, "2 2", "2")') seed(1)
	quietly estat simulate, nsim(800) seed(2)
	mata: st_numscalar("__ba_m2", mean(select(st_matrix("r(sim)")[., 6], st_matrix("r(sim)")[., 6] :< .)))
	_t_noabs
	quietly estat simulate, nsim(800) seed(2)
	mata: st_numscalar("__ba_m1", mean(select(st_matrix("r(sim)")[., 6], st_matrix("r(sim)")[., 6] :< .)))
	di "simulated mean behavior: absorbing " scalar(__ba_m2) ", standard " scalar(__ba_m1)
	assert abs(scalar(__ba_m2) - scalar(__ba_m1)) > 0.003
}
di "PASS estat simulate uses behmodeltype()"

* 5. refusals
capture nwsaom, waves(w1 w2) outdegree reciprocity behavior(a1 a2) linear quadratic avalt behmodeltype(3)
assert _rc == 198
capture nwsaom, waves(w1 w2) outdegree reciprocity behavior(a1 a2) linear quadratic avalt behmodeltype(1 2)
assert _rc == 198
capture nwsaom, waves(w1 w2) outdegree reciprocity behmodeltype(2)
assert _rc == 198
capture nwsaom, waves(w1 w2) outdegree reciprocity behavior(a1 a2) linear quadratic avalt behmodeltype(2) ml
assert _rc == 198
di "PASS behmodeltype() refusals"
