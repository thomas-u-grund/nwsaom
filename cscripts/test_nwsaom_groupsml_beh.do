* ml and nwsaom bayes with groups() and a co-evolving behavior, and with a non-directed network.
* (1) two groups of three actors (one period each, behavior levels 0..2, different behavior means in the two groups): the mean complete-data score of the ML chain at
*     fixed parameters against the exact observed-data score by enumeration (dev/saom_groups_exact_beh.R); the behavior constants (overall mean) are per group
* (2) three groups (15, 20, 15 actors, dev/saom_groups_actors.csv): ml and nwsaom bayes with a behavior against RSiena 1.6.14 siena07(maxlike = TRUE) on the group object
*     (dev/saom_groups_ml_beh.R, 8 seeds, dev/saom_groups_ml_beh_ref.csv; RSiena's own ml runs are noisy: sd of the rates up to 0.3, tolerance accordingly)
* (3) the same groups with a non-directed network (forcing model): effects against RSiena maxlike (dev/saom_groups_ml_sym.R, dev/saom_groups_ml_sym_ref.csv)
* (4) refusals: composition change (RSiena's own message), several behaviors, the hierarchical analysis with a behavior
cscript
set linesize 255
local nwcore : env NWCORE
if `"`nwcore'"' == "" {
	di as error "set the environment variable NWCORE to the directory of the nwcommands (core) package"
	exit 198
}
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
quietly do `"`nwcore'/unw_core.do"'
do unw_saom.do

* ---- (1) exact score
nwclear
set obs 6
gen grp = cond(_n <= 3, 1, 2)
gen a1 = .
gen a2 = .
replace a1 = 0 in 1
replace a1 = 1 in 2
replace a1 = 1 in 3
replace a2 = 1 in 1
replace a2 = 1 in 2
replace a2 = 2 in 3
replace a1 = 0 in 4
replace a1 = 0 in 5
replace a1 = 1 in 6
replace a2 = 0 in 4
replace a2 = 1 in 5
replace a2 = 1 in 6
matrix W1 = J(6,6,0)
matrix W2 = J(6,6,0)
matrix W1[1,2]=1
matrix W1[2,3]=1
matrix W2[1,2]=1
matrix W2[1,3]=1
matrix W2[2,1]=1
matrix W1[4,6]=1
matrix W1[5,4]=1
matrix W2[4,6]=1
matrix W2[5,4]=1
matrix W2[5,6]=1
matrix W2[6,5]=1
nwset, mat(W1) name(t1) nooutput
nwset, mat(W2) name(t2) nooutput
nwsaom, waves(t1 t2) groups(grp) outdegree reciprocity behegox behavior(a1 a2) linear quadratic avalt k3(100) seed(1) cores(1) unconditional noallowonly
nwsaom_ml, theta0(-0.8 0.5 0.3 0.4 -0.3 0.6) rate0(3 2.5 2 1.5) nsub(0) n1(5) n3(60000) mult(10) seed(5) notable
matrix S = e(ml_score)
* exact score (dev/saom_groups_exact_beh.R): effects (outdegree, reciprocity, behavior egoX, linear, quadratic, avAlt), network rates, behavior rates
matrix X = (3.79019, 1.141076, -0.5408454, 0.4283576, -1.068598, -0.3810124, 0.1059886, -0.1238297, 0.1247456, -0.3725085)
forvalues j = 1/10 {
	di "score `j': chain " S[1,`j'] "  exact " X[1,`j']
	assert abs(S[1,`j'] - X[1,`j']) < 0.2
}
display "PASS: exact ML score of two groups with a behavior"

* ---- (2) three groups, behavior, against RSiena
nwclear
import delimited "dev/saom_groups_actors.csv", clear
forvalues w = 1/3 {
	preserve
	import delimited "dev/saom_groups_w`w'.csv", clear varnames(nonames)
	mkmat v*, matrix(G`w')
	restore
	nwset, mat(G`w') name(g`w') nooutput
}
frame create ref
frame ref: import delimited "dev/saom_groups_ml_beh_ref.csv", clear
capture program drop __mlchk
program define __mlchk
	args x rname tol rel
	quietly frame ref: summarize theta if name == "`rname'", meanonly
	local y = r(mean)
	local t = `tol' + `rel' * abs(`y')
	di "`rname': nwsaom " %8.3f `x' "  RSiena " %8.3f `y' "  (tolerance " %5.3f `t' ")"
	if abs(`x' - `y') > `t' {
		di as error "`rname': nwsaom `x' against RSiena `y' (tolerance `t')"
		exit 9
	}
end
local opts outdegree reciprocity transtrip behavior(alc1 alc2 alc3) linear quadratic avalt behegox behaltx
forvalues s = 1/3 {
	quietly nwsaom, waves(g1 g2 g3) groups(group) `opts' k3(500) seed(`s') cores(1) unconditional noallowonly
	quietly nwsaom_ml, n3(1000) seed(`=10 + `s'') notable
	assert e(estimator) == "ml" & e(has_behavior) == 1
	assert colsof(e(rates_ml)) == 6 & colsof(e(rates_beh_ml)) == 6
	matrix __mb = e(b), e(rates_ml)[1, 1..6], e(rates_beh_ml)[1, 1..6]
	if `s' == 1 matrix __mm = __mb
	else matrix __mm = __mm + __mb
}
matrix __mm = __mm / 3
matrix colnames __mm = outdegree reciprocity transtrip behegox behaltx lin quad avalt r1 r2 r4 r5 r7 r8 b1 b2 b4 b5 b7 b8
local nm outdegree reciprocity transtrip behegox behaltx lin quad avalt
local rn `" "outdegree (density)" "reciprocity" "transitive triplets" "alc ego" "alc alter" "alc linear shape" "alc quadratic shape" "alc average alter" "'
forvalues k = 1/8 {
	local r : word `k' of `rn'
	__mlchk `=__mm[1,`k']' "`r'" 0.15 0
}
local c = 8
foreach p in 1 2 4 5 7 8 {
	local c = `c' + 1
	__mlchk `=__mm[1,`c']' "constant net rate (period `p')" 0.4 0.2
}
foreach p in 1 2 4 5 7 8 {
	local c = `c' + 1
	__mlchk `=__mm[1,`c']' "rate alc (period `p')" 0.35 0.2
}
display "PASS: ml with groups and a behavior agrees with RSiena maxlike"

* Bayes: the posterior means of the same model agree with the maximum likelihood estimates
nwsaom, waves(g1 g2 g3) groups(group) `opts' k3(500) seed(1) cores(1) unconditional noallowonly
nwsaom bayes, nprewarm(20) nwarm(100) nmain(300) nrunmh(10) seed(5) notable
assert e(has_behavior) == 1 & colsof(e(rates)) == 6 & colsof(e(rates_beh)) == 6
local names : colnames e(rates_beh)
assert "`names'" == "rate_period1 rate_period2 rate_period4 rate_period5 rate_period7 rate_period8"
forvalues k = 1/8 {
	assert abs(el(e(b), 1, `k') - __mm[1, `k']) < 0.45
}
forvalues k = 1/6 {
	assert abs(el(e(rates), 1, `k') - __mm[1, 8 + `k']) < 0.5 * __mm[1, 8 + `k'] + 0.3
	assert abs(el(e(rates_beh), 1, `k') - __mm[1, 14 + `k']) < 0.5 * __mm[1, 14 + `k'] + 0.3
}
display "PASS: Bayes with groups and a behavior agrees with maximum likelihood"
frame drop ref

* ---- (3) non-directed network, forcing model
nwclear
import delimited "dev/saom_groups_actors.csv", clear
forvalues w = 1/3 {
	preserve
	import delimited "dev/saom_groups_sym_w`w'.csv", clear varnames(nonames)
	mkmat v*, matrix(Gs`w')
	restore
	nwset, mat(Gs`w') undirected name(g`w') nooutput
}
frame create ref
frame ref: import delimited "dev/saom_groups_ml_sym_ref.csv", clear
forvalues s = 1/3 {
	quietly nwsaom, waves(g1 g2 g3) groups(group) symmetric outdegree transtriads degplusc egox(alc) k3(500) seed(`s') cores(1) unconditional noallowonly
	quietly nwsaom_ml, n3(1000) seed(`=10 + `s'') notable
	matrix __mb = e(b)
	if `s' == 1 matrix __mm = __mb
	else matrix __mm = __mm + __mb
}
matrix __mm = __mm / 3
matrix colnames __mm = outdegree egox degplusc transtriads
__mlchk `=__mm[1, colnumb(__mm, "outdegree")]' "degree (density)" 0.2 0
__mlchk `=__mm[1, colnumb(__mm, "transtriads")]' "transitive triads" 0.2 0
__mlchk `=__mm[1, colnumb(__mm, "degplusc")]' "degree act+pop (centrd)" 0.12 0
__mlchk `=__mm[1, colnumb(__mm, "egox")]' "alc ego" 0.12 0
display "PASS: ml with groups and a non-directed network agrees with RSiena maxlike (effects)"
nwsaom bayes, nprewarm(20) nwarm(100) nmain(300) nrunmh(10) seed(5) notable
forvalues k = 1/4 {
	assert abs(el(e(b), 1, `k') - __mm[1, `k']) < 0.4
}
display "PASS: Bayes with groups and a non-directed network agrees with maximum likelihood"
frame drop ref

* ---- (4) refusals
nwclear
import delimited "dev/saom_groups_mbactors.csv", clear
forvalues w = 1/3 {
	preserve
	import delimited "dev/saom_groups_w`w'.csv", clear varnames(nonames)
	mkmat v*, matrix(G`w')
	restore
	nwset, mat(G`w') name(g`w') nooutput
}
quietly nwsaom, waves(g1 g2 g3) groups(group) outdegree reciprocity behavior(alc1 alc2 alc3) linear quadratic present(p1 p2 p3) k3(100) seed(1) cores(1) unconditional noallowonly
capture nwsaom_ml, n3(100)
assert _rc == 198
capture nwsaom bayes, nmain(10)
assert _rc == 198
quietly nwsaom, waves(g1 g2 g3) groups(group) outdegree reciprocity behavior(alc1 alc2 alc3 : linear quadratic | smk1 smk2 smk3 : linear quadratic) k3(100) seed(1) cores(1) unconditional noallowonly
capture nwsaom_ml, n3(100)
assert _rc == 198
capture nwsaom bayes, nmain(10)
assert _rc == 198
quietly nwsaom, waves(g1 g2 g3) groups(group) outdegree reciprocity behavior(alc1 alc2 alc3) linear quadratic k3(100) seed(1) cores(1) unconditional noallowonly
capture nwsaom bayes, hierarchical random(outdegree)
assert _rc == 198
display "PASS: refusals with groups"
