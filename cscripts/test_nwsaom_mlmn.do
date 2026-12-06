* nwsaom: Bayes and maximum likelihood for two co-evolving networks (multinet) and for a non-directed network (forcing model).
* 1. exact check: with fixed effects and rates on 3 actors the mean complete-data score of the ML chain equals the exact score of the
*    observed-data likelihood (R: dev/saom_ml_exact_mn.R, uniformised series) up to Monte Carlo error
* 2. the mean chain length of the Bayes chain equals the exact expected number of ministeps (dev/saom_bayes_exact_mn.R), without and with
*    constraints between the networks and allowOnly
* 3. refusals: non-directed models other than forcing (two networks with a behavior: cscripts/test_nwsaom_mlmnbeh.do)
* Note on the cross-network effect: on the s50 friendship network plus the second network of dev/saom_mn_b*.csv, crprod is about 0.34 under
*    the Method of Moments but about 1.8 under maximum likelihood and Bayes. RSiena 1.6.14 shows the same gap on the same data and model
*    (dev/saom_mom_mn.R: MoM crprod 0.338; dev/saom_ml_mn.R, siena07 maxlike: outdegree -2.90, reciprocity 2.81, crprod 1.80; nwsaom ml:
*    -2.96, 2.77, 1.86). The second network is synthetic and the model is misspecified for it, so the two estimators answer differently; it is
*    not a bug of the chain (whose score and length are checked against exact enumeration above).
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

matrix X1 = (0,1,0\0,0,1\0,0,0)
matrix X2 = (0,1,1\1,0,1\0,0,0)
matrix X3 = (0,0,1\1,0,1\0,1,0)
matrix Z1 = (0,0,0\0,0,1\0,0,0)
matrix Z2 = (0,1,0\0,0,1\0,0,0)
matrix Z3a = (0,0,0\1,0,1\0,0,0)
matrix Z3b = (0,0,1\0,0,1\0,0,0)
foreach m in X1 X2 X3 Z1 Z2 Z3a Z3b {
	nwset, mat(`m') directed name(n`m') nooutput
}
program define mnfake, eclass
	args z3 opts
	capture nwsaom multinet, net1(nX1 nX2 nX3) net2(nZ1 nZ2 `z3') cross1(crprod) k0(0) k3(1) seed(3) `opts'
	matrix b = (-1, .8, 1.2, -.5, .6)
	matrix colnames b = net1_outdegree net1_reciprocity net1_x_crprod net2_outdegree net2_reciprocity
	matrix V = I(5) * .01
	matrix colnames V = net1_outdegree net1_reciprocity net1_x_crprod net2_outdegree net2_reciprocity
	matrix rownames V = net1_outdegree net1_reciprocity net1_x_crprod net2_outdegree net2_reciprocity
	matrix R = (2.5, 2.5 \ 1.5, 1.5 \ .5, .5 \ .3, .3)
	matrix colnames R = period1 period2
	matrix rownames R = rate_net1 rate_net2 se_net1 se_net2
	ereturn post b V, obs(3)
	ereturn local cmd "nwsaom_multinet"
	ereturn scalar nwaves = 3
	ereturn scalar has_behavior = 0
	ereturn matrix rates = R
end

* 1. exact score (no constraints, no allowOnly): X outdegree, reciprocity, crprod, Z outdegree, reciprocity, rates X1 X2 Z1 Z2 (the plugin orders the rates by network)
mnfake nZ3a "noconstraints noallowonly"
nwsaom_ml, theta0(-1 .8 1.2 -.5 .6) rate0(2.5 2.5 1.5 1.5) nsub(0) n1(5) n3(60000) mult(10) seed(5) notable
matrix S = e(ml_score)
matrix E = (3.0004, .3929, 1.1487, .2232, -.6507, .0311, .0181, -.5019, .1196)
forvalues k = 1/9 {
	assert abs(S[1,`k'] - E[1,`k']) < .2
}
di "PASS ml score of two networks equals the exact score"

* 2. mean chain length
local exact_A 23.5496
local exact_B 23.7632
local exact_C 22.6759
local exact_D 24.1234
foreach c in "A nZ3a|noconstraints noallowonly" "B nZ3b|noallowonly" "C nZ3a|noconstraints" "D nZ3b|" {
	local lab = substr("`c'", 1, 1)
	local rest = substr("`c'", 3, .)
	gettoken z3 opts : rest, parse("|")
	local opts = substr(trim("`opts'"), 2, .)
	mnfake `z3' "`opts'"
	nwsaom bayes, nprewarm(0) nwarm(20) nmain(15000) nrunmh(3) nimprovemh(0) theta0(-1 .8 1.2 -.5 .6) rate0(2.5 2.5 1.5 1.5) fixrates nsampconst(0) seed(11) notable
	assert abs(e(mean_chain_length) - `exact_`lab'') < 0.35
	di "PASS chain length case `lab'"
}

* 3. refusals
nwwebuse glasgow, nwclear
nwsaom, waves(glasgow1 glasgow2 glasgow3) outdegree reciprocity seed(1) k3(60)
capture noisily nwsaom, waves(glasgow1 glasgow2 glasgow3) symmetric symtype(joint) outdegree ml seed(1)
assert _rc == 198
di "PASS refusal of a non-directed model other than forcing"
exit
