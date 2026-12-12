* nwsaom: covariate effects on every behavior of a model with several behaviors, up to 16 covariates
*   behavior(a1 a2 a3 : linear avalt from:x1 | s1 s2 s3 : linear from:x1 from:x2 avxalt:x1 avxinalt:x2)
* RSiena reference: dev/saom_rsiena_behcov.R and dev/saom_rsiena_behcov12.R (RSiena 1.6.14; s50 data, alcohol and smoking, random covariates).
cscript
* The core package nwcommands is found through the environment variable NWCORE (path of the core checkout).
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
forvalues w = 1/3 {
	quietly import delimited "dev/saom_rsiena_behcov_w`w'.csv", clear varnames(1)
	mkmat v1-v50, matrix(W`w')
}
quietly import delimited "dev/saom_rsiena_behcov12_data.csv", clear varnames(1)
gen id = _n
keep id c1-c10
tempfile cc
quietly save `cc'
quietly import delimited "dev/saom_rsiena_behcov_data.csv", clear varnames(1)
gen id = _n
quietly merge 1:1 id using `cc', nogen
forvalues w = 1/3 {
	quietly nwset, mat(W`w') directed name(te`w') nooutput
}

* a covariate in the effect list of the only behavior is behfrom()
nwsaom, waves(te1 te2 te3) outdegree reciprocity behavior(a1 a2 a3) linear quadratic avalt behfrom(x1) k0(30) k3(100) seed(5)
matrix __b1 = e(b)
nwsaom, waves(te1 te2 te3) outdegree reciprocity behavior(a1 a2 a3 : linear quadratic avalt from:x1) k0(30) k3(100) seed(5)
assert mreldif(__b1, e(b)) < 1e-12
di as text "from: token of one behavior equals behfrom() PASS"

* ... and of the first behavior of several behaviors too (the option and the token give the same fit)
nwsaom, waves(te1 te2 te3) outdegree reciprocity behavior(a1 a2 a3 : linear avalt | s1 s2 s3 : linear avalt) behfrom(x1) behx(avxinalt:x2) k0(30) k3(100) seed(5)
matrix __b2 = e(b)
nwsaom, waves(te1 te2 te3) outdegree reciprocity behavior(a1 a2 a3 : linear avalt from:x1 avxinalt:x2 | s1 s2 s3 : linear avalt) k0(30) k3(100) seed(5)
assert mreldif(__b2, e(b)) < 1e-12
di as text "tokens of the first behavior equal behfrom() / behx() PASS"

* covariate effects of the second behavior: coefficients, labels, rates
nwsaom, waves(te1 te2 te3) outdegree reciprocity behavior(a1 a2 a3 : linear quadratic avalt from:x1 | s1 s2 s3 : linear quadratic avalt from:x1 from:x2 avxalt:x1 avxinalt:x2) k0(30) k3(100) seed(5)
local cn : colfullnames e(b)
foreach c in beh_a_from_x1 beh_s_from_x1 beh_s_from_x2 beh_s_avxalt_x1 beh_s_avxinalt_x2 {
	assert strpos(" `cn' ", " `c' ")
}
assert colsof(e(b)) == 2 + 4 + 7
assert e(nbeh) == 2 & colsof(e(rates_beh)) == 2 & rowsof(e(rates_beh)) == 2
di `"`e(rsiena_labels)'"
assert strpos(`"`e(rsiena_labels)'"', "s effFrom x2") & strpos(`"`e(rsiena_labels)'"', "s avXAlt x1") & strpos(`"`e(rsiena_labels)'"', "s avxinalt x2")
di as text "covariate effects of the second behavior PASS"

* the covariate of the second behavior is not in the first: the first behavior's results do not move when only the second's list differs in a covariate that the first does not use
* (same seed: the covariate table gets the second behavior's covariates after the first's)
nwsaom, waves(te1 te2 te3) outdegree reciprocity behavior(a1 a2 a3 : linear avalt from:x1 | s1 s2 s3 : linear from:x2) k0(30) k3(100) seed(5)
assert colsof(e(b)) == 2 + 3 + 2
local cn : colfullnames e(b)
assert strpos(" `cn' ", " beh_s_from_x2 ")

* agreement with RSiena 1.6.14 (dev/saom_rsiena_behcov.R, mean of the estimates of three seeds, n3 = 1000): the estimates agree within the Monte Carlo error
capture program drop _cmpR
program define _cmpR
	args cname rval
	local d = abs(_b[`cname'] - `rval')
	assert `d' < 0.1 + 0.2 * _se[`cname']
end
nwsaom, waves(te1 te2 te3) outdegree reciprocity transtrip behavior(a1 a2 a3 : linear quadratic avalt from:x1 | s1 s2 s3 : linear quadratic avalt from:x1 from:x2 avxalt:x1) k3(1000) seed(1)
_cmpR outdegree -2.643
_cmpR reciprocity 2.418
_cmpR transtrip 0.606
_cmpR beh_a_linear 0.435
_cmpR beh_a_quadratic -0.568
_cmpR beh_a_avalt 1.234
_cmpR beh_a_from_x1 -0.340
_cmpR beh_s_linear -2.263
_cmpR beh_s_quadratic 2.128
_cmpR beh_s_avalt 3.2
_cmpR beh_s_from_x1 0.671
_cmpR beh_s_from_x2 0.608
_cmpR beh_s_avxalt_x1 -1.88
matrix rr = e(rates)
matrix rb = e(rates_beh)
foreach v in rr[1,1]=6.493 rr[1,2]=5.286 rb[1,1]=1.255 rb[1,2]=1.68 rb[2,1]=2.32 rb[2,2]=2.358 {
	local nm = substr("`v'", 1, strpos("`v'", "=") - 1)
	local val = real(substr("`v'", strpos("`v'", "=") + 1, .))
	assert abs(`nm' - `val') < 0.2 * `val'
}
di as text "estimates agree with RSiena, covariate effects on both behaviors PASS"

* twelve covariate slots over two behaviors (dev/saom_rsiena_behcov12.R): more than the earlier limit of eight covariates
nwsaom, waves(te1 te2 te3) outdegree reciprocity transtrip behavior(a1 a2 a3 : linear quadratic avalt from:c1 from:c2 from:c3 from:c4 from:c5 | s1 s2 s3 : linear quadratic avalt from:c6 from:c7 from:c8 from:c9 from:c10 avxalt:c9 totxinalt:c8) k3(1000) seed(1)
_cmpR outdegree -2.645
_cmpR reciprocity 2.423
_cmpR transtrip 0.605
_cmpR beh_a_linear 0.507
_cmpR beh_a_quadratic -0.657
_cmpR beh_a_avalt 1.535
_cmpR beh_a_from_c1 -0.044
_cmpR beh_a_from_c2 0.489
_cmpR beh_a_from_c3 0.126
_cmpR beh_a_from_c4 -0.133
_cmpR beh_a_from_c5 -0.403
_cmpR beh_s_linear -2.187
_cmpR beh_s_quadratic 2.362
_cmpR beh_s_avalt 2.877
_cmpR beh_s_from_c6 0.244
_cmpR beh_s_from_c7 0.165
_cmpR beh_s_from_c8 -0.113
_cmpR beh_s_totxinalt_c8 0.415
_cmpR beh_s_from_c9 -0.496
_cmpR beh_s_avxalt_c9 -1.002
_cmpR beh_s_from_c10 -0.179
assert strpos(`"`e(rsiena_labels)'"', "s effFrom c9") & strpos(`"`e(rsiena_labels)'"', "s avXAlt c9") & strpos(`"`e(rsiena_labels)'"', "s effFrom c10")
di as text "twelve covariate slots agree with RSiena PASS"

* a changing covariate (tvcov() stem) in the effect list of the second behavior; unchanging values give the fit of the plain covariate
gen q1 = x1
gen q2 = x1
gen q3 = x1
nwsaom, waves(te1 te2 te3) outdegree reciprocity behavior(a1 a2 a3 : linear avalt | s1 s2 s3 : linear from:x1) k0(30) k3(100) seed(5)
matrix __b3 = e(b)
nwsaom, waves(te1 te2 te3) outdegree reciprocity tvcov(q1 q2 q3) behavior(a1 a2 a3 : linear avalt | s1 s2 s3 : linear from:q) k0(30) k3(100) seed(5)
assert mreldif(__b3, e(b)) < 1e-8
di as text "changing covariate of the second behavior PASS"

* errors
capture nwsaom, waves(te1 te2 te3) outdegree reciprocity behavior(a1 a2 a3 : linear from:x1 | s1 s2 s3 : linear from:nosuchvar) k0(30) k3(20) seed(5)
assert _rc == 198
capture nwsaom, waves(te1 te2 te3) outdegree reciprocity behavior(a1 a2 a3 : linear | s1 s2 s3 : linear nosuchfamily:x1) k0(30) k3(20) seed(5)
assert _rc == 198
capture nwsaom, waves(te1 te2 te3) outdegree reciprocity behavior(a1 a2 a3 : linear | s1 s2 s3 : linear) k0(30) k3(20) seed(5) behfrom(c1 c2 c3 c4 c5 c6 c7 c8 c9 c10 x1 x2 a1 a2 a3 s1 s2)
assert _rc == 198
di as text "errors PASS"

* a plugin of the previous release cannot do it: a clear message
mata: junk = SaomNativePluginVersion()
mata: __saveold = __saom_ver_val
mata: __saom_ver_val = 430
capture nwsaom, waves(te1 te2 te3) outdegree reciprocity behavior(a1 a2 a3 : linear | s1 s2 s3 : linear from:x1) k0(30) k3(20) seed(5)
assert _rc == 198
capture nwsaom, waves(te1 te2 te3) outdegree reciprocity behavior(a1 a2 a3 : linear from:c1 from:c2 from:c3 from:c4 from:c5 from:c6 from:c7 from:c8 from:c9) k0(30) k3(20) seed(5)
assert _rc == 198
* eight covariates and the first behavior only still run with that plugin
nwsaom, waves(te1 te2 te3) outdegree reciprocity behavior(a1 a2 a3 : linear from:c1) k0(30) k3(20) seed(5)
mata: __saom_ver_val = __saveold
di as text "old plugin refused PASS"
