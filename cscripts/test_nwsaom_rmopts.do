cscript

* rmoptions(): the algorithm controls of RSiena's sienaAlgorithmCreate for the Robbins-Monro estimation (nsub, n2start, reduceg,
* truncation, doubleAveraging, diagonalize, standardizeVar). Reference: dev/saom_rmopts.R (RSiena 1.6.14, s50 data, mean of three seeds):
* the estimates of every setting agree with RSiena's within Monte Carlo error. The algorithm's structure is checked on the trace of the
* estimator (number of subphases, gain per subphase), and an explicit default setting must reproduce the fit without the option exactly.
local nwcore : env NWCORE
if `"`nwcore'"' == "" {
	di as error "set the environment variable NWCORE to the directory of the nwcommands (core) package"
	exit 198
}
adopath ++ `"`nwcore'"'
capture adopath ++ `"`nwcore'/lib"'
adopath ++ `"`c(pwd)'"'
adopath ++ `"`c(pwd)'/lib"'
adopath ++ `"`c(pwd)'/lib/plugins/macos"'

nwclear
quietly {
	forvalues w = 1/3 {
		import delimited "dev/saom_rmopts_w`w'.csv", clear
		nwset v1-v50, name(w`w') directed
	}
}
local base "waves(w1 w2 w3) outdegree reciprocity transtrip cores(1)"

* 1. an explicit default setting reproduces the fit without the option (same seed, same numbers)
quietly nwsaom, `base' seed(1)
matrix b0 = e(b)
quietly nwsaom, `base' seed(1) rmoptions(nsub(4) reduceg(0.5) truncation(5) doubleaveraging(0) diagonalize(0.2) standardizevar(1))
matrix b1 = e(b)
assert mreldif(b0, b1) < 1e-12
di "PASS explicit default setting = no option"

* 2. every other setting changes the path of the algorithm (the estimates differ) and agrees with RSiena (means of seeds 1 to 3, dev/saom_rmopts.R)
local nset 6
local o1 "nsub(2) reduceg(0.4)"
local r1 "-2.683 2.465 0.626"
local o2 "n2start(80) nsub(3)"
local r2 "-2.684 2.459 0.626"
local o3 "truncation(2)"
local r3 "-2.689 2.455 0.634"
local o4 "doubleaveraging(1)"
local r4 "-2.686 2.461 0.626"
local o5 "diagonalize(0)"
local r5 "-2.69 2.473 0.624"
local o6 "diagonalize(0.6)"
local r6 "-2.678 2.451 0.623"
forvalues i = 1/`nset' {
	matrix s = J(1, 3, 0)
	foreach sd in 1 2 3 {
		quietly nwsaom, `base' seed(`sd') rmoptions(`o`i'')
		matrix bb = e(b)
		matrix s = s + bb[1, 1..3] / 3
		if `sd' == 1 {
			assert mreldif(bb, b0) > 1e-8
		}
	}
	forvalues c = 1/3 {
		assert abs(s[1, `c'] - real(word("`r`i''", `c'))) < 0.15
	}
	di "PASS rmoptions(`o`i'') agrees with RSiena"
}

* 3. structure on the estimator's trace: nsub(2) reduceg(0.4) runs two subphases with the gains 0.2 and 0.08
tempfile lg
global NWSAOM_TRACE 1
log using `"`lg'"', text replace name(rm)
nwsaom, `base' seed(1) rmoptions(nsub(2) reduceg(0.4))
log close rm
global NWSAOM_TRACE 0
tempname fh
file open `fh' using `"`lg'"', read text
file read `fh' line
local s1 0
local s2 0
local s3 0
local g2 0
while r(eof) == 0 {
	if substr(`"`line'"', 1, 10) == "TRACE sub " {
		local sub = real(word(`"`line'"', 3))
		local s`sub' 1
		if `sub' == 2 local g2 = real(word(`"`line'"', 7))
	}
	file read `fh' line
}
file close `fh'
assert `s1' == 1 & `s2' == 1 & `s3' == 0
assert abs(`g2' - 0.08) < 1e-9
di "PASS two subphases, gain 0.2 then 0.08"

* 4. checks
capture nwsaom, `base' seed(1) rmoptions(nsub(0))
assert _rc == 198
capture nwsaom, `base' seed(1) rmoptions(diagonalize(1))
assert _rc == 198
capture nwsaom, `base' seed(1) rmoptions(n2start(1.5))
assert _rc == 198
capture nwsaom, `base' seed(1) rmoptions(nsub(2)) ml
assert _rc == 198
capture nwsaom, `base' seed(1) rmoptions(foo(2))
assert _rc != 0
di "PASS refused values"

* 5. the option is not carried to the next fit
quietly nwsaom, `base' seed(1)
matrix b2 = e(b)
assert mreldif(b0, b2) < 1e-12
di "PASS the setting applies to its own fit only"
* 6. co-evolution with a behavior and two co-evolving networks (nwsaom multinet): the other estimators read the same controls
quietly nwwebuse glasgow, nwclear
quietly nwsaom, waves(glasgow1 glasgow2 glasgow3) outdegree reciprocity behavior(alcohol1 alcohol2 alcohol3) linear avalt seed(1) cores(1)
matrix c0 = e(b)
quietly nwsaom, waves(glasgow1 glasgow2 glasgow3) outdegree reciprocity behavior(alcohol1 alcohol2 alcohol3) linear avalt seed(1) cores(1) rmoptions(nsub(4) reduceg(0.5) truncation(5) doubleaveraging(0) diagonalize(0.2))
matrix c1 = e(b)
assert mreldif(c0, c1) < 1e-12
quietly nwsaom, waves(glasgow1 glasgow2 glasgow3) outdegree reciprocity behavior(alcohol1 alcohol2 alcohol3) linear avalt seed(1) cores(1) rmoptions(nsub(2) reduceg(0.4))
matrix c2 = e(b)
assert mreldif(c0, c2) > 1e-8
di "PASS co-evolution: explicit default = no option, other setting changes the path"
quietly {
	forvalues w = 1/3 {
		import delimited "dev/saom_rmopts_w`w'.csv", clear
		nwset v1-v50, name(w`w') directed
	}
}
quietly nwsaom multinet, net1(w1 w2 w3) net2(glasgow1 glasgow2 glasgow3) eff1(outdegree reciprocity) eff2(outdegree) k0(20) k3(100) seed(1)
matrix m0 = e(b)
quietly nwsaom multinet, net1(w1 w2 w3) net2(glasgow1 glasgow2 glasgow3) eff1(outdegree reciprocity) eff2(outdegree) k0(20) k3(100) seed(1) rmoptions(nsub(4) reduceg(0.5))
matrix m1 = e(b)
assert mreldif(m0, m1) < 1e-12
quietly nwsaom multinet, net1(w1 w2 w3) net2(glasgow1 glasgow2 glasgow3) eff1(outdegree reciprocity) eff2(outdegree) k0(20) k3(100) seed(1) rmoptions(nsub(2) reduceg(0.4))
matrix m2 = e(b)
assert mreldif(m0, m2) > 1e-8
di "PASS multinet: explicit default = no option, other setting changes the path"
di "test_nwsaom_rmopts: all passed"
