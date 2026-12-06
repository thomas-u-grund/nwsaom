cscript

* RSiena's Offset (sienaAlgorithmCreate(Offset = c(net = v))): a fixed value added to the log-odds of the alter's confirmation in a non-directed relation of
* model type 3 (symtype(confirmation)). Data and reference: dev/saom_offset.R (RSiena 1.6.14, five seeds, n3 = 2000), output dev/saom_offset_R.out:
*   offset 0: outdegree 0.347, rate 3.374; offset 1.5: 0.168, 2.478; offset -1.5: 0.684, 6.091.
* In RSiena the Offset of the settings model has no effect (simulated statistics are identical for offsets 0, 50 and -50), so nwsaom refuses it there.
* Estimates are Monte Carlo: tolerance 0.08 on the outdegree, 15% on the rate.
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
	import delimited "dev/saom_offset_sym_w1.csv", clear
	nwset v1-v30, name(w1) undirected
	import delimited "dev/saom_offset_sym_w2.csv", clear
	nwset v1-v30, name(w2) undirected
}
* 1. estimates equal RSiena's
local i = 0
foreach off in 0 1.5 -1.5 {
	local ++i
	local rd : word `i' of 0.347 0.168 0.684
	local rr : word `i' of 3.374 2.478 6.091
	local sr = 0
	local ss = 0
	foreach sd in 1 2 3 {
		if `off' == 0 quietly nwsaom, wave1(w1) wave2(w2) symmetric symtype(confirmation) outdegree seed(`sd')
		else quietly nwsaom, wave1(w1) wave2(w2) symmetric symtype(confirmation) outdegree offset(`off') seed(`sd')
		matrix b = e(b)
		local sr = `sr' + b[1, 1]
		local ss = `ss' + e(rate)
	}
	di "offset `off': outdegree " `sr'/3 " rate " `ss'/3 "  (RSiena `rd' `rr')"
	assert abs(`sr'/3 - `rd') < 0.08
	assert abs(`ss'/3 / `rr' - 1) < 0.15
}
di "PASS offset(): estimates equal RSiena's within Monte Carlo error"

* 2. e(offset), estat after the fit uses it, and the refusals
quietly nwsaom, wave1(w1) wave2(w2) symmetric symtype(confirmation) outdegree offset(1.5) seed(1)
assert e(offset) == 1.5
quietly nwsaom, wave1(w1) wave2(w2) symmetric symtype(confirmation) outdegree seed(1)
assert missing(e(offset))
capture nwsaom, wave1(w1) wave2(w2) symmetric outdegree offset(1)
assert _rc == 198
capture nwsaom, wave1(w1) wave2(w2) outdegree offset(1)
assert _rc == 198
capture nwsaom, wave1(w1) wave2(w2) symmetric symtype(confirmation) outdegree offset(1) ml
assert _rc == 198
capture nwsaom, wave1(w1) wave2(w2) outdegree reciprocity settings offset(1)
assert _rc == 198
di "PASS offset(): stored and refused where RSiena has no use for it"

* 3. estat simulate after the fit uses the offset: simulating at the fitted values reproduces the observed 208 ties of the second wave with and without
*    offset (with the offset ignored in the simulation the fit of offset(1.5) gives about 170 ties)
foreach off in 0 1.5 {
	quietly nwsaom, wave1(w1) wave2(w2) symmetric symtype(confirmation) outdegree offset(`off') seed(1)
	quietly estat simulate, nsim(300) seed(3)
	matrix S = r(sim)
	mata: st_numscalar("__off_ties", mean(st_matrix("r(sim)")[., 3]))
	di "offset `off': mean simulated ties " scalar(__off_ties)
	local t`=cond(`off' == 0, 0, 1)' = scalar(__off_ties)
}
assert abs(`t0' - 208) < 12
assert abs(`t1' - 208) < 12
di "PASS estat simulate after a fit with offset()"
