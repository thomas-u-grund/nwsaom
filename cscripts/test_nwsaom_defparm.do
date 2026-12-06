cscript

* Effect parameters with a default in RSiena (getEffects()$parm): gwesp and the other gwesp/gwdsp options 69 (nwsaom decay .69),
* outtrunc outmore outthreshold outinv outsqinv 1, avdeg 2. Without a value (or as name(default)) nwsaom takes the default.
* Reference: dev/saom_defparm.R (RSiena 1.6.14, s50 waves 1-3, first 30 actors, targets summed over the two periods), output dev/saom_defparm_R.out.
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
		nwset v1-v30, name(w`k') directed
	}
}
* 1. the observed statistic of each option without a value equals RSiena's target of the effect with its default parameter
local opts   "gwesp gwespfb gwespbf gwespbb gwesprr gwdspff gwdspfb outtrunc outmore outthreshold outinv outsqinv avdeg"
local rs     "55.9685 56.4701 56.9716 44.9716 30.9811 125.9559 138.959 49 49 29 29.1833 10.6738 -35.9333"
global NWSAOM_TRACE 5
local i = 0
foreach o of local opts {
	local ++i
	local r : word `i' of `rs'
	quietly nwsaom, waves(w1 w2 w3) outdegree reciprocity `o' gmm(newrecip) k0(10) k3(10) seed(1)
	matrix t = __nwsaom_tr_target
	assert abs(t[1,3] + t[2,3] - `r') < 1e-3
}
global NWSAOM_TRACE
di "PASS the statistics of the default parameters equal RSiena's targets"

* 2. a bare option, name(default) and the explicit value give the same fit; the other names are untouched
quietly nwsaom, waves(w1 w2 w3) outdegree reciprocity gwesp(.69) outtrunc(1) avdeg(2) k0(20) k3(40) seed(3)
matrix b0 = e(b)
quietly nwsaom, waves(w1 w2 w3) outdegree reciprocity gwesp outtrunc avdeg k0(20) k3(40) seed(3)
matrix b1 = e(b)
assert mreldif(b0, b1) == 0
assert strpos(`"`e(cmdline)'"', "gwesp(.69) outtrunc(1) avdeg(2)") > 0
quietly nwsaom, waves(w1 w2 w3) outdegree reciprocity gwesp(default) outtrunc(default) avdeg(default) k0(20) k3(40) seed(3)
matrix b2 = e(b)
assert mreldif(b0, b2) == 0
quietly nwsaom, waves(w1 w2 w3) outdegree reciprocity gwesp(.5) outtrunc(2) k0(20) k3(40) seed(3)
assert mreldif(e(b), b0) > 0
quietly nwsaom, waves(w1 w2 w3) outdegree reciprocity gwesp endow(gwesp) creation(gwesp) k0(20) k3(40) seed(3)
di "PASS bare option, name(default) and the value give identical fits"

* 3. an unrelated word is not rewritten and errors stay as before
capture nwsaom, waves(w1 w2 w3) outdegree reciprocity gwesp(abc)
assert _rc != 0
capture nwsaom, waves(w1 w2 w3) outdegree reciprocity endow(gwesp)
assert _rc != 0
di "PASS errors unchanged"
