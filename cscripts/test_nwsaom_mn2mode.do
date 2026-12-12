* nwsaom multinet with a two-mode or a non-directed member: missing tie values and composition change (Method of Moments), against RSiena 1.6.14.
* Data: dev/saom_mnx_B*.csv (two-mode, 30 actors x 12 events), dev/saom_mnx_F*.csv (directed one-mode on the actors), dev/saom_mnx_S*.csv (non-directed one-mode on the actors),
* "." = missing; dev/saom_mnx_comp.csv (joining and leaving times), dev/saom_mnx_compint.csv (whole-wave composition change). RSiena: dev/saom_mn2m_miss.R
* (CASE = bf, bs, fs for the pair of networks; FEAT = miss, pres, comp; mean of 3 to 5 runs of siena07, n3 1000), the Stata counterpart dev/saom_mn2m_miss.do.
* RSiena observed statistics (siena07 targets, TARGETS=1): bf: 189 553.162 705 | 212, 30 ties in mutual dyads; bs: 189 553.162 705 | 143 ties (nwsaom counts both directions: 286);
* fs: 212, 30 | 143. Composition change with a two-mode network needs the native plugin of protocol 460; with an older plugin that part is skipped (a note says so).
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
* a locally built plugin (NWSAOM_PLUGFILE = the file with its extension) instead of the one of lib/plugins
local pf : env NWSAOM_PLUGFILE
if `"`pf'"' != "" mata: __nwsaom_saom_plugin = `"`pf'"'
set linesize 120
mata: st_local("pv", strofreal(SaomNativePluginVersion()))
local has460 = (`pv' >= 460)

* kind: b = two-mode, f = directed one-mode, s = non-directed one-mode; withmiss = 0 replaces the missing values by 0
capture program drop _mx_load
program define _mx_load
	args c1 c2 withmiss
	nwclear
	clear
	forvalues s = 1/2 {
		local c`s'u = upper("`c`s''")
		forvalues w = 1/3 {
			import delimited using "dev/saom_mnx_`c`s'u'`w'.csv", clear varnames(nonames) numericcols(_all)
			mkmat v*, matrix(__m`s'_`w')
			if `withmiss' == 0 mata: st_matrix("__m`s'_`w'", editmissing(st_matrix("__m`s'_`w'"), 0))
		}
	}
	clear
	forvalues s = 1/2 {
		forvalues w = 1/3 {
			if "`c`s''" == "b" nwset, mat(__m`s'_`w') bipartite name(n`s'_`w') nooutput
			else if "`c`s''" == "s" nwset, mat(__m`s'_`w') undirected name(n`s'_`w') nooutput
			else nwset, mat(__m`s'_`w') directed name(n`s'_`w') nooutput
		}
	}
end
capture program drop _mx_cmd
program define _mx_cmd, rclass
	args c1 c2
	local e1 = cond("`c1'" == "b", "outdegree indegpop outact", cond("`c1'" == "s", "outdegree", "outdegree reciprocity"))
	local e2 = cond("`c2'" == "b", "outdegree indegpop outact", cond("`c2'" == "s", "outdegree", "outdegree reciprocity"))
	local cmd nwsaom multinet, net1(n1_1 n1_2 n1_3) net2(n2_1 n2_2 n2_3) eff1(`e1') eff2(`e2')
	if "`c1'" == "s" local cmd `cmd' sym1
	if "`c2'" == "s" local cmd `cmd' sym2
	return local cmd `"`cmd'"'
end
capture program drop _mx_chk
program define _mx_chk
	* _mx_chk tol v1 v2 ... : the coefficients of e(b) against the values
	gettoken tol 0 : 0
	matrix __b = e(b)
	local k 0
	foreach v of local 0 {
		local ++k
		if abs(__b[1, `k'] - `v') > `tol' {
			di as error "coefficient `k' = " __b[1, `k'] ", RSiena " `v' " (tolerance `tol')"
			exit 9
		}
	}
end
capture program drop _mx_chkrate
program define _mx_chkrate
	* _mx_chkrate tol r1 r2 r3 r4 : e(rates) rows net1, net2 (periods 1 and 2)
	gettoken tol 0 : 0
	matrix __r = e(rates)
	local k 0
	foreach v of local 0 {
		local ++k
		local row = cond(`k' <= 2, 1, 2)
		local col = cond(`k' <= 2, `k', `k' - 2)
		if abs(__r[`row', `col'] - `v') > `tol' {
			di as error "rate `k' = " __r[`row', `col'] ", RSiena " `v' " (tolerance `tol')"
			exit 9
		}
	}
end

* ---- 1. missing tie values: the observed statistics equal siena07's targets, the estimates agree (Method of Moments)
* RSiena mean of 5 runs: bf: net2 (directed) rates 1.615 1.565 density -0.058 reciprocity 0.069 | net1 (two-mode) rates 1.054 1.402 density 0.823 inPopSqrt 0.193 outAct -0.156
*                        bs: non-directed density 0.125, rates 0.627 1.077 | two-mode as above        fs: directed -0.051 0.066, non-directed 0.127, rates 1.610 1.564 / 0.632 1.079
_mx_load b f 1
_mx_cmd b f
quietly `r(cmd)' fix(_all) k0(10) k3(50) seed(1)
mata: tt = colsum(st_matrix("e(target)"))
mata: assert(all(abs(tt :- (189, 553.162, 705, 212, 15)) :< 0.001))
assert e(missnet) != "" & e(twomode1) == 1
_mx_cmd b f
`r(cmd)' k3(1000) seed(1)
_mx_chk 0.45 0.823 0.193 -0.156 -0.058 0.069
_mx_chkrate 0.25 1.054 1.402 1.615 1.565
assert abs(_b[net1_indegpopularity] - 0.193) < 0.1 & abs(_b[net1_outactivity] + 0.156) < 0.07
di "PASS missing ties in a two-mode member (with a directed one-mode network): statistics and estimates agree with RSiena"

_mx_load b s 1
_mx_cmd b s
quietly `r(cmd)' fix(_all) k0(10) k3(50) seed(1)
mata: tt = colsum(st_matrix("e(target)"))
mata: assert(all(abs(tt :- (189, 553.162, 705, 286)) :< 0.001))
_mx_cmd b s
`r(cmd)' k3(1000) seed(1)
_mx_chk 0.45 0.823 0.193 -0.156 0.125
_mx_chkrate 0.25 1.054 1.402 0.627 1.077
di "PASS missing ties in a two-mode member and a non-directed member: statistics and estimates agree with RSiena"

_mx_load f s 1
_mx_cmd f s
quietly `r(cmd)' fix(_all) k0(10) k3(50) seed(1)
mata: tt = colsum(st_matrix("e(target)"))
mata: assert(all(abs(tt :- (212, 15, 286)) :< 0.001))
_mx_cmd f s
`r(cmd)' k3(1000) seed(1)
_mx_chk 0.25 -0.051 0.066 0.127
_mx_chkrate 0.25 1.610 1.564 0.632 1.079
di "PASS missing ties in a directed and a non-directed member: statistics and estimates agree with RSiena"

* the second member may be the one with the missing ties, and a missing mask padded to the two-mode node set (events isolated): the first network without missing ties
_mx_load b f 0
nwclear
clear
forvalues w = 1/3 {
	import delimited using "dev/saom_mnx_B`w'.csv", clear varnames(nonames) numericcols(_all)
	mkmat v*, matrix(__q1_`w')
	mata: st_matrix("__q1_`w'", editmissing(st_matrix("__q1_`w'"), 0))
	import delimited using "dev/saom_mnx_F`w'.csv", clear varnames(nonames) numericcols(_all)
	mkmat v*, matrix(__q2_`w')
}
clear
forvalues w = 1/3 {
	nwset, mat(__q1_`w') bipartite name(n1_`w') nooutput
	nwset, mat(__q2_`w') directed name(n2_`w') nooutput
}
quietly nwsaom multinet, net1(n1_1 n1_2 n1_3) net2(n2_1 n2_2 n2_3) eff1(outdegree) eff2(outdegree reciprocity) fix(_all) k0(10) k3(30) seed(1)
assert e(missnet) != ""
quietly nwsaom multinet, net1(n1_1 n1_2 n1_3) net2(n2_1 n2_2 n2_3) eff1(outdegree) eff2(outdegree reciprocity) k0(20) k3(100) seed(1)
di "PASS missing ties in the one-mode member only, two-mode member complete"

* ml and bayes after a fit with a two-mode or a non-directed member stop with a message (they are not available for those members, with or without missing ties)
_mx_load b f 1
_mx_cmd b f
quietly `r(cmd)' k0(10) k3(50) seed(1)
capture nwsaom_ml
assert _rc == 198
capture nwsaom bayes
assert _rc == 198
_mx_load f s 1
_mx_cmd f s
quietly `r(cmd)' k0(10) k3(50) seed(1)
capture nwsaom_ml
assert _rc == 198
capture nwsaom bayes
assert _rc == 198
di "PASS ml and bayes after such fits stop with r(198)"

* ---- 2. composition change, non-directed member (directed + non-directed): joinat() and leaveat() inside the periods; RSiena mean of 3 runs: directed rates 3.011 3.299 density -0.448 reciprocity 0.033, non-directed rates 1.024 1.877 density -0.169
_mx_load f s 0
import delimited using "dev/saom_mnx_comp.csv", clear varnames(nonames)
rename (v1 v2) (jn lv)
_mx_cmd f s
`r(cmd)' k3(1000) seed(1) joinat(jn) leaveat(lv)
_mx_chk 0.25 -0.448 0.033 -0.169
_mx_chkrate 0.3 3.011 3.299 1.024 1.877
di "PASS joinat() and leaveat() with a directed and a non-directed network agree with RSiena"

* ---- 3. composition change with a two-mode member
if `has460' {
	* whole-wave composition change, present(): RSiena mean of 3 runs: two-mode rates 1.664 1.991 density -0.001 inPopSqrt 0.143 outAct -0.059 | directed rates 2.615 2.585 density -0.374 reciprocity 0.107
	_mx_load b f 0
	import delimited using "dev/saom_mnx_compint.csv", clear varnames(nonames)
	forvalues w = 1/3 {
		gen byte p`w' = (ceil(v1) <= `w') & (`w' <= trunc(v2))
	}
	_mx_cmd b f
	`r(cmd)' k3(1000) seed(1) present(p1 p2 p3)
	_mx_chk 0.45 -0.001 0.143 -0.059 -0.374 0.107
	_mx_chkrate 0.25 1.664 1.991 2.615 2.585
	di "PASS present() with a two-mode network agrees with RSiena"
	_mx_load b s 0
	import delimited using "dev/saom_mnx_compint.csv", clear varnames(nonames)
	forvalues w = 1/3 {
		gen byte p`w' = (ceil(v1) <= `w') & (`w' <= trunc(v2))
	}
	_mx_cmd b s
	`r(cmd)' k3(1000) seed(1) present(p1 p2 p3)
	* RSiena: non-directed rates 0.905 1.468 density -0.093; two-mode rates 1.648 1.987 density -0.008 inPopSqrt 0.142 outAct -0.057
	_mx_chk 0.45 -0.008 0.142 -0.057 -0.093
	_mx_chkrate 0.25 1.648 1.987 0.905 1.468
	di "PASS present() with a two-mode and a non-directed network agrees with RSiena"
	* joiners inside a period (joinat() only): density-only models, RSiena mean of 3 runs: directed rates 2.488 2.115 density -0.430 reciprocity 0.118 | two-mode rates 1.402 1.588 density 0.029
	_mx_load b f 0
	import delimited using "dev/saom_mnx_comp.csv", clear varnames(nonames)
	rename (v1 v2) (jn lv)
	quietly replace lv = 3
	nwsaom multinet, net1(n1_1 n1_2 n1_3) net2(n2_1 n2_2 n2_3) eff1(outdegree) eff2(outdegree reciprocity) k3(1000) seed(1) joinat(jn)
	_mx_chk 0.3 0.029 -0.430 0.118
	_mx_chkrate 0.25 1.402 1.588 2.488 2.115
	di "PASS joinat() with a two-mode network agrees with RSiena"
}
else di "NOTE: the native plugin has protocol `pv' (< 460): composition change with a two-mode network is not tested here (the CI rebuild of the plugins brings protocol 460)"

* refusals that remain: leaving inside a period together with a two-mode network (leaveat() not a whole wave number), a composition change of the events, structural codes
_mx_load b f 0
import delimited using "dev/saom_mnx_comp.csv", clear varnames(nonames)
rename (v1 v2) (jn lv)
_mx_cmd b f
capture noisily `r(cmd)' k3(10) k0(5) seed(1) joinat(jn) leaveat(lv)
assert _rc == 198
* events: a present() variable on the node data of the two-mode network that codes an event as absent
_mx_load b f 0
forvalues w = 1/3 {
	gen byte pp`w' = 1
}
quietly gen byte __ev = (_nwmode == "1")
quietly replace pp2 = 0 if __ev & sum(__ev) == 1
_mx_cmd b f
capture noisily `r(cmd)' k3(10) k0(5) seed(1) present(pp1 pp2 pp3)
assert _rc == 198
* structural zeros and ones in a two-mode or non-directed member, or with missing ties: refused
_mx_load b f 1
nwclear
clear
forvalues w = 1/3 {
	import delimited using "dev/saom_mnx_B`w'.csv", clear varnames(nonames) numericcols(_all)
	mkmat v*, matrix(__q1_`w')
	mata: st_matrix("__q1_`w'", editmissing(st_matrix("__q1_`w'"), 0))
	if `w' == 1 mata: X = st_matrix("__q1_1"); X[1, 1] = 10; st_matrix("__q1_1", X)
	import delimited using "dev/saom_mnx_F`w'.csv", clear varnames(nonames) numericcols(_all)
	mkmat v*, matrix(__q2_`w')
	mata: st_matrix("__q2_`w'", editmissing(st_matrix("__q2_`w'"), 0))
}
clear
forvalues w = 1/3 {
	nwset, mat(__q1_`w') bipartite name(n1_`w') nooutput
	nwset, mat(__q2_`w') directed name(n2_`w') nooutput
}
capture noisily nwsaom multinet, net1(n1_1 n1_2 n1_3) net2(n2_1 n2_2 n2_3) eff1(outdegree) eff2(outdegree reciprocity) k0(5) k3(10) seed(1)
assert _rc == 198
di "PASS what remains refused: leaving inside a period with a two-mode network, composition change of the events, structural codes in a two-mode member"
exit
