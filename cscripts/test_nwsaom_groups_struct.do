* groups() together with structural zeros and ones (RSiena's codes 10 and 11 in the wave networks).
* Data: the s50 waves cut into two groups of 25 actors (actors 1-25 and 26-50, no ties between the groups), with different structural sets in every wave and group
* (random codes, dyads structural in one wave only, a dyad that changes from 10 to 11, a frozen ego, a whole row structural in all waves): dev/saom_groups_struct_w1..3.csv
* (made by dev/saom_rsiena_groups_struct.R, task data; the group variable is dev/saom_groups_struct_grp.csv).
* Reference: the same script with RSiena 1.6.14 (sienaGroupCreate() + siena07(); 10 seeds, n3 = 2000, conditional and unconditional): dev/saom_rsiena_groups_struct_cond0.csv / _cond1.csv.
* 1. targets: the targets and observed distances of the periods (RSiena: outdegree 240, reciprocity 118 = 2 x 59 pairs, transitive triplets 162, 3-cycles 48 = 144 / 3,
*    indegree popularity (sqrt) 422.7892, outdegree activity 802; distances 38 26 30 27); the groups alone (single-group structural fits, validated against RSiena) give
*    these totals and, up to the constant statistic of the block of the other group, the targets of the group fit
* 2. estimates: 3 seeds each against the mean of the RSiena runs (conditional and unconditional)
* 3. simulation: the dyads that are structural at the start of a period do not change (also with a frozen ego), per group
* 4. postestimation per group, history, gwaves(), the refusal of ml
* PASS markers: "PASS: <what>".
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
nwclear
clear

forvalues w = 1/3 {
	import delimited "dev/saom_groups_struct_w`w'.csv", clear varnames(nonames)
	mkmat v1-v50, matrix(M`w')
}
import delimited "dev/saom_groups_struct_grp.csv", clear varnames(nonames)
rename v1 group
save "__groups_struct.dta", replace
forvalues w = 1/3 {
	nwset, mat(M`w') directed name(c`w') nooutput
}
local spec "outdegree reciprocity transtrip cycle3 indegpopularity outactivity"

* ---- 1. targets and distances
global NWSAOM_TRACE 5
quietly nwsaom, waves(c1 c2 c3) groups(group) `spec' k0(2) k3(10) seed(1) noallowonly
global NWSAOM_TRACE
matrix GT = __nwsaom_tr_target
matrix GR = __nwsaom_tr_rate
assert GR[1,1] == 38 & GR[1,2] == 26 & GR[1,3] == 30 & GR[1,4] == 27
* each group alone (the single-group structural fit is validated against RSiena): the targets of the group fit are those of the group alone plus the (constant) statistic of the
* block of the other group, so the difference is the same in both periods of a group, and the totals of the groups alone are RSiena's
matrix TOT = J(1, 6, 0)
forvalues g = 1/2 {
	nwclear
	local a = 25 * (`g' - 1) + 1
	local b = 25 * `g'
	forvalues w = 1/3 {
		matrix S`w' = M`w'[`a'..`b', `a'..`b']
		nwset, mat(S`w') directed name(s`w') nooutput
	}
	global NWSAOM_TRACE 5
	quietly nwsaom, waves(s1 s2 s3) `spec' k0(2) k3(10) seed(1) noallowonly
	global NWSAOM_TRACE
	matrix SG`g' = __nwsaom_tr_target
	matrix SR`g' = __nwsaom_tr_rate
	assert SR`g'[1,1] == GR[1, 2 * `g' - 1] & SR`g'[1,2] == GR[1, 2 * `g']
	forvalues j = 1/6 {
		matrix TOT[1,`j'] = TOT[1,`j'] + SG`g'[1,`j'] + SG`g'[2,`j']
		assert reldif(GT[2 * `g' - 1, `j'] - SG`g'[1,`j'], GT[2 * `g', `j'] - SG`g'[2,`j']) < 1e-9
	}
}
* the order of the statistics: outdegree, reciprocity (pairs), indegpopularity, outactivity, transtrip, cycle3 (3 x RSiena's)
assert reldif(TOT[1,1], 240) < 1e-9 & reldif(TOT[1,2], 59) < 1e-9 & reldif(TOT[1,3], 422.7892) < 1e-6 & reldif(TOT[1,4], 802) < 1e-9 & reldif(TOT[1,5], 162) < 1e-9 & reldif(TOT[1,6], 144) < 1e-9
display "PASS: groups with structural codes: targets and observed distances equal RSiena's"
nwclear
forvalues w = 1/3 {
	nwset, mat(M`w') directed name(c`w') nooutput
}

* the same with the memory effects (history): the memory of a group comes from its own waves (codes: a structural one is a tie, a structural zero no tie); the statistics of a group fit
* are those of the groups alone plus the constant statistic of the block of the other group
local hspec "outdegree reciprocity history historystatic"
quietly use "__groups_struct.dta", clear
global NWSAOM_TRACE 5
quietly nwsaom, waves(c1 c2 c3) groups(group) `hspec' k0(2) k3(10) seed(1) noallowonly
global NWSAOM_TRACE
matrix HT = __nwsaom_tr_target
forvalues g = 1/2 {
	nwclear
	local a = 25 * (`g' - 1) + 1
	local b = 25 * `g'
	forvalues w = 1/3 {
		matrix S`w' = M`w'[`a'..`b', `a'..`b']
		nwset, mat(S`w') directed name(s`w') nooutput
	}
	global NWSAOM_TRACE 5
	quietly nwsaom, waves(s1 s2 s3) `hspec' k0(2) k3(10) seed(1) noallowonly
	global NWSAOM_TRACE
	forvalues j = 1/`=colsof(HT)' {
		assert reldif(HT[2 * `g' - 1, `j'] - __nwsaom_tr_target[1,`j'], HT[2 * `g', `j'] - __nwsaom_tr_target[2,`j']) < 1e-9
	}
}
display "PASS: groups with structural codes: history statistics are those of the groups alone"
nwclear
forvalues w = 1/3 {
	nwset, mat(M`w') directed name(c`w') nooutput
}

* ---- 2. estimates against RSiena
frame create ref
foreach c in 0 1 {
	frame ref {
		import delimited "dev/saom_rsiena_groups_struct_cond`c'.csv", clear varnames(nonames) rowrange(2)
		* the columns: unconditional 4 rates, 6 effects, tconv.max; conditional 6 effects, tconv.max
	}
	local off = cond(`c' == 0, 4, 0)
	forvalues s = 1/3 {
		quietly use "__groups_struct.dta", clear
		quietly nwsaom, waves(c1 c2 c3) groups(group) `spec' k0(30) k3(1000) seed(`s') noallowonly `=cond(`c' == 0, "unconditional", "")'
		matrix __gb = e(b), e(rates)
		if `s' == 1 matrix __gm = __gb
		else matrix __gm = __gm + __gb
	}
	matrix __gm = __gm / 3
	local k 0
	foreach t in outdegree reciprocity transtrip cycle3 indegpopularity outactivity {
		local ++k
		local x = __gm[1, colnumb(__gm, "`t'")]
		* RSiena's columns: density recip transTrip cycle3 inPopSqrt outAct (the same order as the list above except the popularity and activity at the end)
		local rc = `off' + `k'
		if "`t'" == "indegpopularity" local rc = `off' + 5
		if "`t'" == "outactivity" local rc = `off' + 6
		if "`t'" == "transtrip" local rc = `off' + 3
		if "`t'" == "cycle3" local rc = `off' + 4
		quietly frame ref: summarize v`rc', meanonly
		local y = r(mean)
		local tol = 0.15 + 0.06 * abs(`y')
		if abs(`x' - `y') > `tol' {
			di as error "cond `c': `t' = `x' but RSiena = `y' (tolerance `tol')"
			exit 9
		}
	}
	if `c' == 0 {
		forvalues q = 1/4 {
			local x = __gm[1, 6 + `q']
			quietly frame ref: summarize v`q', meanonly
			local y = r(mean)
			if abs(`x' - `y') > 0.1 + 0.12 * `y' {
				di as error "rate `q' = `x' but RSiena = `y'"
				exit 9
			}
		}
	}
	display "PASS: groups with structural codes: estimates (`=cond(`c' == 0, "unconditional", "conditional")') agree with RSiena"
}
frame drop ref

* ---- 3. simulation: dyads structural at the start of a period stay as they are (group 2 holds the frozen ego 40 = local actor 15 and a dyad that changes from 10 to 11)
quietly use "__groups_struct.dta", clear
quietly nwsaom, waves(c1 c2 c3) groups(group) outdegree reciprocity transtrip k0(10) k3(100) seed(1) noallowonly
nwsaom simulate, waves(c1 c2 c3) groups(group) outdegree reciprocity transtrip theta(-1.2 1.5 0.4) rates(4 3 4 3) nsim(6) seed(5) generate(sg)
local bad 0
local nchk 0
foreach g in 1 2 {
	local a = 25 * (`g' - 1) + 1
	local b = 25 * `g'
	forvalues r = 1/6 {
		forvalues p = 1/2 {
			nwtomata sg_g`g'_`r'_p`p', mat(__sm)
			matrix __st = M`p'[`a'..`b', `a'..`b']
			mata: __sx = st_matrix("__st"); __ss = ((__sx :== 10) :| (__sx :== 11)); __ss = __ss - diag(diag(__ss)); st_numscalar("__nc", sum(__ss)); st_numscalar("__nb", sum(__ss :* (__sm :!= (__sx :== 11))))
			local nchk = `nchk' + scalar(__nc)
			local bad = `bad' + scalar(__nb)
		}
	}
}
display "checked `nchk' simulated structural dyads, violations: `bad'"
assert `nchk' > 1000 & `bad' == 0
display "PASS: groups with structural codes: the simulated networks keep the dyads that are structural at the start of the period"
nwset

* ---- 4. postestimation per group and further combinations
quietly nwsaom, waves(c1 c2 c3) groups(group) outdegree reciprocity transtrip k0(10) k3(100) seed(1) noallowonly
quietly estat gof, nsim(10) seed(3)
quietly estat gof, nsim(10) seed(3) group(2)
quietly estat simulate, nsim(3) seed(2) group(2)
matrix S2 = r(sim_g2)
assert rowsof(S2) == 6
quietly estat simulate, nsim(2) seed(2) group(1)
matrix S1 = r(sim_g1)
assert rowsof(S1) == 4
quietly estat importance, group(1)
quietly nwsaom simulate, waves(c1 c2 c3) groups(group) outdegree reciprocity theta(-2 1.5) rates(3 2 5 2) nsim(2) seed(1)
display "PASS: groups with structural codes: estat gof, estat simulate, estat importance, nwsaom simulate"
quietly nwsaom, waves(c1 c2 c3) groups(group) history outdegree reciprocity transtrip k0(10) k3(100) seed(1) noallowonly
display "PASS: groups with structural codes: history"
* gwaves(): the second group uses the waves 2 and 3 only (its sets are those of the waves 2 and 3): the observed distances of the three periods are those of the groups alone
global NWSAOM_TRACE 5
quietly nwsaom, waves(c1 c2 c3) groups(group) gwaves(2: 2 3) `spec' k0(2) k3(10) seed(1) noallowonly
global NWSAOM_TRACE
matrix GR3 = __nwsaom_tr_rate
assert colsof(GR3) == 3 & GR3[1,1] == 38 & GR3[1,2] == 26
nwclear
forvalues w = 2/3 {
	matrix S`w' = M`w'[26..50, 26..50]
	nwset, mat(S`w') directed name(s`w') nooutput
}
quietly nwsaom, waves(s2 s3) `spec' k0(2) k3(10) seed(1) noallowonly
assert GR3[1,3] == 27
display "PASS: groups with structural codes: gwaves()"
nwclear
forvalues w = 1/3 {
	nwset, mat(M`w') directed name(c`w') nooutput
}
* still refused: ml, structural(matname)
capture noisily nwsaom, waves(c1 c2 c3) groups(group) ml outdegree reciprocity transtrip
assert _rc == 198
display "PASS: groups with structural codes and ml are refused"
erase "__groups_struct.dta"
