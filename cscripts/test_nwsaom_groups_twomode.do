* groups() with a two-mode (bipartite) network: RSiena's sienaGroupCreate() of two bipartite data objects.
* Data: dev/saom_rsiena_groups_tm.R (RSiena 1.6.14) generated two groups of three waves, 25 actors x 10 events and 20 actors x 8 events, written to
* dev/saom_gtm_g<g>_w<w>.csv (the matrices), _ega.csv (actor covariate) and _altb.csv (event covariate). The waves given to nwsaom are the block-diagonal
* stacked networks (all actors of both groups as the rows, all events as the columns); the group variable has a value for every node, actors and events.
* References: dev/saom_rsiena_groups_tm_<set>_cond<0/1>.csv (10 siena07 runs, n3 = 2000) and the targets dev/saom_rsiena_groups_tm_<set>_targets.csv.
* Each feature set: the observed statistics must equal siena07's targets (summed over the periods of both groups), and the mean estimate of 3 nwsaom seeds must
* agree with the mean of the 10 RSiena runs (tolerance 0.12 for effects, 0.1 + 8% for rates). PASS marker: "PASS: <set>".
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

* the stacked bipartite networks gtm1 gtm2 gtm3, the group variable grp (actors and events), the covariates ega (actors) and altb (events)
nwclear
mata:
mata set matastrict off
void gtm_stack() {
	for (w=1; w<=3; w++) {
		A = st_matrix("__g1w" + strofreal(w))
		B = st_matrix("__g2w" + strofreal(w))
		st_matrix("__T" + strofreal(w), (A, J(rows(A), cols(B), 0)) \ (J(rows(B), cols(A), 0), B))
	}
}
end
forvalues g = 1/2 {
	forvalues w = 1/3 {
		import delimited "dev/saom_gtm_g`g'_w`w'.csv", clear varnames(nonames)
		mkmat v*, matrix(__g`g'w`w')
	}
	import delimited "dev/saom_gtm_g`g'_ega.csv", clear varnames(nonames)
	mkmat v1, matrix(__ega`g')
	import delimited "dev/saom_gtm_g`g'_altb.csv", clear varnames(nonames)
	mkmat v1, matrix(__altb`g')
}
mata: gtm_stack()
clear
forvalues w = 1/3 {
	nwset, mat(__T`w') bipartite name(gtm`w') nooutput
}
gen double grp = .
gen double ega = .
gen double altb = .
mata: md = st_sdata(., "_nwmode"); ia = selectindex(md :== "2"); ie = selectindex(md :== "1")
mata: st_store(ia, "grp", (J(25, 1, 1) \ J(20, 1, 2))); st_store(ie, "grp", (J(10, 1, 1) \ J(8, 1, 2)))
mata: st_store(ia, "ega", st_matrix("__ega1") \ st_matrix("__ega2")); st_store(ie, "altb", st_matrix("__altb1") \ st_matrix("__altb2"))

* observed statistics of the last grouped fit, term by term: for each period of group h the statistic of the end wave of the glued chain minus the
* statistic of the same graph without the ties of the block of group h (the blocks of the other groups are carried unchanged and cancel in the
* estimator), summed over the periods
mata:
mata set matastrict off
void gtm_targets() {
	external class SaomModel scalar __nwsaom_last_M
	external pointer(class SaomGraph scalar) rowvector __nwsaom_last_Gwaves
	class SaomGraph scalar H
	real scalar pd, P, i
	real rowvector tg, pg
	real colvector code
	real matrix t
	(void) SaomGroupsRestore()
	P = cols(__nwsaom_last_Gwaves) - 1
	pg = SaomGroupsPeriodGroup()
	code = SaomGroupsId()
	tg = J(1, __nwsaom_last_M.nterms, 0)
	for (pd=1; pd<=P; pd++) {
		SaomGroupsSync(__nwsaom_last_M, pd)
		H = SaomGraph()
		H.init((*__nwsaom_last_Gwaves[pd+1]).n, (*__nwsaom_last_Gwaves[pd+1]).directed)
		t = (*__nwsaom_last_Gwaves[pd+1]).all_ties()
		t = select(t, code[t[., 1]] :!= pg[pd])
		for (i=1; i<=rows(t); i++) H.toggle(t[i, 1], t[i, 2])
		tg = tg + __nwsaom_last_M.full_statistic(*__nwsaom_last_Gwaves[pd+1]) - __nwsaom_last_M.full_statistic(H)
	}
	st_matrix("__gtm_tg", tg)
}
end

* fits nwsaom for 3 seeds and keeps the mean estimates (effects, then rates) in matrix __gm
capture program drop __gfit
program define __gfit
	syntax , OPTS(string) [UNCOND]
	forvalues s = 1/3 {
		nwsaom, waves(gtm1 gtm2 gtm3) groups(grp) `opts' k0(30) k3(1000) seed(`s') cores(1) `uncond'
		matrix __gb = e(b), e(rates)
		if `s' == 1 matrix __gm = __gb
		else matrix __gm = __gm + __gb
		if `s' == 1 {
			mata: gtm_targets()
			matrix __gtg = __gtm_tg
			matrix colnames __gtg = `: colnames e(b)'
		}
	}
	matrix __gm = __gm / 3
end
capture program drop __gchk
program define __gchk
	args nwsname rname tol rel
	local j = colnumb(__gm, "`nwsname'")
	if `j' >= . {
		di as error "no coefficient `nwsname'"
		exit 111
	}
	local x = __gm[1, `j']
	quietly frame ref: summarize theta if name == "`rname'", meanonly
	if r(N) == 0 {
		di as error "RSiena has no effect `rname'"
		exit 111
	}
	local y = r(mean)
	local t = `tol' + `rel' * abs(`y')
	if abs(`x' - `y') > `t' {
		di as error "`nwsname' = `x' but RSiena `rname' = `y' (tolerance `t')"
		exit 9
	}
end
* an observed statistic (plus an offset) against siena07's target of the effect
capture program drop __gtgt
program define __gtgt
	args nwsname rname offset
	if "`offset'" == "" local offset 0
	local j = colnumb(__gtg, "`nwsname'")
	if `j' >= . {
		di as error "no term `nwsname'"
		exit 111
	}
	quietly frame tgt: summarize target if name == "`rname'", meanonly
	if r(N) == 0 {
		di as error "RSiena has no target `rname'"
		exit 111
	}
	if abs(__gtg[1, `j'] + `offset' - r(mean)) > 1e-4 {
		di as error "statistic `nwsname' = " __gtg[1, `j'] " but RSiena's target `rname' = " r(mean)
		exit 9
	}
end

frame create ref
frame create tgt

* ---- base: structural effects and both covariate effects, conditional and unconditional
frame tgt: import delimited "dev/saom_rsiena_groups_tm_base_targets.csv", clear
frame ref: import delimited "dev/saom_rsiena_groups_tm_base_cond1.csv", clear
__gfit, opts(outdegree cycle4 indegpopularity outactivity nodeocov(ega) nodeicov(altb))
assert e(ngroups) == 2 & e(twomode) == 1 & e(n_actors) == 45 & e(n_events) == 18
assert el(e(groupn),1,1) == 25 & el(e(groupn),1,2) == 20 & el(e(groupn_events),1,1) == 10 & el(e(groupn_events),1,2) == 8
assert "`e(engine)'" == "native"
__gtgt outdegree "outdegree (density)"
__gtgt cycle4 "4 cycles (1)"
__gtgt indegpopularity "indegree - popularity (sqrt)"
__gtgt outactivity "outdegree - activity"
__gtgt nodeocov_ega "cv1 ego"
__gtgt nodeicov_altb "cv2 alter"
__gchk outdegree "outdegree (density)" 0.12 0
__gchk cycle4 "4 cycles (1)" 0.12 0
__gchk indegpopularity "indegree - popularity (sqrt)" 0.12 0
__gchk outactivity "outdegree - activity" 0.12 0
__gchk nodeocov_ega "cv1 ego" 0.12 0
__gchk nodeicov_altb "cv2 alter" 0.12 0
__gchk period1 "rate 1" 0.1 0.08
__gchk period2 "rate 2" 0.1 0.08
__gchk period4 "rate 3" 0.1 0.08
__gchk period5 "rate 4" 0.1 0.08
display "PASS: base (cond) agrees with RSiena"

frame ref: import delimited "dev/saom_rsiena_groups_tm_base_cond0.csv", clear
__gfit, opts(outdegree cycle4 indegpopularity outactivity nodeocov(ega) nodeicov(altb)) uncond
__gchk outdegree "outdegree (density)" 0.12 0
__gchk cycle4 "4 cycles (1)" 0.12 0
__gchk indegpopularity "indegree - popularity (sqrt)" 0.12 0
__gchk outactivity "outdegree - activity" 0.12 0
__gchk nodeocov_ega "cv1 ego" 0.12 0
__gchk nodeicov_altb "cv2 alter" 0.12 0
__gchk period1 "constant dep rate (period 1)" 0.1 0.08
__gchk period2 "constant dep rate (period 2)" 0.1 0.08
__gchk period4 "constant dep rate (period 4)" 0.1 0.08
__gchk period5 "constant dep rate (period 5)" 0.1 0.08
display "PASS: base (uncond) agrees with RSiena"

* ---- ctr: the centred degree effects (RSiena keeps the average degree in the data object of each group; over the events for inPop, over the actors for outAct)
frame tgt: import delimited "dev/saom_rsiena_groups_tm_ctr_targets.csv", clear
frame ref: import delimited "dev/saom_rsiena_groups_tm_ctr_cond0.csv", clear
__gfit, opts(outdegree inpopc outactc nodeocov(ega) nodeicov(altb)) uncond
__gtgt outdegree "outdegree (density)"
__gtgt inpopc "indegree-popularity (centrd)"
__gtgt outactc "outdegree-activity (centrd)"
__gtgt nodeocov_ega "cv1 ego"
__gtgt nodeicov_altb "cv2 alter"
__gchk outdegree "outdegree (density)" 0.12 0
__gchk inpopc "indegree-popularity (centrd)" 0.12 0
__gchk outactc "outdegree-activity (centrd)" 0.12 0
__gchk nodeocov_ega "cv1 ego" 0.12 0
__gchk nodeicov_altb "cv2 alter" 0.12 0
__gchk period1 "constant dep rate (period 1)" 0.1 0.08
__gchk period2 "constant dep rate (period 2)" 0.1 0.08
__gchk period4 "constant dep rate (period 4)" 0.1 0.08
__gchk period5 "constant dep rate (period 5)" 0.1 0.08
display "PASS: ctr agrees with RSiena"

* ---- misc: isolates and the squared covariates
frame tgt: import delimited "dev/saom_rsiena_groups_tm_misc_targets.csv", clear
frame ref: import delimited "dev/saom_rsiena_groups_tm_misc_cond0.csv", clear
__gfit, opts(outdegree outiso antiiniso inplus3 egosqx(ega) altsqx(altb)) uncond
__gtgt outdegree "outdegree (density)"
* (an out-isolate count includes the group's actors without ties in the graph that has the block of the group emptied: 25 + 25 + 20 + 20 actors over the four periods)
__gtgt outiso "out-isolate" 90
__gtgt antiiniso "anti in-isolates"
__gtgt in3plus "indegree at least 3"
__gtgt egosqx_ega "cv1 ego"
__gtgt altsqx_altb "cv2 squared alter"
__gchk outdegree "outdegree (density)" 0.12 0
__gchk outiso "out-isolate" 0.12 0
__gchk antiiniso "anti in-isolates" 0.12 0
__gchk in3plus "indegree at least 3" 0.12 0
__gchk egosqx_ega "cv1 ego" 0.12 0
__gchk altsqx_altb "cv2 squared alter" 0.12 0
__gchk period1 "constant dep rate (period 1)" 0.1 0.08
__gchk period2 "constant dep rate (period 2)" 0.1 0.08
__gchk period4 "constant dep rate (period 4)" 0.1 0.08
__gchk period5 "constant dep rate (period 5)" 0.1 0.08
display "PASS: misc agrees with RSiena"

* ---- maximum likelihood and Bayes after the fit (siena07 with maxlike = TRUE, 5 seeds: dev/saom_rsiena_groups_tm_ml.R). The effects are compared (tolerance 0.2 for ML and
* 0.3 for the posterior means, which have their own Monte Carlo error); the rates of the first group agree as well.
frame ref: import delimited "dev/saom_rsiena_groups_tm_ml.csv", clear
quietly nwsaom, waves(gtm1 gtm2 gtm3) groups(grp) outdegree cycle4 indegpopularity outactivity nodeocov(ega) nodeicov(altb) unconditional k0(30) k3(300) seed(1) cores(1)
nwsaom_ml, seed(1) notable
matrix __rr = e(rates)
matrix __rr = __rr[1, 1..4]
matrix __gm = e(b), __rr
__gchk outdegree "outdegree (density)" 0.2 0
__gchk cycle4 "4 cycles (1)" 0.2 0
__gchk indegpopularity "indegree - popularity (sqrt)" 0.2 0
__gchk outactivity "outdegree - activity" 0.2 0
__gchk nodeocov_ega "cv1 ego" 0.2 0
__gchk nodeicov_altb "cv2 alter" 0.2 0
__gchk period1 "constant dep rate (period 1)" 0.5 0.1
__gchk period2 "constant dep rate (period 2)" 0.5 0.1
display "PASS: ML with groups and a two-mode network agrees with RSiena"
nwsaom_bayes, seed(1)
matrix __gm = e(b)
__gchk outdegree "outdegree (density)" 0.3 0
__gchk indegpopularity "indegree - popularity (sqrt)" 0.3 0
__gchk outactivity "outdegree - activity" 0.3 0
__gchk nodeocov_ega "cv1 ego" 0.3 0
__gchk nodeicov_altb "cv2 alter" 0.3 0
display "PASS: Bayes with groups and a two-mode network agrees with RSiena"

* ---- the groups are ordered by the value of the group variable (here the group of the 20 actors comes first)
gen double grp2 = cond(grp == 1, 7, 3)
quietly nwsaom, waves(gtm1 gtm2 gtm3) groups(grp2) outdegree cycle4 nodeocov(ega) nodeicov(altb) k0(30) k3(100) seed(5) cores(1) uncond
assert el(e(groupn),1,1) == 20 & el(e(groupn),1,2) == 25 & el(e(groupn_events),1,1) == 8
display "PASS: group codes"

* ---- what is not offered stops with a clear message, and estat after such a fit
gen double rc1 = 1
capture noisily nwsaom, waves(gtm1 gtm2 gtm3) groups(grp) outdegree ratecov(rc1) k3(50) cores(1)
assert _rc == 198
capture noisily nwsaom, waves(gtm1 gtm2 gtm3) groups(grp) outdegree avdeg(2) k3(50) cores(1)
assert _rc == 198
capture noisily nwsaom, waves(gtm1 gtm2 gtm3) groups(grp) outdegree netx(altindist2:ega) k3(50) cores(1)
assert _rc == 198
quietly nwsaom, waves(gtm1 gtm2 gtm3) groups(grp) outdegree k0(10) k3(50) seed(1) cores(1)
capture noisily nwsaom_estat gof
assert _rc == 198
display "PASS: refused combinations"

* ---- the groups must not be tied to each other: a tie between the blocks is an error
mata: Tx = st_matrix("__T2"); Tx[1, 12] = 1; st_matrix("__Tx", Tx)
nwset, mat(__Tx) bipartite name(gtmx) nooutput
capture noisily nwsaom, waves(gtm1 gtmx gtm3) groups(grp) outdegree k3(50) cores(1)
assert _rc != 0
display "PASS: ties between groups refused"
