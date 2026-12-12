* nwsaom multinet: a one-mode network F (30 actors), a two-mode network B (30 actors x 12 events) and a co-evolving behavior of the EVENTS (RSiena:
* sienaDependent(type = "behavior", nodeSet = events)), Method of Moments. RSiena 1.6.14 reference: dev/saom_rsiena_mn2m_evbeh.R (outputs dev/saom_rsiena_mn2m_evbeh_R.out, _b_R.out).
* 1. the observed statistics equal the siena07 targets (outdegree 203, altX of the behavior 33.1667, altSqX 300.3056, F outdegree 241, reciprocity 16 pairs = RSiena's 32, quadratic 31.3333)
* 2. the estimates of three seeds agree with RSiena's (mean of three siena07 seeds), also with altSqX
* 3. refusals: ml, bayes, estat gof, effects that RSiena has no counterpart for, missing event values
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
nwclear
clear
forvalues w = 1/3 {
	import delimited using "dev/saom_mn2m_B`w'.csv", clear varnames(nonames)
	mkmat v*, matrix(__B`w')
	import delimited using "dev/saom_mn2m_F`w'.csv", clear varnames(nonames)
	mkmat v*, matrix(__F`w')
}
import delimited using "dev/saom_mn2m_eb.csv", clear varnames(nonames)
mkmat v1 v2 v3, matrix(__eb)
clear
forvalues w = 1/3 {
	nwset, mat(__B`w') bipartite name(nb`w') nooutput
	nwset, mat(__F`w') directed name(nf`w') nooutput
	gen double eb`w' = .
}
* the behavior of the events: values in the rows of the events (mode 1), missing for every actor (mode 2)
mata: md = st_sdata(., "_nwmode"); ie = selectindex(md :== "1"); for (w=1; w<=3; w++) st_store(ie, "eb" + strofreal(w), st_matrix("__eb")[., w])

* 1 observed statistics (the targets of both periods, summed)
quietly nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) behavior(eb1 eb2 eb3) eff1(outdegree behaltx netbeh:altsqx) eff2(outdegree reciprocity) beheff1(linear quadratic) k0(10) k3(60) fix(_all) seed(1)
assert e(behevents) == 1 & e(has_behavior) == 1 & e(twomode1) == 1
matrix TG = e(target)
mata: st_matrix("TGS", colsum(st_matrix("TG")))
matrix list TGS
* columns: net1 outdegree, altX, altSqX; net2 outdegree, reciprocity; linear (uncentred), quadratic
assert abs(TGS[1,1] - 203) < 1e-6 & abs(TGS[1,2] - 33.1667) < 1e-3 & abs(TGS[1,3] - 300.3056) < 1e-3
assert abs(TGS[1,4] - 241) < 1e-6 & abs(TGS[1,5] - 16) < 1e-6 & abs(TGS[1,7] - 31.3333) < 1e-3
di "PASS the observed statistics equal RSiena's targets"

* 2 estimates (RSiena 1.6.14, mean of three seeds: density 0.170 altX 0.157 | F density -0.047 reciprocity -0.057 | linear -0.328 quadratic 0.272 | rates B 0.993 1.461, F 1.723 1.643, behavior 1.705 0.376)
matrix S = J(3, 13, 0)
forvalues s = 1/3 {
	quietly nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) behavior(eb1 eb2 eb3) eff1(outdegree behaltx) eff2(outdegree reciprocity) beheff1(linear quadratic) k0(50) k3(1000) seed(`s')
	assert "`e(engine)'" != "mata"
	forvalues j = 1/6 {
		matrix S[`s', `j'] = el(e(b), 1, `j')
	}
	forvalues j = 1/2 {
		matrix S[`s', 6 + `j'] = el(e(rates), 1, `j')
		matrix S[`s', 8 + `j'] = el(e(rates), 2, `j')
		matrix S[`s', 10 + `j'] = el(e(rates), 3, `j')
	}
}
mata: st_matrix("MS", mean(st_matrix("S")))
matrix list MS
assert abs(MS[1,1] - 0.170) < 0.15 & abs(MS[1,2] - 0.157) < 0.10
assert abs(MS[1,3] - (-0.047)) < 0.15 & abs(MS[1,4] - (-0.057)) < 0.25
assert abs(MS[1,5] - (-0.328)) < 0.25 & abs(MS[1,6] - 0.272) < 0.2
assert abs(MS[1,7] - 0.993) < 0.3 & abs(MS[1,8] - 1.461) < 0.4 & abs(MS[1,9] - 1.723) < 0.4 & abs(MS[1,10] - 1.643) < 0.4
assert abs(MS[1,11] - 1.705) < 0.6 & abs(MS[1,12] - 0.376) < 0.25
di "PASS the estimates agree with RSiena"

* with altSqX (RSiena mean of two seeds: density 0.30 altX 0.213 altSqX -0.103)
quietly nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) behavior(eb1 eb2 eb3) eff1(outdegree behaltx netbeh:altsqx) eff2(outdegree reciprocity) beheff1(linear quadratic) k0(50) k3(1000) seed(1)
assert abs(el(e(b), 1, 1) - 0.30) < 0.25 & abs(el(e(b), 1, 2) - 0.213) < 0.12 & abs(el(e(b), 1, 3) - (-0.103)) < 0.12
di "PASS with altSqX"

* 3 refusals
local base net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) behavior(eb1 eb2 eb3) beheff1(linear quadratic) k0(5) k3(10)
capture noisily nwsaom multinet, `base' eff1(outdegree) eff2(outdegree) ml
assert _rc == 198
capture noisily nwsaom multinet, `base' eff1(outdegree behegox) eff2(outdegree)
assert _rc == 198
capture noisily nwsaom multinet, `base' eff1(outdegree) eff2(outdegree behsim)
assert _rc == 198
capture noisily nwsaom multinet, `base' eff1(outdegree) eff2(outdegree) beheff2(avalt)
assert _rc == 198
capture noisily nwsaom multinet, `base' eff1(outdegree) eff2(outdegree) cross2(crprod:behavior)
assert _rc == 198
capture noisily nwsaom multinet, `base' eff1(outdegree netbeh:egosqx) eff2(outdegree)
assert _rc == 198
* after a fit: nwsaom_ml, nwsaom bayes, estat gof and estat simulate refuse it
quietly nwsaom multinet, `base' eff1(outdegree behaltx) eff2(outdegree) fix(_all)
assert e(behevents) == 1
capture noisily nwsaom_ml
assert _rc == 198
capture noisily nwsaom bayes, nprewarm(2) nwarm(2) nmain(5) nrunmh(1) seed(1) notable
assert _rc == 198
capture noisily estat gof, stats(outdegree)
assert _rc == 198
capture noisily estat simulate, nsim(2)
assert _rc == 198
* a missing value of an event
replace eb2 = . in 1
capture noisily nwsaom multinet, `base' eff1(outdegree) eff2(outdegree)
assert _rc == 198
di "PASS refusals"

* 4 missing ties in the one-mode network (waves 2 and 3: 26 cells; dev/saom_rsiena_mn2m_evbeh.R with MISS=2: F outdegree target 237; RSiena mean of three seeds: B density 0.170 altX 0.158,
* F density -0.0003 reciprocity -0.035, linear -0.315 quadratic 0.257); missing ties of the two-mode network are not available in nwsaom multinet and stop with r(416)
foreach w in 2 3 {
	forvalues i = 1/30 {
		forvalues j = 1/30 {
			if `i' != `j' & mod(5 * `i' + 11 * `j', 37) == 0 matrix __F`w'[`i', `j'] = .
		}
	}
}
nwclear
clear
forvalues w = 1/3 {
	nwset, mat(__B`w') bipartite name(nb`w') nooutput
	nwset, mat(__F`w') directed name(nf`w') nooutput
	gen double eb`w' = .
}
mata: md = st_sdata(., "_nwmode"); ie = selectindex(md :== "1"); for (w=1; w<=3; w++) st_store(ie, "eb" + strofreal(w), st_matrix("__eb")[., w])
quietly nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) behavior(eb1 eb2 eb3) eff1(outdegree behaltx) eff2(outdegree reciprocity) beheff1(linear quadratic) k0(10) k3(60) fix(_all) seed(1)
matrix TG = e(target)
mata: st_matrix("TGS", colsum(st_matrix("TG")))
assert abs(TGS[1,3] - 237) < 1e-6 & abs(TGS[1,1] - 203) < 1e-6 & abs(TGS[1,2] - 33.1667) < 1e-3
matrix S = J(3, 6, 0)
forvalues s = 1/3 {
	quietly nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) behavior(eb1 eb2 eb3) eff1(outdegree behaltx) eff2(outdegree reciprocity) beheff1(linear quadratic) k0(50) k3(1000) seed(`s')
	forvalues j = 1/6 {
		matrix S[`s', `j'] = el(e(b), 1, `j')
	}
}
mata: st_matrix("MS", mean(st_matrix("S")))
matrix list MS
assert abs(MS[1,1] - 0.170) < 0.15 & abs(MS[1,2] - 0.158) < 0.10 & abs(MS[1,3] - 0) < 0.15 & abs(MS[1,4] - (-0.035)) < 0.25
assert abs(MS[1,5] - (-0.315)) < 0.25 & abs(MS[1,6] - 0.257) < 0.2
matrix __B2[1, 1] = .
nwclear
clear
forvalues w = 1/3 {
	nwset, mat(__B`w') bipartite name(nb`w') nooutput
	nwset, mat(__F`w') directed name(nf`w') nooutput
	gen double eb`w' = .
}
mata: md = st_sdata(., "_nwmode"); ie = selectindex(md :== "1"); for (w=1; w<=3; w++) st_store(ie, "eb" + strofreal(w), st_matrix("__eb")[., w])
capture noisily nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) behavior(eb1 eb2 eb3) eff1(outdegree) eff2(outdegree) beheff1(linear quadratic) k0(5) k3(10)
assert _rc == 416
di "PASS missing ties of the one-mode network"
exit
