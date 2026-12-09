* nwsaom multinet with a two-mode network (actors x events, two node sets) AND a co-evolving behavior of the actors: the observed statistics equal siena07's targets
* (RSiena 1.6.14, dev/saom_rsiena_mn2m_beh.R: sienaNodeSet A and E, a one-mode network on A, a bipartite network A x E, a behavior on A); the estimates agree within
* Monte Carlo error (dev/saom_rsiena_mn2m_beh.do, outputs dev/saom_rsiena_mn2m_beh*_R.out).
cscript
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
	import delimited using "dev/saom_mn2m_B`w'.csv", clear varnames(nonames)
	mkmat v*, matrix(__B`w')
	import delimited using "dev/saom_mn2m_F`w'.csv", clear varnames(nonames)
	mkmat v*, matrix(__F`w')
}
import delimited using "dev/saom_mn2m_bh.csv", clear varnames(nonames)
mkmat v1 v2 v3, matrix(__bh)
clear
forvalues w = 1/3 {
	nwset, mat(__B`w') bipartite name(nb`w') nooutput
	nwset, mat(__F`w') directed name(nf`w') nooutput
	gen double bh`w' = 0
}
* the behavior variables hold one value per node of the dataset; the events carry a placeholder
mata: md = st_sdata(., "_nwmode"); ia = selectindex(md :== "2"); for (w=1; w<=3; w++) st_store(ia, "bh" + strofreal(w), st_matrix("__bh")[., w])

* observed statistics = siena07's targets (the reciprocity statistic of nwsaom counts mutual dyads, siena07's counts ties: 32 = 2 x 16)
quietly nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) behavior(bh1 bh2 bh3) eff1(outdegree indegpop outact behegox) eff2(outdegree reciprocity behegox) beheff1(outdeg popalt totpopalt outisolate) beheff2(linear quadratic avalt) k0(10) k3(60) fix(_all) seed(1)
mata: tt = colsum(st_matrix("e(target)"))
mata: want = (203, 611.2921, 817, .5556, 241, 16, -4.2222, -9, -14.2056, -42, 3.4444, 242.3333, 58.1852, -7.6975)
mata: assert(cols(tt) == cols(want))
mata: assert(all(abs(tt :- want) :< 0.001))
assert e(twomode1) == 1 & e(has_behavior) == 1 & e(n_actors) == 30 & e(n_events) == 12
di as text "PASS observed statistics equal siena07 (two-mode + one-mode + behavior of the actors)"

* a short fit; siena07 (3 seeds, MODEL=a / n): Bd density 0.18, Fd density -0.05, rates 0.99 1.46 | 1.72 1.66 | 1.16 0.62, behavior outdegree effect -0.32
capture nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) behavior(bh1 bh2 bh3) eff1(outdegree) eff2(outdegree reciprocity) beheff1(outdeg) beheff2(linear quadratic) k0(20) k3(250) seed(3)
assert _rc == 0
assert abs(_b[net1_outdegree] - 0.18) < 0.5 & abs(_b[net2_outdegree] + 0.05) < 0.5 & abs(_b[beh_outdeg] + 0.3) < 0.7
matrix rt = e(rates)
assert abs(rt[1,1] - 0.99) < 0.5 & abs(rt[2,1] - 1.72) < 0.7 & abs(rt[3,1] - 1.1) < 0.7
di as text "PASS a short fit agrees with siena07 within Monte Carlo error"

* what is not offered with a two-mode network: refused with a message
capture noisily nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) behavior(bh1 bh2 bh3) beheff1(avalt) k3(10)
assert _rc == 198
capture noisily nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) behavior(bh1 bh2 bh3) eff1(outdegree behsim) k3(10)
assert _rc == 198
capture noisily nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) behavior(bh1 bh2 bh3) beheff12(ffdeg) k3(10)
assert _rc == 198
capture noisily nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) behavior(bh1 bh2 bh3) cross1(samewwclosure:behavior) k3(10)
assert _rc == 198
di as text "PASS refusals"

* sameWXClosure of the two-mode network with the behavior of the actors as the covariate (RSiena 1.6.14, dev/saom_rsiena_mn2m_beh.R with includeEffects(sameWXClosure, name = "Bd", interaction1 = "Fd", interaction2 = "bA")):
* target 62 (23 + 39 per period); five seeds of siena07: Bd density 0.291 (se 0.290), sameWXClosure -0.327 (se 0.659), Fd density -0.054, reciprocity -0.060, behavior linear 0.273, quadratic 0.327
quietly nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) behavior(bh1 bh2 bh3) eff1(outdegree) cross1(samewxclosure:behavior) eff2(outdegree reciprocity) beheff2(linear quadratic) theta0(0 0 0 0 0 0) fix(_all) k0(10) k3(10) seed(3)
matrix tg = e(target)
assert abs(tg[1, 2] + tg[2, 2] - 62) < 1e-6
nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) behavior(bh1 bh2 bh3) eff1(outdegree) cross1(samewxclosure:behavior) eff2(outdegree reciprocity) beheff2(linear quadratic) seed(3)
matrix bb = e(b)
assert abs(bb[1, 1] - 0.291) < 0.4 & abs(bb[1, 2] + 0.327) < 0.9 & abs(bb[1, 3] + 0.054) < 0.4 & abs(bb[1, 4] + 0.060) < 0.6 & abs(bb[1, 5] - 0.273) < 0.5 & abs(bb[1, 6] - 0.327) < 0.5
assert e(tconv_max) < 0.25
di as text "PASS sameWXClosure with the behavior as covariate of a two-mode member: target and estimates equal siena07"

