* estat gof and estat simulate after nwsaom multinet with a TWO-MODE member (actors by events network + a one-mode network on the actors), with and without a behavior;
* estat importance stays refused. References: sienaGOF in RSiena 1.6.14 (dev/saom_gof_mn2m.R, dev/saom_gof_mn2m_beh.R; three seeds each) on the same data:
*   B two-mode outdegree  mhd 6.5-7.0  p .56-.59      B indegree  mhd 4.8-5.6  p .93-.96
*   F one-mode outdegree  mhd 6.4-7.4  p .63-.72      F indegree  mhd 2.3-2.5  p .99
*   behavior (with the behavior in the model) mhd 1.4-1.6  p .66-.72; mean simulated end ties B 86.1 / 110.0, F 103.2 / 137.7 (observed 87 / 109, 105 / 136).
* The bounds below are wide enough for the Monte Carlo error of 200 simulations. RSiena zeroes the diagonal of the OBSERVED bipartite matrix in sienaGOF (diag(x) <- 0 in
* sparseMatrixExtraction0), so the data of this test (dev/saom_gof_mn2m_B*.csv) have no ties (i, i); nwsaom does not copy that quirk.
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
	quietly import delimited using "dev/saom_gof_mn2m_B`w'.csv", clear varnames(nonames)
	mkmat v*, matrix(__B`w')
	quietly import delimited using "dev/saom_mn2m_F`w'.csv", clear varnames(nonames)
	mkmat v*, matrix(__F`w')
}
quietly import delimited using "dev/saom_mn2m_bh.csv", clear varnames(nonames)
mkmat v1 v2 v3, matrix(__bh)
clear
forvalues w = 1/3 {
	nwset, mat(__B`w') bipartite name(nb`w') nooutput
	nwset, mat(__F`w') directed name(nf`w') nooutput
}
forvalues w = 1/3 {
	quietly gen double bh`w' = 0
}
mata: md = st_sdata(., "_nwmode"); ia = selectindex(md :== "2"); for (w=1; w<=3; w++) st_store(ia, "bh" + strofreal(w), st_matrix("__bh")[., w])

* --- two-mode network as net1, no behavior
quietly nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) eff1(outdegree) eff2(outdegree reciprocity) k0(40) k3(500) seed(1)
assert e(twomode1) == 1 & e(twomode2) == 0
estat gof, nsim(200) seed(5)
assert r(p_net1_outdegree) > 0.2 & r(p_net1_outdegree) <= 1 & r(mhd_net1_outdegree) > 3 & r(mhd_net1_outdegree) < 13
assert r(p_net1_indegree) > 0.5 & r(mhd_net1_indegree) > 2 & r(mhd_net1_indegree) < 11
assert r(p_net2_outdegree) > 0.3 & r(mhd_net2_outdegree) > 3 & r(mhd_net2_outdegree) < 13
assert r(p_net2_indegree) > 0.7 & r(mhd_net2_indegree) > 1 & r(mhd_net2_indegree) < 6
assert r(p_net2_geodesic) > 0.01 & r(p_net2_geodesic) <= 1
assert missing(r(p_net1_geodesic))
di "PASS estat gof after multinet with a two-mode net1: both members fit as sienaGOF finds"
estat gof, nsim(50) seed(1) stats(outdegree)
assert !missing(r(p_net1_outdegree)) & !missing(r(p_net2_outdegree)) & missing(r(p_net2_indegree))
capture estat gof, nsim(10) stats(triad)
assert _rc == 198
di "PASS estat gof after multinet with a two-mode member: stats(outdegree) only, triad refused"
estat simulate, nsim(100) seed(2) generate(sm) replace
matrix S = r(sim)
matrix O = r(obs)
assert missing(S[1, 2]) & missing(O[1, 3]) & !missing(S[3, 2])
assert abs(S[1, 1] - 86.1) < 5 & abs(S[2, 1] - 110) < 6 & abs(S[3, 1] - 103.2) < 6 & abs(S[4, 1] - 137.7) < 7
assert O[1, 1] == 87 & O[2, 1] == 109 & O[3, 1] == 105 & O[4, 1] == 136
* the saved networks: the two-mode one has the shape of the observed two-mode network, the one-mode one that of the actors' network
nwtomata sm_1_1_p1, mat(__m1)
nwtomata nb1, mat(__m2)
nwtomata sm_2_1_p1, mat(__m3)
mata: assert(rows(__m1) == rows(__m2) & cols(__m1) == cols(__m2))
mata: assert(rows(__m3) == 30 & cols(__m3) == 30)
capture estat simulate, nsim(5) generate(sm)
assert _rc == 110
di "PASS estat simulate after multinet with a two-mode member: tie counts as RSiena's simulations, networks saved with their shape"
capture estat importance
assert _rc == 198
di "PASS estat importance after multinet with a two-mode member is refused"
quietly nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) eff1(outdegree) eff2(outdegree reciprocity) fix(net2_reciprocity) k0(40) k3(300) seed(1)
estat score
estat timetest
di "PASS estat score and estat timetest after multinet with a two-mode member (unchanged)"

* --- the two-mode network as net2
quietly nwsaom multinet, net1(nf1 nf2 nf3) net2(nb1 nb2 nb3) eff1(outdegree reciprocity) eff2(outdegree) k0(40) k3(500) seed(1)
assert e(twomode1) == 0 & e(twomode2) == 1
estat gof, nsim(200) seed(5)
assert r(p_net2_outdegree) > 0.2 & r(p_net2_indegree) > 0.5 & r(p_net1_outdegree) > 0.3 & r(p_net1_indegree) > 0.7 & r(p_net1_geodesic) > 0.01
assert missing(r(p_net2_geodesic))
estat simulate, nsim(100) seed(2)
matrix S = r(sim)
assert abs(S[3, 1] - 86.1) < 5 & abs(S[4, 1] - 110) < 6 & abs(S[1, 1] - 103.2) < 6 & abs(S[2, 1] - 137.7) < 7
di "PASS estat gof and estat simulate with the two-mode network as net2"

* --- with a behavior of the actors
quietly nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) behavior(bh1 bh2 bh3) eff1(outdegree) eff2(outdegree reciprocity) beheff1(outdeg) beheff2(linear quadratic avalt) k0(40) k3(500) seed(1)
estat gof, nsim(200) seed(5)
assert r(p_behavior) > 0.2 & r(mhd_behavior) > 0.2 & r(mhd_behavior) < 6
assert r(p_net1_outdegree) > 0.2 & r(p_net1_indegree) > 0.5 & r(p_net2_outdegree) > 0.3
estat simulate, nsim(100) seed(2) generate(sb) replace
matrix BM = r(beh)
* RSiena: simulated mean 2.92 / 2.84 (observed 2.867 / 2.900), here from the actors only (the events carry no behavior)
assert abs(BM[1, 1] - 2.92) < 0.15 & abs(BM[2, 1] - 2.84) < 0.15 & abs(BM[1, 2] - 2.8667) < 0.001 & abs(BM[2, 2] - 2.9) < 0.001
quietly summarize sb_beh_1_p1
assert r(N) == 30
di "PASS estat gof and estat simulate after multinet with a two-mode member and a behavior"
capture estat importance
assert _rc == 198
di "PASS estat importance after multinet with a two-mode member and a behavior is refused"
