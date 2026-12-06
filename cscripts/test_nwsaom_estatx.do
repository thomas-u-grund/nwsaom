cscript

* estat after the fits that had no postestimation: the settings model, nwsaom multinet with a co-evolving behavior, nwsaom continuous.
* References (RSiena 1.6.14): dev/saom_sim_settings.R, dev/saom_estat_mnbeh.R, dev/saom_estat_cont.R.
local nwcore : env NWCORE
if `"`nwcore'"' == "" {
	di as error "set the environment variable NWCORE to the directory of the nwcommands (core) package"
	exit 198
}
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
quietly do `"`nwcore'/unw_core.do"'
do unw_saom.do

* 1. settings model: estat simulate and estat gof. RSiena 1.6.14 simulating the settings model at rates 2.21 / 4.61, density -1.26, reciprocity 1.62
*    (dev/saom_sim_settings.R): mean ties 116.5, mutual 35.3, transitive triples 68.0; sienaGOF outdegree p 0.25, indegree p 0.49, triad p 0.01
nwclear
quietly {
	import delimited "dev/saom_settings_w1.csv", clear
	nwset v1-v50, name(w1) directed
	import delimited "dev/saom_settings_w2.csv", clear
	nwset v1-v50, name(w2) directed
}
quietly nwsaom, wave1(w1) wave2(w2) outdegree reciprocity settings seed(1)
estat simulate, nsim(400) seed(3)
matrix S = r(sim)
mata: st_matrix("m", mean(st_matrix("S")[., 3..5]))
assert abs(m[1, 1] - 116.5) < 3 & abs(m[1, 2] - 35.3) < 1.5 & abs(m[1, 3] - 68) < 5
di "PASS estat simulate after the settings model equals RSiena's simulation"
estat gof, nsim(100) seed(2) stats(outdegree indegree triad)
assert r(p_outdegree) > 0.05 & r(p_indegree) > 0.05 & r(p_triad) < 0.05
di "PASS estat gof after the settings model: outdegree and indegree fit, the triad census does not (as sienaGOF)"
capture estat importance
assert _rc == 198
capture estat simulate, nsim(5) rates(1 2)
assert _rc == 198
di "PASS estat after the settings model: importance and rates() are refused"

* 2. nwsaom multinet with a co-evolving behavior: estat simulate, gof and importance. The model (outdegree + reciprocity in both networks, behavior linear, quadratic,
*    average alter of net 1 and of net 2) is simulated by RSiena 1.6.14 at the nwsaom estimates below (dev/saom_estat_mnbeh.R): mean ties / mutual dyads of net 1 460.5 / 93.5
*    and 438.1 / 85.7, of net 2 274.1 / 9.4 and 247.9 / 19.6, mean behavior 2.880 / 2.865; sigma of the change contributions of sienaRI (4 digits).
nwclear
* the data (siena07's s50 friendship waves, a second network, a non-directed network, alcohol, smoking): cscripts/mnbeh_ties.csv (net: 1 friendship, 2 second, 3 non-directed; wave; i; j)
* and cscripts/mnbeh_actors.csv (a1-a3 alcohol, s1 smoking, ma1-ma3 alcohol with missing values, m1-m3 their missing indicators)
import delimited "cscripts/mnbeh_ties.csv", clear varnames(1)
mata:
void mnbeh_mats() {
	real matrix ties, M, T
	string rowvector nm
	real scalar nt, w, r
	ties = st_data(., ("net", "wave", "i", "j"))
	nm = ("W", "B", "S")
	for (nt=1; nt<=3; nt++) for (w=1; w<=3; w++) {
		M = J(50, 50, 0)
		T = select(ties, (ties[., 1] :== nt) :& (ties[., 2] :== w))
		for (r=1; r<=rows(T); r++) M[T[r,3], T[r,4]] = 1
		st_matrix(nm[nt] + strofreal(w), M)
	}
}
mnbeh_mats()
end
import delimited "cscripts/mnbeh_actors.csv", clear varnames(1)
gen double xa = mod(_n * 7, 5)
forvalues w = 1/3 {
	nwset, mat(W`w') directed name(na`w') nooutput
	nwset, mat(B`w') directed name(nb`w') nooutput
	nwset, mat(S`w') undirected name(ns`w') nooutput
}
quietly nwsaom multinet, net1(na1 na2 na3) net2(nb1 nb2 nb3) behavior(a1 a2 a3) eff1(outdegree reciprocity) eff2(outdegree reciprocity) ///
	beheff1(linear quadratic avalt) beheff2(avalt) k0(8) k3(500) seed(1)
matrix b = e(b)
assert abs(b[1, 1] + 0.0236) < 0.02 & abs(b[1, 2] - 0.8455) < 0.02 & abs(b[1, 7] - 4.4109) < 0.05
estat simulate, nsim(100) seed(2) generate(sb) replace
matrix S = r(sim)
matrix O = r(obs)
matrix B = r(beh)
assert abs(S[1, 1] - 460.5) < 12 & abs(S[1, 2] - 93.5) < 8 & abs(S[2, 1] - 438.1) < 12 & abs(S[2, 2] - 85.7) < 8
assert abs(S[3, 1] - 274.1) < 10 & abs(S[3, 2] - 9.4) < 3 & abs(S[4, 1] - 247.9) < 10 & abs(S[4, 2] - 19.6) < 4
assert abs(B[1, 1] - 2.88) < 0.1 & abs(B[2, 1] - 2.865) < 0.1 & abs(B[1, 2] - 3.1) < 0.01
confirm variable sb_beh_100_p2
_nwsyntax sb_2_100_p2, max(1)
di "PASS estat simulate after nwsaom multinet with a behavior equals RSiena's simulation"
estat gof, nsim(60) seed(2)
foreach s in outdegree indegree geodesic {
	assert r(p_net1_`s') < 0.05 & r(p_net1_`s') >= 0
	assert r(p_net2_`s') >= 0 & r(mhd_net2_`s') >= 0
}
assert r(p_behavior) < 0.05
di "PASS estat gof after nwsaom multinet with a behavior: the net 1 and behavior statistics are rejected for this far-off model (sienaGOF p = 0 too)"
estat gof, nsim(10) seed(2) stats(behavior outdegree)
assert r(p_behavior) < . & r(p_net1_outdegree) < .
capture estat gof, nsim(10) stats(triad)
assert _rc == 198
estat importance
matrix s1 = r(sigma_net1)
matrix s2 = r(sigma_net2)
matrix sb = r(sigma_beh)
assert abs(s1[1, 1] - 0.4361) < 0.001 & abs(s1[2, 2] - 0.2154) < 0.001 & abs(s2[1, 2] - 0.5832) < 0.001 & abs(s2[2, 1] - 0.2428) < 0.001
assert abs(sb[1, 1] - 0.9592) < 0.001 & abs(sb[2, 1] - 1.8737) < 0.001 & abs(sb[3, 1] - 0.8473) < 0.001 & abs(sb[4, 1] - 0.6902) < 0.001
assert abs(sb[1, 2] - 0.9434) < 0.001 & abs(sb[2, 2] - 1.8650) < 0.001 & abs(sb[3, 2] - 0.8360) < 0.001 & abs(sb[4, 2] - 0.6470) < 0.001
assert abs(r(ri_beh)[1, 1] + r(ri_beh)[2, 1] + r(ri_beh)[3, 1] + r(ri_beh)[4, 1] - 1) < 1e-6
di "PASS estat importance after nwsaom multinet with a behavior: sigma of all effects equals sienaRI"

* 3. nwsaom continuous: estat simulate and estat gof. RSiena 1.6.14 simulating the model at the estimates fixed below (dev/saom_estat_cont.R): ties 167.5 / 213.4, mutual 16.2 / 27.8,
*    mean z 0.452 / 0.632, sd z 0.808 / 0.756; sienaGOF outdegree p 0.82, indegree p 0.27.
nwclear
quietly {
	import delimited "dev/saom_cont_w1.csv", clear
	nwset v1-v30, name(w1) directed
	import delimited "dev/saom_cont_w2.csv", clear
	nwset v1-v30, name(w2) directed
	import delimited "dev/saom_cont_w3.csv", clear
	nwset v1-v30, name(w3) directed
	import delimited "dev/saom_cont_z.csv", clear
}
quietly nwsaom continuous, net(w1 w2 w3) z(z1 z2 z3) effects(outdegree reciprocity behsim) zeffects(avalt) seed(2) ///
	theta0(.2428 .3785 1.9401 -1.6827 1.2535 2.2398) fix(_all) k3(300)
estat simulate, nsim(300) seed(3) generate(cs) replace
matrix S = r(sim)
assert abs(S[1, 1] - 167.5) < 6 & abs(S[2, 1] - 213.4) < 7 & abs(S[1, 2] - 16.2) < 2.5 & abs(S[2, 2] - 27.8) < 3
assert abs(S[1, 4] - 0.452) < 0.06 & abs(S[2, 4] - 0.632) < 0.06 & abs(S[1, 5] - 0.808) < 0.06 & abs(S[2, 5] - 0.756) < 0.06
confirm variable cs_z_300_p2
_nwsyntax cs_300_p2, max(1)
capture estat simulate, nsim(5) generate(cs)
assert _rc == 110
di "PASS estat simulate after nwsaom continuous equals RSiena's simulation"
estat gof, nsim(100) seed(2)
foreach s in outdegree indegree geodesic {
	assert r(p_`s') > 0.05 & r(p_`s') <= 1
}
capture estat gof, nsim(10) stats(triad)
assert _rc == 198
capture estat importance
assert _rc == 198
di "PASS estat gof after nwsaom continuous: the network statistics fit (as sienaGOF); other statistics and estat importance are refused"
