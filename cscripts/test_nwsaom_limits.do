* The limits that the help files, the manual and the website state (what stops with which return code, what works), measured on a small
* example of three groups of 20 actors and three waves: groups() with ml / bayes / structural / two-mode / multinet / dyadx and netx / estat,
* ml and bayes with missing data and other non-directed model types, nwsaom multinet with missing ties and composition change, gmm() with tvcov() (runs).
* Return codes only (a refusal is r(198)); the numbers of the fits are not checked.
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
set obs 60
set seed 12345
gen grp = ceil(_n / 20)
gen x = runiform()
gen b1 = 1 + floor(3 * runiform())
gen b2 = max(1, min(3, b1 + (runiform() < 0.2) - (runiform() < 0.2)))
gen b3 = max(1, min(3, b2 + (runiform() < 0.2) - (runiform() < 0.2)))
gen c1 = b1
gen c2 = b2
gen c3 = b3
gen p1 = 1
gen p2 = 1
gen p3 = 1
mata:
void lim_nets() {
	real matrix W, G, H
	real scalar w, i, j
	G = J(60, 60, 0)
	for (i = 1; i <= 60; i++) for (j = 1; j <= 60; j++) G[i, j] = (ceil(i / 20) == ceil(j / 20)) & (i != j)
	W = (runiform(60, 60) :< 0.15) :* G
	H = (runiform(60, 60) :< 0.15) :* G
	for (w = 1; w <= 3; w++) {
		if (w > 1) {
			W = abs(W - (runiform(60, 60) :< 0.08) :* G)
			H = abs(H - (runiform(60, 60) :< 0.08) :* G)
		}
		st_matrix("W" + strofreal(w), W)
		st_matrix("H" + strofreal(w), H)
		st_matrix("M" + strofreal(w), W)
		st_matrix("C" + strofreal(w), W)
		st_matrix("S" + strofreal(w), (W + W') :> 0)
	}
}
lim_nets()
end
matrix SM = J(60, 60, 0)
matrix SM[1, 2] = 1
mata: st_matrix("TD1", (runiform(60, 60) :< 0.1) - diag(diagonal(J(60, 60, 1)))); st_matrix("TD2", st_matrix("TD1"))
forvalues w = 1/3 {
	matrix M`w'[1, 2] = .
	matrix M`w'[3, 4] = .
	matrix C`w'[1, 2] = 10
	matrix C`w'[3, 5] = 11
	nwset, mat(W`w') name(g`w') nooutput
	nwset, mat(H`w') name(h`w') nooutput
	nwset, mat(M`w') name(m`w') nooutput
	nwset, mat(C`w') name(c`w') nooutput
	nwset, mat(S`w') undirected name(s`w') nooutput
}
local o "k0(5) k3(20) seed(1) cores(1) noallowonly"
local ml "ml mloptions(n1(3) nsub(1) n3(30))"
local bay "nprewarm(0) nwarm(3) nmain(5) nrunmh(2) nimprovemh(0) seed(1) notable"

* ---- groups(): what works
nwsaom, waves(g1 g2 g3) groups(grp) outdegree reciprocity `o' `ml'
nwsaom bayes, `bay'
nwsaom bayes, hierarchical random(outdegree) `bay'
nwsaom, waves(m1 m2 m3) groups(grp) outdegree reciprocity `o' `ml'
nwsaom bayes, `bay'
capture nwsaom bayes, hierarchical random(outdegree) `bay'
assert _rc == 198
nwsaom, waves(s1 s2 s3) groups(grp) symmetric outdegree `o'
nwsaom, waves(g1 g2 g3) groups(grp) outdegree reciprocity present(p1 p2 p3) `o'
display "PASS: groups with ml, bayes, hierarchical, missing ties, symmetric, present"

* ---- groups(): what stops
* ml and bayes with groups() and one behavior work; the hierarchical analysis with a behavior and several behaviors stop
capture nwsaom, waves(g1 g2 g3) groups(grp) outdegree reciprocity behavior(b1 b2 b3) linear `o' `ml'
assert _rc == 0
nwsaom, waves(g1 g2 g3) groups(grp) outdegree reciprocity behavior(b1 b2 b3) linear `o'
capture nwsaom bayes, `bay'
assert _rc == 0
capture nwsaom bayes, hierarchical random(outdegree) `bay'
assert _rc == 198
capture nwsaom, waves(g1 g2 g3) groups(grp) outdegree reciprocity present(p1 p2 p3) `o' `ml'
assert _rc == 198
capture nwsaom, waves(g1 g2 g3) groups(grp) outdegree reciprocity structural(SM) `o'
assert _rc == 198
* structural codes: ml / bayes stop, the method of moments works with groups
capture nwsaom, waves(c1 c2 c3) groups(grp) outdegree reciprocity `o' `ml'
assert _rc == 198
nwsaom, waves(c1 c2 c3) groups(grp) outdegree reciprocity `o'
capture nwsaom multinet, net1(g1 g2 g3) net2(h1 h2 h3) groups(grp) cross1(crprod) k0(5) k3(20) seed(1)
assert _rc == 198
foreach opt in "dyadx(wwx:TD)" "netx(indties:grp)" {
	capture nwsaom, waves(g1 g2 g3) groups(grp) outdegree reciprocity `opt' `o'
	assert _rc == 198
}
nwsaom, waves(g1 g2 g3) groups(grp) outdegree reciprocity `o'
capture estat mems, effect(outdegree) macro(outdegree) nsim(5)
assert _rc == 198
nwsaom, waves(g1 g2 g3) groups(grp) outdegree reciprocity behavior(b1 b2 b3 | c1 c2 c3) linear `o'
foreach e in "estat gof, nsim(5) seed(1)" "estat simulate, nsim(2) seed(1)" "estat importance" "estat timetest" {
	capture `e'
	assert _rc == 198
}
estat convergence
display "PASS: what stops with groups()"

* ---- ml and bayes without groups
nwsaom, waves(m1 m2 m3) outdegree reciprocity `o' `ml'
nwsaom bayes, `bay'
nwsaom, waves(s1 s2 s3) symmetric outdegree `o'
foreach st in confirmation force agree joint {
	capture nwsaom, waves(s1 s2) symmetric symtype(`st') outdegree `o' `ml'
	assert _rc == 198
}
nwsaom, waves(s1 s2) symmetric symtype(joint) outdegree `o'
capture nwsaom bayes, `bay'
assert _rc == 198
display "PASS: ml and bayes with missing ties; the other non-directed model types stop"

* ---- multinet: missing ties and composition change fit (Method of Moments); ml and bayes refuse composition change
capture nwsaom multinet, net1(m1 m2 m3) net2(h1 h2 h3) cross1(crprod) k0(5) k3(20) seed(1)
assert _rc == 0
capture nwsaom multinet, net1(g1 g2 g3) net2(h1 h2 h3) cross1(crprod) present(p1 p2 p3) k0(5) k3(20) seed(1)
assert _rc == 0
capture nwsaom_ml
assert _rc == 198
capture nwsaom bayes
assert _rc == 198
capture nwsaom multinet, net1(g1 g2 g3) net2(h1 h2 h3) cross1(crprod) missnet(M1 M2 M3) k0(5) k3(20) seed(1)
assert _rc == 198
nwsaom multinet, net1(g1 g2 g3) net2(h1 h2 h3) cross1(crprod) k0(5) k3(20) seed(1)
nwsaom bayes, `bay'
nwsaom multinet, net1(g1 g2 g3) net2(h1 h2 h3) cross1(crprod) k0(5) k3(20) seed(1)
estat timetest
capture estat mems, effect(outdegree) macro(outdegree) nsim(5)
assert _rc == 198
capture estat convergence
assert _rc == 198
display "PASS: multinet with missing ties and composition change; ml and bayes refuse composition change"

* ---- gmm() with a changing covariate (works since this release; with ml or fix() it stops)
nwsaom, waves(g1 g2 g3) outdegree reciprocity egox(x) gmm(egox:x) `o'
nwsaom, waves(g1 g2 g3) outdegree reciprocity tvcov(b1 b2 b3) egox(b) gmm(egox:b) `o'
capture nwsaom, waves(g1 g2 g3) outdegree reciprocity tvcov(b1 b2 b3) egox(b) gmm(egox:b) fix(outdegree) `o'
assert _rc == 198
display "PASS: gmm() with tvcov() runs, with fix() it stops"

* ---- two-mode networks (a separate data set: nwset, bipartite replaces the node data)
nwclear
clear
mata:
void lim_tm() {
	real matrix B, F, Bm, Fm
	real scalar w
	B = (runiform(30, 12) :< 0.2)
	F = (runiform(30, 30) :< 0.1)
	for (w = 1; w <= 3; w++) {
		if (w > 1) {
			B = abs(B - (runiform(30, 12) :< 0.08))
			F = abs(F - (runiform(30, 30) :< 0.05))
		}
		F = F - diag(diagonal(F))
		Bm = B
		Bm[3, 3] = .
		st_matrix("B" + strofreal(w), B)
		st_matrix("F" + strofreal(w), F)
		st_matrix("BM" + strofreal(w), Bm)
	}
}
lim_tm()
end
forvalues w = 1/3 {
	nwset, mat(B`w') bipartite name(nb`w') nooutput
	nwset, mat(F`w') directed name(nf`w') nooutput
	nwset, mat(BM`w') bipartite name(nbm`w') nooutput
}
nwsaom, waves(nb1 nb2 nb3) outdegree `o' `ml'
nwsaom bayes, `bay'
* missing ties of a two-mode network are treated as missing, also by ml and bayes (test_nwsaom_tmmiss)
nwsaom, waves(nbm1 nbm2 nbm3) outdegree `o'
assert "`e(missnet)'" == "_nwdata"
nwsaom, waves(nbm1 nbm2 nbm3) outdegree `o' `ml'
nwsaom bayes, `bay'
nwsaom, waves(nb1 nb2 nb3) outdegree `o'
capture estat mems, effect(outdegree) macro(outdegree) nsim(5)
assert _rc != 0
capture estat gof, nsim(5) seed(1) stats(geodesic)
assert _rc == 198
estat gof, nsim(5) seed(1)
estat simulate, nsim(2) seed(1)
estat importance
estat timetest
nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) cross1(inactintn) k0(5) k3(20) seed(1)
estat timetest
* estat gof and estat simulate work after a multinet fit with a two-mode member (test_nwsaom_mn_estat2mode); estat importance is refused (RSiena's sienaRI does not support two-mode networks)
estat gof, nsim(5) seed(1)
estat simulate, nsim(2) seed(1)
capture estat importance
assert _rc == 198
capture nwsaom bayes, `bay'
assert _rc == 198
* missing ties in a two-mode multinet member are fitted (Method of Moments); ml and bayes after it stop
capture nwsaom multinet, net1(nbm1 nbm2 nbm3) net2(nf1 nf2 nf3) cross1(inactintn) k0(5) k3(20) seed(1)
assert _rc == 0
capture nwsaom_ml
assert _rc == 198
* groups() with a two-mode network: refused with its own message; a behavior given for the events only with an effect that does not exist for it (outdeg): refused
gen grp = 1 + (_n > 21)
capture nwsaom, waves(nb1 nb2 nb3) groups(grp) outdegree `o'
assert _rc == 198
forvalues w = 1/3 {
	gen double ev`w' = .
	gen double ac`w' = .
}
mata:
md = st_sdata(., "_nwmode")
ie = selectindex(md :== "1")
ia = selectindex(md :== "2")
for (w = 1; w <= 3; w++) {
	st_store(ie, "ev" + strofreal(w), 1 :+ floor(3 :* runiform(12, 1)))
	st_store(ia, "ac" + strofreal(w), 1 :+ floor(3 :* runiform(30, 1)))
}
end
capture nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) behavior(ev1 ev2 ev3) beheff1(outdeg) beheff2(linear quadratic) k0(5) k3(20) seed(1)
assert _rc == 198
nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) behavior(ac1 ac2 ac3) beheff1(outdeg) beheff2(linear quadratic) k0(5) k3(20) seed(1)
display "PASS: two-mode networks: ml, bayes, estat and multinet limits"
display "test_nwsaom_limits: ALL PASSED"
