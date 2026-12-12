* nwsaom ml and nwsaom bayes with structural zeros and ones (the codes 10 and 11 in the wave networks, RSiena): (1) the mean score of the chain at fixed
* parameters against the exact observed-data score of a 4-actor model with structural dyads and an actor that cannot act (dev/saom_ml_exact_struct.R:
* theta (-1, .7, .2), rates (3, 3)); (2) estimates on s50 with structural blocks against RSiena 1.6.14 siena07(maxlike = TRUE) (dev/saom_ml_struct.R,
* seeds 101-103, n3 = 1000; means of the three seeds), also changing sets, and the Bayesian posterior mean against the ml estimates; (3) the gates:
* impossible changes (a structural zero that is a tie at the end of the period), a period without change, the combinations that are not implemented.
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
forvalues w = 1/3 {
	import delimited "dev/saom_rsiena_netendow_w`w'.csv", clear varnames(1)
	mkmat v1-v50, matrix(G`w')
	nwset, mat(G`w') directed name(gl`w') nooutput
}
nwsaom, waves(gl1 gl2 gl3) outdegree reciprocity transtrip k3(100) seed(1)

* ---- (1) exact score: 4 actors, structural zeros (4,1) (4,2) (4,3) (3,2), structural one (1,4); actor 4 cannot act
mata:
mata set matastrict off
class SaomGraph scalar tb_graph(real matrix Wm) {
	class SaomGraph scalar Gt
	real scalar i, j
	Gt = SaomGraph()
	Gt.init(4, 1)
	for (i=1; i<=4; i++) for (j=1; j<=4; j++) if (Wm[i,j] != 0) Gt.toggle(i, j)
	return(Gt)
}
end
matrix W1 = (0,1,0,1\0,0,1,0\1,0,0,0\0,0,0,0)
matrix W2 = (0,1,0,1\1,0,1,0\1,0,0,0\0,0,0,0)
matrix W3 = (0,0,1,1\1,0,0,0\0,0,0,1\0,0,0,0)
mata:
__nwsaom_last_G1 = tb_graph(st_matrix("W1"))
__nwsaom_last_G2 = tb_graph(st_matrix("W2"))
__nwsaom_last_G3 = tb_graph(st_matrix("W3"))
raw = J(0, 4, 0)
for (w=1; w<=3; w++) raw = raw \ (w,4,1,0) \ (w,4,2,0) \ (w,4,3,0) \ (w,3,2,0) \ (w,1,4,1)
SaomStructSetRaw(raw)
SaomStructBuild(3, 4)
SaomStructKeepLast()
SaomStructReset()
end
global NWSAOM_NOALLOWONLY 1
nwsaom_ml, theta0(-1 0.7 0.2) rate0(3 3) nsub(0) n1(5) n3(80000) mult(10) seed(5) notable
global NWSAOM_NOALLOWONLY
matrix SC = e(ml_score)
* exact observed-data score (dev/saom_ml_exact_struct.R)
matrix EX = (3.0844, 0.4119, 1.2196, -0.4688, 0.3071)
forvalues k = 1/5 {
	di "score " `k' ": chain " SC[1,`k'] "  exact " EX[1,`k']
	assert abs(SC[1,`k'] - EX[1,`k']) < 0.1
}
di "PASS nwsaom ml with structural values: the score of the chain against exact enumeration"

* ---- (2) s50 with structural blocks against RSiena 1.6.14 maximum likelihood (dev/saom_ml_struct.R, seeds 101-103, n3 1000: the means of the three seeds)
*   blocks:   outdegree -3.026 (SE 0.20)  reciprocity 2.480 (0.26)  transtrip 0.651 (0.10)  rates 3.71 / 3.20
*   changing: outdegree -2.972 (0.21)     reciprocity 2.424 (0.27)  transtrip 0.643 (0.10)  rates 3.64 / 3.22
*   frozen:   outdegree -2.487 (0.11)     reciprocity 2.005 (0.21)  transtrip 0.725 (0.08)  rates 4.0 / 3.2 (RSiena's score of the rate uses all
*             50 actors although 4 of them cannot act: its rates are biased downwards; nwsaom uses the 46 actors that can act, the rates of the
*             method of moments (RSiena 6.21 / 4.13, nwsaom 6.23 / 4.17) are the reference)
local ref_blocks   "-3.026 2.480 0.651"
local ref_changing "-2.972 2.424 0.643"
local ref_frozen   "-2.487 2.005 0.725"
local tol "0.2 0.3 0.1"
foreach v in blocks changing frozen {
	nwclear
	forvalues w = 1/3 {
		import delimited "dev/saom_ml_struct_`v'_w`w'.csv", clear varnames(nonames)
		mkmat v1-v50, matrix(S`w')
		nwset, mat(S`w') directed name(s`w') nooutput
	}
	nwsaom, waves(s1 s2 s3) outdegree reciprocity transtrip k3(300) seed(1) unconditional ml mloptions(seed(7) n3(600))
	assert e(estimator) == "ml"
	assert e(tconv_max_ml) < 0.5
	matrix R = e(rates_ml)
	forvalues k = 1/3 {
		local r : word `k' of `ref_`v''
		local t : word `k' of `tol'
		di "`v' effect `k': nwsaom " el(e(b),1,`k') "  RSiena `r'"
		assert abs(el(e(b),1,`k') - `r') < `t'
	}
	if "`v'" == "frozen" {
		assert R[1,1] > 5 & R[1,1] < 7.5 & R[1,2] > 3.5 & R[1,2] < 5.5
	}
	else assert R[1,1] > 2.5 & R[1,1] < 5.2 & R[1,2] > 2.2 & R[1,2] < 4.5
	* the sets are removed after the run, the sets of the fit stay for the postestimation
	mata: assert(SaomStructOn() == 0)
	if "`v'" == "blocks" {
		matrix MLB = e(b)
		* the Bayesian posterior mean is close to the maximum likelihood estimate
		nwsaom bayes, nprewarm(30) nwarm(60) nmain(200) nrunmh(8) seed(11) notable
		di "bayes: " el(e(b),1,1) " " el(e(b),1,2) " " el(e(b),1,3) "   ml: " el(MLB,1,1) " " el(MLB,1,2) " " el(MLB,1,3)
		assert abs(el(e(b),1,1) - el(MLB,1,1)) < 0.35 & abs(el(e(b),1,2) - el(MLB,1,2)) < 0.5 & abs(el(e(b),1,3) - el(MLB,1,3)) < 0.2
	}
}

* ---- (3) the gates, with the data of the block variant
nwclear
forvalues w = 1/3 {
	import delimited "dev/saom_ml_struct_blocks_w`w'.csv", clear varnames(nonames)
	mkmat v1-v50, matrix(S`w')
}
* a structural zero at the start of period 1 that is a tie at the end: RSiena stops with Impossible changes
matrix S2i = S2
matrix S2i[1,2] = 1
matrix S1i = S1
matrix S1i[1,2] = 10
nwset, mat(S1i) directed name(i1) nooutput
nwset, mat(S2i) directed name(i2) nooutput
nwset, mat(S3) directed name(i3) nooutput
nwsaom, waves(i1 i2 i3) outdegree reciprocity transtrip k3(100) seed(1) unconditional
capture nwsaom_ml, n3(50) nsub(1) n1(5) notable
assert _rc == 198
capture nwsaom bayes, nprewarm(2) nwarm(2) nmain(5) nrunmh(2) notable
assert _rc == 198
mata: assert(SaomStructOn() == 0)
* a structural one that is no tie at the end
matrix S1i[1,2] = 11
matrix S2i[1,2] = 0
nwset, mat(S1i) directed name(j1) nooutput
nwset, mat(S2i) directed name(j2) nooutput
nwsaom, waves(j1 j2 i3) outdegree reciprocity transtrip k3(100) seed(1) unconditional
capture nwsaom_ml, n3(50) nsub(1) n1(5) notable
assert _rc == 198
* a period without change (the codes count as their values)
nwset, mat(S1) directed name(z1) nooutput
nwset, mat(S1) directed name(z2) nooutput
nwset, mat(S2) directed name(z3) nooutput
capture nwsaom, waves(z1 z2 z3) outdegree reciprocity k3(100) seed(1) unconditional ml
assert _rc != 0
di "PASS nwsaom ml / nwsaom bayes with structural zeros and ones: exact score, RSiena 1.6.14 estimates, Bayes, gates"
