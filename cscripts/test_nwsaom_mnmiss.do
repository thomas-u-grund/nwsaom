* nwsaom multinet: missing tie values, missing behavior values and composition change (present(), joinat(), leaveat()).
* RSiena 1.6.14, dev/saom_mn_missing_comp.R (mean of 3 runs, seeds 101-103; n3 1000). Effects in the order net outdegree, reciprocity, adv outdegree, reciprocity.
*   missing ties (MoM)        -0.088 0.238 0.188 -0.323        (ML, mean of 3 runs: -0.072 0.209 0.196 -0.385)
*   present() (MoM)           -0.580 -0.112 -0.529 0.071
*   joinat()/leaveat() (MoM)  -0.668 0.117 -0.616 -0.080
*   two networks + behavior with missing ties and behavior values (30 actors; MoM): -2.554 2.943 -1.040 0.751 0.240 -0.237 0.466; ML (one run): -2.577 3.073 -1.032 0.704 0.184 -0.252 0.375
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
program define _mnload
	args tag
	nwclear
	forvalues w = 1/3 {
		foreach nm in A B {
			import delimited using "dev/saom_mn`tag'_`nm'`w'.txt", delimiter(" ") clear case(preserve)
			mkmat v*, matrix(M`nm'`w')
			nwset, mat(M`nm'`w') directed name(n`nm'`w') nooutput
		}
	}
end
program define _mnchk
	args r1 r2 r3 r4 tol
	matrix B = e(b)
	local k 0
	foreach r in `r1' `r2' `r3' `r4' {
		local ++k
		assert abs(B[1,`k'] - `r') < `tol'
	}
end

* ---- missing ties, Method of Moments
_mnload miss
nwsaom multinet, net1(nA1 nA2 nA3) net2(nB1 nB2 nB3) k3(1000) seed(1)
_mnchk -0.088 0.238 0.188 -0.323 0.45
assert e(missnet) != ""
di "PASS multinet with missing ties agrees with RSiena"

* ---- maximum likelihood and Bayes after a fit with missing ties
nwsaom_ml, n1(30) nstart2(40) n3(500) seed(3) notable
_mnchk -0.072 0.209 0.196 -0.385 0.4
nwsaom multinet, net1(nA1 nA2 nA3) net2(nB1 nB2 nB3) k3(300) seed(1)
nwsaom bayes, seed(3) nprewarm(30) nwarm(60) nmain(250) notable
_mnchk -0.072 0.209 0.196 -0.385 0.6
di "PASS ML and Bayes after multinet with missing ties agree with RSiena maxlike"

* ---- composition change
_mnload comp
_mnload comp
import delimited using "dev/saom_mncomp_comp.txt", delimiter(" ") clear
rename (v1 v2 v3 v4 v5) (p1 p2 p3 jn lv)
nwsaom multinet, net1(nA1 nA2 nA3) net2(nB1 nB2 nB3) k3(1000) seed(1) present(p1 p2 p3)
_mnchk -0.580 -0.112 -0.529 0.071 0.45
capture nwsaom_ml
assert _rc == 198
capture nwsaom bayes
assert _rc == 198
di "PASS multinet with present() agrees with RSiena; ml and bayes refuse composition change"
_mnload timed
_mnload timed
import delimited using "dev/saom_mntimed_comp.txt", delimiter(" ") clear
rename (v1 v2 v3 v4 v5) (p1 p2 p3 jn lv)
nwsaom multinet, net1(nA1 nA2 nA3) net2(nB1 nB2 nB3) k3(1000) seed(1) joinat(jn) leaveat(lv)
_mnchk -0.668 0.117 -0.616 -0.080 0.5
di "PASS multinet with joinat() and leaveat() agrees with RSiena"

* ---- two networks and a behavior, missing ties and behavior values
_mnload mb
import delimited using "dev/saom_mnmb_beh.txt", delimiter(" ") clear
rename (v1 v2 v3) (a1 a2 a3)
nwsaom multinet, net1(nA1 nA2 nA3) net2(nB1 nB2 nB3) behavior(a1 a2 a3) beheff1(linear quadratic avalt) k3(1000) seed(1)
matrix B = e(b)
matrix R = (-2.554, 2.943, -1.040, 0.751, 0.240, -0.237, 0.466)
forvalues k = 1/7 {
	assert abs(B[1,`k'] - R[1,`k']) < .5
}
nwsaom_ml, n1(30) nstart2(40) n3(500) seed(3) notable
matrix B = e(b)
matrix R = (-2.577, 3.073, -1.032, 0.704, 0.184, -0.252, 0.375)
forvalues k = 1/7 {
	assert abs(B[1,`k'] - R[1,`k']) < .6
}
nwsaom multinet, net1(nA1 nA2 nA3) net2(nB1 nB2 nB3) behavior(a1 a2 a3) beheff1(linear quadratic avalt) k3(300) seed(1)
nwsaom bayes, seed(3) nprewarm(30) nwarm(60) nmain(250) notable
matrix B = e(b)
forvalues k = 1/7 {
	assert abs(B[1,`k'] - R[1,`k']) < .7
}
di "PASS multinet with a behavior, missing ties and missing behavior values: MoM, ML and Bayes agree with RSiena"
exit
