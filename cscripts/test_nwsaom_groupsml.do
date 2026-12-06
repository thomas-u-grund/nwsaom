* Groups with maximum likelihood and Bayes, and the hierarchical Bayes of several groups.
* (1) two tiny groups (3 and 4 actors, one period each): the ML score at fixed theta and the mean chain length against the exact values of dev/saom_groups_exact.R
* (2) five groups of 10 actors (dev/saom_groups_g5_*.csv): ML, Bayes and hierarchical Bayes against RSiena 1.6.14 maxlike and multiSiena multi_siena (dev/saom_groups_bayes.R):
*     maxlike: outdegree -3.35 to -3.6, reciprocity 3.6 to 4.2, transTrip 0.54 to 0.67; multi_siena (random density and reciprocity): mu -3.76, 4.05, eta transTrip 0.68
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
set obs 7
gen grp = cond(_n <= 3, 1, 2)
matrix W1 = J(7,7,0)
matrix W2 = J(7,7,0)
matrix W1[1,2]=1
matrix W1[2,3]=1
matrix W2[2,1]=1
matrix W2[2,3]=1
matrix W2[3,1]=1
matrix W1[4,5]=1
matrix W1[5,6]=1
matrix W1[6,4]=1
matrix W2[4,5]=1
matrix W2[4,7]=1
matrix W2[5,4]=1
matrix W2[7,6]=1
matrix W2[6,4]=1
nwset, mat(W1) name(t1) nooutput
nwset, mat(W2) name(t2) nooutput
global NWSAOM_NOALLOWONLY 1
nwsaom, waves(t1 t2) groups(grp) outdegree reciprocity k3(100) seed(1) cores(1)
nwsaom_ml, theta0(-1 1) rate0(3 4) nsub(0) n1(5) n3(40000) mult(10) seed(5) notable
matrix S = e(ml_score)
* exact score at theta (-1, 1), rates (3, 4): 3.2051 -0.6582 0.0367 -0.139 (dev/saom_groups_exact.R)
matrix X = (3.2051, -0.6582, 0.0367, -0.139)
forvalues j = 1/4 {
	assert abs(S[1, `j'] - X[1, `j']) < 0.25
}
display "PASS: exact ML score of two groups"
global NWSAOM_NOALLOWONLY
clear
nwclear
import delimited "dev/saom_groups_g5_actors.csv", clear
forvalues w = 1/3 {
	preserve
	import delimited "dev/saom_groups_g5_w`w'.csv", clear varnames(nonames)
	mkmat v*, matrix(G`w')
	restore
	nwset, mat(G`w') name(g`w') nooutput
}
nwsaom, waves(g1 g2 g3) groups(group) outdegree reciprocity transtrip k3(500) seed(1) cores(1) noallowonly
nwsaom_ml, n3(1000) seed(2) notable
assert inrange(_b[outdegree], -4.6, -2.6) & inrange(_b[reciprocity], 2.8, 5.2) & inrange(_b[transtrip], 0, 1.4)
display "PASS: ML with groups"
nwsaom bayes, nprewarm(20) nwarm(50) nmain(300) nrunmh(10) seed(5) notable
assert inrange(_b[outdegree], -4.4, -2.6) & inrange(_b[reciprocity], 2.8, 5.0) & inrange(_b[transtrip], 0, 1.4)
display "PASS: Bayes with groups"
nwsaom bayes, hierarchical random(outdegree reciprocity) nprewarm(20) nwarm(100) nmain(250) nrunmh(10) seed(5) notable
assert inrange(_b[outdegree], -4.8, -2.4) & inrange(_b[reciprocity], 2.6, 5.4) & inrange(_b[transtrip], 0, 1.4)
assert e(sd_random)[1,1] > 0 & e(sd_random)[1,2] > 0
display "PASS: hierarchical Bayes of several groups"
