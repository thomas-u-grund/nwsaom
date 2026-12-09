* Unconditional estimation with structural codes 10/11 when whole rows are structural (actors that cannot act in a period), with changing
* codes and missing ties. Bug fixed 2026-12-08: the rate score's compensator counted every active actor instead of the actors that can
* act (the plugin gives the others rate 0, as RSiena's canMakeChange()), so the score had a nonzero mean, the rate derivative was biased
* and the rates did not converge (here: rate 1 at 3.2-3.8, max. convergence ratio 0.56-1.22; on a FIS grade 8.3).
* Data and reference: dev/saom_struct_uncond.R (s50, changing classrooms, actors 41-50 absent at wave 1 and 1-6 at wave 3 as whole rows
* and columns of 10, the out-ties of actors 12 and 33 missing at wave 2). RSiena 1.6.14, cond = FALSE, n3 = 1000, seeds 1-3 (means):
* rates 4.363 (SE 1.18) and 3.142 (0.80), density -2.697 (0.27), reciprocity 2.611 (0.42), transTrip 0.576 (0.15); targets: distances 44
* and 41, density 98, reciprocity 68 (= 2 x 34 in nwsaom), transitive triplets 62.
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
	quietly import delimited "dev/saom_struct_uncond_w`w'.csv", clear varnames(1)
	quietly mvdecode _all, mv(-9)
	mkmat v*, matrix(U`w')
	nwset, mat(U`w') directed name(u`w') nooutput
}
global NWSAOM_TRACE 5
nwsaom, waves(u1 u2 u3) outdegree reciprocity transtrip seed(1) unconditional
global NWSAOM_TRACE
mata: st_matrix("__T", (st_matrix("__nwsaom_tr_rate"), colsum(st_matrix("__nwsaom_tr_target"))))
matrix list __T
assert __T[1,1] == 44 & __T[1,2] == 41 & __T[1,3] == 98 & __T[1,4] == 34 & __T[1,5] == 62
assert e(conditional) == 0
assert e(tconv_max) < 0.25
matrix r = e(rates)
assert abs(r[1,1] - 4.363) < 0.5
assert abs(r[1,2] - 3.142) < 0.35
assert abs(_b[outdegree] - (-2.697)) < 0.1
assert abs(_b[reciprocity] - 2.611) < 0.15
assert abs(_b[transtrip] - 0.576) < 0.06
di "PASS structural uncond"
