cscript

* The core package nwcommands is found through the environment variable NWCORE (path of the core checkout).
local nwcore : env NWCORE
if `"`nwcore'"' == "" {
	di as error "set the environment variable NWCORE to the directory of the nwcommands (core) package"
	exit 198
}
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
quietly do `"`nwcore'/unw_core.do"'
quietly do unw_saom.do

* Missing values in the data are treated as missing without missnet()/missbeh() (as RSiena treats NA). Until 1.9.3,
* missing tie values were read as ties by the estimation without a word, and a missing behavior value broke the estimation.

* ---- s50 with gaps: 4 pupils do not answer wave 2 (all their outgoing ties), a few single dyads, some alcohol values
nwuse `"`nwcore'/data/s50"', nwclear
quietly nwds
local all `r(netlist)'
local w1 : word 1 of `all'
local w2 : word 2 of `all'
unab alc : alcohol*
local a1 : word 1 of `alc'
local a2 : word 2 of `alc'
nwtomata `w1', mat(A)
nwtomata `w2', mat(B)
mata: _diag(A, 0); _diag(B, 0)
mata: A0 = A; B0 = B; A[2, 5] = .; A[7, 1] = .; for (i = 10; i <= 40; i = i + 10) B[i, .] = J(1, 50, .)
mata: _diag(A, 0); _diag(B, 0)
mata: M1 = (A :>= .); M2 = (B :>= .); A0 = editmissing(A, 0); B0 = editmissing(B, 0); st_matrix("M1", M1); st_matrix("M2", M2)
mata: st_local("n1", strofreal(sum(M1))); st_local("n2", strofreal(sum(M2)))
assert `n1' == 2 & `n2' == 4 * 49
nwset, mat(A) name(g1) directed nooutput
nwset, mat(B) name(g2) directed nooutput
nwset, mat(A0) name(z1) directed nooutput
nwset, mat(B0) name(z2) directed nooutput
local m outdegree reciprocity transtrip

* ---- 1 complete data: nothing is added
quietly nwsaom, waves(`w1' `w2') `m' seed(1)
assert `"`e(missnet)'`e(missbeh)'"' == ""

* ---- 2 missing ties without missnet() = missnet() by hand, on the networks as they are and on zero-coded copies
quietly nwsaom, waves(g1 g2) `m' seed(1)
matrix AUTO = e(b)
assert "`e(missnet)'" == "_nwdata"
quietly nwsaom, waves(g1 g2) `m' missnet(M1 M2) seed(1)
assert mreldif(AUTO, e(b)) == 0
quietly nwsaom, waves(z1 z2) `m' missnet(M1 M2) seed(1)
assert mreldif(AUTO, e(b)) == 0
* zero-coded copies without missnet() are complete data and give other estimates
quietly nwsaom, waves(z1 z2) `m' seed(1)
assert `"`e(missnet)'"' == "" & mreldif(AUTO, e(b)) > 1e-4
* a user's matrix that marks only part of the missing dyads is completed from the data
matrix Z = J(50, 50, 0)
quietly nwsaom, waves(g1 g2) `m' missnet(M1 Z) seed(1)
assert mreldif(AUTO, e(b)) == 0
di "PASS missing ties are missing without missnet()"

* ---- 3 refit and postestimation
quietly nwsaom, waves(g1 g2) `m' seed(1)
quietly nwsaom refit, seed(2)
assert "`e(missnet)'" == "_nwdata"
quietly estat gof, nsim(20) seed(1)
quietly estat simulate, nsim(20) seed(1)
capture estat importance
assert _rc == 198
* nwsaom bayes now samples with missing data (test_nwsaom_mlmiss)
di "PASS refit, estat gof and simulate run; importance refuses"

* ---- 4 describe leaves the missing pairs out
nwsaom describe, waves(g1 g2)
matrix P = r(periods)
matrix MI = r(missing)
assert MI[1, 1] == 2 & MI[2, 1] == 196
mata: ok = !(M1 :| M2); _diag(ok, 0); st_matrix("H", (sum(ok :& A0 :& B0), sum(ok :& !A0 :& B0), sum(ok :& A0 :& !B0)))
assert P[1, 1] == H[1, 1] & P[1, 2] == H[1, 2] & P[1, 3] == H[1, 3]
nwsaom describe, waves(`w1' `w2')
matrix MI = r(missing)
assert MI[1, 1] == 0 & MI[2, 1] == 0
di "PASS describe"

* ---- 5 a network stored from an edge list with a missing tie value
preserve
clear
mata: ij = (((1::50) # J(50, 1, 1)), (J(50, 1, 1) # (1::50)), vec(A'))
mata: ij = select(ij, (ij[., 1] :!= ij[., 2]) :& (ij[., 3] :!= 0))
quietly getmata (ego alter value) = ij
quietly nwset ego alter value, edgelist directed name(e1) dropvars
restore
nwtomata e1, mat(E)
mata: _diag(E, 0); st_local("ne", strofreal(sum(E :>= .)))
assert `ne' == 2
di "PASS edge list"

* ---- 6 missing behavior values without missbeh()
generate byte b1 = `a1'
generate byte b2 = `a2'
replace b1 = . in 3/6
replace b2 = . in 20/24
generate byte x1 = missing(b1)
generate byte x2 = missing(b2)
local co outdegree reciprocity behsim behavior(b1 b2) linear quadratic avalt
quietly datasignature
local sig `r(datasignature)'
local k = c(k)
quietly nwsaom, waves(`w1' `w2') `co' seed(1)
matrix AUTO = e(b)
assert "`e(missbeh)'" == "_nwdata" & c(k) == `k'
quietly datasignature
assert "`r(datasignature)'" == "`sig'"
quietly nwsaom, waves(`w1' `w2') `co' missbeh(x1 x2) seed(1)
assert mreldif(AUTO, e(b)) == 0
assert !missing(e(V)[1, 1])
di "PASS missing behavior values are missing without missbeh()"

* ---- 7 commands and models that cannot treat missing values stop
* nwsaom multinet with missing ties is fitted (see test_nwsaom_mnmiss)
capture noisily nwsaom multinet, net1(g1 g2) net2(`w1' `w2') eff1(outdegree) eff2(outdegree) seed(1) k3(50)
assert _rc == 0
* nwsaom multiplex without start values is forwarded to nwsaom multinet and so fits; with theta01() its own engine stops at missing ties
capture noisily nwsaom multiplex, netawave1(g1) netawave2(g2) netbwave1(`w1') netbwave2(`w2') seed(1) k3(50)
assert _rc == 0
unab smo : smoke*
local s1 : word 1 of `smo'
local s2 : word 2 of `smo'
capture noisily nwsaom, waves(`w1' `w2') outdegree reciprocity behavior(`a1' `a2' : linear quadratic | b1 b2 : linear quadratic) seed(1)
assert _rc == 416
mata: T = (A[1..50, 1..8] :== 1) :* 1.0; T[1..5, 1] = J(5, 1, 1); U = T; U[6..9, 2] = J(4, 1, 1); T[2, 2] = .
nwset, mat(T) bipartite name(t1) nooutput
nwset, mat(U) bipartite name(t2) nooutput
* a two-mode network with a missing tie is fitted (see test_nwsaom_tmmiss)
capture noisily nwsaom, waves(t1 t2) outdegree seed(1) k3(50)
assert _rc == 0 & "`e(missnet)'" == "_nwdata"
di "PASS unsupported combinations stop"

di "test_nwsaom_automiss: ALL PASSED"
