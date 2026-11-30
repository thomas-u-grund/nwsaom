* estat simulate and nwsaom simulate: name() is the same option as generate(); nothing is overwritten without replace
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
set seed 1
set linesize 255
quietly nwrandom 15, prob(.2) name(w1)
quietly nwrandom 15, prob(.2) name(w2)
quietly nwsaom, waves(w1 w2) outdegree reciprocity k0(10) k3(40) seed(1)

quietly estat simulate, nsim(2) seed(3) generate(g)
quietly nwtomata g_2_p1, mat(A)
quietly nwdrop g_1_p1 g_2_p1
quietly estat simulate, nsim(2) seed(3) name(g)
quietly nwtomata g_2_p1, mat(B)
mata: assert(A == B)
foreach opt in generate(g) name(g) gen(g) na(g) {
	capture estat simulate, nsim(2) seed(3) `opt'
	assert _rc == 483
}
quietly estat simulate, nsim(2) seed(3) name(g) replace
capture estat simulate, nsim(2) seed(3) name(h) generate(k)
assert _rc == 198

capture nwsaom simulate, waves(w1 w2) outdegree reciprocity theta(-1 1) rates(3) nsim(2) seed(4) name(s)
assert _rc == 0
capture confirm name s_2_p1
quietly nwsummarize s_2_p1
capture nwsaom simulate, waves(w1 w2) outdegree reciprocity theta(-1 1) rates(3) nsim(2) seed(4) name(s)
assert _rc == 483
quietly nwsaom simulate, waves(w1 w2) outdegree reciprocity theta(-1 1) rates(3) nsim(2) seed(4) generate(s) replace
capture nwsaom simulate, waves(w1 w2) outdegree reciprocity theta(-1 1) rates(3) nsim(2) seed(4) name(s) generate(t)
assert _rc == 198

di as text "  PASS: name() and generate() of the simulations; ALL OK"
