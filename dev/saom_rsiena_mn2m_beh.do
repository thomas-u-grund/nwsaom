* nwsaom multinet: a two-mode network B (30 actors x 12 events), a one-mode network F and a behavior of the actors, against RSiena (dev/saom_rsiena_mn2m_beh.R, same data).
* Environment: MODE = targets | est (default est), NSEEDS, MODEL = a | b.
cscript
set linesize 255
local nwcore : env NWCORE
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
adopath ++ `"`c(pwd)'/lib/plugins/macos"'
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
}
forvalues w = 1/3 {
	gen double bh`w' = 0
}
mata: md = st_sdata(., "_nwmode"); ia = selectindex(md :== "2"); for (w=1; w<=3; w++) st_store(ia, "bh" + strofreal(w), st_matrix("__bh")[., w])
local mode : environment MODE
local ns : environment NSEEDS
if "`ns'" == "" local ns 2
local model : environment MODEL
local e1 "outdegree indegpop outact behegox"
if "`model'" == "s" local e1 "outdegree behegox"
local e2 "outdegree reciprocity behegox"
local b2 "linear quadratic avalt"
if "`model'" == "n" {
	local e1 "outdegree"
	local e2 "outdegree reciprocity"
	local b2 "linear quadratic"
}
local bx "outdeg"
if "`model'" == "n" local bx ""
if "`model'" == "b" local bx "outdeg popalt"
if "`model'" == "c" local bx "outdeg totpopalt outisolate"
if "`mode'" == "targets" {
	nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) behavior(bh1 bh2 bh3) eff1(`e1') eff2(`e2') beheff1(`bx') beheff2(`b2') k0(10) k3(60) fix(_all) seed(1)
	matrix __tg = e(target)
	mata: st_local("tg", invtokens(strofreal(colsum(st_matrix("__tg")), "%12.4f")))
	di "NWSAOM targets `tg'"
}
else {
	forvalues sd = 1/`ns' {
		nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) behavior(bh1 bh2 bh3) eff1(`e1') eff2(`e2') beheff1(`bx') beheff2(`b2') k0(50) k3(1000) seed(`sd')
	matrix __b = e(b)
	mata: st_local("bb", invtokens(strofreal(st_matrix("__b"), "%9.3f")))
	matrix __r = e(rates)
	mata: st_local("rr", invtokens(strofreal(vec(st_matrix("__r")[1..3,.])', "%9.3f")))
	di "NWSAOM seed `sd' est `bb' rates `rr'"
	}
}
