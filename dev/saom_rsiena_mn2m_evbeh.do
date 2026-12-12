* nwsaom multinet: a two-mode network B (30 actors x 12 events), a one-mode network F and a behavior of the EVENTS, against RSiena (dev/saom_rsiena_mn2m_evbeh.R, same data).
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
import delimited using "dev/saom_mn2m_eb.csv", clear varnames(nonames)
mkmat v1 v2 v3, matrix(__eb)
* MISS=1 / MISS=2: the same missing ties as dev/saom_rsiena_mn2m_evbeh.R (waves 2 and 3)
if "`: environment MISS'" != "" {
	forvalues w = 2/3 {
		forvalues i = 1/30 {
			forvalues j = 1/12 {
				if "`: environment MISS'" == "1" & mod(7 * `i' + 3 * `j', 40) == 0 matrix __B`w'[`i', `j'] = .
			}
			forvalues j = 1/30 {
				if `i' != `j' & mod(5 * `i' + 11 * `j', 37) == 0 matrix __F`w'[`i', `j'] = .
			}
		}
	}
}
clear
forvalues w = 1/3 {
	nwset, mat(__B`w') bipartite name(nb`w') nooutput
	nwset, mat(__F`w') directed name(nf`w') nooutput
}
forvalues w = 1/3 {
	gen double eb`w' = .
}
* the behavior of the events: values in the rows of the events (mode 1), missing for every actor (mode 2)
mata: md = st_sdata(., "_nwmode"); ie = selectindex(md :== "1"); for (w=1; w<=3; w++) st_store(ie, "eb" + strofreal(w), st_matrix("__eb")[., w])
local mode : environment MODE
local ns : environment NSEEDS
if "`ns'" == "" local ns 3
local model : environment MODEL
local e1 "outdegree behaltx"
if "`model'" == "b" local e1 "outdegree behaltx netbeh:altsqx"
local e2 "outdegree reciprocity"
if "`mode'" == "targets" {
	nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) behavior(eb1 eb2 eb3) eff1(`e1') eff2(`e2') beheff1(linear quadratic) k0(10) k3(60) fix(_all) seed(1)
	matrix __tg = e(target)
	mata: st_local("tg", invtokens(strofreal(colsum(st_matrix("__tg")), "%12.4f")))
	di "NWSAOM targets `tg'"
}
else {
	forvalues sd = 1/`ns' {
		nwsaom multinet, net1(nb1 nb2 nb3) net2(nf1 nf2 nf3) behavior(eb1 eb2 eb3) eff1(`e1') eff2(`e2') beheff1(linear quadratic) k0(50) k3(1000) seed(`sd')
		matrix __b = e(b)
		mata: st_local("bb", invtokens(strofreal(st_matrix("__b"), "%9.3f")))
		matrix __r = e(rates)
		mata: st_local("rr", invtokens(strofreal(vec(st_matrix("__r")[1..3,.])', "%9.3f")))
		di "NWSAOM seed `sd' est `bb' rates `rr'"
	}
}
