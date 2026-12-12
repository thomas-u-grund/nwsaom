* nwsaom multinet counterpart of dev/saom_mn2m_miss.R (same data dev/saom_mnx_*.csv; "." = missing). Environment variables: CASE (bf, bs, fs: first letter = network 1, b = two-mode, f = directed one-mode, s = non-directed one-mode),
* FEAT (miss | comp | struct), MODE (targets | est), NSEEDS (default 3).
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
set linesize 200
* PLUGFILE: a plugin file (without the extension) to use instead of the one of lib/plugins (a local build)
local __pf : env PLUGFILE
if `"`__pf'"' != "" mata: __nwsaom_saom_plugin = `"`__pf'"'
global NWSAOM_TRACE 5
foreach v in CASE FEAT MODE NSEEDS OPTS EFFB {
	local __e : environment `v'
	global `v' "`__e'"
}
if "$CASE" == "" global CASE bf
if "$FEAT" == "" global FEAT miss
if "$MODE" == "" global MODE targets
if "$NSEEDS" == "" global NSEEDS 3
nwclear
clear
local c1 = substr("$CASE", 1, 1)
local c2 = substr("$CASE", 2, 1)
forvalues s = 1/2 {
	local c`s'u = upper("`c`s''")
	forvalues w = 1/3 {
		import delimited using "dev/saom_mnx_`c`s'u'`w'.csv", clear varnames(nonames) numericcols(_all)
		mkmat v*, matrix(__m`s'_`w')
		if !inlist("$FEAT", "miss", "missstruct") mata: st_matrix("__m`s'_`w'", editmissing(st_matrix("__m`s'_`w'"), 0))
	}
}
clear
forvalues s = 1/2 {
	forvalues w = 1/3 {
		if "`c`s''" == "b" nwset, mat(__m`s'_`w') bipartite name(n`s'_`w') nooutput
		else if "`c`s''" == "s" nwset, mat(__m`s'_`w') undirected name(n`s'_`w') nooutput
		else nwset, mat(__m`s'_`w') directed name(n`s'_`w') nooutput
	}
}
local cmd nwsaom multinet, net1(n1_1 n1_2 n1_3) net2(n2_1 n2_2 n2_3)
local e1 = cond("`c1'" == "b", "outdegree indegpop outact", cond("`c1'" == "s", "outdegree", "outdegree reciprocity"))
local e2 = cond("`c2'" == "b", "outdegree indegpop outact", cond("`c2'" == "s", "outdegree", "outdegree reciprocity"))
if "$EFFB" == "density" {
	if "`c1'" == "b" local e1 outdegree
	else local e2 outdegree
}
local cmd `cmd' eff1(`e1') eff2(`e2')
if "`c1'" == "s" local cmd `cmd' sym1
if "`c2'" == "s" local cmd `cmd' sym2
if "$FEAT" == "comp" {
	import delimited using "dev/saom_mnx_comp.csv", clear varnames(nonames)
	rename (v1 v2) (jn lv)
	local __cv : env COMPV
	if "`__cv'" == "L" replace jn = 1
	if "`__cv'" == "J" replace lv = 3
	local cmd `cmd' joinat(jn) leaveat(lv)
}
if "$FEAT" == "pres1" {
	import delimited using "dev/saom_mnx_compint.csv", clear varnames(nonames)
	forvalues w = 1/3 {
		gen byte p`w' = 1
	}
	local cmd `cmd' present(p1 p2 p3)
}
if "$FEAT" == "pres" {
	import delimited using "dev/saom_mnx_compint.csv", clear varnames(nonames)
	forvalues w = 1/3 {
		gen byte p`w' = (ceil(v1) <= `w') & (`w' <= trunc(v2))
	}
	local cmd `cmd' present(p1 p2 p3)
}
local cmd `cmd' $OPTS
if "$MODE" == "targets" local cmd `cmd' fix(_all) k0(10) k3(50)
forvalues sd = 1/$NSEEDS {
	if "$MODE" == "targets" & `sd' > 1 continue
	capture noisily `cmd' seed(`sd')
	if _rc {
		di "NWSAOM $CASE $FEAT ERROR rc=" _rc
		continue
	}
	capture matrix list __nwsaom_tr_rate
	capture matrix list e(tconv)
	capture di "tconvmax " e(tconv_max)
	matrix __tg = e(target)
	mata: st_local("tg", invtokens(strofreal(colsum(st_matrix("__tg")), "%12.4f")))
	di "NWSAOM $CASE $FEAT seed `sd' : targets `tg'"
	matrix __b = e(b)
	matrix __r = e(rates)
	mata: st_local("bs", invtokens(strofreal(st_matrix("__b"), "%9.3f")))
	mata: st_local("rs", invtokens(strofreal((st_matrix("__r")[1,.], st_matrix("__r")[2,.]), "%9.3f")))
	di "NWSAOM $CASE $FEAT seed `sd' : est `bs' | rates(net1, net2) `rs'"
}
