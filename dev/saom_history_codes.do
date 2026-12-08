* Relational history with structural codes 10/11 (docs/HISTORY_EFFECTS.md, "History with structural codes"): nwsaom's
* `history historystatic` on s50 with changing classrooms (cross-class dyads 10) and a few structural ones (11), for the comparison with
* RSiena's X(creation) of the period-start memory matrix (dev/saom_history_codes.R, which also writes the coded waves
* dev/saom_history_codes_w1.csv .. _w3.csv). Output lines "SHISTC <version> lambda <l> <cond|uncond> seed <s> : targets ... est ... se ..."
* (targets: density recip history, summed over the periods; estimates: density recip history rate1 rate2).
* Run from the repository root: NWCORE=... StataBE -e do dev/saom_history_codes.do  (env SEEDS, default "1 2 3"; VERSIONS, default "historystatic")
local nwcore : env NWCORE
if `"`nwcore'"' != "" {
	adopath ++ `"`nwcore'"'
	adopath ++ `"`c(pwd)'"'
	quietly do `"`nwcore'/unw_core.do"'
	quietly do unw_saom.do
}
set linesize 250
nwclear
forvalues w = 1/3 {
	import delimited "dev/saom_history_codes_w`w'.csv", clear varnames(1)
	mkmat v1-v50, matrix(C`w')
	nwset, mat(C`w') directed name(c`w') nooutput
}
local seeds : env SEEDS
if "`seeds'" == "" local seeds "1 2 3"
local versions : env VERSIONS
if "`versions'" == "" local versions "historystatic"
foreach ver of local versions {
	local vo = cond("`ver'" == "dynamic", "", "historystatic")
	foreach lam in 0 1 {
		foreach cm in cond uncond {
			if "`ver'" == "dynamic" & `lam' > 0 & "`cm'" == "cond" continue
			foreach s of local seeds {
				global NWSAOM_TRACE 5
				capture noisily quietly nwsaom, waves(c1 c2 c3) outdegree reciprocity history `vo' historydecay(`lam') seed(`s') `=cond("`cm'" == "uncond", "unconditional", "")'
				global NWSAOM_TRACE
				if _rc {
					di "SHISTC `ver' lambda `lam' `cm' seed `s' : rc " _rc
					continue
				}
				// the targets (the end networks with the dyads that are structural at the start set to their start value, RSiena's
				// replaceNetwork(x_{p+1}, S_p)), summed over the periods
				mata: st_matrix("t", colsum(st_matrix("__nwsaom_tr_target")))
				matrix b = e(b)
				matrix V = e(V)
				matrix r = e(rates)
				local tl ""
				forvalues k = 1/`=colsof(t)' {
					local tl "`tl' `: di %9.4f t[1,`k']'"
				}
				di "SHISTC `ver' lambda `lam' `cm' seed `s' : targets`tl' est " %8.4f b[1,1] " " %8.4f b[1,2] " " %8.4f b[1,3] " " %8.4f r[1,1] " " %8.4f r[1,2] " se " %8.4f sqrt(V[1,1]) " " %8.4f sqrt(V[2,2]) " " %8.4f sqrt(V[3,3]) " tconvmax " %6.3f e(tconv_max)
			}
		}
	}
}
