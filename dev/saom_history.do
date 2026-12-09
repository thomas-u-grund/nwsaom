* Relational history (docs/HISTORY_EFFECTS.md): nwsaom's `history historystatic` on s50 (three waves) for the comparison with RSiena's
* X(creation) of the period-start memory matrix (dev/saom_history.R), and the static and dynamic versions side by side.
* Output lines "SHIST <version> lambda <l> <cond|uncond> seed <s> : targets ... est ... se ..." (estimates: density recip history rate1 rate2).
* Run from the repository root: NWCORE=... StataBE -e do dev/saom_history.do  (env SEEDS, default "1 2 3")
local nwcore : env NWCORE
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
quietly do `"`nwcore'/unw_core.do"'
quietly do unw_saom.do
set linesize 250
nwclear
forvalues w = 1/3 {
	import delimited "dev/saom_rsiena_netendow_w`w'.csv", clear varnames(1)
	mkmat v1-v50, matrix(W`w')
	nwset, mat(W`w') directed name(s`w') nooutput
}
local seeds : env SEEDS
if "`seeds'" == "" local seeds "1 2 3"
foreach ver in historystatic dynamic {
	local vo = cond("`ver'" == "dynamic", "", "historystatic")
	foreach lam in 0 1 {
		foreach cm in cond uncond {
			if "`ver'" == "dynamic" & `lam' > 0 & "`cm'" == "cond" continue
			foreach s of local seeds {
				capture noisily quietly nwsaom, waves(s1 s2 s3) outdegree reciprocity history `vo' historydecay(`lam') seed(`s') `=cond("`cm'" == "uncond", "unconditional", "")'
				if _rc {
					di "SHIST `ver' lambda `lam' `cm' seed `s' : rc " _rc
					continue
				}
				// the targets (summed over the periods): the model's statistics of the end network of each period, the history term's
				// from the plugin (NETSTAT) with that period's memory matrix
				mata: __t = J(1, 3, 0)
				mata: for (pd=1; pd<=2; pd++) { SaomTVSync(__nwsaom_last_M, pd); __t = __t + __nwsaom_last_M.full_statistic(*__nwsaom_last_Gwaves[pd+1]); }
				mata: st_matrix("t", __t)
				matrix b = e(b)
				matrix V = e(V)
				matrix r = e(rates)
				local tl ""
				forvalues k = 1/`=colsof(t)' {
					local tl "`tl' `: di %9.4f t[1,`k']'"
				}
				di "SHIST `ver' lambda `lam' `cm' seed `s' : targets`tl' est " %8.4f b[1,1] " " %8.4f b[1,2] " " %8.4f b[1,3] " " %8.4f r[1,1] " " %8.4f r[1,2] " se " %8.4f sqrt(V[1,1]) " " %8.4f sqrt(V[2,2]) " " %8.4f sqrt(V[3,3]) " tconvmax " %6.3f e(tconv_max)
			}
		}
	}
}
