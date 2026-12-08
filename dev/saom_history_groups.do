* Relational history with groups() (docs/HISTORY_EFFECTS.md, "History with groups()"): nwsaom's `history historystatic` with groups() on
* s50 cut into three groups (actors 1-15, 16-35, 36-50; dev/saom_groups_w*.csv and dev/saom_groups_actors.csv, as dev/saom_rsiena_groups.R),
* for the comparison with RSiena's sienaGroupCreate() (dev/saom_history_groups.R). Output lines
* "SHISTG <version> lambda <l> <cond|uncond> seed <s> : target <history> est density recip history | rates ... se ..."
* Run from the repository root: NWCORE=... StataBE -e do dev/saom_history_groups.do  (env SEEDS, default "1 2 3"; VERSIONS, default "historystatic")
local nwcore : env NWCORE
if `"`nwcore'"' != "" {
	adopath ++ `"`nwcore'"'
	adopath ++ `"`c(pwd)'"'
	quietly do `"`nwcore'/unw_core.do"'
	quietly do unw_saom.do
}
set linesize 250
nwclear
import delimited "dev/saom_groups_actors.csv", clear
forvalues w = 1/3 {
	preserve
	import delimited "dev/saom_groups_w`w'.csv", clear varnames(nonames)
	mkmat v*, matrix(G`w')
	restore
	nwset, mat(G`w') name(g`w') nooutput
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
				capture noisily quietly nwsaom, waves(g1 g2 g3) groups(group) outdegree reciprocity history `vo' historydecay(`lam') seed(`s') noallowonly `=cond("`cm'" == "uncond", "unconditional", "")'
				if _rc {
					di "SHISTG `ver' lambda `lam' `cm' seed `s' : rc " _rc
					continue
				}
				// the history target: summed over the virtual periods (the other groups' blocks are carried unchanged and add 0)
				mata: __t = 0
				mata: for (pd=1; pd<=cols(__nwsaom_last_Gwaves)-1; pd++) { SaomTVSync(__nwsaom_last_M, pd); __t = __t + __nwsaom_last_M.full_statistic(*__nwsaom_last_Gwaves[pd+1])[3]; }
				mata: st_numscalar("__ht", __t)
				matrix b = e(b)
				matrix V = e(V)
				matrix r = e(rates)
				local rl ""
				forvalues k = 1/`=colsof(r)' {
					local rl "`rl' `: di %7.4f r[1,`k']'"
				}
				di "SHISTG `ver' lambda `lam' `cm' seed `s' : target " %8.4f scalar(__ht) " est " %8.4f b[1,1] " " %8.4f b[1,2] " " %8.4f b[1,3] " rates`rl' se " %8.4f sqrt(V[1,1]) " " %8.4f sqrt(V[2,2]) " " %8.4f sqrt(V[3,3]) " tconvmax " %6.3f e(tconv_max)
			}
		}
	}
}
