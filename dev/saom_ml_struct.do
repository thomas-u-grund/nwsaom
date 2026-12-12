* nwsaom ml / nwsaom bayes with the codes 10 and 11: runs one variant of dev/saom_ml_struct.R. args: variant seed method(ml|bayes)
args variant seed method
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
	import delimited "dev/saom_ml_struct_`variant'_w`w'.csv", clear varnames(nonames)
	mkmat v1-v50, matrix(W`w')
	nwset, mat(W`w') directed name(s`w') nooutput
}
if "`method'" == "ml" {
	nwsaom, waves(s1 s2 s3) outdegree reciprocity transtrip k3(500) seed(`seed') unconditional ml mloptions(seed(`seed'))
	di "MLRESULT `variant' seed `seed' secs " scalar(__saom_ml_secs)
	matrix list e(b)
	matrix list e(rates_ml)
	matrix V = e(V)
	matrix SE = vecdiag(V)
	forvalues k = 1/`=colsof(SE)' {
		matrix SE[1,`k'] = sqrt(SE[1,`k'])
	}
	matrix list SE
	di "TCONV " e(tconv_max_ml)
}
else {
	nwsaom, waves(s1 s2 s3) outdegree reciprocity transtrip k3(500) seed(`seed') unconditional
	nwsaom bayes, nprewarm(50) nwarm(100) nmain(400) nrunmh(10) seed(`seed')
	matrix list e(b)
}
