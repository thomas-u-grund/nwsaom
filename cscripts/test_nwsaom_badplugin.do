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
do unw_saom.do

* A plugin file that exists but cannot be loaded (on Linux: built against a newer C library than the system has) must not be
* reported as "plugin too old for this model": the fit falls back to Mata and e(engine_why) / the warning name the load failure.
* Simulated here with a text file in place of the plugin (the hook __nwsaom_saom_plugin of SaomNativePluginPath()).

nwwebuse glasgow, nwclear
tempfile bad lg
local badf `"`bad'.plugin"'
file open fh using `"`badf'"', write text replace
file write fh "this is not a plugin" _n
file close fh
mata: __nwsaom_saom_plugin = st_local("badf")

set linesize 250
log using `lg', text replace name(wl)
nwsaom, wave1(glasgow1) wave2(glasgow2) outdegree reciprocity k3(20) seed(1)
log close wl
assert "`e(engine)'" == "mata"
assert strpos(`"`e(engine_why)'"', "could not be loaded") > 0
assert strpos(`"`e(engine_why)'"', "too old") == 0
mata: st_numscalar("nW", sum(strpos(cat(st_local("lg")), "cannot be loaded on this computer") :> 0))
assert scalar(nW) == 1
mata: st_numscalar("nO", sum(strpos(cat(st_local("lg")), "older than this model needs") :> 0))
assert scalar(nO) == 0
mata: st_numscalar("nB", sum(strpos(cat(st_local("lg")), "nwinstall, buildplugin(nwsaom)") :> 0))
assert scalar(nB) >= 1
mata: st_numscalar("nU", sum(strpos(cat(st_local("lg")), "nwcommands.org/nwsaom/install") :> 0))
assert scalar(nU) >= 1
mata: st_numscalar("nM", sum(strpos(cat(st_local("lg")), "Mata fallback") :> 0))
assert scalar(nM) >= 1
mata: st_numscalar("nD", sum(strpos(cat(st_local("lg")), "dlopen") :> 0))
assert scalar(nD) >= 1
di `"engine_why: `e(engine_why)'"'
di "PASS test_nwsaom_badplugin"
