cscript

* RSiena's settings model (createSettings(data, "net")): universal and primary setting steps, one universal and one primary rate per period, and the twelve
* setting-size effects. Reference: dev/saom_settings.R (estimation, RSiena 1.6.14, three seeds, s50 waves 1-2 in dev/saom_settings_w{1,2}.csv) and
* dev/saom_settings_fx.R (all parameters fixed, simulated deviations of the statistics, three seeds of 1,000 runs).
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
quietly {
	import delimited "dev/saom_settings_w1.csv", clear
	nwset v1-v50, name(w1) directed
	import delimited "dev/saom_settings_w2.csv", clear
	nwset v1-v50, name(w2) directed
}

* 1. estimation: universal rate 2.33, primary rate 4.63, density -1.27, reciprocity 1.64 (RSiena, three seeds); Monte Carlo tolerance
local su = 0
local sp = 0
local sd = 0
local sr = 0
foreach s in 1 2 3 {
	quietly nwsaom, wave1(w1) wave2(w2) outdegree reciprocity settings seed(`s')
	matrix b = e(b)
	matrix r = e(rates)
	local su = `su' + r[1, 1]
	local sp = `sp' + r[1, 2]
	local sd = `sd' + b[1, 1]
	local sr = `sr' + b[1, 2]
	assert e(settings) == 1
	assert colsof(r) == 2
}
assert abs(`su'/3 - 2.33) < 0.3
assert abs(`sp'/3 - 4.63) < 0.3
assert abs(`sd'/3 - (-1.27)) < 0.15
assert abs(`sr'/3 - 1.64) < 0.15
di "PASS settings model: rates, density and reciprocity equal RSiena's within Monte Carlo error"

* 2. the setting-size effects: mean simulated deviations of the statistics at fixed parameters (rates 2.3 and 4.6, density -1.27, reciprocity 1.6, the effect
*    at the value in the table), the same as RSiena's; tolerance 0.25 standard deviations. Columns: effect, value, RSiena deviations of universal distance,
*    primary distance, density, reciprocity (in RSiena's units: twice the reciprocated pairs), effect, then their standard deviations.
mata:
SETREF = ( ///
	0.02,  23.405, -1.904, 50.221, 28.490,   0,       15.175, 8.033, 22.382, 14.159,  0     \ ///
	0.08,  23.384, -3.102, 52.935, 30.434,   0,       13.979, 7.931, 20.292, 13.324,  0     \ ///
	0.15,  33.905, -4.247, 74.469, 42.736,   0,       15.222, 7.917, 20.275, 13.686,  0     \ ///
	0.3,    2.110, -0.590,  3.962,  1.506,   0,       10.903, 7.459, 15.137, 10.842,  0     \ ///
	0.02,  16.645, -1.617, 35.811, 20.233,   0,       14.244, 7.877, 21.750, 14.064,  0     \ ///
	0.08,  19.316, -2.655, 44.306, 25.545,   0,       14.089, 7.781, 19.992, 12.980,  0     \ ///
	0.15,  29.229, -3.819, 65.007, 37.281,   0,       15.004, 8.097, 20.842, 13.548,  0     \ ///
	0.02,  16.645, -1.617, 35.811, 20.233, -30.865,   14.244, 7.877, 21.750, 14.064, 18.774 \ ///
	0.08,  19.316, -2.655, 44.306, 25.545,  -8.087,   14.089, 7.781, 19.992, 12.980,  5.692 \ ///
	0.15,  29.229, -3.819, 65.007, 37.281,  -8.868,   15.004, 8.097, 20.842, 13.548,  4.282 )

real scalar SaomSetCheck(real scalar r, real matrix SETREF) {
	real rowvector d, ref, sd, dev
	struct SaomNetCtx scalar C
	real matrix Z, S
	pointer(real scalar) scalar ps
	external class SaomModel scalar __nwsaom_last_M
	external pointer(class SaomGraph scalar) rowvector __nwsaom_last_Gwaves
	rmexternal("__nwsaom_settings")
	ps = crexternal("__nwsaom_settings")
	*ps = 1
	C.cond = 0
	SaomNetCtxInit(C, __nwsaom_last_Gwaves, __nwsaom_last_M, J(0,0,0), J(1,0,NULL), J(1,0,0), J(0,1,0), 0, J(0,0,0))
	SaomNetSimMany(C, __nwsaom_last_M, (-1.27, 1.6, SETREF[r,1], 2.3, 4.6), 1000, 0, Z, S)
	rmexternal("__nwsaom_settings")
	d = mean(Z)
	// nwsaom: density, reciprocity (pairs), effect, universal rate, primary rate; RSiena: universal, primary, density, reciprocity (ties), effect
	dev = (d[4], d[5], d[1], 2 * d[2], d[3])
	ref = SETREF[r, 2..6]
	sd = SETREF[r, 7..11]
	printf("effect %g: nwsaom %s | RSiena %s\n", r, invtokens(strofreal(dev, "%7.2f")), invtokens(strofreal(ref, "%7.2f")))
	return(all(abs(dev :- ref) :<= 0.25 :* sd :+ (sd :== 0) :* 0.5))
}
end
local k 0
foreach eff in settingsizeact settingsizeactsqrt settingsizeactlog settingsizeactinv settingoppact settingoppactsqrt settingoppactlog settingoppactd settingoppactsqrtd settingoppactlogd {
	local ++k
	quietly nwsaom, wave1(w1) wave2(w2) outdegree reciprocity settings seed(1) ownx(`eff') k0(10) k3(20)
	mata: st_numscalar("__ok", SaomSetCheck(`k', SETREF))
	assert scalar(__ok) == 1
	di "PASS `eff': simulated deviations equal RSiena's"
}

* 3. the creation versions (settinglogcreationact, settinglogcreationactd) act on tie creations of the primary-setting steps only: with the effect at 0 the
*    simulation equals the model without it, with a positive value it creates more ties. (RSiena 1.6.14 reads the step type of the effect once, at
*    initialisation, so its contribution is always zero there: its estimates of these two effects are 0.)
mata:
real scalar SaomSetCre(real scalar v) {
	struct SaomNetCtx scalar C
	real matrix Z, S
	pointer(real scalar) scalar ps
	external class SaomModel scalar __nwsaom_last_M
	external pointer(class SaomGraph scalar) rowvector __nwsaom_last_Gwaves
	rmexternal("__nwsaom_settings")
	ps = crexternal("__nwsaom_settings")
	*ps = 1
	C.cond = 0
	SaomNetCtxInit(C, __nwsaom_last_Gwaves, __nwsaom_last_M, J(0,0,0), J(1,0,NULL), J(1,0,0), J(0,1,0), 0, J(0,0,0))
	SaomNetSimMany(C, __nwsaom_last_M, (-1.27, 1.6, v, 2.3, 4.6), 600, 0, Z, S)
	rmexternal("__nwsaom_settings")
	return(mean(Z)[1])
}
end
foreach eff in settinglogcreationact settinglogcreationactd {
	quietly nwsaom, wave1(w1) wave2(w2) outdegree reciprocity settings seed(1) ownx(`eff') k0(10) k3(20)
	mata: st_numscalar("__d0", SaomSetCre(0))
	mata: st_numscalar("__d1", SaomSetCre(0.3))
	assert abs(scalar(__d0)) < 5
	assert scalar(__d1) > 25
	di "PASS `eff': acts on the creations of the primary setting"
}

* 4. errors and scope
capture nwsaom, wave1(w1) wave2(w2) outdegree reciprocity ownx(settingsizeact)
assert _rc == 198
di "PASS a setting effect without the option settings is refused"
capture nwsaom, wave1(w1) wave2(w2) outdegree reciprocity settings symmetric
assert _rc == 198
di "PASS settings does not combine with symmetric"
quietly nwsaom, wave1(w1) wave2(w2) outdegree reciprocity settings seed(1)
* estat importance after a settings fit: RSiena's sienaRI on a settings fit (dev/saom_settings_ri.R) treats the model as the ordinary one: sigma 0.4361 (density),
* 0.2125 (reciprocity), R_H 0.0579 at the RSiena estimates -1.266 / 1.633 (the sigma depends on the coefficients only slightly)
estat importance
matrix S = r(sigma)
assert abs(S[1, 1] - 0.4361) < 0.01 & abs(S[2, 1] - 0.2125) < 0.01
assert abs(r(certainty)[1, 1] - 0.0579) < 0.01
di "PASS estat importance after a settings fit equals RSiena's sienaRI (estat gof and estat simulate: test_nwsaom_estatx)"
