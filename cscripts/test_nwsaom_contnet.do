cscript

* nwsaom continuous: the network effects of the continuous behavior as the covariate (effects(netbeh:name), RSiena's "continuous dependent variable" effects of the network).
* Data and reference: dev/saom_continuous_net.R (RSiena 1.6.14, siena07 targets of every effect on its own beside density and reciprocity, and two fits of five seeds).
* 1. the observed statistics (summed over the two periods) equal RSiena's targets for 36 effects, on the continuous z and on z rounded to halves (ties for the same/hom effects)
* 2. the effects that siena07 cannot evaluate with a continuous variable (or returns 0 for) are refused
* 3. two estimations agree with the mean of five siena07 runs within Monte Carlo error (coefficients and standard errors)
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
	import delimited "dev/saom_cont_w1.csv", clear
	nwset v1-v30, name(w1) directed
	import delimited "dev/saom_cont_w2.csv", clear
	nwset v1-v30, name(w2) directed
	import delimited "dev/saom_cont_w3.csv", clear
	nwset v1-v30, name(w3) directed
}

local eff "altsqx altlthresholdx altrthresholdx egosqx egolthresholdx egorthresholdx degabsdiffx degposdiffx degnegdiffx diffx absdiffx diffsqx egodiffx althigheregox higher egoplusaltsqx simrecipx simxtranstrip samex unequalx samexrecip samexoutact diffxoutact crossxoutact homxoutact altxoutact samexreciact diffxreciact transtripx homxtranstrip jumpxtranstrip homxtransrectrip samexcycle4 sameinxcycle4 egoxaltx egoxaltxrecip"
local rz "265.2526601 185 196 258.1365142 197 184 419 419 0 34.19081927 311.4333848 441.253872 -217.0688631 23 179 523.3891743 7.210047907 35.37465506 0 381 0 0 2785 0 381 251.9740766 0 691 31.76595256 0 0 0 0 0 41.06765113 11.43865955"
local rzr "285.99 99 282 274.8733333 104 277 402 402 0 35.5 313.5 483.25 -236.0666667 9 186 560.8633333 6.649297573 34.12873563 94 287 26 280 1595 455 883 272.0277778 216 475 35.7 74 107 21 230 191 38.80666667 10.33111111"
local ne : word count `eff'
assert `ne' == 36
local nb ""
foreach e of local eff {
	local nb "`nb' netbeh:`e'"
}
local t0 "0 0"
forvalues k = 1/`ne' {
	local t0 "`t0' 0"
}
local t0 "`t0' -1 1"

* 1. observed statistics
foreach d in z zr {
	quietly import delimited "dev/saom_cont_`d'.csv", clear
	nwsaom continuous, net(w1 w2 w3) z(z1 z2 z3) effects(outdegree reciprocity `nb') theta0(`t0') fix(_all) seed(2) k3(10)
	matrix T = e(target)
	matrix S = T[1, 1..colsof(T)] + T[2, 1..colsof(T)]
	assert abs(S[1, 1] - 381) < 1e-6 & abs(S[1, 2] - 44) < 1e-6
	if "`d'" == "z" local rr "`rz'"
	else local rr "`rzr'"
	local nbad 0
	forvalues k = 1/`ne' {
		local want : word `k' of `rr'
		local got = S[1, 2 + `k']
		local name : word `k' of `eff'
		if abs(`got' - `want') > 1e-5 * max(1, abs(`want')) {
			di as error "`d': `name' statistic `got', RSiena `want'"
			local nbad = `nbad' + 1
		}
	}
	assert `nbad' == 0
	di "PASS `d': the observed statistics of 36 effects equal RSiena's targets"
}

* 1b. sameXTransTrip, diffXTransTrip, sameXTransRecTrip, diffXTransRecTrip (RSiena truncates the difference of the centred values to an int: values less than 1 apart
*     count as equal) and IndTies (the ego itself is not counted): siena07 targets, dev/saom_continuous_net.R (ONLY=...)
local tq "samextranstrip diffxtranstrip samextransrectrip diffxtransrectrip indties"
local tn ""
foreach e of local tq {
	local tn "`tn' netbeh:`e'"
}
foreach d in z zr {
	quietly import delimited "dev/saom_cont_`d'.csv", clear
	nwsaom continuous, net(w1 w2 w3) z(z1 z2 z3) effects(outdegree reciprocity `tn') theta0(0 0 0 0 0 0 0 -1 1) fix(_all) seed(2) k3(10)
	matrix T = e(target)
	matrix S = T[1, 1..colsof(T)] + T[2, 1..colsof(T)]
	if "`d'" == "z" local rr "403 173 113 50 -28.37935"
	else local rr "362 214 104 59 -23.13333"
	forvalues k = 1/5 {
		local want : word `k' of `rr'
		assert abs(S[1, 2 + `k'] - `want') < 1e-4 * max(1, abs(`want'))
	}
	di "PASS `d': sameXTransTrip diffXTransTrip sameXTransRecTrip diffXTransRecTrip IndTies equal RSiena's targets"
}

* 2. refusals
quietly import delimited "dev/saom_cont_z.csv", clear
foreach e in outxmore inpopx outpopx inactx outactx samexinpop diffxinpop altdist2 totdist2 simdist2 simegodist2 sameegodist2 altindist2 totindist2 simegoindist2 sameegoindist2 ///
	avgroupegox totgroupegox homxoutact2 nosuch {
	capture nwsaom continuous, net(w1 w2 w3) z(z1 z2 z3) effects(outdegree reciprocity netbeh:`e') k3(10)
	assert _rc == 198
}
di "PASS effects that siena07 cannot evaluate, and effects not reproduced, are refused"

* 3. estimation (Monte Carlo): RSiena 1.6.14, mean of five seeds
nwsaom continuous, net(w1 w2 w3) z(z1 z2 z3) effects(outdegree reciprocity netbeh:egosqx netbeh:absdiffx) zeffects(avalt) seed(21)
matrix b = e(b)
matrix V = e(V)
* R: outdegree 0.932 (se 0.404), reciprocity 0.395 (0.262), egoSqX -0.337 (0.250), absDiffX -0.308 (0.237), feedback -1.657, avAlt 2.19
assert abs(b[1, 1] - 0.932) < 0.45 & abs(b[1, 2] - 0.395) < 0.3 & abs(b[1, 3] + 0.337) < 0.3 & abs(b[1, 4] + 0.308) < 0.3
assert abs(b[1, 5] + 1.657) < 0.5 & abs(b[1, 7] - 2.19) < 1.5
assert abs(sqrt(V[1, 1]) - 0.404) < 0.15 & abs(sqrt(V[3, 3]) - 0.250) < 0.1 & abs(sqrt(V[4, 4]) - 0.237) < 0.1
assert e(tconv_max) < 0.25
di "PASS estimation of egosqx absdiffx: coefficients and standard errors equal RSiena's within Monte Carlo error"
nwsaom continuous, net(w1 w2 w3) z(z1 z2 z3) effects(outdegree reciprocity netbeh:egoxaltx netbeh:altxoutact) zeffects(avalt) seed(31)
matrix b = e(b)
matrix V = e(V)
* R: outdegree 0.331 (0.194), reciprocity 0.424 (0.265), altXOutAct -0.056 (0.061), egoXaltX 0.421 (0.251), feedback -1.720, avAlt 2.38
assert abs(b[1, 1] - 0.331) < 0.25 & abs(b[1, 2] - 0.424) < 0.3 & abs(b[1, 3] - 0.421) < 0.3 & abs(b[1, 4] + 0.056) < 0.12
assert abs(b[1, 5] + 1.72) < 0.5
assert abs(sqrt(V[3, 3]) - 0.251) < 0.1 & abs(sqrt(V[4, 4]) - 0.061) < 0.03
assert e(tconv_max) < 0.25
di "PASS estimation of egoxaltx altxoutact: coefficients and standard errors equal RSiena's within Monte Carlo error"

* 4. GMoM with the continuous behavior as the covariate (RSiena egoX_gmm and simX_gmm; dev/saom_gmm_cont.R, output dev/saom_gmm_cont_R.out)
*    targets (summed over the periods) 44.9325 and 28.1366; RSiena's own convergence is poor here (max t ratio 34), the estimates are the means of five seeds:
*    rates 1.424 2.033, outdegree 0.287 (sd 0.06), reciprocity 0.488 (0.08), feedback -1.463 (0.40), intercept 1.853 (0.91)
quietly import delimited "dev/saom_cont_z.csv", clear
nwsaom continuous, net(w1 w2 w3) z(z1 z2 z3) effects(outdegree reciprocity) gmm(egox:behavior simx:behavior) seed(101)
matrix T = e(target)
assert colsof(T) == 6 & abs(T[1, 3] + T[2, 3] - 44.9325) < 1e-3 & abs(T[1, 4] + T[2, 4] - 28.1366) < 1e-3
assert "`e(gmm)'" == "egox:behavior simx:behavior" & colsof(e(b)) == 4
di "PASS gmm() of a continuous behavior: the observed statistics equal RSiena's targets"
matrix b = e(b)
matrix R = e(rates)
assert abs(b[1, 1] - 0.287) < 0.6 & abs(b[1, 2] - 0.488) < 0.6 & abs(b[1, 3] + 1.463) < 1.5 & abs(b[1, 4] - 1.853) < 2.5
assert abs(R[1, 1] - 1.424) < 0.6 & abs(R[1, 2] - 2.033) < 0.8
di "PASS gmm() of a continuous behavior: estimates agree with the means of five siena07 seeds within RSiena's own Monte Carlo spread"
capture noisily nwsaom continuous, net(w1 w2 w3) z(z1 z2 z3) effects(outdegree reciprocity) gmm(newrecip) k3(10)
assert _rc == 198
capture noisily nwsaom continuous, net(w1 w2 w3) z(z1 z2 z3) effects(outdegree reciprocity) gmm(egox:behavior) theta0(0 0 0 0) k3(10)
assert _rc == 198
di "PASS refusals of gmm() with a continuous behavior"

* 5. zeffects(wiener): RSiena's onePeriodSde (two waves, Wiener parameter g estimated, scale parameter fixed at 1); dev/saom_wiener.R, output dev/saom_wiener_R.out
*    RSiena targets 168 (outdegree), 26 (reciprocity, pairs counted twice), 23.9122 (feedback), 13.6485 (intercept), 8.1833 (wiener = scale statistic);
*    mean of five seeds: outdegree 0.440 (se 0.326), reciprocity -0.063 (0.470), wiener 0.496 (0.081), feedback -0.209 (0.114), intercept 0.276 (0.103), rate 1.400
nwsaom continuous, net(w1 w2) z(z1 z2) effects(outdegree reciprocity) zeffects(wiener) seed(101)
matrix T = e(target)
assert colsof(T) == 5 & abs(T[1, 1] - 168) < 1e-6 & abs(T[1, 3] - 23.9122) < 1e-3 & abs(T[1, 4] - 13.6485) < 1e-3 & abs(T[1, 5] - 8.1833) < 1e-3
di "PASS zeffects(wiener): the observed statistics equal RSiena's targets"
matrix b = e(b)
matrix R = e(rates)
assert abs(b[1, 1] - 0.440) < 0.2 & abs(b[1, 2] + 0.063) < 0.1 & abs(b[1, 3] + 0.209) < 0.08 & abs(b[1, 4] - 0.276) < 0.08 & abs(b[1, 5] - 0.496) < 0.08
assert abs(R[1, 1] - 1.400) < 0.3 & R[2, 1] == 1
di "PASS zeffects(wiener): estimates agree with the mean of five siena07 runs (rate and scale parameter: 1)"
capture noisily nwsaom continuous, net(w1 w2 w3) z(z1 z2 z3) effects(outdegree reciprocity) zeffects(wiener) k3(10)
assert _rc == 198
di "PASS zeffects(wiener) needs exactly two waves"
