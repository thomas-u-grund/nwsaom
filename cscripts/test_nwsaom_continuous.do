cscript

* RSiena's continuous behavior (sienaDependent(type = "continuous"), the SDE model of Niezink and Snijders): nwsaom continuous.
* Data and reference: dev/saom_continuous.R (RSiena 1.6.14, mean of five seeds), data in dev/saom_cont_*.csv.
* RSiena: network rates 1.410, 2.030; outdegree 0.243, reciprocity 0.379, behsim (simX) 1.940; feedback -1.683, intercept 1.254, avAlt 2.240; scales 0.2275, 0.2386.
* Estimates are Monte Carlo: tolerances stated below.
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
	import delimited "dev/saom_cont_z.csv", clear
}

* 1. at RSiena's estimates the simulated moments equal the observed ones (all convergence ratios small) and the rates are RSiena's
nwsaom continuous, net(w1 w2 w3) z(z1 z2 z3) effects(outdegree reciprocity behsim) zeffects(avalt) seed(2) ///
	theta0(.2428 .3785 1.9401 -1.6827 1.2535 2.2398) fix(_all) k3(1500)
assert e(tconv_max) < 0.2
matrix R = e(rates)
assert abs(R[1, 1] - 1.41) < 0.25 & abs(R[1, 2] - 2.03) < 0.3
assert abs(R[2, 1] - 0.2275) < 0.05 & abs(R[2, 2] - 0.2386) < 0.05
di "PASS fixed at RSiena's estimates: the moment equations hold, rates and scale parameters as RSiena"

* 2. the free estimation
nwsaom continuous, net(w1 w2 w3) z(z1 z2 z3) effects(outdegree reciprocity behsim) zeffects(avalt) seed(3)
matrix b = e(b)
assert abs(b[1, 1] - 0.243) < 0.2
assert abs(b[1, 2] - 0.379) < 0.25
assert abs(b[1, 3] - 1.94) < 0.8
assert abs(b[1, 4] - (-1.683)) < 0.4
assert abs(b[1, 5] - 1.254) < 0.35
assert abs(b[1, 6] - 2.24) < 1.2
assert e(tconv_max) < 0.25
matrix R = e(rates)
assert abs(R[2, 1] - 0.2275) < 0.07 & abs(R[2, 2] - 0.2386) < 0.07
matrix V = e(V)
assert abs(sqrt(V[4, 4]) - 0.60) < 0.25
assert abs(sqrt(V[5, 5]) - 0.40) < 0.2
di "PASS free estimation: coefficients and standard errors equal RSiena's within Monte Carlo error"

* 3. other effects of the continuous behavior run
nwsaom continuous, net(w1 w2 w3) z(z1 z2 z3) effects(outdegree reciprocity) zeffects(indegsqrt outdeg) seed(5) k3(300)
matrix b3 = e(b)
assert b3[1, 5] < .
di "PASS further effects of the continuous behavior"

* 4. error messages
capture nwsaom continuous, net(w1 w2 w3) z(z1 z2) effects(outdegree)
assert _rc == 198
capture nwsaom continuous, net(w1 w2 w3) z(z1 z2 z3) zeffects(nosuch)
assert _rc == 198
capture nwsaom continuous, net(w1 w2 w3) z(z1 z2 z3) theta0(1 2)
assert _rc == 198
di "PASS error messages"

* 5. the interaction of two effects of the behavior (RSiena's contUnspInt; dev/saom_continuous_int.R, mean of five seeds)
* targets avAlt 28.7438, indeg 205.7742, avAlt x indeg 167.4802; density 0.291 (se 0.190), reciprocity 0.468, feedback -1.826 (0.555), intercept 0.131, avAlt 6.36 (4.99), indeg 0.233 (0.166), interaction -0.798 (0.807)
nwsaom continuous, net(w1 w2 w3) z(z1 z2 z3) effects(outdegree reciprocity) zeffects(avalt indeg avalt#indeg) theta0(0 0 -1 1 0 0 0) fix(_all) seed(2) k3(10)
matrix T = e(target)
assert abs(T[1, 5] + T[2, 5] - 28.7438) < 1e-3 & abs(T[1, 6] + T[2, 6] - 205.7742) < 1e-3 & abs(T[1, 7] + T[2, 7] - 167.4802) < 1e-3
nwsaom continuous, net(w1 w2 w3) z(z1 z2 z3) effects(outdegree reciprocity) zeffects(avalt indeg avalt#indeg) seed(41)
matrix b = e(b)
matrix V = e(V)
assert abs(b[1, 1] - 0.291) < 0.3 & abs(b[1, 2] - 0.468) < 0.3 & abs(b[1, 3] + 1.826) < 0.5 & abs(b[1, 6] - 0.233) < 0.2 & abs(b[1, 7] + 0.798) < 1.2
assert abs(sqrt(V[7, 7]) - 0.807) < 0.4 & abs(sqrt(V[3, 3]) - 0.555) < 0.25
assert e(tconv_max) < 0.25
local cn : colnames e(b)
assert "`: word 7 of `cn''" == "cont_avalt_x_indeg"
di "PASS interaction of two effects of the behavior: targets equal RSiena's, estimates agree"
capture nwsaom continuous, net(w1 w2 w3) z(z1 z2 z3) zeffects(avalt avalt#avalt)
assert _rc == 198
capture nwsaom continuous, net(w1 w2 w3) z(z1 z2 z3) zeffects(avalt avalt#indeg)
assert _rc == 198
di "PASS interaction error messages"
