* Relational history (history, historydecay(#), historystatic; docs/HISTORY_EFFECTS.md), s50 three waves.
* (1) targets of the plugin's statistic (NETSTAT) equal RSiena's X(creation) targets of the period-start memory matrix (14 at lambda 0,
*     8.4914 at lambda 1; dev/saom_history.R), and the static fit agrees with RSiena's estimate (reference: mean of three seeds, n3 1000);
* (2) dynamic behaviour at fixed parameters (an in-period dissolution starts at age 0.5): in-period dissolved ties come back (smaller distance than the static version), a large decay
*     removes the effect, no history means no difference; the lambda-0 dynamic estimate is close to the static one;
* (3) the settings outside the first version's scope are refused, two waves are not identified;
* (4) historygwesp(#alpha): static = RSiena WXX(creation) for a large alpha, a toy panel by hand, dynamic behaviour;
* (5) historybuild(#tau) and historysimweight(#w): a toy panel by hand, fixed-parameter simulations, the dynamic lambda-1 fit with tau 0.5.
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
nwclear
forvalues w = 1/3 {
	import delimited "dev/saom_rsiena_netendow_w`w'.csv", clear varnames(1)
	mkmat v1-v50, matrix(W`w')
	nwset, mat(W`w') directed name(s`w') nooutput
}
mata:
mata set matastrict off
/* the history target summed over the periods (the plugin's NETSTAT with each period's memory matrix) */
real scalar htarget() {
	external class SaomModel scalar __nwsaom_last_M
	external pointer(class SaomGraph scalar) rowvector __nwsaom_last_Gwaves
	real scalar pd, v
	v = 0
	for (pd=1; pd<=cols(__nwsaom_last_Gwaves)-1; pd++) {
		SaomTVSync(__nwsaom_last_M, pd)
		v = v + __nwsaom_last_M.full_statistic(*__nwsaom_last_Gwaves[pd+1])[3]
	}
	return(v)
}
/* period 2 simulated R times at fixed parameters with the third term as code (760 dynamic, 761 static history; 762 / 763 historygwesp with alpha) and decay lam: mean distance
   from the start and mean history statistic */
real rowvector hsim(real scalar code, real scalar lam, real rowvector theta, real scalar rate, real scalar R, | real scalar alpha, real scalar tau, real scalar w) {
	external class SaomModel scalar __nwsaom_last_M
	external pointer(class SaomGraph scalar) rowvector __nwsaom_last_Gwaves
	pointer(class SaomTermData scalar) scalar pt
	struct SaomNativeConfig scalar cfg
	struct SaomCountedResult scalar cr
	class SaomGraph scalar Gw
	real scalar r, d, st, n
	pt = __nwsaom_last_M.td[3]
	pt->levels[1] = code
	pt->decay = (code >= 762 ? alpha : lam)		// historygwesp (762 dynamic, 763 static): alpha
	n = rows(pt->edgecovpd)
	if (args() < 7) tau = 0
	if (args() < 8) w = 1
	for (d=0; d<cols(pt->edgecovpd)/n; d++) {		// the plugin reads lambda, tau (historybuild) and w (historysimweight) from T_11, T_22, T_33
		pt->edgecovpd[1, d*n + 1] = lam
		pt->edgecovpd[2, d*n + 2] = tau
		pt->edgecovpd[3, d*n + 3] = w
	}
	SaomTVSync(__nwsaom_last_M, 2)
	cfg = SaomNativeSetup(__nwsaom_last_M)
	d = 0
	st = 0
	rseed(12345)
	for (r=1; r<=R; r++) {
		Gw = SaomGraph()
		SaomCopyGraph(*__nwsaom_last_Gwaves[2], Gw)
		cr = SaomSimulateIntervalNative(Gw, __nwsaom_last_M, cfg, theta, rate, 1, 0)
		d = d + SaomCountDiffering(*__nwsaom_last_Gwaves[2], Gw)
		st = st + cr.stat[3]
	}
	return((d/R, st/R))
}
end

* (1) static = RSiena (conditional; RSiena 1.6.14 history: 2.343 at lambda 0, 3.846 at lambda 1, SE 0.42 / 0.70)
nwsaom, waves(s1 s2 s3) outdegree reciprocity history historystatic seed(1)
assert "`e(engine)'" == "native"
assert e(conditional) == 1
mata: st_numscalar("__ht", htarget())
assert reldif(scalar(__ht), 14) < 1e-10
assert abs(_b[history] - 2.343) < 0.25
local b_static0 = _b[history]
nwsaom, waves(s1 s2 s3) outdegree reciprocity history historystatic historydecay(1) seed(1)
mata: st_numscalar("__ht", htarget())
assert reldif(scalar(__ht), 8.49139) < 1e-5
assert abs(_b[history] - 3.846) < 0.4
local b_static1 = _b[history]

* (2) dynamic behaviour at fixed parameters (period 2, 400 simulations each)
mata: st_matrix("__hs0", hsim(761, 0, (-2.4, 2.8, 4), 6, 400))
mata: st_matrix("__hd0", hsim(760, 0, (-2.4, 2.8, 4), 6, 400))
mata: st_matrix("__hd50", hsim(760, 50, (-2.4, 2.8, 4), 6, 400))
mata: st_matrix("__hn", hsim(760, 0, (-2.4, 2.8, 0), 6, 400))
mata: st_matrix("__hsn", hsim(761, 0, (-2.4, 2.8, 0), 6, 400))
matrix list __hs0
matrix list __hd0
matrix list __hd50
matrix list __hn
* (a) dissolved ties are re-created within the period: the dynamic distance is clearly smaller than the static one
assert __hd0[1,1] < __hs0[1,1] - 10
* (b) a large decay removes the effect: the distance is that of the model without history (within simulation error)
assert abs(__hd50[1,1] - __hn[1,1]) < 4
* without history the two versions are the same model (same random numbers)
assert reldif(__hn[1,1], __hsn[1,1]) < 1e-12
* (c) lambda 0: the dynamic estimate is close to the static one (they differ only by the in-period history)
nwsaom, waves(s1 s2 s3) outdegree reciprocity history seed(1)
assert abs(_b[history] - `b_static0') < 0.4
* postestimation simulates each period with its own memory; ml and bayes do not cover the effect
estat gof
estat simulate
capture noisily nwsaom bayes, nprewarm(2) nwarm(2) nmain(3)
assert _rc == 198
* a decay > 0 with the dynamic version needs the time within the period: unconditional estimation. A tie dissolved in the period starts
* at age 0.5 (as an observed ending), which keeps the fit stable: converged on s50 with history about 6.0 (seeds 1-3: 5.98 6.00 6.05, SE 1.0)
nwsaom, waves(s1 s2 s3) outdegree reciprocity history historydecay(1) seed(1)
assert e(conditional) == 0
assert e(tconv_max) < 0.25
assert abs(_b[history] - 6.0) < 1

* (4) historygwesp(#alpha): GWESP over the 2-paths i -M-> h -x-> j of the memory network M ("my ex's friends").
* (a) static with a large alpha (linear weight) = RSiena WXX(creation) of the start-of-period memory matrix: targets 13 (lambda 0) and
*     7.8849 (lambda 1); RSiena 1.6.14 (dev/saom_historygwesp.R, three seeds, n3 1000): 1.809 and 2.956, SE 0.46 / 0.73
nwsaom, waves(s1 s2 s3) outdegree reciprocity historygwesp(20) historystatic seed(1)
mata: st_numscalar("__ht", htarget())
assert reldif(scalar(__ht), 13) < 1e-7		// alpha 20: exp(20) (1 - (1 - exp(-20))^w) = w - O(w^2 exp(-20))
assert abs(_b[historygwesp] - 1.809) < 0.25
nwsaom, waves(s1 s2 s3) outdegree reciprocity historygwesp(20) historystatic historydecay(1) seed(1)
mata: st_numscalar("__ht", htarget())
assert reldif(scalar(__ht), 7.8849) < 1e-4
assert abs(_b[historygwesp] - 2.956) < 0.4
* (c) dynamic behaviour at fixed parameters (alpha 2): a tie i->h dissolved in the period makes the ties to h's out-neighbours attractive,
*     so the dynamic version changes more ties than the static one (more memory paths; with history it is the reverse, there the dissolved
*     tie itself comes back), a large decay removes
*     the effect (identical to the model without it: the memory is at most exp(-25)), without the effect both versions are the same model
mata: st_matrix("__gs", hsim(763, 0, (-2.4, 2.8, 3), 6, 400, 2))
mata: st_matrix("__gd", hsim(762, 0, (-2.4, 2.8, 3), 6, 400, 2))
mata: st_matrix("__gd50", hsim(762, 50, (-2.4, 2.8, 3), 6, 400, 2))
mata: st_matrix("__gn", hsim(762, 0, (-2.4, 2.8, 0), 6, 400, 2))
mata: st_matrix("__gsn", hsim(763, 0, (-2.4, 2.8, 0), 6, 400, 2))
matrix list __gs
matrix list __gd
matrix list __gd50
matrix list __gn
assert __gd[1,1] > __gs[1,1] + 5
assert reldif(__gd50[1,1], __gn[1,1]) < 1e-12
assert reldif(__gn[1,1], __gsn[1,1]) < 1e-12
* dynamic fit (lambda 0), and history together with historygwesp (one memory network)
nwsaom, waves(s1 s2 s3) outdegree reciprocity historygwesp(2) seed(1)
assert e(tconv_max) < 0.25
* (the terms share the memory but are separate terms: history's target is again 14; s50 seed 1: history 2.09, historygwesp 1.56)
nwsaom, waves(s1 s2 s3) outdegree reciprocity history historygwesp(2) historystatic seed(1)
assert colsof(e(b)) == 4
assert e(tconv_max) < 0.25
mata: st_numscalar("__ok", __nwsaom_last_M.names[3] == "nat_history" & __nwsaom_last_M.names[4] == "nat_historygwesp")
assert scalar(__ok) == 1
mata: st_numscalar("__ht", htarget())
assert reldif(scalar(__ht), 14) < 1e-10
assert abs(_b[history] - 2.09) < 0.4
capture noisily nwsaom, waves(s1 s2 s3) outdegree reciprocity historygwesp(0)
assert _rc == 198
* (b) toy panel (six actors), period 2: 1->2 and 1->3 ended at wave 1 (memory exp(-lambda/2) each), 2->4 and 3->4 present; created 1->4
*     has two memory 2-paths, w = 2 exp(-lambda/2), value exp(alpha) (1 - (1 - exp(-alpha))^w); created 5->2 and 4->6 have none (5->1 x
*     M_12 is the wrong direction). The target equals the hand value, and so does the change statistic of 1->4 in the end network.
preserve
nwclear
matrix A1 = J(6, 6, 0)
matrix A1[1,2] = 1
matrix A1[1,3] = 1
matrix A1[6,4] = 1
matrix A2 = J(6, 6, 0)
matrix A2[2,4] = 1
matrix A2[3,4] = 1
matrix A2[5,1] = 1
matrix A2[6,5] = 1
matrix A3 = A2
matrix A3[1,4] = 1
matrix A3[5,2] = 1
matrix A3[4,6] = 1
forvalues w = 1/3 {
	nwset, mat(A`w') directed name(t`w') nooutput
}
foreach lam in 0 1 {
	foreach a in 0.5 2 {
		* the toy panel cannot be estimated; the term is registered before the estimation stops
		capture nwsaom, waves(t1 t2 t3) outdegree historygwesp(`a') historystatic historydecay(`lam') seed(1) k3(10)
		mata: __t = 0
		mata: for (pd=1; pd<=2; pd++) { SaomTVSync(__nwsaom_last_M, pd); __t = __t + __nwsaom_last_M.full_statistic(*__nwsaom_last_Gwaves[pd+1])[2]; }
		mata: __G = SaomGraph(); SaomCopyGraph(*__nwsaom_last_Gwaves[3], __G); __G.toggle(1, 4)
		mata: __c = __nwsaom_last_M.full_statistic(*__nwsaom_last_Gwaves[3])[2] - __nwsaom_last_M.full_statistic(__G)[2]
		mata: __h = exp(`a') * (1 - (1 - exp(-`a'))^(2 * exp(-`lam' * 0.5)))
		mata: printf("toy lambda %g alpha %g: target %9.6f change %9.6f hand %9.6f\n", `lam', `a', __t, __c, __h)
		mata: st_numscalar("__ok", reldif(__t, __h) < 1e-12 & reldif(__c, __h) < 1e-12)
		assert scalar(__ok) == 1
	}
}
restore
forvalues w = 1/3 {
	nwset, mat(W`w') directed name(s`w') nooutput
}

* (5) duration weight historybuild(#tau): memory B(d) exp(-lambda age), B(d) = 1 - exp(-d/tau), d = length of the last episode
*     (observed run of waves k..L: L - k + 1); historysimweight(#w) multiplies the memory of episodes that end in the simulation.
*     tau 0 and w 1 (the defaults) are the model above: every number of (1) - (4) is unchanged.
* (5a) toy panel (six actors, four waves): 1->2 at waves 1-2, 1->3 at wave 2, 1->4 at wave 1, 5->6 at wave 1 and 3; all of 1->2, 1->3,
*      1->4 come back at wave 4, 5->6 at wave 3. Target (B(2) + 2 B(1)) exp(-lambda/2) + B(1) exp(-3 lambda/2), static and dynamic.
preserve
nwclear
matrix A1 = J(6, 6, 0)
matrix A1[1,2] = 1
matrix A1[1,4] = 1
matrix A1[5,6] = 1
matrix A2 = J(6, 6, 0)
matrix A2[1,2] = 1
matrix A2[1,3] = 1
matrix A3 = J(6, 6, 0)
matrix A3[5,6] = 1
matrix A4 = J(6, 6, 0)
matrix A4[1,2] = 1
matrix A4[1,3] = 1
matrix A4[1,4] = 1
forvalues w = 1/4 {
	nwset, mat(A`w') directed name(t`w') nooutput
}
foreach st in historystatic "" {
	foreach lam in 0 1 {
		foreach tau in 0.5 2 {
			capture nwsaom, waves(t1 t2 t3 t4) outdegree history `st' historydecay(`lam') historybuild(`tau') seed(1) k3(10)
			mata: __t = 0
			mata: for (pd=1; pd<=3; pd++) { SaomTVSync(__nwsaom_last_M, pd); __t = __t + __nwsaom_last_M.full_statistic(*__nwsaom_last_Gwaves[pd+1])[2]; }
			mata: __B = (1 - exp(-2/`tau'), 1 - exp(-1/`tau'))
			mata: __h = (__B[1] + 2 * __B[2]) * exp(-0.5 * `lam') + __B[2] * exp(-1.5 * `lam')
			mata: printf("toy5 %s lambda %g tau %g: target %9.6f hand %9.6f\n", "`st'", `lam', `tau', __t, __h)
			mata: st_numscalar("__ok", reldif(__t, __h) < 1e-12)
			assert scalar(__ok) == 1
		}
	}
}
restore
forvalues w = 1/3 {
	nwset, mat(W`w') directed name(s`w') nooutput
}
* (5b) fixed parameters (lambda 0, history 4, period 2, 400 simulations): the in-period re-creation (static minus dynamic distance, 24.5 with
*      tau 0) shrinks as tau grows (short in-period episodes leave little memory: 3.0 with tau 10). historysimweight(w): the dynamic memory
*      is w x live + (1 - w) x period-start, so w = 0 is the static version exactly (same random numbers), at lambda 0 and 1
nwsaom, waves(s1 s2 s3) outdegree reciprocity history historystatic seed(1) k3(50)
mata: st_matrix("__b0", (hsim(761, 0, (-2.4, 2.8, 4), 6, 400, ., 0, 1), hsim(760, 0, (-2.4, 2.8, 4), 6, 400, ., 0, 1)))
mata: st_matrix("__b10", (hsim(761, 0, (-2.4, 2.8, 4), 6, 400, ., 10, 1), hsim(760, 0, (-2.4, 2.8, 4), 6, 400, ., 10, 1)))
mata: st_matrix("__w0", hsim(760, 0, (-2.4, 2.8, 4), 6, 400, ., 0, 0))
mata: st_matrix("__w01", (hsim(761, 1, (-2.4, 2.8, 4), 6, 400, ., 0, 1), hsim(760, 1, (-2.4, 2.8, 4), 6, 400, ., 0, 0)))
matrix list __b0
matrix list __b10
matrix list __w0
matrix list __w01
assert __b0[1,1] - __b0[1,3] > 20
assert __b10[1,1] - __b10[1,3] < 6
assert reldif(__w0[1,1], __b0[1,1]) < 1e-12 & reldif(__w0[1,2], __b0[1,2]) < 1e-12
assert reldif(__w01[1,1], __w01[1,3]) < 1e-12 & reldif(__w01[1,2], __w01[1,4]) < 1e-12
* the fits with w = 0 are the static fits to the digit (lambda 1 stays conditional with w = 0: no time needed)
nwsaom, waves(s1 s2 s3) outdegree reciprocity history historysimweight(0) seed(1)
assert reldif(_b[history], `b_static0') < 1e-10
nwsaom, waves(s1 s2 s3) outdegree reciprocity history historydecay(1) historysimweight(0) seed(1)
assert e(conditional) == 1
assert reldif(_b[history], `b_static1') < 1e-10
* (5c) the dynamic version with lambda 1 and tau 0.5 converges (s50 seeds 1-3: 7.02 7.05 7.12, SE 1.3)
nwsaom, waves(s1 s2 s3) outdegree reciprocity history historydecay(1) historybuild(0.5) seed(1)
assert e(tconv_max) < 0.25
assert abs(_b[history] - 7.06) < 1
capture noisily nwsaom, waves(s1 s2 s3) outdegree reciprocity history historybuild(-1)
assert _rc == 198
capture noisily nwsaom, waves(s1 s2 s3) outdegree reciprocity history historysimweight(1.5)
assert _rc == 198
capture noisily nwsaom, waves(s1 s2 s3) outdegree reciprocity historybuild(1)
assert _rc == 198

* (3) refusals
capture noisily nwsaom, waves(s1 s2) outdegree reciprocity history
assert _rc == 498
capture noisily nwsaom, wave1(s1) wave2(s2) outdegree reciprocity history
assert _rc == 498
capture noisily nwsaom, waves(s1 s2 s3) outdegree reciprocity historystatic
assert _rc == 198
capture noisily nwsaom, waves(s1 s2 s3) outdegree reciprocity history historydecay(-1)
assert _rc == 198
capture noisily nwsaom, waves(s1 s2 s3) outdegree reciprocity history historydecay(abc)
assert _rc == 198
capture noisily nwsaom, waves(s1 s2 s3) outdegree reciprocity history interact(history#reciprocity)
assert _rc == 198
capture noisily nwsaom, waves(s1 s2 s3) outdegree reciprocity history ml
assert _rc == 198
forvalues w = 1/3 {
	matrix S`w' = W`w' + W`w''
	mata: st_matrix("S`w'", st_matrix("S`w'") :> 0)
	nwset, mat(S`w') undirected name(u`w') nooutput
}
capture noisily nwsaom, waves(u1 u2 u3) outdegree history
assert _rc == 198
gen byte beh1 = mod(_n, 3) + 1
gen byte beh2 = beh1
gen byte beh3 = beh1
capture noisily nwsaom, waves(s1 s2 s3) outdegree reciprocity history behavior(beh1 beh2 beh3) linear
assert _rc == 198
gen byte p1 = 1
gen byte p2 = _n > 1
gen byte p3 = 1
capture noisily nwsaom, waves(s1 s2 s3) outdegree reciprocity history present(p1 p2 p3)
assert _rc == 198
di "PASS history"
