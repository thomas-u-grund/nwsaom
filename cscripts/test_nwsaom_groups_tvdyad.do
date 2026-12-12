* groups() together with changing dyadic covariates: tvdyadcov(), tvdyadcovrecip(), tvdyadx() (RSiena: one varDyadCovar in every group's data object).
* Data: dev/saom_groups_tvdyad_*.csv, made by dev/saom_rsiena_groups_tvdyad.R (RSiena 1.6.14): the s50 data in three groups of 15, 20 and 15 actors, one
* 50 x 50 matrix per period (the matrix of wave k, k = 1, 2, is the covariate of every group's period that starts at wave k; only the cells within a group
* are used), with a different mean in every group and period, so a centring by the overall mean differs from RSiena's centring by the mean of each group.
* (1) the observed statistics (summed over all periods of all groups) equal siena07's targets: X -14.81234, XRecip -15.67807, WWX 1002, XWX 127
*     (read through a gmm() term, which makes the fit write the target matrix; the target of the changing covariate is column "dv" of e(b))
* (2) three-seed means of the Method of Moments estimates (unconditional) against the mean of 8 siena07 runs; (3) ml and bayes with groups;
* (4) estat gof / simulate after the fit; (5) a missing matrix, the covariate of a group with unequal waves (gwaves()), a missing cell.
cscript
set linesize 255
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
import delimited "dev/saom_groups_tvdyad_actors.csv", clear
gen double zz = mod(_n, 3)
forvalues w = 1/3 {
	preserve
	import delimited "dev/saom_groups_tvdyad_w`w'.csv", clear varnames(nonames)
	mkmat v*, matrix(G`w')
	restore
	nwset, mat(G`w') name(g`w') nooutput
}
forvalues p = 1/2 {
	preserve
	import delimited "dev/saom_groups_tvdyad_dv`p'.csv", clear varnames(nonames)
	mkmat v*, matrix(DV`p')
	restore
}

* (1) the observed statistics
capture program drop __tchk
program define __tchk
	args opt col refval
	global NWSAOM_TRACE 5
	quietly nwsaom, waves(g1 g2 g3) groups(group) outdegree reciprocity transtrip `opt' gmm(egox:zz) k3(30) k0(10) seed(1) cores(1) noallowonly
	global NWSAOM_TRACE
	mata: st_numscalar("__ht", colsum(st_matrix("__nwsaom_tr_target"))[1, `col'])
	di "target sum " scalar(__ht) " (siena07 " `refval' ")"
	assert reldif(scalar(__ht), `refval') < 1e-4
end
quietly nwsaom, waves(g1 g2 g3) groups(group) outdegree reciprocity transtrip tvdyadcov(DV) k3(30) k0(10) seed(1) cores(1) noallowonly
local cn : colnames e(b)
local c1 : list posof "dyadcov_DV" in cn
__tchk "tvdyadcov(DV)" `c1' -14.81234
display "PASS: tvdyadcov target equals siena07"
quietly nwsaom, waves(g1 g2 g3) groups(group) outdegree reciprocity transtrip tvdyadcovrecip(DV) k3(30) k0(10) seed(1) cores(1) noallowonly
local cn : colnames e(b)
local c1 : list posof "dyadcovrecip_DV" in cn
__tchk "tvdyadcovrecip(DV)" `c1' -15.67807
display "PASS: tvdyadcovrecip target equals siena07"
quietly nwsaom, waves(g1 g2 g3) groups(group) outdegree reciprocity transtrip tvdyadx(wwx:DV) k3(30) k0(10) seed(1) cores(1) noallowonly
local cn : colnames e(b)
local c1 : list posof "nat_wwx_DV" in cn
__tchk "tvdyadx(wwx:DV)" `c1' 1002
display "PASS: tvdyadx wwx target equals siena07"
quietly nwsaom, waves(g1 g2 g3) groups(group) outdegree reciprocity transtrip tvdyadx(xwx:DV) k3(30) k0(10) seed(1) cores(1) noallowonly
local cn : colnames e(b)
local c1 : list posof "nat_xwx_DV" in cn
__tchk "tvdyadx(xwx:DV)" `c1' 127
display "PASS: tvdyadx xwx target equals siena07"

* (2) Method of Moments estimates against siena07 (mean of 8 seeds, n3 2000); nwsaom: mean of 3 seeds. Tolerance 0.2 on effects (the standard errors are 0.15 to 0.4)
capture program drop __emom
program define __emom, rclass
	args opt
	forvalues s = 1/3 {
		quietly nwsaom, waves(g1 g2 g3) groups(group) outdegree reciprocity transtrip `opt' k0(30) k3(1000) seed(`s') cores(1) noallowonly unconditional
		matrix __b = e(b)
		if `s' == 1 matrix __bm = __b
		else matrix __bm = __bm + __b
	}
	matrix __bm = __bm / 3
	return matrix bm = __bm
end
capture program drop __rref
program define __rref, rclass
	args file nm
	frame create __rf
	frame __rf: import delimited "`file'", clear
	frame __rf: summarize theta if name == "`nm'", meanonly
	return scalar mean = r(mean)
	frame drop __rf
end
foreach spec in "tvdyadcov(DV)|dyadcov_DV|X|dv" "tvdyadcovrecip(DV)|dyadcovrecip_DV|XRecip|dv x reciprocity" "tvdyadx(wwx:DV)|nat_wwx_DV|WWX|WW=>X closure of dv" "tvdyadx(xwx:DV)|nat_xwx_DV|XWX|XW=>X closure of dv" {
	tokenize `"`spec'"', parse("|")
	local opt `1'
	local cn `3'
	local ef `5'
	local rn `7'
	__emom `opt'
	matrix B = r(bm)
	local nm : colnames B
	__rref "dev/saom_groups_tvdyad_rsiena_`ef'_cond0.csv" "`rn'"
	local rv = r(mean)
	local k : list posof "`cn'" in nm
	assert `k' > 0
	di "`ef': nwsaom " B[1, `k'] ", siena07 " `rv'
	assert abs(B[1, `k'] - `rv') < 0.2
	foreach t in outdegree reciprocity transtrip {
		local k : list posof "`t'" in nm
		__rref "dev/saom_groups_tvdyad_rsiena_`ef'_cond0.csv" "`=cond("`t'" == "outdegree", "outdegree (density)", cond("`t'" == "reciprocity", "reciprocity", "transitive triplets"))'"
		assert abs(B[1, `k'] - r(mean)) < 0.25
	}
	display "PASS: groups + `opt': Method of Moments estimates agree with siena07"
}

* (3) maximum likelihood and Bayes with groups: siena07 maxlike (mean of 4 seeds): X dv -0.17, outdegree -3.06, reciprocity 2.94, transTrip 0.76
quietly nwsaom, waves(g1 g2 g3) groups(group) outdegree reciprocity transtrip tvdyadcov(DV) k3(300) seed(1) cores(1) noallowonly
nwsaom_ml, n3(1000) seed(2) notable
display "ML: " _b[dyadcov_DV] " " _b[outdegree] " " _b[reciprocity] " " _b[transtrip]
assert inrange(_b[dyadcov_DV], -0.7, 0.3) & inrange(_b[outdegree], -3.9, -2.4) & inrange(_b[reciprocity], 2.0, 3.9) & inrange(_b[transtrip], 0.3, 1.2)
display "PASS: ML with groups and tvdyadcov"
nwsaom bayes, nprewarm(20) nwarm(100) nmain(400) nrunmh(10) seed(5) notable
display "Bayes: " _b[dyadcov_DV] " " _b[outdegree] " " _b[reciprocity] " " _b[transtrip]
assert inrange(_b[dyadcov_DV], -0.7, 0.3) & inrange(_b[outdegree], -3.9, -2.4) & inrange(_b[reciprocity], 2.0, 3.9) & inrange(_b[transtrip], 0.2, 1.3)
display "PASS: Bayes with groups and tvdyadcov"

* (4) postestimation after a fit with groups and a changing dyadic covariate
quietly nwsaom, waves(g1 g2 g3) groups(group) outdegree reciprocity transtrip tvdyadcov(DV) k3(300) seed(1) cores(1) noallowonly unconditional
estat gof, nsim(30) seed(3) group(2) stats(outdegree) maxdeg(5)
estat gof, nsim(30) seed(3) stats(outdegree) maxdeg(5)
estat simulate, nsim(20) seed(3)
display "PASS: estat gof and estat simulate after groups with tvdyadcov"
estat importance, group(2)
display "PASS: estat importance after groups with tvdyadcov"
nwsaom simulate, waves(g1 g2 g3) groups(group) outdegree reciprocity transtrip tvdyadcov(DV) theta(-3 3 -0.2 0.7) rates(3 2 5 2 1 2) nsim(4) seed(1)
display "PASS: nwsaom simulate with groups and tvdyadcov"
* the model cut to group 2 holds the two period matrices of the group's 20 actors (actors 16-35), centred by the group's own mean over both periods
mata:
void __chkcut() {
	external class SaomModel scalar __nwsaom_last_M
	pointer(class SaomTermData scalar) scalar tdp
	real matrix E, A, B
	real colvector ii
	real scalar t, m
	t = selectindex(__nwsaom_last_M.names :== "dyadcov")
	tdp = __nwsaom_last_M.td[t]
	SaomModelSubsetBegin(__nwsaom_last_M, 2)
	E = (*tdp).edgecovpd
	SaomModelSubsetEnd(__nwsaom_last_M)
	ii = 16::35
	A = st_matrix("DV1")[ii, ii]
	B = st_matrix("DV2")[ii, ii]
	m = (sum(A) + sum(B)) / (2 * 20 * 19)
	A = A :- m
	B = B :- m
	_diag(A, 0)
	_diag(B, 0)
	if (rows(E) != 20 | cols(E) != 40) exit(error(3200))
	if (max(abs(E[., 1..20] - A)) > 1e-10 | max(abs(E[., 21..40] - B)) > 1e-10) exit(error(3200))
	if (cols((*tdp).edgecovpd) != 300) exit(error(3200))
}
__chkcut()
end
display "PASS: the model cut to a group carries the group's own centred matrices, and is restored"

* (5) a missing cell is allowed; a missing period matrix is an error
matrix DV2[17, 18] = .
quietly nwsaom, waves(g1 g2 g3) groups(group) outdegree reciprocity tvdyadcov(DV) k3(30) k0(10) seed(1) cores(1) noallowonly
display "PASS: a missing cell of a changing dyadic covariate with groups"
matrix drop DV2
capture nwsaom, waves(g1 g2 g3) groups(group) outdegree reciprocity tvdyadcov(DV) k3(30) cores(1) noallowonly
assert _rc == 111
display "PASS: a missing period matrix stops with r(111)"
