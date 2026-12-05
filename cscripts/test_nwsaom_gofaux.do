cscript

* estat gof, auxiliary(): RSiena's sienaGOF(auxiliaryFunction = ). A user program gets the name of a network and returns the statistic as a row
* vector in r(stat). Check: a program that returns the out-degree distribution gives the same test as stats(outdegree) (same seed, same draws); a
* program that returns the number of ties works; errors for a missing program, no r(stat), a column vector.
local nwcore : env NWCORE
if `"`nwcore'"' == "" {
	di as error "set the environment variable NWCORE to the directory of the nwcommands (core) package"
	exit 198
}
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
quietly do `"`nwcore'/unw_core.do"'
do unw_saom.do

mata:
real rowvector auxdegf(real matrix M)
{
	real colvector d
	real rowvector c
	real scalar i, k
	d = rowsum(M)
	c = J(1, 17, 0)
	for (i=1; i<=rows(M); i++) {
		k = min((d[i], 16))
		c[k+1] = c[k+1] + 1
	}
	return(c / rows(M))
}
end
capture program drop auxdeg
program define auxdeg, rclass
	args nm
	tempname v
	quietly nwtomata `nm', mat(__aux_m)
	mata: st_matrix("`v'", auxdegf(__aux_m))
	return matrix stat = `v'
end
capture program drop auxties
program define auxties, rclass
	args nm
	tempname v
	quietly nwtomata `nm', mat(__aux_m)
	mata: st_matrix("`v'", sum(__aux_m))
	return matrix stat = `v'
end
capture program drop auxnostat
program define auxnostat, rclass
	args nm
end
capture program drop auxcol
program define auxcol, rclass
	args nm
	tempname v
	matrix `v' = (1 \ 2)
	return matrix stat = `v'
end

nwclear
nwwebuse glasgow, nwclear
quietly nwsaom, wave1(glasgow1) wave2(glasgow2) outdegree reciprocity k0(15) k3(15) seed(90210)

quietly estat gof, nsim(30) seed(4242) stats(outdegree)
local p0 = r(p_outdegree)
quietly estat gof, nsim(30) seed(4242) stats(auxiliary) auxiliary(auxdeg)
assert reldif(r(p_auxiliary), `p0') < 1e-9
di "PASS auxiliary(): the out-degree distribution as a user statistic gives the test of stats(outdegree)"

quietly estat gof, nsim(30) seed(4242) stats(outdegree) auxiliary(auxties)
assert r(p_auxiliary) < .
assert reldif(r(p_outdegree), `p0') < 1e-9
di "PASS auxiliary(): a one-number statistic next to a built-in one"

capture estat gof, nsim(30) auxiliary(nosuchprogram)
assert _rc == 111
capture estat gof, nsim(30) auxiliary(auxnostat)
assert _rc == 498
capture estat gof, nsim(30) auxiliary(auxcol)
assert _rc == 498
capture estat gof, nsim(30) stats(auxiliary)
assert _rc == 198
di "PASS auxiliary(): errors"
