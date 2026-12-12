* builds the stacked bipartite waves of dev/saom_rsiena_groups_tm.R (group 1: 25 x 10, group 2: 20 x 8): networks gtm1 gtm2 gtm3, group variable grp, covariates ega (actors) and altb (events)
nwclear
mata:
mata set matastrict off
void gtm_data() {
	for (w=1; w<=3; w++) {
		A = st_matrix("__g1w" + strofreal(w))
		B = st_matrix("__g2w" + strofreal(w))
		T = (A, J(rows(A), cols(B), 0)) \ (J(rows(B), cols(A), 0), B)
		st_matrix("__T" + strofreal(w), T)
	}
}
end
forvalues g = 1/2 {
	forvalues w = 1/3 {
		import delimited "dev/saom_gtm_g`g'_w`w'.csv", clear varnames(nonames)
		mkmat v*, matrix(__g`g'w`w')
	}
	import delimited "dev/saom_gtm_g`g'_ega.csv", clear varnames(nonames)
	mkmat v1, matrix(__ega`g')
	import delimited "dev/saom_gtm_g`g'_altb.csv", clear varnames(nonames)
	mkmat v1, matrix(__altb`g')
}
mata: gtm_data()
clear
forvalues w = 1/3 {
	nwset, mat(__T`w') bipartite name(gtm`w') nooutput
}
gen double grp = .
gen double ega = .
gen double altb = .
mata: md = st_sdata(., "_nwmode"); ia = selectindex(md :== "2"); ie = selectindex(md :== "1")
mata: st_store(ia, "grp", (J(25, 1, 1) \ J(20, 1, 2))); st_store(ie, "grp", (J(10, 1, 1) \ J(8, 1, 2)))
mata: st_store(ia, "ega", st_matrix("__ega1") \ st_matrix("__ega2")); st_store(ie, "altb", st_matrix("__altb1") \ st_matrix("__altb2"))
