#!/bin/zsh
# nwsaom test runner (macOS). Usage: NWCORE=/path/to/nwcommands cscripts/run_tests.sh quick|full [plugin_dir] [jobs]
#   quick: the tests of the newer features and the ado checks (about a minute) - run after every change
#   full : everything, including the RSiena regression tests (35 minutes one after the other, about 10-15 in parallel)
# plugin_dir: a directory with a freshly built saom_sim_macos.plugin (put on the adopath ahead of Stata's PLUS copy)
# jobs: how many tests run at the same time (default 6; 1 = one after the other). The tests are independent do-files (each
#   Stata process has its own memory, frames and Mata); their logs are run_<test>.log. The threaded plugin batch uses all
#   cores in every process, so more jobs than cores/3 stop paying off.
cd "$(dirname "$0")/.." || exit 1
python3 tools/check_version.py || exit 1
if [[ -z $NWCORE || ! -f $NWCORE/unw_core.do ]]; then echo "set NWCORE to the nwcommands (core) directory"; exit 1; fi
export NWCORE
mode=${1:-quick}
plug=${2:-}
jobs=${3:-6}
STATA=${STATA:-/Applications/Stata/StataBE.app/Contents/MacOS/StataBE}
quick=(test_nwsaom_allowonly test_nwsaom_behint test_nwsaom_maxdeg test_nwsaom_gofaux test_nwsaom_constraints test_nwsaom_gofmn test_nwsaom_gof2m test_nwsaom_automiss test_nwsaom_ado test_nwsaom_mpstart test_nwsaom_fixes1 test_nwsaom_fix2 test_nwsaom_ordfix test_nwsaom_dyadcov test_nwsaom_covmiss test_nwsaom_multibeh test_nwsaom_mbsel test_nwsaom_mbpost test_nwsaom_mbopts test_nwsaom_twomode test_nwsaom_tvcov test_nwsaom_degfx test_nwsaom_cov2 test_nwsaom_timedcomp test_nwsaom_meta test_nwsaom_behsel test_nwsaom_behnet test_nwsaom_covtriad test_nwsaom_symdeg test_nwsaom_covthr test_nwsaom_tmextra test_nwsaom_tmmiss test_nwsaom_tmbeh test_nwsaom_strate test_nwsaom_symcov test_nwsaom_behw test_nwsaom_dyadx test_nwsaom_symnb test_nwsaom_cz2 test_nwsaom_bshape test_nwsaom_multinet test_nwsaom_tvdyad test_nwsaom_bdyn test_nwsaom_ownx test_nwsaom_behnet2 test_nwsaom_twomode_cov test_nwsaom_x2speed test_nwsaom_groups_post test_nwsaom_groups_post2 test_nwsaom_groups_mb test_nwsaom_groups test_nwsaom_groups_tvdyad test_nwsaom_fixsim test_nwsaom_mnpost test_nwsaom_netfx test_nwsaom_bayes test_nwsaom_mnnet test_nwsaom_mnbeh test_nwsaom_rates test_nwsaom_r1614 test_nwsaom_tt test_nwsaom_behcentre test_nwsaom_behratediv test_nwsaom_fallbackwarn test_nwsaom_badplugin test_nwsaom_fix111 test_nwsaom_structural_codes test_nwsaom_degree test_nwsaom_wavesalias test_nwsaom_wavesnetlist test_nwsaom_memswaves test_nwsaom_rowsuntouched test_nwsaom_findiff test_nwsaom_quadcentre test_nwsaom_refit test_nwsaom_msgwrap test_fixes_unreleased test_nwsaom_simsym test_nwsaom_simname test_nwsaom_mlbehstate test_nwsaom_fixconv test_nwsaom_mnfix test_nwsaom_strcov test_nwsaom_gmm test_nwsaom_continuous test_nwsaom_settings test_nwsaom_gmm_beh test_nwsaom_estatx test_nwsaom_mlmn test_nwsaom_gmm_mn test_nwsaom_gmm_symmn test_nwsaom_gmm_tv test_nwsaom_mlmnbeh test_nwsaom_mlallowonly test_nwsaom_defparm test_nwsaom_offset test_nwsaom_behabs test_nwsaom_mlmiss test_nwsaom_mltwomode test_nwsaom_groupsml test_nwsaom_groupsml_beh test_nwsaom_gmm_data test_nwsaom_mnnodesets test_nwsaom_history test_nwsaom_structural_uncond test_nwsaom_contnet test_nwsaom_rmopts test_nwsaom_mnmiss test_nwsaom_limits test_nwsaom_behcov test_nwsaom_groups_struct test_nwsaom_ml_struct test_nwsaom_groups_twomode test_nwsaom_mn2mode test_nwsaom_mn_estat2mode test_nwsaom_mn_evbeh)
# slowest first, so that the long ones start at once
full=(test_nwsaom_rsiena test_nwsaom_mata test_nwsaom_native test_nwsaom_netendow_multi test_nwsaom_coev_rsiena test_nwsaom_multiplex test_nwsaom_covariates test_nwsaom_engine $quick)
[[ $mode == full ]] && tests=($full) || tests=($quick)
tmp=$(mktemp -d)
run_one() {
  local t=$1
  # an empty PLUS and PERSONAL per test: a stale package or plugin in the real ones must not shadow the repository build
  mkdir -p $tmp/plus_$t $tmp/pers_$t
  { echo "capture program drop nwinstall"; echo "sysdir set PLUS \"$tmp/plus_$t\""; echo "sysdir set PERSONAL \"$tmp/pers_$t\""
    echo "adopath ++ \"$NWCORE/lib\""; echo "adopath ++ \"$NWCORE/lib/plugins/macos\""; echo "adopath ++ \"$PWD/lib\""
    [[ -n $plug ]] && echo "adopath ++ \"$plug\""; echo "do cscripts/$t.do"; } > $tmp/run_$t.do
  $STATA -e do $tmp/run_$t.do > /dev/null 2>&1
  printf '%-34s PASS lines: %3s   errors: %s\n' $t "$(grep -c PASS run_$t.log)" "$(grep -E '^r\([0-9]+\)' run_$t.log | sort -u | tr '\n' ' ')" > $tmp/res_$t.txt
  rm -f run_$t.log
}
running=0
for t in $tests; do
  run_one $t &
  running=$((running + 1))
  if (( running >= jobs )); then wait -n 2>/dev/null || wait; running=$((running - 1)); fi
done
wait
# report in the order of the quick list first, then the rest
for t in $quick ${full:#${(~j:|:)quick}}; do [[ -f $tmp/res_$t.txt ]] && cat $tmp/res_$t.txt; done | awk '!seen[$0]++'
rm -rf $tmp
echo "done ($mode)"
