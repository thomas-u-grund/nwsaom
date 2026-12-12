# nwsaom

<!--version-->**Version 1.15.0** (released 12 December 2026)<!--/version-->

Stochastic actor-oriented models (SAOM) for Stata, estimated in a native C plugin. Part of the [nwcommands](https://nwcommands.org) family of Stata packages for network analysis.

## What it does

`nwsaom` fits stochastic actor-oriented models (Snijders 2001) to panels of networks observed at two or more points in time. The model describes how the ties of a network change over time as the outcome of choices by the actors, and estimates which effects (reciprocity, transitivity, the influence of covariates, selection and influence between a network and a behavior) drive the change. The panel is declared with `nwset`. `nwsaom` follows the R package RSiena (Ripley, Snijders, Boda, Voros and Preciado) and, for Bayesian estimation, multiSiena. Of the 1,201 effects of RSiena 1.6.6, 1,159 are implemented.

- Network-only and network-behavior co-evolution; one-mode, two-mode and multiplex or multi-network data; covariates, rate effects, composition change and missing data.
- Method of moments (conditional and unconditional), generalized method of moments, maximum likelihood and Bayesian estimation (`nwsaom bayes`).
- Several groups: meta-analysis of separate fits (`nwsaom meta`) and joint estimation with `groups()`.
- Goodness of fit (`estat gof`), score tests (`estat score`), time-heterogeneity test (`estat timetest`), relative importance (`estat importance`), simulation (`nwsaom simulate`, `estat simulate`).
- Simulation and estimation run in a multithreaded native plugin.

## Install

Install the core package first, then nwsaom (Stata 17 or later; Stata/BE is enough):

```stata
. net install nwcommands, from(https://nwcommands.org/net/) replace
. net install nwsaom, from(https://raw.githubusercontent.com/thomas-u-grund/nwsaom/main/) replace
```

`nwsaom` needs nwcommands (core) version 3.52.0 or later. `nwinstall, modelpkg(nwsaom)` installs it from within the core, and `nwinstall, everything` installs the core and all seven model packages. For a given release, point `from()` at its tag, for example `from(https://raw.githubusercontent.com/thomas-u-grund/nwsaom/vX.Y.Z/)` (the tags are listed under Releases). `nwsaom version` shows the package, core and plugin versions. The package ships compiled plugins for macOS, Linux and Windows, with the C source in `native/`; if a plugin or the Mata library does not load in your Stata, `nwinstall, buildplugin(nwsaom)` and `nwinstall, buildmata(nwsaom)` rebuild them.

## Example

Friendship among 50 pupils of a Scottish school in three waves (the Glasgow data of RSiena's tutorial, `s50`; shipped with the core, loaded with `nwwebuse`). The classical first model has the outdegree (density), reciprocity and transitive triplets effects.

```stata
. nwwebuse glasgow, nwclear
. nwsaom, waves(glasgow1 glasgow2 glasgow3) outdegree reciprocity transtrip seed(1)
```

```
SAOM (Method of Moments, conditional), waves: glasgow1 glasgow2 glasgow3
Actors: 50                             Periods: 2

-----------------------------------------------------
        SAOM | Coefficient  Std. err.      z    P>|z|
-------------+---------------------------------------
   outdegree |  -2.675306   .1130571   -23.66   0.000
 reciprocity |   2.453519   .1841138    13.33   0.000
   transtrip |   .6151182    .075624     8.13   0.000
-----------------------------------------------------
Rate parameters (estimated, one per inter-wave period):

------------------------------------
             |   period1    period2
-------------+----------------------
        rate |    6.4432     5.2473
          se |    1.0683     0.8841
------------------------------------
Overall maximum convergence ratio: 0.123 (criterion: below 0.25; met)
Convergence t-ratios (criterion: all below 0.1 in absolute value): met
```

Ties are rare (negative outdegree), pupils reciprocate friendships and befriend friends of friends. Both convergence criteria are met. The fit takes a second or two; covariates are added with options such as `egox()`, `altx()`, `samex()` and `simx()`.

## Compared with RSiena

`nwsaom` follows RSiena 1.6.6 for the effect table (1,159 of its 1,201 effects), and was compared with RSiena 1.6.6 and 1.6.14 and with multiSiena 1.2.40: observed statistics, estimates (over at least two seeds), rate parameters, score tests, and maximum likelihood and Bayesian summaries. Both programs estimate by simulation, so results agree within simulation noise, not to the last digit. The algorithm, defaults and convergence rule are RSiena's, and `detail` prints RSiena's names of the effects. It is not a full replacement for RSiena: some combinations are not implemented, for example maximum likelihood and Bayesian estimation for non-directed networks and some designs with missing data in `nwsaom multinet`; the manual and the website list them. The page [nwsaom and RSiena](https://nwcommands.org/nwsaom/rsiena/) has a translation table from RSiena functions to `nwsaom` commands, and the page [speed compared with RSiena](https://nwcommands.org/nwsaom/speed/) the benchmark and its method. If you can use R, RSiena remains the reference.

## Documentation

- Manual (PDF with the worked examples): `manual/nwsaom_manual.pdf` in this repository, and archived at Zenodo, <https://doi.org/10.5281/zenodo.23623807> (all versions).
- Help in Stata: `help nwsaom` once installed.
- Website: <https://nwcommands.org/nwsaom/> (what it is, install, effects, tutorials, how to cite)
- Tutorials: <https://nwcommands.org/tutorials/nwsaom/>
- The nwcommands family of packages: <https://nwcommands.org> and the core repository <https://github.com/thomas-u-grund/nwcommands>.

## How to cite

See `CITATION.cff` (GitHub shows a "Cite this repository" box). Cite the manual by its all-versions DOI, <https://doi.org/10.5281/zenodo.23623807>, together with the package version printed by `nwsaom version`.

## Tests

The tests are Stata do-files in `cscripts/`. Point `NWCORE` at a checkout or installed copy of the core package (the directory with `unw_core.do`) and run from the root of this repository:

    NWCORE=/path/to/nwcommands cscripts/run_tests.sh

Each test runs in its own Stata process (`-e`); the runner prints the number of `PASS` lines and any Stata error per test. Comparisons with RSiena and multiSiena (R scripts and data) are in `dev/`.

## Contributing and issues

Bug reports, questions and suggestions are welcome as [GitHub issues](https://github.com/thomas-u-grund/nwsaom/issues). Please include the output of `nwsaom version` and a small example that reproduces the problem.

## License and author

GNU General Public License, version 3 (see `LICENSE`; `NOTICE.md` says what the package is derived from). Author: Thomas U. Grund, RWTH Aachen University, <https://www.grund.co.uk>.
