# HiGHS bugs, and what Crestline changes

Crestline 0.1.7 is a port of HiGHS 1.15.1. This page sums up, as of
2026-12-24, the HiGHS bugs we found, the bugs HiGHS has fixed since 1.15.1
that Crestline still has, and what Crestline does differently. "HiGHS
today" is its `latest` branch at 84acc16 (2026-12-23, after 1.16.1). The
bugs of section 1 have not been reported to HiGHS.

## 1. HiGHS bugs we found

Still in HiGHS today, worst first. The causes are in
[upstream.md](./upstream.md).

| bug | what goes wrong | shown by | Crestline 0.1.7 |
|---|---|---|---|
| A bound derived through a tiny coefficient is rounded with the column's tolerance, not the row's (`HighsDomain::adjustedUb`/`adjustedLb`, `HPresolve::updateColImpliedBounds`, `doubletonEq`) | Default options call a feasible model infeasible, or return a wrong optimum | One row: minimize y with `1e-8 x + 51.8 y + 54.9 z = 469.30000009`, all three integers in 0..9. (9, 8, 1) satisfies it exactly; HiGHS says infeasible, SCIP says 8 | **has it too** |
| A coefficient within 1e-9 of an integer counts as an integer, whatever it is multiplied by (`rowCoefficientsIntegral`, `doubletonEq`, `runSetup`) | Same | `tests/row_rounding.rs`: 4 of 5 two-column models wrong (8194 for 8192, three "infeasible") | fixed |
| `simplex_dualize_strategy = 1` (off by default) keeps the edge weights of the dualized LP | No answer | `vol1` with presolve off ends with status "Not Set" | fixed |
| Feasibility jump checks no time limit and no interrupt | A solve can overrun its limit before the root LP | reading the code | fixed |
| The root node is taken from a queue that a solution from a user callback may just have emptied | Out-of-bounds read | reading the code; Crestline's own LNS threads met it | fixed |
| A new clique edge never prunes a node: `HighsCliqueTable::addClique` looks up both ends of a range with the same key | Lost pruning, no wrong answer | reading the code | fixed |
| A cut that ages out leaves its hash entry behind (`HighsCutPool::performAging`) | A new cut can be rejected as a duplicate; the map grows | reading the code | fixed |

Found by us, but HiGHS has fixed or hidden it since 1.15.1:

| bug | what went wrong | HiGHS | Crestline |
|---|---|---|---|
| Dual proofs dropped tiny coefficients | traininstance6 "optimal" at 28350 instead of 28290 | fixed in 1.16.0 ([#3223](https://github.com/ERGO-Code/HiGHS/pull/3223)) | same fix |
| Objective propagation looped forever on an integer column fixed at 4.5e-9 (presolve off) | No time limit stopped it | hidden in 1.16.0 ([#3272](https://github.com/ERGO-Code/HiGHS/pull/3272) rounds such bounds first) | fixed |
| A NaN coefficient in a model file was accepted | "Optimal", with a meaningless objective | the reader rejects it | rejects it |

## 2. Bugs HiGHS has fixed that Crestline still has

We ran Crestline 0.1.7, HiGHS 1.15.1 and HiGHS today on the 63 models
found in 45 bug reports closed since 1.15.1 and on the 26 models added to
HiGHS's own tests, with SCIP 10 as the reference where it solves them.
**Crestline fails on 18 of these models with default options**, on two of
them only at some random seeds. 1.15.1 fails on the same 18; HiGHS today
passes them all.

| report | right answer | Crestline 0.1.7 | closed by | in release |
|---|---|---|---|---|
| [#3549](https://github.com/ERGO-Code/HiGHS/issues/3549), a real planning model with 168,872 rows | at most 17,697,729 | "optimal" 17,705,673 | [#3554](https://github.com/ERGO-Code/HiGHS/pull/3554), perhaps others | 1.16.0 |
| [#3478](https://github.com/ERGO-Code/HiGHS/issues/3478), two models | -2085.42; -6254.73 | -1958.50; -6016.35 | [#3507](https://github.com/ERGO-Code/HiGHS/pull/3507) | 1.16.0 |
| [#3274](https://github.com/ERGO-Code/HiGHS/issues/3274) | 0 | 1 | [#3276](https://github.com/ERGO-Code/HiGHS/pull/3276) | 1.16.0 |
| [#3487](https://github.com/ERGO-Code/HiGHS/issues/3487) | 0 | 1 | [#3520](https://github.com/ERGO-Code/HiGHS/pull/3520) | 1.16.0 |
| [#3866](https://github.com/ERGO-Code/HiGHS/issues/3866) | 128.125 | 129.35 | [#3883](https://github.com/ERGO-Code/HiGHS/pull/3883) | not yet |
| [#3433](https://github.com/ERGO-Code/HiGHS/issues/3433) | 19 | 24 (1 of 20 seeds) | [#3443](https://github.com/ERGO-Code/HiGHS/pull/3443) | 1.16.0 |
| [#3389](https://github.com/ERGO-Code/HiGHS/issues/3389) | 0.01 | infeasible | [#3411](https://github.com/ERGO-Code/HiGHS/pull/3411) | 1.16.0 |
| [#3618](https://github.com/ERGO-Code/HiGHS/issues/3618) | 1 | infeasible | [#3786](https://github.com/ERGO-Code/HiGHS/pull/3786) | 1.16.1 |
| [#3633](https://github.com/ERGO-Code/HiGHS/issues/3633) | 22.5 | infeasible | [#3714](https://github.com/ERGO-Code/HiGHS/pull/3714) | 1.16.1 |
| [#3740](https://github.com/ERGO-Code/HiGHS/issues/3740), two models | 0; 0 | infeasible (2 of 20 seeds); 0 with an infeasible solution (8 of 20) | [#3819](https://github.com/ERGO-Code/HiGHS/pull/3819) | 1.16.1 |
| [#3694](https://github.com/ERGO-Code/HiGHS/issues/3694) | -741.42 | infeasible (2 of 20 seeds) | [#3734](https://github.com/ERGO-Code/HiGHS/pull/3734) | 1.16.1 |
| [#3216](https://github.com/ERGO-Code/HiGHS/issues/3216) | 124,308,952 | no solution in 50 s | [#3220](https://github.com/ERGO-Code/HiGHS/pull/3220) | 1.16.0 |
| `large-int-bounds.lp` | 9 | still running after 40 s with a 5 s time limit | [#3267](https://github.com/ERGO-Code/HiGHS/pull/3267) | 1.16.0 |
| `issue-2300.mps` (LP) | 4.07e-4 | "Solve error" | [#3353](https://github.com/ERGO-Code/HiGHS/pull/3353) | 1.16.0 |
| [#3512](https://github.com/ERGO-Code/HiGHS/issues/3512), two LPs | -33; -24 | "Unknown" | [#3513](https://github.com/ERGO-Code/HiGHS/pull/3513) | 1.16.0 |

With `presolve = off` five more models fail:
[#3170](https://github.com/ERGO-Code/HiGHS/issues/3170),
[#3273](https://github.com/ERGO-Code/HiGHS/issues/3273),
[#3387](https://github.com/ERGO-Code/HiGHS/issues/3387) and a second one of
#3694 give a wrong answer, and
[#3262](https://github.com/ERGO-Code/HiGHS/issues/3262) crashes.

Crestline already follows four later HiGHS fixes: #3223 (dual proofs),
#3234 and #3468 (`strengthenInequalities`) and #3182 (a symmetry crash).
The feature `highs_dual_proofs` restores 1.15.1's code for the CI oracle.

## 3. What Crestline changes

**Same results, less work.** With the changes below switched off,
Crestline follows C++ HiGHS bit for bit in 0.764 of the CPU cycles: MIP
0.846, dual simplex 0.730, primal simplex 0.916, IPX 0.929, PDLP 0.950,
reading a model 0.383 ([performance.md](./performance.md)).

**Different search.** The effect is the time to reach a 1% gap relative to
the version before each change, on a private suite of up to 36 scheduling
MIPs of one application (two threads: arm64 / x86-64), unless it says
otherwise.

| change | option (default) | effect |
|---|---|---|
| Graph LNS, a primal heuristic for time-indexed scheduling models; runs only at `mip_rel_gap >= 0.001` ([graph-lns.md](./graph-lns.md)) | `mip_heuristic_run_graph_lns` (on) | against HiGHS 1.15.1 on the first 23 models, one thread, 300 s: 23 solved instead of 14, each at least 4.5 times faster |
| Its flip search goes first, and remembers moves that failed | `mip_graph_lns_flip_first`, `mip_graph_lns_flip_memory` (on) | 0.832 on one thread, 0.926 / 0.909 on two |
| It gives up a neighbourhood that stalls, and HiGHS's root heuristics are skipped when the gap is nearly closed | `mip_graph_lns_stall_nodes` (100), `mip_heuristic_min_gap_ratio` (1.1) | 0.923 on one thread, 0.910 / 0.915 on two |
| More deep searches while they pay | `mip_graph_lns_deep_rounds` (on) | 0.947 on one thread, 0.993 / 0.989 on two |
| A second way to dive when some decisions share no row with others | `mip_graph_lns_second_dive` (on) | solves models the first way misses |
| A second thread races IPX against the simplex at the root, then runs graph LNS beside the search | `mip_concurrent_helper` (on) | 1.57 / 1.58 times as fast as one thread |
| From three threads: more LNS threads (up to the physical cores) and a parallel tree search | `threads`, `parallel` | 0.879 / 1.013 at four threads; 4 more MIPLIB models solved |
| Reproducible two-thread runs | `mip_deterministic` (off) | slower |
| LP factors are renewed by work done, over several re-solves | `mip_lp_refactor_clock` (on) | 0.961 on one thread, 0.958 / 0.953 on two |
| Root LPs of 10,000 rows or more switch to Devex pricing when steepest edge gets dense; sparse solves use a bitmap | `mip_root_lp_devex_density` (0.7) | 0.882 / 0.915 on one thread, 0.929 / 0.939 on two |
| LPs of MIPs of 10,000 rows or more are solved unscaled | `mip_lp_scaling` (off) | root LP instructions 0.82; 0.91 on 60 MIPLIB relaxations |
| Packing orbitopes are handled from the root on, in a fixed row order | `mip_symmetry_static_orbitopes` (on) | MIPLIB at 300 s: 91 to 93 / 92 to 93 solved |

**Time limits.** They also stop feasibility jump, sub-MIPs at any depth,
the LNS threads and the long loops of presolve.

**Left out:** HiPO and HiPDLP, the parallel simplex variants (SIP, PAMI),
iCrash, multi-objective solves, fixed-format MPS, and the C, C#, Fortran,
Julia and Python interfaces ([porting.md](./porting.md)).
