# HiGHS bugs, and what Crestline changes

Crestline is a port of HiGHS 1.15.1, with the MIP presolve of a later
version. This page sums up, as of Crestline 0.1.10 (2027-01-01), the HiGHS
bugs we found, the bugs HiGHS has fixed since
1.15.1 and Crestline with it, and what Crestline does differently. "HiGHS
today" is its `latest` branch at 84acc16 (2026-12-23, after 1.16.1). The
bugs of section 1 have not been reported to HiGHS.

## 1. HiGHS bugs we found

Still in HiGHS today, worst first. The causes are in
[upstream.md](./upstream.md).

| bug | what goes wrong | shown by | Crestline |
|---|---|---|---|
| A bound derived through a tiny coefficient is rounded with the column's tolerance, not the row's (`HighsDomain::adjustedUb`/`adjustedLb`, `HPresolve::updateColImpliedBounds`, `doubletonEq`) | Default options call a feasible model infeasible, or return a wrong optimum | One row: minimize y with `1e-8 x + 51.8 y + 54.9 z = 469.30000009`, all three integers in 0..9. (9, 8, 1) satisfies it exactly; HiGHS says infeasible, SCIP says 8. On neos-4805882-barwon (MIPLIB collection, four threads) the side of a cut was 3.6e-13 off and its coefficient 2.9e-8: "optimal" at 3025 instead of 3010 | fixed for bounds of integer columns that a row's rounding errors move; for the errors of numbers that are gone from the row in 0.1.10 |
| Coefficients and sides of cuts are rounded to the nearest double, and terms of up to 1e-9 dropped (`HighsCutGeneration`, `HighsTransformedLp`, `HighsLpAggregator`, `storeDualInfProof`). A cut divides the error of its row by as little as 0.005, and cuts are built from cuts: errors grow up to 200-fold with every generation | Cuts exclude feasible points, and infeasibility proofs multiply their errors by up to a million | traininstance6 (MIPLIB 2017), four threads: "optimal" at 28350 instead of 28290 in about 1 of 45 solves. Checked step by step, 8 of 72 solves had excluded the optimum somewhere | fixed in 0.1.10: everything rounds outwards |
| A row's side keeps the rounding error of a big term that moved into it, and the bound of an integer column with a tiny coefficient multiplies that error (`HPresolve::singletonRow`, `doubletonEq`); rows with terms of 1e11 are compared within an absolute 1e-6 (`checkRowInfeasible`) | Default options call a feasible model infeasible | `4.2812e-7 x - 11673.027719368 z = -11673.0277167993` with x integer in -10..6 and z binary: x = 6, z = 1 is off by 2e-11; HiGHS says infeasible, with and without presolve. Of 2,000 random models with such numbers HiGHS calls 71 feasible ones infeasible (arm64), Crestline 34 | fixed in part |
| A coefficient within 1e-9 of an integer counts as an integer, whatever it is multiplied by (`rowCoefficientsIntegral`, `doubletonEq`, `runSetup`) | Same | `tests/row_rounding.rs`: 4 of 5 two-column models wrong (8194 for 8192, three "infeasible") | fixed |
| The dual simplex gives a start with few and small primal infeasibilities no cost perturbation and Devex weights (`HEkkDual::solve`), and keeps to that whatever happens | On a degenerate LP the solve can wander on without an end | `triptim1` (MIPLIB 2017), one thread: a re-solve after the first cuts starts with 2 infeasibilities of 1e-3, has 9,700 after 60,000 iterations and does not end within 250,000; HiGHS does not finish the root node in 300 s | fixed: after 100 iterations the solve gets what other starts have |
| `simplex_dualize_strategy = 1` (off by default) keeps the edge weights of the dualized LP | No answer | `vol1` with presolve off ends with status "Not Set" | fixed |
| Feasibility jump checks no time limit and no interrupt | A solve can overrun its limit before the root LP | reading the code | fixed |
| The root node is taken from a queue that a solution from a user callback may just have emptied | Out-of-bounds read | reading the code; Crestline's own LNS threads met it | fixed |
| A new clique edge never prunes a node: `HighsCliqueTable::addClique` looks up both ends of a range with the same key | Lost pruning, no wrong answer | reading the code | fixed |
| The interior point run for a basis after an LP of a MIP met its iteration limit (`HighsLpRelaxation::run`) gets no time limit | A solve can overrun its limit | `neos-2746589-doon`, four threads: 72 s for a limit of 45 s, in presolve's search for dependent equations | fixed |
| The root reduced cost heuristic (`HighsPrimalHeuristics::rootReducedCost`) checks no limit, and each of its conflict analyses walks over all branchings, 100,000 where integer variables have large ranges | A solve can overrun its time limit by more than it | `neos-3373491-avoca` with a limit of 60 s: 71 s, and over 150 s in Crestline | fixed: the analysis goes straight to the next branching that matters |
| A cut that ages out leaves its hash entry behind (`HighsCutPool::performAging`) | A new cut can be rejected as a duplicate; the map grows | reading the code | fixed |
| With several threads, a worker fills its LP with cuts from its own pool before it looks at the shared one (`HighsSeparation::separationRound`), and its own pool only ages at nodes without separation: until then a cut that left the LP is not found again (`HighsCutPool::lpCutRemoved`) | Larger trees, no wrong answer | `neos-3627168-kasai` with the workers of four threads in turns, 12 seeds: 10,639 nodes, 5,576 without the two | fixed |
| After each round of the parallel search the shared conflict pool forgets which conflicts the workers used (`syncPools` calls `performAging()`, not `performAging(true)`) | Conflicts in use are deleted; no effect measured | reading the code | fixed |

Found by us, but HiGHS has fixed or hidden it since 1.15.1:

| bug | what went wrong | HiGHS | Crestline |
|---|---|---|---|
| Dual proofs dropped tiny coefficients | traininstance6 "optimal" at 28350 instead of 28290 | fixed in 1.16.0 ([#3223](https://github.com/ERGO-Code/HiGHS/pull/3223)) | same fix |
| Objective propagation looped forever on an integer column fixed at 4.5e-9 (presolve off) | No time limit stopped it | hidden in 1.16.0 ([#3272](https://github.com/ERGO-Code/HiGHS/pull/3272) rounds such bounds first) | fixed |
| A NaN coefficient in a model file was accepted | "Optimal", with a meaningless objective | the reader rejects it | rejects it |

## 2. Bugs HiGHS has fixed since 1.15.1

We ran Crestline 0.1.7, HiGHS 1.15.1 and HiGHS today on the 63 models
found in 45 bug reports closed since 1.15.1 and on the 26 models added to
HiGHS's own tests, with SCIP 10 as the reference where it solves them.
1.15.1, and Crestline 0.1.7 with it, failed on 18 of these models with
default options, and on five more with `presolve = off`. HiGHS today
passes them all, and so does Crestline since 0.1.8, which has the fixes.
`tests/highs_reports.rs` solves the small ones in CI.

| report | right answer | 1.15.1 and Crestline 0.1.7 | HiGHS's fix |
|---|---|---|---|
| [#3549](https://github.com/ERGO-Code/HiGHS/issues/3549), a real planning model with 168,872 rows | at most 17,697,729 | "optimal" 17,705,673 | [#3554](https://github.com/ERGO-Code/HiGHS/pull/3554), perhaps others |
| [#3478](https://github.com/ERGO-Code/HiGHS/issues/3478), two models | -2085.42; -6254.73 | -1958.50; -6016.35 | [#3507](https://github.com/ERGO-Code/HiGHS/pull/3507) |
| [#3274](https://github.com/ERGO-Code/HiGHS/issues/3274) | 0 | 1 | [#3276](https://github.com/ERGO-Code/HiGHS/pull/3276) |
| [#3487](https://github.com/ERGO-Code/HiGHS/issues/3487) | 0 | 1 | [#3520](https://github.com/ERGO-Code/HiGHS/pull/3520) |
| [#3866](https://github.com/ERGO-Code/HiGHS/issues/3866) | 128.125 | 129.35 | [#3883](https://github.com/ERGO-Code/HiGHS/pull/3883) |
| [#3433](https://github.com/ERGO-Code/HiGHS/issues/3433) | 19 | 24 (1 of 20 seeds) | [#3443](https://github.com/ERGO-Code/HiGHS/pull/3443) |
| [#3389](https://github.com/ERGO-Code/HiGHS/issues/3389) | 0.01 | infeasible | [#3411](https://github.com/ERGO-Code/HiGHS/pull/3411) |
| [#3618](https://github.com/ERGO-Code/HiGHS/issues/3618) | 1 | infeasible | [#3772](https://github.com/ERGO-Code/HiGHS/pull/3772) |
| [#3633](https://github.com/ERGO-Code/HiGHS/issues/3633) | 22.5 | infeasible | [#3714](https://github.com/ERGO-Code/HiGHS/pull/3714) |
| [#3740](https://github.com/ERGO-Code/HiGHS/issues/3740), two models | 0; 0 | infeasible (2 of 20 seeds); 0 with an infeasible solution (8 of 20) | [#3819](https://github.com/ERGO-Code/HiGHS/pull/3819) |
| [#3694](https://github.com/ERGO-Code/HiGHS/issues/3694), two models (the second with presolve off) | -741.42; -62498.55 | infeasible (2 of 20 seeds); -30340.47 or infeasible | [#3734](https://github.com/ERGO-Code/HiGHS/pull/3734) |
| [#3216](https://github.com/ERGO-Code/HiGHS/issues/3216) | 124,308,952 | no solution in 50 s | [#3220](https://github.com/ERGO-Code/HiGHS/pull/3220) |
| `large-int-bounds.lp` | 9 | runs on past any time limit | [#3241](https://github.com/ERGO-Code/HiGHS/pull/3241), [#3481](https://github.com/ERGO-Code/HiGHS/pull/3481), then [#3267](https://github.com/ERGO-Code/HiGHS/pull/3267) and [#3184](https://github.com/ERGO-Code/HiGHS/pull/3184) for the right answer |
| [#2300](https://github.com/ERGO-Code/HiGHS/issues/2300) (LP) | 4.07e-4 | "Solve error" | [#3353](https://github.com/ERGO-Code/HiGHS/pull/3353) |
| [#3512](https://github.com/ERGO-Code/HiGHS/issues/3512), two LPs | -33; -24 | "Unknown" | [#3513](https://github.com/ERGO-Code/HiGHS/pull/3513) |
| [#3170](https://github.com/ERGO-Code/HiGHS/issues/3170), presolve off | -21,446,579 | -21,262,719 (6 of 10 seeds) | [#3177](https://github.com/ERGO-Code/HiGHS/pull/3177) with [#3179](https://github.com/ERGO-Code/HiGHS/pull/3179) |
| [#3273](https://github.com/ERGO-Code/HiGHS/issues/3273), presolve off | 12 | 11 | [#3275](https://github.com/ERGO-Code/HiGHS/pull/3275) |
| [#3387](https://github.com/ERGO-Code/HiGHS/issues/3387), presolve off | 1 | 0 | [#3408](https://github.com/ERGO-Code/HiGHS/pull/3408) |
| [#3262](https://github.com/ERGO-Code/HiGHS/issues/3262), presolve off | 0 | crash | [#3269](https://github.com/ERGO-Code/HiGHS/pull/3269) |

Also in Crestline, from reading HiGHS's changes; none of the models above
needed them:

- wrong answers: a branching lost where symmetries are handled
  ([#3357](https://github.com/ERGO-Code/HiGHS/pull/3357)); parallel rows compared through a buffer that another row had
  overwritten, and equations left under an old size ([#3367](https://github.com/ERGO-Code/HiGHS/pull/3367),
  [#3889](https://github.com/ERGO-Code/HiGHS/pull/3889)); implied bounds reset too late, or not at all, when a column's
  bounds or a row's dual bounds are relaxed ([#3786](https://github.com/ERGO-Code/HiGHS/pull/3786)); bounds that change
  under the simple probing of an equation ([#3260](https://github.com/ERGO-Code/HiGHS/pull/3260)); integrality lost in
  a substitution ([#3268](https://github.com/ERGO-Code/HiGHS/pull/3268)); a merged column split the wrong way in
  postsolve ([#3285](https://github.com/ERGO-Code/HiGHS/pull/3285)); an equation made of a row with an infinite side
  ([#3392](https://github.com/ERGO-Code/HiGHS/pull/3392)); cuts from bounds read too early ([#3985](https://github.com/ERGO-Code/HiGHS/pull/3985));
  columns fixed where an analytic center sits at a bound although IPX could not centre it
  ([#3456](https://github.com/ERGO-Code/HiGHS/pull/3456); `3451.mps` in the tests);
- precision: exact terms in the row activities ([#3184](https://github.com/ERGO-Code/HiGHS/pull/3184)), tolerances no
  smaller than the rounding of what they are compared with ([#3224](https://github.com/ERGO-Code/HiGHS/pull/3224)),
  double-double division ([#3687](https://github.com/ERGO-Code/HiGHS/pull/3687)), pivots below the tolerance
  ([#3354](https://github.com/ERGO-Code/HiGHS/pull/3354));
- crashes, endless loops and lost work: [#3196](https://github.com/ERGO-Code/HiGHS/pull/3196), [#3968](https://github.com/ERGO-Code/HiGHS/pull/3968), a solution
  dropped when its repair LP fails ([#3181](https://github.com/ERGO-Code/HiGHS/pull/3181)), common neighbours missed in
  the conflict graph ([#3327](https://github.com/ERGO-Code/HiGHS/pull/3327)), and a stale read in the thread
  scheduler's list of idle workers on arm64 ([#3992](https://github.com/ERGO-Code/HiGHS/pull/3992));
- since before 0.1.8: [#3223](https://github.com/ERGO-Code/HiGHS/pull/3223) (dual proofs), [#3234](https://github.com/ERGO-Code/HiGHS/pull/3234) and [#3468](https://github.com/ERGO-Code/HiGHS/pull/3468)
  (`strengthenInequalities`) and [#3182](https://github.com/ERGO-Code/HiGHS/pull/3182) (a symmetry crash).

Fixed in 0.1.9:

- the parallel search: a shared cut in any worker's LP was hidden from the
  other workers, and every round overwrote the workers' conflict scores
  ([#3986](https://github.com/ERGO-Code/HiGHS/pull/3986));
- the active-set QP solver's search direction (a wrong sign, a stale
  sparsity pattern) and its factor
  ([#3322](https://github.com/ERGO-Code/HiGHS/pull/3322)); the QP of
  [#2894](https://github.com/ERGO-Code/HiGHS/issues/2894) ended in "Solve
  error" for 23.633;
- the QP solver's start: the small values of the feasibility LP's solution
  were set to zero even if that left rows infeasible
  ([#3836](https://github.com/ERGO-Code/HiGHS/pull/3836));
- columns are fixed at their value in the analytic center only if IPX
  could centre it ([#3456](https://github.com/ERGO-Code/HiGHS/pull/3456);
  `3451.mps` in the tests): with HiGHS's newer presolve that gave a wrong
  answer;
- the sums that make a cut, whose products were rounded before they were
  added: where big coefficients cancel, that error stays in the cut, times
  column values of up to 28,547 on traininstance6. A cut there was off by
  5e-6, the next step took this for a proof that a binary is 0, and one
  branch of Crestline ended "optimal" at 28730 for 28290. HiGHS made these
  products exact while it reworked the code
  ([#3473](https://github.com/ERGO-Code/HiGHS/pull/3473)); Crestline's are
  now exact also where rows are added up (`HighsLpAggregator::addRow`,
  `computeBasicDegenerateDuals`), which HiGHS still rounds.

The fixes cost no speed that we can measure: against 0.1.7, MIPLIB at 300 s
gives 93 = 93 solved on one thread (x86-64, time 0.985 [0.967, 1.002]) and
98 = 98 on four (arm64, 1.009 [0.991, 1.029]), and the ten hardest models of
the private suite, eight seeds each on two threads, take 1.006
[0.997, 1.015] / 1.006 [0.996, 1.016] of the time to a 1% gap
(arm64 / x86-64; runs 51659595838, 51659599175, 51658003806).

The MIP presolve, and what it shares with the search (clique table,
implications, propagation), is HiGHS's of 2026-12-23 (84acc16), the rules it
has added since 1.15.1 included; [porting.md](./porting.md) lists what is
left out. With it Crestline solves 102 of the 240 MIPLIB 2017 models in 300 s
on one thread and HiGHS 84acc16, built with the same flags, 93: in 0.926
[0.877, 0.972] of HiGHS's time, with 0.820 [0.716, 0.932] of its primal
integral (x86-64, run 52866550397; that build left out some cuts at nodes,
which made no difference in run 52957255938 and is gone).

One of its rules, dual fixing while probing, stays off where graph LNS runs
(section 3): it cuts off solutions that are feasible but not the best. On
the private suite, two threads, the time to a 1% gap against the presolve
of 1.15.1 is

| | with the rule | without it |
|---|---|---|
| all 36 models | 1.028 [1.004, 1.053] | 0.992 [0.965, 1.021] |
| the 16 real ones | 0.991 [0.944, 1.036] | 0.946 [0.902, 0.992] |
| the 20 synthetic ones | 1.058 [1.035, 1.083] | 1.031 [1.000, 1.069] |

(runs 52957262475 and 52983967334; 52991343022 and 52996986848). One small
synthetic model still takes twice as long, 3 s instead of 1.5.

For the rest, the feature `highs_dual_proofs` restores 1.15.1's code. Of what
HiGHS has added since then to solve models faster, its cut generation as of
84acc16 was ported and measured, but is not here: on the 240 MIPLIB 2017
models (300 s, one thread) 99 are solved with it instead of 102, in 1.018
[0.999, 1.039] of the time, and the private suite takes 0.986 [0.966, 1.005]
(branch `highs-cuts-general`; runs 53093068442 and 53081791593).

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
| Local-MIP, a local search without LPs, before the root LP | `mip_heuristic_run_local_mip` (on) | MIPLIB at 300 s: 92 to 97 solved on one thread, 99 to 105 on four; good solutions sooner (primal integral 0.62 [0.53, 0.71]), a solution on 216 of 240 models instead of 204. The other threads, idle until the root LP is solved, search from other seeds: primal integral 0.89 [0.84, 0.94] at 60 s on four |
| A second thread races IPX against the simplex at the root, then runs graph LNS beside the search | `mip_concurrent_helper` (on) | 1.57 / 1.58 times as fast as one thread |
| From three threads: more LNS threads (up to the physical cores) and a parallel tree search | `threads`, `parallel` | 0.879 / 1.013 at four threads; 4 more MIPLIB models solved |
| In that search, a worker that is done early goes on with other nodes until every worker is done with its first one; HiGHS's wait for the slowest. A round takes at most an eighth more nodes than the tree has | off with `mip_deterministic` | the 153 MIPLIB models with a search tree, 300 s on four threads: 64 to 70 solved, time 0.962 [0.943, 0.981] |
| There each worker's LP takes all violated cuts that another worker's LP has, whatever their score; each LP only meets every n-th node and stayed weaker than the one LP of a single worker ([performance.md](./performance.md)) | always | the 153 MIPLIB models with a search tree, 300 s on four threads: 65 to 73 solved, time 0.947 [0.903, 0.985], with the other fixes to the shared cuts |
| From three threads on, the sub-MIPs of RENS and RINS run beside the tree search on threads of their own (at most a quarter of the threads), and at the root the reduced cost heuristic's beside RENS; in HiGHS the other workers wait for them | off with `mip_deterministic` | the 240 MIPLIB benchmark models, 300 s on four threads: 115 to 119 solved, time 0.982 [0.963, 1.001]; 186 other models of the collection: 127 to 130, 0.987 [0.967, 1.008] |
| Reproducible runs on several threads | `mip_deterministic` (off) | slower |
| LP re-solves of graph LNS go on with the values of the last one, updated for the bounds that changed | `mip_graph_lns_light_lp` (on) | 0.88 [0.83, 0.93] / 0.85 [0.80, 0.89] on two threads |
| LP factors are renewed by work done, over several re-solves | `mip_lp_refactor_clock` (on) | 0.961 on one thread, 0.958 / 0.953 on two |
| Root LPs of 10,000 rows or more switch to Devex pricing when steepest edge gets dense and is by far the dearest solve; sparse solves use a bitmap | `mip_root_lp_devex_density` (0.7) | 0.882 / 0.915 on one thread, 0.929 / 0.939 on two |
| LPs of MIPs of 10,000 rows or more are solved unscaled if the largest entries of their rows, and of their columns, are alike | `mip_lp_scaling` (off) | root LP instructions 0.82; 0.91 on 60 MIPLIB relaxations |
| Packing orbitopes are handled from the root on, in a fixed row order | `mip_symmetry_static_orbitopes` (on) | MIPLIB at 300 s: 91 to 93 / 92 to 93 solved |

**Infeasible LPs.** HiGHS drops a proof of infeasibility if rounding leaves
more than 1e-9 on the columns without a bound, however large the proof's
margin is, and can then end in "Unknown" (its latest branch does on `vol1`
with presolve off). Crestline keeps the proof if these columns would have to
be beyond 1e12 to close the margin.

**Rounding in cuts.** HiGHS rounds the numbers of a cut to the nearest
double. Crestline rounds them outwards: the side takes the largest value of
whatever is rounded or dropped, from the sum of the rows to the finished cut,
in conflict cuts and in proofs of infeasibility too. So a cut is valid as it
is stored, and the next one built from it starts without an error. Two
things come before the cuts: a model row whose numbers were rounded when
they were read or presolved gets an allowance of one digit per term
(`MipVecs::row_error`), and a row that counts as integral gets the integers
its coefficients stand for. Bounds that are infinite, and those that
propagation derives for continuous columns, still carry rounding errors.

**Time limits.** They also stop feasibility jump, sub-MIPs at any depth,
the LNS threads and the long loops of presolve.

**Left out:** HiPO and HiPDLP, the parallel simplex variants (SIP, PAMI),
iCrash, multi-objective solves, fixed-format MPS, and the C, C#, Fortran,
Julia and Python interfaces ([porting.md](./porting.md)).
