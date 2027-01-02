# Performance: Crestline against C++ HiGHS

Crestline makes the same floating-point operations in the same order as the
C++ HiGHS it was ported from, so on every case below both programs take the
same path: the same simplex iterations, nodes, objective and status. The
differences are in how fast each step runs.

Since 2026-10-17 that holds for crest built with `--features hyper_dfs`
(since 2026-10-23 also `highs_dual_proofs`)
and run with `mip_root_lp_devex_density = inf` (see the root LP section
below); the default build takes other paths.

## Method

`HIGHS_DIR=<HiGHS checkout> python3 bench/perf.py <C++ highs> <crest>
--reps 3 --miplib <dir of MIPLIB .mps.gz>`: single thread, each case run
alternately with both binaries, minimum CPU cycles of 3 runs
(`/usr/bin/time -l`) on an M1 MacBook (shared, so about ±2% is noise).
"Same path" compares iteration and node counts, objective and status.
C++: Release, clang (thin LTO). Crestline: `cargo build --release --bin
crest` (rustc 1.98, LTO). The cases are MIPLIB instances, Netlib LPs from
HiGHS's check/instances, LP relaxations of MIPLIB instances, and models
of the private suite: scheduling MIPs of one application (25 at first,
36 by late 2026; time-indexed on/off decisions coupled by chains of
equalities over time, some with ramp limits), run at `mip_rel_gap =
0.01` with a 180 s limit and 16 seeds on x86-64 and arm64 runners
(docs/benchmarks.md). Its models are not public and are not named here:
P1, P2, ... stand for the same model throughout this file.

## Current: crest against the C++ `highs` app (2026-10-10)

Every case same path. After the pass on the private suite below (`perf.py --reps 3`,
M1; the earlier 2026-10-10 figure, all 0.761, is within noise of this).

| Group | Geomean crest / C++ cycles |
|---|---|
| MIP | 0.846 |
| LP dual simplex | 0.730 |
| LP primal simplex | 0.916 |
| IPM (IPX) | 0.929 |
| PDLP | 0.950 |
| Read model (time_limit 0) | 0.383 |
| **All** | **0.764** |

Reading co-100.mps.gz and cygnet.mps.gz takes 0.33 and 0.36 of the C++'s
cycles (flate2/miniz_oxide inflate is no slower than zlib through zstr).

| Group | Case | C++ Gcycles | crest Gcycles | crest / C++ | Same path |
|---|---|---|---|---|---|
| MIP | air05 | 40.63 | 34.96 | 0.860 | yes |
| MIP | neos17 | 9.97 | 8.53 | 0.856 | yes |
| MIP | nu25-pr12 | 3.87 | 2.86 | 0.740 | yes |
| MIP | neos-911970 | 11.60 | 9.90 | 0.854 | yes |
| MIP | P4 | 15.99 | 13.71 | 0.857 | yes |
| MIP | P3 root | 28.76 | 26.46 | 0.920 | yes |
| LP dual simplex | 25fv47 | 0.39 | 0.31 | 0.788 | yes |
| LP primal simplex | 25fv47 | 0.59 | 0.57 | 0.969 | yes |
| LP dual simplex | 80bau3b | 0.31 | 0.22 | 0.718 | yes |
| LP primal simplex | 80bau3b | 1.38 | 1.14 | 0.825 | yes |
| LP dual simplex | greenbea | 1.40 | 1.05 | 0.752 | yes |
| LP primal simplex | greenbea | 4.90 | 4.74 | 0.967 | yes |
| LP dual simplex | perold | 0.16 | 0.13 | 0.805 | yes |
| LP primal simplex | perold | 0.25 | 0.24 | 0.966 | yes |
| LP dual simplex | stair | 0.05 | 0.05 | 0.827 | yes |
| LP primal simplex | stair | 0.05 | 0.04 | 0.862 | yes |
| LP dual simplex | air04 relaxation | 2.09 | 1.47 | 0.702 | yes |
| LP dual simplex | rail507 relaxation | 10.80 | 6.07 | 0.562 | yes |
| LP dual simplex | co-100 relaxation | 8.03 | 5.04 | 0.627 | yes |
| LP dual simplex | P3 relaxation | 26.48 | 22.27 | 0.841 | yes |
| IPM (IPX) | greenbea | 1.20 | 1.23 | 1.023 | yes |
| IPM (IPX) | 80bau3b | 0.76 | 0.72 | 0.947 | yes |
| IPM (IPX) | rail507 relaxation | 10.31 | 9.66 | 0.936 | yes |
| IPM (IPX) | co-100 relaxation | 15.78 | 13.07 | 0.828 | yes |
| IPM (IPX) | P3 relaxation | 5.40 | 4.99 | 0.923 | yes |
| PDLP | 25fv47 | 1.57 | 1.41 | 0.894 | yes |
| PDLP | greenbea | 5.44 | 5.41 | 0.995 | yes |
| PDLP | stair | 0.55 | 0.53 | 0.964 | yes |
| Read model (time_limit 0) | co-100.mps.gz | 4.26 | 1.40 | 0.328 | yes |
| Read model (time_limit 0) | neos-5052403-cygnet.mps.gz | 7.83 | 2.84 | 0.363 | yes |
| Read model (time_limit 0) | P3.mps | 0.45 | 0.19 | 0.416 | yes |
| Read model (time_limit 0) | P3.lp | 0.71 | 0.31 | 0.436 | yes |

## Where the gains come from

All of these keep every result bit for bit.

- **Model readers.** A byte-slice tokenizer without per-token allocation
  reads MPS and LP files 2-3x faster. The relaxation cases of co-100 and
  rail507 include their read; their simplex share alone is about 0.95-1.0.
- **File writers.** Solution, basis, MPS and LP writers format each number
  once (`{:.*e}`, no locale or stream machinery) and write 64 KB blocks.
  Wall time of writeModel / writeSolution / writeBasis, best of 3, seconds
  C++ -> Crestline; solutions are of the LP relaxation:

  | model | .mps | .lp | raw | pretty | glpsol raw | glpsol pretty | basis |
  |---|---|---|---|---|---|---|---|
  | P4 | 0.386 -> 0.220 | 0.506 -> 0.251 | 0.458 -> 0.095 | 0.464 -> 0.189 | 0.220 -> 0.061 | 0.514 -> 0.190 | 0.112 -> 0.050 |
  | blp-ar98 | 0.255 -> 0.181 | 0.327 -> 0.230 | 0.086 -> 0.015 | 0.081 -> 0.032 | 0.031 -> 0.013 | 0.107 -> 0.069 | 0.011 -> 0.004 |
  | 30n20b8 | 0.147 -> 0.078 | 0.202 -> 0.125 | 0.063 -> 0.007 | 0.097 -> 0.024 | 0.017 -> 0.006 | 0.131 -> 0.025 | 0.016 -> 0.004 |
  | 80bau3b | 0.029 -> 0.022 | 0.048 -> 0.018 | 0.050 -> 0.008 | 0.054 -> 0.013 | 0.042 -> 0.008 | 0.085 -> 0.016 | 0.007 -> 0.003 |

- **Simplex kernels.** A pass guided by a sampling profiler on the private-suite
  LPs, keeping the same floating-point operations in the same order
  (shares of profile samples of one run each):

  | Change | Effect |
  |---|---|
  | `re_index` by blocks of 4, unchecked writes | relaxation 0.986 cycles, -3.5% instructions |
  | `getValueScale` max in 4 lanes (NaN: serial) | `Dual::iterate` 2.35% -> 1.28% |
  | primal infeasibility by selects | `update_primal` 5.13% -> 4.10% |
  | CHUZR tests merit before infeasibility (one branch) | `choose_normal` 4.59% -> 3.75% |
  | CHUZC candidate test by a select | `choose_possible` 3.54% -> 2.48% |
  | dense PRICE result indexed by selects | `price_by_row_with_switch` 2.16% -> 1.25% |
  | per-thread pool for work vector buffers | P3: madvise 5.01% -> 1.92% |
  | `factorSolveError` keeps its work arrays | P3: madvise 1.67% -> 0.25% |

  Together: LP dual simplex 0.924, MIP 0.976, all cases 0.971 of the cycles
  before the pass.
- **Feasibility jump.** CSR in both directions; a variable's value, jump
  move and good-set slot in one struct, so updating a neighbour's move
  touches one cache line; no allocation per jump value; the scores of a
  constraint's old and new left-hand side computed once. Cycles of
  feasibility jump alone (with minus without, node limit 1, min of 3), C++
  -> Crestline: neos17 2.19G -> 1.42G, P4 2.22G -> 1.70G,
  gen-ip002 0.38G -> 0.22G, gen-ip054 0.20G -> 0.13G, markshare2 0.26G ->
  0.19G.
- **Presolve.** Probing and enumeration without per-probe call overhead:
  presolve on P4 takes 0.915 of the cycles it did before.
- **One LTO unit.** Everything from the model reader to the MIP search is
  one optimized Rust program, with no calls across a language boundary.

Tried and rejected (slower or no change): branchless factor solves (+7%
cycles; the zero/nonzero branch there is mostly predictable); software
prefetch in the dense triangular solves; caching the column end in the
hyper-sparse DFS; skipping zero terms of `update_dual`'s objective sum;
selects in the DSE weight update; a vectorized dense path for
`update_primal`; IPX maxvolume `find_largest` by vectorized passes.

## The private suite: profile and pass of 2026-10-10

Profiled with macOS `sample` (1 ms, call trees) and a SIGPROF PC sampler,
single thread, `mip_rel_gap = 0.01`:

- **LP-heavy solves** (the root LP of P5, the
  P3 root): the factor solves are about half of the time (dense
  FTRAN by U 15-21%, hyper-sparse solves 11-21%, BTRAN 8-13%, FTRAN by L
  5-7%), then `Dual::iterate`'s own work, PRICE by row and `re_index`.
  The factors are very sparse (on P1, L and U hold about 12k
  and 46k entries for 27k rows) while B^-1 is dense, so the solves are
  bound by loads, branch mispredictions (columns of 1-3 entries) and the
  pivot division, not by arithmetic.
- **LNS-heavy solves** (P1 to the end of its root, 53 s):
  80% is graph LNS, which solves about 6950 LPs of about 6 simplex
  iterations each. `Dual::iterate` is only 21% of the time: the rest of an
  LP solve is fixed cost, spread over many O(rows + columns) passes:
  rebuild (16.5%: recomputing duals and primals, factor accuracy check),
  `cleanup` (4.5%), scaling and unscaling the matrix (3.4%), the KKT check
  (3.2%), infeasibility and objective sums, bound and cost set-up (1-2.5%
  each). Domain propagation is 8% and cut separation 7.5%.

Landed (same paths; cycles, minimum of 3, crest after / before):

| Change | Effect |
|---|---|
| matrix scaling and unscaling by vector, without per-entry branches | P1 root 0.991 (with the next) |
| KKT check after a MIP LP: columns and rows in separate loops | (above) |
| `vector_hash`: whole 8-byte pairs without a `memmove` call per pair | P1 root 0.985 in all; other private-suite cases 0.99-1.00 |
| x86-64-v3 build (README) | 0.965 of the generic x86_64 build on native x86_64 (below) |

Tried and rejected on the private suite:
- Pivot divisions as multiplications when the pivot is a power of two
  (exact, so the same results): +1-3% cycles, the extra branch costs more
  than the division saves.
- Selects instead of branches on the basic/nonbasic flag in the
  infeasibility sums, on bound types in the cost perturbation, and
  bounds-check-free work bound set-up: no measurable change.
- (Path-changing) hyper-sparse/dense switch thresholds of the factor
  solves scaled by 0.5, 0.7 or 1.5: LP relaxation cycles over the 25
  private-suite LPs 1.010, 1.042, 0.979 (noise: the iteration counts move by
  as much).
- (Path-changing) IPX with crossover for the first root LP on one thread
  (`mip_lp_solver = ipm`, or a sequential version of the IPX race): 2.7
  times faster LP on P5, but the MIP is slower (1.31
  geometric mean on the suite, seed 0): the quick LNS search budgets its LP
  iterations by the root LP's simplex iterations, which IPX does not have,
  and the crossover vertex suits the dives less. With that budget
  decoupled, see `mip_root_lp_ipx` below: still slower overall.
- Concurrent FTRANs per dual iteration: not tried; a second core, when
  there is one, runs the LNS helper thread.

### `mip_root_lp_devex` (off by default; replaced 2026-10-17 by `mip_root_lp_devex_density`, below)

Devex pricing instead of dual steepest edge for the first root LP of the
MIP (not sub-MIPs), when it has at least 20000 rows (the MIP's LPs get no
exact DSE weights above that size anyway) and IPX does not race it (one
thread). Later solves use DSE. Dense B^-1 makes the DSE FTRAN expensive:
the LP relaxations of the 25 models of the private suite take 0.724 of the cycles
(0.32-0.52 on the ramp-limited models, 1.37 on P4).

Evidence (16 seeds, one thread, `mip_rel_gap = 0.01`, 180 s; instructions,
geometric mean over seeds of on / off, every run of both solved):

| Instances | Effect |
|---|---|
| 12 models of the private suite of at least 20000 rows that solve | 0.854 (P4 0.67, P8 0.71, ramp-limited models 0.73-0.95, P3 0.91; worst: one model 1.12) |
| 11 smaller models of the private suite | unaffected (with Devex there: 0.97 overall, P7 1.63) |
| P1, P2 (time limit) | mean gap 1.592% -> 1.632% and 1.198% -> 1.231% (mean incumbent 0.04% and 0.03% worse; seed spread is 0.2%) |
| MIPLIB with >= 20000 rows, 2 seeds, 300 s | ex9 even; app1-2, sorrell3, supportcase10 even; rd-rplusc-21 finds no solution in 300 s on either seed (off: 99.94% gap on both; its root LP is 700 iterations, so the change is B&B chaos) |

The suite of solved models of the private suite gets clearly faster, but the
time-limited models, where the incumbent at 180 s matters, do not, and one
MIPLIB instance lost its incumbent: so the option stays off.

## Graph LNS LP re-solves: pass of 2026-10-10 (later)

Profile (macOS `sample`, P1 to the end of its root, single
thread, `mip_rel_gap = 0.01`): graph LNS solves 6951 LPs of about 8.5
dual simplex iterations each. Per solve, on average, the dual values were
computed 2.75 times, the primal values 1.86 times, the factor's solve
error 2.7 times, the primal and dual infeasibility sums 3.7 and 4.7 times
and the costs set up 3.5 times; the matrix was scaled and unscaled once.
Only 66 of the 12366 rebuilds refactorized.

Landed (same paths: quick_check, the 100-node MIP log comparison, every
perf.py case):

| Change | Effect |
|---|---|
| The scaled matrix of the last solve is kept and swapped in while the matrix (compared bit for bit) and the scale factors are unchanged; the scale factors are powers of two, and the unscaled round trip is checked once | matrix (un)scaling 3.7% -> 0 (a 1% compare remains) |
| The factor's solve error is not recomputed when nothing it depends on has changed (the finished check right after the rebuild that ends a solve) | 18695 -> 12305 solve-error checks |
| The rebuild's infeasibility sums, read only by the log, are skipped without output | 25843 -> 13477 primal, 32535 -> 20170 dual infeasibility passes |
| No second unperturbed cost set-up after initialiseForSolve's; no recomputation of the dual values when no cost perturbation was made (solve start, cleanup) | 24453 -> 17927 cost set-ups |
| Cost and bound set-up, `HVec::tight` and computeDual's sums over slices (vectorized) | |
| Fix: the run that reads a model passed the Highs object to a clock callback that takes the engine (undefined behaviour, exposed by a layout change) | |

Instructions retired, deterministic (crest after / before, the cases of
the earlier pass): P1 root 0.902, P2 root 0.903,
P3 0.971, P4 0.997, P5 0.989, P10 0.989,
P6 0.974, another full-size model 0.914; geometric mean
0.954. Cycles (minimum of 3 alternating runs, on a heavily shared machine,
so indicative): 0.959, 0.893, 0.964, 0.997, 0.946, 0.949, 0.977, 0.912;
geometric mean 0.949. Profile shares on P3's root, before ->
after: graph LNS 86% -> 83%, rebuild 17.9% -> 16.8%, cleanup 4.3% ->
4.2%, scaling 3.7% -> 1.8% (mostly the compare), solve-error checks 6.0%
-> 4.8%, the dual iterations themselves 16% -> 21%.

Tried and rejected:
- Keeping the recorded dual values across an iterate restored after an
  infeasible LNS LP: only 186 restores, no measurable change.
- KKT check after a MIP LP by selects: within noise (-0.3% of samples).

### `mip_graph_lns_cost_perturbation`

Off, graph LNS's LP solves run the dual simplex without cost
perturbation. First measured on a heavily oversubscribed machine with
wall-clock limits (16 seeds): 0.888 of the instructions on the solved
private-suite runs, but the time-limited models looked worse (mean gap at 180 s
1.695% -> 1.745% on P1, 1.381% -> 1.481% on
P2), so it first stayed on. Measured again without the
load below: it is now off by default.

### `mip_root_lp_ipx` and `mip_root_lp_effort_from_basis` (off by default; 2026-10-10)

**How the heuristics depend on the root LP's simplex iterations.** The
first root LP's iteration count is stored as `firstrootlpiters` and is
also nearly all of `total_lp_iterations` when the quick graph LNS search
starts. From them:
- quick graph LNS: at most `min(3 T + 1000, max(T + 1000, 20000))` LP
  iterations, `T = total_lp_iterations` (so "one root LP's worth" on
  large models; the 20000 floor binds below `T` = 19000, i.e. on every
  model of the private suite but the ramp-limited ones and P4);
- deep graph LNS (root and tree rounds): `10 T + 5000`, where `T` now
  also holds the cut loop and the quick search;
- the flip search: `max(5000, firstrootlpiters)` per call; the LPs of
  randomized rounding / tryRoundedPoint: `max(10000, 2 firstrootlpiters)`;
  node LPs: `max(10000, 10 avgrootlpiters, 1.5 firstrootlpiters)`;
- HiGHS's own heuristics (`moreHeuristicsAllowed`, `heuristic_effort`
  0.05 of `total_lp_iterations` plus 10000 at the root, a ratio of the
  tree's LP iterations later): the root LP is a small part of these.

An LP solved by IPX counts no simplex iterations at all (crossover's
pushes are not counted), so with IPX at the root `T` is about 0: the
quick search gets 1000 LP iterations (on P5: 0
neighbourhoods instead of the 2 dives that reach 1%), the flip and
rounding LPs their floors. On two threads, when IPX wins the race, the
dual simplex's iterations up to the interruption are counted instead,
so the budget there depends on the race's timing.

**The budget.** `mip_root_lp_effort_from_basis` counts the first root LP
as `E` = twice the basic structural columns of its optimal basis, however
it was solved (`firstrootlpiters = E`, and the graph LNS budgets add
`E` less the counted iterations to `total_lp_iterations`). A dual simplex
from the slack basis must bring each of these columns in: it took 1.0-2.4
iterations per column on the 25 private-suite LPs (1.0-1.2 without ramp
limits, 1.4-2.4 with them and on P3, P4 and P8) and 1.0-1.4 on MIPLIB
(supportcase10: 12). The IPX crossover basis has as many basic columns
(within 3% on every private-suite LP), so the count does not depend on the
method. Rejected: rows (simplex iterations per row range from 0.006 on
sorrell3 to 1.1), time or work measures (not deterministic), crossover or
IPM iterations (no fixed relation to simplex work).
`mip_root_lp_ipx` solves the first root LP of the main MIP with IPX and
crossover alone (no race), when it has at least 10000 nonzeros.

**Root LP alone** (instructions to the end of the first root LP, presolve
included, deterministic): IPX / dual simplex is 0.39-0.58 on P3, P4
and P8, 0.40-0.75 on the full ramp-limited models, 0.53-0.68 on four small models,
but 2.2-2.8 on every model without ramp limits of medium or full size, 1.8 on
P1, 1.0 on P2; MIPLIB: supportcase10 0.11,
app1-2 2.1, sorrell3 1.35, rd-rplusc-21 1.12. IPX wins exactly where the
dual simplex takes many iterations per basic column (dense B^-1).

**MIP** (private suite, `mip_rel_gap = 0.01`, 180 s, seeds 0-15 at one
thread, 0-7 at two; instructions, geometric mean of per-instance
geometric means over runs all three configs solve, against (a) default;
the M1 was heavily oversubscribed by other benchmarks (load 20-190), so
the wall-clock limit cut runs short: the solved counts and the gaps at the
limit are noisy, configurations were interleaved so the load fell on them
alike):

| | (b) + effort from basis | (c) + IPX root + effort from basis |
|---|---|---|
| one thread, 23 models | 1.004 | 1.184 |
| ... P4, P8, P3 | 0.997, 0.997, 0.999 | 0.444, 0.822, 0.927 |
| ... full / medium ramp-limited models | 1.000-1.087 | 0.704-0.937 |
| ... 14 models without ramp limits | 0.995-1.012 | 1.087-2.315 (all worse) |
| one thread, runs solved (of 400) | 347 (a: 344) | 342 |
| one thread, P1 / P2 mean gap | 2.09% / 1.48% (a: 1.99% / 1.86%) | 1.97% / 1.60% |
| two threads, 23 models (instructions of both threads) | 1.020 | 1.032 (wall 1.288: (a) races IPX on the second core) |
| two threads, runs solved (of 200) | 184 (a: 184) | 184 |
| two threads, P1 / P2 mean gap | 1.60% / 1.26% (a: 1.62% / 1.22%) | 1.63% / 1.22% |

In a two-seed pilot, IPX at the root without the new budget was 1.72:
decoupling the budget recovers most of the collapse (1.72 -> 1.24 on
those seeds), and (b) shows the budget itself is neutral with a simplex
root. What remains is the root LP: IPX is 2-3 times dearer than the dual
simplex on the models without ramp limits.

MIPLIB (ex9, app1-2, sorrell3, supportcase10, rd-rplusc-21; 2 seeds,
300 s, `mip_rel_gap = 0.01`, one thread): (b) changes nothing; with (c)
supportcase10 ends at 81% and 94% (a: 100%, incumbent 21 against 70 on
seed 0), the others end as (a) (ex9 optimal, sorrell3 317%, app1-2 and
rd-rplusc-21 without a solution in all three).

**Choosing the method adaptively** (one thread): no feature known before
the solve separates the two groups (nonzeros per row: 3.4 without ramp limits, 3.6-3.9
for both winners and losers). A probe does better: after a quarter of the
rows' worth of dual simplex iterations, the basic structural columns per
iteration are 0.79-0.86 on the models where IPX wins and 0.86-0.98 where
it loses (0.76-0.83 on four small models, either way). A rule "IPX if
that ratio is below 0.85 and the LP has at least 20000 rows" would pick
4 of the 6 large IPX winners, about 0.97 of the suite's instructions, but the
threshold sits within 0.01 of misclassified models, was fitted on these
same 25 instances, and misses supportcase10 (0.997 basic columns per
iteration at 3000 iterations). Not implemented; on two threads the race
already makes this choice.

So both options stay off: IPX for the root LP wins only on the ramp and
P3, P4 and P8, and loses more on the rest. The effort-from-basis budget
is the right one to pair with any future non-simplex root (or the race),
and is neutral otherwise.

## Graph LNS cost perturbation: off by default (2026-10-10, evening)

### Method: paired runs without machine load

- **Runners:** `.github/workflows/bench-paired.yml` (run by hand, or by
  pushing a branch `bench-paired/*` whose commit sets the defaults)
  runs `bench/paired.py` on GitHub's x86_64 (`ubuntu-24.04`, crest
  built for x86-64-v3; AMD EPYC 7763/9V45/9V74, Xeon 8573C) and arm64
  (`ubuntu-24.04-arm`, Neoverse N2) runners, one solve at a time per
  4-vCPU runner, seeds x instances sharded over 16 runners per
  architecture. Every (instance, seed) runs all configs back to back on the
  same runner, so the pairs share a CPU model. The instances come from the
  private repository (a deploy key); the public logs
  print only hashed names, objectives, gaps and times.
- **Locally:** `CRESTLINE_INSTR_CLOCK=R` (macOS) makes the run timers count
  R * 1e9 retired instructions as a second (`proc_pid_rusage`), so a
  one-thread run stops at the same point however loaded the machine is
  (two runs of P1 to a 20 s limit gave the same log line for
  line). R = 5 here: 900G instructions for a 180 s limit.
  Chosen over process CPU time, which still varies with cache and
  memory contention and with P/E core placement, and over a work-unit
  counter, which would need effort estimates everywhere time is read.
- **Measures** (`bench/paired.py report`): per instance, differences
  B - A paired by seed with 95% t-intervals; time as the geometric mean
  of B/A over runs that both solve (interval in log space); gap at the
  limit; and the mean primal gap over the limit (Berthold's primal
  integral divided by the limit: the incumbent's gap to the best
  objective any run found, 100% before the first incumbent), which credits
  finding good solutions sooner.

### Results (one thread, `mip_rel_gap = 0.01`, 180 s)

Off against on, paired by seed: 16 seeds, the hardest models 32 on the
runners (16 on the M1).

| | x86_64 runners | arm64 runners | M1, instruction clock |
|---|---|---|---|
| solved models of the private suite (23), time, geometric mean of per-instance ratios | 0.920 | 0.896 | 0.888 (instructions, earlier 16-seed run) |
| instances whose interval lies below 1 / above 1 | 7 / 0 | 6 / 0 | |
| largest point estimate | a small model 1.046 [0.83, 1.32] | P7 1.043 [0.93, 1.17] | |
| runs solved in 180 s (of 400) | 372 -> 371 | 369 -> 371 | |
| P1: gap at 180 s (on: 1.47%, 1.54%, 1.60%) | -0.051 +- 0.046 | -0.072 +- 0.108 | +0.005 +- 0.105 |
| P1: mean primal gap (%) | -0.146 +- 0.103 | -0.344 +- 0.437 | -0.375 +- 0.189 |
| P2: gap at 180 s (on: 1.16%, 1.15%, 1.22%) | -0.014 +- 0.042 | +0.010 +- 0.039 | -0.013 +- 0.058 |
| P2: mean primal gap (%) | -0.010 +- 0.083 | -0.030 +- 0.050 | -0.123 +- 0.120 |

The ramp-limited models gain most (P10 0.747 and 0.691,
P6 0.761 and 0.670, P9 0.837
and 0.805), and their mean primal gap drops by 0.8-2.7 points (the
incumbent comes earlier).

Two threads (16 seeds, P1 and P2): gap at 180 s
+0.016 +- 0.040 and -0.047 +- 0.052 (x86_64), -0.021 +- 0.036 and
+0.012 +- 0.023 (arm64); mean primal gap on P1 -0.117 +- 0.180
and -0.248 +- 0.120; P2 solved in 7 -> 13 and 13 -> 11 of 16
runs. The 23 solved models on two threads (16 seeds, every run solves):
0.921 (x86_64) and 0.932 (arm64), 7 and 8 intervals below 1; one above,
P19 1.053 [1.023, 1.084] on x86_64 (a 0.35 s
solve; 0.967 on arm64; one in 92 intervals at 95% is what chance gives);
P10 0.559 and 0.563.

So the earlier "worse at the time limit" was the machine's load: without
it the hardest models are even or slightly better, and no solved model
regresses.

### Why (instrumented, M1, instruction clock, 4 seeds)

Per graph LNS LP solve, on against off:

| Model | dual simplex iterations | solves with a primal simplex clean-up | clean-up iterations per solve | iterations with a zero dual step |
|---|---|---|---|---|
| P5 | 78.8 -> 56.4 | 35% -> 0 | 19.4 -> 0 | 20% -> 50% |
| P6 | 40.0 -> 27.3 | 29% -> 9% (cost shifting) | 8.0 -> 0.4 | 13% -> 34% |
| P3, P7 | 22.5 -> 21.9, 6.0 -> 4.7 | 0 | 0 | 0 |
| P1 | 5.3 -> 6.0 | 0 | 0 | 0 |
| P2 | 9.9 -> 10.0 | 0 | 0 | 0 |

- **The saving** is on the ramp-limited models: removing the perturbation at the
  end leaves dual infeasibilities in a third of the LNS LPs, which the
  primal simplex then cleans up (a quarter of graph LNS's iterations), and
  the perturbed solves themselves take more dual iterations. Without
  perturbation half the iterations are dual degenerate, but there are
  fewer of them.
- **The hardest models:** (a) no degenerate stalls: zero-step iterations stay
  under 1%, and the longest LNS LP is about as long either way (1946 and
  1991 iterations). (b) no loss of diversity: neighbourhoods improving the
  incumbent 11/31 -> 15/39 per run on P1, 14/50 -> 14/44 on
  P2; graph LNS incumbents 45.5 -> 46.0 and 70.5 -> 57.8
  (the final gaps even). The LPs cost the same, the paths diverge: (c)
  noise, which the earlier wall-clock measurement on a loaded machine
  mistook for a loss.

Tried (as options, runners, 16 seeds) and rejected:
- A smaller perturbation (multiplier 0.05 in graph LNS): 0.976 (x86_64)
  and 0.948 (arm64), with one medium-size model 1.119 [1.034, 1.212]
  on x86_64: less than off and one regression.
- Keeping the perturbation but no primal clean-up
  (`max_dual_simplex_cleanup_level = 0` in graph LNS): the solve's
  unscaled refinement then re-solves the LP to remove the remaining dual
  infeasibilities, so the work is not saved.
- Perturbing only after a stall: no stalls to react to (above).

The C++ HiGHS perturbs these LPs: `bench/quick_check.sh` and
`bench/perf.py` run crest with `mip_graph_lns_cost_perturbation = true`
against the C++ app.

## Rust-specific pass of 2026-10-10 (bounds checks, PGO, FMA on x86-64-v3)

**Profile** (SIGPROF PC sampler, line level, M1): on the LP relaxation
of P3, `HFactor::ftran` (the dense U solve inlined) 25%,
`solve_hyper` 18%, `Dual::iterate` 7%, `ftran_l` 7%, PRICE by row 7%,
`update_primal` 4%, `btran` 4%; on P4 (MIP) the same kernels
plus feasibility jump 5%; on air05, cut separation is about 40%
(`aggr_add_row` 9%, `cmir_efficacy` 9%, gfk splay 4%).

**Codegen.** The factor solves were already unchecked (`get_unchecked`
under the documented HFactor invariant): the dense U loop is about 20
instructions per position (a gather, the |x| > tiny branch, the pivot
division, the fused axpy) with one predictable bounds check left. The
samples sit on the gather, the division and the axpy's loads and stores,
so the solves are bound by memory and mispredictions, not by checks.
What was left: per-edge checks and an `end[hi]` reload in the
hyper-sparse DFS, five checks per entry in `update_primal`, three in
`update_dual`, two in CHUZR.

### Same paths (every result bit for bit)

| Change | Effect |
|---|---|
| `solve_hyper`: per-position arrays sliced to the number of positions (one check covers all), the column end kept in a register during the DFS | instructions: P3 relaxation 0.975, P4 0.970, another full-size root 0.973 |
| `update_primal` dense/sparse loops over arrays sliced to num_row (no checks in the dense loop); `choose_normal`, `update_dual` sliced to a common length | a further 0.979-0.997 (a closure version was outlined by LLVM: +1-3% instructions; a macro keeps it inline) |
| `HighsLpAggregator::addRow` by the `double` overload of `add`, as the C++ (the `CDouble` one added a zero low part per entry) | air05 at 200 nodes 0.973 instructions |
| `bench/pgo_build.sh`: profile-guided build, trained on check/instances LPs (simplex, IPX, PDLP) and MIPs plus given models | see below |

The branch against main (same paths), CPU time: GitHub x86_64
(x86-64-v3) all 0.990 (MIP 0.989, LP dual 0.987, IPX 0.977), arm64
0.996; M1 cycles 0.998 (the M1 was shared with load 100+ for this pass,
so its cycle counts are about ±3%; instructions on the private-suite cases
0.956-0.974). The bounds-check work is worth about 1% in time: the checks
were predictable.

PGO against the plain build (same paths): GitHub x86_64 all 0.978 (MIP
0.977, LP dual 0.979, IPX 0.972, read 0.826, PDLP 1.055), arm64 0.972
(MIP 0.973, LP dual 0.963); M1 0.964 and the fixed-work private-suite cases
0.991. It needs training runs at build time, so it is a script, not the
default build.

### Numerics: fused multiply-adds on x86-64-v3 (kept, default)

`mul_add_c` now fuses wherever the CPU has FMA: aarch64 as before, and
x86_64 built with `target-feature=fma` (x86-64-v3). The
x86-64-v3 build then takes the arm64 build's paths: under Rosetta it
matches the clang arm64 C++ app on all of quick_check (73 solves, 166
command lines). `no_fma` keeps HiGHS's unfused arithmetic (gcc
`-ffp-contract=off`, the default x86_64 C++ build), and the CI oracle
builds with it, so it is unchanged. Fused against no_fma (other paths,
perf.py, GitHub): x86_64 all 0.966 (MIP 0.950, LP 1.00, IPX 0.858), arm64
0.956 (MIP 0.936, LP 0.99, IPX 0.840); the LP cases are even, the MIP
and IPX gains are path differences as much as arithmetic.

**The private suite suite, paired on GitHub runners** (`bench-paired.yml`,
main against this branch, 25 models x 16 seeds, 1 thread, 180 s, run
38082983814): arm64 (same paths) time 0.984 over the 24 instances solved
by both, every gap the same, primal integral slightly lower everywhere;
x86_64 (x86-64-v3, other paths through FMA) time 0.967, solved 371 -> 370
runs (P2 3 -> 2 of 16 within the limit), end gaps within
noise (P1 +0.016 ± 0.078%, primal integral -0.196 ± 0.141%).

### Numerics: tried and rejected

- Global contraction (`-C llvm-args=-fp-contract=fast`, which rustc
  honours): it would fuse inside `CDouble`'s Veltkamp split and error-free
  products, which need the unfused rounding; and on arm64 it adds only
  ~140 fused sites to the ~1640 the port has already.
- Reciprocal U pivots (multiply by stored 1/pivot instead of dividing in
  the U solves): the 25 private-suite LP relaxations took 1.014 of the cycles,
  0.998 per simplex iteration: the division is not on the critical path.
- Partial sums (four or two accumulators) in `HVec::norm2` (DSE weights),
  `update_dual`'s objective change, `cmir_efficacy`'s violation and norm
  and column-wise PRICE: LP relaxations 0.976 cycles (0.990 per
  iteration); private suite (16 seeds, 180 s, instructions, geometric mean
  over seeds then instances) 0.975 over 23 solved models, 363 against 362
  optimal runs, but P1 mean gap 1.771% -> 1.883% and MIPLIB (8
  instances, 4 seeds) 1.22, air05 1.25 over 6 seeds (5 slower; not the
  cmir or PRICE sums). Not a robust gain, so not kept.

## Graph LNS on unit commitment models: deep search gate, pool move, crossover (2026-10-16)

From the MIPFEAS study (MIPLIB 2017 unit commitment models; see
[graph-lns.md](./graph-lns.md)): one thread keeps `uccase9` at its
randomized-rounding incumbent (63% gap, optimum 10993) for 180 s, while
two threads reach about 12-17k, because the helper runs the deep graph LNS
search ungated. Cause: the quick search's root dive used its whole LP
budget (the dive did not check it), so the quick search tried no
neighbourhood, did not improve, and the deep search's gate ("quick search
improved and gap within 3x the target") stayed shut; the root cut loop
then takes the rest of the time.

Options off by default. Method as above (`bench-paired`
workflow: 25 models of the private suite plus `miplib/*.mps.gz` = uccase9, unitcal_7,
irish-electricity, buildingenergy; 16 seeds, `mip_rel_gap = 0.01`,
180 s, paired on one runner; local MIPLIB checks with the instruction
clock, R = 8).

**`mip_graph_lns_deep_early`** (one thread; a helper does this anyway):
the quick search's dives stop at its LP budget; if the quick search did
not improve the incumbent and the gap is above 3x the target, the deep
search runs before the root cuts on one root LP's worth of LP iterations
(at least 5000), and again while a round closes 1% of the gap.

| early against base, one thread, 16 seeds | x86_64 | arm64 |
|---|---|---|
| solved runs (of 464) | 389 -> 389 | 387 -> 387 |
| time, geometric mean over solved models | 1.000 | 0.999 |
| P5 (the dive cap) | 0.982 [0.971, 0.994] | 0.978 [0.967, 0.989] |
| P1 gap at 180 s / mean primal gap | +0.003 +- 0.006 / -0.011 +- 0.046 | -0.005 +- 0.011 / -0.010 +- 0.020 |
| P2 gap / mean primal gap | -0.001 +- 0.003 / -0.000 +- 0.022 | +0.001 +- 0.001 / +0.008 +- 0.019 |
| uccase9 gap (base 41.0% / 47.5%) | -5.2 +- 8.6 | -6.3 +- 8.7 |
| uccase9 mean primal gap | -6.1 +- 7.0 | -6.0 +- 6.9 |
| irish-electricity, buildingenergy, unitcal_7 | even | even |

On the private suite it fires on no seed (the quick search improves
there); the changes there come from the dive cap, which only shortens
dives (P5 2% faster). On uccase9 it fires on 2-3 of
16 seeds, and those go from about 30000 to 13149-13303 (the optimum is
10993); on the others the quick search improved the incumbent a little,
so the gate stays shut and the run ends at 27000-32500 as before (or near
11000 where the tree finds it). Two variants that also fire then were
tried locally and rejected on MIPLIB (47 instances, seed 0, 120 s,
instruction clock): firing whenever the gap is above 3x the target fires
on 23 (rail507 and neos-957323 no longer solved, sp150x300d 6.1 times
the instructions), and firing when the quick search closed under a tenth
of the gap fires on 9 (sp150x300d 6.1, beasleyC3 1.72, mzzv11 1.44).

MIPLIB (47 instances, seed 0, 120 s, instruction clock): it fires on 4;
air05 and app1-1 solve with 1.13 and 1.41 the instructions, qap10 1.01,
cvs16r128-89 ends at 29.35% instead of 27.96%. Local M1 on uccase9 (seed
0-3): 29842 -> 11904-13375; thor50dday (seed 0): 59092 -> 57298.

**Tried and rejected (code removed): a pool recombination move.** A
fifth deep-search move in the style of ReXi crossover: free the decision
columns where one of the last four incumbents disagrees with the current
one (a random part if more than the move's size, grown by breadth-first
search if fewer), fix the rest, search by branch and bound. Against base,
16 seeds, x86_64 / arm64: one thread, solved 390 -> 389 / 387 -> 385,
time 1.016 / 1.009, P2 solved 4 -> 2 / 3 -> 1, P1
gap +0.009 +- 0.059 / +0.026 +- 0.058; two threads, time 1.002 / 1.005,
uccase9 mean primal gap +1.3 / +1.0 points. The incumbents of a run differ
in a few columns (each came from a neighbourhood of the last), so the move
is mostly a BFS grown from recent changes, which the BFS moves already
cover.

**`mip_concurrent_crossover`** (existing, two threads): 1.116 (x86_64) and
1.126 (arm64) of the time on the solved models (P3 1.58 and 1.59,
P11 and its sibling 1.45-1.57), gaps at the limit even, uccase9's mean
primal gap +1.7 and +2.9 points. Stays off.

## MIP infrastructure outside the simplex: pass of 2026-10-16

**Profile** (macOS `sample` call trees and a SIGPROF PC sampler with the
link register, line tables; single thread, MIPLIB set at 30 s each, plus
models of the private suite). Shares are of each instance's samples:

- *Symmetry detection* (neos-4722843-widden: 65 s of a 120 s run, 39%
  of the profile): partition refinement probed a hash table of vertex
  hashes in every sort comparison (23%), and the leave graphs were hash
  sets of edges (7%).
- *Clique partition of the objective* (MIP setup; s100: 90% of a 100 s
  run, the MIP never started): a hash query per pair of candidate
  literals, 1.8e9 queries for 39 partitions of 10-20k literals.
- *Mod-k separation*: the GFk solve's splay-tree lookups while
  enumerating basic solutions (qap10 47%, cvs16r128-89 41%, cod105
  24%, air04 29% of modk); c-MIR efficacy evaluations (air04 29% of
  modk; not changed, see below).
- *Graph LNS decision columns*: scanned every row of every integer
  column, quadratic in the row length (rail507 9%).
- *Presolve*: dominated columns re-traversed the same few long rows'
  splay trees for every column (eilA101-2: 37% of a presolve that did not
  finish in 60 s); strengthenInequalities re-sorted all indices after each
  cover step (s100 10%); probing on co-100 is 76% of its 3.1T-instruction
  presolve, mostly activity updates in `do_change_bound` (57%) after
  clique implications.
- *Domain propagation* on the models of the private suite: 11% of P3's
  root, nearly all in graph LNS's flip-search screening, spread over the
  activity update and row propagation loops (no single hot line).

**Landed** (every change keeps the paths: quick_check, presolved models
compared byte for byte on 68 instances, MIP logs at 100 nodes on 64
MIPLIB and models of the private suite; instructions retired, M1, base = main):

| Change | Effect |
|---|---|
| Symmetry: vertex hashes in a dense array, leave graphs as sorted per-cell edge lists, the sparse-hash monomial of each cell once | neos-4722843-widden (30 nodes) 0.729 with the rest; detection 65 s -> ~13 s |
| Parallel rows/columns: the sparse-hash monomials once per index | small |
| Clique partition: a literal's neighbours from its cliques' entries via literal positions when cheaper than a query per candidate; candidates inside one clique of the literal need no search; same neighbours and query count | s100 setup about 150 s -> 15 s (first solution 61 s -> 31 s with the next) |
| GFk solve: basic solutions from sorted copies of the factor rows (the trees are rebuilt by the next fromCSC, so splaying them was wasted) | qap10 0.797, cvs16r128-89 0.794, neos-933966 0.857, air04 0.927 (100-200 nodes) |
| Graph LNS decision columns in linear time (per-row integrality flag, count of implied columns) | rail507 (200 nodes) 0.845 |
| Dominated columns: stored row positions cached per row with a matrix version | eilA101-2 presolve (no probing) 64 s -> 39 s |
| strengthenInequalities: only the cover's and the slack's reduced costs re-sorted, merged into the rest (a strict total order, so the same order) | presolve s100 0.577 (with the next), neos-957323 0.858 |
| CDouble two-product by one FMA where the CPU has it (arm64, x86-64-v3; Dekker's product elsewhere): both are the exact rounding error, so the same values | presolve 0.87-1.00, MIP 0.90-1.00 (ex9 0.897) |

Totals against main (instructions, same paths): widden 0.729, rail507
0.845, air04 0.927, qap10 0.797, neos-957323 0.933, cvs16r128-89 0.794,
neos-933966 0.857, P3's root 0.981; s100 presolve
0.577; the private suite at 100 nodes 0.99-1.00 (they are LP-bound).

**Runners** (`bench-paired`, main against this branch, 25 private-suite
models x 4 seeds, one thread, 180 s; run 38997905789): every one of the
100 pairs per architecture ends with the same primal and dual bound
(x86_64 built for x86-64-v3, so the FMA two-product is checked there
too; the pairs that differ in node count are the time-limited hardest models,
which get further in 180 s). Time, geometric mean over the solved models:
x86_64 0.994, arm64 0.992; largest ratio P4 1.013
[1.003, 1.024] on x86_64 (0.990 on arm64), smallest
P19 0.958 / 0.970. The private suite are LP-bound,
so the gains are small there.

**Tried and rejected:**
- c-MIR efficacy (`cmir_efficacy`) with the norm update by a select
  instead of the data-dependent branch: +5% instructions on air04, cycles
  even. The sum is a sequential chain of fused multiply-adds, so it cannot
  be split without changing results.
- A 4-entry most-recent cache of stored rows in dominated columns: no
  hits on eilA101-2 (columns alternate over all 100 rows); kept per row.

**Not done (leads):** dominated columns still scan the whole stored row
per column (eilA101-2: the rest of its presolve time is that scan and
probing); probing's activity updates after clique implications (co-100);
the flip search's screening refixes the open columns for every move
(order-dependent, so path-changing); symmetry `compare_current_graph`
(6% of widden) and partition refinement's `partition` (3%). Lead
instances that are LP-bound (neos-2978193-inde: 77% in node LP solves)
or have no symmetry found (fhnw-binpack4-48) are not helped by this pass.

### Follow-up (2026-10-17)

- **Dominated columns, landed (same paths):** the row cache also keeps
  each entry's column, value, integrality and signature, so the scan of
  a long row reads them in sequence (valid while neither the matrix nor
  rowpositions changes; a nested reduction switches to live reads).
  1.3e9 entries are scanned on eilA101-2, half of them reach the
  signature test and 0.04% pass it: the scan is gather-bound. eilA101-2
  presolve without probing 18.8 s -> 7.9 s (instructions 1.05);
  presolved models identical on 71 instances.
- **Probing on co-100, rejected:** the activity update's bound difference
  times the coefficient by a two-product alone when the difference is
  exact (it nearly always is; bit-identical, unit-tested): co-100 presolve
  1.022 of the instructions, 0.964 of the cycles (runs side by side, so
  within noise). Two-sums and the double-double comparisons of the
  activity update are the rest of that time.
- **fhnw-binpack4-48:** not a symmetry-detection cost. Its model is a
  2D placement with big-M disjunctions over items of different sizes, so
  the colour refinement leaves no cell of two or more columns and
  detection stops before searching (no log line). Proving infeasibility
  as SCIP does would need another technique, not a faster detection.
## Hot loops over slices (2026-11-04)

After the factor elimination loop (PR #62), the other hot loops of the LP
relaxations and presolve, profiled with a SIGPROF PC sampler (line tables,
inlined frames by `atos -i`). Same arithmetic: on 31 runs (LP relaxations,
check/instances LPs, MIPLIB and models of the private suite at 200 nodes, one thread and
two with `mip_deterministic`) every log is the same less time-triggered
progress lines, and the presolved models of all 58 local MIPLIB and 36
models of the private suite are identical byte for byte. Instructions retired (M1),
each change against the build before it unless noted:

| Loop | Change | Instructions |
|---|---|---|
| HFactor kernel: row/column delete search | blocks of 8 compared without branches, then the block (a plain `position` gained nothing) | cod105 relaxation 0.911 |
| kernel 2.2: pivot column to L | slices, marks and values unchecked | 0.951 |
| kernel 2.3: column to U | `extend_from_slice` | 0.998 |
| kernel 2.4.4: fill-in into the column (and the row copy's mark) | the marked rows zipped into the column's free space | 0.966 |
| kernel 2.4.5 / 2.5: mark reset and clear | unchecked over the pivot column's rows | 0.894 / 0.952 |
| kernel 2.4.6: `col_fix_max` | four independent maxima (the running `std::max` from 0 of the abs values is the largest non-NaN one in any order) | cod105 0.946 |
| dense row-wise PRICE | result scatter unchecked (`unsafe fn`: column indices below num_col) | rail507 0.954, dano3_3 0.962 |
| U solve (FTRAN/BTRAN) | result index push unchecked | P15 0.990, dano3_3 0.995 |
| dominated columns | row cache kept across unlinks (the stored entries less the zeroed ones); entries `checkDomination` rejects both ways by integrality and signature only count its checks (and are skipped once `allow_pred_bnd_analysis` is off); row and column facts hoisted, reread after a reduction | nw04: the pass 154G -> 68.6G (0.445); presolve 0.696 (cycles 0.705) |

(Kernel rows other than the delete search are left-one-out ratios, the
inverse of the build without that change, on cod105's relaxation.)
Totals against main: cod105 relaxation 0.721, MIP (200 nodes) 0.875 (2
threads 0.843), rail507 relaxation 0.955 (MIP 0.962), dano3_3 0.949,
ns1208400 0.970, the private-suite cases 0.957-1.006; nw04 presolve 0.696.

Tried and dropped (no change in instructions): unchecked accesses in the
FT update's FTRAN/BTRAN loops (0.999), forcing the kernel helpers inline.
Not changed: the dense U and L solves (already unchecked, bound by
gathers), dual CHUZR/CHUZC (another branch's work), clique merging in
probing (nw04, mzzv11: hash-tree intersections, not bounds checks).

Runners, against main (crest only, one thread; head runs 41764856951 miplib
and 41764862824 lp, main runs 41764859935 and 41764865343): arm64
(Neoverse-N2 throughout) MIPLIB solved 95 -> 94, shifted geometric mean
0.991 over the 94 both solved (cod105 0.91, nw04 0.91); the one lost,
tbfp-network, took 297.7 s on main (limit 300). LP set solved 232 -> 233,
0.996 (cod105 0.83). The x64 runs drew different CPU models for most
instances (AMD and Intel mixed between the two runs), so their ratios
(MIPLIB 1.008, LP 0.950; 17 and 87 same-CPU pairs: 1.027 and 0.996) and
their solved counts (94 -> 93, 232 -> 230, all changes at the time limit)
are noise. The private suite at 2 threads (run 41764868292, 36 models x 16 seeds,
paired): arm64 time 0.997, solved 552 -> 556; x64 0.987, solved 555 -> 556;
time to 1% and primal integral even on both.

## IPX against the HiGHS 1.15.1 release (2026-10-17)

bench-std's LP suite with `solver=ipm` (docs/benchmarks.md, run
38939646677) had crest behind the release binary: sgm 3.26 s against
2.98 (x64) and 3.24 against 3.14 (arm64), with neos-631710 4.9 times
slower on x64, neos-5049753-cuanza and neos-4763324-toguru about 2,
neos-4532248-waihi and chromaticindex512-7 about 1.6, and
irish-electricity's relaxation ending "Unknown" where the release says
"Optimal".

**Cause: floating-point paths, plus a small per-operation cost.**
- Not HiPO: the release's MIT static build (the one bench-std runs) is
  made without it (`HIPO` undefined in its HConfig.h), so `solver=ipm` is
  IPX there too. The Apache build has HiPO and runs it for `solver=ipm`.
- Not upstream or fork changes: IPX and basiclu in the pinned fork are
  v1.15.1's (the fork only added the Rust hooks).
- Paths. The release is built by gcc: on x86_64 without FMA instructions
  (generic x86_64), on aarch64 with gcc's contraction; crest fuses where
  clang does on arm64, also on x86-64-v3. IPX amplifies the last-bit
  differences into other iteration counts, other crossover work and, on
  toguru, another outcome (the release's IPM stops at "no progress" after
  48 iterations and the simplex finishes fast; crest's goes on for 135).
  Built like the release (`--features "libstdcxx no_fma"`, generic
  x86_64), crest takes the release's path on 243 of the 249 LPs (run
  38997054427, x64), solves the same 243 (irish-electricity "Optimal"),
  and takes 1.023 of its shifted time. Against that build, the default
  x86-64-v3 crest takes the median instance in the same time (1.002,
  normalised by the release on the same runner) but has a heavy tail:
  neos-631710 4.2 (166200 primal crossover pushes after 22 IPM iterations,
  against 12905 crossover iterations after 25), toguru 2.0, cuanza 1.9,
  chromaticindex512-7 1.5, waihi and roi5alpha10n8 1.4; sgm 1.038.
- Per operation, on the same path: 1.023 (x64), most on crossover-heavy
  LPs (savsched1, neos-3025225, cuanza, waihi: 1.15-1.20), where basiclu's
  hyper-sparse solves (DFS and triangular solve) and the starting-basis
  matching ran with bounds checks the C code does not have (M1: 1.22 times
  the C++'s instructions on savsched1, 1.27 on chromaticindex512-7).

**irish-electricity "Unknown".** On crest's path (and the C++ app's, same
path) IPX's crossover ends "imprecise", the simplex clean-up of the
presolved LP is optimal, and after postsolve the dual simplex on the
original LP stops twice at "possibly dual unbounded" without a proof of
infeasibility (the step is made taboo), returning with 5 primal
infeasibilities (max 3e-5) and status Unknown, which the final KKT check
keeps. On the release's path the same clean-up ends within tolerances and
the KKT check turns Unknown into Optimal. That is HiGHS behaviour on an
unlucky path, not a port difference (the no_fma build ends Optimal like
the release); left as is.

**Landed (same results bit for bit).**
- The starting-basis matching (`guess_basis`, and `symbolic_invert`'s):
  cs_augment searches the whole alternating tree again for every column
  that cannot be matched. A failed search's tree is closed (every row next
  to its columns is matched inside it), so no later augmenting path can
  use it: it is now marked dead and skipped. Same matching (a test
  compares it with plain cs_augment on random matrices). It was 40% of
  chromaticindex512-7's IPX time.
- Unchecked indexing (debug-asserted) in the matching, basiclu's `dfs` and
  `solve_triangular`, and the normal-matrix product, under the invariants
  of the model (row indices checked at load) and of the factorization.

M1 (loaded, one run each, IPX with crossover, cycles / instructions of
this branch against main, every case same path): rail507 1.001 / 0.986,
co-100 0.997 / 0.976, neos-1354092 0.886 / 0.870, neos-960392 0.894 /
0.879, app1-2 0.984 / 0.843, unitcal_7 0.904 / 0.897, neos-3988577-wolgan
0.921 / 0.880, chromaticindex512-7 0.633 / 0.750, P3
relaxation 0.971 / 0.946.

GitHub runners, bench-std LP suite with `solver=ipm`, this branch against
main built the same way (x86-64-v3 on x64), all of an instance on one
runner (run 38999699398): shifted time 0.976 (x64) and 0.981 (arm64) over
the 242 and 241 LPs both solve, every result the same; chromaticindex1024-7
and 512-7 0.64-0.71, neos-631710 0.69 (x64) and 0.81 (arm64),
gfd-schedulen180f7d50m30k18 0.84, nothing slower than 1.03. The private suite
suite on two threads (IPX in the root race; one thread never calls it),
main against this branch, 8 seeds, 180 s (run 39001306423): time 1.003
(arm64) and 1.008 (x64) over 24 instances, solved 190 -> 190 and 189 ->
190, gaps and primal integrals within noise (the ramp-limited models and P3, P4, P8,
where IPX wins the race, 0.95-0.99; P7 1.28 [0.91, 1.79]
and 1.08 [0.93, 1.27] is the race's timing noise).

Against the release afterwards (run 39003533706, same suite): x64 sgm
3.04 s against 2.89, 1.029 on the 242 both solve (was 1.062); arm64 3.05
against 3.04, 0.995 (was 1.015). The rest is the path tail above
(neos-631710 3.8 on x64, toguru and cuanza about 2 on both arches) and
irish-electricity.

**Rejected / not done.**
- Building crest unfused on x64 to follow the release's paths: the median
  LP is unchanged (1.002), the tail is a handful of LPs either way, and
  fused arithmetic is worth 0.95 on MIP and 0.86 on IPX in perf.py (see
  the Rust-specific pass); not a robust gain.
- More unchecked indexing in the crossover's ratio tests and updates:
  under 3% of savsched1's samples (the most crossover-bound LP), left.

**HiPO: not ported.** The release's Apache build (HiPO for `solver=ipm`,
falling back to IPX when it fails) against its MIT build (IPX), bench-std
LP suite, one thread, 300 s, run 38997266525 (stopped part way: 121 LPs
on x64, 33 on arm64): HiPO takes 1.42 (x64) and 1.27 (arm64) of IPX's
shifted time, median 1.13 and 1.17; it is faster on 15 of 121 and 6 of 33
(rmatr200-p5 0.3, roi5alpha10n8 and bab2/bab6 about 0.5) and far slower on
others (sorrell3 12, ns1116954 10-14, physiciansched3-3 6.5, qap15 4). On
x64 it ends without a status on 3 LPs and at the limit on 1 that IPX
solves (IPX times out on 1 that HiPO solves). A port would be HiPO's 11600
lines of C++ plus METIS (8200 lines of C), AMD (3600) and RCM (900), about
twice IPX (13000), and dense kernels that need tuning per arch. On the
models of the private suite IPX runs only in the two-thread root race (crossover
included, which HiPO uses too), and wins it only on P3, P4, P8 and the
ramp-limited models (see `mip_root_lp_ipx` above); one-thread solves never call it. So
a faster IPM would move a fraction of the root LP on a few models, and
HiPO is not faster on average.

## Root LP: Devex switch, bitmap sparse solves, CHUZR (2026-10-17)

### Where the root LP's time goes (M1, one thread, main)

First root LP of the MIP, after presolve; time per phase by timers in
`Dual::iterate`, samples by macOS `sample`.

| Model | rows | iterations | per row | us / iteration | DSE FTRAN | FTRAN (col + BFRT) | CHUZR + BTRAN | PRICE + CHUZC | rebuild |
|---|---|---|---|---|---|---|---|---|---|
| full size, no ramp limits (8 models) | 19.6-29.0k | 10.0-16.4k | 0.51-0.57 | 30-54 | 28-39% | 15-19% | 9-10% | 4% | 12-17% |
| medium size, no ramp limits (4) | 13.5-15.6k | 6.5-8.1k | 0.47-0.52 | 21-31 | 24-31% | 14-19% | 9% | 3-4% | 15-16% |
| P1 / P2 | 25.2k / 25.4k | 12.0k / 12.5k | 0.48 / 0.49 | 67 / 138 | 33% / 31% | 29% / 31% | 9% / 13% | 4% / 6% | 9% / 6% |
| full size, ramp limits (3) | 26.1-29.0k | 21.3-28.7k | 0.73-1.10 | 195-281 | 29-34% | 11-13% | 15-18% | 13-14% | 6-7% |
| medium size, ramp limits | 14.2k | 10.1k | 0.71 | 108 | 32% | 15% | 17% | 13% | 8% |
| P3, P4, P8 | 23.4-23.6k | 14.5-18.3k | 0.62-0.78 | 145-221 | 26-34% | 19-25% | 16-21% | 10-17% | 6-8% |
| small (5) | 5.2-6.1k | 3.3-6.3k | 0.55-1.19 | 23-72 | 25-27% | 17-22% | 10-20% | 5-11% | 10-14% |
| buildingenergy | 268k | 228.5k | 0.85 | 565 | 2% (HiGHS's costly-DSE switch to Devex fires) | 53% | 22% | 4% | 12% |

**Iterations or their cost?** Iterations per row vary 2x across the
suite (0.47-1.19), the cost of an iteration 10x (21-281 us at similar
sizes): the slow models are slow per iteration. On the ramp-limited models and
P3, P4, P8, B^-1 is dense (running densities: DSE FTRAN results 0.7-0.85 at
their peak, BTRAN 0.2-0.26, PRICE 0.4), so every solve is a dense one, and
the DSE FTRAN, on a dense row of B^-1, is the dearest (29-34%).
buildingenergy is the other way round: sparse results (column 2%, row
0.1%), but its hyper-sparse U solve visits 4 positions for each nonzero
it finds (the others cancel to zero), 43% of its samples, and CHUZR's
infeasibility list (45-58k rows, a third of them infeasible) 20%;
factorizations (44 ms each, every ~1700 iterations) 12%. So the work was
on cheaper iterations.

### Landed

| Change | Paths | Root LP effect (M1) |
|---|---|---|
| `mip_root_lp_devex_density` = 0.7: the first root LP (no basis, not a sub-MIP, at least 10000 rows; also the dual simplex of the two-thread race) switches from DSE to Devex once the running density of its DSE FTRAN results passes 0.7; later LPs start DSE from the weights it leaves (as after HiGHS's own costly-DSE switch) | changed where it fires: the ramp-limited models and P3, P4, P8 of the suite (on MIPLIB, 33 of 47 instances at seed 0 without the row gate) | instructions to the end of the root LP: full ramp 0.49-0.60, lambda 0.52-0.70, medium ramp 0.73; the rest unchanged |
| Hyper-sparse triangular solves (FTRAN/BTRAN, L and U) in the dense solve's order: the positions to visit are a bitmap, scanned a word at a time, set from the nonzeros as they are found; same results as the dense solve bit for bit (checked against a dense reference on every solve of several private-suite, MIPLIB and Netlib models). Cargo feature `hyper_dfs` keeps HiGHS's depth-first search, for the CI oracle | changed (sums in another order than HiGHS's DFS) | buildingenergy 128.4 s -> 89.3 s (U solve per call 91 -> 31 us); private-suite root LP time 0.92 geometric mean (0.74-1.14; iteration counts move by -16% to +14%) |
| CHUZR visits only the slots (rows, or list positions) that may hold a primal infeasibility: a bitmap superset kept by the primal updates and the infeasibility list, cleared as the scan finds rows feasible, rebuilt when unsure (rebuild, dense column, taboo rows) | same (iteration counts identical on all 25 private-suite root LPs; asserted against the plain scan) | buildingenergy 72.3 s -> 69.8 s, 0.92 instructions; private-suite even |

buildingenergy's root LP on the M1: 128.4 s (main) -> 69.8 s, 565 -> 277
us per iteration (252k iterations instead of 229k: another path).

### MIP: paired runs (`bench-paired`, 16 seeds, 180 s, `mip_rel_gap = 0.01`, 25 models of the private suite + 4 MIPLIB UC models)

Time: geometric mean of per-instance ratios over runs both solve; pg:
mean primal gap over the limit (percentage points). Head = this branch;
headinf = this branch with `mip_root_lp_devex_density = inf`. Runs
38997056005 (one thread), 38997060596 (two threads), at threshold 0.7
before the 10000-row gate (the gate only returns the five small models to
their headinf behaviour, below).

| one thread | x86_64 | arm64 |
|---|---|---|
| head / main, solved models | 0.914 | 0.884 |
| solved runs (of 464) | 390 -> 390 | 387 -> 388 |
| full ramp / P3, P4 and P8 | 0.74-0.91 / 0.62-0.84 | 0.75-0.91 / 0.68-0.84 |
| full models without ramp limits | 0.84-0.94 | 0.84-0.93 |
| P1 gap / pg | -0.009 +- 0.089 / -0.25 +- 0.15 | +0.007 +- 0.083 / -0.30 +- 0.12 |
| P2 gap / pg | -0.05 +- 0.06 / -0.27 +- 0.16 | -0.06 +- 0.07 / -0.27 +- 0.17 |
| buildingenergy gap / pg | -0.25 +- 0.17 / -22.1 +- 4.5 | -0.29 +- 0.19 / -23.2 +- 3.9 |
| irish-electricity, uccase9 | even | even |
| unitcal_7 (solved, 0.37% gap) | 1.37 [0.99, 1.89] (bitmap path; switch 1.00) | 1.35 [0.97, 1.86] |
| switch alone (head / headinf), ramp-limited + P3, P4, P8 | 0.75-1.02 | 0.80-1.04 |
| switch alone, small models (before the gate) | 0.91-1.22 (P7 1.22 [0.93, 1.60]) | 0.90-1.22 |

| two threads | x86_64 | arm64 |
|---|---|---|
| head / main, solved models | 0.931 | 0.931 |
| solved runs | 393 -> 393 | 396 -> 396 |
| switch alone (head / headinf) | 1.007 | 1.004 |
| buildingenergy gap / pg | -0.30 +- 0.19 / -26.2 +- 4.6 | -0.43 +- 0.19 / -25.3 +- 4.6 |
| unitcal_7 | 0.875 [0.82, 0.93] | 0.796 [0.65, 0.97] |
| worst model | P2 0.96 (8 solved) | P2 1.31 [0.88, 1.96] (12 solved) |

buildingenergy: the root LP ends 40-60 s earlier on the runners, so its
first incumbent comes earlier (mean primal gap down by 22-26 points) and
the gap at 180 s is 0.25-0.43 points lower.

MIPLIB sanity (47 instances, seed 0, 120 s, instruction clock R = 8, M1):
head (switch at 0.3) against main, 0.988 geometric mean over the 19
solved by both, solved 20 -> 21; the switch at 0.7 (no row gate) against
off: 0.976, solved 21 -> 22 (ns1208400 lost, cod105 and neos-933966
gained). perf.py (main -> head, M1 cycles): LP dual simplex 0.972, primal
0.933, IPX 0.992, MIP 0.952, all 0.971; P3 relaxation
0.666.

### Confirmation on the final head (10000-row gate), and P2

16 seeds, all 29 models, head against main: one thread 0.915 (x86_64) and
0.882 (arm64), solved 387 -> 387 and 387 -> 388, P7 0.99 /
0.97 (the gate); two threads 0.939 and 0.929, solved 396 -> 395 and 398 ->
395. The two-thread drop is P2 (12 -> 10, 14 -> 11 solved at 16
seeds), so it was rerun at 32 seeds with the parts separated: A = main,
B = the switch alone (HiGHS's DFS order, `hyper_dfs`), C = the dense-order
solves alone (`mip_root_lp_devex_density = inf`), D = both (the default).

| 32 seeds | | P2 solved | P2 gap (B-A) | P2 pg | P1 pg |
|---|---|---|---|---|---|
| one thread, x86_64 | B / C / D | 7 / 8 / 9 (A: 7) | +0.00 / -0.05 / -0.06 +- 0.05 | -0.03 / -0.28 / -0.28 | -0.01 / -0.34 / -0.33 |
| one thread, arm64 | B / C / D | 4 / 7 / 8 (A: 4) | -0.00 / -0.05 / -0.06 +- 0.05 | +0.02 / -0.24 / -0.23 | -0.03 / -0.38 / -0.35 |
| two threads, x86_64 | B / C / D | 21 / 20 / 20 (A: 19) | -0.01 / +0.01 / +0.01 +- 0.02 | +0.00 / -0.04 / -0.04 | -0.01 / -0.35 / -0.35 |
| two threads, arm64 | B / C / D | 24 / 26 / 24 (A: 18) | -0.00 / -0.01 / +0.01 +- 0.02 | +0.02 / -0.09 / -0.10 | +0.04 / -0.35 / -0.35 |

So the 16-seed drop was path luck; the dense-order solves are what improve
the two hardest models (their LNS LPs), the switch does not fire on them.
Cost per hyper-sparse solve on P2 (1 thread, 60 s, instruction
clock): bitmap 0.34 / 3.6 / 26 us against DFS 0.40 / 4.6 / 40 us for
results of under 16 / under 256 / more nonzeros, so the O(rows/64) scan of
the bitmap does not cost on its many tiny solves. unitcal_7 (MIPLIB) one
thread 1.35-1.39 [0.98, 1.92] (solve order; B&B path), two threads 0.79-0.81.

### Tried and rejected

- Switching at density 0.3: fired on 19 of 25 models of the private suite, including
  every full-size model without ramp limits, P1, P2, irish-electricity
  and uccase9 (late in the solve, where DSE costs little): one thread,
  switch alone, one full-size model 1.15-1.17 [1.03, 1.33],
  P7 1.39-1.40, irish-electricity primal gap +9.5-10.3
  points, uccase9 gap +21 +- 14 (arm64), P2 solved 4 -> 1.
  The density at which each model first passes 0.2-0.6 put 0.7 between
  the models without ramp limits (peak 0.18-0.48) and the ramp-limited models and P3, P4, P8
  (0.73-0.85).
- Devex from the start of the root LP (`mip_root_lp_devex`, removed):
  root LP instructions 0.42-1.10 (P1 1.10); after it the cut
  loop's near-optimal re-solves run Devex too (no DSE weights). The switch
  keeps DSE where it is cheap and leaves weights for the later solves.
- Packing U's start, end, pivot index and pivot value into one record per
  position for the depth-first search (a shadow copy, rebuilt on change):
  slower; the bitmap solve removes the visits instead.
- Refactorizing more often to keep the FT-updated U small (buildingenergy:
  U solve 52 us just after a refactorization, 100-170 us after 1200-2000
  updates): a factorization costs 44 ms, more than the solves save.
- Not tried: a faster factorization kernel (12% on buildingenergy), a
  second thread for PRICE or concurrent FTRANs (on two threads the second
  core races IPX on this LP and then runs the LNS helper), crash bases and
  presolve specific to the private suite (the slow models are slow per iteration, not
  by iteration count).

## Cut-based conflict analysis: tried and removed (2026-10-18)

Mexi, Serrano, Berthold, Gleixner and Nordström (arXiv:2410.15110,
INFORMS JoC 2025; on by default in SCIP 10) learn linear constraints
instead of bound disjunctions. Implemented as `mip_conflict_linear`
(c502896, ~230 lines in mip/conflict.rs): from the
row that detected the infeasibility, or the LP's dual proof, resolve the
latest bound change the row needs with the linear row that propagated it
(model row, cut, objective cutoff row, conflict of binaries), applying
the cMIR reduction of the reason (Proposition 2) when the plain
combination is not infeasible before that change, up to the first UIP;
the learned row, coefficient-tightened, goes to the cut pool as a
propagated conflict. HiGHS's graph-based conflicts and its proof cuts
(generateConflict) were kept, as in SCIP.

Two bugs in the first version gave wrong answers on 19 MIPLIB instances
(both arches): clique-table reasons are not the two-literal clique (the
reason literal reaches the fixed column through column substitutions),
and a combination that cancels to rounding noise was rescaled to a
garbage row. Without clique reasons and with cancellation below 1e-6 of
the terms' scale rejected, MIPLIB had no wrong answers.

**MIPLIB 2017 benchmark** (`bench-std`, 240 instances, one thread, 300 s,
crest against crestcl = crest with the option; shifted geometric mean,
shift 10 s; ratios over the instances both solve, 95% t-interval):

| arch | solved off -> on | sgm time off / on | time on/off, both solved | nodes on/off, both solved |
|---|---|---|---|---|
| arm64 | 95 -> 93 | 143.6 / 143.1 | 0.998 [0.953, 1.045] (89) | 0.937 [0.805, 1.092] |
| x64 | 96 -> 96 | 141.5 / 141.3 | 1.000 [0.956, 1.046] (91) | 0.939 [0.808, 1.090] |

**The private suite** (`bench-paired`, 25 models, 16 seeds, 180 s, gap 0.01,
geometric mean of the per-model time ratios on/off over the 24 models
with solved pairs):

| threads | arm64 | x64 | solved (arm64; x64) |
|---|---|---|---|
| 1 | 0.991 | 0.986 | 373 -> 373; 373 -> 373 |
| 2 | 1.003 | 0.992 | 381 -> 383; 378 -> 381 |

No model improved beyond its interval. P3 at one thread
0.919 [0.845, 1.001] (arm64), 0.920 [0.844, 1.002] (x64); none at two
threads (0.998, 1.009). P1 end gap -0.03 +- 0.10 (one thread),
-0.03 +- 0.06 (two): no effect. Regressions: P10, one
thread, primal integral +0.10 +- 0.06 (arm64) and +0.115 +- 0.06 (x64)
of 4.2; P9, two threads, end gap +0.026 +- 0.024 and
primal integral +0.073 +- 0.054 (arm64); the small models +0.5-1% time.

Why nothing for the private suite: its models search almost no tree.
P1 processes 2 nodes in 90 s and P3 1, so conflict
analysis of the main search hardly runs; their bound is the root's, not
the tree's (bound-limited means root-bound-limited here). What changed
came from sub-MIPs (graph LNS, RINS), where it only moved paths. On
MIPLIB, 6% fewer nodes (not significant) and no time gain. (Counted on
neos-911970 before the clique fix: a learned row from 12-40% of the
analyses; the rest stopped at once at a first UIP, a non-linear reason,
or a failed reduction.) Not tried: the mixed-binary
reduction of Section 6 (resolving non-relaxable continuous columns out of
the reason first), the remaining blocker on the continuous-heavy models.
The bench tooling kept: `bench/std.py` solvers `crestX` with options
`crestX:K=V` (A/B of a crest option in `bench-std`).

## IPX cleanup: primal phase 1 when the original LP ends Unknown (2026-10-17)

irish-electricity's LP relaxation with `solver = ipm` ended with status
Unknown (the `no_fma` build: Optimal). After IPX, crossover (imprecise)
and postsolve, the original LP has 3-7 basic variables infeasible by 5e-7
to 3e-5 (tolerance 1e-7). The dual simplex cleanup, scaled and then
unscaled, picks each such row, finds no entering column in the ratio test
(possibly dual unbounded), cannot prove infeasibility and makes the row
taboo, so it ends with status Unknown. Falling back to the primal simplex
as it stands does not help: since the squared infeasibility (9e-10) is
below the tolerance, it forces phase 2, shifts the five bounds, finds
itself optimal, removes the shifts and hands the same infeasibilities back
to the dual cleanup.

Fix: when the dual simplex on the unscaled LP ends Unknown with primal
infeasibilities, `solveLpSimplex` runs the primal simplex from that basis
with the forced phase 2 off, so it does a phase 1 (no bound perturbation:
the basis is near-optimal). irish-electricity: Optimal after 47 more
iterations, objective 2546254.5632 (dual simplex alone: 2546254.5633), max
primal infeasibility 8.8e-8. Only that failure takes the new path, so every
solve that ended otherwise is unchanged (the CI oracle matches the C++
app but for one IIS command line: on klein1 an LP of HiGHS's elasticity
filter ends Unknown, so HiGHS reports a reducible IIS; crest now finds an
irreducible one of 50 rows, marked as an expected difference). Rejected: accepting such a solution as optimal at a relative
tolerance (the residuals are absolute, and 300x the tolerance); the primal
simplex with its forced phase 2 (above).

Follow-up (2026-11-02): only the fallback's optimum is kept. On a root
LP relaxation of maxgasflow the phase 1 stopped after 0 iterations on
2.4e-6 of residual infeasibility and returned Infeasible for a feasible
LP; the MIP pruned the root and called maxgasflow infeasible, or optimal
1.1% past its optimum, on some seeds and builds (found by bench/fuzz.py,
docs/benchmarks.md). Any other result now ends Unknown, as in the C++
(whose KKT check then finds that LP optimal). Test: tests/unscaled_phase1.rs.
## MIPLIB instances where crest loses (2026-10-17)

From the bench-std baseline (docs/benchmarks.md): the instances where
crest trails SCIP 10 or HiGHS 1.15.1, run locally (M1, one thread,
300 s, seed 0 unless stated) with crest, the HiGHS 1.15.1 release binary
and SCIP 10 (pyscipopt; logs and statistics).

| instance | crest | HiGHS 1.15.1 | SCIP 10 | cause |
|---|---|---|---|---|
| graph20-20-1rand | time limit | time limit | 5.9 s | symmetry: SCIP fixes 666 columns in presolve (packing orbitope 52 x 37, its triangle) and solves a 340-column model; crest found the orbitope but only fixed below branched rows |
| neos-933966 (arm64) | time limit (120 s) | 33 s | | symmetry: packing orbitopes (as above) |
| decomp2 | 37 s | 2.8 s | 3.1 s | seed luck: seeds 1-6 2.8-37 s (HiGHS 2.5-5.3 s); bound at the root, first good incumbent from a sub-MIP. Rechecked 2026-11-03 (seeds 0-7, M1): both solve 7 of 8 at the root; crest's seed 0 (the default) and HiGHS 1.15.1's seed 3 need 138 and 448 nodes; the root bound (-160, the optimum) is the same, only whether a root sub-MIP finds -160 differs |
| neos-2978193-inde | 70 s | 18 s | time limit | seed luck: seeds 1-3 8-17 s (HiGHS 20-38 s) |
| neos-873061 | time limit | 129 s | time limit | seed luck: seeds 1-3 solve in 129-198 s (HiGHS: 116 s, two time limits) |
| neos-787933 | time limit | time limit | 1.7 s | presolve: SCIP's knapsack handler adds 61944 two-variable set partitioning rows and setppc aggregates them (1764 columns left; crest 63708) |
| enlight_hard | 9.6 s | 10.6 s | 0.03 s | SCIP recognizes XOR rows and solves them by Gaussian elimination |
| fast0507 | time limit | time limit | 248 s | presolve: SCIP's dominated columns fix 42291 (crest 36058), 20676 columns left (crest 26114) |
| fhnw-binpack4-4 | time limit (infeasible) | time limit | 21 s | tree search: SCIP needs 29753 nodes with 28195 propagation conflicts and node cuts (47k aggregation cuts applied); crest explores 355k nodes; without crest's tree restarts no change |
| CMS750_4, rocI-4-11, istanbul-no-cutoff, pk1, cod105, piperout-27 | 35-300 s | as crest (28-300 s) | 17-157 s | tree search (HiGHS and crest alike): no single component; mip_allow_restart off changes nothing material |

So the losses against HiGHS 1.15.1 are mostly seed variance (crest's tail
is longer on decomp2), and against SCIP the largest single cause that
fits HiGHS's design is symmetry handling at the root.

**Landed: `mip_symmetry_static_orbitopes` (default true).** An orbitope
with set packing (or negated packing) rows is handled as the packing
orbitope of those rows in the static order of their indices: right after
the first root LP the triangle above the diagonal is fixed on the global
domain (as SCIP's orbitope presolving), and nodes apply orbitopal fixing
in the same order (HiGHS uses the order of the branching rows, which is
incompatible with root fixings). Sorting the columns of a submatrix of
the orbitope is a valid reduction on its own. To fix early, symmetry
detection is finished after the first root LP (it was finished after the
root cut loop), so its task is now spawned after the analytic centre's.
In a main solver with a concurrent LNS helper (the private suite: more
than one thread and `mip_rel_gap >= 1e-3`) the detection runs on another
thread and is finished where it was (after the root cut loop; syncing
early would wait for it), and the triangle is fixed then. Off, crest is as HiGHS;
bench/quick_check.sh and perf.py set it off for the CI oracle.

Local (M1, 120 s, 55 MIPLIB instances, seed 0): only instances with
symmetry change path; same optimal values everywhere; graph20-20-1rand
solved in 118-167 s (was unsolved at 300 s), neos-933966 17 s (unsolved
at 120 s), piperout-27 37.8 -> 24.3 s, ns1208400 43.9 -> 34.2 s,
neos-911970 6.1 -> 4.3 s; neos-957323 34.7 -> 38.0 s.

**Runners.** bench-std MIPLIB (one thread, 300 s, run 39021753437,
against the baseline run 38939685629, whose crest takes the same paths
as main):

| arch | solved | sgm time (s) | wrong |
|---|---|---|---|
| x64 | 92 -> 93 | 143.9 -> 143.7 | 0 |
| arm64 | 91 -> 93 | 146.4 -> 143.2 | 0 |

graph20-20-1rand (x64 242 s, arm64 193 s) and neos-933966 (24 s, 19 s)
are newly solved on both; fast0507 on x64. The other x64 changes
(k1mushroom and neos-3004026-krka unsolved, eil33-2, radiationm18-12-05,
swath3, neos-957323 slower, supportcase33 faster) have the same node
counts as the baseline and ran on other CPU models (the x64 runners mix
EPYC 7763, 9V45, 9V74 and Xeon 6973P): load, not path; on arm64 those
instances are even.

bench-paired (16 seeds, 180 s; runs 39021754772 and 39021756191):
one thread, solved 371 -> 371 on both arches, time 0.999 (arm64) and
1.002 (x64), no interval above 1. The models of the private suite have a full
orbitope (1120 columns on P9) but no packing rows,
so their one-thread paths do not change. Two threads with the early
sync: solved 381 -> 382 / 377 -> 382, time 1.008 / 1.000, but
P9 1.032 [1.022, 1.042] on x64 (primal integral +0.08
points): the early sync waited for the detection running on the second
core and changed which task the helper took. Since then the early sync
is one-thread only (and never in the concurrent LNS helper), so
two-thread runs schedule as main. Rerun after rebasing on main (run
39094216794, two threads, 16 seeds): solved 379 -> 379 (arm64) and 377
-> 378 (x64), time 0.992 and 1.011, P9 1.008
[1.000, 1.016] on both, the largest interval P8 1.015
[1.005, 1.025] on x64; the private-suite orbitopes have no packing rows, so
these two-thread differences are scheduling noise.

**Early sync at 2+ threads without a helper (2026-11-03).** Until then
the early sync was one-thread only, so any MIPLIB solve at 2+ threads
(no helper at the default gap) fixed the triangle only after the root cut
loop. neos-933966 solved at the root in 24 s at 1 thread but took 108
nodes and 120-165 s at 2 and 4 threads and hit the limit at 3 and 8: the
root sub-MIP finds the optimum (318) only once the triangle is fixed
during the cut loop (without it, 328, then the tree). Now the late sync
is kept only where a helper runs. bench-std MIPLIB, 2 threads, 300 s,
main vs this (runs 41573824213, 41573825894): arm64 solved 94 -> 95, sgm
144.8 -> 143.3 s; x64 94 -> 93, 144.5 -> 141.5 s; no wrong answer. Path
changes (6 per arch) are those of the one-thread change: neos-933966
122-167 s -> 24-32 s (1 node), neos-911970 9.4 -> 2.7-3.5 s, ns1208400
53 -> 29 s, wachplan 240 -> 103-142 s, neos-873061 solved (162-186 s),
nu25-pr12 faster; graph20-20-1rand slower (221 -> 264 s arm64, 184 s ->
limit x64). The other x64 losses (neos-3004026-krka, neos-3216931-puriri)
keep main's node counts on arm64 and ran on a slower EPYC 7763: CPU mix.
bench-paired, 2 threads, 8 seeds, 180 s (run 41573822512): arm64 279 ->
279, time 1.004, t1 1.001 [0.996, 1.006]; x64 280 -> 276, time 1.009, t1
0.996 [0.990, 1.002], all four lost on P2, which runs the
same code (the helper is on) and is timing noise at 2 threads: rerun
with an A/A control (run 41608660717, 16 seeds, x64) head vs main 13 ->
12 solved, 1.043 [0.828, 1.314]; main vs main 13 -> 12, 1.154 [0.862,
1.545].

## Cheap B&B tweaks and implied integers from the literature survey (2026-10-18)

From the survey notes (crestline-bench/lit/core.md). Each was an option
on its own branch, screened locally (M1, one thread, 120 s, 56 MIPLIB
and target instances, main and variant side by side) and, if
promising, on bench-std (240 MIPLIB, one thread, 300 s, option off and
on at the same commit).

| change | screen (time ratio, shifted geometric mean; solved) | runners | verdict |
|---|---|---|---|
| strong branching lookahead 8 (stop after 8 strong-branched candidates without a better score; arXiv:2312.07041) | 1.012 (1.011 without neos-2978193-inde); 23 -> 23; binkar10_1 35.6 -> 53.9 s, enlight_hard 11.1 -> 23.0, irp 25.6 -> 37.5 | not run | rejected: HiGHS's budget on strong branching iterations already bounds it, and stopping early loses the better candidates |
| network implied integers in presolve (+-1 continuous columns, at most two per column, rows signed by union-find; arXiv:2504.07209) | 1.002 without neos-2978193-inde (93 -> 14 s with: all 20736 continuous columns become implied integer); 23 -> 23 | bench-std runs 39078267364 / 39078268540: x64 solved 90 -> 89, sgm 144.3 -> 146.4; arm64 91 -> 88, 145.5 -> 147.1; exp-1-500-5-5 2-3 s -> time limit, net12 and neos-3216931-puriri lose their solves, rmatr100-p10 2.5x; neos-2978193-inde 70-79 -> 12-13 s | rejected: implied integers change cut generation (c-MIR) and heuristics on network-flow models, and that costs more than it gains |
| Gomory cut history in the branching score (weight 1e-4; arXiv:2306.06050) | 0.989 without neos-2978193-inde; 22 -> 22. Runners, miplib-easy (runs 39097406609 / 39097407930): solved 64 -> 65 on both arches, sgm 28.9 -> 25.3 s (x64) and 27.3 -> 25.1 s (arm64); private-suite screen (run 39113570874): time 1.000 (arm64), 1.003 (x64), none of the hardest models worse | full MIPLIB (runs 39115313907 / 39115315327): x64 solved 92 -> 90, sgm 144.5 -> 145.1; arm64 92 -> 91, 146.1 -> 144.2; and a WRONG result on both arches: traininstance6 ends "optimal" at 28380 with dual bound 28379, beyond the known optimum 28290 (option off: 28290) | rejected: no gain over the full set; the wrong bound on traininstance6 is a latent bug in another component that this path exposes, to be shrunk with bench/mipdd.sh |
| separator backoff (a separator none of whose cuts entered an LP over 3 runs is skipped for 2..64 calls; arXiv:2311.05650) | 0.994 without neos-2978193-inde; 24 -> 24 (markshare_4_0 119 -> 83 s, neos-911970 8.4 -> 5.4 s) | not run (screen gain within noise) | rejected |
| strong-branching and pseudocost gains capped at the distance to the cutoff bound (2026-10-24; commit 454668a, branch sb-gain-cap) | local, 8 instances that lost time to the dual-proof fix, 300 s, run alongside other jobs: mas76 86 -> 22 s, gmu-35-40 276 -> 136 s, neos-4738912-atrato and sct2 from the time limit to 117 s and 249 s, the rest within noise | private-suite screen (run 40080166435): time 1.002 (arm64), 0.994 (x64), solved 65 -> 65; miplib-easy (runs 40080167844 / 40080169301): x64 solved 65 -> 66 but sgm 24.0 -> 24.9 s (markshare_4_0 44 -> 163 s, seymour1, swath3, dano3_3 slower), arm64 66 -> 66, sgm 24.7 -> 24.4 s | rejected: the local gains did not carry over to the screens; no full MIPLIB run (unclear screen, and the full runs vary by about +-3 solved) |
| at most 100 cuts per separation round, after the parallelism filter (2026-10-24; commit c4f26f0, branch cut-cap-100) | local: the same paths as main on most of the 8 instances (100 is rarely reached there); a cap of 1000 changed nothing | private-suite screen (run 40080166435): time 0.997 (arm64), 0.998 (x64), but solved 65 -> 64 on both arches (P2 no longer solved) and the end gap +0.009% | rejected: loses a private-suite solve; no miplib-easy run |

HiGHS already detects implied integers column by column (a continuous
column in an integral equation, or, dually, with integral rows and
bounds): on MIPLIB the network rule added such columns on 10 of 72
presolved models (neos-2978193-inde, binkar10_1, markshare2/4_0,
neos-911970, ns1208400 among them; none on the private suite).

## Deterministic two-thread runs: `mip_deterministic` (off by default; 2026-10-23)

On two threads (with `mip_rel_gap` >= 1e-3) the main solver runs a
concurrent LNS helper, and a run's path depended on the timing in three
ways: the root LP race (IPX against the dual simplex: on
P2, P6 and P8 the two
finish close together, and 1 of 3 local runs flipped), the race's
interrupted dual simplex iterations (added to the LP iteration count that
sets the LNS budgets), and the exchange of incumbents, bounds, root cuts
and the crossover partner between the two whenever they arrived. (One
thread is deterministic: the run-to-run log differences there are only the
node log's wall-clock throttling, `mip_min_logging_interval`; same paths
with `timeless_log = true` or `CRESTLINE_INSTR_CLOCK`.)

`mip_deterministic = true` (concurrent.rs `Det`): no root race (the dual
simplex alone), and the exchange on a work clock. Each side counts the LP
iterations of its thread's LP solves (sub-MIPs included, as they happen),
publishes its state at its sync points stamped with that count, and takes
the other's latest state of at most half its own count, waiting until the
other's clock is beyond it (never past the time limit: a time-limited run
still stops at a timing-dependent point). The two ratios must multiply to
less than 1, or both sides can wait for ever (1 and 2 hung). Off, the
paths are main's (quick_check; 2-thread private-suite runs on the instruction
clock give main's outcomes). CI runs neos-911970 three times on two
threads with it and compares node and LP iteration counts.

**Cost** (screen: 10 models, 8 seeds, 120 s, two threads, against main;
geometric mean of the time ratios of runs both solve):

| variant | arm64 | x64 | slowest |
|---|---|---|---|
| no race, work-clock exchange (= `mip_deterministic`) | 1.47 | 1.38 | P11 1.73-1.75, P4 1.67, P3 1.63-1.67, P13 1.46-1.48; P1 gap +0.08-0.10 |
| race kept, work-clock exchange, race effort counted as IPX's basic structural columns (not deterministic on close races) | 1.15 | 1.22 | P3 1.69-1.71, P11 1.64-1.66, P13 1.47-1.49 |
| race kept, race effort not counted | 1.63 | 1.71 | the ramp-limited models 2.2-2.6 (smaller LNS budgets) |
| IPX's basis whenever it solves (deterministic race) | 1.88 | 1.96 | P6 3.4 |

Solved: 67 -> 67 (both arches) for the first row. Runs 39970299772 and
39985883614.

**Follow-up (b), 2026-10-24: a clock with work outside LP solves.** Tried
(local, M1, two threads, `mip_rel_gap = 0.01`; wall time of single runs,
the paths deterministic): adding to the work clock per root separation
round (4-64 LP iterations per 1000 rows), per node (4-16 per 1000 rows),
per 1000 propagated rows (1-16), per graph LNS iteration (4-64 per 1000
rows), live simplex iterations (the clock moves during an LP solve, not
only at its end), and other ratios (main 0.5-3, helper 0.3-0.9), with
and without the root race (the race counted deterministically). Best
(race kept, separation 4): P3 6.4 s off -> 9.0-11 s, 
P11 1.21 -> 1.34-1.57, P13 1.05 ->
1.52-1.56, P5 6.1 -> 7.1-7.6, P8 1.31 -> 1.38,
P10 6.3 -> 6.3. Without the race add the race's own cost
(P4 1.8 -> 2.7 s). No setting comes near 1.1x, so no runner
screen. Why: the helper's graph LNS finds its solutions in bursts and,
off, the main solver takes each at once during its quick search and root
separation; deterministic, it takes them at most at half its own work,
and the helper's work does not run at a steady rate (a root LP re-solve
adds thousands of iterations at once, LNS screens add none), so no
weighting keeps the two clocks in step with time. Weights that help one
model hurt another (live iterations: small_pert 1.57 -> 1.34,
P13 1.56 -> 1.81). Nothing kept.

**A crash found on the way: a linker bug, not undefined behaviour.** With
the deterministic check inlined into import_root_cuts, the macOS release
build crashed at the root (every MIP, even egout on one thread with the
option off) in evaluate_root_node: the load of the C++ function table
pointer read address 0x10032d000 instead of 0x10032d018. The LTO object is
right (`ldr x8, [x21, pageoff(__MergedGlobals + 0x18)]`, an
ARM64_RELOC_PAGEOFF12 with ARM64_RELOC_ADDEND 0x18); the linked instruction
has offset 0: ld-prime of the Xcode 15.0 Command Line Tools (ld 1015.7,
installed here) dropped the addend. Linked with `-Wl,-ld_classic` the
same object runs; so do builds without LTO, with nightly, under
AddressSanitizer and with debug assertions (other code layouts).
`bench/macho_reloc_check.py` checks every such relocation of a build: 1
mismatch in that build, 0 in main. Linux (CI, runners) is not affected.
The check stays in a non-inlined function (root_cuts_taken); the fix is
newer Command Line Tools (26.x are available here).

**Why it costs: a stale clock in root separation.** The main solver's
clock barely moves during root separation (few LP iterations per round,
the time is in the separators), while the helper's runs ahead in graph
LNS. Taking the helper's state at half the main solver's count then means
the helper's state from seconds before: on P3 the helper's
solutions reached the main solver 3-5 s late, though it waited only 0.1 s.
Other ratios (main 0.5-4, helper 0.2-0.9) and weighting iterations by LP
rows did not help locally. To revisit: a clock that also counts the work
outside LP solves (separation rounds, propagation, nodes), so the two
clocks run at similar rates in time. Also a candidate for the default
path: counting the race's effort deterministically (the second row) keeps
the race's speed and removes the iteration-count nondeterminism.

## Wrong optimum on traininstance6: dual proofs dropped tiny coefficients (2026-10-24)

Found by the Gomory-history experiment above, then on main itself:
traininstance6 (MIPLIB 2017, optimum 28290) ended "optimal" at 28380
(Gomory branch, seed 0), 29090 (Gomory branch, seed 1) and 28350 (main,
random_seed 9); main's seeds 0-8 were right.

Diagnosis (seed 1, the 77 s case):
- dumping the presolved model at each restart: the model after the
  first restart still has optimum 28290 (crest and SCIP), the model with
  the cuts in the LP at the second restart has 31780: a cut was invalid;
- checking each cut added to the pool against an optimum of the
  restart-1 model (rounded to integers, exactly feasible): the first
  violating cut is a conflict from generate_conflict, called by
  add_infeasible_conflict after an infeasible strong-branching LP;
- the dual infeasibility proof behind it, sum a_j x_j <= 5.10e-5 with 47
  coefficients of about 1.1e-6, is violated by that optimum (5.21e-5):
  storeDualInfProof (and computeDualProof) drop coefficients below
  epsilon (1e-9) instead of moving them to the right-hand side with their
  bound. One of them sits on a column with bound ~29000, so dropping it
  strengthens the proof by ~3e-5; the cover cut derived from the proof
  then excludes every optimum. (HiGHS has the same code; its
  checkDualProof is disabled.)

Fix: tiny entries move to the right-hand side with their global bound, as
the entries below feastol already did (no proof if that bound is
infinite). The cargo feature `highs_dual_proofs` keeps HiGHS's behaviour,
for the CI oracle. traininstance6 with the fix: 28290
on main seeds 0-3 and 9, and on the Gomory branch's seeds 0 and 1.

Screens (runs with an option, since replaced by the feature): the private suite (run 39985670699) time 0.995 on both arches, none of
the hardest models worse; miplib-easy, off against on at the same commit
(runs 39985674652 / 39985678322): x64 solved 66 -> 64 (neos-1456979 289 s
and tr12-30 193 s now at the 300 s limit), sgm 24.6 -> 23.8 s; arm64
66 -> 66, 24.1 -> 24.1 s; no wrong result.

Full MIPLIB, off against on at the same commit (runs 39990345509 /
39990349399): x64 solved 95 -> 90, sgm 140.6 -> 143.4 s (lost 30n20b8,
csched008, dano3_5, neos-1456979, neos-3216931-puriri,
neos-4738912-atrato, sct2, tr12-30, most of them past 250 s already;
gained fast0507, neos-787933, wachplan); arm64 94 -> 92, 144.2 -> 145.5 s
(lost csched008, neos-4738912-atrato, sct2; gained fast0507); no wrong
result either way. A cost of about 1-2% in sgm, taken for a correct
proof: the old proofs were stronger only because they were invalid.

Replaced (2026-11-01) by the upstream fix, HiGHS PR #3223 (docs/upstream.md):
entries are dropped only when below epsilon over the whole domain, sums
use exact products, and extractCliquesFromCut uses a tolerance of at least
epsilon / |coefficient|. `highs_dual_proofs` now keeps all of 1.15.1's
arithmetic. Against main: traininstance6 28290 on seeds 0-11 (seed 5 rerun
without a limit: the 1200 s runs of both builds hit it on a loaded Mac); traininstance2 no
wrong bound on seeds 0-11 (all at the limit). The private suite screen, 1 thread
(run 41314347064): time 0.994 arm64, 1.009 x64, solved 65 -> 67 on both;
2 threads (run 41314349451): 0.956 arm64, 0.974 x64; none of the hardest
models worse beyond noise. miplib-easy (runs 41314351665 / 41314353998 for main):
66/66 solved on both arches (main x64 65: neos-1456979 solved again),
paired shifted time ratio 1.014 arm64 (1.007 without markshare_4_0), x64
same-CPU pairs 1.015 (0.997 without it); no wrong result.

## Root LP profile after PR #9; bitmap solves for denser results: rejected (2026-10-24)

Profile of the root LPs on main (macOS `sample`, self time inside the
simplex solve, each instance weighted 1): 18 private-suite roots: dense FTRAN
(`HFactor::ftran`, the U solve inlined) 23%, bitmap sparse solves 22%,
factorization 10%, `Dual::iterate` 8%, row PRICE 6%, FTRAN L 4%; 26
MIPLIB benchmark roots: dense FTRAN 20%, row PRICE 14%, `Dual::iterate`
12%, factorization 8%, column PRICE 7%, sparse solves 5%, FTRAN L 5%. DSE
weight updates are under 1.5%.

**Tried: bitmap solves up to k times HiGHS's hyper-sparse thresholds.**
The bitmap solve gives the dense solve's results bit for bit, so it can
take solves that HiGHS's rule makes dense; adding the dense solve's
synthetic tick keeps the refactorization points, so every path is the
same (logs identical on check/instances and 72 MIP models at 50 nodes).
Root LP instructions on the M1, against main:

| k | 1.5 | 2 | 3 | 5 | unlimited |
|---|---|---|---|---|---|
| private suite (19) | 0.972 | 0.960 | 0.954 | 0.957 | 0.984 |
| MIPLIB (25) | 0.993 | 0.990 | 0.986 | 0.987 | 1.030 (qap10 1.22) |

(neos-5052403-cygnet's root LP: 953 s -> 440 s on the M1.) But the
runner screen at k = 3 (same paths, so time only) shows no gain: the private suite's
screen 0.996 (arm64) and 1.015 (x86_64; the ramp-limited models 1.02-1.03
slower), bench-std miplib-easy 0.998 and 1.015. On x86_64 the dense loops
over moderately dense vectors beat the bitmap's word scan and gathers, and
on arm64 the instruction saving does not show in time. Not kept.

## Factor solves by call site and kernel (2026-10-24)

Main of 2026-10-24, one thread, 120 s, `mip_rel_gap = 0.01`, samply at 1 kHz,
stacks expanded through inlining (share of all samples):

| | P1 | P2 | P3 | P5 | P4 |
|---|---|---|---|---|---|
| factor total | 25.0% | 42.3% | 42.3% | 54.3% | 45.0% |
| DSE FTRAN | 6.2 | 11.3 | 13.7 | 17.9 | 7.8 |
| column FTRAN | 4.2 | 10.5 | 10.0 | 8.0 | 10.8 |
| row BTRAN | 2.5 | 7.3 | 5.7 | 18.8 | 14.7 |
| compute_primal / compute_dual (rebuilds) | 7.5 | 5.9 | 5.4 | 1.9 | 0.8 |
| BFRT FTRAN | 0.4 | 1.4 | 1.5 | 0.9 | 3.7 |
| refactorization (build) | 1.3 | 2.0 | 2.8 | 5.0 | 5.9 |
| update | 0.3 | 0.5 | 0.6 | 1.0 | 1.3 |
| kernel: dense U (solve_u_sparse) | 9.3 | 15.2 | 13.9 | 15.6 | 10.2 |
| kernel: bitmap sparse solves | 5.2 | 10.8 | 11.2 | 10.2 | 12.9 |
| kernel: FT row etas (ftran_ft, btran_ft) | 4.6 | 7.6 | 8.5 | 5.1 | 4.3 |
| kernel: dense L (ftran_l, btran_l) | 3.3 | 5.1 | 4.1 | 16.2 | 9.6 |
| kernel: HVec clear/tight/pack/re_index | 0.9 | 1.0 | 1.1 | 1.2 | 0.7 |

The hottest lines are the dense U loop's load of the pivot entry, its
division by the pivot and its store of zero to an entry below the
tolerance (each 2-4%), axpy_unchecked's scatter, and the FT row etas'
gather (a chain of fused multiply-adds whose order is fixed). The bounds
checks, clearing and copying are gone already (the port made the sparse
solves unchecked); what is left is memory and latency bound with a fixed
arithmetic order. The dense-or-bitmap choice is the root LP work's
(crestline-rootlp), not touched here.

Tried, not kept:
- Not storing the zero when the entry is already +0.0 (dense L and U
  loops): same paths, 1.003-1.009x the instructions and 0.994-1.024x the
  cycles on six models (the branch costs more than the store).
- Multiplying by a cached reciprocal of the U pivots instead of dividing
  (changes the last bit, so the paths): root LPs alone (P5,
  P2, P3) took 9-14% more simplex iterations
  (23713 -> 26956, 20012 -> 21553, 19720 -> 22511) and 21-34% more cycles;
  the division is not the cost it looks.

## Refactorizations in node and sub-MIP LP solves (2026-10-24)

What refactorizes, and why. This was measured with temporary counters on
every factor build, keyed by the trigger, and with timers on the dual
simplex's iterations, rebuilds and whole solves (1 thread, 1% gap, 120 s,
main of 2026-10-24):

| model | nodes | LP solves | LP time | refactors | refactor time | of which cut changes | node-basis restores | in-solve: synthetic clock / numerical / other |
|---|---|---|---|---|---|---|---|---|
| P1 (120 s limit) | 181 | 14727 | 75.3 s | 231 | 1.46 s (1.9%) | 86, 0.64 s | 7, 0.05 s | 109 / 16 / 13 |
| P2 (120 s limit) | 202 | 10543 | 94.5 s | 502 | 3.05 s (3.2%) | 78, 0.53 s | 14, 0.09 s | 328 / 66 / 15 |
| P3 | 1 | 1663 | 12.2 s | 108 | 0.48 s (3.9%) | 30, 0.18 s | 5, 0.02 s | 72 / 1 / 0 |
| P5 | 1 | 489 | 15.9 s | 157 | 0.78 s (4.9%) | 1 | 3 | 152 / 1 / 0 |
| P4 | 1 | 15 | 2.7 s | 57 | 0.18 s (6.5%) | 0 | 3 | 54 / 0 / 0 |
| air05 (sub-MIPs: 1148 solves, 1.6 s) | 1 | 445 | 1.9 s | 407 | 0.11 s | 61 | 7 | 338 / 0 / 0 |
| neos17 (sub-MIPs: 2904 solves, 0.8 s) | 35 | 1664 | 0.5 s | 262 | 0.02 s | 97 | 31 | 133 / 0 / 0 |

"Cut changes" are added or deleted rows. HEkk clears itself on either,
and the next solve builds the factor from scratch. "Node-basis restores"
are setBasis calls (new basis). The sub-MIPs refactor mostly on restored
bases, e.g. 811 of neos17's 1218, but cheaply (0.05 s). So on these
models refactorizations cost 2-6% of the LP time, the cut-change ones
0.5-1.4%, and restores almost nothing. Extending the factor with the new
slacks (HFactor::add_rows is ported but unused, like HiGHS's
kExtendInvertWhenAddingRows) could save at most about 1%, and that is
below what the screens can see. It was not tried.

The cost is elsewhere in each solve. On P1 the 75.3 s of LP time
splits into iterations 35.2 s, rebuilds 17.2 s (computing the primal and
dual values: dense FTRAN and BTRAN on these models) and other work in the
solve 22.9 s. A sampled profile of the LP solves shows two items:
- The KKT and infeasibility checks of the unscaled solution after each
  solve: lp_kkt_check 4.7% plus get_unscaled_infeasibilities 2.3%.
- factor_solve_error at 4.3%. That is the test solve (an FTRAN and a
  BTRAN of a random 50-nonzero vector) that decides whether a rebuild at
  a possible optimum may skip the refactor. It runs at every such rebuild
  and almost never asks for a refactor: 0 of 10765 checks on P2, 1
  of 12116 on P1, 0 of 3760 on P3, 2 of about 30000 on
  9 MIPLIB models. The factors it checks carry about 1200 updates on the
  models of the private suite. The check cost 3-5% of the LP time on the private-suite
  models, neos17, neos-911970 and nu25-pr12.

Lever tried (5bd271e): a check that
passes covers the next 50 updates of the same factor, and a new factor
is checked again.
- Local runs: the same nodes, LP iterations and objective as main on the
  P3, P5, P4, neos17, neos-911970,
  nu25-pr12 and air05 (to 1% gap), and on P1 and P2 to 60
  nodes. Time 73.96 / 75.60 s and 50.63 / 51.97 s on the two node-limited
  models, about the same on the rest.
- CI's oracle job matches the C++ app without a feature to restore the
  old check.
- The private suite screen (run 40084214640): per-instance time ratios 0.96-1.007,
  most 0.98-0.99. The geometric mean shows 1.016 (arm64) and 1.015 (x64)
  only because of P2's one solved pair (1.28). t1 0.993
  (arm64), 0.989 (x64); P1 t1 0.978 on x64.
- miplib-easy (runs 40084216316 / 40084218091): x64 solved 65 -> 66
  (tr12-30), sgm 25.3 -> 25.4 s; arm64 66 -> 66, 25.0 -> 24.2 s; no wrong
  result.
- Full MIPLIB (runs 40100258558 / 40100260501): x64 solved 92 -> 95, sgm
  144.9 -> 143.0 s; arm64 93 -> 94, 145.2 -> 144.6 s; no wrong result.
  Kept (default).

The two other per-solve costs were looked at for a path-preserving cut,
and neither has one:
- The KKT pass after each LP run (lp_basic_infeasibilities, through
  callLpKktCheck; 4.7% of LP time on P1) feeds info fields the
  MIP acts on. After every optimal node LP, LpRelaxation::run classifies
  the result by max_primal_infeasibility and max_dual_infeasibility.
  perform_aging and the dual proofs test max_dual_infeasibility, and
  compute_lp_degeneracy uses its exact value as a tolerance. The simplex's
  own unscaled pass (get_unscaled_infeasibilities, 2.3%) computes these
  with other formulas: primal infeasibility only beyond the tolerance,
  and duals from the work arrays, so reusing it would change the values
  and the paths. The loop is already one streaming pass with the
  per-variable function inlined, so there is little to gain without
  changing what it computes.
- The primal and dual recompute in rebuilds (about 20%): the first
  rebuild of a solve already reuses the values computed at its start
  (fresh_primal and fresh_dual), and reports are skipped when the output
  is off. The remaining recomputes replace values updated over many
  iterations, and their rounding is what keeps the paths. Recomputing
  only what changed would round differently, so it changes paths and
  needs the full staging as a path-changing change.

## PRICE and CHUZC on the root LP: profile, x86_64, switch rules (2026-10-24)

**x86_64 profile** (`perf record`, GitHub `ubuntu-24.04` runner, AMD EPYC
9V45, whole run to the end of the root LP, so presolve and the root
heuristics are included). The private suite: the factor solves first, as on the M1
(P4: bitmap solves 14%, `Dual::iterate` 13%, dense FTRAN 10%,
row PRICE 9%; P5: dense FTRAN 16%, `iterate` 12%, bitmap
11%, row PRICE 10%). MIPLIB: `Dual::iterate` is much larger than on the
M1 (dano3_3 29%, rail507 29%, neos-957323 25%, qap10 19%), then row PRICE
(18% on dano3_3, rail507 and neos-957323) and column PRICE (air04 6%,
qap10 8%).

**What `Dual::iterate` holds** (M1, the CHUZC helpers out of line, same
paths): CHUZC and the dual update over the packed row. On rail507:
row PRICE 40%, `choose_possible` 16%, `update_dual` 10%, `choose_makepack`
8%, `choose_final` 7%; neos-957323: PRICE 33%, `choose_possible` 21%,
`choose_final` 12%, `choose_makepack` 10%; dano3_3: PRICE 21%,
`choose_possible` 8%, makepack and `update_dual` 4% each. So on these LPs
(few rows, long rows: set covering and partitioning) an iteration is one
dense pass after another over row_ap: PRICE, pack, candidates, dual
update.

**Row-wise matrix and nonbasic columns.** The row-wise copy is already
partitioned into nonbasic and basic columns (HiGHS's `ar_p_end`), so
row PRICE touches only nonbasic entries; keeping it partitioned
(`update_matrix`) is 0.7%. Column PRICE (row_ep density above 0.75)
computes the basic columns too and then zeroes them, but skipping them
would change row_ap's count and so the density estimates and the path,
and basic columns are at most num_row of many more (air04: 823 of 8904).

**Tried, no gain (M1 instructions, root LPs, paths unchanged unless
noted):**
- Row PRICE's new-nonzero index stored by a select: 1.000 on eight
  PRICE-heavy roots (LLVM already does this).
- Column PRICE from row_ep density 0.95 instead of 0.75: MIPLIB 0.996,
  the private suite 1.000; from 0.5: MIPLIB 1.015 (rail507 1.13, dano3_3 1.10).
- Hyper-sparse row PRICE threshold 0.05 or 0.2 instead of 0.1: within
  0.997-1.005.

What is left is the four passes over row_ap. Fusing the pack copy into
PRICE and CHUZC (no pack arrays) is bounded by `choose_makepack`'s 4-10%
on these MIPLIB roots and about 1% on the private suite, and moves gathers into
`choose_possible`. Not done.

## Root LP iteration counts: algorithm, perturbation, IPX (2026-10-24)

The per-iteration cost of the root LP is covered above; this is the other
lever, the number of iterations. First root LP of the MIP (presolved, one
thread, M1), each option set on the MIP's LP relaxation only (geometric
means of ratios against the default: iterations, root LP time):

| Group | default: iterations, root s | primal simplex | no cost perturbation | perturbation x0.5 | perturbation x2 | IPX + crossover (time) |
|---|---|---|---|---|---|---|
| private suite, no ramp limits (14) | 9551, 0.32 | 1.69, 2.35 | 1.03, 1.01 | 1.02, 1.03 | 0.99, 1.00 | 2.57 |
| private suite, ramp limits (5) | 17898, 2.85 | 1.82, 2.38 | 1.14, 1.03 | 0.98, 0.90 | 0.93, 0.88 | 0.67 |
| P3, P4, P8 | 15482, 1.76 | 1.98, 1.55 | 0.99, 0.97 | 1.00, 1.01 | 1.06, 1.08 | 0.77 |
| P1, P2 | 12497, 1.08 | 2.41, 2.40 | 1.00, 0.97 | 0.97, 0.92 | 1.01, 1.09 | 1.61 |
| MIPLIB, PRICE-heavy (11) | 19002, 2.57 | 1.12, 1.48 | 1.82, 2.35 | 1.12, 1.21 | 0.92, 0.90 | 0.49 |
| buildingenergy | 252109, 66.8 | 0.77, 5.81 | 1.33, 1.12 | 1.00, 0.90 | 1.01, 1.26 | over 600 s |

- No setting takes 10% off the private-suite roots without a loss elsewhere:
  perturbation x0.5 is 0.90 on the ramp-limited models and buildingenergy but 1.21
  on MIPLIB; x2 is 0.88 on the ramp-limited models and 0.90 on MIPLIB but 1.08 on
  P3, P4 and P8 and 1.26 on buildingenergy. All models of the private suite: 0.99
  either way.
- The primal simplex takes 1.7-2.4 times the iterations on the private suite.
- IPX with crossover: as found before (`mip_root_lp_ipx`), faster on the
  ramp-limited models and P3, P4, P8, slower on the rest; on two threads the race
  already picks it where it wins.
- Crash bases: `simplex_crash_strategy` is not used by the simplex (as in
  HiGHS, whose dual simplex starts from the slack or a given basis), and
  the dual phase 1 has no alternative to choose. How far the slack basis
  is from the optimum: the dual simplex takes 1.0-1.2 iterations per basic
  structural column of the optimal basis on the models without ramp limits and 1.4-2.4
  on the ramp-limited ones and P3, P4, P8 (2026-10-10 above), so on most
  of the suite's roots it is near the floor that a slack start allows; a crash would have
  to guess most of the optimal structural basis to help, and the
  ramp-limited models and P3, P4 and P8, where there is room, are the ones IPX already wins.

Nothing kept.

## Dual edge weights between the MIP's LP solves (2026-10-24)

How DSE weights survive re-solves (simplex/dual.rs, hekk.rs
restore_dual_edge_weights; the MIP's LP relaxation sets
`simplex_dse_exact_init_max_rows` = 20000): the weights stay while the
simplex keeps its basis (node to node, LNS re-solves, after cut additions:
new rows come in with basic logicals and the existing weights unchanged;
after cut deletions the weights of the remaining rows are kept). They are
lost when the basis is set from outside (a stored node basis, a restart,
dualization): then, above 20000 rows, the saved weights of the variables
still basic are restored (missing ones computed by a BTRAN each) or unit
weights used; at or below 20000 rows they are recomputed exactly, one
BTRAN per row. A near-optimal start uses Devex instead of computing all
weights. Graph LNS re-solves the main LP (no sub-MIP), so its LPs keep
their weights.

Share of the time in the exact recomputation (samply, 1 thread):

| model | rows | exact DSE init | DSE FTRAN per iteration |
|---|---|---|---|
| P1, P2, P3, P5, P4 | > 20000 | 0% (restore: <0.1%) | 6.8-19% |
| P13 | 15.6k | 1.1% | 10.1% |
| P11 | 5.4k | 4.5% | 17.8% |
| neos-911970 / pk1 / air05 | small | 4.6% / 5.6% / 1.7% | 4.8% / 2.8% / 2.4% |

Experiments (paths change):
- (a) Devex for sub-MIP LPs, node LPs or both (`simplex_dual_edge_weight_strategy`
  on those LP solves only): no change on the private suite (they solve at
  the root; graph LNS uses the main LP); neos-911970 1.12 / 1.16 / 1.01x the
  instructions. (Devex for the LNS LPs was rejected earlier: twice the
  instructions on the hardest model.)
- (b) weights kept at every size (`simplex_dse_exact_init_max_rows` = 0 in
  the MIP; a branch, not kept). Locally, instructions to finish, 1 thread:
  P13 0.77, P11 0.73, P7
  0.65, P6 1.01, neos-911970 1.09, pk1 0.91, air05
  0.93, neos17 1.06, nu25-pr12 0.64, mzzv11 0.96 (geometric mean 0.86).
  The private suite screen (run 40081473738, 1 thread): time 0.970 (arm64), 0.965
  (x64); medium and small models 0.88-0.93, the large ones 0.994-1.005, no
  loss. miplib-easy (runs 40081476692 main / 40081477922): arm64 solved
  66 -> 66, shifted time 0.952 [0.884, 1.025], sgm 24.6 -> 22.9 s; x64
  65 -> 66, 1.014 [0.939, 1.094], 23.5 -> 23.7 s; on both arches much
  slower ns1208400 (2.4-2.8x), swath3, seymour1, dano3_3 (1.6-2.3x) and
  much faster neos-3083819-nubu, decomp2 (8-9x), n2seq36q, neos-1582420
  (2x).

  Full runs (branch dse, main run at the same time). The private suite, 25 models,
  16 seeds, 180 s: one thread (run 40083950258) 1.001 (arm64), 0.997
  (x64), solved 373 -> 372 and 371 -> 371; two threads (40083952331) 0.985
  and 0.978, 380 -> 380 and 379 -> 381. The screen's medium and small
  models gain on one thread (P13 0.91, P7
  0.89-0.91, another medium-size one 0.93), but others lose:
  a full-size one 1.13-1.14, P6 1.11,
  a small one 1.09-1.11 (two threads 1.12-1.28). Full MIPLIB
  (40083954298 main / 40083955499): arm64 solved 94 -> 91, sgm 144.9 ->
  145.9 s; x64 90 -> 90, 143.9 -> 146.2 s; no wrong result. Fails the
  merge criteria (the private suite <= 0.98 on both arches with no model above 1.03;
  MIPLIB within -2 solved and sgm <= 1.01): not merged, nothing kept.

  Why ns1208400 and swath3 lost in miplib-easy (local, 1 thread, seed 0):
  not stale weights costing iterations per solve, but another search
  path. Iterations per node in the tree are the same or lower with kept
  weights (ns1208400 169 -> 145, swath3 21.5 -> 20.7), while nodes grow
  (357 -> 1023, 7829 -> 21439) and strong branching with them. Over seeds
  1 and 2 it goes both ways: ns1208400 20.6 -> 33.6 s and 28.3 -> 17.9 s,
  swath3 69.2 -> 59.6 s and 55.2 -> 69.0 s.

## Simplex rebuilds: the exact primal and dual recompute (2026-10-25)

Where compute_primal and compute_dual run in the MIP's LP solves (samply,
1 thread, 120 s; share of all samples, by caller):

| | P1 | P2 | P3 | P5 | P4 |
|---|---|---|---|---|---|
| primal at the start of a solve (initialise_for_solve) | 5.1% | 3.9% | 4.0% | 1.2% | 0.2% |
| primal in rebuilds | 4.0 | 3.4 | 2.7 | 1.0 | 0.8 |
| dual in rebuilds | 3.6 | 3.1 | 2.7 | 1.0 | 0.7 |
| dual at the start of a solve | 2.3 | 0.6 | 0.4 | 0.2 | 0.03 |
| at the end of a solve (return_from_solve: objective bound, limits) | 0.2 | 0.6 | 0.8 | 0.02 | 0 |

Why the rebuilds happen (P1, 60 s, 14000 rebuilds): 7599 are the
first rebuild of a solve, which already reuses the set-up's fresh values
(no recompute); 3397 confirm optimality (CHUZR found no infeasible row)
and 2933 a possibly dual-unbounded LP (an infeasible graph-LNS LP); 67
follow a refactorization on the synthetic clock, 1 the update limit, 3
other reasons. The set-up recomputes the primal values after every
bound change (the graph LNS fixings) and the dual values unless basis and
costs are unchanged (kept already, by hash).

Path-preserving angles: none of size. What each recompute depends on has
changed when it runs (bounds at the set-up; the basis since the last
exact values in the confirming rebuilds), the dual values are already
skipped when basis and costs hash equal, the first rebuild already reuses
the set-up's values, and the end-of-solve recompute after an objective
bound is 0.2-0.8%. The dense rhs (collect_aj over the nonbasic columns)
and the full PRICE of compute_dual keep their order.

Tried (changes values, so paths): the primal values at a solve's start
updated from the previous solve's (same basis) by one FTRAN of the
columns whose nonbasic value changed, instead of the exact recompute (the
solve's confirming rebuild still recomputes exactly). Instructions to
finish, 1 thread: P3 0.87, P5 0.96,
P4 1.00, P11 1.82, P13 0.92,
P7 1.22, P6 1.08, neos-911970 0.94 /
1.00, pk1 0.76, air05 1.00, neos17 0.74, nu25-pr12 1.08, mzzv11 1.00:
geometric mean 1.00, the spread from the changed paths. Below the 3% bar
for a screen; not kept.

## The MIP's LPs unscaled: `mip_lp_scaling` (default false; 2026-11-04)

Three later models of the private suite (P12, P14 and P20) have many
tiny coefficients, so their rows and columns
range over 9-11 orders of magnitude. HiGHS's forced equilibration (`simplex_scale_strategy`
choose) takes geometric means over those entries: column factors reach
2^20, scaled costs 8.6e7, and the tiny entries become pivot candidates.
On the LP relaxation of P12 (M1, one thread, instructions):

| scaling | iterations | instructions | rebuilds "possibly dual unbounded" |
|---|---|---|---|
| default (equilibration), seeds 0-3 | 47.6-56.3k | 227-264G | 926 (seed 0) |
| none, seeds 0-3 | 25.3-27.4k | 43-81G | 2 |
| equilibration ignoring entries below 1e-2 of the row/column max | 32.0k | 104G | 5 |
| equilibration ignoring entries below 1e-3 absolute | 35.0k | 121G | 4 |
| max-value scaling (strategy 4) | 30.4k | 93G | |
| column factors capped by the bound range | 39.8-50.3k | 166-193G | |

In the MIP the same scaling makes the bases of graph LNS dives near
singular: pivot rows with entries up to 1e16, and CHUZC rejecting
candidates on the growth test one per pass, up to 4400 passes over a pack
of 10k entries per iteration (90% of the main thread in one 60 s profile).
Unscaled, no CHUZC call takes a second pass.

Unscaled is also the faster root LP on the other models of the private suite
(`solve_relaxation`, one thread, instructions unscaled/scaled): geometric
mean about 0.82 over the 36 models of the private set, 0.50-1.23 per
model; and 0.91 on 60 MIPLIB relaxations (mzzv11 0.24, dano3_3 0.50,
neos-957323 2.26). The MIP's LP relaxation (its own handle, so the user's
`simplex_scale_strategy` never reached it) is now unscaled when the
MIP has at least 10000 rows as given, before presolve (the size of the
root LP's Devex switch gate; all 36 models of the private suite are above it,
the smallest at 13.9k); below that, the two MIPLIB relaxations that lose most unscaled
(neos-957323 2.26, 3757 rows: in the MIP 48 -> 58 s, 405G -> 592G, root
LP 18.8k -> 48.5k iterations; neos-960392 1.38, 4744 rows) keep scaling,
and so do the check instances of the CLI comparison. `mip_lp_scaling =
true` restores HiGHS's scaling everywhere (the oracle sets it).

P12, P14, P20 and a fourth model of the same application (P21), two
threads, 1% gap, 180 s (M3 Pro, loaded; time to 2% / 1%,
"-" = not reached):

| model | seed | main | unscaled |
|---|---|---|---|
| P12 | 0 | - / - (no incumbent) | 13.4 / 119.6 |
| P12 | 1 | 14.3 / 87.1 | 7.5 / 28.7 |
| P14 | 0 | 69.6 / 180.0 | 12.1 / 85.5 |
| P14 | 1 | 24.3 / 33.5 | 6.7 / 52.7 |
| P20 | 0 | 180.0 / - (1.33%) | 13.0 / 132.2 |
| P20 | 1 | 25.0 / - (1.13%) | 6.2 / 65.5 |
| P21 | 0 | 7.2 / 26.3 | 8.0 / 19.3 |

One thread, seed 0: first incumbent at 13.5-13.6 s on P12, P14 and P20
(main: none on P12 and P20, 33 s on P14), gap at
180 s 1.30-1.35% (main: none, none, 1.86%); P21 44 -> 52 s to 1%.

Tried and dropped: CHUZC removing every candidate that fails the growth
test at once (from the first or the eighth pass on) instead of one per
pass. It removes the loops on the scaled LPs but changes the root LP's
path for the worse (47.6k -> 58.0k iterations, seeds 1-3 268-274G against
239-264G) and is moot once the LPs are unscaled.

### Only where rows and columns are balanced (2027-01-01)

The size of the model was not the right test. MIPLIB's unit commitment
models are as large as those of the private suite, and unscaled their LPs
are much slower. What tells them apart is whether there is anything to even
out. Take the largest entry of each row, and of each column, and the
standard deviation of their binary logarithms: in the private suite it is
0.6 to 0.8 on all 36 models, on uccase9 and uccase12, sing44, sing326 and
irish-electricity 3 to 4.5. At most 1, a factor of 2, now counts as
balanced (`SparseMatrix::balanced`), and only balanced models of at least
10000 rows go unscaled.

First LP of the MIP, one thread, scaled against unscaled, 55 MIPLIB models
where it takes at least half a second: 1.11 over the 28 balanced ones, 0.79
over the 27 others. The largest differences:

| | spread | unscaled | scaled |
|---|---|---|---|
| uccase12 | 3.2 | 59.5 s | 1.4 s |
| irish-electricity | 4.5 | 56.1 s | 13.2 s |
| uccase9 | 3.2 | 7.8 s | 4.3 s |
| sing44 | 3.4 | 5.9 s | 2.9 s |
| neos-4532248-waihi | 4.7 | 3.1 s | 0.9 s |
| triptim1 | 3.1 | 24.8 s | 33.2 s |
| supportcase42 | 0 | 0.6 s | 8.6 s |

After 120 s on one thread irish-electricity is 1.2% from the optimum, not
45%. The 60 models of the MIPLIB benchmark set that change, 300 s, against
the rule by size alone: four threads (arm64) 20 to 24 solved, time 0.918
[0.841, 0.997]; one thread (x86-64) 22 to 22, 0.964 [0.898, 1.031] (runs
53128137554 and 53128134777).

### Starts close to the optimum that stall (2027-01-01)

With its LPs scaled, triptim1 did not finish its root node in 300 s, where
it was solved in 80 s before. The LP after the first cuts was the reason: it
starts with 2 infeasibilities of 9.8e-4, just inside HiGHS's limits for a
start that is nearly optimal (fewer than 1000, below 1e-3). Such a start gets
no perturbed costs, and Devex rather than steepest edge weights, to save
their computation. This LP is so degenerate that it has thousands of
infeasibilities a few hundred iterations later, and its objective does not
move in 250,000. Iterations of this re-solve, and the time for the model (one
thread, M3 Pro):

| | iterations | model |
|---|---|---|
| as HiGHS | no end | no end |
| perturbed costs from the start, Devex | 50,000 | 104 s |
| after 500 iterations: perturbed costs | 64,000 | 107 s |
| after 100 iterations: perturbed costs and steepest edge weights | 19,000 | 80 s |

(another build; the released one takes 58 s.) So now a nearly optimal start that
goes on for 100 iterations gets what other starts have
(`leave_near_optimal_start`). They are rare: none at all within 60 s on 18 of
24 MIPLIB models, and on the others all but this one ended within 50
iterations. The 36 models of the private suite keep their path.

### Devex only where steepest edge is the dearest solve (2027-01-01)

The first root LP of a model of at least 10000 rows switches from dual
steepest edge (DSE) to Devex once its DSE FTRAN results are 70% dense. That
was set on models where the other solves of an iteration are sparse, so that
the switch saves most of its cost. On satellites2-60-fs they are dense too:
Devex saves little, and the LP takes 221,000 iterations instead of 30,500.
The densities when 70% is reached, and the time of the first LP with the
switch over that without (one thread):

| | pivot row, pivot column | 70% over the larger | time |
|---|---|---|---|
| eleven models of the private suite | 0.07-0.14, 0.01-0.11 | 5-10 | 0.33-1.10 |
| four others | 0.07-0.09, 0.22-0.36 | 2-3.2 | 1.03-1.14 |
| satellites2-40, triptim1, satellites2-60-fs | 0.11-0.35, 0.25-0.36 | 1.9-2.2 | 1.1, 1.1, 9 |

So the DSE result must now also be 4 times as dense as both. Time of the
first LP against the rule by density alone, where it changes: four models of
the private suite 0.92-0.97, the others keep their path; on MIPLIB 2017 (84
models of at least 10000 rows, 22 where the switch fires) 0.85, among them
satellites2-60-fs 0.13, neos-3402294-bobin and highschool1-aigio 0.5-0.6.

## Memory: the propagation scratch (2026-11-06)

crest was killed (rc -9, out of memory) on rail507 and
proteindesign121hz512p9 at 8 threads on 16 GB (c8g.2xlarge), and on bab2,
bab6, square47, savsched1, neos-3402454-bohle, neos-5114902-kasavu and the
proteindesign models at 1-2 threads on 4 GB (c8g.large). Measured on the
M1 with `/usr/bin/time -l`'s peak memory footprint (macOS compresses
memory, so the maximum resident set size understates it), heap by
allocation site with `dhat`.

- **Each domain kept a filled bound-change scratch.** propagate() writes
  the bound changes of a batch of rows at fixed offsets of a scratch the
  size of twice the model's nonzeros or of a cut pool's (up to ~100 MB on
  rail507 and bab6). The C++ allocates it in each call, uninitialized, so
  only the pages written become resident; crest kept one per domain,
  filled, and the domain copies (one per tree search worker, search,
  separation round, ...) copied it: 1.4 GB of 3.8 GB peak heap on bab6 at
  one thread, 1.9 GB of 7.5 GB on rail507 at 8. Now domains are copied
  without it and it is allocated zeroed (fresh pages), at least doubling
  when it grows. Same paths and instruction counts (1 thread, air05,
  mzzv11, neos-860300, pk1, seymour1, swath1, eil33-2, binkar10_1,
  graph20-20-1rand, neos-1582420).
- **What is left is the C++'s.** At 8 threads `parallel=choose` turns the
  parallel tree search on (HiGHS 1.15.1 needs `parallel=on`): 13 worker
  cut pools (up to ~200 MB each on rail507) and the open nodes' bound
  changes grow with the tree. HiGHS 1.15.1 with `parallel=on` grows the
  same way (below). At 1 thread crest's footprint is above HiGHS's on most
  of these, but it is further along (cut rounds, nodes) at the same time;
  bab6's 9.6k-cut root pool alone is 1.6 GB, as in the C++.

Peak memory footprint, MB (300 s; before / after paired runs at the same
time, the same paths at 1 thread; HiGHS 1.15.1 release separately):

| instance | threads | crest before | crest after | HiGHS 1.15.1 |
|---|---|---|---|---|
| rail507 (3000 nodes) | 8 | 4908 | 4342 | 7089 (`parallel=on`, 3513 nodes, 900 s) |
| proteindesign121hz512p9 | 8 | 11037 | 9308 | 2076; 9531 with `parallel=on` |
| proteindesign121hz512p9 | 1 | 2628 | 2499 | 2331 |
| bab2 | 1 | 3396 | 2738 | 1976 |
| bab6 | 1 | 4463 | 3334 | 2339 |
| neos-3402454-bohle | 1 | 7387 | 6389 | 4869 |
| neos-5114902-kasavu | 1 | 4476 | 4372 | 3514 |
| savsched1 | 1 | 2982 | 2855 | 1080 |
| square47 | 1 | 4238 | 4267 | 2907 |

So the 8-thread kills come from the parallel tree search, which HiGHS
runs only when asked; capping it (workers, worker cut pools) would change
the search and is not done here.

## Refactorization over a sequence of re-solves: `mip_lp_refactor_clock` (2026-11-23)

**The profile.** The search phase of P16 (one thread, M1):
all of it is graph LNS, and 92% of that its LP re-solves. Over 8000
dual simplex solves, in instructions per solve:

| | M instructions |
|---|---|
| the rebuilds (nearly all of it the one that confirms the optimum: primal and dual values from scratch) | 12.0 |
| the iterations (8.2 per solve) | 6.2 |
| the rest of the solve (start, clean-up, return) | 5.8 |

The confirming rebuild found nothing more to do in any of the 8000. The
factor is rebuilt 51 times, once per 1300 iterations, at 49 M
instructions each, so it carries about 650 updates on average.

**Why so rarely.** HiGHS refactorizes at the update limit (5000), on
numerical trouble, or when its synthetic clock says that the solves
since the last INVERT have cost as much as an INVERT (after at least 50
updates). That clock is restarted at every rebuild, with or without a
refactorization. A re-solve in the MIP has two rebuilds, at its start
and to confirm the optimum, a few iterations apart, and neither
refactors: over a sequence of short re-solves the clock never runs out,
and it fires only inside a long solve.

**The change.** In the MIP's LPs the clock is restarted only when the
factor is new: `simplex_refactor_clock_over_rebuilds`, which the MIP sets
for its LP relaxation unless `mip_lp_refactor_clock` is false (the
oracle's setting; a plain LP solve keeps HiGHS's rule). On the same seed
the factor is then rebuilt once per 700 iterations, an iteration costs
0.45 M instructions instead of 0.76 M and a solve 20.7 M instead of
24.0 M.

**Runners** (bench-paired runs 45303727610 and 45303725216: 16 seeds,
36 models, 180 s, 576 pairs per architecture, against the option off):

| | one thread (arm64) | two threads (arm64 / x86-64) |
|---|---|---|
| time to 1%, geometric mean over the models | 0.961 | 0.958 / 0.953 |
| solved runs of 576 | 535 -> 541 | 558 -> 558 / 558 -> 559 |
| time to within 1% of the best known | 0.969 [0.953, 0.986] | 0.965 [0.955, 0.974] / 0.956 [0.946, 0.966] |
| primal gap over the run, difference | -0.036 ± 0.008 | -0.031 ± 0.007 / -0.037 ± 0.007 |

By model at two threads: one family of five 0.84-0.96, P16
and P17 0.87-0.95, P3 0.76 /
0.77, P2 0.69 / 0.80, P15 0.92 / 0.91,
and the models that solve at the root 0.94-1.02 (their cut rounds are
re-solves too: one of them 0.960 [0.939, 0.982] / 0.943
[0.924, 0.963]). At one thread: P18 0.81 [0.66, 1.00],
P15 0.86 [0.78, 0.96], another model 0.67 [0.45, 0.99],
and more runs solved of P2 (2 -> 6) and
P17 (11 -> 13).

One model is slower at two threads, P22: 1.38 [1.05, 1.80]
/ 1.43 [1.08, 1.90] over these 16 seeds, 1.08 [0.86, 1.36] / 1.10 [0.88,
1.37] over 32 more (run 45313725729, where P18,
another model and P15 are at 0.92-0.96), and 1.19 [0.99,
1.43] over 48 pairs on the M1 (8.5 s against 7.1 s). At one thread it is
1.00 [0.85, 1.17], and its time to within 1% of the best known is
shorter at two threads as well (0.93 / 0.91). What differs there is the
main solver's quick search, which ends 0.4 s earlier and with a gap of
1.40% instead of 1.08% (medians of 24 seeds, M1); the rest of the solve
is then the helper's deep search and the cut rounds. At one thread the
quick search ends where it did (objective +123 ± 185 after its flip
polish, 24 seeds), so it is the two threads' timing against each other
on this model, not the LPs' solutions. Accepted as the cost of the
change.

**MIPLIB** (bench-std, the 66 models HiGHS solves in under a minute, one
thread, 300 s, default gap; runs 45303730750, 45313159338 and
45313162729 for seeds 0, 1 and 2, arm64): no wrong answer; solved 196 of
198 against 195; shifted (10 s) geometric mean time ratio 1.015, 1.002
and 1.013, over the 198 pairs 1.010 [0.981, 1.040]. The paths change
(any change to the LPs' rounding does that), and the times with them:
over the three seeds `neos-1456979` 0.81, `neos-3083819-nubu` 0.82,
`neos-1582420` 0.84, and `tr12-30` 1.25, `pk1` 1.23, `neos-933966` 2.55
(a root solve of 24 s against a tree of 222 nodes on two seeds of
three; it is one of the models the packing orbitopes decide, see
"MIPLIB instances where crest loses"). Where a run has more than 2000
nodes, the nodes per second are
0.70-1.23 of the base's, 1.03 at the median. Neutral there, as far as
three seeds show.

**Not kept: an optimum without the confirming rebuild.** Two variants,
both behind an environment variable on a branch (not merged):
- The updated values taken for optimal when at most 50 iterations
  were made since the values were fresh. It saves the 10 M
  instructions, but the updated values are not the recomputed ones: over
  8000 solves the primal values differ by more than 1e-9 in 9% (up to
  1e-6) and the dual values by 1e-8 to 1e-7 in half (the factor's 650
  updates). The run then had four times as many solves of 21-100
  iterations (536 of 5000 against 127), its first deep search ended
  at 15 s (the other's was still running at 40 s) and its incumbent at
  40 s was 0.3% worse.
- The primal values recomputed and the dual values as updated, on top
  of the clock change: where the path stays the same
  (on one model, the same incumbent and LP iterations) the solve
  takes 0.97 of the time; over 24 pairs (8 models, 3 seeds, one thread,
  M1, instruction clock) 1.02 [0.90, 1.17]. Too little for what it
  gives up.

**Not kept: a sparse Cholesky for IPX's linear systems** (a
branch, not kept). On the private-suite root LPs IPX's interior point
iterations take 50-80 ms each (3.1 s of 3.45 s on
P5; the crossover takes 0.35 s). The normal matrix
has a sparse factor (minimum degree: 0.9-1.1 M entries for 25-29k rows),
so the prototype runs the interior point method on its Cholesky
factorization (up-looking, by rows) as the preconditioner of the
conjugate residual method, which then takes one step per solve. A
factorization takes 52 ms (72-87 M updates through index arrays), so an
iteration costs 63-80 ms: what IPX's costs. A supernodal factorization
could be three to five times faster, but on the models of everyday size the
first root LP is 1.5 s of dual simplex against an estimated 1.2-1.3 s
then: not pursued.

## LP re-solves: work repeated at every solve (2026-12-30)

In the plan-improving phase of graph LNS nearly all the time is LP
re-solves after bound changes, two thirds of them with at most five
iterations: the iterations are 6% of it, and the rest is a fixed cost per
solve. Part of that was work whose result was known:

| per solve | share of the working time | now |
|---|---|---|
| copy of the whole LP into the engine (about 2 MB: the matrix too) | 2.1% | the bounds only |
| scan of the matrix for huge values, two hashes of the costs | 2.7% | not while the matrix and costs are the same |
| infeasibilities of the solution (`lpBasicInfeasibilities`) | 6% | a close look only at entries that can violate something |
| objective values at the start, dual infeasibilities counted twice, costs and bounds reset at the end | 5% | skipped where nothing reads or changes them |

`lp_data::lp::Stamp` says which LPs differ in their bounds at most: every
other edit of a model takes its stamp away. A build with debug assertions
computes each skipped value and compares.

Same paths, one thread, instructions against before: 0.968 over seven
models of the private suite (0.937-0.998), 0.979-0.999 on MIPLIB models.
The copies matter more where a core has little cache of its own.

What is left per solve: the basic values twice (28%: at the start, and to
confirm the end), the dual values once (15%). The next section takes
these away in graph LNS.

## Light LP re-solves in graph LNS: `mip_graph_lns_light_lp` (2026-12-31)

On the private suite's models of everyday size a re-solve of one to ten
iterations took 2.9 ms, of which the iterations 0.1-0.8 ms: the rest is
a dozen passes over all rows and columns, most of them to compute again
what the last solve ended with. A light re-solve
(`simplex_light_resolves`, `Dual::light_solve`) keeps those values:

- it looks for the bounds that differ from the last solve's, moves the
  nonbasic columns among them (to the other bound, where the dual value
  asks for it) and updates the basic values by one FTRAN of the sum of these
  moves;
- it iterates as the dual simplex does after its first rebuild;
- it ends with the values that the iterations updated, without a last
  rebuild. After costs were shifted the dual values are computed again;
- an infeasible LP still needs HiGHS's proof, and an LP cut off by the
  objective its dual objective computed from scratch;
- anything else (a column without bounds, a refactorization that is due, a
  hundred iterations since the values were computed from scratch) goes to
  the full solve, from the basis there is.

An iterate that is kept to go back to keeps its values too. Rounding errors
can add up over a hundred iterations, so this is for LPs whose solutions
are checked anyway: those of graph LNS. A test compares 1,500 re-solves of
random LPs with full ones.

A re-solve of one to ten iterations takes 0.8-1.2 ms instead of 2.9 ms, and
graph LNS gets through 2.2 times as many per second on the model where it
runs longest. Time to a 1% gap against before, two threads:

| | time | solved |
|---|---|---|
| 36 models, 3 seeds, GitHub arm64 | 0.88 [0.83, 0.93] | 104 = 104 of 108 |
| the same, x86-64 | 0.85 [0.80, 0.89] | 105 = 105 of 108 |
| the 16 models of everyday size, 3 seeds, M1 (instruction clock) | 0.79 [0.70, 0.90] | 45 -> 44 of 48 |

On GitHub no model takes more than 1.01 of the time (run 52950159200).
Good solutions come sooner too: within 1% of the best known in 0.94
[0.92, 0.95] of the time.

In the tree search the same steps give little on small models, whose LPs
have few rows to pass over: 1-8% more nodes on pk1, mas76, gen-ip002 and
gen-ip054.

## Tree growth in the parallel search (2026-12-31)

With four threads instead of one, the trees of 42 MIPLIB models (over 200
nodes, solved either way in 300 s) grew to 1.69 times their size; popso
0.19's to 1.16. So four threads (on arm64 runners) were 1.4 times as fast
as one (on x86-64 runners), popso's 3 times. The cause was found with
`mip_search_simulate_concurrency = true`: the workers take turns on one
thread, so a run is repeatable and its time is the total work. The two
models that grew most, nodes and work (instruction clock, geometric mean of
5 seeds):

| | neos-2978193-inde | neos-3627168-kasai |
|---|---|---|
| one worker | 2,219, 19 s | 2,218, 19 s |
| seven, as in 1.15.1 but for the order of the two cut pools | 4,790, 39 s (4 seeds) | 6,387, 39 s (4 seeds) |
| + they see the shared cuts that are in other LPs (HiGHS #3986) | 7,309, 58 s | 4,328, 28 s |
| ... with one worker per round, in turn, and everything exchanged after each | 4,141, 35 s | 4,033, 29 s |
| + an LP takes all violated cuts of the other LPs | 2,908, 25 s | 2,977, 22 s |
| + each worker keeps its conflict scores (HiGHS #3986) | 2,333, 21 s | 2,570, 20 s |

The fourth row is the telling one: without any concurrency the trees were
still nearly twice as large. Each worker has an LP of its own, which meets only
every seventh node, and a separation round adds a few cuts that are not
similar to each other. So no LP got as strong as the one LP of a single
worker, which keeps what 2,000 nodes have found.

On the 153 MIPLIB models with a tree (300 s, four threads, arm64) 73 are
solved instead of 65, in 0.947 [0.903, 0.985] of the time (run 53092023489).
Where both solve a model, it takes 0.86 [0.78, 0.96] of the nodes and 0.90
[0.84, 0.97] of the time of the version in the second row (run 53072732079).

Tried, no gain over the 153 models with a tree (300 s, four threads):
heuristics of every worker at any node, or already while the search starts
with rounds of 1 to 80 nodes (1.003, 0.999); as many workers as threads
instead of 1.7 times as many (1.02); pseudocosts, cutoff and global bounds
shared during a round; a round of up to a quarter, half or all of the tree's
nodes instead of an eighth (1.000, 0.986, 0.999). Shared pools that age by
the nodes of a round, not by rounds: up to twice the nodes per second on
tiny models, larger trees on others.

## Heuristics' sub-MIPs beside the search (2027-01-01)

In the parallel search a worker may run RENS or RINS at its first node of a
round. Their sub-MIP can take seconds, in which the round cannot end: the
other workers go on with further nodes for a while, then they wait. At the
root everything waits, for the reduced cost heuristic's sub-MIP and then for
RENS's: 10% of the time on average at four threads.

Now such a sub-MIP gets a thread of its own, with copies of the LP and the
pseudocosts, and the worker goes on with the tree. At most a quarter of the
threads (but one) do this at a time, and the search uses the others. The
result is taken before the next round. At the root the sub-MIP of the
reduced cost heuristic runs beside RENS. At the end of the solve and at a
restart the sub-MIPs still running are stopped, also in their presolve and
their LPs (`src/mip/host/background.rs`).

300 s on four threads (arm64), against the search without it:

| | solved | time |
|---|---|---|
| the 240 models of the MIPLIB 2017 benchmark (run 53104244349) | 115 to 119 | 0.982 [0.963, 1.001] |
| 186 models of the collection that no change was tuned on (run 53111855184) | 127 to 130 | 0.987 [0.967, 1.008] |

(On the benchmark models the other side also ran heuristics while the search
was still ramping up, which made no difference of its own: 0.998.)

## The search for the best MIR cut in lanes (2027-01-01)

For every row, `cmir_cut_generation_heuristic` computes the efficacy of the
MIR cut for each scale, and then with each integer variable complemented, one
variable after the other, where each sum waits for the one before. Few of the
cuts are better than the best so far: in most models less than one call in
ten finds one.

So `better_cmir_efficacy` first takes the sums four variables at a time, in
arrays of four doubles that the compiler turns into NEON or AVX2 code. They
add in another order, so they only reject, with a margin for the rounding
errors. What they do not reject is computed as before. Variables that add
nothing (an LP value of zero and a positive coefficient) are left out, and
rows that have no scale to try end early.

Every cut stays the same bit for bit: checked on the recorded separation
rounds of 61 models, in the default and the exact build, on arm64, x86-64-v3
and generic x86-64, and by the logs of 25 models. A unit test compares the
two ways on random rows.

| one thread, M1 | share of the time before | after | instructions of the solve |
|---|---|---|---|
| pk1 | 15.5% | 4.4% | 0.956 |
| mas76 | 15.4% | 5.0% | 0.958 |
| pg | 12.7% | 4.0% | 0.962 |
| mas74 | 11.1% | 4.1% | 0.972 |
| h80x6320d | 4.1% | 2.2% | 0.972 |
| roll3000 | 7.3% | 2.6% | 0.983 |
| gen-ip002 | 4.9% | 2.3% | 0.990 |
| timtab1 | 5.8% | 3.9% | 0.993 |
| markshare_4_0 | 4.8% | 1.6% | 0.995 |
| gen-ip054 | 3.3% | 1.6% | 0.996 |
| binkar10_1 | 1.2% | 0.8% | 0.998 |
| net12 | 0.9% | 0.6% | 0.998 |

On the recorded rounds the separators take 0.97 of the instructions, and 0.95
with x86-64-v3 code (under Rosetta 2, so indicative only).

Not kept: a bound that needs no loop (a coefficient of the cut is at most the
row's, times the scale) ahead of the lanes. It rejects up to 96% of the scales
on models with continuous variables, but it saves 6% of the separators'
instructions on two models only, and costs 0.4% in the mean.

## Integer variables with large ranges (2027-01-01)

Two places took time quadratic in the ranges, as in HiGHS. Both now give the
same results in near linear time.

- **Conflict analysis** goes through the branchings from the last one back, and
  looked for changes to resolve at each. The root reduced cost heuristic makes
  up to 130,000 branchings on such models, and after an infeasibility it drops
  them one at a time, each with an analysis. On `neos-3373491-avoca` one such
  pass took over 100 s; it takes 0.3 s now that the analysis jumps to the next
  branching with a change.
- **The root's reduced cost bounds** (`redcost.rs`): a column keeps a list of
  "if the cutoff drops below k, the upper bound is b", without dominated
  entries. So the entries get tighter as k falls, and a new one needs to be
  compared with its neighbours only. All of them were looked at: 88% of the time
  in a sub-MIP's root on `neos-3373491-avoca`.

One thread, M1, `mip_max_nodes = 300`, 22 models of MIPLIB's benchmark set with
general integers that got that far in 40 s, all on the same path: 0.963 of the
instructions.

| | of the instructions |
|---|---|
| neos-2657525-crna | 0.806 |
| neos-3046615-murg | 0.817 |
| neos-4738912-atrato | 0.832 |
| neos-3024952-loue | 0.866 |
| traininstance6 | 0.962 |
| gen-ip002 | 0.973 |
| traininstance2 | 0.993 |
| 15 others | 0.998-1.000 |

## RENS between the root cuts (2027-01-01)

On 104 MIPLIB models that neither Crestline 0.1.9 nor popso 0.19 solves in
300 s on four threads, Crestline's solutions were 3.9% from the best known
on average, popso's 2.1%. Many of these models never left the root. On
sing326 a round of cuts takes six seconds, the LP goes on changing by 0.01%
per round, and the heuristics that would find a good solution come after the
last round: the solution stayed 62% from the optimum for minutes, as in
HiGHS.

Now RENS runs as soon as three rounds, or as many LP iterations as the first
LP took, close less than a tenth of the gap: a better solution is what the
solve needs then. It does so once per root, and not where graph LNS has found
solutions, since that goes on after the cuts anyway. (The 36 models of the
private suite keep their path.)

Gap to the best known objective after 120 s, one thread, M1 (RENS after four
rounds):

| | before | now |
|---|---|---|
| sing326 | 62% | 0.2% |
| sing44 | 18% | 3.9% |
| uccase9 | 62% | 6.5% |
| neos-5049753-cuanza | 13% | 7.3% |
| neos-848589 | 24%, found after 115 s | 54%, found after 18 s |
| co-100 | 33% | 47% |

(Five other large models were still in their first LP. satellites2-40 was in
its third round of cuts, each of which took more iterations than the first
LP; the second condition is for such models.)

Tried, no gain: RENS and RINS competing in the tree by LP iterations per
solution found, also with the solutions of Local-MIP counting as none at the
root. After 100 s the gap of 12 models was 4.9% and 4.3% on average, against
3.8%.

## Other platforms

- **gcc / libstdc++.** With the `libstdcxx` and `no_fma` features, Crestline
  follows a C++ build made with gcc and `-ffp-contract=off` (libstdc++'s
  heap and partial_sort tie orders, std::tuple hashing, unordered_multimap
  insertion order and uniform_int_distribution differ from libc++'s).
  Against such a build on the M1 (2026-10-06, heavily loaded machine, one
  rep): all 0.824, MIP 0.868, every case same path.
- **x86_64.** Fused multiply-adds that clang makes on arm64 are mirrored
  on aarch64 and (since the 2026-10-10 Rust pass) on x86_64 built with
  FMA (x86-64-v3); the generic x86_64 build and `no_fma` take the x86_64
  C++ paths. Under Rosetta
  2 (translated code, indicative only): every case same path, all 0.775.
  On native x86_64 (a cloud function, gcc builds, the private suite, with the
  port then part Rust and part C++): 0.945
  of the C++'s time at one thread and 0.957 at two, 18 of 20 solves
  bit-identical at the time of that measurement (2026-10-06, before the
  later MIP ports).
- **Native x86_64** (2026-10-10, GitHub Actions `ubuntu-24.04` runner,
  `.github/workflows/bench-x86.yml`: CPU time, minimum of 3; crest with
  `libstdcxx no_fma` against the oracle's gcc build of the C++ app, every
  case same path): MIP 0.779, LP dual simplex 0.812, LP primal simplex
  0.942, IPX 0.942, PDLP 0.676, read 0.330, all 0.776. Built for
  x86-64-v3 (AVX2) against the generic x86_64 build: MIP
  0.957, LP dual simplex 0.952, LP primal 0.961, IPX 0.975, all 0.965,
  every case same path (both with `no_fma`; the CI oracle checks the v3
  build too). The default x86-64-v3 build fuses: see the Rust-specific
  pass above. On GitHub's arm64 runner (`ubuntu-24.04-arm`), crest
  against the same gcc C++ build: all 0.775 (MIP 0.805, LP dual 0.760).
- **CI** checks crest against a gcc build of the C++ app on Linux x86_64
  on every push (see the README).
