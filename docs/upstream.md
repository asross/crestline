# Notes on HiGHS bugs

The causes, reproducers and fixes behind the summary in
[changes-from-highs.md](./changes-from-highs.md).

# Dual proofs that drop tiny coefficients (fixed upstream)

**Status.** Fixed in HiGHS by
[PR #3223](https://github.com/ERGO-Code/HiGHS/pull/3223) ("Fix
traininstance6 bug", Mark Turner), released in 1.16.0 (1.15.1 has the
bug). Crest follows that fix by
default; the cargo feature `highs_dual_proofs` keeps 1.15.1's behaviour
for the CI oracle. We found the same bug independently and had drafted a
report; it is no longer needed.

## The bug (HiGHS 1.15.1)

`computeDualProof` and `storeDualInfProof` in
`highs/mip/HighsLpRelaxation.cpp` build a proof `sum_j a_j x_j <= rhs`
(`a = c - y^T A` from the LP duals, or `a = y^T A` from a dual ray) and
skipped every entry with `|a_j| <= 1e-9`. Unlike the entries below
feastol a few lines later, they did not move `a_j * bound_j` to the
right-hand side, so with large bounds the proof was strengthened past
validity. `checkDualProof()` would not catch it: its result is ignored
(`if (true || checkDualProof())`).

What we saw in crest: on traininstance6 (MIPLIB 2017, optimum 28290) a
strong-branching ray proof with 47 coefficients of about 1.1e-6 and
right-hand side 5.1e-5 dropped an entry on an integer column with a bound
of about 29000. That tightened it by about 3e-5 and cut off the optimum;
the conflict derived from it ended in "optimal" 28350 (seed 9), and 28380
or 29090 on nearby paths. HiGHS 1.15.1 itself gave 28290 on seeds 0-11:
the code was the same, but we had no HiGHS run that ended wrong. The PR
reports occasional failures on traininstance6 and traininstance2.

## The upstream fix

- `HighsDomain::termIsZero(val, lb, ub, epsilon)`: an entry is dropped only
  if `|val| <= epsilon` and `|val| * max(|lb|, |ub|) <= epsilon`; the rest
  take the feastol path to the right-hand side (no proof if the bound is
  infinite). Also used in `HighsTransformedLp::transform`/`untransform`.
- Exact (`HighsCDouble`) products in the proof sums, the ray aggregation,
  `tightenCoefficients`, objective propagation and
  `extractCliquesFromCut`. The PR notes that this alone fixed the case it
  isolated.
- [#2874](https://github.com/ERGO-Code/HiGHS/issues/2874) problem 4: bounds
  derived in `extractCliquesFromCut` use the tolerance
  `max(feastol, epsilon / |coefficient|)`.

Our own earlier fix (move every nonzero entry to the right-hand side)
was stricter and cost about 1% of MIPLIB time; crest now uses the
upstream version so that the oracle can follow HiGHS once it is released.

## Other HiGHS fixes made after 1.15.1 that crest follows (2026-11-24)

(Since 0.1.8 many more: [changes-from-highs.md](./changes-from-highs.md),
section 2.)

The fuzz workflow compares against the latest HiGHS release and its
`check/instances`. With 1.16.0 that brought three reproducers of bugs
fixed upstream after 1.15.1, which crest (a port of 1.15.1) still had,
v0.1.3 included. Crest now follows the fixes by default; the oracle's
build (`highs_dual_proofs`) keeps 1.15.1's code.

| check instance | crest before | now | the HiGHS fix |
|---|---|---|---|
| `issue-2900` | optimal -0 (wrong) | optimal 294856559.369 | [PR #3234](https://github.com/ERGO-Code/HiGHS/pull/3234): `HPresolve::strengthenInequalities` keeps its reduced costs, upper bounds and steps in double-double arithmetic; with doubles a row with large coefficients lost its right-hand side |
| `issue-3461` | optimal 23138 (wrong) | optimal 21166 | [PR #3468](https://github.com/ERGO-Code/HiGHS/pull/3468): in the same function, a term whose largest contribution is within the feasibility tolerance (and a cover's slack that small) is counted in the row's violation instead of being dropped; dropped, the strengthened row cut off the optimum |
| `issue-3166` | panic (a cell end before its start) | solves | [PR #3182](https://github.com/ERGO-Code/HiGHS/pull/3182): `HighsSymmetryDetection::partitionRefinement` removes the cell records and certificate entries of the splits it undoes when it prunes |

## Not filed: four departures from HiGHS (2026-12-21)

All four are in HiGHS 1.15.1 and in `latest` of 2026-12-23 (84acc16). The oracle's
build (`highs_dual_proofs`) keeps HiGHS's behaviour for the first three;
the fourth changes no run that meets no limit.

| where in HiGHS | what happens there | crest |
|---|---|---|
| `HighsCliqueTable::addClique`, the queued nodes of a new edge | Both ends of each literal's node range are looked up with the same key (`lower_bound` and `upper_bound` of `(val, kHighsIInf)`), so the ranges are empty and no node is ever pruned. | `NodeQueue::prune_edge` takes the nodes that fix the literal (every node id at that bound), intersects the two lists and prunes. Changes the search of 4 of 66 MIPLIB models, none of the private suite. |
| `HighsCutPool::performAging` | A cut aged out there is removed without its `hashToCutMap` entry (`separate` erases its own). The entry then points at whichever cut takes the slot: the map grows with every such cut, and a new cut whose hash is the old one is compared with the slot's new cut (rejected as a duplicate if nearly parallel to it). | The pool keeps each row's hash and removes the entry on both paths. No path changed on either suite. |
| `HPresolve::rowCoefficientsIntegral`, `HPresolve::doubletonEq` (two integer columns), the row integrality of `HighsMipSolverData::runSetup` | A coefficient (or its quotient by another) within 1e-9 of an integer counts as one. Times a column value of several thousand, the difference exceeds the feasibility tolerance: rows have their sides rounded, columns are declared integer or substituted, and feasible points are cut off. `tests/row_rounding.rs` has five two-column models; HiGHS 1.15.1 and crest before this get four wrong (and so does `latest`), with and without presolve (an optimum of 8194 for 8192, three "infeasible"). | The difference counts times the column's largest absolute bound, as in `termIsZero` of PR #3223 (an exact multiple always passes). No path changed on either suite; requiring exact multiples only, tried first, changed 8 of 66 MIPLIB models through coefficients that carry rounding errors. |
| `HighsFeasibilityJump.cpp` | No limit is checked during feasibility jump, which runs before the root LP: a time limit or an interrupt waits for it to end. | The jump polls the limits at its effort checkpoints and after each solution saved; the solve returns before the root LP when one is met. |

## Draft, not filed: bounds and substitutions through tiny coefficients cut off feasible points

**Version.** HiGHS 1.15.1 and `latest` of 2026-12-23
(`highs/mip/HighsDomain.cpp`, `highs/presolve/HPresolve.cpp`). Crestline
had the same code, and gave the same answers, up to 0.1.8.

**Symptom.** Differential fuzzing (docs/benchmarks.md, "Fuzzing for wrong
answers") of small random MIPs whose rows mix coefficients of 1e-9..1e-6
with ones of 1e2..1e6 finds models that HiGHS calls infeasible, or solves
to a wrong optimum, with default options, where a solution exists that
satisfies every row exactly (checked by fixing its integers and
re-solving the LP to 1e-10, or by enumeration). In 3000 random models
(500 of each family, 2 option settings each): 74, 88 and 22 flagged
solves in the three tiny-coefficient families; none in knapsacks and set
covers; 5 in the family with moderate coefficients (3e-3..1e2), all of them
feasible only within tolerance (in exact arithmetic the other solver's
point is infeasible). Two shrunk cases:

- One row, found later by a random search: minimize y with
  `1e-8 x + 51.8 y + 54.9 z = 469.30000009`, x, y, z integers in 0..9.
  The only exact solution is (9, 8, 1). HiGHS says infeasible, with and
  without presolve. In 600 random models of this kind `latest` got 58 wrong with
  presolve on or off.
- `bench/fuzz.py make random 1784` (fixed charge, big-M rows with M up to
  7e5, three rows with a coefficient of 2e-8..4e-8): HiGHS 1.15.1 says
  optimal at 533.74; an exactly feasible solution has 150.29. `latest`
  says 148.31, feasible within tolerance. Shrunk to 14 rows, 19 free
  columns: HiGHS 1.15.1 302.23, optimum 140.01 (enumerating the 4
  binaries). `presolve_rule_off = 4096` (the aggregator) or zeroing the
  3.7e-8 entry removes the error.

**Cause.** In the one-row model, (9, 8, 1) misses the row by 5.0e-14 in
double arithmetic. With y = 8 and z = 1 fixed, `HighsDomain` divides what
is left by 1e-8, derives `x >= 9.000005` and rounds that with feastol in
the column's space: `ceil(9.000005 - 1e-6) = 10 > 9 = ub(x)`, a conflict.
A point that violates the row by 5e-14 is feasible (the tolerance is 1e-6
on the row), but dividing by the tiny coefficient turns that into a bound
violation of 5e-6 on the column. The column-space tolerance covers the
row tolerance only for |a| >= 1. `HPresolve::updateColImpliedBounds` does
the same, and so does the bound transfer of `doubletonEq`.

**Fix in Crestline.** The numbers of a row are rounded decimals, so what
the other columns leave of its side is off by up to about 4e-16 of the
sum of the terms' sizes. A term of two integers is exact and does not
count: on `large-int-bounds.lp`, with bounds of 4e18, counting them made
the bounds useless and the answers wrong. Divided by the coefficient, the
error is how far off the bound can be. Where that is more than feastol, a
bound of an integer column is rounded with it instead: in
`propagateRowUpper/Lower`, in objective propagation, in
`updateColImpliedBounds` and in the bound transfer of `doubletonEq`. The
one-row model and a two-column one are then right with and without
presolve (`tests/row_rounding.rs`). Of 118 wrong solves of random models
with tiny coefficients it corrects 11, with one new flag; the others fail
elsewhere.

**A wider fix, not applied.** Derive implied bounds from the side relaxed
by feastol when |a| < 1, so that no point violating the row by at most
feastol is cut off. In `propagateRowUpper/Lower` and
`updateColImpliedBounds` this fixes 7 of 11 wrong answers on 200 random
models, but changes search paths, and 2 models then meet the same pattern
elsewhere (the doubleton bound transfer; a solution rejected for an
absolute row violation of 2.4e-6 on a row with side 8e5). Each place that
divides a bound out of a row would need it.

**Not seen on the private suite** (docs/benchmarks.md): its coefficients
lie in [5.7e-3, 1.1e2] and its sides below 2e3 (no wrong answer in 216
perturbed models of it).

## Draft, not filed: objective propagation loops forever on an integer column with fractional fixed bounds

**Version.** HiGHS 1.15.1 (`HighsDomain::ObjectivePropagation::propagate`,
`HighsDomain::checkChangeBound`). `latest` has the same propagation code
but no longer meets the case: since
[PR #3272](https://github.com/ERGO-Code/HiGHS/pull/3272) (issue #3271)
its presolve, which runs for MIPs even with `presolve = off`, rounds the
bounds of integer columns (`HPresolve::checkOriginalModelBounds`).

**Symptom.** `highs --presolve off` on a model with an integer column
fixed at 4.5391e-9 that has a positive cost (Crestline's
`tests/objprop_noop_loop.rs` has a 3-column one) runs forever at 100% CPU
once feasibility jump finds an incumbent; no time limit stops it.

**Cause.** The objective propagation's loop over continuous-style columns
computes an upper bound of 0.0999 for the column; `adjustedUb` rounds it
to 0 and accepts it (0 < ub = 4.5e-9); `changeBound` finds 0 within
feastol below lb, snaps it back to lb = ub and returns without a change,
yet `checkChangeBound` returns true. The loop counts that as a bound
change and repeats with the same capacity, forever.

**Crestline's fix.** `check_change_bound` returns whether the domain
changed (its change stack grew, or it became infeasible) rather than
whether the bound was accepted. The objective propagation is the only
caller that reads the result, so runs that never meet such a no-op are
unchanged.

## Draft, not filed: the root node popped from a queue left without active nodes

**Version.** HiGHS 1.15.1 (`HighsMipSolver::run`, the search loop).

**Cause.** The loop checks `nodequeue.empty()` (no active node) at its
top, then calls `queryExternalSolution` and, on its first pass
(`root_node`), installs `nodequeue.popBestBoundNode()` unconditionally.
An external solution taken there (`kCallbackMipUserSolution`) goes
through `addIncumbent`: the new optimality limit and `performBounding`
can move the only open node to the suboptimal set (its bound within the
gap) or prune it. `popBestBoundNode` then unlinks `lowerMin`, -1: out of
bounds. Only a user callback reaches it in HiGHS; we did not run it there.

**What Crestline saw.** Its concurrent LNS helpers' solutions are taken at
the same place (`sync_concurrent_lns`): from 3 threads on, 1 solve in
64-128 of one model of the private suite ended in "pop from an empty
node queue", the queue holding one suboptimal node.

**Crestline's fix.** The root-node install checks the loop condition again
and leaves the loop when no active node remains; every other run is
unchanged.
