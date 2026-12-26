//! Dominated columns (HPresolveDominatedCols.cpp): Achterberg et al.,
//! Presolve Reductions in Mixed Integer Programming, section 6.4, and
//! Gamrath et al., Progress in presolving for mixed integer programming.
//!
//! If x_j dominates x_k, some optimal solution has x_j = u_j or x_k = l_k.
//! If an implied bound or a clique tells which, x_k is fixed; otherwise the
//! bounds of the two that follow from the other being at its bound may be
//! tighter (predictive bound analysis). Columns are also compared with the
//! negation of others: a direction of -1 stands for the negated column.

use super::*;
use crate::util::hash::HighsHash;

/// The two shortest rows of a column that the columns it dominates must
/// also be in, and its coefficients there
#[derive(Clone, Copy)]
struct RequiredRows {
    shortest: i32,
    second: i32,
    coef: f64,
    coef_second: f64,
    /// it has a positive coefficient (times the direction, with the rows as
    /// <=) in some row: otherwise the direction is not searched
    positive_coef: bool,
}

/// By column: hashes of the rows in which it has a negative and a positive
/// coefficient (with the rows as <=, ranged ones in both)
type Signature = (u64, u64);

/// checkSignatures(scalj, j, scalk, k)
#[inline]
fn signatures_allow(scalj: i32, j: Signature, scalk: i32, k: Signature) -> bool {
    let (j_minus, j_plus) = if scalj == -1 { (j.1, j.0) } else { j };
    let (k_minus, k_plus) = if scalk == -1 { (k.1, k.0) } else { k };
    (!j_minus & k_minus) == 0 && (j_plus & !k_plus) == 0
}

struct DomCtx {
    signatures: Vec<Signature>,
    /// the columns that may be dominated, as positions in `candidates_row`,
    /// with their signatures; if `filter_row` is not -1 they are in it too.
    /// candidates_row is -1 once a column has been fixed
    candidates: Vec<(i32, Signature)>,
    candidates_row: i32,
    filter_row: i32,
    /// the matrix_version of the candidates' signatures
    version: u64,
    num_fixed_cols: i32,
    num_modified_bnds: i32,
    /// candidates and nonzeros looked at
    work: i64,
    work_limit: i64,
}

impl DomCtx {
    /// a base plus a bonus for each reduction
    fn work_limit(&self) -> i64 {
        self.work_limit + 10000 * (self.num_fixed_cols + self.num_modified_bnds) as i64
    }
    fn work_limit_reached(&self) -> bool {
        self.work > self.work_limit()
    }
}

impl Presolve<'_> {
    /// checkDominationNonZero
    #[inline]
    fn dom_non_zero(&self, row: i32, aj: f64, ak: f64) -> bool {
        let small = self.opt.small_matrix_value;
        if self.is_ranged(row) {
            return (aj - ak).abs() <= small;
        }
        // as a <= row
        if self.row_upper[row as usize] == INF {
            -aj <= -ak + small
        } else {
            aj <= ak + small
        }
    }

    /// checkDomination after its test of the signatures
    fn dominates(&mut self, ctx: &mut DomCtx, scalj: i32, j: i32, scalk: i32, k: i32) -> bool {
        let (ju, ku) = (j as usize, k as usize);
        if self.integrality[ju] == INTEGER && self.integrality[ku] == CONTINUOUS {
            return false;
        }
        if scalj as f64 * self.col_cost[ju]
            > (scalk as f64).mul_add_c(self.col_cost[ku], self.opt.small_matrix_value)
        {
            return false;
        }
        let mut p = self.colhead[ju];
        while p != -1 {
            let pu = p as usize;
            ctx.work += 1;
            let row = self.a_row[pu];
            let ak_pos = self.find_nonzero(row, k);
            let ak = if ak_pos == -1 { 0.0 } else { self.a_value[ak_pos as usize] };
            if !self.dom_non_zero(row, scalj as f64 * self.a_value[pu], scalk as f64 * ak) {
                return false;
            }
            p = self.a_next[pu];
        }
        // the rows that only have k
        let mut p = self.colhead[ku];
        while p != -1 {
            let pu = p as usize;
            ctx.work += 1;
            let row = self.a_row[pu];
            if self.find_nonzero(row, j) == -1 && !self.dom_non_zero(row, 0.0, scalk as f64 * self.a_value[pu]) {
                return false;
            }
            p = self.a_next[pu];
        }
        true
    }

    fn dom_fix_col(&mut self, ctx: &mut DomCtx, col: i32, direction: i32) -> R {
        ctx.num_fixed_cols += 1;
        ctx.candidates_row = -1;
        if direction > 0 {
            self.fix_col_to_upper(col)?;
        } else {
            self.fix_col_to_lower(col)?;
        }
        self.remove_row_singletons()?;
        self.remove_doubleton_equations()
    }

    /// Predictive bound analysis (theorem 3 of Gamrath et al.): tightens
    /// the bounds of `col` given that `other_col` is at `other_col_bound`.
    /// `col_is_at_upper`: col is the dominating column of the pair (for a
    /// negated one the parts of the theorem swap accordingly)
    #[allow(clippy::too_many_arguments)]
    fn dom_tighten_bounds(
        &mut self,
        ctx: &mut DomCtx,
        col: i32,
        col_bound: f64,
        col_is_at_upper: bool,
        other_col: i32,
        other_col_bound: f64,
        pattern: i32,
    ) -> R {
        let c = col as usize;
        if self.col_lower[c] == self.col_upper[c] {
            return Ok(());
        }
        let mut lower_bound;
        let mut upper_bound;
        if col_is_at_upper {
            // (i), (iii) and, if the cost is not positive, (v)
            upper_bound = self.compute_implied_upper_bound(col, other_col, other_col_bound, pattern);
            lower_bound = std_min(col_bound, self.compute_implied_lower_bound(col, other_col, other_col_bound, pattern));
            if self.col_cost[c] <= 0.0 {
                let worst_case_upper = self.compute_worst_case_upper_bound(col, other_col, other_col_bound, pattern);
                lower_bound = std_max(lower_bound, std_min(col_bound, worst_case_upper));
            }
        } else {
            // (ii), (iv) and, if the cost is not negative, (vi)
            lower_bound = self.compute_implied_lower_bound(col, other_col, other_col_bound, pattern);
            upper_bound = std_max(col_bound, self.compute_implied_upper_bound(col, other_col, other_col_bound, pattern));
            if self.col_cost[c] >= 0.0 {
                let worst_case_lower = self.compute_worst_case_lower_bound(col, other_col, other_col_bound, pattern);
                upper_bound = std_min(upper_bound, std_max(col_bound, worst_case_lower));
            }
        }
        // (an infinite one means that a row cannot be met, not a bound)
        if lower_bound < INF && lower_bound > self.col_lower[c] + self.primal_feastol {
            if lower_bound == self.col_upper[c] {
                return self.dom_fix_col(ctx, col, 1);
            } else if self.integrality[c] != CONTINUOUS {
                ctx.num_modified_bnds += 1;
                self.change_col_lower(col, lower_bound)?;
            }
        }
        if upper_bound > -INF && upper_bound < self.col_upper[c] - self.primal_feastol {
            if upper_bound == self.col_lower[c] {
                return self.dom_fix_col(ctx, col, -1);
            } else if self.integrality[c] != CONTINUOUS {
                ctx.num_modified_bnds += 1;
                self.change_col_upper(col, upper_bound)?;
            }
        }
        Ok(())
    }

    /// checkCols: if `col` (times the direction) dominates k (times
    /// `direction_k`), fixes k or strengthens the bounds of both
    #[allow(clippy::too_many_arguments)]
    fn dom_check_cols(
        &mut self,
        ctx: &mut DomCtx,
        col: i32,
        k: i32,
        direction: i32,
        direction_k: i32,
        bound_implied: bool,
        has_cliques: bool,
        same_var_type: bool,
    ) -> R {
        let (c, ku) = (col as usize, k as usize);
        let dominating_bound = if direction > 0 { self.col_upper[c] } else { self.col_lower[c] };
        let dominated_bound = if direction_k > 0 { self.col_lower[ku] } else { self.col_upper[ku] };
        let dominating_finite = direction as f64 * dominating_bound != INF;
        let dominated_finite = direction_k as f64 * dominated_bound != -INF;
        let try_to_fix = dominated_finite && (bound_implied || has_cliques);
        let try_to_strengthen = (dominating_finite || dominated_finite) && same_var_type;
        if !(try_to_fix || try_to_strengthen) || !self.dominates(ctx, direction, col, direction_k, k) {
            return Ok(());
        }
        if try_to_fix
            && (bound_implied
                || self.cliquetable().have_common_clique(
                    CliqueVar::new(col, (direction > 0) as i32),
                    CliqueVar::new(k, (direction_k > 0) as i32),
                ))
        {
            return self.dom_fix_col(ctx, k, -direction_k);
        }
        if try_to_strengthen {
            let pattern = direction * direction_k;
            if dominated_finite {
                self.dom_tighten_bounds(ctx, col, dominating_bound, direction > 0, k, dominated_bound, pattern)?;
            }
            if self.col_deleted[c] == 0 && dominating_finite {
                self.dom_tighten_bounds(ctx, k, dominated_bound, direction_k < 0, col, dominating_bound, pattern)?;
            }
        }
        Ok(())
    }

    /// checkRow: compares `col` with the candidates
    fn dom_check_candidates(
        &mut self,
        ctx: &mut DomCtx,
        rows: &RequiredRows,
        col: i32,
        direction: i32,
        has_cliques: bool,
    ) -> R {
        let (c, row) = (col as usize, rows.shortest);
        let d = direction as f64;
        let sig = ctx.signatures[c];
        for i in 0..ctx.candidates.len() {
            ctx.work += 1;
            let (pos, sig_k) = ctx.candidates[i];
            // most are ruled out by the signatures: read in sequence, valid
            // while the matrix is as it was
            if self.matrix_version == ctx.version
                && !signatures_allow(direction, sig, direction, sig_k)
                && !signatures_allow(direction, sig, -direction, sig_k)
            {
                continue;
            }
            let p = pos as usize;
            if self.a_value[p] == 0.0 || self.a_row[p] != row {
                continue;
            }
            let k = self.a_col[p];
            let ku = k as usize;
            if k == col || self.col_deleted[ku] != 0 {
                continue;
            }
            for direction_k in [direction, -direction] {
                if !signatures_allow(direction, sig, direction_k, ctx.signatures[ku]) {
                    continue;
                }
                // (a reduction may have changed the nonzero)
                if self.a_value[p] == 0.0 || self.a_row[p] != row {
                    break;
                }
                // the required rows first: cheaper than the columns
                let dk = direction_k as f64;
                if !self.dom_non_zero(row, d * rows.coef, dk * self.a_value[p]) {
                    continue;
                }
                if rows.second != -1 && self.row_deleted[rows.second as usize] == 0 {
                    ctx.work += 1;
                    let q = self.find_nonzero(rows.second, k);
                    if q == -1 || !self.dom_non_zero(rows.second, d * rows.coef_second, dk * self.a_value[q as usize]) {
                        continue;
                    }
                }
                let bound_implied = if direction > 0 { self.is_upper_implied(col) } else { self.is_lower_implied(col) };
                let (int_c, int_k) = (self.integrality[c], self.integrality[ku]);
                let same_var_type =
                    (int_c != CONTINUOUS && int_k != CONTINUOUS) || (int_c != INTEGER && int_k != INTEGER);
                if !bound_implied && !has_cliques && !same_var_type {
                    continue;
                }
                self.dom_check_cols(ctx, col, k, direction, direction_k, bound_implied, has_cliques, same_var_type)?;
                if self.col_deleted[c] != 0 || self.row_deleted[row as usize] != 0 || self.col_deleted[ku] != 0 {
                    break;
                }
            }
            if self.col_deleted[c] != 0 || self.row_deleted[row as usize] != 0 {
                break;
            }
        }
        Ok(())
    }

    /// getDominationRows
    fn dom_required_rows(&self, col: i32, direction: i32) -> RequiredRows {
        let mut rows =
            RequiredRows { shortest: -1, second: -1, coef: 0.0, coef_second: 0.0, positive_coef: false };
        let shorter = |a: i32, b: i32| {
            b == -1 || (self.rowsize[a as usize], a) < (self.rowsize[b as usize], b)
        };
        for (row, v) in col_iter!(self, col) {
            let scale = if self.row_upper[row as usize] != INF { direction } else { -direction };
            if scale as f64 * v > 0.0 {
                rows.positive_coef = true;
            } else if !self.is_ranged(row) {
                continue;
            }
            // (a ranged row is required in both directions: the coefficients
            // must be equal there)
            if shorter(row, rows.shortest) {
                rows.second = rows.shortest;
                rows.coef_second = rows.coef;
                rows.shortest = row;
                rows.coef = v;
            } else if shorter(row, rows.second) {
                rows.second = row;
                rows.coef_second = v;
            }
        }
        rows
    }

    fn dom_collect_candidates(&mut self, ctx: &mut DomCtx, row: i32, filter_row: i32) {
        let positions = self.get_row_positions(row);
        ctx.work += positions.len() as i64;
        ctx.candidates.clear();
        for pos in positions {
            let k = self.a_col[pos as usize];
            if filter_row != -1 {
                ctx.work += 1;
                if self.find_nonzero(filter_row, k) == -1 {
                    continue;
                }
            }
            ctx.candidates.push((pos, ctx.signatures[k as usize]));
        }
        ctx.candidates_row = row;
        ctx.filter_row = filter_row;
        ctx.version = self.matrix_version;
    }

    pub(crate) fn dominated_columns(&mut self) -> R {
        let mut ctx = DomCtx {
            signatures: vec![(0, 0); self.num_col as usize],
            candidates: Vec::new(),
            candidates_row: -1,
            filter_row: -1,
            version: 0,
            num_fixed_cols: 0,
            num_modified_bnds: 0,
            work: 0,
            work_limit: (10 * self.num_nonzeros() as i64).max(10000000),
        };
        for i in 0..self.a_value.len() {
            if self.a_value[i] == 0.0 {
                continue;
            }
            let row = self.a_row[i];
            let bit = 1u64 << (row.highs_hash() >> 58);
            let sig = &mut ctx.signatures[self.a_col[i] as usize];
            let positive = self.a_value[i] > 0.0;
            if self.row_lower[row as usize] != -INF {
                *(if positive { &mut sig.0 } else { &mut sig.1 }) |= bit;
            }
            if self.row_upper[row as usize] != INF {
                *(if positive { &mut sig.1 } else { &mut sig.0 }) |= bit;
            }
        }

        // the columns by their required rows: those with the same ones share
        // the candidates
        let mut cols: Vec<(i32, i32, i32, i32)> = Vec::new();
        for j in 0..self.num_col {
            if self.col_deleted[j as usize] != 0 {
                continue;
            }
            for direction in [-1, 1] {
                let rows = self.dom_required_rows(j, direction);
                if rows.positive_coef {
                    cols.push((rows.shortest, rows.second, j, direction));
                }
            }
        }
        cols.sort_unstable();

        let mut start = 0;
        while start < cols.len() && !ctx.work_limit_reached() {
            let group = (cols[start].0, cols[start].1);
            let end = start + cols[start..].iter().take_while(|c| (c.0, c.1) == group).count();
            for i in start..end {
                if i % 100 == 0 {
                    self.check_time_limit()?;
                }
                if ctx.work_limit_reached() {
                    break;
                }
                let (_, _, j, direction) = cols[i];
                if self.col_deleted[j as usize] != 0 {
                    continue;
                }
                // (reductions may have changed them)
                let rows = self.dom_required_rows(j, direction);
                let has_cliques = self.is_binary(j)
                    && self.cliquetable().num_cliques(CliqueVar::new(j, (direction > 0) as i32)) > 0;
                if !rows.positive_coef {
                    continue;
                }
                // the second row is only worth a filter for several columns:
                // each candidate is tested against it anyway
                let filter_row = if end - start > 1 && (rows.shortest, rows.second) == group { rows.second } else { -1 };
                if rows.shortest != ctx.candidates_row || filter_row != ctx.filter_row {
                    self.dom_collect_candidates(&mut ctx, rows.shortest, filter_row);
                }
                self.dom_check_candidates(&mut ctx, &rows, j, direction, has_cliques)?;
            }
            start = end;
        }

        self.log_dev(
            LOG_INFO,
            &format!(
                "Dominated columns: fixed {} columns, strengthened {} bounds, used {} of {} work units{}\n",
                ctx.num_fixed_cols,
                ctx.num_modified_bnds,
                ctx.work,
                ctx.work_limit(),
                if ctx.work_limit_reached() { " (limit reached)" } else { "" }
            ),
        );
        Ok(())
    }
}
