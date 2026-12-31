//! fourierMotzkin: eliminates continuous columns without cost. Each pair of
//! a row that bounds the column above and one that bounds it below, its own
//! bounds included, gives a new row without it, and then the old rows go.
//! Only while the matrix does not grow.

use super::*;
use crate::mip::cuts::sort::pdqsort;
use std::collections::{BTreeSet, HashMap};

/// The bounds of the column, as rows
const UPPER_BOUND_ROW: i32 = -2;
const LOWER_BOUND_ROW: i32 = -3;

/// What the elimination of a column removes: nonzeros, then rows. Worth it
/// if larger than (0, 0)
type Reduction = (i64, i64);

/// An indexed max-heap of columns
struct Heap {
    entries: Vec<(Reduction, i32)>,
    pos: Vec<i32>,
}

impl Heap {
    fn contains(&self, col: i32) -> bool {
        self.pos[col as usize] != -1
    }

    fn push(&mut self, col: i32, red: Reduction) {
        self.pos[col as usize] = self.entries.len() as i32;
        self.entries.push((red, col));
    }

    fn insert(&mut self, col: i32, red: Reduction) {
        self.push(col, red);
        self.sift_up(self.entries.len() - 1);
    }

    fn remove(&mut self, col: i32) {
        let p = self.pos[col as usize];
        if p != -1 {
            self.swap(p as usize, self.entries.len() - 1);
            self.pos[col as usize] = -1;
            self.entries.pop();
            self.sift(p as usize);
        }
    }

    fn update(&mut self, col: i32, red: Reduction) {
        let p = self.pos[col as usize] as usize;
        self.entries[p].0 = red;
        self.sift(p);
    }

    fn heapify(&mut self) {
        for i in (0..self.entries.len() / 2).rev() {
            self.sift_down(i);
        }
    }

    fn better(&self, i: usize, j: usize) -> bool {
        self.entries[i].0 > self.entries[j].0
    }

    fn swap(&mut self, i: usize, j: usize) {
        self.entries.swap(i, j);
        self.pos[self.entries[i].1 as usize] = i as i32;
        self.pos[self.entries[j].1 as usize] = j as i32;
    }

    fn sift(&mut self, i: usize) {
        if i < self.entries.len() {
            self.sift_up(i);
            self.sift_down(i);
        }
    }

    fn sift_up(&mut self, mut i: usize) {
        while i > 0 {
            let parent = (i - 1) / 2;
            if !self.better(i, parent) {
                break;
            }
            self.swap(i, parent);
            i = parent;
        }
    }

    fn sift_down(&mut self, mut i: usize) {
        loop {
            let mut best = i;
            for child in [2 * i + 1, 2 * i + 2] {
                if child < self.entries.len() && self.better(child, best) {
                    best = child;
                }
            }
            if best == i {
                break;
            }
            self.swap(i, best);
            i = best;
        }
    }
}

struct Work {
    /// the rows that bound the column above and below: a row with two sides
    /// is in both
    plus: Vec<i32>,
    minus: Vec<i32>,
    /// the other columns of these rows, and how often each is in them
    affected: Vec<i32>,
    count: Vec<[i32; 2]>,
}

struct NewRow {
    entries: Vec<(i32, CDouble)>,
    upper: f64,
    /// the rows of the model at the start that it is a sum of
    origins: BTreeSet<i32>,
}

impl Presolve<'_> {
    pub(crate) fn fourier_motzkin(&mut self) -> R {
        self.logged(RULE_FOURIER_MOTZKIN, Self::eliminate_columns)?;
        self.check_limits()
    }

    fn eliminate_columns(&mut self) -> R {
        // after so many columns in a row that are not worth it
        const MAX_NUM_FAILS: i32 = 100;
        const MAX_HEAP_SIZE: usize = 10000;
        let ncol = self.num_col as usize;
        let mut candidates: Vec<i32> = (0..self.num_col).filter(|&col| self.is_eliminable(col)).collect();
        pdqsort(&mut candidates, |&a, &b| self.colsize[a as usize] < self.colsize[b as usize]);
        let mut w = Work { plus: Vec::new(), minus: Vec::new(), affected: Vec::new(), count: vec![[0; 2]; ncol] };
        let mut heap = Heap { entries: Vec::new(), pos: vec![-1; ncol] };
        let mut num_fails = 0;
        for col in candidates {
            let red = self.elimination(col, &mut w);
            w.affected.clear();
            if red <= (0, 0) {
                num_fails += 1;
                if num_fails > MAX_NUM_FAILS {
                    break;
                }
                continue;
            }
            num_fails = 0;
            heap.push(col, red);
            if heap.entries.len() >= MAX_HEAP_SIZE {
                break;
            }
        }
        heap.heapify();

        let (mut num_cols, mut num_rows, mut num_added) = (0, 0, 0);
        let mut mark = vec![-1; ncol];
        let mut origins: HashMap<i32, BTreeSet<i32>> = HashMap::new();
        while let Some(&(_, col)) = heap.entries.first() {
            heap.remove(col);
            self.elimination(col, &mut w);
            let new_rows = self.combined_rows(col, &w, num_cols, &origins, &mut mark)?;

            let c = col as usize;
            let mut old_rows = w.plus.clone();
            old_rows.extend(w.minus.iter().filter(|&&row| row >= 0 && !self.is_ranged(row)));
            old_rows.retain(|&row| row >= 0);
            for &row in &old_rows {
                let r = row as usize;
                self.ps.eliminated_row(col, self.row_lower[r], self.row_upper[r], row_iter!(self, row));
            }
            self.ps.eliminated_col(col, self.col_lower[c], self.col_upper[c], old_rows.len());

            num_added += new_rows.len();
            self.append_rows(new_rows, &mut origins);
            self.mark_col_deleted(col);
            num_cols += 1;
            num_rows += old_rows.len();
            for row in old_rows {
                origins.remove(&row);
                self.remove_row(row);
            }

            let affected = std::mem::take(&mut w.affected);
            for &k in &affected {
                let mut red = (0, 0);
                if self.is_eliminable(k) {
                    red = self.elimination(k, &mut w);
                    w.affected.clear();
                }
                if red <= (0, 0) {
                    heap.remove(k);
                } else if heap.contains(k) {
                    heap.update(k, red);
                } else {
                    heap.insert(k, red);
                }
            }
            if self.check_limits().is_err() {
                break;
            }
        }

        if num_cols > 0 {
            self.ps.fourier_motzkin_block(num_cols);
            let msg = crate::util::printf::sprintf(
                "Fourier-Motzkin (without objective reformulation) added %d rows and eliminated %d rows and %d columns\n",
                &[(num_added as i32).into(), (num_rows as i32).into(), num_cols.into()],
            );
            self.log_dev(LOG_INFO, &msg);
        }
        Ok(())
    }

    /// isCandidate
    fn is_eliminable(&self, col: i32) -> bool {
        const MAX_COEF: f64 = 1e3;
        let c = col as usize;
        self.col_deleted[c] == 0
            && self.colsize[c] != 0
            && self.integrality[c] == CONTINUOUS
            && self.col_cost[c] == 0.0
            && col_iter!(self, col).all(|(row, val)| {
                !self.is_equation(row) && (val == 0.0 || (val.abs() >= 1.0 / MAX_COEF && val.abs() <= MAX_COEF))
            })
    }

    /// checkNonZeros: the rows of the column and the other columns in them,
    /// and an estimate of what its elimination removes; (0, 0) if the column
    /// is not bounded above or below
    fn elimination(&self, col: i32, w: &mut Work) -> Reduction {
        let c = col as usize;
        w.plus.clear();
        w.minus.clear();
        let mut num_entries = [0, 0];
        for (row, val) in col_iter!(self, col) {
            let r = row as usize;
            let direction = if self.row_upper[r] != INF { 1.0 } else { -1.0 };
            let ranged = self.is_ranged(row);
            if ranged || direction * val > 0.0 {
                w.plus.push(row);
                num_entries[0] += self.rowsize[r] as i64;
            }
            if ranged || !(direction * val > 0.0) {
                w.minus.push(row);
                num_entries[1] += self.rowsize[r] as i64;
            }
        }
        if self.col_upper[c] != INF {
            w.plus.push(UPPER_BOUND_ROW);
            num_entries[0] += 1;
        }
        if self.col_lower[c] != -INF {
            w.minus.push(LOWER_BOUND_ROW);
            num_entries[1] += 1;
        }
        if w.plus.is_empty() || w.minus.is_empty() {
            // (for other reductions)
            w.plus.clear();
            w.minus.clear();
            return (0, 0);
        }

        for (side, rows) in [&w.plus, &w.minus].into_iter().enumerate() {
            for &row in rows.iter().filter(|&&row| row >= 0) {
                for (k, _) in row_iter!(self, row).filter(|e| e.0 != col) {
                    let count = &mut w.count[k as usize];
                    if *count == [0; 2] {
                        w.affected.push(k);
                    }
                    count[side] += 1;
                }
            }
        }
        // a column in both rows of a pair is once in the new one
        let mut shared = 0;
        for &k in &w.affected {
            let [plus, minus] = std::mem::take(&mut w.count[k as usize]);
            shared += plus as i64 * minus as i64;
        }
        let (plus, minus) = (w.plus.len() as i64, w.minus.len() as i64);
        let num_new = plus * (num_entries[1] - minus) + minus * (num_entries[0] - plus) - shared;
        (num_entries[0] + num_entries[1] - num_new, plus + minus - plus * minus)
    }

    /// The new rows sum a_j x_j <= upper of all pairs, but for the redundant
    /// ones
    fn combined_rows(
        &mut self,
        col: i32,
        w: &Work,
        num_cols: i32,
        origins: &HashMap<i32, BTreeSet<i32>>,
        mark: &mut [i32],
    ) -> Result<Vec<NewRow>, Stop> {
        let mut new_rows = Vec::new();
        for &plus in &w.plus {
            let (plus_coef, plus_dir, plus_bound) = self.bounding_row(plus, col, 1.0);
            for &minus in &w.minus {
                let (minus_coef, minus_dir, minus_bound) = self.bounding_row(minus, col, -1.0);
                // the violation of the new row is never more than the larger
                // one of the two
                let s = (plus_coef * minus_coef) / (plus_coef + minus_coef);
                let (plus_scale, minus_scale) = (s / plus_coef, s / minus_coef);
                let mut entries: Vec<(i32, CDouble)> = Vec::new();
                for (row, scale) in [(plus, plus_dir * plus_scale), (minus, minus_dir * minus_scale)] {
                    if row < 0 {
                        continue;
                    }
                    for (k, val) in row_iter!(self, row).filter(|e| e.0 != col) {
                        let m = &mut mark[k as usize];
                        if *m == -1 {
                            *m = entries.len() as i32;
                            entries.push((k, CDouble::from(scale * val)));
                        } else {
                            entries[*m as usize].1 += scale * val;
                        }
                    }
                }
                for e in &entries {
                    mark[e.0 as usize] = -1;
                }
                entries.retain(|e| !(e.1.abs() <= self.opt.small_matrix_value));
                let upper = (CDouble::from(plus_scale) * plus_bound + CDouble::from(minus_scale) * minus_bound).to_f64();
                if self.new_row_redundant(&entries, upper)? {
                    continue;
                }

                // Cernikov: redundant if it is a sum of more than n + 1 of
                // the original rows after n eliminations
                let mut set = BTreeSet::new();
                for row in [plus, minus] {
                    match (row, origins.get(&row)) {
                        (UPPER_BOUND_ROW, _) => _ = set.insert(-(2 * col + 1)),
                        (LOWER_BOUND_ROW, _) => _ = set.insert(-(2 * col + 2)),
                        (_, Some(rows)) => set.extend(rows),
                        (_, None) => _ = set.insert(row),
                    }
                }
                if set.len() as i32 <= num_cols + 2 {
                    new_rows.push(NewRow { entries, upper, origins: set });
                }
            }
        }
        Ok(new_rows)
    }

    /// getRowData: the row, or bound, times `multiplier`: the absolute
    /// coefficient of the column, the sign that makes the row an upper bound
    /// and its side then
    fn bounding_row(&mut self, row: i32, col: i32, multiplier: f64) -> (f64, f64, f64) {
        let (r, c) = (row as usize, col as usize);
        if row < 0 {
            return (1.0, 1.0, if multiplier > 0.0 { self.col_upper[c] } else { -self.col_lower[c] });
        }
        let pos = self.find_nonzero(row, col);
        let val = self.a_value[pos as usize];
        if multiplier * val > 0.0 {
            (val.abs(), 1.0, self.row_upper[r])
        } else {
            (val.abs(), -1.0, -self.row_lower[r])
        }
    }

    /// checkNewRow
    fn new_row_redundant(&self, entries: &[(i32, CDouble)], upper: f64) -> Result<bool, Stop> {
        let mut implied = [Some(CDouble::from(0.0)); 2];
        for &(k, val) in entries {
            let mut bounds = [self.col_lower[k as usize], self.col_upper[k as usize]];
            if !(val > 0.0) {
                bounds.reverse();
            }
            for (sum, bound) in implied.iter_mut().zip(bounds) {
                *sum = sum.filter(|_| bound.abs() != INF).map(|s| s + val * bound);
            }
            if implied == [None; 2] {
                return Ok(false);
            }
        }
        if implied[0].is_some_and(|lower| lower.to_f64() > upper + self.primal_feastol) {
            return Err(Stop::PrimalInfeasible);
        }
        Ok(implied[1].is_some_and(|max| max.to_f64() <= upper + self.primal_feastol))
    }

    /// addToMatrix: rows with only an upper side at the end of the model
    fn append_rows(&mut self, rows: Vec<NewRow>, origins: &mut HashMap<i32, BTreeSet<i32>>) {
        if rows.is_empty() {
            return;
        }
        let first = self.num_row;
        self.num_row += rows.len() as i32;
        let nr = self.num_row as usize;
        self.ps.append_rows(self.host.append_rows(rows.len() as i32), rows.len());
        self.row_lower.resize(nr, -INF);
        self.row_upper.extend(rows.iter().map(|row| row.upper));
        self.rowroot.resize(nr, -1);
        self.rowsize.resize(nr, 0);
        self.rowsize_integer.resize(nr, 0);
        self.rowsize_impl_int.resize(nr, 0);
        self.rowsize_singleton.resize(nr, 0);
        self.row_carry.resize(nr, 0.0);
        self.row_dual_lower.resize(nr, -INF);
        self.row_dual_upper.resize(nr, 0.0);
        self.impl_row_dual_lower.resize(nr, -INF);
        self.impl_row_dual_upper.resize(nr, INF);
        self.row_dual_lower_source.resize(nr, -1);
        self.row_dual_upper_source.resize(nr, -1);
        self.col_impl_source_by_row.resize(nr, Default::default());
        self.changed_row_flag.resize(nr, 0);
        self.row_deleted.resize(nr, 0);
        self.row_checked.resize(nr, 0);
        self.row_has_dual_subst_candidate.resize(nr, 1);
        self.eqsize.resize(nr, -1);
        self.implied_row_bounds.set_num_sums(nr);
        self.implications().resize(self.num_col, self.num_row);
        for (row, new_row) in (first..).zip(rows) {
            for (col, val) in new_row.entries {
                self.add_to_matrix(row, col, val.to_f64());
            }
            if self.rowsize[row as usize] == 1 {
                self.singleton_rows.push(row);
            }
            origins.insert(row, new_row.origins);
        }
    }
}
