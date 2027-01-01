//! HighsTransformedLp::transform and untransform (bound substitution with
//! simple and variable bounds, complementation of integers), and
//! HighsLpAggregator, on a [`SepaRound`].

use super::integers::ldexp;
use super::round::*;
use crate::mip::domain::{product, term_is_zero};
use crate::mip::implications::Implications;
use crate::util::cdouble::CDouble;

/// A row `vals * x[inds] <= rhs` in the original space
/// (HighsTransformedLp::Row)
#[derive(Clone, Default)]
pub struct Row {
    pub inds: Vec<i32>,
    pub vals: Vec<f64>,
    pub rhs: CDouble,
}

impl Row {
    /// Times 2^exponent (exact)
    pub fn scale(&mut self, exponent: i32) {
        self.rhs = scaled(self.rhs, exponent);
        for v in &mut self.vals {
            *v = ldexp(*v, exponent);
        }
    }

    /// Removes the zeros, each replaced by the last entry
    pub fn remove_zeros(&mut self) {
        for i in (0..self.vals.len()).rev() {
            if self.vals[i] == 0.0 {
                self.inds.swap_remove(i);
                self.vals.swap_remove(i);
            }
        }
    }

    pub fn max_abs(&self) -> f64 {
        self.vals.iter().fold(0.0, |m: f64, v| v.abs().max_cpp(m))
    }

    pub fn min_abs(&self) -> f64 {
        self.vals.iter().fold(K_HIGHS_INF, |m: f64, v| v.abs().min_cpp(m))
    }
}

fn scaled(rhs: CDouble, exponent: i32) -> CDouble {
    CDouble::new(ldexp(rhs.hi, exponent), ldexp(rhs.lo, exponent))
}

/// A variable of a row in the transformed space, in [0, upper]
/// (HighsTransformedLp::TransformedVar)
#[derive(Clone, Copy, Default)]
pub struct Var {
    pub val: f64,
    pub upper: f64,
    /// its LP solution value, and the one with its complementation flipped:
    /// flipping back restores both exactly
    pub solval: f64,
    pub flipped_solval: f64,
    pub col: i32,
    pub complemented: bool,
    /// (cut generation relaxes integral variables with small coefficients)
    pub integral: bool,
}

/// A row in the transformed space (HighsTransformedLp::TransformedRow)
#[derive(Clone, Default)]
pub struct VarRow {
    pub vars: Vec<Var>,
    pub rhs: CDouble,
}

impl VarRow {
    pub fn scale(&mut self, exponent: i32) {
        self.rhs = scaled(self.rhs, exponent);
        for v in &mut self.vars {
            v.val = ldexp(v.val, exponent);
        }
    }

    pub fn remove_zeros(&mut self) {
        for i in (0..self.vars.len()).rev() {
            if self.vars[i].val == 0.0 {
                self.vars.swap_remove(i);
            }
        }
    }

    pub fn max_abs(&self) -> f64 {
        self.vars.iter().fold(0.0, |m: f64, v| v.val.abs().max_cpp(m))
    }

    /// flipComplementation
    #[inline]
    pub fn flip(&mut self, i: usize) {
        let v = &mut self.vars[i];
        debug_assert!(v.upper != K_HIGHS_INF);
        v.complemented = !v.complemented;
        std::mem::swap(&mut v.solval, &mut v.flipped_solval);
        self.rhs -= CDouble::product(v.upper, v.val);
        v.val = -v.val;
    }

    pub fn remove_complementation(&mut self) {
        for i in 0..self.vars.len() {
            if self.vars[i].complemented {
                self.flip(i);
            }
        }
    }

    /// The indices, values and right-hand side
    pub fn store(&self, row: &mut Row) {
        row.inds.clear();
        row.inds.extend(self.vars.iter().map(|v| v.col));
        row.vals.clear();
        row.vals.extend(self.vars.iter().map(|v| v.val));
        row.rhs = self.rhs;
    }
}

impl SepaRound {
    /// initMultiRowTransform for the columns of `rows` and those of their
    /// variable bounds, which transform adds: the others' types are not
    /// read
    pub fn forget_bound_types(&mut self, rows: &[(Vec<i32>, Vec<f64>)]) {
        for &j in rows.iter().flat_map(|r| &r.0) {
            let d = &mut self.cols[j as usize];
            d.bound_type = K_UNUSED;
            for v in [d.vub_col, d.vlb_col] {
                if v != -1 {
                    self.cols[v as usize].bound_type = K_UNUSED;
                }
            }
        }
    }

    /// HighsTransformedLp::transform. With `same_bounds`, for several rows
    /// that one untransform puts back, a column keeps the bound that an
    /// earlier row used, unless this row relaxes it out (HiGHS PR #3179;
    /// 1.15.1's path mixing did not, and its cuts could be invalid)
    #[allow(clippy::too_many_arguments)]
    pub fn transform(
        &mut self,
        inds: &[i32],
        vals: &[f64],
        rhs: impl Into<CDouble>,
        row: &mut VarRow,
        integers_positive: &mut bool,
        prefer_vbds: bool,
        same_bounds: bool,
    ) -> bool {
        debug_assert!(self.vectorsum.nonzeroinds.is_empty());
        let mut tmp_rhs: CDouble = rhs.into();
        let feastol = self.feastol;
        let small = self.small_matrix_value;
        let vars = &mut row.vars;
        vars.clear();

        for (&j, &v) in inds.iter().zip(vals) {
            let col = j as usize;
            let (lb, ub) = self.bounds(col);
            if ub - lb < small {
                tmp_rhs -= CDouble::product(lb.min_cpp(ub), v);
                continue;
            }

            if lb == -K_HIGHS_INF && ub == K_HIGHS_INF {
                self.vectorsum.clear();
                return false;
            }

            // A cut of this round may have tightened the column's bounds: its
            // variable bounds follow (cleanupVub, cleanupVlb), since the
            // slack of one is taken to be in [0, ub - lb]. One that is no
            // tighter than the column's bound is not used
            let d = &mut self.cols[col];
            if d.vub_col != -1 && self.vub[col].max_value() > ub + feastol {
                if Implications::redundant_vub(&self.vub[col], ub, feastol) {
                    d.vub_col = -1;
                    d.ub_dist = d.simple_ub_dist;
                } else {
                    Implications::tighten_vub(&mut self.vub[col], ub, feastol, self.epsilon);
                }
            }
            if d.vlb_col != -1 && self.vlb[col].min_value() < lb - feastol {
                if Implications::redundant_vlb(&self.vlb[col], lb, feastol) {
                    d.vlb_col = -1;
                    d.lb_dist = d.simple_lb_dist;
                } else {
                    Implications::tighten_vlb(&mut self.vlb[col], lb, feastol, self.epsilon);
                }
            }
            let d = *d;

            let mut var = Var { val: v, col: j, ..Default::default() };
            let simple_integral = d.integral
                && (ub - lb <= 1.5 || d.bound_dist() != 0.0 || d.simple_lb_dist == 0.0 || d.simple_ub_dist == 0.0);
            let old_bound_type = d.bound_type;
            let bt;
            if same_bounds && old_bound_type != K_UNUSED {
                if simple_integral {
                    vars.push(var);
                    continue;
                }
                let simple = old_bound_type == K_SIMPLE_LB || old_bound_type == K_SIMPLE_UB;
                bt = if simple && d.lb_dist < d.ub_dist && v > 0.0 {
                    K_SIMPLE_LB
                } else if simple && d.ub_dist < d.lb_dist && v < 0.0 {
                    K_SIMPLE_UB
                } else {
                    old_bound_type
                };
            } else if simple_integral {
                self.cols[col].bound_type = if d.simple_lb_dist < d.simple_ub_dist - feastol {
                    K_SIMPLE_LB
                } else if d.simple_ub_dist < d.simple_lb_dist - feastol {
                    K_SIMPLE_UB
                } else if v > 0.0 {
                    K_SIMPLE_LB
                } else {
                    K_SIMPLE_UB
                };
                vars.push(var);
                continue;
            } else if d.integral {
                bt = if d.vlb_col == -1 || d.ub_dist < d.lb_dist - feastol {
                    K_VARIABLE_UB
                } else if d.vub_col == -1 || d.lb_dist < d.ub_dist - feastol {
                    K_VARIABLE_LB
                } else if v > 0.0 {
                    K_VARIABLE_UB
                } else {
                    K_VARIABLE_LB
                };
            } else if d.lb_dist < d.ub_dist - feastol {
                bt = if d.vlb_col == -1 {
                    K_SIMPLE_LB
                } else if prefer_vbds || v > 0.0 || d.simple_lb_dist > d.lb_dist + feastol {
                    K_VARIABLE_LB
                } else {
                    K_SIMPLE_LB
                };
            } else if d.ub_dist < d.lb_dist - feastol {
                bt = if d.vub_col == -1 {
                    K_SIMPLE_UB
                } else if prefer_vbds || v < 0.0 || d.simple_ub_dist > d.ub_dist + feastol {
                    K_VARIABLE_UB
                } else {
                    K_SIMPLE_UB
                };
            } else if v > 0.0 {
                bt = if d.vlb_col != -1 {
                    K_VARIABLE_LB
                } else if prefer_vbds && d.vub_col != -1 {
                    K_VARIABLE_UB
                } else {
                    K_SIMPLE_LB
                };
            } else {
                bt = if d.vub_col != -1 {
                    K_VARIABLE_UB
                } else if prefer_vbds && d.vlb_col != -1 {
                    K_VARIABLE_LB
                } else {
                    K_SIMPLE_UB
                };
            }

            self.cols[col].bound_type = bt;
            // (a column that is relaxed out keeps its old type: another row
            // may have been transformed with it)
            let relaxed = match bt {
                K_SIMPLE_LB => {
                    if v > 0.0 {
                        tmp_rhs -= CDouble::product(lb, v);
                    }
                    v > 0.0
                }
                K_SIMPLE_UB => {
                    if v < 0.0 {
                        tmp_rhs -= CDouble::product(ub, v);
                    }
                    v < 0.0
                }
                K_VARIABLE_LB => {
                    let vb = self.vlb[col];
                    tmp_rhs -= CDouble::product(vb.constant, v);
                    self.vectorsum.add(d.vlb_col, CDouble::product(v, vb.coef));
                    v > 0.0
                }
                _ => {
                    let vb = self.vub[col];
                    tmp_rhs -= CDouble::product(vb.constant, v);
                    self.vectorsum.add(d.vub_col, CDouble::product(v, vb.coef));
                    var.val = -v;
                    v < 0.0
                }
            };
            if relaxed {
                self.cols[col].bound_type = old_bound_type;
            } else {
                vars.push(var);
            }
        }

        if !self.vectorsum.nonzeroinds.is_empty() {
            for v in vars.iter().filter(|v| v.val != 0.0) {
                self.vectorsum.add(v.col, v.val);
            }
            let mut vs = std::mem::take(&mut self.vectorsum);
            vs.cleanup(|col, val| {
                // the bounds only for the rare entries below epsilon
                val.abs() <= small && {
                    let (lb, ub) = self.bounds(col as usize);
                    term_is_zero(val, lb, ub, small)
                }
            });
            self.vectorsum = vs;
            vars.clear();
            for &col in &self.vectorsum.nonzeroinds {
                vars.push(Var { val: self.vectorsum.get_value(col), col, ..Default::default() });
            }
            self.vectorsum.clear();
        }

        for v in vars.iter() {
            let col = v.col as usize;
            let d = &self.cols[col];
            if d.bound_type != K_UNUSED
                && (same_bounds || !d.integral || d.bound_type == K_VARIABLE_LB || d.bound_type == K_VARIABLE_UB)
            {
                continue;
            }
            let (lb, ub) = self.bounds(col);
            let d = &mut self.cols[col];
            let at_lower = if *integers_positive {
                (lb != -K_HIGHS_INF && v.val > 0.0) || ub == K_HIGHS_INF
            } else {
                d.lb_dist < d.ub_dist
            };
            d.bound_type = if at_lower { K_SIMPLE_LB } else { K_SIMPLE_UB };
        }

        for v in vars.iter_mut() {
            let col = v.col as usize;
            let (lb, ub) = self.bounds(col);
            let d = &self.cols[col];
            v.upper = ub - lb;
            match d.bound_type {
                K_SIMPLE_LB => {
                    tmp_rhs -= CDouble::product(lb, v.val);
                    v.solval = d.lb_dist;
                }
                K_SIMPLE_UB => {
                    tmp_rhs -= CDouble::product(ub, v.val);
                    v.val = -v.val;
                    v.solval = d.ub_dist;
                }
                K_VARIABLE_LB => v.solval = d.lb_dist,
                _ => v.solval = d.ub_dist,
            }
            v.flipped_solval = v.upper - v.solval;
            v.integral = d.integral;
            if v.integral {
                *integers_positive = *integers_positive && v.val > 0.0;
            }
        }

        row.rhs = tmp_rhs;
        !(vars.is_empty() && row.rhs >= -feastol)
    }

    /// HighsTransformedLp::untransform
    pub fn untransform(&mut self, cut: &mut Row, integral: bool) -> bool {
        let mut tmp_rhs = cut.rhs;
        let num_col = self.num_col;
        for (&j, &v) in cut.inds.iter().zip(&cut.vals) {
            if v == 0.0 {
                continue;
            }
            let col = j as usize;
            let d = self.cols[col];
            // v * x, or v * (ub - x) as -v * x
            let (v, bound) = match d.bound_type {
                K_VARIABLE_LB => {
                    let vb = self.vlb[col];
                    tmp_rhs += CDouble::product(vb.constant, v);
                    self.vectorsum.add(d.vlb_col, CDouble::product(-v, vb.coef));
                    self.vectorsum.add(j, v);
                    continue;
                }
                K_VARIABLE_UB => {
                    let vb = self.vub[col];
                    tmp_rhs -= CDouble::product(vb.constant, v);
                    self.vectorsum.add(d.vub_col, CDouble::product(v, vb.coef));
                    self.vectorsum.add(j, -v);
                    continue;
                }
                K_SIMPLE_LB => (v, self.bounds(col).0),
                _ => (-v, self.bounds(col).1),
            };
            tmp_rhs += CDouble::product(v, bound);
            if col < num_col {
                self.vectorsum.add(j, v);
            } else {
                let row = col - num_col;
                for k in self.ar_start[row]..self.ar_start[row + 1] {
                    self.vectorsum.add(self.ar_index[k], CDouble::product(v, self.ar_value[k]));
                }
            }
        }

        if integral {
            self.vectorsum.cleanup(|_, val| val.abs() < 0.5);
            tmp_rhs = tmp_rhs.to_f64().round().into();
        } else {
            let mut abort = false;
            let (small, feastol) = (self.small_matrix_value, self.feastol);
            let (lower, upper) = (self.col_lower, self.col_upper);
            self.vectorsum.cleanup(|col, val| {
                let absval = val.abs();
                if absval > small && absval > feastol {
                    return false;
                }
                let (lb, ub) = (lower.at(col as usize), upper.at(col as usize));
                if term_is_zero(val, lb, ub, small) {
                    return true;
                }
                if absval > feastol {
                    return false;
                }
                // relaxed with the column's bound
                let bound = if val > 0.0 { lb } else { ub };
                if bound.abs() == K_HIGHS_INF {
                    abort = true;
                } else {
                    tmp_rhs -= CDouble::product(val, bound);
                }
                true
            });
            if abort {
                self.vectorsum.clear();
                return false;
            }
        }
        cut.rhs = tmp_rhs;

        cut.inds.clone_from(&self.vectorsum.nonzeroinds);
        cut.vals.clear();
        for &j in &cut.inds {
            let v = self.vectorsum.get_value(j);
            cut.vals.push(if integral { v.round() } else { v });
        }
        self.vectorsum.clear();
        true
    }

    /// HighsLpAggregator::addRow (HiGHS rounds these products still)
    pub fn aggr_add_row(&mut self, row: usize, weight: f64) {
        let (s, e) = (self.ar_start[row], self.ar_start[row + 1]);
        for (&j, &v) in self.ar_index[s..e].iter().zip(&self.ar_value[s..e]) {
            self.aggr.add(j, product(weight, v));
        }
        self.aggr.add((self.num_col + row) as i32, -weight);
    }

    /// HighsLpAggregator::getCurrentAggregation
    pub fn aggr_get(&mut self, inds: &mut Vec<i32>, vals: &mut Vec<f64>, negate: bool) {
        let droptol = self.small_matrix_value;
        let num_col = self.num_col as i32;
        // a small value counts on a column with large bounds (HiGHS PR #3507)
        let (lower, upper) = (self.col_lower, self.col_upper);
        self.aggr.cleanup(|col, val| {
            col < num_col && val.abs() <= droptol && term_is_zero(val, lower.at(col as usize), upper.at(col as usize), droptol)
        });
        inds.clear();
        inds.extend_from_slice(&self.aggr.nonzeroinds);
        vals.clear();
        if negate {
            vals.extend(inds.iter().map(|&j| -self.aggr.get_value(j)));
        } else {
            vals.extend(inds.iter().map(|&j| self.aggr.get_value(j)));
        }
    }

    pub fn aggr_clear(&mut self) {
        self.aggr.clear();
    }

    pub fn aggr_is_empty(&self) -> bool {
        self.aggr.nonzeroinds.is_empty()
    }
}
