//! HighsTransformedLp::transform and untransform (bound substitution with
//! simple and variable bounds, complementation of integers), and
//! HighsLpAggregator, on a [`SepaRound`].

use super::round::*;
use crate::mip::domain::{coef, left_out, product, range, side, term_is_zero, HIGHS_1_15};
use crate::util::cdouble::CDouble;

impl SepaRound {
    /// HighsImplications::cleanupVub(col, vubCol, vub, ub, ..., false), and
    /// a redundant bound (no tighter than the column's) is not used (HiGHS
    /// PR #3177)
    fn cleanup_vub(&mut self, col: usize, ub: f64) {
        let vub = &mut self.vub[col];
        let maxub = CDouble::from(vub.max_value());
        let minub = CDouble::from(vub.min_value());
        if minub >= ub - self.feastol {
            if !HIGHS_1_15 {
                let d = &mut self.cols[col];
                d.vub_col = -1;
                d.ub_dist = d.simple_ub_dist;
            }
        } else if maxub > ub + if HIGHS_1_15 { self.epsilon } else { 0.0 } {
            if vub.coef > 0.0 {
                vub.coef = side(ub - minub);
            } else {
                vub.constant = ub;
                vub.coef = -coef(ub - minub);
            }
        }
    }

    /// HighsImplications::cleanupVlb, as cleanup_vub
    fn cleanup_vlb(&mut self, col: usize, lb: f64) {
        let vlb = &mut self.vlb[col];
        let maxlb = CDouble::from(vlb.max_value());
        let minlb = CDouble::from(vlb.min_value());
        if maxlb <= lb + self.feastol {
            if !HIGHS_1_15 {
                let d = &mut self.cols[col];
                d.vlb_col = -1;
                d.lb_dist = d.simple_lb_dist;
            }
        } else if minlb < lb - if HIGHS_1_15 { self.epsilon } else { 0.0 } {
            if vlb.coef < 0.0 {
                vlb.coef = coef(lb - maxlb);
            } else {
                vlb.constant = lb;
                vlb.coef = -side(lb - maxlb);
            }
        }
    }

    /// initMultiRowTransform (HiGHS PR #3179) for the columns of `rows`
    /// and those of their variable bounds, which transform adds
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

    /// left_out for a term of transform's sum, where a column with a
    /// variable bound is already the distance to it
    #[inline]
    fn left_out_of_sum(&mut self, v: CDouble, col: usize) -> CDouble {
        if v == 0.0 {
            return v;
        }
        let (lb, ub) = self.bounds(col);
        let bt = self.cols[col].bound_type;
        if bt == K_VARIABLE_LB || bt == K_VARIABLE_UB {
            left_out(v, 0.0, range(lb, ub))
        } else {
            left_out(v, lb, ub)
        }
    }

    /// HighsTransformedLp::transform. With `same_bounds`, for several rows
    /// that one untransform puts back, a column keeps the bound that an
    /// earlier row used, unless this row relaxes it out (HiGHS PR #3179;
    /// 1.15.1's path mixing did not, and its cuts could be invalid)
    #[allow(clippy::too_many_arguments)]
    pub fn transform(
        &mut self,
        vals: &mut Vec<f64>,
        upper: &mut Vec<f64>,
        solval: &mut Vec<f64>,
        inds: &mut Vec<i32>,
        rhs: &mut f64,
        integers_positive: &mut bool,
        prefer_vbds: bool,
        same_bounds: bool,
    ) -> bool {
        debug_assert!(self.vectorsum.nonzeroinds.is_empty());
        let mut tmp_rhs = CDouble::from(*rhs);
        let feastol = self.feastol;
        let small = self.small_matrix_value;
        let mut num_nz = inds.len();

        let mut i = 0;
        while i < num_nz {
            let col = inds[i] as usize;
            let (lb, ub) = self.bounds(col);

            macro_rules! remove {
                () => {{
                    num_nz -= 1;
                    inds[i] = inds[num_nz];
                    vals[i] = vals[num_nz];
                    inds[num_nz] = 0;
                    vals[num_nz] = 0.0;
                }};
            }

            if ub - lb < small {
                let fixed = if HIGHS_1_15 || vals[i] > 0.0 { lb.min_cpp(ub) } else { lb.max_cpp(ub) };
                tmp_rhs -= product(fixed, vals[i]);
                remove!();
                continue;
            }

            if lb == -K_HIGHS_INF && ub == K_HIGHS_INF {
                self.vectorsum.clear();
                return false;
            }

            let d = self.cols[col];
            // (beyond the column's bound, the distance to the variable bound
            // could exceed `upper`)
            let beyond = if HIGHS_1_15 { feastol } else { 0.0 };
            if d.vub_col != -1 && self.vub[col].max_value() > ub + beyond {
                self.cleanup_vub(col, ub);
            }
            if d.vlb_col != -1 && self.vlb[col].min_value() < lb - beyond {
                self.cleanup_vlb(col, lb);
            }
            let d = self.cols[col];

            let old_bound_type = d.bound_type;
            let v = vals[i];
            let bt;
            if same_bounds && old_bound_type != K_UNUSED {
                if d.integral
                    && (ub - lb <= 1.5
                        || d.bound_dist() != 0.0
                        || d.simple_lb_dist == 0.0
                        || d.simple_ub_dist == 0.0)
                {
                    i += 1;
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
            } else if d.integral {
                if ub - lb <= 1.5
                    || d.bound_dist() != 0.0
                    || d.simple_lb_dist == 0.0
                    || d.simple_ub_dist == 0.0
                {
                    self.cols[col].bound_type = if d.simple_lb_dist < d.simple_ub_dist - feastol {
                        K_SIMPLE_LB
                    } else if d.simple_ub_dist < d.simple_lb_dist - feastol {
                        K_SIMPLE_UB
                    } else if v > 0.0 {
                        K_SIMPLE_LB
                    } else {
                        K_SIMPLE_UB
                    };
                    i += 1;
                    continue;
                }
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

            match bt {
                K_SIMPLE_LB => {
                    if v > 0.0 {
                        tmp_rhs -= product(lb, v);
                        self.cols[col].bound_type = old_bound_type;
                        remove!();
                        continue;
                    }
                }
                K_SIMPLE_UB => {
                    if v < 0.0 {
                        tmp_rhs -= product(ub, v);
                        self.cols[col].bound_type = old_bound_type;
                        remove!();
                        continue;
                    }
                }
                K_VARIABLE_LB => {
                    let vb = self.vlb[col];
                    tmp_rhs -= product(vb.constant, v);
                    self.vectorsum.add(d.vlb_col, product(v, vb.coef));
                    if v > 0.0 {
                        self.cols[col].bound_type = old_bound_type;
                        remove!();
                        continue;
                    }
                }
                _ => {
                    let vb = self.vub[col];
                    tmp_rhs -= product(vb.constant, v);
                    self.vectorsum.add(d.vub_col, product(v, vb.coef));
                    vals[i] = -v;
                    if vals[i] > 0.0 {
                        self.cols[col].bound_type = old_bound_type;
                        remove!();
                        continue;
                    }
                }
            }
            self.cols[col].bound_type = bt;
            i += 1;
        }

        if !self.vectorsum.nonzeroinds.is_empty() {
            for j in 0..num_nz {
                if vals[j] != 0.0 {
                    self.vectorsum.add(inds[j], vals[j]);
                }
            }
            if HIGHS_1_15 {
                self.vectorsum.cleanup(|_, val| val.abs() <= small);
            } else {
                let mut vs = std::mem::take(&mut self.vectorsum);
                vs.cleanup(|col, val| {
                    // the bounds only for the rare entries below epsilon
                    val.abs() <= small && {
                        let (lb, ub) = self.bounds(col as usize);
                        let zero = term_is_zero(val, lb, ub, small);
                        if zero {
                            tmp_rhs += self.left_out_of_sum(val.into(), col as usize);
                        }
                        zero
                    }
                });
                self.vectorsum = vs;
            }
            inds.clear();
            inds.extend_from_slice(&self.vectorsum.nonzeroinds);
            num_nz = inds.len();
            vals.clear();
            for &j in inds.iter() {
                let exact = self.vectorsum.values[j as usize];
                let val = exact.to_f64();
                tmp_rhs += self.left_out_of_sum(exact - val, j as usize);
                vals.push(val);
            }
            self.vectorsum.clear();
        } else {
            vals.truncate(num_nz);
            inds.truncate(num_nz);
        }

        for j in 0..num_nz {
            let col = inds[j] as usize;
            let d = &self.cols[col];
            if same_bounds && d.bound_type != K_UNUSED {
                continue;
            }
            if !d.integral && d.bound_type != K_UNUSED {
                continue;
            }
            if d.bound_type == K_VARIABLE_LB || d.bound_type == K_VARIABLE_UB {
                continue;
            }
            let (lb, ub) = self.bounds(col);
            let d = &mut self.cols[col];
            d.bound_type = if *integers_positive {
                if (lb != -K_HIGHS_INF && vals[j] > 0.0) || ub == K_HIGHS_INF {
                    K_SIMPLE_LB
                } else {
                    K_SIMPLE_UB
                }
            } else if d.lb_dist < d.ub_dist {
                K_SIMPLE_LB
            } else {
                K_SIMPLE_UB
            };
        }

        upper.clear();
        upper.resize(num_nz, 0.0);
        solval.clear();
        solval.resize(num_nz, 0.0);

        for j in 0..num_nz {
            let col = inds[j] as usize;
            let (lb, ub) = self.bounds(col);
            upper[j] = range(lb, ub);
            let d = &self.cols[col];
            match d.bound_type {
                K_SIMPLE_LB => {
                    tmp_rhs -= product(lb, vals[j]);
                    solval[j] = d.lb_dist;
                }
                K_SIMPLE_UB => {
                    tmp_rhs -= product(ub, vals[j]);
                    vals[j] = -vals[j];
                    solval[j] = d.ub_dist;
                }
                K_VARIABLE_LB => solval[j] = d.lb_dist,
                _ => solval[j] = d.ub_dist,
            }
            if d.integral {
                *integers_positive = *integers_positive && vals[j] > 0.0;
            }
        }

        *rhs = side(tmp_rhs);
        !(num_nz == 0 && *rhs >= -feastol)
    }

    /// HighsTransformedLp::untransform
    pub fn untransform(&mut self, vals: &mut Vec<f64>, inds: &mut Vec<i32>, rhs: &mut f64, integral: bool) -> bool {
        let mut tmp_rhs = CDouble::from(*rhs);
        let num_col = self.num_col;
        for i in 0..inds.len() {
            if vals[i] == 0.0 {
                continue;
            }
            let col = inds[i] as usize;
            let d = self.cols[col];
            match d.bound_type {
                K_VARIABLE_LB => {
                    let vb = self.vlb[col];
                    tmp_rhs += product(vb.constant, vals[i]);
                    self.vectorsum.add(d.vlb_col, product(-vals[i], vb.coef));
                    self.vectorsum.add(col as i32, vals[i]);
                }
                K_VARIABLE_UB => {
                    let vb = self.vub[col];
                    tmp_rhs -= product(vb.constant, vals[i]);
                    self.vectorsum.add(d.vub_col, product(vals[i], vb.coef));
                    self.vectorsum.add(col as i32, -vals[i]);
                }
                K_SIMPLE_LB => {
                    if col < num_col {
                        tmp_rhs += product(vals[i], self.col_lower.at(col));
                        self.vectorsum.add(col as i32, vals[i]);
                    } else {
                        let row = col - num_col;
                        tmp_rhs += product(vals[i], self.slack_bounds(row).0);
                        let v = vals[i];
                        let (s, e) = (self.ar_start[row], self.ar_start[row + 1]);
                        for k in s..e {
                            self.vectorsum.add(self.ar_index[k], product(v, self.ar_value[k]));
                        }
                    }
                }
                _ => {
                    if col < num_col {
                        tmp_rhs -= product(vals[i], self.col_upper.at(col));
                        self.vectorsum.add(col as i32, -vals[i]);
                    } else {
                        let row = col - num_col;
                        tmp_rhs -= product(vals[i], self.slack_bounds(row).1);
                        vals[i] = -vals[i];
                        let v = vals[i];
                        let (s, e) = (self.ar_start[row], self.ar_start[row + 1]);
                        for k in s..e {
                            self.vectorsum.add(self.ar_index[k], product(v, self.ar_value[k]));
                        }
                    }
                }
            }
        }

        if integral {
            self.vectorsum.cleanup(|_, val| val.abs() < 0.5);
            *rhs = tmp_rhs.to_f64().round();
        } else {
            let mut abort = false;
            let (small, feastol) = (self.small_matrix_value, self.feastol);
            let (lower, upper) = (self.col_lower, self.col_upper);
            self.vectorsum.cleanup(|col, val| {
                let absval = val.abs();
                if HIGHS_1_15 {
                    if absval <= small {
                        return true;
                    }
                } else if term_is_zero(val, lower.at(col as usize), upper.at(col as usize), small) {
                    tmp_rhs += left_out(val.into(), lower.at(col as usize), upper.at(col as usize));
                    return true;
                }
                if absval <= feastol {
                    if val > 0.0 {
                        let lb = lower.at(col as usize);
                        if lb == -K_HIGHS_INF {
                            abort = true;
                        } else {
                            tmp_rhs -= product(val, lb);
                        }
                    } else {
                        let ub = upper.at(col as usize);
                        if ub == K_HIGHS_INF {
                            abort = true;
                        } else {
                            tmp_rhs -= product(val, ub);
                        }
                    }
                    return true;
                }
                false
            });
            if abort {
                self.vectorsum.clear();
                return false;
            }
        }

        inds.clear();
        inds.extend_from_slice(&self.vectorsum.nonzeroinds);
        vals.clear();
        if integral {
            vals.extend(inds.iter().map(|&j| self.vectorsum.get_value(j).round()));
        } else {
            for &j in inds.iter() {
                let (exact, col) = (self.vectorsum.values[j as usize], j as usize);
                let val = exact.to_f64();
                tmp_rhs += left_out(exact - val, self.col_lower.at(col), self.col_upper.at(col));
                vals.push(val);
            }
            *rhs = side(tmp_rhs);
        }
        self.vectorsum.clear();
        true
    }

    /// HighsLpAggregator::addRow
    pub fn aggr_add_row(&mut self, row: usize, weight: f64) {
        let (s, e) = (self.ar_start[row], self.ar_start[row + 1]);
        for (&j, &v) in self.ar_index[s..e].iter().zip(&self.ar_value[s..e]) {
            self.aggr.add(j, product(weight, v));
        }
        self.aggr.add((self.num_col + row) as i32, -weight);
    }

    /// HighsLpAggregator::getCurrentAggregation; returns the row's side: 0
    /// and what the dropped terms and the rounding can add
    pub fn aggr_get(&mut self, inds: &mut Vec<i32>, vals: &mut Vec<f64>, negate: bool) -> f64 {
        let droptol = self.small_matrix_value;
        let num_col = self.num_col as i32;
        let sign = if negate { -1.0 } else { 1.0 };
        inds.clear();
        vals.clear();
        if HIGHS_1_15 {
            self.aggr.cleanup(|col, val| col < num_col && val.abs() <= droptol);
            inds.extend_from_slice(&self.aggr.nonzeroinds);
            vals.extend(inds.iter().map(|&j| sign * self.aggr.get_value(j)));
            return 0.0;
        }
        let mut rhs = CDouble::default();
        // (the sum keeps the dropped terms: more rows may be added to it)
        inds.extend_from_slice(&self.aggr.nonzeroinds);
        let mut num_nz = inds.len();
        for i in (0..num_nz).rev() {
            let col = inds[i] as usize;
            let val = self.aggr.get_value(inds[i]);
            // a small value counts on a column with large bounds (HiGHS PR
            // #3507)
            if inds[i] < num_col && val.abs() <= droptol {
                let (lb, ub) = self.bounds(col);
                if term_is_zero(val, lb, ub, droptol) {
                    rhs += left_out((sign * val).into(), lb, ub);
                    num_nz -= 1;
                    inds.swap(num_nz, i);
                }
            }
        }
        inds.truncate(num_nz);
        for &j in inds.iter() {
            let exact = self.aggr.values[j as usize];
            let val = exact.to_f64();
            let error = exact - val;
            if error != 0.0 {
                let (lb, ub) = self.bounds(j as usize);
                rhs += left_out(sign * error, lb, ub);
            }
            vals.push(sign * val);
        }
        side(rhs)
    }

    pub fn aggr_clear(&mut self) {
        self.aggr.clear();
    }

    pub fn aggr_is_empty(&self) -> bool {
        self.aggr.nonzeroinds.is_empty()
    }
}

impl SepaRound {
    /// The known solution's value of a column or row slack, transformed or not
    pub fn dbg_value(&mut self, col: usize, transformed: bool) -> CDouble {
        let x = crate::mip::dbgsol::X.read().unwrap();
        let v = if col < self.num_col { CDouble::from(x[col]) } else {
            let row = col - self.num_col;
            let mut a = CDouble::default();
            for k in self.ar_start[row]..self.ar_start[row + 1] { a += CDouble::product(self.ar_value[k], x[self.ar_index[k] as usize]); }
            a
        };
        if !transformed { return v; }
        let (lb, ub) = self.bounds(col);
        let d = self.cols[col];
        match d.bound_type {
            K_SIMPLE_LB => v - lb,
            K_SIMPLE_UB => ub - v,
            K_VARIABLE_LB => { let b = self.vlb[col]; v - (CDouble::product(b.coef, x[d.vlb_col as usize]) + b.constant) }
            _ => { let b = self.vub[col]; CDouble::product(b.coef, x[d.vub_col as usize]) + b.constant - v }
        }
    }
    /// How much the row excludes the known solution, and its lowest value (value, column, bound type)
    pub fn dbg_row(&mut self, inds: &[i32], vals: &[f64], rhs: f64, transformed: bool) -> (f64, (f64, i32, String)) {
        let mut e = CDouble::from(-rhs);
        let mut low = (0.0, -1, String::new());
        for (&j, &v) in inds.iter().zip(vals) {
            if v == 0.0 { continue; }
            let x = self.dbg_value(j as usize, transformed);
            e += x * v;
            if transformed && x.to_f64() < low.0 { let d = self.cols[j as usize]; low = (x.to_f64(), j, format!("type {:?} coefficient {v:?} bounds {:?} variable bound {:?} column {} at x {:?}", d.bound_type, self.bounds(j as usize), if d.bound_type == K_VARIABLE_LB { (self.vlb[j as usize].coef, self.vlb[j as usize].constant, d.vlb_col) } else if d.bound_type == K_VARIABLE_UB { (self.vub[j as usize].coef, self.vub[j as usize].constant, d.vub_col) } else { (0.0, 0.0, -1) }, if d.integral { "integral" } else { "continuous" }, self.dbg_value(j as usize, false).to_f64())); }
        }
        (e.to_f64(), low)
    }
}
