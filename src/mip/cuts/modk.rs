//! HighsModkSeparator::separateLpSolution: maximally violated mod-k cuts
//! from the congruence system of the tight integral rows.

use super::cut_generation::CutGeneration;
use super::gfk::{GfkSolve, SolutionEntry};
use super::integers::{integral_scale, nearest_integer};
use super::round::SepaRound;
use super::sort::pdqsort;
use super::transform::VarRow;
use std::collections::HashSet;

pub fn separate(lp: &mut SepaRound, cutgen: &mut CutGeneration) {
    let num_row = lp.num_row;
    let num_col = lp.num_col;
    let feastol = lp.feastol;
    let epsilon = lp.epsilon;
    let (a_start, a_index) = (lp.a_start, lp.a_index);
    let (a_start, a_index) = (a_start.get(), a_index.get());
    let (row_lower, row_upper, row_value) = (lp.row_lower, lp.row_upper, lp.row_value);
    let (row_lower, row_upper, row_value) = (row_lower.get(), row_upper.get(), row_value.get());

    let mut skip_row = vec![false; num_row];
    let continuous_cols = lp.continuous_cols;
    for &col in continuous_cols.get() {
        let c = col as usize;
        if lp.cols[c].bound_dist() == 0.0 {
            continue;
        }
        for &r in &a_index[a_start[c] as usize..a_start[c + 1] as usize] {
            skip_row[r as usize] = true;
        }
    }

    let mut integral_scales: Vec<(i32, f64)> = Vec::new();
    let mut int_system_value: Vec<i64> = Vec::with_capacity(a_index.len() + num_row);
    let mut int_system_index: Vec<i32> = Vec::with_capacity(a_index.len() + num_row);
    let mut int_system_start: Vec<i32> = Vec::with_capacity(num_row + 1);
    int_system_start.push(0);
    let mut inds: Vec<i32> = Vec::with_capacity(num_col);
    let mut vals: Vec<f64> = Vec::with_capacity(num_col);
    let mut scale_vals: Vec<f64> = Vec::with_capacity(num_col);
    let mut trow = VarRow::default();
    let mut num_nonzero_rhs = 0;
    let max_int_row_len = 1000 + num_col / 10;

    for row in 0..num_row {
        if skip_row[row] {
            continue;
        }
        let leq_row = if row_upper[row] - row_value[row] <= feastol {
            true
        } else if row_value[row] - row_lower[row] <= feastol {
            false
        } else {
            continue;
        };
        let (rinds, rvals) = lp.row(row);
        inds.clear();
        inds.extend_from_slice(rinds);
        vals.clear();
        vals.extend(rvals.iter().map(|&x| if leq_row { x } else { -x }));
        let row_rhs = if leq_row { row_upper[row] } else { -row_lower[row] };
        let mut integers_positive = false;
        if !lp.transform(&inds, &vals, row_rhs, &mut trow, &mut integers_positive, true, false) {
            continue;
        }
        let rhs = trow.rhs.to_f64();
        // the integral variables that the LP solution does not put at a bound
        let active = trow.vars.iter().filter(|v| v.integral && v.solval > feastol);
        if trow.vars.len() > max_int_row_len {
            let int_row_len = active.clone().count();
            if int_row_len > max_int_row_len || (int_row_len == 0 && rhs.abs() <= epsilon) {
                continue;
            }
        }
        let intscale;
        if !lp.cols[num_col + row].integral {
            scale_vals.clear();
            scale_vals.extend(active.clone().map(|v| v.val));
            if rhs.abs() > epsilon {
                scale_vals.push(-rhs);
            }
            if scale_vals.is_empty() {
                continue;
            }
            intscale = integral_scale(&scale_vals, feastol, epsilon);
            if intscale == 0.0 || intscale > 1e6 {
                continue;
            }
        } else {
            // (all columns of an integral row are integral)
            intscale = 1.0;
        }
        let intrhs = nearest_integer(intscale * rhs);
        for v in active {
            int_system_index.push(v.col);
            int_system_value.push(nearest_integer(intscale * v.val));
        }
        num_nonzero_rhs += (intrhs != 0) as i32;
        int_system_index.push(num_col as i32);
        int_system_value.push(intrhs);
        int_system_start.push(int_system_value.len() as i32);
        integral_scales.push((row as i32, intscale));
    }

    if integral_scales.is_empty() || num_nonzero_rhs == 0 {
        return;
    }

    let mut used_weights: HashSet<Vec<SolutionEntry>> = HashSet::new();
    let mut gfk = GfkSolve::default();
    for k in [2u32, 3, 5, 7] {
        used_weights.clear();
        let num_cuts = lp.num_cuts();
        gfk.from_csc(k, &int_system_value, &int_system_index, &int_system_start, num_col + 1);
        gfk.set_rhs(k, num_col, 1);
        gfk.solve(k, |weights| {
            if weights.is_empty() {
                return;
            }
            pdqsort(weights, |a, b| a.index < b.index);
            if !used_weights.insert(weights.clone()) {
                return;
            }
            for w in weights.iter() {
                let weight = integral_scales[w.index as usize].1
                    * ((w.weight.wrapping_mul(k - 1) % k) as f64 / k as f64);
                lp.aggr_add_row(integral_scales[w.index as usize].0 as usize, weight);
            }
            lp.aggr_get(&mut inds, &mut vals, false);
            cutgen.generate_cut(lp, &inds, &vals, true);
            if k != 2 {
                lp.aggr_clear();
                for w in weights.iter() {
                    let weight = integral_scales[w.index as usize].1 * (w.weight as f64 / k as f64);
                    lp.aggr_add_row(integral_scales[w.index as usize].0 as usize, weight);
                }
            }
            lp.aggr_get(&mut inds, &mut vals, true);
            cutgen.generate_cut(lp, &inds, &vals, true);
            lp.aggr_clear();
        });
        if lp.num_cuts() != num_cuts {
            return;
        }
    }
}
