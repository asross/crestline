//! HighsMachineSchedSeparator: cuts for jobs that share one machine.
//!
//! A job i after a job j starts `time` later at least: s_i >= s_j + time if
//! a binary column has a certain value, a row of the model. If a set of jobs
//! has such rows for both orders of each pair, by the two values of one
//! column, no two of them run together. With p_j the smallest time after j,
//! each of them starts no earlier than the first release date and the
//! times of the jobs before it: s_i >= min r + sum p_j (j before i).
//! (Nemhauser and Savelsbergh 1992; Wijfjes 2022, section 4.1)

use super::round::{MinCpp, SepaRound, K_HIGHS_INF};
use super::sort::pdqsort;
use crate::util::hash_table::HighsHashTable;
use std::collections::HashMap;

/// That a job is before another if `bin` is `when`, and the time between
/// their starts then
#[derive(Clone, Copy, Default)]
struct Arc {
    time: f64,
    bin: i32,
    when: bool,
}

#[derive(Default)]
struct Arcs {
    /// by (job before, job after): the arc with the largest time
    arcs: HighsHashTable<(i32, i32), Arc>,
    /// the number of jobs that can be before a job, and the job with the most
    degrees: Vec<i32>,
    first_job: i32,
    /// by pairs of jobs (i < j): the columns with an arc from i to j
    bins: HighsHashTable<(i32, i32), Vec<i32>>,
    /// by (i, j, bin): the arcs that the values 0 and 1 give, bits 1 and 2
    /// from i to j, bits 4 and 8 from j to i
    order: HashMap<(i32, i32, i32), u8>,
    num_rows: i32,
}

impl Arcs {
    /// tryAddArc and addEntry: `after` starts times[v] after `before` if the
    /// column is v; of the two, the larger time counts
    fn add(&mut self, before: i32, after: i32, bin: i32, times: [f64; 2]) {
        if !(times[0] > 0.0 || times[1] > 0.0) {
            return;
        }
        self.num_rows += 1;
        let when = !(times[0] > times[1]);
        let arc = Arc { time: times[when as usize], bin, when };
        match self.arcs.find_mut(&(before, after)) {
            Some(a) => {
                if a.time < arc.time {
                    *a = arc;
                }
            }
            None => {
                let degrees = &mut self.degrees;
                degrees[after as usize] += 1;
                let degree = degrees[after as usize];
                let largest = degrees.get(self.first_job as usize).copied().unwrap_or(0);
                if degree > largest || (degree == largest && after < self.first_job) {
                    self.first_job = after;
                }
                self.arcs.insert((before, after), arc);
            }
        }
        let forward = before < after;
        if forward {
            self.bins.get_or_insert_default((before, after)).push(bin);
        }
        let pair = (before.min(after), before.max(after), bin);
        *self.order.entry(pair).or_default() |= (1 << when as u8) << if forward { 0 } else { 2 };
    }

    /// The arcs from i to j and back, if one column decides the order
    fn both(&self, i: i32, j: i32) -> Option<(Arc, Arc)> {
        let (a, b) = (*self.arcs.find(&(i, j))?, *self.arcs.find(&(j, i))?);
        (a.bin == b.bin && a.when != b.when).then_some((a, b))
    }
}

/// The rows s_i - s_j + M * y >= or <= side among the model's
fn find_arcs(lp: &SepaRound, num_model_rows: usize) -> Arcs {
    let max_rows = 50000.min(2 * num_model_rows as i32);
    let mut arcs = Arcs {
        arcs: HighsHashTable::with_capacity(max_rows as usize + 2),
        degrees: vec![0; lp.num_col],
        first_job: -1,
        ..Default::default()
    };
    let (row_lower, row_upper) = (lp.row_lower, lp.row_upper);
    'rows: for row in 0..num_model_rows {
        let (lower, upper) = (row_lower.get()[row], row_upper.get()[row]);
        let (inds, vals) = lp.row(row);
        if lower == upper || inds.len() != 3 {
            continue;
        }
        let (mut pos, mut neg, mut bin, mut coef) = (-1, -1, -1, 0.0);
        for (&j, &v) in inds.iter().zip(vals) {
            let c = j as usize;
            let (lb, ub) = (lp.col_lower.at(c), lp.col_upper.at(c));
            let slot = if lb == -K_HIGHS_INF {
                continue 'rows;
            } else if lp.cols[c].integral && lb == 0.0 && ub == 1.0 {
                coef = v;
                &mut bin
            } else if v == -1.0 {
                &mut neg
            } else if v == 1.0 {
                &mut pos
            } else {
                continue 'rows;
            };
            if std::mem::replace(slot, j) != -1 {
                continue 'rows;
            }
        }
        // (three entries, and no slot is taken twice: all are taken)
        if upper != K_HIGHS_INF {
            arcs.add(pos, neg, bin, [-upper, -upper + coef]);
        }
        if lower != -K_HIGHS_INF {
            arcs.add(neg, pos, bin, [lower, lower - coef]);
        }
        if arcs.num_rows >= max_rows {
            break;
        }
    }
    arcs
}

/// Columns that decide the order of the same two jobs are equal, or
/// complements: two cliques each. False if that is infeasible
fn add_cliques(lp: &mut SepaRound, arcs: &Arcs) -> bool {
    for (&(i, j), bins) in arcs.bins.iter() {
        // (column, its value if i is before j)
        let mut base: Option<(i32, i32)> = None;
        for &bin in bins {
            let bits = arcs.order[&(i, j, bin)];
            let val = if bits & 9 == 9 {
                0
            } else if bits & 6 == 6 {
                1
            } else {
                continue;
            };
            match base {
                None => base = Some((bin, val)),
                Some((b, _)) if b == bin => (),
                Some((b, v)) => {
                    lp.add_clique2([b, v, bin, 1 - val]);
                    lp.add_clique2([b, 1 - v, bin, val]);
                    if lp.dom_infeasible() {
                        return false;
                    }
                }
            }
        }
    }
    true
}

/// findSingleMachineScheduleClique's search: jobs of one machine, from the
/// one with the most others before it, and for each the smallest time
/// after it
fn find_machine(arcs: &Arcs) -> Vec<(i32, f64)> {
    let mut others: Vec<i32> = arcs.arcs.iter().filter(|(k, _)| k.1 == arcs.first_job).map(|(k, _)| k.0).collect();
    pdqsort(&mut others, |&a, &b| arcs.degrees[a as usize] > arcs.degrees[b as usize]);
    let mut jobs = vec![(arcs.first_job, K_HIGHS_INF)];
    for &job in &others {
        if jobs.iter().any(|&(j, _)| arcs.both(job, j).is_none()) {
            continue;
        }
        let mut time = K_HIGHS_INF;
        for (j, t) in &mut jobs {
            let (to, from) = arcs.both(job, *j).unwrap();
            time = time.min_cpp(to.time);
            *t = t.min_cpp(from.time);
        }
        jobs.push((job, time));
    }
    jobs
}

/// separateLpSolution, tried once: the cuts do not depend on the LP
/// solution
pub fn separate(lp: &mut SepaRound, num_model_rows: usize) {
    let arcs = find_arcs(lp, num_model_rows);
    if !lp.parallel_lock_active && !add_cliques(lp, &arcs) {
        return;
    }
    // (three jobs at least: six arcs)
    if arcs.num_rows <= 5 {
        return;
    }
    let jobs = find_machine(&arcs);
    if jobs.len() < 3 {
        return;
    }
    let release = jobs.iter().map(|j| lp.col_lower.at(j.0 as usize)).reduce(|a, b| b.min_cpp(a)).unwrap();

    let mut pos_of_bin = vec![-1i32; lp.num_col];
    let mut cuts = Vec::with_capacity(jobs.len());
    for &(job, _) in &jobs {
        let (mut inds, mut vals, mut rhs) = (Vec::with_capacity(jobs.len()), Vec::with_capacity(jobs.len()), 0.0 - release);
        for &(other, time) in jobs.iter().filter(|j| j.0 != job) {
            let arc = arcs.arcs.find(&(other, job)).unwrap();
            let mut val = time;
            if !arc.when {
                rhs -= val;
                val = -val;
            }
            let pos = &mut pos_of_bin[arc.bin as usize];
            if *pos == -1 {
                *pos = inds.len() as i32;
                inds.push(arc.bin);
                vals.push(val);
            } else {
                vals[*pos as usize] += val;
            }
        }
        // (zero if one column decides the order of several jobs)
        let mut k = 0;
        while k < inds.len() {
            pos_of_bin[inds[k] as usize] = -1;
            if vals[k] == 0.0 {
                inds.swap_remove(k);
                vals.swap_remove(k);
            } else {
                k += 1;
            }
        }
        inds.push(job);
        vals.push(-1.0);
        cuts.push((inds, vals, rhs));
    }

    let col_value = lp.col_value;
    for (mut inds, mut vals, rhs) in cuts {
        let mut viol = -rhs;
        for (&j, &v) in inds.iter().zip(&vals) {
            viol += col_value.get()[j as usize] * v;
        }
        if viol >= 10.0 * lp.feastol {
            lp.add_cut(&mut inds, &mut vals, rhs, false, false);
        }
    }
}
