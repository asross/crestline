//! Local-MIP: a local search on the rows, without LPs, for a first solution
//! and better ones. One column moves at a time: to the value that satisfies a
//! violated row ("tight move"), or, once a solution is known, to one that
//! makes the objective better than it ("breakthrough move"). A move is scored
//! by the weights of the rows that it satisfies or violates; the weights of
//! the rows still violated grow at local minima. At a feasible point the
//! objective columns move as far as the rows let them ("lift move").
//!
//! P. Lin, M. Zou, S. Cai, "An Efficient Local Search Solver for Mixed
//! Integer Programming" (CP 2024). Written after popso's implementation
//! (src/milp/heuristics/lmip.cpp of https://github.com/gozwei/popso,
//! Copyright 2026 Marcin Polkowski, Apache License 2.0): the sample sizes,
//! scores, tie breaks and restarts are popso's.

use super::concurrent::physical_cores;
use super::glue::{source, MipData};
use crate::parallel::num_threads;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering::Relaxed};
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;

const INF: f64 = f64::INFINITY;
/// A row is satisfied within this (the solver accepts a solution at 1e-6)
const TOL: f64 = 1e-7;
/// No column moves to a value beyond this
const HUGE: f64 = 1e12;
/// Per step: violated rows whose moves are collected, and of these the moves
/// scored; the same for satisfied rows; columns for a move to a bound; moves
/// of one violated row at a local minimum
const UNSAT_ROWS: usize = 10;
const UNSAT_MOVES: usize = 2250;
const SAT_MOVES: usize = 80;
const EASY_COLS: usize = 5;
const MINIMUM_MOVES: usize = 250;
/// Objective columns looked at for breakthrough moves
const BREAK_COLS: usize = 1000;
/// Steps for which a column may not move back: TABU + 0..TABU_VAR
const TABU: i64 = 4;
const TABU_VAR: usize = 7;
/// Steps without a better solution after which the search restarts from the
/// best one
const RESTART_STEPS: i64 = 1_000_000;
/// The effort between two solutions reported, and between two limit checks
const REPORT_EFFORT: i64 = 30_000_000;
const CHECK_EFFORT: i64 = 100_000;
/// The effort in a solve: per nonzero of the model, but within these (3e8
/// is about a second). On MIPLIB at 60 s a quarter of it, or 1e9 for every
/// model, did a little worse
const EFFORT_PER_NONZERO: f64 = 4096.0;
const MIN_EFFORT: f64 = 1e7;
const MAX_EFFORT: f64 = 1e9;
/// Times that for the searches beside the first LP and the root cuts
const LASTING: i64 = 40;

/// min c x, integer and continuous columns, rows by row
pub struct Model<'a> {
    pub col_lower: &'a [f64],
    pub col_upper: &'a [f64],
    pub col_cost: &'a [f64],
    pub col_integer: &'a [bool],
    pub row_lower: &'a [f64],
    pub row_upper: &'a [f64],
    pub ar_start: &'a [i32],
    pub ar_index: &'a [i32],
    pub ar_value: &'a [f64],
}

#[derive(Clone, Copy)]
pub struct Limits<'a> {
    pub seed: u64,
    /// Matrix entries touched
    pub effort: i64,
    /// Effort without progress (fewer rows violated than ever, or a better
    /// solution) after which the search stops or, while there is no solution,
    /// restarts from a random point
    pub stall_effort: i64,
    /// Where to start (else at 0, or the bound next to it)
    pub start: Option<&'a [f64]>,
    /// Only solutions better than this
    pub cutoff: f64,
}

#[derive(Default)]
pub struct Stats {
    pub effort: i64,
    pub steps: i64,
    pub solutions: i32,
    /// The effort at the first solution (-1: none)
    pub first_effort: i64,
    /// Without a solution: the fewest violated rows met
    pub min_violated: usize,
}

/// What a search does next (see run)
pub enum Check {
    GoOn,
    Stop,
    /// It goes on from this better solution and objective
    From(Vec<f64>, f64),
}

struct Rng(u64);

impl Rng {
    fn below(&mut self, n: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (((self.0 >> 32) * n as u64) >> 32) as usize
    }
}

#[derive(Clone, Copy)]
struct Entry {
    i: u32,
    a: f64,
}

/// A row a x <= b (an equation or a range is two)
#[derive(Clone, Copy)]
struct Row {
    /// a x - b
    gap: f64,
    weight: i64,
}

/// A list of rows with each row's place in it
#[derive(Default)]
struct RowSet {
    rows: Vec<u32>,
    /// u32::MAX: not in the list
    pos: Vec<u32>,
}

impl RowSet {
    fn add(&mut self, i: usize) {
        self.pos[i] = self.rows.len() as u32;
        self.rows.push(i as u32);
    }
    fn remove(&mut self, i: usize) {
        let p = self.pos[i] as usize;
        self.rows.swap_remove(p);
        if let Some(&moved) = self.rows.get(p) {
            self.pos[moved as usize] = p as u32;
        }
        self.pos[i] = u32::MAX;
    }
}

#[derive(Clone, Copy)]
struct Best {
    score: i64,
    bonus: i64,
    age: i64,
    col: usize,
    step: f64,
}

struct Search<'a> {
    p: &'a Model<'a>,
    rng: Rng,
    rhs: Vec<f64>,
    /// the row is one half of an equation
    equation: Vec<bool>,
    col_start: Vec<usize>,
    col_entries: Vec<Entry>,
    row_start: Vec<usize>,
    row_entries: Vec<Entry>,
    /// the columns with a cost that can move, and each column's place there
    obj_cols: Vec<u32>,
    obj_pos: Vec<u32>,
    free_cols: Vec<u32>,
    obj_integral: bool,

    x: Vec<f64>,
    rows: Vec<Row>,
    obj: f64,
    unsat: RowSet,
    sat: RowSet,
    obj_weight: i64,
    /// the first step at which the column may go up, down again
    may_up: Vec<i64>,
    may_down: Vec<i64>,
    last_move: Vec<i64>,
    last: (usize, f64),
    found: bool,
    best_obj: f64,
    /// what a better solution must reach
    target: f64,
    best_x: Vec<f64>,
    /// per objective column: how far it can improve with all rows satisfied
    lift: Vec<f64>,
    lift_valid: bool,

    moves: Vec<(u32, f64)>,
    stamp: Vec<u32>,
    token: u32,
    best: Best,

    effort: i64,
    step: i64,
    last_improvement: i64,
    since_refresh: i64,
}

impl<'a> Search<'a> {
    fn new(p: &'a Model<'a>, seed: u64) -> Self {
        let n = p.col_cost.len();
        let num_row = p.row_lower.len();
        // each side of a row, and per column the entries in them
        let mut sides: Vec<(usize, f64)> = Vec::new(); // (row, sign)
        let (mut rhs, mut equation) = (Vec::new(), Vec::new());
        for r in 0..num_row {
            for (side, sign) in [(p.row_upper[r], 1.0), (p.row_lower[r], -1.0)] {
                if side.is_finite() {
                    sides.push((r, sign));
                    rhs.push(sign * side);
                    equation.push(p.row_lower[r] == p.row_upper[r]);
                }
            }
        }
        let mut row_start = vec![0];
        let mut row_entries = Vec::new();
        let mut col_start = vec![0usize; n + 1];
        for &(r, sign) in &sides {
            for k in p.ar_start[r] as usize..p.ar_start[r + 1] as usize {
                if p.ar_value[k] != 0.0 {
                    row_entries.push(Entry { i: p.ar_index[k] as u32, a: sign * p.ar_value[k] });
                    col_start[p.ar_index[k] as usize + 1] += 1;
                }
            }
            row_start.push(row_entries.len());
        }
        for j in 0..n {
            col_start[j + 1] += col_start[j];
        }
        let mut next = col_start.clone();
        let mut col_entries = vec![Entry { i: 0, a: 0.0 }; row_entries.len()];
        for i in 0..rhs.len() {
            for e in &row_entries[row_start[i]..row_start[i + 1]] {
                col_entries[next[e.i as usize]] = Entry { i: i as u32, a: e.a };
                next[e.i as usize] += 1;
            }
        }
        let free_cols: Vec<u32> = (0..n as u32).filter(|&j| p.col_lower[j as usize] < p.col_upper[j as usize]).collect();
        let obj_cols: Vec<u32> = free_cols.iter().copied().filter(|&j| p.col_cost[j as usize] != 0.0).collect();
        let mut obj_pos = vec![u32::MAX; n];
        for (t, &j) in obj_cols.iter().enumerate() {
            obj_pos[j as usize] = t as u32;
        }
        let obj_integral =
            (0..n).all(|j| p.col_cost[j] == 0.0 || (p.col_integer[j] && p.col_cost[j] == p.col_cost[j].round()));
        let m = rhs.len();
        Search {
            p,
            rng: Rng(seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ 0x2545_f491_4f6c_dd1d),
            rhs,
            equation,
            col_start,
            col_entries,
            row_start,
            row_entries,
            lift: vec![0.0; obj_cols.len()],
            obj_cols,
            obj_pos,
            free_cols,
            obj_integral,
            x: vec![0.0; n],
            rows: vec![Row { gap: 0.0, weight: 1 }; m],
            obj: 0.0,
            unsat: RowSet::default(),
            sat: RowSet::default(),
            obj_weight: 1,
            may_up: vec![0; n],
            may_down: vec![0; n],
            last_move: vec![0; n],
            last: (usize::MAX, 0.0),
            found: false,
            best_obj: INF,
            target: INF,
            best_x: Vec::new(),
            lift_valid: false,
            moves: Vec::new(),
            stamp: vec![0; n],
            token: 0,
            best: Best { score: 0, bonus: 0, age: 0, col: usize::MAX, step: 0.0 },
            effort: 0,
            step: 0,
            last_improvement: 0,
            since_refresh: 0,
        }
    }

    fn is_int(&self, j: usize) -> bool {
        self.p.col_integer[j]
    }

    fn clamped(&self, j: usize, v: f64) -> f64 {
        let v = v.max(self.p.col_lower[j]).min(self.p.col_upper[j]);
        if !v.is_finite() {
            0.0
        } else if self.is_int(j) {
            v.round()
        } else {
            v
        }
    }

    /// The least improvement asked of a solution
    fn target_below(&self, obj: f64) -> f64 {
        obj - if self.obj_integral { 1.0 - 1e-6 } else { (1e-5 * obj.abs()).max(1e-6) }
    }

    /// The rows' gaps and the objective from scratch
    fn recompute(&mut self) {
        for (row, &b) in self.rows.iter_mut().zip(&self.rhs) {
            row.gap = -b;
        }
        self.obj = 0.0;
        for j in 0..self.x.len() {
            let xj = self.x[j];
            if xj != 0.0 {
                for e in &self.col_entries[self.col_start[j]..self.col_start[j + 1]] {
                    self.rows[e.i as usize].gap += e.a * xj;
                }
                self.obj += self.p.col_cost[j] * xj;
            }
        }
        self.effort += (self.col_entries.len() + self.x.len()) as i64;
        let m = self.rows.len();
        for set in [&mut self.unsat, &mut self.sat] {
            set.rows.clear();
            set.pos.clear();
            set.pos.resize(m, u32::MAX);
        }
        for i in 0..m {
            if self.rows[i].gap > TOL {
                self.unsat.add(i);
            } else {
                self.sat.add(i);
            }
        }
        self.lift_valid = false;
        self.since_refresh = 0;
    }

    fn apply(&mut self, j: usize, d: f64) {
        self.x[j] += d;
        for e in &self.col_entries[self.col_start[j]..self.col_start[j + 1]] {
            let i = e.i as usize;
            let row = &mut self.rows[i];
            let before = row.gap <= TOL;
            row.gap += e.a * d;
            let now = row.gap <= TOL;
            if before != now {
                let (from, to) = if now { (&mut self.unsat, &mut self.sat) } else { (&mut self.sat, &mut self.unsat) };
                from.remove(i);
                to.add(i);
            }
        }
        self.obj += self.p.col_cost[j] * d;
        self.effort += 1 + (self.col_start[j + 1] - self.col_start[j]) as i64;
        let until = self.step + TABU + self.rng.below(TABU_VAR) as i64;
        if d > 0.0 {
            self.may_down[j] = until;
        } else {
            self.may_up[j] = until;
        }
        self.last_move[j] = self.step;
        self.last = (j, d);
        self.since_refresh += 1;
    }

    /// May the column not move that way: tabu, or (at a local minimum) only
    /// the reverse of the last step
    fn tabu(&self, j: usize, d: f64, only_last: bool) -> bool {
        if only_last {
            j == self.last.0 && self.step > 0 && self.last_move[j] == self.step - 1 && (d > 0.0) != (self.last.1 > 0.0)
        } else {
            self.step < if d < 0.0 { self.may_down[j] } else { self.may_up[j] }
        }
    }

    /// The step of column j, with coefficient a in a row with this gap, that
    /// makes the row tight (or just satisfied, for an integer column), within
    /// the column's bounds; 0 if there is none
    fn tight(&self, j: usize, a: f64, gap: f64, violated: bool) -> f64 {
        let mut d = -gap / a;
        if self.is_int(j) {
            let t = (TOL - gap) / a;
            d = if a > 0.0 { (t + 1e-9).floor() } else { (t - 1e-9).ceil() };
        }
        let (lo, up) = (self.p.col_lower[j], self.p.col_upper[j]);
        let v = self.x[j] + d;
        if !(v >= lo && v <= up) {
            d = if violated == (a > 0.0) { lo } else { up } - self.x[j];
        }
        if d.is_finite() && (self.x[j] + d).abs() <= HUGE { d } else { 0.0 }
    }

    fn add_move(&mut self, j: usize, d: f64, only_last: bool) {
        if d.abs() >= 1e-9 && !self.tabu(j, d, only_last) {
            self.moves.push((j as u32, d));
        }
    }

    fn add_row_moves(&mut self, i: usize, only_last: bool) {
        let gap = self.rows[i].gap;
        for k in self.row_start[i]..self.row_start[i + 1] {
            let e = self.row_entries[k];
            let d = self.tight(e.i as usize, e.a, gap, gap > TOL);
            self.add_move(e.i as usize, d, only_last);
        }
        self.effort += (self.row_start[i + 1] - self.row_start[i]) as i64;
    }

    /// Moves that bring the objective to the target
    fn add_breakthrough_moves(&mut self, only_last: bool) {
        if !self.found || self.obj <= self.target || self.obj_cols.is_empty() {
            return;
        }
        let n = self.obj_cols.len();
        let count = n.min(BREAK_COLS);
        let from = if n > count { self.rng.below(n) } else { 0 };
        for t in 0..count {
            let j = self.obj_cols[(from + t) % n] as usize;
            let d = self.tight(j, self.p.col_cost[j], self.obj - self.target, true);
            self.add_move(j, d, only_last);
        }
        self.effort += count as i64;
    }

    /// Scores at most `max` of the collected moves, drawn at random
    fn score_moves(&mut self, max: usize) {
        let n = self.moves.len();
        if n > max {
            for t in 0..max {
                let r = t + self.rng.below(n - t);
                self.moves.swap(t, r);
            }
            self.moves.truncate(max);
            self.effort += max as i64;
        }
        for t in 0..self.moves.len() {
            let (j, d) = self.moves[t];
            self.score(j as usize, d);
        }
        self.moves.clear();
    }

    fn score(&mut self, j: usize, d: f64) {
        // a binary has one move only
        if self.is_int(j) && self.p.col_lower[j] == 0.0 && self.p.col_upper[j] == 1.0 {
            if self.stamp[j] == self.token {
                return;
            }
            self.stamp[j] = self.token;
        }
        let (mut score, mut bonus) = (0i64, 0i64);
        for e in &self.col_entries[self.col_start[j]..self.col_start[j + 1]] {
            let row = &self.rows[e.i as usize];
            let gap = row.gap + e.a * d;
            score += row.weight
                * match (row.gap <= TOL, gap <= TOL) {
                    (true, true) => 0,
                    (true, false) => -2,
                    (false, true) => 2,
                    (false, false) => 1 - 2 * (gap >= row.gap) as i64,
                };
        }
        self.effort += 1 + (self.col_start[j + 1] - self.col_start[j]) as i64;
        let c = self.p.col_cost[j];
        if self.found && c != 0.0 {
            score += if c * d < 0.0 { 2 * self.obj_weight } else { -2 * self.obj_weight };
            if self.obj + c * d < self.best_obj {
                bonus = self.obj_weight;
            }
        }
        let age = self.last_move[j];
        let b = &self.best;
        if (score, bonus, -age) > (b.score, b.bonus, -b.age) {
            self.best = Best { score, bonus, age, col: j, step: d };
        }
    }

    /// A new choice of a move, of a positive score only or of any
    fn reset_best(&mut self, positive: bool) {
        self.new_token();
        let score = if positive { 0 } else { i64::MIN };
        self.best = Best { score, bonus: i64::MAX, age: 0, col: usize::MAX, step: 0.0 };
    }

    fn new_token(&mut self) {
        self.token = self.token.wrapping_add(1);
        if self.token == 0 {
            self.stamp.fill(0);
            self.token = 1;
        }
    }

    fn take_best(&mut self) -> bool {
        if self.best.col == usize::MAX {
            return false;
        }
        let Best { col, step, .. } = self.best;
        self.apply(col, step);
        self.lift_valid = false;
        true
    }

    /// One step with some row violated, or at a feasible point that no lift
    /// move improves
    fn explore(&mut self) {
        self.reset_best(true);
        // violated rows, and the objective
        let n = self.unsat.rows.len();
        if n <= UNSAT_ROWS {
            for t in 0..n {
                self.add_row_moves(self.unsat.rows[t] as usize, false);
            }
        } else {
            let mut drawn = [u32::MAX; UNSAT_ROWS];
            for t in 0..UNSAT_ROWS {
                let i = loop {
                    let i = self.unsat.rows[self.rng.below(n)];
                    if !drawn[..t].contains(&i) {
                        break i;
                    }
                };
                drawn[t] = i;
                self.add_row_moves(i as usize, false);
            }
        }
        self.add_breakthrough_moves(false);
        self.score_moves(UNSAT_MOVES);
        if self.take_best() {
            return;
        }
        // the slack of a satisfied row
        if self.found && !self.sat.rows.is_empty() {
            let i = self.sat.rows[self.rng.below(self.sat.rows.len())] as usize;
            if !self.equation[i] {
                self.add_row_moves(i, false);
                self.score_moves(SAT_MOVES);
                if self.take_best() {
                    return;
                }
            }
        }
        // a few columns to 0, a bound or the middle of their range
        if !self.free_cols.is_empty() {
            for _ in 0..EASY_COLS {
                let j = self.free_cols[self.rng.below(self.free_cols.len())] as usize;
                let (lo, up, xj) = (self.p.col_lower[j], self.p.col_upper[j], self.x[j]);
                let to = |s: &mut Self, v: f64| {
                    if v.abs() <= HUGE {
                        s.add_move(j, v - xj, false);
                    }
                };
                to(self, if lo > 0.0 { lo } else { up.min(0.0) });
                if !self.is_int(j) && lo.is_finite() && up.is_finite() {
                    to(self, 0.5 * (lo + up));
                }
                if lo < 0.0 {
                    to(self, lo);
                }
                if up > 0.0 {
                    to(self, up);
                }
            }
            self.effort += EASY_COLS as i64;
            self.score_moves(usize::MAX);
            if self.take_best() {
                return;
            }
        }
        // a local minimum
        for &i in &self.unsat.rows {
            self.rows[i as usize].weight += 1;
        }
        self.effort += self.unsat.rows.len() as i64;
        self.obj_weight += (self.found && self.unsat.rows.is_empty()) as i64;
        self.reset_best(false);
        if !self.unsat.rows.is_empty() {
            let i = self.unsat.rows[self.rng.below(self.unsat.rows.len())];
            self.add_row_moves(i as usize, true);
        }
        self.add_breakthrough_moves(true);
        self.score_moves(MINIMUM_MOVES);
        self.take_best();
    }

    /// How far objective column j can improve with all rows satisfied
    fn lift_step(&mut self, j: usize) -> f64 {
        let (mut lo, mut up) = (self.p.col_lower[j] - self.x[j], self.p.col_upper[j] - self.x[j]);
        let int = self.is_int(j);
        for e in &self.col_entries[self.col_start[j]..self.col_start[j + 1]] {
            let gap = self.rows[e.i as usize].gap;
            if e.a > 0.0 {
                let d = if gap >= 0.0 { 0.0 } else { -gap / e.a };
                up = up.min(if int { (d + 1e-9).floor() } else { d });
            } else {
                let d = if gap >= 0.0 { 0.0 } else { -gap / e.a };
                lo = lo.max(if int { (d - 1e-9).ceil() } else { d });
            }
            if lo >= up {
                break;
            }
        }
        self.effort += 1 + (self.col_start[j + 1] - self.col_start[j]) as i64;
        let d = if self.p.col_cost[j] > 0.0 { lo } else { up };
        if d.is_finite() && (self.x[j] + d).abs() <= HUGE { d } else { 0.0 }
    }

    /// The best lift move, if one improves the objective
    fn lift_move(&mut self) -> bool {
        if !self.lift_valid {
            for t in 0..self.obj_cols.len() {
                self.lift[t] = self.lift_step(self.obj_cols[t] as usize);
            }
        }
        let mut gain = 1e-9 * self.obj.abs().max(1.0);
        let (mut col, mut age) = (usize::MAX, i64::MAX);
        for t in 0..self.obj_cols.len() {
            let j = self.obj_cols[t] as usize;
            let g = -self.p.col_cost[j] * self.lift[t];
            if g > gain + 1e-12 || (col != usize::MAX && g >= gain && self.last_move[j] < age) {
                (col, gain, age) = (j, g, self.last_move[j]);
            }
        }
        self.effort += self.obj_cols.len() as i64;
        if col == usize::MAX {
            self.lift_valid = false;
            return false;
        }
        self.apply(col, self.lift[self.obj_pos[col] as usize]);
        // again for the columns that share a row with it
        self.new_token();
        self.stamp[col] = self.token;
        self.lift[self.obj_pos[col] as usize] = self.lift_step(col);
        for k in self.col_start[col]..self.col_start[col + 1] {
            let i = self.col_entries[k].i as usize;
            for q in self.row_start[i]..self.row_start[i + 1] {
                let j = self.row_entries[q].i as usize;
                if self.stamp[j] != self.token {
                    self.stamp[j] = self.token;
                    if self.obj_pos[j] != u32::MAX {
                        self.lift[self.obj_pos[j] as usize] = self.lift_step(j);
                    }
                }
            }
            self.effort += (self.row_start[i + 1] - self.row_start[i]) as i64;
        }
        self.lift_valid = self.unsat.rows.is_empty();
        true
    }

    /// At a feasible point better than the target: keeps it, unless the gaps
    /// had drifted
    fn new_solution(&mut self) -> bool {
        self.recompute();
        if !self.unsat.rows.is_empty() || (self.found && self.obj > self.target) {
            return false;
        }
        self.found = true;
        self.best_obj = self.obj;
        self.best_x.clone_from(&self.x);
        self.target = self.target_below(self.obj);
        self.last_improvement = self.step;
        true
    }

    /// From the best solution or, without one, from a random point
    fn restart(&mut self) {
        if !self.best_x.is_empty() {
            self.x.clone_from(&self.best_x);
        } else {
            for j in 0..self.x.len() {
                let (lo, up) = (self.p.col_lower[j], self.p.col_upper[j]);
                if self.is_int(j) && up - lo <= 1e9 {
                    self.x[j] = lo + self.rng.below((up - lo) as usize + 1) as f64;
                }
            }
        }
        for row in &mut self.rows {
            row.weight = 1;
        }
        self.obj_weight = 1;
        self.may_up.fill(0);
        self.may_down.fill(0);
        self.last_improvement = self.step;
        self.recompute();
    }

    fn run(&mut self, lim: &Limits, check: &mut dyn FnMut(f64) -> Check, report: &mut dyn FnMut(&[f64], f64)) -> Stats {
        let mut stats = Stats { first_effort: -1, ..Default::default() };
        for j in 0..self.x.len() {
            self.x[j] = self.clamped(j, lim.start.map_or(0.0, |x| x[j]));
        }
        if lim.cutoff < INF {
            self.found = true;
            self.best_obj = lim.cutoff;
            self.target = self.target_below(lim.cutoff);
        }
        self.recompute();
        stats.min_violated = usize::MAX;
        let (mut progress, mut next_check, mut last_report) = (0, 0, 0);
        let mut pending = false;
        while self.effort < lim.effort {
            // no solution is better than another
            if self.found && self.obj_cols.is_empty() {
                break;
            }
            // (a step without moves to try must count too: the limits are
            // only checked as the effort grows)
            self.effort += 1;
            if self.effort >= next_check {
                next_check = self.effort + CHECK_EFFORT;
                if pending && self.effort - last_report >= REPORT_EFFORT {
                    report(&self.best_x, self.best_obj);
                    (pending, last_report) = (false, self.effort);
                }
                match check(if self.found { self.best_obj } else { INF }) {
                    Check::GoOn => {}
                    Check::Stop => break,
                    Check::From(x, obj) => {
                        (self.found, self.best_obj, self.best_x) = (true, obj, x);
                        self.target = self.target_below(obj);
                        pending = false;
                        self.restart();
                        progress = self.effort;
                    }
                }
            }
            if self.effort - progress > lim.stall_effort {
                if self.found {
                    break;
                }
                self.restart();
                progress = self.effort;
            }
            if self.step > self.last_improvement + RESTART_STEPS {
                self.restart();
            }
            if self.since_refresh >= 100_000 {
                self.recompute();
            }
            let violated = self.unsat.rows.len();
            if violated == 0 {
                // the first solution at once, better ones after the lift moves
                let first = !self.found;
                self.step += 1;
                if !first && self.lift_move() {
                    continue;
                }
                if first || self.obj <= self.target {
                    if !self.new_solution() {
                        continue;
                    }
                    progress = self.effort;
                    stats.solutions += 1;
                    pending = true;
                    if stats.solutions == 1 {
                        stats.first_effort = self.effort;
                        report(&self.best_x, self.best_obj);
                        (pending, last_report) = (false, self.effort);
                    }
                    if self.obj_cols.is_empty() {
                        break;
                    }
                    continue;
                }
            } else if violated < stats.min_violated {
                stats.min_violated = violated;
                if !self.found {
                    progress = self.effort;
                }
            }
            self.explore();
            self.step += 1;
        }
        // in the middle of lift moves
        if self.found && self.unsat.rows.is_empty() && self.obj <= self.target && self.new_solution() {
            stats.solutions += 1;
            pending = true;
        }
        if pending {
            report(&self.best_x, self.best_obj);
        }
        stats.effort = self.effort;
        stats.steps = self.step;
        stats
    }
}

/// Searches; `check` is asked now and then, with the best objective so far,
/// `report` gets the first solution and better ones as they come (not every
/// one), with their objectives
pub fn solve(
    p: &Model,
    lim: &Limits,
    check: &mut dyn FnMut(f64) -> Check,
    report: &mut dyn FnMut(&[f64], f64),
) -> Stats {
    Search::new(p, lim.seed).run(lim, check, report)
}

/// The arrays of a Model
struct OwnedModel {
    col: [Vec<f64>; 3],
    col_integer: Vec<bool>,
    row: [Vec<f64>; 2],
    ar_start: Vec<i32>,
    ar_index: Vec<i32>,
    ar_value: Vec<f64>,
}

impl OwnedModel {
    fn new(p: &Model) -> Self {
        OwnedModel {
            col: [p.col_lower.to_vec(), p.col_upper.to_vec(), p.col_cost.to_vec()],
            col_integer: p.col_integer.to_vec(),
            row: [p.row_lower.to_vec(), p.row_upper.to_vec()],
            ar_start: p.ar_start.to_vec(),
            ar_index: p.ar_index.to_vec(),
            ar_value: p.ar_value.to_vec(),
        }
    }
    fn view(&self) -> Model<'_> {
        Model {
            col_lower: &self.col[0],
            col_upper: &self.col[1],
            col_cost: &self.col[2],
            col_integer: &self.col_integer,
            row_lower: &self.row[0],
            row_upper: &self.row[1],
            ar_start: &self.ar_start,
            ar_index: &self.ar_index,
            ar_value: &self.ar_value,
        }
    }
}

struct Shared {
    model: OwnedModel,
    stop: AtomicBool,
    /// the best solution and its objective, the searches' or the solver's
    best: Mutex<(Vec<f64>, f64)>,
    /// the objective's bits, for a look without the lock
    best_obj: AtomicU64,
}

impl Shared {
    fn best_obj(&self) -> f64 {
        f64::from_bits(self.best_obj.load(Relaxed))
    }
    fn offer(&self, x: &[f64], obj: f64) {
        let mut best = self.best.lock().unwrap();
        if obj < best.1 {
            *best = (x.to_vec(), obj);
            self.best_obj.store(obj.to_bits(), Relaxed);
        }
    }
}

/// Searches on threads of their own that go on beside the first LP and the
/// root cuts (from three threads on). On large models these take minutes,
/// and there the searches go on finding better solutions. They share the
/// best one with each other and the solver.
pub struct Beside {
    shared: Arc<Shared>,
    threads: Vec<JoinHandle<()>>,
}

impl Beside {
    /// `others` searches from other seeds, of which `lasting` go on for
    /// longer than the limits
    fn start(p: &Model, lim: &Limits, others: usize, lasting: usize) -> Self {
        let shared = Arc::new(Shared {
            model: OwnedModel::new(p),
            stop: AtomicBool::new(false),
            best: Mutex::new((lim.start.map_or(Vec::new(), |x| x.to_vec()), lim.cutoff)),
            best_obj: AtomicU64::new(lim.cutoff.to_bits()),
        });
        let (seed, effort, stall_effort, cutoff) = (lim.seed, lim.effort, lim.stall_effort, lim.cutoff);
        let threads = (1..=others as u64)
            .map(|k| {
                let sh = Arc::clone(&shared);
                let longer = if k <= lasting as u64 { LASTING } else { 1 };
                std::thread::spawn(move || {
                    let p = sh.model.view();
                    let start = sh.best.lock().unwrap().0.clone();
                    let lim = Limits {
                        seed: seed + (k << 32),
                        effort: effort * longer,
                        stall_effort: stall_effort * longer,
                        start: (!start.is_empty()).then_some(&start),
                        cutoff,
                    };
                    let mut check = |obj| {
                        if sh.stop.load(Relaxed) {
                            Check::Stop
                        } else if sh.best_obj() < obj {
                            let best = sh.best.lock().unwrap();
                            Check::From(best.0.clone(), best.1)
                        } else {
                            Check::GoOn
                        }
                    };
                    solve(&p, &lim, &mut check, &mut |x, obj| sh.offer(x, obj));
                })
            })
            .collect();
        Beside { shared, threads }
    }
}

impl Drop for Beside {
    fn drop(&mut self) {
        self.shared.stop.store(true, Relaxed);
        for t in self.threads.drain(..) {
            t.join().expect("a local search");
        }
    }
}

impl MipData {
    /// Local-MIP on the presolved model, from the incumbent if there is one.
    /// (An LP for the continuous columns at the integers it finds was tried:
    /// nothing on MIPLIB, and slow from a cold start on some models.)
    pub fn run_local_mip(&self) {
        let o = &self.opts;
        if !o.run_local_mip || self.submip || self.num_col == 0 {
            return;
        }
        let n = self.num_col as usize;
        let b = self.domain().bnd();
        let integer: Vec<bool> = self.integrality().iter().map(|&t| t != 0).collect();
        // (a fractional bound of an integer column, within the tolerance)
        let lo: Vec<f64> = (0..n).map(|j| if integer[j] { (b.lo(j) - self.feastol()).ceil() } else { b.lo(j) }).collect();
        let up: Vec<f64> = (0..n).map(|j| if integer[j] { (b.up(j) + self.feastol()).floor() } else { b.up(j) }).collect();
        let p = Model {
            col_lower: &lo,
            col_upper: &up,
            col_cost: self.col_cost(),
            col_integer: &integer,
            row_lower: self.row_lower(),
            row_upper: self.row_upper(),
            ar_start: self.ar_start(),
            ar_index: self.ar_index(),
            ar_value: self.ar_value(),
        };
        let incumbent = self.incumbent().to_vec();
        let effort = (p.ar_index.len() as f64 * EFFORT_PER_NONZERO).clamp(MIN_EFFORT, MAX_EFFORT) as i64;
        let lim = Limits {
            seed: o.random_seed as u64,
            effort,
            stall_effort: effort / 4,
            start: (!incumbent.is_empty()).then_some(&incumbent),
            cutoff: self.sc().upper_bound,
        };
        let t0 = self.timer_read();
        let threads = num_threads() as usize;
        if self.background_possible() {
            let others = threads.min(physical_cores()).max(2) - 1;
            let beside = Beside::start(&p, &lim, others, others.min(threads - 2));
            let st = solve(&p, &lim, &mut |_| if self.check_limits_rs(0) { Check::Stop } else { Check::GoOn }, &mut |x, _| {
                self.try_solution_rs(x, source::LOCAL_MIP);
            });
            self.log_local_mip(&st, t0);
            self.sc().local_mip = Box::into_raw(Box::new(beside));
            self.sync_local_mip();
            // without an objective, one solution is enough
            if self.sc().upper_bound < INF && p.col_cost.iter().all(|&c| c == 0.0) {
                self.stop_local_mip();
            }
            return;
        }
        // The other threads have nothing to do yet: the same search from
        // other seeds. Their solutions are taken at the end, best first, so
        // that a solve does not depend on the timing
        let others = if o.mip_concurrent_helper { (num_threads() as usize).min(physical_cores()) - 1 } else { 0 };
        let stopped = AtomicBool::new(false);
        let stop = || {
            let stop = self.check_limits_rs(0);
            if stop {
                stopped.store(true, Relaxed);
            }
            stop
        };
        let (st, mut found) = std::thread::scope(|s| {
            let threads: Vec<_> = (1..=others as u64)
                .map(|k| {
                    let (p, stopped, lim) = (&p, &stopped, Limits { seed: lim.seed + (k << 32), ..lim });
                    s.spawn(move || {
                        let mut best = (INF, Vec::new());
                        let mut check = |_| if stopped.load(Relaxed) { Check::Stop } else { Check::GoOn };
                        solve(p, &lim, &mut check, &mut |x, obj| best = (obj, x.to_vec()));
                        best
                    })
                })
                .collect();
            let st = solve(&p, &lim, &mut |_| if stop() { Check::Stop } else { Check::GoOn }, &mut |x, _| {
                self.try_solution_rs(x, source::LOCAL_MIP);
            });
            // without an objective, one solution is enough
            if st.solutions > 0 && p.col_cost.iter().all(|&c| c == 0.0) {
                stopped.store(true, Relaxed);
            }
            while threads.iter().any(|t| !t.is_finished()) && !stop() {
                std::thread::sleep(std::time::Duration::from_millis(1));
            }
            (st, threads.into_iter().map(|t| t.join().unwrap()).collect::<Vec<_>>())
        });
        found.sort_by(|a, b| a.0.total_cmp(&b.0));
        for (obj, x) in &found {
            if *obj < self.sc().upper_bound {
                self.try_solution_rs(x, source::LOCAL_MIP);
            }
        }
        self.log_local_mip(&st, t0);
    }

    /// Takes a better solution from the searches beside the solve, or gives
    /// them the solver's
    pub fn sync_local_mip(&self) {
        // SAFETY: from run_local_mip, freed only by stop_local_mip on this
        // thread
        let Some(b) = (unsafe { self.sc().local_mip.as_ref() }) else { return };
        if b.shared.best_obj() < self.sc().upper_bound {
            let x = b.shared.best.lock().unwrap().0.clone();
            self.try_solution_rs(&x, source::LOCAL_MIP);
        }
        if self.sc().upper_bound < b.shared.best_obj() && !self.incumbent().is_empty() {
            b.shared.offer(self.incumbent(), self.sc().upper_bound);
        }
    }

    /// Takes their best solution and ends them
    pub fn stop_local_mip(&self) {
        self.sync_local_mip();
        let b = std::mem::replace(&mut self.sc().local_mip, std::ptr::null_mut());
        if !b.is_null() {
            // SAFETY: as sync_local_mip
            drop(unsafe { Box::from_raw(b) });
        }
    }

    fn log_local_mip(&self, st: &Stats, t0: f64) {
        crate::log_dev!(
            self.log,
            crate::lp_data::LogType::Info,
            "Local-MIP: %d solutions, the first at effort %lld; effort %lld, %lld steps, %.2fs; at least %d rows violated\n",
            st.solutions,
            st.first_effort,
            st.effort,
            st.steps,
            self.timer_read() - t0,
            if st.solutions > 0 { 0 } else { st.min_violated.min(i32::MAX as usize) as i32 }
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// min c x, rows lo <= a x <= up, x integer in 0..ub or continuous
    fn best(cost: &[f64], int: &[bool], ub: f64, rows: &[(&[f64], f64, f64)], effort: i64) -> (f64, Vec<f64>, Stats) {
        let n = cost.len();
        let (mut start, mut index, mut value) = (vec![0], vec![], vec![]);
        for (a, ..) in rows {
            for j in 0..n {
                if a[j] != 0.0 {
                    index.push(j as i32);
                    value.push(a[j]);
                }
            }
            start.push(index.len() as i32);
        }
        let (lower, upper): (Vec<f64>, Vec<f64>) = rows.iter().map(|r| (r.1, r.2)).unzip();
        let p = Model {
            col_lower: &vec![0.0; n],
            col_upper: &vec![ub; n],
            col_cost: cost,
            col_integer: int,
            ar_start: &start,
            ar_index: &index,
            ar_value: &value,
            row_lower: &lower,
            row_upper: &upper,
        };
        let mut found = (INF, vec![]);
        let lim = Limits { seed: 0, effort, stall_effort: effort / 2, start: None, cutoff: INF };
        let stats = solve(&p, &lim, &mut |_| Check::GoOn, &mut |x, obj| {
            for (a, lo, up) in rows {
                let act: f64 = a.iter().zip(x).map(|(a, x)| a * x).sum();
                assert!(act >= lo - 1e-6 && act <= up + 1e-6);
            }
            assert!(x.iter().zip(int).all(|(x, i)| *x >= 0.0 && *x <= ub && (!*i || x.fract() == 0.0)));
            assert!(obj < found.0);
            found = (obj, x.to_vec());
        });
        (found.0, found.1, stats)
    }

    #[test]
    fn finds_the_optimum_of_small_models() {
        // a knapsack
        let k = best(&[-5.0, -4.0, -3.0, -6.0], &[true; 4], 1.0, &[(&[2.0, 3.0, 1.0, 4.0], -INF, 6.0)], 100_000);
        assert_eq!(k.0, -12.0);
        // an equation over general integers: 7 x + 5 y = 36 has x = 3, y = 3 only
        let e = best(&[1.0, 1.0], &[true, true], 10.0, &[(&[7.0, 5.0], 36.0, 36.0)], 1_000_000);
        assert_eq!(e.1, [3.0, 3.0]);
        // 10 units from x1 <= 8 y1 at 3 y1 + x1 or x2 <= 12 y2 at 9 y2 + 2 x2: y1 = 2
        let rows: [(&[f64], f64, f64); 3] = [
            (&[1.0, 1.0, 0.0, 0.0], 10.0, 10.0),
            (&[1.0, 0.0, -8.0, 0.0], -INF, 0.0),
            (&[0.0, 1.0, 0.0, -12.0], -INF, 0.0),
        ];
        let f = best(&[1.0, 2.0, 3.0, 9.0], &[false, false, true, true], 12.0, &rows, 1_000_000);
        assert!((f.0 - 16.0).abs() < 1e-6, "{}", f.0);
    }

    #[test]
    fn stops_without_a_solution() {
        // x + y = 1 and x - y = 2: none
        let rows: [(&[f64], f64, f64); 2] = [(&[1.0, 1.0], 1.0, 1.0), (&[1.0, -1.0], 2.0, 2.0)];
        let r = best(&[1.0, 1.0], &[true, true], 5.0, &rows, 200_000);
        assert_eq!((r.2.solutions, r.2.first_effort), (0, -1));
        assert!(r.2.effort >= 200_000 && r.2.min_violated > 0);
    }

    #[test]
    fn stops_if_no_solution_can_be_better() {
        // min x with all columns fixed and an equation, from the solution:
        // no step has a move to try
        let p = Model {
            col_lower: &[6.0, 1.0],
            col_upper: &[6.0, 1.0],
            col_cost: &[1.0, 0.0],
            col_integer: &[true, true],
            ar_start: &[0, 2],
            ar_index: &[0, 1],
            ar_value: &[1.0, 1.0],
            row_lower: &[7.0],
            row_upper: &[7.0],
        };
        let lim = Limits { seed: 0, effort: 100_000, stall_effort: 50_000, start: Some(&[6.0, 1.0]), cutoff: 6.0 };
        let r = solve(&p, &lim, &mut |_| Check::GoOn, &mut |_, _| panic!("no better solution"));
        assert_eq!(r.solutions, 0);
    }
}
