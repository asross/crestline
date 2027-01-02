//! HighsImplications (highs/mip/HighsImplications.cpp): the implications
//! of fixing a binary column found by probing, the variable upper and
//! lower bounds, and the implied bound cuts.
//!
//! Rust owns the data (`HighsImplications` in C++ holds a handle). As for
//! the clique table (clique.rs), the domain and the rest of the MIP solver
//! are C++ callbacks ([`CDom`], [`CImp`]), and a bound change can re-enter
//! [`Implications::apply_implications`], which reads only the
//! `implications` field, through the raw pointer. The methods that change
//! bounds work on an [`ICtx`] and never hold a reference to that field
//! across a callback; references to the other fields (vubs, vlbs) may live
//! across one.
//!
//! clang contracts `x * coef + constant` and `1 + coef * coef` in
//! getBestVub/Vlb, `m * c - f` and `-m * a + t` in strengthenVarBound, and
//! `a * b + c * d` in the violation of an implied bound cut.

use super::clique::{CDom, CliqueVar, DomChg, LOWER, REASON_CLIQUE_TABLE, REASON_UNKNOWN, UPPER};
use crate::mip::cuts::round::VarBound;
use crate::mip::cuts::sort::{partition, pdqsort};
use crate::mip::domain::coef;
use crate::util::cdouble::CDouble;
use crate::util::fma::ClangFma;
use crate::util::hash_tree::HighsHashTree;
use std::ffi::c_void;

const INF: f64 = f64::INFINITY;
const K_HIGHS_TINY: f64 = 1e-14;
const REASON_BRANCHING: i32 = -1;

/// HighsSubstitution
#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
pub struct Substitution {
    pub substcol: i32,
    pub staycol: i32,
    pub scale: f64,
    pub offset: f64,
}

/// HighsImplications::Implication: the bounds of a column that a value of a
/// binary column implies
#[derive(Clone, Copy)]
struct Implication {
    lb: f64,
    ub: f64,
}

/// The MIP solver's parts the implications use
#[repr(C)]
#[derive(Clone, Copy)]
pub struct CImp {
    pub ctx: *mut c_void,
    pub feastol: f64,
    pub epsilon: f64,
    pub num_nonzero: i32,
    /// nodequeue.numNodesDown/Up(col)
    pub num_nodes_down: unsafe extern "C" fn(*mut c_void, i32) -> i64,
    pub num_nodes_up: unsafe extern "C" fn(*mut c_void, i32) -> i64,
    /// before col is probed at val: start recording redundant rows (if
    /// storeLiftingOpportunity is set) and the dual fixing. False if that is
    /// not active
    pub probe_begin: unsafe extern "C" fn(*mut c_void, i32, bool) -> bool,
    /// ends the dual fixing: the length of the domain change stack before
    /// the first fixing that is only one choice, i32::MAX if there is none
    pub dual_fix_end: unsafe extern "C" fn(*mut c_void) -> i32,
    /// store the redundant rows for (col, val)
    pub lifting_store: unsafe extern "C" fn(*mut c_void, i32, bool),
    /// globaldom.getDomainChangeReason()[k] as (type, index)
    pub domchg_reason: unsafe extern "C" fn(*mut c_void, i32, *mut i32) -> i32,
    /// globaldom.getChangedCols().size()
    pub changed_cols_len: unsafe extern "C" fn(*mut c_void) -> usize,
    /// globaldom.backtrack(); globaldom.clearChangedCols(changedend)
    pub backtrack: unsafe extern "C" fn(*mut c_void, usize),
    /// cliquetable.vertexInfeasible(globaldom, col, val)
    pub vertex_infeasible: unsafe extern "C" fn(*mut c_void, i32, i32),
    /// pseudocost.addInferenceObservation(col, n, val)
    pub add_inference_observation: unsafe extern "C" fn(*mut c_void, i32, i32, bool),
    /// cliquetable.getNumEntries()
    pub clique_num_entries: unsafe extern "C" fn(*mut c_void) -> i32,
    /// cliquetable.addClique(mipsolver, clique, 2) (changes clique in place)
    pub add_clique2: unsafe extern "C" fn(*mut c_void, *mut CliqueVar),
    /// cliquetable.getSubstitution(col) != nullptr
    pub clique_substituted: unsafe extern "C" fn(*mut c_void, i32) -> bool,
    pub parallel_lock_active: unsafe extern "C" fn(*mut c_void) -> bool,
    /// cliquetable.isFull()
    pub clique_is_full: unsafe extern "C" fn(*mut c_void) -> bool,
    /// &cliquetable.numNeighbourhoodQueries
    pub clique_num_queries: unsafe extern "C" fn(*mut c_void) -> *mut i64,
    /// cliquetable.cleanupFixed(globaldom)
    pub clique_cleanup_fixed: unsafe extern "C" fn(*mut c_void),
    /// cliquetable.runCliqueMerging(globaldom)
    pub run_clique_merging: unsafe extern "C" fn(*mut c_void),
    /// mipsolver.mipdata_->numCliqueEntriesAfterFirstPresolve
    pub num_clique_entries_after_first_presolve: unsafe extern "C" fn(*mut c_void) -> i32,
    /// profiling of kMipClockProbingImplications (start if true)
    pub probing_clock: unsafe extern "C" fn(*mut c_void, bool),
    /// cutpool.addCut(mipsolver, inds, vals, len, rhs, integral, propagate,
    /// false)
    pub add_cut: unsafe extern "C" fn(*mut c_void, *mut i32, *mut f64, i32, f64, bool, bool),
}

macro_rules! cb {
    ($m:expr, $f:ident $(, $a:expr)*) => {
        // SAFETY: a callback of the C++ side
        unsafe { ($m.$f)($m.ctx $(, $a)*) }
    };
}

/// std::max / std::min of doubles
#[inline]
fn cmax(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}
#[inline]
fn cmin(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

/// ImplIdx: a binary column at a value
#[inline]
fn impl_idx(col: i32, val: bool) -> usize {
    2 * col as usize + val as usize
}

pub struct Implications {
    next_cleanup_call: i32,
    /// by impl_idx, for the columns that are not binary
    implications: Vec<HighsHashTree<i32, Implication>>,
    /// the binary columns that have an implication on a column
    reverse_implications: Vec<HighsHashTree<i32>>,
    has_probed: Vec<u8>,
    pub num_implications: i64,
    num_var_bounds: i64,
    max_var_bounds: i64,
    vubs: Vec<HighsHashTree<i32, VarBound>>,
    vlbs: Vec<HighsHashTree<i32, VarBound>>,
    /// by row: the (column, binary column) of the variable bounds with that
    /// origin, some of which may be replaced
    row_to_var_bounds: Vec<HighsHashTree<i32, i32>>,
    pub substitutions: Vec<Substitution>,
    colsubstituted: Vec<u8>,
    /// TentativeFixing by binary column: the bound (LOWER or UPPER) at which
    /// the current probe down [0] and up [1] fixes it, a dual fixing
    /// included, or -1; and the columns with one
    tentative: Vec<[i32; 2]>,
    tentative_cols: Vec<i32>,
}

fn calc_max_var_bounds(numcol: i32) -> i64 {
    5000000 + 10 * numcol as i64
}

impl Implications {
    pub fn new(numcol: i32, numrow: i32, num_nonzero: i32) -> Self {
        let mut t = Implications {
            next_cleanup_call: num_nonzero,
            implications: Vec::new(),
            reverse_implications: Vec::new(),
            has_probed: Vec::new(),
            num_implications: 0,
            num_var_bounds: 0,
            max_var_bounds: 0,
            vubs: Vec::new(),
            vlbs: Vec::new(),
            row_to_var_bounds: Vec::new(),
            substitutions: Vec::new(),
            colsubstituted: Vec::new(),
            tentative: Vec::new(),
            tentative_cols: Vec::new(),
        };
        t.resize(numcol, numrow);
        t
    }

    pub fn resize(&mut self, numcol: i32, numrow: i32) {
        let (n, m) = (numcol as usize, numrow as usize);
        self.implications.resize_with(2 * n, HighsHashTree::new);
        self.has_probed.resize(2 * n, 0);
        self.reverse_implications.resize_with(n, HighsHashTree::new);
        self.colsubstituted.resize(n, 0);
        self.tentative.resize(n, [-1; 2]);
        self.vubs.resize_with(n, HighsHashTree::new);
        self.vlbs.resize_with(n, HighsHashTree::new);
        self.row_to_var_bounds.resize_with(m, HighsHashTree::new);
        self.max_var_bounds = calc_max_var_bounds(numcol);
    }

    pub fn too_many_var_bounds(&self) -> bool {
        self.num_var_bounds >= self.max_var_bounds
    }

    pub fn probed_before(&self, col: i32, val: bool) -> bool {
        self.has_probed[impl_idx(col, val)] != 0
    }

    /// recordTentativeCliques: the first fixing of a binary column by the
    /// probe up or down
    fn record_tentative(&mut self, d: &DomChg, up: bool) {
        let t = &mut self.tentative[d.column as usize];
        if *t == [-1; 2] {
            self.tentative_cols.push(d.column);
        }
        if t[up as usize] == -1 {
            t[up as usize] = if d.boundtype == LOWER { UPPER } else { LOWER };
        }
    }

    fn clear_tentative(&mut self) {
        for col in self.tentative_cols.drain(..) {
            self.tentative[col as usize] = [-1; 2];
        }
    }

    /// addImplication
    fn add_implication(&mut self, idx: usize, col: i32, mut implic: Implication, isint: bool, feastol: f64) {
        if isint {
            implic.lb = (implic.lb - feastol).ceil();
            implic.ub = (implic.ub + feastol).floor();
        }
        let (cur, inserted) = self.implications[idx].insert_or_get(col, implic);
        if implic.lb != -INF && (inserted || cur.lb == -INF) {
            self.num_implications += 1;
        }
        if implic.ub != INF && (inserted || cur.ub == INF) {
            self.num_implications += 1;
        }
        cur.lb = cmax(implic.lb, cur.lb);
        cur.ub = cmin(implic.ub, cur.ub);
        self.reverse_implications[col as usize].insert((idx / 2) as i32, ());
    }

    /// rowModified: no variable bound has the row as its origin any more
    pub fn row_modified(&mut self, row: i32) {
        let bounds = &mut self.row_to_var_bounds[row as usize];
        if bounds.is_empty() {
            return;
        }
        for (col, bincol) in std::mem::take(bounds).entries() {
            for vbs in [&mut self.vlbs, &mut self.vubs] {
                if let Some(vb) = vbs[col as usize].find_mut(&bincol) {
                    if vb.origin == row {
                        vb.origin = -1;
                    }
                }
            }
        }
    }

    /// reindexRows
    pub fn reindex_rows(&mut self, numrow: i32, new_row: &[i32]) {
        self.row_to_var_bounds.clear();
        self.row_to_var_bounds.resize_with(numrow as usize, HighsHashTree::new);
        let rows = &mut self.row_to_var_bounds;
        for col in 0..self.vlbs.len() {
            for vbs in [&mut self.vlbs, &mut self.vubs] {
                vbs[col].for_each_mut(|&bincol, vb| {
                    if vb.origin >= 0 {
                        vb.origin = new_row[vb.origin as usize];
                        if vb.origin >= 0 {
                            rows[vb.origin as usize].insert(col as i32, bincol);
                        }
                    }
                });
            }
        }
    }

    /// getVlbs(col) / getVubs(col) in order
    pub fn var_bounds(&self, col: i32, vlb: bool) -> Vec<(i32, VarBound)> {
        let bounds = if vlb { &self.vlbs } else { &self.vubs };
        bounds[col as usize].entries()
    }

    /// strengthenVarBound
    pub fn strengthen_var_bound(vbnd: &mut VarBound, multiplier: i32) {
        if vbnd.coef.abs() == INF || vbnd.constant.abs() == INF {
            return;
        }
        const F0MIN: f64 = 0.005;
        const F0MAX: f64 = 0.995;
        let m = multiplier as f64;
        let downrhs = (m * vbnd.constant).floor();
        let f0 = m.mul_add_c(vbnd.constant, -downrhs);
        if f0 < F0MIN || f0 > F0MAX {
            return;
        }
        let mm = (-multiplier) as f64;
        let downaj = mm.mul_add_c(vbnd.coef, K_HIGHS_TINY).floor();
        let fj = mm.mul_add_c(vbnd.coef, -downaj);
        vbnd.constant = m * downrhs;
        vbnd.coef = mm * (downaj + cmax(fj - f0, 0.0) / (1.0 - f0));
    }

    /// addVUB(col, vubcol, coef, constant, colupperbound, colisintegral,
    /// origin)
    #[allow(clippy::too_many_arguments)]
    pub fn add_vub(&mut self, col: i32, vubcol: i32, coef: f64, constant: f64, colub: f64, isint: bool, feastol: f64, origin: i32) {
        if self.too_many_var_bounds() {
            return;
        }
        let mut vub = VarBound { coef, constant, origin };
        if isint {
            Self::strengthen_var_bound(&mut vub, 1);
            if vub.coef == 0.0 {
                return;
            }
        }
        let min_bound = vub.min_value();
        if min_bound >= colub - feastol {
            return;
        }
        let (cur, inserted) = self.vubs[col as usize].insert_or_get(vubcol, vub);
        if !inserted {
            if min_bound < cur.min_value() - feastol {
                *cur = vub;
            }
        } else {
            self.num_var_bounds += 1;
        }
        if origin >= 0 {
            self.row_to_var_bounds[origin as usize].insert(col, vubcol);
        }
    }

    /// addVLB(col, vlbcol, coef, constant, collowerbound, colisintegral,
    /// origin)
    #[allow(clippy::too_many_arguments)]
    pub fn add_vlb(&mut self, col: i32, vlbcol: i32, coef: f64, constant: f64, collb: f64, isint: bool, feastol: f64, origin: i32) {
        if self.too_many_var_bounds() {
            return;
        }
        let mut vlb = VarBound { coef, constant, origin };
        if isint {
            Self::strengthen_var_bound(&mut vlb, -1);
            if vlb.coef == 0.0 {
                return;
            }
        }
        let max_bound = vlb.max_value();
        if max_bound <= collb + feastol {
            return;
        }
        let (cur, inserted) = self.vlbs[col as usize].insert_or_get(vlbcol, vlb);
        if !inserted {
            if max_bound > cur.max_value() + feastol {
                *cur = vlb;
            }
        } else {
            self.num_var_bounds += 1;
        }
        if origin >= 0 {
            self.row_to_var_bounds[origin as usize].insert(col, vlbcol);
        }
    }

    /// addVUB(col, vubcol, coef, constant, origin) with the global domain's
    /// bound
    pub fn add_vub_g(&mut self, g: &CDom, col: i32, vubcol: i32, coef: f64, constant: f64, origin: i32) {
        self.add_vub(col, vubcol, coef, constant, g.upper(col), g.is_integral(col), g.feastol, origin);
    }

    /// addVLB(col, vlbcol, coef, constant, origin) with the global domain's
    /// bound
    pub fn add_vlb_g(&mut self, g: &CDom, col: i32, vlbcol: i32, coef: f64, constant: f64, origin: i32) {
        self.add_vlb(col, vlbcol, coef, constant, g.lower(col), g.is_integral(col), g.feastol, origin);
    }

    pub fn column_transformed(&mut self, col: i32, scale: f64, constant: f64) {
        let c = col as usize;
        let implications = &mut self.implications;
        self.reverse_implications[c].for_each(|&bincol, _| {
            for val in [false, true] {
                if let Some(i) = implications[impl_idx(bincol, val)].find_mut(&col) {
                    if scale < 0.0 {
                        std::mem::swap(&mut i.lb, &mut i.ub);
                    }
                    i.lb = (i.lb - constant) / scale;
                    i.ub = (i.ub - constant) / scale;
                }
            }
        });
        if scale < 0.0 {
            std::mem::swap(&mut self.vubs[c], &mut self.vlbs[c]);
        }
        let transform = |_: &i32, vbd: &mut VarBound| {
            vbd.constant -= constant;
            vbd.constant /= scale;
            vbd.coef /= scale;
        };
        self.vlbs[c].for_each_mut(transform);
        self.vubs[c].for_each_mut(transform);
        for s in &mut self.substitutions {
            if s.substcol == col {
                s.offset -= constant;
                s.offset /= scale;
                s.scale /= scale;
            }
        }
    }

    /// getBestVub: (column, bound) of the best variable upper bound of col
    /// for the LP solution, -1 if none; updates *best_ub
    pub fn get_best_vub(
        &self,
        imp: &CImp,
        dom: &CDom,
        col: i32,
        col_value: &[f64],
        col_dual: &[f64],
        best_ub: &mut f64,
    ) -> (i32, VarBound) {
        let feastol = imp.feastol;
        let mut best = (-1, VarBound { coef: 0.0, constant: INF, origin: -1 });
        let mut minbest_ub = *best_ub;
        let mut best_ub_dist = INF;
        let mut best_nodes: i64 = 0;
        let mut scale = dom.upper(col) - dom.lower(col);
        scale = if scale == INF { 1.0 } else { 1.0 / scale };

        self.vubs[col as usize].for_each(|&vubcol, vub| {
            if vub.coef == INF || dom.is_fixed(vubcol) {
                return;
            }
            let x = col_value[vubcol as usize];
            let vubval = x.mul_add_c(vub.coef, vub.constant);
            let mut ub_dist = cmax(0.0, vubval - col_value[col as usize]);
            let y_dist = feastol + if vub.coef > 0.0 { 1.0 - x } else { x };
            let norm2 = vub.coef.mul_add_c(vub.coef, 1.0);
            if ub_dist * ub_dist > y_dist * y_dist * norm2 {
                return;
            }
            ub_dist *= scale;
            if ub_dist <= best_ub_dist + feastol {
                let minvubval = vub.min_value();
                let nodes = if vub.coef > 0.0 {
                    cb!(imp, num_nodes_down, vubcol)
                } else {
                    cb!(imp, num_nodes_up, vubcol)
                };
                let better = || {
                    if ub_dist < best_ub_dist - feastol {
                        return true;
                    }
                    if nodes > best_nodes {
                        return true;
                    }
                    if nodes < best_nodes {
                        return false;
                    }
                    if minvubval < minbest_ub - feastol {
                        return true;
                    }
                    if minvubval > minbest_ub + feastol {
                        return false;
                    }
                    // (the C++ reads col_dual[-1] when there is no best yet)
                    let best_dual = col_dual.get(best.0 as usize).copied().unwrap_or(0.0);
                    col_dual[vubcol as usize] / vub.coef - best_dual / best.1.coef > feastol
                };
                if better() {
                    *best_ub = vubval;
                    minbest_ub = minvubval;
                    best = (vubcol, *vub);
                    best_nodes = nodes;
                    best_ub_dist = ub_dist;
                }
            }
        });
        best
    }

    /// getBestVlb
    pub fn get_best_vlb(
        &self,
        imp: &CImp,
        dom: &CDom,
        col: i32,
        col_value: &[f64],
        col_dual: &[f64],
        best_lb: &mut f64,
    ) -> (i32, VarBound) {
        let feastol = imp.feastol;
        let mut best = (-1, VarBound { coef: 0.0, constant: -INF, origin: -1 });
        let mut maxbest_lb = *best_lb;
        let mut best_lb_dist = INF;
        let mut best_nodes: i64 = 0;
        let mut scale = dom.upper(col) - dom.lower(col);
        scale = if scale == INF { 1.0 } else { 1.0 / scale };

        self.vlbs[col as usize].for_each(|&vlbcol, vlb| {
            if vlb.coef == -INF || dom.is_fixed(vlbcol) {
                return;
            }
            let x = col_value[vlbcol as usize];
            let vlbval = x.mul_add_c(vlb.coef, vlb.constant);
            let mut lb_dist = cmax(0.0, col_value[col as usize] - vlbval);
            let y_dist = feastol + if vlb.coef > 0.0 { x } else { 1.0 - x };
            let norm2 = vlb.coef.mul_add_c(vlb.coef, 1.0);
            if lb_dist * lb_dist > y_dist * y_dist * norm2 {
                return;
            }
            lb_dist *= scale;
            if lb_dist <= best_lb_dist + feastol {
                let maxvlbval = vlb.max_value();
                let nodes = if vlb.coef > 0.0 {
                    cb!(imp, num_nodes_up, vlbcol)
                } else {
                    cb!(imp, num_nodes_down, vlbcol)
                };
                let better = || {
                    if lb_dist < best_lb_dist - feastol {
                        return true;
                    }
                    if nodes > best_nodes {
                        return true;
                    }
                    if nodes < best_nodes {
                        return false;
                    }
                    if maxvlbval > maxbest_lb + feastol {
                        return true;
                    }
                    if maxvlbval < maxbest_lb - feastol {
                        return false;
                    }
                    let best_dual = col_dual.get(best.0 as usize).copied().unwrap_or(0.0);
                    col_dual[vlbcol as usize] / vlb.coef - best_dual / best.1.coef < -feastol
                };
                if better() {
                    *best_lb = vlbval;
                    maxbest_lb = maxvlbval;
                    best = (vlbcol, *vlb);
                    best_nodes = nodes;
                    best_lb_dist = lb_dist;
                }
            }
        });
        best
    }

    /// redundantVub(vub, ub)
    pub fn redundant_vub(vub: &VarBound, ub: f64, feastol: f64) -> bool {
        vub.min_value() >= ub - feastol
    }

    /// redundantVlb(vlb, lb)
    pub fn redundant_vlb(vlb: &VarBound, lb: f64, feastol: f64) -> bool {
        vlb.max_value() <= lb + feastol
    }

    /// tightenVub: whether the bound was tightened to be no weaker than ub
    pub fn tighten_vub(vub: &mut VarBound, ub: f64, feastol: f64, epsilon: f64) -> bool {
        if Self::redundant_vub(vub, ub, feastol) || vub.max_value() <= ub + epsilon {
            return false;
        }
        let newcoef = (ub - CDouble::from(vub.min_value())).to_f64();
        if vub.coef > 0.0 {
            vub.coef = newcoef;
        } else {
            vub.constant = ub;
            vub.coef = -newcoef;
        }
        true
    }

    /// tightenVlb
    pub fn tighten_vlb(vlb: &mut VarBound, lb: f64, feastol: f64, epsilon: f64) -> bool {
        if Self::redundant_vlb(vlb, lb, feastol) || vlb.min_value() >= lb - epsilon {
            return false;
        }
        let newcoef = (lb - CDouble::from(vlb.max_value())).to_f64();
        if vlb.coef < 0.0 {
            vlb.coef = newcoef;
        } else {
            vlb.constant = lb;
            vlb.coef = -newcoef;
        }
        true
    }

    /// cleanupVub; changes the bound of col in `g` if allowed: (redundant,
    /// infeasible)
    pub fn cleanup_vub(
        g: &CDom,
        feastol: f64,
        epsilon: f64,
        col: i32,
        vubcol: i32,
        vub: &mut VarBound,
        ub: f64,
        allow_bound_changes: bool,
    ) -> (bool, bool) {
        if vubcol == -1 {
            return (false, false);
        }
        if Self::redundant_vub(vub, ub, feastol) {
            return (true, false);
        }
        if !Self::tighten_vub(vub, ub, feastol, epsilon) && allow_bound_changes && vub.max_value() < ub - epsilon {
            g.change_bound(UPPER, col, vub.max_value(), REASON_UNKNOWN, 0);
            return (false, g.infeasible());
        }
        (false, false)
    }

    /// cleanupVlb
    pub fn cleanup_vlb(
        g: &CDom,
        feastol: f64,
        epsilon: f64,
        col: i32,
        vlbcol: i32,
        vlb: &mut VarBound,
        lb: f64,
        allow_bound_changes: bool,
    ) -> (bool, bool) {
        if vlbcol == -1 {
            return (false, false);
        }
        if Self::redundant_vlb(vlb, lb, feastol) {
            return (true, false);
        }
        if !Self::tighten_vlb(vlb, lb, feastol, epsilon) && allow_bound_changes && vlb.min_value() > lb + epsilon {
            g.change_bound(LOWER, col, vlb.min_value(), REASON_UNKNOWN, 0);
            return (false, g.infeasible());
        }
        (false, false)
    }

    /// rebuild: `transformable[col]` for the reduced columns
    pub fn rebuild(&mut self, g: &CDom, ncols: i32, nrows: i32, orig2reducedcol: &[i32], orig2reducedrow: &[i32], transformable: &[u8]) {
        let old = std::mem::replace(self, Implications::new(ncols, nrows, g.num_nonzero));
        self.max_var_bounds = old.max_var_bounds;
        // the reduced column, if it is linearly transformable
        let reduced = |c: i32| Some(orig2reducedcol[c as usize]).filter(|&n| n != -1 && transformable[n as usize] != 0);
        let origin = |vb: &VarBound| if vb.origin >= 0 { orig2reducedrow[vb.origin as usize] } else { -1 };
        for i in 0..old.vubs.len() {
            let Some(newi) = reduced(i as i32) else { continue };
            old.vubs[i].for_each(|&vubcol, vub| {
                if let Some(c) = reduced(vubcol).filter(|&c| g.is_binary(c)) {
                    self.add_vub_g(g, newi, c, vub.coef, vub.constant, origin(vub));
                }
            });
            old.vlbs[i].for_each(|&vlbcol, vlb| {
                if let Some(c) = reduced(vlbcol).filter(|&c| g.is_binary(c)) {
                    self.add_vlb_g(g, newi, c, vlb.coef, vlb.constant, origin(vlb));
                }
            });
            if g.is_binary(newi) {
                for val in [false, true] {
                    old.implications[impl_idx(i as i32, val)].for_each(|&implcol, implic| {
                        if let Some(c) = reduced(implcol) {
                            self.add_implication(impl_idx(newi, val), c, *implic, g.is_integral(c), g.feastol);
                        }
                    });
                }
            }
        }
    }

    /// buildFrom
    pub fn build_from(&mut self, g: &CDom, init: &Implications) {
        // (the origins are rows of both models, or of neither)
        let nrows = self.row_to_var_bounds.len() as i32;
        let origin = |vb: &VarBound| if vb.origin < nrows { vb.origin } else { -1 };
        for i in 0..g.num_col {
            init.vubs[i as usize].for_each(|&vubcol, vub| {
                if g.is_binary(vubcol) {
                    self.add_vub_g(g, i, vubcol, vub.coef, vub.constant, origin(vub));
                }
            });
            init.vlbs[i as usize].for_each(|&vlbcol, vlb| {
                if g.is_binary(vlbcol) {
                    self.add_vlb_g(g, i, vlbcol, vlb.coef, vlb.constant, origin(vlb));
                }
            });
            if g.is_binary(i) {
                for val in [false, true] {
                    init.implications[impl_idx(i, val)].for_each(|&implcol, implic| {
                        self.add_implication(impl_idx(i, val), implcol, *implic, g.is_integral(implcol), g.feastol);
                    });
                }
            }
        }
    }

    /// applyImplications; reads only the `implications` field of `*t`
    /// (may be re-entered from the domain)
    ///
    /// # Safety
    /// `t` a live Implications whose `implications` field nobody holds
    /// mutably
    pub unsafe fn apply_implications(t: *const Implications, dom: &CDom, col: i32, val: i32) {
        let implications = &*std::ptr::addr_of!((*t).implications);
        let reason = 2 * col + val;
        implications[impl_idx(col, val != 0)].find_map(|&implcol, implic| {
            if dom.is_fixed(implcol) {
                return None;
            }
            // continuous columns only when it fixes them: a small tightening
            // could keep the propagation from finding a larger one
            let isint = dom.is_integral(implcol);
            if (!isint && implic.lb > dom.upper(implcol) - dom.feastol)
                || (isint && implic.lb > dom.lower(implcol) + dom.feastol)
            {
                dom.change_bound(LOWER, implcol, implic.lb, REASON_CLIQUE_TABLE, reason);
                if dom.infeasible() {
                    return Some(());
                }
            }
            if (!isint && implic.ub < dom.lower(implcol) + dom.feastol)
                || (isint && implic.ub < dom.upper(implcol) - dom.feastol)
            {
                dom.change_bound(UPPER, implcol, implic.ub, REASON_CLIQUE_TABLE, reason);
            }
            dom.infeasible().then_some(())
        });
    }
}

/// The implications behind a raw pointer with the global domain, for the
/// methods that change bounds (see the module comment)
pub struct ICtx {
    t: *mut Implications,
    pub g: CDom,
    pub imp: CImp,
}

impl ICtx {
    /// # Safety
    /// `t` live, `g` and `imp` valid; while the ICtx is used, `*t` is only
    /// reached through it or by re-entrant apply_implications
    pub unsafe fn new(t: *mut Implications, g: CDom, imp: CImp) -> ICtx {
        ICtx { t, g, imp }
    }

    #[inline(always)]
    fn t(&mut self) -> &mut Implications {
        // SAFETY: ICtx::new's contract; borrowed from self
        unsafe { &mut *self.t }
    }

    /// computeImplications: None if infeasible or the column is fixed,
    /// otherwise the implications on columns that are not binary, by column
    fn compute_implications(&mut self, col: i32, val: bool) -> Option<Vec<DomChg>> {
        let (g, imp) = (self.g, self.imp);
        g.propagate();
        if g.infeasible() || g.is_fixed(col) {
            return None;
        }
        let dual_fix = cb!(imp, probe_begin, col, val);
        let changedend = cb!(imp, changed_cols_len);
        let stackimplicstart = g.domchg_len() as i32 + 1;
        let mut num_implications = -stackimplicstart;
        if val {
            g.change_bound(LOWER, col, 1.0, REASON_BRANCHING, 0);
        } else {
            g.change_bound(UPPER, col, 0.0, REASON_BRANCHING, 0);
        }
        let is_infeasible = || {
            if !g.infeasible() {
                return false;
            }
            if dual_fix {
                cb!(imp, dual_fix_end);
            }
            cb!(imp, lifting_store, col, val);
            cb!(imp, backtrack, changedend);
            cb!(imp, vertex_infeasible, col, val as i32);
            true
        };
        if is_infeasible() {
            return None;
        }
        g.propagate();
        if is_infeasible() {
            return None;
        }
        let safe_stack_end = if dual_fix { cb!(imp, dual_fix_end) } else { i32::MAX };
        let stackimplicend = g.domchg_len() as i32;
        num_implications += stackimplicend;
        cb!(imp, add_inference_observation, col, num_implications, val);

        let mut stack: Vec<DomChg> = Vec::new();
        if dual_fix {
            stack.extend((stackimplicstart..stackimplicend).map(|i| g.domchg(i as usize)));
        }
        let mut implics: Vec<DomChg> = Vec::with_capacity(num_implications.max(0) as usize);
        let mut num_safe = 0;
        let num_entries = cb!(imp, clique_num_entries);
        let max_entries = 100000 + imp.num_nonzero;
        for i in stackimplicstart..stackimplicend {
            let mut index = 0;
            let rtype = cb!(imp, domchg_reason, i, &mut index);
            if rtype == REASON_CLIQUE_TABLE && ((index >> 1) == col || num_entries >= max_entries) {
                continue;
            }
            implics.push(g.domchg(i as usize));
            num_safe += (i < safe_stack_end) as usize;
        }
        cb!(imp, lifting_store, col, val);
        cb!(imp, backtrack, changedend);

        for d in &stack {
            if g.is_binary(d.column) {
                self.t().record_tentative(d, val);
            }
        }

        // the changes after the first choice are no implications, but the
        // probes in both directions together can still use them
        let mut chosen = implics.split_off(num_safe);
        let n = partition(&mut chosen, |a| !g.is_binary(a.column));
        chosen.truncate(n);

        let binstart = partition(&mut implics, |a| !g.is_binary(a.column));
        let mut clique = [CliqueVar::new(col, val as i32), CliqueVar::default()];
        for d in &implics[binstart..] {
            clique[1] = CliqueVar::new(d.column, if d.boundtype == LOWER { 0 } else { 1 });
            cb!(imp, add_clique2, clique.as_mut_ptr());
            if g.infeasible() || g.is_fixed(col) {
                return None;
            }
        }
        implics.truncate(binstart);

        let t = self.t();
        for d in &implics {
            let c = d.column;
            // (an infinite global bound: with val = 0 the variable bound can
            // still be tightened once a finite one is known)
            if d.boundtype == LOWER {
                if !val {
                    t.add_vlb_g(&g, c, col, g.lower(c) - d.boundval, d.boundval, -1);
                } else if g.lower(c) != -INF {
                    t.add_vlb_g(&g, c, col, d.boundval - g.lower(c), g.lower(c), -1);
                }
            } else if !val {
                t.add_vub_g(&g, c, col, g.upper(c) - d.boundval, d.boundval, -1);
            } else if g.upper(c) != INF {
                t.add_vub_g(&g, c, col, d.boundval - g.upper(c), g.upper(c), -1);
            }
        }

        let idx = impl_idx(col, val);
        t.has_probed[idx] = 1;
        for d in &implics {
            let implic = if d.boundtype == LOWER {
                Implication { lb: d.boundval, ub: INF }
            } else {
                Implication { lb: -INF, ub: d.boundval }
            };
            t.add_implication(idx, d.column, implic, g.is_integral(d.column), g.feastol);
        }
        implics.append(&mut chosen);
        pdqsort(&mut implics, |a, b| a.column < b.column);
        Some(implics)
    }

    /// runProbing
    pub fn run_probing(&mut self, col: i32, num_reductions: &mut i32) -> bool {
        let (g, imp) = (self.g, self.imp);
        if !(g.is_binary(col)
            && !self.t().probed_before(col, true)
            && !self.t().probed_before(col, false)
            && !cb!(imp, clique_substituted, col))
        {
            return false;
        }
        self.t().clear_tentative();
        let mut implics = [Vec::new(), Vec::new()];
        for val in [true, false] {
            let i = self.compute_implications(col, val);
            if g.infeasible() || i.is_none() || cb!(imp, clique_substituted, col) {
                return true;
            }
            implics[val as usize] = i.unwrap();
        }

        // the binary columns that both probes fix: always at the same bound,
        // or together with col
        for k in 0..self.t().tentative_cols.len() {
            let t = self.t();
            let bin = t.tentative_cols[k];
            let [down, up] = t.tentative[bin as usize];
            if !g.is_binary(bin) || t.colsubstituted[bin as usize] != 0 || down == -1 || up == -1 {
                continue;
            }
            if down == up {
                g.fix_col(bin, if down == LOWER { g.lower(bin) } else { g.upper(bin) });
            } else if !cb!(imp, clique_is_full) {
                let val = (down == UPPER) as i32;
                let mut clique = [CliqueVar::new(col, 1), CliqueVar::new(bin, val)];
                cb!(imp, add_clique2, clique.as_mut_ptr());
                clique = [CliqueVar::new(col, 0), CliqueVar::new(bin, 1 - val)];
                cb!(imp, add_clique2, clique.as_mut_ptr());
            }
            if g.infeasible() {
                return true;
            }
        }

        let [implicsdown, implicsup] = implics;
        let (nd, nu) = (implicsdown.len(), implicsup.len());
        let (mut u, mut d) = (0, 0);
        while u < nu && d < nd {
            if implicsup[u].column < implicsdown[d].column {
                u += 1;
            } else if implicsdown[d].column < implicsup[u].column {
                d += 1;
            } else {
                let implcol = implicsup[u].column;
                let mut lb_down = g.lower(implcol);
                let mut ub_down = g.upper(implcol);
                let mut lb_up = lb_down;
                let mut ub_up = ub_down;
                loop {
                    if implicsdown[d].boundtype == LOWER {
                        lb_down = cmax(lb_down, implicsdown[d].boundval);
                    } else {
                        ub_down = cmin(ub_down, implicsdown[d].boundval);
                    }
                    d += 1;
                    if !(d < nd && implicsdown[d].column == implcol) {
                        break;
                    }
                }
                loop {
                    if implicsup[u].boundtype == LOWER {
                        lb_up = cmax(lb_up, implicsup[u].boundval);
                    } else {
                        ub_up = cmin(ub_up, implicsup[u].boundval);
                    }
                    u += 1;
                    if !(u < nu && implicsup[u].column == implcol) {
                        break;
                    }
                }
                if self.t().colsubstituted[implcol as usize] != 0 || g.is_fixed(implcol) {
                    continue;
                }
                if lb_down == ub_down && lb_up == ub_up && (lb_down - lb_up).abs() > imp.feastol {
                    let t = self.t();
                    t.substitutions.push(Substitution {
                        substcol: implcol,
                        staycol: col,
                        offset: lb_down,
                        scale: lb_up - lb_down,
                    });
                    t.colsubstituted[implcol as usize] = 1;
                    *num_reductions += 1;
                } else if !cb!(imp, parallel_lock_active) {
                    let lb = cmin(lb_down, lb_up);
                    let ub = cmax(ub_down, ub_up);
                    if lb > g.lower(implcol) {
                        g.change_bound(LOWER, implcol, lb, REASON_UNKNOWN, 0);
                        *num_reductions += 1;
                        if g.infeasible() {
                            return true;
                        }
                    }
                    if ub < g.upper(implcol) {
                        g.change_bound(UPPER, implcol, ub, REASON_UNKNOWN, 0);
                        *num_reductions += 1;
                        if g.infeasible() {
                            return true;
                        }
                    }
                }
            }
        }
        true
    }

    /// cleanupVarbounds(col)
    pub fn cleanup_varbounds(&mut self, col: i32) {
        let g = self.g;
        let (feastol, epsilon) = (self.imp.feastol, self.imp.epsilon);
        let c = col as usize;
        let ub = g.upper(col);
        let lb = g.lower(col);
        // SAFETY: ICtx::new's contract; only the vubs/vlbs fields are
        // borrowed across the bound changes, which re-enter only
        // apply_implications (the implications field)
        let (vubs, vlbs, nvb) = unsafe {
            (
                &mut *std::ptr::addr_of_mut!((*self.t).vubs),
                &mut *std::ptr::addr_of_mut!((*self.t).vlbs),
                &mut *std::ptr::addr_of_mut!((*self.t).num_var_bounds),
            )
        };
        if ub == lb {
            let mut n = 0i64;
            vubs[c].for_each(|_, _| n += 1);
            vlbs[c].for_each(|_, _| n += 1);
            *nvb -= n;
            vlbs[c].clear();
            vubs[c].clear();
            return;
        }
        let mut del: Vec<i32> = Vec::new();
        vubs[c].for_each_mut(|&vubcol, vub| {
            let (redundant, _) = Implications::cleanup_vub(&g, feastol, epsilon, col, vubcol, vub, ub, true);
            if redundant {
                del.push(vubcol);
            }
        });
        for vubcol in &del {
            vubs[c].erase(vubcol);
        }
        *nvb -= del.len() as i64;
        del.clear();
        vlbs[c].for_each_mut(|&vlbcol, vlb| {
            let (redundant, _) = Implications::cleanup_vlb(&g, feastol, epsilon, col, vlbcol, vlb, lb, true);
            if redundant {
                del.push(vlbcol);
            }
        });
        for vlbcol in &del {
            vlbs[c].erase(vlbcol);
        }
        *nvb -= del.len() as i64;
    }

    /// separateImpliedBounds; `dom` the domain passed in (the global one)
    pub fn separate_implied_bounds(&mut self, dom: &CDom, fracints: &[(i32, f64)], sol: &[f64], feastol: f64, thread_safe: bool) {
        let imp = self.imp;
        let mut numboundchgs = 0;
        if !cb!(imp, clique_is_full) && !thread_safe {
            let nq = cb!(imp, clique_num_queries);
            // SAFETY: the clique table's counter
            let old_num_queries = unsafe { *nq };
            let old_num_entries = cb!(imp, clique_num_entries);
            for &(col, _) in fracints {
                if dom.lower(col) != 0.0
                    || dom.upper(col) != 1.0
                    || (self.t().probed_before(col, false) && self.t().probed_before(col, true))
                {
                    continue;
                }
                cb!(imp, probing_clock, true);
                let probing_result = self.run_probing(col, &mut numboundchgs);
                cb!(imp, probing_clock, false);
                if probing_result && dom.infeasible() {
                    return;
                }
                if cb!(imp, clique_is_full) {
                    break;
                }
            }
            let num_new_entries = cb!(imp, clique_num_entries) - old_num_entries;
            self.t().next_cleanup_call -= num_new_entries.max(0);
            if self.t().next_cleanup_call < 0 {
                if !cb!(imp, parallel_lock_active) {
                    // the merging needs the fixings (e.g. of the probing)
                    // processed
                    cb!(imp, clique_cleanup_fixed);
                    if dom.infeasible() {
                        return;
                    }
                    cb!(imp, run_clique_merging);
                }
                self.t().next_cleanup_call =
                    cb!(imp, num_clique_entries_after_first_presolve).min(cb!(imp, clique_num_entries));
            }
            if !cb!(imp, parallel_lock_active) {
                // SAFETY: as above
                unsafe { *nq = old_num_queries };
            }
        }

        // lhs coefficient of implcol, coefficient of the binary column, rhs
        let try_add_cut = |implcol: i32, col: i32, a: f64, b: f64, rhs: f64| {
            let viol = sol[implcol as usize].mul_add_c(a, sol[col as usize] * b) - rhs;
            if viol > feastol {
                let (mut inds, mut vals) = ([implcol, col], [a, b]);
                cb!(imp, add_cut, inds.as_mut_ptr(), vals.as_mut_ptr(), 2, rhs, dom.is_integral(implcol), false);
            }
        };
        let t = self.t();
        for &(col, _) in fracints {
            if dom.lower(col) != 0.0 || dom.upper(col) != 1.0 {
                continue;
            }
            for val in [false, true] {
                t.implications[impl_idx(col, val)].for_each(|&c, implic| {
                    let (glb, gub) = (dom.lower(c), dom.upper(c));
                    // (a coefficient too small keeps the cut valid)
                    let less = |a: f64, b: f64| if (a - b).is_finite() { coef(CDouble::from(a) - b) } else { a - b };
                    if implic.ub + feastol < gub {
                        if val {
                            try_add_cut(c, col, 1.0, less(gub, implic.ub), gub);
                        } else {
                            try_add_cut(c, col, 1.0, less(implic.ub, gub), implic.ub);
                        }
                    }
                    if implic.lb - feastol > glb {
                        if val {
                            try_add_cut(c, col, -1.0, less(implic.lb, glb), -glb);
                        } else {
                            try_add_cut(c, col, -1.0, less(glb, implic.lb), -implic.lb);
                        }
                    }
                });
            }
        }
    }
}

#[test]
fn var_bound_of_a_column_without_bound() {
    // x <= 5 if the binary is 0, and unbounded otherwise
    let mut vub = VarBound { coef: INF, constant: 5.0, origin: -1 };
    assert_eq!((vub.min_value(), vub.max_value()), (5.0, INF));
    assert!(!Implications::tighten_vub(&mut vub, INF, 1e-6, 1e-9));
    assert!(Implications::tighten_vub(&mut vub, 8.0, 1e-6, 1e-9));
    assert_eq!((vub.coef, vub.constant), (3.0, 5.0));
    let mut vlb = VarBound { coef: -INF, constant: 5.0, origin: -1 };
    assert!(!Implications::tighten_vlb(&mut vlb, -INF, 1e-6, 1e-9));
    assert!(Implications::tighten_vlb(&mut vlb, 1.0, 1e-6, 1e-9));
    assert_eq!((vlb.coef, vlb.constant), (-4.0, 5.0));
}
