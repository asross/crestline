//! Sub-MIPs of the heuristics beside the search, each on a thread of its
//! own (from three threads on): the root reduced cost heuristic's beside
//! RENS, and those of RENS and RINS in the tree. There a round of the
//! parallel search waited for them, and the other workers with it.

use super::fns::run;
use super::solver::MipSolver;
use super::tables::PscostInit;
use super::worker::WorkerS;
use super::{Prof, P};
use crate::lp_data::lp::Lp;
use crate::lp_data::lp_run::Basis;
use crate::lp_data::opts::{OptValue, Opts};
use crate::lp_data::Log;
use crate::mip::glue::{SubMipResult, SubMipSpec};
use std::sync::atomic::{AtomicI32, Ordering::SeqCst};
use std::sync::Arc;
use std::thread::JoinHandle;

/// What a sub-MIP is made of: copies, but for the tables of cliques and
/// implications it starts from
pub struct SubMip {
    opts: Opts,
    model: Lp,
    basis: Basis,
    pscost: PscostInit,
    start: Option<(Vec<f64>, Vec<f64>)>,
}

impl SubMip {
    /// The sub-MIP of the spec for a worker
    ///
    /// # Safety
    /// the spec's LP relaxation and arrays live
    pub unsafe fn new(ms: &MipSolver, worker: &WorkerS, spec: &SubMipSpec) -> SubMip {
        // the LP relaxation's model and basis, or the MIP's
        let (mut model, basis) = if spec.lp.is_null() {
            (ms.model().clone(), ms.d().firstrootbasis.clone())
        } else {
            let l = super::fns::lpr(spec.lp);
            (l.get_lp_copy(), l.get_lp_basis())
        };
        let n = model.num_col;
        model.col_lower = crate::ffi::sl(spec.col_lower, n).to_vec();
        model.col_upper = crate::ffi::sl(spec.col_upper, n).to_vec();
        model.integrality = ms.model().integrality.clone();
        model.offset = 0.0;
        let mut o: Opts = ms.opts.clone();
        o.mip_max_leaves = spec.mip_max_leaves;
        o.output_flag = spec.output_flag;
        o.mip_max_nodes = spec.mip_max_nodes;
        o.mip_max_stall_nodes = spec.mip_max_stall_nodes;
        o.mip_pscost_minreliable = spec.mip_pscost_minreliable;
        o.time_limit = spec.time_limit;
        o.objective_bound = spec.objective_bound;
        if !spec.mip_abs_gap.is_nan() {
            o.mip_rel_gap = spec.mip_rel_gap;
            o.mip_abs_gap = spec.mip_abs_gap;
        }
        o.set("presolve", OptValue::Str(if spec.presolve { b"on" } else { b"off" }));
        o.mip_detect_symmetry = spec.mip_detect_symmetry;
        o.mip_heuristic_effort = spec.mip_heuristic_effort;
        if spec.heur_flags >= 0 {
            o.mip_heuristic_run_rins = spec.heur_flags & 1 != 0;
            o.mip_heuristic_run_rens = (spec.heur_flags >> 1) & 1 != 0;
            o.mip_heuristic_run_root_reduced_cost = (spec.heur_flags >> 2) & 1 != 0;
        }
        let start = (!spec.start_cols.is_null()).then(|| {
            (
                crate::ffi::sl(spec.start_cols, ms.num_col()).to_vec(),
                crate::ffi::sl(spec.start_rows, spec.num_start_rows).to_vec(),
            )
        });
        SubMip { opts: o, model, basis, pscost: PscostInit::new(worker.get_pseudocost(), 1), start }
    }

    pub fn output(&self) -> bool {
        self.opts.output_flag
    }

    /// Its solver, for which this has to stay alive (once: it takes the
    /// options and the model)
    pub fn solver(&mut self, host: P, prof: Prof, log: Log, level: i32) -> Box<MipSolver> {
        let (opts, model) = (std::mem::take(&mut self.opts), std::mem::take(&mut self.model));
        let start = self.start.as_ref().map(|(c, r)| (c.as_slice(), r.as_slice()));
        let mut sub = MipSolver::new(host, prof, opts, log, model, Vec::new(), start, true, level);
        // (none before the root LP: Local-MIP's sub-MIP)
        if self.basis.b.valid {
            sub.rootbasis = &self.basis;
        }
        sub.pscostinit = &self.pscost;
        sub
    }
}

/// The result of a sub-MIP that has run
pub fn result(sub: &MipSolver) -> SubMipResult {
    let sc = &sub.d().sc;
    SubMipResult {
        termination_status: sub.termination_status,
        model_status: sub.modelstatus,
        node_count: sub.node_count,
        max_submip_level: sub.max_submip_level,
        total_lp_iterations: sc.total_lp_iterations,
        total_repair_lp: sc.total_repair_lp,
        total_repair_lp_feasible: sc.total_repair_lp_feasible,
        total_repair_lp_iterations: sc.total_repair_lp_iterations,
        has_solution: !sub.solution.is_empty(),
    }
}

/// A sub-MIP beside the search
pub struct Run {
    fixing_rate: f64,
    stop: Arc<AtomicI32>,
    thread: JoinHandle<Sendable<(SubMipResult, Vec<f64>)>>,
}

struct Sendable<T>(T);
// SAFETY: what goes to the thread is used there only (see start), and what
// comes back is read after it has ended
unsafe impl<T> Send for Sendable<T> {}

/// Starts the sub-MIP of the spec. Returns once it has copied the caller's
/// tables, which the search then goes on to change.
///
/// # Safety
/// as SubMip::new; nothing changes the tables during the call
pub unsafe fn start(ms: &MipSolver, worker: &WorkerS, spec: &SubMipSpec, fixing_rate: f64) {
    let d = ms.d();
    let stop = Arc::new(AtomicI32::new(0));
    let (copied, tables) = std::sync::mpsc::channel();
    let own = Sendable((
        SubMip::new(ms, worker, spec),
        (ms.host, ms.terminator, ms.submip_level + 1),
        (&*d.cliquetable as *const _, &*d.implications as *const _, copied),
        Arc::clone(&stop),
    ));
    let thread = std::thread::Builder::new()
        .stack_size(8 << 20)
        .spawn(move || {
            crate::mip::dbgsol::SUB.with(|s| s.set(1));
            let own = own;
            let Sendable((mut sub_mip, (host, terminator, level), (cliques, implications, copied), stop)) = own;
            crate::parallel::initialize_thread(1);
            let mut sub = sub_mip.solver(host, Prof::none(), Log::none(), level);
            sub.terminator = terminator;
            sub.clqtableinit = cliques;
            sub.implicinit = implications;
            sub.tables_copied = Some(copied);
            sub.stop = Arc::as_ptr(&stop);
            run(&mut sub);
            Sendable((result(&sub), std::mem::take(&mut sub.solution)))
        })
        .expect("a sub-MIP's thread");
    // (an error if it ended before it got there)
    let _ = tables.recv();
    d.background.lock().unwrap().push(Run { fixing_rate, stop, thread });
}

/// The fixing rate and result of a run that has ended, or with `wait` of
/// the oldest one
pub fn take(ms: &MipSolver, wait: bool) -> Option<(f64, SubMipResult, Vec<f64>)> {
    let run = {
        let mut runs = ms.d().background.lock().unwrap();
        let k = runs.iter().position(|r| wait || r.thread.is_finished())?;
        runs.remove(k)
    };
    let Sendable((r, solution)) = run.thread.join().expect("a sub-MIP beside the search");
    Some((run.fixing_rate, r, solution))
}

/// Stops them all, without their results
pub fn stop(runs: &std::sync::Mutex<Vec<Run>>) {
    let runs = std::mem::take(&mut *runs.lock().unwrap());
    // (2: the value that interrupts the simplex too)
    runs.iter().for_each(|r| r.stop.store(2, SeqCst));
    for r in runs {
        let _ = r.thread.join();
    }
}
