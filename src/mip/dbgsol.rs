//! TEMPORARY: a known solution, and who excludes it
use std::cell::Cell;
use std::sync::RwLock;
pub static X: RwLock<Vec<f64>> = RwLock::new(Vec::new());
pub static ORIG: RwLock<Vec<f64>> = RwLock::new(Vec::new());
thread_local! { pub static SUB: Cell<i32> = const { Cell::new(0) }; pub static FREE: Cell<i32> = const { Cell::new(0) }; }
pub struct Free; impl Free { pub fn new() -> Free { FREE.with(|f| f.set(f.get() + 1)); Free } } impl Drop for Free { fn drop(&mut self) { FREE.with(|f| f.set(f.get() - 1)); } }
pub fn active(n: usize) -> bool {
    SUB.with(|s| s.get()) == 0 && X.read().unwrap().len() == n && n > 0
}
pub fn inside(lo: &[f64], up: &[f64]) -> bool {
    let x = X.read().unwrap();
    x.len() == lo.len() && (0..x.len()).all(|j| lo[j] <= x[j] + 1e-6 && up[j] >= x[j] - 1e-6)
}
pub fn alarm(what: String) {
    eprintln!("{}", super::lp_relaxation::DBGPROOF.with(|l| l.borrow().clone()));
    eprintln!("CUTGEN {}", super::cuts::cut_generation::DBGCUT.with(|l| l.borrow().clone()));
    eprintln!("ALARM {what}\n{}", std::backtrace::Backtrace::force_capture());
    hist();
    if std::env::var("DBGGO").is_err() { std::process::exit(3); }
}
pub fn change(lo: &[f64], up: &[f64], col: usize, val: f64, upper: bool, kind: i32, index: i32, limit: f64, detail: impl Fn() -> String) {
    if !active(lo.len()) || kind == -1 || (kind == -2 && FREE.with(|f| f.get()) > 0) { return; }
    let xj = X.read().unwrap()[col];
    if (if upper { val < xj - 1e-5 } else { val > xj + 1e-5 }) && inside(lo, up) {
        eprintln!("DETAIL {}", detail());
        alarm(format!("bound change excludes: col {col} x {xj} {} {val} (was [{}, {}]) reason kind {kind} index {index}, cutoff {limit}", if upper { "<=" } else { ">=" }, lo[col], up[col]));
    }
}
pub fn row(ncol: usize, inds: &[i32], vals: &[f64], rhs: f64, what: &str) {
    if !active(ncol) { return; }
    let x = X.read().unwrap();
    {
        let mut e = crate::util::cdouble::CDouble::from(0.0);
        for (&i, &v) in inds.iter().zip(vals) { e += crate::util::cdouble::CDouble::product(v, x[i as usize]); }
        let e = (e - rhs).to_f64();
        let b = if e > 0.0 { (e.log10().floor() as i32 + 31).clamp(1, 40) as usize } else { 0 };
        POOL.lock().unwrap().entry(what.to_string()).or_insert([0; 41])[b] += 1;
        static N: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(0);
        if b > 5 && N.fetch_add(1, std::sync::atomic::Ordering::Relaxed) < 4 {
            eprintln!("BORN {what} error {e:e}, rhs {rhs:?}, (val, x) {:?}\n  {}\n{}", inds.iter().zip(vals).map(|(&i, &v)| (v, x[i as usize])).take(30).collect::<Vec<_>>(),
                super::cuts::cut_generation::DBGCUT.with(|l| l.borrow().chars().take(1500).collect::<String>()), std::backtrace::Backtrace::force_capture());
        }
    }
    let act: f64 = inds.iter().zip(vals).map(|(&i, &v)| v * x[i as usize]).sum();
    let size: f64 = rhs.abs() + inds.iter().zip(vals).map(|(&i, &v)| (v * x[i as usize]).abs()).sum::<f64>();
    let largest = vals.iter().fold(1f64, |m, v| m.max(v.abs()));
    if act > rhs + 2e-6 * largest + 1e-13 * size { drop(x); alarm(format!("{what}: activity {act} > {rhs}, {} entries {:?}", inds.len(), inds.iter().zip(vals).take(40).collect::<Vec<_>>())); }
}
/// The objective of X in the presolved model, without its offset
pub static XOBJ: RwLock<f64> = RwLock::new(f64::NEG_INFINITY);
/// A solution as good as X: cutoffs may exclude X from now on
pub fn found(obj: f64, source: i32) -> bool {
    let as_good = obj <= *XOBJ.read().unwrap() + 0.5;
    if as_good && std::env::var_os("DBGREJECT").is_some() && !X.read().unwrap().is_empty() {
        use super::glue::source as src;
        if [super::mip_data::src::EVALUATE_NODE, src::BRANCHING, src::SOLVE_LP].contains(&source) {
            hist();
            println!("REACHED: the tree found a solution as good as x, source {source}");
            std::process::exit(0);
        }
        return true;
    }
    if as_good { X.write().unwrap().clear(); }
    false
}

/// How many cuts exclude x, by the power of ten of the error (the first number: none)
pub fn hist() {
    for (w, h) in POOL.lock().unwrap().iter() {
        println!("ROW ERRORS {w}: valid {}, {}", h[0], h.iter().enumerate().skip(1).filter(|(_, &n)| n > 0).map(|(i, n)| format!("1e{}: {n}", i as i32 - 31)).collect::<Vec<_>>().join(", "));
    }
    let h: Vec<u32> = super::cuts::cut_generation::DBGHIST.iter().map(|c| c.load(std::sync::atomic::Ordering::Relaxed)).collect();
    println!("CUT ERRORS: valid {}, {}", h[0], h.iter().enumerate().skip(1).filter(|(_, &n)| n > 0).map(|(i, n)| format!("1e{}: {n}", i as i32 - 31)).collect::<Vec<_>>().join(", "));
}

static POOL: std::sync::Mutex<std::collections::BTreeMap<String, [u32; 41]>> = std::sync::Mutex::new(std::collections::BTreeMap::new());
