//! Models that HiGHS 1.15.1 gets wrong, with the right answers
//! (docs/changes-from-highs.md, section 2). In tests/data/highs-reports,
//! NUMBER is from https://github.com/ERGO-Code/HiGHS/issues/NUMBER;
//! large-int-bounds.lp and klein1.mps (which HiGHS gets right) are from
//! HiGHS's own tests. The feature highs_dual_proofs keeps 1.15.1's answers.
#![cfg(not(feature = "highs_dual_proofs"))]

use std::process::Command;

/// No solution
const NONE: f64 = f64::INFINITY;

/// (model, presolve, optimum, seeds: some fail at a few of them only)
const MODELS: [(&str, &str, f64, u32); 29] = [
    ("2300.mps", "on", 4.07e-4, 1),
    ("2894.mps", "on", 23.633278882, 1),
    ("2894.mps", "off", 23.633278882, 1),
    ("3170.mps", "off", -21446579.3647, 10),
    ("3262.mps", "off", 0.0, 1),
    ("3273.lp", "off", 12.0, 1),
    ("3274.lp", "on", 0.0, 1),
    ("3387.mps", "off", 1.0, 1),
    ("3389.mps", "on", 0.01, 1),
    ("3433.mps", "on", 19.0, 20),
    // (right in 1.15.1 too: only another presolve leads to the bug)
    ("3451.mps", "on", -135.865250363, 5),
    ("3478-1.lp", "on", -2085.42369217, 1),
    ("3478-2.lp", "on", -6254.734457, 1),
    ("3478-2.lp", "off", -6254.734457, 1),
    ("3487.mps", "on", 0.0, 1),
    ("3512-1.lp", "on", -33.0, 1),
    ("3512-2.lp", "on", -24.0, 1),
    ("3618.lp", "on", 1.0, 1),
    ("3633.mps", "on", 22.5, 1),
    ("3694-1.mps", "on", -741.421875, 20),
    ("3694-2.lp", "off", -62498.55, 10),
    ("3740-1.mps", "on", 0.0, 20),
    ("3740-2.mps", "on", 0.0, 20),
    // (right in 1.15.1 too: only another start of the QP leads to the bug)
    ("3835.mps", "on", 49.9999, 1),
    ("3866.lp", "on", 128.125, 1),
    ("klein1.mps", "on", NONE, 5),
    ("klein1.mps", "off", NONE, 5),
    ("large-int-bounds.lp", "on", 9.0, 5),
    ("large-int-bounds.lp", "off", 9.0, 5),
];

#[test]
fn models_from_highs_reports() {
    let dir = std::env::temp_dir().join(format!("crest-highs-reports-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let data = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/highs-reports/");
    let mut wrong = Vec::new();
    for (model, presolve, optimum, seeds) in MODELS {
        for seed in 0..seeds {
            let opts = dir.join("opts");
            std::fs::write(&opts, format!("presolve = {presolve}\nrandom_seed = {seed}\nthreads = 1\n")).unwrap();
            let out = Command::new(env!("CARGO_BIN_EXE_crest"))
                .current_dir(&dir)
                .args(["--options_file", opts.to_str().unwrap(), &format!("{data}{model}")])
                .output()
                .unwrap();
            let log = String::from_utf8_lossy(&out.stdout);
            let field = |names: [&str; 2]| {
                let l = log.lines().find(|l| names.iter().any(|n| l.trim_start().starts_with(n)));
                l.and_then(|l| l.split_whitespace().last()).unwrap_or("").to_string()
            };
            let status = field(["Status ", "Model status "]);
            let value: f64 = field(["Primal bound ", "Objective value "]).parse().unwrap_or(f64::NAN);
            let feasible = !log.contains("Solution status   infeasible");
            // the default gap, 1e-4
            let tol = if optimum.abs() < 1e-2 && optimum != 0.0 { 1e-6 } else { 1.01e-4 * optimum.abs().max(1.0) };
            let right = if optimum == NONE {
                status == "Infeasible"
            } else {
                status == "Optimal" && feasible && (value - optimum).abs() <= tol
            };
            if !right {
                wrong.push(format!("{model}, presolve {presolve}, seed {seed}: {status} {value}, not {optimum}"));
            }
        }
    }
    std::fs::remove_dir_all(&dir).ok();
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
