//! Multiplying a small coefficient error by a large variable value can
//! move the row by more than mip_feasibility_tolerance.
#![cfg(not(feature = "highs_dual_proofs"))]

use std::{fs, process::Command};

#[test]
fn near_integer_rows_preserve_exact_feasible_points() {
    // Each row is tight at (x_max, 0). With a*x + b*y >= a*x_max
    // and 3*a >= b, the objective x + 3*y is at least x_max.
    let cases = [
        // MIP setup rounds the row sides if it considers the coefficients integral.
        ("1.000000000931322574615478515625", 2, ">=", "8192.00000762939453125", 8192),
        ("1.000000000931322574615478515625", 2, "=", "8192.00000762939453125", 8192),
        // An equivalent scaled equality.
        ("2.00000000186264514923095703125", 4, "=", "16384.0000152587890625", 8192),
        // Doubleton substitution and the implied integrality check in presolve.
        ("2.000000000931322574615478515625", 1, "=", "16384.00000762939453125", 8192),
        ("2.0000000004656612873077392578125", 1, "=", "8192.0000019073486328125", 4096),
    ];
    let dir = std::env::temp_dir().join(format!("crest-row-rounding-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    fs::write(dir.join("zero.opts"), "threads = 1\nmip_rel_gap = 0\nmip_abs_gap = 0\n").unwrap();
    for (a, b, sense, rhs, x_max) in cases {
        let lp = format!(
            "Minimize\n obj: x + 3 y\nSubject To\n row: {a} x + {b} y {sense} {rhs}\n\
             Bounds\n 0 <= x <= {x_max}\n 0 <= y <= {x_max}\nGenerals\n x y\nEnd\n"
        );
        fs::write(dir.join("row.lp"), &lp).unwrap();
        for presolve in ["on", "off"] {
            let out = Command::new(env!("CARGO_BIN_EXE_crest"))
                .current_dir(&dir)
                .args(["--options_file", "zero.opts", "--presolve", presolve, "row.lp"])
                .output()
                .unwrap();
            let log = String::from_utf8(out.stdout).unwrap();
            assert!(out.status.success(), "{lp}presolve={presolve}\n{log}");
            assert!(log.contains("  Status            Optimal"), "{lp}presolve={presolve}\n{log}");
            for field in ["  Primal bound", "  Dual bound"] {
                let value = log.lines().find_map(|l| l.strip_prefix(field)).unwrap().trim();
                assert_eq!(value.parse::<f64>().unwrap(), x_max as f64, "{lp}presolve={presolve}\n{log}");
            }
        }
    }
    fs::remove_dir_all(&dir).unwrap();
}
