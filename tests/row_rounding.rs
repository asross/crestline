//! Multiplying a small coefficient error by a large variable value can
//! move the row by more than mip_feasibility_tolerance, and dividing a
//! row's last digit by a tiny coefficient can move a bound by more than it.
#![cfg(not(feature = "highs_dual_proofs"))]

use std::{fs, process::Command};

/// Solves the model without gaps, with and without presolve
fn check(name: &str, lp: &str, optimum: f64) {
    let dir = std::env::temp_dir().join(format!("crest-row-rounding-{name}-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    fs::write(dir.join("zero.opts"), "threads = 1\nmip_rel_gap = 0\nmip_abs_gap = 0\n").unwrap();
    fs::write(dir.join("row.lp"), lp).unwrap();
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
            let value: f64 = log.lines().find_map(|l| l.strip_prefix(field)).unwrap().trim().parse().unwrap();
            assert!((value - optimum).abs() <= 1e-6, "{lp}presolve={presolve}\n{log}");
        }
    }
    fs::remove_dir_all(&dir).unwrap();
}

/// The only solutions are x = 9, y = 8, z = 1 and x = y = 9. In floating
/// point the rows ask for x >= 9.000005.
#[test]
fn tiny_coefficients_keep_exact_feasible_points() {
    for (name, row, bounds, integers, optimum) in [
        ("three", "51.8 y + 54.9 z = 469.30000009", "\n 0 <= z <= 9", "x y z", 8.0),
        ("two", "51.8 y = 466.20000009", "", "x", 9.0),
    ] {
        let lp = format!(
            "Minimize\n obj: y\nSubject To\n row: 0.00000001 x + {row}\n\
             Bounds\n 0 <= x <= 9\n 0 <= y <= 9{bounds}\nGenerals\n {integers}\nEnd\n"
        );
        check(name, &lp, optimum);
    }
}

/// With z = 1, x = 6 satisfies the row to its last digit, but in floating
/// point it asks for x = 5.99995: what is left of the side once z's big term
/// has moved into it carries that term's rounding error
#[test]
fn sides_carry_the_rounding_of_what_went_into_them() {
    let lp = "Minimize\n obj: 5 z - x\nSubject To\n row: 0.00000042812 x - 11673.027719368 z = -11673.0277167993\n\
              Bounds\n -10 <= x <= 6\nGenerals\n x\nBinaries\n z\nEnd\n";
    check("carry", lp, -1.0);
}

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
    for (a, b, sense, rhs, x_max) in cases {
        let lp = format!(
            "Minimize\n obj: x + 3 y\nSubject To\n row: {a} x + {b} y {sense} {rhs}\n\
             Bounds\n 0 <= x <= {x_max}\n 0 <= y <= {x_max}\nGenerals\n x y\nEnd\n"
        );
        check("near-integer", &lp, x_max as f64);
    }
}
