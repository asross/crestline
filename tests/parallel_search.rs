//! The parallel tree search finds what the one on a single thread finds.
use std::{fmt::Write, fs, process::Command};

/// A knapsack model with five rows, costs close to the weights
fn knapsacks(n: usize) -> String {
    let mut seed = 7u32;
    let mut rand = || {
        seed = seed.wrapping_mul(1_103_515_245).wrapping_add(12345);
        (seed >> 16) % 100
    };
    let a: Vec<Vec<u32>> = (0..5).map(|_| (0..n).map(|_| 10 + rand()).collect()).collect();
    let row = |c: &dyn Fn(usize) -> u32| (0..n).fold(String::new(), |mut s, j| {
        write!(s, " + {} x{j}", c(j)).unwrap();
        s
    });
    let cost = row(&|j| a.iter().map(|r| r[j]).sum::<u32>() / 5 + 10);
    let mut lp = format!("Maximize\n obj:{cost}\nSubject To\n");
    for (i, r) in a.iter().enumerate() {
        writeln!(lp, " r{i}:{} <= {}", row(&|j| r[j]), r.iter().sum::<u32>() / 2).unwrap();
    }
    lp + "Binaries\n" + &(0..n).map(|j| format!(" x{j}")).collect::<String>() + "\nEnd\n"
}

#[test]
fn threads_agree() {
    let dir = std::env::temp_dir().join(format!("crest-parallel-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    fs::write(dir.join("m.lp"), knapsacks(35)).unwrap();
    // one thread, four, and four with HiGHS's rounds
    let [one, four, highs] = ["threads = 1", "threads = 4", "threads = 4\nmip_deterministic = true"].map(|threads| {
        fs::write(dir.join("opts"), format!("{threads}\nmip_rel_gap = 0\nmip_abs_gap = 0.5\n")).unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_crest")).current_dir(&dir).args(["--options_file", "opts", "m.lp"]).output().unwrap();
        let log = String::from_utf8(out.stdout).unwrap();
        assert!(log.contains("  Status            Optimal"), "{threads}\n{log}");
        let field = |f| log.lines().find_map(|l| l.strip_prefix(f)).unwrap().split_whitespace().next().unwrap().to_string();
        // the search only becomes parallel after some nodes
        assert!(field("  Nodes").parse::<i64>().unwrap() > 500, "{threads}\n{log}");
        field("  Primal bound")
    });
    fs::remove_dir_all(&dir).unwrap();
    assert_eq!((&one, &one), (&four, &highs));
}
