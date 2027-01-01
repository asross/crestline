//! HighsCutGeneration (highs/mip/HighsCutGeneration.cpp): cuts from single
//! row relaxations by lifted cover inequalities and the complemented MIR
//! heuristic, and their postprocessing. Step for step as the C++,
//! including where clang fuses `a + b * c`; only the search for the best MIR
//! cut first rejects in lanes, with the same result.

use crate::mip::domain::{at_least, at_most, coef, product, range, side, HIGHS_1_15};
use crate::util::fma::ClangFma;
use super::integers::{frexp, integral_scale, is_integral, ldexp, nearest_integer};
use super::round::{MinCpp, SepaRound, K_HIGHS_INF};
use super::sort::{partial_sort, partition, pdqsort, pdqsort_branchless, upper_bound};
use crate::util::cdouble::CDouble;
use crate::util::hash::pair_hash;
use crate::util::random::HighsRandom;
use std::array::from_fn;

const K_HIGHS_TINY: f64 = 1e-14;
/// The range of the right-hand side's fraction in a MIR cut
const F0MIN: f64 = 0.005;
const F0MAX: f64 = 0.995;

/// Variables that the MIR search evaluates side by side
const LANES: usize = 4;
type Lanes = [f64; LANES];

/// Integral variables of the MIR search, in lanes (the last ones may be
/// zeros)
#[derive(Clone, Copy, Default)]
struct Block {
    val: Lanes,
    solval: Lanes,
    /// 1 if the variable counts for the norm, 0 if not (see
    /// update_violation_and_norm): val says which, since the coefficient in
    /// the cut has its sign or is zero
    counts: Lanes,
}

/// What cut generation needs from the MIP solver.
pub trait CutEnv {
    /// lpRelaxation.isColIntegral (a column or a row slack)
    fn is_integral(&self, idx: usize) -> bool;
    /// the global domain's bounds of a column
    fn glb(&self, col: usize) -> f64;
    fn gub(&self, col: usize) -> f64;
    /// the LP solution value of a column
    fn sol(&self, col: usize) -> f64;
    /// lpRelaxation.numCols()
    fn num_lp_cols(&self) -> usize;
    /// HighsCutPool::addCut
    fn add_cut(&mut self, inds: &mut [i32], vals: &mut [f64], rhs: f64, integral: bool, conflict: bool) -> i32;
    /// nodequeue.numNodesDown/Up
    fn num_nodes_down(&self, col: i32) -> i64;
    fn num_nodes_up(&self, col: i32) -> i64;
}

impl CutEnv for SepaRound {
    #[inline]
    fn is_integral(&self, idx: usize) -> bool {
        self.cols[idx].integral
    }
    #[inline]
    fn glb(&self, col: usize) -> f64 {
        self.col_lower.at(col)
    }
    #[inline]
    fn gub(&self, col: usize) -> f64 {
        self.col_upper.at(col)
    }
    #[inline]
    fn sol(&self, col: usize) -> f64 {
        self.col_value.get()[col]
    }
    fn num_lp_cols(&self) -> usize {
        self.num_col
    }
    fn add_cut(&mut self, inds: &mut [i32], vals: &mut [f64], rhs: f64, integral: bool, conflict: bool) -> i32 {
        SepaRound::add_cut(self, inds, vals, rhs, integral, conflict)
    }
    fn num_nodes_down(&self, col: i32) -> i64 {
        // SAFETY: a C++ query
        unsafe { (self.host.num_nodes_down)(self.host.ctx, col) }
    }
    fn num_nodes_up(&self, col: i32) -> i64 {
        // SAFETY: a C++ query
        unsafe { (self.host.num_nodes_up)(self.host.ctx, col) }
    }
}

/// HighsHashHelpers::hash(std::pair<HighsInt, HighsInt>)
#[inline]
fn hash_pair(a: i32, b: i32) -> u64 {
    let (a, b) = (a as u32, b as u32);
    pair_hash::<1>(a, b) ^ (pair_hash::<0>(a, b) >> 32)
}

/// fast_floor of HighsCutGeneration.cpp
#[inline]
fn fast_floor(x: f64) -> f64 {
    let t = x as i64;
    (t - ((x < t as f64) as i64)) as f64
}

pub struct CutGeneration {
    pub randgen: HighsRandom,
    cover: Vec<usize>,
    coverweight: CDouble,
    lambda: CDouble,
    pub upper: Vec<f64>,
    pub solval: Vec<f64>,
    complementation: Vec<u8>,
    isintegral: Vec<u8>,
    feastol: f64,
    epsilon: f64,

    /// the row being worked on (the caller's vectors, swapped in)
    inds: Vec<i32>,
    vals: Vec<f64>,
    rhs: CDouble,
    integral_support: bool,
    integral_coefficients: bool,
    rowlen: usize,
    initial_scale: f64,

    /// the integral variables that a MIR cut's efficacy depends on
    integerinds: Vec<usize>,
    blocks: Vec<Block>,
    /// at least their sums of |solval| and |val * solval|, to bound rounding
    /// errors
    abs_sums: [f64; 2],
    deltas: Vec<f64>,

    tmp_vals: Vec<f64>,
    tmp_inds: Vec<i32>,
    tmp_complementation: Vec<u8>,
    tmp_solval: Vec<f64>,

    // work space of the lifting functions
    s: Vec<f64>,
    coverflag: Vec<i8>,
    ca: Vec<CDouble>,
    cu: Vec<CDouble>,
    cm: Vec<CDouble>,
    cancel_nzs: Vec<usize>,
}

impl Default for CutGeneration {
    fn default() -> Self {
        CutGeneration {
            randgen: HighsRandom::from_state(1),
            cover: Vec::new(),
            coverweight: CDouble::default(),
            lambda: CDouble::default(),
            upper: Vec::new(),
            solval: Vec::new(),
            complementation: Vec::new(),
            isintegral: Vec::new(),
            feastol: 0.0,
            epsilon: 0.0,
            inds: Vec::new(),
            vals: Vec::new(),
            rhs: CDouble::default(),
            integral_support: false,
            integral_coefficients: false,
            rowlen: 0,
            initial_scale: 0.0,
            integerinds: Vec::new(),
            blocks: Vec::new(),
            abs_sums: [0.0; 2],
            deltas: Vec::new(),
            tmp_vals: Vec::new(),
            tmp_inds: Vec::new(),
            tmp_complementation: Vec::new(),
            tmp_solval: Vec::new(),
            s: Vec::new(),
            coverflag: Vec::new(),
            ca: Vec::new(),
            cu: Vec::new(),
            cm: Vec::new(),
            cancel_nzs: Vec::new(),
        }
    }
}

impl CutGeneration {
    pub fn new(seed: u32, feastol: f64, epsilon: f64) -> Self {
        CutGeneration { randgen: HighsRandom::new(seed), feastol, epsilon, ..Default::default() }
    }

    /// A new cut generator with the C++ constructor's seed:
    /// random_seed + numLpIterations + cutpool.getNumCuts()
    pub fn reset(&mut self, seed: u32, feastol: f64, epsilon: f64) {
        self.randgen = HighsRandom::new(seed);
        self.feastol = feastol;
        self.epsilon = epsilon;
    }

    fn determine_cover<E: CutEnv>(&mut self, env: &E, lp_sol: bool) -> bool {
        let feastol = self.feastol;
        if self.rhs <= 10.0 * feastol {
            return false;
        }
        let mut cover = std::mem::take(&mut self.cover);
        cover.clear();
        cover.reserve(self.rowlen);
        for j in 0..self.rowlen {
            if self.isintegral[j] == 0 {
                continue;
            }
            if lp_sol && self.solval[j] <= feastol {
                continue;
            }
            cover.push(j);
        }
        let max_cover_size = cover.len();
        let mut coversize = 0;
        let r = self.randgen.integer();
        self.coverweight = CDouble::from(0.0);
        let (vals, upper, solval, inds) = (&self.vals, &self.upper, &self.solval, &self.inds);
        if lp_sol {
            coversize = partition(&mut cover, |&j| solval[j] >= upper[j] - feastol);
            for &j in &cover[..coversize] {
                self.coverweight += product(vals[j], upper[j]);
            }
            pdqsort(&mut cover[coversize..max_cover_size], |&i, &j| {
                if upper[i] < 1.5 && upper[j] > 1.5 {
                    return true;
                }
                if upper[i] > 1.5 && upper[j] < 1.5 {
                    return false;
                }
                let contribution_a = solval[i] * vals[i];
                let contribution_b = solval[j] * vals[j];
                if contribution_a > contribution_b + feastol {
                    return true;
                }
                if contribution_a < contribution_b - feastol {
                    return false;
                }
                if (vals[i] - vals[j]).abs() <= feastol {
                    return hash_pair(inds[i], r) > hash_pair(inds[j], r);
                }
                vals[i] > vals[j]
            });
        } else {
            let comp = &self.complementation;
            pdqsort(&mut cover[coversize..max_cover_size], |&i, &j| {
                if solval[i] > feastol && solval[j] <= feastol {
                    return true;
                }
                if solval[i] <= feastol && solval[j] > feastol {
                    return false;
                }
                let num_nodes_a =
                    if comp[i] != 0 { env.num_nodes_down(inds[i]) } else { env.num_nodes_up(inds[i]) };
                let num_nodes_b =
                    if comp[j] != 0 { env.num_nodes_down(inds[j]) } else { env.num_nodes_up(inds[j]) };
                if num_nodes_a > num_nodes_b {
                    return true;
                }
                if num_nodes_a < num_nodes_b {
                    return false;
                }
                hash_pair(inds[i], r) > hash_pair(inds[j], r)
            });
        }

        let minlambda = (10.0 * feastol).max_cpp(feastol * self.rhs.to_f64().abs());
        while coversize != max_cover_size {
            let lambda = (self.coverweight - self.rhs).to_f64();
            if lambda > minlambda {
                break;
            }
            let j = cover[coversize];
            self.coverweight += product(vals[j], upper[j]);
            coversize += 1;
        }
        if coversize == 0 {
            self.cover = cover;
            return false;
        }
        self.coverweight.renormalize();
        self.lambda = self.coverweight - self.rhs;
        if self.lambda <= minlambda {
            self.cover = cover;
            return false;
        }
        cover.truncate(coversize);
        self.cover = cover;
        true
    }

    fn separate_lifted_knapsack_cover(&mut self) {
        let feastol = self.feastol;
        let epsilon = self.epsilon;
        let coversize = self.cover.len();
        let rowlen = self.rowlen;
        self.s.clear();
        self.s.resize(coversize, 0.0);
        self.coverflag.clear();
        self.coverflag.resize(rowlen, 0);
        let vals = &mut self.vals;
        let cover = &mut self.cover;
        pdqsort_branchless(cover, |&a, &b| vals[a] > vals[b]);

        let mut abartmp = CDouble::from(vals[cover[0]]);
        let mut sigma = self.lambda;
        for i in 1..coversize {
            let delta = abartmp - vals[cover[i]];
            let kdelta = i as f64 * delta;
            if kdelta.to_f64() < sigma.to_f64() {
                abartmp = CDouble::from(vals[cover[i]]);
                sigma -= kdelta;
            } else {
                abartmp -= sigma * (1.0 / i as f64);
                sigma = CDouble::from(0.0);
                break;
            }
        }
        if sigma.to_f64() > 0.0 {
            abartmp = self.rhs / coversize as f64;
        }
        let abar = abartmp.to_f64();

        let mut sum = CDouble::from(0.0);
        let mut cplussize = 0i32;
        for i in 0..coversize {
            sum += abar.min_cpp(vals[cover[i]]);
            self.s[i] = sum.to_f64();
            if vals[cover[i]] > abar + feastol {
                cplussize += 1;
                self.coverflag[cover[i]] = 1;
            } else {
                self.coverflag[cover[i]] = -1;
            }
        }
        let mut halfintegral = false;
        let s = &self.s;
        let mut g = |z: f64| -> f64 {
            let hfrac = z / abar;
            let mut coef = 0.0;
            let mut h = (hfrac + 0.5).floor() as i32;
            if h != 0 && (hfrac - h as f64).abs() * 1.0f64.max_cpp(abar) <= epsilon && h < cplussize {
                halfintegral = true;
                coef = 0.5;
            }
            h = (h - 1).max(0);
            while (h as usize) < coversize {
                if z <= s[h as usize] + feastol {
                    break;
                }
                h += 1;
            }
            coef + h as f64
        };
        self.rhs = CDouble::from((coversize as i32 - 1) as f64);
        for i in 0..rowlen {
            if vals[i] == 0.0 {
                continue;
            }
            if self.coverflag[i] == -1 {
                vals[i] = 1.0;
            } else {
                vals[i] = g(vals[i]);
            }
        }
        if halfintegral {
            self.rhs *= 2.0;
            for v in &mut vals[..rowlen] {
                *v *= 2.0;
            }
        }
        self.integral_support = true;
        self.integral_coefficients = true;
    }

    fn separate_lifted_mixed_binary_cover(&mut self) -> bool {
        self.integral_support = false;
        self.integral_coefficients = false;
        let coversize = self.cover.len();
        let rowlen = self.rowlen;
        self.s.clear();
        self.s.resize(coversize, 0.0);
        self.coverflag.clear();
        self.coverflag.resize(rowlen, 0);
        if coversize == 0 {
            return false;
        }
        for &c in &self.cover {
            self.coverflag[c] = 1;
        }
        let vals = &mut self.vals;
        let epsilon = self.epsilon;
        pdqsort_branchless(&mut self.cover, |&a, &b| vals[a] > vals[b]);
        let cover = &self.cover;
        let lambda = self.lambda;
        let mut sum = CDouble::from(0.0);
        let mut p = coversize;
        for i in 0..coversize {
            if vals[cover[i]] - lambda <= epsilon {
                p = i;
                break;
            }
            sum += vals[cover[i]];
            self.s[i] = side(sum);
        }
        if p == 0 {
            return false;
        }
        let s = &self.s;
        let phi = |a: f64| -> f64 {
            for i in 0..p {
                if a <= (s[i] - lambda).to_f64() {
                    return coef(i as f64 * lambda);
                }
                if a <= s[i] {
                    return coef((i + 1) as f64 * lambda + (CDouble::from(a) - s[i]));
                }
            }
            coef(p as f64 * lambda + (CDouble::from(a) - s[p - 1]))
        };
        self.rhs = -lambda;
        self.integral_coefficients = false;
        self.integral_support = true;
        for i in 0..rowlen {
            if self.isintegral[i] == 0 {
                if vals[i] < 0.0 {
                    self.integral_support = false;
                } else {
                    vals[i] = 0.0;
                }
                continue;
            }
            if self.coverflag[i] != 0 {
                vals[i] = vals[i].min_cpp(side(lambda));
                self.rhs += vals[i];
            } else {
                vals[i] = phi(vals[i]);
            }
        }
        true
    }

    fn separate_lifted_mixed_integer_cover(&mut self) -> bool {
        self.integral_support = false;
        self.integral_coefficients = false;
        let feastol = self.feastol;
        let epsilon = self.epsilon;
        let rowlen = self.rowlen;
        let coversize = self.cover.len();
        self.coverflag.clear();
        self.coverflag.resize(rowlen, 0);
        for &c in &self.cover {
            self.coverflag[c] = 1;
        }
        {
            let vals = &self.vals;
            pdqsort_branchless(&mut self.cover, |&a, &b| vals[a] > vals[b]);
        }
        let zero = CDouble::from(0.0);
        let (a, u, m) = (&mut self.ca, &mut self.cu, &mut self.cm);
        a.clear();
        a.resize(coversize, zero);
        u.clear();
        u.resize(coversize + 1, zero);
        m.clear();
        m.resize(coversize + 1, zero);
        let mut usum = zero;
        let mut msum = zero;
        let vals = &self.vals;
        let upper = &self.upper;
        let solval = &self.solval;
        let lambda = self.lambda;
        for c in 0..coversize {
            let i = self.cover[c];
            u[c] = usum;
            m[c] = msum;
            a[c] = CDouble::from(vals[i]);
            let ub = upper[i];
            usum += ub;
            msum += ub * a[c];
        }
        u[coversize] = usum;
        m[coversize] = msum;

        let mut lpos: isize = -1;
        let mut bestl_cplusend = 0usize;
        let mut bestl_val = 0.0;
        let mut bestl_at_upper = true;
        for i in 0..coversize {
            let j = self.cover[i];
            let ub = upper[j];
            let at_upper = solval[j] >= ub - feastol;
            if at_upper && !bestl_at_upper {
                continue;
            }
            let mju = ub * vals[j];
            let mu = mju - lambda;
            if mu <= 10.0 * feastol {
                continue;
            }
            if vals[j].abs() < 1000.0 * feastol {
                continue;
            }
            let mudival = (mu / vals[j]).to_f64();
            if is_integral(mudival, feastol) {
                continue;
            }
            let eta = mudival.ceil();
            let ulminusetaplusone = CDouble::from(ub) - eta + 1.0;
            let cplusthreshold = (ulminusetaplusone * vals[j]).to_f64();
            let cplusend = upper_bound(&self.cover, |&i| cplusthreshold > vals[i]);
            let mut mcplus = m[cplusend];
            if i < cplusend {
                mcplus -= mju;
            }
            let jl_val = (mcplus + eta * vals[j]).to_f64();
            if jl_val > bestl_val || (!at_upper && bestl_at_upper) {
                lpos = i as isize;
                bestl_cplusend = cplusend;
                bestl_val = jl_val;
                bestl_at_upper = at_upper;
            }
        }
        if lpos == -1 {
            return false;
        }
        let lpos = lpos as usize;
        let l = self.cover[lpos];
        let al = CDouble::from(vals[l]);
        let upperl = upper[l];
        let mlu = upperl * al;
        let mu = mlu - lambda;

        a.truncate(bestl_cplusend);
        self.cover.truncate(bestl_cplusend);
        u.truncate(bestl_cplusend + 1);
        m.truncate(bestl_cplusend + 1);
        if lpos < bestl_cplusend {
            a.remove(lpos);
            self.cover.remove(lpos);
            u.remove(lpos + 1);
            m.remove(lpos + 1);
            for i in lpos + 1..bestl_cplusend {
                u[i] -= upperl;
                m[i] -= mlu;
            }
        }
        let cplussize = a.len();
        let mudival = (mu / al).to_f64();
        let eta = mudival.ceil();
        let mut r = mu - mudival.floor() * al;
        if r < 0.0 {
            r = CDouble::from(0.0);
        }
        let ulminusetaplusone = CDouble::from(upperl) - eta + 1.0;
        let cplusthreshold = ulminusetaplusone * al;
        let kmin = (eta - upperl - 0.5).floor() as i32;

        let phi_l = |a: f64| -> f64 {
            let mut k = ((a / al.to_f64()) as i64).min(-1);
            while k >= kmin as i64 {
                if at_most(k as f64 * al + r, a) {
                    return coef(a - (k + 1) as f64 * r);
                }
                if at_most(k as f64 * al, a) {
                    return coef(k as f64 * (al - r));
                }
                k -= 1;
            }
            coef(kmin as f64 * (al - r))
        };

        let kmax = (upperl - eta + 0.5).floor() as i64;
        let cover = &self.cover;
        let (a, u, m) = (&*a, &*u, &*m);
        let gamma_l = |z: f64| -> f64 {
            for i in 0..cplussize {
                let upperi = upper[cover[i]] as i32;
                for h in 0..=upperi {
                    let mih = m[i] + h as f64 * a[i];
                    let uih = u[i] + h as f64;
                    let mihplusdeltai = mih + a[i] - cplusthreshold;
                    if at_least(mihplusdeltai, z) {
                        return coef(uih * ulminusetaplusone * (al - r));
                    }
                    let mut k = (((z - mihplusdeltai) / al).to_f64() as i64) - 1;
                    while k <= kmax {
                        if at_least(mihplusdeltai + k as f64 * al + r, z) {
                            return coef((uih * ulminusetaplusone + k as f64) * (al - r));
                        }
                        if at_least(mihplusdeltai + (k + 1) as f64 * al, z) {
                            return coef(
                                (uih * ulminusetaplusone) * (al - r) + z - mih - a[i] + cplusthreshold
                                    - (k + 1) as f64 * r,
                            );
                        }
                        k += 1;
                    }
                }
            }
            let mut p = (((z - m[cplussize]) / al).to_f64() as i64) - 1;
            loop {
                if at_least(m[cplussize] + p as f64 * al + r, z) {
                    return coef((u[cplussize] * ulminusetaplusone + p as f64) * (al - r));
                }
                if at_least(m[cplussize] + (p + 1) as f64 * al, z) {
                    return coef((u[cplussize] * ulminusetaplusone) * (al - r) + z - m[cplussize] - (p + 1) as f64 * r);
                }
                p += 1;
            }
        };

        let mut rhs = (CDouble::from(upperl) - eta) * r - lambda;
        let mut integral_support = true;
        let vals = &mut self.vals;
        for i in 0..rowlen {
            if vals[i] == 0.0 {
                continue;
            }
            if self.isintegral[i] == 0 {
                if vals[i] < 0.0 {
                    integral_support = false;
                } else {
                    vals[i] = 0.0;
                }
                continue;
            }
            if self.coverflag[i] != 0 {
                vals[i] = -phi_l(-vals[i]);
                rhs += product(vals[i], upper[i]);
            } else {
                vals[i] = gamma_l(vals[i]);
            }
        }
        let _ = epsilon;
        self.rhs = rhs;
        self.integral_support = integral_support;
        self.integral_coefficients = false;
        true
    }

    #[inline]
    fn update_violation_and_norm(&self, index: usize, aj: f64, violation: &mut f64, norm: &mut f64) {
        let s = self.solval[index];
        *violation = aj.mul_add_c(s, *violation);
        if aj > 0.0 && s <= self.feastol {
            return;
        }
        if aj < 0.0 && s >= self.upper[index] - self.feastol {
            return;
        }
        *norm = aj.mul_add_c(aj, *norm);
    }

    /// Puts the k-th variable of integerinds into its block
    fn pack_integer(&mut self, k: usize) {
        let i = self.integerinds[k];
        let (val, solval) = (self.vals[i], self.solval[i]);
        let at_bound = if val > 0.0 { solval <= self.feastol } else { solval >= self.upper[i] - self.feastol };
        let (b, l) = (&mut self.blocks[k / LANES], k % LANES);
        b.val[l] = val;
        b.solval[l] = solval;
        b.counts[l] = if at_bound { 0.0 } else { 1.0 };
        self.abs_sums[0] += solval.abs();
        self.abs_sums[1] += (val * solval).abs();
    }

    /// The blocks of integerinds
    fn pack_integers(&mut self) {
        self.blocks.clear();
        self.blocks.resize(self.integerinds.len().div_ceil(LANES), Block::default());
        self.abs_sums = [0.0; 2];
        for k in 0..self.integerinds.len() {
            self.pack_integer(k);
        }
    }

    /// The efficacy of the MIR cut for delta (NaN-free inputs) if it is above
    /// `best`; None as well if f0 or the scale are out of range
    fn better_cmir_efficacy(&self, delta: f64, contcontribution: f64, contsqrnorm: f64, best: f64) -> Option<f64> {
        const MAX_CMIR_SCALE: f64 = 1e6;
        // adding 1.5 * 2^52 rounds to an integer
        const ROUND: f64 = 6755399441055744.0;
        let scale = 1.0 / delta;
        let scalrhs = self.rhs.to_f64() * scale;
        let downrhs = fast_floor(scalrhs);
        let f0 = scalrhs - downrhs;
        if f0 < F0MIN || f0 > F0MAX {
            return None;
        }
        let oneoveroneminusf0 = 1.0 / (1.0 - f0);
        if oneoveroneminusf0 > MAX_CMIR_SCALE {
            return None;
        }
        let contscale = scale * oneoveroneminusf0;
        let mut sqrnorm = contscale * contscale * contsqrnorm;
        let mut viol = contscale.mul_add_c(contcontribution, -downrhs);

        // Few cuts are better. The sums below show that for nearly all the
        // others, with a margin for the rounding errors: they add in another
        // order, and their floor can be one off at an integer, where the
        // coefficient is the same either way
        let (mut lane_viol, mut lane_sqrnorm) = ([0.0; LANES], [0.0; LANES]);
        for b in &self.blocks {
            let scalaj: Lanes = from_fn(|l| b.val[l] * scale);
            let downaj: Lanes = from_fn(|l| scalaj[l] - (0.5 - K_HIGHS_TINY) + ROUND - ROUND);
            let aj: Lanes =
                from_fn(|l| downaj[l] + 0.0f64.max_cpp((scalaj[l] - downaj[l] - f0) * oneoveroneminusf0));
            lane_viol = from_fn(|l| aj[l].mul_add_c(b.solval[l], lane_viol[l]));
            lane_sqrnorm = from_fn(|l| (aj[l] * b.counts[l]).mul_add_c(aj[l], lane_sqrnorm[l]));
        }
        let [abs_sol, abs_act] = self.abs_sums;
        let margin = (1e-11 + 1e-15 * self.integerinds.len() as f64)
            * (downrhs.abs() + viol.abs() + scale * abs_act + abs_sol);
        let max_viol = viol + lane_viol.iter().sum::<f64>() + margin;
        let min_sqrnorm = (sqrnorm + lane_sqrnorm.iter().sum::<f64>()) * (1.0 - 1e-9);
        // (a conflict's lifted cut is kept with a negative efficacy too)
        if best >= 0.0 && (max_viol <= 0.0 || max_viol * max_viol <= best * best * min_sqrnorm) {
            return None;
        }

        for b in &self.blocks {
            for l in 0..LANES {
                let scalaj = b.val[l] * scale;
                let downaj = fast_floor(scalaj + K_HIGHS_TINY);
                let fj = scalaj - downaj;
                let aj = downaj + 0.0f64.max_cpp((fj - f0) * oneoveroneminusf0);
                // updateViolationAndNorm
                viol = aj.mul_add_c(b.solval[l], viol);
                if b.counts[l] != 0.0 {
                    sqrnorm = aj.mul_add_c(aj, sqrnorm);
                }
            }
        }
        let efficacy = viol / sqrnorm.sqrt();
        (efficacy > best).then_some(efficacy)
    }

    fn cmir_cut_generation_heuristic(&mut self, min_efficacy: f64, only_initial_cmir_scale: bool) -> bool {
        let feastol = self.feastol;
        self.integral_support = false;
        self.integral_coefficients = false;
        let mut contcontribution = 0.0;
        let mut contsqrnorm = 0.0;
        self.deltas.clear();
        self.deltas.reserve(self.rowlen + 3);
        self.integerinds.clear();
        self.integerinds.reserve(self.rowlen);
        let mut maxabsdelta = 0.0f64;
        self.complementation.resize(self.rowlen, 0);

        for i in 0..self.rowlen {
            if self.isintegral[i] != 0 {
                if self.upper[i] < 2.0 * self.solval[i] {
                    self.flip_complementation(i);
                }
                // (a variable at zero whose coefficient in the cut is not
                // negative adds nothing to the violation or the norm)
                if self.solval[i] != 0.0 || self.vals[i] < 0.0 {
                    self.integerinds.push(i);
                }
                if only_initial_cmir_scale {
                    continue;
                }
                if self.solval[i] > feastol {
                    let delta = self.vals[i].abs();
                    if delta <= 1e-4 || delta == maxabsdelta {
                        continue;
                    }
                    maxabsdelta = maxabsdelta.max_cpp(delta);
                    self.deltas.push(delta);
                }
            } else {
                let v = self.vals[i];
                self.update_violation_and_norm(i, v, &mut contcontribution, &mut contsqrnorm);
            }
        }

        if contsqrnorm == 0.0 && self.deltas.len() > 1 {
            let int_scale = integral_scale(&self.deltas, feastol, K_HIGHS_TINY);
            if int_scale != 0.0 && int_scale <= 1e4 {
                let scalrhs = self.rhs.to_f64() * int_scale;
                let downrhs = fast_floor(scalrhs);
                let f0 = scalrhs - downrhs;
                if (F0MIN..=F0MAX).contains(&f0) {
                    self.deltas.push(1.0 / int_scale);
                }
            }
        }

        self.deltas.push(1.0f64.min_cpp(self.initial_scale));
        if !only_initial_cmir_scale {
            self.deltas.push(maxabsdelta + 1.0f64.min_cpp(self.initial_scale));
        }
        pdqsort_branchless(&mut self.deltas, |a, b| a < b);
        let mut curdelta = self.deltas[0];
        for i in 1..self.deltas.len() {
            if self.deltas[i] - curdelta <= 10.0 * feastol {
                self.deltas[i] = 0.0;
            } else {
                curdelta = self.deltas[i];
            }
        }
        // (many rows have no scale with f0 in range)
        let rhs = self.rhs.to_f64();
        self.deltas.retain(|&d| {
            let scalrhs = rhs * (1.0 / d);
            d != 0.0 && (F0MIN..=F0MAX).contains(&(scalrhs - fast_floor(scalrhs)))
        });
        if self.deltas.is_empty() {
            return false;
        }
        let mut bestdelta = -1.0;
        let mut bestefficacy = min_efficacy;

        self.pack_integers();
        for &delta in &self.deltas {
            if let Some(efficacy) = self.better_cmir_efficacy(delta, contcontribution, contsqrnorm, bestefficacy) {
                bestdelta = delta;
                bestefficacy = efficacy;
            }
        }
        if bestdelta == -1.0 {
            return false;
        }

        let mut k = 1;
        while !only_initial_cmir_scale && k <= 3 {
            let delta = bestdelta * (1 << k) as f64;
            if let Some(efficacy) = self.better_cmir_efficacy(delta, contcontribution, contsqrnorm, bestefficacy) {
                bestdelta = delta;
                bestefficacy = efficacy;
            }
            k += 1;
        }

        for kk in 0..self.integerinds.len() {
            let k = self.integerinds[kk];
            if self.upper[k] == K_HIGHS_INF {
                continue;
            }
            if self.solval[k] <= feastol {
                continue;
            }
            self.flip_complementation(k);
            self.pack_integer(kk);
            match self.better_cmir_efficacy(bestdelta, contcontribution, contsqrnorm, bestefficacy) {
                Some(efficacy) => bestefficacy = efficacy,
                None => {
                    self.flip_complementation(k);
                    self.pack_integer(kk);
                }
            }
        }

        let scale = 1.0 / CDouble::from(bestdelta);
        let scalrhs = self.rhs * scale;
        let downrhs = scalrhs.to_f64().floor();
        let f0 = scalrhs - downrhs;
        let oneoveroneminusf0 = 1.0 / (1.0 - f0);
        self.rhs = product(downrhs, bestdelta);
        self.integral_support = true;
        self.integral_coefficients = false;
        for j in 0..self.rowlen {
            if self.vals[j] == 0.0 {
                continue;
            }
            if self.isintegral[j] == 0 {
                if self.vals[j] > 0.0 {
                    self.vals[j] = 0.0;
                } else {
                    self.vals[j] = coef(self.vals[j] * oneoveroneminusf0);
                    self.integral_support = false;
                }
            } else {
                let scalaj = scale * self.vals[j];
                // (HiGHS takes what is 1e-14 below an integer for it, which
                // strengthens the cut by 1e-14 times the column's value; the
                // exact coefficient is as good)
                let downaj = if HIGHS_1_15 { (scalaj + K_HIGHS_TINY).to_f64().floor() } else { scalaj.floor().to_f64() };
                let fj = scalaj - downaj;
                let mut aj = CDouble::from(downaj);
                if fj > f0 {
                    aj += (fj - f0) * oneoveroneminusf0;
                }
                self.vals[j] = coef(aj * bestdelta);
            }
        }
        true
    }

    fn scale(&mut self, val: f64) -> f64 {
        let (_, e) = frexp(val);
        let expshift = (-e).min(10);
        self.rhs = CDouble::new(ldexp(self.rhs.hi, expshift), ldexp(self.rhs.lo, expshift));
        for v in &mut self.vals[..self.rowlen] {
            *v = ldexp(*v, expshift);
        }
        ldexp(1.0, expshift)
    }

    /// Removes the zeros of inds/vals in place, from the back
    fn remove_zeros(&mut self) {
        let mut i = self.rowlen;
        while i > 0 {
            i -= 1;
            if self.vals[i] == 0.0 {
                self.rowlen -= 1;
                self.inds[i] = self.inds[self.rowlen];
                self.vals[i] = self.vals[self.rowlen];
            }
        }
    }

    fn postprocess_cut<E: CutEnv>(&mut self, env: &E) -> bool {
        let feastol = self.feastol;
        let epsilon = self.epsilon;
        if self.rhs < 0.0 && self.rhs > -epsilon {
            self.rhs = CDouble::from(0.0);
        }
        if self.integral_support && self.integral_coefficients {
            self.remove_zeros();
            return true;
        }
        let mut max_abs_value = 0.0f64;
        for &v in &self.vals[..self.rowlen] {
            max_abs_value = v.abs().max_cpp(max_abs_value);
        }
        let min_coefficient_value = 100.0 * feastol * max_abs_value.max_cpp(1e-3);
        self.integral_support = true;
        let mut i = self.rowlen;
        while i > 0 {
            i -= 1;
            let v = self.vals[i];
            if v == 0.0 {
                continue;
            }
            if v.abs() <= min_coefficient_value {
                let col = self.inds[i] as usize;
                if v < 0.0 {
                    let ub = env.gub(col);
                    if ub == K_HIGHS_INF {
                        return false;
                    }
                    self.rhs -= product(ub, v);
                } else {
                    let lb = env.glb(col);
                    if lb == -K_HIGHS_INF {
                        return false;
                    }
                    self.rhs -= product(lb, v);
                }
                self.vals[i] = 0.0;
                continue;
            }
            if self.integral_support && !env.is_integral(self.inds[i] as usize) {
                self.integral_support = false;
            }
        }
        self.remove_zeros();
        if self.rowlen == 0 {
            return false;
        }
        if self.integral_support {
            let intscale = integral_scale(&self.vals[..self.rowlen], feastol, epsilon);
            let mut scale_smallest_val_to_one = true;
            if intscale != 0.0 && intscale * 1.0f64.max_cpp(max_abs_value) <= (1u64 << 52) as f64 {
                self.rhs.renormalize();
                self.rhs *= intscale;
                max_abs_value = nearest_integer(max_abs_value * intscale) as f64;
                for i in 0..self.rowlen {
                    let scaleval = intscale * CDouble::from(self.vals[i]);
                    let intval = nearest_integer(scaleval.to_f64()) as f64;
                    let delta = (scaleval - intval).to_f64();
                    self.vals[i] = intval;
                    let col = self.inds[i] as usize;
                    if delta < 0.0 {
                        let ub = env.gub(col);
                        if ub == K_HIGHS_INF {
                            return false;
                        }
                        self.rhs -= product(delta, ub);
                    } else {
                        let lb = env.glb(col);
                        if lb == -K_HIGHS_INF {
                            return false;
                        }
                        self.rhs -= product(delta, lb);
                    }
                }
                let before = self.rhs;
                self.rhs = (self.rhs + feastol).floor();
                {
                    let x = crate::mip::dbgsol::X.read().unwrap();
                    if crate::mip::dbgsol::SUB.with(|s| s.get()) == 0 && !x.is_empty() && self.inds[..self.rowlen].iter().all(|&j| (j as usize) < x.len()) {
                        let act: f64 = self.inds[..self.rowlen].iter().zip(&self.vals).map(|(&j, &v)| v * x[j as usize]).sum();
                        if act > self.rhs.to_f64() + 0.5 {
                            let n = DBGFLOOR.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            if n < 20 {
                                eprintln!("FLOOR WRONG: integral scale {intscale:?}, side before rounding {:?} = {:?} + {:e}, activity at x {act}, off by {:e} before the scaling; largest coefficient {max_abs_value}, {} entries\n  {}",
                                    before.to_f64(), before.to_f64().ceil(), (before - before.to_f64().ceil()).to_f64(), ((CDouble::from(act) - before) / intscale).to_f64(), self.rowlen, DBGCUT.with(|c| c.borrow().chars().take(2500).collect::<String>()));
                            }
                        }
                    }
                }
                if intscale * max_abs_value * feastol < 0.5 {
                    scale_smallest_val_to_one = false;
                    self.integral_coefficients = true;
                }
            }
            if scale_smallest_val_to_one {
                let mut min_abs_value = K_HIGHS_INF;
                for &v in &self.vals[..self.rowlen] {
                    min_abs_value = v.abs().min_cpp(min_abs_value);
                }
                self.scale(min_abs_value - epsilon);
            }
        } else {
            self.scale(max_abs_value - epsilon);
        }
        true
    }

    /// Returns (ok, has_unbounded_ints, has_general_ints, has_continuous)
    fn preprocess_base_inequality<E: CutEnv>(&mut self, env: &E) -> (bool, bool, bool, bool) {
        let feastol = self.feastol;
        let mut has_unbounded_ints = false;
        let mut has_continuous = false;
        let mut has_general_ints = false;
        let mut num_zeros = 0usize;
        let mut maxact = -feastol;
        let mut max_abs_val = 0.0f64;
        for &v in &self.vals[..self.rowlen] {
            max_abs_val = v.abs().max_cpp(max_abs_val);
        }
        self.initial_scale = self.scale(max_abs_val);

        self.isintegral.resize(self.rowlen, 0);
        for i in 0..self.rowlen {
            self.isintegral[i] =
                (env.is_integral(self.inds[i] as usize) && self.vals[i].abs() > 10.0 * feastol) as u8;
            if self.isintegral[i] == 0 {
                if self.upper[i] < 2.0 * self.solval[i] {
                    if self.complementation.is_empty() {
                        self.complementation.resize(self.rowlen, 0);
                    }
                    self.flip_complementation(i);
                }
                if self.vals[i] > 0.0 || self.vals[i].abs() * self.upper[i] <= 10.0 * feastol {
                    if self.vals[i] < 0.0 {
                        if self.upper[i] == K_HIGHS_INF {
                            return (false, has_unbounded_ints, has_general_ints, has_continuous);
                        }
                        self.rhs -= product(self.vals[i], self.upper[i]);
                    }
                    num_zeros += 1;
                    self.vals[i] = 0.0;
                    continue;
                }
                has_continuous = true;
            } else {
                // a term too large for doubles to hold its fraction: no cut;
                // and bounds beyond 32 bits count as none (HiGHS PR #3267)
                if !HIGHS_1_15 && self.upper[i] != K_HIGHS_INF && (self.vals[i] * self.upper[i]).abs() > 1.0 / f64::EPSILON {
                    return (false, has_unbounded_ints, has_general_ints, has_continuous);
                }
                if self.upper[i] == K_HIGHS_INF || (!HIGHS_1_15 && self.upper[i] >= i32::MAX as f64) {
                    has_unbounded_ints = true;
                    has_general_ints = true;
                } else if self.upper[i] != 1.0 {
                    has_general_ints = true;
                }
                if self.vals[i] > 0.0 {
                    maxact = self.vals[i].mul_add_c(self.upper[i], maxact);
                }
            }
        }

        // 100 + 0.15 * numCols, fused by clang
        let max_len = (env.num_lp_cols() as i32 as f64).mul_add_c(0.15, 100.0) as i32 as usize;
        if self.rowlen - num_zeros > max_len {
            let num_cancel = self.rowlen - num_zeros - max_len;
            let mut cancel_nzs = std::mem::take(&mut self.cancel_nzs);
            cancel_nzs.clear();
            for i in 0..self.rowlen {
                let cancel_slack = if self.vals[i] > 0.0 { self.solval[i] } else { self.upper[i] - self.solval[i] };
                if cancel_slack <= feastol {
                    cancel_nzs.push(i);
                }
            }
            if cancel_nzs.len() < num_cancel {
                self.cancel_nzs = cancel_nzs;
                return (false, has_unbounded_ints, has_general_ints, has_continuous);
            }
            if cancel_nzs.len() > num_cancel {
                let vals = &self.vals;
                partial_sort(&mut cancel_nzs, num_cancel, |&a, &b| vals[a].abs() < vals[b].abs());
            }
            for &j in &cancel_nzs[..num_cancel] {
                if self.vals[j] < 0.0 {
                    self.rhs -= product(self.vals[j], self.upper[j]);
                } else {
                    maxact = (-self.vals[j]).mul_add_c(self.upper[j], maxact);
                }
                self.vals[j] = 0.0;
            }
            num_zeros += num_cancel;
            self.cancel_nzs = cancel_nzs;
        }

        if num_zeros != 0 {
            let with_comp = !self.complementation.is_empty();
            let mut i = self.rowlen;
            while i > 0 {
                i -= 1;
                if self.vals[i] == 0.0 {
                    self.rowlen -= 1;
                    let rl = self.rowlen;
                    self.inds[i] = self.inds[rl];
                    self.vals[i] = self.vals[rl];
                    self.upper[i] = self.upper[rl];
                    self.solval[i] = self.solval[rl];
                    self.isintegral[i] = self.isintegral[rl];
                    if with_comp {
                        self.complementation[i] = self.complementation[rl];
                    }
                    num_zeros -= 1;
                    if num_zeros == 0 {
                        break;
                    }
                }
            }
        }
        (maxact > self.rhs.to_f64(), has_unbounded_ints, has_general_ints, has_continuous)
    }

    #[inline]
    fn flip_complementation(&mut self, index: usize) {
        self.complementation[index] = 1 - self.complementation[index];
        self.solval[index] = self.upper[index] - self.solval[index];
        self.rhs -= product(self.upper[index], self.vals[index]);
        self.vals[index] = -self.vals[index];
    }

    fn remove_complementation(&mut self) {
        if self.complementation.is_empty() {
            return;
        }
        for i in 0..self.rowlen {
            if self.complementation[i] != 0 {
                self.flip_complementation(i);
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn try_generate_cut<E: CutEnv>(
        &mut self,
        env: &E,
        has_unbounded_ints: bool,
        has_general_ints: bool,
        has_continuous: bool,
        min_efficacy: f64,
        only_initial_cmir_scale: bool,
        allow_reject_cut: bool,
        lp_sol: bool,
    ) -> bool {
        if has_unbounded_ints {
            return self.cmir_cut_generation_heuristic(min_efficacy, only_initial_cmir_scale);
        }
        self.tmp_vals.clear();
        self.tmp_vals.extend_from_slice(&self.vals[..self.rowlen]);
        self.tmp_inds.clear();
        self.tmp_inds.extend_from_slice(&self.inds[..self.rowlen]);
        self.tmp_complementation.clone_from(&self.complementation);
        self.tmp_solval.clone_from(&self.solval);
        let mut tmp_rhs = self.rhs;

        let mut success = false;
        let mut save_integral_support = false;
        let mut save_integral_coefficients = false;
        if self.determine_cover(env, lp_sol) {
            if !has_continuous && !has_general_ints {
                self.separate_lifted_knapsack_cover();
                success = true;
            } else if has_general_ints {
                success = self.separate_lifted_mixed_integer_cover();
            } else {
                success = self.separate_lifted_mixed_binary_cover();
            }
        }

        let mut min_mir_efficacy = min_efficacy;
        if success {
            save_integral_support = self.integral_support;
            save_integral_coefficients = self.integral_coefficients;
            let mut violation = -self.rhs.to_f64();
            let mut sqrnorm = 0.0;
            for i in 0..self.rowlen {
                let v = self.vals[i];
                self.update_violation_and_norm(i, v, &mut violation, &mut sqrnorm);
            }
            let efficacy = violation / sqrnorm.sqrt();
            if allow_reject_cut && efficacy <= min_efficacy {
                success = false;
                self.rhs = tmp_rhs;
            } else {
                min_mir_efficacy += efficacy;
                std::mem::swap(&mut tmp_rhs, &mut self.rhs);
            }
        }

        // continue on the saved row; the lifted one goes to tmp
        std::mem::swap(&mut self.inds, &mut self.tmp_inds);
        std::mem::swap(&mut self.vals, &mut self.tmp_vals);

        if self.cmir_cut_generation_heuristic(min_mir_efficacy, only_initial_cmir_scale) {
            true
        } else if success {
            self.rhs = tmp_rhs;
            std::mem::swap(&mut self.complementation, &mut self.tmp_complementation);
            std::mem::swap(&mut self.solval, &mut self.tmp_solval);
            std::mem::swap(&mut self.inds, &mut self.tmp_inds);
            std::mem::swap(&mut self.vals, &mut self.tmp_vals);
            self.integral_support = save_integral_support;
            self.integral_coefficients = save_integral_coefficients;
            true
        } else {
            std::mem::swap(&mut self.inds, &mut self.tmp_inds);
            std::mem::swap(&mut self.vals, &mut self.tmp_vals);
            false
        }
    }

    /// HighsDomain::tightenCoefficients on the global domain
    fn tighten_coefficients<E: CutEnv>(&self, env: &E, inds: &[i32], vals: &mut [f64], rhs: &mut f64) {
        let mut maxactivity = CDouble::from(0.0);
        for (&c, &v) in inds.iter().zip(vals.iter()) {
            let c = c as usize;
            if v > 0.0 {
                let ub = env.gub(c);
                if ub == K_HIGHS_INF {
                    return;
                }
                maxactivity += product(ub, v);
            } else {
                let lb = env.glb(c);
                if lb == -K_HIGHS_INF {
                    return;
                }
                maxactivity += product(lb, v);
            }
        }
        let mut maxabscoef = maxactivity - *rhs;
        if maxabscoef > self.feastol {
            if !HIGHS_1_15 {
                maxabscoef = side(maxabscoef).into();
            }
            let mut upper = CDouble::from(*rhs);
            let mut tightened = 0;
            for (i, &c) in inds.iter().enumerate() {
                let c = c as usize;
                if !env.is_integral(c) {
                    continue;
                }
                if vals[i] > maxabscoef.to_f64() {
                    let delta = vals[i] - maxabscoef;
                    upper -= delta * env.gub(c);
                    vals[i] = maxabscoef.to_f64();
                    tightened += 1;
                } else if vals[i] < (-maxabscoef).to_f64() {
                    let delta = -vals[i] - maxabscoef;
                    upper += delta * env.glb(c);
                    vals[i] = -maxabscoef.to_f64();
                    tightened += 1;
                }
            }
            if tightened != 0 {
                *rhs = side(upper);
            }
        }
    }

    /// The violation check, coefficient tightening and addCut that end
    /// generateCut and finalizeAndAddCut
    fn violated_add<E: CutEnv>(&mut self, env: &mut E, inds_: &mut Vec<i32>, vals_: &mut Vec<f64>, rhs_: &mut f64) -> bool {
        *rhs_ = side(self.rhs);
        vals_.truncate(self.rowlen);
        inds_.truncate(self.rowlen);
        let mut violation = CDouble::from(-*rhs_);
        for (&c, &v) in inds_.iter().zip(vals_.iter()) {
            violation += env.sol(c as usize) * v;
        }
        if violation <= 10.0 * self.feastol {
            return false;
        }
        self.tighten_coefficients(env, inds_, vals_, rhs_);
        let integral = self.integral_support && self.integral_coefficients;
        env.add_cut(inds_, vals_, *rhs_, integral, false) != -1
    }

    /// HighsCutGeneration::generateCut
    pub fn generate_cut(
        &mut self,
        round: &mut SepaRound,
        inds_: &mut Vec<i32>,
        vals_: &mut Vec<f64>,
        rhs_: &mut f64,
        only_initial_cmir_scale: bool,
    ) -> bool {
        let mut ints_positive = true;
        {
            let x = crate::mip::dbgsol::X.read().unwrap();
            let o = inds_.iter().zip(vals_.iter()).map(|(&j, &v)| if (j as usize) < x.len() { (v * x[j as usize]).abs() } else { 0.0 }).fold(rhs_.abs(), f64::max);
            DBGORIG.with(|c| c.set(o));
        }
        let traced = crate::mip::dbgsol::active(round.num_col);
        let mut stages = String::new();
        if traced {
            let e = round.dbg_row(inds_, vals_, *rhs_, false);
            stages = format!("aggregated {:e}", e.0);
        }
        if !round.transform(vals_, &mut self.upper, &mut self.solval, inds_, rhs_, &mut ints_positive, false, false) {
            return false;
        }
        if traced {
            let e = round.dbg_row(inds_, vals_, *rhs_, true);
            stages = format!("{stages}, transformed {:e}, lowest {:?}; beyond upper {:?}", e.0, e.1, inds_.iter().enumerate().map(|(k, &j)| ((round.dbg_value(j as usize, true) - self.upper[k]).to_f64(), j)).fold((0.0, -1), |a, b| if b.0 > a.0 { b } else { a }));
        }
        DBGSTAGES.with(|c| *c.borrow_mut() = stages);
        std::mem::swap(&mut self.inds, inds_);
        std::mem::swap(&mut self.vals, vals_);
        let ok = self.generate_cut_transformed(round, rhs_, ints_positive, only_initial_cmir_scale);
        std::mem::swap(&mut self.inds, inds_);
        std::mem::swap(&mut self.vals, vals_);
        if !ok {
            return false;
        }
        self.violated_add(round, inds_, vals_, rhs_)
    }

    fn generate_cut_transformed(
        &mut self,
        round: &mut SepaRound,
        rhs_: &mut f64,
        ints_positive: bool,
        only_initial_cmir_scale: bool,
    ) -> bool {
        self.rowlen = self.inds.len();
        self.rhs = CDouble::from(*rhs_);
        self.complementation.clear();
        if !crate::mip::dbgsol::X.read().unwrap().is_empty() {
            let s = format!("rhs {rhs_:?}, (col, val, upper, lp value) {:?}", (0..self.rowlen).map(|i| (self.inds[i], self.vals[i], self.upper[i], self.solval[i])).collect::<Vec<_>>());
            DBGBASE.with(|c| *c.borrow_mut() = s);
            let b = (0..self.rowlen).map(|i| if self.upper[i].is_finite() { (self.vals[i] * self.upper[i]).abs() } else { self.vals[i].abs() }).fold(rhs_.abs(), f64::max);
            DBGCARRY.with(|c| c.set((b, 0.0)));
        }
        let (ok, has_unbounded_ints, has_general_ints, has_continuous) = self.preprocess_base_inequality(round);
        if !ok {
            return false;
        }
        if !has_unbounded_ints && !ints_positive {
            self.complementation.resize(self.rowlen, 0);
            for i in 0..self.rowlen {
                if self.vals[i] > 0.0 || self.isintegral[i] == 0 {
                    continue;
                }
                self.flip_complementation(i);
            }
        }
        if !self.try_generate_cut(
            round,
            has_unbounded_ints,
            has_general_ints,
            has_continuous,
            10.0 * self.feastol,
            only_initial_cmir_scale,
            true,
            true,
        ) {
            return false;
        }
        self.remove_complementation();
        self.remove_zeros();
        *rhs_ = side(self.rhs);
        {
            let t = (0..self.rowlen).map(|i| { let u = self.upper.get(i).copied().unwrap_or(0.0); if u.is_finite() { (self.vals[i] * u).abs() } else { 0.0 } }).fold(rhs_.abs(), f64::max);
            DBGCARRY.with(|c| { let (b, _) = c.get(); c.set((b, t)) });
        }
        self.vals.truncate(self.rowlen);
        self.inds.truncate(self.rowlen);
        if crate::mip::dbgsol::active(round.num_col) {
            let e = round.dbg_row(&self.inds, &self.vals, *rhs_, true);
            DBGSTAGES.with(|c| c.borrow_mut().push_str(&format!(", cut {:e}", e.0)));
        }
        if !round.untransform(&mut self.vals, &mut self.inds, rhs_, false) {
            return false;
        }
        self.rowlen = self.inds.len();
        self.rhs = CDouble::from(*rhs_);
        {
            let x = crate::mip::dbgsol::X.read().unwrap();
            if crate::mip::dbgsol::SUB.with(|s| s.get()) == 0 && !x.is_empty() && self.inds.iter().all(|&j| (j as usize) < x.len()) {
                let mut act = CDouble::from(0.0);
                for (&j, &v) in self.inds.iter().zip(&self.vals) { act += product(v, x[j as usize]); }
                let s = format!("before postprocessing: activity at x - rhs = {:e}, rhs {:?}, initial scale {:e}, (col, val, x) {:?}\n   base row (transformed): {}",
                    (act - self.rhs).to_f64(), rhs_, self.initial_scale, self.inds.iter().zip(&self.vals).map(|(&j, &v)| (j, v, x[j as usize])).collect::<Vec<_>>(), DBGBASE.with(|b| b.borrow().clone()));
                DBGCUT.with(|c| *c.borrow_mut() = s);
                // the largest violation at x so far, and the largest numbers on the way
                let e = (act - self.rhs).to_f64();
                let here = self.inds.iter().zip(&self.vals).map(|(&j, &v)| (v * x[j as usize]).abs()).fold(rhs_.abs(), f64::max);
                let (base, trans) = DBGCARRY.with(|c| c.get());
                let bucket = if e > 0.0 { (e.log10().floor() as i32 + 31).clamp(1, 40) as usize } else { 0 };
                let n = DBGHIST[bucket].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                if bucket >= 6 && n < 3 { eprintln!("BORNCUT error {e:e} [{}] {}", DBGSTAGES.with(|c| c.borrow().clone()), DBGCUT.with(|c| c.borrow().chars().take(6000).collect::<String>())); }
                if (bucket >= 21 && n < 12) || (bucket > 0 && bucket < 21 && n < 3) { eprintln!("CUTERR {e:.2e}: row terms at x up to {:.2e}, base terms up to {base:.2e}, before untransform {trans:.2e}, final {here:.2e}, rhs {:?}, ratio to the largest {:.1e}", DBGORIG.with(|c| c.get()), rhs_, e / base.max(trans).max(here)); }
            }
        }
        self.postprocess_cut(round)
    }

    /// HighsCutGeneration::finalizeAndAddCut
    pub fn finalize_and_add_cut<E: CutEnv>(
        &mut self,
        env: &mut E,
        inds_: &mut Vec<i32>,
        vals_: &mut Vec<f64>,
        rhs_: &mut f64,
    ) -> bool {
        std::mem::swap(&mut self.inds, inds_);
        std::mem::swap(&mut self.vals, vals_);
        self.complementation.clear();
        self.rowlen = self.inds.len();
        self.rhs = CDouble::from(*rhs_);
        self.integral_support = true;
        self.integral_coefficients = false;
        let mut i = self.rowlen;
        while i > 0 {
            i -= 1;
            if self.vals[i] == 0.0 {
                self.rowlen -= 1;
                self.inds[i] = self.inds[self.rowlen];
                self.vals[i] = self.vals[self.rowlen];
            } else {
                self.integral_support &= env.is_integral(self.inds[i] as usize);
            }
        }
        self.vals.truncate(self.rowlen);
        self.inds.truncate(self.rowlen);
        let ok = self.postprocess_cut(env);
        std::mem::swap(&mut self.inds, inds_);
        std::mem::swap(&mut self.vals, vals_);
        if !ok {
            return false;
        }
        self.violated_add(env, inds_, vals_, rhs_)
    }

    /// HighsCutGeneration::generateConflict: the local domain's bounds
    /// come as (lower, upper) per proof entry
    pub fn generate_conflict<E: CutEnv>(
        &mut self,
        env: &mut E,
        local_bounds: impl Fn(usize) -> (f64, f64),
        proofinds: &mut Vec<i32>,
        proofvals: &mut Vec<f64>,
        proofrhs: &mut f64,
    ) -> bool {
        self.rhs = CDouble::from(*proofrhs);
        std::mem::swap(&mut self.inds, proofinds);
        std::mem::swap(&mut self.vals, proofvals);
        let ok = self.generate_conflict_inner(env, local_bounds);
        std::mem::swap(&mut self.inds, proofinds);
        std::mem::swap(&mut self.vals, proofvals);
        if !ok {
            return false;
        }
        proofvals.truncate(self.rowlen);
        proofinds.truncate(self.rowlen);
        *proofrhs = side(self.rhs);
        let cutintegral = self.integral_support && self.integral_coefficients;
        self.tighten_coefficients(env, proofinds, proofvals, proofrhs);
        env.add_cut(proofinds, proofvals, *proofrhs, cutintegral, true) != -1
    }

    fn generate_conflict_inner<E: CutEnv>(&mut self, env: &mut E, local_bounds: impl Fn(usize) -> (f64, f64)) -> bool {
        self.rowlen = self.inds.len();
        let rowlen = self.rowlen;
        self.complementation.clear();
        self.complementation.resize(rowlen, 0);
        self.upper.resize(rowlen, 0.0);
        self.solval.resize(rowlen, 0.0);
        let mut activity = 0.0f64;
        for i in 0..rowlen {
            let col = self.inds[i] as usize;
            let (glb, gub) = (env.glb(col), env.gub(col));
            let (llb, lub) = local_bounds(col);
            self.upper[i] = range(glb, gub);
            self.solval[i] = if self.vals[i] < 0.0 { gub.min_cpp(lub) } else { glb.max_cpp(llb) };
            if self.vals[i] < 0.0 && gub != K_HIGHS_INF {
                self.rhs -= product(gub, self.vals[i]);
                self.vals[i] = -self.vals[i];
                self.complementation[i] = 1;
                self.solval[i] = gub - self.solval[i];
            } else {
                self.rhs -= product(glb, self.vals[i]);
                self.complementation[i] = 0;
                self.solval[i] -= glb;
            }
            activity = self.solval[i].mul_add_c(self.vals[i], activity);
        }
        if activity > self.rhs.to_f64() {
            let sol_scale = self.rhs.to_f64() / activity;
            for s in &mut self.solval[..rowlen] {
                *s *= sol_scale;
            }
        }
        let (ok, has_unbounded_ints, has_general_ints, has_continuous) = self.preprocess_base_inequality(env);
        if !ok {
            return false;
        }
        if !self.try_generate_cut(
            env,
            has_unbounded_ints,
            has_general_ints,
            has_continuous,
            self.feastol,
            false,
            false,
            false,
        ) {
            return false;
        }
        if !self.complementation.is_empty() {
            for i in 0..self.rowlen {
                let col = self.inds[i] as usize;
                if self.complementation[i] != 0 {
                    self.rhs -= product(env.gub(col), self.vals[i]);
                    self.vals[i] = -self.vals[i];
                } else {
                    self.rhs += product(env.glb(col), self.vals[i]);
                }
            }
        }
        self.postprocess_cut(env)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The efficacy of the MIR cut, summed over all variables one by one
    fn efficacy(g: &CutGeneration, delta: f64, cont: f64, contsqr: f64) -> Option<f64> {
        let scale = 1.0 / delta;
        let scalrhs = g.rhs.to_f64() * scale;
        let f0 = scalrhs - scalrhs.floor();
        if !(F0MIN..=F0MAX).contains(&f0) {
            return None;
        }
        let one = 1.0 / (1.0 - f0);
        let mut viol = (scale * one).mul_add_c(cont, -scalrhs.floor());
        let mut sqrnorm = scale * one * (scale * one) * contsqr;
        for i in 0..g.vals.len() {
            let scalaj = g.vals[i] * scale;
            let downaj = (scalaj + K_HIGHS_TINY).floor();
            let aj = downaj + 0.0f64.max_cpp((scalaj - downaj - f0) * one);
            g.update_violation_and_norm(i, aj, &mut viol, &mut sqrnorm);
        }
        Some(viol / sqrnorm.sqrt())
    }

    /// The sums in lanes never reject a cut that is better by the last bit
    #[test]
    fn mir_lanes_reject_only_worse_cuts() {
        let mut g = CutGeneration::new(0, 1e-6, 1e-9);
        let mut r = HighsRandom::new(3);
        let mut better = 0;
        for round in 0..5000 {
            (g.vals, g.solval, g.upper) = Default::default();
            for _ in 0..1 + r.integer_below(11) {
                // multiples of 1/16 as well: their scaled values are integers
                let val = if r.integer_below(2) == 0 { r.real(-1.0, 1.0) } else { (r.integer_below(33) - 16) as f64 / 16.0 };
                let upper = [1.0, 1.0, 7.0][r.integer_below(3) as usize];
                let solval = [0.0, upper, r.real(0.0, upper)][r.integer_below(3) as usize];
                if val != 0.0 {
                    g.vals.push(val);
                    g.upper.push(upper);
                    g.solval.push(solval);
                }
            }
            let activity: f64 = g.vals.iter().zip(&g.solval).map(|(v, s)| v * s).sum();
            g.rhs = (activity - 0.3 * r.real(0.0, 1.0)).into();
            g.integerinds = (0..g.vals.len()).filter(|&i| g.solval[i] != 0.0 || g.vals[i] < 0.0).collect();
            g.pack_integers();
            let (cont, contsqr) = if round % 2 == 0 { (-r.real(0.0, 0.5), 0.1) } else { (0.0, 0.0) };
            for i in 0..g.vals.len() {
                let delta = g.vals[i].abs();
                let want = efficacy(&g, delta, cont, contsqr);
                let e = want.unwrap_or(0.0);
                for best in [-1.0, 0.0, 1e-5, e - e.abs() * 1e-15, e, e + e.abs() * 1e-15] {
                    let want = want.filter(|&e| e > best);
                    assert_eq!(g.better_cmir_efficacy(delta, cont, contsqr, best).map(f64::to_bits), want.map(f64::to_bits));
                    better += want.is_some() as i32;
                }
            }
        }
        assert!(better > 1000);
    }

    /// A cut keeps every integer point of its row, to the last digit: its
    /// own rounding errors would grow in the cuts built from it
    #[cfg(not(feature = "highs_dual_proofs"))]
    #[test]
    fn cuts_keep_every_point_of_their_row() {
        const UPPER: [f64; 4] = [40.0, 3.0, 1.0, 1.0];
        #[derive(Default)]
        struct Columns(Vec<(Vec<i32>, Vec<f64>, f64)>);
        impl CutEnv for Columns {
            fn is_integral(&self, _: usize) -> bool {
                true
            }
            fn glb(&self, _: usize) -> f64 {
                0.0
            }
            fn gub(&self, col: usize) -> f64 {
                UPPER[col]
            }
            fn sol(&self, _: usize) -> f64 {
                0.0
            }
            fn num_lp_cols(&self) -> usize {
                4
            }
            fn add_cut(&mut self, inds: &mut [i32], vals: &mut [f64], rhs: f64, _: bool, _: bool) -> i32 {
                self.0.push((inds.to_vec(), vals.to_vec(), rhs));
                0
            }
            fn num_nodes_down(&self, _: i32) -> i64 {
                0
            }
            fn num_nodes_up(&self, _: i32) -> i64 {
                0
            }
        }
        let excess = |inds: &[i32], vals: &[f64], rhs: f64, x: &[f64; 4]| {
            let mut sum = CDouble::from(-rhs);
            for (&j, &v) in inds.iter().zip(vals) {
                sum += CDouble::product(v, x[j as usize]);
            }
            sum.to_f64()
        };
        let points: Vec<[f64; 4]> = (0..41 * 4 * 4).map(|i| [i % 41, i / 41 % 4, i / 164 % 2, i / 328].map(f64::from)).collect();
        let mut r = HighsRandom::new(7);
        let mut g = CutGeneration::new(0, 1e-6, 1e-9);
        let mut cuts = 0;
        for round in 0..4000 {
            let all = [0, 1, 2, 3];
            // (half of the rows have multiples of one number, which meet the
            // breakpoints of the lifting functions up to rounding)
            let unit = r.real(0.1, 1.0);
            let multiples = round % 2 == 0;
            let row: Vec<f64> = (0..4)
                .map(|_| {
                    let scale = 10f64.powi(r.integer_below(3));
                    if multiples { f64::from(r.integer_below(41) - 20) * unit } else { r.real(-1.0, 1.0) * scale }
                })
                .collect();
            let fractional = [r.real(0.0, 40.0), r.real(0.0, 3.0), r.real(0.0, 1.0), r.real(0.0, 1.0)];
            let side = row.iter().zip(&fractional).map(|(v, x)| v * x).sum();
            // the bounds that the row cannot satisfy, as in a node
            let fixed = [0, 1, 2, 3].map(|j| if row[j] < 0.0 { fractional[j].floor() } else { fractional[j].ceil() });
            let mut env = Columns::default();
            g.generate_conflict(&mut env, |j| (fixed[j], fixed[j]), &mut all.to_vec(), &mut row.clone(), &mut { side });
            for (inds, vals, rhs) in env.0 {
                cuts += 1;
                for x in points.iter().filter(|x| excess(&all, &row, side, x) <= 0.0) {
                    let e = excess(&inds, &vals, rhs, x);
                    assert!(e <= 1e-26, "{row:?} <= {side:?} gives {vals:?} <= {rhs:?}, by {e:e} too strong at {x:?}");
                }
            }
        }
        assert!(cuts > 300, "{cuts} cuts");
    }
}


pub static DBGFLOOR: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(0);
thread_local! { static DBGORIG: std::cell::Cell<f64> = const { std::cell::Cell::new(0.0) }; }
thread_local! { static DBGCARRY: std::cell::Cell<(f64, f64)> = const { std::cell::Cell::new((0.0, 0.0)) }; }
pub static DBGHIST: [std::sync::atomic::AtomicU32; 41] = [const { std::sync::atomic::AtomicU32::new(0) }; 41];
thread_local! { pub static DBGBASE: std::cell::RefCell<String> = const { std::cell::RefCell::new(String::new()) }; }
thread_local! { pub static DBGCUT: std::cell::RefCell<String> = const { std::cell::RefCell::new(String::new()) }; }

thread_local! { static DBGSTAGES: std::cell::RefCell<String> = const { std::cell::RefCell::new(String::new()) }; }
