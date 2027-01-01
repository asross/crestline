//! HighsCutGeneration (highs/mip/HighsCutGeneration.cpp): cuts from single
//! row relaxations by lifted cover inequalities and the complemented MIR
//! heuristic, and their postprocessing. Step for step as the C++; the
//! search for the best MIR cut is in plain doubles (fused where clang did
//! for 1.15.1, and in lanes), the cuts themselves in double-double.

use crate::util::fma::ClangFma;
use super::integers::{frexp, integral_scale, is_integral, ldexp, nearest_integer};
use super::round::{MinCpp, SepaRound, K_HIGHS_INF};
use super::sort::{partial_sort, partition, pdqsort, pdqsort_branchless, upper_bound};
use super::transform::{Row, Var, VarRow};
use crate::util::cdouble::CDouble;
use crate::util::hash::pair_hash;
use crate::util::random::HighsRandom;
use std::array::from_fn;

const K_HIGHS_TINY: f64 = 1e-14;
/// The range of the right-hand side's fraction in a MIR cut
const F0MIN: f64 = 0.005;
const F0MAX: f64 = 0.995;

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

/// The exponent of the power of two that scales `val` to about one, 1024 at
/// most (violations can increase)
fn scale_exponent(val: f64) -> i32 {
    (-frexp(val).1).min(10)
}

/// The dot product's term and the norm's of updateViolationAndNorm, in
/// double-double
fn add_to_efficacy(v: &Var, feastol: f64, violation: &mut CDouble, sqrnorm: &mut CDouble) {
    *violation += CDouble::product(v.val, v.solval);
    if (v.val > 0.0 && v.solval <= feastol) || (v.val < 0.0 && v.flipped_solval <= feastol) {
        return;
    }
    *sqrnorm += CDouble::product(v.val, v.val);
}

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
    /// add_to_efficacy): val says which, since the coefficient in the cut has
    /// its sign or is zero
    counts: Lanes,
}

impl Block {
    fn set(&mut self, l: usize, v: &Var, feastol: f64) {
        self.val[l] = v.val;
        self.solval[l] = v.solval;
        let bound_dist = if v.val > 0.0 { v.solval } else { v.flipped_solval };
        self.counts[l] = if bound_dist <= feastol { 0.0 } else { 1.0 };
    }
}

#[derive(Default)]
pub struct CutGeneration {
    pub randgen: HighsRandom,
    cover: Vec<usize>,
    lambda: CDouble,
    feastol: f64,
    epsilon: f64,

    /// The base inequality in the transformed space, overwritten by the cut;
    /// tmp_cut: the other one while the lifted and the MIR cut are compared
    cut: VarRow,
    tmp_cut: VarRow,
    /// the cut in the original space
    cut_row: Row,
    integral_support: bool,
    integral_coefficients: bool,
    initial_scale: f64,

    /// the integral variables that a MIR cut's efficacy depends on
    integerinds: Vec<usize>,
    blocks: Vec<Block>,
    /// their sums of |solval| and |val * solval|, with the larger solution
    /// value of the two complementations (to bound rounding errors)
    abs_sums: [f64; 2],
    deltas: Vec<f64>,

    // work space of the lifting functions
    s: Vec<f64>,
    coverflag: Vec<i8>,
    ca: Vec<CDouble>,
    cu: Vec<CDouble>,
    cm: Vec<CDouble>,
    cancel_nzs: Vec<usize>,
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
        let VarRow { vars, rhs } = &self.cut;
        let rhs = *rhs;
        if rhs <= 10.0 * feastol {
            return false;
        }
        let cover = &mut self.cover;
        cover.clear();
        cover.extend((0..vars.len()).filter(|&j| vars[j].integral && !(lp_sol && vars[j].solval <= feastol)));
        let mut coversize = 0;
        let r = self.randgen.integer();
        let mut coverweight = CDouble::from(0.0);
        if lp_sol {
            // always with the variables at their upper bound
            coversize = partition(cover, |&j| vars[j].flipped_solval <= feastol);
            for &j in &cover[..coversize] {
                coverweight += CDouble::product(vars[j].upper, vars[j].val);
            }
            pdqsort(&mut cover[coversize..], |&i, &j| {
                let (a, b) = (&vars[i], &vars[j]);
                if a.upper < 1.5 && b.upper > 1.5 {
                    return true;
                }
                if a.upper > 1.5 && b.upper < 1.5 {
                    return false;
                }
                let contribution_a = a.solval * a.val;
                let contribution_b = b.solval * b.val;
                if contribution_a > contribution_b + feastol {
                    return true;
                }
                if contribution_a < contribution_b - feastol {
                    return false;
                }
                if (a.val - b.val).abs() <= feastol {
                    return hash_pair(a.col, r) > hash_pair(b.col, r);
                }
                a.val > b.val
            });
        } else {
            let num_nodes =
                |v: &Var| if v.complemented { env.num_nodes_down(v.col) } else { env.num_nodes_up(v.col) };
            pdqsort(cover, |&i, &j| {
                let (a, b) = (&vars[i], &vars[j]);
                if a.solval > feastol && b.solval <= feastol {
                    return true;
                }
                if a.solval <= feastol && b.solval > feastol {
                    return false;
                }
                let (num_nodes_a, num_nodes_b) = (num_nodes(a), num_nodes(b));
                if num_nodes_a > num_nodes_b {
                    return true;
                }
                if num_nodes_a < num_nodes_b {
                    return false;
                }
                hash_pair(a.col, r) > hash_pair(b.col, r)
            });
        }

        let minlambda = (10.0 * feastol).max_cpp(feastol * rhs.to_f64().abs());
        while coversize != cover.len() {
            if coverweight - rhs > minlambda {
                break;
            }
            let v = &vars[cover[coversize]];
            coverweight += CDouble::product(v.upper, v.val);
            coversize += 1;
        }
        if coversize == 0 {
            return false;
        }
        coverweight.renormalize();
        self.lambda = coverweight - rhs;
        if self.lambda <= minlambda {
            return false;
        }
        cover.truncate(coversize);
        true
    }

    fn separate_lifted_knapsack_cover(&mut self) {
        let feastol = self.feastol;
        let epsilon = self.epsilon;
        let coversize = self.cover.len();
        self.s.clear();
        self.s.resize(coversize, 0.0);
        self.coverflag.clear();
        self.coverflag.resize(self.cut.vars.len(), 0);
        let vars = &mut self.cut.vars;
        let cover = &mut self.cover;
        pdqsort_branchless(cover, |&a, &b| vars[a].val > vars[b].val);

        let mut abartmp = CDouble::from(vars[cover[0]].val);
        let mut sigma = self.lambda;
        for i in 1..coversize {
            let delta = abartmp - vars[cover[i]].val;
            let kdelta = i as f64 * delta;
            if kdelta.to_f64() < sigma.to_f64() {
                abartmp = CDouble::from(vars[cover[i]].val);
                sigma -= kdelta;
            } else {
                abartmp -= sigma * (1.0 / i as f64);
                sigma = CDouble::from(0.0);
                break;
            }
        }
        if sigma.to_f64() > 0.0 {
            abartmp = self.cut.rhs / coversize as f64;
        }
        let abar = abartmp.to_f64();

        let mut sum = CDouble::from(0.0);
        let mut cplussize = 0i32;
        for i in 0..coversize {
            sum += abar.min_cpp(vars[cover[i]].val);
            self.s[i] = sum.to_f64();
            if vars[cover[i]].val > abar + feastol {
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
        for (v, &flag) in vars.iter_mut().zip(&self.coverflag) {
            if v.val != 0.0 {
                v.val = if flag == -1 { 1.0 } else { g(v.val) };
            }
        }
        self.cut.rhs = CDouble::from((coversize as i32 - 1) as f64);
        if halfintegral {
            self.cut.scale(1);
        }
        self.integral_support = true;
        self.integral_coefficients = true;
    }

    fn separate_lifted_mixed_binary_cover(&mut self) -> bool {
        self.integral_support = false;
        self.integral_coefficients = false;
        let coversize = self.cover.len();
        self.s.clear();
        self.s.resize(coversize, 0.0);
        self.coverflag.clear();
        self.coverflag.resize(self.cut.vars.len(), 0);
        if coversize == 0 {
            return false;
        }
        for &c in &self.cover {
            self.coverflag[c] = 1;
        }
        let vars = &mut self.cut.vars;
        let epsilon = self.epsilon;
        pdqsort_branchless(&mut self.cover, |&a, &b| vars[a].val > vars[b].val);
        let cover = &self.cover;
        let lambda = self.lambda;
        let mut sum = CDouble::from(0.0);
        let mut p = coversize;
        for i in 0..coversize {
            if vars[cover[i]].val - lambda <= epsilon {
                p = i;
                break;
            }
            sum += vars[cover[i]].val;
            self.s[i] = sum.to_f64();
        }
        if p == 0 {
            return false;
        }
        let s = &self.s;
        let phi = |a: f64| -> f64 {
            for i in 0..p {
                if a <= (s[i] - lambda).to_f64() {
                    return (i as f64 * lambda).to_f64();
                }
                if a <= s[i] {
                    return ((i + 1) as f64 * lambda + (CDouble::from(a) - s[i])).to_f64();
                }
            }
            (p as f64 * lambda + (CDouble::from(a) - s[p - 1])).to_f64()
        };
        let mut rhs = -lambda;
        self.integral_support = true;
        for (v, &flag) in vars.iter_mut().zip(&self.coverflag) {
            if !v.integral {
                if v.val < 0.0 {
                    self.integral_support = false;
                } else {
                    v.val = 0.0;
                }
            } else if flag != 0 {
                v.val = v.val.min_cpp(lambda.to_f64());
                rhs += v.val;
            } else {
                v.val = phi(v.val);
            }
        }
        self.cut.rhs = rhs;
        true
    }

    fn separate_lifted_mixed_integer_cover(&mut self) -> bool {
        self.integral_support = false;
        self.integral_coefficients = false;
        let feastol = self.feastol;
        let coversize = self.cover.len();
        self.coverflag.clear();
        self.coverflag.resize(self.cut.vars.len(), 0);
        for &c in &self.cover {
            self.coverflag[c] = 1;
        }
        let vars = &mut self.cut.vars;
        pdqsort_branchless(&mut self.cover, |&a, &b| vars[a].val > vars[b].val);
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
        let lambda = self.lambda;
        for c in 0..coversize {
            let i = self.cover[c];
            u[c] = usum;
            m[c] = msum;
            a[c] = CDouble::from(vars[i].val);
            let ub = vars[i].upper;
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
            let Var { val, upper: ub, flipped_solval, .. } = vars[j];
            let at_upper = flipped_solval <= feastol;
            if at_upper && !bestl_at_upper {
                continue;
            }
            let mju = CDouble::product(ub, val);
            let mu = mju - lambda;
            if mu <= 10.0 * feastol {
                continue;
            }
            if val.abs() < 1000.0 * feastol {
                continue;
            }
            let mudival = (mu / val).to_f64();
            if is_integral(mudival, feastol) {
                continue;
            }
            let eta = mudival.ceil();
            let ulminusetaplusone = CDouble::from(ub) - eta + 1.0;
            let cplusthreshold = (ulminusetaplusone * val).to_f64();
            let cplusend = upper_bound(&self.cover, |&i| cplusthreshold > vars[i].val);
            let mut mcplus = m[cplusend];
            if i < cplusend {
                mcplus -= mju;
            }
            let jl_val = (mcplus + CDouble::product(eta, val)).to_f64();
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
        let al = CDouble::from(vars[l].val);
        let upperl = vars[l].upper;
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
                if a >= (k as f64 * al + r).to_f64() {
                    return (a - (k + 1) as f64 * r).to_f64();
                }
                if a >= (k as f64 * al).to_f64() {
                    return (k as f64 * (al - r)).to_f64();
                }
                k -= 1;
            }
            (kmin as f64 * (al - r)).to_f64()
        };

        let kmax = (upperl - eta + 0.5).floor() as i64;
        let uppers: Vec<f64> = self.cover.iter().map(|&j| vars[j].upper).collect();
        let (a, u, m) = (&*a, &*u, &*m);
        let gamma_l = |z: f64| -> f64 {
            for i in 0..cplussize {
                let upperi = uppers[i] as i32;
                for h in 0..=upperi {
                    let mih = m[i] + h as f64 * a[i];
                    let uih = u[i] + h as f64;
                    let mihplusdeltai = mih + a[i] - cplusthreshold;
                    if z <= mihplusdeltai.to_f64() {
                        return (uih * ulminusetaplusone * (al - r)).to_f64();
                    }
                    let mut k = (((z - mihplusdeltai) / al).to_f64() as i64) - 1;
                    while k <= kmax {
                        if z <= (mihplusdeltai + k as f64 * al + r).to_f64() {
                            return ((uih * ulminusetaplusone + k as f64) * (al - r)).to_f64();
                        }
                        if z <= (mihplusdeltai + (k + 1) as f64 * al).to_f64() {
                            return ((uih * ulminusetaplusone) * (al - r) + z - mih - a[i] + cplusthreshold
                                - (k + 1) as f64 * r)
                                .to_f64();
                        }
                        k += 1;
                    }
                }
            }
            let mut p = (((z - m[cplussize]) / al).to_f64() as i64) - 1;
            loop {
                if z <= (m[cplussize] + p as f64 * al + r).to_f64() {
                    return ((u[cplussize] * ulminusetaplusone + p as f64) * (al - r)).to_f64();
                }
                if z <= (m[cplussize] + (p + 1) as f64 * al).to_f64() {
                    return ((u[cplussize] * ulminusetaplusone) * (al - r) + z - m[cplussize] - (p + 1) as f64 * r)
                        .to_f64();
                }
                p += 1;
            }
        };

        let mut rhs = (CDouble::from(upperl) - eta) * r - lambda;
        self.integral_support = true;
        for (v, &flag) in vars.iter_mut().zip(&self.coverflag) {
            if v.val == 0.0 {
                continue;
            }
            if !v.integral {
                if v.val < 0.0 {
                    self.integral_support = false;
                } else {
                    v.val = 0.0;
                }
            } else if flag != 0 {
                v.val = -phi_l(-v.val);
                rhs += CDouble::product(v.upper, v.val);
            } else {
                v.val = gamma_l(v.val);
            }
        }
        self.cut.rhs = rhs;
        true
    }

    /// The blocks and abs_sums of integerinds
    fn pack_integers(&mut self) {
        self.blocks.clear();
        self.blocks.resize(self.integerinds.len().div_ceil(LANES), Block::default());
        self.abs_sums = [0.0; 2];
        for (k, &j) in self.integerinds.iter().enumerate() {
            let v = &self.cut.vars[j];
            self.blocks[k / LANES].set(k % LANES, v, self.feastol);
            let sol = if v.upper == K_HIGHS_INF { v.solval.abs() } else { v.solval.abs().max_cpp(v.flipped_solval.abs()) };
            self.abs_sums[0] += sol;
            self.abs_sums[1] += v.val.abs() * sol;
        }
    }

    /// isCutBetter: the efficacy of the MIR cut for delta if it is above
    /// `best`; None as well if there is no cut: f0 or the scale out of range,
    /// or only zero coefficients
    fn better_cmir_efficacy(&self, delta: f64, contcontribution: f64, contsqrnorm: f64, best: f64) -> Option<f64> {
        const MAX_CMIR_SCALE: f64 = 1e6;
        // adding 1.5 * 2^52 rounds to an integer
        const ROUND: f64 = 6755399441055744.0;
        let scale = 1.0 / delta;
        let scalrhs = self.cut.rhs.to_f64() * scale;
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
                from_fn(|l| downaj[l] + 0.0f64.max_cpp(scalaj[l] - downaj[l] - f0) * oneoveroneminusf0);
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
                let aj = downaj + 0.0f64.max_cpp(fj - f0) * oneoveroneminusf0;
                viol = aj.mul_add_c(b.solval[l], viol);
                if b.counts[l] != 0.0 {
                    sqrnorm = aj.mul_add_c(aj, sqrnorm);
                }
            }
        }
        let efficacy = viol / sqrnorm.sqrt();
        (sqrnorm != 0.0 && efficacy > best).then_some(efficacy)
    }

    fn cmir_cut_generation_heuristic(&mut self, min_efficacy: f64, only_initial_cmir_scale: bool) -> bool {
        let feastol = self.feastol;
        self.integral_support = false;
        self.integral_coefficients = false;
        let mut contcontribution = 0.0;
        let mut contsqrnorm = 0.0;
        self.deltas.clear();
        self.integerinds.clear();
        let mut maxabsdelta = 0.0f64;

        for i in 0..self.cut.vars.len() {
            let v = self.cut.vars[i];
            if v.integral {
                if v.upper < 2.0 * v.solval {
                    self.cut.flip(i);
                }
                // (a variable at zero whose coefficient in the cut is not
                // negative adds nothing to the violation or the norm)
                let now = &self.cut.vars[i];
                if now.solval != 0.0 || now.val < 0.0 {
                    self.integerinds.push(i);
                }
                if only_initial_cmir_scale {
                    continue;
                }
                if self.cut.vars[i].solval > feastol {
                    let delta = v.val.abs();
                    if delta <= 1e-4 || delta == maxabsdelta {
                        continue;
                    }
                    maxabsdelta = maxabsdelta.max_cpp(delta);
                    self.deltas.push(delta);
                }
            } else {
                // updateViolationAndNorm
                contcontribution = v.val.mul_add_c(v.solval, contcontribution);
                if (v.val > 0.0 && v.solval <= feastol) || (v.val < 0.0 && v.flipped_solval <= feastol) {
                    continue;
                }
                contsqrnorm = v.val.mul_add_c(v.val, contsqrnorm);
            }
        }

        if contsqrnorm == 0.0 && self.deltas.len() > 1 {
            let int_scale = integral_scale(&self.deltas, feastol, K_HIGHS_TINY);
            if int_scale != 0.0 && int_scale <= 1e4 {
                let scalrhs = self.cut.rhs.to_f64() * int_scale;
                let f0 = scalrhs - fast_floor(scalrhs);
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
        self.deltas.retain(|&d| d != 0.0);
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

        // is the best delta times 2, 4 or 8 better?
        let mut k = 1;
        while !only_initial_cmir_scale && k <= 3 {
            let delta = bestdelta * (1 << k) as f64;
            if let Some(efficacy) = self.better_cmir_efficacy(delta, contcontribution, contsqrnorm, bestefficacy) {
                bestdelta = delta;
                bestefficacy = efficacy;
            }
            k += 1;
        }

        // or an integer variable complemented?
        for kk in 0..self.integerinds.len() {
            let k = self.integerinds[kk];
            let v = &self.cut.vars[k];
            if v.upper == K_HIGHS_INF || v.solval <= feastol {
                continue;
            }
            self.cut.flip(k);
            self.blocks[kk / LANES].set(kk % LANES, &self.cut.vars[k], feastol);
            match self.better_cmir_efficacy(bestdelta, contcontribution, contsqrnorm, bestefficacy) {
                Some(efficacy) => bestefficacy = efficacy,
                None => {
                    self.cut.flip(k);
                    self.blocks[kk / LANES].set(kk % LANES, &self.cut.vars[k], feastol);
                }
            }
        }

        let scale = 1.0 / CDouble::from(bestdelta);
        let scalrhs = self.cut.rhs * scale;
        let downrhs = scalrhs.floor();
        let f0 = scalrhs - downrhs;
        let oneoveroneminusf0 = 1.0 / (1.0 - f0);
        self.cut.rhs = downrhs * bestdelta;
        self.integral_support = true;
        for v in &mut self.cut.vars {
            if v.val == 0.0 {
                continue;
            }
            if !v.integral {
                if v.val > 0.0 {
                    v.val = 0.0;
                } else {
                    v.val = (v.val * oneoveroneminusf0).to_f64();
                    self.integral_support = false;
                }
            } else {
                // computeIntegralCoef
                let scalaj = v.val * scale;
                let downaj = (scalaj + K_HIGHS_TINY).floor();
                let mut above = scalaj - downaj - f0;
                // (HighsCDouble's max takes the second of two equal values,
                // here the one that cancels only in its parts' sum)
                if above < 0.0 {
                    above = CDouble::from(0.0);
                }
                v.val = ((downaj + above * oneoveroneminusf0) * bestdelta).to_f64();
            }
        }
        true
    }

    /// postprocessCut, of cut_row
    fn postprocess_cut<E: CutEnv>(&mut self, env: &E) -> bool {
        let feastol = self.feastol;
        let epsilon = self.epsilon;
        let row = &mut self.cut_row;
        // a tiny negative side comes from rounding, and scales badly
        if row.rhs < 0.0 && row.rhs > -epsilon {
            row.rhs = CDouble::from(0.0);
        }
        if self.integral_support && self.integral_coefficients {
            row.remove_zeros();
            return true;
        }
        let mut max_abs_value = row.max_abs();
        let min_coefficient_value = 100.0 * feastol * max_abs_value.max_cpp(1e-3);
        self.integral_support = true;
        for (&col, v) in row.inds.iter().zip(&mut row.vals).rev() {
            if *v == 0.0 {
                continue;
            }
            let col = col as usize;
            if v.abs() <= min_coefficient_value {
                let bound = if *v < 0.0 { env.gub(col) } else { env.glb(col) };
                if bound.abs() == K_HIGHS_INF {
                    return false;
                }
                row.rhs -= CDouble::product(bound, *v);
                *v = 0.0;
                continue;
            }
            if self.integral_support && !env.is_integral(col) {
                self.integral_support = false;
            }
        }
        row.remove_zeros();
        if row.vals.is_empty() {
            return false;
        }
        if self.integral_support {
            let intscale = integral_scale(&row.vals, feastol, epsilon);
            let mut scale_smallest_val_to_one = true;
            // (the largest value that every double up to it can be rounded
            // to an integer with)
            if intscale != 0.0 && intscale * 1.0f64.max_cpp(max_abs_value) <= (1u64 << 52) as f64 {
                row.rhs.renormalize();
                row.rhs *= intscale;
                max_abs_value = nearest_integer(max_abs_value * intscale) as f64;
                for (&col, v) in row.inds.iter().zip(&mut row.vals) {
                    let scaleval = intscale * CDouble::from(*v);
                    let intval = nearest_integer(scaleval.to_f64()) as f64;
                    let delta = (scaleval - intval).to_f64();
                    *v = intval;
                    // what rounding takes away or adds is relaxed with the
                    // column's bound
                    if delta != 0.0 {
                        let bound = if delta < 0.0 { env.gub(col as usize) } else { env.glb(col as usize) };
                        if bound.abs() == K_HIGHS_INF {
                            return false;
                        }
                        row.rhs -= CDouble::product(delta, bound);
                    }
                }
                row.rhs = (row.rhs + feastol).floor();
                if intscale * max_abs_value * feastol < 0.5 {
                    scale_smallest_val_to_one = false;
                    self.integral_coefficients = true;
                }
            }
            if scale_smallest_val_to_one {
                row.scale(scale_exponent(row.min_abs() - epsilon));
            }
        } else {
            row.scale(scale_exponent(max_abs_value - epsilon));
        }
        true
    }

    /// preprocessBaseInequality: None if no cut can come of it, otherwise
    /// whether it has unbounded integers, general integers and continuous
    /// variables
    fn preprocess_base_inequality<E: CutEnv>(&mut self, env: &E) -> Option<(bool, bool, bool)> {
        let feastol = self.feastol;
        let (mut has_unbounded_ints, mut has_general_ints, mut has_continuous) = (false, false, false);
        let mut num_zeros = 0usize;
        let mut maxact = CDouble::from(-feastol);
        // the variables whose term of the maximal activity is infinite
        let mut num_inf_terms = 0;
        let exponent = scale_exponent(self.cut.max_abs());
        self.initial_scale = ldexp(1.0, exponent);
        self.cut.scale(exponent);

        for i in 0..self.cut.vars.len() {
            let v = &mut self.cut.vars[i];
            v.integral = v.integral && v.val.abs() > 10.0 * feastol;
            if !v.integral {
                if v.upper < 2.0 * v.solval {
                    self.cut.flip(i);
                }
                let v = &mut self.cut.vars[i];
                if v.val > 0.0 || v.val.abs() * v.upper <= 10.0 * feastol {
                    if v.val < 0.0 {
                        if v.upper == K_HIGHS_INF {
                            return None;
                        }
                        self.cut.rhs -= CDouble::product(v.upper, v.val);
                    }
                    num_zeros += 1;
                    v.val = 0.0;
                    continue;
                }
                has_continuous = true;
            } else {
                // a term too large for doubles to hold its fraction: no cut;
                // and bounds beyond 32 bits count as none (HiGHS PR #3267)
                if v.upper != K_HIGHS_INF && (v.val * v.upper).abs() > 1.0 / f64::EPSILON {
                    return None;
                }
                if v.upper >= i32::MAX as f64 {
                    has_unbounded_ints = true;
                    has_general_ints = true;
                } else if v.upper != 1.0 {
                    has_general_ints = true;
                }
                if v.val > 0.0 {
                    if v.upper == K_HIGHS_INF {
                        num_inf_terms += 1;
                    } else {
                        maxact += CDouble::product(v.upper, v.val);
                    }
                }
            }
        }

        // 100 + 0.15 * numCols, fused by clang
        let max_len = (env.num_lp_cols() as i32 as f64).mul_add_c(0.15, 100.0) as i32 as usize;
        let VarRow { vars, rhs } = &mut self.cut;
        if vars.len() - num_zeros > max_len {
            let num_cancel = vars.len() - num_zeros - max_len;
            let cancel_nzs = &mut self.cancel_nzs;
            cancel_nzs.clear();
            cancel_nzs.extend((0..vars.len()).filter(|&i| {
                let v = &vars[i];
                (if v.val > 0.0 { v.solval } else { v.flipped_solval }) <= feastol
            }));
            if cancel_nzs.len() < num_cancel {
                return None;
            }
            if cancel_nzs.len() > num_cancel {
                partial_sort(cancel_nzs, num_cancel, |&a, &b| vars[a].val.abs() < vars[b].val.abs());
            }
            for &j in &cancel_nzs[..num_cancel] {
                let v = &mut vars[j];
                if v.val < 0.0 {
                    *rhs -= CDouble::product(v.upper, v.val);
                } else if v.upper == K_HIGHS_INF {
                    num_inf_terms -= 1;
                } else {
                    maxact -= CDouble::product(v.upper, v.val);
                }
                v.val = 0.0;
            }
            num_zeros += num_cancel;
        }

        if num_zeros != 0 {
            self.cut.remove_zeros();
        }
        (num_inf_terms != 0 || maxact > self.cut.rhs).then_some((has_unbounded_ints, has_general_ints, has_continuous))
    }

    #[allow(clippy::too_many_arguments)]
    fn try_generate_cut<E: CutEnv>(
        &mut self,
        env: &E,
        (has_unbounded_ints, has_general_ints, has_continuous): (bool, bool, bool),
        min_efficacy: f64,
        only_initial_cmir_scale: bool,
        allow_reject_cut: bool,
        lp_sol: bool,
    ) -> bool {
        if has_unbounded_ints {
            return self.cmir_cut_generation_heuristic(min_efficacy, only_initial_cmir_scale);
        }
        self.tmp_cut.vars.clone_from(&self.cut.vars);
        self.tmp_cut.rhs = self.cut.rhs;

        let mut success = false;
        if self.determine_cover(env, lp_sol) {
            success = if !has_continuous && !has_general_ints {
                self.separate_lifted_knapsack_cover();
                true
            } else if has_general_ints {
                self.separate_lifted_mixed_integer_cover()
            } else {
                self.separate_lifted_mixed_binary_cover()
            };
        }

        let mut min_mir_efficacy = min_efficacy;
        let saved = (self.integral_support, self.integral_coefficients);
        if success {
            let mut violation = -self.cut.rhs;
            let mut sqrnorm = CDouble::from(0.0);
            for v in &self.cut.vars {
                add_to_efficacy(v, self.feastol, &mut violation, &mut sqrnorm);
            }
            let efficacy = (violation / sqrnorm.sqrt()).to_f64();
            if allow_reject_cut && efficacy <= min_efficacy {
                success = false;
            } else {
                min_mir_efficacy += efficacy;
            }
        }

        // the base inequality again; the lifted cut goes to tmp_cut
        std::mem::swap(&mut self.cut, &mut self.tmp_cut);
        if self.cmir_cut_generation_heuristic(min_mir_efficacy, only_initial_cmir_scale) {
            return true;
        }
        if success {
            std::mem::swap(&mut self.cut, &mut self.tmp_cut);
            (self.integral_support, self.integral_coefficients) = saved;
        }
        success
    }

    /// HighsDomain::tightenCoefficients on the global domain
    fn tighten_coefficients<E: CutEnv>(&self, env: &E, inds: &[i32], vals: &mut [f64], rhs: &mut f64) {
        let mut maxactivity = CDouble::from(0.0);
        for (&c, &v) in inds.iter().zip(vals.iter()) {
            let bound = if v > 0.0 { env.gub(c as usize) } else { env.glb(c as usize) };
            if bound.abs() == K_HIGHS_INF {
                return;
            }
            maxactivity += CDouble::product(bound, v);
        }
        let maxabscoef = maxactivity - *rhs;
        if maxabscoef > self.feastol {
            let mut upper = CDouble::from(*rhs);
            for (&c, v) in inds.iter().zip(vals) {
                let c = c as usize;
                if !env.is_integral(c) {
                    continue;
                }
                if *v > maxabscoef.to_f64() {
                    let delta = *v - maxabscoef;
                    upper -= delta * env.gub(c);
                    *v = maxabscoef.to_f64();
                } else if *v < (-maxabscoef).to_f64() {
                    let delta = -*v - maxabscoef;
                    upper += delta * env.glb(c);
                    *v = -maxabscoef.to_f64();
                }
            }
            *rhs = upper.to_f64();
        }
    }

    /// postprocessAndAddCut, of cut_row
    fn postprocess_and_add_cut<E: CutEnv>(&mut self, env: &mut E, conflict: bool) -> bool {
        if !self.postprocess_cut(env) {
            return false;
        }
        let Row { mut inds, mut vals, rhs } = std::mem::take(&mut self.cut_row);
        // the pool stores the side as a double: the violation is that cut's
        let mut rhs = rhs.to_f64();
        let mut violation = CDouble::from(-rhs);
        if !conflict {
            for (&c, &v) in inds.iter().zip(&vals) {
                violation += CDouble::product(env.sol(c as usize), v);
            }
        }
        let mut added = false;
        if conflict || !(violation <= 10.0 * self.feastol) {
            self.tighten_coefficients(env, &inds, &mut vals, &mut rhs);
            let integral = self.integral_support && self.integral_coefficients;
            added = env.add_cut(&mut inds, &mut vals, rhs, integral, conflict) != -1;
        }
        // (the vectors are kept for the next cut)
        self.cut_row = Row { inds, vals, rhs: rhs.into() };
        added
    }

    /// HighsCutGeneration::generateCut for an aggregation of rows with their
    /// slacks, whose right-hand side is 0
    pub fn generate_cut(
        &mut self,
        round: &mut SepaRound,
        inds: &[i32],
        vals: &[f64],
        only_initial_cmir_scale: bool,
    ) -> bool {
        let mut ints_positive = true;
        if !round.transform(inds, vals, 0.0, &mut self.cut, &mut ints_positive, false, false) {
            return false;
        }
        let Some(kinds) = self.preprocess_base_inequality(round) else { return false };
        // an unbounded integer that kept the others from being complemented
        // may be gone now: the lifting functions need positive coefficients
        if !kinds.0 && !ints_positive {
            for i in 0..self.cut.vars.len() {
                let v = &self.cut.vars[i];
                if v.integral && !(v.val > 0.0) {
                    self.cut.flip(i);
                }
            }
        }
        if !self.try_generate_cut(round, kinds, 10.0 * self.feastol, only_initial_cmir_scale, true, true) {
            return false;
        }
        self.cut.remove_complementation();
        self.cut.store(&mut self.cut_row);
        self.cut_row.remove_zeros();
        round.untransform(&mut self.cut_row, false) && self.postprocess_and_add_cut(round, false)
    }

    /// HighsCutGeneration::finalizeAndAddCut
    pub fn finalize_and_add_cut<E: CutEnv>(&mut self, env: &mut E, row: Row) -> bool {
        self.cut_row = row;
        self.cut_row.remove_zeros();
        self.integral_support = self.cut_row.inds.iter().all(|&j| env.is_integral(j as usize));
        self.integral_coefficients = false;
        self.postprocess_and_add_cut(env, false)
    }

    /// HighsCutGeneration::generateConflict: the local domain's bounds
    /// come as (lower, upper) per proof entry
    pub fn generate_conflict<E: CutEnv>(
        &mut self,
        env: &mut E,
        local_bounds: impl Fn(usize) -> (f64, f64),
        proofinds: &[i32],
        proofvals: &[f64],
        proofrhs: f64,
    ) -> bool {
        let VarRow { vars, rhs } = &mut self.cut;
        vars.clear();
        *rhs = proofrhs.into();
        let mut activity = CDouble::from(0.0);
        for (&j, &val) in proofinds.iter().zip(proofvals) {
            let col = j as usize;
            let (glb, gub) = (env.glb(col), env.gub(col));
            let (llb, lub) = local_bounds(col);
            let mut v = Var { val, upper: gub - glb, col: j, integral: env.is_integral(col), ..Default::default() };
            v.solval = if val < 0.0 { gub.min_cpp(lub) } else { glb.max_cpp(llb) };
            if val < 0.0 && gub != K_HIGHS_INF {
                *rhs -= CDouble::product(gub, val);
                v.val = -val;
                v.complemented = true;
                v.solval = gub - v.solval;
            } else {
                *rhs -= CDouble::product(glb, val);
                v.solval -= glb;
            }
            activity += CDouble::product(v.solval, v.val);
            v.flipped_solval = v.upper - v.solval;
            vars.push(v);
        }
        if activity > *rhs {
            let sol_scale = (*rhs / activity).to_f64();
            for v in vars.iter_mut() {
                v.solval *= sol_scale;
                v.flipped_solval = v.upper - v.solval;
            }
        }
        let Some(kinds) = self.preprocess_base_inequality(env) else { return false };
        if !self.try_generate_cut(env, kinds, self.feastol, false, false, false) {
            return false;
        }
        let VarRow { vars, rhs } = &mut self.cut;
        for v in vars.iter_mut() {
            let col = v.col as usize;
            if v.complemented {
                *rhs -= CDouble::product(env.gub(col), v.val);
                v.val = -v.val;
            } else {
                *rhs += CDouble::product(env.glb(col), v.val);
            }
        }
        self.cut.store(&mut self.cut_row);
        self.postprocess_and_add_cut(env, true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// updateViolationAndNorm over all integral variables, one by one
    fn efficacy(g: &CutGeneration, delta: f64, cont: f64, contsqr: f64) -> Option<f64> {
        let scale = 1.0 / delta;
        let scalrhs = g.cut.rhs.to_f64() * scale;
        let f0 = scalrhs - scalrhs.floor();
        if !(F0MIN..=F0MAX).contains(&f0) {
            return None;
        }
        let one = 1.0 / (1.0 - f0);
        let (mut viol, mut sqrnorm) =
            ((scale * one).mul_add_c(cont, -scalrhs.floor()), scale * one * (scale * one) * contsqr);
        for v in &g.cut.vars {
            let a = v.val * scale;
            let down = (a + K_HIGHS_TINY).floor();
            let aj = down + 0.0f64.max_cpp(a - down - f0) * one;
            viol = aj.mul_add_c(v.solval, viol);
            if !((aj > 0.0 && v.solval <= g.feastol) || (aj < 0.0 && v.flipped_solval <= g.feastol)) {
                sqrnorm = aj.mul_add_c(aj, sqrnorm);
            }
        }
        (sqrnorm != 0.0).then(|| viol / sqrnorm.sqrt())
    }

    /// The sums in lanes never reject a cut that is better by the last bit
    #[test]
    fn mir_lanes_reject_only_worse_cuts() {
        let mut g = CutGeneration::new(0, 1e-6, 1e-9);
        let mut r = HighsRandom::new(3);
        let mut better = 0;
        for _ in 0..5000 {
            g.cut.vars.clear();
            // multiples of 1/16 as well: the scaled values are integers then
            let number = |r: &mut HighsRandom| {
                if r.integer_below(2) == 0 { r.real(-1.0, 1.0) } else { (r.integer_below(33) - 16) as f64 / 16.0 }
            };
            for _ in 0..1 + r.integer_below(11) {
                let upper = [1.0, 1.0, 7.0][r.integer_below(3) as usize];
                let solval = [0.0, upper, r.real(0.0, upper)][r.integer_below(3) as usize];
                let val = number(&mut r);
                if val != 0.0 {
                    g.cut.vars.push(Var { val, upper, solval, flipped_solval: upper - solval, integral: true, ..Default::default() });
                }
            }
            let activity: f64 = g.cut.vars.iter().map(|v| v.val * v.solval).sum();
            g.cut.rhs = (activity - 0.3 * r.real(0.0, 1.0)).into();
            g.integerinds = (0..g.cut.vars.len()).filter(|&i| g.cut.vars[i].solval != 0.0 || g.cut.vars[i].val < 0.0).collect();
            g.pack_integers();
            let cont = -r.real(0.0, 0.5);
            for i in 0..g.cut.vars.len() {
                let delta = g.cut.vars[i].val.abs();
                let want = efficacy(&g, delta, cont, 0.1);
                let e = want.unwrap_or(0.0);
                for best in [-1.0, 0.0, 1e-5, e - e.abs() * 1e-15, e, e + e.abs() * 1e-15] {
                    let want = want.filter(|&e| e > best);
                    assert_eq!(g.better_cmir_efficacy(delta, cont, 0.1, best).map(f64::to_bits), want.map(f64::to_bits));
                    better += want.is_some() as i32;
                }
            }
        }
        assert!(better > 1000);
    }
}
