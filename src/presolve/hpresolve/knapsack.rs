//! strengthenKnapsacks: a one-sided row of binary columns is a knapsack
//! sum w_i * l_i <= capacity over literals with positive weights. Its
//! capacity is tightened and its weights are lifted, so that the integer
//! points stay the same and the LP relaxation gets tighter.

use super::*;
use crate::mip::cuts::integers::gcd;
use crate::mip::cuts::sort::pdqsort;

struct Term {
    /// 2 * col, + 1 if the literal is the column itself, not its complement
    literal: i32,
    weight: f64,
}

struct Knapsack {
    capacity: CDouble,
    weight_sum: CDouble,
    /// in the order of the row
    terms: Vec<Term>,
    /// the terms by weight, the largest first
    order: Vec<i32>,
}

/// computeKnapsackStatistics: no two of the large items fit together
#[derive(Default)]
struct Stats {
    num_large: usize,
    num_small: usize,
    num_nonzeros: usize,
    /// of the sums of small items, the second smallest value
    second_smallest: f64,
    small_sum: CDouble,
}

/// boundKnapsackActivity: a bound on the activity of the items first..last by
/// weight, as far as it does not exceed the capacity. If at most k of the
/// first ones fit together, the k largest of them and all the others bound it;
/// this is the smallest such bound
fn bound_activity(prefix_sum: &[CDouble], first: usize, last: usize, capacity: CDouble, feastol: f64) -> CDouble {
    let mut bound = prefix_sum[last] - prefix_sum[first];
    // how many items of first..m fit together: never fewer for a larger m
    let mut max_items = 0;
    for m in first + 1..=last {
        while max_items < m - first && prefix_sum[m] - prefix_sum[m - max_items - 1] - capacity <= feastol {
            max_items += 1;
        }
        let b = prefix_sum[first + max_items] - prefix_sum[first] + (prefix_sum[last] - prefix_sum[m]);
        if b < bound {
            bound = b;
        }
    }
    bound
}

/// gcdAllButOne: divides by the gcd of all weights, or of all but one, whose
/// weight is rounded: 16 a + 11 b + 8 c + 4 d <= 21 is 4 a + 3 b + 2 c + d <= 5
fn gcd_all_but_one(weights: &mut [i64], b: &mut i64) -> bool {
    let n = weights.len();
    let count = |v: i64| weights.iter().filter(|&&w| w == v).count();
    let (num_ones, num_max) = (count(1), count(*b));
    if n <= 2 || num_ones >= 2 || count(0) + num_max + num_ones >= n - 2 {
        return false;
    }
    // items that fill the knapsack follow its capacity
    let counts = |w: i64| w != *b && w != 0;
    let mut suffix_gcd = vec![1; n + 1];
    suffix_gcd[n] = 0;
    for i in (0..n).rev() {
        suffix_gcd[i] = if counts(weights[i]) { gcd(suffix_gcd[i + 1], weights[i]) } else { suffix_gcd[i + 1] };
        if suffix_gcd[i] == 1 {
            break;
        }
    }

    let mut g = suffix_gcd[0];
    let mut candidate = None;
    if g == 1 {
        let mut prefix_gcd = 0;
        for i in 0..n {
            if prefix_gcd == 1 {
                break;
            }
            if !counts(weights[i]) {
                continue;
            }
            g = gcd(prefix_gcd, suffix_gcd[i + 1]);
            if g > 1 {
                candidate = Some(i);
                break;
            }
            prefix_gcd = gcd(prefix_gcd, weights[i]);
        }
        if candidate.is_none() {
            return false;
        }
    }
    let old_b = *b;
    let rest_b = old_b % g;
    if let Some(c) = candidate {
        let w = weights[c];
        let rest = w % g;
        let new_weight = if rest > rest_b {
            w - rest + g
        } else {
            // not if the weight gets smaller relative to the capacity: the
            // LP relaxation would be weaker
            if num_max >= 1 && (old_b / g) * rest > (w / g) * rest_b {
                return false;
            }
            w - rest
        };
        if new_weight == 0 && num_max >= 1 {
            return false;
        }
        weights[c] = new_weight;
    }
    *b -= rest_b;
    for w in weights.iter_mut() {
        if *w == old_b {
            *w = *b;
        }
        *w /= g;
    }
    *b /= g;
    true
}

/// gcdRemoveTail: drops the smallest items if all of them fit whatever is
/// selected of the others: 30 a + 20 b + 20 c + 10 d + 2 e + f <= 43 is
/// 3 a + 2 b + 2 c + d <= 4, and 9 a + 8 b + 7 c + 6 d + 2 e + f <= 20 is
/// a + b + c + d <= 2
fn gcd_remove_tail(weights: &mut [i64], b: &mut i64, feastol: f64) {
    let n = weights.len();
    let mut tail_sum = vec![CDouble::from(0.0); n + 1];
    for i in (0..n).rev() {
        tail_sum[i] = tail_sum[i + 1] + weights[i] as f64;
    }
    let mut g = 0;
    // so many of the first items always fit with the tail
    let mut max_with_tail = 0;
    let mut large_sum = CDouble::from(0.0);
    for size in 1..n {
        if g != 1 {
            g = gcd(g, weights[size - 1]);
            if g > 1 && tail_sum[size] - (*b % g) as f64 <= 0.0 {
                *b /= g;
                for (i, w) in weights.iter_mut().enumerate() {
                    *w = if i < size { *w / g } else { 0 };
                }
                return;
            }
        }
        while max_with_tail < size {
            let next = large_sum + weights[max_with_tail] as f64;
            if next + tail_sum[size] - *b as f64 > 0.0 {
                break;
            }
            large_sum = next;
            max_with_tail += 1;
        }
        // one more of them never fits, even without the tail
        if max_with_tail != 0
            && max_with_tail != size
            && tail_sum[size - max_with_tail - 1] - tail_sum[size] - *b as f64 > feastol
        {
            for (i, w) in weights.iter_mut().enumerate() {
                *w = (i < size && *w != 0) as i64;
            }
            *b = max_with_tail as i64;
            return;
        }
    }
}

impl Knapsack {
    /// The i-th largest weight
    fn w(&self, i: usize) -> f64 {
        self.terms[self.order[i] as usize].weight
    }

    fn set_w(&mut self, i: usize, weight: f64) {
        self.terms[self.order[i] as usize].weight = weight;
    }

    fn sort(&mut self) {
        let terms = &self.terms;
        pdqsort(&mut self.order, |&i, &j| terms[i as usize].weight > terms[j as usize].weight);
    }

    fn is_redundant(&self, feastol: f64) -> bool {
        self.weight_sum - self.capacity <= feastol
    }

    fn statistics(&self, feastol: f64) -> Stats {
        let mut s = Stats { num_large: self.terms.len(), ..Default::default() };
        let mut min_weight = INF;
        for i in (0..self.terms.len()).rev() {
            let weight = self.w(i);
            if weight == 0.0 {
                s.num_large -= 1;
                continue;
            }
            s.num_nonzeros += 1;
            if 2.0 * weight - self.capacity > feastol {
                continue;
            }
            s.num_small += 1;
            s.num_large -= 1;
            s.small_sum += weight;
            if s.num_small == 1 {
                min_weight = weight;
                s.second_smallest = weight;
            } else if s.second_smallest == min_weight && weight != min_weight {
                s.second_smallest = weight;
            }
        }
        if s.num_small >= 2 {
            let two_smallest = min_weight + self.w(s.num_nonzeros - 2);
            s.second_smallest =
                if s.second_smallest == min_weight { two_smallest } else { std_min(s.second_smallest, two_smallest) };
        }
        s
    }

    fn prefix_sums(&self, num_nonzeros: usize) -> Vec<CDouble> {
        let mut sums = vec![CDouble::from(0.0); num_nonzeros + 1];
        for i in 0..num_nonzeros {
            sums[i + 1] = sums[i] + self.w(i);
        }
        sums
    }

    fn tighten_capacity(&mut self, capacity: CDouble, feastol: f64) -> bool {
        let tighter = !(self.capacity - capacity <= feastol);
        if tighter {
            self.capacity = capacity;
        }
        tighter
    }

    fn increase_weight(&mut self, i: usize, weight: f64, feastol: f64) -> bool {
        let old = self.w(i);
        if weight - old <= feastol {
            return false;
        }
        self.weight_sum += CDouble::from(weight) - old;
        self.set_w(i, weight);
        true
    }

    /// tightenRhs: no three of the first four items of 8.5 a + 8 b + 7.5 c +
    /// 7 d + 2 e <= 20 fit together, so the capacity is 8.5 + 8 + 2
    fn tighten_rhs(&mut self, feastol: f64, changed: &mut bool) -> Stats {
        let stats = self.statistics(feastol);
        if self.w(0) - self.capacity >= -feastol {
            // never less than the largest weight
            return stats;
        }
        let sums = self.prefix_sums(stats.num_nonzeros);
        let bound = bound_activity(&sums, 0, stats.num_nonzeros, self.capacity, feastol);
        if !self.tighten_capacity(bound, feastol) {
            return stats;
        }
        *changed = true;
        self.statistics(feastol)
    }

    /// liftLargeKnapsackWeights: of the large items from start on, each by
    /// what is left for the small items at most if it is selected
    fn lift_large_weights(&mut self, stats: &Stats, start: usize, feastol: f64, changed: &mut bool) {
        let (capacity, small_sum) = (self.capacity, stats.small_sum);
        let min_weight = self.w(stats.num_nonzeros - 1);
        let second_min_weight = self.w(stats.num_nonzeros - 2);
        for i in start..stats.num_large {
            let weight = self.w(i);
            let new_weight = if CDouble::from(weight) + min_weight - capacity > feastol {
                // no small item fits with it
                capacity
            } else if CDouble::from(weight) + stats.second_smallest - capacity > feastol {
                // the smallest one alone at most
                capacity - min_weight
            } else if stats.num_small >= 2 && weight + small_sum - self.w(stats.num_large) - capacity > feastol {
                // at least two are left out
                capacity - small_sum + min_weight + second_min_weight
            } else if weight + small_sum - capacity > feastol && weight + small_sum - min_weight - capacity < -feastol {
                // at least one is left out
                capacity - small_sum + min_weight
            } else if weight + small_sum - capacity < -feastol {
                // all of them fit
                capacity - small_sum
            } else {
                continue;
            };
            *changed |= self.increase_weight(i, new_weight.to_f64(), feastol);
        }
    }

    /// liftKnapsackWeights: true if no two items fit together, and the row has
    /// become a clique
    fn lift_weights(&mut self, stats: &Stats, feastol: f64, changed: &mut bool) -> bool {
        let n = stats.num_nonzeros;
        if n < 2 {
            return false;
        }
        let capacity = self.capacity;
        if CDouble::from(self.w(n - 1)) + self.w(n - 2) - capacity > feastol {
            let mut weight_sum = 0.0;
            for term in self.terms.iter_mut().filter(|t| t.weight != 0.0) {
                *changed |= term.weight != 1.0;
                term.weight = 1.0;
                weight_sum += 1.0;
            }
            *changed |= capacity != 1.0;
            self.capacity = 1.0.into();
            self.weight_sum = weight_sum.into();
            return true;
        }
        // At most one of the largest items that do not fit together pairwise
        // is selected, so each of them can be lifted by the weights of the
        // others, which do not change
        let mut num_conflicting = 1;
        while n > num_conflicting
            && CDouble::from(self.w(num_conflicting - 1)) + self.w(num_conflicting) - capacity > feastol
        {
            num_conflicting += 1;
        }
        // the activity bound takes linear time: for the largest ones only
        let num_exact = num_conflicting.min(32);
        let sums = self.prefix_sums(n);
        // the first item that fits with the current one: never further right
        let mut first = n;
        for i in 0..num_exact {
            let residual = capacity - self.w(i);
            while first > num_conflicting && self.w(first - 1) - residual <= feastol {
                first -= 1;
            }
            let max_activity = bound_activity(&sums, first, n, residual, feastol);
            *changed |= self.increase_weight(i, (capacity - max_activity).to_f64(), feastol);
        }
        if num_conflicting > num_exact {
            self.lift_large_weights(stats, num_exact, feastol, changed);
        }
        false
    }

    /// gcdSimplify, for integral weights
    fn gcd_simplify(&mut self, feastol: f64) -> bool {
        let mut weights: Vec<i64> = (0..self.terms.len()).map(|i| self.w(i) as i64).collect();
        let old_b = self.capacity.to_f64() as i64;
        let mut b = old_b;
        gcd_remove_tail(&mut weights, &mut b, feastol);
        while gcd_all_but_one(&mut weights, &mut b) {}
        if b == old_b {
            return false;
        }
        self.weight_sum = 0.0.into();
        for (i, &w) in weights.iter().enumerate() {
            self.set_w(i, w as f64);
            self.weight_sum += w as f64;
        }
        self.capacity = (b as f64).into();
        true
    }

    /// tryNormaliseConditionalKnapsack: with the largest or the smallest item
    /// as pivot, 8 a + 5 b + 4 c + 4 d + 3 e <= 13 is
    /// 2 a + b + c + d + e <= 3, if always the same number of the others fit
    /// with the pivot, and without it
    fn normalise_conditional(&mut self, stats: &Stats, feastol: f64, changed: &mut bool) -> bool {
        let n = stats.num_nonzeros;
        if n < 3 {
            return false;
        }
        for pivot in [0, n - 1] {
            let largest_start = (pivot == 0) as usize;
            let smallest_start = largest_start + n - 2;
            let pivot_weight = self.w(pivot);
            let mut largest_sums = vec![CDouble::from(0.0)];
            // so many of the other items fit, whichever they are; None if
            // that depends on them
            let mut item_limit = |capacity: CDouble| {
                if capacity < feastol {
                    return None;
                }
                let mut smallest_sum = CDouble::from(0.0);
                for i in 0..n - 1 {
                    if largest_sums.len() == i + 1 {
                        largest_sums.push(largest_sums[i] + self.w(largest_start + i));
                    }
                    smallest_sum += self.w(smallest_start - i);
                    if largest_sums[i + 1] - capacity > 0.0 {
                        return (smallest_sum - capacity > feastol).then_some(i);
                    }
                }
                Some(n - 1)
            };
            let Some(without) = item_limit(self.capacity) else { continue };
            let Some(with) = item_limit(self.capacity - pivot_weight) else { continue };
            let new_weight = without as f64 - with as f64;
            if pivot_weight == new_weight {
                continue;
            }
            // only if the LP relaxation does not get weaker: a part of the
            // pivot and the largest of the others
            if new_weight > 1.0
                && (with..without).any(|i| {
                    let others = (without - i) as f64;
                    (self.capacity - largest_sums[i]) * new_weight - CDouble::from(pivot_weight) * others < 0.0
                })
            {
                continue;
            }
            for term in self.terms.iter_mut().filter(|t| t.weight != 0.0) {
                term.weight = 1.0;
            }
            self.set_w(pivot, new_weight);
            self.weight_sum = CDouble::from((n - 1) as f64) + new_weight;
            self.capacity = (without as f64).into();
            *changed = true;
            return true;
        }
        false
    }

    /// tryNormaliseKnapsack: 11 a + 5 b + 5 c + 4 d + 4 e <= 11 is
    /// 2 a + b + c + d + e <= 2, if the largest items fill the knapsack and
    /// always the same number of the others fit
    fn normalise(&mut self, stats: &Stats, feastol: f64, changed: &mut bool) -> bool {
        if stats.num_large == 0 {
            return false;
        }
        let n = stats.num_nonzeros;
        if stats.num_small == 0 || (self.w(stats.num_large - 1) == 1.0 && self.w(n - 1) == 1.0) {
            return true;
        }
        let mut num_max = 0;
        while num_max != stats.num_large && self.capacity == self.w(num_max) {
            num_max += 1;
        }
        // the smallest item must not nearly fit with those
        if num_max == 0 || CDouble::from(self.w(num_max - 1)) + self.w(n - 1) - self.capacity <= feastol {
            return false;
        }

        let mut exceed_sum = CDouble::from(0.0);
        let mut v = num_max;
        while v != n && exceed_sum - self.capacity <= 0.0 {
            exceed_sum += self.w(v);
            v += 1;
        }
        let exceed_gap = exceed_sum - self.capacity;
        let mut max_items = n - num_max;
        if exceed_gap > 0.0 {
            if exceed_gap <= feastol {
                return false;
            }
            let num_exceed = v - num_max;
            if v != n {
                // do the same number of the smallest ones exceed it as well?
                let mut sum = CDouble::from(0.0);
                for i in (n - num_exceed..n).rev() {
                    sum += self.w(i);
                }
                if !(sum - self.capacity > feastol) {
                    return false;
                }
            }
            max_items = num_exceed - 1;
        }

        // the LP relaxation must not get weaker: the largest of the others
        // fits so many times
        let max_items = max_items as f64;
        if CDouble::from(self.w(num_max)) * max_items - self.capacity > 0.0 {
            return false;
        }
        if self.capacity == max_items && self.w(num_max) == 1.0 && self.w(n - 1) == 1.0 {
            return true;
        }
        *changed = true;
        for i in 0..n {
            let weight = if i < num_max { max_items } else { 1.0 };
            self.weight_sum -= CDouble::from(self.w(i)) - weight;
            self.set_w(i, weight);
        }
        self.capacity = max_items.into();
        true
    }

    /// strengthenTwoWeightKnapsack: with 0, 1 and 2 of the large items of
    /// 12 a + 12 b + 7 c + 7 d + 7 e <= 25, 3, 1 and 0 of the small ones fit:
    /// the activity is at most 24, and then 8 is a valid small weight
    fn strengthen_two_weights(&mut self, stats: &Stats, feastol: f64, changed: &mut bool) {
        let n = stats.num_nonzeros;
        if n < 2 {
            return;
        }
        let (large, small) = (self.w(0), self.w(n - 1));
        if large == small || (0..n).any(|i| self.w(i) != large && self.w(i) != small) {
            return;
        }
        let num_large = (0..n).filter(|&i| self.w(i) == large).count();
        let num_small = n - num_large;
        // by the number of large items: how many small ones fit
        let mut max_small = Vec::with_capacity(num_large + 1);
        let mut max_activity = CDouble::from(0.0);
        let mut count = num_small;
        for i in 0..=num_large {
            let large_sum = CDouble::from(large) * i as f64;
            if large_sum - self.capacity > feastol {
                break;
            }
            while count > 0 && large_sum + CDouble::from(small) * count as f64 - self.capacity > feastol {
                count -= 1;
            }
            max_small.push(count);
            let activity = large_sum + CDouble::from(small) * count as f64;
            if activity - max_activity > 0.0 {
                max_activity = activity;
            }
        }
        *changed |= self.tighten_capacity(max_activity, feastol);

        // lift the weight of the large or of the small items
        let mut large_lift = self.capacity;
        let mut small_lift = self.capacity;
        for (i, &s) in max_small.iter().enumerate() {
            let (i, s) = (i as f64, s as f64);
            let slack = self.capacity - CDouble::from(large) * i - CDouble::from(small) * s;
            if i > 0.0 && slack - large_lift * i < 0.0 {
                large_lift = slack / i;
            }
            if s > 0.0 && slack - small_lift * s < 0.0 {
                small_lift = slack / s;
            }
        }
        let (mut new_large, mut new_small) = (large, small);
        if large_lift > small_lift && large_lift > feastol {
            new_large = (large_lift + large).to_f64();
        } else if small_lift > feastol {
            new_small = (small_lift + small).to_f64();
        }
        if new_large == large && new_small == small {
            return;
        }
        for i in 0..n {
            self.set_w(i, if self.w(i) == large { new_large } else { new_small });
        }
        self.weight_sum = CDouble::from(new_large) * num_large as f64 + CDouble::from(new_small) * num_small as f64;
        *changed = true;
    }

    /// Whether the knapsack has changed, None if it has become redundant
    fn strengthen(&mut self, integral: bool, feastol: f64) -> Option<bool> {
        let mut changed = false;
        // a weight larger than the excess: without the item the row is
        // redundant
        let excess = self.weight_sum - self.capacity;
        for term in &mut self.terms {
            let delta = term.weight - excess;
            if delta <= feastol {
                continue;
            }
            term.weight = excess.to_f64();
            self.capacity -= delta;
            self.weight_sum -= delta;
            changed = true;
        }
        self.order = (0..self.terms.len() as i32).collect();
        self.sort();

        let integral = |k: &Self| integral && k.capacity < i32::MAX as f64;
        if integral(self) {
            changed |= self.gcd_simplify(feastol);
            if self.is_redundant(feastol) {
                return None;
            }
        }

        let mut stats = self.tighten_rhs(feastol, &mut changed);
        let mut lifted = false;
        let is_clique = self.lift_weights(&stats, feastol, &mut lifted);
        changed |= lifted;
        if is_clique {
            return Some(changed);
        }
        if lifted {
            self.sort();
            if integral(self) {
                self.gcd_simplify(feastol);
                if self.is_redundant(feastol) {
                    return None;
                }
            }
            // a small item can have become a large one
            stats = self.statistics(feastol);
        }
        if !self.normalise(&stats, feastol, &mut changed)
            && !self.normalise_conditional(&stats, feastol, &mut changed)
        {
            self.strengthen_two_weights(&stats, feastol, &mut changed);
        }
        Some(changed)
    }
}

impl Presolve<'_> {
    pub(crate) fn strengthen_knapsacks(&mut self) -> R {
        let max_row_size = 1000.max((self.num_col - self.num_deleted_cols) / 20);
        let feastol = self.primal_feastol;
        let (mut num_redundant, mut num_fixed, mut num_strengthened) = (0, 0, 0);
        for row in 0..self.num_row {
            let r = row as usize;
            if self.row_deleted[r] != 0
                || self.rowsize[r] <= 2
                || self.rowsize[r] > max_row_size
                || self.rowsize_integer[r] + self.rowsize_impl_int[r] != self.rowsize[r]
                || self.is_ranged(row)
            {
                continue;
            }
            // a >= row is a knapsack with its signs changed
            let direction = if self.row_upper[r] == INF { -1.0 } else { 1.0 };
            let Some((mut k, integral)) = self.knapsack(row, direction) else { continue };
            if k.capacity < 0.0 {
                if k.capacity < -feastol {
                    return Err(Stop::PrimalInfeasible);
                }
                continue;
            }
            let mut result = None;
            if !k.is_redundant(feastol) {
                if integral {
                    k.capacity = (k.capacity + feastol).floor();
                }
                // items that do not fit
                for term in &mut k.terms {
                    if term.weight - k.capacity <= feastol {
                        continue;
                    }
                    num_fixed += 1;
                    if term.literal % 2 != 0 {
                        self.change_col_upper(term.literal / 2, 0.0)?;
                    } else {
                        self.change_col_lower(term.literal / 2, 1.0)?;
                    }
                    k.weight_sum -= term.weight;
                    term.weight = 0.0;
                }
                if !k.is_redundant(feastol) {
                    result = k.strengthen(integral, feastol);
                }
            }
            match result {
                None => {
                    self.ps.redundant_row(row);
                    self.remove_row(row);
                    num_redundant += 1;
                }
                Some(true) => {
                    self.replace_knapsack(row, direction, &k);
                    num_strengthened += 1;
                }
                Some(false) => {}
            }
        }
        let msg = crate::util::printf::sprintf(
            "Removed %d rows, fixed %d cols, strengthened %d rows\n",
            &[num_redundant.into(), num_fixed.into(), num_strengthened.into()],
        );
        self.log_dev(LOG_INFO, &msg);
        Ok(())
    }

    /// The row times direction as a knapsack, without the columns that are
    /// fixed, and whether its coefficients are integral. None if another
    /// column is not binary, or if all weights are equal
    fn knapsack(&self, row: i32, direction: f64) -> Option<(Knapsack, bool)> {
        let r = row as usize;
        let bound = if direction == 1.0 { self.row_upper[r] } else { -self.row_lower[r] };
        if bound.abs() == INF {
            return None;
        }
        let mut k = Knapsack { capacity: bound.into(), weight_sum: 0.0.into(), terms: Vec::new(), order: Vec::new() };
        let mut integral = true;
        for (col, val) in row_iter!(self, row) {
            let c = col as usize;
            let value = direction * val;
            let weight = value.abs();
            if weight == INF {
                return None;
            }
            integral = integral && value == value.floor();
            let lower = self.col_lower[c];
            if lower == self.col_upper[c] {
                if (value * lower).abs() == INF {
                    return None;
                }
                k.capacity -= CDouble::from(value) * lower;
                continue;
            }
            if lower != 0.0 || self.col_upper[c] != 1.0 {
                return None;
            }
            k.weight_sum += weight;
            k.terms.push(Term { literal: 2 * col + (value > 0.0) as i32, weight });
            if value < 0.0 {
                k.capacity += weight;
            }
        }
        let same = k.terms.iter().all(|t| t.weight == k.terms[0].weight);
        (!same).then_some((k, integral))
    }

    /// changeRow: the knapsack instead of the row
    fn replace_knapsack(&mut self, row: i32, direction: f64, k: &Knapsack) {
        let mut positions = Vec::new();
        let mut w = PreOrder::new(self.rowroot[row as usize]);
        while let Some(pos) = w.next(&self.ar_left, &self.ar_right) {
            positions.push(pos as usize);
        }
        let mut rhs = k.capacity;
        let mut terms = k.terms.iter().peekable();
        for pos in positions {
            let (col, value) = (self.a_col[pos], self.a_value[pos]);
            let lower = self.col_lower[col as usize];
            let Some(term) = terms.next_if(|t| t.literal / 2 == col) else {
                // fixed before, and not in the knapsack
                rhs += direction * value * lower;
                continue;
            };
            let positive = term.literal % 2 == 1;
            if lower == self.col_upper[col as usize] {
                // fixed now: no longer in the row
                rhs -= CDouble::from(term.weight) * if positive { lower } else { 1.0 - lower };
                self.add_to_matrix(row, col, -value);
                continue;
            }
            if !positive {
                rhs -= term.weight;
            }
            let new_value = direction * if positive { term.weight } else { -term.weight };
            if new_value != value {
                self.add_to_matrix(row, col, new_value - value);
            }
        }
        if direction == 1.0 {
            self.change_row_upper(row, rhs.to_f64());
        } else {
            self.change_row_lower(row, -rhs.to_f64());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::util::random::HighsRandom;

    /// The strengthened knapsacks have the same 0/1 points, and none of the
    /// points between two of the old relaxation's is new
    #[test]
    fn strengthened_knapsacks() {
        let mut random = HighsRandom::new(1);
        let mut num_changed = 0;
        for case in 0..20000 {
            let n = 3 + random.integer_below(6) as usize;
            let unit = if case % 2 == 0 { 1.0 } else { 0.5 };
            let max = [6, 12, 40][case % 3];
            let weights: Vec<f64> = (0..n).map(|_| unit * (1 + random.integer_below(max)) as f64).collect();
            let sum: f64 = weights.iter().sum();
            let largest = weights.iter().fold(0.0f64, |a, &b| a.max(b));
            let capacity = largest + unit * random.integer_below(((sum - largest) / unit) as i32 + 1) as f64;
            if capacity >= sum || weights.iter().all(|&w| w == weights[0]) {
                continue;
            }
            let mut k = Knapsack {
                capacity: capacity.into(),
                weight_sum: sum.into(),
                terms: weights.iter().enumerate().map(|(i, &weight)| Term { literal: 2 * i as i32 + 1, weight }).collect(),
                order: Vec::new(),
            };
            let result = k.strengthen(unit == 1.0, 1e-6);
            num_changed += (result == Some(true)) as i32;
            let new_capacity = k.capacity.to_f64();
            for point in 0..1 << n {
                let activity = |w: &dyn Fn(usize) -> f64| (0..n).filter(|i| point >> i & 1 == 1).map(w).sum::<f64>();
                let old = activity(&|i| weights[i]) <= capacity + 1e-6;
                let new = result.is_none() || activity(&|i| k.terms[i].weight) <= new_capacity + 1e-6;
                assert_eq!(old, new, "{weights:?} <= {capacity}, point {point:b}");
            }
        }
        assert!(num_changed > 5000, "{num_changed}");
    }
}
