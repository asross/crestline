//! The MIP reductions: probing (prepareProbing, the
//! probing loop of probing.rs, finaliseProbing, lifting for probing),
//! solution enumeration (enumeration.rs), the substitutions of the conflict graph, variable bounds,
//! implied integers and the scaling of MIP rows and columns.

use super::*;
use crate::mip::clique::CliqueVar;
use crate::mip::cuts::sort::pdqsort;
use crate::presolve::postsolve::EQ;
use std::collections::BTreeMap;

impl Presolve<'_> {
    // ------------------------------------------------------------- probing

    /// prepareProbing: returns firstCall
    pub(crate) fn prepare_probing(&mut self) -> Result<bool, Stop> {
        self.shrink_problem();
        self.to_csc_and_back();
        let nnz = self.num_nonzeros();
        self.cliquetable().set_max_entries(nnz);

        let huge_bound = self.primal_feastol / TINY;
        for i in 0..self.num_col {
            let iu = i as usize;
            if self.impl_col_lower[iu].abs() <= huge_bound && self.impl_col_lower[iu] > self.col_lower[iu] {
                self.change_col_lower(i, self.impl_col_lower[iu])?;
            }
            if self.impl_col_upper[iu].abs() <= huge_bound && self.impl_col_upper[iu] < self.col_upper[iu] {
                self.change_col_upper(i, self.impl_col_upper[iu])?;
            }
        }
        self.sync_model();
        let (infeasible, first_call) = self.host.probing_prepare(nnz, self.offset);
        if infeasible {
            return Err(Stop::PrimalInfeasible);
        }
        Ok(first_call)
    }

    /// finaliseProbing: (numVarsFixed, numBndsTightened, numVarsSubstituted,
    /// liftedNonZeros) added to the counters
    pub(crate) fn finalise_probing(&mut self, first_call: bool, counts: &mut [i32; 4]) -> R {
        let (deleted_rows, extensions) = self.host.finalise_begin(first_call).ok_or(Stop::PrimalInfeasible)?;
        for &delrow in &deleted_rows {
            if self.row_deleted[delrow as usize] == 0 {
                self.remove_row(delrow);
            }
        }
        counts[3] += extensions.len() as i32;
        for &(row, col, val) in &extensions {
            let r = row as usize;
            if self.row_deleted[r] != 0 {
                counts[3] -= 1;
                continue;
            }
            let mut v = 1.0;
            if val == 0 {
                self.row_lower[r] -= 1.0;
                self.row_upper[r] -= 1.0;
                v = -1.0;
            }
            self.add_to_matrix(row, col, v);
        }

        let (dom_lower, dom_upper) = self.host.domain_bounds();
        // The substitutions before the fixed columns are removed, which
        // removes the columns of a substitution with one fixed column too
        // (HiGHS PR #3819; 1.15.1 lost those); and no limit is checked
        // before the end: rows have been deleted that only all fixings and
        // substitutions together make redundant (PR #3220)
        if !HIGHS_1_15 {
            self.apply_conflict_graph_substitutions(&mut counts[2], Some((&dom_lower, &dom_upper)))?;
        }
        for i in 0..self.num_col {
            let iu = i as usize;
            if self.col_deleted[iu] != 0 {
                continue;
            }
            let new_lower_bnd = self.col_lower[iu] < dom_lower[iu];
            let new_upper_bnd = self.col_upper[iu] > dom_upper[iu];
            if new_lower_bnd {
                self.change_col_lower(i, dom_lower[iu])?;
            }
            if new_upper_bnd {
                self.change_col_upper(i, dom_upper[iu])?;
            }
            if dom_lower[iu] == dom_upper[iu] {
                counts[0] += 1;
                self.ps.removed_fixed_col(i, self.col_lower[iu], 0.0, std::iter::empty());
                self.remove_fixed_col_logged(i);
            } else {
                if new_lower_bnd {
                    counts[1] += 1;
                }
                if new_upper_bnd {
                    counts[1] += 1;
                }
            }
            if HIGHS_1_15 {
                self.check_limits()?;
            }
        }

        if HIGHS_1_15 {
            self.apply_conflict_graph_substitutions(&mut counts[2], None)?;
        }
        self.check_limits()
    }

    /// `domain`: the global domain's bounds when they are not in the model
    /// yet (finaliseProbing). A substitution with a column fixed there is
    /// skipped, as the fixing is applied after the substitutions
    pub(crate) fn apply_conflict_graph_substitutions(&mut self, num_del_col: &mut i32, domain: Option<(&[f64], &[f64])>) -> R {
        let fixed = |col: i32| domain.is_some_and(|(l, u)| l[col as usize] == u[col as usize]);
        let subs = self.implications().substitutions.clone();
        for s in &subs {
            if self.col_deleted[s.substcol as usize] != 0 || self.col_deleted[s.staycol as usize] != 0 || fixed(s.substcol) {
                continue;
            }
            *num_del_col += 1;
            let sc = s.substcol as usize;
            self.ps.doubleton_equation(
                -1,
                s.substcol,
                s.staycol,
                1.0,
                -s.scale,
                s.offset,
                self.col_lower[sc],
                self.col_upper[sc],
                0.0,
                false,
                false,
                EQ,
                std::iter::empty(),
            );
            self.mark_col_deleted(s.substcol);
            self.substitute_cols(s.substcol, s.staycol, s.offset, s.scale);
            if HIGHS_1_15 {
                self.check_limits()?;
            }
        }
        self.implications().substitutions.clear();

        let subs = self.cliquetable().substitutions.clone();
        for s in &subs {
            let (substcol, rcol, rval) = (s.substcol, s.replace.col(), s.replace.val());
            if self.col_deleted[substcol as usize] != 0 || self.col_deleted[rcol as usize] != 0 || fixed(substcol) {
                continue;
            }
            let (scale, offset) = if rval == 0 { (-1.0, 1.0) } else { (1.0, 0.0) };
            *num_del_col += 1;
            let sc = substcol as usize;
            self.ps.doubleton_equation(
                -1,
                substcol,
                rcol,
                1.0,
                -scale,
                offset,
                self.col_lower[sc],
                self.col_upper[sc],
                0.0,
                false,
                false,
                EQ,
                std::iter::empty(),
            );
            self.mark_col_deleted(substcol);
            self.substitute_cols(substcol, rcol, offset, scale);
            if HIGHS_1_15 {
                self.check_limits()?;
            }
        }
        self.cliquetable().clear_substitutions();
        Ok(())
    }

    /// Runs a probing or enumeration step (profiling clock 0 or 1), during
    /// which the clique table keeps the literals of its cliques in place
    /// (PresolveProbingScope)
    fn probing_scope(&mut self, clock: i32, step: impl FnOnce(&mut Self) -> R) -> R {
        self.host.profiling(true, clock);
        self.cliquetable().in_presolve_probing = true;
        let r = step(self);
        self.cliquetable().in_presolve_probing = false;
        self.host.profiling(false, clock);
        r
    }

    pub(crate) fn run_probing(&mut self) -> R {
        self.probing_scope(0, Self::run_probing_step)
    }

    fn run_probing_step(&mut self) -> R {
        self.probing_early_abort = false;
        let old_num_probed = self.num_probed;
        let first_call = self.prepare_probing()?;

        if !self.probing_loop()? {
            // no binaries
            return self.check_limits();
        }

        let mut counts = [0i32; 4];
        self.finalise_probing(first_call, &mut counts)?;
        self.probing_num_del_col += counts[2];

        let msg = crate::util::printf::sprintf(
            "%d probing evaluations: %d deleted rows, %d deleted columns, %d lifted nonzeros\n",
            &[
                (self.num_probed - old_num_probed).into(),
                self.num_deleted_rows.into(),
                self.num_deleted_cols.into(),
                counts[3].into(),
            ],
        );
        self.log_dev(LOG_INFO, &msg);

        if self.opt.mip_lifting_for_probing != -1 {
            if self.num_deleted_rows == 0 && self.num_deleted_cols == 0 && counts[3] == 0 {
                self.lifting_for_probing()?;
            }
            self.lifting.clear();
        }
        self.check_limits()
    }

    fn lifting_for_probing(&mut self) -> R {
        // (row, clique of (col, val, coef), score, nfill)
        let mut liftingtable: Vec<(i32, Vec<((i32, i32), f64)>, f64, i32)> = Vec::with_capacity(self.lifting.len());
        let mut bestscoretotal = -INF;
        let fillallowed = self.opt.mip_lifting_for_probing > 0;
        let (dom_lower, dom_upper) = self.host.domain_bounds();
        let mut coefficients: BTreeMap<(i32, i32), (f64, i32)> = BTreeMap::new();
        let mut numrowsremoved = 0usize;
        let order: Vec<i32> = self.lifting.order.iter().rev().copied().collect();

        for &row in &order {
            let r = row as usize;
            if self.row_deleted[r] != 0 {
                continue;
            }
            let dense = self.rowsize[r] > 1000.max((self.num_col - self.num_deleted_cols) / 20);
            let tree = match self.lifting.trees[r].take() {
                Some(t) => t,
                None => continue,
            };
            let mut isredundant = false;
            let mut entries: Vec<((i32, i32), f64)> = Vec::new();
            tree.for_each(|k, &coef| entries.push((*k, coef)));
            for &((col, val), coef) in &entries {
                let pos = self.find_nonzero(row, col);
                isredundant = isredundant || tree.contains(&(col, 1 - val));
                let cu = col as usize;
                if !dense
                    && (fillallowed || pos != -1)
                    && self.col_deleted[cu] == 0
                    && dom_lower[cu] != dom_upper[cu]
                {
                    coefficients.insert((col, val), (coef, pos));
                }
            }
            self.lifting.trees[r] = Some(tree);

            if isredundant {
                numrowsremoved += 1;
                self.ps.redundant_row(row);
                self.remove_row(row);
                coefficients.clear();
                self.check_limits()?;
                continue;
            }
            if coefficients.is_empty() {
                continue;
            }

            let coeff_diff = |s: &Self, newvalue: f64, nzpos: i32| -> f64 {
                (newvalue - if nzpos == -1 { 0.0 } else { s.a_value[nzpos as usize] }).abs()
            };
            let mut bestclique: Vec<((i32, i32), f64)> = Vec::new();
            let mut bestscore = -INF;
            let mut bestnfill = 0;
            let mut candidates: Vec<(i32, i32)> = Vec::with_capacity(coefficients.len());
            for (&k, &(coef, pos)) in &coefficients {
                candidates.push(k);
                let score = coeff_diff(self, coef, pos);
                if score > bestscore {
                    bestscore = score;
                    bestnfill = if pos == -1 { 1 } else { 0 };
                    bestclique = vec![(k, coef)];
                }
            }
            if candidates.len() > 1 {
                let vars: Vec<CliqueVar> = candidates.iter().map(|&(c, v)| CliqueVar::new(c, v)).collect();
                let cliques: Vec<Vec<(i32, i32)>> = self
                    .cliquetable()
                    .compute_maximal_cliques(&vars, self.primal_feastol)
                    .iter()
                    .map(|c| c.iter().map(|v| (v.col(), v.val())).collect())
                    .collect();
                for clique in &cliques {
                    let mut score = CDouble::from(0.0);
                    let mut nfill = 0;
                    for cv in clique {
                        let (coef, pos) = *coefficients.entry(*cv).or_insert((0.0, 0));
                        score += coeff_diff(self, coef, pos);
                        if pos == -1 {
                            nfill += 1;
                        }
                    }
                    if score > bestscore {
                        bestscore = score.to_f64();
                        bestnfill = nfill;
                        bestclique.clear();
                        for cv in clique {
                            let coef = coefficients.entry(*cv).or_insert((0.0, 0)).0;
                            bestclique.push((*cv, coef));
                        }
                    }
                }
            }
            bestscoretotal = std_max(bestscoretotal, bestscore);
            liftingtable.push((row, bestclique, bestscore, bestnfill));
            coefficients.clear();
        }

        let overall = |score: f64, numelms: i32, numfillin: i32| -> f64 {
            let weight = 0.5;
            weight.mul_add_c(score / bestscoretotal, (1.0 - weight) * (numelms - numfillin) as f64 / numelms as f64)
        };
        let mut idx: Vec<usize> = (0..liftingtable.len()).collect();
        pdqsort(&mut idx, |&a, &b| {
            let o1 = &liftingtable[a];
            let o2 = &liftingtable[b];
            let s1 = overall(o1.2, o1.1.len() as i32, o1.3);
            let s2 = overall(o2.2, o2.1.len() as i32, o2.3);
            if s1 == s2 {
                o1.0 < o2.0
            } else {
                s1 > s2
            }
        });

        let mut nfill = 0usize;
        let mut nmod = 0usize;
        let mut numrowsmodified = 0usize;
        let maxnfill = (10 * liftingtable.len()).max(self.num_nonzeros() as usize / 100);
        for &li in &idx {
            let (row, ref bestclique, _, newfill) = liftingtable[li];
            let newfill = newfill as usize;
            if nfill + newfill > maxnfill {
                break;
            }
            nfill += newfill;
            nmod += bestclique.len() - newfill;
            let mut update = CDouble::from(0.0);
            for &((col, val), coeff) in bestclique {
                self.add_to_matrix(row, col, coeff);
                if val == 0 {
                    update += coeff;
                }
            }
            numrowsmodified += 1;
            let r = row as usize;
            if self.row_lower[r] != -INF {
                self.row_lower[r] += update.to_f64();
            }
            if self.row_upper[r] != INF {
                self.row_upper[r] += update.to_f64();
            }
        }

        let msg = crate::util::printf::sprintf(
            "Lifting for probing removed %d and modified %d row(s), added %d new and modified %d existing nonzero(s)\n",
            &[
                (numrowsremoved as i32).into(),
                (numrowsmodified as i32).into(),
                (nfill as i32).into(),
                (nmod as i32).into(),
            ],
        );
        self.log_dev(LOG_INFO, &msg);
        Ok(())
    }

    pub(crate) fn enumerate_solutions(&mut self) -> R {
        self.probing_scope(1, Self::enumerate_solutions_step)
    }

    fn enumerate_solutions_step(&mut self) -> R {
        let first_call = self.prepare_probing()?;
        self.enumeration_loop()?;
        let mut counts = [0i32; 4];
        self.finalise_probing(first_call, &mut counts)?;
        if counts[0] > 0 || counts[1] > 0 || counts[2] > 0 {
            let msg = crate::util::printf::sprintf(
                "Enumeration presolve fixed %d columns, tightened %d bounds and performed %d substitutions\n",
                &[counts[0].into(), counts[1].into(), counts[2].into()],
            );
            self.log_dev(LOG_INFO, &msg);
        }
        self.check_limits()
    }

    pub(crate) fn extract_var_bounds(&mut self, row: i32) {
        let r = row as usize;
        if self.mip.is_none() || self.rowsize[r] <= 1 || self.rowsize_integer[r] == 0 {
            return;
        }
        let num_inf_sum_lower = self.implied_row_bounds.num_inf_sum_lower(row);
        let num_inf_sum_upper = self.implied_row_bounds.num_inf_sum_upper(row);
        let mut use_lhs = self.row_lower[r] != -INF && num_inf_sum_upper <= 1;
        let mut use_rhs = self.row_upper[r] != INF && num_inf_sum_lower <= 1;
        if !use_lhs && !use_rhs {
            return;
        }
        let feastol = self.mip.expect("MIP presolve").feastol;
        let mut bin_col = -1;
        let mut bin_coef = 0.0;
        for (ci, v) in row_iter!(self, row) {
            let c = ci as usize;
            if self.col_lower[c] == self.col_upper[c] {
                continue;
            }
            if self.integrality[c] == INTEGER && self.col_lower[c] == 0.0 && self.col_upper[c] == 1.0 {
                if bin_col != -1 {
                    return;
                }
                bin_col = ci;
                bin_coef = v;
            }
        }
        if bin_col == -1 {
            return;
        }
        let mut w = PreOrder::new(self.rowroot[r]);
        while let Some(p) = w.next(&self.ar_left, &self.ar_right) {
            let ci = self.a_col[p];
            let v = self.a_value[p];
            let c = ci as usize;
            if self.col_lower[c] == self.col_upper[c] {
                continue;
            }
            if ci == bin_col {
                continue;
            }
            let mut vlb_constant = -INF;
            if use_lhs {
                let residual = self.implied_row_bounds.residual_sum_upper(row, ci, v, bin_col, bin_coef, 0.0, &rb!(self));
                if residual != INF {
                    vlb_constant = ((CDouble::from(self.row_lower[r]) - residual) / v.abs()).to_f64();
                    use_lhs = num_inf_sum_upper == 0;
                }
            }
            let mut vub_constant = INF;
            if use_rhs {
                let residual = self.implied_row_bounds.residual_sum_lower(row, ci, v, bin_col, bin_coef, 0.0, &rb!(self));
                if residual != -INF {
                    vub_constant = ((CDouble::from(self.row_upper[r]) - residual) / v.abs()).to_f64();
                    use_rhs = num_inf_sum_lower == 0;
                }
            }
            if v < 0.0 {
                vlb_constant *= -1.0;
                vub_constant *= -1.0;
                std::mem::swap(&mut vlb_constant, &mut vub_constant);
            }
            let vb_coef = -bin_coef / v;
            let is_int = self.integrality[c] != CONTINUOUS;
            // a one-sided row of the two columns only can be rewritten
            let origin = if self.rowsize[r] == 2 && !self.is_ranged(row) { row } else { -1 };
            if vlb_constant != -INF {
                self.implications().add_vlb(ci, bin_col, vb_coef, vlb_constant, self.col_lower[c], is_int, feastol, origin);
            }
            if vub_constant != INF {
                self.implications().add_vub(ci, bin_col, vb_coef, vub_constant, self.col_upper[c], is_int, feastol, origin);
            }
            if !use_lhs && !use_rhs {
                break;
            }
        }
    }

    pub(crate) fn detect_implied_integers(&mut self) -> R {
        for col in 0..self.num_col {
            self.convert_implied_integer(col, -1, false)?;
        }
        Ok(())
    }

    pub(crate) fn scale_mip(&mut self) -> R {
        for i in 0..self.num_row {
            let iu = i as usize;
            if self.row_deleted[iu] != 0
                || self.rowsize[iu] < 1
                || self.rowsize_integer[iu] + self.rowsize_impl_int[iu] == self.rowsize[iu]
            {
                continue;
            }
            self.store_row(i);
            let mut max_abs_val = 0.0f64;
            for j in 0..self.rp_len {
                let nz_pos = self.rowpositions[j] as usize;
                if self.integrality[self.a_col[nz_pos] as usize] != CONTINUOUS {
                    continue;
                }
                max_abs_val = std_max(self.a_value[nz_pos].abs(), max_abs_val);
            }
            let mut scale = (-max_abs_val.log2()).round().exp2();
            if scale == 1.0 {
                continue;
            }
            if self.row_upper[iu] == INF {
                scale = -scale;
            }
            self.scale_stored_row(i, scale, false);
        }
        for i in 0..self.num_col {
            let iu = i as usize;
            if self.col_deleted[iu] != 0 || self.colsize[iu] < 1 || self.integrality[iu] != CONTINUOUS {
                continue;
            }
            let mut max_abs_val = 0.0f64;
            for (_, v) in col_iter!(self, i) {
                max_abs_val = std_max(v.abs(), max_abs_val);
            }
            let scale = (-max_abs_val.log2()).round().exp2();
            if scale == 1.0 {
                continue;
            }
            self.transform_column(i, scale, 0.0)?;
        }
        Ok(())
    }
}
