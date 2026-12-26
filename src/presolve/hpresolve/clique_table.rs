//! HPresolveCliqueTable: keeps the MIP solver's clique table up to date with
//! the reductions of presolve, and derives fixings from it.

use crate::mip::clique::{CliqueTable, CliqueVar};
use crate::mip::cuts::sort::pdqsort;

#[derive(Clone, Copy, PartialEq, Eq)]
enum ColState {
    Active,
    Fixed(bool),
    /// removed, or substituted by another column
    Eliminated,
}

#[derive(Default)]
pub(crate) struct PresolveCliqueTable {
    col_states: Vec<ColState>,
}

/// The cliques with the literal
fn incident_cliques(table: &CliqueTable, v: CliqueVar, out: &mut Vec<i32>) {
    table.inv[v.index()].for_each(|&id, _| out.push(id));
    table.inv2[v.index()].for_each(|&id, _| out.push(id));
}

/// The clique's literals of columns that are neither fixed nor eliminated,
/// without the ones at `skip`
fn active_literals(table: &CliqueTable, id: i32, skip: [i32; 2]) -> Vec<CliqueVar> {
    let c = &table.cliques[id as usize];
    (c.start..c.end)
        .filter(|i| !skip.contains(i))
        .map(|i| table.entries[i as usize])
        .filter(|v| table.col_deleted[v.col() as usize] == 0)
        .collect()
}

/// checkCompactClique: rewrites a clique that has many inactive literals, or
/// only two active ones
fn check_compact_clique(table: &mut CliqueTable, id: i32) {
    let c = table.cliques[id as usize];
    if c.num_active() == 2 || c.num_zero_fixed >= 10.max(c.len() >> 1) {
        let vars = active_literals(table, id, [-1; 2]);
        table.remove_clique_keep_row(id);
        table.do_add_clique(&vars, c.equality, c.origin, false);
    }
}

impl PresolveCliqueTable {
    pub fn rebuild(&mut self, table: &CliqueTable) {
        self.col_states.clear();
        self.col_states.resize(table.col_deleted.len(), ColState::Active);
    }

    /// fixCol: false if infeasible; the fixings of other columns that follow
    /// go to `implied`
    pub fn fix_col(&mut self, table: &mut CliqueTable, col: i32, val: bool, implied: &mut Vec<CliqueVar>) -> bool {
        match self.col_states[col as usize] {
            ColState::Active => {}
            ColState::Eliminated => return true,
            ColState::Fixed(v) => return v == val,
        }
        let first = CliqueVar::new(col, val as i32);
        if table.num_cliques(first) == 0 && table.num_cliques(first.complement()) == 0 {
            self.col_states[col as usize] = ColState::Fixed(val);
            table.col_deleted[col as usize] = 1;
            return true;
        }

        let mut queue = vec![first];
        let mut next = 0;
        let mut incident = Vec::new();
        while next != queue.len() {
            let v = queue[next];
            next += 1;
            match self.col_states[v.col() as usize] {
                ColState::Active => {}
                ColState::Fixed(x) if x != (v.val() != 0) => return false,
                _ => continue,
            }
            self.col_states[v.col() as usize] = ColState::Fixed(v.val() != 0);
            table.col_deleted[v.col() as usize] = 1;
            if v != first {
                implied.push(v);
            }

            // the other literals of its cliques become inactive
            incident.clear();
            incident_cliques(table, v, &mut incident);
            for &id in &incident {
                let c = table.cliques[id as usize];
                if c.start == -1 {
                    continue;
                }
                for i in c.start..c.end {
                    let v2 = table.entries[i as usize];
                    if v2.col() == v.col() {
                        continue;
                    }
                    match self.col_states[v2.col() as usize] {
                        ColState::Fixed(x) if x == (v2.val() != 0) => return false,
                        ColState::Active => queue.push(v2.complement()),
                        _ => {}
                    }
                }
                table.remove_clique(id);
            }

            // its complement leaves its cliques
            incident.clear();
            incident_cliques(table, v.complement(), &mut incident);
            table.inv[v.complement().index()].clear();
            table.inv2[v.complement().index()].clear();
            for &id in &incident {
                let c = &mut table.cliques[id as usize];
                if c.start == -1 {
                    continue;
                }
                c.num_zero_fixed += 1;
                // a smaller clique may be extendable again
                c.maximal = false;
                let active = c.num_active();
                if active <= 1 {
                    if c.equality {
                        if active == 0 {
                            return false;
                        }
                        queue.extend(active_literals(table, id, [-1; 2]).first());
                    }
                    table.remove_clique(id);
                } else if !table.in_presolve_probing {
                    check_compact_clique(table, id);
                }
            }
        }
        true
    }

    /// eliminateCol: the column leaves its cliques
    pub fn eliminate_col(&mut self, table: &mut CliqueTable, col: i32) {
        if self.col_states[col as usize] == ColState::Eliminated {
            return;
        }
        self.col_states[col as usize] = ColState::Eliminated;
        if table.col_deleted[col as usize] != 0 {
            return;
        }
        table.col_deleted[col as usize] = 1;

        let mut incident = Vec::new();
        for val in 0..2 {
            let v = CliqueVar::new(col, val);
            incident_cliques(table, v, &mut incident);
            table.inv[v.index()].clear();
            table.inv2[v.index()].clear();
        }
        pdqsort(&mut incident, |a, b| a < b);

        for id in incident {
            let c = &mut table.cliques[id as usize];
            if c.start == -1 {
                continue;
            }
            c.num_zero_fixed += 1;
            c.origin = -1;
            c.equality = false;
            // a smaller clique may be extendable again
            c.maximal = false;
            if c.num_active() <= 1 {
                table.remove_clique_keep_row(id);
            } else if !table.in_presolve_probing {
                check_compact_clique(table, id);
            }
        }
    }

    /// substituteCol: `subst` is replaced by the literal; false if infeasible
    pub fn substitute_col(
        &mut self,
        table: &mut CliqueTable,
        subst: i32,
        replacement: CliqueVar,
        implied: &mut Vec<CliqueVar>,
    ) -> bool {
        if subst == replacement.col() {
            // by itself: redundant, or infeasible
            return replacement.val() == 1;
        }
        if self.col_states[subst as usize] != ColState::Active {
            return true;
        }
        match self.col_states[replacement.col() as usize] {
            ColState::Active => {}
            ColState::Eliminated => {
                self.eliminate_col(table, subst);
                return true;
            }
            ColState::Fixed(x) => {
                let val = x == (replacement.val() != 0);
                implied.push(CliqueVar::new(subst, val as i32));
                return self.fix_col(table, subst, val, implied);
            }
        }

        // the cliques with both columns: (clique, position of the substituted
        // column, position of the replacement)
        let mut overlaps: Vec<(i32, i32, i32)> = Vec::new();
        for val in 0..2 {
            let v = CliqueVar::new(subst, val);
            table.inv[v.index()].for_each(|&id, &pos| {
                let other = table.inv[replacement.index()]
                    .find(&id)
                    .or_else(|| table.inv[replacement.complement().index()].find(&id));
                if let Some(&other) = other {
                    overlaps.push((id, pos, other));
                }
            });
            table.inv2[v.index()].for_each(|&id, _| {
                let mut pos = table.cliques[id as usize].start;
                let mut other = pos + 1;
                if table.entries[other as usize] == v {
                    std::mem::swap(&mut pos, &mut other);
                }
                if table.entries[other as usize].col() == replacement.col() {
                    overlaps.push((id, pos, other));
                }
            });
        }
        pdqsort(&mut overlaps, |a, b| a.0 < b.0);

        let mut fixings = Vec::new();
        for (id, pos, other) in overlaps {
            if table.cliques[id as usize].start == -1 {
                continue;
            }
            table.cliques[id as usize].origin = -1;
            let equality = table.cliques[id as usize].equality;
            let v = if table.entries[pos as usize].val() != 0 { replacement } else { replacement.complement() };
            let vars = active_literals(table, id, [pos, other]);
            table.remove_clique_keep_row(id);
            if v != table.entries[other as usize] {
                // the clique has the replacement and its complement: one of
                // the two is 1, the other literals are 0
                fixings.extend(vars.iter().map(|v| v.complement()));
                continue;
            }
            // the clique has the replacement twice: it is 0
            fixings.push(v.complement());
            if vars.len() >= 2 {
                table.do_add_clique(&vars, equality, -1, true);
            } else if equality {
                if vars.is_empty() {
                    return false;
                }
                fixings.push(vars[0]);
            }
        }

        table.replace_literal(CliqueVar::new(subst, 1), replacement);
        table.replace_literal(CliqueVar::new(subst, 0), replacement.complement());
        self.col_states[subst as usize] = ColState::Eliminated;
        table.col_deleted[subst as usize] = 1;

        for v in fixings {
            match self.col_states[v.col() as usize] {
                ColState::Active => {}
                ColState::Fixed(x) if x != (v.val() != 0) => return false,
                _ => continue,
            }
            implied.push(v);
            if !self.fix_col(table, v.col(), v.val() != 0, implied) {
                return false;
            }
        }
        true
    }
}
