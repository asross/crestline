//! A direct KKT solver for the initial iterations (HiGHS's IPX has none, its
//! HiPO does): a sparse factorization of the augmented system
//!
//!   K = [ G  A' ]
//!       [ A  -W ]
//!
//! and iterative refinement. AI = [A I], G is the diagonal of the KKT system
//! for the columns of A, and W its inverse for the slack columns, which are
//! eliminated.
//!
//! K is quasidefinite, so K = L*S*L' with S = +-1 exists in any order
//! [Vanderbei 1995]. That of approximate minimum degree [Amestoy, Davis, Duff
//! 1996] is used. The factor is computed by the multifrontal method [Liu
//! 1992] on supernodes, which are merged where that adds few zeros [Ashcraft,
//! Grimes 1989], so that most of the work is dense products.

use super::iterate::Iterate;
use super::kkt::{inverse_diagonal, KktSolver};
use super::lu::LuResult;
use super::model::Model;
use super::sparse_matrix::{dot_column, scatter_column};
use super::{Info, Int, ERROR_CR_NO_PROGRESS};
use crate::util::fma::ClangFma;

const NONE: u32 = u32::MAX;

/// The direct solver is for LPs where a factorization takes no more floating
/// point operations than this
const MAX_FLOPS: f64 = 1e10;

/// The elimination order of the nodes of a graph, given by the neighbours
/// `adj[ptr[i]..ptr[i + 1]]` of each node i, that minimizes an upper bound of
/// the degree at each step
fn minimum_degree(ptr: &[usize], adj: &[u32]) -> Vec<u32> {
    let n = ptr.len() - 1;
    // The quotient graph. A node is a variable until it is eliminated; then it
    // is an element, which stands for the clique of the variables next to it.
    // vars: the variables next to a variable or element; elems: the elements
    // next to a variable. Entries that are gone are skipped, not removed.
    let mut vars: Vec<Vec<u32>> = (0..n).map(|i| adj[ptr[i]..ptr[i + 1]].to_vec()).collect();
    let mut elems: Vec<Vec<u32>> = vec![Vec::new(); n];
    // the number of nodes a variable stands for (0: eliminated or merged)
    let mut weight = vec![1u32; n];
    let mut alive = vec![false; n]; // the elements not absorbed by others
    let mut size = vec![0u32; n]; // of an element: the weight of its variables
    let mut outside = vec![0u32; n]; // and of those not next to the pivot
    let mut seen = vec![0u32; n]; // the last pivot that `outside` is for
    let mut tag = vec![0u32; n]; // the last pivot this variable was next to
    let mut mark = vec![0u32; n];
    let mut num_marks = 0;
    // the nodes merged into one, as a list
    let mut next_member = vec![NONE; n];
    let mut last_member: Vec<u32> = (0..n as u32).collect();

    // the variables by degree, in doubly linked lists
    let mut degree: Vec<usize> = ptr.windows(2).map(|p| p[1] - p[0]).collect();
    let mut head = vec![NONE; n];
    let mut next = vec![NONE; n];
    let mut prev = vec![NONE; n];
    fn link(i: usize, d: usize, head: &mut [u32], next: &mut [u32], prev: &mut [u32]) {
        next[i] = head[d];
        prev[i] = NONE;
        if head[d] != NONE {
            prev[head[d] as usize] = i as u32;
        }
        head[d] = i as u32;
    }
    fn unlink(i: usize, d: usize, head: &mut [u32], next: &mut [u32], prev: &mut [u32]) {
        if prev[i] == NONE {
            head[d] = next[i];
        } else {
            next[prev[i] as usize] = next[i];
        }
        if next[i] != NONE {
            prev[next[i] as usize] = prev[i];
        }
    }

    // nodes next to very many others go last, and count for nothing before
    let dense = (10.0 * (n as f64).sqrt()).max(16.0) as usize;
    let mut last: Vec<u32> = (0..n as u32).filter(|&i| degree[i as usize] > dense).collect();
    last.sort_by_key(|&i| degree[i as usize]);
    for &i in &last {
        weight[i as usize] = 0;
    }
    for i in (0..n).rev() {
        if weight[i] > 0 {
            link(i, degree[i], &mut head, &mut next, &mut prev);
        }
    }

    let mut order = Vec::with_capacity(n);
    let mut left = (n - last.len()) as u32; // not eliminated yet
    let mut min_degree = 0;
    let mut step = 0;
    let mut hashes: Vec<(u64, u32)> = Vec::new();
    while left > 0 {
        while head[min_degree] == NONE {
            min_degree += 1;
        }
        let me = head[min_degree] as usize;
        unlink(me, min_degree, &mut head, &mut next, &mut prev);
        step += 1;

        // the variables next to the pivot, also through elements, which the
        // new element absorbs
        let mut near: Vec<u32> = Vec::new();
        tag[me] = step;
        let mut add = |list: Vec<u32>| {
            for i in list {
                if weight[i as usize] > 0 && tag[i as usize] != step {
                    tag[i as usize] = step;
                    near.push(i);
                }
            }
        };
        add(std::mem::take(&mut vars[me]));
        for e in std::mem::take(&mut elems[me]) {
            if std::mem::take(&mut alive[e as usize]) {
                add(std::mem::take(&mut vars[e as usize]));
            }
        }
        left -= std::mem::take(&mut weight[me]);

        for &i in &near {
            for &e in &elems[i as usize] {
                let e = e as usize;
                if alive[e] {
                    if seen[e] != step {
                        seen[e] = step;
                        outside[e] = size[e];
                    }
                    outside[e] -= weight[i as usize];
                }
            }
        }

        // new degrees, without the part from the new element
        let mut near_weight: u32 = near.iter().map(|&i| weight[i as usize]).sum();
        hashes.clear();
        for &i in &near {
            let iu = i as usize;
            unlink(iu, degree[iu], &mut head, &mut next, &mut prev);
            let (mut d, mut hash) = (0, me as u64);
            elems[iu].retain(|&e| {
                let e = e as usize;
                if alive[e] && outside[e] == 0 {
                    alive[e] = false; // part of the new element
                    vars[e] = Vec::new();
                }
                if alive[e] {
                    d += outside[e] as usize;
                    hash += e as u64;
                }
                alive[e]
            });
            let mut own = std::mem::take(&mut vars[iu]);
            own.retain(|&j| {
                let keep = weight[j as usize] > 0 && tag[j as usize] != step;
                if keep {
                    d += weight[j as usize] as usize;
                    hash += j as u64;
                }
                keep
            });
            vars[iu] = own;
            if d == 0 {
                // next to nothing else: eliminated right after the pivot
                near_weight -= weight[iu];
                left -= std::mem::take(&mut weight[iu]);
                next_member[last_member[me] as usize] = i;
                last_member[me] = last_member[iu];
            } else {
                degree[iu] = degree[iu].min(d);
                elems[iu].push(me as u32);
                hashes.push((hash, i));
            }
        }

        // merge the variables with the same neighbours
        hashes.sort_unstable();
        for same in hashes.chunk_by(|a, b| a.0 == b.0) {
            for (k, &(_, i)) in same.iter().enumerate() {
                let iu = i as usize;
                if weight[iu] == 0 || k + 1 == same.len() {
                    continue;
                }
                num_marks += 1;
                for &j in elems[iu].iter().chain(&vars[iu]) {
                    mark[j as usize] = num_marks;
                }
                for &(_, j) in &same[k + 1..] {
                    let ju = j as usize;
                    if weight[ju] > 0
                        && (elems[ju].len(), vars[ju].len()) == (elems[iu].len(), vars[iu].len())
                        && elems[ju].iter().chain(&vars[ju]).all(|&x| mark[x as usize] == num_marks)
                    {
                        weight[iu] += std::mem::take(&mut weight[ju]);
                        next_member[last_member[iu] as usize] = j;
                        last_member[iu] = last_member[ju];
                        elems[ju] = Vec::new();
                        vars[ju] = Vec::new();
                    }
                }
            }
        }

        near.retain(|&i| weight[i as usize] > 0);
        for &i in &near {
            let iu = i as usize;
            let d = (degree[iu] + (near_weight - weight[iu]) as usize).min((left - weight[iu]) as usize);
            degree[iu] = d;
            link(iu, d, &mut head, &mut next, &mut prev);
            min_degree = min_degree.min(d);
        }
        alive[me] = near_weight > 0;
        size[me] = near_weight;
        vars[me] = near;
        let mut i = me as u32;
        while i != NONE {
            order.push(i);
            i = next_member[i as usize];
        }
    }
    order.extend(last);
    order
}

/// The elimination order of a symmetric matrix without its diagonal, in
/// postorder, the parents in the elimination tree and the entries below the
/// diagonal per column; None if the factorization takes more than
/// `max_flops`
#[allow(clippy::type_complexity)]
fn order_and_count(ptr: &[usize], adj: &[u32], max_flops: f64) -> Option<(Vec<u32>, Vec<u32>, Vec<u32>, Vec<usize>)> {
    let size = ptr.len() - 1;
    let neighbours = |i: u32| &adj[ptr[i as usize]..ptr[i as usize + 1]];
    let mut order = minimum_degree(&ptr, &adj);

    // elimination tree
    let mut position = vec![0u32; size];
    for (k, &i) in order.iter().enumerate() {
        position[i as usize] = k as u32;
    }
    let mut parent = vec![NONE; size];
    let mut ancestor = vec![NONE; size];
    for k in 0..size as u32 {
        for &r in neighbours(order[k as usize]) {
            let mut i = position[r as usize];
            while i < k {
                let a = std::mem::replace(&mut ancestor[i as usize], k);
                if a == NONE {
                    parent[i as usize] = k;
                    break;
                }
                i = a;
            }
        }
    }

    // in postorder each supernode's columns are consecutive
    let mut child = vec![NONE; size];
    let mut sibling = vec![NONE; size];
    let mut stack = Vec::new();
    for k in (0..size).rev() {
        if parent[k] == NONE {
            stack.push(k as u32);
        } else {
            sibling[k] = std::mem::replace(&mut child[parent[k] as usize], k as u32);
        }
    }
    let mut post = Vec::with_capacity(size);
    while let Some(&k) = stack.last() {
        let c = child[k as usize];
        if c == NONE {
            post.push(k);
            stack.pop();
        } else {
            child[k as usize] = sibling[c as usize];
            stack.push(c);
        }
    }
    for (k, &p) in post.iter().enumerate() {
        ancestor[p as usize] = k as u32;
    }
    parent = post.iter().map(|&p| parent[p as usize]).map(|p| if p == NONE { NONE } else { ancestor[p as usize] }).collect();
    order = post.iter().map(|&p| order[p as usize]).collect();
    for (k, &i) in order.iter().enumerate() {
        position[i as usize] = k as u32;
    }

    // entries below the diagonal per column
    let mut count = vec![0usize; size];
    let mut total = 0usize;
    let mut mark = vec![NONE; size];
    for k in 0..size as u32 {
        mark[k as usize] = k;
        for &r in neighbours(order[k as usize]) {
            let mut i = position[r as usize];
            while i < k && mark[i as usize] != k {
                mark[i as usize] = k;
                count[i as usize] += 1;
                total += 1;
                i = parent[i as usize];
            }
        }
        if total as f64 > max_flops {
            return None;
        }
    }
    let flops: f64 = count.iter().map(|&c| ((c + 1) * (c + 1)) as f64).sum();
    (flops <= max_flops).then_some((order, position, parent, count))
}

/// If the direct solver is for the LP with this matrix (by columns or rows):
/// about how many simplex iterations take as long as it does. It needs some
/// 50 solves with the factor, and a simplex iteration a few passes over
/// vectors of the LP's size
pub fn effort(num_rows: usize, start: &[Int], index: &[Int]) -> Option<usize> {
    let n = start.len() - 1;
    let mut ptr = vec![0usize; n + num_rows + 1];
    for (j, s) in start.windows(2).enumerate() {
        ptr[j + 1] = (s[1] - s[0]) as usize;
    }
    for &i in index {
        ptr[n + i as usize + 1] += 1;
    }
    for k in 0..n + num_rows {
        ptr[k + 1] += ptr[k];
    }
    let mut adj: Vec<u32> = index.iter().map(|&i| n as u32 + i as u32).collect();
    adj.resize(2 * index.len(), 0);
    let mut fill = ptr.clone();
    for (j, s) in start.windows(2).enumerate() {
        for &i in &index[s[0] as usize..s[1] as usize] {
            let f = &mut fill[n + i as usize];
            adj[*f] = j as u32;
            *f += 1;
        }
    }
    let (.., count) = order_and_count(&ptr, &adj, MAX_FLOPS)?;
    Some(50 * count.iter().sum::<usize>() / count.len())
}

/// The factor and what does not change with the weights
pub struct Cholesky {
    /// the node at each position of the factor: a column of A, or n + a row
    order: Vec<u32>,
    num_cols: usize,
    /// where the entries of A and the diagonal go in `values`
    entries: Vec<(usize, f64)>,
    diagonal: Vec<usize>,
    /// The supernodes: their first columns, their rows (first the own
    /// columns), the supernode each updates, and the start of their
    /// columns in `values`, stored with all rows
    first: Vec<u32>,
    rows_start: Vec<usize>,
    rows: Vec<u32>,
    parent: Vec<u32>,
    block: Vec<usize>,
    values: Vec<f64>,
    sign: Vec<f64>,
    work: Vec<f64>,
    x: Vec<f64>,
}

impl Cholesky {
    /// None if a factorization takes more than MAX_FLOPS
    pub fn analyse(model: &Model) -> Option<Cholesky> {
        let (m, n) = (model.rows(), model.cols());
        let (ai, ait) = (model.ai(), model.ait());
        let size = n + m;

        // the graph of K
        let mut ptr = Vec::with_capacity(size + 1);
        let mut adj: Vec<u32> = Vec::with_capacity(2 * ai.entries() as usize);
        ptr.push(0);
        for j in 0..n {
            adj.extend((ai.begin(j)..ai.end(j)).map(|p| (n + ai.index(p)) as u32));
            ptr.push(adj.len());
        }
        for i in 0..m {
            adj.extend((ait.begin(i)..ait.end(i)).map(|p| ait.index(p) as u32).filter(|&j| (j as usize) < n));
            ptr.push(adj.len());
        }
        let neighbours = |i: u32| &adj[ptr[i as usize]..ptr[i as usize + 1]];
        let (order, position, parent, count) = order_and_count(&ptr, &adj, MAX_FLOPS)?;

        // supernodes: (first and last column, rows below, nonzeros)
        let mut nodes: Vec<(usize, usize, usize, usize)> = Vec::new();
        for k in 0..size {
            match nodes.last_mut() {
                Some(s) if parent[k - 1] == k as u32 && count[k - 1] == count[k] + 1 => {
                    *s = (s.0, k, count[k], s.3 + count[k] + 1);
                }
                _ => nodes.push((k, k, count[k], count[k] + 1)),
            }
        }
        let mut merged: Vec<(usize, usize, usize, usize)> = Vec::new();
        for mut s in nodes {
            while let Some(&c) = merged.last() {
                let p = parent[c.1];
                if p == NONE || p as usize > s.1 {
                    break;
                }
                let cols = s.1 - c.0 + 1;
                let (stored, nonzeros) = (cols * (cols + 1) / 2 + cols * s.2, c.3 + s.3);
                let zeros = 1.0 - nonzeros as f64 / stored as f64;
                if !(cols <= 4 || cols <= 16 && zeros < 0.8 || cols <= 48 && zeros < 0.1 || zeros < 0.05) {
                    break;
                }
                s = (c.0, s.1, s.2, nonzeros);
                merged.pop();
            }
            merged.push(s);
        }

        // the rows of each, and where the entries go
        let num = merged.len();
        let mut node_of = vec![0u32; size];
        for (s, node) in merged.iter().enumerate() {
            node_of[node.0..=node.1].fill(s as u32);
        }
        let (mut rows_start, mut rows, mut block) = (vec![0usize], Vec::<u32>::new(), vec![0usize]);
        let mut node_parent = vec![NONE; num];
        let (mut child, mut sibling) = (vec![NONE; num], vec![NONE; num]);
        let mut entries = Vec::with_capacity(ai.entries() as usize);
        let mut diagonal = Vec::with_capacity(size);
        let mut at = vec![0usize; size];
        let mut mark = vec![NONE; size];
        for (s, &(a, b, below, _)) in merged.iter().enumerate() {
            let start = rows.len();
            for k in a..=b {
                rows.push(k as u32);
                for &r in neighbours(order[k]) {
                    let r = position[r as usize];
                    if r as usize > b && mark[r as usize] != s as u32 {
                        mark[r as usize] = s as u32;
                        rows.push(r);
                    }
                }
            }
            let mut c = child[s];
            while c != NONE {
                for p in rows_start[c as usize]..rows_start[c as usize + 1] {
                    let r = rows[p];
                    if r as usize > b && mark[r as usize] != s as u32 {
                        mark[r as usize] = s as u32;
                        rows.push(r);
                    }
                }
                c = sibling[c as usize];
            }
            rows[start..].sort_unstable();
            let (num_rows, cols) = (rows.len() - start, b - a + 1);
            debug_assert_eq!(num_rows, cols + below);
            if num_rows > cols {
                let p = node_of[rows[start + cols] as usize];
                node_parent[s] = p;
                sibling[s] = std::mem::replace(&mut child[p as usize], s as u32);
            }
            for (p, &r) in rows[start..].iter().enumerate() {
                at[r as usize] = p;
            }
            for k in a..=b {
                let column = block[s] + (k - a) * num_rows;
                diagonal.push(column + k - a);
                let node = order[k] as usize;
                let (matrix, j, shift) = if node < n { (ai, node, n) } else { (ait, node - n, 0) };
                for p in matrix.begin(j)..matrix.end(j) {
                    let i = matrix.index(p);
                    if node < n || i < n {
                        let r = position[i + shift] as usize;
                        if r > k {
                            entries.push((column + at[r], matrix.value(p)));
                        }
                    }
                }
            }
            rows_start.push(rows.len());
            block.push(block[s] + num_rows * cols);
        }

        let mut first: Vec<u32> = merged.iter().map(|s| s.0 as u32).collect();
        first.push(size as u32);
        Some(Cholesky {
            num_cols: n,
            entries,
            diagonal,
            values: vec![0.0; block[num]],
            first,
            rows_start,
            rows,
            parent: node_parent,
            block,
            sign: order.iter().map(|&i| if (i as usize) < n { 1.0 } else { -1.0 }).collect(),
            order,
            work: vec![0.0; size],
            x: vec![0.0; size],
        })
    }

    /// Factorizes K for the inverse `w` of the diagonal of the KKT system
    pub fn factorize(&mut self, w: &[f64]) {
        let num = self.parent.len();
        // the updates for the supernodes above, and buffers to use again
        let mut update: Vec<Vec<f64>> = vec![Vec::new(); num];
        let mut spare: Vec<Vec<f64>> = Vec::new();
        let (mut child, mut sibling) = (vec![NONE; num], vec![NONE; num]);
        let mut at = vec![0u32; self.order.len()];
        let mut pack = Vec::new();
        self.values.fill(0.0);
        for &(p, v) in &self.entries {
            self.values[p] = v;
        }
        let size = |i: u32| if (i as usize) < self.num_cols { 1.0 / w[i as usize] } else { w[i as usize] };
        let pivots: Vec<f64> = self.order.iter().map(|&i| size(i)).collect();
        for ((&p, d), s) in self.diagonal.iter().zip(&pivots).zip(&self.sign) {
            self.values[p] = s * d;
        }
        // the size of all that is added to each pivot and taken from it
        let mut moved = pivots.clone();
        for s in 0..num {
            let (a, b) = (self.first[s] as usize, self.first[s + 1] as usize);
            let rows = &self.rows[self.rows_start[s]..self.rows_start[s + 1]];
            let (nr, nc) = (rows.len(), b - a);
            let nu = nr - nc;
            let front = &mut self.values[self.block[s]..self.block[s + 1]];
            let mut u = spare.pop().unwrap_or_default();
            u.clear();
            u.resize(nu * nu, 0.0);
            if child[s] != NONE {
                for (p, &r) in rows.iter().enumerate() {
                    at[r as usize] = p as u32;
                }
            }
            let mut c = child[s];
            while c != NONE {
                let cu = c as usize;
                let inner = (self.first[cu + 1] - self.first[cu]) as usize;
                let below = &self.rows[self.rows_start[cu] + inner..self.rows_start[cu + 1]];
                let n = below.len();
                for (q, col) in update[cu].chunks_exact(n).enumerate() {
                    let t = at[below[q] as usize] as usize;
                    let (to, shift) =
                        if t < nc { (&mut front[t * nr..(t + 1) * nr], 0) } else { (&mut u[(t - nc) * nu..(t - nc + 1) * nu], nc) };
                    for (&r, &x) in below[q..].iter().zip(&col[q..]) {
                        to[at[r as usize] as usize - shift] += x;
                    }
                }
                spare.push(std::mem::take(&mut update[cu]));
                c = sibling[cu];
            }

            partial_cholesky(front, nr, nc, &self.sign[a..b], &pivots[a..b], &moved[a..b], &mut u, &mut pack);
            for col in front.chunks_exact(nr) {
                for (&r, l) in rows[nc..].iter().zip(&col[nc..]) {
                    moved[r as usize] += l * l;
                }
            }
            update[s] = u;
            if self.parent[s] != NONE {
                sibling[s] = std::mem::replace(&mut child[self.parent[s] as usize], s as u32);
            }
        }
    }

    /// Adds to x (the columns of A) and y the solution of the KKT system with
    /// right-hand sides r and p
    fn add_solution(&mut self, r: &[f64], p: &[f64], w: &[f64], x: &mut [f64], y: &mut [f64]) {
        let n = self.num_cols;
        for (v, &i) in self.x.iter_mut().zip(&self.order) {
            let i = i as usize;
            *v = if i < n { r[i] } else { p[i - n] - w[i] * r[i] };
        }
        self.solve();
        for (v, &i) in self.x.iter().zip(&self.order) {
            let i = i as usize;
            *if i < n { &mut x[i] } else { &mut y[i - n] } += v;
        }
    }

    /// x = inverse(L*S*L') * x, by position
    fn solve(&mut self) {
        let (x, work) = (&mut self.x[..], &mut self.work[..]);
        let num = self.parent.len();
        let node = |s: usize| {
            let (a, b) = (self.first[s] as usize, self.first[s + 1] as usize);
            let rows = &self.rows[self.rows_start[s]..self.rows_start[s + 1]];
            (a, b - a, rows.len(), &rows[b - a..], &self.values[self.block[s]..self.block[s + 1]])
        };
        for s in 0..num {
            let (a, nc, nr, below, f) = node(s);
            let t = &mut work[..nr];
            t[..nc].copy_from_slice(&x[a..a + nc]);
            t[nc..].fill(0.0);
            for (k, col) in f.chunks_exact(nr).enumerate() {
                let v = t[k] / col[k];
                t[k] = v;
                for (y, l) in t[k + 1..].iter_mut().zip(&col[k + 1..]) {
                    *y = (-v).mul_add_c(*l, *y);
                }
            }
            x[a..a + nc].copy_from_slice(&t[..nc]);
            for (&r, y) in below.iter().zip(&t[nc..]) {
                x[r as usize] += y;
            }
        }
        for (x, s) in x.iter_mut().zip(&self.sign) {
            *x *= s;
        }
        for s in (0..num).rev() {
            let (a, nc, nr, below, f) = node(s);
            let t = &mut work[..nr];
            t[..nc].copy_from_slice(&x[a..a + nc]);
            for (&r, y) in below.iter().zip(&mut t[nc..]) {
                *y = x[r as usize];
            }
            for (k, col) in f.chunks_exact(nr).enumerate().rev() {
                t[k] = (t[k] - dot_lanes(&t[k + 1..], &col[k + 1..])) / col[k];
            }
            x[a..a + nc].copy_from_slice(&t[..nc]);
        }
    }
}

/// Solves the KKT system with the factorization of K
pub struct KktSolverDirect<'a> {
    model: &'a Model,
    factor: &'a mut Cholesky,
    w: Vec<f64>,
    iter: Int, // # refinement steps since the last factorize()
}

impl<'a> KktSolverDirect<'a> {
    pub fn new(model: &'a Model, factor: &'a mut Cholesky) -> Self {
        KktSolverDirect { w: vec![0.0; model.cols() + model.rows()], model, factor, iter: 0 }
    }
}

impl KktSolver for KktSolverDirect<'_> {
    fn factorize_impl(&mut self, iterate: Option<&mut Iterate>, _info: &mut Info) -> LuResult<()> {
        inverse_diagonal(iterate, &mut self.w);
        self.factor.factorize(&self.w);
        self.iter = 0;
        Ok(())
    }

    fn solve_impl(&mut self, a: &[f64], b: &[f64], tol: f64, x: &mut [f64], y: &mut [f64], info: &mut Info) -> LuResult<()> {
        let n = self.model.cols();
        let ai = self.model.ai();
        x.fill(0.0);
        y.fill(0.0);
        // the residuals of both blocks of the KKT system
        let mut r = a.to_vec();
        let mut p = b.to_vec();
        let mut last = f64::INFINITY;
        loop {
            self.factor.add_solution(&r, &p, &self.w, x, y);
            // The slacks make up for the residual of the second block. In the
            // first the tolerance is that of KktSolverDiag
            let (x1, x2) = x.split_at_mut(n);
            x2.copy_from_slice(b);
            for (j, &v) in x1.iter().enumerate() {
                scatter_column(ai, j, -v, x2);
            }
            let mut error = 0.0f64;
            for (j, r) in r.iter_mut().enumerate() {
                *r = a[j] - x[j] / self.w[j] - dot_column(ai, j, y);
                let e = r.abs() * self.w[j].sqrt();
                if e > error || e.is_nan() {
                    error = e;
                }
            }
            self.iter += 1;
            info.kktiter1 += 1;
            if error <= tol {
                break;
            }
            if !(error < 0.5 * last) {
                info.errflag = ERROR_CR_NO_PROGRESS;
                break;
            }
            last = error;
            p.fill(0.0);
        }
        Ok(())
    }

    fn iter(&self) -> Int {
        self.iter
    }
}

/// a'*b in eight lanes
fn dot_lanes(a: &[f64], b: &[f64]) -> f64 {
    let mut sum = [0.0; 8];
    let (x, y) = (a.chunks_exact(8), b.chunks_exact(8));
    let tail: f64 = x.remainder().iter().zip(y.remainder()).map(|(a, b)| a * b).sum();
    for (x, y) in x.zip(y) {
        for k in 0..8 {
            sum[k] = x[k].mul_add_c(y[k], sum[k]);
        }
    }
    sum.iter().sum::<f64>() + tail
}

/// The dense part: factorizes the first `nc` columns of the front `f` (`nr`
/// rows, by columns, lower triangle), whose pivots have the given signs and
/// are at least `least` in size, and subtracts their product from the rest,
/// `u`. `moved`: see `factorize`
#[allow(clippy::too_many_arguments)]
fn partial_cholesky(
    f: &mut [f64],
    nr: usize,
    nc: usize,
    sign: &[f64],
    least: &[f64],
    moved: &[f64],
    u: &mut [f64],
    pack: &mut Vec<f64>,
) {
    const PANEL: usize = 8;
    for a in (0..nc).step_by(PANEL) {
        let b = (a + PANEL).min(nc);
        for k in a..b {
            let (before, col) = f.split_at_mut(k * nr);
            let col = &mut col[k..nr];
            for p in a..k {
                let l = &before[p * nr + k..(p + 1) * nr];
                let v = -l[0] * sign[p];
                for (x, l) in col.iter_mut().zip(l) {
                    *x = v.mul_add_c(*l, *x);
                }
            }
            // In exact arithmetic the pivots only grow in size. One that
            // rounding errors have made too small would let the rest of the
            // factor explode: it gets their size
            let size = moved[k] + before.chunks_exact(nr).map(|c| c[k] * c[k]).sum::<f64>();
            let d = (sign[k] * col[0]).max(least[k]).max(1e-15 * size).sqrt();
            col[0] = d;
            let scale = sign[k] / d;
            for x in &mut col[1..] {
                *x *= scale;
            }
        }
        if b < nc {
            let (done, rest) = f.split_at_mut(b * nr);
            subtract_product(&mut rest[b..], nr, nr - b, nc - b, &done[a * nr + b..], nr, &sign[a..b], pack);
        }
    }
    let nu = nr - nc;
    if nu > 0 {
        for a in (0..nc).step_by(MAX_INNER) {
            subtract_product(u, nu, nu, nu, &f[a * nr + nc..], nr, &sign[a..nc.min(a + MAX_INNER)], pack);
        }
    }
}

const MAX_INNER: usize = 128;
const MR: usize = 8;
const NR: usize = 4;

/// C -= A*diag(sign)*A' on and below the diagonal: C has `rows` rows and
/// `cols` columns that are `ldc` apart, A `rows` rows and columns that are
/// `lda` apart
#[allow(clippy::too_many_arguments)]
fn subtract_product(
    c: &mut [f64],
    ldc: usize,
    rows: usize,
    cols: usize,
    a: &[f64],
    lda: usize,
    sign: &[f64],
    pack: &mut Vec<f64>,
) {
    // A in strips of MR rows, each by columns
    let inner = sign.len();
    let strip = MR * inner;
    pack.clear();
    pack.resize(rows.div_ceil(MR) * strip, 0.0);
    for p in 0..inner {
        for (s, x) in a[p * lda..p * lda + rows].chunks(MR).enumerate() {
            pack[s * strip + p * MR..][..x.len()].copy_from_slice(x);
        }
    }
    let mut b = [0.0; NR * MAX_INNER];
    for j in (0..cols).step_by(NR) {
        let width = NR.min(cols - j);
        for (p, s) in sign.iter().enumerate() {
            for (b, a) in b[p * NR..][..width].iter_mut().zip(&a[p * lda + j..]) {
                *b = a * s;
            }
        }
        for s in j / MR..rows.div_ceil(MR) {
            let product = kernel(&pack[s * strip..(s + 1) * strip], &b[..NR * inner]);
            let top = s * MR;
            let height = MR.min(rows - top);
            for (q, product) in product.iter().enumerate().take(width) {
                let skip = (j + q).saturating_sub(top); // above the diagonal
                let to = &mut c[(j + q) * ldc + top..][..height];
                if height == MR && skip == 0 {
                    for i in 0..MR {
                        to[i] -= product[i];
                    }
                } else {
                    for i in skip..height {
                        to[i] -= product[i];
                    }
                }
            }
        }
    }
}

/// An MR x NR block of A*B' from a strip of A and one of B
#[inline(always)]
fn kernel(a: &[f64], b: &[f64]) -> [[f64; MR]; NR] {
    let mut c = [[0.0; MR]; NR];
    for (a, b) in a.chunks_exact(MR).zip(b.chunks_exact(NR)) {
        for j in 0..NR {
            for i in 0..MR {
                c[j][i] = a[i].mul_add_c(b[j], c[j][i]);
            }
        }
    }
    c
}

#[cfg(test)]
mod tests {
    use super::super::control::Control;
    use super::super::model::UserLp;
    use super::*;
    use crate::util::random::HighsRandom;

    /// The order is a permutation, and on a grid it keeps the fill far below
    /// that of the natural order
    #[test]
    fn minimum_degree_of_a_grid() {
        let k = 40usize;
        let (mut ptr, mut adj) = (vec![0], Vec::new());
        for i in 0..k * k {
            let (r, c) = (i / k, i % k);
            for (ok, j) in [(r > 0, i.wrapping_sub(k)), (c > 0, i.wrapping_sub(1)), (c + 1 < k, i + 1), (r + 1 < k, i + k)] {
                if ok {
                    adj.push(j as u32);
                }
            }
            ptr.push(adj.len());
        }
        let fill = |order: &[u32]| {
            let mut position = vec![0; k * k];
            order.iter().enumerate().for_each(|(p, &i)| position[i as usize] = p);
            let mut below: Vec<std::collections::BTreeSet<usize>> = (0..k * k)
                .map(|p| adj[ptr[order[p] as usize]..ptr[order[p] as usize + 1]].iter().map(|&j| position[j as usize]).filter(|&q| q > p).collect())
                .collect();
            let mut total = 0;
            for p in 0..k * k {
                let b = std::mem::take(&mut below[p]);
                total += b.len();
                if let Some(&q) = b.first() {
                    below[q].extend(b.into_iter().filter(|&r| r > q));
                }
            }
            total
        };
        let order = minimum_degree(&ptr, &adj);
        let mut sorted = order.clone();
        sorted.sort_unstable();
        assert!(sorted.iter().enumerate().all(|(i, &j)| i as u32 == j));
        let natural: Vec<u32> = (0..(k * k) as u32).collect();
        assert!(3 * fill(&order) < fill(&natural), "{} {}", fill(&order), fill(&natural));
    }

    /// The KKT system of a random LP with badly scaled weights and a row that
    /// depends on others: small residuals in both blocks
    #[test]
    fn direct_solution_of_a_kkt_system() {
        let mut rng = HighsRandom::new(1);
        let (m, n) = (60usize, 90usize);
        let (mut start, mut index, mut value) = (vec![0 as Int], Vec::new(), Vec::new());
        for _ in 0..n {
            for i in 0..m - 1 {
                if rng.fraction() < 0.06 {
                    index.push(i as Int);
                    value.push(rng.real(-2.0, 2.0));
                }
            }
            // the last row: the sum of the first two
            let p = *start.last().unwrap() as usize;
            let sum: f64 = (p..index.len()).filter(|&p| index[p] < 2).map(|p| value[p]).sum();
            if sum != 0.0 {
                index.push(m as Int - 1);
                value.push(sum);
            }
            start.push(index.len() as Int);
        }
        let lp = UserLp {
            num_constr: m as Int,
            num_var: n as Int,
            ap: Some(&start),
            ai: Some(&index),
            ax: Some(&value),
            rhs: Some(&vec![1.0; m]),
            constr_type: Some(&vec![b'<'; m]),
            offset: 0.0,
            obj: Some(&vec![1.0; n]),
            lbuser: Some(&vec![0.0; n]),
            ubuser: Some(&vec![1.0; n]),
        };
        let (model, error) = Model::load(&Control::new(), &lp);
        assert_eq!(error, 0);
        let (m, n) = (model.rows(), model.cols());
        let mut factor = Cholesky::analyse(&model).unwrap();
        let mut kkt = KktSolverDirect::new(&model, &mut factor);
        for w in &mut kkt.w {
            *w = 10f64.powf(rng.real(-7.0, 7.0));
        }
        kkt.factor.factorize(&kkt.w);
        let a: Vec<f64> = (0..n + m).map(|_| rng.real(-1.0, 1.0)).collect();
        let b: Vec<f64> = (0..m).map(|_| rng.real(-1.0, 1.0)).collect();
        let (mut x, mut y, mut info) = (vec![0.0; n + m], vec![0.0; m], Info::default());
        kkt.solve(&a, &b, 1e-6, &mut x, &mut y, &mut info).unwrap();
        assert_eq!(info.errflag, 0);
        let mut r = b.clone();
        for j in 0..n + m {
            scatter_column(model.ai(), j, -x[j], &mut r);
            let e = a[j] - x[j] / kkt.w[j] - dot_column(model.ai(), j, &y);
            assert!(e.abs() * kkt.w[j].sqrt() <= 1e-6, "{j}: {e}");
        }
        assert!(r.iter().all(|e| e.abs() < 1e-9));
    }

    /// Dense fronts of all shapes against the plain algorithm
    #[test]
    fn partial_cholesky_of_random_fronts() {
        let mut rng = HighsRandom::new(3);
        for (nr, nc) in [(1, 1), (5, 2), (9, 9), (20, 3), (37, 17), (64, 20), (150, 131), (200, 30)] {
            // quasidefinite: random between the signs, +-1 on the diagonal
            let b: Vec<f64> = (0..nr * nr).map(|_| rng.fraction() - 0.5).collect();
            let sign: Vec<f64> = (0..nr).map(|_| if rng.fraction() < 0.5 { 1.0 } else { -1.0 }).collect();
            let a = |i: usize, j: usize| if i == j { sign[i] } else if sign[i] == sign[j] { 0.0 } else { b[i.min(j) * nr + i.max(j)] };
            let nu = nr - nc;
            let mut f: Vec<f64> = (0..nc).flat_map(|j| (0..nr).map(move |i| (i, j))).map(|(i, j)| a(i, j)).collect();
            let mut u: Vec<f64> = (0..nu).flat_map(|j| (0..nu).map(move |i| (i, j))).map(|(i, j)| a(nc + i, nc + j)).collect();
            partial_cholesky(&mut f, nr, nc, &sign[..nc], &vec![1.0; nc], &vec![1.0; nc], &mut u, &mut Vec::new());
            for j in 0..nr {
                for i in j..nr {
                    let l = |i: usize, p: usize| if i >= p { f[p * nr + i] } else { 0.0 };
                    let mut sum: f64 = (0..nc.min(j + 1)).map(|p| sign[p] * l(i, p) * l(j, p)).sum();
                    if j >= nc {
                        sum += u[(j - nc) * nu + i - nc];
                    }
                    assert!((sum - a(i, j)).abs() < 1e-10, "{nr} {nc}: {i} {j}");
                }
            }
        }
    }
}
