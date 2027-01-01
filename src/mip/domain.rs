//! HighsDomain (highs/mip/HighsDomain.cpp): bound changes with their stack
//! (changeBound, doChangeBound, backtrack, backtrackToGlobal), the row
//! activities with their infinity counts and capacity thresholds, bound
//! propagation of model rows, cuts and conflicts, objective propagation
//! (objprop.rs) and the whole propagate() loop.
//!
//! # The view
//!
//! HighsDomain's own vectors (bounds, positions, the domain change stack
//! with its reasons and previous bounds, the changed columns, the row
//! activities, flags and thresholds, the scratch of propagate()) are
//! Rust's: a [`DomainVecs`] owned by the C++ HighsDomain, whose members
//! refer to its fields in place (HighsRsArray: the begin/end/capacity
//! layout of [`StdVec`], read by C++ and grown only by Rust), and so are
//! the pools' propagation data ([`CutPropState`], [`ConfPropState`], whose
//! cutAdded / conflictAdded hooks run here) and the objective
//! propagation's ([`super::objprop::ObjPropState`]).
//! `highs_rs::DomainAccess` (highs/mip/HighsDomainRust.h) fills a
//! `#[repr(C)]` [`CDomain`] with pointer+length pairs of the model matrices
//! (column-wise from the model, row-wise from mipdata), of the domain's
//! fixed-size vectors, of the cut pools' dynamic row matrices and
//! propagation arrays ([`CCutProp`]), of the conflict pools' watched
//! literals ([`CConfProp`]) and of the objective propagation
//! ([`objprop::CObjProp`]). The vectors that grow during propagation (the
//! domain change stack, its reasons and previous bounds, the branching
//! positions, the changed columns, the lists of rows/cuts/conflicts to
//! propagate) are passed as pointers to the vector objects ([`StdVec`]):
//! Rust reads their live size and appends in place, growing them with the
//! Rust allocator.
//! Activities are HighsCDouble arrays, laid out as [`CDouble`] {hi, lo}.
//!
//! HighsDomain caches the view (rsView_) and drops it wherever a vector
//! with a cached length may move or resize: copy, assignment,
//! computeRowActivities, setupObjectivePropagation, adding or clearing
//! pools, cutAdded and conflictAdded. Debug builds compare the cache with a
//! fresh fill on every use. The const methods (computeMin/MaxActivity,
//! propagateRowUpper/Lower), which threads may call concurrently on the
//! global domain, get a small [`CBounds`] of shared data instead.
//!
//! # Calls back into C++
//!
//! A bound change that fixes a binary column applies the clique table's and
//! the implications' fixings (HighsCliqueTable::addImplications,
//! HighsImplications::applyImplications), which stay C++ and call
//! HighsDomain::changeBound, i.e. this code, recursively. That is the only
//! reentrant call, and it is made only by [`Ctx::change_bound`]. [`Ctx`]
//! holds just the raw pointer to the view; the slices of [`Dom`] are
//! borrowed from the `Ctx` (`Ctx::dom(&mut self)`), so the borrow checker
//! guarantees that no slice is alive across a `change_bound`. The other
//! calls into C++ are leaves: the cut and conflict pools' resetAge and the
//! insertion of a redundant row (HighsHashTable).
//!
//! Every floating-point operation is the C++ one in the same order
//! (HighsCDouble arithmetic via util::cdouble); the only contraction clang
//! makes here is `bound +- 1000.0 * feastol` in adjustedUb/adjustedLb.

use super::conflictpool::ConflictPool;
use super::objprop::CObjProp;
use crate::ffi::{sl, sl_mut};
use crate::util::cdouble::CDouble;
use crate::util::fma::ClangFma;
use std::ffi::c_void;

pub(crate) const INF: f64 = f64::INFINITY;
const K_HIGHS_TINY: f64 = 1e-14;

// HighsDomain::Reason types
pub const REASON_BRANCHING: i32 = -1;
pub const REASON_UNKNOWN: i32 = -2;
pub const REASON_MODEL_ROW_UPPER: i32 = -3;
pub const REASON_MODEL_ROW_LOWER: i32 = -4;
pub const REASON_CONFLICTING_BOUNDS: i32 = -6;
pub const REASON_OBJECTIVE: i32 = -7;

// HighsBoundType
pub const LOWER: i32 = 0;
pub const UPPER: i32 = 1;

/// HighsDomainChange
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct DomChg {
    pub boundval: f64,
    pub column: i32,
    pub boundtype: i32,
}

/// HighsDomain::Reason
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct Reason {
    pub kind: i32,
    pub index: i32,
}

impl Reason {
    pub const UNSPECIFIED: Reason = Reason { kind: REASON_UNKNOWN, index: 0 };
}

/// std::pair<double, HighsInt> of prevboundval_
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct PrevBound {
    pub val: f64,
    pub pos: i32,
}

/// ConflictPoolPropagation::WatchedLiteral
#[repr(C)]
#[derive(Clone, Copy)]
pub struct WatchedLiteral {
    pub domchg: DomChg,
    pub prev: i32,
    pub next: i32,
}

/// A pointer and length, as std::vector's data() and size(); the pointer
/// is never null (C++ passes a dangling aligned one for an empty vector).
/// Indexing is bounds-checked
#[repr(C)]
pub struct CSlice<T> {
    p: *mut T,
    n: i32,
}

impl<T> Clone for CSlice<T> {
    fn clone(&self) -> Self {
        *self
    }
}
impl<T> Copy for CSlice<T> {}

impl<T> CSlice<T> {
    /// The view of a slice that the code given it may write (as C++'s
    /// non-const vectors); empty slices get the dangling non-null pointer
    #[inline(always)]
    pub fn of(s: &[T]) -> CSlice<T> {
        CSlice { p: s.as_ptr() as *mut T, n: s.len() as i32 }
    }

    #[inline(always)]
    pub fn len(&self) -> usize {
        self.n as usize
    }

    #[inline(always)]
    pub fn is_empty(&self) -> bool {
        self.n == 0
    }

    /// # Safety
    /// `p` valid for `n` reads during 'a
    #[inline(always)]
    pub(crate) unsafe fn get<'a>(&self) -> &'a [T] {
        debug_assert!(!self.p.is_null() && self.n >= 0);
        std::slice::from_raw_parts(self.p, self.n as usize)
    }

    /// # Safety
    /// `p` valid for `n` reads and writes during 'a, unaliased
    #[inline(always)]
    pub(crate) unsafe fn get_mut<'a>(&self) -> &'a mut [T] {
        debug_assert!(!self.p.is_null() && self.n >= 0);
        std::slice::from_raw_parts_mut(self.p, self.n as usize)
    }
}

// The view's slices are valid while a view of the domain exists (CDomain is
// only reachable through Ctx::dom and the ffi entry points)
impl<T, I: std::slice::SliceIndex<[T]>> std::ops::Index<I> for CSlice<T> {
    type Output = I::Output;
    #[inline(always)]
    fn index(&self, i: I) -> &I::Output {
        // SAFETY: see above
        unsafe { &self.get()[i] }
    }
}

impl<T, I: std::slice::SliceIndex<[T]>> std::ops::IndexMut<I> for CSlice<T> {
    #[inline(always)]
    fn index_mut(&mut self, i: I) -> &mut I::Output {
        // SAFETY: see above; distinct CSlices point to distinct vectors
        unsafe { &mut self.get_mut()[i] }
    }
}

/// A pointer to a C++ object of the domain (a std::vector or a scalar)
#[repr(transparent)]
pub struct Ptr<T>(pub(crate) *mut T);

impl<T> Clone for Ptr<T> {
    fn clone(&self) -> Self {
        *self
    }
}
impl<T> Copy for Ptr<T> {}

impl<T> std::ops::Deref for Ptr<T> {
    type Target = T;
    #[inline(always)]
    fn deref(&self) -> &T {
        // SAFETY: as for CSlice
        unsafe { &*self.0 }
    }
}

impl<T> std::ops::DerefMut for Ptr<T> {
    #[inline(always)]
    fn deref_mut(&mut self) -> &mut T {
        // SAFETY: as for CSlice; distinct Ptrs point to distinct objects
        unsafe { &mut *self.0 }
    }
}

/// Makes a std::vector's capacity at least the given number of elements
/// (and at least twice the old one)
pub type ReserveFn = unsafe extern "C" fn(*mut c_void, usize);

/// A std::vector of a trivially copyable type with the default allocator:
/// begin, end and capacity end pointers (libc++, libstdc++ and MSVC). New
/// elements are written in place; the C++ `reserve` grows the buffer
#[repr(C)]
pub struct StdVec<T> {
    begin: *mut T,
    end: *mut T,
    cap: *mut T,
}

impl<T: Copy> StdVec<T> {
    #[inline(always)]
    pub fn len(&self) -> usize {
        if self.begin.is_null() {
            0
        } else {
            // SAFETY: both point into (or one past) the same buffer
            unsafe { self.end.offset_from(self.begin) as usize }
        }
    }

    #[inline(always)]
    pub fn is_empty(&self) -> bool {
        self.end == self.begin
    }

    #[inline(always)]
    pub fn as_slice(&self) -> &[T] {
        // SAFETY: the vector's elements
        unsafe { sl(self.begin, self.len() as i32) }
    }

    #[inline(always)]
    pub fn as_mut_slice(&mut self) -> &mut [T] {
        // SAFETY: the vector's elements
        unsafe { sl_mut(self.begin, self.len() as i32) }
    }

    /// Capacity for `n` elements
    #[inline]
    pub fn reserve(&mut self, n: usize, reserve: ReserveFn) {
        let cap = if self.begin.is_null() {
            0
        } else {
            // SAFETY: as in len
            unsafe { self.cap.offset_from(self.begin) as usize }
        };
        if n > cap {
            // SAFETY: C++ reserves the std::vector this is
            unsafe { reserve(self as *mut Self as *mut c_void, n) };
        }
    }

    #[inline(always)]
    pub fn push(&mut self, v: T, reserve: ReserveFn) {
        if self.end == self.cap {
            let n = self.len() + 1;
            // SAFETY: as in reserve
            unsafe { reserve(self as *mut Self as *mut c_void, n) };
        }
        // SAFETY: end < cap, within the allocation
        unsafe {
            self.end.write(v);
            self.end = self.end.add(1);
        }
    }

    #[inline(always)]
    pub fn pop(&mut self) {
        if !self.is_empty() {
            // SAFETY: one element less
            self.end = unsafe { self.end.sub(1) };
        }
    }

    #[inline(always)]
    pub fn truncate(&mut self, n: usize) {
        if n < self.len() {
            // SAFETY: within the elements
            self.end = unsafe { self.begin.add(n) };
        }
    }

    #[inline(always)]
    pub fn clear(&mut self) {
        self.end = self.begin;
    }

    /// Sets the length to `n` (the vector must have that capacity), the new
    /// elements set to `fill`
    #[inline]
    pub fn set_len_filled(&mut self, n: usize, fill: T) {
        let len = self.len();
        // SAFETY: capacity reserved by the caller
        unsafe {
            for i in len..n {
                self.begin.add(i).write(fill);
            }
            self.end = self.begin.add(n);
        }
    }

    /// std::vector::swap
    #[inline(always)]
    pub fn swap(&mut self, other: &mut StdVec<T>) {
        std::mem::swap(self, other);
    }
}

impl<T: Copy> std::ops::Index<usize> for StdVec<T> {
    type Output = T;
    #[inline(always)]
    fn index(&self, i: usize) -> &T {
        &self.as_slice()[i]
    }
}

impl<T: Copy> StdVec<T> {
    /// A Rust-owned StdVec holding the Vec's buffer
    pub fn from_vec(v: Vec<T>) -> Self {
        let mut v = std::mem::ManuallyDrop::new(v);
        let (p, len, cap) = (v.as_mut_ptr(), v.len(), v.capacity());
        // SAFETY: within (or one past) the Vec's allocation
        unsafe { StdVec { begin: p, end: p.add(len), cap: p.add(cap) } }
    }

    /// The Vec of a Rust-owned StdVec, which is left empty
    ///
    /// # Safety
    /// `self` from from_vec (or grown by rs_reserve)
    pub unsafe fn take_vec(&mut self) -> Vec<T> {
        let len = self.len();
        let cap = self.cap.offset_from(self.begin) as usize;
        let v = Vec::from_raw_parts(self.begin, len, cap);
        *self = StdVec::from_vec(Vec::new());
        v
    }

    /// A Rust-owned copy
    pub fn to_owned_vec(&self) -> StdVec<T> {
        StdVec::from_vec(self.as_slice().to_vec())
    }

}

/// The ReserveFn of a Rust-owned StdVec: capacity at least n and at least
/// twice the old
///
/// # Safety
/// `v` a Rust-owned StdVec<T>
pub unsafe extern "C" fn rs_reserve<T: Copy>(v: *mut c_void, n: usize) {
    let sv = &mut *(v as *mut StdVec<T>);
    let mut x = sv.take_vec();
    let want = n.max(2 * x.capacity());
    x.reserve_exact(want - x.len());
    *sv = StdVec::from_vec(x);
}

/// HighsDomain's own vectors (see the module comment); the layout of
/// highs_rs::DomainVecs in highs/mip/HighsDomainRustView.h
#[repr(C)]
pub struct DomainVecs {
    pub col_lower: StdVec<f64>,
    pub col_upper: StdVec<f64>,
    pub col_lower_pos: StdVec<i32>,
    pub col_upper_pos: StdVec<i32>,
    pub branch_pos: StdVec<i32>,
    pub changedcolsflags: StdVec<u8>,
    pub changedcols: StdVec<i32>,
    pub domchgstack: StdVec<DomChg>,
    pub domchgreason: StdVec<Reason>,
    pub prevboundval: StdVec<PrevBound>,
    pub activitymin: StdVec<CDouble>,
    pub activitymax: StdVec<CDouble>,
    pub activitymininf: StdVec<i32>,
    pub activitymaxinf: StdVec<i32>,
    pub capacity_threshold: StdVec<f64>,
    pub propagateflags: StdVec<u8>,
    pub propagateinds: StdVec<i32>,
    pub scratch_counts: StdVec<[i32; 2]>,
    pub scratch_inds: StdVec<i32>,
    pub scratch_bounds: StdVec<DomChg>,
}

macro_rules! domain_vecs {
    ($m:ident) => {
        $m!(col_lower, col_upper, col_lower_pos, col_upper_pos, branch_pos, changedcolsflags, changedcols,
            domchgstack, domchgreason, prevboundval, activitymin, activitymax, activitymininf,
            activitymaxinf, capacity_threshold, propagateflags, propagateinds, scratch_counts,
            scratch_inds)
    };
}

impl Clone for DomainVecs {
    /// A copy of each vector (std::vector's copy) but the bound changes'
    /// scratch, which the C++ allocates in each propagate() call
    fn clone(&self) -> Self {
        macro_rules! cl {
            ($($f:ident),*) => {
                DomainVecs { $($f: self.$f.to_owned_vec(),)* scratch_bounds: StdVec::from_vec(Vec::new()) }
            };
        }
        domain_vecs!(cl)
    }
}

impl Drop for DomainVecs {
    fn drop(&mut self) {
        macro_rules! dr {
            ($($f:ident),*) => {
                // SAFETY: every vector is Rust-owned
                unsafe { $(drop(self.$f.take_vec());)* drop(self.scratch_bounds.take_vec()) }
            };
        }
        domain_vecs!(dr)
    }
}

/// std::vector::resize of a Rust-owned StdVec (new elements `fill`)
fn resize<T: Copy>(v: &mut StdVec<T>, n: usize, fill: T) {
    // SAFETY: Rust-owned
    let mut x = unsafe { v.take_vec() };
    x.resize(n, fill);
    *v = StdVec::from_vec(x);
}

/// HighsDomain(mipsolver): the model's bounds, no bound changed
///
/// # Safety
/// `lower`, `upper` valid for `ncol` reads
#[no_mangle]
pub unsafe extern "C" fn highs_rs_domain_vecs_new(ncol: i32, lower: *const f64, upper: *const f64) -> *mut DomainVecs {
    let n = ncol as usize;
    fn e<T: Copy>() -> StdVec<T> {
        StdVec::from_vec(Vec::new())
    }
    Box::into_raw(Box::new(DomainVecs {
        col_lower: StdVec::from_vec(sl(lower, ncol).to_vec()),
        col_upper: StdVec::from_vec(sl(upper, ncol).to_vec()),
        col_lower_pos: StdVec::from_vec(vec![-1; n]),
        col_upper_pos: StdVec::from_vec(vec![-1; n]),
        branch_pos: e(),
        changedcolsflags: StdVec::from_vec(vec![0; n]),
        changedcols: StdVec::from_vec(Vec::with_capacity(n)),
        domchgstack: e(),
        domchgreason: e(),
        prevboundval: e(),
        activitymin: e(),
        activitymax: e(),
        activitymininf: e(),
        activitymaxinf: e(),
        capacity_threshold: e(),
        propagateflags: e(),
        propagateinds: e(),
        scratch_counts: e(),
        scratch_inds: e(),
        scratch_bounds: e(),
    }))
}

/// HighsDomain's copy
///
/// # Safety
/// `v` live
#[no_mangle]
pub unsafe extern "C" fn highs_rs_domain_vecs_clone(v: *const DomainVecs) -> *mut DomainVecs {
    Box::into_raw(Box::new((*v).clone()))
}

/// HighsDomain's assignment (the scratch vectors are kept)
///
/// # Safety
/// `dst`, `src` live
#[no_mangle]
pub unsafe extern "C" fn highs_rs_domain_vecs_assign(dst: *mut DomainVecs, src: *const DomainVecs) {
    if std::ptr::eq(dst, src) {
        return;
    }
    let (d, s) = (&mut *dst, &*src);
    macro_rules! asg {
        ($($f:ident),*) => {$(
            let mut x = d.$f.take_vec();
            x.clear();
            x.extend_from_slice(s.$f.as_slice());
            d.$f = StdVec::from_vec(x);
        )*};
    }
    asg!(col_lower, col_upper, col_lower_pos, col_upper_pos, branch_pos, changedcolsflags, changedcols,
         domchgstack, domchgreason, prevboundval, activitymin, activitymax, activitymininf,
         activitymaxinf, capacity_threshold, propagateflags, propagateinds);
}

/// ~HighsDomain
///
/// # Safety
/// `v` from highs_rs_domain_vecs_new/clone, or null
#[no_mangle]
pub unsafe extern "C" fn highs_rs_domain_vecs_free(v: *mut DomainVecs) {
    if !v.is_null() {
        drop(Box::from_raw(v));
    }
}

/// computeRowActivities' sizes: the row arrays resized to `nrow`, room for
/// `nrow` rows to propagate
///
/// # Safety
/// `v` live
#[no_mangle]
pub unsafe extern "C" fn highs_rs_domain_vecs_size_rows(v: *mut DomainVecs, nrow: i32) {
    let d = &mut *v;
    let n = nrow as usize;
    resize(&mut d.activitymin, n, CDouble::default());
    resize(&mut d.activitymininf, n, 0);
    resize(&mut d.activitymax, n, CDouble::default());
    resize(&mut d.activitymaxinf, n, 0);
    resize(&mut d.capacity_threshold, n, 0.0);
    resize(&mut d.propagateflags, n, 0);
    d.propagateinds.reserve(n, rs_reserve::<i32>);
}

/// The ReserveFns of the Rust-owned vectors, for the view
#[no_mangle]
pub unsafe extern "C" fn highs_rs_reserve_i32(v: *mut c_void, n: usize) {
    rs_reserve::<i32>(v, n)
}
#[no_mangle]
pub unsafe extern "C" fn highs_rs_reserve_domchg(v: *mut c_void, n: usize) {
    rs_reserve::<DomChg>(v, n)
}
#[no_mangle]
pub unsafe extern "C" fn highs_rs_reserve_reason(v: *mut c_void, n: usize) {
    rs_reserve::<Reason>(v, n)
}
#[no_mangle]
pub unsafe extern "C" fn highs_rs_reserve_prev(v: *mut c_void, n: usize) {
    rs_reserve::<PrevBound>(v, n)
}
#[no_mangle]
pub unsafe extern "C" fn highs_rs_reserve_pair(v: *mut c_void, n: usize) {
    rs_reserve::<[i32; 2]>(v, n)
}

/// A CutpoolPropagation and its cut pool's matrix, mirrored by
/// highs_rs::CutProp in highs/mip/HighsDomainRustView.h
#[repr(C)]
pub struct CCutProp {
    pub(crate) cutpoolindex: i32,
    pub(crate) cutpool: *const c_void,
    pub(crate) activitycuts: CSlice<CDouble>,
    pub(crate) activitycutsinf: CSlice<i32>,
    pub(crate) propagatecutflags: CSlice<u8>,
    pub(crate) capacity_threshold: CSlice<f64>,
    pub(crate) propagatecutinds: Ptr<StdVec<i32>>,
    // HighsDynamicRowMatrix
    pub(crate) ar_range: CSlice<[i32; 2]>,
    pub(crate) ar_index: CSlice<i32>,
    pub(crate) ar_value: CSlice<f64>,
    pub(crate) ar_rowindex: CSlice<i32>,
    pub(crate) next_pos: CSlice<i32>,
    pub(crate) next_neg: CSlice<i32>,
    pub(crate) head_pos: CSlice<i32>,
    pub(crate) head_neg: CSlice<i32>,
    pub(crate) rhs: CSlice<f64>,
}

/// A ConflictPoolPropagation and its pool's conflicts, mirrored by
/// highs_rs::ConfProp
#[repr(C)]
pub struct CConfProp {
    pub(crate) col_lower_watched: CSlice<i32>,
    pub(crate) col_upper_watched: CSlice<i32>,
    pub(crate) watched: CSlice<WatchedLiteral>,
    pub(crate) conflict_flag: CSlice<u8>,
    pub(crate) propagate_conflict_inds: Ptr<StdVec<i32>>,
    /// the pool (its conflicts are read live: syncConflictPool clears them)
    pub(crate) pool: *mut ConflictPool,
}

impl CConfProp {
    /// The pool's entries, independent of the view's borrow
    #[inline(always)]
    fn entries<'a>(&self) -> &'a [DomChg] {
        // SAFETY: the live pool; conflicts are not added while a domain
        // propagates
        unsafe { &(*self.pool).entries }
    }

    #[inline(always)]
    fn ranges<'a>(&self) -> &'a [[i32; 2]] {
        // SAFETY: as entries
        unsafe { &(*self.pool).ranges }
    }
}

/// HighsDomain::DualFixProbingPropagation: while a binary column is probed,
/// fixes the columns that no row holds back any more from the bound which
/// their cost prefers, or does not mind, as rows become redundant
#[derive(Default)]
pub struct DualFixProbing {
    /// the rows that become redundant are tracked
    pub active: bool,
    /// a column is being probed
    enabled: bool,
    /// the redundant sides of rows, as 2 * row, + 1 for the upper side, and
    /// whether a side is one of them
    sides: Vec<i32>,
    is_redundant: Vec<u8>,
    /// how many of them have been propagated
    num_propagated: usize,
    /// the first ones are redundant for the global bounds; `num_counted` of
    /// those no longer count as locks
    num_global: usize,
    num_counted: usize,
    /// by column: the sides that keep it from its lower [0] and upper [1]
    /// bound, and how many of these are redundant while probing
    locks: [Vec<i32>; 2],
    unlocked: [Vec<i32>; 2],
    /// the columns with entries in `unlocked`
    touched: Vec<i32>,
    /// the columns that may be fixed
    candidates: Vec<i32>,
    is_candidate: Vec<u8>,
    global_candidates: Vec<i32>,
    /// the columns without cost and the bound to fix them at (0 or 1 as in
    /// locks): they wait until nothing else is left to propagate
    zero_cost: Vec<(i32, usize)>,
    /// the bound at which such a column was fixed before, which it keeps
    zero_cost_bound: Vec<Option<usize>>,
    applying_zero_cost: bool,
    /// the size of the domain change stack before the first of them, i32::MAX
    /// if there was none: the changes from there on are only one choice
    pub zero_cost_start: i32,
    /// the literal whose lifting opportunities are stored before them
    pub lifting: Option<(i32, bool)>,
}

impl DualFixProbing {
    fn is_active(&self) -> bool {
        self.enabled && (!self.candidates.is_empty() || self.sides.len() > self.num_propagated)
    }

    pub fn end_probing(&mut self) {
        self.enabled = false;
        for &side in &self.sides[self.num_global..] {
            self.is_redundant[side as usize] = 0;
        }
        self.sides.truncate(self.num_global);
        self.zero_cost.clear();
        self.applying_zero_cost = false;
        self.lifting = None;
        for col in self.candidates.drain(..) {
            self.is_candidate[col as usize] = 0;
        }
    }
}

/// HighsDomain's data, filled by highs_rs::DomainAccess, mirrored by
/// highs_rs::Domain in highs/mip/HighsDomainRustView.h
#[repr(C)]
pub struct CDomain {
    pub(crate) feastol: *const f64,
    pub(crate) epsilon: *const f64,
    pub(crate) upper_limit: *const f64,
    // model, column-wise
    pub(crate) a_start: CSlice<i32>,
    pub(crate) a_index: CSlice<i32>,
    pub(crate) a_value: CSlice<f64>,
    // mipdata, row-wise
    pub(crate) ar_start: CSlice<i32>,
    pub(crate) ar_index: CSlice<i32>,
    pub(crate) ar_value: CSlice<f64>,
    pub(crate) row_lower: CSlice<f64>,
    pub(crate) row_upper: CSlice<f64>,
    pub(crate) integrality: CSlice<u8>,
    // the domain
    pub(crate) col_lower: CSlice<f64>,
    pub(crate) col_upper: CSlice<f64>,
    pub(crate) activitymin: CSlice<CDouble>,
    pub(crate) activitymax: CSlice<CDouble>,
    pub(crate) activitymininf: CSlice<i32>,
    pub(crate) activitymaxinf: CSlice<i32>,
    pub(crate) capacity_threshold: CSlice<f64>,
    pub(crate) propagateflags: CSlice<u8>,
    pub(crate) col_lower_pos: CSlice<i32>,
    pub(crate) col_upper_pos: CSlice<i32>,
    pub(crate) changedcolsflags: CSlice<u8>,
    pub(crate) propagateinds: Ptr<StdVec<i32>>,
    pub(crate) changedcols: Ptr<StdVec<i32>>,
    pub(crate) branchpos: Ptr<StdVec<i32>>,
    pub(crate) domchgstack: Ptr<StdVec<DomChg>>,
    pub(crate) domchgreason: Ptr<StdVec<Reason>>,
    pub(crate) prevboundval: Ptr<StdVec<PrevBound>>,
    // scratch of propagate()
    pub(crate) scratch_inds: Ptr<StdVec<i32>>,
    pub(crate) scratch_bounds: Ptr<StdVec<DomChg>>,
    pub(crate) scratch_counts: Ptr<StdVec<[i32; 2]>>,
    pub(crate) infeasible: Ptr<bool>,
    pub(crate) infeasible_reason: Ptr<Reason>,
    pub(crate) infeasible_pos: Ptr<i32>,
    pub(crate) record_redundant_rows: Ptr<bool>,
    pub(crate) dual_fix: Ptr<DualFixProbing>,
    pub(crate) col_cost: CSlice<f64>,
    pub(crate) cutpools: CSlice<CCutProp>,
    pub(crate) conflictpools: CSlice<CConfProp>,
    pub(crate) objprop: CObjProp,
    // calls into C++, with `dom` (the HighsDomain)
    pub(crate) dom: *mut c_void,
    pub(crate) implications: unsafe extern "C" fn(*mut c_void, i32, i32),
    pub(crate) redundant_row: unsafe extern "C" fn(*mut c_void, i32),
    /// stores the lifting opportunities of dual_fix.lifting
    pub(crate) store_lifting: unsafe extern "C" fn(*mut c_void),
    pub(crate) cut_reset_age: unsafe extern "C" fn(*mut c_void, i32, i32),
    pub(crate) conflict_reset_age: unsafe extern "C" fn(*mut c_void, i32, i32),
    pub(crate) reserve_i32: ReserveFn,
    pub(crate) reserve_domchg: ReserveFn,
    pub(crate) reserve_reason: ReserveFn,
    pub(crate) reserve_prev: ReserveFn,
    pub(crate) reserve_pair: ReserveFn,
}

/// The data of the const methods (computeMin/MaxActivity,
/// propagateRowUpper/Lower), mirrored by highs_rs::Bounds
#[repr(C)]
#[derive(Clone, Copy)]
pub struct CBounds {
    pub(crate) feastol: f64,
    pub(crate) epsilon: f64,
    pub(crate) col_lower: CSlice<f64>,
    pub(crate) col_upper: CSlice<f64>,
    pub(crate) integrality: CSlice<u8>,
    pub(crate) col_lower_pos: CSlice<i32>,
    pub(crate) col_upper_pos: CSlice<i32>,
    pub(crate) prevboundval: CSlice<PrevBound>,
    pub(crate) infeasible: bool,
    pub(crate) infeasible_pos: i32,
}

/// The column bounds and what the bound-only kernels read
#[derive(Clone, Copy)]
pub struct Bounds<'a> {
    pub feastol: f64,
    pub epsilon: f64,
    pub col_lower: &'a [f64],
    pub col_upper: &'a [f64],
    integrality: &'a [u8],
    col_lower_pos: &'a [i32],
    col_upper_pos: &'a [i32],
    pub(crate) prevboundval: &'a [PrevBound],
    infeasible: bool,
    infeasible_pos: i32,
}

impl CBounds {
    /// # Safety
    /// Every pointer valid for its length
    #[inline(always)]
    pub unsafe fn view<'a>(&self) -> Bounds<'a> {
        Bounds {
            feastol: self.feastol,
            epsilon: self.epsilon,
            col_lower: self.col_lower.get(),
            col_upper: self.col_upper.get(),
            integrality: self.integrality.get(),
            col_lower_pos: self.col_lower_pos.get(),
            col_upper_pos: self.col_upper_pos.get(),
            prevboundval: self.prevboundval.get(),
            infeasible: self.infeasible,
            infeasible_pos: self.infeasible_pos,
        }
    }
}

/// A view of the domain: the C++ data behind CDomain (to which it derefs)
/// and the tolerances
pub struct Dom<'a> {
    c: &'a mut CDomain,
    pub feastol: f64,
    pub epsilon: f64,
    pub upper_limit: f64,
}

impl std::ops::Deref for Dom<'_> {
    type Target = CDomain;
    #[inline(always)]
    fn deref(&self) -> &CDomain {
        self.c
    }
}

impl std::ops::DerefMut for Dom<'_> {
    #[inline(always)]
    fn deref_mut(&mut self) -> &mut CDomain {
        self.c
    }
}

impl CDomain {
    /// # Safety
    /// Every pointer must be valid for its length and unaliased for the
    /// view's lifetime
    #[inline(always)]
    pub unsafe fn view<'a>(c: *mut CDomain) -> Dom<'a> {
        let c = &mut *c;
        Dom { feastol: *c.feastol, epsilon: *c.epsilon, upper_limit: *c.upper_limit, c }
    }

    /// The cut pool `pool`, as a reference independent of the view's borrow
    #[inline(always)]
    fn cutpool<'b>(&self, pool: usize) -> &'b mut CCutProp {
        assert!(pool < self.cutpools.len());
        // SAFETY: the pools' data is distinct from CDomain itself, and the
        // callers hold one pool at a time
        unsafe { &mut *self.cutpools.p.add(pool) }
    }

    /// The conflict pool `pool`, as cutpool
    #[inline(always)]
    fn conflictpool<'b>(&self, pool: usize) -> &'b mut CConfProp {
        assert!(pool < self.conflictpools.len());
        // SAFETY: as in cutpool
        unsafe { &mut *self.conflictpools.p.add(pool) }
    }
}

/// std::max(a, b)
#[inline(always)]
pub(crate) fn max2(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

/// std::max({a, b, c})
#[inline(always)]
fn max3(a: f64, b: f64, c: f64) -> f64 {
    max2(max2(a, b), c)
}

/// The term of a column in an activity, exact as the updates after bound
/// changes are: with rounded terms an activity would drift from its bounds
#[inline(always)]
fn exact_contribution(coef: f64, lb: f64, ub: f64, max: bool) -> CDouble {
    CDouble::from(if (coef < 0.0) == max { lb } else { ub }) * coef
}

#[inline(always)]
fn activity_contribution_min(coef: f64, lb: f64, ub: f64) -> f64 {
    if coef < 0.0 {
        if ub == INF {
            return -INF;
        }
        coef * ub
    } else {
        if lb == -INF {
            return -INF;
        }
        coef * lb
    }
}

#[inline(always)]
fn activity_contribution_max(coef: f64, lb: f64, ub: f64) -> f64 {
    if coef < 0.0 {
        if lb == -INF {
            return INF;
        }
        coef * lb
    } else {
        if ub == INF {
            return INF;
        }
        coef * ub
    }
}

#[inline(always)]
fn compute_delta(val: f64, oldbound: f64, newbound: f64, inf: f64, numinfs: &mut i32) -> CDouble {
    if oldbound == inf {
        *numinfs -= 1;
        CDouble::from(newbound) * val
    } else if newbound == inf {
        *numinfs += 1;
        CDouble::from(-oldbound) * val
    } else {
        (CDouble::from(newbound) - CDouble::from(oldbound)) * val
    }
}

/// HiGHS's code, for the CI oracle (the cargo feature `highs_dual_proofs`),
/// where crest has its own, or the fix of a later HiGHS PR than 1.15.1, named
/// at each place (docs/changes-from-highs.md, section 2). The presolve, the
/// clique table, the implications and the propagation here are 84acc16's
pub(crate) const HIGHS_1_15: bool = cfg!(feature = "highs_dual_proofs");

/// The relative error of a sum of rounded numbers, taken generously: a
/// model's own are often written with 15 digits
pub(crate) const ROUNDING: f64 = 1e-14;

/// How far off a row with terms of this size (rounded_size) can be. A row
/// also carries the errors of larger numbers that are gone from it, from
/// presolve's substitutions or from making a cut, so at least 1e-9. On
/// neos-4805882-barwon a side was 3.6e-13 off, and a coefficient of 2.9e-8
/// turned that into x >= 1.2e-5, rounded up to 1.
pub(crate) fn rounding_error(size: f64) -> f64 {
    if size > 0.0 {
        (ROUNDING * size).max(1e-9)
    } else {
        0.0
    }
}

/// The size of the term a * b, for ROUNDING: 0 if both are integers, which
/// are exact
pub(crate) fn rounded_size(a: f64, b: f64) -> f64 {
    if b.is_infinite() || (a.fract() == 0.0 && b.fract() == 0.0) {
        0.0
    } else {
        (a * b).abs()
    }
}

/// a * b as a term of a double-double sum: exact, where HiGHS 1.15.1 rounds
/// the product first. When big coefficients cancel, that error stays in a
/// cut or proof, times the columns' values: on traininstance6 a cut was off
/// by 5e-6, and the next step cut off the optimum
#[inline(always)]
pub(crate) fn product(a: f64, b: f64) -> CDouble {
    if HIGHS_1_15 {
        CDouble::from(a * b)
    } else {
        CDouble::product(a, b)
    }
}

/// The side of a row (sum <= side) as a double: rounded up, so that the row
/// stays valid. HiGHS rounds to the nearest double, but a cut divides the
/// error of its row by as little as 0.005, and cuts are built from cuts: on
/// traininstance6 rounding errors grew to 1e-4 within five generations and
/// cut off the optimum
#[inline]
pub(crate) fn side(v: CDouble) -> f64 {
    let r = v.to_f64();
    if !HIGHS_1_15 && v - r > 0.0 { r.next_up() } else { r }
}

/// Likewise the coefficient of a variable that is at least zero
#[inline]
pub(crate) fn coef(v: CDouble) -> f64 {
    if HIGHS_1_15 { v.to_f64() } else { -side(-v) }
}

/// The largest value of x - lb (x within lb and ub), likewise
#[inline]
pub(crate) fn range(lb: f64, ub: f64) -> f64 {
    if lb == 0.0 {
        return ub;
    }
    let r = ub - lb;
    if r.is_finite() { side(CDouble::from(ub) - lb) } else { r }
}

/// v >= x without rounding v (HiGHS compares the rounded value). A lifting
/// function off its breakpoint by one digit gives a coefficient off by one
#[inline]
pub(crate) fn at_least(v: CDouble, x: f64) -> bool {
    if HIGHS_1_15 { v.to_f64() >= x } else { v - x >= 0.0 }
}

/// v <= x, likewise
#[inline]
pub(crate) fn at_most(v: CDouble, x: f64) -> bool {
    at_least(-v, -x)
}

/// What the side gains when the term v * x leaves a row, x within lb and
/// ub; nothing where that bound is infinite (or in HiGHS)
#[inline]
pub(crate) fn left_out(v: CDouble, lb: f64, ub: f64) -> CDouble {
    let b = if v > 0.0 { lb } else { ub };
    if HIGHS_1_15 || v == 0.0 || b.is_infinite() { CDouble::default() } else { -(v * b) }
}

/// The size of the term val * x if val may have been rounded, as a number
/// that takes all the digits of a double, or else 0; x counts by its finite
/// bounds
#[inline]
pub(crate) fn rounded_term(val: f64, lb: f64, ub: f64) -> f64 {
    if HIGHS_1_15 || val.to_bits() & 0xfff == 0 {
        return 0.0;
    }
    let largest = lb.abs().max(ub.abs());
    if largest < INF {
        return val.abs() * largest;
    }
    val.abs() * if lb.is_finite() { lb.abs() } else if ub.is_finite() { ub.abs() } else { 0.0 }
}

/// What the rounding of a row's numbers, when they were read or several
/// times in presolve, can add to its activity: 0.1 x + 0.2 y <= 0.3
/// excludes (1, 1) by 2.8e-17, and the cuts of the row would multiply that
/// (see `side`). Limited, so that the slack of an equation still counts as
/// fixed.
pub(crate) fn row_error(sides: [f64; 2], terms: impl Iterator<Item = (f64, f64, f64)>, small: f64) -> f64 {
    let sides = sides.map(|s| if s.is_finite() { rounded_term(s, 1.0, 1.0) } else { 0.0 });
    let size = sides[0].max(sides[1]) + terms.map(|(val, lb, ub)| rounded_term(val, lb, ub).max(rounded_term(val, 1.0, 1.0))).sum::<f64>();
    (1e-14 * size).min(0.25 * small)
}

/// The integer that a coefficient of an integral row stands for. With
/// presolve's 0.9999999999999999 the row's slack would be a fraction, which
/// its cuts take for an integer
pub(crate) fn to_integer(v: f64) -> f64 {
    if HIGHS_1_15 || v.round() == 0.0 { v } else { v.round() }
}

/// HighsDomain::termIsZero (PR #3223): a term val * x with x in [lb, ub]
/// may be dropped when it is at most epsilon in size
#[inline]
pub(crate) fn term_is_zero(val: f64, lb: f64, ub: f64, epsilon: f64) -> bool {
    let a = val.abs();
    a <= f64::MIN_POSITIVE || (a <= epsilon && a * max2(lb.abs(), ub.abs()) <= epsilon)
}

#[inline(always)]
pub(crate) fn bound_range(upper: f64, lower: f64, tolerance: f64, continuous: bool) -> f64 {
    // (inf - inf below would be NaN, and the row never propagated)
    if lower == -INF || upper == INF {
        return INF;
    }
    let range = upper - lower;
    range
        - if continuous {
            max2(0.3 * range, 1000.0 * tolerance)
        } else {
            tolerance
        }
}

impl<'a> Bounds<'a> {
    /// The column is continuous
    #[inline(always)]
    pub(crate) fn continuous(&self, col: usize) -> bool {
        self.is_continuous(col)
    }

    #[inline(always)]
    fn is_continuous(&self, col: usize) -> bool {
        self.integrality[col] == 0
    }

    /// getColLowerPos / getColUpperPos
    fn col_bound_pos(&self, col: usize, stackpos: i32, upper: bool) -> f64 {
        self.col_bound_at(col, stackpos, upper).0
    }

    /// getColLowerPos / getColUpperPos: the bound at stack position
    /// stackpos and the position of its change (-1 if global)
    #[inline]
    pub(crate) fn col_bound_at(&self, col: usize, stackpos: i32, upper: bool) -> (f64, i32) {
        let (mut b, mut pos) = if upper {
            (self.col_upper[col], self.col_upper_pos[col])
        } else {
            (self.col_lower[col], self.col_lower_pos[col])
        };
        while pos > stackpos || (pos != -1 && self.prevboundval[pos as usize].val == b) {
            let p = self.prevboundval[pos as usize];
            b = p.val;
            pos = p.pos;
        }
        (b, pos)
    }

    /// computeMinActivity (max = false) / computeMaxActivity (max = true)
    pub fn compute_activity(&self, index: &[i32], value: &[f64], max: bool) -> (i32, CDouble) {
        let mut act = CDouble::from(0.0);
        let mut ninf = 0;
        let inf = if max { INF } else { -INF };
        if self.infeasible {
            let stackpos = self.infeasible_pos - 1;
            for (&col, &val) in index.iter().zip(value) {
                let col = col as usize;
                let lb = self.col_bound_pos(col, stackpos, false);
                let ub = self.col_bound_pos(col, stackpos, true);
                let c = if max {
                    activity_contribution_max(val, lb, ub)
                } else {
                    activity_contribution_min(val, lb, ub)
                };
                if c == inf {
                    ninf += 1;
                } else {
                    act += exact_contribution(val, lb, ub, max);
                }
            }
        } else {
            for (&col, &val) in index.iter().zip(value) {
                let col = col as usize;
                let (lb, ub) = (self.col_lower[col], self.col_upper[col]);
                let c = if max {
                    activity_contribution_max(val, lb, ub)
                } else {
                    activity_contribution_min(val, lb, ub)
                };
                if c == inf {
                    ninf += 1;
                } else {
                    act += exact_contribution(val, lb, ub, max);
                }
            }
        }
        act.renormalize();
        (ninf, act)
    }

    /// The capacity threshold of a row (recomputeCapacityThreshold)
    fn capacity_threshold_of(&self, index: &[i32], value: &[f64]) -> f64 {
        let feastol = self.feastol;
        let mut cap = -feastol;
        for (&col, &val) in index.iter().zip(value) {
            let col = col as usize;
            let (lb, ub) = (self.col_lower[col], self.col_upper[col]);
            if ub == lb {
                continue;
            }
            let threshold = val.abs() * bound_range(ub, lb, feastol, self.is_continuous(col));
            cap = max3(cap, threshold, feastol);
        }
        cap
    }

    /// adjustedUb; `rounding` >= feastol: how far off bound_val can be, for
    /// an integer column
    fn adjusted_ub(&self, col: usize, bound_val: CDouble, rounding: f64) -> (f64, bool) {
        let feastol = self.feastol;
        let (lb, ub) = (self.col_lower[col], self.col_upper[col]);
        if !self.is_continuous(col) {
            let bound = (bound_val + rounding).floor().to_f64();
            let accept = bound < ub && ub - bound > 1000.0 * feastol * bound.abs();
            (bound, accept)
        } else {
            let bound = if (bound_val - lb).abs() <= self.epsilon { lb } else { bound_val.to_f64() };
            let accept = if ub == INF {
                true
            } else if 1000.0f64.mul_add_c(feastol, bound) < ub {
                let mut relative_improve = ub - bound;
                if lb != -INF {
                    relative_improve /= ub - lb;
                } else {
                    relative_improve /= max2(ub.abs(), bound.abs());
                }
                relative_improve >= 0.3
            } else {
                false
            };
            (bound, accept)
        }
    }

    /// adjustedLb; `rounding` as in adjusted_ub
    fn adjusted_lb(&self, col: usize, bound_val: CDouble, rounding: f64) -> (f64, bool) {
        let feastol = self.feastol;
        let (lb, ub) = (self.col_lower[col], self.col_upper[col]);
        if !self.is_continuous(col) {
            let bound = (bound_val - rounding).ceil().to_f64();
            let accept = bound > lb && bound - lb > 1000.0 * feastol * bound.abs();
            (bound, accept)
        } else {
            let bound = if (ub - bound_val).abs() <= self.epsilon { ub } else { bound_val.to_f64() };
            let accept = if lb == -INF {
                true
            } else if (-1000.0f64).mul_add_c(feastol, bound) > lb {
                let mut relative_improve = bound - lb;
                if ub != INF {
                    relative_improve /= ub - lb;
                } else {
                    relative_improve /= max2(lb.abs(), bound.abs());
                }
                relative_improve >= 0.3
            } else {
                false
            };
            (bound, accept)
        }
    }

    /// tightenCoefficients of the row sum vals[i] x[inds[i]] <= rhs
    pub fn tighten_coefficients(&self, inds: &[i32], vals: &mut [f64], rhs: &mut f64) {
        let mut maxactivity = CDouble::from(0.0);
        for (&c, &v) in inds.iter().zip(vals.iter()) {
            let c = c as usize;
            if v > 0.0 {
                if self.col_upper[c] == INF {
                    return;
                }
                maxactivity += CDouble::product(self.col_upper[c], v);
            } else {
                if self.col_lower[c] == -INF {
                    return;
                }
                maxactivity += CDouble::product(self.col_lower[c], v);
            }
        }

        let mut maxabscoef = maxactivity - *rhs;
        if maxabscoef.to_f64() > self.feastol {
            let mut upper = CDouble::from(*rhs);
            let mut tightened = 0;
            let m = side(maxabscoef);
            if !HIGHS_1_15 {
                maxabscoef = m.into();
            }
            let negm = -m;
            for (&c, v) in inds.iter().zip(vals.iter_mut()) {
                let c = c as usize;
                if self.is_continuous(c) {
                    continue;
                }
                if *v > m {
                    let delta = *v - maxabscoef;
                    upper -= delta * self.col_upper[c];
                    *v = m;
                    tightened += 1;
                } else if *v < negm {
                    let delta = -*v - maxabscoef;
                    upper += delta * self.col_lower[c];
                    *v = -m;
                    tightened += 1;
                }
            }
            if tightened != 0 {
                *rhs = side(upper);
            }
        }
    }

    /// propagateRowUpper (lower = false) / propagateRowLower (lower = true):
    /// the bound changes implied by the row side `rhs` and the min (max)
    /// activity, written to `out`; returns their number
    #[allow(clippy::too_many_arguments)]
    pub fn propagate_row(
        &self,
        index: &[i32],
        value: &[f64],
        rhs: f64,
        activity: CDouble,
        ninf: i32,
        lower: bool,
        out: &mut [DomChg],
    ) -> usize {
        let mut cap = 0.0;
        self.propagate_row_impl::<false>(index, value, rhs, activity, ninf, lower, out, &mut cap)
    }

    /// propagate_row and the row's capacity threshold
    /// (recomputeCapacityThreshold, at the bounds before the changes), in
    /// one pass
    #[allow(clippy::too_many_arguments)]
    pub fn propagate_row_cap(
        &self,
        index: &[i32],
        value: &[f64],
        rhs: f64,
        activity: CDouble,
        ninf: i32,
        lower: bool,
        out: &mut [DomChg],
    ) -> (usize, f64) {
        let mut cap = -self.feastol;
        let n = self.propagate_row_impl::<true>(index, value, rhs, activity, ninf, lower, out, &mut cap);
        (n, cap)
    }

    /// The rounding error of the row's side and minimal (lower: maximal)
    /// activity
    pub(crate) fn row_error(&self, index: &[i32], value: &[f64], rhs: f64, lower: bool) -> f64 {
        let terms = index.iter().zip(value).map(|(&j, &a)| {
            let bounds = if (a > 0.0) == lower { &self.col_upper } else { &self.col_lower };
            rounded_size(a, bounds[j as usize])
        });
        rounding_error(terms.fold(rounded_size(1.0, rhs), |size, term| size + term))
    }

    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn propagate_row_impl<const CAP: bool>(
        &self,
        index: &[i32],
        value: &[f64],
        rhs: f64,
        activity: CDouble,
        ninf: i32,
        lower: bool,
        out: &mut [DomChg],
        cap: &mut f64,
    ) -> usize {
        if ninf > 1 {
            if CAP {
                *cap = self.capacity_threshold_of(index, value);
            }
            return 0;
        }
        let feastol = self.feastol;
        let mut numchgs = 0;
        // the row's rounding error (< 0: not computed yet)
        let mut error = -1.0;
        let act = activity.to_f64();
        let inf = if lower { INF } else { -INF };
        for (&c, &val) in index.iter().zip(value) {
            let col = c as usize;
            let (lb, ub) = (self.col_lower[col], self.col_upper[col]);
            if CAP && ub != lb {
                let threshold = val.abs() * bound_range(ub, lb, feastol, self.is_continuous(col));
                *cap = max3(*cap, threshold, feastol);
            }
            let actcontribution = if lower {
                activity_contribution_max(val, lb, ub)
            } else {
                activity_contribution_min(val, lb, ub)
            };
            let resact;
            if ninf == 1 {
                if actcontribution != inf {
                    continue;
                }
                resact = activity;
            } else {
                // A bound can only be accepted if the implied value
                // (rhs - (act - actcontribution)) / val is strictly inside the
                // current bound: skip the exact (double-double) computation
                // where a double estimate, with a generous margin for its
                // rounding errors, shows that it is not. (The C++'s
                // impliedBoundNoTighter, multiplied by val: no division)
                let n = rhs - (act - actcontribution);
                let margin = 1e-12 * ((rhs.abs() + act.abs() + actcontribution.abs()) + n.abs());
                let hopeless = if (val > 0.0) != lower {
                    // an upper bound
                    if val > 0.0 {
                        n - margin >= ub * val
                    } else {
                        n + margin <= ub * val
                    }
                } else if val > 0.0 {
                    n + margin <= lb * val
                } else {
                    n - margin >= lb * val
                };
                if hopeless {
                    continue;
                }
                resact = activity - exact_contribution(val, lb, ub, lower);
            }

            let bound_val = (rhs - resact) / val;
            if bound_val.abs() * K_HIGHS_TINY > feastol {
                continue;
            }

            let upper = (val > 0.0) != lower;
            let adjusted = |rounding: f64| {
                if upper {
                    self.adjusted_ub(col, bound_val, rounding)
                } else {
                    self.adjusted_lb(col, bound_val, rounding)
                }
            };
            let (mut bound, mut accept) = adjusted(feastol);
            // Crestline: the side and the other columns' bounds are rounded
            // numbers. Divided by a tiny coefficient, their last digit can
            // be more than feastol: x <= 0.99998 for an x of 1, rounded down
            // to 0, made feasible models infeasible (as it does in HiGHS)
            if accept && !HIGHS_1_15 && !self.is_continuous(col) {
                if error < 0.0 {
                    error = self.row_error(index, value, rhs, lower);
                }
                let rounding = error / val.abs();
                if rounding > feastol {
                    (bound, accept) = adjusted(rounding);
                }
            }
            if accept {
                out[numchgs] = DomChg { boundval: bound, column: c, boundtype: if upper { UPPER } else { LOWER } };
                numchgs += 1;
            }
        }
        numchgs
    }
}

impl<'a> Dom<'a> {
    /// The bound-only part of the view
    #[inline(always)]
    pub fn bounds(&self) -> Bounds<'_> {
        Bounds {
            feastol: self.feastol,
            epsilon: self.epsilon,
            // SAFETY: valid for the view's lifetime, not written while the
            // Bounds (borrowing self) lives
            col_lower: unsafe { self.col_lower.get() },
            col_upper: unsafe { self.col_upper.get() },
            integrality: unsafe { self.integrality.get() },
            col_lower_pos: unsafe { self.col_lower_pos.get() },
            col_upper_pos: unsafe { self.col_upper_pos.get() },
            prevboundval: self.prevboundval.as_slice(),
            infeasible: *self.infeasible,
            infeasible_pos: *self.infeasible_pos,
        }
    }

    #[inline(always)]
    pub(crate) fn is_continuous(&self, col: usize) -> bool {
        self.integrality[col] == 0
    }

    #[inline(always)]
    pub(crate) fn is_fixed(&self, col: usize) -> bool {
        self.col_lower[col] == self.col_upper[col]
    }

    #[inline(always)]
    fn push_i32(&self, mut v: Ptr<StdVec<i32>>, x: i32) {
        v.push(x, self.reserve_i32);
    }

    /// The entries of a model row, as slices independent of the view's
    /// borrow (the model is never written)
    #[inline(always)]
    pub(crate) fn row<'x>(&self, row: usize) -> (&'x [i32], &'x [f64]) {
        let (s, e) = (self.ar_start[row] as usize, self.ar_start[row + 1] as usize);
        // SAFETY: read-only model data, valid for the view's lifetime
        unsafe { (&self.ar_index.get()[s..e], &self.ar_value.get()[s..e]) }
    }

    // The accessors of conflict analysis (conflict.rs)

    pub(crate) fn stack<'x>(&self) -> &'x [DomChg] {
        // SAFETY: the stack is not changed during conflict analysis
        unsafe { &*(self.domchgstack.as_slice() as *const [DomChg]) }
    }

    pub(crate) fn reasons<'x>(&self) -> &'x [Reason] {
        // SAFETY: as in stack
        unsafe { &*(self.domchgreason.as_slice() as *const [Reason]) }
    }

    pub(crate) fn prev_bounds<'x>(&self) -> &'x [PrevBound] {
        // SAFETY: as in stack
        unsafe { &*(self.prevboundval.as_slice() as *const [PrevBound]) }
    }

    pub(crate) fn branch_positions<'x>(&self) -> &'x [i32] {
        // SAFETY: as in stack
        unsafe { &*(self.branchpos.as_slice() as *const [i32]) }
    }

    /// infeasible_, infeasible_reason and infeasible_pos
    pub(crate) fn infeasibility(&self) -> (bool, Reason, i32) {
        (*self.infeasible, *self.infeasible_reason, *self.infeasible_pos)
    }

    // The accessors of presolve's probing and enumeration loops
    // (presolve/hpresolve/probing.rs, enumeration.rs)

    /// getChangedCols
    pub(crate) fn changed_cols(&self) -> &[i32] {
        self.changedcols.as_slice()
    }

    /// isChangedCol
    pub(crate) fn is_changed_col(&self, col: usize) -> bool {
        self.changedcolsflags[col] != 0
    }

    /// clearChangedCols(start)
    pub(crate) fn clear_changed_cols(&mut self, start: usize) {
        for i in start..self.changedcols.len() {
            let col = self.changedcols[i] as usize;
            self.changedcolsflags[col] = 0;
        }
        self.changedcols.truncate(start);
    }

    /// isBinary
    pub(crate) fn is_binary(&self, col: usize) -> bool {
        self.integrality[col] != 0 && self.col_lower[col] == 0.0 && self.col_upper[col] == 1.0
    }

    /// isRowLowerRedundant
    #[inline(always)]
    fn row_lower_redundant(&self, row: usize) -> bool {
        let lower = self.row_lower[row];
        lower == -INF || (self.activitymininf[row] == 0 && lower - self.activitymin[row] <= self.feastol)
    }

    /// isRowUpperRedundant
    #[inline(always)]
    fn row_upper_redundant(&self, row: usize) -> bool {
        let upper = self.row_upper[row];
        upper == INF || (self.activitymaxinf[row] == 0 && self.activitymax[row] - upper <= self.feastol)
    }

    /// isRedundantRow
    pub(crate) fn is_redundant_row(&self, row: usize) -> bool {
        self.row_lower_redundant(row) && self.row_upper_redundant(row)
    }

    pub(crate) fn row_bounds(&self, row: usize) -> (f64, f64) {
        (self.row_lower[row], self.row_upper[row])
    }

    /// getMinActivity
    pub(crate) fn min_activity(&self, row: usize) -> f64 {
        if self.activitymininf[row] == 0 {
            -side(-self.activitymin[row])
        } else {
            -INF
        }
    }

    /// getMaxActivity
    pub(crate) fn max_activity(&self, row: usize) -> f64 {
        if self.activitymaxinf[row] == 0 {
            side(self.activitymax[row])
        } else {
            INF
        }
    }

    pub(crate) fn num_cutpools(&self) -> usize {
        self.cutpools.len()
    }

    /// HighsCutPool::getCut and the cut's rhs
    pub(crate) fn cut<'x>(&self, pool: usize, cut: usize) -> (&'x [i32], &'x [f64], f64) {
        let cp = self.cutpool(pool);
        let [s, e] = cp.ar_range[cut];
        // a cut deleted since it was a reason has the range [-1, -1]: no
        // entries, as the C++ loop from getRowStart to getRowEnd
        let (s, e) = if s < 0 { (0, 0) } else { (s as usize, e as usize) };
        // SAFETY: the pool's matrix, not changed during conflict analysis
        unsafe { (&cp.ar_index.get()[s..e], &cp.ar_value.get()[s..e], cp.rhs[cut]) }
    }

    /// The HighsCutPool of a cut pool
    pub(crate) fn cutpool_id(&self, pool: usize) -> *const c_void {
        self.cutpool(pool).cutpool
    }

    /// getMinCutActivity
    pub(crate) fn min_cut_activity(&self, cutpool: *const c_void, cut: usize) -> f64 {
        for pool in 0..self.cutpools.len() {
            let cp = self.cutpool(pool);
            if cp.cutpool == cutpool {
                return if cut < cp.propagatecutflags.len()
                    && (cp.propagatecutflags[cut] & 2) == 0
                    && cp.activitycutsinf[cut] == 0
                {
                    -side(-cp.activitycuts[cut])
                } else {
                    -INF
                };
            }
        }
        -INF
    }

    /// Whether a conflict of conflict pool `pool` has been deleted
    pub(crate) fn conflict_deleted(&self, pool: usize, conflict: usize) -> bool {
        self.conflictpool(pool).conflict_flag[conflict] & 8 != 0
    }

    /// The entries of a conflict
    pub(crate) fn conflict<'x>(&self, pool: usize, conflict: usize) -> &'x [DomChg] {
        let cp = self.conflictpool(pool);
        let [s, e] = cp.ranges()[conflict];
        // SAFETY: the pool's entries, not changed while this is used
        unsafe { &*(&cp.entries()[s as usize..e as usize] as *const [DomChg]) }
    }

    /// HighsDomain::isActive
    #[inline(always)]
    pub(crate) fn is_active(&self, d: &DomChg) -> bool {
        let c = d.column as usize;
        if d.boundtype == LOWER {
            d.boundval <= self.col_lower[c]
        } else {
            d.boundval >= self.col_upper[c]
        }
    }

    /// HighsDomain::flip
    #[inline]
    pub(crate) fn flip(&self, d: &DomChg) -> DomChg {
        let integral = !self.is_continuous(d.column as usize);
        if d.boundtype == LOWER {
            let v = d.boundval - self.feastol;
            DomChg { boundval: if integral { v.floor() } else { v }, column: d.column, boundtype: UPPER }
        } else {
            let v = d.boundval + self.feastol;
            DomChg { boundval: if integral { v.ceil() } else { v }, column: d.column, boundtype: LOWER }
        }
    }

    pub fn recompute_capacity_threshold(&mut self, row: usize) {
        let (index, value) = self.row(row);
        self.capacity_threshold[row] = self.bounds().capacity_threshold_of(index, value);
    }

    /// Whether updateThresholdLbChange (upper = false) / UbChange (upper =
    /// true) of col changes thresholds, and the bound range it multiplies
    /// by the coefficient
    #[inline(always)]
    fn threshold_range(&self, col: usize, newbound: f64, upper: bool) -> (bool, f64) {
        let cont = self.is_continuous(col);
        if upper {
            let lb = self.col_lower[col];
            (newbound != lb, bound_range(newbound, lb, self.feastol, cont))
        } else {
            let ub = self.col_upper[col];
            (newbound != ub, bound_range(ub, newbound, self.feastol, cont))
        }
    }

    /// markPropagate
    pub fn mark_propagate(&mut self, row: usize) {
        if self.propagateflags[row] != 0 {
            return;
        }
        let cap = self.capacity_threshold[row];
        let proplower = !self.row_lower_redundant(row)
            && (self.activitymaxinf[row] == 1 || self.activitymax[row] - self.row_lower[row] <= cap);
        let propupper = !self.row_upper_redundant(row)
            && (self.activitymininf[row] == 1 || self.row_upper[row] - self.activitymin[row] <= cap);
        if proplower || propupper {
            self.push_i32(self.propagateinds, row as i32);
            self.propagateflags[row] = 1;
        }
    }

    /// computeRowActivities
    pub fn compute_row_activities(&mut self) {
        let nrow = self.row_lower.len();
        for i in 0..nrow {
            let (index, value) = self.row(i);
            let (n, a) = self.bounds().compute_activity(index, value, false);
            (self.activitymininf[i], self.activitymin[i]) = (n, a);
            let (n, a) = self.bounds().compute_activity(index, value, true);
            (self.activitymaxinf[i], self.activitymax[i]) = (n, a);
            self.recompute_capacity_threshold(i);
            if (self.activitymininf[i] <= 1 && self.row_upper[i] != INF)
                || (self.activitymaxinf[i] <= 1 && self.row_lower[i] != -INF)
            {
                self.mark_propagate(i);
            }
        }
    }

    pub(crate) fn set_infeasible(&mut self, kind: i32, index: i32) {
        if super::dbgsol::active(unsafe { self.col_lower.get() }.len()) && super::dbgsol::inside(unsafe { self.col_lower.get() }, unsafe { self.col_upper.get() }) {
            super::dbgsol::alarm(format!("set_infeasible with x inside: kind {kind} index {index} cutoff {}", self.upper_limit));
        }
        *self.infeasible = true;
        *self.infeasible_pos = self.domchgstack.len() as i32;
        *self.infeasible_reason = Reason { kind, index };
    }

    /// updateRedundantRows
    fn update_redundant_rows(&mut self, row: usize) {
        if self.is_redundant_row(row) {
            // SAFETY: inserts into the domain's hash table, which no view
            // points to
            unsafe { (self.c.redundant_row)(self.c.dom, row as i32) };
        }
    }

    /// updateLhsRedundant (upper = false) / updateRhsRedundant (upper =
    /// true): tracks the side if it has become redundant
    fn dual_fix_track(&mut self, row: usize, upper: bool) {
        let side = 2 * row + upper as usize;
        let bound = if upper { self.row_upper[row] } else { self.row_lower[row] };
        if self.dual_fix.is_redundant[side] != 0 || bound.abs() == INF {
            return;
        }
        if if upper { self.row_upper_redundant(row) } else { self.row_lower_redundant(row) } {
            let d = &mut *self.dual_fix;
            d.sides.push(side as i32);
            d.is_redundant[side] = 1;
            d.num_global += !d.enabled as usize;
        }
    }

    /// recomputeLocks: for the model and the global bounds as they are
    pub fn dual_fix_start(&mut self) {
        let (ncol, nrow) = (self.col_lower.len(), self.row_lower.len());
        *self.dual_fix = DualFixProbing {
            is_redundant: vec![0; 2 * nrow],
            locks: [vec![0; ncol], vec![0; ncol]],
            unlocked: [vec![0; ncol], vec![0; ncol]],
            is_candidate: vec![0; ncol],
            zero_cost_bound: vec![None; ncol],
            zero_cost_start: i32::MAX,
            ..Default::default()
        };
        for col in 0..ncol {
            for k in self.a_start[col] as usize..self.a_start[col + 1] as usize {
                let row = self.a_index[k] as usize;
                let positive = self.a_value[k] > 0.0;
                if self.row_upper[row] != INF {
                    self.dual_fix.locks[positive as usize][col] += 1;
                }
                if self.row_lower[row] != -INF {
                    self.dual_fix.locks[!positive as usize][col] += 1;
                }
            }
        }
        for row in 0..nrow {
            self.dual_fix_track(row, true);
            self.dual_fix_track(row, false);
        }
    }

    /// beginProbing; `lifting` as the field
    pub fn dual_fix_begin(&mut self, lifting: Option<(i32, bool)>) {
        let mut ptr = self.dual_fix;
        let d = &mut *ptr;
        d.num_propagated = d.num_global;
        d.zero_cost.clear();
        d.zero_cost_start = i32::MAX;
        d.applying_zero_cost = false;
        d.lifting = lifting;
        d.enabled = true;
        for col in d.touched.drain(..) {
            d.unlocked[0][col as usize] = 0;
            d.unlocked[1][col as usize] = 0;
        }

        // cacheGlobalRedundantRows: the sides that have become redundant for
        // the global bounds are no locks any more
        while d.num_counted < d.num_global {
            let side = d.sides[d.num_counted];
            d.num_counted += 1;
            let (index, value) = self.row(side as usize / 2);
            for (&col, &val) in index.iter().zip(value) {
                if val == 0.0 {
                    continue;
                }
                let bound = ((val > 0.0) == (side % 2 == 1)) as usize;
                let locks = &mut d.locks[bound][col as usize];
                *locks -= 1;
                let cost = self.col_cost[col as usize];
                if *locks == 0 && if bound == 1 { cost <= 0.0 } else { cost >= 0.0 } {
                    d.global_candidates.push(col);
                }
            }
        }
        d.global_candidates.retain(|&col| {
            let c = col as usize;
            if self.is_fixed(c) || d.is_candidate[c] != 0 {
                return false;
            }
            d.is_candidate[c] = 1;
            d.candidates.push(col);
            true
        });
    }

    /// updateActivityLbChange (upper = false) / updateActivityUbChange
    /// (upper = true)
    #[inline]
    pub fn update_activity(&mut self, col: usize, oldbound: f64, newbound: f64, upper: bool) {
        if upper {
            self.update_activity_side::<true>(col, oldbound, newbound)
        } else {
            self.update_activity_side::<false>(col, oldbound, newbound)
        }
    }

    fn update_activity_side<const UPPER_SIDE: bool>(&mut self, col: usize, oldbound: f64, newbound: f64) {
        let upper = UPPER_SIDE;
        debug_assert!(!*self.infeasible);
        if self.objprop.active {
            self.obj_update_activity(col, oldbound, newbound, upper);
            if *self.infeasible {
                return;
            }
        }

        let feastol = self.feastol;
        let inf = if upper { INF } else { -INF };
        let start = self.a_start[col] as usize;
        let mut end = self.a_start[col + 1] as usize;
        let record = *self.record_redundant_rows && !self.dual_fix.applying_zero_cost;
        let track = self.dual_fix.active && if upper { newbound < oldbound } else { newbound > oldbound };
        // local copies of the slices, so that they stay in registers
        let (mut amin, mut amax, mut nmin, mut nmax) =
            (self.activitymin, self.activitymax, self.activitymininf, self.activitymaxinf);
        let (mut cap, flags, row_lower, row_upper) =
            (self.capacity_threshold, self.propagateflags, self.row_lower, self.row_upper);
        // updateThresholdLbChange / UbChange: the same bound range for every
        // entry
        let (thr_applies, thr_range) = self.threshold_range(col, newbound, upper);
        // SAFETY: read-only model data, valid for the view's lifetime
        let (a_index, a_value) = unsafe { (&self.a_index.get()[start..end], &self.a_value.get()[start..end]) };
        for (k, (&r, &val)) in a_index.iter().zip(a_value).enumerate() {
            let row = r as usize;
            // a lower bound change moves the min activity of rows with a
            // positive coefficient, an upper bound change that of rows with a
            // negative one
            if (val > 0.0) != upper {
                let delta = compute_delta(val, oldbound, newbound, inf, &mut nmin[row]);
                amin[row] += delta;
                if record && row_lower[row] != -INF && row_upper[row] == INF {
                    self.update_redundant_rows(row);
                }
                if track {
                    self.dual_fix_track(row, false);
                }
                if delta <= 0.0 {
                    if thr_applies {
                        cap[row] = max3(cap[row], val.abs() * thr_range, feastol);
                    }
                    continue;
                }
                let ru = row_upper[row];
                if ru != INF && nmin[row] == 0 && amin[row] - ru > feastol {
                    self.set_infeasible(REASON_MODEL_ROW_UPPER, row as i32);
                    end = start + k + 1;
                    break;
                }
                if nmin[row] <= 1 && flags[row] == 0 && ru != INF {
                    self.mark_propagate(row);
                }
            } else {
                let delta = compute_delta(val, oldbound, newbound, inf, &mut nmax[row]);
                amax[row] += delta;
                if record && row_lower[row] == -INF && row_upper[row] != INF {
                    self.update_redundant_rows(row);
                }
                if track {
                    self.dual_fix_track(row, true);
                }
                if delta >= 0.0 {
                    if thr_applies {
                        cap[row] = max3(cap[row], val.abs() * thr_range, feastol);
                    }
                    continue;
                }
                let rl = row_lower[row];
                if rl != -INF && nmax[row] == 0 && rl - amax[row] > feastol {
                    self.set_infeasible(REASON_MODEL_ROW_LOWER, row as i32);
                    end = start + k + 1;
                    break;
                }
                if nmax[row] <= 1 && flags[row] == 0 && rl != -INF {
                    self.mark_propagate(row);
                }
            }
        }

        if !*self.infeasible {
            // If cut pool i finds infeasibility, the pools after it still
            // update their thresholds and the pools before it revert their
            // activity changes
            let mut infeascutpool = -1;
            for i in 0..self.cutpools.len() {
                if !*self.infeasible {
                    self.cut_update_activity::<UPPER_SIDE>(i, col, oldbound, newbound, true, true, false);
                    if *self.infeasible {
                        infeascutpool = i as i32;
                    }
                } else {
                    self.cut_update_activity::<UPPER_SIDE>(i, col, oldbound, newbound, true, false, true);
                }
            }
            for i in 0..infeascutpool.max(0) as usize {
                self.cut_update_activity::<UPPER_SIDE>(i, col, oldbound, newbound, false, true, true);
            }
        }

        if *self.infeasible {
            let (oldbound, newbound) = (newbound, oldbound);
            for (&r, &val) in a_index[..end - start].iter().zip(a_value) {
                let row = r as usize;
                if (val > 0.0) != upper {
                    let d = compute_delta(val, oldbound, newbound, inf, &mut nmin[row]);
                    amin[row] += d;
                } else {
                    let d = compute_delta(val, oldbound, newbound, inf, &mut nmax[row]);
                    amax[row] += d;
                }
            }
            if self.objprop.active {
                self.obj_update_activity(col, oldbound, newbound, upper);
            }
        } else {
            for p in 0..self.conflictpools.len() {
                self.conflict_update_activity(p, col, oldbound, newbound, upper);
            }
        }
    }

    /// CutpoolPropagation::markPropagateCut
    fn mark_propagate_cut_in(&self, cp: &mut CCutProp, cut: usize) {
        if cp.propagatecutflags[cut] == 0
            && (cp.activitycutsinf[cut] == 1
                || (cp.rhs[cut] - cp.activitycuts[cut] <= cp.capacity_threshold[cut]))
        {
            self.push_i32(cp.propagatecutinds, cut as i32);
            cp.propagatecutflags[cut] |= 1;
        }
    }

    /// HighsDomain::markPropagateCut
    pub fn mark_propagate_cut(&mut self, reason: Reason) {
        if reason.kind < 0 {
            return;
        }
        let k = reason.kind as usize;
        let i = reason.index as usize;
        if k < self.cutpools.len() {
            let cp = self.cutpool(k);
            self.mark_propagate_cut_in(cp, i);
        } else {
            let cp = self.conflictpool(k - self.cutpools.len());
            self.mark_propagate_conflict(cp, i);
        }
    }

    /// ConflictPoolPropagation::markPropagateConflict
    #[inline]
    fn mark_propagate_conflict(&self, cp: &mut CConfProp, conflict: usize) {
        if cp.conflict_flag[conflict] < 2 {
            self.push_i32(cp.propagate_conflict_inds, conflict as i32);
            cp.conflict_flag[conflict] |= 4;
        }
    }

    /// CutpoolPropagation::updateActivityLbChange / UbChange
    #[allow(clippy::too_many_arguments)]
    fn cut_update_activity<const UPPER_SIDE: bool>(
        &mut self,
        pool: usize,
        col: usize,
        oldbound: f64,
        newbound: f64,
        threshold: bool,
        activity: bool,
        infeasdomain: bool,
    ) {
        let upper = UPPER_SIDE;
        let cp = self.cutpool(pool);
        let feastol = self.feastol;
        let inf = if upper { INF } else { -INF };
        let (rowindex, value, mut cap) = (cp.ar_rowindex, cp.ar_value, cp.capacity_threshold);
        let (thr_applies, thr_range) = self.threshold_range(col, newbound, upper);
        // the entries whose threshold a relaxation changes, and those whose
        // min activity the bound change moves
        let (relax_head, relax_next, act_head, act_next) = if upper {
            (cp.head_pos, cp.next_pos, cp.head_neg, cp.next_neg)
        } else {
            (cp.head_neg, cp.next_neg, cp.head_pos, cp.next_pos)
        };
        let relaxed = if upper { newbound > oldbound } else { newbound < oldbound };
        if relaxed && threshold && thr_applies {
            let mut it = relax_head[col];
            while it != -1 {
                let row = rowindex[it as usize] as usize;
                let val = value[it as usize];
                cap[row] = max3(cap[row], val.abs() * thr_range, feastol);
                it = relax_next[it as usize];
            }
        }

        if !activity {
            return;
        }

        let (mut act, mut ninf, rhs) = (cp.activitycuts, cp.activitycutsinf, cp.rhs);
        if !infeasdomain {
            let mut it = act_head[col];
            while it != -1 {
                let row = rowindex[it as usize] as usize;
                let val = value[it as usize];
                let deltamin = compute_delta(val, oldbound, newbound, inf, &mut ninf[row]);
                act[row] += deltamin;
                if deltamin <= 0.0 {
                    if thr_applies {
                        cap[row] = max3(cap[row], val.abs() * thr_range, feastol);
                    }
                } else if ninf[row] == 0 && act[row] - rhs[row] > feastol {
                    self.set_infeasible(cp.cutpoolindex, row as i32);
                    break;
                } else {
                    self.mark_propagate_cut_in(cp, row);
                }
                it = act_next[it as usize];
            }
        }

        if *self.infeasible {
            let reason = *self.infeasible_reason;
            let (oldbound, newbound) = (newbound, oldbound);
            let mut it = act_head[col];
            while it != -1 {
                let row = rowindex[it as usize] as usize;
                let val = value[it as usize];
                let d = compute_delta(val, oldbound, newbound, inf, &mut ninf[row]);
                act[row] += d;
                if reason.index == row as i32 && reason.kind == cp.cutpoolindex {
                    break;
                }
                it = act_next[it as usize];
            }
        }
    }

    /// ConflictPoolPropagation::updateActivityLbChange / UbChange
    fn conflict_update_activity(&mut self, pool: usize, col: usize, oldbound: f64, newbound: f64, upper: bool) {
        let cp = self.conflictpool(pool);
        let mut i = if upper { cp.col_upper_watched[col] } else { cp.col_lower_watched[col] };
        while i != -1 {
            let w = cp.watched[i as usize];
            let conflict = (i >> 1) as usize;
            let b = w.domchg.boundval;
            let delta = if upper {
                (b < newbound) as u8 as i32 - (b < oldbound) as u8 as i32
            } else {
                (b > newbound) as u8 as i32 - (b > oldbound) as u8 as i32
            };
            if delta != 0 {
                cp.conflict_flag[conflict] = cp.conflict_flag[conflict].wrapping_add(delta as u8);
                self.mark_propagate_conflict(cp, conflict);
            }
            i = w.next;
        }
    }

    /// doChangeBound: sets the bound and updates the activities; returns the
    /// old bound
    pub fn do_change_bound(&mut self, chg: DomChg) -> f64 {
        let col = chg.column as usize;
        let upper = chg.boundtype != LOWER;
        let oldbound = if upper { self.col_upper[col] } else { self.col_lower[col] };
        if upper {
            self.col_upper[col] = chg.boundval;
        } else {
            self.col_lower[col] = chg.boundval;
        }
        if oldbound != chg.boundval {
            if !*self.infeasible {
                self.update_activity(col, oldbound, chg.boundval, upper);
            }
            if self.changedcolsflags[col] == 0 {
                self.changedcolsflags[col] = 1;
                self.push_i32(self.changedcols, col as i32);
            }
        }
        oldbound
    }

    /// changeBound without the fixings implied by a fixed binary; returns
    /// the column and value of such a fixing, if any
    pub fn change_bound_no_implications(&mut self, mut chg: DomChg, reason: Reason) -> Option<(i32, i32)> {
        let col = chg.column as usize;
        let detail = || {
            let k = reason.kind;
            let mut o = format!("{} cut pools, {} conflict pools; ", self.cutpools.len(), self.conflictpools.len());
            let (lo, up) = unsafe { (self.col_lower.get(), self.col_upper.get()) };
            let x = super::dbgsol::X.read().unwrap();
            let (inds, vals, rhs, what): (Vec<i32>, Vec<f64>, f64, String) = if k >= 0 && (k as usize) < self.cutpools.len() {
                let (cp, i) = (self.cutpool(k as usize), reason.index as usize);
                let [a, b] = cp.ar_range[i];
                (cp.ar_index[a as usize..b as usize].to_vec(), cp.ar_value[a as usize..b as usize].to_vec(), cp.rhs[i],
                    format!("cut {i} of pool {k}: stored min activity {:?} ({} infinite), threshold {:?}", cp.activitycuts[i].to_f64(), cp.activitycutsinf[i], cp.capacity_threshold[i]))
            } else if k == -2 - 1 || k == -4 {
                let (a, b) = self.row(reason.index as usize);
                (a.to_vec(), b.to_vec(), self.row_upper[reason.index as usize], format!("row {} [{}, {}]", reason.index, self.row_lower[reason.index as usize], self.row_upper[reason.index as usize]))
            } else {
                return o;
            };
            let min: f64 = inds.iter().zip(&vals).map(|(&j, &v)| if v > 0.0 { v * lo[j as usize] } else { v * up[j as usize] }).sum();
            let at: f64 = inds.iter().zip(&vals).map(|(&j, &v)| v * x[j as usize]).sum();
            o += &format!("{what}\n  true min activity {min:?}, activity at x {at:?}, rhs {rhs:?}\n  (col, coefficient, x, lower, upper): {:?}",
                inds.iter().zip(&vals).map(|(&j, &v)| (j, v, x[j as usize], lo[j as usize], up[j as usize])).collect::<Vec<_>>());
            o
        };
        super::dbgsol::change(unsafe { self.col_lower.get() }, unsafe { self.col_upper.get() }, col, chg.boundval, chg.boundtype == UPPER, reason.kind, reason.index, self.upper_limit, detail);
        let prev_pos;
        let stacksize = self.domchgstack.len() as i32;
        let integral = !self.is_continuous(col);
        if chg.boundtype == LOWER {
            if integral {
                chg.boundval = (chg.boundval - self.feastol).ceil();
            }
            if chg.boundval <= self.col_lower[col] {
                if reason.kind != REASON_BRANCHING {
                    return None;
                }
                chg.boundval = self.col_lower[col];
            }
            if chg.boundval > self.col_upper[col] {
                if chg.boundval - self.col_upper[col] > self.feastol {
                    if !*self.infeasible {
                        *self.infeasible_pos = stacksize;
                        *self.infeasible = true;
                        *self.infeasible_reason = Reason { kind: REASON_CONFLICTING_BOUNDS, index: stacksize };
                    }
                } else {
                    chg.boundval = self.col_upper[col];
                    if chg.boundval == self.col_lower[col] {
                        return None;
                    }
                }
            }
            prev_pos = self.col_lower_pos[col];
            self.col_lower_pos[col] = stacksize;
        } else {
            if integral {
                chg.boundval = (chg.boundval + self.feastol).floor();
            }
            if chg.boundval >= self.col_upper[col] {
                if reason.kind != REASON_BRANCHING {
                    return None;
                }
                chg.boundval = self.col_upper[col];
            }
            if chg.boundval < self.col_lower[col] {
                if self.col_lower[col] - chg.boundval > self.feastol {
                    if !*self.infeasible {
                        *self.infeasible_pos = stacksize;
                        *self.infeasible = true;
                        *self.infeasible_reason = Reason { kind: REASON_CONFLICTING_BOUNDS, index: stacksize };
                    }
                } else {
                    chg.boundval = self.col_lower[col];
                    if chg.boundval == self.col_upper[col] {
                        return None;
                    }
                }
            }
            prev_pos = self.col_upper_pos[col];
            self.col_upper_pos[col] = stacksize;
        }

        if reason.kind == REASON_BRANCHING {
            self.push_i32(self.branchpos, stacksize);
        }

        // isBinary
        let binary = integral && self.col_lower[col] == 0.0 && self.col_upper[col] == 1.0;

        let oldbound = self.do_change_bound(chg);

        let (rp, rd, rr) = (self.reserve_prev, self.reserve_domchg, self.reserve_reason);
        self.prevboundval.push(PrevBound { val: oldbound, pos: prev_pos }, rp);
        self.domchgstack.push(chg, rd);
        self.domchgreason.push(reason, rr);

        if binary && !*self.infeasible && self.is_fixed(col) {
            Some((col as i32, (self.col_lower[col] > 0.5) as i32))
        } else {
            None
        }
    }

    /// backtrack (to_global = false) / backtrackToGlobal (to_global = true)
    pub fn backtrack(&mut self, to_global: bool) -> DomChg {
        let stacksize = self.domchgstack.len() as i32;
        let mut k = stacksize - 1;
        let old_infeasible = *self.infeasible;
        let old_reason = *self.infeasible_reason;

        if *self.infeasible && *self.infeasible_pos == stacksize {
            *self.infeasible = false;
            *self.infeasible_reason = Reason::UNSPECIFIED;
        }

        while k >= 0 {
            let ku = k as usize;
            let prev = self.prevboundval.as_slice()[ku];
            let chg = self.domchgstack.as_slice()[ku];
            let col = chg.column as usize;
            if chg.boundtype == LOWER {
                self.col_lower_pos[col] = prev.pos;
            } else {
                self.col_upper_pos[col] = prev.pos;
            }

            // change back to the previous bound (backtrackToGlobal skips the
            // call when the value is the same, which does nothing)
            if !to_global || prev.val != chg.boundval {
                self.do_change_bound(DomChg { boundval: prev.val, column: chg.column, boundtype: chg.boundtype });
            }

            if *self.infeasible && *self.infeasible_pos == k {
                *self.infeasible = false;
                *self.infeasible_reason = Reason::UNSPECIFIED;
            }

            if !to_global && self.domchgreason.as_slice()[ku].kind == REASON_BRANCHING {
                self.branchpos.pop();
                break;
            }

            k -= 1;
        }

        if old_infeasible {
            self.mark_propagate_cut(old_reason);
            *self.infeasible_reason = Reason::UNSPECIFIED;
            *self.infeasible = false;
        }

        let numreason = self.domchgreason.len();
        for i in (k + 1) as usize..numreason {
            let r = self.domchgreason.as_slice()[i];
            self.mark_propagate_cut(r);
        }

        if k < 0 {
            self.domchgstack.clear();
            self.prevboundval.clear();
            self.domchgreason.clear();
            self.branchpos.clear();
            return DomChg { boundval: 0.0, column: -1, boundtype: LOWER };
        }

        let ku = k as usize;
        let chg = self.domchgstack.as_slice()[ku];
        self.domchgstack.truncate(ku);
        self.domchgreason.truncate(ku);
        self.prevboundval.truncate(ku);
        chg
    }

    /// Whether propagate() has anything to do
    fn have_propagation_rows(&self) -> bool {
        if !self.propagateinds.is_empty() {
            return true;
        }
        if self.objprop.active && self.obj_should_be_propagated() {
            return true;
        }
        for pool in 0..self.cutpools.len() {
            if !self.cutpools[pool].propagatecutinds.is_empty() {
                return true;
            }
        }
        for pool in 0..self.conflictpools.len() {
            if !self.conflictpools[pool].propagate_conflict_inds.is_empty() {
                return true;
            }
        }
        !*self.infeasible && self.dual_fix.is_active()
    }

    /// The model-row part of propagate(): the bound changes of each row in
    /// `rows`, at changedbounds[2 * ARstart[row]..], their numbers (upper
    /// side, lower side) in `counts`
    pub fn propagate_model_rows(&mut self, rows: &[i32], counts: &mut [[i32; 2]], changedbounds: &mut [DomChg]) {
        for (k, &r) in rows.iter().enumerate() {
            let i = r as usize;
            let s = self.ar_start[i] as usize;
            let (index, value) = self.row(i);
            let (rl, ru) = (self.row_lower[i], self.row_upper[i]);
            // the capacity threshold (recomputed if a side is propagated) is
            // computed in the first propagation pass
            let mut cap = None;
            counts[k] = [0, 0];

            if !self.row_upper_redundant(i) {
                self.activitymin[i].renormalize();
                let (n, c) = self.bounds().propagate_row_cap(
                    index,
                    value,
                    ru,
                    self.activitymin[i],
                    self.activitymininf[i],
                    false,
                    &mut changedbounds[2 * s..],
                );
                counts[k][0] = n as i32;
                cap = Some(c);
            }

            if !self.row_lower_redundant(i) {
                self.activitymax[i].renormalize();
                let (amax, nmax) = (self.activitymax[i], self.activitymaxinf[i]);
                let out = &mut changedbounds[2 * s + counts[k][0] as usize..];
                let n = if cap.is_none() {
                    let (n, c) = self.bounds().propagate_row_cap(index, value, rl, amax, nmax, true, out);
                    cap = Some(c);
                    n
                } else {
                    self.bounds().propagate_row(index, value, rl, amax, nmax, true, out)
                };
                counts[k][1] = n as i32;
            }

            if let Some(c) = cap {
                self.capacity_threshold[i] = c;
            }
        }
    }

    /// The cut part of propagate() for cut pool `pool`: as
    /// propagate_model_rows, at changedbounds[rowstart(cut)..], the number in
    /// counts[k][0]
    pub fn propagate_cuts(&mut self, pool: usize, cuts: &[i32], counts: &mut [[i32; 2]], changedbounds: &mut [DomChg]) {
        let cp = self.cutpool(pool);
        for (k, &c) in cuts.iter().enumerate() {
            let i = c as usize;
            counts[k] = [0, 0];
            // first check if cut is marked as deleted
            if cp.propagatecutflags[i] & 2 != 0 {
                continue;
            }
            let [s, e] = cp.ar_range[i];
            let (s, e) = (s as usize, e as usize);
            // SAFETY: the pool's matrix, which nothing writes here
            let (index, value) = unsafe { (&cp.ar_index.get()[s..e], &cp.ar_value.get()[s..e]) };
            cp.activitycuts[i].renormalize();
            let (n, c) = self.bounds().propagate_row_cap(
                index,
                value,
                cp.rhs[i],
                cp.activitycuts[i],
                cp.activitycutsinf[i],
                false,
                &mut changedbounds[s..],
            );
            counts[k][0] = n as i32;
            cp.capacity_threshold[i] = c;
        }
    }

    /// The scratch of a propagate() batch of n rows: the rows, their
    /// counts (sized n) and the bound changes
    #[allow(clippy::type_complexity)]
    fn scratch(&mut self, n: usize) -> (*const [i32], *mut [[i32; 2]], *mut [DomChg]) {
        let r = self.reserve_pair;
        self.scratch_counts.reserve(n, r);
        self.scratch_counts.set_len_filled(n, [0, 0]);
        (self.scratch_inds.as_slice(), self.scratch_counts.as_mut_slice(), self.scratch_bounds.as_mut_slice())
    }

    /// The size propagate() needs for the bound changes of a batch
    fn changed_bound_size(&self) -> usize {
        let mut size = 2 * self.ar_value.len();
        for pool in 0..self.cutpools.len() {
            size = size.max(self.cutpools[pool].ar_value.len());
        }
        size
    }

    /// ConflictPoolPropagation::linkWatchedLiteral (which links a literal
    /// only into a nonempty list, as the C++)
    fn link_watched_literal(cp: &mut CConfProp, pos: usize) {
        let w = cp.watched[pos].domchg;
        let col = w.column as usize;
        let head = if w.boundtype == LOWER { cp.col_lower_watched[col] } else { cp.col_upper_watched[col] };
        cp.watched[pos].prev = -1;
        cp.watched[pos].next = head;
        if head != -1 {
            cp.watched[head as usize].prev = pos as i32;
            if w.boundtype == LOWER {
                cp.col_lower_watched[col] = pos as i32;
            } else {
                cp.col_upper_watched[col] = pos as i32;
            }
        }
    }

    /// ConflictPoolPropagation::unlinkWatchedLiteral
    fn unlink_watched_literal(cp: &mut CConfProp, pos: usize) {
        let w = cp.watched[pos].domchg;
        if w.column == -1 {
            return;
        }
        let col = w.column as usize;
        cp.watched[pos].domchg.column = -1;
        let (prev, next) = (cp.watched[pos].prev, cp.watched[pos].next);
        if prev != -1 {
            cp.watched[prev as usize].next = next;
        } else if w.boundtype == LOWER {
            cp.col_lower_watched[col] = next;
        } else {
            cp.col_upper_watched[col] = next;
        }
        if next != -1 {
            cp.watched[next as usize].prev = prev;
        }
    }

    /// The part of ConflictPoolPropagation::propagateConflict before a bound
    /// change: returns the bound change to make, if any
    fn propagate_conflict_check(&mut self, pool: usize, conflict: usize) -> Option<DomChg> {
        let cp = self.conflictpool(pool);
        // remove propagate flag, but keep watched and deleted information
        cp.conflict_flag[conflict] &= 3 | 8;
        // if two inactive literals are watched or conflict has been deleted skip
        if cp.conflict_flag[conflict] >= 2 {
            return None;
        }
        if *self.infeasible {
            return None;
        }
        let [start, end] = cp.ranges()[conflict];
        if start == -1 {
            Self::unlink_watched_literal(cp, 2 * conflict);
            Self::unlink_watched_literal(cp, 2 * conflict + 1);
            return None;
        }
        let entries = cp.entries();
        let mut inactive = [0usize; 2];
        let mut num_inactive = 0;
        for i in start as usize..end as usize {
            if self.is_active(&entries[i]) {
                continue;
            }
            inactive[num_inactive] = i;
            num_inactive += 1;
            if num_inactive == 2 {
                break;
            }
        }
        cp.conflict_flag[conflict] = num_inactive as u8;
        let reason_kind = (self.cutpools.len() + pool) as i32;
        match num_inactive {
            0 => {
                self.set_infeasible(reason_kind, conflict as i32);
                // SAFETY: resetAge touches only the pool's ages
                unsafe { (self.c.conflict_reset_age)(self.c.dom, pool as i32, conflict as i32) };
                None
            }
            1 => {
                let domchg = self.flip(&entries[inactive[0]]);
                if !self.is_active(&domchg) {
                    Some(domchg)
                } else {
                    None
                }
            }
            _ => {
                for w in 0..2 {
                    let pos = 2 * conflict + w;
                    let e = entries[inactive[w]];
                    if cp.watched[pos].domchg != e {
                        Self::unlink_watched_literal(cp, pos);
                        cp.watched[pos].domchg = e;
                        Self::link_watched_literal(cp, pos);
                    }
                }
                None
            }
        }
    }
}

/// The domain behind a view, for the code that changes bounds: Dom views
/// are borrowed from it and so cannot be alive across a change_bound, which
/// may call back into C++ and re-enter this code
pub struct Ctx {
    c: *mut CDomain,
}

impl Ctx {
    /// # Safety
    /// `c` a valid view whose pointers stay valid during the Ctx's use
    pub unsafe fn new(c: *const CDomain) -> Ctx {
        Ctx { c: c as *mut CDomain }
    }

    #[inline(always)]
    pub fn dom(&mut self) -> Dom<'_> {
        // SAFETY: Ctx::new's contract; the view is the only one alive (the
        // borrow of self)
        unsafe { CDomain::view(self.c) }
    }

    #[inline(always)]
    pub fn infeasible(&mut self) -> bool {
        *self.dom().infeasible
    }

    /// changeBound
    pub fn change_bound(&mut self, chg: DomChg, reason: Reason) {
        let fixing = self.dom().change_bound_no_implications(chg, reason);
        if let Some((col, val)) = fixing {
            // SAFETY: C++ applies the clique table's and the implications'
            // fixings through HighsDomain::changeBound; no view is alive
            unsafe { ((*self.c).implications)((*self.c).dom, col, val) };
        }
    }

    /// checkChangeBound; `rounding`: how far off boundval can be
    pub fn check_change_bound(
        &mut self,
        boundtype: i32,
        col: usize,
        boundval: CDouble,
        rounding: f64,
        reason: Reason,
    ) -> bool {
        let (bound, accept) = {
            let d = self.dom();
            if boundval.abs() * K_HIGHS_TINY > d.feastol {
                return false;
            }
            let rounding = if HIGHS_1_15 { d.feastol } else { max2(rounding, d.feastol) };
            if boundtype == LOWER {
                d.bounds().adjusted_lb(col, boundval, rounding)
            } else {
                d.bounds().adjusted_ub(col, boundval, rounding)
            }
        };
        if !accept {
            return false;
        }
        // Whether the bound changed, not (as the C++) whether it was accepted:
        // an integer column fixed at a fractional value within feastol of an
        // integer (lb = ub = 4.5e-9) accepts ub 0, which changeBound snaps
        // back to lb, a no-op that kept the objective propagation's loop
        // going forever (C++ HiGHS 1.15.1 and latest loop too)
        let before = self.dom().domchgstack.len();
        self.change_bound(DomChg { boundval: bound, column: col as i32, boundtype }, reason);
        self.dom().domchgstack.len() != before || self.infeasible()
    }

    /// ConflictPoolPropagation::propagateConflict
    fn propagate_conflict(&mut self, pool: usize, conflict: usize) {
        let chg = self.dom().propagate_conflict_check(pool, conflict);
        if let Some(chg) = chg {
            let ncutpools = self.dom().cutpools.len();
            self.change_bound(chg, Reason { kind: (ncutpools + pool) as i32, index: conflict as i32 });
            // SAFETY: resetAge touches only the pool's ages
            unsafe { ((*self.c).conflict_reset_age)((*self.c).dom, pool as i32, conflict as i32) };
        }
    }

    /// Applies the bound changes changedbounds[start..start + n] with the
    /// given reason, stopping at infeasibility
    fn apply_changes(&mut self, start: usize, n: usize, reason: Reason) {
        for j in start..start + n {
            let chg = {
                let d = self.dom();
                if *d.infeasible {
                    return;
                }
                d.scratch_bounds.as_slice()[j]
            };
            self.change_bound(chg, reason);
        }
    }

    /// DualFixProbingPropagation::propagate: the columns that lose their
    /// last lock by the sides that are redundant now
    fn dual_fix_propagate(&mut self) {
        let dom = self.dom();
        let mut ptr = dom.dual_fix;
        let d = &mut *ptr;
        while d.num_propagated < d.sides.len() {
            let side = d.sides[d.num_propagated];
            d.num_propagated += 1;
            let (index, value) = dom.row(side as usize / 2);
            for (&col, &val) in index.iter().zip(value) {
                let c = col as usize;
                if dom.is_fixed(c) || val == 0.0 {
                    continue;
                }
                let bound = ((val > 0.0) == (side % 2 == 1)) as usize;
                let cost = dom.col_cost[c];
                if if bound == 1 { cost > 0.0 } else { cost < 0.0 } {
                    continue;
                }
                if d.unlocked[0][c] == 0 && d.unlocked[1][c] == 0 {
                    d.touched.push(col);
                }
                d.unlocked[bound][c] += 1;
                if d.unlocked[bound][c] == d.locks[bound][c] && d.is_candidate[c] == 0 {
                    d.candidates.push(col);
                    d.is_candidate[c] = 1;
                }
            }
        }

        // (a bound change below only adds sides)
        let candidates = std::mem::take(&mut d.candidates);
        for &col in &candidates {
            let c = col as usize;
            let dom = self.dom();
            if dom.is_fixed(c) {
                continue;
            }
            let mut ptr = dom.dual_fix;
            let d = &mut *ptr;
            let cost = dom.col_cost[c];
            let (lower, upper) = (dom.col_lower[c], dom.col_upper[c]);
            let to_lower = lower != -INF && cost >= 0.0 && d.unlocked[0][c] == d.locks[0][c];
            let to_upper = upper != INF && cost <= 0.0 && d.unlocked[1][c] == d.locks[1][c];
            if !to_lower && !to_upper {
                continue;
            }
            if cost == 0.0 {
                let bound = d.zero_cost_bound[c].unwrap_or(!to_lower as usize);
                if [to_lower, to_upper][bound] {
                    d.zero_cost.push((col, bound));
                }
                continue;
            }
            self.fix_at(col, !to_lower);
            if self.infeasible() {
                break;
            }
        }
        let mut ptr = self.dom().dual_fix;
        for &col in &candidates {
            ptr.is_candidate[col as usize] = 0;
        }
    }

    /// propagateZeroCosts
    fn dual_fix_propagate_zero_costs(&mut self) {
        let mut ptr = self.dom().dual_fix;
        if ptr.zero_cost.is_empty() {
            return;
        }
        if ptr.lifting.is_some() {
            // SAFETY: reads the domain's redundant rows and stores them for
            // the literal; no view is alive
            unsafe { ((*self.c).store_lifting)((*self.c).dom) };
            ptr.lifting = None;
        }
        ptr.applying_zero_cost = true;
        if ptr.zero_cost_start == i32::MAX {
            ptr.zero_cost_start = self.dom().domchgstack.len() as i32;
        }
        for (col, bound) in std::mem::take(&mut ptr.zero_cost) {
            if self.dom().is_fixed(col as usize) {
                continue;
            }
            self.fix_at(col, bound == 1);
            if self.infeasible() {
                break;
            }
            ptr.zero_cost_bound[col as usize] = Some(bound);
        }
    }

    /// Fixes the column at its upper or lower bound
    fn fix_at(&mut self, column: i32, at_upper: bool) {
        let dom = self.dom();
        let chg = if at_upper {
            DomChg { boundval: dom.col_upper[column as usize], column, boundtype: LOWER }
        } else {
            DomChg { boundval: dom.col_lower[column as usize], column, boundtype: UPPER }
        };
        self.change_bound(chg, Reason::UNSPECIFIED);
    }

    /// Whether chg would not tighten the current bound
    fn redundant(&mut self, chg: &DomChg) -> bool {
        let d = self.dom();
        let c = chg.column as usize;
        if chg.boundtype == LOWER {
            chg.boundval <= d.col_lower[c]
        } else {
            chg.boundval >= d.col_upper[c]
        }
    }

    /// changeBound with an unspecified reason, then propagate(); returns
    /// whether the domain is infeasible
    fn change_and_propagate(&mut self, chg: DomChg, reason: Reason) -> bool {
        self.change_bound(chg, reason);
        if !self.infeasible() {
            self.propagate();
        }
        self.infeasible()
    }

    /// setDomainChangeStack (branching = None) / setDomainChangeStack with
    /// branching positions
    pub fn set_domain_change_stack(&mut self, stack: &[DomChg], branching: Option<&[i32]>, symmetry: bool) {
        let _free = super::dbgsol::Free::new();
        {
            let mut d = self.dom();
            *d.infeasible = false;
            let (mut lpos, mut upos) = (d.col_lower_pos, d.col_upper_pos);
            for chg in d.domchgstack.as_slice() {
                if chg.boundtype == LOWER {
                    lpos[chg.column as usize] = -1;
                } else {
                    upos[chg.column as usize] = -1;
                }
            }
            d.prevboundval.clear();
            d.domchgstack.clear();
            d.domchgreason.clear();
            d.branchpos.clear();
        }
        let Some(branching) = branching else {
            for chg in stack {
                if self.redundant(chg) {
                    continue;
                }
                self.change_bound(*chg, Reason::UNSPECIFIED);
                if self.infeasible() {
                    break;
                }
            }
            return;
        };

        let stacksize = stack.len();
        let mut k = 0;
        for &branch_pos in branching {
            while k < branch_pos as usize {
                if !self.redundant(&stack[k]) && self.change_and_propagate(stack[k], Reason::UNSPECIFIED) {
                    return;
                }
                k += 1;
            }

            if k == stacksize {
                return;
            }

            // With `symmetry` a redundant branching bound change keeps its
            // status as a branching, for computing correct stabilizers.
            // 1.15.1 dropped it if it is strictly redundant in the global
            // domain, or if there is already a local bound change that makes
            // it redundant: but that one may follow from an earlier entry
            // that itself followed from this branching (the stack keeps
            // each column's last change only), and then the symmetry
            // handling saw no branching on the column (HiGHS PR #3357)
            let chg = stack[k];
            if !symmetry {
                let d = self.dom();
                let c = chg.column as usize;
                if chg.boundtype == LOWER {
                    if chg.boundval <= d.col_lower[c] && (chg.boundval < d.col_lower[c] || d.col_lower_pos[c] != -1) {
                        continue;
                    }
                } else if chg.boundval >= d.col_upper[c] && (chg.boundval > d.col_upper[c] || d.col_upper_pos[c] != -1) {
                    continue;
                }
            }

            if self.change_and_propagate(chg, Reason { kind: REASON_BRANCHING, index: 0 }) {
                return;
            }
        }

        while k < stacksize {
            if !self.redundant(&stack[k]) && self.change_and_propagate(stack[k], Reason::UNSPECIFIED) {
                break;
            }
            k += 1;
        }
    }

    /// propagate()
    pub fn propagate(&mut self) -> bool {
        {
            let d = self.dom();
            if !d.have_propagation_rows() {
                return false;
            }
            // zeroed, not filled: as with the C++'s new[] (in each call),
            // only the pages propagation writes become resident
            let size = d.changed_bound_size();
            let mut b = d.scratch_bounds;
            if b.len() < size {
                let size = size.max(2 * b.len());
                let layout = std::alloc::Layout::array::<DomChg>(size).unwrap();
                // SAFETY: Rust-owned; all-zero bytes are a DomChg
                unsafe {
                    drop(b.take_vec());
                    let p = std::alloc::alloc_zeroed(layout) as *mut DomChg;
                    if p.is_null() {
                        std::alloc::handle_alloc_error(layout);
                    }
                    *b = StdVec::from_vec(Vec::from_raw_parts(p, size, size));
                }
            }
        }

        while self.dom().have_propagation_rows() {
            if self.dom().objprop.active {
                self.obj_propagate();
            }

            let numconflictpools = self.dom().conflictpools.len();
            for pool in 0..numconflictpools {
                loop {
                    let n = {
                        let d = self.dom();
                        let mut inds = d.conflictpools[pool].propagate_conflict_inds;
                        if inds.is_empty() {
                            break;
                        }
                        let mut scratch = d.scratch_inds;
                        scratch.swap(&mut inds);
                        scratch.len()
                    };
                    for k in 0..n {
                        let conflict = self.dom().scratch_inds.as_slice()[k];
                        self.propagate_conflict(pool, conflict as usize);
                    }
                    self.dom().scratch_inds.clear();
                }
            }

            let n = {
                let mut d = self.dom();
                if d.propagateinds.is_empty() {
                    0
                } else {
                    let (mut scratch, mut inds) = (d.scratch_inds, d.propagateinds);
                    scratch.swap(&mut inds);
                    for &row in scratch.as_slice() {
                        d.propagateflags[row as usize] = 0;
                    }
                    scratch.len()
                }
            };
            if n != 0 {
                if !self.infeasible() {
                    {
                        let mut d = self.dom();
                        let (rows, counts, bounds) = d.scratch(n);
                        // SAFETY: the scratch vectors are distinct from the
                        // data propagate_model_rows reads and writes
                        unsafe { d.propagate_model_rows(&*rows, &mut *counts, &mut *bounds) };
                    }
                    for k in 0..n {
                        let (row, cnt, start) = {
                            let d = self.dom();
                            let row = d.scratch_inds.as_slice()[k];
                            (row, d.scratch_counts.as_slice()[k], 2 * d.ar_start[row as usize] as usize)
                        };
                        if cnt[0] != 0 {
                            self.apply_changes(start, cnt[0] as usize, Reason { kind: REASON_MODEL_ROW_UPPER, index: row });
                            if self.infeasible() {
                                break;
                            }
                        }
                        if cnt[1] != 0 {
                            self.apply_changes(
                                start + cnt[0] as usize,
                                cnt[1] as usize,
                                Reason { kind: REASON_MODEL_ROW_LOWER, index: row },
                            );
                            if self.infeasible() {
                                break;
                            }
                        }
                    }
                }
                self.dom().scratch_inds.clear();
            }

            let numpools = self.dom().cutpools.len();
            for pool in 0..numpools {
                let n = {
                    let d = self.dom();
                    let cp = d.cutpool(pool);
                    if cp.propagatecutinds.is_empty() {
                        continue;
                    }
                    let mut scratch = d.scratch_inds;
                    scratch.swap(&mut cp.propagatecutinds);
                    for &cut in scratch.as_slice() {
                        cp.propagatecutflags[cut as usize] &= 2;
                    }
                    scratch.len()
                };
                if !self.infeasible() {
                    {
                        let mut d = self.dom();
                        let (cuts, counts, bounds) = d.scratch(n);
                        // SAFETY: as for the model rows
                        unsafe { d.propagate_cuts(pool, &*cuts, &mut *counts, &mut *bounds) };
                    }
                    for k in 0..n {
                        let (cut, cnt, start) = {
                            let d = self.dom();
                            let cut = d.scratch_inds.as_slice()[k];
                            let start = d.cutpools[pool].ar_range[cut as usize][0];
                            (cut, d.scratch_counts.as_slice()[k], start as usize)
                        };
                        if cnt[0] != 0 {
                            // SAFETY: resetAge touches only the pool's ages
                            // and its set of propagation rows
                            unsafe { ((*self.c).cut_reset_age)((*self.c).dom, pool as i32, cut) };
                            self.apply_changes(start, cnt[0] as usize, Reason { kind: pool as i32, index: cut });
                        }
                        if self.infeasible() {
                            break;
                        }
                    }
                }
                self.dom().scratch_inds.clear();
            }

            if !self.infeasible() && self.dom().dual_fix.is_active() {
                self.dual_fix_propagate();
            }
            if !self.infeasible() && self.dom().dual_fix.enabled && !self.dom().have_propagation_rows() {
                self.dual_fix_propagate_zero_costs();
            }
        }
        true
    }
}

/// A CutpoolPropagation's vectors (Rust-owned; the C++ shell refers to
/// them in place), mirrored by highs_rs::CutPropState
#[repr(C)]
pub struct CutPropState {
    pub activitycuts: StdVec<CDouble>,
    pub activitycutsinf: StdVec<i32>,
    pub propagatecutflags: StdVec<u8>,
    pub propagatecutinds: StdVec<i32>,
    pub capacity_threshold: StdVec<f64>,
}

/// A ConflictPoolPropagation's vectors, mirrored by
/// highs_rs::ConfPropState
#[repr(C)]
pub struct ConfPropState {
    pub col_lower_watched: StdVec<i32>,
    pub col_upper_watched: StdVec<i32>,
    pub conflict_flag: StdVec<u8>,
    pub propagate_conflict_inds: StdVec<i32>,
    pub watched: StdVec<WatchedLiteral>,
}

macro_rules! owned_state {
    ($t:ident, $($f:ident),*) => {
        impl Clone for $t {
            fn clone(&self) -> Self {
                $t { $($f: self.$f.to_owned_vec()),* }
            }
        }
        impl Drop for $t {
            fn drop(&mut self) {
                // SAFETY: Rust-owned vectors
                unsafe { $(drop(self.$f.take_vec());)* }
            }
        }
        impl $t {
            /// std::vector assignment of each vector
            fn assign_from(&mut self, o: &$t) {
                $(
                    // SAFETY: Rust-owned
                    let mut x = unsafe { self.$f.take_vec() };
                    x.clear();
                    x.extend_from_slice(o.$f.as_slice());
                    self.$f = StdVec::from_vec(x);
                )*
            }
        }
    };
}
owned_state!(CutPropState, activitycuts, activitycutsinf, propagatecutflags, propagatecutinds, capacity_threshold);
owned_state!(ConfPropState, col_lower_watched, col_upper_watched, conflict_flag, propagate_conflict_inds, watched);

/// ConflictPoolPropagation::linkWatchedLiteral (links a literal only into
/// a nonempty list, as the C++)
fn link_watched(watched: &mut [WatchedLiteral], lower: &mut [i32], upper: &mut [i32], pos: usize) {
    let w = watched[pos].domchg;
    let col = w.column as usize;
    let head = if w.boundtype == LOWER { lower[col] } else { upper[col] };
    watched[pos].prev = -1;
    watched[pos].next = head;
    if head != -1 {
        watched[head as usize].prev = pos as i32;
        if w.boundtype == LOWER {
            lower[col] = pos as i32;
        } else {
            upper[col] = pos as i32;
        }
    }
}

/// ConflictPoolPropagation::unlinkWatchedLiteral
fn unlink_watched(watched: &mut [WatchedLiteral], lower: &mut [i32], upper: &mut [i32], pos: usize) {
    let w = watched[pos].domchg;
    if w.column == -1 {
        return;
    }
    let col = w.column as usize;
    watched[pos].domchg.column = -1;
    let (prev, next) = (watched[pos].prev, watched[pos].next);
    if prev != -1 {
        watched[prev as usize].next = next;
    } else if w.boundtype == LOWER {
        lower[col] = next;
    } else {
        upper[col] = next;
    }
    if next != -1 {
        watched[next as usize].prev = prev;
    }
}

impl CutPropState {
    fn new() -> Self {
        CutPropState {
            activitycuts: StdVec::from_vec(Vec::new()),
            activitycutsinf: StdVec::from_vec(Vec::new()),
            propagatecutflags: StdVec::from_vec(Vec::new()),
            propagatecutinds: StdVec::from_vec(Vec::new()),
            capacity_threshold: StdVec::from_vec(Vec::new()),
        }
    }

    /// CutpoolPropagation::cutAdded on a domain with bounds `b`
    /// (`global`: the solver's global domain)
    fn cut_added(&mut self, pool: &super::cutpool::CutPool, cut: usize, b: &Bounds, propagate: bool, global: bool) {
        if !propagate && !global {
            return;
        }
        let (s, e) = pool.matrix.row_range(cut as i32);
        let (index, value) = (&pool.matrix.ar_index[s..e], &pool.matrix.ar_value[s..e]);
        if self.activitycuts.len() <= cut {
            resize(&mut self.activitycuts, cut + 1, CDouble::default());
            resize(&mut self.activitycutsinf, cut + 1, 0);
            resize(&mut self.propagatecutflags, cut + 1, 2);
            resize(&mut self.capacity_threshold, cut + 1, 0.0);
        }
        self.propagatecutflags.as_mut_slice()[cut] &= !2u8;
        let (ninf, act) = b.compute_activity(index, value, false);
        self.activitycutsinf.as_mut_slice()[cut] = ninf;
        self.activitycuts.as_mut_slice()[cut] = act;
        if propagate {
            self.capacity_threshold.as_mut_slice()[cut] = b.capacity_threshold_of(index, value);
            // markPropagateCut
            if self.propagatecutflags[cut] == 0
                && (self.activitycutsinf[cut] == 1
                    || pool.rhs[cut] - self.activitycuts[cut].to_f64() <= self.capacity_threshold[cut])
            {
                self.propagatecutinds.push(cut as i32, rs_reserve::<i32>);
                self.propagatecutflags.as_mut_slice()[cut] |= 1;
            }
        }
    }
}

impl ConfPropState {
    fn new(ncol: usize) -> Self {
        ConfPropState {
            col_lower_watched: StdVec::from_vec(vec![-1; ncol]),
            col_upper_watched: StdVec::from_vec(vec![-1; ncol]),
            conflict_flag: StdVec::from_vec(Vec::new()),
            propagate_conflict_inds: StdVec::from_vec(Vec::new()),
            watched: StdVec::from_vec(Vec::new()),
        }
    }

    fn link(&mut self, pos: usize) {
        link_watched(
            self.watched.as_mut_slice(),
            self.col_lower_watched.as_mut_slice(),
            self.col_upper_watched.as_mut_slice(),
            pos,
        )
    }

    fn unlink(&mut self, pos: usize) {
        unlink_watched(
            self.watched.as_mut_slice(),
            self.col_lower_watched.as_mut_slice(),
            self.col_upper_watched.as_mut_slice(),
            pos,
        )
    }

    /// ConflictPoolPropagation::conflictDeleted
    fn conflict_deleted(&mut self, conflict: usize) {
        self.conflict_flag.as_mut_slice()[conflict] |= 8;
        self.unlink(2 * conflict);
        self.unlink(2 * conflict + 1);
    }

    /// ConflictPoolPropagation::conflictAdded on a domain with bounds `b`
    fn conflict_added(&mut self, pool: &ConflictPool, conflict: usize, b: &Bounds) {
        let [start, end] = pool.ranges[conflict];
        let entries = &pool.entries;
        if self.conflict_flag.len() <= conflict {
            let unwatched = WatchedLiteral { domchg: DomChg { boundval: 0.0, column: -1, boundtype: LOWER }, prev: -1, next: -1 };
            resize(&mut self.watched, 2 * conflict + 2, unwatched);
            resize(&mut self.conflict_flag, conflict + 1, 0);
        }
        let is_active = |d: &DomChg| {
            let c = d.column as usize;
            if d.boundtype == LOWER {
                d.boundval <= b.col_lower[c]
            } else {
                d.boundval >= b.col_upper[c]
            }
        };
        let pos_of = |d: &DomChg| {
            let c = d.column as usize;
            if d.boundtype == LOWER {
                b.col_lower_pos[c]
            } else {
                b.col_upper_pos[c]
            }
        };
        let mut num_watched = 0usize;
        for i in start..end {
            let e = entries[i as usize];
            if is_active(&e) {
                continue;
            }
            let watch_pos = 2 * conflict + num_watched;
            self.watched.as_mut_slice()[watch_pos].domchg = e;
            self.link(watch_pos);
            num_watched += 1;
            if num_watched == 2 {
                break;
            }
        }
        match num_watched {
            0 => {
                // the two latest active entries (stack position, entry)
                let mut latest = [(0i32, 0i32); 2];
                let mut num_active = 0;
                for i in start..end {
                    let pos = pos_of(&entries[i as usize]);
                    match num_active {
                        0 => {
                            latest[0] = (pos, i);
                            num_active = 1;
                        }
                        1 => {
                            latest[1] = (pos, i);
                            num_active = 2;
                            if latest[0].0 < latest[1].0 {
                                latest.swap(0, 1);
                            }
                        }
                        _ => {
                            if pos > latest[1].0 {
                                latest[1] = (pos, i);
                                if latest[0].0 < latest[1].0 {
                                    latest.swap(0, 1);
                                }
                            }
                        }
                    }
                }
                for (k, &(_, i)) in latest.iter().enumerate().take(num_active) {
                    let watch_pos = 2 * conflict + k;
                    self.watched.as_mut_slice()[watch_pos].domchg = entries[i as usize];
                    self.link(watch_pos);
                }
            }
            1 => {
                let (mut latest_active, mut latest_pos) = (-1i32, -1i32);
                for i in start..end {
                    let pos = pos_of(&entries[i as usize]);
                    if pos > latest_pos {
                        latest_active = i;
                        latest_pos = pos;
                    }
                }
                if latest_active != -1 {
                    let watch_pos = 2 * conflict + 1;
                    self.watched.as_mut_slice()[watch_pos].domchg = entries[latest_active as usize];
                    self.link(watch_pos);
                }
            }
            _ => {}
        }
        let f = &mut self.conflict_flag.as_mut_slice()[conflict];
        *f = num_watched as u8 | (*f & 4);
        // markPropagateConflict
        if self.conflict_flag[conflict] < 2 {
            self.propagate_conflict_inds.push(conflict as i32, rs_reserve::<i32>);
            self.conflict_flag.as_mut_slice()[conflict] |= 4;
        }
    }
}

pub mod poolprop_ffi {
    //! The C++ CutpoolPropagation / ConflictPoolPropagation shells' calls
    use super::*;

    #[no_mangle]
    pub extern "C" fn highs_rs_cutprop_new() -> *mut CutPropState {
        Box::into_raw(Box::new(CutPropState::new()))
    }
    /// # Safety
    /// `s` live
    #[no_mangle]
    pub unsafe extern "C" fn highs_rs_cutprop_clone(s: *const CutPropState) -> *mut CutPropState {
        Box::into_raw(Box::new((*s).clone()))
    }
    /// # Safety
    /// `d`, `s` live
    #[no_mangle]
    pub unsafe extern "C" fn highs_rs_cutprop_assign(d: *mut CutPropState, s: *const CutPropState) {
        if !std::ptr::eq(d, s) {
            (*d).assign_from(&*s)
        }
    }
    /// # Safety
    /// `s` from new/clone, or null
    #[no_mangle]
    pub unsafe extern "C" fn highs_rs_cutprop_free(s: *mut CutPropState) {
        if !s.is_null() {
            drop(Box::from_raw(s));
        }
    }
    /// cutAdded
    ///
    /// # Safety
    /// `s`, `pool`, `b` live
    #[no_mangle]
    pub unsafe extern "C" fn highs_rs_cutprop_cut_added(
        s: *mut CutPropState,
        pool: *const super::super::cutpool::CutPool,
        cut: i32,
        b: *const CBounds,
        propagate: bool,
        global: bool,
    ) {
        (*s).cut_added(&*pool, cut as usize, &(*b).view(), propagate, global)
    }
    /// cutDeleted (`global` and only for propagation: kept)
    ///
    /// # Safety
    /// `s` live
    #[no_mangle]
    pub unsafe extern "C" fn highs_rs_cutprop_cut_deleted(s: *mut CutPropState, cut: i32, keep: bool) {
        let s = &mut *s;
        if !keep && (cut as usize) < s.propagatecutflags.len() {
            s.propagatecutflags.as_mut_slice()[cut as usize] |= 2;
        }
    }

    /// # Safety
    /// none
    #[no_mangle]
    pub extern "C" fn highs_rs_confprop_new(ncol: i32) -> *mut ConfPropState {
        Box::into_raw(Box::new(ConfPropState::new(ncol as usize)))
    }
    /// # Safety
    /// `s` live
    #[no_mangle]
    pub unsafe extern "C" fn highs_rs_confprop_clone(s: *const ConfPropState) -> *mut ConfPropState {
        Box::into_raw(Box::new((*s).clone()))
    }
    /// # Safety
    /// `d`, `s` live
    #[no_mangle]
    pub unsafe extern "C" fn highs_rs_confprop_assign(d: *mut ConfPropState, s: *const ConfPropState) {
        if !std::ptr::eq(d, s) {
            (*d).assign_from(&*s)
        }
    }
    /// # Safety
    /// `s` from new/clone, or null
    #[no_mangle]
    pub unsafe extern "C" fn highs_rs_confprop_free(s: *mut ConfPropState) {
        if !s.is_null() {
            drop(Box::from_raw(s));
        }
    }
    /// conflictAdded
    ///
    /// # Safety
    /// `s`, `pool`, `b` live
    #[no_mangle]
    pub unsafe extern "C" fn highs_rs_confprop_conflict_added(
        s: *mut ConfPropState,
        pool: *const ConflictPool,
        conflict: i32,
        b: *const CBounds,
    ) {
        (*s).conflict_added(&*pool, conflict as usize, &(*b).view())
    }
    /// conflictDeleted
    ///
    /// # Safety
    /// `s` live
    #[no_mangle]
    pub unsafe extern "C" fn highs_rs_confprop_conflict_deleted(s: *mut ConfPropState, conflict: i32) {
        (*s).conflict_deleted(conflict as usize)
    }
}

pub mod ffi {
    //! The `extern "C"` entry points called by HighsDomain (under HIGHS_RUST)
    use super::*;

    #[no_mangle]
    pub unsafe extern "C" fn highs_rs_domain_set_domain_change_stack(
        d: *const CDomain,
        stack: *const DomChg,
        len: i32,
        branching: *const i32,
        nbranching: i32,
    ) {
        let branching = if branching.is_null() { None } else { Some(sl(branching, nbranching)) };
        Ctx::new(d).set_domain_change_stack(sl(stack, len), branching, false);
    }

    #[no_mangle]
    pub unsafe extern "C" fn highs_rs_domain_tighten_coefficients(
        b: *const CBounds,
        inds: *const i32,
        vals: *mut f64,
        len: i32,
        rhs: *mut f64,
    ) {
        (*b).view().tighten_coefficients(sl(inds, len), sl_mut(vals, len), &mut *rhs);
    }

    #[no_mangle]
    pub unsafe extern "C" fn highs_rs_domain_change_bound(d: *const CDomain, chg: DomChg, reason: Reason) {
        Ctx::new(d).change_bound(chg, reason);
    }

    #[no_mangle]
    pub unsafe extern "C" fn highs_rs_domain_propagate(d: *const CDomain) -> bool {
        Ctx::new(d).propagate()
    }

    #[no_mangle]
    pub unsafe extern "C" fn highs_rs_domain_backtrack(d: *const CDomain, to_global: bool) -> DomChg {
        CDomain::view(d as *mut CDomain).backtrack(to_global)
    }

    #[no_mangle]
    pub unsafe extern "C" fn highs_rs_domain_compute_row_activities(d: *const CDomain) {
        CDomain::view(d as *mut CDomain).compute_row_activities();
    }

    #[no_mangle]
    pub unsafe extern "C" fn highs_rs_domain_compute_activity(
        b: *const CBounds,
        index: *const i32,
        value: *const f64,
        len: i32,
        max: bool,
        ninf: *mut i32,
        activity: *mut CDouble,
    ) {
        let (n, a) = (*b).view().compute_activity(sl(index, len), sl(value, len), max);
        *ninf = n;
        *activity = a;
    }

    #[no_mangle]
    pub unsafe extern "C" fn highs_rs_domain_propagate_row(
        b: *const CBounds,
        index: *const i32,
        value: *const f64,
        len: i32,
        rhs: f64,
        activity: *const CDouble,
        ninf: i32,
        lower: bool,
        out: *mut DomChg,
    ) -> i32 {
        // propagate_row writes at most one change per entry
        (*b).view().propagate_row(sl(index, len), sl(value, len), rhs, *activity, ninf, lower, sl_mut(out, len))
            as i32
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn std_vec_layout() {
        assert_eq!(std::mem::size_of::<StdVec<i32>>(), 3 * std::mem::size_of::<usize>());
        assert_eq!(std::mem::size_of::<DomChg>(), 16);
        assert_eq!(std::mem::size_of::<PrevBound>(), 16);
        assert_eq!(std::mem::size_of::<WatchedLiteral>(), 24);
    }

    /// x0 + 2 x1 <= 4 with integer x0, x1 in [0, 10]
    #[test]
    fn propagate_knapsack_row() {
        let index = [0, 1];
        let value = [1.0, 2.0];
        let (col_lower, col_upper) = (vec![0.0, 0.0], vec![10.0, 10.0]);
        let b = Bounds {
            feastol: 1e-6,
            epsilon: 1e-9,
            col_lower: &col_lower,
            col_upper: &col_upper,
            integrality: &[1, 1],
            col_lower_pos: &[-1, -1],
            col_upper_pos: &[-1, -1],
            prevboundval: &[],
            infeasible: false,
            infeasible_pos: 0,
        };
        let (ninf, act) = b.compute_activity(&index, &value, false);
        assert_eq!((ninf, act.to_f64()), (0, 0.0));
        let mut chg = [DomChg::default(); 2];
        assert_eq!(b.propagate_row(&index, &value, 4.0, act, ninf, false, &mut chg), 2);
        assert_eq!(chg[0], DomChg { boundval: 4.0, column: 0, boundtype: UPPER });
        assert_eq!(chg[1], DomChg { boundval: 2.0, column: 1, boundtype: UPPER });
    }

    /// Part of a cut of neos-4805882-barwon that came through presolve:
    /// with x0 = x1 = 1 its side, 3.6e-13 off, asks for x2 >= 1.2e-5
    #[test]
    fn a_tiny_coefficient_does_not_blow_up_a_rounding_error() {
        let (index, value) = ([0, 1, 2], [-3.999999999999616, -1.999999999999808, -2.850765534745392e-8]);
        let rhs = -5.99999999999978;
        let b = Bounds {
            feastol: 1e-6,
            epsilon: 1e-9,
            col_lower: &[1.0, 1.0, 0.0],
            col_upper: &[1.0, 1.0, 1.0],
            integrality: &[1, 1, 1],
            col_lower_pos: &[-1, -1, -1],
            col_upper_pos: &[-1, -1, -1],
            prevboundval: &[],
            infeasible: false,
            infeasible_pos: 0,
        };
        let (ninf, act) = b.compute_activity(&index, &value, false);
        let mut chg = [DomChg::default(); 3];
        let n = b.propagate_row(&index, &value, rhs, act, ninf, false, &mut chg);
        assert_eq!(n, if HIGHS_1_15 { 1 } else { 0 });
        // a side off by more than any rounding still counts
        assert_eq!(b.propagate_row(&index, &value, rhs - 1e-8, act, ninf, false, &mut chg), 1);
        assert_eq!(chg[0], DomChg { boundval: 1.0, column: 2, boundtype: LOWER });
    }

    #[test]
    fn domain_vecs_own_their_buffers() {
        unsafe {
            let (lo, up) = ([0.0, 1.0], [5.0, 6.0]);
            let v = highs_rs_domain_vecs_new(2, lo.as_ptr(), up.as_ptr());
            let d = &mut *v;
            assert_eq!(d.col_upper.as_slice(), &[5.0, 6.0]);
            assert_eq!(d.col_lower_pos.as_slice(), &[-1, -1]);
            for i in 0..100 {
                d.domchgstack.push(DomChg { boundval: i as f64, column: 0, boundtype: LOWER }, highs_rs_reserve_domchg);
            }
            highs_rs_domain_vecs_size_rows(v, 3);
            let d = &mut *v;
            assert_eq!(d.activitymin.len(), 3);
            let c = highs_rs_domain_vecs_clone(v);
            assert_eq!((*c).domchgstack.len(), 100);
            (*c).domchgstack.truncate(1);
            highs_rs_domain_vecs_assign(c, v);
            assert_eq!((&(*c).domchgstack)[99].boundval, 99.0);
            let mut s = StdVec::from_vec(vec![7, 8]);
            s.push(9, highs_rs_reserve_i32);
            assert_eq!(s.as_slice(), &[7, 8, 9]);
            drop(s.take_vec());
            highs_rs_domain_vecs_free(c);
            highs_rs_domain_vecs_free(v);
        }
    }
}
