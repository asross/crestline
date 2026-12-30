//! MIP cut separation: HighsTransformedLp, HighsLpAggregator,
//! HighsCutGeneration, the path, tableau and mod-k separators and
//! HighsGFkSolve. One separation round's data is a [`round::SepaRound`]
//! (see its module comment for the boundary with C++).

// index loops mirror the C++; negated comparisons keep its NaN semantics
#![allow(clippy::needless_range_loop, clippy::neg_cmp_op_on_partial_ord, clippy::too_many_arguments)]

pub mod cut_generation;
pub(crate) mod ffi;
pub mod gfk;
pub mod integers;
pub mod modk;
pub mod path;
pub mod round;
pub mod sort;
pub mod tableau;
mod transform;

#[cfg(test)]
mod tests;

/// a * b as a term of a double-double sum: exact. HiGHS 1.15.1 rounded the
/// product first. After big coefficients cancel, that error is left in the
/// cut, times a column of up to 28547 on traininstance6: a cut off by 5e-6,
/// which a later rounding step turned into a wrong one
#[inline(always)]
fn product(a: f64, b: f64) -> crate::util::cdouble::CDouble {
    use crate::util::cdouble::CDouble;
    if super::domain::HIGHS_1_15 {
        CDouble::from(a * b)
    } else {
        CDouble::from(a) * b
    }
}
