use std::{
    num::NonZeroU16,
    ops::{Add, AddAssign, Deref, Mul, MulAssign, Neg, Sub},
};

use itertools::{Itertools, MinMaxResult};
use serde::{Deserialize, Serialize};
use thin_vec::ThinVec;

use crate::{
    chemistry::{AmbiguousLabel, Element, MassOutput, MassOutputType},
    system::{Mass, OrderedMass},
};

/// A collection of potentially multiple of the generic type, it is used be able to easily
/// combine multiple of this multi struct into all possible combinations.
#[derive(Clone, Debug, Deserialize, Eq, Hash, Ord, PartialEq, PartialOrd, Serialize)]
pub enum Multi<M> {
    Single(M),
    Many(ThinVec<M>),
}

impl<M> Multi<M> {
    /// Get the single value if there is only one value, None otherwise
    #[must_use]
    pub fn single(self) -> Option<M> {
        match self {
            Self::Single(m) => Some(m),
            Self::Many(mut m) => {
                if m.len() == 1 {
                    m.pop()
                } else {
                    None
                }
            }
        }
    }

    fn map<O>(self, f: impl Fn(M) -> O) -> Multi<O> {
        match self {
            Self::Single(m) => Multi::Single(f(m)),
            Self::Many(m) => m.into_iter().map(f).collect(),
        }
    }

    fn ref_map<'a, O>(&'a self, f: impl Fn(&'a M) -> O) -> Multi<O> {
        match self {
            Self::Single(m) => Multi::Single(f(m)),
            Self::Many(m) => m.iter().map(f).collect(),
        }
    }

    fn try_map<O>(self, f: impl Fn(M) -> Option<O>) -> Option<Multi<O>> {
        match self {
            Self::Single(m) => f(m).map(Multi::Single),
            Self::Many(m) => m.into_iter().map(f).collect(),
        }
    }

    fn ref_product<'s, 'o, O>(
        &'s self,
        other: &'o Self,
        f: impl Fn(&'s M, &'o M) -> O,
    ) -> Multi<O> {
        match (self, other) {
            (Self::Single(a), Self::Single(b)) => Multi::Single(f(a, b)),
            (Self::Single(a), Self::Many(b)) => b.iter().map(|b| f(a, b)).collect(),
            (Self::Many(a), Self::Single(b)) => a.iter().map(|a| f(a, b)).collect(),
            (Self::Many(a), Self::Many(b)) => {
                let mut v = ThinVec::new();
                v.reserve_exact(a.len() * b.len());
                for a in a {
                    for b in b {
                        v.push(f(a, b))
                    }
                }
                Multi::Many(v)
            }
        }
    }

    fn semi_ref_product<O>(self, other: &Self, f: impl for<'i> Fn(&'i M, &'i M) -> O) -> Multi<O> {
        match (self, other) {
            (Self::Single(a), Self::Single(b)) => Multi::Single(f(&a, b)),
            (Self::Single(a), Self::Many(b)) => b.iter().map(|b| f(&a, b)).collect(),
            (Self::Many(a), Self::Single(b)) => a.iter().map(|a| f(a, b)).collect(),
            (Self::Many(a), Self::Many(b)) => {
                let mut v = ThinVec::new();
                v.reserve_exact(a.len() * b.len());
                for a in a {
                    for b in b {
                        v.push(f(&a, b))
                    }
                }
                Multi::Many(v)
            }
        }
    }
}

impl<M: Clone> Multi<M> {
    fn product<O>(self, other: Self, f: impl Fn(M, M) -> O) -> Multi<O> {
        match (self, other) {
            (Self::Single(a), Self::Single(b)) => Multi::Single(f(a, b)),
            (Self::Single(a), Self::Many(b)) => b.into_iter().map(|b| f(a.clone(), b)).collect(),
            (Self::Many(a), Self::Single(b)) => a.into_iter().map(|a| f(a, b.clone())).collect(),
            (Self::Many(ref a), Self::Many(ref b)) => {
                let mut v = ThinVec::new();
                v.reserve_exact(a.len() * b.len());
                for a in a {
                    for b in b {
                        v.push(f(a.clone(), b.clone()))
                    }
                }
                Multi::Many(v)
            }
        }
    }
}

impl<M> Deref for Multi<M> {
    type Target = [M];

    fn deref(&self) -> &Self::Target {
        match self {
            Self::Single(m) => std::slice::from_ref(m),
            Self::Many(m) => &m,
        }
    }
}

impl<M: MassOutputType> Multi<M> {
    /// Apply the given global isotope modifications. It can return None if any of the substitutents
    /// are invalid.
    #[must_use]
    pub(crate) fn with_global_isotope_modifications(
        self,
        isotopes: &[(Element, Option<NonZeroU16>)],
    ) -> Option<Self> {
        self.try_map(|o| o.with_global_isotope_modifications(isotopes))
    }

    pub(crate) fn with_label(self, label: &AmbiguousLabel) -> Self {
        self.map(|o| o.with_label(label.clone()))
    }
}

impl From<Multi<MassOutput>> for Multi<Mass> {
    fn from(value: Multi<MassOutput>) -> Self {
        value.map(|o| o.mass())
    }
}

impl<M: Eq + std::hash::Hash + Clone> Multi<M> {
    /// Get all unique values
    #[must_use]
    pub fn unique(&self) -> Self {
        match self {
            Self::Single(m) => Self::Single(m.clone()),
            Self::Many(m) => m.iter().unique().cloned().collect(),
        }
    }
}

impl<'a, M> Multi<M>
where
    &'a M: 'a,
    OrderedMass: From<&'a M>,
{
    /// Get the bounds for the mass
    pub fn mass_bounds(&'a self) -> MinMaxResult<&'a M> {
        match self {
            Self::Single(m) => MinMaxResult::OneElement(m),
            Self::Many(m) => m.iter().minmax_by_key(|f| OrderedMass::from(f)),
        }
    }
}

impl<M: Default> Default for Multi<M> {
    // Default is one empty M to make the cartesian product with a default return useful results
    fn default() -> Self {
        Self::Single(M::default())
    }
}

impl<'a, M> Neg for &'a Multi<M>
where
    &'a M: Neg<Output = M> + 'a,
{
    type Output = Multi<M>;

    fn neg(self) -> Self::Output {
        self.ref_map(|f| -f)
    }
}

impl<M> Neg for Multi<M>
where
    M: Neg<Output = M> + Clone,
{
    type Output = Self;

    fn neg(self) -> Self::Output {
        self.map(|f| -f)
    }
}

impl<'a, M> Add<&'a M> for &'a Multi<M>
where
    M: Add<&'a M, Output = M> + Clone,
{
    type Output = Multi<M>;

    /// Adds this M to all Ms in the multi
    fn add(self, rhs: &M) -> Self::Output {
        self.ref_map(|m| rhs.clone() + m)
    }
}

impl<'a, M> Add<&'a M> for Multi<M>
where
    M: Add<&'a M, Output = M> + Clone,
{
    type Output = Self;

    /// Adds this formula to all formulas in the multi formula
    fn add(self, rhs: &'a M) -> Self::Output {
        self.map(|m| m + rhs)
    }
}

impl<'a, M> Add<M> for &'a Multi<M>
where
    M: Add<&'a M, Output = M> + Clone,
{
    type Output = Multi<M>;

    /// Adds this formula to all formulas in the multi formula
    fn add(self, rhs: M) -> Self::Output {
        self.ref_map(|m| rhs.clone() + m)
    }
}

impl<M> Add<M> for Multi<M>
where
    M: Add<M, Output = M> + Clone,
{
    type Output = Self;

    /// Adds this formula to all formulas in the multi formula
    fn add(self, rhs: M) -> Self::Output {
        self.map(|m| m + rhs.clone())
    }
}

impl<M> AddAssign<M> for Multi<M>
where
    M: Add<M, Output = M> + Clone,
{
    /// Adds this formula to all formulas in the multi formula
    fn add_assign(&mut self, rhs: M) {
        *self = self.ref_map(|m| rhs.clone() + m.clone());
    }
}

impl<M> AddAssign<M> for &mut Multi<M>
where
    M: Add<M, Output = M> + Clone,
{
    /// Adds this formula to all formulas in the multi formula
    fn add_assign(&mut self, rhs: M) {
        **self = self.ref_map(|m| rhs.clone() + m.clone());
    }
}

impl<'a, M> AddAssign<&'a M> for &mut Multi<M>
where
    M: Add<&'a M, Output = M> + Clone,
{
    /// Adds this formula to all formulas in the multi formula
    fn add_assign(&mut self, rhs: &'a M) {
        **self = self.ref_map(|m| m.clone() + rhs);
    }
}

impl<'a, M> Sub<&'a M> for &'a Multi<M>
where
    &'a M: Sub<M, Output = M> + 'a,
    M: Clone,
{
    type Output = Multi<M>;

    /// Subtracts this formula from all formulas in the multi formula
    fn sub(self, rhs: &M) -> Self::Output {
        self.ref_map(|m| m - rhs.clone())
    }
}

impl<'a, M> Sub<&'a M> for Multi<M>
where
    M: Sub<&'a M, Output = M> + Clone + 'a,
{
    type Output = Self;

    /// Subtracts this formula from all formulas in the multi formula
    fn sub(self, rhs: &'a M) -> Self::Output {
        self.map(|m| m - rhs)
    }
}

impl<'a, M> Sub<M> for &'a Multi<M>
where
    &'a M: Sub<M, Output = M> + 'a,
    M: Clone,
{
    type Output = Multi<M>;

    /// Subtracts this formula from all formulas in the multi formula
    fn sub(self, rhs: M) -> Self::Output {
        self.ref_map(|m| m - rhs.clone())
    }
}

impl<M> Sub<M> for Multi<M>
where
    M: Sub<M, Output = M> + Clone,
{
    type Output = Self;

    /// Subtracts this formula from all formulas in the multi formula
    fn sub(self, rhs: M) -> Self::Output {
        self.map(|m| m - rhs.clone())
    }
}

impl<'a, M> Mul<&'a Multi<M>> for &'a Multi<M>
where
    &'a M: Add<&'a M, Output = M> + Clone + 'a,
{
    type Output = Multi<M>;

    /// Cartesian product between the two multi formulas
    fn mul(self, rhs: &'a Multi<M>) -> Self::Output {
        self.ref_product(rhs, |a, b| a + b)
    }
}

impl<'other, M> Mul<&'other Self> for Multi<M>
where
    for<'i> &'i M: Add<&'i M, Output = M>,
{
    type Output = Self;

    /// Cartesian product between the two multi formulas
    fn mul(self, rhs: &'other Self) -> Self::Output {
        self.semi_ref_product(rhs, |a, b| a + b)
    }
}

impl<M> Mul<Multi<M>> for &'_ Multi<M>
where
    for<'i> &'i M: Add<&'i M, Output = M>,
{
    type Output = Multi<M>;

    /// Cartesian product between the two multi formulas
    fn mul(self, rhs: Multi<M>) -> Self::Output {
        rhs.semi_ref_product(self, |a, b| a + b)
    }
}

impl<M> Mul<Self> for Multi<M>
where
    M: Add<M, Output = M> + Clone,
{
    type Output = Self;

    /// Cartesian product between the two multi formulas
    fn mul(self, rhs: Self) -> Self::Output {
        self.product(rhs, |a, b| a + b)
    }
}

impl<'a, M> MulAssign<&'a Self> for Multi<M>
where
    M: Add<M, Output = M> + Clone,
{
    fn mul_assign(&mut self, rhs: &'a Self) {
        *self = self.clone().product(rhs.clone(), |a, b| a + b);
    }
}

impl<M> MulAssign<Self> for Multi<M>
where
    M: Add<M, Output = M> + Clone,
{
    fn mul_assign(&mut self, rhs: Self) {
        *self = self.clone().product(rhs, |a, b| a + b);
    }
}

impl<M: Default> std::iter::Sum<Self> for Multi<M>
where
    Self: MulAssign<Self>,
{
    fn sum<I: Iterator<Item = Self>>(iter: I) -> Self {
        let mut res = Self::default();
        iter.for_each(|v| res *= v);
        res
    }
}

impl<M> From<M> for Multi<M> {
    fn from(value: M) -> Self {
        Self::Single(value)
    }
}

impl<M: Clone> From<&M> for Multi<M> {
    fn from(value: &M) -> Self {
        Self::Single(value.clone())
    }
}

impl<M> From<Vec<M>> for Multi<M> {
    fn from(mut value: Vec<M>) -> Self {
        if value.len() == 1 {
            Self::Single(value.pop().unwrap())
        } else {
            Self::Many(value.into())
        }
    }
}

impl<M> From<ThinVec<M>> for Multi<M> {
    fn from(mut value: ThinVec<M>) -> Self {
        if value.len() == 1 {
            Self::Single(value.pop().unwrap())
        } else {
            Self::Many(value)
        }
    }
}

impl<M: Clone> From<&[M]> for Multi<M> {
    fn from(value: &[M]) -> Self {
        if value.len() == 1 {
            Self::Single(value[0].clone())
        } else {
            Self::Many(value.into())
        }
    }
}

impl<'a, M> From<&'a [Self]> for Multi<M>
where
    Self: Mul<&'a Self, Output = Self> + 'a,
    M: Default + Clone + Add<M, Output = M>,
{
    /// Get all potential combination from a series of multi elements. If the series is empty it
    /// returns the default element.
    fn from(value: &'a [Self]) -> Self {
        value.iter().fold(Self::default(), |acc, a: &Self| acc * a)
    }
}

impl<M> FromIterator<M> for Multi<M> {
    fn from_iter<T: IntoIterator<Item = M>>(iter: T) -> Self {
        Self::from(iter.into_iter().collect::<ThinVec<M>>())
    }
}

impl<'a, M: Clone + 'a> FromIterator<&'a M> for Multi<M> {
    fn from_iter<T: IntoIterator<Item = &'a M>>(iter: T) -> Self {
        let s: ThinVec<M> = iter.into_iter().cloned().collect();
        Self::from(s)
    }
}

impl<M: crate::space::Space> crate::space::Space for Multi<M> {
    fn space(&self) -> crate::space::UsedSpace {
        (match self {
            Self::Single(a) => crate::space::UsedSpace::stack(1) + a.space(),
            Self::Many(a) => crate::space::UsedSpace::stack(1) + a.space(),
        })
        .set_total::<Self>()
    }
}
