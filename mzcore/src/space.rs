#![allow(dead_code)]
use std::{
    num::NonZero,
    ops::{Add, AddAssign, Div},
    sync::Arc,
};

use serde::{Deserialize, Serialize};
use thin_vec::ThinVec;

use crate::{
    chemistry::SatelliteLabel,
    glycan::{
        Configuration, GlycanSubstituent, HeptoseIsomer, HexoseIsomer, NonoseIsomer, PentoseIsomer,
        TetroseIsomer,
    },
    ontology::Ontology,
    prelude::{AminoAcid, Element},
    sequence::{GnoSubsumption, MassTag, ResiduePosition, SimpleModificationInner},
};

/// Query the used amount of space at runtime
#[doc(hidden)]
pub trait Space {
    fn space(&self) -> UsedSpace;
}

/// The used amount of space broken down
#[doc(hidden)]
#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize)]
pub struct UsedSpace {
    pub stack: usize,
    pub padding: usize,
    pub heap_used: usize,
    pub heap_padding: usize,
    pub heap_unused: usize,
}

impl std::fmt::Display for UsedSpace {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(f, "Stack: {}", display_bytes(self.stack))?;
        writeln!(f, "Padding: {}", display_bytes(self.padding))?;
        writeln!(f, "Heap")?;
        writeln!(f, "- Used: {}", display_bytes(self.heap_used))?;
        writeln!(f, "- Padding: {}", display_bytes(self.heap_padding))?;
        writeln!(f, "- Unused: {}", display_bytes(self.heap_unused))?;
        writeln!(
            f,
            "Total: {}",
            display_bytes(
                self.stack + self.padding + self.heap_used + self.heap_padding + self.heap_unused
            )
        )
    }
}

fn display_bytes(bytes: usize) -> String {
    if bytes < 1024 {
        format!("{bytes} B")
    } else {
        const GB: usize = 1024 * 1024 * 1024;
        const MB: usize = 1024 * 1024;
        const KB: usize = 1024;
        let human = if bytes > GB {
            format!("{} GiB", bytes / GB)
        } else if bytes > MB {
            format!("{} MiB", bytes / MB)
        } else {
            format!("{} KiB", bytes / KB)
        };
        format!("{human} ({bytes} B)")
    }
}

impl UsedSpace {
    pub fn stack(stack: usize) -> Self {
        Self {
            stack,
            ..Default::default()
        }
    }

    #[must_use]
    pub const fn set_total<Total>(self) -> Self {
        Self {
            padding: size_of::<Total>().saturating_sub(self.stack),
            ..self
        }
    }

    #[must_use]
    pub const fn add_child(self, child: Self) -> Self {
        Self {
            stack: self.stack,
            padding: self.padding,
            heap_used: self.heap_used + child.heap_used + child.stack,
            heap_padding: self.heap_padding + child.heap_padding + child.padding,
            heap_unused: self.heap_unused + child.heap_unused,
        }
    }
}

impl AddAssign for UsedSpace {
    fn add_assign(&mut self, rhs: Self) {
        self.stack += rhs.stack;
        self.padding += rhs.padding;
        self.heap_used += rhs.heap_used;
        self.heap_padding += rhs.heap_padding;
        self.heap_unused += rhs.heap_unused;
    }
}

impl Add for UsedSpace {
    type Output = Self;

    fn add(self, rhs: Self) -> Self {
        Self {
            stack: self.stack + rhs.stack,
            padding: self.padding + rhs.padding,
            heap_used: self.heap_used + rhs.heap_used,
            heap_padding: self.heap_padding + rhs.heap_padding,
            heap_unused: self.heap_unused + rhs.heap_unused,
        }
    }
}

impl Div<usize> for UsedSpace {
    type Output = Self;

    fn div(self, rhs: usize) -> Self {
        Self {
            stack: self.stack / rhs,
            padding: self.padding / rhs,
            heap_used: self.heap_used / rhs,
            heap_padding: self.heap_padding / rhs,
            heap_unused: self.heap_unused / rhs,
        }
    }
}

impl Add<()> for UsedSpace {
    type Output = Self;

    fn add(self, _rhs: ()) -> Self {
        self
    }
}

impl<T: Space> Space for &[T] {
    fn space(&self) -> UsedSpace {
        let mut total = UsedSpace::default();
        for e in *self {
            total += e.space();
        }
        UsedSpace {
            stack: size_of::<&[T]>(),
            padding: 0,
            heap_used: total.stack + total.heap_used,
            heap_padding: total.padding + total.heap_padding,
            heap_unused: 0,
        }
    }
}

impl<T: Space, const N: usize> Space for [T; N] {
    fn space(&self) -> UsedSpace {
        let mut total = UsedSpace::default();
        for e in self {
            total += e.space();
        }
        UsedSpace {
            stack: size_of::<Self>(),
            padding: 0,
            heap_used: total.stack + total.heap_used,
            heap_padding: total.padding + total.heap_padding,
            heap_unused: 0,
        }
    }
}

impl<T: Space> Space for Vec<T> {
    fn space(&self) -> UsedSpace {
        let mut total = UsedSpace::default();
        for e in self {
            total += e.space();
        }
        UsedSpace {
            stack: 24,
            padding: 0,
            heap_used: total.stack + total.heap_used,
            heap_padding: total.padding + total.heap_padding,
            heap_unused: total.heap_unused + (self.capacity() - self.len()) * size_of::<T>(),
        }
    }
}

impl<T: Space> Space for ThinVec<T> {
    fn space(&self) -> UsedSpace {
        let mut total = UsedSpace::default();
        for e in self {
            total += e.space();
        }
        UsedSpace {
            stack: 8,
            padding: 0,
            heap_used: total.stack + total.heap_used + 16,
            heap_padding: total.padding + total.heap_padding,
            heap_unused: total.heap_unused + (self.capacity() - self.len()) * size_of::<T>(),
        }
    }
}

impl Space for String {
    fn space(&self) -> UsedSpace {
        UsedSpace {
            stack: 24,
            padding: 0,
            heap_used: self.len(),
            heap_padding: 0,
            heap_unused: (self.capacity() - self.len()),
        }
    }
}

impl Space for std::path::PathBuf {
    fn space(&self) -> UsedSpace {
        UsedSpace {
            stack: size_of::<Self>(),
            padding: 0,
            heap_used: self.as_os_str().len(),
            heap_padding: 0,
            heap_unused: (self.capacity() - self.as_os_str().len()),
        }
    }
}

impl<T: Space> Space for std::collections::BTreeSet<T> {
    fn space(&self) -> UsedSpace {
        let mut total = UsedSpace::default();
        for e in self {
            total += e.space();
        }
        UsedSpace {
            stack: size_of::<Self>(),
            padding: 0,
            heap_used: total.stack + total.heap_used,
            heap_padding: total.padding + total.heap_padding,
            heap_unused: total.heap_unused,
        }
    }
}

impl<A: Space, B: Space, S: std::hash::BuildHasher> Space for std::collections::HashMap<A, B, S> {
    fn space(&self) -> UsedSpace {
        let mut total = UsedSpace::default();
        for e in self {
            total += e.0.space() + e.1.space();
        }
        UsedSpace {
            stack: 24,
            padding: 0,
            heap_used: total.stack + total.heap_used,
            heap_padding: total.padding + total.heap_padding,
            heap_unused: total.heap_unused
                + (self.capacity() - self.len()) * (size_of::<A>() + size_of::<B>()),
        }
    }
}

impl<T: Space> Space for Option<T> {
    fn space(&self) -> UsedSpace {
        self.as_ref().map_or_else(
            || UsedSpace::default().set_total::<Self>(),
            |t| t.space().set_total::<Self>(),
        )
    }
}

impl<T: Space> Space for Box<T> {
    fn space(&self) -> UsedSpace {
        UsedSpace::stack(size_of::<Self>()).add_child(self.as_ref().space())
    }
}

impl<T: Space> Space for Arc<T> {
    fn space(&self) -> UsedSpace {
        // Count the inner size and divide by the total number of references to this arc to have a
        // crude normalisation to not count the inside double
        UsedSpace::stack(size_of::<Self>()).add_child(self.as_ref().space())
            / (Self::strong_count(self) + Self::weak_count(self))
    }
}

impl Space for Box<str> {
    fn space(&self) -> UsedSpace {
        UsedSpace {
            stack: 16,
            padding: 0,
            heap_used: self.len(),
            heap_padding: 0,
            heap_unused: 0,
        }
    }
}

impl<T: Space> Space for Box<[T]> {
    fn space(&self) -> UsedSpace {
        UsedSpace::stack(8).add_child(self.as_ref().space())
    }
}

impl Space for SimpleModificationInner {
    fn space(&self) -> UsedSpace {
        match self {
            Self::Info(info) => info.space(),
            Self::Mass(t, m, d) => t.space() + m.space() + d.space(),
            Self::Formula(f) => f.space(),
            Self::Glycan(g) => g.space(),
            Self::GlycanStructure(g) => g.space(),
            Self::Gno {
                composition,
                id,
                structure_score,
                subsumption_level,
                motif,
                taxonomy,
                glycomeatlas,
            } => {
                composition.space()
                    + id.space()
                    + structure_score.space()
                    + subsumption_level.space()
                    + motif.space()
                    + taxonomy.space()
                    + glycomeatlas.space()
            }
            Self::Database {
                specificities,
                formula,
                id,
            } => specificities.space() + formula.space() + id.space(),
            Self::Linker {
                specificities,
                formula,
                id,
                length,
            } => specificities.space() + formula.space() + id.space() + length.space(),
        }
        .set_total::<Self>()
    }
}

impl<A: Space> Space for (A,) {
    fn space(&self) -> UsedSpace {
        self.0.space()
    }
}

impl<A: Space, B: Space> Space for (A, B) {
    fn space(&self) -> UsedSpace {
        (self.0.space() + self.1.space()).set_total::<Self>()
    }
}

impl<A: Space, B: Space, C: Space> Space for (A, B, C) {
    fn space(&self) -> UsedSpace {
        (self.0.space() + self.1.space() + self.2.space()).set_total::<Self>()
    }
}

impl<A: Space, B: Space, C: Space, D: Space> Space for (A, B, C, D) {
    fn space(&self) -> UsedSpace {
        (self.0.space() + self.1.space() + self.2.space() + self.3.space()).set_total::<Self>()
    }
}

impl<T: Space> Space for std::ops::Range<T> {
    fn space(&self) -> UsedSpace {
        (self.start.space() + self.end.space()).set_total::<Self>()
    }
}

impl<T: Space> Space for std::ops::RangeInclusive<T> {
    fn space(&self) -> UsedSpace {
        (self.start().space() + self.end().space()).set_total::<Self>()
    }
}

impl<T: Space + Clone> Space for std::borrow::Cow<'_, T> {
    fn space(&self) -> UsedSpace {
        match self {
            Self::Borrowed(b) => b.space(),
            Self::Owned(b) => b.space(),
        }
        .set_total::<Self>()
    }
}

impl Space for std::borrow::Cow<'_, str> {
    fn space(&self) -> UsedSpace {
        UsedSpace {
            stack: size_of::<Self>(),
            padding: 0,
            heap_used: self.len(),
            heap_padding: 0,
            heap_unused: 0,
        }
    }
}

impl Space for mzcv::Term {
    fn space(&self) -> UsedSpace {
        (self.name.space() + self.accession.space()).set_total::<Self>()
    }
}

impl Space for mzcv::Curie {
    fn space(&self) -> UsedSpace {
        (self.cv.space() + self.accession.space()).set_total::<Self>()
    }
}

impl Space for mzcv::AccessionCode {
    fn space(&self) -> UsedSpace {
        match self {
            Self::Alphanumeric(..) => UsedSpace::stack(8),
            Self::Numeric(n) => n.space(),
        }
        .set_total::<Self>()
    }
}

macro_rules! simple_space {
    ($ty:ty) => {
        impl Space for $ty {
            fn space(&self) -> UsedSpace {
                UsedSpace::stack(size_of::<Self>())
            }
        }
    };
}

simple_space!(u8);
simple_space!(u16);
simple_space!(u32);
simple_space!(u64);
simple_space!(u128);
simple_space!(usize);
simple_space!(i8);
simple_space!(i16);
simple_space!(i32);
simple_space!(i64);
simple_space!(i128);
simple_space!(isize);
simple_space!(NonZero<u8>);
simple_space!(NonZero<u16>);
simple_space!(NonZero<u32>);
simple_space!(NonZero<u64>);
simple_space!(NonZero<u128>);
simple_space!(NonZero<usize>);
simple_space!(NonZero<i8>);
simple_space!(NonZero<i16>);
simple_space!(NonZero<i32>);
simple_space!(NonZero<i64>);
simple_space!(NonZero<i128>);
simple_space!(NonZero<isize>);
simple_space!(f32);
simple_space!(f64);
simple_space!(ordered_float::OrderedFloat<f32>);
simple_space!(ordered_float::OrderedFloat<f64>);
simple_space!(bool);
simple_space!(Element);
simple_space!(AminoAcid);
simple_space!(GlycanSubstituent);
simple_space!(Configuration);
simple_space!(TetroseIsomer);
simple_space!(PentoseIsomer);
simple_space!(HexoseIsomer);
simple_space!(HeptoseIsomer);
simple_space!(NonoseIsomer);
simple_space!(ResiduePosition);
simple_space!(crate::sequence::ModificationPosition);
simple_space!(Ontology);
simple_space!(GnoSubsumption);
simple_space!(MassTag);
simple_space!(SatelliteLabel);
simple_space!(crate::chemistry::MassMode);
simple_space!(mzcv::SynonymScope);
simple_space!(mzcv::ControlledVocabulary);
simple_space!(crate::system::isize::Charge);
simple_space!(crate::system::f64::Mass);
simple_space!(crate::system::f64::MassOverCharge);
simple_space!(crate::system::f64::Ratio);
simple_space!(crate::system::f64::Time);
simple_space!(crate::system::f32::Mass);
simple_space!(crate::system::f32::MassOverCharge);
simple_space!(crate::system::f32::Ratio);
simple_space!(crate::system::f32::Time);
simple_space!(crate::system::OrderedMass);
simple_space!(crate::system::OrderedMassOverCharge);
simple_space!(crate::system::OrderedRatio);
simple_space!(crate::system::OrderedTime);

#[ignore = "Only run when interested in the space taken up by GNOme"]
#[test]
#[expect(clippy::missing_panics_doc)]
fn gnome_space() {
    use mzcv::CVStructure;
    let space = crate::ontology::STATIC_ONTOLOGIES
        .gnome()
        .data()
        .iter_indexed()
        .fold(UsedSpace::default(), |acc, (_, e)| acc + e.space());
    let (number_ids, space_description) = crate::ontology::STATIC_ONTOLOGIES
        .gnome()
        .data()
        .iter_indexed()
        .fold((0_usize, UsedSpace::default()), |acc, (_, e)| {
            e.description().map_or(acc, |d| (acc.0 + 1, d.space() + acc.1))
        });
    let (number_structures, space_structures) = crate::ontology::STATIC_ONTOLOGIES
        .gnome()
        .data()
        .iter_indexed()
        .fold((0_usize, UsedSpace::default()), |acc, (_, e)| {
            if let SimpleModificationInner::Gno {
                composition: crate::sequence::GnoComposition::Topology(t),
                ..
            } = &*e
            {
                (acc.0 + 1, t.space() + acc.1)
            } else {
                acc
            }
        });
    println!(
        "Total GNOme modifications: {}",
        crate::ontology::STATIC_ONTOLOGIES.gnome().data().len()
    );
    println!("All used space");
    print!("{space}");
    println!("All used space for ModificationIds ({number_ids} in total)");
    print!("{space_description}");
    println!("All used space for GlycanStructures ({number_structures} in total)");
    print!("{space_structures}");
    panic!("See above for the output");
}
