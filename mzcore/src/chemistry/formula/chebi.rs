use std::num::NonZeroU16;

use context_error::*;
use serde::{Deserialize, Serialize};

use crate::{
    chemistry::{ELEMENT_PARSE_LIST, Element, MolecularFormula, MolecularFormulaError},
    helper_functions::{RangeExtension, explain_number_error},
};

impl MolecularFormula {
    /// Parse a molecular formula from a ChEBI generalised emperical formula. This first parses the
    /// formula into a [`GeneralisedMolecularFormula`] and then gets the simplest molecular formula
    /// from that (see [`GeneralisedMolecularFormula::formula`]).
    /// # Errors
    /// If the formula is not valid according to the ChEBI molecular formula format, with some
    /// help on what is going wrong.
    /// ```rust
    /// use mzcore::prelude::*;
    /// assert!(
    ///     MolecularFormula::chebi("(C6H10O5)n-1.C10H16N2O7")
    ///         .is_ok()
    /// );
    /// assert!(
    ///     MolecularFormula::chebi("(C6H12N2O)1-7.C13H22N6O7")
    ///         .is_ok()
    /// );
    /// ```
    pub fn chebi(value: &str) -> Result<Self, BoxedError<'_, BasicKind>> {
        Self::chebi_inner(&Context::default().lines(0, value), value, 0..value.len())
    }

    /// Parse a molecular formula from a ChEBI generalised emperical formula while allowing to
    /// provide as much metainformation about the parsing as possible to be easy to integrate into
    /// other parsers.
    pub fn chebi_inner<'a>(
        base_context: &Context<'a>,
        value: &'a str,
        range: std::ops::Range<usize>,
    ) -> Result<Self, BoxedError<'a, BasicKind>> {
        GeneralisedMolecularFormula::chebi_inner(
            base_context,
            value,
            range.clone(),
        )?
        .formula()
        .map_err(|err| {
            BoxedError::new(
                BasicKind::Error,
                "Invalid ChEBI generalised molecular formula",
                format!("The generalised molecular formula could not be made into a normal molecular formula: {err}"),
                base_context.clone().add_highlight((0, range)),
            )
        })
    }
}

/// A generalised molecular formula. These can contain multiple molecules, repeating groups, and
/// special elements (A/X/R/Mu).
#[derive(Clone, Debug, Deserialize, Eq, Hash, Ord, PartialEq, PartialOrd, Serialize)]
pub struct GeneralisedMolecularFormula {
    /// All the separate molecules, first the prefix factor, then the main formula, then the sub
    /// formula (in round brackets) with the postfix factor
    pub molecules: Vec<(
        GeneralisedMolecularFormulaPrefixFactor,
        Vec<(GeneralisedMolecularFormulaElement, i32)>,
        Option<(
            Vec<(GeneralisedMolecularFormulaElement, i32)>,
            GeneralisedMolecularFormulaSuffixFactor,
        )>,
    )>,
}

/// An element in a generalised moelcular formula. This can be either a know element (or isotope) or
/// one of the special elements (A/R/X/Mu) in these formulas.
#[derive(Clone, Copy, Debug, Deserialize, Eq, Hash, Ord, PartialEq, PartialOrd, Serialize)]
pub enum GeneralisedMolecularFormulaElement {
    /// A defined element, optionally with a defined isotope and otherwise the natural distribution
    Defined(Element, Option<NonZeroU16>),
    /// Any group, indicated with `R`
    AnyGroup,
    /// Any halogen, indicated with `X`
    AnyHalogen,
    /// Any deprotenated acid or anion, indicated with `A`
    AcidOrAnion,
    /// A Muonium, indicated with `Mu`
    Muonium,
}

impl GeneralisedMolecularFormulaElement {
    /// Get the number of characters that the symbol for this element uses
    pub fn len(self) -> usize {
        match self {
            Self::AnyGroup | Self::AnyHalogen | Self::AcidOrAnion => 1,
            Self::Muonium => 2,
            Self::Defined(symbol, _) => symbol.symbol().len(),
        }
    }
}

/// A factor in a generalised molecular formula
#[derive(Clone, Debug, Deserialize, Eq, Hash, Ord, PartialEq, PartialOrd, Serialize)]
pub enum GeneralisedMolecularFormulaPrefixFactor {
    /// This submolecule exists exactly this amount of times
    Defined(u8),
    /// A variable amount of this molecule
    Variable(Box<str>),
}

impl GeneralisedMolecularFormulaPrefixFactor {
    /// Get the minimum value for this factor
    fn minimum(&self) -> u8 {
        match self {
            Self::Defined(i) => *i,
            Self::Variable(_) => 1,
        }
    }
}

/// A factor in a generalised molecular formula
#[derive(Clone, Debug, Deserialize, Eq, Hash, Ord, PartialEq, PartialOrd, Serialize)]
#[allow(variant_size_differences)]
pub enum GeneralisedMolecularFormulaSuffixFactor {
    /// This submolecule exists exactly this amount of times
    Defined(u8),
    /// A variable amount of this molecule with possibly a minimum occurance, otherwise the mimimum
    /// is assumed to be 1
    Variable(Box<str>, Option<u8>),
    /// A range of possible amounts, with minimum and maximum
    Range(u8, u8),
}

impl GeneralisedMolecularFormulaSuffixFactor {
    /// Get the minimum value for this factor
    fn minimum(&self) -> u8 {
        match self {
            Self::Defined(i) => *i,
            Self::Range(i, _) => *i,
            Self::Variable(_, Some(i)) => *i,
            Self::Variable(_, None) => 1,
        }
    }
}

impl GeneralisedMolecularFormula {
    /// This finds the smallest possible mass for this general formula, so all variables are assumed
    /// to be 1 or their minimum if a different minimum is given. This adds all molecules together.
    /// This add nothing for undefined elements R/X/A and nothing for a Muonium.
    pub fn formula(&self) -> Result<MolecularFormula, MolecularFormulaError> {
        let mut res = MolecularFormula::default();
        for mol in &self.molecules {
            let mut inner = generalised_to_formula(&mol.1)?;
            if let Some(suffix) = &mol.2 {
                let r = generalised_to_formula(&suffix.0)?;
                let Some(r) = r.checked_mul_u8(suffix.1.minimum()) else {
                    return Err(MolecularFormulaError::Overflow);
                };
                if let Some(i) = inner.checked_add(&r) {
                    inner = i;
                } else {
                    return Err(MolecularFormulaError::Overflow);
                }
            }
            let Some(inner) = inner.checked_mul_u8(mol.0.minimum()) else {
                return Err(MolecularFormulaError::Overflow);
            };
            if let Some(r) = res.checked_add(&inner) {
                res = r;
            } else {
                return Err(MolecularFormulaError::Overflow);
            }
        }

        Ok(res)
    }

    /// This parses a substring of the given string as a ChEBI molecular formula definition.
    /// Additionally, this allows passing a base context to allow to set the line index and source
    /// and other properties. Note that the base context is assumed to contain the full line at
    /// line index 0.
    ///
    /// # Errors
    /// It fails when the string is not a valid ChEBI molecular formula string.
    pub fn chebi_inner<'a>(
        base_context: &Context<'a>,
        value: &'a str,
        range: std::ops::Range<usize>,
    ) -> Result<Self, BoxedError<'a, BasicKind>> {
        // R and X are just any element
        // lowercase amounts are variable
        // (C6H10O5)n-1.C10H16N2O7 => 438.14857
        // (C6H12N2O)1-7.C13H22N6O7 => 502.24996, means range of possible amounts for that group
        // CHEBI:747819|BAY-876 (C_{24}H_{16}F_4N_6O_2) => 496.12709 seems like an error in ChEBI
        // (S)n.S2 => 95.91621 S=S=S, so assume n=1 for the mass and smiles, but actually it means
        // that n could be anything 2(C10H16O8)n.(C15H24O12)n.(C5H8O4)n, four seperate molecules
        // 2C2H3O2.Co
        // 2Fe.3S
        // C10H12BrN3.H2O4S.C10H12BrN3
        // C13H18NO12PR4(C5H8O6PR)n
        // C22[11C]H21Cl2N5O2
        // SiO2.nH2O
        // RX
        // (C12H27N2)co.(C14H29N)co.(C3H7N)co.(C9H18N2O)co.Cl => 672.61604
        // (C6H10O5)n-2.C12H22O11 => 504.16903, at least two of this sub molecule
        //
        // start loop of parsing:
        // - catch any factors (and store)
        // - parse formula until
        //   - . => end loop, apply factor, continue main
        //   - ( => parse subformula, any lowercase factor applies to only this subformula
        //   - end of slice
        //
        let mut index = range.start_index();
        let end = range.end_index_exclusive(value.len());
        let bytes = value.as_bytes();

        let mut molecules = Vec::new();
        while index < end {
            let start_factor = if bytes.get(index).is_some_and(|v| v.is_ascii_digit()) {
                let len = bytes[index..].iter().take_while(|b| b.is_ascii_digit()).count();
                let num = value[index..index + len].parse::<u8>().map_err(|err| {
                    BoxedError::new(
                        BasicKind::Error,
                        "Invalid ChEBI generalised molecular formula",
                        format!("The prefix factor number {}", explain_number_error(&err)),
                        base_context.clone().add_highlight((0, index, len)),
                    )
                })?;
                index += len;
                GeneralisedMolecularFormulaPrefixFactor::Defined(num)
            } else if bytes.get(index).is_some_and(|v| v.is_ascii_lowercase()) {
                let len = bytes[index..].iter().take_while(|b| b.is_ascii_lowercase()).count();
                let var = value[index..index + len].into();
                index += len;
                GeneralisedMolecularFormulaPrefixFactor::Variable(var)
            } else {
                GeneralisedMolecularFormulaPrefixFactor::Defined(1)
            };
            let sub = parse_subformula(base_context, value, index..end)?;
            index = sub.0;
            match sub.1 {
                StopReason::Dot => {
                    index += 1;
                    molecules.push((start_factor, sub.2, None));
                }
                StopReason::EndOfSlice => molecules.push((start_factor, sub.2, None)),
                StopReason::StartOfBracket => {
                    index += 1;
                    let additional = parse_subformula(base_context, value, index..end)?;
                    if additional.1 != StopReason::EndOfBracket {
                        return Err(BoxedError::new(
                            BasicKind::Error,
                            "Invalid ChEBI generalised molecular formula",
                            "An opening round bracket is found with no closing round bracket",
                            base_context
                                .clone()
                                .add_highlight((0, index - 1, 1, "Start of bracket"))
                                .add_highlight((0, additional.0, 1, "End of subformula")),
                        ));
                    }
                    index = additional.0 + 1;
                    // Now find a possible end factor
                    let end_factor = if bytes.get(index).is_some_and(|v| v.is_ascii_digit()) {
                        let len = bytes[index..].iter().take_while(|b| b.is_ascii_digit()).count();
                        let num = value[index..index + len].parse::<u8>().map_err(|err| {
                            BoxedError::new(
                                BasicKind::Error,
                                "Invalid ChEBI generalised molecular formula",
                                format!("The suffix factor number {}", explain_number_error(&err)),
                                base_context.clone().add_highlight((0, index, len)),
                            )
                        })?;
                        index += len;
                        if bytes.get(index).copied() == Some(b'-') {
                            index += 1;
                            let len =
                                bytes[index..].iter().take_while(|b| b.is_ascii_digit()).count();
                            let num2 = value[index..index + len].parse::<u8>().map_err(|err| {
                                BoxedError::new(
                                    BasicKind::Error,
                                    "Invalid ChEBI generalised molecular formula",
                                    format!(
                                        "The second suffix factor number {}",
                                        explain_number_error(&err)
                                    ),
                                    base_context.clone().add_highlight((0, index, len)),
                                )
                            })?;
                            index += len;
                            GeneralisedMolecularFormulaSuffixFactor::Range(num, num2)
                        } else {
                            GeneralisedMolecularFormulaSuffixFactor::Defined(num)
                        }
                    } else if bytes.get(index).is_some_and(|v| v.is_ascii_lowercase()) {
                        let len =
                            bytes[index..].iter().take_while(|b| b.is_ascii_lowercase()).count();
                        let var = value[index..index + len].into();
                        index += len;
                        if bytes.get(index).copied() == Some(b'-') {
                            index += 1;
                            let len =
                                bytes[index..].iter().take_while(|b| b.is_ascii_digit()).count();
                            let num2 = value[index..index + len].parse::<u8>().map_err(|err| {
                                BoxedError::new(
                                    BasicKind::Error,
                                    "Invalid ChEBI generalised molecular formula",
                                    format!(
                                        "The suffix factor number {}",
                                        explain_number_error(&err)
                                    ),
                                    base_context.clone().add_highlight((0, index, len)),
                                )
                            })?;
                            index += len;
                            GeneralisedMolecularFormulaSuffixFactor::Variable(var, Some(num2))
                        } else {
                            GeneralisedMolecularFormulaSuffixFactor::Variable(var, None)
                        }
                    } else {
                        GeneralisedMolecularFormulaSuffixFactor::Defined(1)
                    };
                    molecules.push((start_factor, sub.2, Some((additional.2, end_factor))));
                }
                StopReason::EndOfBracket => {
                    return Err(BoxedError::new(
                        BasicKind::Error,
                        "Invalid ChEBI generalised molecular formula",
                        "A closing round bracket is found with no opening round bracket",
                        base_context.clone().add_highlight((0, index, 1)),
                    ));
                }
            }
        }

        Ok(Self { molecules })
    }
}

/// Add the given element to this formula (while keeping it ordered and simplified).
/// # Errors
/// If the added element does not have a defined mass, or if the added element
/// overflows the total for that element.
fn add_to_general_formula(
    formula: &mut Vec<(GeneralisedMolecularFormulaElement, i32)>,
    element: (GeneralisedMolecularFormulaElement, i32),
) -> Result<(), MolecularFormulaError> {
    if let GeneralisedMolecularFormulaElement::Defined(el, is) = element.0
        && !el.is_valid(is)
    {
        return Err(if is.is_some() {
            MolecularFormulaError::IsotopeWithoutDefinedMass
        } else {
            MolecularFormulaError::ElementWithoutDefinedMass
        });
    }
    let mut index = 0;
    let mut done = false;
    let (el, n) = element;
    while !done {
        let base = formula.get(index).copied();
        if let Some((re, _)) = base {
            if el > re || el == re {
                index += 1;
            } else if el == re {
                if let Some(n) = formula[index].1.checked_add(n) {
                    formula[index].1 = n;
                } else {
                    return Err(MolecularFormulaError::Overflow);
                }
                done = true;
            } else {
                formula.insert(index, (el, n));
                done = true;
            }
        } else {
            formula.push((el, n));
            done = true;
        }
    }
    Ok(())
}

fn generalised_to_formula(
    generalised: &[(GeneralisedMolecularFormulaElement, i32)],
) -> Result<MolecularFormula, MolecularFormulaError> {
    let mut res = MolecularFormula::default();
    for (e, amount) in generalised {
        if let GeneralisedMolecularFormulaElement::Defined(element, isotope) = e {
            res.add((*element, *isotope, *amount))?;
        }
    }
    Ok(res)
}

#[derive(Clone, Copy, Debug, Deserialize, Eq, Hash, Ord, PartialEq, PartialOrd, Serialize)]
enum StopReason {
    StartOfBracket,
    EndOfBracket,
    Dot,
    EndOfSlice,
}

fn parse_subformula<'a>(
    base_context: &Context<'a>,
    value: &'a str,
    range: std::ops::Range<usize>,
) -> Result<
    (
        usize,
        StopReason,
        Vec<(GeneralisedMolecularFormulaElement, i32)>,
    ),
    BoxedError<'a, BasicKind>,
> {
    let mut index = range.start_index();
    let end = range.end_index_exclusive(value.len());
    if (index..end).is_empty() || index >= end {
        return Err(BoxedError::new(
            BasicKind::Error,
            "Invalid ChEBI molecular formula",
            "The formula is empty",
            base_context.clone().add_highlight((0, range)),
        ));
    }

    let mut element: Option<GeneralisedMolecularFormulaElement> = None;
    let bytes = value.as_bytes();
    let mut result = Vec::default();
    'main_parse_loop: while index < end {
        match (bytes[index], element) {
            (b'[', _) => {
                if let Some(element) = element
                    && let Err(err) = add_to_general_formula(&mut result, (element, 1))
                {
                    return Err(BoxedError::new(
                        BasicKind::Error,
                        "Invalid ChEBI molecular formula",
                        err.reason(),
                        base_context.clone().add_highlight((
                            0,
                            index - element.len(),
                            element.len(),
                        )),
                    ));
                }
                // Skip the open square bracket
                index += 1;
                let len = bytes.iter().skip(index).position(|c| *c == b']').ok_or_else(|| {
                    BoxedError::new(
                        BasicKind::Error,
                        "Invalid ChEBI molecular formula",
                        "No closing square bracket found",
                        base_context.clone().add_highlight((0, index, 1)),
                    )
                })?;
                let isotope = bytes.iter().skip(index).take_while(|c| c.is_ascii_digit()).count();
                let ele = bytes
                    .iter()
                    .skip(index + isotope)
                    .take_while(|c| c.is_ascii_alphabetic())
                    .count();

                let mut local_element = None;
                for possible in ELEMENT_PARSE_LIST {
                    if &value[index + isotope..index + isotope + ele] == possible.0 {
                        local_element = Some(possible.1);
                        break;
                    }
                }
                if let Some(parsed_element) = local_element {
                    let num_len = bytes[index + isotope + ele..]
                        .iter()
                        .take_while(|c| **c == b'-' || **c == b'+' || c.is_ascii_digit())
                        .count();
                    let num = if num_len == 0 {
                        1
                    } else {
                        value[index + isotope + ele..index + isotope + ele + num_len]
                            .parse::<i32>()
                            .map_err(|err| {
                                BoxedError::new(
                                    BasicKind::Error,
                                    "Invalid ChEBI molecular formula",
                                    format!("The element number {}", explain_number_error(&err)),
                                    base_context.clone().add_highlight((
                                        0,
                                        index + isotope + ele,
                                        num_len,
                                    )),
                                )
                            })?
                    };
                    let isotope =
                        value[index..index + isotope].parse::<NonZeroU16>().map_err(|err| {
                            BoxedError::new(
                                BasicKind::Error,
                                "Invalid ChEBI molecular formula",
                                format!("The isotope number {}", explain_number_error(&err)),
                                base_context.clone().add_highlight((0, index, isotope)),
                            )
                        })?;

                    if let Err(err) = add_to_general_formula(
                        &mut result,
                        (
                            GeneralisedMolecularFormulaElement::Defined(
                                parsed_element,
                                Some(isotope),
                            ),
                            num,
                        ),
                    ) {
                        return Err(BoxedError::new(
                            BasicKind::Error,
                            "Invalid ChEBI molecular formula",
                            err.reason(),
                            base_context.clone().add_highlight((0, index, len)),
                        ));
                    }
                    element = None;
                    index += len + 1;
                } else {
                    return Err(BoxedError::new(
                        BasicKind::Error,
                        "Invalid ChEBI molecular formula",
                        "Invalid element",
                        base_context.clone().add_highlight((0, index + isotope, ele)),
                    ));
                }
            }
            (b'-' | b'0'..=b'9', Some(ele)) => {
                let length = value[index..end]
                    .char_indices()
                    .take_while(|(_, c)| c.is_ascii_digit() || *c == '-')
                    .last()
                    .map_or(0, |(i, c)| i + c.len_utf8());
                let num = value[index..index + length].parse::<i32>().map_err(|err| {
                    BoxedError::new(
                        BasicKind::Error,
                        "Invalid ChEBI molecular formula",
                        format!("The element number {}", explain_number_error(&err)),
                        base_context.clone().add_highlight((0, index, length)),
                    )
                })?;

                if num != 0
                    && let Err(err) = add_to_general_formula(&mut result, (ele, num))
                {
                    return Err(BoxedError::new(
                        BasicKind::Error,
                        "Invalid ChEBI molecular formula",
                        err.reason(),
                        base_context.clone().add_highlight((0, index - ele.len(), ele.len())),
                    ));
                }
                element = None;
                index += length;
            }
            (b' ' | b'\t', _) => index += 1,
            (c @ (b'(' | b')' | b'.'), _) => {
                if let Some(element) = element
                    && let Err(err) = add_to_general_formula(&mut result, (element, 1))
                {
                    return Err(BoxedError::new(
                        BasicKind::Error,
                        "Invalid ChEBI molecular formula",
                        err.reason(),
                        base_context.clone().add_highlight((
                            0,
                            index - element.len(),
                            element.len(),
                        )),
                    ));
                }
                return Ok((
                    index,
                    match c {
                        b'.' => StopReason::Dot,
                        b'(' => StopReason::StartOfBracket,
                        b')' => StopReason::EndOfBracket,
                        _ => unreachable!(),
                    },
                    result,
                ));
            }
            _ => {
                if let Some(element) = element
                    && let Err(err) = add_to_general_formula(&mut result, (element, 1))
                {
                    return Err(BoxedError::new(
                        BasicKind::Error,
                        "Invalid ChEBI molecular formula",
                        err.reason(),
                        base_context.clone().add_highlight((
                            0,
                            index - element.len(),
                            element.len(),
                        )),
                    ));
                }
                let element_text: String = value[index..].chars().take(2).collect::<String>();
                for possible in ELEMENT_PARSE_LIST {
                    if element_text.starts_with(possible.0) {
                        element = Some(GeneralisedMolecularFormulaElement::Defined(
                            possible.1, None,
                        ));
                        index += possible.0.len();
                        continue 'main_parse_loop;
                    }
                }
                if element_text.starts_with('X') {
                    element = Some(GeneralisedMolecularFormulaElement::AnyHalogen);
                    index += 1;
                } else if element_text.starts_with('R') {
                    element = Some(GeneralisedMolecularFormulaElement::AnyGroup);
                    index += 1;
                } else if element_text.starts_with('A') {
                    element = Some(GeneralisedMolecularFormulaElement::AcidOrAnion);
                    index += 1;
                } else if element_text.starts_with("Mu") {
                    element = Some(GeneralisedMolecularFormulaElement::Muonium);
                    index += 2;
                } else if element_text.starts_with('D') {
                    element = Some(GeneralisedMolecularFormulaElement::Defined(
                        Element::H,
                        Some(NonZeroU16::new(2).unwrap()),
                    ));
                    index += 1;
                } else if element_text.starts_with('T') {
                    element = Some(GeneralisedMolecularFormulaElement::Defined(
                        Element::H,
                        Some(NonZeroU16::new(3).unwrap()),
                    ));
                    index += 1;
                } else {
                    return Err(BoxedError::new(
                        BasicKind::Error,
                        "Invalid ChEBI molecular formula",
                        "Not a valid character in formula",
                        base_context.clone().add_highlight((
                            0,
                            index,
                            value[index..].chars().next().map(char::len_utf8).unwrap_or_default(),
                        )),
                    ));
                }
            }
        }
    }
    if let Some(element) = element
        && let Err(err) = add_to_general_formula(&mut result, (element, 1))
    {
        return Err(BoxedError::new(
            BasicKind::Error,
            "Invalid ChEBI molecular formula",
            err.reason(),
            base_context
                .clone()
                .add_highlight((0, index - element.len(), element.len())),
        ));
    }
    // Simplify
    result.retain(|el| el.1 != 0);

    if result.is_empty() {
        Err(BoxedError::new(
            BasicKind::Error,
            "Invalid ChEBI molecular formula",
            "The formula is empty",
            base_context.clone().add_highlight((0, range)),
        ))
    } else {
        Ok((index, StopReason::EndOfSlice, result))
    }
}

#[cfg(test)]
mod tests {
    use crate::chemistry::MolecularFormula;

    #[test]
    fn chebi() {
        assert_eq!(
            MolecularFormula::chebi("C[11C]H4O2").unwrap(),
            molecular_formula!(C 1 [11 C 1] H 4 O 2)
        );
        assert_eq!(
            MolecularFormula::chebi("(C6H10O5)n-1.C10H16N2O7").unwrap(),
            molecular_formula!(C 16 H 26 N 2 O 12)
        );
        assert_eq!(
            MolecularFormula::chebi("(C6H12N2O)1-7.C13H22N6O7").unwrap(),
            molecular_formula!(C 19 H 34 N 8 O 8)
        );
        assert_eq!(
            MolecularFormula::chebi("(S)n.S2").unwrap(),
            molecular_formula!(S 3)
        );
        assert_eq!(
            MolecularFormula::chebi("2(C10H16O8)n.(C15H24O12)n.(C5H8O4)n").unwrap(),
            molecular_formula!(C 40 H 64 O 32)
        );
        assert_eq!(
            MolecularFormula::chebi("2C2H3O2.Co").unwrap(),
            molecular_formula!(C 4 H 6 O 4 Co 1)
        );
        assert_eq!(
            MolecularFormula::chebi("2Fe.3S").unwrap(),
            molecular_formula!(Fe 2 S 3)
        );
        assert_eq!(
            MolecularFormula::chebi("C10H12BrN3.H2O4S.C10H12BrN3").unwrap(),
            molecular_formula!(C 20 H 26 N 6 Br 2 O 4 S 1)
        );
        assert_eq!(
            MolecularFormula::chebi("C13H18NO12PR4(C5H8O6PR)n").unwrap(),
            molecular_formula!(C 18 H 26 N 1 O 18 P 2)
        );
        assert_eq!(
            MolecularFormula::chebi("C22[11C]H21Cl2N5O2").unwrap(),
            molecular_formula!(C 22 [11 C 1] H 21 Cl 2 N 5 O 2)
        );
        assert_eq!(
            MolecularFormula::chebi("SiO2.nH2O").unwrap(),
            molecular_formula!(Si 1 O 3 H 2)
        );
        assert_eq!(
            MolecularFormula::chebi("RX").unwrap(),
            MolecularFormula::default()
        );
        assert_eq!(
            MolecularFormula::chebi("(C6H10O5)n-2.C12H22O11").unwrap(),
            molecular_formula!(C 24 H 42 O 21)
        );
    }
}
