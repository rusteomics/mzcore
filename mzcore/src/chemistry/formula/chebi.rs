use std::num::NonZeroU16;

use context_error::*;

use crate::{
    chemistry::{ELEMENT_PARSE_LIST, Element, MolecularFormula},
    helper_functions::{RangeExtension, explain_number_error, str_starts_with},
};

impl MolecularFormula {
    /// Parse a molecular formula from a chebi formula.
    /// # Errors
    /// If the formula is not valid according to the chebi molecular formula format, with some
    /// help on what is going wrong.
    /// ```rust
    /// use mzcore::prelude::*;
    /// assert!(
    ///     MolecularFormula::chebi(
    ///         "(C6H10O5)n-1.C10H16N2O7"
    ///     )
    ///     .is_ok()
    /// );
    /// assert!(
    ///     MolecularFormula::chebi("(C6H12N2O)1-7.C13H22N6O7")
    ///         .is_ok()
    /// );
    /// ```
    pub fn chebi(value: &str) -> Result<Self, BoxedError<'_, BasicKind>> {
        Self::chebi_inner(&Context::default().lines(0, value), value, 0..value.len())
    }
}

struct GeneralisedMolecularFormula {
    molecules: Vec<(
        Vec<(GeneralisedMolecularFormulaElement, i32)>,
        GeneralisedMolecularFormulaFactor,
    )>,
}

enum GeneralisedMolecularFormulaElement {
    Defined(Element, Option<NonZeroU16>),
    R,
    X,
}

enum GeneralisedMolecularFormulaFactor {
    /// This submolecule exists exactly this amount of times
    Defined(u8),
    /// A variable amount of this molecule with possibly a minimum occurance, otherwise the mimimum is assumed to be 1
    Variable(Box<str>, Option<u8>),
    /// A range of possible amounts, with minimum and maximum
    Range(u8, u8),
}

impl GeneralisedMolecularFormula {
    /// This parses a substring of the given string as a chebi molecular formula definition.
    /// Additionally, this allows passing a base context to allow to set the line index and source
    /// and other properties. Note that the base context is assumed to contain the full line at
    /// line index 0.
    ///
    /// # Errors
    /// It fails when the string is not a valid chebi molecular formula string.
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
        // (S)n.S2 => 95.91621 S=S=S, so assume n=1 for the mass and smiles, but actually it means that n could be anything
        // 2(C10H16O8)n.(C15H24O12)n.(C5H8O4)n, four seperate molecules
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
                let num = value[index..index + len].parse::<u8>().map_err(|err| todo!())?;
                index += len;
                GeneralisedMolecularFormulaFactor::Defined(num)
            } else if bytes.get(index).is_some_and(|v| v.is_ascii_lowercase()) {
                let len = bytes[index..].iter().take_while(|b| b.is_ascii_lowercase()).count();
                let var = value[index..index + len].into();
                index += len;
                GeneralisedMolecularFormulaFactor::Variable(var, None)
            } else {
                GeneralisedMolecularFormulaFactor::Defined(1)
            };
            let sub = parse_subformula(base_context, value, index..end, false)?;
        }

        Ok(Self { molecules })
    }
}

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
    inside_bracket: bool,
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
            "Invalid ProForma molecular formula",
            "The formula is empty",
            base_context.clone().add_highlight((0, range)),
        ));
    }

    let mut element = None;
    let bytes = value.as_bytes();
    let mut result = Vec::default();
    'main_parse_loop: while index < end {
        match (bytes[index], element) {
            (b'[', _) => {
                // Skip the open square bracket and leading spaces
                index += 1 + bytes[index + 1..].iter().take_while(|b| **b == b' ').count();
                let len = bytes.iter().skip(index).position(|c| *c == b']').ok_or_else(|| {
                    BoxedError::new(
                        BasicKind::Error,
                        "Invalid ProForma molecular formula",
                        "No closing square bracket found",
                        base_context.clone().add_highlight((0, index, 1)),
                    )
                })?;
                let isotope = bytes.iter().skip(index).take_while(|c| c.is_ascii_digit()).count();
                let ws1 = bytes[index + isotope..].iter().take_while(|b| **b == b' ').count();
                let ele = bytes
                    .iter()
                    .skip(index + isotope + ws1)
                    .take_while(|c| c.is_ascii_alphabetic())
                    .count();

                for possible in ELEMENT_PARSE_LIST {
                    if &value[index + isotope + ws1..index + isotope + ws1 + ele] == possible.0 {
                        element = Some(possible.1);
                        break;
                    }
                }
                if let Some(parsed_element) = element {
                    let ws2 = bytes[index + isotope + ws1 + ele..]
                        .iter()
                        .take_while(|c| **c == b' ')
                        .count();
                    let num_len = bytes[index + isotope + ws1 + ele + ws2..]
                        .iter()
                        .take_while(|c| **c == b'-' || **c == b'+' || c.is_ascii_digit())
                        .count();
                    let num = value[index + isotope + ws1 + ele + ws2
                        ..index + isotope + ws1 + ele + ws2 + num_len]
                        .parse::<i32>()
                        .map_err(|err| {
                            BoxedError::new(
                                BasicKind::Error,
                                "Invalid ProForma molecular formula",
                                format!("The element number {}", explain_number_error(&err)),
                                base_context.clone().add_highlight((
                                    0,
                                    index + isotope + ws1 + ele + ws2,
                                    num_len,
                                )),
                            )
                        })?;
                    let isotope =
                        value[index..index + isotope].parse::<NonZeroU16>().map_err(|err| {
                            BoxedError::new(
                                BasicKind::Error,
                                "Invalid ProForma molecular formula",
                                format!("The isotope number {}", explain_number_error(&err)),
                                base_context.clone().add_highlight((0, index, isotope)),
                            )
                        })?;

                    if let Err(err) = Self::add(&mut result, (parsed_element, Some(isotope), num)) {
                        return Err(BoxedError::new(
                            BasicKind::Error,
                            "Invalid ProForma molecular formula",
                            err.reason(),
                            base_context.clone().add_highlight((0, index, len)),
                        ));
                    }
                    element = None;
                    index += len + 1;
                } else {
                    return Err(BoxedError::new(
                        BasicKind::Error,
                        "Invalid ProForma molecular formula",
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
                        "Invalid ProForma molecular formula",
                        format!("The element number {}", explain_number_error(&err)),
                        base_context.clone().add_highlight((0, index, length)),
                    )
                })?;

                if num != 0
                    && let Err(err) = Self::add(&mut result, (ele, None, num))
                {
                    return Err(BoxedError::new(
                        BasicKind::Error,
                        "Invalid ProForma molecular formula",
                        err.reason(),
                        base_context.clone().add_highlight((
                            0,
                            index - ele.symbol().len(),
                            ele.symbol().len(),
                        )),
                    ));
                }
                element = None;
                index += length;
            }
            (b' ' | b'\t', _) => index += 1,
            _ => {
                if let Some(element) = element
                    && let Err(err) = Self::add(&mut result, (element, None, 1))
                {
                    return Err(BoxedError::new(
                        BasicKind::Error,
                        "Invalid ProForma molecular formula",
                        err.reason(),
                        base_context.clone().add_highlight((
                            0,
                            index - element.symbol().len(),
                            element.symbol().len(),
                        )),
                    ));
                }
                let element_text: String = value[index..].chars().take(2).collect::<String>();
                for possible in ELEMENT_PARSE_LIST {
                    if element_text.starts_with(possible.0) {
                        element = Some(possible.1);
                        index += possible.0.len();
                        continue 'main_parse_loop;
                    }
                }
                return Err(BoxedError::new(
                    BasicKind::Error,
                    "Invalid ProForma molecular formula",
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
    if let Some(element) = element
        && let Err(err) = Self::add(&mut result, (element, None, 1))
    {
        return Err(BoxedError::new(
            BasicKind::Error,
            "Invalid ProForma molecular formula",
            err.reason(),
            base_context.clone().add_highlight((
                0,
                index - element.symbol().len(),
                element.symbol().len(),
            )),
        ));
    }
    // Simplify
    result.retain(|el| el.1 != 0);

    if result.is_empty() {
        Err(BoxedError::new(
            BasicKind::Error,
            "Invalid ProForma molecular formula",
            "The formula is empty",
            base_context.clone().add_highlight((0, range)),
        ))
    } else {
        Ok((index, StopReason::EndOfSlice, result))
    }
}
