//! mzPAF parser
use std::{
    num::{NonZeroU16, NonZeroU32},
    ops::Range,
    sync::LazyLock,
};

use context_error::*;
use itertools::Itertools;
use mzcore::{
    ParserResult,
    chemistry::{
        AmbiguousMolecule, ELEMENT_PARSE_LIST, MolecularCharge, MolecularFormula, Molecule,
        NeutralLoss, OutputMolecularFormula, SatelliteLabel, StructuralFormula,
    },
    molecular_formula,
    ontology::Ontologies,
    quantities::Tolerance,
    sequence::{
        AminoAcid, Linked, PeptidePosition, Peptidoform, SemiAmbiguous, SequenceElement,
        SequencePosition, SimpleModification, SimpleModificationInner,
    },
    system::{Mass, MassOverCharge, OrderedMassOverCharge, e, isize::Charge, thomson},
};
use serde::{Deserialize, Serialize};
use thin_vec::ThinVec;

use crate::{
    fragment::*,
    helper_functions::{
        RangeExtension, RangeMaths, end_of_enclosure, explain_number_error, float_digits,
        next_number,
    },
    mzspeclib::AnalyteTarget,
};

/// The list of canonicalised neutral losses
pub(super) static MZPAF_CANONICAL_LOSSES: LazyLock<[(MolecularFormula, &'static str); 12]> =
    LazyLock::new(|| {
        [
            (molecular_formula!(N 1 H 3), "NH3"),
            (molecular_formula!(H 2 O 1), "H2O"),
            (molecular_formula!(C 1 O 1), "CO"),
            (molecular_formula!(C 1 O 2), "CO2"),
            (molecular_formula!(H 3 C 1 N 1 O 1), "HCONH2"),
            (molecular_formula!(H 2 C 1 O 2), "HCOOH"),
            (molecular_formula!(H 4 C 1 O 1 S 1), "CH4OS"),
            (molecular_formula!(S 1 O 3), "SO3"),
            (molecular_formula!(H 1 O 3 P 1), "HPO3"),
            (molecular_formula!(H 5 C 2 N 1 O 1 S 1), "C2H5NOS"),
            (molecular_formula!(H 4 C 2 O 2 S 1), "C2H4O2S"),
            (molecular_formula!(H 3 O 4 P 1), "H3PO4"),
        ]
    });

impl Fragment<OutputMolecularFormula> {
    /// Parse a [mzPAF](https://www.psidev.info/mzPAF) peak annotation line (can contain multiple annotations).
    /// mzPAF version 1.0 is supported.
    ///
    /// # Errors
    /// When the annotation does not follow the format.
    pub fn mz_paf<'a>(
        line: &'a str,
        ontologies: &Ontologies,
        interpretation: &[(NonZeroU32, AnalyteTarget)],
    ) -> ParserResult<'a, Vec<Self>, BasicKind> {
        Self::mz_paf_inner::<false, false>(
            &Context::default().lines(0, line),
            line,
            0..line.len(),
            ontologies,
            interpretation,
        )
    }

    /// Parse a [mzPAF](https://www.psidev.info/mzPAF) peak annotation line (can contain multiple annotations).
    /// mzPAF version 1.0 is supported. This is a validating parser creating warnings for behaviour
    /// outside of a strict interpretation of the specification.
    ///
    /// # Errors
    /// When the annotation does not follow the format.
    pub fn mz_paf_strict<'a>(
        line: &'a str,
        ontologies: &Ontologies,
        interpretation: &[(NonZeroU32, AnalyteTarget)],
    ) -> ParserResult<'a, Vec<Self>, BasicKind> {
        Self::mz_paf_inner::<true, false>(
            &Context::default().lines(0, line),
            line,
            0..line.len(),
            ontologies,
            interpretation,
        )
    }

    /// This parses a substring of the given string as an mzPAF definition. Additionally, this
    /// allows passing a base context to allow to set the line index and source and other
    /// properties. Note that the base context is assumed to contain the full line at line index
    /// 0.
    ///
    /// # Errors
    /// When the annotation does not follow the format.
    pub(crate) fn mz_paf_inner<'a, const STRICT: bool, const NIGHTLY: bool>(
        base_context: &Context<'a>,
        line: &'a str,
        range: Range<usize>,
        ontologies: &Ontologies,
        interpretation: &[(NonZeroU32, AnalyteTarget)],
    ) -> ParserResult<'a, Vec<Self>, BasicKind> {
        parse_intermediate_representation::<STRICT, NIGHTLY>(
            base_context,
            line,
            range,
            ontologies,
            interpretation.len(),
        )
        .and_then(|(annotations, mut errors)| {
            let mut correct = Vec::with_capacity(annotations.len());
            let mut failed = false;

            for annotation in annotations {
                match annotation.into_fragment(interpretation, base_context) {
                    Ok(v) => correct.push(v),
                    Err(err) => {
                        failed = true;
                        errors.push(err);
                    }
                }
            }
            if failed {
                Err(errors)
            } else {
                Ok((correct, errors))
            }
        })
    }
}

// TODO: build validator
// - [x] Correct order for well known losses.
// - [x] Neutral losses/gains in alphabetic order.
// - [x] [x] [x] No 1 before neutral losses/gains, before isotopes (no +1i), and before charge
//   moieties (no [M+1Na]).
// - [x] Provided peptide guess for unknown ions not longer than needed.
// - [x] No internal ions of length 1 (has to be immonium).
// - [x] Multiple annotations have to be ordered by confidence (high first), and if one has a
//   confidence all have to have a confidence.
// - [x] No charge 0 (maybe talk about this for decharged matching?).
// - [x] Charge moieties in alphanumeric order.
// - [x] Warn on incorrect capitalisation of molecular formulas
// - [x] Do not have the same loss/gain multiple times (need to be combined)
// - [x] only one analyte not 1@.
// - [ ] Only use lowest possible identical internal ion (page 11).
// - [ ] Validate base ProForma

/// Parse a mzPAF line into the internal representation, see [`parse_mz_paf`] for more information.
/// # Errors
/// When the annotation does not follow the format.
fn parse_intermediate_representation<'a, const STRICT: bool, const NIGHTLY: bool>(
    base_context: &Context<'a>,
    line: &'a str,
    range: Range<usize>,
    ontologies: &Ontologies,
    number_of_analytes: usize,
) -> ParserResult<'a, Vec<PeakAnnotation>, BasicKind> {
    let mut annotations = Vec::new();
    let start_range = range.clone();

    // Parse first
    let ((mut range, a), mut errors) = parse_annotation::<STRICT, NIGHTLY>(
        base_context,
        line,
        range,
        ontologies,
        number_of_analytes,
    )?;
    annotations.push(a);

    // Parse any following
    while !range.is_empty() {
        if line.as_bytes().get(range.start_index()).copied() == Some(b',') {
            range = range.add_start(1_usize);
        } else {
            combine_error(
                &mut errors,
                BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF annotation delimiter",
                    "Different mzPAF annotations should be separated with commas ','.",
                    base_context.clone().add_highlight((0, range.start_index(), 1)),
                ),
            );
            return Err(errors);
        }
        let ((r, a), additional_errors) = parse_annotation::<STRICT, NIGHTLY>(
            base_context,
            line,
            range,
            ontologies,
            number_of_analytes,
        )?;
        errors.extend_from_slice(&additional_errors);
        range = r;
        annotations.push(a);
    }

    if STRICT {
        if let Some((sorted, _)) = annotations.iter().try_fold((true, f64::MAX), |acc, a| {
            a.confidence.map(|c| (acc.0 && c <= acc.1, c))
        }) {
            if !sorted {
                combine_error(
                    &mut errors,
                    BoxedError::new(
                        BasicKind::Warning,
                        "mzPAF annotations not sorted on confidence",
                        "If confidences are given for the annotations the annotations should be sorted with the highest confidence first",
                        base_context.clone().add_highlight((0, start_range)),
                    ),
                );
            }
        } else if annotations.iter().any(|a| a.confidence.is_some()) {
            combine_error(
                &mut errors,
                BoxedError::new(
                    BasicKind::Warning,
                    "mzPAF annotations confidence not always present",
                    "If confidences are given for at least one annotation confidences should be given for all annotations",
                    base_context.clone().add_highlight((0, start_range)),
                ),
            );
        }
    }

    Ok((annotations, errors))
}

/// Parse a single mzPAF peak annotation.
/// # Errors
/// When the annotation does not follow the format.
fn parse_annotation<'a, const STRICT: bool, const NIGHTLY: bool>(
    base_context: &Context<'a>,
    line: &'a str,
    range: Range<usize>,
    ontologies: &Ontologies,
    number_of_analytes: usize,
) -> ParserResult<'a, (Range<usize>, PeakAnnotation), BasicKind> {
    let mut errors = Vec::new();
    let (left_range, auxiliary) = if line.as_bytes().get(range.start_index()).copied() == Some(b'&')
    {
        (range.add_start(1_usize), true)
    } else {
        (range, false)
    };
    let (left_range, analyte_number, _peptidoform_number) = handle!(
        errors,
        parse_analyte_number::<STRICT, NIGHTLY>(base_context, line, left_range, number_of_analytes)
    );
    let (left_range, ion) = handle!(
        errors,
        parse_ion::<STRICT>(base_context, line, left_range, ontologies)
    );
    let (left_range, neutral_losses) = handle!(
        errors,
        parse_neutral_loss::<STRICT, NIGHTLY>(base_context, line, left_range)
    );
    let (left_range, isotopes) = handle!(
        errors,
        parse_isotopes::<STRICT>(base_context, line, left_range)
    );
    let (left_range, adduct_type) = handle!(
        errors,
        parse_adduct_type::<STRICT>(base_context, line, left_range)
    );
    let (left_range, charge) = handle!(
        errors,
        parse_charge::<STRICT>(base_context, line, left_range)
    );

    let (left_range, deviation) =
        handle!(single errors, parse_deviation(base_context, line, left_range));
    let (left_range, confidence) =
        handle!(single errors, parse_confidence(base_context, line, left_range));
    Ok((
        (left_range, PeakAnnotation {
            auxiliary,
            analyte_number,
            ion,
            neutral_losses,
            isotopes,
            charge: adduct_type.map_or_else(
                || MolecularCharge::proton(Charge::new::<e>(charge.value)),
                |c| {
                    MolecularCharge::new_ambiguous(c, Charge::new::<e>(charge.value)).expect(
                        "A charged charge carrier has snuck in, this should not be possible",
                    )
                },
            ),
            deviation,
            confidence,
        }),
        errors,
    ))
}

/// An mzPAF single peak annotation.
#[derive(Clone, Debug, Deserialize, PartialEq, PartialOrd, Serialize)]
pub struct PeakAnnotation {
    pub(in crate::fragment) auxiliary: bool,
    pub(in crate::fragment) analyte_number: u32,
    pub(in crate::fragment) ion: IonType,
    pub(in crate::fragment) neutral_losses: Vec<(NeutralLoss, Option<String>)>,
    pub(in crate::fragment) isotopes: Vec<(i32, Isotope)>,
    pub(in crate::fragment) charge: MolecularCharge,
    pub(in crate::fragment) deviation: Option<Tolerance<OrderedMassOverCharge>>,
    pub(in crate::fragment) confidence: Option<f64>,
}

impl PeakAnnotation {
    /// Convert a peak annotation into a fragment.
    /// # Errors
    /// If the fragment refers to a non existing analyte, or if the referenced analyte is not a
    /// peptidoform ion when that is necessary, or when the fragment is outside of bounds for a
    /// peptidoform.
    pub(crate) fn into_fragment<'a>(
        self,
        interpretation: &[(NonZeroU32, AnalyteTarget)],
        context: &Context<'a>,
    ) -> Result<Fragment<OutputMolecularFormula>, BoxedError<'a, BasicKind>> {
        // Get the peptidoform (assume no cross-linkers)
        let target = if self.analyte_number == 0 {
            None
        } else {
            Some(
                &interpretation
                    .iter()
                    .find(|(n, _)| n.get() == self.analyte_number)
                    .ok_or_else(|| {
                        BoxedError::new(
                            BasicKind::Error,
                            "Invalid mzPAF analyte number",
                            "The analyte that is referenced does not exist",
                            context.clone(),
                        )
                    })?
                    .1,
            )
        };

        let (formula, ion) = match self.ion {
            IonType::Unknown(series) => (None, FragmentType::Unknown(series)),
            IonType::MainSeries(series, sub, ordinal, specific_interpretation, variant) => {
                let (sequence_length, n_aa, c_aa) = if let Some(target) = target {
                    let specific_interpretation: Option<&Peptidoform<Linked>> =
                        specific_interpretation.as_ref().map(AsRef::as_ref);
                    let peptidoform= specific_interpretation.unwrap_or(match target {
                        AnalyteTarget::PeptidoformIon(pep) => {
                            &pep.peptidoforms()[0] // TODO: this assumes no cross-linkers
                        }
                        AnalyteTarget::MolecularFormula(_) => {
                            return Err(BoxedError::new(BasicKind::Error, "Invalid mzPAF peak annotation", "The peak annotation is a peptidoform main series fragment but the referenced analyte is a molecular formula.", context.clone()));
                        }
                        AnalyteTarget::Unknown(_) => {
                            return Err(BoxedError::new(BasicKind::Error, "Invalid mzPAF peak annotation", "The peak annotation is a peptidoform main series fragment but the referenced analyte does not contain a recognised analyte definition.", context.clone()));
                        }
                    });
                    let sequence_length = peptidoform.len() as u16;
                    let Some(n_aa) = peptidoform
                        .sequence()
                        .get((ordinal - 1) as usize)
                        .map(|a| a.aminoacid.aminoacid())
                    else {
                        return Err(BoxedError::new(
                            BasicKind::Error,
                            "Invalid mzPAF peak annotation",
                            "The referenced position does not exist in the analyte peptidoform",
                            context.clone(),
                        ));
                    };
                    let Some(c_aa) = sequence_length
                        .checked_sub(ordinal)
                        .and_then(|i| peptidoform.sequence().get(i as usize))
                        .map(|a| a.aminoacid.aminoacid())
                    else {
                        return Err(BoxedError::new(
                            BasicKind::Error,
                            "Invalid mzPAF peak annotation",
                            "The referenced position does not exist in the analyte peptidoform",
                            context.clone(),
                        ));
                    };
                    (sequence_length, n_aa, c_aa)
                } else {
                    (0, AminoAcid::Unknown, AminoAcid::Unknown)
                };
                (None, match series {
                    b'a' => FragmentType::a(
                        PeptidePosition {
                            sequence_index: SequencePosition::Index(ordinal - 1, sequence_length),
                            series_number: ordinal,
                            sequence_length,
                        },
                        variant,
                    ),
                    b'b' => FragmentType::b(
                        PeptidePosition {
                            sequence_index: SequencePosition::Index(ordinal - 1, sequence_length),
                            series_number: ordinal,
                            sequence_length,
                        },
                        variant,
                    ),
                    b'c' => FragmentType::c(
                        PeptidePosition {
                            sequence_index: SequencePosition::Index(ordinal - 1, sequence_length),
                            series_number: ordinal,
                            sequence_length,
                        },
                        variant,
                    ),
                    b'd' => FragmentType::d(
                        PeptidePosition {
                            sequence_index: SequencePosition::Index(ordinal - 1, sequence_length),
                            series_number: ordinal,
                            sequence_length,
                        },
                        n_aa,
                        0,
                        variant,
                        sub,
                    ),
                    b'v' => FragmentType::v(
                        PeptidePosition {
                            sequence_index: SequencePosition::Index(
                                sequence_length.saturating_sub(ordinal),
                                sequence_length,
                            ),
                            series_number: ordinal,
                            sequence_length,
                        },
                        c_aa,
                        0,
                        variant,
                    ),
                    b'w' => FragmentType::w(
                        PeptidePosition {
                            sequence_index: SequencePosition::Index(
                                sequence_length.saturating_sub(ordinal),
                                sequence_length,
                            ),
                            series_number: ordinal,
                            sequence_length,
                        },
                        c_aa,
                        0,
                        variant,
                        sub,
                    ),
                    b'x' => FragmentType::x(
                        PeptidePosition {
                            sequence_index: SequencePosition::Index(
                                sequence_length.saturating_sub(ordinal),
                                sequence_length,
                            ),
                            series_number: ordinal,
                            sequence_length,
                        },
                        variant,
                    ),
                    b'y' => FragmentType::y(
                        PeptidePosition {
                            sequence_index: SequencePosition::Index(
                                sequence_length.saturating_sub(ordinal),
                                sequence_length,
                            ),
                            series_number: ordinal,
                            sequence_length,
                        },
                        variant,
                    ),
                    b'z' => FragmentType::z(
                        PeptidePosition {
                            sequence_index: SequencePosition::Index(
                                sequence_length.saturating_sub(ordinal),
                                sequence_length,
                            ),
                            series_number: ordinal,
                            sequence_length,
                        },
                        variant,
                    ),
                    _ => unreachable!(),
                })
            }
            IonType::Immonium(aa, m) => (
                aa.calculate_masses::<OutputMolecularFormula>().first().map(|f| {
                    f + m
                        .as_ref()
                        .map(|m| m.calculate_mass::<OutputMolecularFormula>())
                        .unwrap_or_default()
                        - molecular_formula!(C 1 O 1)
                }),
                FragmentType::Immonium(
                    None,
                    m.map_or_else(
                        || SequenceElement::new(aa.into(), None),
                        |m| SequenceElement::new(aa.into(), None).with_simple_modification(m),
                    ),
                ),
            ),
            IonType::Internal(start, end) => {
                let sequence_length = match target {
                    Some(AnalyteTarget::PeptidoformIon(pep)) => {
                        pep.peptidoforms()[0].len() as u16 // TODO: this assumes no cross-linkers
                    }
                    Some(AnalyteTarget::MolecularFormula(_)) => {
                        return Err(BoxedError::new(
                            BasicKind::Error,
                            "Invalid mzPAF peak annotation",
                            "The peak annotation is a peptidoform main series fragment but the referenced analyte is a molecular formula.",
                            context.clone(),
                        ));
                    }
                    Some(AnalyteTarget::Unknown(_)) => {
                        return Err(BoxedError::new(
                            BasicKind::Error,
                            "Invalid mzPAF peak annotation",
                            "The peak annotation is a peptidoform main series fragment but the referenced analyte does not contain a recognised analyte definition.",
                            context.clone(),
                        ));
                    }
                    None => 0,
                };

                (
                    None,
                    FragmentType::Internal(
                        None,
                        PeptidePosition::n(
                            SequencePosition::Index(start - 1, sequence_length),
                            sequence_length,
                        ),
                        PeptidePosition::n(
                            SequencePosition::Index(end - 1, sequence_length),
                            sequence_length,
                        ),
                    ),
                )
            }
            IonType::Named(_) => (None, FragmentType::Unknown(None)),
            IonType::Formula(formula) => (Some(formula), FragmentType::Unknown(None)),
            IonType::Precursor => (None, FragmentType::Precursor),
            IonType::Reporter(formula) => (
                Some(formula),
                FragmentType::Diagnostic(DiagnosticPosition::Reporter),
            ),
        };
        Ok(Fragment {
            formula,
            charge: self.charge.charge(),
            ion,
            isotope: ThinVec::new(),
            peptidoform_ion_index: self.analyte_number.checked_sub(1).map(|a| a as usize), // TODO: figure out how to handle this properly
            peptidoform_index: Some(0),
            neutral_loss: self.neutral_losses.iter().map(|(l, _)| l.clone()).collect(),
            deviation: self.deviation,
            confidence: self.confidence.map(Into::into),
            auxiliary: self.auxiliary,
        }
        .with_isotope(&self.isotopes))
    }
}

#[derive(Clone, Debug, Deserialize, PartialEq, PartialOrd, Serialize)]
pub(crate) enum IonType {
    Unknown(Option<usize>),
    /// Main series, char identifier for the series, optional sattelite label, the series number,
    /// and possibly the interpretation
    MainSeries(
        u8,
        SatelliteLabel,
        u16,
        Option<Peptidoform<SemiAmbiguous>>,
        Variant,
    ),
    Immonium(AminoAcid, Option<SimpleModification>),
    Internal(u16, u16),
    Named(String),
    Precursor,
    Reporter(MolecularFormula),
    Formula(MolecularFormula),
}

/// Parse a mzPAF analyte number. '1@...'
/// # Errors
/// When the ion is not formatted correctly.
fn parse_analyte_number<'a, const STRICT: bool, const NIGHTLY: bool>(
    base_context: &Context<'a>,
    line: &'a str,
    range: Range<usize>,
    number_of_analytes: usize,
) -> ParserResult<'a, (Range<usize>, u32, Option<u32>), BasicKind> {
    next_number::<false, false, u32>(line, range.clone()).map_or_else(
        || Ok(((range.clone(), 1, None), Vec::new())),
        |num| {
            let mut errors = Vec::new();
            let mut offset = num.0;

            let number = handle!(single errors,
                num.2.map_err(|err| {
                    BoxedError::new(
                        BasicKind::Error,
                        "Invalid mzPAF analyte number",
                        format!("The analyte number {}", explain_number_error(&err)),
                        base_context.clone().add_highlight((0, range.start, num.0)),
                    )
                })
            );
            if STRICT && number == 1 && number_of_analytes == 1 {
                errors.push(BoxedError::new(
                    BasicKind::Warning,
                    "Invalid mzPAF analyte number",
                    "If there is only one analyte the analyte number should not be written",
                    base_context.clone().add_highlight((0, range.start+offset, 1)),
                ));
            }
            if number as usize > number_of_analytes {
                errors.push(BoxedError::new(
                    BasicKind::Warning,
                    "Invalid mzPAF analyte number",
                    "This analyte ",
                    base_context.clone().add_highlight((0, range.start+offset, 1)),
                ));
            }

            let peptidoform_number = if NIGHTLY && line.as_bytes().get(range.start+offset).copied() == Some(b'.') {
                offset += 1;
                if let Some(pn) = next_number::<false, false, u32>(line, range.start+offset..range.end) {
                    offset += pn.0;
                    match pn.2 {
                        Ok(n) => Some(n),
                        Err(err) => {
                            errors.push(BoxedError::new(
                                BasicKind::Error,
                                "Invalid mzPAF analyte peptidoform number",
                                format!("The analyte peptidoform number {}", explain_number_error(&err)),
                                base_context.clone().add_highlight((0, range.start, num.0)),
                            ));
                            None
                        }
                    }
                } else {
                    errors.push(BoxedError::new(
                        BasicKind::Warning,
                        "Invalid mzPAF analyte peptidoform number",
                        "If the analyte number is followed by a dot there has to be a peptidoform number next.",
                        base_context.clone().add_highlight((0, range.start+offset, 1)),
                    ));
                    None
                }
            } else {
                None
            };

            if line.as_bytes().get(range.start+offset).copied() != Some(b'@') {
                return Err(vec![BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF analyte number",
                    "The analyte number should be followed by an at sign '@'",
                    base_context.clone().add_highlight((0, range.start+offset, 1)),
                )]);
            }
            offset += 1;

            Ok(((range.add_start(offset), number, peptidoform_number), Vec::new()))
        },
    )
}

/// Parse a mzPAF ion.
/// # Errors
/// When the ion is not formatted correctly.
fn parse_ion<'a, const STRICT: bool>(
    base_context: &Context<'a>,
    line: &'a str,
    range: Range<usize>,
    ontologies: &Ontologies,
) -> ParserResult<'a, (Range<usize>, IonType), BasicKind> {
    let mut errors = Vec::new();
    match line.as_bytes().get(range.start_index()).copied() {
        Some(b'?') => {
            if let Some(ordinal) =
                next_number::<false, false, usize>(line, range.add_start(1_usize))
            {
                Ok((
                    (
                        range.add_start(1 + ordinal.0),
                        IonType::Unknown(Some(handle!(single errors, ordinal.2.map_err(|err| {
                            BoxedError::new(
                                BasicKind::Error,
                                "Invalid mzPAF unknown ion ('?') ordinal",
                                format!("The ordinal number {}", explain_number_error(&err)),
                                base_context.clone().add_highlight((
                                    0,
                                    range.start_index() + 1,
                                    ordinal.0,
                                )),
                            )
                        })))),
                    ),
                    errors,
                ))
            } else {
                Ok(((range.add_start(1_usize), IonType::Unknown(None)), errors))
            }
        }
        Some(c @ (b'a' | b'b' | b'c' | b'd' | b'v' | b'w' | b'x' | b'y' | b'z')) => {
            let (range, sub) = if let Some(sub @ (b'a' | b'b')) =
                line.as_bytes().get(range.start_index() + 1).copied()
            {
                if c != b'd' && c != b'w' {
                    handle!(fail errors, BoxedError::new(
                        BasicKind::Error,
                        "Invalid mzPAF main series ion ordinal",
                        "Only for the satellite ions 'd' and 'w' does a subtype exist, like 'wa12'",
                        base_context.clone().add_highlight((0, range.start_index(), 1)),
                    ));
                }
                (
                    range.add_start(2_usize),
                    if sub == b'a' {
                        SatelliteLabel::A
                    } else {
                        SatelliteLabel::B
                    },
                )
            } else {
                (range.add_start(1_usize), SatelliteLabel::None)
            };
            if let Some(ordinal) = next_number::<false, false, u16>(line, range.clone()) {
                let range = range.add_start(ordinal.0);

                let ordinal_num = handle!(single errors, ordinal.2.map_err(|err|
                    BoxedError::new(
                        BasicKind::Error,
                        "Invalid mzPAF ion ordinal",
                        format!("The ordinal number {}", explain_number_error(&err)),
                        base_context.clone().add_highlight((
                            0,
                            range.start_index() - ordinal.0, /* Maybe also offset for
                                                              * interpretation? */
                            ordinal.0,
                        )),
                    )
                ));

                let (end, interpretation) = if line.as_bytes().get(range.start_index()).copied()
                    == Some(b'{')
                {
                    if let Some(location) =
                        end_of_enclosure(line, range.start_index() + 1, b'{', b'}')
                    {
                        let interpretation = if STRICT {
                            mzcore::sequence::PeptidoformIonSet::pro_forma_inner_strict(
                                base_context,
                                line,
                                range.start_index() + 1..location,
                                ontologies,
                            ).and_then(|(peptidoform_ion_set, mut warnings)| {
                                if let Some(peptidoform_ion) = peptidoform_ion_set.singular() {
                                   if let Some(pep) = peptidoform_ion.singular() {
                                        Ok((pep, warnings))
                                    } else {
                                        combine_error(
                                            &mut warnings,
                                            BoxedError::new(
                                                BasicKind::Error,
                                                "Peptidoform ion found",
                                                "A linear peptidoform was expected but a cross-linked peptidoform ion was found",
                                                base_context.clone().add_highlight((0, range.start_index() + 1..location)),
                                            ),
                                        );
                                        Err(warnings)
                                    }
                                } else {
                                    combine_error(
                                        &mut warnings,
                                        BoxedError::new(
                                            BasicKind::Error,
                                            "Peptidoform ion set found",
                                            "A linear peptidoform was expected but multiple peptidoforms where found",
                                            base_context.clone().add_highlight((0, range.start_index() + 1..location)),
                                        ),
                                    );
                                    Err(warnings)
                                }
                            })
                        } else {
                            Peptidoform::pro_forma_inner(
                                base_context,
                                line,
                                range.start_index() + 1..location,
                                ontologies,
                            )
                        }
                        .map_err(|errs| {
                            BoxedError::new(
                                BasicKind::Error,
                                "Invalid ProForma definition",
                                "The string could not be parsed as a ProForma definition",
                                base_context.clone().add_highlight((0, range.clone())),
                            )
                            .add_underlying_errors(errs)
                        });
                        handle!(single errors, interpretation.and_then(|(i, _)| {
                            i.into_semi_ambiguous()
                                .ok_or_else(|| {
                                    BoxedError::new(
                                        BasicKind::Error,
                                        "Invalid mzPAF interpretation",
                                        "An mzPAF interpretation should be limited to `base-ProForma compliant` without any labile modifications",
                                        base_context.clone().add_highlight((0, range.start_index() + 1..location)),
                                    )
                                })
                        }).and_then(|i| if i.len() < ordinal_num as usize{
                            Err(BoxedError::new(
                                BasicKind::Error,
                                "Interpretation too short",
                                "The ProForma definition is not long enough to fully define the ion",
                                base_context.clone().add_highlight((0, range.start_index() + 1..location, format!("Peptidoform of length {}", i.len()))).add_highlight((0, range.start_index() - ordinal.0, ordinal.0, "Ordinal number")),
                            ))
                        } else {
                            if STRICT && i.len() > ordinal_num as usize {
                                errors.push(BoxedError::new(
                                    BasicKind::Warning,
                                    "Interpretation too long",
                                    "The ProForma definition is too long enough for the defined ion",
                                    base_context.clone().add_highlight((0, range.start_index() + 1..location, format!("Peptidoform of length {}", i.len()))).add_highlight((0, range.start_index() - ordinal.0, ordinal.0, "Ordinal number")),
                                ));
                            }
                            Ok(i)
                        })
                        .map(|i| (location + 1, Some(i))))
                    } else {
                        combine_error(
                            &mut errors,
                            BoxedError::new(
                                BasicKind::Error,
                                "Invalid mzPAF main series ion ordinal",
                                "The asserted interpretation should have a closed curly bracket, like '0@b2{LL}'",
                                base_context.clone().add_highlight((0, range.start_index(), 1)),
                            ),
                        );
                        return Err(errors);
                    }
                } else {
                    (range.start_index(), None)
                };

                if ordinal_num == 0 {
                    combine_error(
                        &mut errors,
                        BoxedError::new(
                            BasicKind::Error,
                            "Invalid mzPAF main series ion ordinal",
                            "The ion ordinal cannot be 0",
                            base_context.clone().add_highlight((
                                0,
                                range.start_index() - ordinal.0, /* Maybe also offset for
                                                                  * interpretation? */
                                ordinal.0,
                            )),
                        ),
                    );
                    Err(errors)
                } else {
                    Ok((
                        (
                            end..range.end,
                            IonType::MainSeries(c, sub, ordinal_num, interpretation, 0),
                        ),
                        errors,
                    ))
                }
            } else {
                combine_error(
                    &mut errors,
                    BoxedError::new(
                        BasicKind::Error,
                        "Invalid mzPAF main series ion ordinal",
                        "For a main series ion the ordinal should be provided, like 'a12'",
                        base_context.clone().add_highlight((0, range.start_index(), 1)),
                    ),
                );
                Err(errors)
            }
        }
        Some(b'I') => {
            let amino_acid = handle!(single errors, line[range.clone()].chars().nth(1).ok_or_else(|| {
                BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF immonium",
                    "The source amino acid for this immonium ion should be present like 'IA'",
                    base_context.clone().add_highlight((0, range.start_index(), 1)),
                )
            }));
            let index = range.start_index() + 1 + amino_acid.len_utf8();
            let modification = if line[index..range.end].starts_with('[') {
                let end = handle!(single errors, end_of_enclosure(line, index + 1, b'[', b']').ok_or_else(|| {
                    BoxedError::new(
                        BasicKind::Error,
                        "Invalid mzPAF immonium modification",
                        "The square brackets are not closed",
                        base_context.clone().add_highlight((0, index, 1)),
                    )
                }));
                let modification = &line[index + 1..end];
                Some((
                    end - range.start_index() - 1, // Length of mod + [ + ]
                    handle!(single errors, ontologies
                    .unimod()
                    .get_by_name(modification)
                    .or_else(|| {
                        modification.parse::<f64>().ok().map(|n| {
                            std::sync::Arc::new(SimpleModificationInner::Mass(
                                mzcore::sequence::MassTag::None,
                                Mass::new::<mzcore::system::dalton>(n).into(),
                                float_digits(modification),
                            ))
                        })
                    })
                    .ok_or_else(|| {
                        BoxedError::new(
                            BasicKind::Error,
                            "Invalid mzPAF immonium modification",
                            "The square brackets are not closed",
                            base_context.clone().add_highlight((0, index, 1)),
                        )
                        .suggestions(
                            ontologies
                                .unimod()
                                .search(modification, 5, 6)
                                .iter()
                                .map(|(m, ..)| m.to_string()),
                        )
                    })),
                ))
            } else {
                None
            };
            Ok((
                (
                    range.add_start(2 + modification.as_ref().map_or(0, |m| m.0)),
                    IonType::Immonium(
                        handle!(single errors, AminoAcid::try_from(amino_acid).map_err(|()| {
                            BoxedError::new(
                                BasicKind::Error,
                                "Invalid mzPAF immonium ion",
                                "The provided amino acid is not a known amino acid",
                                base_context.clone().add_highlight((0, range.start_index() + 1, 1)),
                            )
                        })),
                        modification.map(|m| m.1),
                    ),
                ),
                errors,
            ))
        }
        Some(b'm') => {
            let first_ordinal = handle!(single errors, next_number::<false, false, u16>(line, range.add_start(1_usize))
            .ok_or_else(|| {
                BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF internal ion first ordinal",
                    "The first ordinal for an internal ion should be present",
                    base_context.clone().add_highlight((0, range.start_index(), 1)),
                )
            }));
            if line[range.clone()].chars().nth(first_ordinal.0 + 1) != Some(':') {
                handle!(fail errors, BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF internal ion ordinal separator",
                    "The internal ion ordinal separator should be a colon ':', like 'm4:6'",
                    base_context.clone().add_highlight((
                        0,
                        range.start_index() + 1 + first_ordinal.0,
                        1,
                    )),
                ));
            }
            let second_ordinal = handle!(single errors, next_number::<false, false, u16>(
                line,
                range.add_start(first_ordinal.0.saturating_add(2)),
            )
            .ok_or_else(|| {
                BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF internal ion second ordinal",
                    "The second ordinal for an internal ion should be present",
                    base_context.clone().add_highlight((
                        0,
                        range.start_index() + 1 + first_ordinal.0,
                        1,
                    )),
                )
            }));
            let first_location = handle!(single errors, first_ordinal.2.map_err(|err| {
                BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF internal ion first ordinal",
                    format!("The ordinal number {}", explain_number_error(&err)),
                    base_context.clone().add_highlight((
                        0,
                        range.start_index() + 1,
                        first_ordinal.0,
                    )),
                )
            }));
            let second_location = handle!(single errors, second_ordinal.2.map_err(|err| {
                BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF internal ion second ordinal",
                    format!("The ordinal number {}", explain_number_error(&err)),
                    base_context.clone().add_highlight((
                        0,
                        range.start_index() + 2 + first_ordinal.0,
                        second_ordinal.0,
                    )),
                )
            }));
            if first_location >= second_location {
                combine_error(
                    &mut errors,
                    BoxedError::new(
                        BasicKind::Error,
                        "Invalid mzPAF interal ion location",
                        "The internal ion first location has to be before the second location",
                        base_context.clone().add_highlight((
                            0,
                            range.start_index() + 1,
                            first_ordinal.0,
                        )),
                    ),
                );
                Err(errors)
            } else if first_location == 0 {
                combine_error(
                    &mut errors,
                    BoxedError::new(
                        BasicKind::Error,
                        "Invalid mzPAF main series ion ordinal",
                        "The ion ordinal cannot be 0",
                        base_context.clone().add_highlight((
                            0,
                            range.start_index() + 1,
                            first_ordinal.0,
                        )),
                    ),
                );
                Err(errors)
            } else if second_location == 0 {
                combine_error(
                    &mut errors,
                    BoxedError::new(
                        BasicKind::Error,
                        "Invalid mzPAF main series ion ordinal",
                        "The ion ordinal cannot be 0",
                        base_context.clone().add_highlight((
                            0,
                            range.start_index() + first_ordinal.0 + 2,
                            second_ordinal.0,
                        )),
                    ),
                );
                Err(errors)
            } else {
                if second_location.saturating_sub(first_location) == 1 {
                    combine_error(
                        &mut errors,
                        BoxedError::new(
                            BasicKind::Warning,
                            "Invalid mzPAF internal ion",
                            "An internal ion of length 1 should be defined as an immonium ion",
                            base_context.clone().add_highlight((
                                0,
                                range.start_index() + first_ordinal.0 + 2,
                                second_ordinal.0,
                            )),
                        ),
                    );
                }
                Ok((
                    (
                        range.add_start(2 + first_ordinal.0 + second_ordinal.0),
                        IonType::Internal(first_location, second_location),
                    ),
                    errors,
                ))
            }
        }
        Some(b'_') => {
            // Format less strings
            // TODO: Potentially recognise the following as known contaminants:
            // 0@_{y1(R)}
            // 0@_{a2(LP)}
            // 0@_{b2(LP)}

            let (len, name) = handle!(single errors, if line[range.start_index() + 1..].starts_with('{') {
                let end = handle!(single errors, end_of_enclosure(line, range.start_index() + 2, b'{', b'}').ok_or_else(
                    || {
                        BoxedError::new(
                            BasicKind::Error,
                            "Invalid mzPAF named compound",
                            "The curly braces are not closed",
                            base_context.clone().add_highlight((0, range.start_index() + 1, 1)),
                        )
                    },
                ));
                Ok((
                    end - range.start_index(),
                    &line[range.start_index() + 2..end],
                ))
            } else {
                Err(BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF named compound",
                    "A named compound must be named with curly braces '{}' after the '_'",
                    base_context.clone().add_highlight((0, range.start_index(), 1)),
                ))
            });
            Ok((
                (range.add_start(3 + len), IonType::Named(name.to_string())),
                errors,
            ))
        }
        Some(b'p') => Ok(((range.add_start(1_usize), IonType::Precursor), errors)),
        Some(b'r') => {
            // Same name as neutral losses
            let (end, name) = handle!(single errors, if line[range.start_index() + 1..].starts_with('[') {
                let end = handle!(single errors, end_of_enclosure(line, range.start_index() + 2, b'[', b']').ok_or_else(
                    || {
                        BoxedError::new(
                            BasicKind::Error,
                            "Invalid mzPAF reference compound",
                            "The square brackets are not closed",
                            base_context.clone().add_highlight((0, range.start_index() + 1, 1)),
                        )
                    },
                ));
                Ok((end, &line[range.start_index() + 2..end]))
            } else {
                Err(BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF reporter ion",
                    "A reporter ion must be named with square braces '[]' after the 'r'",
                    base_context.clone().add_highlight((0, range.start_index(), 1)),
                ))
            });
            if let Some(formula) = MZPAF_NAMED_MOLECULES
                .iter()
                .find_map(|n| (n.0.eq_ignore_ascii_case(name)).then_some(n.1.clone()))
            {
                Ok(((end + 1..range.end, IonType::Reporter(formula)), errors))
            } else {
                combine_error(
                    &mut errors,
                    BoxedError::new(
                        BasicKind::Error,
                        "Unknown mzPAF named reporter ion",
                        "Unknown name",
                        base_context.clone().add_highlight((0, range.start_index() + 2..end)),
                    ),
                );
                Err(errors)
            }
        }
        Some(b'f') => {
            // Simple formula
            let formula_range = handle!(single errors, if line[range.start_index() + 1..].starts_with('{') {
                let end = handle!(single errors, end_of_enclosure(line, range.start_index() + 2, b'{', b'}').ok_or_else(
                    || {
                        BoxedError::new(
                            BasicKind::Error,
                            "Invalid mzPAF formula fragment",
                            "The curly braces are not closed",
                            base_context.clone().add_highlight((0, range.start_index() + 1, 1)),
                        )
                    },
                ));
                Ok(range.start_index() + 2..end)
            } else {
                Err(BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF formula",
                    "A formula must have the formula defined with curly braces '{}' after the 'f'",
                    base_context.clone().add_highlight((0, range.start_index(), 1)),
                ))
            });
            // TODO: in strict mode warn about capitalisation
            let formula = handle!(single errors, MolecularFormula::pro_forma_inner::<false, false>(
                base_context,
                line,
                formula_range.clone(),
            ));

            Ok((
                (
                    range.add_start(3 + formula_range.len()),
                    IonType::Formula(formula),
                ),
                errors,
            ))
        }
        Some(b's') => {
            // SMILES
            let smiles_range = handle!(single errors, if line[range.start_index() + 1..].starts_with('{') {
                let end = handle!(single errors, end_of_enclosure(line, range.start_index() + 2, b'{', b'}').ok_or_else(
                    || {
                        BoxedError::new(
                            BasicKind::Error,
                            "Invalid mzPAF SMILES fragment",
                            "The curly braces are not closed",
                            base_context.clone().add_highlight((0, range.start_index() + 1, 1)),
                        )
                    },
                ));
                Ok(range.start_index() + 2..end)
            } else {
                Err(BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF SMILES",
                    "A SMILES must have the SMILES defined with curly braces '{}' after the 's'",
                    base_context.clone().add_highlight((0, range.start_index(), 1)),
                ))
            });
            let structure = handle!(single errors, StructuralFormula::from_smiles_inner(base_context, line, smiles_range.clone()));
            if structure.atoms.iter().any(|(_, _, c)| c.value != 0) {
                handle!(fail errors, BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF SMILES",
                    "The SMILES string is charged",
                    base_context.clone().add_highlight((0, smiles_range)),
                ));
            }
            let composition = handle!(single errors, structure.composition().ok_or_else(|| {
                BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF SMILES",
                    "There are invalid isotopes in this SMILES string",
                    base_context.clone().add_highlight((0, smiles_range.clone())),
                )
            }));
            Ok((
                (
                    range.add_start(3 + smiles_range.len()),
                    IonType::Formula(composition),
                ),
                errors,
            ))
        }
        Some(_) => {
            errors.push(BoxedError::new(
                BasicKind::Error,
                "Invalid ion",
                "An ion cannot start with this character",
                base_context.clone().add_highlight((0, range.start, 1)),
            ));
            Err(errors)
        }
        None => {
            errors.push(BoxedError::new(
                BasicKind::Error,
                "Invalid ion",
                "An ion cannot be an empty string",
                base_context.clone().add_highlight((0, range.start, 1)),
            ));
            Err(errors)
        }
    }
}

/// Parse a neutral loss from the string.
/// # Errors
/// If the a neutral loss is detected but is invalid.
pub(in crate::fragment) fn parse_neutral_loss<'a, const STRICT: bool, const NIGHTLY: bool>(
    base_context: &Context<'a>,
    line: &'a str,
    range: Range<usize>,
) -> ParserResult<'a, (Range<usize>, Vec<(NeutralLoss, Option<String>)>), BasicKind> {
    let mut offset = 0;
    let mut errors = Vec::new();
    let mut neutral_losses = Vec::new();
    let mut neutral_loss_substrings = Vec::new();
    while let Some(c @ (b'-' | b'+')) = line.as_bytes().get(range.start_index() + offset).copied() {
        let mut amount = 1;
        let num_offset =
        // Parse leading number to detect how many times this loss occured
        if let Some(num) = next_number::<false, false, u16>(line, range.add_start(1 + offset)) {
            amount = handle!(single errors, num.2.map_err(|err| {
                BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF neutral loss leading amount",
                    format!(
                        "The neutral loss amount number {}",
                        explain_number_error(&err)
                    ),
                    base_context.clone().add_highlight((
                        0,
                        range.start_index() + 1 + offset,
                        range.start_index() + 1 + offset + num.0,
                    )),
                )
            }));
            if STRICT && amount == 1 {
                errors.push(BoxedError::new(
                    BasicKind::Warning,
                    "Invalid mzPAF neutral loss leading amount",
                    "If the amount is 1 it should be left out",
                    base_context.clone().add_highlight((
                        0,
                        range.start_index() + 1 + offset,
                        range.start_index() + 1 + offset + num.0,
                    )),
                ));
            }
            offset += num.0;
            num.0
        } else {
            0
        };

        if line[range.start_index() + 1 + offset..].starts_with('i')
            || line[range.start_index() + 1 + offset..].starts_with("[M+")
        {
            return Ok((
                (range.add_start(offset - num_offset), neutral_losses),
                errors,
            ));
        }

        let first = range.start_index() + 1 + offset;

        // Detecting the end of a neutral loss is actually kinda hairy.
        // Greedily consume all alphanumeric characters, and anything enclosed in square brackets
        // [], as this could be isotopes or names, but do not consume `[M` as this indicates the
        // start of the charge carriers.
        let mut stack = 0;
        let last = handle!(single errors, line[first..]
        .char_indices()
        .take_while(|(i, c)| if *c == '[' {
            if line.as_bytes().get(first+i+1).copied() == Some(b'M') {
                false
            } else {
                stack += 1;
                true
            }
        } else if *c == ']' {
            if stack == 0 {
                errors.push(BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF neutral loss",
                    "There is one closing bracket too many",
                    base_context.clone().add_highlight((
                        0,
                        first + i,
                        1,
                    )),
                ));
            } else {
                stack -= 1;
            }
            true
        } else {
            stack > 0 || c.is_ascii_alphanumeric()
        })
        .last()
        .ok_or_else(|| {
            BoxedError::new(
                BasicKind::Error,
                "Invalid mzPAF",
                "Empty neutral loss", // TODO: this is allowed in case of a cross-linker
                base_context.clone().add_highlight((0, first..)),
            )
        }));
        let mut last = last.0 + last.1.len_utf8();
        offset += 1 + last;
        if stack > 0 {
            errors.push(BoxedError::new(
                BasicKind::Error,
                "Invalid mzPAF neutral loss",
                "Not all opening brackets are closed",
                base_context.clone().add_highlight((0, first, first + last)),
            ));
        }
        if line[first..first + last].ends_with("[M") {
            last -= 2; // Detect any adduct types which might otherwise sneak in
        }
        if line[first..first + last].starts_with('[')
            && line[first..first + last].ends_with(']')
            && let Some(formula) = MZPAF_NAMED_MOLECULES.iter().find_map(|n| {
                (n.0.eq_ignore_ascii_case(&line[first + 1..first + last - 1]))
                    .then_some(n.1.clone())
            })
        {
            neutral_losses.push((
                match c {
                    b'+' => NeutralLoss::Gain(amount, formula),
                    b'-' => NeutralLoss::Loss(amount, formula),
                    _ => unreachable!(),
                },
                None,
            ));
            if STRICT {
                neutral_loss_substrings.push(&line[first..first + last]);
            }
        } else {
            let formula = handle!(single errors, MolecularFormula::pro_forma_inner::<false, false>(
                base_context,
                line,
                first..first + last,
            ));
            if STRICT {
                for (well_known_molecule, canonical_form) in &*MZPAF_CANONICAL_LOSSES {
                    if formula == *well_known_molecule
                        && &line[first..first + last] != *canonical_form
                    {
                        errors.push(BoxedError::new(
                                BasicKind::Warning,
                                "mzPAF neutral loss non canonical formula",
                                format!("This well known neutral loss/gain should be written in the canonical form: '{canonical_form}'"),
                                base_context.clone().add_highlight((0, first - 1..first + last)),
                            ));
                    }
                }
            }
            let name = if NIGHTLY && line.as_bytes().get(first + last).copied() == Some(b'#') {
                let start_of_name = first + last + 1;
                match line[start_of_name..]
                    .char_indices()
                    .take_while(|(_, c)| c.is_ascii_alphanumeric())
                    .last()
                {
                    Some(end_of_name) => {
                        let len_name = end_of_name.0 + end_of_name.1.len_utf8();
                        offset += 1 + len_name;
                        Some(line[start_of_name..start_of_name + len_name].to_string())
                    }
                    None => {
                        errors.push(BoxedError::new(
                            BasicKind::Error,
                            "Invalid mzPAF",
                            "Empty cross-link name",
                            base_context.clone().add_highlight((0, start_of_name..)),
                        ));
                        None
                    }
                }
            } else {
                None
            };

            neutral_losses.push((
                match c {
                    b'+' => NeutralLoss::Gain(amount, formula),
                    b'-' => NeutralLoss::Loss(amount, formula),
                    _ => unreachable!(),
                },
                name,
            ));
            if STRICT {
                neutral_loss_substrings.push(&line[first..first + last]);
            }
        }
    }
    if STRICT {
        // Check sorting
        if !neutral_loss_substrings.is_sorted() {
            errors.push(BoxedError::new(
                BasicKind::Warning,
                "mzPAF neutral losses not sorted",
                "The neutral losses/gains should be sorted alphabetically",
                base_context.clone().add_highlight((
                    0,
                    range.start_index(),
                    range.start_index() + offset,
                )),
            ));
        }
        let def = MolecularFormula::default();
        if neutral_losses
            .iter()
            .map(|(l, _)| match l {
                NeutralLoss::Gain(_, f) | NeutralLoss::Loss(_, f) => f,
                NeutralLoss::SideChainLoss(..) => &def,
            })
            .unique()
            .count()
            != neutral_losses.len()
        {
            errors.push(BoxedError::new(
                BasicKind::Warning,
                "mzPAF neutral losses not combined",
                "Neutral losses/gains with the same formula should be combined into a single definition using the amount specifier",
                base_context.clone().add_highlight((
                    0,
                    range.start_index(),
                    range.start_index() + offset,
                )),
            ));
        }
    }
    Ok(((range.add_start(offset), neutral_losses), errors))
}

/// The parsed isotopes. First the left range, then all found isotopes as the multiplier and isotope
/// type.
type Isotopes = (Range<usize>, Vec<(i32, Isotope)>);

/// Parse isotopes definition from the string.
/// # Errors
/// If the detected isotopes are detected but invalid.
fn parse_isotopes<'a, const STRICT: bool>(
    base_context: &Context<'a>,
    line: &str,
    range: Range<usize>,
) -> ParserResult<'a, Isotopes, BasicKind> {
    let mut offset = 0;
    let mut isotopes = Vec::new();
    let mut errors = Vec::new();
    while let Some(c @ (b'-' | b'+')) = line.as_bytes().get(range.start_index() + offset).copied() {
        offset += 1;
        let mut amount = 1;
        // Parse leading number to detect how many times this isotope occurred
        if let Some(num) = next_number::<false, false, u16>(line, range.add_start(offset)) {
            amount = i32::from(handle!(single errors, num.2.map_err(|err| {
                BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF isotope leading amount",
                    format!("The isotope amount number {}", explain_number_error(&err)),
                    base_context
                        .clone()
                        .add_highlight((0, range.start_index() + offset, num.0)),
                )
            })));
            if STRICT && amount == 1 {
                combine_error(
                    &mut errors,
                    BoxedError::new(
                        BasicKind::Warning,
                        "Invalid mzPAF isotope leading amount",
                        "An amount of 1 should not be written out but elided",
                        base_context.clone().add_highlight((
                            0,
                            range.start_index() + offset,
                            num.0,
                        )),
                    ),
                );
            }
            offset += num.0;
        }
        if c == b'-' {
            amount *= -1;
        }

        // Check if i
        if line.as_bytes().get(range.start_index() + offset).copied() != Some(b'i') {
            combine_error(
                &mut errors,
                BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF isotope",
                    "An isotope should be indicated with a lowercase 'i', eg '+i', '+5i', '+2iA', '+i13C'",
                    base_context.clone().add_highlight((0, range.start_index() + offset, 1)),
                ),
            );
            return Err(errors);
        }
        offset += 1;

        // Check if a specific isotope
        if let Some(num) = next_number::<false, false, NonZeroU16>(line, range.add_start(offset)) {
            let nucleon = NonZeroU16::from(handle!(single errors, num.2.map_err(|err| {
                BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF isotope nucleon number",
                    format!("The nucleon number {}", explain_number_error(&err)),
                    base_context
                        .clone()
                        .add_highlight((0, range.start_index() + offset, num.0)),
                )
            })));
            offset += num.0;

            let mut element = None;
            for (code, el) in ELEMENT_PARSE_LIST {
                if line[range.start + offset..].starts_with(code) {
                    element = Some(*el);
                    offset += code.len();
                    break;
                }
            }
            let element = handle!(single errors, element.ok_or_else(|| {
                BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF isotope element",
                    "No recognised element symbol was found",
                    base_context.clone().add_highlight((0, range.start_index() + offset, 1)),
                )
            }));
            if !element.is_valid(Some(nucleon)) {
                let ln = element.symbol().len();
                combine_error(
                    &mut errors,
                    BoxedError::new(
                        BasicKind::Error,
                        "Invalid mzPAF isotope",
                        format!(
                            "The nucleon number {nucleon} does not have a defined mass for {element}",
                        ),
                        base_context.clone().add_highlight((
                            0,
                            range.start_index() + offset - ln,
                            ln,
                        )),
                    ),
                );
                return Err(errors);
            }
            isotopes.push((amount, Isotope::Specific(element, nucleon)));
        } else {
            // A or nothing
            if line.as_bytes().get(range.start_index() + offset).copied() == Some(b'A') {
                offset += 1;
                isotopes.push((amount, Isotope::Average));
            } else {
                isotopes.push((amount, Isotope::General));
            }
        }
    }
    Ok(((range.add_start(offset), isotopes), errors))
}

/// Parse adduct types from the string.
/// # Errors
/// If and adduct type is detected but is invalid.
fn parse_adduct_type<'a, const STRICT: bool>(
    base_context: &Context<'a>,
    line: &'a str,
    range: Range<usize>,
) -> ParserResult<'a, (Range<usize>, Option<Vec<(isize, MolecularFormula)>>), BasicKind> {
    let mut errors = Vec::new();
    if line.as_bytes().get(range.start_index()).copied() == Some(b'[') {
        let closing = handle!(single errors, end_of_enclosure(line, range.start_index() + 1, b'[', b']').ok_or_else(|| {
            BoxedError::new(
                BasicKind::Error,
                "Invalid mzPAF adduct type",
                "No closing bracket found for opening bracket of adduct type",
                base_context.clone().add_highlight((0, range.start_index(), 1)),
            )
        })); // Excluding the ']' closing bracket
        if line.as_bytes().get(range.start_index() + 1).copied() != Some(b'M') {
            combine_error(
                &mut errors,
                BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF adduct type",
                    "The adduct type should start with 'M', as in '[M+nA]'",
                    base_context.clone().add_highlight((0, range.start_index() + 1, 1)),
                ),
            );
            return Err(errors);
        }
        let mut carriers = Vec::new();
        let mut carrier_substrings = Vec::new();
        let mut offset = 2; // '[M'
        while let Some(c @ (b'-' | b'+')) =
            line.as_bytes().get(range.start_index() + offset).copied()
        {
            let carrier_start = range.start_index() + offset;
            offset += 1; // The sign
            if range.start_index() + offset >= closing {
                return Ok(((range.add_start(offset + 2), Some(carriers)), errors));
            }
            let mut amount = 1;
            // Parse leading number to detect how many times this adduct occurred
            if let Some(num) = next_number::<false, false, u16>(line, range.add_start(offset)) {
                amount = i32::from(handle!(single errors, num.2.map_err(|err| {
                    BoxedError::new(
                        BasicKind::Error,
                        "Invalid mzPAF adduct leading amount",
                        format!("The adduct amount number {}", explain_number_error(&err)),
                        base_context.clone().add_highlight((
                            0,
                            range.start_index() + offset,
                            range.start_index() + offset + num.0,
                        )),
                    )
                })));
                if STRICT && amount == 1 {
                    combine_error(
                        &mut errors,
                        BoxedError::new(
                            BasicKind::Warning,
                            "Invalid mzPAF adduct leading amount",
                            "A leading amount of 1 should be elided",
                            base_context.clone().add_highlight((
                                0,
                                range.start_index() + offset,
                                range.start_index() + offset + num.0,
                            )),
                        ),
                    );
                }
                offset += num.0;
            }
            if c == b'-' {
                amount *= -1;
            }

            let first = range.start_index() + offset;
            let last = line[first..]
                .char_indices()
                .take_while(|(_, c)| c.is_ascii_alphanumeric() || *c == '[' || *c == ']')
                .last()
                .map_or(0, |last| last.0 + last.1.len_utf8())
                .min(closing - first); // Prevent the closing bracket from being used in an isotope
            let formula = handle!(single errors, MolecularFormula::pro_forma_inner::<false, false>(
                base_context,
                line,
                first..first + last,
            ));
            carriers.push((amount as isize, formula));
            if STRICT {
                carrier_substrings.push(&line[carrier_start..first + last]);
            }
            offset += last;
        }
        if line.as_bytes().get(range.start_index() + offset).copied() != Some(b']') {
            combine_error(
                &mut errors,
                BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF adduct type",
                    "The adduct type should be closed with ']'",
                    base_context.clone().add_highlight((0, range.start_index() + offset, 1)),
                ),
            );
            return Err(errors);
        }
        if STRICT && !carrier_substrings.is_sorted() {
            errors.push(BoxedError::new(
                BasicKind::Warning,
                "mzPAF charge carriers not sorted",
                "The charge carriers should be sorted alphabetically",
                base_context.clone().add_highlight((
                    0,
                    range.start_index(),
                    range.start_index() + offset + 1,
                )),
            ));
        }
        Ok(((range.add_start(offset + 1), Some(carriers)), errors))
    } else {
        Ok(((range, None), errors))
    }
}

/// Parse mzPAF charge, eg `^2` `^-1`
/// # Errors
/// If there is no number after the caret, or if the number is invalid (outside of range and the
/// like).
fn parse_charge<'a, const STRICT: bool>(
    base_context: &Context<'a>,
    line: &'a str,
    range: Range<usize>,
) -> ParserResult<'a, (Range<usize>, Charge), BasicKind> {
    if line.as_bytes().get(range.start_index()).copied() == Some(b'^') {
        let mut errors = Vec::new();
        let charge = handle!(single errors,
        next_number::<true, false, isize>(line, range.add_start(1_usize)).ok_or_else(|| {
            BoxedError::new(
                BasicKind::Error,
                "Invalid mzPAF charge",
                "The number after the charge symbol should be present, eg '^2'.",
                base_context.clone().add_highlight((0, range.start_index(), 1)),
            )
        }));
        let charge_amount = handle!( single errors, charge.2.map_err(|err| {
            BoxedError::new(
                BasicKind::Error,
                "Invalid mzPAF charge",
                format!("The charge number {}", explain_number_error(&err)),
                base_context.clone().add_highlight((0, range.start_index() + 1, charge.0)),
            )
        }));
        if STRICT {
            if charge_amount == 0 {
                combine_error(
                    &mut errors,
                    BoxedError::new(
                        BasicKind::Warning,
                        "Invalid mzPAF charge state",
                        "A charge of 0 is not allowed",
                        base_context.clone().add_highlight((0, range.start_index() + 1, charge.0)),
                    ),
                );
            } else if charge_amount == 1 {
                combine_error(
                    &mut errors,
                    BoxedError::new(
                        BasicKind::Warning,
                        "Invalid mzPAF charge state",
                        "A charge of 1 should not be written out",
                        base_context.clone().add_highlight((0, range.start_index() + 1, charge.0)),
                    ),
                );
            }
        }
        Ok((
            (
                range.add_start(charge.0 + 1),
                Charge::new::<e>(if charge.1 { 1 } else { -1 } * charge_amount),
            ),
            errors,
        ))
    } else {
        Ok(((range, Charge::new::<e>(1)), Vec::new()))
    }
}

/// Parsed deviation, the left range and the deviation if present.
type Deviation = (Range<usize>, Option<Tolerance<OrderedMassOverCharge>>);

/// Parse a mzPAF deviation, either a ppm or m/z deviation.
/// # Errors
/// When the deviation is not '<number>' or '<number>ppm'.
fn parse_deviation<'a>(
    base_context: &Context<'a>,
    line: &'a str,
    range: Range<usize>,
) -> Result<Deviation, BoxedError<'a, BasicKind>> {
    if line.as_bytes().get(range.start_index()).copied() == Some(b'/') {
        let number =
            next_number::<true, true, f64>(line, range.add_start(1_usize)).ok_or_else(|| {
                BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF deviation",
                    "A deviation should be a number",
                    base_context.clone().add_highlight((0, range.start..=range.start + 1)),
                )
            })?;
        let deviation = number.2.map_err(|err| {
            BoxedError::new(
                BasicKind::Error,
                "Invalid mzPAF deviation",
                format!("The deviation number {err}"),
                base_context
                    .clone()
                    .add_highlight((0, range.start + 1..range.start + 1 + number.0)),
            )
        })?;
        if line[range.start_index() + 1 + number.0..].starts_with("ppm") {
            Ok((
                range.add_start(1 + number.0 + 3),
                Some(Tolerance::new_ppm(deviation)),
            ))
        } else {
            Ok((
                range.add_start(1 + number.0),
                Some(Tolerance::new_absolute(MassOverCharge::new::<thomson>(
                    deviation,
                ))),
            ))
        }
    } else {
        Ok((range, None))
    }
}

/// Parse a mzPAF confidence.
/// # Errors
/// When the deviation is not '*<number>'.
fn parse_confidence<'a>(
    base_context: &Context<'a>,
    line: &'a str,
    range: Range<usize>,
) -> Result<(Range<usize>, Option<f64>), BoxedError<'a, BasicKind>> {
    // TODO: the range is in characters
    if line.chars().nth(range.start_index()) == Some('*') {
        let number =
            next_number::<true, true, f64>(line, range.add_start(1_usize)).ok_or_else(|| {
                BoxedError::new(
                    BasicKind::Error,
                    "Invalid mzPAF confidence",
                    "A confidence should be a number",
                    base_context.clone().add_highlight((0, range.start..=range.start + 1)),
                )
            })?;
        let confidence = number.2.map_err(|err| {
            BoxedError::new(
                BasicKind::Error,
                "Invalid mzPAF confidence",
                format!("The confidence number {err}"),
                base_context
                    .clone()
                    .add_highlight((0, range.start + 1..range.start + 1 + number.0)),
            )
        })?;
        Ok((range.add_start(number.0 + 1), Some(confidence)))
    } else {
        Ok((range, None))
    }
}

static MZPAF_NAMED_MOLECULES: LazyLock<Vec<(&str, MolecularFormula)>> = LazyLock::new(|| {
    vec![
        ("Hex", molecular_formula!(C 6 H 10 O 5)),
        ("HexNAc", molecular_formula!(C 8 H 13 N 1 O 5)),
        ("dHex", molecular_formula!(C 6 H 10 O 4)),
        ("NeuAc", molecular_formula!(C 11 H 17 N 1 O 8)),
        ("NeuGc", molecular_formula!(C 11 H 17 N 1 O 9)),
        ("TMT126", molecular_formula!(C 8 N 1 H 15)),
        ("TMT127N", molecular_formula!(C 8 [15 N 1] H 15)),
        ("TMT127C", molecular_formula!(C 7 [13 C 1] N 1 H 15)),
        ("TMT128N", molecular_formula!(C 7 [13 C 1] [15 N 1] H 15)),
        ("TMT128C", molecular_formula!(C 6 [13 C 2] N 1 H 15)),
        ("TMT129N", molecular_formula!(C 6 [13 C 2] [15 N 1] H 15)),
        ("TMT129C", molecular_formula!(C 5 [13 C 3] N 1 H 15)),
        ("TMT130N", molecular_formula!(C 5 [13 C 3] [15 N 1] H 15)),
        ("TMT130C", molecular_formula!(C 4 [13 C 4] N 1 H 15)),
        ("TMT131N", molecular_formula!(C 4 [13 C 4] [15 N 1] H 15)),
        ("TMT131C", molecular_formula!(C 3 [13 C 5] N 1 H 15)),
        ("TMT132N", molecular_formula!(C 3 [13 C 5] [15 N 1] H 15)),
        ("TMT132C", molecular_formula!(C 2 [13 C 6] N 1 H 15)),
        ("TMT133N", molecular_formula!(C 2 [13 C 6] [15 N 1] H 15)),
        ("TMT133C", molecular_formula!(C 1 [13 C 7] N 1 H 15)),
        ("TMT134N", molecular_formula!(C 1 [13 C 7] [15 N 1] H 15)),
        ("TMT134C", molecular_formula!([13 C 8] N 1 H 15)),
        ("TMT135N", molecular_formula!([13 C 8] [15 N 1] H 15)),
        ("TMTzero", molecular_formula!(C 12 H 20 N 2 O 2)),
        ("TMTpro_zero", molecular_formula!(C 15 H 25 N 3 O 3)),
        ("TMT2plex", molecular_formula!(C 11 [13 C 1] H 20 N 2 O 2)),
        (
            "TMT6plex",
            molecular_formula!(C 8 [13 C 4] H 20 N 1 [15 N 1] O 2),
        ),
        (
            "TMTpro",
            molecular_formula!(C 8 [13 C 7] H 25 [15 N 2] N 1 O 3),
        ),
        ("iTRAQ113", molecular_formula!(C 6 N 2 H 12)),
        ("iTRAQ114", molecular_formula!(C 5 [13 C 1] N 2 H 12)),
        (
            "iTRAQ115",
            molecular_formula!(C 5 [13 C 1] N 1[15 N 1] H 12),
        ),
        (
            "iTRAQ116",
            molecular_formula!(C 4 [13 C 2] N 1[15 N 1] H 12),
        ),
        (
            "iTRAQ117",
            molecular_formula!(C 3 [13 C 3] N 1[15 N 1] H 12),
        ),
        ("iTRAQ118", molecular_formula!(C 3 [13 C 3] [15 N 2] H 12)),
        ("iTRAQ119", molecular_formula!(C 2 [13 C 4] [15 N 2] H 12)),
        ("iTRAQ121", molecular_formula!([13 C 6] [15 N 2] H 12)),
        (
            "iTRAQ4plex",
            molecular_formula!(C 4 [13 C 3] H 12 N 1 [15 N 1] O 1),
        ),
        (
            "iTRAQ8plex",
            molecular_formula!(C 7 [13 C 7] H 24 N 3 [15 N 1] O 3),
        ),
        ("TMT126-ETD", molecular_formula!(C 7 N 1 H 15)),
        ("TMT127N-ETD", molecular_formula!(C 7 [15 N 1] H 15)),
        ("TMT127C-ETD", molecular_formula!(C 7 N 1 H 15)),
        ("TMT128N-ETD", molecular_formula!(C 7 [15 N 1] H 15)),
        ("TMT128C-ETD", molecular_formula!(C 5 [13 C 2] N 1 H 15)),
        (
            "TMT129N-ETD",
            molecular_formula!(C 5 [13 C 2] [15 N 1] H 15),
        ),
        ("TMT129C-ETD", molecular_formula!(C 5 [13 C 2] N 1 H 15)),
        (
            "TMT130N-ETD",
            molecular_formula!(C 5 [13 C 2] [15 N 1] H 15),
        ),
        ("TMT130C-ETD", molecular_formula!(C 3 [13 C 4] N 1 H 15)),
        (
            "TMT131N-ETD",
            molecular_formula!(C 3 [13 C 4] [15 N 1] H 15),
        ),
        ("TMT131C-ETD", molecular_formula!(C 3 [13 C 4] N 1 H 15)),
        ("sidechain_A", molecular_formula!(C 1 H 3)),
        ("sidechain_C", molecular_formula!(C 1 H 3 S 1)),
        ("sidechain_D", molecular_formula!(C 2 H 2 O 2)),
        ("sidechain_E", molecular_formula!(C 3 H 4 O 2)),
        ("sidechain_F", molecular_formula!(C 7 H 7)),
        ("sidechain_G", molecular_formula!(H 1)),
        ("sidechain_H", molecular_formula!(C 4 H 5 N 2)),
        ("sidechain_I", molecular_formula!(C 4 H 9)),
        ("sidechain_J", molecular_formula!(C 4 H 9)),
        ("sidechain_K", molecular_formula!(C 4 H 10 N 1)),
        ("sidechain_L", molecular_formula!(C 4 H 9)),
        ("sidechain_M", molecular_formula!(C 3 H 7 S 1)),
        ("sidechain_N", molecular_formula!(C 2 H 4 N 1 O 1)),
        ("sidechain_O", molecular_formula!(C 9 H 17 N 2 O 1)),
        ("sidechain_Q", molecular_formula!(C 3 H 6 N 1 O 1)),
        ("sidechain_R", molecular_formula!(C 4 H 10 N 3)),
        ("sidechain_S", molecular_formula!(C 1 H 3 O 1)),
        ("sidechain_T", molecular_formula!(C 2 H 5 O 1)),
        ("sidechain_U", molecular_formula!(C 1 H 3 Se 1)),
        ("sidechain_V", molecular_formula!(C 3 H 7)),
        ("sidechain_W", molecular_formula!(C 9 H 8 N 1)),
        ("sidechain_Y", molecular_formula!(C 7 H 7 O 1)),
        ("Cytosine", molecular_formula!(C 4 H 5 N 3 O 1)),
        ("Adenine", molecular_formula!(C 5 H 5 N 5)),
        ("Guanine", molecular_formula!(C 5 H 5 N 5 O 1)),
        ("Uracil", molecular_formula!(C 4 H 4 N 2 O 2)),
        ("Thymine", molecular_formula!(C 5 H 6 N 2 O 2)),
    ]
});

#[test]
#[allow(clippy::missing_panics_doc)]
fn neutral_loss() {
    assert_eq!(
        parse_neutral_loss::<false, false>(&Context::default(), "-H2O", 0..4),
        Ok((
            (4..4, vec![(
                NeutralLoss::Loss(1, molecular_formula!(H 2 O 1)),
                None
            )]),
            Vec::new()
        ))
    );
    assert_eq!(
        parse_neutral_loss::<false, false>(&Context::default(), "+H2O", 0..4),
        Ok((
            (4..4, vec![(
                NeutralLoss::Gain(1, molecular_formula!(H 2 O 1)),
                None
            )]),
            Vec::new()
        ))
    );
    assert_eq!(
        parse_neutral_loss::<false, false>(&Context::default(), "+NH3", 0..4),
        Ok((
            (4..4, vec![(
                NeutralLoss::Gain(1, molecular_formula!(N 1 H 3)),
                None
            )]),
            Vec::new()
        ))
    );
    assert_eq!(
        parse_neutral_loss::<false, false>(&Context::default(), "/-0.0008", 0..8),
        Ok(((0..8, vec![]), Vec::new()))
    );
}

#[test]
#[allow(clippy::missing_panics_doc)]
fn parse_correctly() {
    let ontologies = Ontologies::empty();
    let pep = [(
        NonZeroU32::new(1).unwrap(),
        AnalyteTarget::PeptidoformIon(
            mzcore::sequence::PeptidoformIon::pro_forma("AAAAAAAAAA", &ontologies)
                .unwrap()
                .0,
        ),
    )];
    let a = "y8^2/-0.0017";
    let ((_, parse_a), _) =
        parse_annotation::<false, false>(&Context::default(), a, 0..a.len(), &ontologies, 1)
            .unwrap();
    assert!(!parse_a.auxiliary);
    assert_eq!(parse_a.analyte_number, 1);
    assert_eq!(
        parse_a.ion,
        IonType::MainSeries(b'y', SatelliteLabel::None, 8, None, 0)
    );
    assert_eq!(parse_a.neutral_losses, Vec::new());
    assert_eq!(parse_a.isotopes, Vec::new());
    assert_eq!(parse_a.charge, MolecularCharge::proton(Charge::new::<e>(2)));
    assert_eq!(
        parse_a.deviation,
        Some(Tolerance::Absolute(
            MassOverCharge::new::<thomson>(-0.0017).into()
        )),
    );
    assert_eq!(parse_a.confidence, None);
    let frag_a = parse_a.into_fragment(&pep, &Context::default()).unwrap();
    assert_eq!(
        frag_a.ion.position(),
        Some(&PeptidePosition::c(SequencePosition::Index(2, 10), 10))
    );

    let b = "y8+i^2/0.0002";
    let ((_, parse_b), _) =
        parse_annotation::<false, false>(&Context::default(), b, 0..b.len(), &ontologies, 1)
            .unwrap();
    assert!(!parse_b.auxiliary);
    assert_eq!(parse_b.analyte_number, 1);
    assert_eq!(
        parse_b.ion,
        IonType::MainSeries(b'y', SatelliteLabel::None, 8, None, 0)
    );
    assert_eq!(parse_b.neutral_losses, Vec::new());
    assert_eq!(parse_b.isotopes, vec![(1, Isotope::General)]);
    assert_eq!(parse_b.charge, MolecularCharge::proton(Charge::new::<e>(2)));
    assert_eq!(
        parse_b.deviation,
        Some(Tolerance::Absolute(
            MassOverCharge::new::<thomson>(0.0002).into()
        )),
    );
    assert_eq!(parse_b.confidence, None);
}
