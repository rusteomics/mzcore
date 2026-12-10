//! This module collects other mass-based adjacent alignment algorithms that have been proposed in
//! literature.

use std::collections::HashMap;

use mzcore::{
    chemistry::{AmbiguousMolecule, Molecule, OutputMonoIsotopic},
    glycan::FullGlycan,
    quantities::{Multi, Tolerance, WithinTolerance},
    sequence::{
        AminoAcid, Linear, Modification, Peptidoform, PlacementRule, SequenceElement,
        SimpleModification,
    },
    system::f64::Mass,
};
use serde::{Deserialize, Serialize};

/// The number of amino acids that two sequences have in common calculated from the N-term.
///
/// This algorithm calculates the amino acids that sequence B has in common with sequence A[^1][^2].
/// The amino acid accuracy is the number of amino acids that have a prefix mass within the given
/// tolerance (the commonly used value is 0.5 Da) and match an amino acid in the reference sequence
/// within the second tolerance (commonly 0.1 Da). This metric has been widely used in training and
/// benchmarking _de novo_ peptide sequencers. Two main metrics can be calculated based on this
/// number, the homology and the accuracy[^3]. The homology is the number of common amino acids
/// divided by the number of amino acids in sequence A, said otherwise how many of the predicted
/// amino acids are correct. The accuracy is the number of common amino acids divided by the number
/// of amino acids in sequence B, said otherwise how many of the predicted amino acids are accurate.
///
/// ```rust
/// use mzcore::{
///     ontology::STATIC_ONTOLOGIES,
///     prelude::*,
///     quantities::Tolerance,
///     system::{Mass, dalton},
/// };
/// let seq = |s: &str| {
///     Peptidoform::pro_forma(s, &STATIC_ONTOLOGIES)
///         .unwrap()
///         .0
///         .into_linear()
///         .unwrap()
/// };
/// let seq_a = seq("WGGDGFYAMDY");
/// let seq_b = seq("WNDGM[Oxidation]YMADY");
/// let common = mzalign::alternatives::common_amino_acids_n_terminal(
///     &seq_a,
///     &seq_b,
///     Tolerance::new_absolute(Mass::new::<dalton>(0.5)),
///     Tolerance::new_absolute(Mass::new::<dalton>(0.1)),
/// );
/// let homology = common as f64 / seq_a.len() as f64;
/// let accuracy = common as f64 / seq_b.len() as f64;
/// # dbg!((homology, accuracy));
/// assert!((homology - 0.63636363).abs() < 1e-6);
/// assert!((accuracy - 0.7).abs() < 1e-6);
/// ```
///
/// Because mzcore allows full ProForma peptidoforms the logic has to be a bit more complex. An
/// amino acid matches if the mass of the entire sequence element matches (so including
/// modifications). Terminal modifications are counted as part of the respective amino acids. If
/// there are multiple possible masses for a sequence position it counts as common if at least one
/// match, so `B` would match with `D` and `N` and `[Oxidation]?M` matches with `M` and `F` (if
/// modification of unknown position is placed on multiple locations of course). All masses are
/// calculated as monoisotopic masses.
///
/// [^1]: Xu, C.; Ma, B. COMPLEXITY AND SCORING FUNCTION OF MS/MS PEPTIDE _DE NOVO_ SEQUENCING. In
/// Computational Systems Bioinformatics; PUBLISHED BY IMPERIAL COLLEGE PRESS AND DISTRIBUTED BY
/// WORLD SCIENTIFIC PUBLISHING CO.: Stanford CA, 2006; pp 361–369.
/// [DOI: 10.1142/9781860947575_0043](https://doi.org/10.1142/9781860947575_0043)
/// [^2]: Tran, N. H.; Zhang, X.; Xin, L.; Shan, B.; Li, M. _De Novo_ Peptide Sequencing by Deep
/// Learning. Proceedings of the National Academy of Sciences 2017, 114 (31), 8247–8252.
/// [DOI: 10.1073/pnas.1705691114](https://doi.org/10.1073/pnas.1705691114)
/// [^3]: Pitzer, E.; Masselot, A.; Colinge, J. Assessing Peptide _de Novo_ Sequencing Algorithms
/// Performance on Large and Diverse Data Sets. Proteomics 2007, 7 (17), 3051–3054.
/// [DOI: 10.1002/pmic.200700224](https://doi.org/10.1002/pmic.200700224)
pub fn common_amino_acids_n_terminal(
    seq_a: impl AsRef<Peptidoform<Linear>>,
    seq_b: impl AsRef<Peptidoform<Linear>>,
    prefix_tolerance: Tolerance<Mass>,
    amino_acid_tolerance: Tolerance<Mass>,
) -> u16 {
    let options_a = calculate_masses(seq_a.as_ref());
    let options_b = calculate_masses(seq_b.as_ref());
    let mut common = 0;
    for (prefix_b, seq_b) in options_b {
        if options_a.iter().any(|(prefix_a, seq_a)| {
            prefix_tolerance.within(prefix_a, &prefix_b)
                && amino_acid_tolerance.within(seq_a, &seq_b)
        }) {
            common += 1;
        }
    }
    common
}

fn calculate_masses(p: &Peptidoform<Linear>) -> Vec<(Multi<Mass>, Multi<Mass>)> {
    p.sequence()
        .iter()
        .enumerate()
        .map(|(i, aa)| {
            let prefix_masses = p
                .all_masses::<OutputMonoIsotopic>(
                    ..i,
                    ..i,
                    &(Multi::default(), HashMap::new()),
                    &[Peptidoform::default()],
                    &[0],
                    &mut Vec::new(),
                    false,
                    0,
                    0,
                    &FullGlycan {},
                )
                .0;

            let mut masses = aa.calculate_masses::<OutputMonoIsotopic>();
            if i == 0 {
                masses *= p
                    .get_n_term_mass::<OutputMonoIsotopic>(
                        &[Peptidoform::default()],
                        &[0],
                        &mut Vec::new(),
                        false,
                        0,
                        0,
                        &FullGlycan {},
                    )
                    .0;
            }
            if i == p.len() - 1 {
                masses *= p
                    .get_c_term_mass::<OutputMonoIsotopic>(
                        &[Peptidoform::default()],
                        &[0],
                        &mut Vec::new(),
                        false,
                        0,
                        0,
                        &FullGlycan {},
                    )
                    .0;
            }
            (
                prefix_masses.iter().map(mzcore::chemistry::MassOutput::mass).collect(),
                masses.iter().map(mzcore::chemistry::MassOutput::mass).collect(),
            )
        })
        .collect()
}

/// The number of amino acids that two sequences have in common from both termini.
///
/// This algorithm calculates the amino acids that sequence B has in common with sequence A.
/// The amino acid accuracy is the number of amino acids that have a prefix mass or suffix mass
/// within the given tolerance (the commonly used value is 0.5 Da) and match an amino acid in the
/// reference sequence within the second tolerance (commonly 0.1 Da). This metric is a more complete
/// formulation of the [`common_amino_acids_n_terminal`] that was originally proposed by the sources
/// listed there. This more complete version has been widely used in training and benchmarking _de
/// novo_ peptide sequencers. Two main metrics can be calculated based on this number, the homology
/// and the accuracy. The homology is the number of common amino acids divided by the number of
/// amino acids in sequence A, said otherwise how many of the predicted amino acids are correct. The
/// accuracy is the number of common amino acids divided by the number of amino acids in sequence B,
/// said otherwise how many of the predicted amino acids are accurate.
///
/// ```rust
/// use mzcore::{
///     ontology::STATIC_ONTOLOGIES,
///     prelude::*,
///     quantities::Tolerance,
///     system::{Mass, dalton},
/// };
/// let seq = |s: &str| {
///     Peptidoform::pro_forma(s, &STATIC_ONTOLOGIES)
///         .unwrap()
///         .0
///         .into_linear()
///         .unwrap()
/// };
/// let seq_a = seq("WGGDGFYAMDY");
/// let seq_b = seq("WNDGM[Oxidation]YMADY");
/// let common = mzalign::alternatives::common_amino_acids(
///     &seq_a,
///     &seq_b,
///     Tolerance::new_absolute(Mass::new::<dalton>(0.5)),
///     Tolerance::new_absolute(Mass::new::<dalton>(0.1)),
/// );
/// let homology = common as f64 / seq_a.len() as f64;
/// let accuracy = common as f64 / seq_b.len() as f64;
/// # dbg!((homology, accuracy));
/// assert!((homology - 0.63636363).abs() < 1e-6);
/// assert!((accuracy - 0.7).abs() < 1e-6);
/// ```
///
/// Because mzcore allows full ProForma peptidoforms the logic has to be a bit more complex. An
/// amino acid matches if the mass of the entire sequence element matches (so including
/// modifications). Terminal modifications are counted as part of the respective amino acids. If
/// there are multiple possible masses for a sequence position it counts as common if at least one
/// match, so `B` would match with `D` and `N` and `[Oxidation]?M` matches with `M` and `F` (if
/// modification of unknown position is placed on multiple locations of course). All masses are
/// calculated as monoisotopic masses.
pub fn common_amino_acids(
    seq_a: impl AsRef<Peptidoform<Linear>>,
    seq_b: impl AsRef<Peptidoform<Linear>>,
    prefix_tolerance: Tolerance<Mass>,
    amino_acid_tolerance: Tolerance<Mass>,
) -> u16 {
    let options_a = calculate_masses_both(seq_a.as_ref());
    let options_b = calculate_masses_both(seq_b.as_ref());
    let mut common = 0;
    for (prefix_b, seq_b, suffix_b) in options_b {
        if options_a.iter().any(|(prefix_a, seq_a, suffix_a)| {
            (prefix_tolerance.within(prefix_a, &prefix_b)
                || prefix_tolerance.within(suffix_a, &suffix_b))
                && amino_acid_tolerance.within(seq_a, &seq_b)
        }) {
            common += 1;
        }
    }
    common
}

fn calculate_masses_both(p: &Peptidoform<Linear>) -> Vec<(Multi<Mass>, Multi<Mass>, Multi<Mass>)> {
    p.sequence()
        .iter()
        .enumerate()
        .map(|(i, aa)| {
            let prefix_masses = p
                .all_masses::<OutputMonoIsotopic>(
                    ..i,
                    ..i,
                    &(Multi::default(), HashMap::new()),
                    &[Peptidoform::default()],
                    &[0],
                    &mut Vec::new(),
                    false,
                    0,
                    0,
                    &FullGlycan {},
                )
                .0;

            let suffix_masses = p
                .all_masses::<OutputMonoIsotopic>(
                    i + 1..,
                    i + 1..,
                    &(Multi::default(), HashMap::new()),
                    &[Peptidoform::default()],
                    &[0],
                    &mut Vec::new(),
                    false,
                    0,
                    0,
                    &FullGlycan {},
                )
                .0;

            let mut masses = aa.calculate_masses::<OutputMonoIsotopic>();
            if i == 0 {
                masses *= p
                    .get_n_term_mass::<OutputMonoIsotopic>(
                        &[Peptidoform::default()],
                        &[0],
                        &mut Vec::new(),
                        false,
                        0,
                        0,
                        &FullGlycan {},
                    )
                    .0;
            }
            if i == p.len() - 1 {
                masses *= p
                    .get_c_term_mass::<OutputMonoIsotopic>(
                        &[Peptidoform::default()],
                        &[0],
                        &mut Vec::new(),
                        false,
                        0,
                        0,
                        &FullGlycan {},
                    )
                    .0;
            }
            (
                prefix_masses.iter().map(mzcore::chemistry::MassOutput::mass).collect(),
                masses.iter().map(mzcore::chemistry::MassOutput::mass).collect(),
                suffix_masses.iter().map(mzcore::chemistry::MassOutput::mass).collect(),
            )
        })
        .collect()
}

/// The minimum number of edits to go from one sequence to another.
///
/// Levenshtein distance is a metric calculating the number of edits that need to be made to get
/// from sequence A to sequence B. It only considers insertions, deletions, and substitutions.
/// The caller has to define when two sequence elements are considered identical as this depends on
/// the application. For example, two sequence elements could be identical only if everything is
/// 100% identical or if the amino acid plus the modifications are the same formula or mass. The
/// arguments to the callback are possible N terminal modifications, the sequence element, and the
/// possible C terminal modifications on A, and the same for sequence B.
///
/// ```rust
/// use mzcore::{
///     ontology::STATIC_ONTOLOGIES,
///     prelude::*,
///     quantities::{Tolerance, WithinTolerance},
///     system::{Mass, dalton},
/// };
/// let seq = |s: &str| {
///     Peptidoform::pro_forma(s, &STATIC_ONTOLOGIES)
///         .unwrap()
///         .0
///         .into_linear()
///         .unwrap()
/// };
/// let seq_a = seq("WGGDGFYAMDYL");
/// let seq_b = seq("WNDGM[Oxidation]YMADYI");
/// // Get the distance with a strict identity
/// let distance = mzalign::alternatives::levenshtein(
///     &seq_a,
///     &seq_b,
///     |(na, aa, ca), (nb, ab, cb)| na == nb && aa == ab && ca == cb,
/// );
/// assert_eq!(distance, 6); // G-N, ins G, F-M[oxidation], A-M, M-A, L-I
/// // Get the distance with an identity based on the mass of the sequence element
/// let distance = mzalign::alternatives::levenshtein(
///     &seq_a,
///     &seq_b,
///     |(na, aa, ca), (nb, ab, cb)| {
///         Tolerance::new_absolute(Mass::new::<dalton>(
///             0.1,
///         ))
///         .within(
///             &(aa.monoisotopic_masses()
///                 + na.map_or_default(|f| f.monoisotopic_mass())
///                 + ca.map_or_default(|f| f.monoisotopic_mass())),
///             &(ab.monoisotopic_masses()
///                 + nb.map_or_default(|f| f.monoisotopic_mass())
///                 + cb.map_or_default(|f| f.monoisotopic_mass())),
///         )
///     },
/// );
/// assert_eq!(distance, 4);  // G-N, ins G, A-M, M-A
/// ```
pub fn levenshtein(
    seq_a: impl AsRef<Peptidoform<Linear>>,
    seq_b: impl AsRef<Peptidoform<Linear>>,
    are_identical: impl Fn(
        (
            Option<&[Modification]>,
            &SequenceElement<Linear>,
            Option<&[Modification]>,
        ),
        (
            Option<&[Modification]>,
            &SequenceElement<Linear>,
            Option<&[Modification]>,
        ),
    ) -> bool,
) -> u16 {
    let sa = seq_a.as_ref();
    let sb = seq_b.as_ref();

    // This is the easiest case
    if sa.is_empty() || sb.is_empty() {
        return sa.len().max(sb.len()) as u16;
    }

    // Set up the last two score rows from the full matrix to keep the memory size in check.
    let mut row1 = (0_u16..).take(sb.len() + 1).collect::<Vec<_>>();
    let mut row2 = vec![0_u16; sb.len() + 1];

    for (index_a, seq_a) in sa.sequence().iter().enumerate() {
        row2[0] = index_a as u16 + 1;

        // Get the correct list of terminal modifications
        let na = if index_a == 0 {
            Some(sa.get_n_term())
        } else {
            None
        };
        let ca = if index_a == sa.len() - 1 {
            Some(sa.get_c_term())
        } else {
            None
        };

        for (index_b, seq_b) in sb.sequence().iter().enumerate() {
            // Get the correct list of terminal modifications
            let nb = if index_b == 0 {
                Some(sb.get_n_term())
            } else {
                None
            };
            let cb = if index_b == sb.len() - 1 {
                Some(sb.get_c_term())
            } else {
                None
            };

            // Calculate the score of all options and keep the lowest score
            let del = row1[index_b + 1] + 1;
            let ins = row2[index_b] + 1;
            let sub = row1[index_b] + u16::from(!are_identical((na, seq_a, ca), (nb, seq_b, cb)));

            row2[index_b + 1] = del.min(ins).min(sub);
        }

        row1.clone_from_slice(&row2);
    }

    row2[sb.len()]
}

/// An edit distance that allows for common _de novo_ errors.
///
/// This calculates the relative sequence distance as described by Pevtsov _et al._ [^1]. This is an
/// extension on [`levenshtein`] that allows for local mistakes up to the given length as long as
/// the masses match within the tolerance. Note that this algorithm only handles rotation and
/// isobaric class errors if the number of amino acids in both side is the same. If any mass-based
/// mistakes of different lengths are present the resulting edit distance is higher than the actual
/// mass-based edit distance and how much higher depends on the location of the errors.
///
/// ```rust
/// use mzcore::{
///     ontology::STATIC_ONTOLOGIES,
///     prelude::*,
///     quantities::{Tolerance, WithinTolerance},
///     system::{Mass, dalton},
/// };
/// let seq = |s: &str| {
///     Peptidoform::pro_forma(s, &STATIC_ONTOLOGIES)
///         .unwrap()
///         .0
///         .into_linear()
///         .unwrap()
/// };
/// let seq_a = seq("WKDGFYAMDYL");
/// let seq_b = seq("WNDGM[Oxidation]YMADYI");
/// let (distance, relative) =
///     mzalign::alternatives::relative_sequence_distance(
///         &seq_a,
///         &seq_b,
///         2,
///         Tolerance::new_absolute(Mass::new::<dalton>(
///             0.1,
///         )),
///     );
/// assert_eq!(distance, 1); // K-N
/// assert!((relative - 1.0 / 11.0).abs() < 1e-6);
/// // It fails to handle mass-mistakes of mismatched length
/// let seq_a = seq("WGGDGFYAMDYL");
/// let seq_b = seq("WNDGM[Oxidation]YMADYI");
/// let (distance, relative) =
///     mzalign::alternatives::relative_sequence_distance(
///         &seq_a,
///         &seq_b,
///         2,
///         Tolerance::new_absolute(Mass::new::<dalton>(
///             0.1,
///         )),
///     );
/// assert_eq!(distance, 4); // Less than straight up levenshtein (6) but more then expected (0)
/// ```
///
/// [^1]: S. Pevtsov, I. Fedulova, H. Mirzaei, C. Buck, X. Zhang, Performance Evaluation of
/// Existing _De Novo_ Sequencing Algorithms, J. Proteome Res. 5 (2006) 3018–3028.
/// [DOI: 10.1021/pr060222h](https://doi.org/10.1021/pr060222h)
pub fn relative_sequence_distance(
    seq_a: impl AsRef<Peptidoform<Linear>>,
    seq_b: impl AsRef<Peptidoform<Linear>>,
    maximal_length: u16,
    mass_tolerance: Tolerance<Mass>,
) -> (u16, f64) {
    let seq_a = seq_a.as_ref();
    let seq_b = seq_b.as_ref();
    let mut sequence_distance = levenshtein(seq_a, seq_b, |a, b| a == b);
    let length = seq_a.len().min(seq_b.len()) as u16;

    for i in 1..length - maximal_length {
        let Some(sa) = seq_a.sub_peptidoform(i as usize..(i + maximal_length) as usize) else {
            continue;
        };
        let Some(sb) = seq_b.sub_peptidoform(i as usize..(i + maximal_length) as usize) else {
            continue;
        };
        let local_distance = levenshtein(&sa, &sb, |a, b| a == b);
        if local_distance > 0
            && mass_tolerance.within(&sa.monoisotopic_masses(), &sb.monoisotopic_masses())
        {
            sequence_distance -= local_distance;
        }
    }

    (
        sequence_distance,
        f64::from(sequence_distance) / seq_a.len().max(seq_b.len()) as f64,
    )
}

/// The OpenSea mass-based alignment[^1].
///
/// This alignment matches two sequences, sequence A is assumed to be a database derived reference
/// sequence and sequence B is assumed to be a _de novo_ sequence, while allowing isobaric matches
/// between the sequences. The algorithm first converts both sequences into lists of masses and then
/// greedily matches `1..STEPS` blocks on A to `1..STEPS` blocks on B to find the best match. This
/// algorithm can handle isobaric alignments of mismatched length (up to `STEPS`), but does not
/// differentiate between rotation and isobaric matches. The algorithm allows a set of additional
/// variable modifications that can be allowed on sequence A, if additional [`PlacementRule`]s are
/// given these overrule the rules from the modification itself. The algorithm was designed with
/// [`Blosum90`](crate::scoring::matrices::BLOSUM90) in mind so that is the suggested scoring matrix
/// here. The paper does not describe gap scoring very well so gaps are scored with the average non
/// identity value times the length. This implementation does not terminate immediately if multiple
/// substitutions are detected next to each other.
///
/// [^1]: B.C. Searle, S. Dasari, M. Turner, A.P. Reddy, D. Choi, P.A. Wilmarth, A.L. McCormack,
/// L.L. David, S.R. Nagalla, High-Throughput Identification of Proteins and Unanticipated
/// Sequence Modifications Using a Mass-Based Alignment Algorithm for MS/MS de Novo Sequencing
/// Results, Anal. Chem. 76 (2004) 2220–2230.
/// [DOI: 10.1021/ac035258x](https://doi.org/10.1021/ac035258x)
pub fn open_sea<const STEPS: u16>(
    seq_a: impl AsRef<Peptidoform<Linear>>,
    seq_b: impl AsRef<Peptidoform<Linear>>,
    mass_tolerance: Tolerance<Mass>,
    variable_modifications: &[(SimpleModification, Option<PlacementRule>)],
    matrix: &[[i8; AminoAcid::TOTAL_NUMBER]; AminoAcid::TOTAL_NUMBER],
) -> Vec<OpenSeaStep> {
    let average_identity_value =
        (0..AminoAcid::TOTAL_NUMBER).map(|i| matrix[i][i] as isize).sum::<isize>() as f64
            / AminoAcid::TOTAL_NUMBER as f64;
    let average_non_identity_value = matrix
        .iter()
        .enumerate()
        .map(|(i, r)| {
            r.iter()
                .enumerate()
                .filter(|(j, _)| i != *j)
                .map(|(_, s)| *s as isize)
                .sum::<isize>()
        })
        .sum::<isize>() as f64
        / (AminoAcid::TOTAL_NUMBER * (AminoAcid::TOTAL_NUMBER - 1)) as f64;

    let seq_a = seq_a.as_ref();
    let seq_b = seq_b.as_ref();

    let masses_a = calculate_open_sea_masses(seq_a, variable_modifications);
    let masses_b = calculate_open_sea_masses(seq_b, &[]);

    let mut alignment = Vec::new();
    let mut offset_a = 0;
    let mut offset_b = 0;

    'outer_loop: while offset_a != seq_a.len() - 1 && offset_b != seq_b.len() - 1 {
        if offset_a < seq_a.len() - 1 && offset_b < seq_b.len() - 1 {
            for level in 1..STEPS {
                for step_a in 1..=level.min((seq_a.len() - offset_a - 1) as u16) {
                    for step_b in 1..=level.min((seq_b.len() - offset_b - 1) as u16) {
                        if step_a < level && step_b < level {
                            continue;
                        }
                        let mb = masses_b[offset_b..=offset_b + step_b as usize]
                            .iter()
                            .map(|m| m.iter().map(|(m, _)| *m).collect::<Multi<Mass>>())
                            .sum::<Multi<Mass>>();
                        for (option, mods) in
                            mass_options(&masses_a[offset_a..=offset_a + step_a as usize])
                        {
                            if mass_tolerance.within(&option, &mb) {
                                alignment.push(OpenSeaStep {
                                    step_a,
                                    step_b,
                                    local_score: mods
                                        .iter()
                                        .enumerate()
                                        .map(|(offset, m)| {
                                            if *m
                                                || !seq_a.sequence()[offset_a + offset]
                                                    .modifications
                                                    .is_empty()
                                            {
                                                average_identity_value
                                            } else {
                                                let ia = seq_a.sequence()[offset_a + offset]
                                                    .aminoacid
                                                    .aminoacid()
                                                    as u8
                                                    as usize;
                                                f64::from(matrix[ia][ia])
                                            }
                                        })
                                        .sum::<f64>()
                                        / f64::from(step_a),
                                    kind: if step_a == 1 && step_b == 1 {
                                        OpenSeaKind::MatchOneToOne
                                    } else if step_a == 1 || step_b == 1 {
                                        OpenSeaKind::MatchOneToMany
                                    } else {
                                        OpenSeaKind::MatchManyToMany
                                    },
                                });
                                offset_a += step_a as usize;
                                offset_b += step_b as usize;
                                continue 'outer_loop;
                            }
                        }
                    }
                }
            }
        }
        let sub_score = if seq_a.sequence()[offset_a].modifications.is_empty()
            && seq_b.sequence()[offset_b].aminoacid.aminoacid() != AminoAcid::Unknown
        {
            let ia = seq_a.sequence()[offset_a].aminoacid.aminoacid() as u8 as usize;
            let ib = seq_b.sequence()[offset_b].aminoacid.aminoacid() as u8 as usize;
            f64::from(matrix[ia][ib])
        } else {
            average_non_identity_value
        };
        // Gaps are not very well described so I made some educated guesses
        if offset_a == 0 && sub_score < average_non_identity_value {
            alignment.push(OpenSeaStep {
                step_a: 0,
                step_b: 1,
                local_score: average_non_identity_value,
                kind: OpenSeaKind::Gap,
            });
            offset_b += 1;
        } else if offset_a == seq_a.len() - 1 {
            for _ in offset_b..seq_b.len() {
                alignment.push(OpenSeaStep {
                    step_a: 0,
                    step_b: 1,
                    local_score: average_non_identity_value,
                    kind: OpenSeaKind::Gap,
                });
            }
            break;
        } else if offset_b == seq_b.len() - 1 {
            for _ in offset_a..seq_a.len() {
                alignment.push(OpenSeaStep {
                    step_a: 1,
                    step_b: 0,
                    local_score: average_non_identity_value,
                    kind: OpenSeaKind::Gap,
                });
            }
            break;
        } else {
            // Substitutions
            // In a later paper they describe a method to fix these substitutions to
            // be either a modification or a substitution but that is not implemented here.
            alignment.push(OpenSeaStep {
                step_a: 1,
                step_b: 1,
                local_score: sub_score,
                kind: if sub_score > 0.0 {
                    OpenSeaKind::CommonSubstitution
                } else {
                    OpenSeaKind::UncommonSubstitution
                },
            });
            offset_a += 1;
            offset_b += 1;
        }
    }

    alignment
}

/// An alignment from the OpenSea algorithm
#[derive(Clone, Debug, Deserialize, PartialEq, PartialOrd, Serialize)]
pub struct OpenSeaAlignment {
    /// The steps of the alignment
    pub steps: Vec<OpenSeaStep>,
    /// The average identity values from the matrix for the enzymatic score factor
    average_identity_value: f64,
    /// The average non identity values from the matrix for the enzymatic score factor
    average_non_identity_value: f64,
}

impl OpenSeaAlignment {
    /// Calculate the absolute score as described in the paper. The paper describes that a score
    /// over 85 is a fine match regardless of the length of the sequences.
    pub fn score(&self) -> f64 {
        let mut one_to_one = 0.0;
        let mut one_to_many = 0.0;
        let mut many_to_many = 0.0;
        let mut common_sub = 0.0;
        let mut uncommon_sub = 0.0;
        let mut gap = 0.0;

        for s in &self.steps {
            match s.kind {
                OpenSeaKind::MatchOneToOne => one_to_one += s.local_score,
                OpenSeaKind::MatchOneToMany => one_to_many += s.local_score,
                OpenSeaKind::MatchManyToMany => many_to_many += s.local_score,
                OpenSeaKind::CommonSubstitution => common_sub += s.local_score,
                OpenSeaKind::UncommonSubstitution => uncommon_sub += s.local_score,
                OpenSeaKind::Gap => gap += s.local_score,
            }
        }

        OpenSeaKind::Gap.weight().mul_add(
            gap,
            OpenSeaKind::UncommonSubstitution.weight().mul_add(
                uncommon_sub,
                OpenSeaKind::CommonSubstitution.weight().mul_add(
                    common_sub,
                    OpenSeaKind::MatchManyToMany.weight().mul_add(
                        many_to_many,
                        OpenSeaKind::MatchOneToMany.weight().mul_add(
                            one_to_many,
                            OpenSeaKind::MatchOneToOne.weight() * one_to_one,
                        ),
                    ),
                ),
            ),
        )
    }

    /// Calculate the score with enzymatic termini factors. This add or removes from the
    /// [`Self::score`] based on if the N terminal and C terminal side of this peptide match to the
    /// enzym. The caller will have to determine how to check the actual termini and just provide
    /// the result here.
    pub fn enzymatic_score(&self, n_terminal_match: bool, c_terminal_match: bool) -> f64 {
        self.score()
            + if n_terminal_match {
                self.average_identity_value * 3.0
            } else {
                self.average_non_identity_value * -1.5
            }
            + if c_terminal_match {
                self.average_identity_value * 3.0
            } else {
                self.average_non_identity_value * -1.5
            }
    }
}

fn mass_options(m: &[Vec<(Mass, bool)>]) -> Vec<(Mass, Vec<bool>)> {
    let mut res = vec![(Mass::default(), Vec::new())];
    let mut next = Vec::new();

    for layer in m {
        for (r_mass, r_mod) in &res {
            for (l_mass, l_mod) in layer {
                let mut mods = r_mod.clone();
                mods.push(*l_mod);
                next.push((*r_mass + *l_mass, mods));
            }
        }
        res = next;
        next = Vec::new();
    }

    res
}

fn calculate_open_sea_masses(
    p: &Peptidoform<Linear>,
    variable_modifications: &[(SimpleModification, Option<PlacementRule>)],
) -> Vec<Vec<(Mass, bool)>> {
    p.sequence()
        .iter()
        .enumerate()
        .map(|(i, aa)| {
            let mut masses = aa.calculate_masses::<OutputMonoIsotopic>();
            let mut mods = variable_modifications
                .iter()
                .filter(|&(m, r)| {
                    r.as_ref().is_some_and(|r| {
                        r.is_possible(
                            aa,
                            mzcore::sequence::SequencePosition::Index(i as u16, p.len() as u16),
                        )
                    }) || (r.is_none()
                        && m.is_possible(
                            aa,
                            mzcore::sequence::SequencePosition::Index(i as u16, p.len() as u16),
                        )
                        .any_possible())
                })
                .map(|(m, _)| m.monoisotopic_mass().mass())
                .collect::<Vec<_>>();
            if i == 0 {
                masses *= p
                    .get_n_term_mass::<OutputMonoIsotopic>(
                        &[Peptidoform::default()],
                        &[0],
                        &mut Vec::new(),
                        false,
                        0,
                        0,
                        &FullGlycan {},
                    )
                    .0;
                mods.extend(
                    variable_modifications
                        .iter()
                        .filter(|&(m, r)| {
                            r.as_ref().is_some_and(|r| {
                                r.is_possible(aa, mzcore::sequence::SequencePosition::NTerm)
                            }) || (r.is_none()
                                && m.is_possible(aa, mzcore::sequence::SequencePosition::NTerm)
                                    .any_possible())
                        })
                        .map(|(m, _)| m.monoisotopic_mass().mass()),
                );
            }
            if i == p.len() - 1 {
                masses *= p
                    .get_c_term_mass::<OutputMonoIsotopic>(
                        &[Peptidoform::default()],
                        &[0],
                        &mut Vec::new(),
                        false,
                        0,
                        0,
                        &FullGlycan {},
                    )
                    .0;
                mods.extend(
                    variable_modifications
                        .iter()
                        .filter(|&(m, r)| {
                            r.as_ref().is_some_and(|r| {
                                r.is_possible(aa, mzcore::sequence::SequencePosition::CTerm)
                            }) || (r.is_none()
                                && m.is_possible(aa, mzcore::sequence::SequencePosition::CTerm)
                                    .any_possible())
                        })
                        .map(|(m, _)| m.monoisotopic_mass().mass()),
                );
            }

            let masses = masses
                .iter()
                .map(mzcore::chemistry::MassOutput::mass)
                .collect::<Multi<Mass>>();

            masses
                .iter()
                .copied()
                .map(|mass| (mass, false))
                .chain(mods.iter().flat_map(|m| masses.iter().map(|mass| (*mass + *m, true))))
                .collect()
        })
        .collect()
}

/// A step in an OpenSea alignment
#[derive(Clone, Copy, Debug, Deserialize, PartialEq, PartialOrd, Serialize)]
pub struct OpenSeaStep {
    /// How many mass steps where taken at sequence A
    pub step_a: u16,
    /// How many mass steps where taken at sequence B
    pub step_b: u16,
    /// The local score without the step kind weight applied
    pub local_score: f64,
    /// The kind of step
    pub kind: OpenSeaKind,
}

/// The kinds of steps in an OpenSea alignment
#[derive(Clone, Copy, Debug, Deserialize, Eq, Hash, Ord, PartialEq, PartialOrd, Serialize)]
pub enum OpenSeaKind {
    /// Mass match with one at A to one at B
    MatchOneToOne,
    /// Mass match with one at A or B and more at the other
    MatchOneToMany,
    /// Mass match multiple masses at both A and B
    MatchManyToMany,
    /// A substitution with matrix score above 0
    CommonSubstitution,
    /// A substitution with matrix score 0 or below
    UncommonSubstitution,
    /// A gap match (only allowed at the termini)
    Gap,
}

impl OpenSeaKind {
    /// The weight for this kind of step, taken from the original article
    const fn weight(self) -> f64 {
        match self {
            Self::MatchOneToOne => 1.2,
            Self::MatchOneToMany => 1.1,
            Self::MatchManyToMany => 0.9,
            Self::CommonSubstitution => 1.0,
            Self::UncommonSubstitution | Self::Gap => -5.0,
        }
    }
}
