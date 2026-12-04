//! This module collects alternative alignment algorithms that are commonly used.

use std::collections::HashMap;

use mzcore::{
    chemistry::{AmbiguousMolecule, OutputMonoIsotopic},
    glycan::FullGlycan,
    quantities::{Multi, Tolerance, WithinTolerance},
    sequence::{Linear, Modification, Peptidoform, SequenceElement},
    system::f64::Mass,
};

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
///
/// [^1]: Xu, C.; Ma, B. COMPLEXITY AND SCORING FUNCTION OF MS/MS PEPTIDE DE NOVO SEQUENCING. In
/// Computational Systems Bioinformatics; PUBLISHED BY IMPERIAL COLLEGE PRESS AND DISTRIBUTED BY
/// WORLD SCIENTIFIC PUBLISHING CO.: Stanford CA, 2006; pp 361–369.
/// [DOI: 10.1142/9781860947575_0043](https://doi.org/10.1142/9781860947575_0043)
/// [^2]: Tran, N. H.; Zhang, X.; Xin, L.; Shan, B.; Li, M. De Novo Peptide Sequencing by Deep
/// Learning. Proceedings of the National Academy of Sciences 2017, 114 (31), 8247–8252.
/// [DOI: 10.1073/pnas.1705691114](https://doi.org/10.1073/pnas.1705691114)
/// [^3]: Pitzer, E.; Masselot, A.; Colinge, J. Assessing Peptide de Novo Sequencing Algorithms
/// Performance on Large and Diverse Data Sets. Proteomics 2007, 7 (17), 3051–3054.
/// [DOI: 10.1002/pmic.200700224](https://doi.org/10.1002/pmic.200700224)
pub fn common_amino_acids(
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
/// Existing De Novo Sequencing Algorithms, J. Proteome Res. 5 (2006) 3018–3028.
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
