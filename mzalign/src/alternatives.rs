//! This module collects alternative alignment algorithms that are commonly used.

use std::collections::HashMap;

use mzcore::{
    chemistry::{AmbiguousMolecule, OutputMonoIsotopic},
    glycan::FullGlycan,
    quantities::{Multi, Tolerance, WithinTolerance},
    sequence::{HasPeptidoform, Linear, Peptidoform},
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
pub fn common_amino_acids<A: HasPeptidoform<Linear>, B: HasPeptidoform<Linear>>(
    seq_a: A,
    seq_b: B,
    prefix_tolerance: Tolerance<Mass>,
    amino_acid_tolerance: Tolerance<Mass>,
) -> u16 {
    let options_a = calculate_masses(seq_a.cast_peptidoform());
    let options_b = calculate_masses(seq_b.cast_peptidoform());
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
            if i == p.len() {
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
                prefix_masses.into_iter().map(|m| m.mass()).collect(),
                masses.into_iter().map(|m| m.mass()).collect(),
            )
        })
        .collect()
}
