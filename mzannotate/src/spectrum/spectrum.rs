use std::num::NonZeroU32;

use mzcore::{chemistry::MassOutputMode, system::MassOverCharge};
use mzcv::term;
use mzdata::{
    meta::DissociationMethodTerm,
    mzpeaks::{MZPeakSetType, peak_set::PeakSetVec, prelude::*},
    params::{ParamDescribed, ParamLike, Unit, Value, ValueRef},
    prelude::{IonProperties, SpectrumLike},
    spectrum::{MultiLayerSpectrum, SelectedIon, SpectrumDescription},
};
use thin_vec::ThinVec;

use crate::{
    fragment::Fragment,
    mzspeclib::{
        Analyte, Attribute, Attributes, Id, Interpretation,
        get_attributes_from_spectrum_description, merge_attributes, param_space, to_mzcv_term,
    },
    spectrum::AnnotatedPeak,
};

/// An annotated spectrum.
#[derive(Debug)]
pub struct AnnotatedSpectrum<Mode: MassOutputMode> {
    /// The spectrum description
    pub description: SpectrumDescription,
    /// The attributes that could not be interpreted as elements on the spectrum description
    pub attributes: Attributes,
    /// The analytes
    pub analytes: ThinVec<Analyte>,
    /// The interpretations
    pub interpretations: ThinVec<Interpretation>,
    /// The spectrum itself
    pub peaks: MZPeakSetType<AnnotatedPeak<Fragment<Mode>>>,
}

impl<Mode: MassOutputMode> Clone for AnnotatedSpectrum<Mode> {
    fn clone(&self) -> Self {
        Self {
            description: self.description.clone(),
            attributes: self.attributes.clone(),
            analytes: self.analytes.clone(),
            interpretations: self.interpretations.clone(),
            peaks: self.peaks.clone(),
        }
    }
}

impl<Mode: MassOutputMode> Default for AnnotatedSpectrum<Mode> {
    fn default() -> Self {
        Self {
            description: SpectrumDescription::default(),
            attributes: vec![ThinVec::new(); 1].into(),
            analytes: ThinVec::new(),
            interpretations: ThinVec::new(),
            peaks: PeakSetVec::default(),
        }
    }
}

impl<Mode: MassOutputMode> AnnotatedSpectrum<Mode> {
    /// Create a new annotated spectrum
    pub const fn new(
        description: SpectrumDescription,
        attributes: Attributes,
        analytes: ThinVec<Analyte>,
        interpretations: ThinVec<Interpretation>,
        peaks: MZPeakSetType<AnnotatedPeak<Fragment<Mode>>>,
    ) -> Self {
        Self {
            description,
            attributes,
            analytes,
            interpretations,
            peaks,
        }
    }
}

impl<Mode: MassOutputMode>
    SpectrumLike<AnnotatedPeak<Fragment<Mode>>, mzdata::mzpeaks::DeconvolutedPeak>
    for AnnotatedSpectrum<Mode>
{
    fn description(&self) -> &SpectrumDescription {
        &self.description
    }

    fn description_mut(&mut self) -> &mut SpectrumDescription {
        &mut self.description
    }

    fn peaks(
        &'_ self,
    ) -> mzdata::spectrum::RefPeakDataLevel<
        '_,
        AnnotatedPeak<Fragment<Mode>>,
        mzdata::mzpeaks::DeconvolutedPeak,
    > {
        mzdata::spectrum::RefPeakDataLevel::Centroid(&self.peaks)
    }

    fn raw_arrays(&'_ self) -> Option<&'_ mzdata::spectrum::BinaryArrayMap> {
        None
    }

    fn into_peaks_and_description(
        self,
    ) -> (
        mzdata::spectrum::PeakDataLevel<
            AnnotatedPeak<Fragment<Mode>>,
            mzdata::mzpeaks::DeconvolutedPeak,
        >,
        SpectrumDescription,
    ) {
        (
            mzdata::spectrum::PeakDataLevel::Centroid(self.peaks),
            self.description,
        )
    }
}

// TODO: this now misses most of the params in the other storage facilities (analytes, attributes,
// etc)
impl<Mode: MassOutputMode> ParamDescribed for AnnotatedSpectrum<Mode> {
    fn params(&self) -> &[mzdata::params::Param] {
        <SpectrumDescription as ParamDescribed>::params(&self.description)
    }

    fn params_mut(&mut self) -> &mut mzdata::params::ParamList {
        <SpectrumDescription as ParamDescribed>::params_mut(&mut self.description)
    }
}

#[expect(clippy::fallible_impl_from)] // Cannot fail, but cannot be proven to the compiler.
// Basically the Attribute::unit has to be fallible to handle Unit::Unknown, but the units are
// known at compile time so this cannot happen.
impl<Spectrum: SpectrumLike, Mode: MassOutputMode> From<Spectrum> for AnnotatedSpectrum<Mode> {
    fn from(value: Spectrum) -> Self {
        let mut this = Self {
            description: value.description().clone(),
            ..Default::default()
        };

        let handle_param = |param: &mzdata::Param, this: &mut Self| {
            if matches!(param.value(), ValueRef::Empty) {
                // Ignore empty params
            } else if let Some(term) = to_mzcv_term(param) {
                if let Some(unit) = Attribute::unit(param.unit) {
                    this.attributes
                        .push(vec![Attribute::new(term, param.value.clone()), unit].into());
                } else {
                    this.attributes[0].push(Attribute::new(term, param.value.clone()));
                }
            } else {
                this.attributes.push(
                    vec![
                        Attribute::new(
                            term!(MS:1003275|other attribute name),
                            Value::String(param.name().to_string()),
                        ),
                        Attribute::new(
                            term!(MS:1003276|other attribute value),
                            param.value.clone(),
                        ),
                    ]
                    .into(),
                );
            }
        };

        for scan in value.acquisition().iter() {
            if let Some(filter_string) = scan.filter_string() {
                this.attributes[0].push(Attribute::new(
                    term!(MS:1000512|filter string),
                    Value::String(filter_string.to_string()),
                ));
            }

            let attr = Attribute::new(
                term!(MS:1000016|scan start time),
                Value::Float(scan.start_time),
            );
            let unit = Attribute::unit(Unit::Minute).unwrap();
            this.attributes.push(vec![attr, unit].into());

            if scan.injection_time != 0.0 {
                this.attributes.push(
                    vec![
                        Attribute::new(
                            term!(MS:1000927|ion injection time),
                            Value::Float(f64::from(scan.injection_time)),
                        ),
                        Attribute::unit(Unit::Millisecond).unwrap(),
                    ]
                    .into(),
                );
            }

            for param in scan.params() {
                handle_param(param, &mut this);
            }
        }
        if let Some(precursor) = value.precursor()
            && let Some(ion) = precursor.ions.first()
        {
            this.attributes.push(
                vec![
                    Attribute::new(term!(MS:1000744|selected ion m/z), Value::Float(ion.mz())),
                    Attribute::unit(Unit::MZ).unwrap(),
                ]
                .into(),
            );
            if let Some(z) = ion.charge() {
                this.attributes[0].push(Attribute::new(
                    term!(MS:1000041|charge state),
                    Value::Int(i64::from(z)),
                ));
            }
            this.attributes.push(
                vec![
                    Attribute::new(
                        term!(MS:1000042|peak intensity),
                        Value::Float(f64::from(ion.intensity)),
                    ),
                    Attribute::unit(Unit::MZ).unwrap(),
                ]
                .into(),
            );

            for param in ion.params() {
                handle_param(param, &mut this);
            }
        }

        let mut res = Vec::new();
        res.reserve_exact(value.peaks().len());

        for peak in value.peaks().iter() {
            res.push(AnnotatedPeak::new(
                MassOverCharge::new::<mzcore::system::thomson>(peak.mz()),
                peak.intensity(),
                0,
                ThinVec::new(),
                ThinVec::new(),
            ));
        }

        this.peaks = res.into();

        this
    }
}

impl<Mode: MassOutputMode> From<AnnotatedSpectrum<Mode>> for MultiLayerSpectrum {
    fn from(value: AnnotatedSpectrum<Mode>) -> Self {
        let sort = value.peaks.peaks.is_sorted();
        Self {
            description: value.description,
            arrays: None,
            peaks: Some(PeakSetVec::from_iter(
                value.peaks.into_iter().map(Into::into),
                sort,
            )),
            deconvoluted_peaks: None,
        }
    }
}

impl<Mode: MassOutputMode> crate::mzspeclib::MzSpecLibEncode for AnnotatedSpectrum<Mode> {
    type InterpretationMemberIter = Vec<(Id, Attributes)>;
    /// The peak type
    type Peak<'a>
        = &'a AnnotatedPeak<Fragment<Mode>>
    where
        Mode: 'a;

    /// The key for this spectrum
    fn key(&self) -> Id {
        self.description.index as u32 + 1
    }

    /// The attributes for this spectrum
    fn spectrum(&self) -> Attributes {
        let mut own = self.attributes.clone();
        let other = get_attributes_from_spectrum_description(
            &self.description,
            Some(&{
                // The `SummaryOps` trait from mzdata is private, so this is the exact
                // implementation copy pasted into here
                let state = self.peaks.iter().fold(
                    (
                        0.0,
                        mzdata::mzpeaks::CentroidPeak::default(),
                        (f64::INFINITY, f64::NEG_INFINITY),
                    ),
                    |(tic, bp, (mz_min, mz_max)), p| {
                        (
                            tic + p.intensity(),
                            if p.intensity() > bp.intensity {
                                p.as_centroid()
                            } else {
                                bp
                            },
                            (mz_min.min(p.mz()), mz_max.max(p.mz())),
                        )
                    },
                );

                mzdata::spectrum::SpectrumSummary::new(state.0, state.1, state.2, self.peaks.len())
            }),
        );
        merge_attributes(&mut own, &other);
        own
    }

    /// The attributes for the analytes
    fn analytes(&self) -> impl Iterator<Item = (NonZeroU32, Attributes)> {
        self.analytes.iter().map(|a| (a.id, a.attributes()))
    }

    /// The attributes for the interpretations
    fn interpretations(
        &self,
    ) -> impl Iterator<Item = (Id, Attributes, Self::InterpretationMemberIter)> {
        self.interpretations.iter().map(|i| {
            (
                i.id,
                i.attributes(),
                i.members
                    .iter()
                    .map(|(id, attributes)| (*id, attributes.clone()))
                    .collect(),
            )
        })
    }

    /// The peaks
    fn peaks(&self) -> impl Iterator<Item = Self::Peak<'_>> {
        self.peaks.iter()
    }
}

impl<Mode: MassOutputMode> mzcore::space::Space for AnnotatedSpectrum<Mode> {
    fn space(&self) -> mzcore::space::UsedSpace {
        (description_space(&self.description)
            + self.attributes.space()
            + self.analytes.space()
            + self.interpretations.space()
            + self.peaks.peaks.space())
        .set_total::<Self>()
    }
}

fn description_space(d: &SpectrumDescription) -> mzcore::space::UsedSpace {
    use mzcore::space::Space;
    (d.id.space() + d.index.space() + mzcore::space::UsedSpace::stack(3) +// MS level, scan polarity, & signal continuity
    vec_space(&d.params, param_space) + vec_space(&d.precursor, precursor_space)) // Misses acquisition
    .set_total::<SpectrumDescription>()
}

fn precursor_space(p: &mzdata::spectrum::Precursor) -> mzcore::space::UsedSpace {
    use mzcore::space::Space;
    (p.precursor_id.space()
        + p.product_id.space()
        + p.isolation_window.target.space()
        + p.isolation_window.lower_bound.space()
        + p.isolation_window.upper_bound.space()
        + mzcore::space::UsedSpace::stack(2) // Unit + flags
        // + slice_space(p.isolation_window.params(), param_space) TODO: fix
        + p.activation.energy.space()
        + vec_space(&p.activation.params, param_space)
        + slice_space(p.activation.methods(), |_| mzcore::space::UsedSpace::stack(size_of::<DissociationMethodTerm>()))
        + vec_space(&p.ions, selected_ion_space)
    )
    .set_total::<mzdata::spectrum::Precursor>()
}

fn selected_ion_space(i: &SelectedIon) -> mzcore::space::UsedSpace {
    use mzcore::space::Space;
    (i.mz.space()
        + i.intensity.space()
        + i.charge.space()
        + mzcore::space::UsedSpace::stack(size_of::<usize>())
        + i.params
            .as_ref()
            .map(|p| vec_space(p.as_ref(), param_space))
            .unwrap_or_default())
    .set_total::<SelectedIon>()
}

fn vec_space<T>(
    v: &Vec<T>,
    f: impl Fn(&T) -> mzcore::space::UsedSpace,
) -> mzcore::space::UsedSpace {
    let mut total = mzcore::space::UsedSpace::default();
    for e in v {
        total += f(e);
    }
    mzcore::space::UsedSpace {
        stack: 24,
        padding: 0,
        heap_used: total.stack + total.heap_used,
        heap_padding: total.padding + total.heap_padding,
        heap_unused: total.heap_unused + (v.capacity() - v.len()) * size_of::<Value>(),
    }
}

fn slice_space<T>(v: &[T], f: impl Fn(&T) -> mzcore::space::UsedSpace) -> mzcore::space::UsedSpace {
    let mut total = mzcore::space::UsedSpace::default();
    for e in v {
        total += f(e);
    }
    mzcore::space::UsedSpace {
        stack: 24,
        padding: 0,
        heap_used: total.stack + total.heap_used,
        heap_padding: total.padding + total.heap_padding,
        heap_unused: 0,
    }
}
