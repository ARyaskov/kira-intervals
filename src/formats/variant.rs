use super::{invalid, number};
use crate::{Error, Interval};
use std::str::FromStr;

/// How a VCF row is projected onto a zero-based reference interval.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum VariantOverlap {
    /// The one reference base at POS.
    Position,
    /// The outer reference span of the entire row, including padding bases.
    #[default]
    RecordSpan,
    /// The reference bases affected by the alternate alleles.
    AffectedBases,
}

impl FromStr for VariantOverlap {
    type Err = Error;

    fn from_str(value: &str) -> Result<Self, Error> {
        match value {
            "pos" => Ok(Self::Position),
            "record" => Ok(Self::RecordSpan),
            "affected" => Ok(Self::AffectedBases),
            _ => Err(invalid("variant overlap must be pos, record, or affected")),
        }
    }
}

enum Allele<'a> {
    Sequence(&'a [u8]),
    Structural,
    Insertion,
    Breakend { before_anchor: bool },
    LegacyBnd,
    ReferenceBlock,
    Missing,
    OtherSymbol,
}

fn allele(text: &str) -> Result<Allele<'_>, Error> {
    if matches!(text, "<*>" | "<NON_REF>") {
        return Ok(Allele::ReferenceBlock);
    }
    if matches!(text, "." | "*") {
        return Ok(Allele::Missing);
    }
    if is_sequence(text) {
        return Ok(Allele::Sequence(text.as_bytes()));
    }
    if let Some(symbol) = text
        .strip_prefix('<')
        .and_then(|value| value.strip_suffix('>'))
        .filter(|value| valid_identifier(value))
    {
        return Ok(match symbol.split(':').next().unwrap_or("") {
            "DEL" | "DUP" | "INV" | "CNV" => Allele::Structural,
            "INS" => Allele::Insertion,
            "BND" => Allele::LegacyBnd,
            _ => Allele::OtherSymbol,
        });
    }
    if text.contains(['[', ']']) || text.starts_with('.') || text.ends_with('.') {
        let (before_anchor, _) = breakend(text)?;
        return Ok(Allele::Breakend { before_anchor });
    }
    Err(invalid(format!("invalid VCF ALT allele {text:?}")))
}

fn valid_identifier(text: &str) -> bool {
    !text.is_empty()
        && !text
            .chars()
            .any(|c| c.is_whitespace() || c.is_control() || matches!(c, '<' | '>' | ','))
}

/// A remote locus explicitly linked by a VCF breakend allele.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RemoteBreakend<'a> {
    /// Remote reference or virtual contig name.
    pub contig: &'a str,
    /// One-based position, including the reserved telomere offsets.
    pub position: u64,
    /// The mate must join a remote sequence extending to the right.
    pub extends_right: bool,
    /// The junction occurs before the local anchor.
    pub before_anchor: bool,
    /// The remote reference names a virtual contig.
    pub virtual_contig: bool,
}

/// Return the remote locus of a paired breakend ALT, if present.
pub fn vcf_remote_breakend(text: &str) -> Result<Option<RemoteBreakend<'_>>, Error> {
    if text.contains(['[', ']']) {
        return breakend(text).map(|(_, remote)| remote);
    }
    Ok(None)
}

fn breakend(text: &str) -> Result<(bool, Option<RemoteBreakend<'_>>), Error> {
    let invalid_bnd = || invalid(format!("invalid VCF breakend ALT {text:?}"));
    if let Some(at) = text.find(['[', ']']) {
        let (prefix, mate) = text.split_at(at);
        let bracket = mate.as_bytes()[0] as char;
        let (locus, suffix) = mate[1..].split_once(bracket).ok_or_else(invalid_bnd)?;
        let (name, position) = locus.rsplit_once(':').ok_or_else(invalid_bnd)?;
        let virtual_name = name
            .strip_prefix('<')
            .and_then(|name| name.strip_suffix('>'));
        let contig = virtual_name.unwrap_or(name);
        if !valid_identifier(contig) || contig.contains(['[', ']']) {
            return Err(invalid_bnd());
        }
        let position = number(position).map_err(|_| invalid_bnd())?;
        let before_anchor = if prefix.is_empty() && is_sequence(suffix) {
            true
        } else if suffix.is_empty() && is_sequence(prefix) {
            false
        } else {
            return Err(invalid_bnd());
        };
        return Ok((
            before_anchor,
            Some(RemoteBreakend {
                contig,
                position,
                extends_right: bracket == '[',
                before_anchor,
                virtual_contig: virtual_name.is_some(),
            }),
        ));
    }
    if text.strip_prefix('.').is_some_and(is_sequence) {
        Ok((true, None))
    } else if text.strip_suffix('.').is_some_and(is_sequence) {
        Ok((false, None))
    } else {
        Err(invalid_bnd())
    }
}

fn is_sequence(text: &str) -> bool {
    !text.is_empty()
        && text
            .bytes()
            .all(|base| matches!(base.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'N'))
}

fn add(start: u64, length: u64) -> Result<u64, Error> {
    start
        .checked_add(length)
        .ok_or_else(|| invalid("VCF span overflows u64"))
}

fn geometric_info(info: &str) -> Result<(Option<u64>, Option<&str>), Error> {
    if info == "." {
        return Ok((None, None));
    }
    let mut end = None;
    let mut lengths = None;
    for field in info.split(';') {
        let (key, value) = field.split_once('=').unwrap_or((field, ""));
        let slot = match key {
            "END" => &mut end,
            "SVLEN" => &mut lengths,
            _ => continue,
        };
        if slot.replace(value).is_some() {
            return Err(invalid(format!("duplicate VCF INFO/{key}")));
        }
    }
    let end = end
        .filter(|value| *value != ".")
        .map(|value| {
            number(value).map_err(|_| invalid(format!("invalid VCF INFO/END value {value:?}")))
        })
        .transpose()?;
    Ok((end, lengths.filter(|value| *value != ".")))
}

fn length(value: &str) -> Result<Option<u64>, Error> {
    if value == "." {
        return Ok(None);
    }
    // Older VCFs use signed SVLEN for deletions. VCF 4.5 retains this convention
    // on read for backwards compatibility.
    number(value.strip_prefix('-').unwrap_or(value))
        .map(Some)
        .map_err(|_| invalid(format!("invalid VCF INFO/SVLEN value {value:?}")))
}

fn sample_block_length<'a>(
    mut fields: impl Iterator<Item = &'a str>,
) -> Result<Option<u64>, Error> {
    let Some(format) = fields.next() else {
        return Ok(None);
    };
    let mut indices = format
        .split(':')
        .enumerate()
        .filter(|(_, key)| *key == "LEN");
    let Some((index, _)) = indices.next() else {
        return Ok(None);
    };
    if indices.next().is_some() {
        return Err(invalid("duplicate VCF FORMAT/LEN"));
    }
    let mut maximum = None;
    for sample in fields {
        if let Some(value) = sample.split(':').nth(index)
            && value != "."
        {
            let value = number(value)
                .map_err(|_| invalid(format!("invalid VCF FORMAT/LEN value {value:?}")))?;
            if value == 0 {
                return Err(invalid("VCF FORMAT/LEN must be positive"));
            }
            maximum = maximum.max(Some(value));
        }
    }
    Ok(maximum)
}

fn trimmed_interval(start: u64, reference: &[u8], alternate: &[u8]) -> Result<Interval, Error> {
    let prefix = reference
        .iter()
        .zip(alternate)
        .take_while(|(left, right)| left.eq_ignore_ascii_case(right))
        .count();
    let suffix = reference[prefix..]
        .iter()
        .rev()
        .zip(alternate[prefix..].iter().rev())
        .take_while(|(left, right)| left.eq_ignore_ascii_case(right))
        .count();
    Interval::new(
        add(start, prefix as u64)?,
        add(start, (reference.len() - suffix) as u64)?,
    )
}

fn combine_affected(mut spans: Vec<Interval>, fallback: u64) -> Result<Interval, Error> {
    let mut points = spans.iter().copied().filter(|span| span.is_empty());
    let point = points.next();
    let distinct_points = points.any(|other| Some(other) != point);
    spans.retain(|span| !span.is_empty());
    spans.sort_unstable();
    let mut runs = spans.into_iter();
    let Some(mut span) = runs.next() else {
        if distinct_points {
            return Err(invalid("disjoint VCF affected insertion or breakend sites"));
        }
        return point.map_or_else(|| Interval::new(fallback, fallback), Ok);
    };
    for next in runs {
        if next.start() > span.end() {
            return Err(invalid(
                "disjoint VCF affected spans require allele-level input",
            ));
        }
        span = Interval::new(span.start(), span.end().max(next.end()))?;
    }
    Ok(span)
}

#[derive(Default)]
pub(super) struct Options<'a> {
    pub mode: VariantOverlap,
    pub version: Option<&'a str>,
    pub strict: bool,
}

pub(super) fn interval(line: &str, options: Options<'_>) -> Result<Interval, Error> {
    let mut fields = line.split('\t').skip(1);
    let position = number(fields.next().ok_or_else(|| invalid("missing VCF POS"))?)?;
    let reference = fields.nth(1).ok_or_else(|| invalid("missing VCF REF"))?;
    let alternate = fields.next().ok_or_else(|| invalid("missing VCF ALT"))?;
    let info = fields.nth(2).ok_or_else(|| invalid("missing VCF INFO"))?;
    let (legacy_end, lengths) = geometric_info(info)?;
    let mut lengths = lengths.map(|text| text.split(','));
    let alt = alternate.split(',');
    let multiple = alternate.contains(',');
    if lengths
        .as_ref()
        .is_some_and(|values| values.clone().count() != alt.clone().count())
    {
        return Err(invalid(
            "VCF INFO/SVLEN must supply one value per ALT allele",
        ));
    }
    let alleles = alt.map(|text| {
        let svlen = lengths
            .as_mut()
            .and_then(Iterator::next)
            .map(length)
            .transpose()?
            .flatten();
        Ok((text, svlen))
    });
    project(
        Fields {
            position,
            reference,
            legacy_end,
            multiple,
        },
        alleles,
        || sample_block_length(fields),
        options,
    )
}

struct Fields<'a> {
    position: u64,
    reference: &'a str,
    legacy_end: Option<u64>,
    multiple: bool,
}

fn project<'a>(
    fields: Fields<'_>,
    alleles: impl Iterator<Item = Result<(&'a str, Option<u64>), Error>>,
    block_length: impl FnOnce() -> Result<Option<u64>, Error>,
    options: Options<'_>,
) -> Result<Interval, Error> {
    let Options {
        mode,
        version,
        strict,
    } = options;
    let Fields {
        position,
        reference,
        legacy_end,
        multiple,
    } = fields;
    let start = position
        .checked_sub(1)
        .ok_or_else(|| invalid("VCF POS must be positive"))?;
    if !is_sequence(reference) {
        return Err(invalid("VCF REF must contain only A, C, G, T, or N"));
    }
    let project_span = mode != VariantOverlap::Position || strict;
    let new_version = project_span
        && version
            .and_then(|value| value.strip_prefix("VCFv4."))
            .and_then(|value| value.parse::<u32>().ok())
            .is_some_and(|minor| minor >= 5);
    let mut end = if project_span {
        add(start, reference.len() as u64)?
    } else {
        position
    };
    let mut affected = Vec::new();
    let mut missing_structural = 0;
    let mut allows_legacy_end = false;
    let mut reference_block = false;
    let mut unknown_symbol = false;
    let mut has_non_breakend = false;
    for item in alleles {
        let (text, svlen) = item?;
        let projected = allele(text)?;
        if text == "." && multiple {
            return Err(invalid("VCF ALT cannot mix missing and alternate alleles"));
        }
        if strict && new_version {
            validate_modern_allele(&projected, svlen)?;
        }
        if !project_span {
            continue;
        }
        let span = match projected {
            Allele::Sequence(sequence) => {
                if mode == VariantOverlap::AffectedBases
                    && !reference.as_bytes().eq_ignore_ascii_case(sequence)
                {
                    Some(trimmed_interval(start, reference.as_bytes(), sequence)?)
                } else {
                    None
                }
            }
            Allele::Structural => {
                // Some older producers emit a zero length with END (e.g. INV).
                if let Some(length) = svlen.filter(|&value| value != 0) {
                    let stop = add(position, length)?;
                    end = end.max(stop);
                    Some(Interval::new(position, stop)?)
                } else {
                    missing_structural += 1;
                    allows_legacy_end = true;
                    None
                }
            }
            Allele::Insertion => Some(Interval::new(position, position)?),
            Allele::Breakend { before_anchor } => {
                let point = if before_anchor {
                    start
                } else {
                    add(start, reference.len() as u64)?
                };
                Some(Interval::new(point, point)?)
            }
            Allele::ReferenceBlock => {
                reference_block = true;
                None
            }
            Allele::OtherSymbol | Allele::LegacyBnd => {
                unknown_symbol = true;
                None
            }
            Allele::Missing => None,
        };
        has_non_breakend |= !matches!(projected, Allele::Breakend { .. });
        if mode == VariantOverlap::AffectedBases
            && let Some(span) = span
        {
            affected.push(span);
        }
    }
    let block_len = block_length()?;
    if !project_span {
        return Interval::new(start, position);
    }
    if strict && new_version && block_len.is_some() && !reference_block {
        return Err(invalid(
            "VCF FORMAT/LEN requires a reference-block ALT allele",
        ));
    }
    let mut unresolved_reference_block = false;
    if reference_block {
        if let Some(length) = block_len.filter(|_| new_version || version.is_none()) {
            end = end.max(add(start, length)?);
        } else {
            allows_legacy_end = true;
            unresolved_reference_block = true;
        }
    }
    if missing_structural != 0 && legacy_end.is_none_or(|stop| stop <= position) {
        return Err(invalid(
            "VCF structural allele needs nonzero INFO/SVLEN or an extending INFO/END",
        ));
    }
    if strict && missing_structural > 1 {
        return Err(invalid(
            "VCF INFO/END cannot determine multiple missing SVLEN values",
        ));
    }
    if let Some(stop) = legacy_end.filter(|_| has_non_breakend || (strict && new_version)) {
        if stop < position {
            return Err(invalid("VCF INFO/END is before POS"));
        }
        if new_version && (stop < end || (stop > end && !allows_legacy_end)) {
            return Err(invalid("VCF INFO/END disagrees with REF, SVLEN, or LEN"));
        }
        if mode == VariantOverlap::AffectedBases && missing_structural != 0 {
            if missing_structural > 1 || unresolved_reference_block || (new_version && stop <= end)
            {
                return Err(invalid("ambiguous allele-level spans in VCF INFO/END"));
            }
            affected.push(Interval::new(position, stop)?);
        }
        end = end.max(stop);
    }
    if mode == VariantOverlap::Position {
        Interval::new(start, position)
    } else if mode == VariantOverlap::AffectedBases {
        if unknown_symbol {
            return Err(invalid(
                "cannot infer affected bases for an unknown VCF symbolic allele",
            ));
        }
        combine_affected(affected, start)
    } else {
        Interval::new(start, end)
    }
}

fn validate_modern_allele(allele: &Allele<'_>, svlen: Option<u64>) -> Result<(), Error> {
    match allele {
        Allele::LegacyBnd => Err(invalid("VCF 4.5 breakend ALT requires breakend notation")),
        Allele::Structural | Allele::Insertion if svlen == Some(0) => Err(invalid(
            "VCF INFO/SVLEN must be nonzero for a symbolic structural allele",
        )),
        Allele::Insertion if svlen.is_none() => Err(invalid(
            "VCF symbolic INS needs INFO/SVLEN to specify its length",
        )),
        Allele::Structural | Allele::Insertion => Ok(()),
        _ if svlen.is_some() => Err(invalid(
            "VCF INFO/SVLEN requires a symbolic structural ALT allele",
        )),
        _ => Ok(()),
    }
}

/// Compute an interval from a typed variant record without writing a VCF row.
#[cfg(feature = "alignment")]
pub fn project_variant_record(
    header: &noodles_vcf::Header,
    record: &dyn noodles_vcf::variant::Record,
    mode: VariantOverlap,
    version: &str,
) -> Result<Interval, Error> {
    use noodles_vcf::variant::record::{
        info::field::{Value, value::Array},
        samples::series::Value as SampleValue,
    };
    let position = record
        .variant_start()
        .transpose()?
        .map_or(0, |position| position.get() as u64);
    let ref_bytes = record
        .reference_bases()
        .iter()
        .collect::<std::io::Result<Vec<_>>>()?;
    let reference = std::str::from_utf8(&ref_bytes).map_err(|_| invalid("invalid VCF REF"))?;
    let alts = record.alternate_bases();
    let info = record.info();
    let (mut legacy_end, mut lengths) = (None, None);
    for item in info.iter(header) {
        let (key, value) = item?;
        match key {
            "END" if legacy_end.is_some() => return Err(invalid("duplicate VCF INFO/END")),
            "END" => {
                legacy_end = Some(match value {
                    None => None,
                    Some(Value::Integer(value)) => {
                        Some(u64::try_from(value).map_err(|_| invalid("invalid VCF INFO/END"))?)
                    }
                    _ => return Err(invalid("invalid VCF INFO/END")),
                })
            }
            "SVLEN" if lengths.is_some() => return Err(invalid("duplicate VCF INFO/SVLEN")),
            "SVLEN" => {
                lengths = Some(match value {
                    None => None,
                    Some(Value::Integer(value)) => {
                        Some(vec![Some(u64::from(value.unsigned_abs()))])
                    }
                    Some(Value::Array(Array::Integer(values))) => Some(
                        values
                            .iter()
                            .map(|item| {
                                item.map(|value| value.map(|value| u64::from(value.unsigned_abs())))
                            })
                            .collect::<std::io::Result<Vec<_>>>()?,
                    ),
                    _ => return Err(invalid("invalid VCF INFO/SVLEN")),
                })
            }
            _ => {}
        }
    }
    let lengths = lengths.flatten();
    if lengths
        .as_ref()
        .is_some_and(|values| values.len() != alts.len().max(1))
    {
        return Err(invalid(
            "VCF INFO/SVLEN must supply one value per ALT allele",
        ));
    }
    let missing = alts.is_empty();
    let alleles = alts
        .iter()
        .chain(missing.then_some(Ok(None)))
        .enumerate()
        .map(|(i, item)| {
            Ok((
                item?.unwrap_or("."),
                lengths.as_ref().and_then(|values| values[i]),
            ))
        });
    project(
        Fields {
            position,
            reference,
            legacy_end: legacy_end.flatten(),
            multiple: alts.len() > 1,
        },
        alleles,
        || {
            let samples = record.samples()?;
            let mut keys = samples.column_names(header);
            let mut found = false;
            keys.try_for_each(|key| {
                if key? == "LEN" && std::mem::replace(&mut found, true) {
                    return Err(invalid("duplicate VCF FORMAT/LEN"));
                }
                Ok(())
            })?;
            if !found {
                return Ok(None);
            }
            let mut length = None;
            if let Some(series) = samples.select(header, "LEN").transpose()? {
                for item in series.iter(header) {
                    match item? {
                        None => {}
                        Some(SampleValue::Integer(value)) if value > 0 => {
                            length = length.max(Some(value as u64));
                        }
                        _ => return Err(invalid("VCF FORMAT/LEN must be a positive integer")),
                    }
                }
            }
            Ok(length)
        },
        Options {
            mode,
            version: Some(version),
            strict: false,
        },
    )
}
