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
    if let Some(symbol) = text
        .strip_prefix('<')
        .and_then(|value| value.strip_suffix('>'))
    {
        return Ok(match symbol.split(':').next().unwrap_or("") {
            "DEL" | "DUP" | "INV" | "CNV" => Allele::Structural,
            "INS" => Allele::Insertion,
            _ => Allele::OtherSymbol,
        });
    }
    if text.contains(['[', ']']) || text.starts_with('.') || text.ends_with('.') {
        return Ok(Allele::Breakend {
            before_anchor: text.starts_with(['[', ']', '.']),
        });
    }
    if is_sequence(text) {
        return Ok(Allele::Sequence(text.as_bytes()));
    }
    Err(invalid(format!("invalid VCF ALT allele {text:?}")))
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
    let mut end = None;
    let mut lengths = None;
    for field in info.split(';') {
        if let Some(value) = field.strip_prefix("END=") {
            if end.replace(value).is_some() {
                return Err(invalid("duplicate VCF INFO/END"));
            }
        } else if let Some(value) = field.strip_prefix("SVLEN=")
            && lengths.replace(value).is_some()
        {
            return Err(invalid("duplicate VCF INFO/SVLEN"));
        }
    }
    let end = end.filter(|value| *value != ".").map(number).transpose()?;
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

pub(super) fn interval(
    line: &str,
    mode: VariantOverlap,
    version: Option<&str>,
) -> Result<Interval, Error> {
    let mut fields = line.split('\t').skip(1);
    let position = number(fields.next().ok_or_else(|| invalid("missing VCF POS"))?)?;
    let start = position
        .checked_sub(1)
        .ok_or_else(|| invalid("VCF POS must be positive"))?;
    let reference = fields.nth(1).ok_or_else(|| invalid("missing VCF REF"))?;
    if !is_sequence(reference) {
        return Err(invalid("VCF REF must contain only A, C, G, T, or N"));
    }
    if mode == VariantOverlap::Position {
        return Interval::new(start, position);
    }
    let alternate = fields.next().ok_or_else(|| invalid("missing VCF ALT"))?;
    let info = fields.nth(2).ok_or_else(|| invalid("missing VCF INFO"))?;
    let (legacy_end, lengths) = geometric_info(info)?;
    let new_version = version
        .and_then(|value| value.strip_prefix("VCFv4."))
        .and_then(|value| value.parse::<u32>().ok())
        .is_some_and(|minor| minor >= 5);
    let alternate_count = alternate.split(',').count();
    let mut lengths = lengths.map(|text| text.split(','));
    if lengths
        .as_ref()
        .is_some_and(|values| values.clone().count() != alternate_count)
    {
        return Err(invalid(
            "VCF INFO/SVLEN must supply one value per ALT allele",
        ));
    }
    let mut end = add(start, reference.len() as u64)?;
    let mut affected = Vec::new();
    let mut missing_structural = 0;
    let mut allows_legacy_end = false;
    let mut reference_block = false;
    let mut unknown_symbol = false;
    let mut has_non_breakend = false;
    for text in alternate.split(',') {
        let projected = allele(text)?;
        let svlen = lengths
            .as_mut()
            .and_then(Iterator::next)
            .map(length)
            .transpose()?
            .flatten();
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
            Allele::OtherSymbol => {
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
    let mut unresolved_reference_block = false;
    if reference_block {
        let block_len = if new_version || version.is_none() {
            sample_block_length(fields)?
        } else {
            None
        };
        if let Some(length) = block_len {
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
    if let Some(stop) = legacy_end.filter(|_| has_non_breakend) {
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
    if mode == VariantOverlap::AffectedBases {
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
