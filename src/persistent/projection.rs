use super::*;

const FIXED: usize = 160;
const POLICY: u16 = 1;
const HALF_OPEN: u8 = 1;

/// KINT v4 uses unsigned, zero-based, half-open coordinates.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Projection {
    pub version: u16,
    pub variant_overlap: Option<VariantOverlap>,
    pub columns: Option<TsvColumns>,
    pub aliases: (usize, u32),
    pub length_count: usize,
}

pub(super) fn encode(
    header: &mut Vec<u8>,
    format: Format,
    mode: VariantOverlap,
    columns: TsvColumns,
    references: &ReferenceDictionary,
) -> Result<(), Error> {
    header.resize(FIXED, 0);
    header[104..106].copy_from_slice(&POLICY.to_le_bytes());
    header[106] = HALF_OPEN;
    if format == Format::Vcf {
        header[107] = match mode {
            VariantOverlap::Position => 1,
            VariantOverlap::RecordSpan => 2,
            VariantOverlap::AffectedBases => 3,
        };
    }
    let (count, crc) = references.alias_fingerprint();
    header[108..112].copy_from_slice(&crc.to_le_bytes());
    put(header, 112, count);
    if format == Format::Tsv {
        for (i, column) in [
            Some(columns.contig),
            Some(columns.start),
            Some(columns.end),
            columns.strand,
        ]
        .into_iter()
        .enumerate()
        {
            if let Some(column) = column {
                put(header, 120 + i * 8, add(column, 1)?);
            }
        }
    }
    let lengths = references.lengths()?;
    put(header, 152, lengths.len());
    for (name, length) in lengths {
        if !valid_name(&name) {
            return Err(invalid("invalid reference name in projection"));
        }
        header.extend_from_slice(&(name.len() as u64).to_le_bytes());
        header.extend_from_slice(&length.to_le_bytes());
        header.extend_from_slice(name.as_bytes());
    }
    header.resize(add(header.len(), 7)? & !7, 0);
    Ok(())
}

fn valid_name(name: &str) -> bool {
    !name.is_empty() && !name.bytes().any(|byte| byte.is_ascii_control())
}

fn next_length<'a>(bytes: &mut &'a [u8]) -> Result<(&'a str, u64), Error> {
    let err = || invalid("invalid reference length table");
    let (row, rest) = bytes.split_at_checked(16).ok_or_else(err)?;
    let (name, tail) = rest.split_at_checked(read_size(row, 0)?).ok_or_else(err)?;
    *bytes = tail;
    Ok((
        std::str::from_utf8(name).map_err(|_| err())?,
        read_u64(row, 8),
    ))
}

pub(super) fn lengths(header: &[u8], count: usize) -> impl Iterator<Item = (&str, u64)> {
    let mut bytes = &header[FIXED..];
    (0..count).map(move |_| next_length(&mut bytes).expect("validated length table"))
}

pub(super) fn decode(header: &[u8], format: Format) -> Result<Projection, Error> {
    if header.len() < FIXED
        || !header.len().is_multiple_of(8)
        || header[104..106] != POLICY.to_le_bytes()
        || header[106] != HALF_OPEN
    {
        return Err(invalid("invalid or unsupported projection header"));
    }
    let variant_overlap = match (format, header[107]) {
        (Format::Vcf, 1) => Some(VariantOverlap::Position),
        (Format::Vcf, 2) => Some(VariantOverlap::RecordSpan),
        (Format::Vcf, 3) => Some(VariantOverlap::AffectedBases),
        (Format::Vcf, _) => return Err(invalid("invalid VCF projection")),
        (_, 0) => None,
        _ => return Err(invalid("unexpected VCF projection")),
    };
    let aliases = (read_size(header, 112)?, read_u32(header, 108));
    if aliases.0 == 0 && aliases.1 != 0 {
        return Err(invalid("unexpected alias checksum"));
    }
    let columns = if format == Format::Tsv {
        let required = |offset| {
            read_size(header, offset)?
                .checked_sub(1)
                .ok_or_else(|| invalid("missing TSV column"))
        };
        Some(TsvColumns {
            contig: required(120)?,
            start: required(128)?,
            end: required(136)?,
            strand: read_size(header, 144)?.checked_sub(1),
        })
    } else {
        if header[120..152] != [0; 32] {
            return Err(invalid("unexpected TSV projection"));
        }
        None
    };
    let length_count = read_size(header, 152)?;
    let mut bytes = &header[FIXED..];
    let mut previous = "";
    for _ in 0..length_count {
        let (name, _) = next_length(&mut bytes)?;
        if !valid_name(name) || previous >= name {
            return Err(invalid("invalid or unsorted reference name"));
        }
        previous = name;
    }
    if bytes.len() >= 8 || bytes.iter().any(|&byte| byte != 0) {
        return Err(invalid("invalid projection padding"));
    }
    Ok(Projection {
        version: POLICY,
        variant_overlap,
        columns,
        aliases,
        length_count,
    })
}
