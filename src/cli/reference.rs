use super::*;

/// Resolve names against the original directory, including indexes built
/// without aliases. Local directory positions have no meaning across files.
pub(super) struct IndexKeys<'a> {
    names: HashMap<&'a str, &'a str>,
}

impl<'a> IndexKeys<'a> {
    pub(super) fn new(args: &'a Args, index: &'a PersistentIndex) -> Result<Self, Error> {
        check_index(args, index, false)?;
        let mut names = HashMap::new();
        if args.references.has_aliases() {
            for stored in index.contig_names() {
                let name = args.references.canonical(stored);
                if names.insert(name, stored).is_some() {
                    return Err(invalid(format!("ambiguous index alias for {name:?}")));
                }
            }
        }
        Ok(Self { names })
    }

    pub(super) fn lookup<'b>(&'b self, key: &'b str) -> &'b str {
        self.names.get(key).copied().unwrap_or(key)
    }
}

pub(super) fn check_index(
    args: &Args,
    index: &PersistentIndex,
    inspecting: bool,
) -> Result<(), Error> {
    if args.has("--assembly") && index.assembly().is_empty() {
        return Err(invalid("index has no assembly label to verify"));
    }
    args.references.declare("", None, Some(index.assembly()))?;
    let format = index.schema().map(|s| s.0);
    let explicit = if args.has("-a") {
        args.get("--b-format")
    } else {
        args.get("--format")
    };
    if let Some(expected) = explicit
        && format != Some(expected.parse()?)
    {
        return Err(invalid("requested format does not match the index schema"));
    }
    let policy = index.projection();
    // In a join an option can apply solely to the non-indexed A input.
    if let Some(value) = args.get("--variant-overlap")
        && (!args.has("-a") || format.is_none_or(|f| f == Format::Vcf))
        && policy.and_then(|p| p.variant_overlap) != Some(value.parse()?)
    {
        return Err(invalid(
            "index has unknown or conflicting --variant-overlap; rebuild the index",
        ));
    }
    if args.has("--columns")
        && (!args.has("-a") || format.is_none_or(|f| f == Format::Tsv))
        && policy.and_then(|p| p.columns) != Some(args.tsv_columns)
    {
        return Err(invalid(
            "index has unknown or conflicting --columns; rebuild the index",
        ));
    }
    if let Some(policy) = policy
        && policy.aliases.0 != 0
        && (!inspecting || args.has("--aliases"))
        && args.references.alias_fingerprint() != policy.aliases
    {
        return Err(invalid("index requires the original --aliases dictionary"));
    }
    index.register_identities(&args.references)?;
    for (name, length) in index.reference_lengths() {
        args.references.declare(name, Some(length), None)?;
    }
    Ok(())
}

pub(super) fn describe(index: &PersistentIndex, out: Output<'_>) -> Result<(), Error> {
    use kira_intervals::formats::VariantOverlap;
    writeln!(out, "index_version\t{}", index.version())?;
    let Some(policy) = index.projection() else {
        writeln!(out, "projection_version\tunknown")?;
        return Ok(());
    };
    writeln!(
        out,
        "projection_version\t{}\ncoordinates\tzero-based-half-open-u64",
        policy.version
    )?;
    if let Some(mode) = policy.variant_overlap {
        let value = match mode {
            VariantOverlap::Position => "pos",
            VariantOverlap::RecordSpan => "record",
            VariantOverlap::AffectedBases => "affected",
        };
        writeln!(out, "variant_overlap\t{value}")?;
    }
    if let Some(c) = policy.columns {
        write!(
            out,
            "columns\t{},{},{}",
            c.contig + 1,
            c.start + 1,
            c.end + 1
        )?;
        if let Some(strand) = c.strand {
            write!(out, ",{}", strand + 1)?;
        }
        writeln!(out)?;
    }
    writeln!(
        out,
        "alias_count\t{}\nalias_crc32\t{:08x}\nreference_count\t{}",
        policy.aliases.0, policy.aliases.1, policy.length_count
    )?;
    for (name, length) in index.reference_lengths() {
        writeln!(out, "reference_length\t{name}\t{length}")?;
    }
    index.visit_reference_identities(|[name, assembly, md5, topology]| {
        writeln!(
            out,
            "reference_identity\t{name}\t{assembly}\t{md5}\t{topology}\tdeclared"
        )?;
        Ok(())
    })?;
    Ok(())
}
