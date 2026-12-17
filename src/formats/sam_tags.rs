//! Read group semantics shared by SAM text and decoded alignments.
use super::{Error, invalid};

fn group_id(value: &str) -> Result<&str, Error> {
    if value.is_empty() || value.bytes().any(|b| !(b' '..=b'~').contains(&b)) {
        return Err(invalid("invalid SAM read group identifier"));
    }
    Ok(value)
}

pub(super) fn header_group(line: &str) -> Result<&str, Error> {
    let mut fields = line
        .split('\t')
        .filter_map(|field| field.strip_prefix("ID:"));
    let id = fields
        .next()
        .ok_or_else(|| invalid("SAM @RG requires ID"))?;
    if fields.next().is_some() {
        return Err(invalid("duplicate SAM @RG ID field"));
    }
    group_id(id)
}

pub(super) fn record_group<'a>(
    fields: impl Iterator<Item = &'a str>,
) -> Result<Option<&'a str>, Error> {
    let mut group = None;
    for field in fields {
        if field == "RG" || field.starts_with("RG:") {
            let id = field
                .strip_prefix("RG:Z:")
                .ok_or_else(|| invalid("invalid read group tag: expected RG:Z"))?;
            if group.replace(id).is_some() {
                return Err(invalid("duplicate SAM read group tag"));
            }
        }
    }
    Ok(group)
}

pub(crate) fn validate_group(
    value: Option<&str>,
    declared: impl FnOnce(&str) -> bool,
) -> Result<Option<&str>, Error> {
    if let Some(id) = value {
        group_id(id)?;
        if !declared(id) {
            return Err(invalid(format!(
                "read group {id:?} is absent from the SAM @RG dictionary"
            )));
        }
    }
    Ok(value)
}
