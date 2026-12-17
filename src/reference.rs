//! Canonical matching keys and reference metadata shared across input streams.
use crate::{
    Error,
    memory::{Class, Pool, Reservation},
};
use std::{
    collections::HashMap,
    sync::{Arc, Mutex},
};

#[derive(Debug, Clone, Default)]
pub(crate) struct Identity {
    pub(crate) assembly: String,
    pub(crate) md5: String,
    pub(crate) topology: String,
}

#[derive(Debug, Default)]
struct Metadata {
    lengths: HashMap<String, u64>,
    assembly: Option<String>,
    identities: HashMap<String, Identity>,
    charge: Option<Reservation>,
}

/// A dictionary belongs to one operation. Names are resolved by a single
/// explicit alias lookup. Matching names alone do not establish assembly identity.
#[derive(Debug, Default)]
pub struct ReferenceDictionary {
    aliases: Arc<HashMap<String, String>>,
    metadata: Mutex<Metadata>,
    pool: Pool,
}

impl ReferenceDictionary {
    pub fn new(aliases: Arc<HashMap<String, String>>) -> Result<Self, Error> {
        for (name, target) in aliases.iter() {
            if name.is_empty()
                || target.is_empty()
                || aliases.get(target).is_some_and(|next| next != target)
            {
                return Err(Error::Invalid(format!(
                    "invalid or chained reference alias {name:?}"
                )));
            }
        }
        Ok(Self {
            aliases,
            ..Self::default()
        })
    }

    /// Install a shared budget before the dictionary is used.
    pub fn with_memory_limit(mut self, limit: usize, alias_bytes: usize) -> Result<Self, Error> {
        let metadata = self.metadata.get_mut().unwrap();
        if !metadata.lengths.is_empty()
            || !metadata.identities.is_empty()
            || metadata.assembly.is_some()
        {
            return Err(Error::Invalid(
                "cannot replace a live dictionary budget".into(),
            ));
        }
        self.pool = Pool::new(limit);
        metadata.charge = Some(self.pool.reserve(Class::Index, alias_bytes)?);
        Ok(self)
    }

    pub fn memory(&self) -> &Pool {
        &self.pool
    }

    pub fn canonical<'a>(&'a self, name: &'a str) -> &'a str {
        self.aliases.get(name).map_or(name, String::as_str)
    }

    pub(crate) fn has_length(&self, name: &str) -> bool {
        self.metadata
            .lock()
            .is_ok_and(|m| m.lengths.contains_key(self.canonical(name)))
    }

    /// Check a full record span against a known canonical reference length.
    pub fn check_bounds(
        &self,
        name: &str,
        span: crate::Interval,
        required: bool,
    ) -> Result<(), Error> {
        let name = self.canonical(name);
        let meta = self
            .metadata
            .lock()
            .map_err(|_| Error::Invalid("reference dictionary unavailable".into()))?;
        match meta.lengths.get(name) {
            Some(&length) if span.end() > length => Err(Error::Invalid(format!(
                "interval {name}:{}-{} exceeds reference length {length}",
                span.start(),
                span.end()
            ))),
            None if required => Err(Error::Invalid(format!("unknown reference {name:?}"))),
            _ => Ok(()),
        }
    }

    pub fn has_aliases(&self) -> bool {
        !self.aliases.is_empty()
    }

    /// Reject incompatible declarations. Unknown lengths and assemblies stay unknown.
    pub fn declare(
        &self,
        name: &str,
        length: Option<u64>,
        assembly: Option<&str>,
    ) -> Result<(), Error> {
        self.declare_sequence(name, length, assembly, None, None)
    }

    /// A declaration without a name constrains the entire assembly.
    pub fn declare_sequence(
        &self,
        name: &str,
        length: Option<u64>,
        assembly: Option<&str>,
        md5: Option<&str>,
        topology: Option<&str>,
    ) -> Result<(), Error> {
        let name = self.canonical(name);
        if md5.is_some_and(|s| s.len() != 32 || !s.bytes().all(|b| b.is_ascii_hexdigit()))
            || topology.is_some_and(|s| !matches!(s, "linear" | "circular"))
            || assembly.is_some_and(|s| s.chars().any(char::is_control))
        {
            return Err(Error::Invalid(format!(
                "invalid reference identity for {name:?}"
            )));
        }
        let mut meta = self
            .metadata
            .lock()
            .map_err(|_| Error::Invalid("reference dictionary unavailable".into()))?;
        if let Some(length) = length
            && let Some(old) = meta.lengths.get(name)
            && *old != length
        {
            return Err(Error::Invalid(format!(
                "conflicting reference lengths for {name:?}: {old} and {length}"
            )));
        }
        if let Some(id) = assembly.filter(|s| !s.is_empty()) {
            if let Some(old) = &meta.assembly
                && old != id
            {
                return Err(Error::Invalid(format!(
                    "conflicting genome assemblies {old:?} and {id:?}"
                )));
            }
            if name.is_empty()
                && meta
                    .identities
                    .values()
                    .any(|s| !s.assembly.is_empty() && s.assembly != id)
            {
                return Err(Error::Invalid("conflicting genome assemblies".into()));
            }
            if name.is_empty() && meta.assembly.is_none() {
                if let Some(charge) = &mut meta.charge {
                    charge.grow(id.len())?;
                }
                meta.assembly = Some(id.to_owned());
            }
        }
        if !name.is_empty()
            && (assembly.is_some_and(|s| !s.is_empty()) || md5.is_some() || topology.is_some())
        {
            let mut identity = meta.identities.get(name).cloned().unwrap_or_default();
            let mut bytes = if meta.identities.contains_key(name) {
                0
            } else {
                160 + name.len()
            };
            for (slot, value, label) in [
                (&mut identity.assembly, assembly, "genome assemblies"),
                (&mut identity.md5, md5, "reference M5 checksums"),
                (&mut identity.topology, topology, "reference topologies"),
            ] {
                if let Some(s) = value.filter(|s| !s.is_empty()) {
                    if !slot.is_empty()
                        && slot != s
                        && !(label == "reference M5 checksums" && slot.eq_ignore_ascii_case(s))
                    {
                        return Err(Error::Invalid(format!("conflicting {label} for {name:?}")));
                    }
                    if slot.is_empty() {
                        bytes += s.len();
                        slot.push_str(s);
                    }
                }
            }
            identity.md5.make_ascii_lowercase();
            if let Some(charge) = &mut meta.charge {
                charge.grow(bytes)?;
            }
            meta.identities.insert(name.into(), identity);
        }
        if let Some(length) = length
            && !meta.lengths.contains_key(name)
        {
            if let Some(charge) = &mut meta.charge {
                charge.grow(128 + name.len())?;
            }
            meta.lengths.insert(name.to_owned(), length);
        }
        Ok(())
    }

    /// Fingerprint sorted, length-prefixed alias pairs independently of input order.
    pub fn alias_fingerprint(&self) -> (usize, u32) {
        let mut pairs: Vec<_> = self.aliases.iter().collect();
        pairs.sort_unstable();
        let mut hash = crc32fast::Hasher::new();
        for (key, value) in pairs {
            for field in [key, value] {
                hash.update(&(field.len() as u64).to_le_bytes());
                hash.update(field.as_bytes());
            }
        }
        (self.aliases.len(), hash.finalize())
    }

    pub(crate) fn lengths(&self) -> Result<Vec<(String, u64)>, Error> {
        let state = self
            .metadata
            .lock()
            .map_err(|_| Error::Invalid("reference dictionary unavailable".into()))?;
        let mut sorted: Vec<_> = state
            .lengths
            .iter()
            .map(|(name, length)| (name.clone(), *length))
            .collect();
        sorted.sort_unstable();
        Ok(sorted)
    }

    pub(crate) fn identities(&self) -> Result<Vec<(String, Identity)>, Error> {
        let state = self
            .metadata
            .lock()
            .map_err(|_| Error::Invalid("reference dictionary unavailable".into()))?;
        let mut rows: Vec<_> = state
            .identities
            .iter()
            .map(|(k, v)| (k.clone(), v.clone()))
            .collect();
        rows.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        Ok(rows)
    }

    pub fn assembly(&self) -> Result<Option<String>, Error> {
        self.metadata
            .lock()
            .map(|state| state.assembly.clone())
            .map_err(|_| Error::Invalid("reference dictionary unavailable".into()))
    }

    pub(crate) fn header(
        &self,
        format: crate::formats::Format,
        line: &str,
    ) -> Result<Option<String>, Error> {
        use crate::formats::Format;
        let (name, length, assembly, md5, topology) = match format {
            Format::Sam if line.starts_with("@SQ\t") => {
                let get = |key: &str| line.split('\t').find_map(|part| part.strip_prefix(key));
                (get("SN:"), get("LN:"), get("AS:"), get("M5:"), get("TP:"))
            }
            Format::Vcf if line.starts_with("##contig=<") => {
                let fields =
                    vcf_header_fields(line, "contig")?.expect("matched VCF contig declaration");
                (
                    fields.get("ID").copied(),
                    fields.get("length").copied(),
                    fields.get("assembly").copied(),
                    fields.get("md5").copied(),
                    None,
                )
            }
            _ => return Ok(None),
        };
        let name = name
            .filter(|s| !s.is_empty())
            .ok_or_else(|| Error::Invalid("missing reference name in header".into()))?;
        let length = length
            .map(str::parse)
            .transpose()
            .map_err(|_| Error::Invalid(format!("invalid reference length for {name:?}")))?;
        self.declare_sequence(name, length, assembly, md5, topology)?;
        Ok(Some(self.canonical(name).to_owned()))
    }
}

/// Parse a structured VCF declaration without imposing any attribute order.
pub fn vcf_header_fields<'a>(
    line: &'a str,
    kind: &str,
) -> Result<Option<HashMap<&'a str, &'a str>>, Error> {
    let Some(line) = line
        .strip_prefix("##")
        .and_then(|line| line.strip_prefix(kind))
    else {
        return Ok(None);
    };
    let Some(body) = line.strip_prefix('=') else {
        return Ok(None);
    };
    let invalid = || Error::Invalid(format!("invalid structured VCF {kind} declaration"));
    let body = body
        .strip_prefix('<')
        .and_then(|value| value.strip_suffix('>'))
        .ok_or_else(invalid)?;
    let mut fields = HashMap::new();
    let mut quoted = false;
    let mut escaped = false;
    for field in body.split(|ch| {
        if escaped {
            escaped = false;
            return false;
        }
        if quoted && ch == '\\' {
            escaped = true;
            return false;
        }
        if ch == '"' {
            quoted = !quoted;
        }
        ch == ',' && !quoted
    }) {
        let (key, value) = field.split_once('=').ok_or_else(invalid)?;
        let key = key.trim();
        let value = value.trim();
        let value = if let Some(quoted) = value.strip_prefix('"') {
            quoted.strip_suffix('"').ok_or_else(invalid)?
        } else if value.contains('"') {
            return Err(invalid());
        } else {
            value
        };
        if key.is_empty() || fields.insert(key, value).is_some() {
            return Err(invalid());
        }
    }
    if quoted || escaped {
        return Err(invalid());
    }
    Ok(Some(fields))
}
