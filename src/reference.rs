//! Canonical matching keys and reference metadata shared across input streams.
use crate::{
    Error,
    memory::{Class, Pool, Reservation},
};
use std::{
    collections::HashMap,
    sync::{Arc, Mutex},
};

#[derive(Debug, Default)]
struct Metadata {
    lengths: HashMap<String, u64>,
    assembly: Option<String>,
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
        if !metadata.lengths.is_empty() || metadata.assembly.is_some() {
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
        let name = self.canonical(name);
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
            if meta.assembly.is_none() {
                if let Some(charge) = &mut meta.charge {
                    charge.grow(id.len())?;
                }
                meta.assembly = Some(id.to_owned());
            }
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
        let (name, length, assembly) = match format {
            Format::Sam if line.starts_with("@SQ\t") => {
                let get = |key: &str| line.split('\t').find_map(|part| part.strip_prefix(key));
                (get("SN:"), get("LN:"), get("AS:"))
            }
            Format::Vcf if line.starts_with("##contig=<") => {
                let attributes = line
                    .trim_start_matches("##contig=<")
                    .strip_suffix('>')
                    .ok_or_else(|| Error::Invalid("invalid VCF contig declaration".into()))?;
                let mut quoted = false;
                let mut escaped = false;
                let parts = attributes
                    .split(|ch| {
                        if escaped {
                            escaped = false;
                            return false;
                        }
                        if ch == '\\' {
                            escaped = true;
                        }
                        if ch == '"' {
                            quoted = !quoted;
                        }
                        ch == ',' && !quoted
                    })
                    .collect::<Vec<_>>();
                let get = |key: &str| {
                    parts
                        .iter()
                        .find_map(|part| part.trim().strip_prefix(key))
                        .map(|s| s.trim_matches('"'))
                };
                (get("ID="), get("length="), get("assembly="))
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
        self.declare(name, length, assembly)?;
        Ok(Some(self.canonical(name).to_owned()))
    }
}
