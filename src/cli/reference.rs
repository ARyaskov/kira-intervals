use super::*;

/// Resolve names against the original directory, including indexes built
/// without aliases. Local directory positions have no meaning across files.
pub(super) struct IndexKeys<'a> {
    names: HashMap<&'a str, &'a str>,
}

impl<'a> IndexKeys<'a> {
    pub(super) fn new(args: &'a Args, index: &'a PersistentIndex) -> Result<Self, Error> {
        if args.has("--assembly") && index.assembly().is_empty() {
            return Err(invalid("index has no assembly label to verify"));
        }
        args.references.declare("", None, Some(index.assembly()))?;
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
