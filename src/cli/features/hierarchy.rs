use super::*;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    Gene,
    Transcript,
    Exon,
    Cds,
    Utr,
}

impl Kind {
    fn parse(feature: &str, profile: Profile) -> Option<Self> {
        Some(match feature {
            "gene" | "pseudogene" => Self::Gene,
            "transcript" | "mRNA" | "pseudogenic_transcript" => Self::Transcript,
            "exon" => Self::Exon,
            "pseudogenic_exon" if profile == Profile::Refseq => Self::Exon,
            "C_gene_segment" | "D_gene_segment" | "J_gene_segment" | "V_gene_segment"
                if profile == Profile::Refseq =>
            {
                Self::Transcript
            }
            "CDS" => Self::Cds,
            "UTR" | "five_prime_UTR" | "three_prime_UTR" => Self::Utr,
            name if name.ends_with("RNA") => Self::Transcript,
            _ => return None,
        })
    }

    fn parent(self) -> Option<Self> {
        match self {
            Self::Gene => None,
            Self::Transcript => Some(Self::Gene),
            _ => Some(Self::Transcript),
        }
    }

    fn is_model(self) -> bool {
        matches!(self, Self::Gene | Self::Transcript)
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Profile {
    Strict,
    Refseq,
    Ensembl,
}
impl Profile {
    fn includes(self, child: Kind, parent: &Node) -> bool {
        child.parent() == Some(parent.kind)
            || (self == Self::Refseq
                && parent.kind == Kind::Gene
                && (child == Kind::Cds || (child == Kind::Exon && parent.pseudogene)))
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Missing {
    Error,
    Infer,
    Skip,
}

#[derive(Clone, PartialEq, Eq, PartialOrd, Ord)]
enum Key {
    Gff(String),
    Gene(String),
    Transcript(String),
    Protein(String, String),
    Anonymous(usize),
}

impl Key {
    fn name(&self) -> &str {
        match self {
            Self::Gff(id) | Self::Gene(id) | Self::Transcript(id) => id,
            Self::Protein(_, id) => id,
            Self::Anonymous(_) => "<anonymous>",
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct CodingPart {
    span: Interval,
    phase: u8,
    exception: bool,
}

#[derive(Default)]
struct Geometry {
    contig: String,
    strand: Option<Strand>,
    span: Option<Interval>,
    exons: Vec<Interval>,
    cds: Vec<Interval>,
    utr: Vec<Interval>,
    phases: Vec<CodingPart>,
}

impl Geometry {
    fn observe(&mut self, contig: &str, strand: Strand, span: Interval) -> Result<(), Error> {
        if self.span.is_some() && self.contig != contig {
            return Err(invalid("annotation model spans multiple contigs"));
        }
        if strand != Strand::Unknown {
            if self.strand.is_some_and(|previous| previous != strand) {
                return Err(invalid("annotation model has inconsistent strands"));
            }
            self.strand = Some(strand);
        }
        if self.span.is_none() {
            self.contig = contig.to_owned();
        }
        self.span = Some(match self.span {
            Some(prior) => {
                Interval::new(prior.start().min(span.start()), prior.end().max(span.end()))?
            }
            None => span,
        });
        Ok(())
    }

    fn absorb(
        &mut self,
        other: &Self,
        declared: Option<Interval>,
        memory: &mut Reservation,
        project: bool,
        phases: bool,
    ) -> Result<(), Error> {
        if let Some(span) = other.span {
            if declared.is_some_and(|p| p.start() > span.start() || p.end() < span.end()) {
                return Err(invalid("annotation child extends outside parent"));
            }
            if self.span.is_none() {
                memory.grow(other.contig.len())?;
            }
            self.observe(&other.contig, other.strand.unwrap_or(Strand::Unknown), span)?;
        }
        if !project {
            return Ok(());
        }
        let count = other.exons.len() + other.cds.len() + other.utr.len();
        memory.grow(count.saturating_mul(2 * size_of::<Interval>()))?;
        self.exons.extend_from_slice(&other.exons);
        self.cds.extend_from_slice(&other.cds);
        self.utr.extend_from_slice(&other.utr);
        if phases {
            memory.grow(
                other
                    .phases
                    .len()
                    .saturating_mul(2 * size_of::<CodingPart>()),
            )?;
            self.phases.extend_from_slice(&other.phases);
        }
        Ok(())
    }

    fn merge_parts(&mut self) {
        self.exons = merge(std::mem::take(&mut self.exons), 0);
        self.cds = merge(std::mem::take(&mut self.cds), 0);
        self.utr = merge(std::mem::take(&mut self.utr), 0);
    }

    fn validate_coding(&mut self, profile: Profile, check_utr: bool) -> Result<(), Error> {
        if profile == Profile::Strict {
            return Ok(());
        }
        if check_utr
            && kira_intervals::blocks::block_intersections(&self.cds, &self.utr)
                .next()
                .is_some()
        {
            return Err(invalid("annotation CDS overlaps UTR within a transcript"));
        }
        self.phases.sort_unstable();
        let mut kept = 0;
        for index in 0..self.phases.len() {
            let part = self.phases[index];
            if kept != 0 && self.phases[kept - 1].span == part.span {
                let previous = &mut self.phases[kept - 1];
                if previous.phase != part.phase {
                    return Err(invalid(
                        "conflicting annotation CDS phase for duplicate segment",
                    ));
                }
                previous.exception |= part.exception;
            } else {
                self.phases[kept] = part;
                kept += 1;
            }
        }
        self.phases.truncate(kept);
        let minus = self.strand == Some(Strand::Minus);
        if minus {
            self.phases.reverse();
        }
        for parts in self.phases.windows(2) {
            let (previous, next) = (parts[0], parts[1]);
            let exception = profile == Profile::Refseq && (previous.exception || next.exception);
            if previous.span.intersection(next.span).is_some() {
                if exception {
                    continue;
                }
                return Err(invalid("overlapping CDS phase segments"));
            }
            let gap = if minus {
                previous.span.start() - next.span.end()
            } else {
                next.span.start() - previous.span.end()
            };
            if exception && (1..=2).contains(&gap) {
                continue;
            }
            let expected = (3 + u64::from(previous.phase) - previous.span.len() % 3) % 3;
            if u64::from(next.phase) != expected {
                return Err(invalid("inconsistent annotation CDS phase across segments"));
            }
        }
        Ok(())
    }

    fn validate_parts(&self) -> Result<(), Error> {
        for parts in [&self.cds, &self.utr] {
            let mut exons = self.exons.iter().peekable();
            for interval in parts {
                while exons
                    .peek()
                    .is_some_and(|exon| exon.end() <= interval.start())
                {
                    exons.next();
                }
                if !exons.peek().is_some_and(|exon| {
                    exon.start() <= interval.start() && exon.end() >= interval.end()
                }) {
                    return Err(invalid("annotation CDS or UTR lies outside exons"));
                }
            }
        }
        Ok(())
    }
}

struct Node {
    kind: Kind,
    pseudogene: bool,
    parents: Vec<Key>,
    children: usize,
    declared: Option<Interval>,
    geometry: Geometry,
    memory: Reservation,
}

impl Node {
    fn new(kind: Kind, key: &Key, parents: Vec<Key>, pool: &Pool) -> Result<Self, Error> {
        let bytes = 512 + 2 * key.name().len() + parents.iter().map(key_cost).sum::<usize>();
        Ok(Self {
            kind,
            pseudogene: false,
            parents,
            children: 0,
            declared: None,
            geometry: Geometry::default(),
            memory: pool.reserve(Class::Active, bytes)?,
        })
    }

    fn add(
        &mut self,
        contig: &str,
        strand: Strand,
        interval: Interval,
        phase: Option<CodingPart>,
    ) -> Result<(), Error> {
        if self.kind.is_model() && self.declared.replace(interval).is_some() {
            return Err(invalid("duplicate annotation model identifier"));
        }
        if self.geometry.span.is_none() {
            self.memory.grow(contig.len())?;
        }
        if !self.kind.is_model() {
            self.memory.grow(4 * size_of::<Interval>())?;
        }
        if let Some(phase) = phase {
            self.memory.grow(4 * size_of::<CodingPart>())?;
            self.geometry.phases.push(phase);
        }
        self.geometry.observe(contig, strand, interval)?;
        match self.kind {
            Kind::Exon => self.geometry.exons.push(interval),
            Kind::Cds => self.geometry.cds.push(interval),
            Kind::Utr => self.geometry.utr.push(interval),
            _ => {}
        }
        Ok(())
    }
}

fn key_cost(key: &Key) -> usize {
    96 + 2 * key.name().len()
}

fn valid_id(value: String) -> Result<String, Error> {
    if value.is_empty() || value.bytes().any(|b| b.is_ascii_control()) {
        return Err(invalid("invalid annotation identifier"));
    }
    Ok(value)
}

fn gff_id(value: &str) -> Result<String, Error> {
    let mut bytes = value.as_bytes().iter().copied();
    let mut decoded = Vec::with_capacity(value.len());
    while let Some(byte) = bytes.next() {
        if byte == b'%' {
            let digit = |b: Option<u8>| b.and_then(|b| (b as char).to_digit(16));
            let hi = digit(bytes.next()).ok_or_else(|| invalid("invalid GFF3 percent escape"))?;
            let lo = digit(bytes.next()).ok_or_else(|| invalid("invalid GFF3 percent escape"))?;
            decoded.push((hi * 16 + lo) as u8);
        } else {
            decoded.push(byte);
        }
    }
    valid_id(String::from_utf8(decoded).map_err(|_| invalid("GFF3 identifier is not UTF-8"))?)
}

fn gff_keys(attributes: &str, line: usize) -> Result<(Key, Vec<Key>), Error> {
    let mut id = None;
    let mut parents = None;
    for field in attributes.split(';') {
        if let Some(value) = field.strip_prefix("ID=")
            && (value.contains(',') || id.replace(Key::Gff(gff_id(value)?)).is_some())
        {
            return Err(invalid("GFF3 ID must have one value"));
        }
        if let Some(value) = field.strip_prefix("Parent=") {
            let keys = value
                .split(',')
                .map(|id| gff_id(id).map(Key::Gff))
                .collect::<Result<Vec<_>, _>>()?;
            if parents.replace(keys).is_some() {
                return Err(invalid("duplicate GFF3 Parent attribute"));
            }
        }
    }
    Ok((
        id.unwrap_or(Key::Anonymous(line)),
        parents.unwrap_or_default(),
    ))
}

#[derive(Default)]
struct GtfIds {
    gene: Option<Key>,
    transcript: Option<Key>,
    protein: Option<String>,
}

fn gtf_ids(mut attributes: &str) -> Result<GtfIds, Error> {
    let mut ids = GtfIds::default();
    while !attributes.trim().is_empty() && attributes.trim() != "." {
        attributes = attributes.trim_start();
        let split = attributes
            .find(char::is_whitespace)
            .ok_or_else(|| invalid("invalid GTF attribute"))?;
        let (key, remainder) = attributes.split_at(split);
        let mut value = String::new();
        let remainder = remainder.trim_start();
        if let Some(quoted) = remainder.strip_prefix('"') {
            let mut chars = quoted.char_indices();
            let end = loop {
                match chars.next() {
                    Some((end, '"')) => break end,
                    Some((_, '\\')) => {
                        let (_, next) = chars
                            .next()
                            .ok_or_else(|| invalid("unterminated GTF attribute"))?;
                        value.push(next);
                    }
                    Some((_, next)) => value.push(next),
                    None => return Err(invalid("unterminated GTF attribute")),
                }
            };
            attributes = quoted[end + 1..].trim_start();
        } else {
            let end = remainder.find(';').unwrap_or(remainder.len());
            value.push_str(remainder[..end].trim_end());
            attributes = &remainder[end..];
            if matches!(key, "gene_id" | "transcript_id" | "protein_id") {
                return Err(invalid("GTF model identifiers must be quoted"));
            }
        }
        if !attributes.is_empty() {
            attributes = attributes
                .strip_prefix(';')
                .ok_or_else(|| invalid("expected GTF attribute separator"))?;
        }
        let duplicate = match key {
            "gene_id" => ids.gene.replace(Key::Gene(valid_id(value)?)).is_some(),
            "transcript_id" => ids
                .transcript
                .replace(Key::Transcript(valid_id(value)?))
                .is_some(),
            "protein_id" if !value.is_empty() => ids.protein.replace(valid_id(value)?).is_some(),
            _ => false,
        };
        if duplicate {
            return Err(invalid("duplicate GTF model identifier attribute"));
        }
    }
    Ok(ids)
}

pub(in crate::cli) fn transform_keys(
    format: Format,
    attributes: &str,
) -> Result<(Option<String>, Vec<String>), Error> {
    if format == Format::Gff {
        let (id, parents) = gff_keys(attributes, 0)?;
        let id = match id {
            Key::Gff(id) => Some(id),
            _ => None,
        };
        Ok((
            id,
            parents
                .into_iter()
                .map(|key| key.name().to_owned())
                .collect(),
        ))
    } else {
        let ids = gtf_ids(attributes)?;
        let keys = ids
            .gene
            .into_iter()
            .chain(ids.transcript)
            .map(|key| match key {
                Key::Gene(name) => format!("gene:{name}"),
                Key::Transcript(name) => format!("transcript:{name}"),
                _ => unreachable!(),
            })
            .collect();
        Ok((None, keys))
    }
}

fn resolve(
    nodes: &mut BTreeMap<Key, Node>,
    links: &BTreeMap<Key, Key>,
    missing: Missing,
    pool: &Pool,
) -> Result<(), Error> {
    let mut temporary = pool.empty(Class::Scratch);
    let mut missing_keys = BTreeMap::new();
    for node in nodes.values() {
        for parent in &node.parents {
            if !nodes.contains_key(parent) {
                match missing {
                    Missing::Error => {
                        return Err(invalid(format!(
                            "missing annotation parent {:?}",
                            parent.name()
                        )));
                    }
                    Missing::Infer => {
                        let kind = node
                            .kind
                            .parent()
                            .ok_or_else(|| invalid("gene cannot have a parent"))?;
                        if !missing_keys.contains_key(parent) {
                            temporary.grow(key_cost(parent))?;
                        }
                        if missing_keys
                            .insert(parent.clone(), kind)
                            .is_some_and(|old| old != kind)
                        {
                            return Err(invalid(
                                "incompatible types for inferred annotation parent",
                            ));
                        }
                    }
                    Missing::Skip => {}
                }
            }
        }
    }
    if missing == Missing::Infer {
        for (key, kind) in missing_keys {
            let parents = links.get(&key).cloned().into_iter().collect();
            let node = Node::new(kind, &key, parents, pool)?;
            nodes.insert(key, node);
        }
        for gene in links.values() {
            if !nodes.contains_key(gene) {
                nodes.insert(gene.clone(), Node::new(Kind::Gene, gene, vec![], pool)?);
            }
        }
    } else if missing == Missing::Skip {
        temporary.resize(nodes.keys().map(key_cost).sum())?;
        let declared: std::collections::BTreeSet<_> = nodes.keys().cloned().collect();
        for node in nodes.values_mut() {
            node.parents.retain(|key| declared.contains(key));
        }
    }
    temporary.resize(nodes.values().flat_map(|n| &n.parents).map(key_cost).sum())?;
    let edges: Vec<_> = nodes
        .values()
        .flat_map(|n| n.parents.iter().cloned())
        .collect();
    for parent in edges {
        nodes.get_mut(&parent).expect("parent resolved").children += 1;
    }
    Ok(())
}

pub(super) fn run(args: &Args, out: Output<'_>) -> Result<(), Error> {
    let path = args.input()?;
    let format = match args.get("--annotation-format") {
        None if Format::infer(path).is_ok_and(|format| format == Format::Gtf) => Format::Gtf,
        None | Some("gff3") => Format::Gff,
        Some("gtf") => Format::Gtf,
        _ => return Err(invalid("--annotation-format expects gff3 or gtf")),
    };
    let model = match args.get("--model") {
        None | Some("transcript") => Kind::Transcript,
        Some("gene") => Kind::Gene,
        _ => return Err(invalid("--model expects transcript or gene")),
    };
    let profile = match args.get("--annotation-profile").unwrap_or("strict") {
        "strict" => Profile::Strict,
        "refseq" => Profile::Refseq,
        "ensembl" => Profile::Ensembl,
        _ => {
            return Err(invalid(
                "--annotation-profile expects strict, refseq or ensembl",
            ));
        }
    };
    if (profile == Profile::Refseq && format != Format::Gff)
        || (profile == Profile::Ensembl && format != Format::Gtf)
    {
        return Err(invalid(
            "the refseq profile expects GFF3 and the ensembl profile expects GTF",
        ));
    }
    let missing = match args.get("--missing-parent") {
        None | Some("error") => Missing::Error,
        Some("infer") => Missing::Infer,
        Some("skip") => Missing::Skip,
        _ => return Err(invalid("--missing-parent expects error, infer or skip")),
    };
    let reader = args.configured_reader(open_text(path, args.buffer()?)?, format)?;
    let mut nodes = BTreeMap::<Key, Node>::new();
    let mut links = BTreeMap::<Key, Key>::new();
    let pool = args.memory();
    let mut link_memory = pool.empty(Class::Active);
    for (line, row) in records(reader).enumerate() {
        let row = row?;
        let mut fields = row.payload.split('\t');
        let feature = fields.nth(2).expect("GFF or GTF record has nine columns");
        let Some(kind) = Kind::parse(feature, profile) else {
            continue;
        };
        let phase = fields.nth(4).expect("GFF or GTF record has nine columns");
        let attrs = fields.next().expect("GFF or GTF record has nine columns");
        let phase = if kind == Kind::Cds && profile != Profile::Strict {
            let phase = phase
                .parse::<u8>()
                .ok()
                .filter(|&value| value <= 2)
                .ok_or_else(|| invalid("annotation CDS phase must be 0, 1 or 2"))?;
            let exception = profile == Profile::Refseq
                && attrs.split(';').any(|field| {
                    let Some(value) = field.strip_prefix("exception=") else {
                        return false;
                    };
                    matches!(
                        value,
                        "ribosomal slippage"
                            | "ribosomal%20slippage"
                            | "unclassified translation discrepancy"
                            | "unclassified%20translation%20discrepancy"
                            | "annotated by transcript or proteomic data"
                            | "annotated%20by%20transcript%20or%20proteomic%20data"
                    )
                });
            Some(CodingPart {
                span: row.interval,
                phase,
                exception,
            })
        } else {
            None
        };
        let (id, mut parents) = if format == Format::Gff {
            gff_keys(attrs, line)?
        } else {
            let GtfIds {
                gene,
                transcript,
                protein,
            } = gtf_ids(attrs)?;
            if let (Some(transcript), Some(gene)) = (&transcript, &gene) {
                if let Some(old) = links.get(transcript) {
                    if old != gene {
                        return Err(invalid("GTF transcript references multiple genes"));
                    }
                } else {
                    link_memory.grow(key_cost(transcript) + key_cost(gene))?;
                    links.insert(transcript.clone(), gene.clone());
                }
            }
            match kind {
                Kind::Gene => (gene.ok_or_else(|| invalid("missing GTF gene_id"))?, vec![]),
                Kind::Transcript => (
                    transcript.ok_or_else(|| invalid("missing GTF transcript_id"))?,
                    gene.into_iter().collect(),
                ),
                _ => {
                    let id = if kind == Kind::Cds && profile != Profile::Strict {
                        protein.and_then(|protein| {
                            transcript.as_ref().map(|transcript| {
                                Key::Protein(transcript.name().to_owned(), protein)
                            })
                        })
                    } else {
                        None
                    };
                    (
                        id.unwrap_or(Key::Anonymous(line)),
                        transcript.into_iter().collect(),
                    )
                }
            }
        };
        if kind.is_model() && matches!(id, Key::Anonymous(_)) {
            return Err(invalid("missing annotation model ID"));
        }
        if !kind.is_model() && parents.is_empty() {
            if missing == Missing::Skip {
                continue;
            }
            return Err(invalid("annotation part has no parent identifier"));
        }
        parents.sort_unstable();
        parents.dedup();
        let node = match nodes.entry(id) {
            std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
            std::collections::btree_map::Entry::Vacant(entry) => {
                let node = Node::new(kind, entry.key(), parents.clone(), pool)?;
                entry.insert(node)
            }
        };
        if node.kind != kind || node.parents != parents {
            return Err(invalid("inconsistent annotation rows with the same ID"));
        }
        node.pseudogene |= feature == "pseudogene";
        node.add(&row.contig, row.strand, row.interval, phase)?;
    }
    for (transcript, gene) in &links {
        if let Some(node) = nodes.get_mut(transcript)
            && node.parents.is_empty()
        {
            node.memory.grow(key_cost(gene))?;
            node.parents.push(gene.clone());
        }
    }
    resolve(&mut nodes, &links, missing, pool)?;
    drop(links);
    drop(link_memory);
    // Node reservations include one queued copy of their key.
    let mut ready: Vec<_> = nodes
        .iter()
        .filter(|(_, n)| n.children == 0)
        .map(|(k, _)| k.clone())
        .collect();
    let mut results = BTreeMap::new();
    let mut invalid_edge = false;
    let mut inferred_footprints = 0usize;
    while let Some(key) = ready.pop() {
        let mut child = nodes.remove(&key).expect("ready node exists");
        child.geometry.merge_parts();
        let named_cds = child.kind == Kind::Cds && !matches!(key, Key::Anonymous(_));
        if named_cds || matches!(child.kind, Kind::Transcript | Kind::Gene) {
            child
                .geometry
                .validate_coding(profile, child.kind == Kind::Transcript)?;
        }
        if child.kind == Kind::Transcript {
            if child.geometry.exons.is_empty() {
                // CDS and UTR can describe the exon footprint in a sparse annotation.
                child.memory.grow(
                    4 * size_of::<Interval>()
                        * (child.geometry.cds.len() + child.geometry.utr.len()),
                )?;
                let mut pieces = child.geometry.cds.clone();
                pieces.extend_from_slice(&child.geometry.utr);
                child.geometry.exons = merge(pieces, 0);
                inferred_footprints +=
                    usize::from(!child.geometry.exons.is_empty() && model == Kind::Transcript);
            }
            child.geometry.validate_parts()?;
        }
        for parent_key in &child.parents {
            let parent = nodes
                .get_mut(parent_key)
                .expect("parent processed after child");
            if profile.includes(child.kind, parent) {
                let direct_cds = parent.kind == Kind::Gene && child.kind == Kind::Cds;
                if direct_cds && !named_cds && model != Kind::Gene {
                    parent
                        .memory
                        .grow(child.geometry.phases.len() * 2 * size_of::<CodingPart>())?;
                    parent
                        .geometry
                        .phases
                        .extend_from_slice(&child.geometry.phases);
                }
                let project = parent.kind != Kind::Gene || model == Kind::Gene;
                if project && direct_cds {
                    // RefSeq can describe a coding footprint directly under the gene.
                    parent
                        .memory
                        .grow(2 * size_of::<Interval>() * child.geometry.cds.len())?;
                    parent.geometry.exons.extend_from_slice(&child.geometry.cds);
                }
                parent.geometry.absorb(
                    &child.geometry,
                    parent.declared,
                    &mut parent.memory,
                    project,
                    (parent.kind == Kind::Transcript || direct_cds) && !named_cds,
                )?;
            } else {
                invalid_edge = true;
            }
            parent.children -= 1;
            if parent.children == 0 {
                ready.push(parent_key.clone());
            }
        }
        if child.kind == model && !child.geometry.exons.is_empty() {
            child.parents = Vec::new();
            child.geometry.phases = Vec::new();
            let geometry = &child.geometry;
            child.memory.resize(
                512 + key.name().len()
                    + geometry.contig.capacity()
                    + size_of::<Interval>()
                        * (geometry.exons.capacity()
                            + geometry.cds.capacity()
                            + geometry.utr.capacity()),
            )?;
            results.insert(key, child);
        }
    }
    if !nodes.is_empty() {
        return Err(invalid("cycle in annotation parent graph"));
    }
    if invalid_edge {
        return Err(invalid("invalid gene, transcript or feature parent type"));
    }
    for (id, model) in results {
        write_model(out, id.name(), model.geometry)?;
    }
    if profile != Profile::Strict && args.has("--verbose") && !args.has("--quiet") {
        eprintln!("annotation_inferred_transcript_footprints={inferred_footprints}");
    }
    Ok(())
}

fn write_model(out: Output<'_>, name: &str, geometry: Geometry) -> Result<(), Error> {
    let start = geometry.exons[0].start();
    let end = geometry.exons.last().unwrap().end();
    let (thick_start, thick_end) = match (geometry.cds.first(), geometry.cds.last()) {
        (Some(first), Some(last)) => (first.start(), last.end()),
        _ => (start, start),
    };
    let strand = match geometry.strand {
        Some(Strand::Plus) => "+",
        Some(Strand::Minus) => "-",
        _ => ".",
    };
    write!(
        out,
        "{}\t{start}\t{end}\t{name}\t0\t{strand}\t{thick_start}\t{thick_end}\t0\t{}\t",
        geometry.contig,
        geometry.exons.len()
    )?;
    for block in &geometry.exons {
        write!(out, "{},", block.len())?;
    }
    write!(out, "\t")?;
    for block in &geometry.exons {
        write!(out, "{},", block.start() - start)?;
    }
    writeln!(out)?;
    Ok(())
}
