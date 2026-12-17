use super::*;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum AnnotationOutput {
    Raw,
    Bed3,
    Bed6,
    Model,
}

impl AnnotationOutput {
    pub(super) fn new(args: &Args, format: Format) -> Result<Self, Error> {
        let annotation = matches!(format, Format::Gff | Format::Gtf);
        match args.get("--annotation-output") {
            None if annotation => Ok(Self::Bed6),
            None => Ok(Self::Raw),
            Some(_) if !annotation => Err(invalid("--annotation-output requires GFF3 or GTF")),
            Some("raw") => Ok(Self::Raw),
            Some("bed3") => Ok(Self::Bed3),
            Some("bed6") => Ok(Self::Bed6),
            Some("model") => Ok(Self::Model),
            Some(_) => Err(invalid(
                "expected --annotation-output bed3, bed6, raw, or model",
            )),
        }
    }

    pub(super) fn projected(self) -> bool {
        matches!(self, Self::Bed3 | Self::Bed6)
    }
}

#[derive(Default)]
struct Components(Vec<(usize, usize)>);

impl Components {
    fn insert(&mut self) -> usize {
        let index = self.0.len();
        self.0.push((index, 1));
        index
    }

    fn root(&mut self, mut index: usize) -> usize {
        while self.0[index].0 != index {
            self.0[index].0 = self.0[self.0[index].0].0;
            index = self.0[index].0;
        }
        index
    }

    fn link(&mut self, a: usize, b: usize) {
        let (mut a, mut b) = (self.root(a), self.root(b));
        if a == b {
            return;
        }
        if self.0[a].1 < self.0[b].1 {
            std::mem::swap(&mut a, &mut b);
        }
        self.0[a].1 += self.0[b].1;
        self.0[b].0 = a;
    }
}

struct Model {
    first_row: usize,
    span: Interval,
    strand: Option<Strand>,
}

pub(super) struct Models {
    rows: Vec<(Record, usize)>,
    models: BTreeMap<usize, Model>,
    _held: Reservation,
}

impl Models {
    pub(super) fn read(args: &Args, reader: Reader, format: Format) -> Result<Self, Error> {
        let mut held = args.memory().empty(Class::Active);
        let mut rows = Vec::new();
        let mut names = HashMap::<String, (usize, bool)>::new();
        let mut components = Components::default();
        for row in records(reader) {
            let row = row?;
            held.grow(384 + row.payload.len() * 3 + row.contig.len())?;
            let attributes = row
                .payload
                .split('\t')
                .nth(8)
                .expect("annotation attributes");
            let (id, parents) = crate::cli::features::transform_keys(format, attributes)?;
            let component = components.insert();
            for (key, declared) in id.into_iter().map(|id| (id, true)).chain(
                parents
                    .into_iter()
                    .map(|parent| (parent, format == Format::Gtf)),
            ) {
                let entry = names.entry(key).or_insert((component, false));
                entry.1 |= declared;
                components.link(component, entry.0);
            }
            rows.push((row, component));
        }
        if names.values().any(|(_, declared)| !declared) {
            return Err(invalid("missing annotation parent in model transform"));
        }
        let mut models = BTreeMap::<usize, Model>::new();
        for (index, (row, raw_component)) in rows.iter_mut().enumerate() {
            let component = components.root(*raw_component);
            *raw_component = component;
            let model = models.entry(component).or_insert(Model {
                first_row: index,
                span: row.interval,
                strand: Some(row.strand),
            });
            model.span = Interval::new(
                model.span.start().min(row.interval.start()),
                model.span.end().max(row.interval.end()),
            )?;
            if row.strand != Strand::Unknown {
                model.strand = match model.strand {
                    Some(Strand::Unknown) => Some(row.strand),
                    Some(strand) if strand == row.strand => model.strand,
                    _ => None,
                };
            }
        }
        for (row, component) in &rows {
            if row.contig != rows[models[component].first_row].0.contig {
                return Err(invalid("annotation model spans multiple contigs"));
            }
        }
        Ok(Self {
            rows,
            models,
            _held: held,
        })
    }

    pub(super) fn translate(
        self,
        out: Output<'_>,
        format: Format,
        mut place: impl FnMut(&str, Interval, Option<Strand>) -> Result<(String, u64), Error>,
    ) -> Result<(), Error> {
        let mut placements = HashMap::new();
        // Resolve every placement before emitting so failure cannot leave half a model.
        for (index, (row, component)) in self.rows.iter().enumerate() {
            let model = &self.models[component];
            if index == model.first_row {
                placements.insert(*component, place(&row.contig, model.span, model.strand)?);
            }
        }
        for (row, component) in self.rows {
            let model = &self.models[&component];
            let (contig, start) = &placements[&component];
            let moved = Interval::new(
                start + (row.interval.start() - model.span.start()),
                start + (row.interval.end() - model.span.start()),
            )?;
            write_transformed(out, &row, format, contig, moved, AnnotationOutput::Raw)?;
        }
        Ok(())
    }
}
