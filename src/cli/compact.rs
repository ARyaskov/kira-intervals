//! Retain only the values consumed by a given query. Index keys borrow
//! canonical names, so separate dictionaries can be built in any order.
use super::*;
use kira_intervals::{Strand, algorithms::IntervalIndex, formats::RecordView};

pub(super) struct Feature<T> {
    contig: Arc<str>,
    pub interval: Interval,
    pub strand: Strand,
    pub payload: T,
}
impl<T> Feature<T> {
    pub fn key(&self) -> (&str, Interval) {
        (&self.contig, self.interval)
    }
    pub fn index(rows: &[Self], threads: usize) -> IntervalIndex<'_, Self> {
        IntervalIndex::projected(rows, threads, |row| Some(row.key()))
    }
}
impl Feature<Box<str>> {
    pub fn view(&self) -> RecordView<'_> {
        RecordView {
            contig: &self.contig,
            interval: self.interval,
            strand: self.strand,
            payload: &self.payload,
        }
    }
}

#[derive(Default)]
pub(super) struct Names(std::collections::HashSet<Arc<str>>);
impl Names {
    pub fn feature<T>(
        &mut self,
        remaining: &mut usize,
        row: RecordView<'_>,
        payload: T,
        bytes: usize,
    ) -> Result<Feature<T>, Error> {
        let existing = self.0.get(row.contig);
        let name_cost = if existing.is_some() {
            0
        } else {
            192 + row.contig.len()
        };
        // Allow for vector capacity, interval tree nodes and the lazy ends array.
        *remaining = remaining
            .checked_sub(2 * size_of::<Feature<T>>() + 96 + bytes + name_cost)
            .ok_or_else(|| {
                invalid(
                    "input exceeds managed memory budget; use sorted input or raise --memory-limit",
                )
            })?;
        let contig = if let Some(name) = existing {
            name.clone()
        } else {
            let name: Arc<str> = row.contig.into();
            self.0.insert(name.clone());
            name
        };
        Ok(Feature {
            contig,
            interval: row.interval,
            strand: row.strand,
            payload,
        })
    }
}

pub(super) fn intervals(
    reader: Reader,
    remaining: &mut usize,
) -> Result<BTreeMap<String, Vec<Interval>>, Error> {
    let mut groups = BTreeMap::<String, Vec<Interval>>::new();
    reader.visit_views(|entry| {
        if let EntryView::Record(row) = entry {
            // A nonempty BTreeMap allocates a leaf even for one contig.
            // Budget its initial eleven key/value slots once, then allow
            // for additional nodes and partly occupied leaves as it grows.
            let name_cost = if groups.is_empty() {
                11 * (size_of::<String>() + size_of::<Vec<Interval>>())
                    + 2 * size_of::<usize>()
                    + row.contig.len()
            } else if !groups.contains_key(row.contig) {
                160 + row.contig.len()
            } else {
                0
            };
            let mut charge = |bytes: usize| -> Result<(), Error> {
                *remaining = remaining
                    .checked_sub(bytes)
                    .ok_or_else(|| invalid("intervals exceed --memory-limit"))?;
                Ok(())
            };
            if name_cost > 0 {
                charge(name_cost)?;
                groups.insert(row.contig.to_owned(), Vec::new());
            }
            let spans = groups.get_mut(row.contig).unwrap();
            if spans.len() == spans.capacity() {
                let extra = spans.capacity().max(4);
                charge(extra.saturating_mul(size_of::<Interval>()))?;
                spans
                    .try_reserve_exact(extra)
                    .map_err(|_| invalid("cannot reserve interval storage"))?;
            }
            spans.push(row.interval);
        }
        Ok(())
    })?;
    Ok(groups)
}
