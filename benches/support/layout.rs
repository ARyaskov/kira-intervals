//! Experimental single-contig layouts. All IDs refer to original input positions.
use kira_intervals::Interval;
use std::cmp::Reverse;

#[derive(Clone, Copy)]
struct Row {
    span: Interval,
    id: usize,
}

fn ordered(input: &[Interval]) -> Vec<Row> {
    let mut rows: Vec<_> = input
        .iter()
        .enumerate()
        .filter_map(|(id, &span)| (!span.is_empty()).then_some(Row { span, id }))
        .collect();
    rows.sort_unstable_by_key(|r| (r.span.start(), Reverse(r.span.end()), r.id));
    rows
}

pub trait Layout {
    fn build(input: &[Interval]) -> Self;
    fn visit(&self, q: Interval, emit: impl FnMut(usize));
}

// Peel long intervals that would prevent early termination of a backward scan.
// The lookahead and layer cap are experimental tuning parameters.
pub struct AugmentedLists(Vec<Vec<(Row, u64)>>);
impl Layout for AugmentedLists {
    fn build(input: &[Interval]) -> Self {
        let mut rows = ordered(input);
        let mut layers = Vec::new();
        while !rows.is_empty() {
            let mut next = Vec::new();
            let mut layer = Vec::new();
            let mut max = 0;
            for (i, &row) in rows.iter().enumerate() {
                if layers.len() < 7
                    && rows
                        .get(i + 16)
                        .is_some_and(|later| later.span.end() < row.span.end())
                {
                    next.push(row);
                } else {
                    max = max.max(row.span.end());
                    layer.push((row, max));
                }
            }
            layers.push(layer);
            rows = next;
        }
        Self(layers)
    }
    fn visit(&self, q: Interval, mut emit: impl FnMut(usize)) {
        if q.is_empty() {
            return;
        }
        for layer in &self.0 {
            let n = layer.partition_point(|(row, _)| row.span.start() < q.end());
            for &(row, max) in layer[..n].iter().rev() {
                if max <= q.start() {
                    break;
                }
                if row.span.end() > q.start() {
                    emit(row.id);
                }
            }
        }
    }
}

// Within one sibling list both endpoints are monotone. An explicit stack
// also handles deeply nested annotations without recursive calls.
pub struct NestedLists(Vec<Vec<Row>>);
impl Layout for NestedLists {
    fn build(input: &[Interval]) -> Self {
        let mut lists = vec![Vec::new(); input.len() + 1];
        let mut stack: Vec<Row> = Vec::new();
        for row in ordered(input) {
            while stack.last().is_some_and(|r| r.span.end() < row.span.end()) {
                stack.pop();
            }
            let parent = stack.last().map_or(0, |r| r.id + 1);
            lists[parent].push(row);
            stack.push(row);
        }
        Self(lists)
    }
    fn visit(&self, q: Interval, mut emit: impl FnMut(usize)) {
        if q.is_empty() {
            return;
        }
        let mut work = vec![0];
        while let Some(parent) = work.pop() {
            let list = &self.0[parent];
            let start = list.partition_point(|r| r.span.end() <= q.start());
            for row in &list[start..] {
                if row.span.start() >= q.end() {
                    break;
                }
                emit(row.id);
                if !self.0[row.id + 1].is_empty() {
                    work.push(row.id + 1);
                }
            }
        }
    }
}

struct Node {
    row: Row,
    max: u64,
    left: Option<usize>,
    right: Option<usize>,
}
pub struct VebTree(Vec<Node>);
type Range = (usize, usize);

// Emit the top half of the tree height first, then recursively lay out
// each remaining subtree. The frontier is in left-to-right order.
fn layout((lo, hi): Range, levels: u32, order: &mut Vec<usize>, fringe: &mut Vec<Range>) {
    if lo == hi {
        return;
    }
    let mid = lo + (hi - lo) / 2;
    if levels == 1 {
        order.push(mid);
        fringe.extend([(lo, mid), (mid + 1, hi)]);
    } else {
        let top = levels.div_ceil(2);
        let mut roots = Vec::new();
        layout((lo, hi), top, order, &mut roots);
        for root in roots {
            layout(root, levels - top, order, fringe);
        }
    }
}

impl Layout for VebTree {
    fn build(input: &[Interval]) -> Self {
        let rows = ordered(input);
        let n = rows.len();
        let mut order = Vec::with_capacity(n);
        layout(
            (0, n),
            usize::BITS - n.leading_zeros(),
            &mut order,
            &mut Vec::new(),
        );
        let mut pos = vec![0; n];
        let mut nodes: Vec<_> = order
            .into_iter()
            .enumerate()
            .map(|(i, k)| {
                pos[k] = i;
                Node {
                    row: rows[k],
                    max: rows[k].span.end(),
                    left: None,
                    right: None,
                }
            })
            .collect();
        fn link(lo: usize, hi: usize, pos: &[usize], nodes: &mut [Node]) -> Option<usize> {
            if lo == hi {
                return None;
            }
            let mid = lo + (hi - lo) / 2;
            let i = pos[mid];
            let left = link(lo, mid, pos, nodes);
            let right = link(mid + 1, hi, pos, nodes);
            nodes[i].left = left;
            nodes[i].right = right;
            for child in [left, right].into_iter().flatten() {
                nodes[i].max = nodes[i].max.max(nodes[child].max);
            }
            Some(i)
        }
        link(0, n, &pos, &mut nodes);
        Self(nodes)
    }
    fn visit(&self, q: Interval, mut emit: impl FnMut(usize)) {
        fn walk(nodes: &[Node], i: usize, q: Interval, emit: &mut impl FnMut(usize)) {
            let node = &nodes[i];
            if node.max <= q.start() {
                return;
            }
            if let Some(left) = node.left {
                walk(nodes, left, q, emit);
            }
            if node.row.span.start() < q.end() {
                if node.row.span.end() > q.start() {
                    emit(node.row.id);
                }
                if let Some(right) = node.right {
                    walk(nodes, right, q, emit);
                }
            }
        }
        if !q.is_empty() && !self.0.is_empty() {
            walk(&self.0, 0, q, &mut emit);
        }
    }
}

pub struct Eytzinger(Vec<(u64, usize)>);
impl Eytzinger {
    pub fn new(sorted: &[u64]) -> Self {
        fn fill(i: usize, sorted: &[u64], nodes: &mut [(u64, usize)], rank: &mut usize) {
            if i >= nodes.len() {
                return;
            }
            fill(2 * i + 1, sorted, nodes, rank);
            nodes[i] = (sorted[*rank], *rank);
            *rank += 1;
            fill(2 * i + 2, sorted, nodes, rank);
        }
        let mut nodes = vec![(0, 0); sorted.len()];
        fill(0, sorted, &mut nodes, &mut 0);
        Self(nodes)
    }
    pub fn rank(&self, key: u64) -> usize {
        let mut answer = self.0.len();
        let mut i = 0;
        while let Some(&(v, rank)) = self.0.get(i) {
            if v >= key {
                answer = rank;
                i = i * 2 + 1;
            } else {
                i = i * 2 + 2;
            }
        }
        answer
    }
}

pub fn radix(mut keys: Vec<u64>) -> Vec<u64> {
    let mut aux = vec![0; keys.len()];
    for shift in (0..64).step_by(8) {
        let mut offsets = [0; 256];
        let digit = |v: u64| ((v >> shift) & 255) as usize;
        for &key in &keys {
            offsets[digit(key)] += 1;
        }
        let mut total = 0;
        for offset in &mut offsets {
            let n = *offset;
            *offset = total;
            total += n;
        }
        for &key in &keys {
            let offset = &mut offsets[digit(key)];
            aux[*offset] = key;
            *offset += 1;
        }
        std::mem::swap(&mut keys, &mut aux);
    }
    keys
}

// Binary lifting for two independent lower bounds. All indexed loads
// are checked. The SIMD mask selects the next positions in both lanes.
#[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
pub fn ranks(keys: &[u64], queries: &[u64]) -> Vec<usize> {
    // SAFETY: This function is compiled only for a NEON-enabled target.
    unsafe { neon_ranks(keys, queries) }
}

#[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
#[target_feature(enable = "neon")]
fn neon_ranks(keys: &[u64], queries: &[u64]) -> Vec<usize> {
    use std::arch::aarch64::*;
    let pair = |a, b| vsetq_lane_u64::<1>(b, vdupq_n_u64(a));
    let mut output = Vec::with_capacity(queries.len());
    let (pairs, tail) = queries.as_chunks::<2>();
    for &[x, y] in pairs {
        let targets = pair(x, y);
        let mut pos = vdupq_n_u64(0);
        let mut step = keys.len().next_power_of_two();
        while step > 0 {
            let next = vaddq_u64(pos, vdupq_n_u64(step as u64));
            let load = |rank: u64| keys.get(rank as usize - 1).copied().unwrap_or(u64::MAX);
            let values = pair(
                load(vgetq_lane_u64::<0>(next)),
                load(vgetq_lane_u64::<1>(next)),
            );
            pos = vbslq_u64(vcltq_u64(values, targets), next, pos);
            step >>= 1;
        }
        output.extend([
            vgetq_lane_u64::<0>(pos) as usize,
            vgetq_lane_u64::<1>(pos) as usize,
        ]);
    }
    output.extend(tail.iter().map(|q| keys.partition_point(|x| x < q)));
    output
}
