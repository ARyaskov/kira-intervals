use std::{collections::HashMap, fs, process::Command, sync::Arc};

use kira_intervals::{
    Error, Interval, Record, Strand,
    execution::{
        Algorithm, CoverageEvent, CoverageOptions, CoverageResult, ExecutionContext, Feature,
        Fraction, IntersectionEvent, IntersectionOutput, IntersectionRequest, Metric,
        OverlapFilter,
    },
    reference::ReferenceDictionary,
};

fn context(limit: usize) -> ExecutionContext {
    let aliases = Arc::new(HashMap::from([("alias".into(), "c".into())]));
    let dict = ReferenceDictionary::new(aliases)
        .unwrap()
        .with_memory_limit(limit, 256)
        .unwrap();
    ExecutionContext::new(dict, 2).unwrap()
}

fn span(start: u64, end: u64) -> Interval {
    Interval::new(start, end).unwrap()
}

fn row(contig: &str, start: u64, end: u64) -> Record {
    Record {
        contig: contig.into(),
        interval: span(start, end),
        strand: Strand::Plus,
        payload: format!("{contig}\t{start}\t{end}"),
    }
}

#[test]
fn indexed_hits_and_endpoint_counts_keep_aliases_and_source_ordinals() {
    let context = context(8192);
    let a = row("alias", 0, 10);
    let b = [row("c", 6, 10), row("c", 0, 5), row("c", 4, 4)];
    let left = [Feature::new(&a)];
    let right = b.each_ref().map(Feature::new);
    for algorithm in [Algorithm::Endpoint, Algorithm::Indexed] {
        let mut values = vec![];
        context
            .intersect(
                IntersectionRequest {
                    algorithm,
                    filter: OverlapFilter::default(),
                    output: IntersectionOutput::Count,
                },
                &left,
                &right,
                |id, message| {
                    values.push((id, message));
                    Ok(())
                },
            )
            .unwrap();
        assert_eq!(values, [(0, IntersectionEvent::Count(2))]);
    }
    let filter = OverlapFilter {
        minimum_left: Fraction::parse("0.5", false).unwrap(),
        ..OverlapFilter::default()
    };
    let mut values = vec![];
    context
        .intersect(
            IntersectionRequest {
                algorithm: Algorithm::Auto,
                filter,
                output: IntersectionOutput::Hits,
            },
            &left,
            &right,
            |id, message| {
                values.push((id, message));
                Ok(())
            },
        )
        .unwrap();
    assert_eq!(
        values,
        [(
            0,
            IntersectionEvent::Hit {
                right: 1,
                shared_bases: 5
            }
        )]
    );
    assert_eq!(context.memory().available(), 8192 - 256);
    let stop = context
        .intersect(
            IntersectionRequest {
                algorithm: Algorithm::Auto,
                filter,
                output: IntersectionOutput::Hits,
            },
            &left,
            &right,
            |_, _| Err(Error::Invalid("consumer ended".into())),
        )
        .unwrap_err();
    assert!(stop.to_string().contains("consumer ended"));
    assert_eq!(context.memory().available(), 8192 - 256);
}

#[test]
fn split_coverage_matches_cli_and_independent_per_base_expected_rows() {
    let context = context(8192);
    let mut a = row("c", 0, 10);
    a.payload = "c\t0\t10\ta\t0\t+\t0\t10\t0\t2\t2,2\t0,8".into();
    let b = [row("c", 1, 9), row("c", 8, 10)];
    let blocks = [span(0, 2), span(8, 10)];
    let targets = [Feature::new(&a).with_blocks(&blocks).unwrap()];
    let features = b.each_ref().map(Feature::new);
    let filter = OverlapFilter {
        split: true,
        ..OverlapFilter::default()
    };
    let mut stats = vec![];
    context
        .coverage(
            CoverageOptions {
                metric: Metric::Positions,
                filter,
                block_denominator: true,
                algorithm: Algorithm::Auto,
            },
            &targets,
            &features,
            |message| {
                let CoverageEvent::Target {
                    left: 0,
                    value: CoverageResult::Position { offset, depth },
                } = message
                else {
                    panic!("unexpected coverage event {message:?}");
                };
                stats.push((offset, depth));
                Ok(())
            },
        )
        .unwrap();
    assert_eq!(stats, [(1, 0), (2, 1), (9, 2), (10, 1)]);

    let temp = tempfile::tempdir().unwrap();
    fs::write(temp.path().join("a.bed"), format!("{}\n", a.payload)).unwrap();
    fs::write(
        temp.path().join("b.bed"),
        format!("{}\n{}\n", b[0].payload, b[1].payload),
    )
    .unwrap();
    let cli = Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(temp.path())
        .args([
            "coverage",
            "-a",
            "a.bed",
            "-b",
            "b.bed",
            "-split",
            "--denominator",
            "blocks",
            "-d",
        ])
        .output()
        .unwrap();
    assert!(cli.status.success());
    let expected = stats
        .iter()
        .map(|(offset, depth)| format!("{}\t{offset}\t{depth}\n", a.payload))
        .collect::<String>();
    assert_eq!(cli.stdout, expected.as_bytes());
}

#[test]
fn shared_pool_can_reject_a_plan_before_any_output() {
    let context = context(400);
    let b = row("c", 0, 2);
    let right = [Feature::new(&b); 2];
    let result = context.intersect(
        IntersectionRequest {
            filter: OverlapFilter::default(),
            algorithm: Algorithm::Indexed,
            output: IntersectionOutput::Hits,
        },
        &right,
        &right,
        |_, _| panic!("must reserve the right-hand index before reporting a hit"),
    );
    assert!(result.unwrap_err().to_string().contains("--memory-limit"));
    assert_eq!(context.memory().available(), 144);
}

#[test]
fn unsplit_breadth_streams_dense_hits_under_a_fixed_budget() {
    let context = context(128 * 1024);
    let a = row("c", 0, 100);
    let long = row("c", 9, 40);
    let nested = row("c", 11, 16);
    let distant = row("c", 70, 120);
    let mut features = vec![Feature::new(&distant); 200];
    features.extend([Feature::new(&nested); 200]);
    features.extend([Feature::new(&long); 200]);
    let mut seen = 0;
    context
        .coverage(
            CoverageOptions {
                metric: Metric::Breadth,
                filter: OverlapFilter::default(),
                block_denominator: false,
                algorithm: Algorithm::Indexed,
            },
            &[Feature::new(&a)],
            &features,
            |event| {
                assert!(matches!(
                    event,
                    CoverageEvent::Target {
                        left: 0,
                        value: CoverageResult::Breadth {
                            count: 600,
                            covered: 61,
                            length: 100,
                        },
                    }
                ));
                seen += 1;
                Ok(())
            },
        )
        .unwrap();
    assert_eq!(seen, 1);
}
