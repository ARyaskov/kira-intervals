use kira_intervals::{
    Error, Interval, Record, Strand,
    persistent::{BatchEvent, BatchOperation, BatchRequest, IndexBuilder, PersistentIndex},
};

#[test]
fn ordered_batches_mark_empty_results_and_stop_on_consumer_error() {
    let tmp = tempfile::tempdir().unwrap();
    let path = tmp.path().join("i");
    let interval = Interval::new(1, 5).unwrap();
    let rows = ["left", "right"].map(|payload| Record {
        contig: "x".into(),
        strand: Strand::Unknown,
        interval,
        payload: payload.into(),
    });
    IndexBuilder::new().build(&path, &rows).unwrap();
    let index = PersistentIndex::open(path).unwrap();
    let q = BatchRequest {
        id: "a",
        operation: BatchOperation::Query,
        contig: "x",
        interval,
    };
    let list = [
        q,
        BatchRequest {
            id: "b",
            contig: "y",
            ..q
        },
        BatchRequest {
            id: "c",
            operation: BatchOperation::Count,
            ..q
        },
        BatchRequest {
            id: "d",
            operation: BatchOperation::Exists,
            ..q
        },
    ];
    let mut events = Vec::new();
    index
        .batch(list, |id, event| {
            events.push((
                id,
                match event {
                    BatchEvent::Count(2) => "two",
                    BatchEvent::Exists(true) => "yes",
                    BatchEvent::Hit(hit) => hit.payload,
                    BatchEvent::Complete => "done",
                    _ => panic!("unexpected result"),
                },
            ));
            Ok(())
        })
        .unwrap();
    assert_eq!(
        events,
        [
            ("a", "left"),
            ("a", "right"),
            ("a", "done"),
            ("b", "done"),
            ("c", "two"),
            ("c", "done"),
            ("d", "yes"),
            ("d", "done")
        ]
    );
    let mut calls = 0;
    assert!(
        index
            .batch(list, |_, _| {
                calls += 1;
                Err(Error::Invalid("stop".into()))
            })
            .is_err()
    );
    assert_eq!(calls, 1);
}
