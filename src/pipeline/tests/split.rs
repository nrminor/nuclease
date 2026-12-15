use std::sync::{
    Arc,
    atomic::{AtomicUsize, Ordering},
};

use flate2::{Compression, write::GzEncoder};

use super::*;
use crate::{
    error::InternalError,
    filter::MinLength,
    plan::{ExecutionStep, PrepareExecutionStep},
};

fn split_files(dir: &Path, left: &[u8], right: &[u8]) -> Result<(PairedSource, File, File)> {
    let input1 = dir.join("left.fastq");
    let input2 = dir.join("right.fastq");
    write_fixture(&input1, left)?;
    write_fixture(&input2, right)?;
    let (left, right) = (File::open(&input1)?, File::open(&input2)?);
    Ok((PairedSource::LocalSplit { input1, input2 }, left, right))
}

#[test]
fn sink_failure_precedes_a_malformed_tail_in_split_files() -> Result<()> {
    let dir = tempdir()?;
    let (source, left, right) = split_files(
        dir.path(),
        b"@a/1\nACGT\n+\nIIII\n@b/1\nTGCA\n+\nIIII\n@c/1\nACGT\n+\nI\n",
        b"@a/2\nTGCA\n+\nIIII\n@b/2\nACGT\n+\nIIII\n@c/2\nTGCA\n+\nIIII\n",
    )?;
    let input = paired::Input::files(left, right, &source, paired::Limits::automatic(8))?;
    let config = RunConfig::try_from(&test_cli())?;
    let mut observer = RunObserver::new(source.input_label());
    let mut calls = 0;
    let mut sink = |_: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
        calls += 1;
        assert_eq!(observer.pairs_seen, calls);
        if calls == 2 {
            return Err(InternalError::PlanInvariant {
                detail: "output failed".into(),
            }
            .into());
        }
        Ok(())
    };

    let result = config
        .run_for(RunLayout::Paired, &RunControl::default())?
        .process(Input::Paired(input), &mut observer, &mut sink);

    assert!(matches!(result,
        Err(RunError::Internal(InternalError::PlanInvariant { detail })) if detail == "output failed"
    ));
    assert_eq!((observer.pairs_seen, observer.reads_seen), (2, 4));
    assert_eq!((observer.invalid_pairs, observer.invalid_reads), (0, 0));
    let plan = observer.plan().expect("bound plan");
    assert!(!plan.drained());
    assert_eq!(plan.stages()[0].entered().units(), 2);
    Ok(())
}

struct CountPreparations(Arc<AtomicUsize>);

impl PrepareExecutionStep for CountPreparations {
    fn prepare(&self) -> crate::error::Result<Box<dyn ExecutionStep>> {
        self.0.fetch_add(1, Ordering::Relaxed);
        MinLength::new(1).prepare()
    }

    fn independent(&self) -> bool {
        true
    }
}

#[test]
fn split_files_reuse_the_supplied_workers_and_emit_in_input_order() -> Result<()> {
    let dir = tempdir()?;
    let mut records = Vec::new();
    for i in 0..5000 {
        writeln!(records, "@{i}\nACGT\n+\nIIII")?;
    }
    let (source, left, right) = split_files(dir.path(), &records, &records)?;
    let input = paired::Input::files(left, right, &source, paired::Limits::automatic(10))?;
    let preparations = Arc::new(AtomicUsize::new(0));
    let plan = Plan::new()
        .step(CountPreparations(Arc::clone(&preparations)))
        .min_length(4)
        .build()?;
    let mut observer = RunObserver::new(source.input_label());
    let mut emitted = 0;
    let mut sink = |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
        let header = emitted.to_string();
        let mut reads = outcome.emitted();
        for _ in 0..2 {
            assert_eq!(reads.next().expect("mate").header(), header.as_bytes());
        }
        assert!(reads.next().is_none());
        emitted += 1;
        assert_eq!(observer.pairs_seen, emitted);
        Ok(())
    };
    Run::new(
        plan,
        &ProcessingSettings::default(),
        &RunControl::default(),
        RunLayout::Paired,
    )
    .process(Input::Paired(input), &mut observer, &mut sink)?;

    assert_eq!(preparations.load(Ordering::Relaxed), 2);
    assert_eq!(emitted, 5000);
    assert!(observer.plan().expect("bound plan").drained());
    Ok(())
}

#[test]
fn cancelling_split_gzip_output_leaves_prefetched_pairs_unobserved() -> Result<()> {
    let dir = tempdir()?;
    let mut gzip = GzEncoder::new(Vec::new(), Compression::fast());
    gzip.write_all(&b"@a\nACGT\n+\nIIII\n".repeat(20_000))?;
    let bytes = gzip.finish()?;
    let (source, left, right) = split_files(dir.path(), &bytes, &bytes)?;
    let input = paired::Input::files(left, right, &source, paired::Limits::automatic(10))?;
    let control = RunControl::cancellable();
    let config = RunConfig::try_from(&test_cli())?;
    let mut observer = RunObserver::new(source.input_label());
    let mut sink = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| {
        control.cancel();
        Ok(())
    };
    let result = config.run_for(RunLayout::Paired, &control)?.process(
        Input::Paired(input),
        &mut observer,
        &mut sink,
    );

    assert!(matches!(result, Err(RunError::Cancelled)));
    assert_eq!((observer.pairs_seen, observer.reads_seen), (1, 2));
    let plan = observer.plan().expect("bound plan");
    assert_eq!(plan.stages()[0].entered().units(), 1);
    assert!(!plan.drained());
    Ok(())
}
