use super::*;
use crate::error::InternalError;

#[test]
fn sink_failure_precedes_a_malformed_tail_in_split_files() -> Result<()> {
    let dir = tempdir()?;
    let left = dir.path().join("left.fastq");
    let right = dir.path().join("right.fastq");
    write_fixture(
        &left,
        b"@a/1\nACGT\n+\nIIII\n@b/1\nTGCA\n+\nIIII\n@c/1\nACGT\n+\nI\n",
    )?;
    write_fixture(
        &right,
        b"@a/2\nTGCA\n+\nIIII\n@b/2\nACGT\n+\nIIII\n@c/2\nTGCA\n+\nIIII\n",
    )?;
    let source = PairedSource::LocalSplit {
        input1: left.clone(),
        input2: right.clone(),
    };
    let input = paired::Input::files(
        File::open(left)?,
        File::open(right)?,
        &source,
        paired::Limits::automatic(8),
    )?;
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
