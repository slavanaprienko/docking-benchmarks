# Results

[Start with the five CPU configurations on each dataset](OVERVIEW.md). Each fraction counts first poses within 2 Å that pass all 20 PoseBusters checks. The denominator includes every case, even when a program timed out or could not read an input. [How the scorer works](../docs/protocol.md)

| Question | Table |
| --- | --- |
| Which program recovered the most first poses on the original cases? | [Original and added panels](CPU.md) |
| How do the differences change with a larger sample? | [Combined panels and paired intervals](EXPANDED_CPU.md) |
| How much time did the programs take? | [Mean and median by processor, dataset and program](TIMING.md) |
| Which cases and groups are included? | [Case lists and group definitions](COHORTS.md) |
| What failed before a pose could be scored? | [Failures by stage](FAILURES.md) |
| Did the corrections affect the results? | [Changes by program](CORRECTIONS.md) and [measurements before corrections](ARCHIVE.md) |
| How often did the search box miss the reference? | [Dataset checks and alternative sites](QUALITY.md) |
| Does scoring the saved coordinates again change any decisions? | [Replay of 16,638 archived attempts](REPLAY.md) |
| What was checked against the recorded commands? | [Execution audits](audits/README.md) |
| How did six GPU workflows perform on the 463 human PoseX cases? | [GPU results](GPU.md) |

## Check the tables

Run these commands at the repository root with Python 3.11 or newer. They use only the standard library.

```sh
python3 -m docking_benchmarks.leaderboard --check
python3 -m unittest docking_benchmarks.leaderboard.test_leaderboard
```

The checker reads [SHA256SUMS](../SHA256SUMS) and the [registry](registry.json), joins the per-case measurements to the frozen case lists, recalculates the hit flags and compares the resulting tables to the committed Markdown. It rejects duplicate, missing or unexpected outcomes. Omit `--check` to rewrite the tables. To repeat docking and molecular evaluation, follow the [reproduction guide](../docs/reproduce.md).

## Follow one result back to the data

In the [original CPU records](records/cpu-original.csv), find `5SAK_ZRY`. Each program has a row with status, elapsed seconds, symmetry-aware RMSD and the 20 checks. The `ensemble` identifier denotes GNINA default and `gnina` denotes GNINA fast. A blank duration means there was no timed call. A blank check never passes.

The [original PoseX records](records/posex-independent.csv) contain three historical CPU controls without per-case timings and the six GPU workflows. The two CPU GNINA configurations are in the original CPU file. The GPU [timings](records/posex-gpu-batch-timing.csv) cover successful output intervals.

Each added panel has a separate file for [PoseX](records/posex-added.csv), [Wierbowski](records/wierbowski-added.csv) and [Tide](records/tide-added.csv). [Four input repairs](records/repaired-inputs.csv) and [18 rescored predictions](records/posex-hydrogens.csv) replace specific failed attempts. The [correction procedure](../datasets/corrections/README.md) retains the original files and case lists.

## Reading the differences

The pooled rate weights each case equally. The family mean weights each of the five datasets equally. Within a dataset, the group mean gives equal weight to each receptor group or target. Paired 95% intervals resample entire groups 10,000 times with seed 17. When a group appears in both the original and added panels, its cases stay together. PoseBusters has no complete group assignment, so it has no group interval.
