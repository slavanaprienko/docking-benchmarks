# Benchmark results

[All five CPU configurations](OVERVIEW.md) ran on the same host. A success requires the first pose to have symmetry-aware heavy-atom RMSD ≤2 Å and pass all 20 physical checks before relaxation. The [protocol](../docs/protocol.md) defines the input files, pocket and scoring rules. Every case counts, including failed attempts.

## Current CPU comparison

| Question | Results |
| --- | --- |
| How often did each program recover a valid first pose? | [Original and added panels](CPU.md) |
| How did adding cases change the estimates and uncertainty? | [Expanded panels and paired intervals](EXPANDED_CPU.md) |
| Do the results hold with different queries and receptors? | [Reverse Astex and PoseX redocking](COMPANIONS.md) |
| How long did it take? | [Mean, median, 95th percentile, conversion cost and total wall time](TIMING.md) |
| Which cases failed, and at what step? | [Call failures and failed physical checks](FAILURES.md) |
| What was measured on a particular case? | [All measurements and execution records](matched/README.md) |

[Case lists and groups](COHORTS.md) define the denominators. The combined rate gives each case one vote. The family mean weights the five datasets equally. The group mean within a dataset gives each receptor group one vote. The paired intervals use 10,000 bootstrap samples of whole groups, with seed 17. The [protein group audit](../datasets/metadata/README.md#protein-groups) covers all 308 PoseBusters v2 structures.

## Checks on the method

| What changes? | What stays fixed? | Results |
| --- | --- | --- |
| Compare the starting structures to the references | No predictions enter this check | [Input audit](QUALITY.md) |
| Remove retired identifiers and repeated inputs | Same selection for all five programs | [One input per case](UNIQUE.md) |
| Pick the largest numbered ligand to locate the Astex site | Same receptors and queries, 16 different boxes | [Site selection](SITES.md) |
| Recalculate RMSD after assigning aromatic bonds | Same coordinates and physical checks | [Ring symmetry](GEOMETRY.md) |
| Evaluate saved predictions again | Same first poses and failed attempts | [Scoring replay](REPLAY.md) |
| Repeat the docking calls | Same cases and corrected inputs | [Earlier and current runs](REPEAT.md) |

## Earlier measurements

The [earlier CPU results](ARCHIVE.md) used several processors. The [correction log](CORRECTIONS.md) accounts for the four repaired inputs and 18 rescored predictions. [Earlier CPU times](EARLIER_TIMING.md) and [launch audits](audits/README.md) apply to that study.

The [six GPU workflows](GPU.md) used a shared H100 with different search budgets. The table shows their original results and a new evaluation of the same saved predictions. GPU times measure the interval per successful output in a batch.

## Verify the tables

Run `bash benchmark.sh check` from the root of a checkout with Python 3.11 or newer. The command checks registered files and cohort sizes, validates the execution records, reconstructs each hit and checks every generated table. To regenerate the Markdown after an intended evidence update, run `python3 -m docking_benchmarks.leaderboard`. No network or molecular packages are required.

[Reproduce the docking runs](../docs/suite.md) · [Score a new method](../docs/reproduce.md#score-your-own-predictions) · [Source archives](../datasets/README.md)
