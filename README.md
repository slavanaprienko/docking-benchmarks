# Docking benchmarks

How often does a docking program put its first pose in the right place, and how long does it take? This repository compares five CPU configurations on **2,772 known-pocket cases**. It includes the case lists, preparation code, a shared runner and scorer, and the individual measurements behind the tables.

## First-pose recovery and runtime

A hit requires a symmetry-aware heavy-atom RMSD of **2 Å or less** and all **20 PoseBusters checks** on the same first pose, before any separate relaxation. Every failure counts as a miss.

<!-- BEGIN RESULTS -->
| CPU configuration | Original | Original time | Added | Added time | All cases |
| --- | --- | --- | --- | --- | --- |
| GNINA default | 796/2,094 (38.0%) | 108.31 s | 260/678 (38.3%) | 91.66 s | **1,056/2,772 (38.1%)** |
| GNINA fast | 738/2,094 (35.2%) | 74.07 s | 232/678 (34.2%) | 64.85 s | **970/2,772 (35.0%)** |
| smina | 503/2,094 (24.0%) | 85.85 s | 156/678 (23.0%) | 75.53 s | **659/2,772 (23.8%)** |
| AutoDock Vina | 481/2,094 (23.0%) | 87.13 s | 159/678 (23.5%) | 84.35 s | **640/2,772 (23.1%)** |
| QuickVina 2 | 478/2,094 (22.8%) | 45.04 s | 162/678 (23.9%) | 37.18 s | **640/2,772 (23.1%)** |

Times are means per engine call on the same **1,631 original** and **673 added** cases for all five configurations. They include startup, search, output and timeouts. Shared file conversion and evaluation are separate. The original 463 PoseX cases lack complete timings, and some added cases failed conversion. They still count toward accuracy. [Timing by CPU and dataset](results/TIMING.md).
<!-- END RESULTS -->

[Results by dataset](results/OVERVIEW.md) · [Group comparisons](results/EXPANDED_CPU.md) · [Six GPU workflows on PoseX](results/GPU.md) · [Corrections](results/CORRECTIONS.md) · [Input checks](results/QUALITY.md) · [Scoring replay](results/REPLAY.md)

## What the expansion adds

The original panels contain 2,094 cases. The **678 additional cross-docks** more than double the combined size of the three panels that grew, from 674 to 1,352 cases. The original, added and combined columns stay separate so a change in the case mix is visible.

| Dataset | Original | Added | Total | What changed |
| --- | ---: | ---: | ---: | --- |
| [Astex Non-native](datasets/original/README.md#astex-non-native) | 1,112 | 0 | 1,112 | Full set of alternate structures for 65 query complexes, including 235 apo receptors |
| [PoseX-CD](docs/posex.md) | 463 | 463 | 926 | 162 more human and 301 nonhuman cases. Receptor groups grew from 38 to 83 |
| [PoseBusters v2](docs/prepare-original.md) | 308 | 0 | 308 | The full redocking control stays fixed |
| [Wierbowski](datasets/original/README.md#wierbowski) | 178 | 178 | 356 | The GNINA generalization subset plus more pairs from the source collection, covering 86 pockets in total |
| [Tide](docs/tide.md) | 33 | 37 | 70 | Earlier receptors paired with later structures. Human targets grew from 33 to 49 |

Two [companion panels](datasets/companions/README.md) supply **840 more test cases**. The 488 reverse Astex pairs vary the ligand at 53 existing sites. The 352 disjoint redocking cases come from PoseX self-docking. Both have separate rosters and are outside the 2,772-case total.

Several cases can share a receptor or a chemical series. The [before-and-after intervals](results/EXPANDED_CPU.md#how-much-did-the-comparisons-narrow) keep related cases together when resampling. The pooled rate gives every case one vote, so Astex contributes more than Tide. Use the per-dataset results when choosing a protocol.

## What each engine sees

For each case the CPU runner uses the same receptor, query starting conformer and box for every configuration. A separately bound molecule usually defines the box. The worker gets the box coordinates. The experimental query pose stays with the evaluator.

There are two exceptions to how the box is defined. Astex apo cases use matched pocket residues identified from a native structure. PoseBusters tests redocking into the ligand’s own receptor with a crystal-centered box. [The protocol](docs/protocol.md) covers engine-specific conversion, pocket alignment and timing. The GPU study uses a separate batch clock.

## Reproduce a result

With Python 3.11 or newer, inspect a case and verify the published tables using only the standard library. The case command shows the box, CPU settings, RMSD, physical checks and available timing. Choose any ID from the [list of search boxes](datasets/boxes.csv).

```sh
python3 -m docking_benchmarks.case 5SAK_ZRY
bash benchmark.sh check
```

To run docking, follow the [one-case example](docs/reproduce.md). The [benchmark script](benchmark.sh) runs all five configurations on the eight main panels and two companion studies. Preview the CPU commands with `PREVIEW=1 WORKERS=32 bash benchmark.sh dock all`. The [full instructions](docs/suite.md) separate preparation, docking and evaluation. You can also [score predictions from another program](docs/reproduce.md#score-your-own-predictions). Download the coordinate archives from the [data providers](datasets/README.md) under their terms.

The [correction log](results/CORRECTIONS.md) pairs the [archived measurements](results/ARCHIVE.md) with the revised ones. It covers four repaired inputs and a reader fix for 18 predictions. No case was dropped.
