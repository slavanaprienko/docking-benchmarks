# Docking benchmarks

How often does a docking program get the first pose right, and how long does it take? We ran five CPU configurations on **3,612 receptor–ligand pairs**. One [runner](docking_benchmarks/run.py) gave them the same starting structures and search boxes. One [scorer](docking_benchmarks/evaluate.py) checked every first pose.

## First-pose recovery and time

The main comparison covers **2,094 original cases** and **678 additional cross-docks**. A hit requires symmetry-aware heavy-atom RMSD **≤2 Å** and all **20 PoseBusters checks** on that pose before any separate relaxation. Timeouts, invalid outputs and other failures count as misses.

<!-- BEGIN RESULTS -->
| CPU configuration | Original | Added | Combined | Mean per call | Median |
| --- | --- | --- | --- | --- | --- |
| GNINA default | 800/2,094 (38.2%) | 263/678 (38.8%) | **1,063/2,772 (38.3%)** | 52.78 s | 45.41 s |
| GNINA fast | 744/2,094 (35.5%) | 232/678 (34.2%) | **976/2,772 (35.2%)** | 36.63 s | 29.05 s |
| smina | 514/2,094 (24.5%) | 161/678 (23.7%) | **675/2,772 (24.4%)** | 43.26 s | 30.58 s |
| AutoDock Vina | 501/2,094 (23.9%) | 164/678 (24.2%) | **665/2,772 (24.0%)** | 53.18 s | 29.40 s |
| QuickVina 2 | 482/2,094 (23.0%) | 162/678 (23.9%) | **644/2,772 (23.2%)** | 22.13 s | 18.91 s |

One AMD EPYC 9575F host ran every configuration. Times cover the same 2,766 cases for all five, including process startup, search, output and timeouts. A conversion failure counts as a miss. If one method cannot launch, we exclude that case from all five timing means. [Time by dataset, conversion costs and wall time](results/TIMING.md).

## Results by dataset

Expanded rows include the original cases. The last two rows are separate studies, outside the 2,772-case total. Bold marks the highest valid recovery rate in a row.

| Panel | Dataset | Cases | GNINA default | GNINA fast | smina | AutoDock Vina | QuickVina 2 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Original | Astex Non-native | 1,112 | **31.0%** | 26.9% | 16.8% | 15.5% | 16.0% |
| Original | PoseX-CD human | 463 | **43.2%** | 41.5% | 27.0% | 28.9% | 27.2% |
| Original | PoseBusters v2 | 308 | **64.6%** | **64.6%** | 51.3% | 51.6% | 46.8% |
| Original | Wierbowski | 178 | **24.7%** | 23.6% | 18.5% | 13.5% | 13.5% |
| Original | Tide | 33 | **36.4%** | **36.4%** | 33.3% | **36.4%** | 30.3% |
| Expanded | PoseX-CD all species | 926 | **42.3%** | 38.8% | 26.3% | 27.9% | 26.6% |
| Expanded | Wierbowski | 356 | **27.0%** | 25.0% | 16.6% | 14.6% | 14.6% |
| Expanded | Tide | 70 | **44.3%** | 42.9% | 38.6% | 34.3% | 34.3% |
| Companion | Astex reverse | 488 | **40.8%** | 33.6% | 21.9% | 21.3% | 21.3% |
| Companion | PoseX-SD | 352 | **48.0%** | 43.2% | 38.1% | 34.4% | 34.9% |

[Original and added cases](results/CPU.md) · [Expanded results and intervals](results/EXPANDED_CPU.md) · [Companion studies](results/COMPANIONS.md) · [Recorded failures](results/FAILURES.md)
<!-- END RESULTS -->

## What the larger samples tell us

Three cross-docking panels grew from **674 to 1,352 cases** in total. [PoseX-CD](docs/posex.md) adds 162 human and 301 nonhuman cases. [Wierbowski](datasets/added/README.md) adds 178 pairs from the source collection. [Tide](docs/tide.md) adds 37 cases using older receptor structures and newer experimental ligands.

Related cases can share a protein, so doubling a panel need not double its statistical power. We resample whole receptor groups when comparing two methods. [Original and expanded intervals](results/EXPANDED_CPU.md#how-much-did-the-comparisons-narrow) show how precision changed. Each case has equal weight in the combined rate.

The full Astex Non-native and PoseBusters v2 sets stay intact. Two [companion panels](datasets/companions/README.md) add **840 cases**. Reversing 488 Astex pairs tests different query ligands at 53 existing sites. A separate set of 352 PoseX self-docks tests redocking in the ligand’s own receptor, with no PDB entries shared with the main panels.

## What the programs received

For each case we supplied the same receptor, query conformer and box coordinates. GNINA and smina read PDB and SDF files. Vina and QuickVina shared a PDBQT conversion. Each call used one pinned CPU thread, seed 17, exhaustiveness 8, up to nine outputs and a 300-second limit. The experimental query pose stayed off the worker throughout docking.

The box usually comes from a different molecule bound to the receptor. Astex apo cases use matched protein residues. Both redocking panels use the experimental ligand’s center. These are [known-pocket tests](docs/protocol.md). The [six archived GPU workflows](results/GPU.md) used different site representations and batch timing, so they have a separate table.

## Check the result or run your own comparison

Python 3.11 or newer can check the evidence, rebuild the tables and show the command and result for any case. No molecular software or downloads are needed for these checks.

```sh
bash benchmark.sh check
python3 -m docking_benchmarks.case 5SAK_ZRY
```

To run docking, [install the pinned Linux tools](docs/reproduce.md#install-the-cpu-tools). Try [one case](docs/reproduce.md) or run all five methods on the original PoseX panel with the following commands.

```bash
bash benchmark.sh prepare posex
WORKERS=4 bash benchmark.sh dock posex
WORKERS=4 bash benchmark.sh score posex
python3 -m docking_benchmarks.compare work/scores --panels posex
```

The [full procedure](docs/suite.md) covers all panels and how to send only docking inputs to a separate machine. You can also [score another program’s predictions](docs/reproduce.md#score-your-own-predictions). Obtain structure files from the [data providers](datasets/README.md) under their terms.

## Audit trail

- [Case records and commands](results/matched/README.md) include input and prediction fingerprints, execution times, exit codes, RMSDs and every physical check.
- [Dataset checks](results/QUALITY.md) cover all 3,612 cases. The [one-input comparison](results/UNIQUE.md) keeps 3,599 cases after setting aside retired PDB entries and repeated inputs. A [second Astex site rule](results/SITES.md) changes 16 boxes. It leaves the main table intact.
- [Corrections](results/CORRECTIONS.md) cover four repaired inputs and a reader fix for 18 saved predictions. No case was dropped.
- [Repeated docking](results/REPEAT.md), [rescoring saved poses](results/REPLAY.md) and [aromatic ring symmetry](results/GEOMETRY.md) measure different sources of variation.

[All results](results/README.md) · [Data and selection rules](datasets/README.md) · [Reproduction guides](docs/README.md)
