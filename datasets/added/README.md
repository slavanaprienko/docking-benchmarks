# Expanded CPU cross-docking benchmarks

Some additions now supply [Headwaters training labels](../headwaters/AUDIT.md#historical-additions). The historical tables remain available for reproduction. The expanded and combined results cannot serve as independent tests for a model trained on those labels.

This expansion adds 678 cases to the five original CPU benchmark cohorts. The [single-host study](../../results/matched/README.md) ran every original and added case again. New cases use the original known-pocket protocol with independently prepared query conformers and the pinned reference-alignment and physical-validity checks.

| Dataset | Original | Added | Expanded | Source |
|---|---:|---:|---:|---|
| PoseX-CD human | 463 | 162 | 625 | [PoseX](https://huggingface.co/datasets/CataAI/PoseX) |
| PoseX-CD nonhuman | 0 | 301 | 301 | [PoseX](https://huggingface.co/datasets/CataAI/PoseX) |
| Wierbowski | 178 | 178 | 356 | [Published GNINA cross-docking pairs](https://github.com/gnina/models/blob/0207e0250ac7066d4d2b137d2735487608ee6e5a/data/Gnina1.0/ds_cd_input_pairs.txt) |
| Tide 2026 | 33 | 37 | 70 | [Tide protocol](../../docs/tide.md), RCSB and PDBe |
| Astex Non-native | 1,112 | 0 | 1,112 | [Original cohort](../original/README.md#astex-non-native) |
| PoseBusters v2 | 308 | 0 | 308 | [Original cohort](../original/README.md#posebusters-v2-tide-and-posex) |
| **Total** | **2,094** | **678** | **2,772** | |

The additional PoseX cases are reported by source organism. The broader evaluation includes 926 human and nonhuman PoseX cross-docks. Group-level accuracy is available in the [leaderboard](../../results/README.md). Receptor group counts and cohort sizes are recorded in the [registry](../../results/COHORTS.md).

## Frozen selection

Set `RUN` with the [CPU installation instructions](../../docs/reproduce.md#install-the-cpu-tools) and place the downloaded archives and pair list in `sources/`.

**PoseX.** The full published cross-docking set contains 1,312 cases. The expansion screened source taxonomy and shared protein accession, ligand independence, prior protocol exclusions and exact PDB endpoint overlap with the original benchmarks and training corpora. Of 504 metadata-qualified cases, 463 qualified for the prepared roster. The original 463-case human cohort retains its own results. [Candidates](posex/candidates.json) · [Metadata selection ledger](posex/registration-ledger.json) · [Preparation ledger](posex/ledger.json) · [Frozen roster](posex/roster.csv).

**Wierbowski.** From the published 7,970 aligned cross-docks, conservative exact-PDB exclusions left 2,708 eligible additional pairs in 84 pockets. Deterministic pocket interleaving favors new query and receptor structures. The preparation screens out identical ligand graphs and disconnected graphs before accepting the final roster. One included query failed the original embedding and remained a miss for every engine in the archive. The [repaired input](../corrections/README.md) was rerun for all five configurations. [Selection and source hashes](wierbowski/selection.json) · [Ordered candidates](wierbowski/candidates.csv) · [Preparation ledger](wierbowski/ledger.csv) · [Frozen roster](wierbowski/roster.csv).

**Tide.** New human X-ray structures released in 2026 were screened against an earlier independent receptor with a different ligand. The metadata filter uses resolution ≤2.5 Å, R-free 0.05–0.30, ligand RSCC ≥0.80, average occupancy ≥0.90, completeness ≥0.95, a connected organic ligand and matching protein accession. At most eight candidates per accession and three per scaffold enter structural qualification. The final 37 cases passed the original local protein alignment and pocket separation constraints. [Metadata summary](tide/summary.json) · [Candidates](tide/candidate-roster.json) · [Structural ledger](tide/ledger.json) · [Frozen roster](tide/roster.csv).

These criteria precede docking. The rosters and input SHA-256 manifests are committed here. Experimental query coordinates and structural reference files reside in the evaluation tree, separately from the inference inputs.

The training endpoint list records the union of the 10,920 frozen excluded PDB identifiers. Its historical group labels were consolidated while preserving every identifier and the exact selection. The original registration and key roster are included alongside the exclusion files.

To reproduce metadata selection, use the immutable registration and original roster, or the upstream [Wierbowski pair list](https://github.com/gnina/models/blob/0207e0250ac7066d4d2b137d2735487608ee6e5a/data/Gnina1.0/ds_cd_input_pairs.txt).

```sh
"$RUN" -m docking_benchmarks.independent.expand_roster \
  --registration datasets/added/posex/registration.json \
  --current-roster datasets/added/posex/original-roster.json \
  --output build/selection-posex
"$RUN" -m docking_benchmarks.cpu.wierbowski select \
  --pairs sources/ds_cd_input_pairs.txt --output build/selection-wierbowski
```

### Verify all three selections

The [selection check](../../docking_benchmarks/selection.py) rebuilds candidate lists in a temporary directory and compares them with the registered files. It needs the preparation environment and the [Wierbowski pairs](https://github.com/gnina/models/blob/0207e0250ac7066d4d2b137d2735487608ee6e5a/data/Gnina1.0/ds_cd_input_pairs.txt). It reads no structures, predictions or scores and makes no network requests.

```sh
"$RUN" -m docking_benchmarks.selection --pairs sources/ds_cd_input_pairs.txt
```

Without `--pairs`, the command checks only PoseX-CD and Tide. These checks stop at the metadata stage. Reproducing the final case lists also requires preparing the structures below.

## Prepare the inputs

Set `RUN` and `SCORE` with the [Linux installer](../../docs/reproduce.md#install-the-cpu-tools). Use `SCORE` for the added Wierbowski starts. They require the Linux RDKit 2024.09.1 build, while the original Wierbowski panel uses `RUN` with RDKit 2023.09.5. Using one version for both changes the starting coordinates even with the same ETKDG seed. Wierbowski preparation consumes the pinned [published aligned archive](https://bits.csb.pitt.edu/files/gnina1.0_paper/crossdocked_ds_data.tar.gz). Copy its selection files to a working directory before preparation.

```sh
mkdir -p build/expanded/wierbowski
cp datasets/added/wierbowski/{selection.json,candidates.csv} build/expanded/wierbowski/
"$SCORE" -m docking_benchmarks.cpu.wierbowski prepare \
  --archive sources/crossdocked_ds_data.tar.gz --output build/expanded/wierbowski
```

Prepare PoseX from its [published processed and source mmCIF ZIP archives](https://huggingface.co/datasets/CataAI/PoseX). Both checksums are verified by the preparation script.

```sh
"$RUN" -m docking_benchmarks.independent.prepare_expansion \
  --candidates datasets/added/posex/candidates.json \
  --processed sources/posex_set.zip --raw sources/posex_cif.zip \
  --output build/expanded/posex --count 463
```

Tide uses the frozen candidate metadata and fetches the specified RCSB structures and CCD definitions. The last command restores the registered SDF bond assignments for `9WFK_A1MBJ` and `9WGT_A1MBK`. It accepts changes only between single and double bonds. Atom identities, positions and stereochemical fields must stay fixed and the final file must match the registered hash.

```sh
"$RUN" -m docking_benchmarks.tide.prepare_expansion \
  --roster datasets/added/tide/candidate-roster.json \
  --data build/tide-raw --output build/expanded/tide \
  --answers build/tide-answers --fetch
"$SCORE" -m docking_benchmarks.tide.serialize --inputs build/expanded/tide --answers build/tide-answers
```

## Run and score

Use the [shared protocol](../../docs/reproduce.md#run-a-full-panel). The panel names are `posex-added`, `wierbowski-added` and `tide-added`. Stage the inputs on the evaluator. Send only the staged directory to the docking worker. Keep the Wierbowski `answers/` directory, Tide answer files and processed PoseX archive for scoring.

See [results by panel](../../results/OVERVIEW.md), [paired intervals](../../results/EXPANDED_CPU.md) and the [corrections](../corrections/README.md). The first two report tables use corrected measurements. The [archive](../../results/ARCHIVE.md) retains every earlier count.
